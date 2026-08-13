#!/usr/bin/env python3
"""
shared_window.py - Phase C, the shared-window analysis (protocol section 5).

Implements exactly what 04_analysis/PREREGISTRATION.md commits to, and nothing
else. If you want a different window or a different contrast, that is an
amendment in 99_deviations.md, not an edit here.

THE RULE (5.2): every cross-construct comparison is made over residues 1-103.
The pre-registered primary readout (5.3) is the mean A3D score over residues
45-95 - which lies inside the shared window, so both constraints hold at once.

THE PAIRING (5.4): contrasts are computed WITHIN conformer. The shared
conformational baseline subtracts out exactly, because S(A53T, i) - S(WT, i)
uses the same conformer i. This is what makes a mutation effect of ~0.01
visible against a conformer-to-conformer spread of ~0.02-0.04.

NO P-VALUES (1.6, 8.1). These are deterministic predictors over a conformational
distribution, not independent experiments. Sign-consistency is the honest
analogue and is what this script reports.

Outputs, all into 04_analysis/:
    analysis_table.csv     long format, one row per value, with unit_type
    contrasts_A3D.csv      per-conformer D_full, D_trunc, I
    diagnostics_res53.csv  per-conformer A3D score at residue 53
    diff_profile.csv       per-residue A53T-minus-WT, averaged over conformers
    phase_c_report.txt     the printed summary, saved verbatim

Usage:  python3 shared_window.py
"""
import csv
import collections
import os
import statistics

PRE_REG = "04_analysis/PREREGISTRATION.md"
OUTDIR = "04_analysis"
SHARED = (1, 103)
PRIMARY = (45, 95)      # pre-registered primary window
SENSITIVITY = (45, 90)  # pre-registered boundary-check window
A4D_PH = (5.0, 7.5)     # pre-registered crossover points
CONSTRUCTS = {
    ("WT", "full"): "WT_full",
    ("A53T", "full"): "A53T_full",
    ("WT", "trunc"): "WT_1-103",
    ("A53T", "trunc"): "A53T_1-103",
}


def conformer_id(label):
    """'asyn_WT_1-103_c0001' -> 'c0001'.

    The A3D tables key rows by the full job name; A4D keys them by bare
    conformer id. Both must reduce to the same identifier or the paired design
    silently breaks.
    """
    tail = label.rsplit("_", 1)[-1]
    if not (tail.startswith("c") and tail[1:].isdigit()):
        raise SystemExit(f"Cannot read a conformer id from {label!r}.")
    return tail


def load_a3d():
    """-> {(mutation, truncation): {conformer: {residue: score}}}"""
    out = {}
    for key, name in CONSTRUCTS.items():
        per = collections.defaultdict(dict)
        with open(f"02_predictions/A3D_{name}.csv") as fh:
            for r in csv.DictReader(fh):
                per[conformer_id(r["construct"])][int(r["residue"])] = float(r["score"])
        out[key] = dict(per)
    return out


def load_a4d():
    """-> {(mutation, truncation): {conformer: {pH: {residue: score}}}}"""
    out = {}
    for key, name in CONSTRUCTS.items():
        per = collections.defaultdict(lambda: collections.defaultdict(dict))
        with open(f"02_predictions/A4D_perres_{name}.csv") as fh:
            for r in csv.DictReader(fh):
                per[r["conformer"]][float(r["pH"])][int(r["residue"])] = float(r["score"])
        out[key] = {k: dict(v) for k, v in per.items()}
    return out


def window_mean(scores, lo, hi):
    vals = [scores[i] for i in range(lo, hi + 1) if i in scores]
    if len(vals) != hi - lo + 1:
        raise SystemExit(
            f"Window {lo}-{hi}: expected {hi-lo+1} residues, found {len(vals)}. "
            "Refusing to average over a partial window."
        )
    return sum(vals) / len(vals)


def summarise(values, label):
    """median, IQR, full range, sign-consistency. No p-value, by design."""
    med = statistics.median(values)
    if len(values) >= 4:
        q = statistics.quantiles(values, n=4, method="inclusive")
        iqr = (q[0], q[2])
    else:
        iqr = (min(values), max(values))
    same = sum(1 for v in values if (v > 0) == (med > 0) and v != 0)
    return {"label": label, "n": len(values), "median": med,
            "q1": iqr[0], "q3": iqr[1], "min": min(values), "max": max(values),
            "n_same_sign": same, "frac_same_sign": same / len(values)}


def fmt(s):
    return (f"  {s['label']:<34} median {s['median']:+.4f}  "
            f"IQR [{s['q1']:+.4f}, {s['q3']:+.4f}]  "
            f"range [{s['min']:+.4f}, {s['max']:+.4f}]  "
            f"sign {s['n_same_sign']}/{s['n']} ({100*s['frac_same_sign']:.0f}%)")


def contrasts(readouts, say, tag):
    """readouts: {(mut,trunc): {unit: value}} -> per-unit D_full, D_trunc, I."""
    units = sorted(set(readouts[("WT", "full")]))
    for key in CONSTRUCTS:
        if sorted(readouts[key]) != units:
            raise SystemExit(
                f"{tag}: unit sets differ between constructs. The paired design "
                f"requires one-to-one correspondence (protocol 3.8)."
            )
    rows = []
    for u in units:
        d_full = readouts[("A53T", "full")][u] - readouts[("WT", "full")][u]
        d_trunc = readouts[("A53T", "trunc")][u] - readouts[("WT", "trunc")][u]
        t_wt = readouts[("WT", "trunc")][u] - readouts[("WT", "full")][u]
        t_a53t = readouts[("A53T", "trunc")][u] - readouts[("A53T", "full")][u]
        rows.append({"unit": u, "D_full": d_full, "D_trunc": d_trunc,
                     "T_WT": t_wt, "T_A53T": t_a53t, "I": d_trunc - d_full})
    for name, label in [("D_full", "mutation effect, full-length"),
                        ("D_trunc", "mutation effect, truncated"),
                        ("T_WT", "truncation effect, WT"),
                        ("T_A53T", "truncation effect, A53T"),
                        ("I", "INTERACTION contrast I = D_trunc - D_full")]:
        say(fmt(summarise([r[name] for r in rows], label)))
    return rows


def main():
    if not os.path.exists(PRE_REG):
        raise SystemExit(
            f"No {PRE_REG}. Run `python3 preregister.py` FIRST.\n"
            "  Computing contrasts before pre-registering defeats the point."
        )
    os.makedirs(OUTDIR, exist_ok=True)
    L = []
    def say(s=""):
        print(s); L.append(s)

    a3d = load_a3d()
    conformers = sorted(a3d[("WT", "full")])
    say("=" * 74)
    say("PHASE C - shared-window analysis")
    say(f"shared window {SHARED[0]}-{SHARED[1]}   primary readout "
        f"A3D mean over {PRIMARY[0]}-{PRIMARY[1]}   n = {len(conformers)} conformers")
    say("=" * 74)

    # ---- C3/C4: primary readout and paired contrasts --------------------
    prim = {k: {c: window_mean(s, *PRIMARY) for c, s in v.items()}
            for k, v in a3d.items()}
    say("\n[1] PRE-REGISTERED PRIMARY READOUT - A3D mean over 45-95, per conformer")
    for key, name in CONSTRUCTS.items():
        vals = list(prim[key].values())
        say(f"  {name:<12} mean {statistics.mean(vals):+.4f}   "
            f"SD {statistics.stdev(vals):.4f}   "
            f"range [{min(vals):+.4f}, {max(vals):+.4f}]")

    say("\n[2] PAIRED PER-CONFORMER CONTRASTS (protocol 5.4)")
    rows = contrasts(prim, say, "A3D 45-95")
    with open(f"{OUTDIR}/contrasts_A3D.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    # ---- pre-registered sensitivity: boundary window --------------------
    say(f"\n[3] SENSITIVITY - primary readout recomputed over "
        f"{SENSITIVITY[0]}-{SENSITIVITY[1]} (truncation-boundary check)")
    sens = {k: {c: window_mean(s, *SENSITIVITY) for c, s in v.items()}
            for k, v in a3d.items()}
    contrasts(sens, say, "A3D 45-90")

    # ---- companion diagnostics ------------------------------------------
    say("\n[4] MANDATORY COMPANION DIAGNOSTIC - per-residue A3D at residue 53")
    d53 = []
    for c in conformers:
        row = {"conformer": c}
        for key, name in CONSTRUCTS.items():
            row[name] = a3d[key][c][53]
        row["A53T_minus_WT_full"] = row["A53T_full"] - row["WT_full"]
        row["A53T_minus_WT_trunc"] = row["A53T_1-103"] - row["WT_1-103"]
        d53.append(row)
    for name in CONSTRUCTS.values():
        vals = [r[name] for r in d53]
        say(f"  {name:<12} residue 53 mean {statistics.mean(vals):+.4f}  "
            f"SD {statistics.stdev(vals):.4f}")
    for col, lab in [("A53T_minus_WT_full", "res53 A53T-WT, full-length"),
                     ("A53T_minus_WT_trunc", "res53 A53T-WT, truncated")]:
        say(fmt(summarise([r[col] for r in d53], lab)))
    with open(f"{OUTDIR}/diagnostics_res53.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(d53[0])); w.writeheader(); w.writerows(d53)

    # ---- difference profile ---------------------------------------------
    prof = []
    for i in range(SHARED[0], SHARED[1] + 1):
        full = statistics.mean(a3d[("A53T", "full")][c][i] - a3d[("WT", "full")][c][i]
                               for c in conformers)
        trunc = statistics.mean(a3d[("A53T", "trunc")][c][i] - a3d[("WT", "trunc")][c][i]
                                for c in conformers)
        prof.append({"residue": i, "A53T_minus_WT_full": round(full, 6),
                     "A53T_minus_WT_trunc": round(trunc, 6)})
    with open(f"{OUTDIR}/diff_profile.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prof[0])); w.writeheader(); w.writerows(prof)
    top = sorted(prof, key=lambda r: -abs(r["A53T_minus_WT_full"]))[:8]
    say("  largest |A53T-WT| residues (full-length): "
        + ", ".join(f"{r['residue']}({r['A53T_minus_WT_full']:+.3f})" for r in top))

    # ---- A4D pH crossover ------------------------------------------------
    say(f"\n[5] A4D pH CROSSOVER (H2) - shared-window mean over "
        f"{PRIMARY[0]}-{PRIMARY[1]} at pH {A4D_PH[0]} and {A4D_PH[1]}")
    a4d = load_a4d()
    a4d_rows = []
    for ph in A4D_PH:
        r = {k: {c: window_mean(v[c][ph], *PRIMARY) for c in v} for k, v in a4d.items()}
        say(f"  pH {ph}:  " + "   ".join(
            f"{name}={statistics.mean(r[key].values()):+.4f}"
            for key, name in CONSTRUCTS.items()))
        a4d_rows.append((ph, r))
    for ph, r in a4d_rows:
        say(f"  --- paired per-conformer contrasts, pH {ph} (n={len(r[('WT','full')])}) ---")
        contrasts(r, say, f"A4D pH{ph}")

    # ---- C5: the long-format analysis table ------------------------------
    table = []
    for key, name in CONSTRUCTS.items():
        mut, tr = key
        for c, v in prim[key].items():
            table.append({"value": f"{v:.6f}", "mutation": mut, "truncation": tr,
                          "unit": c, "unit_type": "conformer",
                          "readout": "A3D_45_95", "pH": "NA"})
        for c, v in sens[key].items():
            table.append({"value": f"{v:.6f}", "mutation": mut, "truncation": tr,
                          "unit": c, "unit_type": "conformer",
                          "readout": "A3D_45_90", "pH": "NA"})
        for ph, r in a4d_rows:
            for c, v in r[key].items():
                table.append({"value": f"{v:.6f}", "mutation": mut, "truncation": tr,
                              "unit": c, "unit_type": "conformer",
                              "readout": "A4D_45_95", "pH": f"{ph}"})
    # sequence-level readouts: one value each, no spread
    tango = collections.defaultdict(dict)
    with open("02_predictions/TANGO_perres.csv") as fh:
        for r in csv.DictReader(fh):
            tango[(r["construct"], r["pH"])][int(r["residue"])] = float(r["aggregation"])
    for key, name in CONSTRUCTS.items():
        for ph in ("7.4", "5.0"):
            v = window_mean(tango[(name, ph)], *PRIMARY)
            table.append({"value": f"{v:.6f}", "mutation": key[0], "truncation": key[1],
                          "unit": "seq", "unit_type": "sequence",
                          "readout": "TANGO_agg_45_95", "pH": ph})
    camsol = collections.defaultdict(dict)
    with open("02_predictions/CamSol_perres.csv") as fh:
        for r in csv.DictReader(fh):
            camsol[(r["construct"], r["pH"])][int(r["residue"])] = float(r["solubility"])
    for key, name in CONSTRUCTS.items():
        for ph in ("5.0", "7.0"):
            v = window_mean(camsol[(name, ph)], *PRIMARY)
            table.append({"value": f"{v:.6f}", "mutation": key[0], "truncation": key[1],
                          "unit": "seq", "unit_type": "sequence",
                          "readout": "CamSol_sol_45_95", "pH": ph})
    with open(f"{OUTDIR}/analysis_table.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["value", "mutation", "truncation",
                                           "unit", "unit_type", "readout", "pH"])
        w.writeheader(); w.writerows(table)

    say(f"\n[6] ANALYSIS TABLE - {len(table)} rows")
    byt = collections.Counter(r["unit_type"] for r in table)
    say(f"  unit_type counts: {dict(byt)}")
    say("  unit_type=conformer -> DESCRIPTIVE ONLY. unit_type=sequence -> point "
        "estimate, no spread.")
    say("  No p-values are reported anywhere in this analysis, by pre-registration.")

    with open(f"{OUTDIR}/phase_c_report.txt", "w") as fh:
        fh.write("\n".join(L) + "\n")
    say(f"\nWrote {OUTDIR}/analysis_table.csv, contrasts_A3D.csv, "
        f"diagnostics_res53.csv, diff_profile.csv, phase_c_report.txt")


if __name__ == "__main__":
    main()
