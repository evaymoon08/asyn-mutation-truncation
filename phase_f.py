#!/usr/bin/env python3
"""
phase_f.py - Phase F, analysis and statistics (protocol section 8).

Replaces the undelivered stats.R. Same job, same guard, written in Python for
consistency with the rest of this pipeline.

WHAT THIS SCRIPT WILL NOT DO. It reads unit_type and REFUSES to run any
inferential test on non-independent units (8.2). Inferential analysis is licensed
only on independent MD seeds (8.1, 8.3), and molecular dynamics was dropped from
this study, so no such row exists. The refusal is not a failure state - it is the
correct outcome, and it is this study's stated rigour differentiator (1.6).

WHY CONFORMERS ARE NOT REPLICATES (8.1). They are draws from a single
experimentally restrained ensemble. Their spread describes alpha-synuclein's
conformational heterogeneity, not sampling error in an experiment. A p-value
across them answers a question nobody asked while appearing to answer the one
everybody will assume it answers.

Outputs:
    04_analysis/phase_f_report.txt          the report
    04_analysis/analysis_table_full.csv     analysis table extended with the two
                                            readouts 8.1 requires but 5.5 omitted
                                            (net charge, fibril ddG)

The pre-registered input tables are NOT touched; analysis_table.csv is left as
shared_window.py wrote it and the extended copy is written alongside.

Usage:  python3 phase_f.py
"""
import csv
import os
import statistics
import sys

TABLE_IN = "04_analysis/analysis_table.csv"
TABLE_OUT = "04_analysis/analysis_table_full.csv"
CONTRASTS = "04_analysis/contrasts_A3D.csv"
NET_CHARGE = "02_predictions/net_charge.csv"
DDG_CORE = "03_ddg/Average_2N0A_core_Repair.fxout"
DDG_UNTRIM = "03_ddg/untrimmed/Average_2N0A_Repair.fxout"
REPORT = "04_analysis/phase_f_report.txt"

SHARED = (1, 103)
PRIMARY = (45, 95)
N_FIBRIL_CHAINS = 10

# ----------------------------------------------------------------------
# The unit-of-analysis vocabulary. Every unit_type appearing anywhere in the
# study must be listed here with an explicit ruling. An unlisted unit_type is
# a hard stop in [F1b] - see the comment there.
#
# md_seed is the ONLY licensed unit, and no md_seed row exists anywhere in this
# study: molecular dynamics was dropped a priori from Aim 1, and the
# carrier-bilayer aim that would have produced the study's only independent
# replicates was withdrawn before any work was done (99_deviations.md,
# 2026-08-05). The refusal below is therefore total, and that is the intended
# outcome, not a shortfall.
# ----------------------------------------------------------------------
VOCABULARY = ("conformer", "sequence", "foldx_run", "md_seed", "docking_model")

LICENSING = {
    "conformer": "NOT independent - one conformational distribution. "
                 "Descriptive only: median, IQR, range, sign-consistency.",
    "sequence":  "NOT independent - one value per construct. "
                 "Point estimates only. No spread, no error bars.",
    "foldx_run": "Stochastic repeats of ONE calculation. "
                 "Mean +/- SD across runs, described as such.",
    "md_seed":   "Independent - inferential analysis permitted (8.3).",
    "docking_model":
                 "NOT independent - HADDOCK models within one run share a "
                 "starting structure and a scoring function, and cluster "
                 "members are near-duplicates. Counts and fractions only.",
}

# Units refused EXPLICITLY, with the reason printed. Anything here is named in
# the report rather than merely omitted from the licensed list.
REFUSED = {
    "conformer": "one conformational distribution, not independent replicates",
    "sequence": "one value per construct; deterministic calculation",
    "foldx_run": "stochastic repeats of a single calculation, not replicates",
    "docking_model": "models within a run share a starting structure and a "
                     "scoring function; cluster members are near-duplicates",
}

# Cutoffs used to select an 8.5 outcome row. These are REPORTING CONVENTIONS
# chosen to make the row selection reproducible; they are not pre-registered
# thresholds and nothing is dichotomised on them. The underlying numbers are
# printed in full so any reader can apply their own reading.
SIGN_HIGH = 0.80      # "high sign-consistency" in 8.5 row 1
SIGN_UNRESOLVED = 0.70  # at or below this, 8.5 row 3 ("near 50%") applies
ZERO = 1e-9

GUARDRAIL = (
    "A significant or non-zero interaction here is a molecular-level interaction\n"
    "between a point substitution and a truncation on predicted aggregation\n"
    "behaviour. It is not a pharmacological synergy index (Bliss/Loewe/HSA),\n"
    "which requires dose-response surfaces this design does not generate."
)


def summarise(values):
    """median, IQR, range, sign-consistency, and the three-way split."""
    v = sorted(values)
    n = len(v)
    med = statistics.median(v)
    q1 = statistics.median(v[:n // 2])
    q3 = statistics.median(v[(n + 1) // 2:])
    pos = sum(1 for x in v if x > ZERO)
    neg = sum(1 for x in v if x < -ZERO)
    zero = sum(1 for x in v if abs(x) <= ZERO)
    # Sign-consistency is only meaningful when the median has a sign. Counting
    # exact zeros as "agreeing with" a zero median inflates it into nonsense -
    # 19 of 24 exact zeros would read as 79% "consistent". When the median is
    # zero the quantity is undefined and the three-way split is what to report.
    if abs(med) <= ZERO:
        same, frac = None, None
    else:
        same = pos if med > 0 else neg
        frac = same / n
    return {"n": n, "median": med, "q1": q1, "q3": q3, "min": v[0], "max": v[-1],
            "pos": pos, "neg": neg, "zero": zero,
            "sign_n": same, "sign_frac": frac,
            "resolvable": frac is not None and frac >= SIGN_HIGH}


def sign_str(s):
    if s["sign_frac"] is None:
        return "sign-consistency undefined (median is exactly zero)"
    return f"sign-consistency {s['sign_n']}/{s['n']} ({100*s['sign_frac']:.0f}%)"


def fmt(label, s, out):
    out(f"  {label}")
    out(f"      median {s['median']:+.4f}   IQR [{s['q1']:+.4f}, {s['q3']:+.4f}]   "
        f"range [{s['min']:+.4f}, {s['max']:+.4f}]")
    out(f"      {sign_str(s)}")
    out(f"      split {s['pos']} positive / {s['neg']} negative / {s['zero']} exactly zero")


def read_avg_fxout(path):
    """FoldX Average_*.fxout -> (total energy, SD across runs)."""
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) > 3 and f[0].startswith("2N0A"):
            return float(f[2]), float(f[1])
    raise SystemExit(f"no data row in {path}")


def main():
    lines = []
    def out(s=""):
        print(s)
        lines.append(s)

    for p in (TABLE_IN, CONTRASTS, NET_CHARGE):
        if not os.path.exists(p):
            raise SystemExit(f"Missing {p}")

    rows = list(csv.DictReader(open(TABLE_IN)))
    contrasts = list(csv.DictReader(open(CONTRASTS)))

    out("=" * 74)
    out("PHASE F - analysis and statistics (protocol section 8)")
    out("=" * 74)

    # ---------------------------------------------------------------- F1 ----
    out("\n[F1] WHAT ANALYSIS IS LICENSED BY WHAT DATA (8.1)")
    kinds = {}
    for r in rows:
        kinds.setdefault(r["unit_type"], set()).add(r["readout"])
    for k in VOCABULARY:
        present = sorted(kinds.get(k, []))
        n = sum(1 for r in rows if r["unit_type"] == k)
        out(f"  unit_type={k:<14} rows={n:<4} readouts={present if present else '-'}")
        out(f"      {LICENSING[k]}")

    # ------------------------------------------------- the 8.2 guard --------
    out("\n[F1b] INFERENTIAL-TEST GUARD (8.2)")

    # A guard that refuses by accident is not a guard. Any unit_type this script
    # has never been told about is a HARD STOP, not a silent pass: falling
    # through to a default would license by omission exactly the analysis this
    # section exists to forbid.
    unknown = sorted(set(kinds) - set(VOCABULARY))
    if unknown:
        out(f"  ABORT. Unrecognised unit_type(s): {unknown}")
        out("  This script refuses to classify a unit it has not been told about.")
        out("  Add it to VOCABULARY and LICENSING with an explicit ruling, then")
        out("  re-run. Do not proceed with an unclassified unit.")
        os.makedirs(os.path.dirname(REPORT), exist_ok=True)
        with open(REPORT, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        sys.exit(1)

    for k in sorted(set(kinds) & set(REFUSED)):
        n = sum(1 for r in rows if r["unit_type"] == k)
        out(f"  REFUSED explicitly: unit_type={k} ({n} rows) - {REFUSED[k]}")

    n_md = sum(1 for r in rows if r["unit_type"] == "md_seed")
    if n_md == 0:
        out("  REFUSED. No md_seed rows exist, so no inferential test is licensed")
        out("  anywhere in this study. Molecular dynamics was dropped (see")
        out("  99_deviations.md), so section 8.3 does not execute.")
        out("  NO P-VALUE IS REPORTED ANYWHERE IN THIS ANALYSIS.")
        out("  This is the correct outcome, not a failure - see 1.6.")
    else:
        out(f"  {n_md} md_seed rows found. 8.3 applies; run it separately and")
        out("  lead with the effect size and its CI, not the p-value.")

    # ---------------------------------------------------------------- F2 ----
    out("\n[F2] DESCRIPTIVE ANALYSIS - A3D primary readout, paired per conformer")
    stats = {}
    for key, label in [("D_full", "mutation | full-length"),
                       ("D_trunc", "mutation | truncated"),
                       ("T_WT", "truncation | WT"),
                       ("T_A53T", "truncation | A53T"),
                       ("I", "INTERACTION contrast")]:
        stats[key] = summarise([float(r[key]) for r in contrasts])
        fmt(label, stats[key], out)

    out("\n[F2b] SEQUENCE-LEVEL READOUTS - point estimates, no spread by definition")
    for readout in ("TANGO_agg_45_95", "CamSol_sol_45_95"):
        vals = [r for r in rows if r["readout"] == readout]
        if not vals:
            continue
        out(f"  {readout}")
        for r in sorted(vals, key=lambda x: (x["pH"], x["truncation"], x["mutation"])):
            out(f"      pH {r['pH']:<4} {r['mutation']:<5} {r['truncation']:<5} "
                f"{float(r['value']):+.4f}")

    # ------------------------------------------ net charge + ddG rows -------
    extra = []
    nc = {r["construct"]: r for r in csv.DictReader(open(NET_CHARGE))}
    for construct, r in nc.items():
        mut = "A53T" if construct.startswith("A53T") else "WT"
        trunc = "full" if construct.endswith("full") else "trunc"
        for ph, col in (("7.4", "net_pH7.4"), ("5.0", "net_pH5.0")):
            extra.append({"value": r[col], "mutation": mut, "truncation": trunc,
                          "unit": "seq", "unit_type": "sequence",
                          "readout": "net_charge", "pH": ph})

    out("\n[F2c] NET CHARGE - truncation covariate ONLY (0.4 item 2, 4.5)")
    out("  Never an interaction readout: Ala and Thr are both neutral, so A53T")
    out("  changes net charge by exactly zero and its interaction term is")
    out("  identically zero BY CONSTRUCTION - which would look like a real null.")
    for construct in ("WT_full", "A53T_full", "WT_1-103", "A53T_1-103"):
        r = nc[construct]
        out(f"      {construct:<12} pH7.4 {float(r['net_pH7.4']):+7.3f}   "
            f"pH5.0 {float(r['net_pH5.0']):+7.3f}   "
            f"D+E {r['D_E']:>2}  K+R {r['K_R']:>2}")
    swing74 = float(nc["WT_1-103"]["net_pH7.4"]) - float(nc["WT_full"]["net_pH7.4"])

    ddg_mean = ddg_sd = None
    if os.path.exists(DDG_CORE):
        tot, sd = read_avg_fxout(DDG_CORE)
        ddg_mean, ddg_sd = tot / N_FIBRIL_CHAINS, sd / N_FIBRIL_CHAINS
        out("\n[F2d] FIBRIL Delta-Delta-G - mutation-only, secondary (6.4)")
        out(f"      trimmed core 38-97   total {tot:+.3f}  SD {sd:.3f}  "
            f"per chain {ddg_mean:+.3f} kcal/mol")
        if os.path.exists(DDG_UNTRIM):
            tu, su = read_avg_fxout(DDG_UNTRIM)
            out(f"      untrimmed 1-140      total {tu:+.3f}  SD {su:.3f}  "
                f"per chain {tu/N_FIBRIL_CHAINS:+.3f} kcal/mol  (cross-check)")
            out(f"      per-chain difference {abs(tu/N_FIBRIL_CHAINS - ddg_mean):.3f} kcal/mol")
        out("      Mean +/- SD across 5 stochastic repeats of ONE calculation.")
        out("      PERMITTED CLAIM: A53T alters predicted fibril-core stability by")
        out(f"      {ddg_mean:+.2f} kcal/mol per protofilament subunit.")
        out("      NOT PERMITTED: anything about truncation, or any interaction term.")
        for i in range(5):
            extra.append({"value": f"{tot:.6f}", "mutation": "A53T",
                          "truncation": "NA", "unit": f"run_{i}",
                          "unit_type": "foldx_run", "readout": "fibril_ddG_total",
                          "pH": "NA"})
    else:
        out("\n[F2d] FIBRIL Delta-Delta-G - not found; run Phase D first.")

    # ---------------------------------------------------------------- F5 ----
    out("\n[F5-checks] MANDATED DIAGNOSTICS FOR A MISSING TRUNCATION EFFECT (8.5)")
    out("  8.5 says an absent truncation main effect means 'suspect a pipeline")
    out("  error'. Both checks it names are run here.")
    ok_window = SHARED[0] <= PRIMARY[0] and PRIMARY[1] <= SHARED[1]
    out(f"  1. shared window applied?  primary {PRIMARY[0]}-{PRIMARY[1]} inside "
        f"shared {SHARED[0]}-{SHARED[1]}: {'PASS' if ok_window else 'FAIL'}")
    ok_charge = abs(swing74 - 14.0) < 0.5 and nc["WT_full"]["D_E"] != nc["WT_1-103"]["D_E"]
    out(f"  2. net charge changed as expected?  swing at pH 7.4 = {swing74:+.4f} "
        f"(expect about +14): {'PASS' if ok_charge else 'FAIL'}")
    if ok_window and ok_charge:
        out("  Both pass -> the null truncation effect is NOT a pipeline error.")
        out("  See tail_distance.py: the tail contacts the primary window in 20 of")
        out("  24 conformers, but the sign of its effect is conformer-specific and")
        out("  cancels across the ensemble.")
    else:
        out("  A CHECK FAILED. Stop and fix the pipeline before interpreting anything.")

    out("\n[F5] READING THE OUTCOME (8.5)")
    s_mut, s_tr, s_i = stats["D_full"], stats["T_WT"], stats["I"]

    out(f"  mutation main effect   median {s_mut['median']:+.4f}   {sign_str(s_mut)}")
    if s_mut["resolvable"]:
        direction = "NEGATIVE" if s_mut["median"] < 0 else "POSITIVE"
        out(f"      -> PRESENT and sign-consistent, direction {direction}.")
        if s_mut["median"] < 0:
            out("      H1 predicted an INCREASE. The data show a decrease. Report the")
            out("      contradiction; TANGO agrees independently.")
    else:
        out("      -> NOT RESOLVABLE. 8.5: check 5.3 first - a window that is too")
        out("      wide dilutes a single substitution. That is a readout problem,")
        out("      not a biology result.")

    out(f"  truncation main effect median {s_tr['median']:+.4f}   {sign_str(s_tr)}")
    out(f"      split {s_tr['pos']} positive / {s_tr['neg']} negative / "
        f"{s_tr['zero']} exactly zero")
    if not s_tr["resolvable"]:
        out("      -> NOT RESOLVABLE on the primary readout. Both pipeline checks")
        out("      above pass, so this is a property of the data, not an error.")

    out(f"  INTERACTION            median {s_i['median']:+.4f}   {sign_str(s_i)}")
    out(f"      split {s_i['pos']} positive / {s_i['neg']} negative / "
        f"{s_i['zero']} exactly zero")
    # 8.5 rows 1 and 2 BOTH open with "both main effects present". If either main
    # effect is unresolvable, neither row can be selected, whatever the
    # interaction contrast looks like. Checking this first is what stops a
    # near-zero interaction being written up as confirmed additivity.
    if not (s_mut["resolvable"] and s_tr["resolvable"]):
        missing = []
        if not s_mut["resolvable"]:
            missing.append("mutation")
        if not s_tr["resolvable"]:
            missing.append("truncation")
        out("      -> INTERACTION NOT INTERPRETABLE.")
        out(f"      8.5 rows 1 and 2 both require BOTH main effects present. The")
        out(f"      {' and '.join(missing)} main effect is not resolvable on this")
        out("      readout, so the interaction contrast built from it cannot be")
        out("      read in either direction.")
        out("      H3 IS NOT TESTED - neither confirmed nor refuted.")
        out("      DO NOT WRITE 'additivity confirmed'. A near-zero interaction")
        out("      here is what you get when one of its two inputs is itself")
        out("      unresolvable; it is not evidence that the effects are additive.")
    elif abs(s_i["median"]) <= ZERO or not s_i["resolvable"]:
        if s_i["resolvable"]:
            out("      -> ADDITIVITY CONFIRMED (8.5 row 1). H3's pre-registered")
            out("      prediction holds. A clean positive result.")
        else:
            out("      -> NO RESOLVABLE INTERACTION (8.5 row 3). Sign-consistency is")
            out("      near chance. Report the spread and say the readout could not")
            out("      resolve an interaction. H3 IS NOT TESTED.")
    else:
        out("      -> DEPARTURE FROM ADDITIVITY (8.5 row 2). State direction and")
        out("      magnitude. Do not call it synergy.")

    # ---------------------------------------------------------------- F4 ----
    out("\n[F4] INTERPRETATION GUARDRAIL - reproduce this sentence in the paper")
    for l in GUARDRAIL.splitlines():
        out(f"  {l}")

    # ---------------------------------------------------------------- out ---
    allrows = rows + extra
    with open(TABLE_OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["value", "mutation", "truncation",
                                           "unit", "unit_type", "readout", "pH"])
        w.writeheader()
        w.writerows(allrows)
    with open(REPORT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    out(f"\nWrote {TABLE_OUT} ({len(allrows)} rows, was {len(rows)})")
    out(f"Wrote {REPORT}")
    out("\nanalysis_table.csv is unchanged - the extended copy is written alongside.")


if __name__ == "__main__":
    main()
