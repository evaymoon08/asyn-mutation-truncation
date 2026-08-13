#!/usr/bin/env python3
"""
sensitivity_1119.py - protocol 5.6 sensitivity check, 1-103 vs 1-119.

Runs the pre-registered analysis with the truncated member of each pair replaced
by its 1-119 counterpart, then compares against the 1-103 result on the two
criteria fixed in the 99_deviations.md amendment of 2026-08-03:

    1. DIRECTION    median(I_119) has the same sign as median(I_103), or both are
                    exactly zero. This is the criterion 5.6 itself names.
    2. HETEROGENEITY  the positive / negative / zero split of the truncation effect
                    at 1-119 is qualitatively similar to 1-103.

1-119 is a SENSITIVITY ANALYSIS, not a third factor level. Nothing here is a main
effect or interaction of the study proper.

No p-values: deterministic predictors over a conformational distribution.

Usage:  python3 sensitivity_1119.py
"""
import csv
import collections
import os
import statistics

PRIMARY = (45, 95)     # pre-registered primary window, unchanged
SHARED_119 = (1, 119)  # shared window for whole-window comparisons at this cut
OUT = "04_analysis/sensitivity_1119.txt"
OUT_CSV = "04_analysis/contrasts_1119.csv"


def load(construct):
    d = collections.defaultdict(dict)
    path = f"02_predictions/A3D_{construct}.csv"
    if not os.path.exists(path):
        raise SystemExit(f"Missing {path}. Run the A3D submit/collect for {construct} first.")
    for r in csv.DictReader(open(path)):
        d[r["construct"].split("_")[-1]][int(r["residue"])] = float(r["score"])
    return d


def window_mean(scores, lo, hi):
    vals = [scores[i] for i in range(lo, hi + 1) if i in scores]
    if len(vals) != hi - lo + 1:
        raise SystemExit(f"window {lo}-{hi}: got {len(vals)} residues, expected {hi-lo+1}")
    return statistics.mean(vals)


def split(values, tol=1e-9):
    pos = sum(1 for v in values if v > tol)
    neg = sum(1 for v in values if v < -tol)
    zero = sum(1 for v in values if abs(v) <= tol)
    return pos, neg, zero


def summarise(values, label, out):
    v = sorted(values)
    n = len(v)
    med = statistics.median(v)
    q1 = statistics.median(v[:n // 2])
    q3 = statistics.median(v[(n + 1) // 2:])
    same = sum(1 for x in v if (x > 0) == (med > 0) and x != 0) if med != 0 else 0
    pos, neg, zero = split(v)
    out(f"  {label:<34} median {med:+.4f}  IQR [{q1:+.4f}, {q3:+.4f}]  "
        f"range [{min(v):+.4f}, {max(v):+.4f}]")
    out(f"  {'':34} split: {pos} positive / {neg} negative / {zero} exactly zero (n={n})"
        + (f"  sign-consistency {same}/{n}" if med != 0 else "  (median is exactly zero)"))
    return med, (pos, neg, zero)


def main():
    lines = []
    def out(s=""):
        print(s)
        lines.append(s)

    full_wt, full_mt = load("WT_full"), load("A53T_full")
    t119_wt, t119_mt = load("WT_1-119"), load("A53T_1-119")
    confs = sorted(set(full_wt) & set(full_mt) & set(t119_wt) & set(t119_mt))
    for name, d in [("WT_full", full_wt), ("A53T_full", full_mt),
                    ("WT_1-119", t119_wt), ("A53T_1-119", t119_mt)]:
        if set(d) != set(confs):
            raise SystemExit(f"{name}: conformer set differs. Pairing is broken.")

    out("=" * 74)
    out("PROTOCOL 5.6 SENSITIVITY CHECK - cut site 1-103 vs 1-119")
    out(f"primary readout A3D mean over {PRIMARY[0]}-{PRIMARY[1]}   n = {len(confs)} conformers")
    out("SENSITIVITY ANALYSIS - not a third factor level")
    out("=" * 74)

    lo, hi = PRIMARY
    rows = []
    for c in confs:
        d_full = window_mean(full_mt[c], lo, hi) - window_mean(full_wt[c], lo, hi)
        d_119 = window_mean(t119_mt[c], lo, hi) - window_mean(t119_wt[c], lo, hi)
        t_wt = window_mean(t119_wt[c], lo, hi) - window_mean(full_wt[c], lo, hi)
        t_mt = window_mean(t119_mt[c], lo, hi) - window_mean(full_mt[c], lo, hi)
        rows.append({"unit": c, "D_full": d_full, "D_trunc119": d_119,
                     "T_WT_119": t_wt, "T_A53T_119": t_mt, "I_119": d_119 - d_full})

    out("\n[1] CONTRASTS AT THE 1-119 CUT SITE")
    med_i119, split_i119 = None, None
    med_t119 = None
    for key, label in [("D_full", "mutation effect, full-length"),
                       ("D_trunc119", "mutation effect, 1-119"),
                       ("T_WT_119", "truncation effect, WT (1-119)"),
                       ("T_A53T_119", "truncation effect, A53T (1-119)"),
                       ("I_119", "INTERACTION I_119 = D_trunc119 - D_full")]:
        m, s = summarise([r[key] for r in rows], label, out)
        if key == "I_119":
            med_i119, split_i119 = m, s
        if key == "T_WT_119":
            med_t119 = (m, s)

    # ---- the 1-103 comparison, read from the Phase C output -----------------
    ref = "04_analysis/contrasts_A3D.csv"
    if not os.path.exists(ref):
        raise SystemExit(f"Missing {ref}. Run shared_window.py first.")
    ref_rows = list(csv.DictReader(open(ref)))
    i103 = [float(r["I"]) for r in ref_rows]
    t103 = [float(r["T_WT"]) for r in ref_rows]
    med_i103 = statistics.median(i103)
    split_i103 = split(i103)
    split_t103 = split(t103)

    out("\n[2] COMPARISON AGAINST THE 1-103 CUT SITE")
    out(f"  interaction median   1-103 {med_i103:+.4f}    1-119 {med_i119:+.4f}")
    out(f"  interaction split    1-103 {split_i103[0]}+/{split_i103[1]}-/{split_i103[2]}0"
        f"    1-119 {split_i119[0]}+/{split_i119[1]}-/{split_i119[2]}0")
    out(f"  truncation split     1-103 {split_t103[0]}+/{split_t103[1]}-/{split_t103[2]}0"
        f"    1-119 {med_t119[1][0]}+/{med_t119[1][1]}-/{med_t119[1][2]}0")

    out("\n[3] PRE-REGISTERED AGREEMENT CRITERIA (99_deviations.md, 2026-08-03)")
    tol = 1e-9
    both_zero = abs(med_i103) <= tol and abs(med_i119) <= tol
    same_sign = (med_i103 > tol and med_i119 > tol) or (med_i103 < -tol and med_i119 < -tol)
    c1 = both_zero or same_sign
    out(f"  1. DIRECTION      {'PASS' if c1 else 'FAIL'}"
        + ("  (both medians exactly zero)" if both_zero else
           "  (same sign)" if same_sign else "  (medians differ in sign)"))
    # criterion 2: majority positive among non-zero, a minority negative, a block of zeros
    def shape(s):
        pos, neg, zero = s
        nz = pos + neg
        return (pos > neg) if nz else None, zero > 0
    s103, s119 = shape(split_t103), shape(med_t119[1])
    c2 = s103 == s119
    out(f"  2. HETEROGENEITY  {'PASS' if c2 else 'FAIL'}"
        f"  (1-103 majority-positive={s103[0]}, zero-block={s103[1]}; "
        f"1-119 majority-positive={s119[0]}, zero-block={s119[1]})")

    out("\n[4] READING")
    if c1 and c2:
        out("  Both criteria met. The result is robust to the choice of cut site.")
        out("  Report as: the direction of the interaction contrast and the pattern of")
        out("  conformer-level heterogeneity are unchanged between 1-103 and 1-119.")
    elif not c1:
        out("  DIRECTION criterion failed. The interaction result is cut-site dependent")
        out("  and must be reported as such. Do not present the 1-103 interaction as a")
        out("  general property of C-terminal truncation.")
    else:
        out("  HETEROGENEITY criterion failed. The sign heterogeneity is a property of")
        out("  where the chain is cut rather than of tail removal as such. State this")
        out("  plainly; it changes the interpretation logged in 99_deviations.md.")

    with open(OUT_CSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    out(f"\nWrote {OUT_CSV}")
    out(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
