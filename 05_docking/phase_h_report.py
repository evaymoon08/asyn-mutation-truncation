#!/usr/bin/env python3
"""
phase_h_report.py -- Apply the pre-registered Phase H criteria to the geometry
CSVs and write the report.

    python3 05_docking/phase_h_report.py

The criteria are transcribed from 04_analysis/PREREGISTRATION_NP.md
(sha256 9bcc444c...) and are applied MECHANICALLY. Nothing here is a judgement
call: the 0.20 margin, the 4.0 A threshold and the support rules were fixed
before any model existed, and this script exists so that applying them is not a
matter of reading a table and forming an impression.

NO INFERENTIAL STATISTICS. Every unit is a docking_model; models within a run
share a starting structure and a scoring function. Counts and fractions only.
"""

import csv
import os
import sys

D = "05_docking"
OUT = f"{D}/phase_h_report.txt"
MARGIN = 0.20          # pre-registered H4 absolute margin
D_CAT_COMPETENT = 4.0
D_CT_ANCHORED = 4.0

lines = []


def out(s=""):
    print(s)
    lines.append(s)


def load(name):
    p = f"{D}/{name}"
    if not os.path.isfile(p):
        sys.exit(f"ERROR: missing {p}. Run dock_geometry.py first.")
    return list(csv.DictReader(open(p)))


def frac_competent(rows):
    """attack-competent / models with MEASURABLE d_cat (pre-registered denominator).

    Uses dock_geometry.py's `class` column rather than recomputing from
    d_cat_SG_to_P1C. The CSV stores the distance ROUNDED to 2 dp while
    dock_geometry classified on the unrounded value, so a model at, say,
    4.0009 A is correctly "near-attack" but would recompute as competent from
    the stored "4.00". One such model exists (complex_32w.pdb in run E2). The
    class column is authoritative because it reflects the true distance.
    """
    meas = [r for r in rows if r["class"] != "undefined"]
    comp = sum(1 for r in meas if r["class"] == "attack-competent")
    undef = len(rows) - len(meas)
    return comp, len(meas), undef, (comp / len(meas) if meas else float("nan"))


def spread(rows, key):
    v = sorted(float(r[key]) for r in rows if r[key] not in ("", None))
    if not v:
        return None
    m = v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2
    return v[0], m, v[-1]


def anchored(rows):
    v = [r for r in rows if r["d_ct_His110_111_to_Cterm"] not in ("", None)]
    a = sum(1 for r in v
            if float(r["d_ct_His110_111_to_Cterm"]) <= D_CT_ANCHORED)
    return a, len(v), (a / len(v) if v else float("nan"))


def main():
    out("=" * 74)
    out("PHASE H REPORT - Aim 2, CTSB engagement with alpha-synuclein")
    out("Criteria from 04_analysis/PREREGISTRATION_NP.md, applied mechanically")
    out("=" * 74)

    data = {
        "pep_G14":  ("geom_wt_G14.csv",  "run 1", "CtsB site"),
        "pep_A90":  ("geom_wt_A90.csv",  "run 2", "CtsB site, inside NAC"),
        "pep_N103": ("geom_wt_N103.csv", "run 3", "control: CtsL/AEP site"),
        "pep_SCR":  ("geom_wt_SCR.csv",  "run 4", "control: scramble"),
    }

    # ------------------------------------------------------------------ H4 --
    out("\n[H4] ENGAGEMENT AT REPORTED CtsB SITES")
    out(f"  f = attack-competent / measurable d_cat   (threshold {D_CAT_COMPETENT} A)")
    out(f"  {'peptide':<10} {'run':<7} {'competent':>10} {'measurable':>11} "
        f"{'undefined':>10} {'f':>7}   d_cat min/median/max")
    f = {}
    for pep, (fn, run, role) in data.items():
        rows = load(fn)
        c, n, u, fr = frac_competent(rows)
        f[pep] = fr
        s = spread(rows, "d_cat_SG_to_P1C")
        out(f"  {pep:<10} {run:<7} {c:>10} {n:>11} {u:>10} {fr:>7.3f}   "
            f"{s[0]:.2f} / {s[1]:.2f} / {s[2]:.2f}")

    ctsb = {k: f[k] for k in ("pep_G14", "pep_A90")}
    ctrl = {k: f[k] for k in ("pep_N103", "pep_SCR")}
    lo_ctsb, hi_ctrl = min(ctsb.values()), max(ctrl.values())
    out(f"\n  min(f at CtsB sites)  = {lo_ctsb:.3f}   "
        f"({min(ctsb, key=ctsb.get)})")
    out(f"  max(f at controls)    = {hi_ctrl:.3f}   "
        f"({max(ctrl, key=ctrl.get)})")
    out(f"  separation            = {lo_ctsb - hi_ctrl:+.3f}   "
        f"(pre-registered margin >= {MARGIN:+.2f})")

    each = {k: v - hi_ctrl for k, v in ctsb.items()}
    clears = [k for k, v in each.items() if v >= MARGIN]
    control_beats = [c for c, cv in ctrl.items()
                     for s, sv in ctsb.items() if cv >= sv]

    out("\n  per-site margin against the best control:")
    for k, v in each.items():
        out(f"    {k:<10} {f[k]:.3f} - {hi_ctrl:.3f} = {v:+.3f}   "
            f"{'clears' if v >= MARGIN else 'does NOT clear'} the {MARGIN} margin")

    out("\n  VERDICT")
    if len(clears) == 2 and not control_beats:
        out("    H4 SUPPORTED.")
    elif len(clears) == 1 and not control_beats:
        out(f"    H4 PARTIALLY SUPPORTED - margin met by {clears[0]} only.")
    else:
        out("    H4 NOT SUPPORTED.")
        if not clears:
            out("      - neither CtsB site clears the pre-registered 0.20 margin")
        if control_beats:
            for c in sorted(set(control_beats)):
                beaten = [s for s in ctsb if ctrl[c] >= ctsb[s]]
                out(f"      - control {c} (f={ctrl[c]:.3f}) equals or exceeds "
                    f"{', '.join(beaten)}")
        out("    Pre-registered reading: this is a real negative and is reported")
        out("    as one. It is evidence that information-driven docking with")
        out("    active-site restraints cannot discriminate these sites in this")
        out("    system. No hypothesis is reworded.")

    # ------------------------------------------------------------- run 5 ----
    out("\n[RUN 5] BINDING vs CATALYSIS - C29A read on d_cat_cb")
    out("  Not a test of H4. Contributes no f. Distribution only, no threshold.")
    r2, r5 = load("geom_wt_A90.csv"), load("geom_c29a_A90.csv")
    c5, n5, u5, _ = frac_competent(r5)
    for lab, rows in (("run 2  CTSB_wt  + pep_A90", r2),
                      ("run 5  CTSB_C29A + pep_A90", rows := r5)):
        s = spread(rows, "d_cat_cb_CB29_to_P1C")
        out(f"    {lab:<28} d_cat_cb  {s[0]:.2f} / {s[1]:.2f} / {s[2]:.2f}  A")
    out(f"    run 5 d_cat: undefined in {u5}/{len(r5)} models, BY CONSTRUCTION")
    out("      (no SG in C29A; this is the expected result, not a failure,")
    out("       and is never tabulated as 'not engaged')")

    # ------------------------------------------------------------------ H5 --
    out("\n[H5] OCCLUDING-LOOP ANCHORING - pep_CT only")
    out(f"  anchored = d_ct <= {D_CT_ANCHORED} A to a His110/His111 nitrogen")
    a6, n6, fa6 = anchored(load("geom_wt_CT_run6.csv"))
    a7, n7, fa7 = anchored(load("geom_wt_CT_run7.csv"))
    out(f"    run 6  His110/111 = HIS+   anchored {a6}/{n6}  f = {fa6:.3f}")
    out(f"    run 7  His110/111 = HISE   anchored {a7}/{n7}  f = {fa7:.3f}")
    out(f"    difference (HIS+ - HISE) = {fa6 - fa7:+.3f}")
    out("\n  VERDICT")
    out(f"    H5 {'SUPPORTED' if fa6 > fa7 else 'NOT SUPPORTED'}.")
    out("    This is a STRUCTURAL result. The functional exo/endopeptidase pH")
    out("    switch is disputed in the literature and is NOT claimed. Run 7 held")
    out("    the other six histidines at HIS+, so it is a LOCAL protonation")
    out("    change at the occluding loop, not a global pH 7.4 model.")

    # ------------------------------------------------------- exploratory ----
    out("\n[E1/E2] EXPLORATORY - A53 at P2 of the CtsB site T54/V55")
    out("  Declared exploratory in 99_deviations.md BEFORE submission.")
    out("  Tests NO hypothesis. No support criterion, no threshold, no predicted")
    out("  direction. Reported whatever it shows.")
    for lab, fn in (("E1  pep_T54_WT   (P2 = Ala53)", "explor_geom_T54_WT.csv"),
                    ("E2  pep_T54_A53T (P2 = Thr53)", "explor_geom_T54_A53T.csv")):
        rows = load(fn)
        c, n, u, fr = frac_competent(rows)
        s = spread(rows, "d_cat_SG_to_P1C")
        out(f"    {lab:<32} {c:>3}/{n:<4} f={fr:.3f}   "
            f"d_cat {s[0]:.2f} / {s[1]:.2f} / {s[2]:.2f}")
    out("    Permitted claim: the docked geometry of the two peptides was")
    out("    compared descriptively. NOT permitted: that A53T alters cathepsin B")
    out("    cleavage - nothing here measures cleavage - or that this bears on")
    out("    any pre-registered hypothesis.")

    # ----------------------------------------------------------- caveats ----
    out("\n[NOTES ON THE READOUT]")
    out("  - n = 200 water-refined models per run, uniform across all nine.")
    out("    The pre-registered value was 400; see 99_deviations.md.")
    out("  - d_ct is interpretable for pep_CT ONLY. The internal peptides'")
    out("    C-termini are truncation artefacts and their d_ct values, though")
    out("    present in the CSVs, are not reported or interpreted.")
    out("  - No p-value anywhere. unit_type = docking_model.")

    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    out(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
