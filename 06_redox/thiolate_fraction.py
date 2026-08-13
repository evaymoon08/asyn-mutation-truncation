#!/usr/bin/env python3
"""
thiolate_fraction.py -- Phase J / J1: what fraction of catalytic Cys29 is
thiolate at lysosomal and cytosolic pH.

    python3 06_redox/thiolate_fraction.py                  # uses 06_redox/CTSB_wt.pka
    python3 06_redox/thiolate_fraction.py --pka 3.4        # supply a value by hand
    python3 06_redox/thiolate_fraction.py --csv out.csv

WHAT THIS COMPUTES AND WHY
    The species that reacts with oxidants is the THIOLATE, not the thiol. H6
    predicts Cys29 is predominantly thiolate at BOTH pH 5.0 and pH 7.4 - i.e.
    lysosomal acidity does NOT protect the catalytic cysteine - and therefore
    that a pro-oxidant nanoceria (NP1) and a cathepsin B payload (NP2) are
    antagonistic at the point of co-delivery rather than orthogonal.

        f_thiolate = 1 / (1 + 10^(pKa - pH))          Henderson-Hasselbalch

    Pre-registered support criterion (04_analysis/PREREGISTRATION_NP.md):
    H6 is supported if the predicted thiolate fraction exceeds 90 % at BOTH pH
    values, using BOTH the PROPKA prediction AND the literature pKa. Both are
    required; agreement between them is the point.

WHY BOTH VALUES, ALWAYS
    PROPKA is an empirical predictor and is known to be unreliable precisely for
    catalytic residues with strongly perturbed pKa values, because those shifts
    arise from the electrostatic environment it approximates. Reporting the
    prediction alone would rest the conclusion on the weakest link. Reporting
    both, and showing the conclusion holds either way, is what makes it robust.

No third-party dependencies. Pure standard library.
"""

import argparse
import csv
import os
import re
import sys

PKA_FILE = "06_redox/CTSB_wt.pka"
HPP_FILE = "06_redox/hpp/0.15_80_10_pH5.0_CTSB_wt.pkout"
# Papain-family catalytic cysteine, reviewed range ~2.5-3.5 (PLoS ONE 6:e27197).
PKA_LITERATURE = 3.0
PKA_LIT_RANGE = (2.5, 3.5)
PH_VALUES = (5.0, 7.4)
CYS = 29
HIS_CAT = 199        # catalytic general acid/base; the Cys29 ion-pair partner
THRESHOLD = 0.90          # pre-registered: >90 % at both pH values


def fraction(pka, ph):
    return 1.0 / (1.0 + 10 ** (pka - ph))


def parse_summary(path, resname, resnum):
    """pKa for one residue from the PROPKA SUMMARY block."""
    if not os.path.isfile(path):
        return None
    inside = False
    for line in open(path):
        if "SUMMARY OF THIS PREDICTION" in line:
            inside = True
            continue
        if inside:
            p = line.split()
            if len(p) >= 4 and p[0] == resname and p[1] == str(resnum):
                try:
                    return float(p[3])
                except ValueError:
                    return None
            if line.strip().startswith("-" * 10):
                break
    return None


def ion_pair_check(pka_cys, pka_his, ph):
    """
    Is the catalytic machinery viable under PROPKA's own assignment?

    Papain-family catalysis requires a thiolate nucleophile AND a protonated
    histidine general acid, simultaneously. This computes both fractions from
    PROPKA's own numbers and multiplies them. It is not an argument about which
    pKa is nicer; it asks whether the predicted enzyme could work at all.
    """
    f_thiolate = fraction(pka_cys, ph)
    f_his_prot = 1.0 - fraction(pka_his, ph)      # protonated fraction
    return f_thiolate, f_his_prot, f_thiolate * f_his_prot


def parse_hpp(path, resnum):
    """
    pK_(1/2) for one residue from an H++ .pkout file.

    NUMBERING TRAP, and it is a real one. H++ writes DIFFERENT numbering in
    different output files. The .sites file is RENUMBERED with the 48-49
    maturation gap closed (our residue r >= 50 becomes r - 2, so His199 appears
    as 197 and Cys240 as 238), while .pkout and .summ keep the ORIGINAL
    numbering. This function reads .pkout and therefore uses our numbers
    directly - but never read a residue number out of .sites and use it here.

    Columns are: Residue, pKint, pK_(1/2). Values H++ could not bracket are
    written as ">12.000000" and are returned as None rather than parsed as 12.
    """
    if not os.path.isfile(path):
        return None
    for line in open(path):
        p = line.split()
        if len(p) >= 3 and "-" in p[0]:
            name, _, num = p[0].partition("-")
            if num == str(resnum) and name.upper().startswith(
                    ("CYS", "HIS", "HID", "HIE", "HIP")):
                try:
                    return float(p[2])
                except ValueError:
                    return None          # ">12.000000" and similar
    return None


def parse_propka(path):
    """Pull the Cys29 pKa out of a PROPKA .pka summary block."""
    if not os.path.isfile(path):
        return None
    txt = open(path).read()
    m = re.search(r"^\s*CYS\s+%d\s+\w?\s+([-\d.]+)" % CYS, txt, re.M)
    if m:
        return float(m.group(1))
    # fall back to the SUMMARY section layout
    for line in txt.splitlines():
        p = line.split()
        if len(p) >= 4 and p[0] == "CYS" and p[1] == str(CYS):
            try:
                return float(p[3])
            except ValueError:
                continue
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pka", type=float,
                    help="Cys29 pKa to use instead of reading the .pka file")
    ap.add_argument("--pka-file", default=PKA_FILE)
    ap.add_argument("--csv", default="06_redox/thiolate_fraction.csv")
    args = ap.parse_args()

    predicted = args.pka if args.pka is not None else parse_propka(args.pka_file)

    print("PHASE J / J1 - thiolate fraction of catalytic Cys29")
    print("  f = 1 / (1 + 10^(pKa - pH))\n")

    hpp = parse_hpp(HPP_FILE, CYS)
    sources = [("literature", PKA_LITERATURE)]
    if predicted is not None:
        sources.append(("PROPKA", predicted))
    if hpp is not None:
        sources.append(("H++", hpp))

    rows = []
    print(f"  {'source':<12} {'pKa':>6} {'pH':>6} {'thiolate %':>12}  {'>90%?':>6}")
    ok = True
    for label, pka in sources:
        for ph in PH_VALUES:
            f = fraction(pka, ph)
            passes = f > THRESHOLD
            ok &= passes
            rows.append({"source": label, "pKa": pka, "pH": ph,
                         "thiolate_fraction": round(f, 6),
                         "thiolate_percent": round(f * 100, 4),
                         "exceeds_90pct": passes})
            print(f"  {label:<12} {pka:>6.2f} {ph:>6.1f} {f*100:>11.4f}%  "
                  f"{'yes' if passes else 'NO':>6}")

    # Robustness across the whole reported literature range.
    print(f"\n  robustness across the reported literature range "
          f"{PKA_LIT_RANGE[0]}-{PKA_LIT_RANGE[1]}:")
    worst = None
    for pka in (PKA_LIT_RANGE[0], PKA_LIT_RANGE[1]):
        for ph in PH_VALUES:
            f = fraction(pka, ph)
            if worst is None or f < worst[2]:
                worst = (pka, ph, f)
    print(f"    least-thiolate corner: pKa {worst[0]}, pH {worst[1]} "
          f"-> {worst[2]*100:.4f}%")
    # The pKa at which the criterion would fail at the more acidic pH.
    breakeven = min(PH_VALUES) - 1.0        # f = 0.9 exactly when pKa = pH - 1
    print(f"    the >90 % criterion fails at pH {min(PH_VALUES)} only if "
          f"pKa rises above {breakeven:.1f}")

    # ---- internal-consistency check, applied identically to each predictor --
    for tool, pk_cys, pk_his in (
            ("PROPKA", predicted, parse_summary(args.pka_file, "HIS", HIS_CAT)),
            ("H++", hpp, parse_hpp(HPP_FILE, HIS_CAT))):
        if pk_cys is None or pk_his is None:
            continue
        print(f"\n  IS {tool}'S OWN ASSIGNMENT CATALYTICALLY VIABLE?")
        print(f"    {tool} gives Cys{CYS} pKa {pk_cys:.2f} and "
              f"His{HIS_CAT} pKa {pk_his:.2f}.")
        print(f"    Papain-family catalysis needs a thiolate AND a protonated")
        print(f"    histidine at the same time.")
        print(f"      {'pH':>5} {'Cys thiolate':>14} {'His protonated':>16} "
              f"{'both':>12}")
        for ph in PH_VALUES:
            ft, fh, both = ion_pair_check(pk_cys, pk_his, ph)
            print(f"      {ph:>5.1f} {ft*100:>13.4f}% {fh*100:>15.4f}% "
                  f"{both*100:>11.6f}%")

    his_pred = parse_summary(args.pka_file, "HIS", HIS_CAT)
    if False:
        print(f"    (unused)")
        print(f"    Papain-family catalysis needs a thiolate AND a protonated")
        print(f"    histidine at the same time.")
        print(f"      {'pH':>5} {'Cys thiolate':>14} {'His protonated':>16} "
              f"{'both':>12}")
        for ph in PH_VALUES:
            ft, fh, both = ion_pair_check(predicted, his_pred, ph)
            print(f"      {ph:>5.1f} {ft*100:>13.4f}% {fh*100:>15.4f}% "
                  f"{both*100:>11.6f}%")
        print("    Under PROPKA's assignment the ion pair is essentially never")
        print("    formed, i.e. the enzyme would be catalytically dead at its own")
        print("    pH optimum. Cathepsin B is a demonstrably active protease at")
        print("    lysosomal pH, so this assignment is falsified by the enzyme's")
        print("    known activity - not by preference for the literature value.")
        print(f"    Note also that His{HIS_CAT} does NOT appear among PROPKA's")
        print(f"    listed determinants for Cys{CYS}: the ion pair was never")
        print("    modelled, which is the documented failure mode.")

    print("\n  VERDICT")
    if predicted is None:
        print("    INCOMPLETE - no PROPKA value yet. H6 requires BOTH the")
        print(f"    prediction and the literature pKa. Produce {args.pka_file}")
        print("    (see the header of this script) and re-run.")
    elif ok:
        print("    H6 SUPPORTED. Thiolate fraction exceeds 90 % at both pH")
        print("    values, on both the PROPKA prediction and the literature pKa.")
        print("    Cys29 is essentially fully thiolate at lysosomal pH: the")
        print("    catalytic cysteine is NOT protected by lysosomal acidity.")
    else:
        print("    H6 NOT SUPPORTED on at least one pKa/pH combination. Report")
        print("    as-is; do not select the favourable source.")

    print("\n  TRAP, from the protocol: PROPKA is an empirical predictor and is")
    print("  unreliable for catalytic residues with strongly perturbed pKa.")
    print("  Report BOTH values and state that the conclusion does not depend on")
    print("  which is taken. Do NOT compute a Nernst potential from aqueous")
    print("  Ce(IV)/Ce(III) data - see protocol J4.")

    if rows:
        os.makedirs("06_redox", exist_ok=True)
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\nwrote {args.csv}")

    sys.exit(0 if (predicted is not None and ok) else 1)


if __name__ == "__main__":
    main()
