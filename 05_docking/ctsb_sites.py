#!/usr/bin/env python3
"""
ctsb_sites.py -- Derive the complete cathepsin B cleavage-site list for
alpha-synuclein from McGlinchey & Lee, PNAS 112:9322 (2015), SI Appendix.

WHY THIS SCRIPT EXISTS
    The PNAS main text names G14/V15 and A90/A91 as CtsB sites, as EXAMPLES
    ("e.g."). Protocol addendum Appendix D item 1 requires the COMPLETE list
    before Phase H peptide selection can be called final. The complete list is
    only in the SI Appendix, as tables of observed fragment masses - not as a
    list of sites. This script converts the one into the other, by script rather
    than by eye, so the derivation is auditable.

METHOD
    A fragment spanning residues a-b implies a cut at (a-1)/a when a > 1, and a
    cut at b/(b+1) when b < 140. Intact protein (1-140) implies no cut.

WHAT IS AND IS NOT COUNTED
    ONLY panels using PURIFIED HUMAN CtsB are counted:
        Table S6A  CtsB + alpha-synm, 0.15 uM, 20 h, pH 5, 37 C
        Table S7   CtsB + alpha-synm, 0.15 uM, 15 / 30 / 60 min
    CtsL and CtsD panels are held separately, for contrast only. Lysosomal
    EXTRACT panels (Tables S1, S4, S5, S9) are EXCLUDED entirely: an extract
    digest cannot attribute a cut to any one protease, which is the whole reason
    the purified-enzyme panels exist.

LIMITATION, WHICH MUST BE STATED WHEREVER THIS LIST IS USED
    These are sites IMPLIED BY OBSERVED FRAGMENT TERMINI in one in vitro digest.
    A fragment boundary is not proof of a single cleavage event: sequential cuts
    and exopeptidase trimming produce the same termini. Treat this as the set of
    bonds CtsB is reported to cleave under these conditions, not as a validated
    kinetic site list.

USAGE
    python3 ctsb_sites.py
    python3 ctsb_sites.py --csv ctsb_sites.csv
"""

import argparse
import csv

SEQ = ("MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVH"
       "GVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQL"
       "GKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA")

# Aim 1's primary readout window. A cut i/i+1 is "inside" when 45 <= i <= 94,
# i.e. both flanking residues lie in 45-95.
PRIMARY = (45, 95)

# --- Purified human CtsB -------------------------------------------------
FRAGMENTS_CTSB = {
    "S6A_20h": [(97, 114), (27, 43), (100, 114), (102, 114), (115, 126),
                (27, 36), (91, 96)],
    "S7_15min": [(1, 140), (15, 140), (1, 90), (15, 90), (1, 73), (1, 62),
                 (1, 60), (91, 140), (1, 54), (15, 62), (15, 60), (1, 36),
                 (1, 34), (15, 34)],
    "S7_30min": [(65, 140), (15, 73), (91, 140), (15, 60), (15, 54), (15, 51),
                 (15, 50), (39, 73), (1, 34), (8, 34), (39, 60), (15, 34),
                 (97, 114), (1, 7)],
    "S7_60min": [(15, 90), (1, 62), (1, 60), (15, 73), (91, 140), (1, 54),
                 (1, 51), (1, 50), (39, 90), (15, 60), (15, 54), (15, 51),
                 (1, 36), (15, 50), (1, 34), (8, 34), (39, 60), (15, 34),
                 (1, 7)],
}

# --- Purified human CtsB on FIBRILS, Table S13. --------------------------
# A DIFFERENT SUBSTRATE STATE, kept separate and never pooled with the monomer
# panels above. alpha-synf = preformed fibrils, same enzyme, same conditions.
FRAGMENTS_CTSB_FIBRIL = {
    "S13_20h": [(1, 140), (15, 140), (15, 122), (15, 114), (20, 114),
                (21, 114), (133, 140), (115, 122)],
}

# --- Purified human CtsL, Tables S6B (monomer) and S12 (fibril). Contrast. -
FRAGMENTS_CTSL = {
    "S6B_20h": [(104, 126), (18, 41), (18, 39), (28, 41), (115, 126),
                (115, 125), (104, 114), (84, 96), (101, 108), (135, 140),
                (90, 96), (1, 5), (92, 96)],
}
FRAGMENTS_CTSL_FIBRIL = {
    "S12_20h": [(18, 114), (28, 114), (115, 122), (135, 140), (1, 5)],
}

# Peptides built for Phase H: label -> (first, last, P1 or None)
PEPTIDES = [("pep_G14", 11, 18, 14), ("pep_A90", 87, 94, 90),
            ("pep_N103", 100, 107, 103), ("pep_CT", 133, 140, None)]


def res(i):
    return SEQ[i - 1]


def sites_from(panels):
    """{cut_position: set(panel names)} where cut_position i means bond i/i+1."""
    found = {}
    for panel, frags in panels.items():
        for a, b in frags:
            if a > 1:
                found.setdefault(a - 1, set()).add(panel)
            if b < len(SEQ):
                found.setdefault(b, set()).add(panel)
    return found


def label(i):
    return f"{res(i)}{i}/{res(i + 1)}{i + 1}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", help="write the per-site table here")
    args = ap.parse_args()

    assert len(SEQ) == 140, "alpha-syn must be 140 aa"
    assert res(53) == "A", "residue 53 must be Ala (the A53T position)"
    assert res(14) == "G" and res(15) == "V", "G14/V15 landmark"
    assert res(90) == "A" and res(91) == "A", "A90/A91 landmark"

    ctsb = sites_from(FRAGMENTS_CTSB)
    ctsl = sites_from(FRAGMENTS_CTSL)
    ctsb_f = sites_from(FRAGMENTS_CTSB_FIBRIL)
    ctsl_f = sites_from(FRAGMENTS_CTSL_FIBRIL)
    lo, hi = PRIMARY
    inside = [i for i in sorted(ctsb) if lo <= i <= hi - 1]
    inside_f = [i for i in sorted(ctsb_f) if lo <= i <= hi - 1]

    rows = []
    print(f"{'site':<12} {'P2':>5} {'P1':>5} {'P1prime':>8}  {'in 45-95':>9}  panels")
    print("-" * 62)
    for i in sorted(ctsb):
        rows.append({
            "site": label(i), "cut_after_residue": i,
            "P2": f"{res(i - 1)}{i - 1}" if i > 1 else "",
            "P1": f"{res(i)}{i}", "P1_prime": f"{res(i + 1)}{i + 1}",
            "inside_45_95": i in inside,
            "n_panels": len(ctsb[i]),
            "panels": ";".join(sorted(ctsb[i])),
            "also_ctsL": i in ctsl,
        })
        print(f"{label(i):<12} {rows[-1]['P2']:>5} {rows[-1]['P1']:>5} "
              f"{rows[-1]['P1_prime']:>8}  {'YES' if i in inside else '-':>9}  "
              f"{len(ctsb[i])}")

    print(f"\nCtsB sites implied: {len(ctsb)}")
    print(f"Inside the {lo}-{hi} primary readout window: {len(inside)}")
    print("  " + "  ".join(label(i) for i in inside))

    print("\nCONTROL CHECKS")
    print(f"  N103/E104 a CtsB site? {103 in ctsb}   a CtsL site? {103 in ctsl}")
    print(f"  E114/D115 a CtsB site? {114 in ctsb}   a CtsL site? {114 in ctsl}")
    print("\n  CtsB sites falling INSIDE each Phase H peptide:")
    for name, first, last, p1 in PEPTIDES:
        hits = sorted(i for i in ctsb if first <= i < last)
        extra = [i for i in hits if i != p1]
        note = ("  <-- NOT CtsB-inert: " + ", ".join(label(i) for i in extra)) if extra else ""
        print(f"    {name:<9} ({first}-{last}): "
              f"{', '.join(label(i) for i in hits) or 'none'}{note}")

    print(f"\n  A53 is P2 of {label(54)}: {54 in ctsb}"
          "   (the residue mutated in Aim 1 sits in CtsB's S2 pocket)")

    # ---------------------------------------------------------------- fibril
    # The same enzyme on preformed fibrils cuts a DIFFERENT set of bonds.
    # Never pool these with the monomer sites: substrate state is the variable.
    print("\n" + "=" * 62)
    print("SAME ENZYME, FIBRIL SUBSTRATE (Table S13) - reported separately")
    print("=" * 62)
    print("  CtsB on fibrils: " + "  ".join(label(i) for i in sorted(ctsb_f)))
    print(f"  inside {lo}-{hi}: "
          + ("  ".join(label(i) for i in inside_f) if inside_f else "NONE"))
    print(f"\n  monomer-only sites: {len(set(ctsb) - set(ctsb_f))}"
          f"   fibril-only: {len(set(ctsb_f) - set(ctsb))}"
          f"   shared: {sorted(label(i) for i in set(ctsb) & set(ctsb_f))}")
    print(f"  A90/A91 cleaved on fibrils? {90 in ctsb_f}")
    print(f"  N122/E123 a CtsB site?  monomer {122 in ctsb}   fibril {122 in ctsb_f}")
    print(f"  E114/D115 a CtsB site?  monomer {114 in ctsb}   fibril {114 in ctsb_f}"
          f"   (CtsL: monomer {114 in ctsl}, fibril {114 in ctsl_f})")

    for name, first, last, p1 in (("pep_N122", 119, 126, 122),):
        hits = sorted(i for i in (set(ctsb) | set(ctsb_f)) if first <= i < last)
        print(f"\n  {name} ({first}-{last}) against monomer AND fibril sites: "
              f"{', '.join(label(i) for i in hits) or 'none'}")

    if args.csv:
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()
