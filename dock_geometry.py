#!/usr/bin/env python3
"""
dock_geometry.py  --  Catalytic-geometry readout for HADDOCK CTSB / alpha-syn models.

WHY THIS SCRIPT EXISTS
    HADDOCK score alone does not tell you whether a docked complex is
    CATALYTICALLY MEANINGFUL. A model can score well and still bury the
    peptide nowhere near the nucleophile. This script converts each model
    into two pre-registered geometric quantities:

      d_cat : Cys29 SG  ->  carbonyl carbon (atom "C") of the P1 residue.
              This is the bond that must form. In a Michaelis complex the
              sulfur sits within van der Waals contact of that carbon.
              UNDEFINED for the C29A control, which has no SG - see d_cat_cb.

      d_cat_cb : residue-29 CB  ->  the same P1 carbonyl carbon. CYS and ALA
              share the CB atom, so this distance exists in BOTH the wild type
              and the C29A catalytic-null control, and is the readout on which
              run 5 is compared against run 2. It measures PLACEMENT, not
              chemistry, and deliberately carries no threshold: it is reported
              as a distribution (min / median / max), never as a fraction.

      d_ct  : nearest occluding-loop histidine nitrogen (His110 / His111,
              atoms ND1 and NE2)  ->  nearest carboxylate oxygen of the
              peptide C-terminus (atoms OXT and O of the last residue).
              This is the exopeptidase (dipeptidyl carboxypeptidase)
              anchor described by Musil et al. 1991. It is only
              interpretable for peptides whose C-terminus is free.

    Both thresholds below are REPORTING CONVENTIONS, not physics. They are
    fixed here so that model selection is reproducible rather than a
    judgement call made after seeing the results. Every raw distance is
    printed, so any reader can reclassify.

USAGE
    python3 dock_geometry.py --models "haddock_out/*.pdb" --p1 121
    python3 dock_geometry.py --models cluster1.pdb --p1 121 --csv geom.csv

    --p1 is the alpha-syn residue number CONTRIBUTING THE CARBONYL to the
    scissile bond, i.e. the residue N-terminal to the cut. For the cut
    written "G14/V15", P1 is 14.

No third-party dependencies. Pure standard library.
"""

import argparse
import csv
import glob
import math
import os
import sys

# Pre-registered classification thresholds, in angstroms.
D_CAT_COMPETENT = 4.0    # at or below: attack-competent
D_CAT_NEAR      = 6.0    # at or below: near-attack, not competent
D_CT_ANCHORED   = 4.0    # at or below: C-terminus anchored by occluding loop

CAT_CYS_RESSEQ  = 29
OCCL_RESSEQ     = (110, 111)
HIS_N_ATOMS     = ("ND1", "NE2")
CTERM_O_ATOMS   = ("OXT", "O")

# Residue 29 is CYS in the wild type and ALA in the C29A catalytic-null control.
# Both must be recognised, or run 5 cannot be measured at all.
RES29_NAMES     = ("CYS", "ALA")

# The light chain is identified by Gln23 plus residue 29, both verified by
# prep_ctsb.py. It does NOT depend on the SG atom, because C29A has none.
#
# Gln23 is the landmark rather than Asp22 deliberately: glutamine has no
# titratable side chain and is never renamed, whereas a protonated aspartate
# becomes ASH (AMBER) or ASPP (CHARMM), which would break identification at
# exactly the acidic pH most of the run matrix uses.
#
# No alpha-syn peptide in Phase H spans residues 23-29 (the peptides are 11-18,
# 87-94, 100-107 and 133-140), so this signature cannot be met by a peptide.
LIGHT_SIGNATURE = ((23, "GLN"),)

# Histidine protonation states are the variable in the H5 pH contrast, and force
# fields rename histidine to encode them. A three-character PDB resname field
# truncates the CHARMM four-character names (HISD/HISE -> "HIS"), so this set
# only needs the three-character variants: CHARMM HSD/HSE/HSP and AMBER
# HID/HIE/HIP. Without this, runs 6 and 7 would silently measure nothing.
HIS_RESNAMES    = ("HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP")


def read_atoms(path):
    """Return list of dicts for ATOM records of the first model only."""
    atoms = []
    with open(path) as fh:
        for line in fh:
            if line[:6] == "ENDMDL":
                break
            if line[:6] != "ATOM  ":
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            try:
                atoms.append({
                    "name":    line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain":   line[21],
                    "resseq":  int(line[22:26]),
                    "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                })
            except ValueError:
                continue
    return atoms


def dist(a, b):
    return math.sqrt(sum((i - j) ** 2 for i, j in zip(a, b)))


def identify_chains(atoms, p1):
    """
    Work out which chain is the enzyme light chain, which the heavy chain,
    and which the peptide. HADDOCK may relabel chains, so nothing is assumed.

    light  : carries the Asp22 / Gln23 / residue-29 signature. Residue 29 may be
             CYS (wild type) or ALA (the C29A control), and the SG atom is NOT
             required - C29A has none, and requiring it made run 5 unmeasurable.
    heavy  : contains a histidine at both 110 and 111, under any protonation-
             state naming
    peptide: contains residue p1 and is neither of the above
    """
    by_chain = {}
    for a in atoms:
        by_chain.setdefault(a["chain"], []).append(a)

    light = heavy = pep = None
    for ch, ats in by_chain.items():
        res = {}
        for a in ats:
            res.setdefault(a["resseq"], a["resname"])
        is_light = (res.get(CAT_CYS_RESSEQ) in RES29_NAMES
                    and all(res.get(n) == rn for n, rn in LIGHT_SIGNATURE))
        his_hits = {n for n in OCCL_RESSEQ if res.get(n) in HIS_RESNAMES}
        if is_light and light is None:
            light = ch
        if his_hits == set(OCCL_RESSEQ) and heavy is None:
            heavy = ch
    for ch, ats in by_chain.items():
        if ch in (light, heavy):
            continue
        if any(a["resseq"] == p1 for a in ats):
            pep = ch
            break
    return light, heavy, pep, sorted(by_chain)


def measure(atoms, light, heavy, pep, p1):
    """
    Return (d_cat, d_cat_cb, d_ct, cterm_resseq, res29_name); any element is
    None where undefined.

    d_cat is the pre-registered primary readout and is defined only when a
    catalytic SG exists. In the C29A control it is undefined BY CONSTRUCTION,
    not merely unmeasured: there is no sulfur, so there is no bond to form.

    d_cat_cb (residue-29 CB -> P1 carbonyl carbon) exists in both the wild type
    and C29A, because CYS and ALA share the CB atom. It is the readout on which
    run 5 is compared against run 2, and it measures PLACEMENT, not chemistry.
    It carries no threshold and is reported as a distribution only - see the
    Aims 2 and 4 pre-registration, section 2.
    """
    res29 = next((a["resname"] for a in atoms
                  if a["chain"] == light and a["resseq"] == CAT_CYS_RESSEQ), None)
    sg = next((a["xyz"] for a in atoms
               if a["chain"] == light and a["resseq"] == CAT_CYS_RESSEQ
               and a["name"] == "SG"), None)
    cb = next((a["xyz"] for a in atoms
               if a["chain"] == light and a["resseq"] == CAT_CYS_RESSEQ
               and a["name"] == "CB"), None)
    p1c = next((a["xyz"] for a in atoms
                if a["chain"] == pep and a["resseq"] == p1
                and a["name"] == "C"), None)
    d_cat = dist(sg, p1c) if (sg and p1c) else None
    d_cat_cb = dist(cb, p1c) if (cb and p1c) else None

    pep_res = [a["resseq"] for a in atoms if a["chain"] == pep]
    cterm = max(pep_res) if pep_res else None
    his_n = [a["xyz"] for a in atoms
             if a["chain"] == heavy and a["resseq"] in OCCL_RESSEQ
             and a["name"] in HIS_N_ATOMS]
    ct_o = [a["xyz"] for a in atoms
            if a["chain"] == pep and a["resseq"] == cterm
            and a["name"] in CTERM_O_ATOMS]
    d_ct = min((dist(h, o) for h in his_n for o in ct_o), default=None)
    return d_cat, d_cat_cb, d_ct, cterm, res29


def classify(d_cat):
    if d_cat is None:
        return "undefined"
    if d_cat <= D_CAT_COMPETENT:
        return "attack-competent"
    if d_cat <= D_CAT_NEAR:
        return "near-attack"
    return "not-engaged"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True,
                    help="a PDB path or a quoted glob, e.g. 'out/*.pdb'")
    ap.add_argument("--p1", type=int, required=True,
                    help="alpha-syn residue donating the scissile carbonyl")
    ap.add_argument("--csv", default="dock_geometry.csv")
    ap.add_argument("--label", default="", help="construct/run label for the CSV")
    args = ap.parse_args()

    paths = sorted(glob.glob(args.models)) if any(c in args.models for c in "*?[") \
        else [args.models]
    paths = [p for p in paths if os.path.isfile(p)]
    if not paths:
        sys.exit(f"ERROR: no files matched {args.models!r}. "
                 "Quote the glob so the shell does not expand it.")

    rows, warned = [], set()
    for p in paths:
        atoms = read_atoms(p)
        if not atoms:
            print(f"  SKIP {os.path.basename(p)}: no ATOM records")
            continue
        light, heavy, pep, all_ch = identify_chains(atoms, args.p1)
        missing = [n for n, v in (("light", light), ("heavy", heavy), ("peptide", pep))
                   if v is None]
        if missing:
            key = tuple(missing)
            if key not in warned:
                print(f"  WARN {os.path.basename(p)}: could not identify "
                      f"{', '.join(missing)} chain; chains present {all_ch}")
                warned.add(key)
            continue
        d_cat, d_cat_cb, d_ct, cterm, res29 = measure(
            atoms, light, heavy, pep, args.p1)
        rows.append({
            "model": os.path.basename(p),
            "label": args.label,
            "chain_light": light, "chain_heavy": heavy, "chain_peptide": pep,
            "enzyme_res29": res29,
            "p1_residue": args.p1,
            "peptide_cterm_residue": cterm,
            "d_cat_SG_to_P1C": None if d_cat is None else round(d_cat, 2),
            "d_cat_cb_CB29_to_P1C": None if d_cat_cb is None else round(d_cat_cb, 2),
            "d_ct_His110_111_to_Cterm": None if d_ct is None else round(d_ct, 2),
            "class": classify(d_cat),
            "cterm_anchored": (d_ct is not None and d_ct <= D_CT_ANCHORED),
        })

    if not rows:
        sys.exit("ERROR: no model could be measured. Check --p1 and chain labelling.")

    with open(args.csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    n = len(rows)
    comp = sum(r["class"] == "attack-competent" for r in rows)
    near = sum(r["class"] == "near-attack" for r in rows)
    notn = sum(r["class"] == "not-engaged" for r in rows)
    undef = sum(r["class"] == "undefined" for r in rows)
    anch = sum(bool(r["cterm_anchored"]) for r in rows)
    res29s = sorted({r["enzyme_res29"] for r in rows if r["enzyme_res29"]})

    def spread(key):
        v = [r[key] for r in rows if r[key] is not None]
        if not v:
            return None
        s = sorted(v)
        med = s[len(s) // 2] if len(s) % 2 else (s[len(s)//2 - 1] + s[len(s)//2]) / 2
        return min(s), med, max(s)

    print()
    print(f"models measured        {n}")
    print(f"enzyme residue 29      {'/'.join(res29s) if res29s else 'UNKNOWN'}")
    print(f"attack-competent       {comp}/{n}  (d_cat <= {D_CAT_COMPETENT} A)")
    print(f"near-attack            {near}/{n}  ({D_CAT_COMPETENT} < d_cat <= {D_CAT_NEAR} A)")
    print(f"not engaged            {notn}/{n}  (d_cat > {D_CAT_NEAR} A)")
    # Undefined is counted SEPARATELY and never folded into "not engaged".
    # A model whose d_cat could not be measured is a measurement failure, not a
    # negative result, and reporting it as one would inflate the H4 denominators
    # with fake negatives.
    print(f"undefined              {undef}/{n}  (d_cat not measurable)")
    print(f"C-terminus anchored    {anch}/{n}  (d_ct <= {D_CT_ANCHORED} A)")

    sd = spread("d_cat_SG_to_P1C")
    if sd:
        print(f"d_cat     min {sd[0]:.2f}   median {sd[1]:.2f}   max {sd[2]:.2f}  A")
    sb = spread("d_cat_cb_CB29_to_P1C")
    if sb:
        print(f"d_cat_cb  min {sb[0]:.2f}   median {sb[1]:.2f}   max {sb[2]:.2f}  A")

    if undef == n and res29s == ["ALA"]:
        print()
        print("NOTE: residue 29 is ALA in every model, so this is the C29A "
              "catalytic-null control.")
        print("      d_cat is undefined BY CONSTRUCTION - there is no SG, so "
              "there is no bond to form.")
        print("      That is the expected result for run 5, not a failure. Read "
              "this run on d_cat_cb")
        print("      above, compared against the wild-type run for the same "
              "peptide. d_cat_cb measures")
        print("      PLACEMENT ONLY and carries no catalytic meaning.")
    elif undef:
        print()
        print(f"WARNING: {undef}/{n} models have no measurable d_cat. Check that "
              "--p1 names the residue")
        print("         donating the scissile carbonyl and that its C atom is "
              "present. Do NOT report")
        print("         these as 'not engaged'.")

    print(f"\nwrote {args.csv}")
    print("Report these counts as fractions. Do NOT attach a p-value: "
          "HADDOCK models from one run are not independent replicates.")


if __name__ == "__main__":
    main()
