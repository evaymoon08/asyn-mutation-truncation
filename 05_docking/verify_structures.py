#!/usr/bin/env python3
"""
verify_structures.py -- Gate check on every Phase H input structure.

Run from the project root, immediately before filling section 7 of the NP
pre-registration:

    python3 05_docking/verify_structures.py

WHY A GATE AND NOT A GLANCE
    Section 7 freezes a SHA-256 of every file in 05_docking/structures/. Once
    that manifest is hashed and deposited it cannot be corrected without an
    amendment, so the moment before hashing is the last one at which a wrong
    file is cheap to fix. This script checks every structure against what the
    protocol says it should be, and exits non-zero if anything is off.

    It checks identity, not plausibility: sequence, residue range, CA count,
    terminal carboxylate, and - for the enzyme - chain composition, the
    catalytic landmarks, absence of heteroatoms, and the one-atom C29A
    difference. Nothing here re-derives science; it re-derives that the files
    on disk are the files the pre-registration is about to claim they are.

No third-party dependencies. Pure standard library.
"""

import glob
import os
import sys

D = "05_docking/structures"

# label -> (first residue, one-letter sequence, expects OXT)
PEPTIDES = {
    "pep_G14":      (11,  "AKEGVVAA", False),
    "pep_A90":      (87,  "SIAAATGF", False),
    "pep_N103":     (100, "LGKNEEGA", False),
    "pep_CT":       (133, "YQDYEPEA", True),
    "pep_SCR":      (87,  "GFSAATIA", False),
    "pep_T54_WT":   (51,  "GVATVAEK", False),
    "pep_T54_A53T": (51,  "GVTTVAEK", False),
}
CONFORMERS = ("c0001", "c0217", "c0433")

LANDMARKS = [("A", 22, "ASP"), ("A", 23, "GLN"), ("A", 29, "CYS"),
             ("B", 110, "HIS"), ("B", 111, "HIS"), ("B", 116, "ARG"),
             ("B", 199, "HIS"), ("B", 219, "ASN"), ("B", 221, "TRP"),
             ("B", 224, "ASP"), ("B", 245, "GLU")]

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V"}

fails = []


def check(ok, msg):
    print(f"  [{'PASS' if ok else 'FAIL'}] {msg}")
    if not ok:
        fails.append(msg)
    return ok


def cas(path):
    """[(chain, resseq, resname)] for CA atoms, file order."""
    out = []
    for l in open(path):
        if l[:6] == "ATOM  " and l[12:16] == " CA " and l[16] in (" ", "A"):
            out.append((l[21], int(l[22:26]), l[17:20].strip()))
    return out


def main():
    if not os.path.isdir(D):
        sys.exit(f"ERROR: {D} not found. Run from the project root.")

    print("PEPTIDES")
    for label, (first, seq, wants_oxt) in PEPTIDES.items():
        for c in CONFORMERS:
            p = f"{D}/{label}_{c}.pdb"
            name = os.path.basename(p)
            if not os.path.isfile(p):
                check(False, f"{name} exists")
                continue
            ca = cas(p)
            got = "".join(THREE_TO_ONE.get(r, "X") for _, _, r in ca)
            nums = [n for _, n, _ in ca]
            oxt = sum(1 for l in open(p) if l[:6] == "ATOM  " and l[12:16].strip() == "OXT")
            ok = (len(ca) == 8 and got == seq
                  and nums == list(range(first, first + 8))
                  and (oxt > 0) == wants_oxt)
            check(ok, f"{name}: 8 CA, {seq}, {first}-{first + 7}, "
                      f"OXT{'>0' if wants_oxt else '=0'} "
                      f"(got {len(ca)} CA, {got}, "
                      f"{nums[0] if nums else '?'}-{nums[-1] if nums else '?'}, OXT={oxt})")

    print("\nENZYME")
    wt, mut = f"{D}/CTSB_wt.pdb", f"{D}/CTSB_C29A.pdb"
    have = all(os.path.isfile(p) for p in (wt, mut))
    for p in (wt, mut):
        check(os.path.isfile(p), f"{os.path.basename(p)} exists")
    # Gate on THESE files existing, not on the global failure count: a missing
    # peptide elsewhere must not silently skip the enzyme checks.
    if have:
        wt_atoms = [l for l in open(wt) if l[:6] == "ATOM  "]
        mut_atoms = [l for l in open(mut) if l[:6] == "ATOM  "]
        chains = sorted({l[21] for l in wt_atoms})
        check(chains == ["A", "B"], f"CTSB_wt chains are A+B (got {chains})")
        check(not any(l[:6] == "HETATM" for l in open(wt)),
              "CTSB_wt has no HETATM records")
        check(sum(1 for l in open(wt) if l[:3] == "TER") == 2,
              "CTSB_wt has two TER records")
        table = {(ch, n): r for ch, n, r in cas(wt)}
        for ch, n, expect in LANDMARKS:
            check(table.get((ch, n)) == expect,
                  f"CTSB_wt {ch}{n} is {expect} (got {table.get((ch, n))})")
        check(len(wt_atoms) - len(mut_atoms) == 1,
              f"C29A differs by exactly one atom "
              f"({len(wt_atoms)} vs {len(mut_atoms)})")
        m29 = {(ch, n): r for ch, n, r in cas(mut)}
        check(m29.get(("A", 29)) == "ALA",
              f"C29A residue 29 is ALA (got {m29.get(('A', 29))})")
        check(not any(l[12:16].strip() == "SG" and l[21] == "A"
                      and int(l[22:26]) == 29 for l in mut_atoms),
              "C29A has no SG at residue 29")

    print("\nMANIFEST")
    pdbs = sorted(glob.glob(f"{D}/*.pdb"))
    expected = 3 + len(PEPTIDES) * len(CONFORMERS)   # 1CSB + wt + C29A + peptides
    check(len(pdbs) == expected,
          f"{expected} PDB files in {D} (found {len(pdbs)})")
    stray = [os.path.basename(p) for p in pdbs
             if not (os.path.basename(p) in ("1CSB.pdb", "CTSB_wt.pdb", "CTSB_C29A.pdb")
                     or any(os.path.basename(p).startswith(k + "_") for k in PEPTIDES))]
    check(not stray, f"no unexpected files that would enter the manifest: {stray}")

    print()
    if fails:
        print(f"{len(fails)} CHECK(S) FAILED - do not hash section 7 yet.")
        sys.exit(1)
    print("ALL STRUCTURES VERIFIED. Safe to emit the section 7 manifest.")


if __name__ == "__main__":
    main()
