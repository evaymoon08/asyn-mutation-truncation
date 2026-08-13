#!/usr/bin/env python3
"""
make_ensembles.py -- Pack each peptide's three conformers into one multi-MODEL
PDB for upload as HADDOCK "Molecule 2".

    python3 05_docking/make_ensembles.py

WHY THIS IS NEEDED
    Protocol H2.3 commits to three starting conformers per peptide, because
    HADDOCK's protein-peptide protocol expects an ensemble rather than a single
    rigid ligand. The web server takes that ensemble as ONE file containing
    several MODEL / ENDMDL blocks - not as three separate uploads, and not as
    three separate runs. Uploading a single conformer would quietly reduce the
    sampling to one starting geometry and break the pre-registered design.

WHAT IT CHECKS BEFORE WRITING
    Every model in a HADDOCK ensemble must contain the same atoms in the same
    order; the server matches them by position. This script refuses to write an
    ensemble whose members disagree, rather than producing a file that fails
    obscurely on the server hours later.

OUTPUT
    05_docking/ensembles/<label>_ens3.pdb   for each peptide

No third-party dependencies. Pure standard library.
"""

import os
import sys

SRC = "05_docking/structures"
OUT = "05_docking/ensembles"
CONFORMERS = ("c0001", "c0217", "c0433")
LABELS = ("pep_G14", "pep_A90", "pep_N103", "pep_CT", "pep_SCR",
          "pep_T54_WT", "pep_T54_A53T")


def atoms_of(path):
    return [l.rstrip("\n") for l in open(path) if l[:6] == "ATOM  "]


def signature(lines):
    """(resseq, atom name) in file order - what the server matches on."""
    return tuple((int(l[22:26]), l[12:16].strip()) for l in lines)


def main():
    if not os.path.isdir(SRC):
        sys.exit(f"ERROR: {SRC} not found. Run from the project root.")
    os.makedirs(OUT, exist_ok=True)

    failed = []
    for label in LABELS:
        paths = [f"{SRC}/{label}_{c}.pdb" for c in CONFORMERS]
        missing = [p for p in paths if not os.path.isfile(p)]
        if missing:
            print(f"  SKIP {label}: not built yet "
                  f"({', '.join(os.path.basename(m) for m in missing)})")
            failed.append(label)
            continue

        models = [atoms_of(p) for p in paths]
        sigs = {signature(m) for m in models}
        if len(sigs) != 1:
            print(f"  FAIL {label}: conformers do not share an atom list; "
                  "HADDOCK matches ensemble members by position")
            failed.append(label)
            continue

        out = f"{OUT}/{label}_ens3.pdb"
        with open(out, "w") as fh:
            fh.write(f"REMARK   1 {label} starting ensemble for HADDOCK\n")
            fh.write(f"REMARK   1 {len(models)} conformers: "
                     f"{', '.join(CONFORMERS)}\n")
            fh.write("REMARK   1 Built by make_ensembles.py; "
                     "protocol H2.3 (3 conformers per peptide)\n")
            for i, m in enumerate(models, start=1):
                fh.write(f"MODEL     {i:>4}\n")
                fh.write("\n".join(m) + "\n")
                fh.write("ENDMDL\n")
            fh.write("END\n")

        n_models = sum(1 for l in open(out) if l[:5] == "MODEL")
        n_end = sum(1 for l in open(out) if l[:6] == "ENDMDL")
        ok = n_models == len(CONFORMERS) == n_end
        print(f"  {'OK  ' if ok else 'FAIL'} {os.path.basename(out):<24} "
              f"{n_models} models, {len(models[0])} atoms each")
        if not ok:
            failed.append(label)

    print()
    if failed:
        print(f"NOT READY: {', '.join(failed)}")
        print("Build the missing peptides first (protocol H2.3 and H7.1).")
        sys.exit(1)
    print(f"All {len(LABELS)} ensembles written to {OUT}/")
    print("Upload these as HADDOCK Molecule 2 - NOT the single-conformer files.")


if __name__ == "__main__":
    main()
