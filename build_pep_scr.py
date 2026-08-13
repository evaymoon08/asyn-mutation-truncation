#!/usr/bin/env python3
"""
build_pep_scr.py  --  Build the pep_SCR scramble control by side-chain
replacement on the pep_A90 backbone.

RUN THIS WITH PYMOL, NOT WITH PLAIN PYTHON:

    /Applications/PyMOL.app/Contents/bin/pymol -cq build_pep_scr.py

WHY THIS IS A SCRIPT AND NOT AN INTERACTIVE SESSION
    pep_SCR is the one Phase H peptide that cannot be extracted from the
    ensemble, because its sequence does not occur in alpha-synuclein. It has to
    be built by mutating side chains onto a real backbone, and every choice made
    while doing that is a chance to tune the control. The pre-registration
    therefore fixes the method exactly (protocol H2.3b):

        backbone    pep_A90, residues 87-94, conformers c0001/c0217/c0433
        numbering   inherited 87-94, so pep_SCR's P1 is residue 90
        rotamer     MOST-PROBABLE, taken as offered - no manual selection
        refinement  NONE - no minimisation, no sculpting, no relaxation.
                    Mutated residues still acquire a backbone displacement of
                    ~0.1 A because the wizard superposes a rotamer template
                    rather than editing side chains in place. That is measured
                    and reported per conformer, not assumed away.
        order       N->C, residues 87 through 94, one session

    Running it as a script is what makes "taken as offered" true: nothing is
    displayed, so nothing can be inspected and reconsidered.

TARGET SEQUENCE
    Generated once from the pre-registered seed 20260804 by
    random.shuffle(list("SIAAATGF")). Result: GFSAATIA. Hard-coded below so this
    script cannot silently produce a different scramble.

    NOTE, disclosed in the pre-registration: the shuffle left residues 90, 91
    and 92 unchanged. Residues 90 and 91 are P1 and P1', the two residues
    declared active in the docking restraints. pep_SCR therefore tests FLANKING
    sequence dependence with the scissile bond held constant. It does not test
    scissile-bond identity, and must not be described as doing so.
"""

import os
import sys

from pymol import cmd

FIRST = 87
TARGET = "GFSAATIA"          # from seed 20260804; do not edit
SOURCE = "SIAAATGF"          # pep_A90, residues 87-94
CONFORMERS = ("c0001", "c0217", "c0433")

# Rotamer-template superposition displaces mutated-residue backbone atoms by
# ~0.1 A. A shift approaching this tolerance would mean something refined the
# structure, which the pre-registered method forbids.
BACKBONE_TOL = 0.30

THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
         "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
         "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
         "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


def build(conf, outdir):
    src = os.path.join(outdir, f"pep_A90_{conf}.pdb")
    out = os.path.join(outdir, f"pep_SCR_{conf}.pdb")
    if not os.path.isfile(src):
        sys.exit(f"ERROR: {src} not found. Build pep_A90 first (protocol H2.3).")

    cmd.reinitialize()
    cmd.load(src, "pep")

    got = "".join(r for r in seq1_list("pep"))
    if got != SOURCE:
        sys.exit(f"ERROR: {src} reads {got}, expected {SOURCE}. Wrong file?")

    cmd.wizard("mutagenesis")
    cmd.refresh_wizard()
    for offset, aa in enumerate(TARGET):
        resi = FIRST + offset
        if SOURCE[offset] == aa:
            continue                       # already correct; touch nothing
        cmd.get_wizard().set_mode(THREE[aa])
        cmd.get_wizard().do_select(f"/pep//A/{resi}")
        # No frame selection: frame 1 is the most-probable rotamer, taken as
        # offered. Selecting any other frame would be a manual choice.
        cmd.get_wizard().apply()
    cmd.set_wizard()

    cmd.save(out, "pep")
    return out


def backbone_shift(src, out):
    """
    Largest N/CA/C/O displacement between the donor backbone and the built
    peptide, in angstroms.

    WHY THIS IS MEASURED RATHER THAN ASSUMED. PyMOL's mutagenesis wizard does
    not edit side chains in place: it superposes a rotamer template onto the
    residue, and the superposition is not exact. Mutated residues therefore
    acquire a small backbone displacement even though no minimisation, sculpting
    or relaxation is performed. It is an artefact of template fitting, not a
    refinement step, but "the backbone did not move" would be false, so the
    number is measured and recorded instead of asserted.
    """
    import math

    def bb(p):
        d = {}
        for l in open(p):
            if l[:6] == "ATOM  " and l[12:16].strip() in ("N", "CA", "C", "O"):
                d[(int(l[22:26]), l[12:16].strip())] = tuple(
                    float(l[i:i + 8]) for i in (30, 38, 46))
        return d

    a, b = bb(src), bb(out)
    return max((math.dist(a[k], b[k]) for k in a if k in b), default=0.0)


def seq1_list(obj):
    """One-letter sequence of an object, in residue-number order."""
    seen = {}
    cmd.iterate(f"{obj} and name CA and polymer",
                "seen[int(resi)] = resn", space={"seen": seen})
    one = {v: k for k, v in THREE.items()}
    return [one.get(seen[i], "X") for i in sorted(seen)]


def main():
    # NOTE: under PyMOL, __file__ points into PyMOL's own package directory,
    # not at this script. Resolve from the working directory instead, and check
    # it, so the script cannot silently write somewhere unexpected - the same
    # class of trap as the PyMOL absolute-save-path warning in protocol H2.3.
    outdir = os.path.join(os.getcwd(), "05_docking", "structures")
    if not os.path.isdir(outdir):
        sys.exit(f"ERROR: {outdir} does not exist.\n"
                 "Run this from the project root:\n"
                 "  cd /Users/evamoon/Desktop/asyn_project && "
                 "/Applications/PyMOL.app/Contents/bin/pymol -cq build_pep_scr.py")
    print(f"pep_SCR target sequence: {TARGET}   (seed 20260804, pre-registered)")
    print(f"backbone donor: pep_A90 ({SOURCE}), residues {FIRST}-{FIRST + 7}")
    print(f"positions mutated: "
          f"{[FIRST + i for i, (a, b) in enumerate(zip(SOURCE, TARGET)) if a != b]}")
    print(f"positions left untouched: "
          f"{[FIRST + i for i, (a, b) in enumerate(zip(SOURCE, TARGET)) if a == b]}"
          "   <- includes P1 (90) and P1' (91)\n")

    ok = True
    for conf in CONFORMERS:
        out = build(conf, outdir)
        src = os.path.join(outdir, f"pep_A90_{conf}.pdb")
        cmd.reinitialize()
        cmd.load(out, "chk")
        got = "".join(seq1_list("chk"))
        n_ca = cmd.count_atoms("chk and name CA and polymer")
        shift = backbone_shift(src, out)
        # Template superposition gives ~0.1 A. Anything near half an angstrom
        # means something refined the structure, which the method forbids.
        good = (got == TARGET and n_ca == 8 and shift < BACKBONE_TOL)
        ok &= good
        print(f"  {os.path.basename(out):<22} seq={got}  CA={n_ca}  "
              f"max backbone shift={shift:.3f} A  "
              f"{'OK' if good else '** FAIL **'}")

    print()
    if ok:
        print("ALL THREE BUILT AND VERIFIED.")
        print(f"Backbone shifts are below {BACKBONE_TOL} A and arise from rotamer-template")
        print("superposition, not from refinement. Record them, the PyMOL version and")
        print("these filenames in 99_logbook.md.")
    else:
        print("FAILED - do not proceed. Do not hand-edit the output; fix the cause.")
    # Do not call sys.exit(0) here: PyMOL surfaces SystemExit as a traceback even
    # on success, which makes a clean run look like a crash.
    if not ok:
        sys.exit(1)


main()
