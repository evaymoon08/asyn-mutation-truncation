#!/usr/bin/env python3
"""
build_1119.py - build the 1-119 truncated pair for the 5.6 sensitivity check.

Deletes residues 120-140 from the SAME full-length FoldX-repaired constructs used
throughout, by the same procedure as 3.6. This matters: the 1-119 constructs must
differ from the 1-103 constructs only in where the chain was cut, so that the
sensitivity check tests the cut site and nothing else.

Uses PyMOL, matching 3.6. PyMOL's save drops the SYN1 segment identifiers the PED
conformers carried, exactly as it did for the 1-103 sets - so both truncated sets
carry the same processing, which is the point.

Usage:
    python3 build_1119.py
    python3 build_1119.py --pymol /path/to/pymol --limit 2
"""
import argparse
import glob
import os
import subprocess
import sys

CUT = 119                      # keep 1..CUT, delete CUT+1..140
SOURCES = ["WT_full", "A53T_full"]
PYMOL_DEFAULT = "/Applications/PyMOL.app/Contents/bin/pymol"


def ca_count(path):
    n = 0
    for line in open(path):
        if line.startswith("ATOM") and line[12:16] == " CA ":
            n += 1
    return n


def res53(path):
    for line in open(path):
        if line.startswith("ATOM") and line[12:16] == " CA " and int(line[22:26]) == 53:
            return line[17:20]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pymol", default=PYMOL_DEFAULT)
    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()

    if not os.access(args.pymol, os.X_OK):
        sys.exit(f"PyMOL not executable at {args.pymol}")

    made, bad = 0, []
    for src in SOURCES:
        dst = src.replace("_full", f"_1-{CUT}")
        os.makedirs(f"01_constructs/{dst}", exist_ok=True)
        files = sorted(glob.glob(f"01_constructs/{src}/*.pdb"))
        if not files:
            sys.exit(f"No PDBs in 01_constructs/{src}")
        if args.limit:
            files = files[:args.limit]
        print(f"=== {src} -> {dst} ({len(files)} files) ===")
        for f in files:
            b = os.path.basename(f)
            out = f"01_constructs/{dst}/{b.replace('_full_', f'_1-{CUT}_')}"
            # absolute path in save: PyMOL otherwise writes to the home directory
            proc = subprocess.run(
                [args.pymol, "-cq", f, "-d",
                 f"remove resi {CUT+1}-140; save {os.path.abspath(out)}"],
                capture_output=True, text=True)
            if not os.path.exists(out):
                bad.append(f"{out}: not written. stderr: {proc.stderr[-200:]}")
                continue
            n = ca_count(out)
            r = res53(out)
            expect_r = "ALA" if dst.startswith("WT") else "THR"
            if n != CUT:
                bad.append(f"{out}: {n} CA atoms, expected {CUT}")
            elif r != expect_r:
                bad.append(f"{out}: residue 53 is {r}, expected {expect_r}")
            else:
                made += 1
        print(f"  {made} file(s) written and verified so far")

    print(f"\n=== summary ===")
    for s in SOURCES:
        d = s.replace("_full", f"_1-{CUT}")
        print(f"  01_constructs/{d}: {len(glob.glob(f'01_constructs/{d}/*.pdb'))} files")
    if bad:
        print(f"\n{len(bad)} PROBLEM(S):")
        for b in bad[:10]:
            print("  ", b)
        sys.exit(1)
    print(f"\nAll files have exactly {CUT} CA atoms and the correct residue 53.")

    # one-to-one pairing across all six construct sets
    sets = ["WT_full", "A53T_full", "WT_1-103", "A53T_1-103",
            f"WT_1-{CUT}", f"A53T_1-{CUT}"]
    ids = {}
    for s in sets:
        ids[s] = {os.path.basename(p)[:-4].split("_")[-1]
                  for p in glob.glob(f"01_constructs/{s}/*.pdb")}
    base = ids["WT_full"]
    ok = all(ids[s] == base for s in sets)
    print(f"conformer IDs one-to-one across all {len(sets)} sets: {ok}")
    if not ok:
        for s in sets:
            if ids[s] != base:
                print(f"  MISMATCH {s}: {sorted(base ^ ids[s])[:5]}")
        sys.exit(1)


if __name__ == "__main__":
    main()
