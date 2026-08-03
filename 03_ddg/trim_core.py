#!/usr/bin/env python3
"""
trim_core.py - restrict 2N0A to its ordered fibril core before FoldX.

WHY THIS EXISTS (protocol 6.1 is wrong about this file).

Protocol 6.1 states that no commonly used alpha-syn fibril entry resolves past
residue ~97, and that FoldX would therefore compute Delta-Delta-G on an identical
atom set before and after truncation. Its CHECK expects `first 38 ... last 97`.

2N0A as deposited does NOT behave that way. Every one of its ten chains carries
coordinates for all 140 residues, and there are no REMARK 465 missing-residue
records. The CHECK returns `first 1 ... last 140`.

What IS true, and what the literature statement actually refers to, is that only
38-97 is structurally DEFINED. The entry's own SHEET records cover 38-55, 61-66,
70-78, 81-83 and 88-97 - nothing outside 38-97. The residues outside that range
have coordinates but no restraints behind them: measured on the deposited file,
the minimum distance from residues 104-140 of chain A to chain B is 18.9 A, while
the core packs at 1.8 A. The tail is splayed away from the fibril, not part of it.

The consequence is the opposite of what 6.1 assumed, and more dangerous. FoldX
would NOT be blind to a truncation of this structure - it would see a different
atom set and return a different number, derived from coordinates that carry no
experimental information. A blind readout returns nothing; this one would return
a plausible-looking artefact.

6.1's CONCLUSION still holds - fibril Delta-Delta-G is a mutation-only readout -
but for this reason rather than the stated one.

WHAT THIS SCRIPT DOES
    Keeps ATOM records for residues 38-97 in every chain, discarding the
    unrestrained regions, so the energy FoldX computes rests only on coordinates
    the experiment determined.

LIMITATION TO STATE: trimming creates artificial chain termini at residues 38 and
97 in every chain, which FoldX treats as charged. Because the A53T and WT models
are built from the SAME trimmed structure, this cancels in the difference; it
would not cancel in an absolute stability figure.

Usage:  python3 trim_core.py [--lo 38] [--hi 97] [--inp 2N0A.pdb] [--out 2N0A_core.pdb]
"""
import argparse
import collections


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo", type=int, default=38)
    ap.add_argument("--hi", type=int, default=97)
    ap.add_argument("--inp", default="2N0A.pdb")
    ap.add_argument("--out", default="2N0A_core.pdb")
    args = ap.parse_args()

    kept = collections.defaultdict(set)
    dropped = 0
    with open(args.inp) as fh, open(args.out, "w") as out:
        last_chain = None
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                try:
                    resi = int(line[22:26])
                except ValueError:
                    continue
                chain = line[21]
                if args.lo <= resi <= args.hi:
                    if last_chain is not None and chain != last_chain:
                        out.write("TER\n")
                    out.write(line)
                    kept[chain].add(resi)
                    last_chain = chain
                else:
                    dropped += 1
        out.write("TER\nEND\n")

    print(f"wrote {args.out}")
    print(f"  chains kept: {''.join(sorted(kept))}")
    for ch in sorted(kept):
        r = sorted(kept[ch])
        print(f"    chain {ch}: {len(r)} residues, {r[0]}-{r[-1]}")
    print(f"  atoms dropped (outside {args.lo}-{args.hi}): {dropped}")

    n = {len(v) for v in kept.values()}
    if len(n) != 1:
        raise SystemExit(f"Chains have unequal residue counts: {n}. Stop and inspect.")
    expected = args.hi - args.lo + 1
    if n.pop() != expected:
        raise SystemExit(f"Expected {expected} residues per chain. Stop and inspect.")
    print(f"  all chains have exactly {expected} residues - OK")


if __name__ == "__main__":
    main()
