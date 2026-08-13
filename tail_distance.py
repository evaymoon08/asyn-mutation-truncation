#!/usr/bin/env python3
"""
tail_distance.py - how close is the C-terminal tail to the primary window?

DESCRIPTIVE DIAGNOSTIC. Not part of the pre-registered Phase C analysis. It
computes no contrast between constructs and tests no hypothesis. Its purpose is
to convert an inference into a measurement.

THE INFERENCE. In Phase C the truncation effect on the pre-registered primary
readout (A3D mean over residues 45-95) came out at essentially zero, and for
8 of 24 conformers the 45-95 profile was byte-identical between WT_full and
WT_1-103. The proposed explanation is mechanical rather than biological: A3D
modulates a residue's score only by neighbours within its aggregation radius
(10 A, confirmed from the server's own config.ini), and in most conformers the
C-terminal tail is simply not that close to residues 45-95.

THE MEASUREMENT. For each conformer, the minimum heavy-atom distance from the
tail (residues 104-140) to the primary window (residues 45-95), plus the number
of window residues that have ANY tail atom within the radius. If the A3D-derived
inference is right, conformers with identical A3D profiles should be exactly the
ones with zero window residues in contact range.

That last cross-check is the point of the script: it tests the explanation
rather than assuming it.

Usage:
    python3 tail_distance.py
    python3 tail_distance.py --radius 10 --limit 3     # quick smoke test
"""
import argparse
import csv
import collections
import glob
import math
import os

TAIL = (104, 140)
WINDOW = (45, 95)
SRC = "01_constructs/WT_full"
OUT_SUMMARY = "04_analysis/tail_distance_summary.csv"
OUT_PERRES = "04_analysis/tail_distance_perres.csv"


def read_heavy_atoms(path):
    """{residue_number: [(x, y, z), ...]} for heavy atoms only."""
    res = collections.defaultdict(list)
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        name = line[12:16].strip()
        element = line[76:78].strip()
        # Hydrogens may be named ' H  ', 'HB2', or '1HB'. Prefer the element
        # column when present; fall back to the name.
        if element:
            if element == "H":
                continue
        elif name.lstrip("0123456789").startswith("H"):
            continue
        try:
            resi = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        res[resi].append(xyz)
    return res


def min_distance(a_atoms, b_atoms):
    """Minimum Euclidean distance between two lists of coordinates."""
    best = math.inf
    for ax, ay, az in a_atoms:
        for bx, by, bz in b_atoms:
            d2 = (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2
            if d2 < best:
                best = d2
    return math.sqrt(best) if best is not math.inf else math.nan


def a3d_identical_conformers():
    """Conformers whose 45-95 A3D profile is unchanged by truncation.

    Returns None if the A3D tables are not present, so the script still runs
    as a pure geometry measurement.
    """
    try:
        def load(c):
            d = collections.defaultdict(dict)
            for r in csv.DictReader(open(f"02_predictions/A3D_{c}.csv")):
                d[r["construct"].split("_")[-1]][int(r["residue"])] = float(r["score"])
            return d
        full, trunc = load("WT_full"), load("WT_1-103")
    except FileNotFoundError:
        return None
    lo, hi = WINDOW
    return {c for c in full
            if [full[c][i] for i in range(lo, hi + 1)]
            == [trunc[c][i] for i in range(lo, hi + 1)]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", type=float, default=10.0,
                    help="A3D aggregation radius in Angstrom (default 10, "
                         "the value the server reported for these jobs)")
    ap.add_argument("--limit", type=int, default=None,
                    help="only process the first N conformers (smoke test)")
    args = ap.parse_args()

    files = sorted(glob.glob(f"{SRC}/*.pdb"))
    if not files:
        raise SystemExit(f"No PDB files in {SRC}")
    if args.limit:
        files = files[:args.limit]
    identical = a3d_identical_conformers()
    if identical is None:
        print("  (A3D tables not found - running as geometry only, no cross-check)")

    os.makedirs("04_analysis", exist_ok=True)
    summary, perres = [], []
    lo_w, hi_w = WINDOW
    lo_t, hi_t = TAIL

    for path in files:
        conf = os.path.basename(path)[:-4].split("_")[-1]
        res = read_heavy_atoms(path)
        tail_atoms = [xyz for i in range(lo_t, hi_t + 1) for xyz in res.get(i, [])]
        if not tail_atoms:
            raise SystemExit(f"{path}: no atoms in residues {lo_t}-{hi_t}. "
                             f"Is this a full-length construct?")
        dists = {}
        for i in range(lo_w, hi_w + 1):
            if not res.get(i):
                raise SystemExit(f"{path}: residue {i} missing.")
            dists[i] = min_distance(res[i], tail_atoms)
            perres.append({"conformer": conf, "residue": i,
                           "min_dist_to_tail": f"{dists[i]:.3f}"})
        n_contact = sum(1 for d in dists.values() if d <= args.radius)
        row = {"conformer": conf,
               "min_dist_tail_to_window": f"{min(dists.values()):.3f}",
               "median_dist": f"{sorted(dists.values())[len(dists)//2]:.3f}",
               "n_window_residues_within_radius": n_contact,
               "n_window_residues": len(dists)}
        if identical is not None:
            row["a3d_profile_identical"] = conf in identical
        summary.append(row)
        print(f"  {conf}: min {min(dists.values()):6.2f} A   "
              f"{n_contact:2}/{len(dists)} window residues within {args.radius:.0f} A"
              + (f"   A3D-identical={conf in identical}" if identical else ""))

    with open(OUT_SUMMARY, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]))
        w.writeheader(); w.writerows(summary)
    with open(OUT_PERRES, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["conformer", "residue", "min_dist_to_tail"])
        w.writeheader(); w.writerows(perres)

    mins = [float(r["min_dist_tail_to_window"]) for r in summary]
    contacts = [r["n_window_residues_within_radius"] for r in summary]
    print(f"\n=== summary over {len(summary)} conformers ===")
    print(f"  min tail-to-window distance: median {sorted(mins)[len(mins)//2]:.2f} A, "
          f"range [{min(mins):.2f}, {max(mins):.2f}]")
    print(f"  conformers with ZERO window residues within {args.radius:.0f} A: "
          f"{sum(1 for c in contacts if c == 0)}/{len(contacts)}")
    print(f"  window residues in contact range: median {sorted(contacts)[len(contacts)//2]}, "
          f"range [{min(contacts)}, {max(contacts)}]")

    if identical is not None:
        print("\n=== cross-check: does zero contact predict an identical A3D profile? ===")
        tab = collections.Counter()
        for r in summary:
            tab[(r["n_window_residues_within_radius"] == 0,
                 r["a3d_profile_identical"])] += 1
        print(f"  no contact AND A3D identical : {tab[(True, True)]}")
        print(f"  no contact BUT A3D differs   : {tab[(True, False)]}")
        print(f"  contact BUT A3D identical    : {tab[(False, True)]}")
        print(f"  contact AND A3D differs      : {tab[(False, False)]}")
        agree = tab[(True, True)] + tab[(False, False)]
        print(f"  agreement: {agree}/{len(summary)}")
        print("\n  If agreement is high, the near-zero truncation effect on the")
        print("  primary readout is explained by tail-window geometry, not by an")
        print("  absence of biological effect. Report it as such.")

    print(f"\nWrote {OUT_SUMMARY}")
    print(f"Wrote {OUT_PERRES}")
    print("\nNOTE: descriptive diagnostic, NOT part of the pre-registered analysis.")


if __name__ == "__main__":
    main()
