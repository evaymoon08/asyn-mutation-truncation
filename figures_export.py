#!/usr/bin/env python3
"""
figures_export.py - emit Prism-ready tables for the protocol 9.1 figure plan.

Each output is shaped for ONE Prism table type, so it can be pasted straight in
without reshaping. Column headers say what they are; Prism uses the first row as
dataset names.

    fig1_A3D_WT_profile.csv        XY, X=residue 1-140, 24 replicate subcolumns
    fig2_difference_profiles.csv   XY, X=residue 1-103, 2 datasets x 24 subcolumns
    fig3_A4D_pH_curves.csv         XY, X=pH 4.0-9.0,   4 datasets x 8 subcolumns
    fig4_paired_contrasts.csv      Column, 5 columns x 24 values
    fig5_fibril_ddG.csv            Column, 2 columns x 5 values

A NOTE THAT BELONGS IN EVERY LEGEND (9.2): the spread across conformers is
alpha-synuclein's CONFORMATIONAL HETEROGENEITY, not measurement error. Prism will
happily label it "SD" or "SEM"; the legend must say what it actually is. Never
plot SEM here - it implies a sampling model this design does not have. And no
error bar of any kind on TANGO, CamSol or net charge: those are single
deterministic values.

Usage:  python3 figures_export.py
"""
import csv
import collections
import os
import statistics

OUTDIR = "04_analysis/figures"
SHARED = (1, 103)
PRIMARY = (45, 95)
N_CHAINS = 10
CONSTRUCTS = ["WT_full", "A53T_full", "WT_1-103", "A53T_1-103"]


def load_a3d(construct):
    """{conformer: {residue: score}} from an A3D per-residue table."""
    d = collections.defaultdict(dict)
    path = f"02_predictions/A3D_{construct}.csv"
    for r in csv.DictReader(open(path)):
        d[r["construct"].split("_")[-1]][int(r["residue"])] = float(r["score"])
    return d


def load_a4d(construct):
    """{conformer: {pH: {residue: score}}} from an A4D per-residue table."""
    d = collections.defaultdict(lambda: collections.defaultdict(dict))
    path = f"02_predictions/A4D_perres_{construct}.csv"
    for r in csv.DictReader(open(path)):
        d[r["conformer"]][float(r["pH"])][int(r["residue"])] = float(r["score"])
    return d


def window_mean(scores, lo, hi):
    return statistics.mean(scores[i] for i in range(lo, hi + 1))


def write(name, header, rows):
    path = os.path.join(OUTDIR, name)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(f"  wrote {path}  ({len(rows)} rows x {len(header)} cols)")


def fig1():
    """WT full-length per-residue A3D profile, all 24 conformers as replicates."""
    d = load_a3d("WT_full")
    confs = sorted(d)
    header = ["residue"] + [f"WT_full_{c}" for c in confs]
    rows = [[r] + [f"{d[c][r]:.4f}" for c in confs] for r in range(1, 141)]
    write("fig1_A3D_WT_profile.csv", header, rows)
    return confs


def fig2():
    """Per-residue difference profiles, over the shared window only.

    Mutation difference : A53T_full - WT_full
    Truncation difference: WT_1-103 - WT_full
    Both restricted to 1-103, because a cross-construct comparison outside the
    shared window is exactly what 5.2 forbids.
    """
    wf, mf, wt = load_a3d("WT_full"), load_a3d("A53T_full"), load_a3d("WT_1-103")
    confs = sorted(set(wf) & set(mf) & set(wt))
    lo, hi = SHARED
    header = (["residue"]
              + [f"mutation_A53T_minus_WT_{c}" for c in confs]
              + [f"truncation_1-103_minus_full_{c}" for c in confs])
    rows = []
    for r in range(lo, hi + 1):
        rows.append([r]
                    + [f"{mf[c][r] - wf[c][r]:.4f}" for c in confs]
                    + [f"{wt[c][r] - wf[c][r]:.4f}" for c in confs])
    write("fig2_difference_profiles.csv", header, rows)


def fig3():
    """A4D shared-window mean over the primary window, across the full pH grid."""
    data = {c: load_a4d(c) for c in CONSTRUCTS}
    confs = sorted(set.intersection(*(set(d) for d in data.values())))
    phs = sorted({ph for d in data.values() for c in d for ph in d[c]})
    lo, hi = PRIMARY
    header = ["pH"] + [f"{c}_{k}" for c in CONSTRUCTS for k in confs]
    rows = []
    for ph in phs:
        row = [f"{ph:.1f}"]
        for c in CONSTRUCTS:
            for k in confs:
                row.append(f"{window_mean(data[c][k][ph], lo, hi):.4f}")
        rows.append(row)
    write("fig3_A4D_pH_curves.csv", header, rows)
    print(f"      pH grid: {phs}")
    print(f"      pre-registered comparison points: 5.0 and 7.5")
    print(f"      measured windows to annotate: WT 3.6-5.6, 1-103 5.6-8.0")


def fig4():
    """Paired per-conformer contrasts - the headline figure (9.1).

    Plot the DISTRIBUTION, never four bars with error bars: bars would
    misrepresent conformers as replicates, which 8.1 forbids.
    """
    path = "04_analysis/contrasts_A3D.csv"
    if not os.path.exists(path):
        print(f"  skipped fig4: {path} not found")
        return
    rows_in = list(csv.DictReader(open(path)))
    cols = [("D_full", "mutation_full_length"),
            ("D_trunc", "mutation_truncated"),
            ("T_WT", "truncation_WT"),
            ("T_A53T", "truncation_A53T"),
            ("I", "INTERACTION")]
    header = [name for _, name in cols]
    rows = [[f"{float(r[k]):.6f}" for k, _ in cols] for r in rows_in]
    write("fig4_paired_contrasts.csv", header, rows)


def fig5():
    """Fibril Delta-Delta-G per protofilament subunit, 5 stochastic runs.

    The ONLY place in this study where an SD is licensed: 8.1 permits mean +/- SD
    for stochastic repeats of one calculation, described as such.
    """
    def runs(path):
        out = []
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            if len(f) > 3 and f[0].startswith("2N0A") and f[0].endswith(".pdb"):
                out.append(float(f[1]) / N_CHAINS)
        return out
    core = "03_ddg/Dif_2N0A_core_Repair.fxout"
    untrim = "03_ddg/untrimmed/Dif_2N0A_Repair.fxout"
    if not os.path.exists(core):
        print(f"  skipped fig5: {core} not found")
        return
    a = runs(core)
    b = runs(untrim) if os.path.exists(untrim) else []
    header = ["trimmed_core_38-97", "untrimmed_1-140"]
    n = max(len(a), len(b))
    rows = [[f"{a[i]:.4f}" if i < len(a) else "",
             f"{b[i]:.4f}" if i < len(b) else ""] for i in range(n)]
    write("fig5_fibril_ddG.csv", header, rows)
    if a:
        print(f"      trimmed  mean {statistics.mean(a):+.4f}  "
              f"SD {statistics.stdev(a):.4f} kcal/mol per chain")
    if b:
        print(f"      untrimmed mean {statistics.mean(b):+.4f}  "
              f"SD {statistics.stdev(b):.4f} kcal/mol per chain")
    print("      Title MUST say mutation-only (6.4). Show the resolved core 38-97")
    print("      and mark 104-140 as unresolved.")


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    print("Figure 1 - WT per-residue A3D profile")
    confs = fig1()
    print(f"      {len(confs)} conformers; mark shared window 1-103 and readout 45-95")
    print("Figure 2 - per-residue difference profiles")
    fig2()
    print("Figure 3 - A4D pH curves")
    fig3()
    print("Figure 4 - paired per-conformer contrasts (headline)")
    fig4()
    print("Figure 5 - fibril Delta-Delta-G")
    fig5()
    print("\nLEGEND REQUIREMENTS (9.2)")
    print("  - report n in every legend (24 conformers; 8 for A4D; 5 runs for ddG)")
    print("  - spread across conformers = conformational heterogeneity, NOT error")
    print("  - never plot SEM; never put an error bar on TANGO/CamSol/net charge")


if __name__ == "__main__":
    main()
