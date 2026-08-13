#!/usr/bin/env python3
"""
figures_publication.py - publication panels for Aim 2.

    python3 figures_publication.py

WHY THIS EXISTS SEPARATELY FROM figures_np.py
    figures_np.py emits the raw per-model tables and diagnostic previews. Those
    are the audit trail and they stay. But a scatter of 800 points is a data
    dump, not a figure: the reader cannot extract "44/200 versus 0/200" from a
    cloud of dots, and the numbers ended up as annotations rather than as the
    visual itself. These panels each carry ONE message, encoded in the geometry.

    No statistics are added. Every panel is descriptive: counts, fractions and
    an empirical distribution function. No test, no p-value, no confidence
    interval - models within a run are not independent and, as panel B2 shows,
    collapse onto three starting conformers.

THE KEY IDEA IN PANEL B1
    The pre-registered readout is "fraction of models with d_cat <= 4.0 A". An
    empirical cumulative distribution function plots exactly that quantity as a
    function of the cutoff, so the reported fraction is READ OFF the curve where
    it crosses 4.0 A. The figure stops being a picture of the data and becomes a
    picture of the analysis - while assuming nothing about the distribution.
"""

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = "05_docking"
OUT = "07_manuscript/figures"
THRESH = 4.0
MARGIN = 0.20

PEPTIDES = [
    ("pep_G14",  "geom_wt_G14.csv",  "CtsB site",            "#08519c"),
    ("pep_A90",  "geom_wt_A90.csv",  "CtsB site, NAC core",  "#6baed6"),
    ("pep_N103", "geom_wt_N103.csv", "control, CtsL/AEP",    "#a50f15"),
    ("pep_SCR",  "geom_wt_SCR.csv",  "control, scramble",    "#fd8d3c"),
]
CONFORMERS = ("c0001", "c0217", "c0433")


def load(name):
    return list(csv.DictReader(open(f"{D}/{name}")))


def dcat(rows):
    return sorted(float(r["d_cat_SG_to_P1C"]) for r in rows
                  if r["class"] != "undefined")


def frac(rows):
    m = [r for r in rows if r["class"] != "undefined"]
    return sum(1 for r in m if r["class"] == "attack-competent") / len(m), len(m)


# ------------------------------------------------------------- panel B1 -----
def panel_b1(ax):
    """ECDF: the pre-registered fraction is where each curve crosses 4.0 A."""
    for lab, fn, role, c in PEPTIDES:
        rows = load(fn)
        v = dcat(rows)
        y = [(i + 1) / len(v) for i in range(len(v))]
        ax.step([0] + v, [0] + y, where="post", color=c, lw=2,
                label=f"{lab}  ({role})")
        f, n = frac(rows)
        ax.plot([THRESH], [f], "o", color=c, ms=7, zorder=5,
                markeredgecolor="white", markeredgewidth=1.2)
        if f > 0:
            ax.annotate(f"{f:.3f}", (THRESH, f), textcoords="offset points",
                        xytext=(9, -1), fontsize=8, color=c, weight="bold")
    ax.axvline(THRESH, color="k", lw=1, ls="--")
    ax.text(THRESH + .25, .93, "attack-competent\nthreshold 4.0 Å\n"
            "(pre-registered convention)", fontsize=6.8, va="top")
    ax.set_xlabel("d$_{cat}$  Cys29 SG → P1 carbonyl C  (Å)")
    ax.set_ylabel("cumulative fraction of models")
    ax.set_xlim(2, 20); ax.set_ylim(0, 1.02)
    ax.legend(loc="lower right", fontsize=7, frameon=False)
    ax.set_title("B   Attack geometry: the reported fraction is where each\n"
                 "     curve crosses the threshold", loc="left", fontsize=9,
                 weight="bold")
    for sp in ("right", "top"):
        ax.spines[sp].set_visible(False)


# ------------------------------------------------------------- panel B2 -----
def panel_b2(ax):
    """The H4 verdict in one view: two sites, two controls, the 0.20 margin."""
    xs, fs, cs, labs = [], [], [], []
    for i, (lab, fn, role, c) in enumerate(PEPTIDES):
        f, n = frac(load(fn))
        xs.append(i); fs.append(f); cs.append(c); labs.append(lab)
    hi_ctrl = max(fs[2], fs[3])
    ax.axhspan(hi_ctrl, hi_ctrl + MARGIN, color="#d9d9d9", alpha=.6, lw=0)
    ax.axhline(hi_ctrl, color="#737373", lw=.9)
    ax.axhline(hi_ctrl + MARGIN, color="#737373", lw=.9, ls="--")
    ax.text(3.42, hi_ctrl + MARGIN + .012,
            f"pre-registered margin\n(best control + {MARGIN:.2f})",
            fontsize=6.8, ha="right")
    for x, f, c, lab in zip(xs, fs, cs, labs):
        ax.plot([x, x], [0, f], color=c, lw=2.5, solid_capstyle="butt")
        ax.plot([x], [f], "o", color=c, ms=11, markeredgecolor="white",
                markeredgewidth=1.5, zorder=5)
        ax.annotate(f"{f:.3f}", (x, f), textcoords="offset points",
                    xytext=(0, 13), ha="center", fontsize=8.5, weight="bold",
                    color=c)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{l}\n{r}" for (l, _, r, _) in PEPTIDES], fontsize=7)
    ax.set_ylabel("attack-competent fraction  $f$")
    ax.set_ylim(0, .34); ax.set_xlim(-.5, 3.5)
    ax.set_title("C   H4 verdict: neither CtsB site clears the margin",
                 loc="left", fontsize=9, weight="bold")
    for sp in ("right", "top"):
        ax.spines[sp].set_visible(False)


# ------------------------------------------------------------- panel B3 -----
def panel_b3(ax):
    """The table, as a figure: competent fraction per peptide x conformer."""
    import figures_np as fnp
    runs = {"pep_G14": "run1", "pep_A90": "run2",
            "pep_N103": "run3", "pep_SCR": "run4"}
    grid, ns = [], []
    for lab, fn, _, _ in PEPTIDES:
        rows = {r["model"]: r for r in load(fn)}
        asg = fnp.assign_conformers(runs[lab], lab)
        row, nrow = [], []
        for c in CONFORMERS:
            ms = [rows[m] for m, cc in asg.items() if cc == c and m in rows]
            nrow.append(len(ms))
            row.append(sum(1 for r in ms
                           if r["class"] == "attack-competent") / len(ms)
                       if ms else float("nan"))
        grid.append(row); ns.append(nrow)

    im = ax.imshow(grid, cmap="Blues", vmin=0, vmax=.5, aspect="auto")
    for i in range(len(PEPTIDES)):
        for j in range(len(CONFORMERS)):
            v, n = grid[i][j], ns[i][j]
            txt = "no models" if n == 0 else f"{v:.2f}\nn={n}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.5,
                    color="white" if (n and v > .25) else "#252525")
    ax.set_xticks(range(3)); ax.set_xticklabels(CONFORMERS, fontsize=8)
    ax.set_yticks(range(4))
    ax.set_yticklabels([p[0] for p in PEPTIDES], fontsize=8)
    ax.set_xlabel("starting conformer")
    ax.set_title("D   The same result split by starting conformer:\n"
                 "     the effective sample size is 3, not 200", loc="left",
                 fontsize=9, weight="bold")
    cb = plt.colorbar(im, ax=ax, fraction=.046, pad=.04)
    cb.set_label("attack-competent fraction", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)


# ------------------------------------------------------------- panel H5 -----
def panel_h5(ax):
    def anch(fn):
        rows = load(fn)
        v = [float(r["d_ct_His110_111_to_Cterm"]) for r in rows
             if r["d_ct_His110_111_to_Cterm"]]
        return sum(1 for x in v if x <= 4.0), len(v)
    a6, n6 = anch("geom_wt_CT_run6.csv")
    a7, n7 = anch("geom_wt_CT_run7.csv")
    for i, (lab, a, n, c) in enumerate((("His110/111\nprotonated (HIS+)", a6, n6, "#08519c"),
                                        ("His110/111\nneutral (HISE)", a7, n7, "#a50f15"))):
        ax.bar(i, a / n, width=.5, color=c)
        ax.annotate(f"{a/n:.3f}\n{a}/{n}", (i, a / n), textcoords="offset points",
                    xytext=(0, 6), ha="center", fontsize=8.5, weight="bold",
                    color=c)
    ax.plot([0, 1], [a6 / n6, a7 / n7], color="#525252", lw=1, ls=":", zorder=0)
    ax.annotate(f"Δ = {a6/n6 - a7/n7:+.3f}", (.5, (a6/n6 + a7/n7) / 2),
                textcoords="offset points", xytext=(0, -22), ha="center",
                fontsize=9, weight="bold")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["His110/111\nprotonated", "His110/111\nneutral"],
                       fontsize=8)
    ax.set_ylabel("fraction of models with C-terminus anchored\n(d$_{ct}$ ≤ 4.0 Å)")
    ax.set_ylim(0, .92); ax.set_xlim(-.55, 1.55)
    ax.set_title("E   H5: occluding-loop anchoring is protonation-dependent",
                 loc="left", fontsize=9, weight="bold")
    for sp in ("right", "top"):
        ax.spines[sp].set_visible(False)


def main():
    os.makedirs(OUT, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9))
    panel_b1(axes[0][0]); panel_b2(axes[0][1])
    panel_b3(axes[1][0]); panel_h5(axes[1][1])
    fig.tight_layout(pad=2.2)
    fig.savefig(f"{OUT}/FIG6_publication.png", dpi=250)
    plt.close(fig)
    print(f"  wrote {OUT}/FIG6_publication.png")
    for name, fn in (("B_ecdf", panel_b1), ("C_verdict", panel_b2),
                     ("D_conformer", panel_b3), ("E_H5", panel_h5)):
        f, a = plt.subplots(figsize=(5.4, 4.3))
        fn(a); f.tight_layout(); f.savefig(f"{OUT}/FIG6{name}.png", dpi=250)
        plt.close(f)
        print(f"  wrote {OUT}/FIG6{name}.png")
    print("\n  LEGEND: n = 200 water-refined models per run. Models are NOT")
    print("  independent and descend from only three starting conformers")
    print("  (panel D). Descriptive throughout; no test, no p-value, no CI.")


if __name__ == "__main__":
    main()
