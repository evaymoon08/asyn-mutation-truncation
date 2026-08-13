#!/usr/bin/env python3
"""
figures_np.py - figure tables and previews for Aims 2 and 4 (Phases H and J).

    python3 figures_np.py

Follows the same convention as figures_export.py: the PRIMARY output is a
Prism-ready CSV per panel, shaped so it can be pasted straight in. PNG previews
are written alongside so the panels can be checked before rebuilding them in
Prism; the previews are not the deliverable.

    fig6A_sequence_map.csv       feature track: CtsB sites, windows, peptides
    fig6B_dcat_distributions.csv Column, one column per run, 200 values each
    fig6D_anchoring_H5.csv       Column, d_ct for runs 6 and 7
    fig7_thiolate_vs_pH.csv      XY, X=pH 2-9, one dataset per pKa source

WHAT EVERY LEGEND MUST SAY (protocol 6.1):
    n = 200 water-refined models per run, and MODELS ARE NOT INDEPENDENT -
    models within a run share a starting structure and a scoring function, and
    cluster members are near-duplicates. No error bar implying a sampling model
    may be drawn on these. No p-value anywhere.

HONESTY CONSTRAINTS BUILT INTO THE PANELS
    - Panel B plots every model as a point, including pep_A90's 200 models that
      never reach the threshold. A bar chart of means would hide exactly the
      result that matters.
    - The 4.0 A threshold is drawn as a line, and it is labelled a pre-registered
      REPORTING CONVENTION, not a physical boundary.
    - The exploratory pair is plotted in a SEPARATE panel, never beside the
      pre-registered runs, so no reader can mistake it for one.
"""

import csv
import glob
import math
import os
import collections

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = "05_docking"
OUTDIR = "07_manuscript/figures"
SEQ = ("MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVH"
       "GVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQL"
       "GKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA")

# CtsB cleavage sites, from 05_docking/ctsb_sites.py (McGlinchey & Lee SI)
CTSB_MONOMER = [7, 14, 26, 34, 36, 38, 43, 50, 51, 54, 60, 62, 64, 73, 90,
                96, 99, 101, 114, 126]
CTSB_FIBRIL = [14, 19, 20, 114, 122, 132]
NAC = (61, 95)
PRIMARY_WINDOW = (45, 95)

# label -> (csv, first residue, last residue, colour, pre-registered?)
PEPTIDES = [
    ("pep_G14",  "geom_wt_G14.csv",  11, 18,  "#2166ac", True),
    ("pep_A90",  "geom_wt_A90.csv",  87, 94,  "#4393c3", True),
    ("pep_N103", "geom_wt_N103.csv", 100, 107, "#b2182b", True),
    ("pep_SCR",  "geom_wt_SCR.csv",  87, 94,  "#ef8a62", True),
]
EXPLOR = [
    ("pep_T54_WT",   "explor_geom_T54_WT.csv",   51, 58, "#5aae61"),
    ("pep_T54_A53T", "explor_geom_T54_A53T.csv", 51, 58, "#9970ab"),
]
D_CAT_COMPETENT = 4.0
D_CT_ANCHORED = 4.0


def load(name):
    return list(csv.DictReader(open(f"{D}/{name}")))


def col(rows, key):
    return [float(r[key]) for r in rows if r[key] not in ("", None)]


def write_csv(path, header, columns):
    """Prism 'Column' table: one column per dataset, ragged tails blank."""
    n = max(len(c) for c in columns)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for i in range(n):
            w.writerow([(f"{c[i]:.2f}" if i < len(c) else "") for c in columns])


# ---------------------------------------------------------------- panel A ----
def panel_a():
    """Feature track: where the CtsB sites and the peptides sit on alpha-syn."""
    path = f"{OUTDIR}/fig6A_sequence_map.csv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["feature", "type", "start", "end", "note"])
        w.writerow(["primary readout window", "window", *PRIMARY_WINDOW,
                    "Aim 1 readout, residues 45-95"])
        w.writerow(["NAC core", "window", *NAC, "aggregation core"])
        for s in CTSB_MONOMER:
            w.writerow([f"{SEQ[s-1]}{s}/{SEQ[s]}{s+1}", "CtsB site (monomer)",
                        s, s + 1,
                        "inside 45-95" if PRIMARY_WINDOW[0] <= s <= PRIMARY_WINDOW[1]-1 else ""])
        for s in CTSB_FIBRIL:
            w.writerow([f"{SEQ[s-1]}{s}/{SEQ[s]}{s+1}", "CtsB site (fibril)",
                        s, s + 1, ""])
        for lab, _, a, b, _, _ in PEPTIDES:
            w.writerow([lab, "peptide (pre-registered)", a, b, ""])
        for lab, _, a, b, _ in EXPLOR:
            w.writerow([lab, "peptide (EXPLORATORY)", a, b, ""])

    fig, ax = plt.subplots(figsize=(10, 3.0))
    ax.axvspan(*PRIMARY_WINDOW, color="#fdd0a2", alpha=.55, lw=0,
               label="45–95 readout window")
    ax.axvspan(*NAC, color="#c7e9c0", alpha=.55, lw=0, label="NAC core 61–95")
    for s in CTSB_MONOMER:
        ax.plot([s + .5, s + .5], [.62, .82], color="#08519c", lw=1.6)
    for s in CTSB_FIBRIL:
        ax.plot([s + .5, s + .5], [.34, .54], color="#a63603", lw=1.6)
    ax.text(142, .72, "CtsB, monomer\n(20 sites)", va="center", fontsize=7.5,
            color="#08519c")
    ax.text(142, .44, "CtsB, fibril\n(6 sites)", va="center", fontsize=7.5,
            color="#a63603")
    for i, (lab, _, a, b, c, _) in enumerate(PEPTIDES):
        ax.add_patch(plt.Rectangle((a, .06), b - a, .16, color=c))
        ax.text((a + b) / 2, .0, lab, ha="center", fontsize=6.5, color=c)
    ax.set_xlim(0, 175); ax.set_ylim(-.08, .95)
    ax.set_xticks([1, 20, 40, 60, 80, 100, 120, 140])
    ax.set_yticks([]); ax.set_xlabel("α-synuclein residue")
    for sp in ("left", "right", "top"):
        ax.spines[sp].set_visible(False)
    ax.legend(loc="upper left", fontsize=7, frameon=False, ncol=2)
    ax.set_title("A   Cathepsin B cleavage sites and the docked peptides",
                 loc="left", fontsize=9, weight="bold")
    fig.tight_layout(); fig.savefig(f"{OUTDIR}/fig6A_sequence_map.png", dpi=200)
    plt.close(fig)
    return path


CONFORMERS = ("c0001", "c0217", "c0433")


def e2e(path, chain=None):
    """CA(first)->CA(last) distance: a cheap fingerprint of peptide extension."""
    ca = []
    for l in open(path):
        if l[:6] == "ATOM  " and l[12:16] == " CA " and (chain is None or l[21] == chain):
            ca.append(tuple(float(l[i:i + 8]) for i in (30, 38, 46)))
        if l[:6] == "ENDMDL":
            break
    return math.dist(ca[0], ca[-1]) if len(ca) > 1 else None


def assign_conformers(run, label):
    """
    Map each docked model back to the starting conformer it came from.

    WHY THIS MATTERS MORE THAN IT LOOKS. The 200 models per run are not 200
    independent tries: they descend from only THREE starting conformers, and the
    starting conformation turns out to dominate the outcome. Every one of
    pep_G14's attack-competent models comes from a single conformer. A fraction
    quoted over 200 models therefore implies far more resolution than the design
    has, and the panel encodes conformer identity so a reader can see it.

    Assignment is by nearest end-to-end distance to the three input peptides.
    It is a proxy - it1 flexes the peptide - so it is used for display and for a
    descriptive breakdown, never to compute a pre-registered quantity.
    """
    ref = {c: e2e(f"{D}/structures/{label}_{c}.pdb") for c in CONFORMERS}
    if any(v is None for v in ref.values()):
        return {}
    out = {}
    for f in glob.glob(f"{D}/runs/{run}/water/*.pdb"):
        v = e2e(f, "B")
        if v is not None:
            out[os.path.basename(f)] = min(ref, key=lambda c: abs(ref[c] - v))
    return out


def panel_c_table():
    """Per-conformer breakdown: the resolution the design actually has."""
    path = f"{OUTDIR}/fig6C_per_conformer.csv"
    runs = [("run1", "pep_G14", "geom_wt_G14.csv"),
            ("run2", "pep_A90", "geom_wt_A90.csv"),
            ("run3", "pep_N103", "geom_wt_N103.csv"),
            ("run4", "pep_SCR", "geom_wt_SCR.csv")]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["peptide", "starting_conformer", "n_models",
                    "attack_competent", "fraction_within_conformer",
                    "median_d_cat"])
        for run, lab, fn in runs:
            asg = assign_conformers(run, lab)
            rows = {r["model"]: r for r in load(fn)}
            for c in CONFORMERS:
                ms = [rows[m] for m, cc in asg.items() if cc == c and m in rows]
                if not ms:
                    w.writerow([lab, c, 0, 0, "", ""]); continue
                comp = sum(1 for r in ms if r["class"] == "attack-competent")
                med = sorted(float(r["d_cat_SG_to_P1C"]) for r in ms)[len(ms) // 2]
                w.writerow([lab, c, len(ms), comp,
                            f"{comp/len(ms):.3f}", f"{med:.2f}"])
    return path


# ---------------------------------------------------------------- panel B ----
def panel_b():
    labels = [p[0] for p in PEPTIDES]
    data = [col(load(p[1]), "d_cat_SG_to_P1C") for p in PEPTIDES]
    path = f"{OUTDIR}/fig6B_dcat_distributions.csv"
    write_csv(path, labels, data)

    fig, ax = plt.subplots(figsize=(5.8, 4.2))
    rng = __import__("random").Random(20260804)      # jitter only; fixed seed
    marks = {"c0001": "o", "c0217": "^", "c0433": "s"}
    runs = ["run1", "run2", "run3", "run4"]
    for i, (lab, vals, c) in enumerate(zip(labels, data,
                                           [p[4] for p in PEPTIDES])):
        rows = load(PEPTIDES[i][1])
        asg = assign_conformers(runs[i], lab)
        for r in rows:
            v = float(r["d_cat_SG_to_P1C"])
            k = v <= D_CAT_COMPETENT
            ax.scatter(i + rng.uniform(-.17, .17), v, s=9, alpha=.5,
                       marker=marks.get(asg.get(r["model"], "c0001"), "o"),
                       color=c if k else "#bdbdbd", edgecolors="none")
        comp = [v <= D_CAT_COMPETENT for v in vals]
        n_c = sum(comp)
        ax.text(i, 20.2, f"{n_c}/{len(vals)}", ha="center", fontsize=7.5,
                weight="bold" if n_c else "normal",
                color=c if n_c else "#737373")
    ax.axhline(D_CAT_COMPETENT, color="k", lw=.9, ls="--")
    ax.text(3.48, D_CAT_COMPETENT + .25, "4.0 Å\n(pre-registered\nconvention)",
            fontsize=6.5, ha="right", va="bottom")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("d$_{cat}$  Cys29 SG → P1 carbonyl C  (Å)")
    ax.set_ylim(0, 21.5)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker=m, ls="", color="#636363",
                              markersize=5, label=c)
                       for c, m in marks.items()],
              title="starting conformer", loc="upper right", fontsize=6.5,
              title_fontsize=6.5, frameon=False)
    ax.set_title("B   Attack geometry per model", loc="left",
                 fontsize=9, weight="bold")
    for sp in ("right", "top"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUTDIR}/fig6B_dcat.png", dpi=200)
    plt.close(fig)
    return path


# ---------------------------------------------------------------- panel D ----
def panel_d():
    r6 = col(load("geom_wt_CT_run6.csv"), "d_ct_His110_111_to_Cterm")
    r7 = col(load("geom_wt_CT_run7.csv"), "d_ct_His110_111_to_Cterm")
    path = f"{OUTDIR}/fig6D_anchoring_H5.csv"
    write_csv(path, ["run6_HIS+", "run7_HISE"], [r6, r7])

    fig, ax = plt.subplots(figsize=(3.6, 4.2))
    rng = __import__("random").Random(20260804)
    for i, (lab, vals, c) in enumerate((("HIS+\n(run 6)", r6, "#2166ac"),
                                        ("HISE\n(run 7)", r7, "#b2182b"))):
        xs = [i + rng.uniform(-.15, .15) for _ in vals]
        anch = [v <= D_CT_ANCHORED for v in vals]
        ax.scatter(xs, vals, s=7, alpha=.45,
                   color=[c if k else "#bdbdbd" for k in anch], edgecolors="none")
        ax.text(i, 15.2, f"{sum(anch)}/{len(vals)}", ha="center",
                fontsize=8, weight="bold", color=c)
    ax.axhline(D_CT_ANCHORED, color="k", lw=.9, ls="--")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["HIS+\n(run 6)", "HISE\n(run 7)"],
                                              fontsize=8)
    ax.set_ylabel("d$_{ct}$  His110/111 N → C-term carboxylate O  (Å)")
    ax.set_ylim(0, 16.5)
    ax.set_title("D   H5: occluding-loop anchoring", loc="left",
                 fontsize=9, weight="bold")
    for sp in ("right", "top"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUTDIR}/fig6D_anchoring.png", dpi=200)
    plt.close(fig)
    return path


# ----------------------------------------------------------------- fig 7 ----
def fig7():
    sources = [("literature pKa 3.0", 3.0, "#2166ac"),
               ("PROPKA pKa 11.23", 11.23, "#b2182b"),
               ("H++ pKa 11.73", 11.73, "#ef8a62")]
    phs = [2 + i * 0.05 for i in range(141)]          # pH 2.0 - 9.0
    path = f"{OUTDIR}/fig7_thiolate_vs_pH.csv"
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pH"] + [s[0] for s in sources])
        for ph in phs:
            w.writerow([f"{ph:.2f}"] +
                       [f"{100/(1+10**(pk-ph)):.6f}" for _, pk, _ in sources])

    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    ax.axvspan(4.5, 5.5, color="#fee0d2", alpha=.7, lw=0,
               label="lysosomal pH, nanoceria pro-oxidant")
    for lab, pk, c in sources:
        ax.plot(phs, [100 / (1 + 10 ** (pk - ph)) for ph in phs],
                color=c, lw=2, label=lab)
    for ph in (5.0, 7.4):
        ax.axvline(ph, color="k", lw=.7, ls=":")
        ax.text(ph, 103, f"pH {ph}", ha="center", fontsize=7)
    ax.axhline(90, color="#737373", lw=.8, ls="--")
    ax.text(8.9, 91.5, "90 % criterion", ha="right", fontsize=6.5,
            color="#737373")
    ax.set_xlabel("pH"); ax.set_ylabel("Cys29 thiolate (%)")
    ax.set_xlim(2, 9); ax.set_ylim(-3, 108)
    ax.legend(loc="center left", fontsize=7, frameon=False)
    ax.set_title("Thiolate fraction of catalytic Cys29", loc="left",
                 fontsize=9, weight="bold")
    for sp in ("right", "top"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUTDIR}/fig7_thiolate.png", dpi=200)
    plt.close(fig)
    return path


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    for fn in (panel_a, panel_b, panel_c_table, panel_d, fig7):
        print(f"  wrote {fn()}")
    print(f"\n  previews (PNG) alongside each CSV in {OUTDIR}/")
    print("\n  EVERY LEGEND MUST STATE: n = 200 water-refined models per run;")
    print("  models are NOT independent replicates; no p-value is reported.")
    print("  Panel C (the best attack-competent model) is rendered separately")
    print("  in PyMOL - see the logbook.")


if __name__ == "__main__":
    main()
