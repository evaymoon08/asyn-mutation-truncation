# Familial mutation × C-terminal truncation in α-synuclein aggregation

A fully *in silico* 2×2 factorial study of the doubly-perturbed α-synuclein
monomer, computed on an experimentally restrained conformational ensemble.

| | |
|---|---|
| **Author** | Eva Yeda Moon |
| **License** | CC-BY-4.0 |
| **Pre-registration DOI** | `10.5281/zenodo.21738502` |
| **Phases A–D and F: constructs, predictions, analysis DOI** | `10.5281/zenodo.21772424` |

> **Status: in progress.** Three aims. **Aim 1** (mutation × truncation, Phases A–D and F)
> is complete. **Aim 2** (Phase H, cathepsin B docking) is complete: nine HADDOCK runs,
> 200 water-refined models each, analysed. **Aim 4** (Phase J, NP1/NP2 redox
> compatibility) is complete except for one optional second pKa predictor.
> The 1-119 sensitivity check remains **built and submitted but unscored** — the
> AGGRESCAN server queue stalled (see [§10 Known gaps](#10-known-gaps-in-this-snapshot)).
> The manuscript is unwritten. This deposit is a dated snapshot, not the final record.
>
> There is no Aim 3 and no Phase I. A carrier-bilayer coarse-grained MD aim was
> specified and **withdrawn before any work was done**; the numbering gap is
> deliberate. See `99_deviations.md`.

---

## Contents

1. [The question](#1-the-question)
2. [The design](#2-the-design)
3. [Data provenance](#3-data-provenance)
4. [Repository layout](#4-repository-layout)
5. [Scripts and what they produce](#5-scripts-and-what-they-produce)
6. [Pre-registration](#6-pre-registration)
7. [Analysis rules](#7-analysis-rules)
8. [Results as computed](#8-results-as-computed)
9. [Limitations](#9-limitations)
10. [Known gaps in this snapshot](#10-known-gaps-in-this-snapshot)
11. [Reproducing](#11-reproducing)

---

## 1. The question

Familial PD mutations and C-terminal truncation each accelerate α-synuclein
aggregation, by different kinetic mechanisms, and they co-occur in patients. This
study computes what happens when both perturbations are present on the same chain,
and asks whether their combined effect departs from the sum of the parts.

## 2. The design

Two factors, two levels each, four constructs:

| condition | mutation | truncation | construct |
|---|---|---|---|
| 1 | WT | full-length 1-140 | `asyn_WT_full` |
| 2 | A53T | full-length 1-140 | `asyn_A53T_full` |
| 3 | WT | truncated 1-103 | `asyn_WT_1-103` |
| 4 | A53T | truncated 1-103 | `asyn_A53T_1-103` |

Every construct is built on **the same 24 conformers** of a shared starting
ensemble, so the four cells are **paired within conformer**. That pairing is what
makes the analysis work: a shared conformational baseline subtracts out exactly,
leaving the perturbation.

## 3. Data provenance

| input | source |
|---|---|
| sequence | UniProt **P37840** (human SNCA), 140 aa |
| ensemble | PED **PED00024** (Allison et al.) — PRE-NMR distance restraints + MD, biased to a measured hydrodynamic radius of 32.0 Å, generated at pH 7.4, 100 mM NaCl, **10 °C**. Conformer count verified as **576** rather than assumed. |
| fibril | RCSB **2N0A** (Tuttle et al., solid-state NMR) |

`00_ensemble/PED00024.pdb` and the full 576-conformer split are **not** deposited
(≈110 MB, re-downloadable from PED). The **24 selected conformers** used to build
every construct are included in `00_ensemble/conformers_selected/`, and
`selection.json` records the systematic-stride selection rule that produced them.

## 4. Repository layout

```
00_ensemble/         P37840.fasta, selection.json, selection_a4d.json,
                     conformers_selected/ (the 24 conformers actually used)
01_constructs/       the built construct sets, one PDB per conformer
                       WT_full/ A53T_full/ WT_1-103/ A53T_1-103/
                       WT_1-119/ A53T_1-119/   (sensitivity check, unscored)
                       foldx_work/             (FoldX intermediates + energy logs)
02_predictions/      raw AGGRESCAN3D / AGGRESCAN4D / TANGO / CamSol outputs,
                     job manifests, net charge
03_ddg/              fibril ΔΔG: 2N0A, trimmed core, FoldX outputs
                       untrimmed/              (cross-check on the full structure)
04_analysis/         PREREGISTRATION.md (Aim 1), PREREGISTRATION_NP.md (Aims 2+4),
                     and all Aim 1 analysis output
05_docking/          Phase H, Aim 2 — cathepsin B docking
                       structures/   1CSB, prepared CTSB_wt / CTSB_C29A, 7 peptides
                       ensembles/    3-conformer ensembles uploaded to HADDOCK
                       runs/         9 result archives + extracted water-refined models
                       parameters/   job_params.json for every submission
                       geom_*.csv    per-model geometry (explor_geom_* = exploratory)
                       phase_h_report.txt
06_redox/            Phase J, Aim 4 — PROPKA output, thiolate fractions,
                     J4_compatibility_argument.md
07_manuscript/       novelty search record
99_logbook.md        versions, settings, dates, every value logged as it was taken
99_deviations.md     every departure from the protocol, with reasons
```

There is no `04_md/`. Molecular dynamics was dropped a priori, so the empty
directory was removed and the later directories renumbered down by one; the
moved files were verified byte-identical to their committed copies. See
`99_deviations.md`, "DIRECTORY RENUMBERING, 2026-08-05".

## 5. Scripts and what they produce

| script | produces |
|---|---|
| `a3d_batch.py` | A3D/A4D submission and collection → `02_predictions/A3D_*.csv`, `A4D_perres_*.csv` |
| `tango_run.py` | `02_predictions/TANGO_perres.csv`, `TANGO_summary.csv`, `TANGO_settings.txt` |
| `net_charge.py` | `02_predictions/net_charge.csv` |
| `build_1119.py` | `01_constructs/WT_1-119/`, `A53T_1-119/` |
| `03_ddg/trim_core.py` | `03_ddg/2N0A_core.pdb` |
| `preregister.py` | `04_analysis/PREREGISTRATION.md`; `--verify` re-checks input hashes |
| `shared_window.py` | `04_analysis/phase_c_report.txt`, `analysis_table.csv`, `contrasts_A3D.csv`, `diagnostics_res53.csv`, `diff_profile.csv` |
| `tail_distance.py` | `04_analysis/tail_distance_summary.csv`, `tail_distance_perres.csv` |
| `phase_f.py` | `04_analysis/phase_f_report.txt`, `analysis_table_full.csv` |
| `figures_export.py` | `04_analysis/figures/` |
| `sensitivity_1119.py` | pending — the 1-119 cut-site comparison |
| `prep_ctsb.py` | `05_docking/structures/CTSB_wt.pdb`, `CTSB_C29A.pdb`, `prep_ctsb.log` (Phase H) |
| `build_pep_scr.py` | `05_docking/structures/pep_SCR_c*.pdb` — the scramble control |
| `05_docking/ctsb_sites.py` | `ctsb_sites.csv` — complete CtsB cleavage-site list from the McGlinchey SI |
| `05_docking/verify_structures.py` | gate check on all 24 Phase H input structures |
| `05_docking/make_ensembles.py` | `05_docking/ensembles/*_ens3.pdb` — what HADDOCK receives |
| `05_docking/audit_runs.py` | verifies every submitted run against the pre-registration |
| `05_docking/extract_runs.py` | unpacks the 9 archives, keyed by protocol run, identified by content |
| `dock_geometry.py` | `05_docking/geom_*.csv` — `d_cat` / `d_cat_cb` / `d_ct` per docked model (Phase H) |
| `05_docking/phase_h_report.py` | `phase_h_report.txt` — applies the pre-registered criteria mechanically |
| `06_redox/thiolate_fraction.py` | `thiolate_fraction.csv` — Phase J thiolate fractions |

`stats.R`, named in the protocol, was never delivered; Phase F is implemented as
`phase_f.py` in Python. Logged in `99_deviations.md`.

## 6. Pre-registration

### 6.1 Aim 1

`04_analysis/PREREGISTRATION.md` fixes the primary readout, the contrast
definitions, the sensitivity analyses and the statistical policy, and records
SHA-256 hashes of all 13 input tables. It was written **before** any
cross-construct contrast was computed, and it discloses what had already been seen
at the time of writing. It is not edited; amendments are dated entries in
`99_deviations.md`.

Verify the input data are unchanged since pre-registration:

```bash
python3 preregister.py --verify
```

### 6.2 Aims 2 and 4

`04_analysis/PREREGISTRATION_NP.md` (sha256 `9bcc444c…`) fixes the hypotheses,
thresholds and support criteria for Phases H and J. Its §7 carries SHA-256
hashes of all 35 inputs and `python3 preregister.py --manifest np --verify`
passes.

**One caveat, stated because the hash does not imply it.** The hypotheses were
fixed before any docking job was submitted, but the final document hash and the
§7 manifest were completed *after* submission. Input provenance for the runs is
therefore established independently, from HADDOCK's own record of the uploaded
coordinates (`job_params.json` → `raw_pdb`), verified for all nine runs and both
molecules by `05_docking/audit_runs.py`. See `99_deviations.md`.

## 7. Analysis rules

- **Shared window.** Every cross-construct comparison is made over residues
  **1-103**. Comparing a 140-residue mean against a 103-residue mean manufactures
  an effect: on this study's own data it produces a spurious truncation effect of
  **+0.3089** against a true shared-window effect of **+0.0226**, a ~14-fold
  inflation from zero conformational change.
- **Primary readout.** Mean A3D score over residues **45-95**, per conformer.
- **Contrasts are paired within conformer.**
- **No p-values on predictor outputs.** AGGRESCAN, TANGO and CamSol are
  deterministic, and conformers drawn from one ensemble sample a conformational
  distribution, not independent experiments. Inferential statistics were licensed
  only on independent MD seeds; MD was dropped, so no p-value appears anywhere.

## 8. Results as computed

### 8.1 Aim 1 — mutation × truncation

| readout | result |
|---|---|
| mutation main effect (A3D 45-95) | median **−0.0071**, sign-consistent in **20/24** conformers — A53T *lowers* predicted aggregation propensity |
| truncation main effect | **not resolvable**: 11 positive / 5 negative / 8 exactly zero |
| interaction | **not interpretable** — H3 is neither confirmed nor refuted |
| fibril ΔΔG (A53T, mutation-only) | **−0.57 kcal/mol** per protofilament subunit (mean of 5 runs, SD 0.05) |
| net charge on truncation | **+14.00** at pH 7.4 (14 acidic, 0 basic residues removed) |

Two findings worth stating explicitly:

**The mutation effect runs opposite to the pre-registered hypothesis.** H1
predicted an increase; A3D shows a decrease, and TANGO agrees independently.

**A53T lowers monomeric aggregation propensity while stabilising the assembled
fibril.** Different states, not contradictory results — but the sign flip between
the monomer and fibril readouts needs stating, or a reader will assume one number
is wrong.

### 8.2 Aims 2 and 4 — cathepsin B docking and redox compatibility

| hypothesis | result |
|---|---|
| **H4** — CtsB-site peptides reach attack-competent geometry more often than controls | **not supported** |
| **H5** — α-syn C-terminal carboxylate anchored more often with the occluding-loop histidines protonated | **supported** |
| **H6** — Cys29 predominantly thiolate at both pH values, on *both* pKa sources | **not supported** |

| run | peptide | attack-competent / 200 | *f* |
|---|---|---|---|
| 1 | `pep_G14` (CtsB site) | 44 | 0.220 |
| 2 | `pep_A90` (CtsB site, NAC core) | 0 | 0.000 |
| 3 | `pep_N103` (CtsL/AEP control) | 0 | 0.000 |
| 4 | `pep_SCR` (scramble control) | 15 | 0.075 |

Pre-registered margin: both CtsB sites must exceed both controls by ≥ 0.20.
Observed separation **−0.075**. H4 fails on both clauses — neither site clears
the margin, and `pep_SCR` exceeds `pep_A90`.

**H5:** `pep_CT` C-terminal carboxylate anchored within 4.0 Å of a His110/His111
nitrogen in **148/200** models with those histidines protonated versus **72/200**
neutral (+0.380). Run 7 held the other six histidines fixed, so this is a *local*
protonation change at the occluding loop, **not** a global pH 7.4 model.

**H6:** literature pKa 3.0 gives 99.01 % thiolate at pH 5.0 and 99.996 % at
pH 7.4; PROPKA returned **11.23** for Cys29, so the criterion fails. PROPKA also
predicts the catalytic partner His199 at 4.63 — under its own assignment the
enzyme would be catalytically dead at its own pH optimum, which the enzyme's
established activity falsifies. The criterion was badly built: it made H6
conditional on a predictor the same document had already flagged as unreliable
for this residue. That is owned in `99_deviations.md`; the criterion was **not**
amended after the result.

Two runs (**E1/E2**) are **exploratory**, declared as such in `99_deviations.md`
*before* submission. They test no hypothesis, have no support criterion, and are
excluded from every fraction above.

## 9. Limitations

1. **Truncated conformers are unrelaxed** — they are the 1-103 sub-chain of a
   full-length conformer and have not re-equilibrated into the ensemble a genuine
   1-103 chain would sample. Effect estimates are conservative by construction.
2. **The ensemble was generated at 10 °C**, not 310 K.
3. **No inferential statistics on predictor outputs**, by design.
4. **The primary readout has limited sensitivity to truncation.** Measured
   directly: the C-terminal tail contacts the 45-95 window in 20 of 24 conformers,
   but the sign of its effect is conformer-specific and cancels across the
   ensemble. It is not that the readout cannot see the tail.
5. **H3 is untested.** The interaction contrast is built from a truncation effect
   that is itself unresolvable, so a near-zero interaction is not evidence of
   additivity. Molecular dynamics would have addressed this and was dropped.

The complete list, covering Aims 2 and 4 as well, is the **master limitations
register** (L1–L25) at the end of `99_logbook.md`.

## 10. Known gaps in this snapshot

- **1-119 sensitivity check: built, submitted, NOT scored.** The optional §5.6
  cut-site robustness check could not be completed. Its 48 constructs
  (WT_1-119, A53T_1-119; 24 conformers each) are built and verified, and all 48
  jobs were accepted by the AGGRESCAN server on 2026-08-03, but **every job has
  remained in `pending` state for over 48 hours** — never advancing to `queue` or
  `running`. The server's job worker appears to be stalled. No 1-119 scores
  exist, and none are reported.
  This is one of three concurrent faults on that host, all reported to its
  maintainers: (i) TLS certificate expired 2026-07-29 and unrenewed; (ii) the
  AGGRESCAN4D REST upload endpoint returns HTTP 400 for every request; (iii) the
  A3D job queue is not processing submissions.
  Submission used `a3d_batch.py --insecure-pinned`, which verifies the server's
  SHA-256 certificate fingerprint against a value recorded from the same host on
  2026-08-03 and aborts on mismatch, bypassing **only** the expiry check. That
  establishes continuity with the host previously contacted, not third-party
  attestation.
  **Scope:** no result in the 2×2 study proper depends on any of this. All A3D
  and A4D data, and every pre-registered primary result, were retrieved over a
  fully verified connection before the certificate lapsed. §5.6 is explicitly
  optional in the protocol.
- **AGGRESCAN4D REST upload endpoint is broken server-side** (HTTP 400 for every
  request, including the documentation's own example). A4D jobs were submitted
  manually through the web form on a pre-registered 8-conformer subset; the
  settings each job actually ran with were verified afterwards from the server's
  own `config.ini`.
- **CamSol pH-dependent IPC pKa correction unavailable** (server-side
  TensorFlow/protobuf fault). Runs used are pH-responsive; pH 7 is an exact rather
  than approximate stand-in for pH 7.4 for this sequence, since nothing titrates
  between pH 7 and 8.
- **Manuscript unwritten.**

## 11. Reproducing

Phases A and D need FoldX (licensed) and PyMOL locally. Phase B needs network
access to the AGGRESCAN servers and a CamSol registration. Phases C and F run from
the deposited tables alone:

```bash
python3 preregister.py --verify     # confirm inputs match the pre-registration
python3 shared_window.py            # Phase C
python3 phase_f.py                  # Phase F
```

Exact tool versions, settings and dates are in `99_logbook.md`. Every departure
from the execution protocol, including several factual corrections to the protocol
itself, is in `99_deviations.md`.
