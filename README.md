# Familial mutation × C-terminal truncation in α-synuclein aggregation

A fully *in silico* 2×2 factorial study of the doubly-perturbed α-synuclein
monomer, computed on an experimentally restrained conformational ensemble.

> **Status: in progress.** Phases A–D and F are complete. The 1-119 sensitivity
> check is built but unscored (see *Known gaps*), and the manuscript is unwritten.
> This deposit is a dated snapshot, not the final record.

**Pre-registration DOI:** `10.5281/zenodo.21738503`
**Author:** `Eva Yeda Moon` · **License:** `CC-BY-4.0`

---

## The question

Familial PD mutations and C-terminal truncation each accelerate α-synuclein
aggregation, by different kinetic mechanisms, and they co-occur in patients. This
study computes what happens when both perturbations are present on the same chain,
and asks whether their combined effect departs from the sum of the parts.

## The design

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

## Data provenance

| input | source |
|---|---|
| sequence | UniProt **P37840** (human SNCA), 140 aa |
| ensemble | PED **PED00024** (Allison et al.) — PRE-NMR distance restraints + MD, biased to a measured hydrodynamic radius of 32.0 Å, generated at pH 7.4, 100 mM NaCl, **10 °C**. Conformer count verified as **576** rather than assumed. |
| fibril | RCSB **2N0A** (Tuttle et al., solid-state NMR) |

`00_ensemble/PED00024.pdb` and the full 576-conformer split are **not** deposited
(≈110 MB, re-downloadable from PED). The **24 selected conformers** used to build
every construct are included in `00_ensemble/conformers_selected/`, and
`selection.json` records the systematic-stride selection rule that produced them.

## Repository layout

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
04_md/               empty — molecular dynamics was dropped (see deviations log)
05_analysis/         PREREGISTRATION.md and all analysis output
06_manuscript/       novelty search record
99_logbook.md        versions, settings, dates, every value logged as it was taken
99_deviations.md     every departure from the protocol, with reasons
```

## Scripts and what they produce

| script | produces |
|---|---|
| `a3d_batch.py` | A3D/A4D submission and collection → `02_predictions/A3D_*.csv`, `A4D_perres_*.csv` |
| `tango_run.py` | `02_predictions/TANGO_perres.csv`, `TANGO_summary.csv`, `TANGO_settings.txt` |
| `net_charge.py` | `02_predictions/net_charge.csv` |
| `build_1119.py` | `01_constructs/WT_1-119/`, `A53T_1-119/` |
| `03_ddg/trim_core.py` | `03_ddg/2N0A_core.pdb` |
| `preregister.py` | `05_analysis/PREREGISTRATION.md`; `--verify` re-checks input hashes |
| `shared_window.py` | `05_analysis/phase_c_report.txt`, `analysis_table.csv`, `contrasts_A3D.csv`, `diagnostics_res53.csv`, `diff_profile.csv` |
| `tail_distance.py` | `05_analysis/tail_distance_summary.csv`, `tail_distance_perres.csv` |
| `phase_f.py` | `05_analysis/phase_f_report.txt`, `analysis_table_full.csv` |
| `sensitivity_1119.py` | pending — the 1-119 cut-site comparison |

`stats.R`, named in the protocol, was never delivered; Phase F is implemented as
`phase_f.py` in Python. Logged in `99_deviations.md`.

## Pre-registration

`05_analysis/PREREGISTRATION.md` fixes the primary readout, the contrast
definitions, the sensitivity analyses and the statistical policy, and records
SHA-256 hashes of all 13 input tables. It was written **before** any
cross-construct contrast was computed, and it discloses what had already been seen
at the time of writing. It is not edited; amendments are dated entries in
`99_deviations.md`.

Verify the input data are unchanged since pre-registration:

```bash
python3 preregister.py --verify
```

## Analysis rules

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

## Results as computed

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

## Limitations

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

## Known gaps in this snapshot

- **1-119 sensitivity check incomplete.** Constructs are built (24 + 24) but
  unscored: the AGGRESCAN server's TLS certificate expired 2026-07-29 and all REST
  access fails verification. Certificate verification was **not** disabled — no
  result in this study was retrieved over an unauthenticated channel.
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

## Reproducing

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
