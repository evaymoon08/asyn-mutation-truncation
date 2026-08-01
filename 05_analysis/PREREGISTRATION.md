# Pre-registration - Phase C analysis

**Study:** Familial mutation x C-terminal truncation in alpha-synuclein aggregation,
a fully in silico 2x2 factorial study.
**Protocol:** Execution Protocol v2.0, section 5.3.
**Written:** 2026-07-31 09:57:38 KST

This document fixes the analysis before any cross-construct contrast is computed.
It is not to be edited. Changes go in `99_deviations.md` as dated amendments.

---

## 1. The shared-window rule (section 5.2)

Every comparison between constructs is made over the shared residue window,
**residues 1-103**. For full-length constructs this means summing or averaging
only the first 103 per-residue values and discarding 104-140 from the
comparison. The full 1-140 profile is still reported descriptively, as a figure
showing where the C-terminal tail sits. It is never used in a cross-construct
comparison.

Justification, recomputed from this study's own data (section 5.1):
naive per-residue normalisation produces a spurious truncation effect of
**+0.3089** (SD 0.0361 across 24 conformers) against a true shared-window effect
of **+0.0226** - a roughly 14-fold inflation arising from zero conformational
change.

## 2. Primary readout - PRE-REGISTERED

**Mean AGGRESCAN3D score over residues 45-95, computed on the shared window,
per conformer.**

Rationale (section 5.3): a single-residue substitution diluted into a window mean
scales as delta_local / L. Against a conformer-to-conformer standard error of
roughly 0.02-0.04 on a window mean, a whole-protein average cannot resolve A53T
at all. The 45-95 window spans pre-NAC and NAC while remaining narrow enough for
a local change to survive dilution.

## 3. Mandatory companion diagnostics - PRE-REGISTERED

1. Per-residue A3D score at **residue 53**.
2. Per-residue profile **difference plot (A53T minus WT)** across the shared window.

These are reported whatever the primary readout shows.

## 4. Contrast definitions - PRE-REGISTERED

All contrasts are **paired within conformer**. Conformer identity is matched
one-to-one across all four construct sets.

Let M(c, construct) be the primary readout for conformer c.

- Mutation main effect, full-length:  M(c, A53T_full)  - M(c, WT_full)
- Mutation main effect, truncated:    M(c, A53T_1-103) - M(c, WT_1-103)
- Truncation main effect, WT:         M(c, WT_1-103)   - M(c, WT_full)
- Truncation main effect, A53T:       M(c, A53T_1-103) - M(c, A53T_full)
- **Interaction contrast (H3):**
      [M(c, A53T_1-103) - M(c, WT_1-103)] - [M(c, A53T_full) - M(c, WT_full)]

Reported per conformer, then summarised as median and range across conformers,
together with **sign consistency** (the number of conformers in which the
contrast has the same sign).

## 5. Pre-registered sensitivity analyses

1. **Truncation-boundary check.** The primary readout is recomputed over
   residues **45-90**, excluding the zone adjacent to the new chain terminus.
   In the 1-103 constructs, residues near 103 sit at a free chain end with no
   atoms where the tail used to be, so their scores fall partly for geometric
   rather than chemical reasons. If the truncation effect survives the 45-90
   window it is not a boundary artefact; if it shrinks substantially, that is
   reported.
2. **pH crossover (H2).** AGGRESCAN4D shared-window means at **pH 5.0 and pH 7.5**.
   pH 7.4 is not on the server's grid (4.0-9.0 in 0.5 steps); 7.5 is the nearest
   available point and is inside the 1-103 window of 5.6-8.0. The full 4.0-9.0
   curve is reported, with 5.0 and 7.5 marked as the pre-registered points.

## 6. Statistical policy - PRE-REGISTERED

**No p-values on predictor outputs.** AGGRESCAN, TANGO and CamSol are
deterministic: they return the same number for the same input every time.
Conformers drawn from one ensemble sample a conformational distribution, not
independent experiments. Analysis of predictor outputs is descriptive only -
medians, ranges, sign consistency, paired per-conformer contrasts.

Inferential statistics are permitted only on independent molecular-dynamics
seeds, and only if the section 7 gate clears.

## 7. Role of each readout

| readout | role |
|---|---|
| AGGRESCAN3D (static, 24 conformers) | **primary** |
| AGGRESCAN4D (8 conformers, pH series) | pH-dependence, H2 |
| TANGO (4 sequences, 2 pH) | cross-validation |
| CamSol (4 sequences, pH 5/7) | cross-validation |
| net charge | truncation covariate ONLY - never an interaction readout |
| fibril ddG | mutation-only, secondary; blind to truncation |

## 8. Hypotheses being tested (protocol section 1.4)

- **H1 (mutation).** A53T raises aggregation-propensity scores locally around
  residue 53 and in the pre-NAC/NAC window relative to WT.
- **H2 (truncation).** Removal of residues 104-140 raises aggregation-propensity
  scores across the retained window, and shifts the pH-dependence upward.
- **H3 (interaction).** The two effects are predicted to be approximately
  **additive**, because A53T acts on monomer-to-nucleus conversion and truncation
  acts on autocatalytic surface-mediated processes - distinct kinetic steps. A
  departure from additivity would indicate the perturbations are not acting
  independently at the molecular level. Either outcome is publishable.

## 9. Disclosure of what has already been observed

Full disclosure, so this pre-registration is not overstated:

- Shared-window (1-103) **whole-window** means have been seen for all four
  constructs as a by-product of recomputing the section 5.1 length-normalisation
  bias. The pre-registered primary readout (45-95) has **not** been computed.
- TANGO per-residue output has been inspected: aggregation concentrates at
  14-19, 36-42, 52-56 and 66-78, peaking at residue 74. It was noted that A53T
  *lowers* local TANGO aggregation at 52-56, opposite in direction to H1, and
  that the removed tail contributes zero TANGO aggregation.
- CamSol whole-protein variant scores have been seen; the pH 5 vs 7 difference
  localises to residues 47-54 around His50.
- One A4D job (1ywo, a server test structure, not a study construct) was
  inspected in full to determine the pH-series schema.

No contrast between study constructs on the pre-registered primary readout has
been computed at the time of writing.

---

## Input data frozen by this pre-registration

SHA-256 of each input table at the time of writing:

- `02_predictions/A3D_WT_full.csv` : cc4df7436d7b7fa304a4e0353e267e2ce972f1df0bd2b088a0d54d968d1c09e7
- `02_predictions/A3D_A53T_full.csv` : d14d987e115b2c7f3e70f2a2c9e11c4c3143bcfb3beb08d02163d0325038b33c
- `02_predictions/A3D_WT_1-103.csv` : 8cb7398d03045d2d590d0ab71749aba70ec04eafbffec92902271edeabf045ef
- `02_predictions/A3D_A53T_1-103.csv` : 50ba312061cbcb4b749ca2e4347c9c9e9a172ad4529f002188f0e95b14d7a558
- `02_predictions/A4D_perres_WT_full.csv` : 6753f943e06dd57530dccbb280f6577d4cb2140a22015dab5288dea4d1f8689f
- `02_predictions/A4D_perres_A53T_full.csv` : 3b0e265ddfd26e666a04fa79677fa04f202fa059865d37c6778668a907d84a02
- `02_predictions/A4D_perres_WT_1-103.csv` : c6d4000bcd4e91f3c201d690011e16e161e6f45d0dc5ff8056708e4c42e0fe96
- `02_predictions/A4D_perres_A53T_1-103.csv` : 10d00134fb31b2118ff7270e580c8b890365e993e97218bbc398db6d6432e480
- `02_predictions/TANGO_perres.csv` : 86f31b4229c27e0568ddd478f4e1f6c906e09dd264fbe979d4c875287330bd90
- `02_predictions/CamSol_perres.csv` : 5acf04ad95721ae0a56a9a94bb7b5a5a7f08f72a4798bc05df1995d8e6e15b03
- `02_predictions/net_charge.csv` : 302b714fffa3e8aba351402fbceda7258ade0e79eeef33a7f6430a5b88f7a98a
- `00_ensemble/selection.json` : 56e22ae7595a292b256c1bf301add6f963cd52cbd9db3820c9f45b363d028a49
- `00_ensemble/selection_a4d.json` : 5bd7c32df2b1b9b33d705ccb043c46c7f95955fd7d9f9e196626588028f078e7

Verify at any later point with:

    python3 preregister.py --verify
