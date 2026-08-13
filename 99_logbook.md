# Logbook

Tool versions, settings, dates, and every value logged as it was taken. Entries are
grouped by phase and, within each group, ordered by date; each entry keeps the date
it was written, so the chronology is intact.

Entries naming `05_analysis/` or `06_manuscript/` are **left as written** — they
record where a file was when the entry was made. The map to the final layout is in
`99_deviations.md` ("DIRECTORY RENUMBERING" and its correction entry).

Departures from the protocol live in `99_deviations.md`, not here.

---

## Contents

- **[Part I — Environment, tools and inputs](#part-i--environment-tools-and-inputs)**
- **[Part II — Aim 1: Phases A–F](#part-ii--aim-1-phases-af)**
  - [Phase C — shared-window analysis (2026-07-31)](#phase-c--shared-window-analysis-2026-07-31)
  - [Protocol 5.6 sensitivity check, 1-119 (2026-08-03) — PROVISIONAL](#protocol-56-sensitivity-check-1-119-2026-08-03--provisional)
  - [Phase D — fibril ΔΔG (2026-08-03)](#phase-d--fibril-delta-delta-g-2026-08-03)
- **[Part III — Novelty search and project reorganisation](#part-iii--novelty-search-and-project-reorganisation)**
- **[Part IV — Aim 2 / Phase H: cathepsin B docking](#part-iv--aim-2--phase-h-cathepsin-b-docking)**
  - [Background: cleavage-site evidence (2026-08-05)](#background-cleavage-site-evidence-2026-08-05)
  - [Structure preparation (2026-08-05)](#structure-preparation-2026-08-05)
  - [Peptides and run-matrix decisions (2026-08-05)](#peptides-and-run-matrix-decisions-2026-08-05)
  - [HADDOCK interface, histidines and protonation (2026-08-05 → 2026-08-10)](#haddock-interface-histidines-and-protonation-2026-08-05--2026-08-10)
  - [Runs, audit and pre-registration seal (2026-08-10)](#runs-audit-and-pre-registration-seal-2026-08-10)
  - [Extraction and analysis (2026-08-11)](#extraction-and-analysis-2026-08-11)
- **[Part V — Aim 4 / Phase J: redox compatibility](#part-v--aim-4--phase-j-redox-compatibility)**
- **[Part VI — Figures, consistency sweep and deposit](#part-vi--figures-consistency-sweep-and-deposit)**
- **[Appendix A — Master limitations register](#appendix-a--master-limitations-register-2026-08-11)**
- **[Appendix B — Master discussion-points register](#appendix-b--master-discussion-points-register-2026-08-11)**

---

# Part I — Environment, tools and inputs

## Installation version information

```
PyMOL: 3.1.8
FoldX: FoldX Pro, build "foldxpro20261231"
    binary   /Applications/foldxproMacOsSilicon/foldxpro20261231
             98,294,560 bytes, dated 2026-06-02
    rotabase /Applications/foldxproMacOsSilicon/rotabase.txt
             4,609,141 bytes, dated 2026-06-02
    .fxout headers self-report "FoldX Pro (2025)".
    `--version` prints "No command has been selected" and gives no version
    string, so the build name above is the identifier of record.
    Protocol 6.2: energy functions differ between releases and values are NOT
    comparable across versions. The same binary was used for Phase A construct
    building and all Phase D runs.
Python: Version 3 (installed numpy, mdtraj, pandas, requests)
R: 4.6.1
```

## Alpha-synuclein download versions (7/29)

```
FASTA: Uniprot P37840
PED: PED00024 (count: 576)
    24 conformers
```

## Aggrescan3D 2.0

A3D 2.0 REST, static mode. `stability_calculations=0`, `dynamic_mode=0`,
`aggregation_distance=10` (server default, confirmed in `probe_raw.json`).
Probe job 4aa81c3a8959077, `asyn_WT_full_c0001`, 2026-07-29.
NAC 61-95 recovered as sole positive-mean region (+0.502).

```
key names in use: {'container_key': 'A3Dscore', 'avg_key': 'avg', 'table_key': 'tab'}
settings the server applied: {'aggregation_distance': 10, 'stability_calculations': 0, 'dynamic_mode': 0, 'mutation_mode': 0}
```

---

# Part II — Aim 1: Phases A–F

## Phase C — shared-window analysis (2026-07-31)

### Pre-registration

`05_analysis/PREREGISTRATION.md` written 2026-07-31 09:57:38 KST, freezing SHA-256
hashes of 13 input tables. Analysis (`shared_window.py`) run at 10:05 the same day —
pre-registration precedes analysis by 8 minutes. Re-verify at any time with:

```bash
python3 preregister.py --verify
```

The document refuses to be overwritten; amendments go to `99_deviations.md`. Its
section 9 discloses what had already been seen at the time of writing.

### Rules fixed in advance

```
shared window        residues 1-103 for every cross-construct comparison
primary readout      mean A3D score over residues 45-95, per conformer
sensitivity window   45-90 (truncation-boundary check)
contrasts            paired WITHIN conformer
statistics           descriptive only; NO p-values on predictor outputs
```

### 5.1 Length-normalisation bias, recomputed with real data (Appendix G item 2)

```
WT_full mean over 1-140     -0.7231
WT_full mean over 104-140   -1.5832   (protocol's illustration assumed -3.00)
WT_full mean over 1-103     -0.4142
Arithmetic check (140*F - 37*T)/103 reproduces -0.4142 exactly.
Spurious truncation "effect" from naive per-residue normalisation:
    +0.3089  (SD 0.0361 across 24 conformers)
True shared-window truncation effect:  +0.0226
```

→ a ~14-fold inflation produced by zero conformational change. This is the
justification for the 5.2 shared-window rule and belongs in the paper.

### Primary readout, A3D mean over 45-95, n = 24 conformers

```
WT_full     mean +0.0562  SD 0.1159   A53T_full   mean +0.0498  SD 0.1146
WT_1-103    mean +0.0622  SD 0.1136   A53T_1-103  mean +0.0550  SD 0.1131
```

### Paired per-conformer contrasts (5.4)

```
mutation effect, full-length   median -0.0071  IQR [-0.0082,-0.0043]  20/24
mutation effect, truncated     median -0.0071  IQR [-0.0082,-0.0052]  21/24
truncation effect, WT          median +0.0000  range [-0.1040,+0.1168]
truncation effect, A53T        median +0.0000  range [-0.1040,+0.1115]
INTERACTION I = D_trunc-D_full median +0.0000  range [-0.0069,+0.0000]
```

Three-way split for truncation (WT), per the reporting clarification in
`99_deviations.md`: 11 positive / 5 negative / 8 exactly zero; mean +0.0060, SD
0.0362; among the 16 non-zero, mean |effect| 0.0264.

**DIRECTION NOTE:** the mutation effect is NEGATIVE and sign-consistent in 20-21 of
24 conformers — A53T LOWERS the A3D score over 45-95, opposite to pre-registered H1.
TANGO independently agrees (residues 52-56 fall 6.56 → 4.54 at pH 7.4). Two
mechanistically different predictors agree against the hypothesis; reported as such.

### Sensitivity, primary readout over 45-90

```
mutation effect, full-length   median -0.0078  20/24
mutation effect, truncated     median -0.0078  21/24
```

Truncation and interaction medians remain +0.0000. The mutation effect survives
exclusion of the boundary zone, so it is not a boundary artefact.

### Companion diagnostic, per-residue A3D at residue 53

```
WT_full    +0.9432 SD 0.4867     A53T_full   +0.8429 SD 0.4723
WT_1-103   +0.9847 SD 0.4785     A53T_1-103  +0.8736 SD 0.4686
res53 A53T-WT, full-length  median -0.1289  21/24
res53 A53T-WT, truncated    median -0.1289  23/24
Largest |A53T-WT| residues (full-length): 53(-0.100), 52(-0.056),
54(-0.050), 55(-0.036), 51(-0.027), 56(-0.021), 37(-0.014), 50(-0.012)
```

— i.e. the substitution perturbs a neighbourhood, not one residue, as A3D's 10 Å
aggregation radius predicts.

### A4D pH crossover (H2), shared-window mean over 45-95, n = 8 conformers

```
pH 5.0  WT_full +0.0814  A53T_full +0.0540  WT_1-103 +0.0642  A53T_1-103 +0.0349
pH 7.5  WT_full +0.1531  A53T_full +0.1254  WT_1-103 +0.1634  A53T_1-103 +0.1320
```

Mutation effect 8/8 sign-consistent and negative at BOTH pH values. Truncation
effect, WT: median -0.0040 at pH 5.0, +0.0112 at pH 7.5 — sign reverses between the
two pH points, which is the crossover direction H2 predicts. Small n; descriptive
only.

### Analysis table (5.5)

`05_analysis/analysis_table.csv` — 272 rows, long format. `unit_type` counts:
conformer 256, sequence 16. No `md_seed` rows exist, so no inferential test is
licensed anywhere in this study.

### Tail-distance diagnostic (descriptive, NOT pre-registered) — `tail_distance.py`

Minimum heavy-atom distance from residues 104-140 to the primary window 45-95, per
conformer, on the WT_full constructs:

```
median minimum distance 4.60 A, range [2.77, 22.14]
median 5 of 51 window residues within the 10 A A3D radius, range [0,21]
4 of 24 conformers have ZERO window residues in contact range
```

Cross-check against A3D: all 4 zero-contact conformers have an exactly zero
truncation effect (4/4); overall agreement 20/24.

**READING:** the tail IS in contact with the primary window in 20 of 24 conformers,
so the near-zero truncation effect is NOT the readout failing to see the tail.
Removing it changes per-residue scores by up to 1.35 units, but the sign of the net
effect on the window mean is conformer-specific and cancels across the ensemble.
Shielding of the NAC region by the C-terminal tail is transient and heterogeneous in
this ensemble, not a persistent structural feature.

### Limitation carried forward

H3 (interaction / additivity) is NOT tested. The interaction contrast is built from a
truncation effect that is itself sign-heterogeneous, so a near-zero interaction cannot
be read as evidence of additivity. MD would have resolved this and has been dropped
(see `99_deviations.md`).

### Files and scripts

Files: `05_analysis/PREREGISTRATION.md`, `phase_c_report.txt`, `analysis_table.csv`,
`contrasts_A3D.csv`, `diagnostics_res53.csv`, `diff_profile.csv`,
`tail_distance_summary.csv`, `tail_distance_perres.csv`.
Scripts: `shared_window.py`, `preregister.py`, `tail_distance.py`.

## Protocol 5.6 sensitivity check, 1-119 (2026-08-03) — PROVISIONAL

Pre-registered as an amendment in `99_deviations.md` BEFORE the constructs were built;
both agreement criteria were fixed in advance.

**Constructs.** WT_1-119 and A53T_1-119, 24 conformers each, built with
`build_1119.py` by deleting residues 120-140 from the SAME full-length FoldX-repaired
constructs used throughout. Verified: 119 CA atoms per file, residue 53 ALA/THR as
appropriate, conformer IDs one-to-one across all six construct sets.

**TRANSPORT — READ THIS BEFORE USING THESE NUMBERS.** Scored over a connection whose
TLS certificate expiry was deliberately bypassed; the certificate expired 2026-07-29
and had not been renewed. `a3d_batch.py --insecure-pinned` verifies the server's
SHA-256 certificate fingerprint against the value recorded 2026-08-03 and aborts on
mismatch, then bypasses ONLY the expiry check. Chain validation is off.

```
Pinned/confirmed fingerprint:
  4CE0B48BAC7CE4125688251F2EECE0D0499E36CAA03FC01768DF7B8C1BA6B228
```

This establishes continuity, not third-party attestation. THESE NUMBERS ARE
PROVISIONAL. Re-fetch after the certificate is renewed and compare; the re-fetched
version is authoritative. Scope: 1-119 only. Nothing in the 2x2 study proper, and no
pre-registered primary result, was retrieved this way — all of those predate the
certificate lapse and used verified transport.

**Settings.** Identical to the study proper: `stability_calculations=0`,
`dynamic_mode=0`, `aggregation_distance` at the server default (10), `--delay 15`.
Verified from the server's echoed settings at collect.

**OUTCOME (2026-08-05): NOT SCORED.** All 48 jobs were accepted by the server on
2026-08-03 (01:24Z and 01:26Z; job ids recorded in the two manifests) but every one
has remained in "pending" state for more than 48 hours, never advancing to "queue" or
"running". Sampled again 2026-08-05 01:26Z: 12/12 still "pending". The server's job
worker is stalled, which is a third concurrent fault on that host alongside the
expired certificate and the broken A4D upload endpoint. Waiting longer is not a
remedy; a collect timeout is not the issue.

NO 1-119 SCORES EXIST. Nothing below was computed. The section is retained because
the constructs, job ids and settings are part of the record and the check can be
resumed if the server recovers.

**Results.** `04_analysis/sensitivity_1119.txt` and `contrasts_1119.csv`. Agreement
criteria as fixed in the amendment:

1. **DIRECTION** — median(I_119) same sign as median(I_103), or both exactly zero
2. **HETEROGENEITY** — positive/negative/zero split of the truncation effect
   qualitatively similar between cut sites

CAUTION already flagged at pre-registration: median(I_103) is exactly zero, so
criterion 1 is likely to pass via the "both exactly zero" branch. That is a WEAK form
of agreement — it means both cut sites are equally uninformative about the
interaction, not that a real effect replicated. Criterion 2 carries the information;
read section [2] of the output, not the PASS/FAIL lines alone.

## Phase D — fibril Delta-Delta-G (2026-08-03)

MUTATION-ONLY READOUT. Nothing about truncation and no interaction term is claimed
from it (protocol 6.4).

**Structure.** 2N0A (Tuttle et al., solid-state NMR, "ATOMIC-RESOLUTION STRUCTURE OF
ALPHA-SYNUCLEIN FIBRILS"), downloaded from RCSB 2026-08-03. Contains NO MODEL/ENDMDL
records — single model as served, so no model was selected. Chains A-J (ten). Residue
53 verified ALA in all ten chains before mutation.

**Ordered core evidence** (logged because protocol 6.1's CHECK fails on this file —
see `99_deviations.md`): SHEET records span 38-55, 61-66, 70-78, 81-83, 88-97. Chain A
residues 104-140 lie 18.87 Å from chain B; the core packs at 1.80 Å.

**Primary run.** `2N0A_core.pdb` = 2N0A trimmed to residues 38-97, all ten chains
(`03_ddg/trim_core.py`), 11,630 atoms dropped. RepairPDB, then BuildModel
`--numberOfRuns=5`.

**Mutation string** (protocol 6.3's example is malformed — see deviations):

```
AA53T,AB53T,AC53T,AD53T,AE53T,AF53T,AG53T,AH53T,AI53T,AJ53T;
```

FoldX resolved all ten at residue indices 15, 75, 135, 195, 255, 315, 375, 435, 495,
555 (= 53-38 plus 60 per chain).

**RESULTS** (negative = more stable, FoldX convention):

```
                                  total        SD      per chain
    trimmed 38-97 (primary)      -5.663      0.052       -0.566 kcal/mol
    untrimmed 1-140 (cross-check)-5.807      0.011       -0.581 kcal/mol
    per-chain difference                                  0.014 kcal/mol
```

**Cross-check reading:** 0.014 kcal/mol is far inside FoldX's conventional ~0.5
kcal/mol error and smaller than the primary run's own run-to-run SD. Trimming did not
distort the local energetics at residue 53. The reason it agrees is that a MUTATION
Delta-Delta-G is computed on the same atom set before and after, so the unrestrained
regions appear in both terms and cancel. This does NOT extend to a truncation
Delta-Delta-G, which would compare different atom sets and carry an uncancelled
contribution from coordinates with no experimental restraint behind them.

**PERMITTED CLAIM (protocol 6.4):** A53T alters predicted fibril-core stability by
-0.57 kcal/mol per protofilament subunit.

**Note for the Discussion:** this is OPPOSITE in sign to the monomer readouts. A3D and
TANGO both place A53T as lowering aggregation propensity in the monomeric ensemble,
while FoldX places it as stabilising the assembled fibril. Different states, not
contradictory results, but it must be stated explicitly.

Files: `03_ddg/` (trimmed), `03_ddg/untrimmed/` (cross-check, with `repair.log` and
`build.log` retained).

---

# Part III — Novelty search and project reorganisation

## 2026-08-03 — NOVELTY SEARCH (protocol 10.4 / Appendix G items 3-4): BLOCKER CLEARED

PubMed + Europe PMC (full-text), 5 PubMed queries, ~20 Europe PMC phrase queries, 153
forward citations screened from Ohgita 2022 and Sorrentino 2018. Result is NOT a clean
negative: the doubly-perturbed chain HAS been built twice, incidentally — Sot et al.
Sci Rep 7:40859 (2017) built C-terminal deletions on an A53T background (no
WT-truncated control, so the factors are not separable), and Chlebowicz et al. Sci Adv
9:eadh3457 (2023) added E46K/H50Q/A53T to a 35-110 backbone in a cellular seeding
biosensor (supplementary fig. S3A). Neither crossed the factors in a design permitting
an interaction estimate; neither touched the monomeric ensemble. "First to
characterise the double perturbation" is NOT writable. Framing must rest on the
factorial characterisation, and the stronger novelty is the monomer/fibril sign
dissociation, for which no prior report was found.

**Deliverable 2:** the "faster than even A53T or any PTM" sentence is Sorrentino's
INTRODUCTION citing refs 35-41, not Sorrentino data. Verified against full text — that
paper runs no A53T comparison at all. Sentence must be dropped; cite Ohgita 2022 if
the ranking is wanted.

**Deliverable 3:** Li W et al. PNAS 2005;102(6):2162-2167 VERIFIED (PMID 15684072,
doi:10.1073/pnas.0406976102). Protocol flag cleared.

**OPEN RISK:** Ray et al. Nat Commun (2026) doi:10.1038/s41467-026-74627-3 — same
topic, same year, Buell/Galvagnion; full text paywalled and unread. Check Methods for
a combined construct before submission.

File: `06_manuscript/novelty_search.md`

## 2026-08-03 — NOVELTY SEARCH: OPEN RISK CLOSED

Supplied the Ray et al. Nat Commun (2026) PDF (doi:10.1038/s41467-026-74627-3).
Full text checked: NO COMBINED CONSTRUCT. Verified at the amino-acid sequence level,
not just from the construct list — the paper prints every sequence used, and parsing
them gives A30P/H50Q/G51D/A53T all full-length 140 aa, while the truncations (dC1-125
len 125, dC1-110 len 110, Core len 81) all carry wild-type Ala at position 53. The two
factors are never crossed; no additivity or interaction analysis anywhere.

Ray 2026 is a NEAR MISS, not a scoop, and is now the strongest independent support for
the framing: they conclude truncation >> point mutation and urge the field to look
"away from single point mutations", congruent with our monomer-ensemble result. It is
also a different observable (phase separation / condensate thermodynamics).

No open scoop risks remain from this search. Verdict unchanged otherwise: the double
perturbation was still built incidentally by Sot 2017 and Chlebowicz 2023, so no
first-ever claim is writable.

File: `06_manuscript/novelty_search.md` (section 2.2 [N3] updated)

Zenodo DOI: `10.5281/zenodo.21772425`

## 2026-08-05 — DIRECTORY LAYOUT CHANGED (twice, same day)

Final layout now in force:

```
00_ensemble/ 01_constructs/ 02_predictions/ 03_ddg/
04_analysis/  05_docking/  06_redox/  07_manuscript/
```

The empty `04_md/` was deleted and the tree renumbered contiguously. Earlier entries in
this logbook naming `05_analysis/` or `06_manuscript/` are LEFT AS WRITTEN — they
record where a file was when the entry was made. The mapping is in `99_deviations.md`
("DIRECTORY RENUMBERING" plus its correction entry).

`04_analysis/PREREGISTRATION.md` verified unchanged across both renames:

```
sha256 bb283709f772128a2560b82d8b2409912e7e3b6d6b5f059ff9f86b050e1286e5
```

---

# Part IV — Aim 2 / Phase H: cathepsin B docking

## Background: cleavage-site evidence (2026-08-05)

### 2026-08-05 — APPENDIX D ITEM 1 CLOSED: complete CtsB cleavage-site list

Source: McGlinchey & Lee, PNAS 112:9322 (2015), SI Appendix
(`pnas.1500937112.sapp.pdf`, 29 pp). Text extracted with pypdf; no OCR needed.

**TABLES USED.** Only panels using PURIFIED HUMAN CtsB were counted. CtsL and CtsD
panels and all lysosomal-extract panels were EXCLUDED, because extract digests cannot
attribute a cut to one protease.

```
Table S6A  CtsB + alpha-synm, 0.15 uM, 20 h, pH 5, 37 C   (7 fragments)
Table S7   CtsB + alpha-synm, 0.15 uM, 15/30/60 min       (3 time points)
```

**METHOD.** Each observed fragment "a-b" implies a cut at (a-1)/a when a > 1 and at
b/(b+1) when b < 140. Sites derived by script from the transcribed fragment tables,
not read off by eye.

**TWENTY CtsB SITES IMPLIED** (alpha-syn numbering, P1/P1'):

```
G7/L8      G14/V15    V26/A27    K34/E35    G36/V37
L38/Y39    K43/T44    H50/G51    G51/V52    T54/V55
K60/E61    Q62/V63    T64/N65    G73/V74    A90/A91
K96/K97    Q99/L100   G101/K102  E114/D115  E126/M127
```

**EIGHT LIE INSIDE THE 45-95 PRIMARY READOUT WINDOW:**

```
H50/G51  G51/V52  T54/V55  K60/E61  Q62/V63  T64/N65  G73/V74  A90/A91
```

(A cut i/i+1 is counted as inside when 45 <= i <= 94.)

**CONSEQUENCES FOR THE PROTOCOL**, all recorded before the NP pre-registration was
hashed and before any HADDOCK job was submitted:

1. The v2.1 protocol states A90/A91 is the CtsB site inside 45-95. It is one of EIGHT.
   G14/V15 and A90/A91 are both confirmed, so no peptide already chosen is
   invalidated, but the claim "the CtsB site inside the NAC window" must become "one of
   eight CtsB sites inside the window". The therapeutic framing gets STRONGER, not
   weaker.
2. N103/E104 is NOT a CtsB site in this dataset — confirmed by explicit check. It
   appears only in the CtsL panel (Table S6B, fragments 104-126 and 104-114). The
   pep_N103 negative control's premise HOLDS.
3. BUT the pep_N103 8-mer (residues 100-107) CONTAINS a CtsB site, G101/K102, two
   residues from the restrained scissile bond. The control is therefore not CtsB-inert.
   pep_G14, pep_A90 and pep_CT each contain exactly one CtsB site (their own) and no
   other; verified by script.
4. E114/D115 IS a CtsB site here (Table S6A: 97-114, 100-114, 102-114, and 115-126).
   This bears directly on Appendix D item 2 (Quintin et al., JBC 2023, E114). It is also
   a CtsL site in the same experiment (Table S6B: 104-114, 115-126), so E114 is not
   CtsB-specific.
5. A53 SITS AT P2 OF A CtsB SITE. Cleavage at T54/V55 has P1 = Thr54 and P2 = Ala53 —
   the residue mutated in Aim 1. CTSB's S2 subsite is its specificity-determining
   pocket. A53T therefore changes the P2 residue of a CtsB cleavage site. NOT ACTED ON
   YET; see `99_deviations.md` before any scope change.
6. The Appendix A note on S2 basic-P2 preference is reinforced. Of the eight in-window
   sites, only G51/V52 has a basic-ish P2 (His50); the rest are T, A, V, E, T. The
   Z-RR-AMC preference is largely not followed by these protein-substrate sites.

Derivation script and per-site table archived in `05_docking/` before hashing.

### 2026-08-05 — APPENDIX D ITEM 2 CLOSED: E114 is not attributed to CtsB

Source: Quintin S, Lloyd GM, Paterno G, Xia Y, Sorrentino ZA, Bell BM, Gorion K-M, Lee
EB, Prokop S, Giasson BI. "Cellular processing of alpha-synuclein fibrils results in
distinct physiological C-terminal truncations with a major cleavage site at residue Glu
114." J Biol Chem 299(8):104912 (2023). doi:10.1016/j.jbc.2023.104912. Read in full.

**THE DECIDING RESULT.** Cells incubated with PFFs were treated with cathepsin B, L and
K inhibitors, individually and combined. The inhibitors "did not have a major impact on
the formation of the F1 fragment (x-114 alpha-syn)". What CtsB and CtsL inhibitors DID
produce was accumulation of a different fragment, F3, cleaved at residue 122.

**VERDICT.** E114 is a major cellular truncation site, and purified CtsB can cut it in
vitro (McGlinchey Tables S6A and S13), but cleavage persists in cells when CtsB is
inhibited. NOT attributed to CtsB. Agreed manuscript wording is in section 1.4 of the
addendum.

**ALSO FROM THIS PAPER.** CtsB/L/K inhibitors likewise did not prevent the F2 (x-103)
fragment, consistent with AEP — independent support for the v2.1 correction that the
1-103 species of Aim 1 is not a CtsB product.

### 2026-08-05 — CtsB cleaves monomer and fibril at different sites

Found while checking Quintin's statement that CtsB cleaves alpha-syn at 122/123, which
is absent from the monomer panels. Source is SI Table S13, purified human CtsB against
PREFORMED FIBRILS, 0.15 uM, 20 h, pH 5, 37 C. Fragments: 1-140, 15-140, 15-122, 15-114,
20-114, 21-114, 133-140, 115-122.

**CtsB SITES ON FIBRILS (6):**

```
G14/V15  A19/E20  E20/K21  E114/D115  N122/E123  G132/Y133
```

NONE lies inside the 45-95 primary readout window. Compare 8 of 20 for the monomer.
Only G14/V15 and E114/D115 are shared between the two states. A90/A91 — the site the
Aim 1 ↔ Aim 2 link rests on — is MONOMER-ONLY.

**INTERPRETATION.** The NAC core is the fibril spine: buried, hydrogen-bonded, and
unreachable by a protease. CtsB is confined to the termini on fibrils.

**WHY THIS MATTERS TO THE PAPER.** It mirrors Aim 1's headline monomer/fibril
dissociation (A53T lowers monomer aggregation propensity while stabilising the fibril
core). Two independent readouts now say the monomer and the fibril behave as different
molecules. It also bounds the NP2 premise: cathepsin B delivery is plausible against
monomeric alpha-synuclein in the aggregation core, but against formed fibrils it can
only reach the termini. Recorded in addendum section 1.4b.

**CONSEQUENCE FOR PHASE H.** pep_N122 (119-126), which had been proposed on 2026-08-05
as a clean CtsB-free negative control on the strength of the monomer list, is REJECTED:
N122/E123 is a CtsB fibril site. pep_N103 is kept. Monomer and fibril site lists are
held separately in `ctsb_sites.py` and are never pooled.

## Structure preparation (2026-08-05)

### 2026-08-05 — Legacy CTSB structures from `asyn_project_og` assessed

Three files supplied from the v1 project tree, dated 2026-07-23:

```
ctsb_active.pdb   chains A(1-47) + B(50-254), 1938 atoms, 0 HETATM, 2 TER
ctsb_C29A.pdb     same, 1937 atoms, A29 = ALA
pctsb_1PBH.pdb    procathepsin B, 3.2 A, single chain, 3015 atoms
```

All catalytic and occluding-loop landmarks correct in the first two (A22 ASP, A23 GLN,
A29 CYS/ALA, B110/B111 HIS, B199 HIS, B219 ASN, B221 TRP, B245 GLU).

**C29A CONSTRUCTION VERIFIED CORRECT BY ATOM-LEVEL DIFF.** Exactly one atom removed
(A29 SG); every other atom identical in coordinates, occupancy, B-factor and order; no
A29 atom moved. That is deletion, not rebuilding — it satisfies protocol H1.3.

**BUT: NO PROVENANCE.** Both files are stripped of all header records except CRYST1. No
source entry, no method, no date, no chain-selection record. 29 atoms carry ZERO
OCCUPANCY, in heavy-chain residues 50, 51, 253 and 254 — the chain termini, none
restrained and none in the occluding loop.

**DECISION: REGENERATE FROM 1CSB WITH `prep_ctsb.py`**, then diff against these as a
cross-check. The NP pre-registration hashes its input structures, and a hash over a file
whose origin cannot be stated is not provenance. 1PBH is NOT used — the propeptide
occupies the active-site cleft, which is the whole point of a zymogen, and 3.2 Å is well
below 1CSB's 2.0 Å.

### 2026-08-05 — Phase H, step H1: cathepsin B prepared from 1CSB

Source: RCSB 1CSB, downloaded 2026-08-05 from `https://files.rcsb.org/download/1CSB.pdb`

```bash
python3 prep_ctsb.py --pdb 05_docking/structures/1CSB.pdb \
                     --outdir 05_docking/structures
```

Result: ALL CHECKS PASSED, exit 0.

**INPUT INVENTORY.** 3876 ATOM lines; 594 HETATM (CA030 inhibitor + waters), all
discarded. Chains present A, B, D, E — the two copies of the two-chain mature enzyme.
Copy 1 (A+B) used, per protocol H1.2 default.

**CHAIN COMPOSITION.** Light chain A: first 1, last 47, 47 residues. Heavy chain B:
first 50, last 254, 205 residues. No internal gaps in either chain; no overlap in
numbering. The 47→50 break is the excised maturation dipeptide 48-49 and is expected.

**ZERO-OCCUPANCY ATOMS.** 29 atoms across 4 residues, all in chain B: VAL50, SER51,
THR253, ASP254 — i.e. the two residues at each terminus of the heavy chain, which are
poorly ordered. NONE is a restrained residue and none lies in the occluding loop
(102-128), so all four PASS. Recorded because a zero-occupancy coordinate is a position
the depositors could not place with confidence, and Phase H must not restrain one.

**LANDMARKS, all PASS:** A22 ASP, A23 GLN, A29 CYS, B110 HIS, B111 HIS, B116 ARG, B199
HIS, B219 ASN, B221 TRP, B224 ASP, B245 GLU.

**OUTPUTS.**

```
CTSB_wt.pdb    1938 atoms, 0 altloc dropped, 2 TER records
CTSB_C29A.pdb  1937 atoms (exactly one fewer: A29 SG deleted, CYS->ALA)
sha256  d7df226634df258219227edc81dc0f6fe6c79e8a8f62ebc35318c6d44ea57123  CTSB_wt.pdb
sha256  d5a0d72b039c0d0a0ccb0f8de600aeeb829194f964b790abba69813564c6af3a  CTSB_C29A.pdb
```

Full log: `05_docking/structures/prep_ctsb.log`

**CROSS-CHECK AGAINST THE LEGACY v1 STRUCTURES.** The regenerated files were compared
residue by residue against `asyn_project_og/00_structures/ctsb_active.pdb` and
`ctsb_C29A.pdb` (2026-07-23, provenance-stripped):

```
same 252 residues, same residue keys                    YES
every residue has the identical ATOM SET                YES (0 differ)
every atom identical in x/y/z, occupancy and B-factor   YES (0 differ)
atom ORDER within residue differs                       44 residues
```

The two workflows produced the SAME STRUCTURE. The only difference is the order of
side-chain atoms within 44 residues — the legacy files list, e.g., CD2 before ND1 in
histidine and NE2 before OE1 in glutamine, the signature of a tool that rewrote atom
order. Six restrained residues are affected (A23, B110, B111, B199, B219, B221) but only
in ordering; coordinates are identical, and HADDOCK resolves atoms by name, so this is
cosmetic.

The regenerated files preserve 1CSB's deposited atom order and carry a full provenance
log, so THEY are the files of record and the ones the NP pre-registration will hash. The
legacy files are retained only as the successful cross-check recorded here. 1PBH
(procathepsin B) is NOT used: its propeptide occupies the active-site cleft, and it is
3.2 Å against 1CSB's 2.0 Å.

## Peptides and run-matrix decisions (2026-08-05)

### 2026-08-05 — Two Phase H decisions taken, both before any peptide was built

**pep_SCR BUILD METHOD — default accepted.**

```
backbone      pep_A90, residues 87-94, conformers c0001/c0217/c0433
numbering     inherited 87-94, so pep_SCR's P1 is residue 90
tool          PyMOL 3.1.8, mutagenesis wizard, headless
              (/Applications/PyMOL.app/Contents/bin/pymol)
rotamer       most-probable, taken as offered, no manual selection
refinement    NONE - no minimisation, no sculpting, no relaxation
order         N->C, residues 87 through 94, one session
```

Rationale for taking the most-probable rotamer without inspection: any rule that allows
looking at the result and choosing again allows the control to be tuned. Recorded in the
pre-registration before building.

**EXPLORATORY PAIR E1/E2 — approved and declared.**

```
E1  CTSB_wt + pep_T54_WT    51-58  GVATVAEK  P2 = Ala53
E2  CTSB_wt + pep_T54_A53T  51-58  GVTTVAEK  P2 = Thr53
```

Both extracted from Aim 1's existing paired construct sets, NOT mutated in silico.
Sequences verified in all three conformers on 2026-08-05. Declared EXPLORATORY in
`99_deviations.md` before submission; tests no hypothesis; no support criterion by
design; lettered E1/E2 rather than 8/9; output labelled `EXPLORATORY_` and written to
`explor_geom_*.csv`. Run count is now seven pre-registered + two exploratory = nine, and
that is the ceiling.

**PYMOL INVOCATION NOTE.** `pymol` is NOT on PATH on this machine; PyMOL 3.1.8 is
installed as `/Applications/PyMOL.app`. The headless binary is
`/Applications/PyMOL.app/Contents/bin/pymol` and all protocol commands have been updated
to use it. Extraction verified 2026-08-05 on c0001: pep_A90 → SIAAATGF, 8 CA, OXT 0;
pep_CT → YQDYEPEA, 8 CA, OXT 1.

### 2026-08-05 — pep_SCR sequence generated from the pre-registered seed

```
Command: random.seed(20260804); random.shuffle(list("SIAAATGF"))
Python 3 (Anaconda), stdlib random.
RESULT: pep_SCR = GFSAATIA
```

Composition-matched to pep_A90 (verified) and not identical to it: 5 of 8 positions
differ. Generated ONCE, from the seed recorded in advance. No alternative scramble was
generated and none was inspected before this one.

**ALIGNMENT AGAINST pep_A90, residues 87-94:**

```
        87 88 89 90 | 91 92 93 94
    A90  S  I  A  A |  A  T  G  F
    SCR  G  F  S  A |  A  T  I  A
    diff .  .  .  = |  =  =  .  .
```

**NOTE, FLAGGED BEFORE ANY RUN:** the shuffle happened to leave residues 90, 91 and 92
unchanged (Ala, Ala, Thr). Residues 90 and 91 are P1 and P1' — the two residues DECLARED
ACTIVE in the docking restraints. pep_SCR therefore carries the same restrained residue
types as pep_A90, and differs only in the flanking positions 87, 88, 89, 93, 94.

**CONSEQUENCE FOR WHAT THE CONTROL TESTS.** pep_SCR as realised tests whether the
FLANKING sequence affects docked geometry while the scissile-bond residues are held
constant. It does NOT test scissile-bond identity. This must be stated in the Methods and
the figure legend, and the control must not be described as testing
sequence-independence in general.

Decision on whether to keep this seed or amend the scramble rule is pending and will be
recorded before the pre-registration is hashed. Nothing has been run; no docking model of
any peptide exists.

### 2026-08-05 — pep_SCR built

Script: `build_pep_scr.py` (project root), run as

```bash
/Applications/PyMOL.app/Contents/bin/pymol -cq build_pep_scr.py
```

PyMOL 3.1.8, mutagenesis wizard, headless. Target GFSAATIA, hard-coded in the script from
the pre-registered seed so no other scramble can be produced.

Positions mutated: 87, 88, 89, 93, 94. Left untouched: 90, 91, 92 (which includes P1 and
P1', both RESTRAINED — see the disclosure entry above). Residue 94 → ALA reported "no
rotamers found in library", which is correct: alanine has no rotamers. Most-probable
rotamer taken as offered throughout; the script never selects a frame, and runs headless
so nothing can be inspected and reconsidered.

**OUTPUT, all three verified:** seq GFSAATIA, 8 CA, residues 87-94, OXT 0.

```
pep_SCR_c0001.pdb   max backbone shift 0.099 A
pep_SCR_c0217.pdb   max backbone shift 0.116 A
pep_SCR_c0433.pdb   max backbone shift 0.137 A
```

**BACKBONE SHIFT — MEASURED, NOT ASSUMED.** The recorded method said "no backbone
relaxation". That is true in the sense that no minimisation, sculpting or relaxation was
run, but it is NOT true that the backbone is unchanged: PyMOL's wizard superposes a
rotamer template rather than editing side chains in place, and the fit is inexact.
Displacements are confined to the five mutated residues and reach 0.137 Å — far below the
coordinate uncertainty of a 2.0 Å structure, and far below what HADDOCK's own sampling
moves. The method description in the protocol and the pre-registration has been corrected
to state this explicitly, and `build_pep_scr.py` now measures the shift on every run and
FAILS above 0.30 Å, which would indicate that something had refined the structure.

Corrected before the pre-registration was hashed; no run had been submitted.

## HADDOCK interface, histidines and protonation (2026-08-05 → 2026-08-10)

### 2026-08-05 — HADDOCK 2.4 interface inventory (Appendix D item 4)

Recorded from the submission form as displayed to this account, before any PDB had been
uploaded. Server: wenmr.science.uu.nl/haddock2.4, Bonvin lab.

**TWO TABS:** "Input parameters" and "Docking parameters".

**INPUT PARAMETERS TAB, complete field list:**

```
Job name *                        (free text, required)
Number of molecules               (dropdown, set to 2)
Molecule 1 - input
    Which chain of the structure must be used? *   dropdown, default All
        help text: "Only atoms with the specified chain ID will be
        considered"
    PDB structure to submit *                      file upload
        help text: "Files in PDB or mmCIF format only"
    What kind of molecule are you docking? *       dropdown, default
        "Protein or Protein-Ligand"
    Do you want to coarse-grain your molecule?     toggle, OFF
        help text: "Convert all-atom structures into Martini
        coarse-grained ones."
    Is it a cyclic peptide?                        toggle, OFF
Molecule 2 - input                                 same field set
```

**DOCKING PARAMETERS TAB, section list:** Distance restraints; Sampling parameters;
Clustering parameters; Dihedral and hydrogen bond restraints; Noncrystallographic
symmetry restraints; Symmetry restraints; Restraints Energy constants (with sub-blocks
for unambiguous, ambiguous, hydrogen-bond and dihedral-angle restraints, plus
radius-of-gyration); Karplus couplings; Pseudo Contact Shifts restraints; Relaxation
Anisotropy restraints; Energy and interaction parameters (OPLSX nonbonded, cdie/rdie
dielectric, epsilon constants, intermolecular scaling for rigid-body EM); Scoring
parameters (Evdw / Eelec / Edesol weights per stage).

**ACCESS LEVEL.** The form carries a standing notice that the "EASY" access level exposes
only a reduced parameter set and that docking parameters can be changed only at "EXPERT"
or "GURU" level. Access level must be confirmed and recorded before run 1; it determines
whether the settings freeze required by H3.3 is even expressible.

**\*\*\*NO HISTIDINE PROTONATION FIELD APPEARS IN EITHER TAB.\*\*\***

This is not yet conclusive. The form was inspected with NO PDB uploaded, and a
per-residue protonation control cannot be rendered before the server has parsed a file
and knows which residues are histidines. The check must be repeated AFTER uploading
`CTSB_wt.pdb`. Until then Appendix D item 4 stays OPEN, and H5 (runs 6 and 7) cannot be
submitted, because that contrast is defined as differing ONLY in the His110/His111 states.

**THREE INPUT-TAB SETTINGS THAT MATTER AND ARE EASY TO GET WRONG:**

1. "Which chain of the structure must be used?" MUST remain "All" for `CTSB_wt.pdb`.
   Mature cathepsin B is a TWO-CHAIN enzyme (light A 1-47 + heavy B 50-254). Selecting a
   single chain would silently discard the heavy chain, taking with it His110, His111,
   His199, Asn219, Trp221 and Glu245 — six of the nine restrained residues — and the
   inter-chain Asp22-His110 salt bridge that holds the occluding loop closed.
2. "Do you want to coarse-grain your molecule?" MUST stay OFF. Martini beads have no SG
   and no backbone carbonyl carbon, so `d_cat` and `d_cat_cb` would not exist. This also
   would have quietly reintroduced the coarse-graining that Aim 3 was withdrawn to avoid.
3. "Is it a cyclic peptide?" MUST stay OFF for all seven peptides. They are linear
   fragments; cyclising would fabricate a bond and, for pep_CT, destroy the free
   C-terminal carboxylate that `d_ct` measures.

### 2026-08-05 — Histidine assignment fixed for all nine runs

`CTSB_wt.pdb` contains EIGHT histidines, enumerated from the file:

```
chain A: His45
chain B: His97, His110, His111, His145, His190, His199, His239
```

**ASSIGNMENT OF RECORD:**

**His110, His111 (occluding loop) — THE H5 VARIABLE**

```
runs 1-5, E1, E2, run 6  : doubly protonated (positively charged)
run 7                    : neutral
```

Rationale: protocol H1.4. Asp22-His110 salt bridge intact and loop closed at pH 5.0;
His110 deprotonated and the latch weakened at 7.4. These are the ONLY two residues
permitted to differ between runs 6 and 7.

**His199 (catalytic general acid/base) — PROTONATED IN EVERY RUN**

```
all nine runs            : doubly protonated (positively charged)
```

Rationale: in papain-family cysteine proteases the catalytic Cys and His exist as a
thiolate-imidazolium ION PAIR, which raises the His pKa well above 7. Leaving His199
neutral would model a catalytically incompetent enzyme. This is the same physical picture
as H6/J1, which predicts Cys29 is >99% thiolate at BOTH pH 5.0 and 7.4 — the thiolate and
the imidazolium are two halves of one statement, and the study must not assert one and
model the other. Held identical in run 5 (C29A) as well: the mutant has no thiolate and
therefore no ion pair, but changing His199 between runs 2 and 5 would confound the very
comparison run 5 exists to make.

**His45, His97, His145, His190, His239 (non-catalytic, not in the loop)**

```
all nine runs            : identical, value TO BE PINNED
```

Procedure: submit the topology-generation step ONCE, read the state the server assigned
to each of these five, record them here verbatim, and then hold those exact values fixed
for all nine runs — either by setting them explicitly if the interface permits, or by
verifying from each run's `job_params.json` that the same states were used. Rationale:
what these five ARE matters far less than that they are the SAME in every run. The failure
mode H5 must avoid is the server reassigning them differently at pH 5.0 and pH 7.4, so
that runs 6 and 7 differ by more than the two residues under test while still looking like
a clean two-level contrast.

**VERIFICATION AT ANALYSIS TIME.** `job_params.json` is retained for every run (H3.3).
Before any H5 fraction is reported, diff the histidine block of run 6 against run 7 and
confirm that His110 and His111 are the only differences. If anything else differs, H5 is
uninterpretable and that is reported rather than worked around.

### 2026-08-05 — HADDOCK post-upload inspection: items 4 and 4b answered

`CTSB_wt.pdb` uploaded as Molecule 1, `pep_G14_ens3.pdb` as Molecule 2. NOTHING WAS
SUBMITTED; the form was inspected and abandoned.

**(1) ACCESS LEVEL = EASY.** Confirmed by the notice on both molecule panels: "At the easy
level, you must supply active and/or passive residues for your first protein." Item 4b
closed.

**(2) NO HISTIDINE PROTONATION CONTROL EXISTS AT THE EASY LEVEL.** The Molecule 1
parameters panel, rendered AFTER the PDB was parsed, contains only:

```
interactive sequence viewer
Active residues (directly involved in the interaction)   [text]
Remove buried active/passive residues from selection      ON
Minimum percentage RSA to consider a residue accessible   15.0
Passive residues (surrounding surface residues)           [text]
Automatically define passive residues around the active   ON
Radius around active residues                             6.50 A
Automatically define surface residues as passive          OFF
Minimum RSA to define surface neighbours as passive       40.0
[Visualize residues]
```

Molecule 2 carries the identical field set. Combined with the earlier inventory of the
Docking parameters tab, all three tabs have now been inspected both before and after
upload. There is no protonation control. Item 4 closed with a NEGATIVE answer.

RECORD THESE AS THE SETTINGS OF RECORD. At EASY level the docking parameters cannot be
altered, so every run necessarily uses identical server defaults. The H3.3 settings freeze
is therefore satisfied automatically — an unintended benefit of the access restriction, and
it must be described that way rather than claimed as a deliberate control.

**(3) `prep_ctsb.py` INDEPENDENTLY VALIDATED BY THE SERVER.** HADDOCK's sequence viewer
reports Molecule 1 as 254 residues and renders:

```
     1 LPASFDAREQ WPQCPTIKEI RDQGSCGSCW AFGAVEAISD
    41 RICIHTN--V SVEVSAEDLL TCCGSMCGDG CNGGYPAEA(W)
    81 NFWTRKGLVS GGLYESHVGC RPYSIPPCEH HVNGSRPPCT
   121 GEGDTPKCSK ICEPGYSPTY KQDKHYGYNS YSVSNSEKDI
   161 MAEIYKNGPV EGAFSVYSDF LLYKSGVYQH VTGEMMGGHA
   201 IRILGWGVEN GTPYWLVANS WNTDWGDNGF FKILRGQDHC
   241 GIESEVVAGI PRTD
```

This matches `CTSB_wt.pdb` residue for residue, including the "--" at positions 48-49. The
server therefore accepted the two-chain mature enzyme as ONE molecule spanning 1-254 with
the excised maturation dipeptide as a genuine gap — exactly the construction H1.1 requires,
confirmed by a tool with no knowledge of our intent. Molecule 2 read as 8 residues, AKEGVVAA
from position 11 = pep_G14.

**(4) CONSEQUENCE FOR H5.** Runs 6 and 7 are defined as differing ONLY in the His110/His111
protonation states. At EASY level those states cannot be set, so H5 AS SPECIFIED CANNOT BE
RUN. Decision recorded in `99_deviations.md` before the pre-registration is hashed.

### 2026-08-05 — Neutral-tautomer choice determined from the structure, and the Asp22-His110 salt bridge confirmed directly

The HADDOCK panel offers HISD / HISE / HIS+ per histidine. The protocol had only ever said
"neutral" for the pH 7.4 condition, which is under-specified: HISD (proton on ND1) and HISE
(proton on NE2) are different molecules. Resolved on geometry rather than by convention,
measured on `CTSB_wt.pdb`:

```
His110 ND1 -> Asp22 OD1   4.75 A
His110 NE2 -> Asp22 OD1   2.65 A     <-- the contact
His111 ND1 -> Asp22 OD1  11.43 A
His111 NE2 -> Asp22 OD1  10.07 A     <-- His111 is not involved
```

1. **THE Asp22-His110 SALT BRIDGE IS PRESENT AND MEASURED:** 2.65 Å between His110 NE2 and
   Asp22 OD1. The protocol cites this inter-chain latch from Nagler et al. 1997 as
   literature; it is now confirmed in the actual prepared coordinates. It is also a further
   check that keeping BOTH chains was correct — Asp22 is in the light chain and His110 in the
   heavy chain, so a single-chain upload would have destroyed it.
2. **TAUTOMER OF RECORD for the pH 7.4 condition: HISE for His110.** The proton sits on NE2,
   the nitrogen facing Asp22, so HISE preserves the hydrogen bond while removing the positive
   charge — which is exactly the physical change the pH 7.4 condition is meant to represent.
   HISD would additionally break the contact and would confound charge with geometry.
3. **His111** is 10 Å from Asp22 and its tautomer is NOT determined by this contact. HISE is
   chosen for consistency with His110. This is an ARBITRARY BUT FIXED choice and is recorded
   as such; it is held identical in every run in which His111 is neutral.

**ASSIGNMENT IN SERVER VOCABULARY:**

```
His110  runs 1-6, E1, E2 : HIS+     run 7 : HISE
His111  runs 1-6, E1, E2 : HIS+     run 7 : HISE
His199  every run        : HIS+     (thiolate-imidazolium ion pair)
His45, 97, 145, 190, 239 : pinned to whatever the server assigns,
                           verified identical across runs
```

### 2026-08-10 — HADDOCK 2.4 manual read: four corrections, one of them unblocks H5

Sources: bonvinlab.org/software/haddock2.4/{manual,pdb,run,docking} and the HADDOCK2.4
protein-peptide tutorial (p53 peptide / MDM2, molmod_online).

**(1) HISTIDINE PROTONATION IS A `run.cns` PARAMETER, NOT A MISSING FEATURE.** Manual,
`run.cns` "histidine patches" block:

```
{* Automatically define histidine protonation state based on
   energetics *}
{===>} autohis=true;
{* Patch to change doubly protonated HIS to singly protonated
   histidine (HD1) *}
{===>} numhisd_1=0;  hisd_1_1=0;  ...
```

And decisively:

> "If this automatic option is turned off (autohis=false), you should specify the
> protonation state of histidines for each protein. If not defined all histidines will be
> protonated and thus carry a net positive charge."

THIS EXPLAINS THE HISD / HISE / HIS+ DROPDOWN EXACTLY:

```
HIS+  = NO patch applied. The CNS topology builds histidine
        DOUBLY PROTONATED by default, so "no patch" IS the charged
        imidazolium form.
HISD  = patch, neutral, proton on ND1.
HISE  = patch, neutral, proton on NE2.
```

CONSEQUENCE: H5 IS FULLY RUNNABLE AT GURU LEVEL. The capability gate declared on
2026-08-05 is OPEN. The earlier conclusion that "no histidine protonation control exists"
was wrong: it is not absent, it is gated behind `autohis=false`, which EASY does not
expose.

CONSEQUENCE 2, and it is not optional: `autohis` DEFAULTS TO TRUE. Left at the default the
server picks states "based on energetics" per run, and runs 6 and 7 could then differ at
histidines other than 110/111 while still presenting as a clean two-level contrast.
`autohis` MUST be set false and all eight histidines specified explicitly. This is exactly
the confound the pre-registration was written to forbid, and the manual shows the default
behaviour would have caused it silently.

**(2) DEFAULT SAMPLING IS TOO LOW FOR AN ENSEMBLE.** HADDOCK divides sampling across
ensemble combinations: with sampling X, n peptide conformers and m protein conformers, each
pair is sampled X/(n*m) times. With the default 1000 and our 3 conformers that is 333 per
conformer. The documented rule is "1000 rigid-body models per member of the ensemble", and
the protein-peptide tutorial uses 10000 / 400 / 400. ADOPTED: it0 = 10000, it1 = 400, water
= 400, identical in all runs. This also raises n per run from ~200 to 400 measured models.

**(3) CLUSTERING DEFAULTS ARE FOR PROTEIN-PROTEIN, NOT PEPTIDES.** "The default cutoff of
7.5A (interface-ligand RMSD) was optimized for protein-protein docking and is very likely
too large in the case of protein-peptide complexes." Peptide guidance: RMSD clustering, 5.0
Å, minimum cluster size 4. The form was showing FCC at 0.60. ADOPTED: RMSD, 5.0 Å, min size
4. Note this does not change our readout, which is computed over ALL water-refined models
rather than cluster representatives; it is set correctly because the system is a peptide.

**(4) ENSEMBLE FORMAT CONFIRMED.** Manual: ensembles are concatenated multi-model files
(tutorial uses pdb_mkensemble); each member must end with END and "does not contain any
SEGID". Our `make_ensembles.py` output matches: MODEL/ENDMDL blocks, terminal END, blank
segid columns.

**(5) PEPTIDE ACTIVE RESIDUES — WE DEVIATE FROM THE TUTORIAL, DELIBERATELY.** The tutorial
advises defining active residues on the protein only and making the whole peptide passive,
because normally nothing is known about which peptide residues contact. Our design restrains
P1 and P1' ONLY, because "this bond, at this site" IS the hypothesis (protocol H3.2). The
deviation is intentional and already justified; it is recorded here so it is not mistaken
for an oversight.

**(6) HIS 107 / HIS 146 EXPLAINED AS STALE.** The form screenshot taken after the histidine
list was seen shows "PDB structure to submit: No file chosen" — the form had been reset.
Neither `CTSB_wt.pdb` nor raw 1CSB has a histidine at 107 or 146 (both are PRO and TYR
respectively, in every chain), and no uniform renumbering maps both onto real histidines.
The list was therefore not derived from our structure. RESOLUTION: submit fresh, and verify
the histidine list reads exactly 45, 97, 110, 111, 145, 190, 199, 239 before setting
anything.

## Runs, audit and pre-registration seal (2026-08-10)

### 2026-08-10 — Phase H runs complete: audit against the pre-registration

Nine `job_params.json` files retrieved. `audit_runs.py` (`05_docking/`) verifies every run
against the pre-registration from the server's own record.

**PASSED:**

- all nine runs uniquely identified BY CONTENT (enzyme residue 29 identity, peptide
  coordinate hash, histidine states), independent of job name
- uploaded coordinates == local files for all 9 runs × 2 molecules (18/18 ATOM-record
  hashes match)
- `structures_0` = 10000 and `structures_1` = 400 in every run
- clustering RMSD / 5.0 Å / min size 4 in every run
- `autohis = False` in every run, both molecules
- `filter_buried = False` in every run (Cys29 survived; all nine enzyme active residues
  intact in all nine runs)
- terminal charges: enzyme N+/C- ON everywhere; peptides OFF/OFF except pep_CT which has
  C-terminus charged in runs 6 and 7 only
- all eight histidines explicitly patched in every run, states exactly as pre-registered
- THE H5 CONTRAST IS CLEAN: runs 6 and 7 differ at His110 and His111 and at no other
  histidine

**FAILED:**

- `waterrefine` = 400 in run 1, 200 in the other eight. See `99_deviations.md`.
  Resolution: run 1 truncated to its top 200 by HADDOCK score, declared before any `d_cat`
  was computed.

HADDOCK version reported by the server: v2.4-2022.01 (haddock_dir `.../haddock2.5`).
iniseed 917 for run 1; record per run.

### 2026-08-10 — Pre-registration sealed: section 7 filled and document hashed

```
04_analysis/PREREGISTRATION_NP.md
    Written:  2026-08-10 13:41:57
    sha256    9bcc444c4e24cb84d8b8aa566845b4ea2a2031bd76cba84c9f68f3493455cecf
    verified matching the hash recorded in this logbook.
```

Recorded hash line, as logged:

```
PREREGISTRATION_NP.md hash: 9bcc444c4e24cb84d8b8aa566845b4ea2a2031bd76cba84c9f68f3493455cecf  04_analysis/PREREGISTRATION_NP.md (2026-08-10 13:41:57)
```

Section 7 now contains 35 input hashes and

```bash
python3 preregister.py --manifest np --verify
```

passes: "Checked 35 input file(s) ... All inputs match." The 35 are 24 single-structure
PDBs, 7 peptide ensembles, and the four scripts in the provenance chain (`prep_ctsb.py`,
`build_pep_scr.py`, `05_docking/make_ensembles.py`, `dock_geometry.py`).

**THE TIMING CAVEAT STANDS AND IS NOT ERASED BY THIS.** Section 7 and this hash were
completed AFTER the nine runs were submitted, not before. See `99_deviations.md`, "SECTION
7 WAS NEVER FILLED, AND THE LOGGED DOCUMENT HASH IS STALE". Input provenance for the runs
is established independently from HADDOCK's own record of the uploaded coordinates, not
from this manifest.

### 2026-08-10 — Hypotheses, thresholds and support criteria: authoritative snapshot

Reproduced here in final form, as sealed in `04_analysis/PREREGISTRATION_NP.md` (sha256
`9bcc444c...`). The hypotheses are WORD-FOR-WORD as first written on 2026-08-05 and were
never reworded; only feasibility and settings changed after that date.

**HYPOTHESES**

- **H4 (engagement).** Peptides centred on cleavage sites reported for cathepsin B
  (G14/V15, A90/A91) will reach attack-competent geometry — Cys29 SG within 4.0 Å of the P1
  carbonyl carbon — in a larger fraction of docked models than a peptide centred on a site
  attributed to a different protease (N103/E104) or a composition-matched scrambled peptide.
- **H5 (occluding-loop anchoring).** The genuine alpha-syn C-terminal peptide (133-140) will
  show a larger fraction of models with its C-terminal carboxylate anchored within 4.0 Å of
  a His110/His111 nitrogen when those histidines are protonated than when they are neutral.
- **H6 (redox compatibility).** The catalytic Cys29 of cathepsin B will be predicted to be
  predominantly thiolate at both pH 5.0 and pH 7.4, i.e. the two nanoparticles are predicted
  to be antagonistic rather than orthogonal at the point of co-delivery.
- **Direction-agnostic clause.** H4 and H5 are directional predictions that can fail. A
  failure is a result and will be reported as one.

**THRESHOLDS**

```
d_cat = Cys29 SG -> P1 carbonyl carbon
  attack-competent   d_cat <= 4.0 A
  near-attack        4.0 < d_cat <= 6.0 A
  not engaged        d_cat > 6.0 A
  undefined          not measurable - counted SEPARATELY, never folded
                     into "not engaged"
d_cat_cb = residue-29 CB -> P1 carbonyl carbon. Run 5 only. Distribution
  (min/median/max). NO threshold, NO fraction, by design.
d_ct = nearest His110/His111 (ND1, NE2) -> nearest C-terminal carboxylate
  O (OXT, O).  anchored d_ct <= 4.0 A.  Interpretable for pep_CT ONLY.
```

**SUPPORT CRITERIA**

```
f = attack-competent models / models with MEASURABLE d_cat. Undefined
  models are excluded from the denominator and their count reported
  alongside every fraction.
H4 SUPPORTED         min(f at G14, f at A90) - max(f at N103, f at SCR)
                     >= 0.20 in absolute terms.
H4 PARTIALLY         the 0.20 margin met by one CtsB site but not the
                     other; reported as a split outcome, naming which,
                     and NOT resolved in either direction.
H4 NOT SUPPORTED     neither CtsB site clears the margin, or any control
                     equals or exceeds either CtsB site.
H5 SUPPORTED         pep_CT anchoring fraction higher with His110/111 as
                     HIS+ (run 6) than as HISE (run 7).
H5 NOT SUPPORTED     otherwise. Even if supported, this is a STRUCTURAL
                     prediction; the functional exo/endo pH switch is
                     disputed and is not claimed.
H6 SUPPORTED         predicted thiolate fraction > 90 % at BOTH pH values,
                     using both the PROPKA/H++ prediction and the
                     literature pKa.
RUN 5                not a test of H4, contributes no f. Read by comparing
                     its d_cat_cb distribution against run 2's.
E1 / E2              EXPLORATORY. No support criterion, no threshold, no
                     predicted direction, by design. Reported whatever
                     they show, including nothing.
```

**DENOMINATOR NOTE.** n = 200 water-refined models per run, uniform across all nine after
run 1 was re-run at waterrefine 200 (job 746074). The pre-registered value was 400; see
`99_deviations.md`. n is stated in every table and figure legend.

### 2026-08-10 — Archive inventory

Downloaded to `05_docking/` (NOT `04_analysis/`), already renamed to protocol run
numbers, which corrects the server's misnumbering of run 5:

```
745586-run2_wt_pepA90.tgz     745599-run5_C29A_pepA90.tgz
745592-run3_wt_pepN103.tgz    745624-run6_wt_pepCT.tgz
745595-run4_wt_pepSCR.tgz     745761-run7_wt_pepCT.tgz
```

Note the results-archive job id is one or two higher than the corresponding
`job_params` id in every case; both are recorded.

NOT YET DOWNLOADED: run 1 (job 746074, still running), E1 (745762), E2 (745765). Six of
nine archives in hand.

## Extraction and analysis (2026-08-11)

### 2026-08-11 — Phase H archives extracted (8 of 9)

Script: `05_docking/extract_runs.py`. Layout of the server archives:

```
<job>-<name>/structures/it0/          ~10000 rigid-body models + seeds
<job>-<name>/structures/it1/          semi-flexible models
<job>-<name>/structures/it1/water/    200 water-refined models  <- THE DATA
<job>-<name>/job_params.json, run.cns, file.list, *-sorted.stat
```

Each archive holds ~22168 entries.

EXTRACTED to `05_docking/runs/run<N>/water/`: 200 models per run, plus `job_params.json`,
`run.cns`, `file.list`, `file.nam_haddock-score`, `structures_haddock-sorted.stat`,
`clusters_haddock-sorted.stat_best4`, `ambig.tbl` and `unambig.tbl`. 39 MB per run. The
~20000 it0 intermediates were deliberately NOT extracted — no readout uses them and the
archives remain the primary record.

**IDENTIFIED BY CONTENT, NOT BY NAME, in every case:**

```
run 2  745586  res29=CYS  pep_A90_ens3     neutralHis=no
run 3  745592  res29=CYS  pep_N103_ens3    neutralHis=no
run 4  745595  res29=CYS  pep_SCR_ens3     neutralHis=no
run 5  745599  res29=ALA  pep_A90_ens3     neutralHis=no   <- ALA identifies it
run 6  745624  res29=CYS  pep_CT_ens3      neutralHis=no
run 7  745761  res29=CYS  pep_CT_ens3      neutralHis=YES  <- only neutral run
run E1 745763  res29=CYS  pep_T54_WT_ens3  neutralHis=no
run E2 745766  res29=CYS  pep_T54_A53T_ens3 neutralHis=no
```

Run 5 was submitted under the server name `run4_C29A_pepA90` and is nonetheless correctly
placed, because residue 29 is ALA in exactly one archive. Runs 2 vs 4 and E1 vs E2 were
separated by peptide coordinate hash; their molecule-2 active-residue lists are identical
and could not have distinguished them. Manifest:
`05_docking/runs/EXTRACTION_MANIFEST.txt`

**RUN 1 IS MISSING.** `746075-run1_wt_pepG14.tgz` is 0 BYTES — the download failed. The job
itself completed on the server; only the local copy is empty. Re-download required before
any H4 fraction can be computed, since run 1 is pep_G14, one of the two CtsB-site test
peptides.

**ARCHIVE FORMAT NOTE.** The server's files carry a `.tgz` extension but are UNCOMPRESSED
POSIX tar (`file` reports "POSIX tar archive (GNU)"; `gzip -t` fails with "not in gzip
format"). macOS tar auto-detects and reads them anyway, which masks it. `extract_runs.py`
opens them with tarfile mode `"r:*"` and reports empty or truncated downloads instead of
crashing. The nine archives occupy ~17 GB uncompressed; gzipping them would reclaim most of
it and make the extension accurate.

**`dock_geometry.py` VERIFIED ON REAL OUTPUT.** Test on `runs/run2/water/complex_100w.pdb`
with `--p1 90`: chains resolved (the enzyme is a single chain A carrying both light and
heavy segments, peptide is chain B), enzyme residue 29 read as CYS, `d_cat` 10.82 Å and
`d_cat_cb` 10.45 Å both measured. The content-based chain identification written on
2026-08-05 handles HADDOCK's merged-chain output as intended.

### 2026-08-11 — Phase H analysis complete. All nine runs, 200 models each, n=1800

Scripts: `dock_geometry.py` per run; `05_docking/phase_h_report.py` applies the
pre-registered criteria mechanically. Report: `05_docking/phase_h_report.txt`

**H4 — NOT SUPPORTED.**

```
peptide    run    competent/measurable   f       d_cat min/med/max
pep_G14    1      44/200                 0.220   3.39 /  8.96 / 17.29
pep_A90    2       0/200                 0.000   4.60 /  8.54 / 11.17
pep_N103   3       0/200                 0.000   8.77 / 12.68 / 18.42
pep_SCR    4      15/200                 0.075   3.30 /  5.98 / 15.48
```

min(f at CtsB sites) 0.000; max(f at controls) 0.075; separation −0.075 against a
pre-registered margin of +0.20. Failed on BOTH clauses: neither CtsB site clears the margin
(pep_G14's margin is +0.145, short of 0.20), and both controls equal or exceed pep_A90,
which returned ZERO attack-competent models. No hypothesis reworded. Reported as a real
negative.

**RUN 5 (C29A) vs RUN 2, on `d_cat_cb` (min/median/max):**

```
run 2  CTSB_wt   6.37 / 9.72 / 10.91 A
run 5  CTSB_C29A 5.75 / 9.35 / 11.09 A
```

Comparable, as pre-registered as the expected and desirable outcome: placement is unchanged
by removing the nucleophile, so the readout reports geometry rather than chemistry. `d_cat`
undefined in 200/200 of run 5 BY CONSTRUCTION; never tabulated as "not engaged".

**H5 — SUPPORTED.**

```
run 6  His110/111 = HIS+   anchored 148/200   f = 0.740
run 7  His110/111 = HISE   anchored  72/200   f = 0.360
difference +0.380
```

Structural result only. The functional exo/endopeptidase pH switch is disputed and is NOT
claimed. Run 7 held the other six histidines at HIS+, so this is a LOCAL protonation change
at the occluding loop, not a global pH 7.4 model.

**E1 / E2 — EXPLORATORY, tests no hypothesis.**

```
E1  pep_T54_WT   (P2 = Ala53)   41/200  f = 0.205  d_cat 3.42/5.08/12.89
E2  pep_T54_A53T (P2 = Thr53)    2/200  f = 0.010  d_cat 3.67/7.23/14.87
```

Reported descriptively. NOT a claim that A53T alters cathepsin B cleavage; nothing here
measures cleavage, and two runs on three conformers cannot establish a specificity effect.

**ROUNDING BUG FOUND AND FIXED IN `phase_h_report.py`.** The report initially recomputed the
attack-competent count from the CSV's `d_cat` column, which is stored ROUNDED to 2 dp, while
`dock_geometry.py` classifies on the UNROUNDED distance. One model — `complex_32w.pdb` in run
E2 — has a true `d_cat` just above 4.0 Å that stores as "4.00", and was therefore miscounted
as competent (E2 read 3/200 instead of 2/200). `phase_h_report.py` now reads the authoritative
`class` column. NO PRE-REGISTERED RESULT WAS AFFECTED: the single boundary model is in an
exploratory run. Checked across all nine CSVs; E2 was the only file where the two methods
disagreed.

---

# Part V — Aim 4 / Phase J: redox compatibility

## 2026-08-11 — Phase J / J1 set up

Script: `06_redox/thiolate_fraction.py`. Computes f = 1/(1 + 10^(pKa − pH)) for catalytic
Cys29 at pH 5.0 and 7.4, from BOTH the PROPKA prediction and the literature pKa, as H6
requires.

**LITERATURE HALF COMPLETE** (pKa 3.0, papain-family catalytic Cys, reviewed range 2.5-3.5,
PLoS ONE 6:e27197):

```
pH 5.0   99.0099 % thiolate
pH 7.4   99.9960 % thiolate
```

Both exceed the pre-registered 90 % criterion.

**ROBUSTNESS, computed rather than asserted.** Across the whole reported literature range the
least-thiolate corner is pKa 3.5 at pH 5.0, giving 96.93 %. The >90 % criterion fails at pH
5.0 only if the pKa rises above 4.0 — a full unit above the top of the reported range. The
conclusion therefore does not depend on which pKa is taken, which is exactly what the
protocol's TRAP asks to be demonstrated rather than claimed.

**PREDICTED HALF OUTSTANDING.** PROPKA is not installed (no module, no CLI). The script exits
1 and reports INCOMPLETE until `06_redox/CTSB_wt.pka` exists; H6 requires both values and the
script will not report support on the literature value alone.

```bash
pip install propka
propka3 05_docking/structures/CTSB_wt.pdb && mv CTSB_wt.pka 06_redox/
python3 06_redox/thiolate_fraction.py
```

**NOT DONE AND NOT TO BE DONE:** no Nernst potential from aqueous Ce(IV)/Ce(III) data
(protocol J4); no DFT (J5 default is to cite published slab values).

## 2026-08-11 — Phase J / J1 complete. H6 NOT SUPPORTED

`propka3` (`pip install propka`) run on `05_docking/structures/CTSB_wt.pdb`. Output:
`06_redox/CTSB_wt.pka`. Table: `06_redox/thiolate_fraction.csv`

```
source        pKa      pH     thiolate      >90%?
literature   3.00     5.0     99.0099 %     yes
literature   3.00     7.4     99.9960 %     yes
predicted   11.23     5.0      0.0001 %     NO
predicted   11.23     7.4      0.0148 %     NO
```

The pre-registered criterion demanded >90 % on BOTH sources at BOTH pH values. H6 therefore
FAILS. Reported as such; the criterion is not amended.

**PROPKA's OWN OUTPUT SHOWS WHY ITS VALUE CANNOT BE RIGHT:**

- it also predicts the catalytic partner His199 at pKa 4.63;
- combining PROPKA's own two numbers, the fraction of enzyme carrying BOTH a thiolate and a
  protonated general-acid histidine is 0.000018 % at pH 5.0 and 0.000025 % at pH 7.4 — i.e. a
  catalytically dead enzyme at its own pH optimum, which contradicts cathepsin B being an
  active protease at lysosomal pH;
- His199 appears NOWHERE in PROPKA's determinant list for Cys29: the thiolate-imidazolium ion
  pair was never modelled. PROPKA saw a buried cysteine (desolvation +2.98 over 571 contacts)
  and shifted it UP from its 9.00 model value to 11.23;
- the parse is sound: every disulfide-bonded cysteine returns PROPKA's 99.99 sentinel, and
  only Cys29 (11.23) and Cys240 (11.06) are free.

This is the failure mode the protocol recorded IN ADVANCE (J3 TRAP), so saying so now is not a
post-hoc rescue.

Aim 4's compatibility argument does not depend on the H6 verdict: it rests on the literature
pKa, the enzyme's established acidic activity, and the reported pro-oxidant behaviour of
nanoceria. Robustness holds anywhere below pKa 4.0, a full unit above the top of the reported
2.5-3.5 range.

Script now also parses His199 and performs the catalytic-viability check automatically, so
the argument is reproducible rather than narrative.

## 2026-08-11 — H++ account registered

H++ has required a login since 2023-04-03 ("DUE TO SECURITY ISSUES YOU MUST LOGIN TO USE
H++"). The earlier attempt was blocked at that wall and is logged in `99_deviations.md` as
attempted-and-failed; no account was created and no structure uploaded by the assistant.

Now registered. The advance declaration of 2026-08-11 remains in force UNCHANGED and
governs the run:

```
input     05_docking/structures/CTSB_wt.pdb, unmodified
          sha256 d7df226634df258219227edc81dc0f6fe6c79e8a8f62ebc35318c6d44ea57123
pH        5.0
all other parameters: server defaults, nothing tuned
ONE submission; first completed run is the run of record
output saved to 06_redox/CTSB_wt_Hpp.*
Cys29 AND His199 both recorded, so the catalytic-viability check applied
to PROPKA can be applied identically
```

Reported in full whatever it shows. H6's verdict stays NOT SUPPORTED regardless; H++ is an
additional predictor, never a re-test.

STILL NOT RUN at the time of writing. No H++ output exists or has been seen.

## 2026-08-11 — H++ run complete. Result: pKa 11.73 for Cys29 — it AGREES WITH PROPKA

Run under the advance declaration of 2026-08-11. Settings confirmed from
`input_parameters.txt` and echoed in the filename prefix:

```
target pH 5.0, salinity 0.15, DIEL_EXT 80, DIEL_INT 10, method PB
```

i.e. pH 5.0 with all other parameters at server defaults, exactly as declared. One
submission. Output: `06_redox/hpp/` under H++'s own filenames, which encode the settings and
are better provenance than the `CTSB_wt_Hpp.*` naming the declaration suggested.
`master_warning_log.txt`: every stage SUCCESS, 75 titratable sites found, no errors.

**\*\*\* NUMBERING TRAP — H++ USES TWO DIFFERENT NUMBERINGS IN ONE RUN \*\*\***

```
.sites      RENUMBERED with the 48-49 maturation gap CLOSED.
            Our residue r >= 50 appears as r - 2. Verified against all
            eight histidines and both free cysteines:
              ours   45  97 110 111 145 190 199 239 / Cys 29, 240
              .sites 45  95 108 109 143 188 197 237 / Cys 29, 238
.pkout      ORIGINAL numbering (CYS-29, HIS-199, CYS-240).
.summ       ORIGINAL numbering.
```

Reading "199" from `.sites` would have given a residue two positions away. The parser in
`thiolate_fraction.py` reads `.pkout` only, and its docstring records the trap so it cannot be
reintroduced.

**H++ RESULTS** (`.pkout`, pK_(1/2), our numbering):

```
Cys29    pKint  8.777  ->  pKa 11.73
His199   pKint  5.396  ->  pKa  6.02
His110   pKint  4.792  ->  pKa  9.26
His111   pKint  6.171  ->  pKa  5.87
```

**THIOLATE FRACTIONS, all three sources:**

```
literature  pKa  3.00   pH 5.0  99.0099 %   pH 7.4  99.9960 %
PROPKA      pKa 11.23   pH 5.0   0.0001 %   pH 7.4   0.0148 %
H++         pKa 11.73   pH 5.0   0.0000 %   pH 7.4   0.0047 %
```

THIS IS THE "H++ HIGH" BRANCH PRE-DECLARED ON 2026-08-11. Per that declaration the reading is
fixed in advance: structure-based predictors as a class miss this ion pair from a static,
inhibitor-derived structure. It is NOT a PROPKA-specific bug. Reported as a genuine limitation
of static pKa prediction for catalytic cysteines, which strengthens the case for the
experimental literature value.

**CATALYTIC-VIABILITY CHECK, applied identically to both predictors:**

```
PROPKA  Cys 11.23 / His 4.63 -> both species present 0.000018 % at pH 5.0
H++     Cys 11.73 / His 6.02 -> both species present 0.000017 % at pH 5.0
```

BOTH predictors, using different physics — PROPKA empirical, H++ Poisson-Boltzmann —
independently produce a catalytically DEAD cathepsin B at its own pH optimum. That is a far
stronger statement than one tool failing, and it is the sentence for the Discussion.

**A DETAIL WORTH THE DISCUSSION.** H++ clearly DOES model site-site coupling: it shifted
His110 from pKint 4.79 up to 9.26, a +4.5 unit shift attributable to the Asp22 salt bridge
that this study measured at 2.65 Å. So the failure is not an inability to couple sites. It
shifted Cys29 UP (+2.95, from 8.78 to 11.73) rather than down, and no His199 term appears in
the Cys29 block of the pK_decomposition. The most likely reading: the Cys29 geometry in
`CTSB_wt.pdb` — taken from 1CSB, where CA030 was COVALENTLY BOUND to that sulfur — is the
adduct geometry, not the free-enzyme reactive geometry, so the ion pair is not present in the
coordinates for either tool to find. This makes the 1CSB inhibitor-bound caveat a substantive
limitation rather than boilerplate, for Phase H as well as Phase J.

**H6 REMAINS NOT SUPPORTED.** Unchanged, as the declaration required. H++ was never a re-test
and is reported as an additional predictor only.

---

# Part VI — Figures, consistency sweep and deposit

## 2026-08-11 — Project-wide consistency sweep after Phases H and J

Everything below was stale relative to what has actually been done.

**`README.md`**

- status block rewritten: three aims, Aim 1 complete, Aim 2 (Phase H) complete with nine
  runs analysed, Aim 4 (Phase J) complete but for the optional second pKa predictor. The
  no-Aim-3 / no-Phase-I note added so a reader does not read the numbering gap as an
  omission.
- repository layout updated with `05_docking/` and `06_redox/` and their substructure;
  previously it stopped at `04_analysis/` and `07_manuscript/`.
- scripts table extended with the nine Phase H/J scripts written since.
- NEW SECTION "Aims 2 and 4 as computed": the H4/H5/H6 verdict table, the per-run
  attack-competent counts, the H5 anchoring numbers, the H6 pKa problem, the
  exploratory-run exclusion, and the pre-registration timing caveat stated where the hash
  is quoted rather than left elsewhere.

**Protocol addendum, Appendix D**

- item 1b closed: pep_N103 retained and disclosed.
- item 3 closed: HADDOCK registered, GURU, all nine runs done.
- item 5 closed: pre-registration filled, dated, hashed `9bcc444c...`, WITH the
  after-submission caveat noted in the same row.
- item 9 ADDED: run H++ under the advance declaration, account registered.

**Protocol addendum, Appendix E**

- Phase H block: twelve items ticked, all verifiable from `audit_runs.py` /
  `verify_structures.py` / the geometry CSVs. Only the figures remain.
- Phase J block: PROPKA, thiolate fractions and the J4 draft ticked; H++ and the Discussion
  caveat outstanding.
- Manuscript block: SIX new items added that did not exist when the checklist was written —
  report H4 as not supported with the margin shown; report H6 as not supported with the
  criterion fault owned; use the H7.2 wording verbatim for E1/E2; label the post-hoc H4
  explanations as post-hoc; state the pre-registration timing caveat; state the 1CSB
  inhibitor-bound caveat.
- ONE ITEM VOIDED: "v2.0 statistics sentence retained unamended" is now FALSE and is marked
  void in place. The sentence WAS amended on 2026-08-10 because HADDOCK's it1 stage is
  simulated-annealing MD, so "no molecular dynamics of any kind" was untrue. Leaving that
  item as a tickable box would have invited re-asserting a claim already retracted. "No
  p-value anywhere" is unaffected and still holds.

## 2026-08-11 — Aim 2 and Aim 4 figure tables built

Script: `figures_np.py`. Follows the `figures_export.py` convention: Prism-ready CSV per
panel is the deliverable; PNG previews alongside for checking only. Output:
`07_manuscript/figures/`

```
fig6A_sequence_map.csv/.png        20 CtsB monomer sites + 6 fibril sites
                                   on alpha-syn, 45-95 window and NAC core
                                   shaded, the four peptides mapped
fig6B_dcat_distributions.csv/.png  every model as a point, 4 runs,
                                   marker shape = starting conformer,
                                   4.0 A line labelled a pre-registered
                                   REPORTING CONVENTION
fig6C_per_conformer.csv            per-conformer breakdown (see the
                                   deviations entry of the same date)
fig6D_anchoring_H5.csv/.png        d_ct for runs 6 and 7, 148/200 vs 72/200
fig7_thiolate_vs_pH.csv/.png       thiolate % vs pH for all three pKa
                                   sources, pH 5.0/7.4 marked, lysosomal
                                   pro-oxidant window shaded, 90 % line
```

Points not bars throughout: a bar chart of means would have hidden pep_A90's 200 models that
never reach the threshold, which is the result that matters. The exploratory pair is NOT
plotted beside the pre-registered runs.

STILL TO DO: panel C, the best attack-competent model rendered in PyMOL (candidate: the
lowest-`d_cat` model of run 1, `d_cat` 3.39 Å).

## 2026-08-11 — Figure 6 panel C rendered

Script: `05_docking/render_panel_c.py`. Model:
`05_docking/runs/run1/water/complex_54w.pdb` — run 1 (CTSB_wt + pep_G14), the lowest `d_cat`
across all pre-registered runs at 3.39 Å.

Enzyme grey cartoon (chain A, both segments), peptide blue sticks (chain B), Cys29 yellow
with SG as an orange sphere, Gly14 carbonyl C as a red sphere, His199 salmon, occluding-loop
His110/111 pale green, Asp22/Gln23 latch wheat. Distance drawn and labelled.

SELF-CHECK: the script re-measures the distance in the rendered session and ABORTS if it
differs from the CSV by more than 0.02 Å. Measured 3.39, CSV 3.39. A figure that silently
drew the wrong atoms would be worse than none.

Outputs: `fig6C_best_model.png`, `fig6C_best_model_closeup.png`, and an editable `.pse` so
the orientation can be adjusted without re-deriving anything.

LEGEND, MANDATORY: single best model, from the ONE starting conformer that reached attack
geometry, in a run whose hypothesis was NOT supported. An illustration of what
attack-competent geometry looks like — NOT evidence that cathepsin B engages this site. Panel
B is the result; C is a picture.

## 2026-08-11 — File reorganisation and deposit plan

`job_params.json` files consolidated into `05_docking/parameters/` (10 files: nine runs plus
the superseded run-1 submission 745546). `audit_runs.py` updated to search both that
directory and `05_docking/`, de-duplicated by job id — it previously found nothing after the
move and exited with an error rather than passing vacuously.

Result archives are in `05_docking/runs/` as nine `.tgz` (~19 GB, uncompressed despite the
extension). Extracted models: 1800 PDBs, 345 MB, under `05_docking/runs/run<N>/water/`.

Zenodo plan written to `07_manuscript/ZENODO_DEPOSIT_NOTES.md`. Two new
versions:

- `10.5281/zenodo.21738502` (pre-registration): `PREREGISTRATION_NP.md` plus the frozen Aim 1
  document, deviations and logbook. Its description MUST lead with the timing disclosure —
  hypotheses fixed before submission, document hash and section 7 completed after.
- `10.5281/zenodo.21772424` (data and code): structures, ensembles, parameters, geometry CSVs,
  Phase J, figures, scripts.

The `.tgz` archives are excluded; the extracted models are recommended for inclusion because
the geometry CSVs cannot be re-derived without them. Both descriptions are drafted ready to
paste.

---

# Appendix A — Master limitations register (2026-08-11)

Aims 1, 2 and 4. One place listing every limitation that must reach the manuscript, with
where each is documented. Assembled by auditing `99_deviations.md` and this logbook for gaps;
the three that were NOT recorded anywhere are marked NEW and were written up on this date.

## Design and statistics (whole study)

**L1** No unit of analysis anywhere is an independent replicate. Conformers, sequences, FoldX
runs and docking models are all non-independent. No p-value is reported. `phase_f.py` refuses
every unit type explicitly and aborts on any it has not been told about.
*[deviations 2026-08-05 "PHASE F GUARD MADE EXPLICIT"]*

**L2** HADDOCK's it1 stage IS molecular dynamics (simulated annealing in torsion angle
space). The v2.0 claim "no molecular dynamics of any kind" was FALSE and was amended. The
optional explicit-solvent MD was left OFF.
*[deviations 2026-08-10 "THE 'NO MOLECULAR DYNAMICS' SENTENCE"]*

**L3** The Aims 2/4 pre-registration was sealed AFTER the nine runs were submitted.
Hypotheses and thresholds were fixed before; the document hash and section 7 manifest were
not. Input provenance rests instead on HADDOCK's own record of the uploaded coordinates.
*[deviations 2026-08-10 "SECTION 7 WAS NEVER FILLED"]*

## Aim 1, carried forward

**L4** The 1-119 sensitivity check is built and submitted but UNSCORED; the AGGRESCAN server
queue stalled. Cut-site robustness is open.
*[deviations 2026-08-03 and its 2026-08-05 outcome note]*

**L5** H3 (interaction/additivity) was NOT TESTED, because the truncation main effect was
unresolvable (11 positive / 5 negative / 8 exactly zero).

**L6** Truncated conformers are unrelaxed 1-103 sub-chains of full-length conformers; effect
estimates are conservative by construction.

**L7** The PED00024 ensemble was generated at 10 degrees C and pH 7.4.

## Aim 2 / Phase H

**L8** **\*\*\* THE STARTING CONFORMER DOMINATES THE RESULT. \*\*\*** All 44 of pep_G14's
attack-competent models come from ONE of three conformers. The effective resolution is ~3
units per peptide, not the 200 the denominator implies. Fractions must be read with this
stated. *[deviations 2026-08-11 "THE STARTING CONFORMER DOMINATES d_cat"]*

**L9** NEW. The peptides were extracted from an ensemble generated at pH 7.4 and 10 degrees C
(PED00024, Aim 1's ensemble) and then docked into an enzyme model protonated for pH 5.0. The
ligand conformations and the receptor protonation therefore come from different physical
conditions. This was not previously recorded anywhere and is a real mismatch; it is inherent
to reusing Aim 1's ensemble, which was itself the right call for consistency, but it must be
stated rather than left implicit.

**L10** 1CSB is an INHIBITOR-BOUND structure. CA030 was covalently attached to Cys29 and
removed during preparation, so Cys29's side-chain geometry is the adduct's, not the free
enzyme's. Affects Phase H and Phase J. *[deviations 2026-08-11, H6 entry]*

**L11** Every H4 run held the occluding loop SHUT (His110/111 = HIS+), while all four H4
peptides are centred on internal bonds needing endopeptidase geometry. A genuine confound,
untested, and future work. *[deviations 2026-08-11 "POST-HOC EXPLANATIONS", candidate 2]*

**L12** pep_N103 is not CtsB-inert: G101/K102 inside the 8-mer IS a CtsB site, two residues
from the restrained bond. A favourable result would have been ambiguous. Disclosed in the
pre-registration before any run.

**L13** pep_SCR preserved Ala at BOTH restrained positions (P1 90, P1' 91). It tests
flanking-sequence dependence with the scissile bond held constant, NOT sequence-independence
in general. Seed not re-rolled.

**L14** pep_SCR alone was built by side-chain replacement rather than extracted from the
ensemble; rotamer-template superposition moved mutated-residue backbone atoms by 0.099-0.137
Å.

**L15** `d_ct` is interpretable for pep_CT ONLY. The internal peptides' C-termini are
truncation artefacts; their `d_ct` values exist in the CSVs and are neither reported nor
interpreted.

**L16** Run 7 held the other six histidines at HIS+, so it is a LOCAL protonation change at
the occluding loop, NOT a global pH 7.4 model. H5 is a STRUCTURAL result; the functional
exo/endo pH switch is disputed and is not claimed.

**L17** `waterrefine` was 200, not the pre-registered 400. Eight runs used 200; run 1 was
re-run to match. Internally consistent, but not the registered value.
*[deviations 2026-08-10, and its 2026-08-11 correction]*

**L18** NEW. The 0.20 H4 margin is a reporting convention chosen before any data existed, not
a physically motivated effect size. Nothing about cathepsin B or docking implies 0.20 rather
than 0.15 or 0.25. It was fixed in advance precisely so it could not be tuned afterwards, and
pep_G14's +0.145 fell short of it — a different pre-registered margin would have given a
different verdict for that peptide. Stating the margin's arbitrariness is part of reporting
the negative honestly.

**L19** Only monomer-derived peptides were docked. CtsB cleaves fibrils at a nearly disjoint
six-site set with NONE inside 45-95; nothing here speaks to fibril clearance.

**L20** HADDOCK models within a run share a starting structure and a scoring function;
cluster members are near-duplicates. Docking gives geometry, not affinity. Information-driven
docking can only test the sites supplied.

## Aim 4 / Phase J

**L21** H6 failed its own criterion, which required agreement from a predictor the same
document had already declared unreliable for this residue. A criterion-design error, owned as
one, not amended after the result. *[deviations 2026-08-11]*

**L22** BOTH structure-based predictors (PROPKA empirical, H++ Poisson-Boltzmann) return
Cys29 pKa near 11 and describe a catalytically dead enzyme. The compatibility argument rests
on the experimental literature pKa and on the enzyme's established acidic activity, NOT on
either prediction.

**L23** Phase J is a mechanistic compatibility argument, NOT a thermodynamic calculation. No
Nernst potential; aqueous Ce(IV)/Ce(III) potentials do not transfer to a nanoceria surface.

## Scope

**L24** NO nanoparticle carrier or particle-scale system was simulated anywhere. Nothing here
speaks to encapsulation, loading, leakage, release kinetics, membrane stability, BBB transit
or circulation. The carrier-bilayer aim was withdrawn before any work was done.
*[deviations 2026-08-05 "AIM 3 / PHASE I WITHDRAWN"]*

**L25** E1/E2 are EXPLORATORY, declared before submission, test no hypothesis, have no
support criterion, and are excluded from every reported fraction. They are not evidence that
A53T alters cathepsin B cleavage; nothing here measures cleavage.

## Withdrawn after checking (recorded so they are not revived)

**W1** "Occluding-loop capture of the artefactual C-terminus explains the H4 negative" —
CHECKED AND REJECTED; anchored models have SHORTER median `d_cat`, not longer.

**W2** "Flanking side chains explain pep_A90 (0/200) versus pep_SCR (15/200)" — WITHDRAWN AS
CONFOUNDED; the two runs have completely different conformer compositions (pep_A90
contributed no c0001 models at all).

**W3** "pep_N122 is a clean CtsB-free control" — REJECTED before use; N122/E123 is a CtsB
site on fibrils.

---

# Appendix B — Master discussion-points register (2026-08-11)

What the manuscript should argue. Companion to Appendix A. Every substantive interpretive
point this study can support, in the order the protocol's section 6.3 puts them, with what may
and may not be claimed for each. Nothing here is new science; it is the argument inventory for
drafting.

**D1 — THE MONOMER/FIBRIL DISSOCIATION IS STILL THE STRONGEST NOVEL RESULT, AND IT NOW HAS A
SECOND, INDEPENDENT INSTANCE.**
Aim 1: A53T LOWERS predicted monomeric aggregation propensity (sign-consistent in 20-21 of 24
conformers, opposite to the pre-registered H1, TANGO agreeing) while FoldX places it as
STABILISING the fibril core by −0.57 kcal/mol per subunit. New in Aim 2: cathepsin B cleaves
the alpha-syn MONOMER at 20 sites, eight inside the 45-95 window, but the FIBRIL at only six
sites, NONE inside that window — and A90/A91, the site the whole Aim 1 ↔ Aim 2 link rests on,
is monomer-only. Two independent readouts, from unrelated methods, saying the monomer and the
fibril behave as different molecules. State as different STATES, never as contradictory
results. This is the paper's spine.

**D2 — CtsB CUTS DEEP INTO THE AGGREGATION CORE — EIGHT TIMES, NOT ONCE.**
The v2.1 protocol had A90/A91 as the single CtsB site inside 45-95. The SI extraction gives
eight: H50/G51, G51/V52, T54/V55, K60/E61, Q62/V63, T64/N65, G73/V74, A90/A91. A protease whose
activity is concentrated on the exact segment Aim 1 characterised is a cleaner therapeutic
rationale than one with a single cut. MAY NOT claim this means the strategy works, or that the
resulting fragments do not aggregate.

**D3 — THE THERAPEUTIC PREMISE IS BOUNDED BY SUBSTRATE STATE.**
NP2 (cathepsin B delivery) is plausible against MONOMERIC alpha-synuclein in the aggregation
core. Against formed fibrils, CtsB reaches only the termini. A sourced, specific limitation of
the strategy, and it belongs beside the Aim 4 compatibility warning rather than buried in
Limitations.

**D4 — THE COMPATIBILITY WARNING IS THE DE-RISKING FINDING.**
Cys29 is >99 % thiolate at BOTH pH 5.0 and 7.4 on the literature pKa — the most
oxidant-reactive form — in the same compartment where nanoceria is reported to turn
pro-oxidant. Co-delivery is predicted to risk oxidative inactivation of the payload. Lysosomal
acidity does NOT protect the catalytic cysteine. This inverts the v1 assumption of
orthogonality and is the paragraph a reviewer will remember. Falsifiable by one cheap
experiment (CTSB + CeO2 at pH 5, Z-RR-AMC activity, ± reductant).

**D5 — H4's NEGATIVE IS METHODOLOGICAL, NOT BIOLOGICAL, AND THE DISTINCTION MUST BE MADE
EXPLICITLY.**
McGlinchey's mass spectrometry ESTABLISHES that CtsB cleaves at A90/A91. The docking failed to
reproduce attack-competent geometry there — 0 of 200 models, minimum `d_cat` 4.60 Å. The honest
statement is "information-driven docking with active-site restraints could not recapitulate a
cleavage we know occurs", NOT "CtsB does not cut the NAC core". This bounds what the method can
claim for protease-substrate geometry, which is a useful result when pre-registered. It does
NOT undermine NP2's premise, which rests on the experimental cleavage data rather than on these
models.

**D6 — TWO PRE-REGISTERED FAILURES, BOTH WITH DIAGNOSABLE CAUSES.**
H4 failed and the cause is identifiable (conformer dominance; the loop was shut). H6 failed and
the cause is a criterion I built badly. Neither is an empty negative. A study that reports why
its predictions failed, against thresholds fixed before the data, is stronger than one
reporting three clean successes without a registration.

**D7 — H5 IS THE CLEAN POSITIVE AND SHOULD BE PRESENTED AS SUCH — CAREFULLY.**
148/200 anchored with the occluding-loop histidines protonated versus 72/200 neutral, +0.380.
It is a STRUCTURAL result about protonation-dependent anchoring. The functional
exo/endopeptidase pH switch is disputed (global cleavage profiling found major DPCP and modest
endopeptidase activity at BOTH acidic and neutral pH) and is NOT claimed. Run 7 changed only
two residues, so it is a local perturbation, not "the enzyme at pH 7.4".

**D8 — STATIC pKa PREDICTION FAILS ON CATALYTIC CYSTEINES — A REPORTABLE METHODOLOGICAL
FINDING IN ITS OWN RIGHT.**
PROPKA (empirical) and H++ (Poisson-Boltzmann) independently return ~11 for Cys29 and
independently describe a catalytically dead enzyme. H++ can model site-site coupling — it
raised His110 by +4.5 units via the Asp22 salt bridge measured here at 2.65 Å — yet still
missed the thiolate-imidazolium pair. The most economical explanation is that the ion pair is
absent from the coordinates, because 1CSB's Cys29 carried a covalent inhibitor. Useful to
anyone who would otherwise trust a predicted catalytic-residue pKa.

**D9 — THE Asp22-His110 SALT BRIDGE WAS CONFIRMED IN THE ACTUAL COORDINATES.**
Cited from Nagler et al. as literature; measured here at 2.65 Å (His110 NE2 to Asp22 OD1).
Inter-chain, so it also justifies keeping both chains — a single-chain upload would have
destroyed it. Small, but it is a claim verified rather than repeated.

**D10 — A53 SITS AT P2 OF A CtsB CLEAVAGE SITE — EXPLORATORY ONLY.**
T54/V55 has P1 = Thr54 and P2 = Ala53, the residue mutated in Aim 1, and P2 is read by CTSB's
specificity-determining S2 subsite. Exploratory runs gave 41/200 (WT, P2 = Ala) versus 2/200
(A53T, P2 = Thr). Declared exploratory BEFORE submission. MAY say only that docked geometry was
compared descriptively. MAY NOT say A53T alters cleavage; nothing here measures cleavage, and
two runs on three conformers cannot establish specificity. Use the section H7.2 wording
verbatim.

**D11 — THE S2 BASIC-P2 PREFERENCE IS NOT FOLLOWED BY THESE PROTEIN SITES.**
CTSB's S2 subsite is described as favouring basic P2, established largely with small synthetic
substrates such as Z-RR-AMC. Of the eight in-window CtsB sites, only G51/V52 has anything basic
at P2 (His50); the rest are Thr, Ala, Val, Glu, Thr. Previously a two-site observation, now
resting on eight. Note the tension rather than hiding it.

**D12 — E114 IS NOT ATTRIBUTED TO CATHEPSIN B.**
Quintin et al. tested it directly: cathepsin B, L and K inhibitors did not reduce the x-114
fragment in cells. Purified CtsB can cut it in vitro, but cleavage persists when CtsB is
inhibited. Agreed wording is in addendum section 1.4. Their CtsB/L/K inhibitors also failed to
prevent the x-103 fragment, independently supporting the v2.1 correction that the 1-103 species
of Aim 1 is not a CtsB product.

**D13 — THE PRE-REGISTRATION MACHINERY IS ITSELF A RESULT WORTH ONE PARAGRAPH.**
A margin fixed before the data (pep_G14 missed it at +0.145); an exploratory pair fenced off
before submission; a settings violation caught by audit and fixed by re-running; a criterion
admitted to be badly built rather than amended; three candidate explanations checked and
withdrawn. For a JEI audience this is the transferable methodological content — arguably more
so than any single number.

## Framing rules that override everything above

Title and abstract claim only what was run. No liposome, carrier, encapsulation or delivery
language: no such system was simulated. Guardrail sentence (addendum 1.3) verbatim in the
Discussion. No p-value anywhere; state the amended MD sentence, not the v2.0 one.

2026-08-11  FIGURES REWORKED FOR PUBLICATION. Script: figures_publication.py
    The first pass (figures_np.py) produced honest data dumps rather than
    figures: an 800-point scatter from which a reader cannot extract
    "44/200 versus 0/200", and fig6C_per_conformer.csv, which is a 12-row table
    and unusable as a panel. figures_np.py is RETAINED as the raw/diagnostic
    output and the audit trail; the publication panels are separate.

    NO STATISTICS WERE ADDED, and none should be. Models within a run are not
    independent, and panel D shows they collapse onto three starting conformers,
    so any test would convert conformer identity into significance and any
    confidence interval would imply a sampling model this design does not have.
    What the first pass lacked was not a test but SUMMARISATION.

    NEW PANELS, one message each:
      B  ECDF of d_cat, one curve per peptide. The pre-registered readout is
         "fraction with d_cat <= 4.0 A", so the ECDF plots that quantity as a
         function of the cutoff and the reported fraction is READ OFF where the
         curve crosses 4.0 A. The figure becomes a picture of the analysis
         rather than of the raw data, while assuming nothing about the
         distribution. The step plateaus also make the conformer banding visible
         without any extra encoding.
      C  H4 verdict as a lollipop: four fractions, the best-control line, and
         the 0.20 margin drawn as a band. pep_G14 at 0.220 sits inside the band,
         i.e. does not clear it. The verdict is legible in one glance.
      D  The per-conformer table AS A HEATMAP. One dark cell (pep_G14 / c0433,
         0.44), everything else at or near zero, and "no models" written where
         pep_A90 contributed none from c0001. This is the panel that carries the
         effective-sample-size limitation.
      E  H5 as two bars with the counts and the difference, replacing a
         400-point scatter used to show 148 versus 72.
    Output: FIG6_publication.png (2x2 composite) plus the four panels
    separately. Panel A (the sequence map) stays in figures_np.py.
