# Zenodo deposit — Aims 2 and 4

Prepared 2026-08-11. **Nothing here has been uploaded.** Publishing is yours to
do; this file is the plan, the file lists, and the description text ready to paste.

---

## The decision to make first

You have two records:

| DOI | what it is |
|---|---|
| `10.5281/zenodo.21738503` | **Pre-registration** (Aim 1) |
| `10.5281/zenodo.21772425` | Phases A–D and F: constructs, predictions, analysis |

`PREREGISTRATION_NP.md` belongs as a **new version of the pre-registration
record**, because that is what it is in substance — the hypotheses, thresholds
and support criteria were all fixed before any docking job existed. Burying it
in the data record would hide it.

**But it cannot go up without its timing caveat, and the caveat has to be at the
top of the description, not in a linked file.** The document's own hash and its
§7 input manifest were completed *after* the nine runs were submitted. A record
labelled "pre-registration" whose document was sealed after data collection is
exactly the thing that looks like misconduct when a reader discovers it
themselves and like ordinary honesty when you state it first.

So: **two new versions**, one on each record.

---

## Deposit 1 — new version of `10.5281/zenodo.21738503` (pre-registration)

### Files

```
04_analysis/PREREGISTRATION_NP.md          sha256 9bcc444c4e24cb84d8b8aa566845b4ea2a2031bd76cba84c9f68f3493455cecf
04_analysis/PREREGISTRATION.md             (carried forward unchanged, sha256 bb283709…)
99_deviations.md
99_logbook.md
```

Carry `PREREGISTRATION.md` forward untouched. It is frozen and its presence in
every version is the point.

### Description — paste this

> **Pre-registration for Aims 2 and 4** (Phase H, cathepsin B / α-synuclein
> peptide docking; Phase J, NP1/NP2 redox compatibility), added to the existing
> Aim 1 pre-registration.
>
> **Timing disclosure, stated first because it qualifies everything below.** The
> hypotheses (H4, H5, H6), the classification thresholds, the H4 support margin
> and the run matrix in `PREREGISTRATION_NP.md` were fixed on 2026-08-05, before
> any HADDOCK job was submitted, and were never reworded afterwards. However,
> **the document's own SHA-256 and its §7 input hash manifest were completed on
> 2026-08-10, after the nine runs had been submitted.** This record therefore
> does not, by itself, prove the document's state at submission time.
>
> Input provenance is instead established independently, from the server's own
> record: HADDOCK's `job_params.json` embeds the uploaded coordinates, and all
> nine runs × two molecules were verified byte-identical (on ATOM records)
> against the local input files by `05_docking/audit_runs.py`. Every edit made
> between 2026-08-05 and 2026-08-10 is a dated entry in `99_deviations.md`, and
> all of them concern feasibility and server settings rather than predictions.
>
> Also included: the full deviations register and logbook, which record — among
> other things — an exploratory run pair declared before submission, a settings
> deviation found by audit and corrected by re-running, and a pre-registered
> criterion (H6) that was badly constructed and failed for that reason. The
> criterion was not amended after the result was seen.
>
> Aim 1's pre-registration (`PREREGISTRATION.md`, SHA-256 `bb283709…`) is carried
> forward unchanged and remains frozen.

---

## Deposit 2 — new version of `10.5281/zenodo.21772425` (data and code)

### Files

```
05_docking/structures/          24 PDBs: 1CSB, CTSB_wt, CTSB_C29A, 7 peptides × 3 conformers
05_docking/ensembles/           7 multi-model ensembles as uploaded to HADDOCK
05_docking/parameters/          10 job_params.json (9 runs + 1 superseded submission)
05_docking/geom_*.csv           per-model geometry, pre-registered runs
05_docking/explor_geom_*.csv    per-model geometry, exploratory pair
05_docking/phase_h_report.txt
05_docking/ctsb_sites.csv
05_docking/*.py                 ctsb_sites, verify_structures, make_ensembles,
                                audit_runs, extract_runs, phase_h_report, render_panel_c
prep_ctsb.py  build_pep_scr.py  dock_geometry.py  figures_np.py  preregister.py
06_redox/                       CTSB_wt.pka, hpp/, thiolate_fraction.csv/.py,
                                J4_compatibility_argument.md
07_manuscript/figures/          fig6A–D, fig7 (CSV + PNG), fig6C .pse
```

**Do not upload the nine `.tgz` archives.** They are ~2.2 GB each, ~19 GB total,
and — despite the `.tgz` extension — are uncompressed tar. The 200 water-refined
models per run that every readout uses are already extracted under
`05_docking/runs/run<N>/water/`. If you want the raw archives deposited, gzip
them first and expect roughly a 5–10× reduction.

**Decide on `05_docking/runs/`.** 1800 model PDBs is ~310 MB. Including them makes
every number in the paper independently recomputable; excluding them keeps the
record small. My recommendation: include them — the geometry CSVs alone cannot be
re-derived without the models, and reproducibility is this study's main asset.

### Description — paste this

> **Phase H (Aim 2) and Phase J (Aim 4): data, code and figures.**
>
> Nine HADDOCK 2.4 runs of cathepsin B (PDB 1CSB, mature two-chain enzyme)
> against α-synuclein peptides — seven pre-registered, two declared exploratory
> before submission — with 200 water-refined models each, plus the Phase J pKa
> calculations.
>
> **Results as pre-registered:** H4 (engagement at reported CtsB cleavage sites)
> **not supported**; H5 (occluding-loop anchoring) **supported**; H6 (catalytic
> cysteine predominantly thiolate on both pKa sources) **not supported**, because
> the criterion required agreement from a predictor the protocol had already
> flagged as unreliable for this residue.
>
> Includes the complete cathepsin B cleavage-site list for α-synuclein derived
> from the McGlinchey & Lee (2015) SI Appendix — 20 sites on the monomer, eight
> inside the 45–95 aggregation window, and six on fibrils, almost disjoint from
> the monomer set.
>
> All settings, the histidine protonation assignment, and the input coordinates
> for every run are verifiable from the included `job_params.json` files using
> `audit_runs.py`. No p-value is reported anywhere; every unit of analysis is a
> docking model or a sequence, and none is an independent replicate.

---

## Both deposits

- Use **New Version**, never edit a published file.
- Cite the **concept DOI** in the manuscript so it resolves to the latest.
- Note the directory renaming in the version description: `05_analysis/` →
  `04_analysis/`, `06_manuscript/` → `07_manuscript/`, contents unchanged, so a
  reader holding v1 can follow it.
- Record both new DOIs in `99_logbook.md` and `README.md` afterwards.

## Before you publish

- [ ] `python3 preregister.py --verify` passes
- [ ] `python3 preregister.py --manifest np --verify` passes
- [ ] `python3 05_docking/audit_runs.py` passes
- [ ] `shasum -a 256 04_analysis/PREREGISTRATION_NP.md` still reads `9bcc444c…`
- [ ] the timing disclosure is in Deposit 1's description, near the top
