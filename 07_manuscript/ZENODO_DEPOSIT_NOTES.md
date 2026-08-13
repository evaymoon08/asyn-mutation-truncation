# Zenodo deposit — Aims 2 and 4

Prepared 2026-08-11 as a plan. **Both deposits were published 2026-08-12 and this
file is now a record, not a to-do.** Checked against the live Zenodo records
2026-08-13; the file lists below were also re-verified against the working tree
on that date.

| deposit | version DOI | published | files |
|---|---|---|---|
| 1 — pre-registration | `10.5281/zenodo.21896939` | 2026-08-12 | 4 |
| 2 — data and code | `10.5281/zenodo.21897062` | 2026-08-12 | 63 |

Both went up as new versions, as planned, and Deposit 1's description carries
the timing disclosure in its opening paragraph where it belongs. The concept
DOIs in `README.md` are correct and need no change — see *Verified after
publication* at the end.

### Which GitHub tag holds what

The two tags are not interchangeable, and the difference is the figures:

| tag | commit | figures |
|---|---|---|
| `v2.0.0` | `1cd59d9` | the 25 script-generated panel files (PNG + CSV + `.pse`); **no** manuscript JPEGs |
| `v2.1.0` | current `main` | the seven manuscript JPEGs; **no** panel files |

`v2.0.0` was cut before the three commits that removed the panel directories, so
it is the only public copy of the data behind the figures. Cite `v2.1.0` for the
manuscript figures and `v2.0.0` for the numbers behind them, until a future
deposit carries both.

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

> **PUBLISHED 2026-08-12** as `10.5281/zenodo.21896939`, version 3 of concept
> `10.5281/zenodo.21738502`. Four files, exactly as listed below. The timing
> disclosure leads the description. Nothing outstanding.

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

> **PUBLISHED 2026-08-12** as `10.5281/zenodo.21897062`, latest version of concept
> `10.5281/zenodo.21772424`. 63 files. The description is the Phase H / Phase J
> text below, as intended.
>
> **Its title is wrong and should be fixed.** The record is titled
> *"evaymoon08/asyn-mutation-truncation: Phases A–D and F: constructs,
> predictions, analysis"* — carried over from the v1 record — while its
> description and all 63 files are Aims 2 and 4. A reader searching for the
> docking data sees a title claiming Phases A–D and F. The title also embeds the
> old repository name.
>
> Title and description are editable on a published Zenodo record without
> creating a new version, so this is a metadata edit, not a re-deposit. Suggested:
> *"Phase H (Aim 2) and Phase J (Aim 4): cathepsin B docking and redox data,
> code and figures"*.
>
> Note also that the files were uploaded flat, without their `05_docking/` and
> `06_redox/` prefixes, so the paths in the list below describe where they came
> from rather than how they appear in the record.

### Files

Verified against the working tree on 2026-08-13. Counts are actual file counts.

```
05_docking/structures/          25 files: 24 PDBs (1CSB, CTSB_wt, CTSB_C29A,
                                7 peptides × 3 conformers) + prep_ctsb.log
05_docking/ensembles/           7 multi-model ensembles as uploaded to HADDOCK
05_docking/parameters/          10 job_params.json (9 runs + 1 superseded submission)
05_docking/geom_*.csv           7 files, per-model geometry, pre-registered runs
05_docking/explor_geom_*.csv    2 files, per-model geometry, exploratory pair
05_docking/phase_h_report.txt
05_docking/ctsb_sites.csv
05_docking/*.py                 8 files: ctsb_sites, verify_structures, make_ensembles,
                                audit_runs, extract_runs, phase_h_report, render_panel_c,
                                render_fig6
prep_ctsb.py  build_pep_scr.py  dock_geometry.py  preregister.py
figures_np.py  figures_export.py  figures_publication.py
06_redox/                       CTSB_wt.pka, hpp/, thiolate_fraction.csv/.py,
                                J4_compatibility_argument.md
07_manuscript/figures/          figure_1 … figure_7 .jpeg, the manuscript figures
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

This is now more pressing than when it was first written. `05_docking/runs/` is
in `.gitignore`, so it is **not** on GitHub: the archives are over GitHub's
100 MB file cap and the extracted models would bloat the repo. Zenodo is
therefore the only place the models can live. If they are left out of the
deposit too, they exist nowhere public and the geometry CSVs become unverifiable
assertions.

**Decide on the figure panel data.** The panels that `07_manuscript/figures/`
used to hold — `fig6A_sequence_map`, `fig6B_dcat_distributions`,
`fig6C_per_conformer`, `fig6D_anchoring_H5`, `fig7_thiolate_vs_pH` as CSV + PNG,
the `.pse` sessions, and the Aim 1 CSVs `fig1`–`fig5` under `04_analysis/figures/`
— were removed from the working tree and replaced by the seven manuscript JPEGs.
They are not lost: all 25 files remain in the repository at commit `b56b6e9` and
extract with

```
git checkout b56b6e9 -- 04_analysis/figures 07_manuscript/figures figures
```

My recommendation: extract them into a `figure_data/` folder and deposit them
alongside the JPEGs. A JPEG is not machine-readable, so without the CSVs no
reader can recompute a plotted value or replot at a different scale — and every
number in those panels is derived from data the deposit already contains, which
makes their absence conspicuous rather than merely inconvenient. Restore them to
the working tree first if you would rather they live in the repo again; that is a
separate decision from what goes in the deposit.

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
- Note that the GitHub repository was renamed `asyn-mutation-truncation` →
  `asyn-ceo2-ctsb-in-silico`. GitHub redirects the old URL, but a v1 record
  citing the old name should say so rather than rely on the redirect outliving
  the paper.
- Note that `07_manuscript/figures/` changed in kind, not just in content: the
  script-generated panels were replaced by the seven manuscript JPEGs. A reader
  holding v1 will look for `fig6B_dcat.png` and not find it.
- Record both new version DOIs in `99_logbook.md`. `README.md` does not need
  them: it cites the concept DOIs, which resolve to the latest version by
  design, so adding version DOIs there would only go stale.

## Verified after publication (2026-08-13)

- [x] `python3 preregister.py --verify` passes — 13 inputs
- [x] `python3 preregister.py --manifest np --verify` passes — 35 inputs
- [x] `python3 05_docking/audit_runs.py` passes — all runs match
- [x] `shasum -a 256 04_analysis/PREREGISTRATION_NP.md` still reads `9bcc444c…`
- [x] the timing disclosure leads Deposit 1's description — confirmed on the live
      record `21896939`
- [x] **the README DOIs are right.** `10.5281/zenodo.21738502` and
      `10.5281/zenodo.21772424` are the two *concept* DOIs, confirmed against the
      Zenodo API: each resolves to the latest version of its series, which is what
      "cite the concept DOI" asks for. `…21738503` and `…21772425`, cited in the
      deposit headings above, are the *version 1* record IDs — the right thing to
      name when creating a new version, and not a contradiction.

## Still open

- [ ] **Deposit 2's title** still says "Phases A–D and F" over Aims 2/4 content.
      Metadata edit, no new version needed. See the Deposit 2 note above.
- [ ] `05_docking/runs/` was **not** deposited — 63 files cannot include 1800
      models. It is not on GitHub either, so the water-refined models are
      currently nowhere public and the geometry CSVs cannot be independently
      recomputed. This is the largest remaining gap in the record.
- [ ] the `b56b6e9` figure panel data was not deposited, so the Zenodo record has
      no machine-readable data behind its figures. It is not lost, though: the
      `v2.0.0` tag predates the three deletion commits, so all 25 panel files are
      publicly reachable on GitHub at that tag. A reader who wants the numbers
      behind a figure can get them; they just are not in the deposit.
- [ ] figure 6 re-exported, or its 300 dpi / 1500 px accepted as final.
- [ ] the two version DOIs recorded in `99_logbook.md`. `README.md` needs no
      change — it cites the concept DOIs, which resolve forward on their own.

Both remaining data gaps would be fixed by one more version of Deposit 2 rather
than by editing the published record.
