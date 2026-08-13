# PRE-REGISTRATION — Aims 2 and 4 (Nanoparticle Aims)

**Companion to** `04_analysis/PREREGISTRATION.md`, which covers Aim 1 and is frozen and unchanged.

**Written:** `2026-08-10 13:41:57`
**Author:** Eva Yeda Moon
**Protocol of record:** `JEI_Protocol_v2.1_NP_Addendum.md`

> This document must be written and hashed **before** any HADDOCK job is submitted and before any pKa is computed. Once hashed it is not edited. Every subsequent change goes to `99_deviations.md` with a date and a reason.

**Scope note.** An earlier draft of the v2.1 protocol specified a third new aim — coarse-grained simulation of the NP2 carrier bilayer (Aim 3 / Phase I). It was withdrawn before any work was done and before this pre-registration was hashed. There is therefore **no Aim 3 and no Phase I**, the labels are retired, and the numbering gap is deliberate. See §0.5 of the protocol. **No molecular dynamics is performed anywhere in this study.**

---

## 1. Hypotheses, fixed in advance

**H4 (engagement).** Peptides centred on cleavage sites reported for cathepsin B (G14/V15, A90/A91) will reach attack-competent geometry — Cys29 SG within 4.0 Å of the P1 carbonyl carbon — in a larger fraction of docked models than a peptide centred on a site attributed to a different protease (N103/E104) or a composition-matched scrambled peptide.

**H5 (occluding-loop anchoring).** The genuine α-syn C-terminal peptide (133–140) will show a larger fraction of models with its C-terminal carboxylate anchored within 4.0 Å of a His110/His111 nitrogen when those histidines are protonated (pH 5.0) than when they are neutral (pH 7.4).

**H6 (redox compatibility).** The catalytic Cys29 of cathepsin B will be predicted to be predominantly thiolate at both pH 5.0 and pH 7.4, i.e. the two nanoparticles are predicted to be antagonistic rather than orthogonal at the point of co-delivery.

**Direction-agnostic clause.** H4 and H5 are directional predictions that can fail. A failure is a result and will be reported as one. No hypothesis will be reworded after seeing output.

---

## 2. Fixed analysis rules

| Rule | Value |
|---|---|
| Primary docking readout | `d_cat` = Cys29(light) SG → P1 carbonyl carbon, Å |
| Attack-competent | `d_cat` ≤ 4.0 Å |
| Near-attack | 4.0 < `d_cat` ≤ 6.0 Å |
| Not engaged | `d_cat` > 6.0 Å |
| Undefined | `d_cat` not measurable. Counted and reported **separately**; never folded into "not engaged", which is a result rather than a measurement failure |
| Run 5 readout (C29A) | `d_cat_cb` = residue-29 **CB** → P1 carbonyl carbon, Å. Reported as a distribution (min / median / max) with **no threshold and no fraction** |
| Secondary readout | `d_ct` = nearest His110/His111 (ND1, NE2) → nearest C-terminal carboxylate O (OXT, O), Å |
| Anchored | `d_ct` ≤ 4.0 Å |
| `d_ct` interpretable for | `pep_CT` **only** — the internal peptides' C-termini are truncation artefacts |
| Negative control of record | `pep_N103`, retained — see the disclosure below |
| Enzyme active residues | light 22, 23, 29; heavy 110, 111, 199, 219, 221, 245 — identical in every run |
| Peptide active residues | P1 and P1′ only; for `pep_CT`, residues 139 and 140 |
| Peptide conformers | 3 per peptide, IDs: `c0001, c0217, c0433` |
| Statistics | Descriptive only, throughout. Counts and fractions. **No p-values anywhere in this study.** |
| Units of analysis | `docking_model` (Phase H) and `sequence` (Phase J). Neither is an independent replicate; both are refused by the Phase F guard |

**Why run 5 needs its own readout, fixed here before it is run.** `d_cat` is measured from the catalytic sulfur. CTSB_C29A has no sulfur, so in run 5 `d_cat` is **undefined by construction** — not unmeasured, and not a negative result. Comparing run 5 against run 2 therefore requires a distance that exists in both files. CYS and ALA share the CB atom, so `d_cat_cb` does. It measures **placement only** and carries no catalytic meaning whatsoever, which is precisely the binding-versus-catalysis distinction run 5 exists to make. It is given no threshold deliberately: inventing a CB-based cut-off would manufacture a criterion after the fact, and a distribution answers the question without one.

**Scramble control.** Seed `20260804`, `random.shuffle` on `SIAAATGF`. Resulting sequence recorded here **before** use: `GFSAATIA`

**Decision on `pep_N103`, fixed 2026-08-05 before any run.** `pep_N103` is **retained** as the protease-attribution control, with the following disclosed in full.

The complete CtsB cleavage-site list was extracted from the McGlinchey & Lee 2015 SI Appendix before this document was hashed (`05_docking/ctsb_sites.py`). It confirms that **N103/E104 is not a CtsB site** — it appears only in the CtsL panel — so the control's premise holds and the restrained scissile bond is genuinely attributed to a different protease. **However, the `pep_N103` 8-mer spans residues 100–107, and G101/K102 within it *is* a CtsB site**, two residues from the restrained bond. The control is therefore not CtsB-inert, and a favourable result for it will be ambiguous between restraint-dominance and genuine local affinity. That ambiguity is stated in the Methods and in Limitations.

An alternative, `pep_N122` (119–126, attributed to AEP), was considered and **rejected**: although free of CtsB *monomer* sites, N122/E123 is a CtsB site on *fibrils* (SI Table S13), which would have made it a worse control than the one it was meant to replace. Contamination is in any case the normal case rather than a defect peculiar to `pep_N103` — with twenty CtsB sites across 139 bonds, **73 % of all possible 8-mers contain at least one**. The achievable control is not a peptide CtsB never touches, but one whose *restrained scissile bond* CtsB is not reported to cleave, and `pep_N103` satisfies that. Sequence-independence is carried by `pep_SCR`, which is what it is for.

**Disclosure — what this scramble does and does not control for.** The shuffle was performed once, from the seed fixed in advance; no alternative was generated and none was inspected. It happened to leave residues 90, 91 and 92 unchanged:

```
       87 88 89 90 | 91 92 93 94
A90     S  I  A  A |  A  T  G  F
SCR     G  F  S  A |  A  T  I  A
        .  .  .  = |  =  =  .  .
```

Residues 90 and 91 are **P1 and P1′ — the two residues declared active in the docking restraints**. `pep_SCR` therefore carries the same restrained residue types as `pep_A90` and differs only at the flanking positions 87, 88, 89, 93 and 94. It tests whether the **flanking sequence** affects docked geometry with the scissile bond held constant. **It does not test scissile-bond identity, and is not described as testing sequence-independence in general.** This is stated in the Methods, in the figure legend, and in Limitations.

The seed was **not** re-rolled after this was noticed. Re-drawing a control because the realised draw was inconvenient is the "generate several and pick" that the pre-registered seed exists to prevent. The realised control also has a compensating virtue: because P1 and P1′ are identical to `pep_A90`, a comparable result between them is a sharp diagnostic of the failure mode §H5 of the protocol lists — that the active-site restraints, rather than the sequence, are driving the docking.

**How `pep_SCR` is built — fixed 2026-08-05, before it was built.** The scrambled peptide inherits the `pep_A90` backbone and residue numbering (87–94) from the same three conformers; only side-chain identities change, in the order fixed by the seed above.

| Field | Value |
|---|---|
| Tool | PyMOL 3.1.8, mutagenesis wizard, headless |
| Rotamer rule | most-probable rotamer, taken as offered — no manual selection |
| Refinement | none: no minimisation, no sculpting, no deliberate backbone relaxation. Rotamer-template superposition displaces mutated-residue backbone atoms by **0.099–0.137 Å** (measured, all three conformers); the build script fails above 0.30 Å |
| Order of mutation | N→C, residues 87 through 94, one session |
| P1 | residue **90** (fourth position of the 8-mer, matching `pep_A90`) |

Taking the most-probable rotamer without inspection is deliberate: a rule that permits looking at the result and choosing again is a rule that permits tuning the control. Because this peptide alone is built by side-chain replacement rather than extracted from the ensemble, it carries a modelling artefact the other four do not. That asymmetry is stated in the Methods and in the figure legend.

---

## 3. Run matrix, fixed in advance

| Run | Enzyme | Peptide | His110/111 | Tests |
|---|---|---|---|---|
| 1 | CTSB_wt | pep_G14 | protonated | H4 |
| 2 | CTSB_wt | pep_A90 | protonated | H4 |
| 3 | CTSB_wt | pep_N103 | protonated | H4 control |
| 4 | CTSB_wt | pep_SCR | protonated | H4 control |
| 5 | CTSB_C29A | pep_A90 | protonated | binding vs catalysis |
| 6 | CTSB_wt | pep_CT | protonated | H5 |
| 7 | CTSB_wt | pep_CT | neutral | H5 |

**Exploratory runs, declared here before submission and testing no hypothesis in this document:**

| Run | Enzyme | Peptide | His110/111 | Status |
|---|---|---|---|---|
| **E1** | CTSB_wt | `pep_T54_WT` (51–58, P2 = Ala53) | protonated | **EXPLORATORY** |
| **E2** | CTSB_wt | `pep_T54_A53T` (51–58, P2 = Thr53) | protonated | **EXPLORATORY** |

E1 and E2 arise from an observation made while extracting the complete CtsB cleavage-site list on 2026-08-05: **Ala53, the residue mutated in Aim 1, occupies the P2 position of the reported CtsB site T54/V55**, and P2 is read by CTSB's specificity-determining S2 subsite. Both peptides are **ensemble-derived** from Aim 1's own paired WT and A53T conformer sets — neither is mutated in silico, so the pair differs by the substitution and nothing else.

They are lettered rather than numbered so that no reader or later script mistakes them for pre-registered runs. **They contribute to no hypothesis in this document, appear in no fraction reported for H4, H5 or H6, and are analysed separately with the label prefix `EXPLORATORY_`.** H4, H5 and H6 were written before this observation existed and are unchanged by it. Full reasoning and the permitted wording are in §H7 of the protocol; the exploratory declaration, dated before submission, is in `99_deviations.md`.

All non-default HADDOCK settings identical across runs 1–5. Runs 6 and 7 must likewise be identical **to each other** in every respect except the His110/His111 states — they are a two-run comparison with no replication, so anything else that differs between them is uncontrolled and H5 becomes uninterpretable. `job_params.json` retained for every run.

**Histidine assignment, fixed here before any run — and subject to the capability gate below.** `CTSB_wt.pdb` contains **eight** histidines, enumerated from the file itself: chain A His45; chain B His97, His110, His111, His145, His190, His199, His239.

| Histidine | Runs 1–5, E1, E2, run 6 | Run 7 | Basis |
|---|---|---|---|
| **His110, His111** | doubly protonated (+) | **neutral** | occluding loop; the H5 variable, and the *only* two permitted to differ between runs 6 and 7 |
| **His199** | doubly protonated (+) | doubly protonated (+) | catalytic general acid/base — see below |
| His45, His97, His145, His190, His239 | pinned, identical | pinned, identical | non-catalytic; value read once from the server, then held fixed |

**His199 is protonated in every run, including run 5.** In papain-family cysteine proteases the catalytic Cys and His exist as a **thiolate–imidazolium ion pair**, which raises the histidine pKa well above 7. Modelling His199 as neutral would give a catalytically incompetent enzyme. This is the same physical statement as H6, which predicts Cys29 is >99 % thiolate at both pH values: the thiolate and the imidazolium are two halves of one claim, and this study must not assert one while modelling the other. It is held protonated in run 5 as well — the C29A mutant has no thiolate and therefore no ion pair, but changing His199 between runs 2 and 5 would confound the exact comparison run 5 exists to make.

**The other five are pinned, not chosen.** Topology generation is submitted once, the state the server assigns to each of the five is read and recorded verbatim in `99_logbook.md`, and those exact values are then held for every run. What they are matters far less than that they are identical everywhere; the failure mode being guarded against is the server assigning them differently at pH 5.0 and pH 7.4, so that runs 6 and 7 would differ by more than the two residues under test while still presenting as a clean two-level contrast.

**CHECK, before any H5 fraction is reported.** Diff the histidine block of run 6's `job_params.json` against run 7's. His110 and His111 must be the only differences. If anything else differs, H5 is uninterpretable and is reported as such rather than repaired.

**CAPABILITY GATE — OPEN, resolved 2026-08-10 before hashing and before any submission.** The control exists. It is the `run.cns` histidine-patch block, gated behind `autohis=false`, which the EASY level does not expose; the account is now at **GURU**. The HADDOCK 2.4 manual states: *"If this automatic option is turned off (`autohis=false`), you should specify the protonation state of histidines for each protein. If not defined all histidines will be protonated and thus carry a net positive charge."*

The form's dropdown maps onto this exactly:

| Option | Meaning |
|---|---|
| **HIS+** | **no patch** — the CNS topology builds histidine doubly protonated by default, so absence of a patch *is* the charged imidazolium |
| **HISD** | neutral, proton on ND1 |
| **HISE** | neutral, proton on NE2 |

**H5 is therefore tested as originally specified.** Runs 6 and 7 are performed; the contingency branch in §4 does not execute. H5's wording, thresholds and support criteria are unchanged from the versions fixed on 2026-08-05 — only its feasibility changed, and it changed before any model existed.

**`autohis=false` is mandatory, not preferable.** The parameter defaults to **true**, under which the server assigns states per run "based on energetics". Runs 6 and 7 could then have differed at histidines other than 110/111 while still presenting as a clean two-level contrast — precisely the confound this section exists to prevent. All eight histidines are specified explicitly in every run.

**Neutral tautomer = HISE, chosen on geometry.** Measured on `CTSB_wt.pdb`: His110 **NE2** lies 2.65 Å from Asp22 OD1, while ND1 is 4.75 Å away. HISE therefore removes the positive charge while preserving the hydrogen bond to Asp22 — the intended physical change. HISD would additionally break that contact, confounding charge with geometry. His111 is 10.07 Å from Asp22 and its tautomer is not structurally determined; HISE is chosen for consistency and is an arbitrary but fixed choice, identical in every run in which His111 is neutral.

**Assignment in server vocabulary:**

| Histidine | Runs 1–6, E1, E2 | Run 7 |
|---|---|---|
| His110 | `HIS+` | `HISE` |
| His111 | `HIS+` | `HISE` |
| His199 | `HIS+` | `HIS+` |
| His45, 97, 145, 190, 239 | `HIS+` | `HIS+` |

The five non-catalytic histidines are held **`HIS+` in every run**, so that runs 6 and 7 differ at His110 and His111 and nowhere else. This means run 7 is **not a global pH 7.4 model**: it is a *local* protonation change at the occluding loop, with the rest of the enzyme held fixed. That is the honest description and is the one used in the manuscript. It is also the correct experiment for H5, which is a hypothesis about the occluding loop and not about the enzyme's total charge.

**Terminal charge states, fixed here before any run.** The submission form carries two per-molecule toggles, *"The N-terminus of your protein is positively charged"* and *"The C-terminus of your protein is negatively charged"*, both defaulting to **OFF**. They are set by whether the terminus is real or an artefact of where the peptide was cut:

| Molecule | N-term charged | C-term charged | Basis |
|---|---|---|---|
| `CTSB_wt`, `CTSB_C29A` | **ON** | **ON** | Leu1 and Asp254 are genuine mature-enzyme termini |
| `pep_G14`, `pep_A90`, `pep_N103`, `pep_SCR`, `pep_T54_WT`, `pep_T54_A53T` | **OFF** | **OFF** | both termini are truncation artefacts; these 8-mers model a segment *within* an intact chain |
| `pep_CT` | **OFF** | **ON** | residue 133 is internal, but **Ala140 is the genuine α-syn C-terminus** |

**Why this is not a detail.** H5 asks whether the protonated occluding-loop histidines anchor the substrate's C-terminal **carboxylate**. If `pep_CT`'s C-terminus is left neutral, the anion that hypothesis is about does not exist, and run 6 would measure a distance to a COOH group while being reported as electrostatic anchoring.

Conversely, switching the C-terminal charge **on** for the internal peptides would manufacture the exact artefact protocol §H2.4 warns about: cathepsin B's occluding loop binds C-terminal carboxylates, so an internal 8-mer with a charged C-terminus could be anchored by the loop as though it were a genuine chain end, four residues from the restrained scissile bond. Leaving them neutral turns that written caveat into a structural control rather than a note in a figure legend.

**Two settings that must be identical in every run:** *Fix molecule at its original position during it0* = **OFF** for both molecules (fixing molecule 1 would suppress rigid-body sampling), and *Segment ID* left at its default (**A** for molecule 1, **B** for molecule 2). `dock_geometry.py` identifies chains by content — Gln23 plus residue 29 for the light chain, histidines at 110 and 111 for the heavy — and not by chain letter, so it is unaffected if the server collapses the enzyme's two chains under one segment ID.

**VERIFY BEFORE RUN 1.** Confirm from the processed structure or `job_params.json` how the enzyme's terminal-charge toggles are applied to a **two-chain** molecule: cathepsin B has four chain termini (Leu1, Asn47, Val50, Asp254), all genuine, and it is not evident from the form whether the toggles charge only the first and last or every chain terminus. Record what the server did.

**Settings of record, GURU level — identical in all nine runs.** These are non-default and are frozen here before any submission.

| Setting | Value | Why not the default |
|---|---|---|
| `autohis` | **false** | default `true` lets the server reassign histidines per run, confounding runs 6 and 7 |
| Rigid body (it0) | **10000** | HADDOCK divides sampling across ensemble members: at the default 1000 with 3 conformers each is sampled only ~333, against the documented rule of 1000 per member |
| Semi-flexible (it1) | **400** | protein-peptide tutorial value |
| Water refinement | **400** | protein-peptide tutorial value; gives *n* = 400 measured models per run |
| Clustering method | **RMSD** | FCC defaults are optimised for protein–protein; RMSD is recommended for peptides |
| Clustering cutoff | **5.0 Å** | the 7.5 Å protein–protein cutoff is documented as "very likely too large" for peptides |
| Minimum cluster size | **4** | peptide guidance |
| Remove buried active/passive residues | **OFF** | **critical** — see below |
| Automatically define passive around active | ON (default) | radius 6.50 Å, RSA 15.0, surface-as-passive OFF, RSA 40.0 — all defaults, recorded |

**Why the buried-residue filter is turned off.** The form defaults to removing active residues whose relative solvent accessibility falls below 15 %. Cys29 sits at the base of the active-site cleft, and several of the nine restrained enzyme residues are expected to fall below that threshold. Allowing the server to drop one would delete the central restraint of the study silently and without error. The filter is disabled, and the AIR definition in the returned `job_params.json` is checked against the nine intended residues before any run is analysed.

**Clustering does not affect the pre-registered readout**, which is computed over all water-refined models rather than cluster representatives. It is set correctly because the system is a peptide and because a "best model" figure panel drawn from mis-clustered output would mislead.

---

## 4. What counts as support, fixed before any result

Let *f* denote a peptide's attack-competent fraction — the number of its models with `d_cat` ≤ 4.0 Å divided by the number of models in which `d_cat` was **measurable**. Models with undefined `d_cat` are excluded from the denominator and their count is reported alongside every fraction.

**H4 supported** if *f*(`pep_G14`) and *f*(`pep_A90`) each exceed *f*(`pep_N103`) and *f*(`pep_SCR`) by **at least 0.20 in absolute terms**. That is, min(*f* at the two CtsB sites) − max(*f* at the two controls) ≥ 0.20.

**H4 partially supported** if that margin is met by one CtsB site but not the other. Reported as such, naming which. The design cannot rank the two CtsB sites against each other, so a split outcome is reported as a split outcome and not resolved in either direction.

**H4 not supported** if neither CtsB site clears the margin, or if any control equals or exceeds either CtsB site. Reported plainly as evidence that information-driven docking with active-site restraints cannot discriminate sites in this system.

**Why a fixed number rather than a judgement.** An earlier draft of this criterion asked whether the separation exceeded "the run-to-run variation seen between the two CtsB sites themselves". That is not usable: it estimates variability from two sites, and §H6 of the protocol states the design has no power to rank those two sites — the same difference cannot be uninterpretable as a result and authoritative as a yardstick. Worse, it defers the decision until after the numbers are visible, which is the exact failure a pre-registration exists to prevent. The 0.20 margin is chosen here, before any run, and is not moved afterwards. It is a reporting convention, not a physical constant.

**Run 5 (C29A) is not a test of H4** and contributes no *f*. It is read by comparing its `d_cat_cb` distribution against that of run 2 (CTSB_wt + `pep_A90`), which uses the same peptide. Comparable distributions are the **expected and desirable** outcome: they demonstrate that the geometry readout reports placement rather than chemistry, and therefore that a favourable HADDOCK score does not imply productive catalysis. This comparison is descriptive — two distributions, reported as min / median / max — and no threshold, fraction, or test is applied to it.

**The H5 capability gate is OPEN** (resolved 2026-08-10, before hashing and before any submission — see §2 and `99_deviations.md`). The account is at GURU and histidine protonation is set explicitly via `autohis=false`. Runs 6 and 7 are performed and H5 is tested as originally specified; the contingency branch below does not execute and is retained only for the record.

**H5 supported** if `pep_CT` anchoring fraction is higher with His110/His111 as `HIS+` than as `HISE`.

*Retained for the audit trail — the contingency that was pre-registered on 2026-08-05 while the gate appeared closed:* if explicit protonation control had proved unavailable, runs 6 and 7 would not have been performed, H5 would have been reported as **not tested**, and the `pep_CT` anchoring fraction from a single default-protonation run would have been reported descriptively with no pH claim. That branch is void because the capability exists.

**H5 not supported** otherwise. Note in advance: even if supported, this tests a *structural* prediction. The functional exo/endo pH switch is disputed in the literature and will not be claimed.

**H6** is evaluated as a calculation, not a test. It is reported as supported if the predicted thiolate fraction exceeds 90 % at both pH values, using both the PROPKA/H++ prediction and the literature pKa.

**Runs E1 and E2 have no support criterion, by design.** No outcome of the exploratory pair counts for or against any hypothesis in this document. There is deliberately no threshold, no direction and no pre-specified reading — writing one would make it a test in everything but name. It is reported descriptively whatever it shows, including if it shows nothing: an exploratory comparison reported only when it comes out interesting is not exploratory, it is selective.

---

## 5. Analysis units, fixed in advance

No unit in this study is an independent replicate, so no inferential test is licensed anywhere.

| Phase | Unit | Inferential tests |
|---|---|---|
| H (docking) | `docking_model` | **Refused** — models within a run share a starting structure and a scoring function; cluster members are near-duplicates |
| J (redox) | `sequence` | **Refused** — deterministic calculation on a single structure |

`phase_f.py` must refuse `docking_model` **explicitly**, not by falling through to a default. Confirm the refusal fires on a synthetic row before Phase H analysis begins.

---

## 6. Stopping rules

- No peptide will be added, removed, or re-centred after any result is seen.
- No threshold will be moved after any result is seen.
- Additional HADDOCK runs, if any, are exploratory and labelled as such in `99_deviations.md`.
- If a run fails technically (server error, malformed input), it is re-run with identical settings and both attempts are logged.
- No withdrawn aim will be reinstated after any result from Aims 2 or 4 is seen. If the carrier question is revisited, it is a new study with its own pre-registration.

---

## 7. Input hash manifest

SHA-256 of every input file, frozen at the time of writing: `1CSB.pdb` as downloaded, the two prepared enzyme structures, every single-conformer peptide file, every uploaded ensemble, and the four scripts in the provenance chain (`prep_ctsb.py`, `build_pep_scr.py`, `05_docking/make_ensembles.py`, `dock_geometry.py`).

Generate the block with the command below and paste its output — unedited — in place of the placeholder. The format matters: `--verify` parses these exact lines, so raw `shasum` output will not do.

```bash
python3 preregister.py --manifest np --emit-hashes
```

```
- `05_docking/structures/1CSB.pdb` : e57f759177eb4a1ab569c703bbec458939a63e02b963b09046eb7d6980282911
- `05_docking/structures/CTSB_C29A.pdb` : d5a0d72b039c0d0a0ccb0f8de600aeeb829194f964b790abba69813564c6af3a
- `05_docking/structures/CTSB_wt.pdb` : d7df226634df258219227edc81dc0f6fe6c79e8a8f62ebc35318c6d44ea57123
- `05_docking/structures/pep_A90_c0001.pdb` : 2116939615b2a159beffbc4b2d922bddab0ec8c3fbafac1d7fda73dff7ee18ec
- `05_docking/structures/pep_A90_c0217.pdb` : 7535cbb1192ec2b1897843611b8908aabe5305be009be7b5c58508bf22e87b9e
- `05_docking/structures/pep_A90_c0433.pdb` : 186fc5602140809ce94f0d57762661d19a1e1599128c1cbec778140a0e2a2beb
- `05_docking/structures/pep_CT_c0001.pdb` : 96ef3ed8d1f5a72a9990a223fb08663e0112a119b80ecbb2b7002f957179bec6
- `05_docking/structures/pep_CT_c0217.pdb` : 5f47e19086e304366aa75de6d51fa9ca67ea940186a2523d9514e55c3600bf5a
- `05_docking/structures/pep_CT_c0433.pdb` : 9401f0cf349a521edef5cf86408d0a20522994527bf475d4000f762476e1c33c
- `05_docking/structures/pep_G14_c0001.pdb` : d7561862e1f28381ac8f94cfc03dbc40da87e2b6c7cf73cfacb781b5390ff7e6
- `05_docking/structures/pep_G14_c0217.pdb` : 58050fad0dab8ba1df5ec4eb1391418bf21be5c94b8aeb3aacfd95265cedbe1f
- `05_docking/structures/pep_G14_c0433.pdb` : 3cc80b60c0ab0a5f285a2fcba1fb08277f9b953e51d73f36631e1cd9469f7d83
- `05_docking/structures/pep_N103_c0001.pdb` : 3d49a327c5c17818f8848329349c5689ecb739c7fdd81cb0a01937b5427a65be
- `05_docking/structures/pep_N103_c0217.pdb` : 76e5a1ae96c1ad96a6d7583421e9f907996001f35dad3b781387dd01ee6c3fa0
- `05_docking/structures/pep_N103_c0433.pdb` : 1fdb8317ec82967b50864c061fba93c7f7c3625cb6e658eea950f9fac443ae02
- `05_docking/structures/pep_SCR_c0001.pdb` : 27ececde4f50c399cbcf1916bd935fedee4d780c70af30cd8714bbf34b86a33c
- `05_docking/structures/pep_SCR_c0217.pdb` : 2761ca702dfdc655a7cb512d9dffccf092e4c336dea0f5a3ab8e2a164e1a7461
- `05_docking/structures/pep_SCR_c0433.pdb` : 13b31ed01e1892d57c028d8d79b30710ed21a031e49546d42a0c05381e1e8661
- `05_docking/structures/pep_T54_A53T_c0001.pdb` : d3942525cd18d2b14a8fd19b4c1249fc4924d958a9ef805e6dfe4fc0d0334bc5
- `05_docking/structures/pep_T54_A53T_c0217.pdb` : eb79c3cf0406e95765efb7e31fdde73665ed78aecc8bd882c1515d95918a32bd
- `05_docking/structures/pep_T54_A53T_c0433.pdb` : 090a47f1c4ce889da326a69a9dad6343bf0f1ce3317bab619d9156547efaca9f
- `05_docking/structures/pep_T54_WT_c0001.pdb` : efc9f3319b2e035a919d09c882a1902872fc83bec15c4a664abdf86d76a1948d
- `05_docking/structures/pep_T54_WT_c0217.pdb` : 494aedbd9e5b53013ed571ed74ee9c8ff959bc38afd37a1ef7edb9dfd304d529
- `05_docking/structures/pep_T54_WT_c0433.pdb` : c5567de92d93fa7ab384b67dfbe0e3db484354cae222559a8d13e1e22af65da5
- `05_docking/ensembles/pep_A90_ens3.pdb` : 9833d8951e974dcd3c73b85d7e3b3a220ccf1c5e631613bc722e1e9ba4f54b42
- `05_docking/ensembles/pep_CT_ens3.pdb` : 831d4d65418e4d4a4e5bd0f602a2f20559d1e2ac424702df10d7bd5cdfa1c221
- `05_docking/ensembles/pep_G14_ens3.pdb` : a8a2a65cda861033fa3a481acba4348a829676acff57e195e719b49ccc9f4ee4
- `05_docking/ensembles/pep_N103_ens3.pdb` : 327d1a7709c51ccf8a1348969f6bf162e1129426441d45cc400307afd1d16516
- `05_docking/ensembles/pep_SCR_ens3.pdb` : cddac27ad34d996d3dbd35ce6f05f3833f1dc621c43ac73dc07256de93c09509
- `05_docking/ensembles/pep_T54_A53T_ens3.pdb` : e75416b04d9610185b7d84aab5031f127350866ec7426e933c23a672fa33e496
- `05_docking/ensembles/pep_T54_WT_ens3.pdb` : 9c6adeddf878c51b208bba4d7099a9b500564e9a7244749e54caa6e18d5c50a7
- `prep_ctsb.py` : 36ec5397bbefd6e116032119620892fda54e000de797d60235b845d373fa9779
- `build_pep_scr.py` : 401627117a451a64ff91a87c163febb36218d1e81c8a0af452eb859a303ebefd
- `05_docking/make_ensembles.py` : a552b23bdb098784be0e5c8e3780ddf88e3a5245ce4e72a2ab9e282807f17508
- `dock_geometry.py` : 87f5c2cfeeaf2e2ed4ead4e90d5bbbbf804d1b9b29246dc1e1fa5f7b11d3dab0

# 35 input file(s) hashed 2026-08-10 13:41:57 KST
```

Re-verify at any time with:

```bash
python3 preregister.py --manifest np --verify
```

This checks the hashes recorded above against the files on disk and exits non-zero if any input has changed or gone missing. It does not touch the Aim 1 pre-registration, which has its own manifest and stays frozen (`python3 preregister.py --verify`).

---

## 8. Deviations register

Amendments to this document are **not** made here. They go to `99_deviations.md`, dated, with the reason and with an explicit statement of what had already been seen at the time of the amendment.

---

## 9. Disclosure — what had already been seen when this was written

At the time of writing:

- **All of Aim 1's results** were known: the negative and sign-consistent A53T effect on the monomer ensemble, the unresolvable truncation main effect, the untested H3, and the FoldX fibril ΔΔG of −0.57 kcal/mol per subunit opposite in sign to the monomer readouts.
- **The literature in Appendix B and Appendix F of the v2.1 protocol** was known, including the reported CtsB cleavage sites, the occluding-loop structural literature and its 2022 functional challenge, the catalytic Cys pKa range, and the nanoceria pro-oxidant reports.
- **The complete CtsB cleavage-site list** had been extracted from the McGlinchey & Lee 2015 SI Appendix on 2026-08-05 and was known in full: twenty sites, of which **eight lie inside the 45–95 primary readout window** (H50/G51, G51/V52, T54/V55, K60/E61, Q62/V63, T64/N65, G73/V74, A90/A91). Derivation: `05_docking/ctsb_sites.py`. Three consequences were known before this document was hashed:
  - `pep_A90` spans one of eight in-window CtsB sites, not the only one.
  - N103/E104 is **not** a CtsB site (CtsL only), so the `pep_N103` control's premise holds — but **G101/K102, inside the `pep_N103` 8-mer, is** a CtsB site, so that control is not CtsB-inert. The decision taken on this is recorded in §3 above and was made before any run.
  - **Ala53 is the P2 residue of the CtsB site T54/V55.** The residue mutated in Aim 1 sits in CTSB's specificity-determining S2 subsite. This was known before hashing and **no hypothesis here was written or reworded in response to it**. H4, H5 and H6 predate it and are unchanged. On 2026-08-05, before any job was submitted, it was decided to run the exploratory pair E1/E2 declared in §3; that decision, its date, and the statement that it tests nothing in this document are recorded in `99_deviations.md`. The permitted wording is fixed in §H7.2 of the protocol.
- **The CtsB fibril panel (SI Table S13) was known**, including that CtsB cleaves fibrils at only six sites, **none inside 45–95**, and that A90/A91 is monomer-only. This informed the Discussion framing in §1.4b of the protocol and the rejection of `pep_N122` as a control. It did not change any hypothesis here.
- **Quintin et al. (JBC 2023) had been read in full**, establishing that cathepsin B/L/K inhibition does not reduce the x-114 fragment in cells, so E114 is not attributed to cathepsin B.
- **No docking model and no pKa calculation had been generated or seen.** No peptide had been submitted to HADDOCK.
- The withdrawal of the carrier-bilayer aim had been decided, and the reasoning in §0.5 of the protocol was known. **No bilayer was ever built and no trajectory was ever generated**, so no result from that aim could have influenced anything written here.
- The `pep_SCR` sequence had been generated from the recorded seed and was known.

---

*Hash this file and record the hash in `99_logbook.md` before submitting HADDOCK run 1.*
