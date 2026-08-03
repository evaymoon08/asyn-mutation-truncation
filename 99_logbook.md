Installation Version Information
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

Alpha-Synuclein Download Versions (7/29)
    FASTA: Uniprot P37840
    PED: PED00024 (count: 576)
        24 conformers

Aggrescan3D 2.0
    A3D 2.0 REST, static mode. stability_calculations=0, dynamic_mode=0,
    aggregation_distance=10 (server default, confirmed in probe_raw.json).
    Probe job 4aa81c3a8959077, asyn_WT_full_c0001, 2026-07-29.
    NAC 61-95 recovered as sole positive-mean region (+0.502).

    key names in use: {'container_key': 'A3Dscore', 'avg_key': 'avg', 'table_key': 'tab'}
    settings the server applied: {'aggregation_distance': 10, 'stability_calculations': 0, 'dynamic_mode': 0, 'mutation_mode': 0}

Phase C — shared-window analysis (2026-07-31)
    PRE-REGISTRATION
        05_analysis/PREREGISTRATION.md written 2026-07-31 09:57:38 KST, freezing
        SHA-256 hashes of 13 input tables. Analysis (shared_window.py) run at
        10:05 the same day - pre-registration precedes analysis by 8 minutes.
        Re-verify at any time with:  python3 preregister.py --verify
        The document refuses to be overwritten; amendments go to 99_deviations.md.
        Its section 9 discloses what had already been seen at the time of writing.

    RULES FIXED IN ADVANCE
        shared window        residues 1-103 for every cross-construct comparison
        primary readout      mean A3D score over residues 45-95, per conformer
        sensitivity window   45-90 (truncation-boundary check)
        contrasts            paired WITHIN conformer
        statistics           descriptive only; NO p-values on predictor outputs

    5.1 LENGTH-NORMALISATION BIAS, recomputed with real data (Appendix G item 2)
        WT_full mean over 1-140     -0.7231
        WT_full mean over 104-140   -1.5832   (protocol's illustration assumed -3.00)
        WT_full mean over 1-103     -0.4142
        Arithmetic check (140*F - 37*T)/103 reproduces -0.4142 exactly.
        Spurious truncation "effect" from naive per-residue normalisation:
            +0.3089  (SD 0.0361 across 24 conformers)
        True shared-window truncation effect:  +0.0226
        -> a ~14-fold inflation produced by zero conformational change. This is the
           justification for the 5.2 shared-window rule and belongs in the paper.

    PRIMARY READOUT, A3D mean over 45-95, n = 24 conformers
        WT_full     mean +0.0562  SD 0.1159   A53T_full   mean +0.0498  SD 0.1146
        WT_1-103    mean +0.0622  SD 0.1136   A53T_1-103  mean +0.0550  SD 0.1131

    PAIRED PER-CONFORMER CONTRASTS (5.4)
        mutation effect, full-length   median -0.0071  IQR [-0.0082,-0.0043]  20/24
        mutation effect, truncated     median -0.0071  IQR [-0.0082,-0.0052]  21/24
        truncation effect, WT          median +0.0000  range [-0.1040,+0.1168]
        truncation effect, A53T        median +0.0000  range [-0.1040,+0.1115]
        INTERACTION I = D_trunc-D_full median +0.0000  range [-0.0069,+0.0000]
        Three-way split for truncation (WT), per the reporting clarification in
        99_deviations.md: 11 positive / 5 negative / 8 exactly zero;
        mean +0.0060, SD 0.0362; among the 16 non-zero, mean |effect| 0.0264.

        DIRECTION NOTE: the mutation effect is NEGATIVE and sign-consistent in
        20-21 of 24 conformers - A53T LOWERS the A3D score over 45-95, opposite to
        pre-registered H1. TANGO independently agrees (residues 52-56 fall 6.56 ->
        4.54 at pH 7.4). Two mechanistically different predictors agree against the
        hypothesis; reported as such.

    SENSITIVITY, primary readout over 45-90
        mutation effect, full-length   median -0.0078  20/24
        mutation effect, truncated     median -0.0078  21/24
        Truncation and interaction medians remain +0.0000. The mutation effect
        survives exclusion of the boundary zone, so it is not a boundary artefact.

    COMPANION DIAGNOSTIC, per-residue A3D at residue 53
        WT_full    +0.9432 SD 0.4867     A53T_full   +0.8429 SD 0.4723
        WT_1-103   +0.9847 SD 0.4785     A53T_1-103  +0.8736 SD 0.4686
        res53 A53T-WT, full-length  median -0.1289  21/24
        res53 A53T-WT, truncated    median -0.1289  23/24
        Largest |A53T-WT| residues (full-length): 53(-0.100), 52(-0.056),
        54(-0.050), 55(-0.036), 51(-0.027), 56(-0.021), 37(-0.014), 50(-0.012)
        - i.e. the substitution perturbs a neighbourhood, not one residue, as A3D's
        10 A aggregation radius predicts.

    A4D pH CROSSOVER (H2), shared-window mean over 45-95, n = 8 conformers
        pH 5.0  WT_full +0.0814  A53T_full +0.0540  WT_1-103 +0.0642  A53T_1-103 +0.0349
        pH 7.5  WT_full +0.1531  A53T_full +0.1254  WT_1-103 +0.1634  A53T_1-103 +0.1320
        mutation effect 8/8 sign-consistent and negative at BOTH pH values.
        truncation effect, WT: median -0.0040 at pH 5.0, +0.0112 at pH 7.5 - sign
        reverses between the two pH points, which is the crossover direction H2
        predicts. Small n; descriptive only.

    ANALYSIS TABLE (5.5)
        05_analysis/analysis_table.csv - 272 rows, long format.
        unit_type counts: conformer 256, sequence 16. No md_seed rows exist, so no
        inferential test is licensed anywhere in this study.

    TAIL-DISTANCE DIAGNOSTIC (descriptive, NOT pre-registered) - tail_distance.py
        Minimum heavy-atom distance from residues 104-140 to the primary window
        45-95, per conformer, on the WT_full constructs:
            median minimum distance 4.60 A, range [2.77, 22.14]
            median 5 of 51 window residues within the 10 A A3D radius, range [0,21]
            4 of 24 conformers have ZERO window residues in contact range
        Cross-check against A3D: all 4 zero-contact conformers have an exactly zero
        truncation effect (4/4); overall agreement 20/24.
        READING: the tail IS in contact with the primary window in 20 of 24
        conformers, so the near-zero truncation effect is NOT the readout failing
        to see the tail. Removing it changes per-residue scores by up to 1.35
        units, but the sign of the net effect on the window mean is
        conformer-specific and cancels across the ensemble. Shielding of the NAC
        region by the C-terminal tail is transient and heterogeneous in this
        ensemble, not a persistent structural feature.

    LIMITATION CARRIED FORWARD
        H3 (interaction / additivity) is NOT tested. The interaction contrast is
        built from a truncation effect that is itself sign-heterogeneous, so a
        near-zero interaction cannot be read as evidence of additivity. MD would
        have resolved this and has been dropped (see 99_deviations.md).

    Files: 05_analysis/PREREGISTRATION.md, phase_c_report.txt, analysis_table.csv,
    contrasts_A3D.csv, diagnostics_res53.csv, diff_profile.csv,
    tail_distance_summary.csv, tail_distance_perres.csv.
    Scripts: shared_window.py, preregister.py, tail_distance.py.

Phase D — fibril Delta-Delta-G (2026-08-03)
    MUTATION-ONLY READOUT. Nothing about truncation and no interaction term is
    claimed from it (protocol 6.4).

    Structure   2N0A (Tuttle et al., solid-state NMR, "ATOMIC-RESOLUTION STRUCTURE
                OF ALPHA-SYNUCLEIN FIBRILS"), downloaded from RCSB 2026-08-03.
                Contains NO MODEL/ENDMDL records - single model as served, so no
                model was selected. Chains A-J (ten). Residue 53 verified ALA in
                all ten chains before mutation.
    Ordered core evidence (logged because protocol 6.1's CHECK fails on this file
                - see 99_deviations.md):
                SHEET records span 38-55, 61-66, 70-78, 81-83, 88-97.
                Chain A residues 104-140 lie 18.87 A from chain B; the core packs
                at 1.80 A.
    Primary run  2N0A_core.pdb = 2N0A trimmed to residues 38-97, all ten chains
                (03_ddg/trim_core.py), 11,630 atoms dropped.
                RepairPDB, then BuildModel --numberOfRuns=5.
    Mutation string (protocol 6.3's example is malformed - see deviations):
                AA53T,AB53T,AC53T,AD53T,AE53T,AF53T,AG53T,AH53T,AI53T,AJ53T;
                FoldX resolved all ten at residue indices 15, 75, 135, 195, 255,
                315, 375, 435, 495, 555 (= 53-38 plus 60 per chain).

    RESULTS (negative = more stable, FoldX convention)
                                      total        SD      per chain
        trimmed 38-97 (primary)      -5.663      0.052       -0.566 kcal/mol
        untrimmed 1-140 (cross-check)-5.807      0.011       -0.581 kcal/mol
        per-chain difference                                  0.014 kcal/mol

    Cross-check reading: 0.014 kcal/mol is far inside FoldX's conventional ~0.5
    kcal/mol error and smaller than the primary run's own run-to-run SD. Trimming
    did not distort the local energetics at residue 53. The reason it agrees is
    that a MUTATION Delta-Delta-G is computed on the same atom set before and
    after, so the unrestrained regions appear in both terms and cancel. This does
    NOT extend to a truncation Delta-Delta-G, which would compare different atom
    sets and carry an uncancelled contribution from coordinates with no
    experimental restraint behind them.

    PERMITTED CLAIM (protocol 6.4): A53T alters predicted fibril-core stability by
    -0.57 kcal/mol per protofilament subunit.

    Note for the Discussion: this is OPPOSITE in sign to the monomer readouts. A3D
    and TANGO both place A53T as lowering aggregation propensity in the monomeric
    ensemble, while FoldX places it as stabilising the assembled fibril. Different
    states, not contradictory results, but it must be stated explicitly.

    Files: 03_ddg/ (trimmed), 03_ddg/untrimmed/ (cross-check, with repair.log and
    build.log retained).
2026-08-03  NOVELTY SEARCH (protocol 10.4 / Appendix G items 3-4) -- BLOCKER CLEARED.
    PubMed + Europe PMC (full-text), 5 PubMed queries, ~20 Europe PMC phrase queries,
    153 forward citations screened from Ohgita 2022 and Sorrentino 2018. Result is NOT
    a clean negative: the doubly-perturbed chain HAS been built twice, incidentally --
    Sot et al. Sci Rep 7:40859 (2017) built C-terminal deletions on an A53T background
    (no WT-truncated control, so the factors are not separable), and Chlebowicz et al.
    Sci Adv 9:eadh3457 (2023) added E46K/H50Q/A53T to a 35-110 backbone in a cellular
    seeding biosensor (supplementary fig. S3A). Neither crossed the factors in a design
    permitting an interaction estimate; neither touched the monomeric ensemble.
    "First to characterise the double perturbation" is NOT writable. Framing must rest
    on the factorial characterisation, and the stronger novelty is the monomer/fibril
    sign dissociation, for which no prior report was found.
    Deliverable 2: the "faster than even A53T or any PTM" sentence is Sorrentino's
    INTRODUCTION citing refs 35-41, not Sorrentino data. Verified against full text --
    that paper runs no A53T comparison at all. Sentence must be dropped; cite Ohgita
    2022 if the ranking is wanted.
    Deliverable 3: Li W et al. PNAS 2005;102(6):2162-2167 VERIFIED (PMID 15684072,
    doi:10.1073/pnas.0406976102). Protocol flag cleared.
    OPEN RISK: Ray et al. Nat Commun (2026) doi:10.1038/s41467-026-74627-3 -- same
    topic, same year, Buell/Galvagnion; full text paywalled and unread. Check Methods
    for a combined construct before submission.
    File: 06_manuscript/novelty_search.md

2026-08-03  NOVELTY SEARCH -- OPEN RISK CLOSED.
    Eva supplied the Ray et al. Nat Commun (2026) PDF (doi:10.1038/s41467-026-74627-3).
    Full text checked: NO COMBINED CONSTRUCT. Verified at the amino-acid sequence level,
    not just from the construct list -- the paper prints every sequence used, and parsing
    them gives A30P/H50Q/G51D/A53T all full-length 140 aa, while the truncations
    (dC1-125 len 125, dC1-110 len 110, Core len 81) all carry wild-type Ala at position 53.
    The two factors are never crossed; no additivity or interaction analysis anywhere.
    Ray 2026 is a NEAR MISS, not a scoop, and is now the strongest independent support
    for the framing: they conclude truncation >> point mutation and urge the field to look
    "away from single point mutations", congruent with our monomer-ensemble result. It is
    also a different observable (phase separation / condensate thermodynamics).
    No open scoop risks remain from this search. Verdict unchanged otherwise: the double
    perturbation was still built incidentally by Sot 2017 and Chlebowicz 2023, so no
    first-ever claim is writable.
    File: 06_manuscript/novelty_search.md (section 2.2 [N3] updated)
