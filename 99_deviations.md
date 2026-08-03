Deviations

Protocol pp. 9-10
    Ran following scripts instead
        cd /Users/evamoon/Desktop/asyn_project/01_constructs
        FOLDX=/Applications/foldxproMacOsSilicon/foldxpro20261231
        mkdir -p WT_full A53T_full
        printf 'AA53T;\n' > individual_list.txt
        python3 -c 'import json;print("\n".join(json.load(open("../00_ensemble/selection.json"))["selected"]))' \
        | while IFS= read -r f; do
            c="${f%.pdb}"
            echo "=== $c ==="
            cp "../00_ensemble/conformers/$f" . || continue
            "$FOLDX" --command=RepairPDB --pdb="$f" --output-dir=. >/dev/null || { echo "REPAIR FAILED: $c"; continue; }
            "$FOLDX" --command=BuildModel --pdb="${c}_Repair.pdb" \
            --mutant-file=individual_list.txt --numberOfRuns=1 --output-dir=. >/dev/null || { echo "BUILD FAILED: $c"; continue; }
            mv "${c}_Repair_1.pdb"    "A53T_full/asyn_A53T_full_${c}.pdb"
            mv "WT_${c}_Repair_1.pdb" "WT_full/asyn_WT_full_${c}.pdb"
        done
        echo "WT: $(ls WT_full | wc -l)  A53T: $(ls A53T_full | wc -l)  (expect 24 each)"
        ---
        cd /Users/evamoon/Desktop/asyn_project && python3 - <<'EOF'
        import glob
        def res53(p):
            for l in open(p):
                if l.startswith("ATOM") and l[12:16]==" CA " and int(l[22:26])==53: return l[17:20]
        for w in sorted(glob.glob("01_constructs/WT_full/*.pdb")):
            m = w.replace("WT_full/asyn_WT_full_", "A53T_full/asyn_A53T_full_")
            print(f"{w.split('/')[-1]:<34} WT:{res53(w)} A53T:{res53(m)}")
        EOF

Protocol pp. 12-13
    A3D: Ran following script instead
        cd /Users/evamoon/Desktop/asyn_project
        for C in WT_full A53T_full WT_1-103 A53T_1-103; do
        python3 a3d_batch.py submit --indir 01_constructs/$C --outdir 02_predictions/jobs_$C
        done

        cd /Users/evamoon/Desktop/asyn_project
        for C in WT_full A53T_full WT_1-103 A53T_1-103; do
        python3 a3d_batch.py collect --outdir 02_predictions/jobs_$C --csv 02_predictions/A3D_$C.csv
        done
        
    A4D:
        24 conformers -> stride 3 -> 8 kept
        : c0001, c0073, c0145, c0217, c0289, c0361, c0433, c0505

        A4D REST upload endpoint returns HTTP 400 server-side (documented example and empty-options request both fail; A3D control succeeds); submission done manually via web form; conformer count reduced to 8 by pre-registered stride; pH 7.5 substituted for 7.4 as 7.4 is not on the server grid. (A4D returns a pH series on a 4.0–9.0 grid at 0.5 steps; 7.4 is not available; 7.5 adopted as the upper comparison point)

        Collected the jobs with following script
            cd /Users/evamoon/Desktop/asyn_project
            python3 - <<'EOF'
            import a3d_batch as a3d
            for C in ["WT_full","A53T_full","WT_1-103","A53T_1-103"]:
                a3d.manifest_from_csv("02_predictions/a4d_submissions.csv",
                                    f"02_predictions/jobs_a4d_{C}", construct=C)
                a3d.collect_a4d(f"02_predictions/jobs_a4d_{C}",
                                f"02_predictions/A4D_{C}.csv")
            EOF

Protocol p. 14
    CamSol run in intrinsic (sequence) mode at pH 5, 7, 8. The CamSol-pH IPC pKa correction is unavailable — server-side TensorFlow/protobuf incompatibility in the IPC predictor (FileNotFoundError on ipc/output.csv); subsequent attempts also failed. The runs used are pH-responsive: profiles differ between pH 5 and 7 exclusively at residues 47-54 around His50, the only group titrating in that range. pH 7 and pH 8 outputs are byte-identical, so pH 7 is an exact rather than approximate stand-in for the protocol's pH 7.4.

Protocol p. 16 (5.4) — REPORTING CLARIFICATION, 2026-08-03
    Not a change to any pre-registered readout, window, or contrast. The quantities
    are exactly those computed by shared_window.py; only their verbal summary changes.

    shared_window.py reports each contrast as "median, IQR, range, sign-consistency",
    following 5.4. For the TRUNCATION and INTERACTION contrasts this summary is
    misleading, because 8 of 24 conformers have a value of exactly zero. The median
    therefore falls inside a block of exact zeros ("median +0.0000") and the
    sign-consistency count treats those zeros as disagreeing with it ("5/24, 21%"),
    which reads as a flat null when the underlying distribution is not one.

    From here on the truncation and interaction contrasts are additionally reported
    as a three-way split:
        truncation effect on the primary window (A3D 45-95, WT):
            11 positive / 5 negative / 8 exactly zero  (n = 24)
            mean +0.0060, SD 0.0362, range [-0.1040, +0.1168]
            among the 16 non-zero conformers: mean |effect| 0.0264
    The median/IQR/range/sign-consistency figures from shared_window.py are still
    reported unchanged alongside this split.

    REASON, with supporting measurement (tail_distance.py, descriptive diagnostic,
    not part of the pre-registered analysis):
        - The C-terminal tail (104-140) is within 10 A of the primary window (45-95)
          in 20 of 24 conformers; median minimum heavy-atom distance 4.60 A, median
          5 window residues in contact range.
        - All 4 conformers with zero contact have an exactly zero effect (4/4).
        - Where contact exists, per-residue A3D scores change by up to 1.35 units,
          but the sign of the net effect on the window mean varies by conformer.
        - The near-zero ensemble median is therefore cancellation across a
          heterogeneous, conformer-specific effect, NOT an absence of effect and NOT
          an inability of A3D to register the truncation.
    An earlier working hypothesis — that the tail is simply too far from the window
    for A3D's 10 A radius to register it — was tested by this measurement and is
    WRONG for 20 of 24 conformers. It is recorded here because it was acted on
    briefly before being checked.

Protocol p. 17 (5.6) — PRE-REGISTRATION AMENDMENT, 2026-08-03
    Written BEFORE the 1-119 constructs were built or scored. No 1-119 aggregation
    value has been computed or seen at the time of writing.

    ADDITION to 05_analysis/PREREGISTRATION.md: the optional 5.6 sensitivity check
    is adopted. Undertaken because molecular dynamics has been dropped, which
    removes the study's other robustness route, and because both cut sites (1-103
    and 1-119) appear in the literature.

    WHAT WILL BE BUILT
        WT_1-119 and A53T_1-119, by deleting residues 120-140 from the SAME
        full-length FoldX-repaired constructs used throughout, by the same PyMOL
        procedure as 3.6. Same 24 conformers, same one-to-one pairing.

    WHAT WILL BE COMPUTED
        Identical to the pre-registered analysis, with the truncated member of each
        pair replaced by its 1-119 counterpart:
            primary readout   A3D mean over residues 45-95, per conformer
            shared window     1-119 for any whole-window comparison
            contrasts         D_full(i), D_trunc119(i), I_119(i) = D_trunc119 - D_full
        Reported as median / IQR / range / sign-consistency, plus the three-way
        positive / negative / exactly-zero split adopted above.

    WHAT COUNTS AS AGREEMENT — fixed now, before seeing any result
        1. DIRECTION. The median of I_119 has the same sign as the median of I_103,
           OR both are exactly zero. This is the criterion 5.6 itself names.
        2. HETEROGENEITY. The positive / negative / zero split of the truncation
           effect at 1-119 is qualitatively similar to 1-103 (majority positive,
           a minority negative, a block of exact zeros).
        Criterion 1 failing means the interaction result is cut-site dependent and
        must be reported as such. Criterion 2 failing means the sign heterogeneity
        is a property of where the chain is cut rather than of tail removal, which
        changes the interpretation logged above and will be stated plainly.

    NOT A THIRD FACTOR LEVEL. 1-119 is a sensitivity analysis. It does not enter the
    2x2, and no 1-119 number will be reported as a main effect or interaction of the
    study proper.

Protocol p. 17 (5.6) — CONTINGENCY ON THE 1-119 AMENDMENT, 2026-08-03
    Recorded so that a commitment made in the amendment above is not silently
    dropped. The amendment is NOT withdrawn.

    WHAT WAS COMPLETED
        01_constructs/WT_1-119/    24 files
        01_constructs/A53T_1-119/  24 files
        Built by build_1119.py from the same full-length FoldX-repaired constructs
        used throughout, by the same PyMOL procedure as 3.6. Every file verified to
        have exactly 119 CA atoms and the correct residue 53 (ALA in WT, THR in
        A53T). Conformer IDs verified one-to-one across all six construct sets.

    WHAT IS BLOCKED, AND WHY
        Scoring. The AGGRESCAN server's TLS certificate expired 2026-07-29 (see the
        certificate entry in this file) and every REST submission fails certificate
        verification. Both 1-119 job manifests contain 0 jobs; nothing was
        submitted. The block is external and total: it is not a partial run.

        Certificate verification was NOT disabled to work around it. The results in
        this study are scientific measurements, and none was retrieved over a
        channel whose endpoint could not be authenticated. This was a deliberate
        choice and is stated in the README.

    OPTIONS CONSIDERED AND REJECTED
        - Manual submission through the web interface by accepting the browser's
          certificate warning: 48 uploads, reintroducing exactly the settings-drift
          risk 4.1 warns about, and collection would still fail over the same
          channel.
        - AGGRESCAN3D installed locally: the PyPI package is version 1.0.2 and is
          Python 2 code (SyntaxError on import under Python 3.8). Even installed,
          1.0.2 is not the A3D 2.0 the server runs, so its output could not be
          compared against the pre-registered 1-103 results. Version mismatch would
          confound the cut-site comparison with an implementation change.

    DECISION RULE, fixed now rather than after seeing whether the server returns
        A. If the certificate is renewed before submission, run the check exactly
           as pre-registered: submit both 1-119 sets to A3D with the same settings
           (stability off, dynamic off, distance at server default), collect, and
           run sensitivity_1119.py. Report against the two agreement criteria
           already fixed in the amendment above.
        B. If it is not renewed in time, report the check as ATTEMPTED AND BLOCKED,
           naming the cause. The built constructs and sensitivity_1119.py are
           deposited so that any reader can complete it in one pass once the server
           returns. The 5.6 robustness question is then explicitly OPEN, not
           answered and not quietly omitted.
        Under B, no wording anywhere may imply the cut-site robustness question was
        settled. The manuscript limitation reads: the 1-119 sensitivity check was
        pre-registered and built but could not be scored because the prediction
        server was unavailable; robustness of the interaction result to the choice
        of cut site is untested.

    REVIEW DATE: <set a date before manuscript submission and record the outcome
    here — either "renewed, ran as option A on <date>" or "not renewed, reported
    under option B">.

Protocol p. 18 (6.1) — FACTUAL CORRECTION TO THE PROTOCOL, 2026-08-03
    2N0A as deposited contains coordinates for residues 1-140 in ALL TEN chains
    (A-J), with no REMARK 465 missing-residue records. The 6.1 CHECK, which expects
    "first 38 ... last 97", returns "first 1 ... last 140". The protocol's premise
    is wrong for this file.

    The ordered core IS 38-97, as the literature states. Evidence from the entry
    itself:
        - SHEET records span 38-55, 61-66, 70-78, 81-83, 88-97. Nothing outside
          38-97 has defined secondary structure.
        - Measured on the deposited coordinates, residues 104-140 of chain A lie
          18.87 A from chain B, while the core packs at 1.80 A. The tail is splayed
          away from the fibril, not part of it.
    So the residues outside 38-97 have coordinates but no experimental restraints
    behind them.

    CONSEQUENCE, which is the opposite of what 6.1 assumed and more dangerous.
    6.1 reasons that FoldX "would compute Delta-Delta-G on an identical atom set
    before and after truncation and return the same number" - harmlessly blind. In
    fact FoldX would see a DIFFERENT atom set and return a DIFFERENT number,
    computed from coordinates carrying no experimental information. A blind readout
    returns nothing; this one would return a plausible-looking artefact.

    6.1's CONCLUSION is retained - fibril Delta-Delta-G is a mutation-only readout,
    and nothing about truncation or any interaction term is claimed from it - but
    for this corrected reason rather than the stated one.

    WHAT WAS RUN
        - 2N0A_core.pdb: 2N0A trimmed to residues 38-97 in all 10 chains
          (03_ddg/trim_core.py), so the energy rests only on restrained coordinates.
        - Single model. The file contains no MODEL/ENDMDL records, so 6.3's "which
          model" decision does not arise; it is not a selection of model 1.
        - All ten chains mutated in one FoldX mutation block
          (AA53T,BA53T,...,JA53T; comma-separated, single terminating semicolon),
          --numberOfRuns=5. Total and per-chain values both reported.
        - Residue 53 verified as ALA in all ten chains before mutation.
    LIMITATION: trimming creates artificial chain termini at residues 38 and 97 in
    every chain, which FoldX treats as charged. This cancels in the A53T-minus-WT
    difference, because both models are built from the same trimmed structure, but
    it would NOT cancel in an absolute stability figure.
    CROSS-CHECK: the same mutation is being run on the untrimmed 2N0A.pdb. If the
    per-chain Delta-Delta-G is similar, trimming did not distort the local
    energetics around residue 53; a large difference is itself reportable.

Protocol 8.2 (Phase F) — SCRIPT SUBSTITUTION AND REPORTING CONVENTIONS, 2026-08-03
    stats.R was never delivered with the protocol (nor were shared_window.py or
    a3d_batch.py; all three were written for this project). Phase F is implemented
    as phase_f.py, in Python, for consistency with the rest of the pipeline. R
    4.6.1 is installed but unused. The 8.2 guard is preserved and is the reason the
    script exists: it reads unit_type and refuses inferential tests on
    non-independent units. With MD dropped there are zero md_seed rows, so the
    refusal fires and no p-value appears anywhere in this study.

    TWO REPORTING CONVENTIONS, not pre-registered thresholds. Nothing is
    dichotomised on them and every underlying number is printed in full.
        SIGN_HIGH = 0.80        at or above this, a contrast is called resolvable
        SIGN_UNRESOLVED = 0.70  at or below this, 8.5's "near 50%" row applies
    They exist only to make the selection of an 8.5 outcome row reproducible
    rather than a judgement call made silently.

    SIGN-CONSISTENCY IS UNDEFINED WHEN THE MEDIAN IS EXACTLY ZERO. An earlier
    version of phase_f.py counted exact zeros as agreeing with a zero median,
    which turned the interaction contrast's 19-of-24 exact zeros into "79%
    sign-consistency" and caused the script to select 8.5 ROW 2, "departure from
    additivity" - the opposite of the truth. Corrected: sign-consistency is
    reported as undefined when the median is zero, and the three-way split is
    reported instead.

    A SECOND GUARD WAS ADDED for the same reason. 8.5 rows 1 and 2 both open with
    "both main effects present", so if either main effect is unresolvable neither
    row can be selected, whatever the interaction contrast looks like. phase_f.py
    now tests that before anything else. Without it, a near-zero interaction built
    from an unresolvable truncation effect reads as confirmed additivity - the same
    trap as net charge in 0.4 item 2, where a null is produced by construction
    rather than by biology.

    PHASE F OUTCOME AS SELECTED BY 8.5
        mutation main effect    median -0.0071, 20/24 (83%), direction NEGATIVE
                                - present and sign-consistent, but OPPOSITE to H1
        truncation main effect  median +0.0000, 11 positive / 5 negative / 8 zero
                                - NOT RESOLVABLE; both 8.5 pipeline checks pass
                                  (shared window applied; net charge swing
                                  +13.9986 at pH 7.4), so not a pipeline error
        interaction             median +0.0000, 2 positive / 3 negative / 19 zero
                                - NOT INTERPRETABLE
        H3 IS NOT TESTED - neither confirmed nor refuted.

Protocol 7 (Phase E) — SCOPING DECISION, 2026-08-03
    Molecular dynamics is dropped in full. No benchmark was run and the 7.4 gate was
    not evaluated; this is an a priori scoping decision, not a Tier C outcome, and
    must be described as such in Methods.
    Consequences, all of which follow from 1.6 and 8.3:
        - No inferential statistics anywhere in the study. Inferential tests were
          permitted only on independent MD seeds. Every readout is unit_type
          "conformer" or "sequence", so the statistics script's refusal is correct
          and expected behaviour, not an error.
        - H3 (interaction / additivity) is not tested. The interaction contrast from
          predictor outputs is uninformative for the reason logged above, and MD was
          the route that would have resolved it.
        - The 3.6 limitation stands unresolved: truncated constructs are sub-chains
          of full-length conformers and never relaxed into the ensemble a genuine
          1-103 chain would sample. The conformer-specific contact geometry driving
          the sign heterogeneity above is inherited from the full-length conformer.

2026-08-03: A3D/A4D server TLS certificate expired 2026-07-29 (ZeroSSL DV,
CN=biocomp.chem.uw.edu.pl, issuer ZeroSSL RSA DV SSL CA 2, serial
A28DB5CBE02207A41FEE5FC8A927C0C4, SHA-256 fingerprint
4C:E0:B4:8B:AC:7C:E4:12:56:88:25:1F:2E:EC:E0:D0:49:9E:36:CA:A0:3F:C0:17:68:DF:7B:8C:1B:A6:B2:28).
All REST access fails certificate verification; curl confirms independently of
Python. Nothing was submitted - both 1-119 manifests contain 0 jobs. The 5.6
sensitivity submissions are deferred until the certificate is renewed. Reported to
maintainers together with the A4D upload-endpoint fault. Certificate verification
was NOT disabled; no result in this study was retrieved over an unauthenticated
channel.

Protocol p. 19 (6.3) — ERROR IN THE PROTOCOL'S MUTATION STRING, 2026-08-03
    6.3 gives the multi-chain mutation string as:
        printf 'AA53T,BA53T,CA53T,DA53T,EA53T;\n' > individual_list.txt
    This is malformed for every chain after the first, and FoldX rejects it:
        Reading AA53T,BA53T,...
        Residue to Mutate ALAA53 has residue index 15
        BA53T   Specified residue not found.
        no mutations performed.

    FoldX parses each term as <wild-type residue><chain><position><mutant>, so
    "BA53T" means wild-type B (Asx) at position 53 of chain A - which does not
    exist. The chain letter is the SECOND character, not the first. The protocol's
    string happens to work for chain A only because the wild-type residue there is
    also alanine, which masks the error.

    CORRECT string for alanine 53 across chains A-J:
        AA53T,AB53T,AC53T,AD53T,AE53T,AF53T,AG53T,AH53T,AI53T,AJ53T;
    Verified: FoldX resolves all ten, at residue indices 15, 75, 135, 195, 255,
    315, 375, 435, 495, 555 - i.e. 53-38=15 plus 60 per chain, consistent with the
    trimmed 38-97 core.

    The comma-and-single-semicolon syntax in 6.3 is correct and was kept: one
    mutation block containing ten substitutions, not ten separate mutants.

