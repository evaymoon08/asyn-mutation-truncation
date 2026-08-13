# Deviations from the execution protocol

Every departure from the protocol as written, with its reason and its date.
Entries are **appended, never edited**: where a decision was later reversed or
corrected, the original entry stays in place and the correction follows it, so
that the sequence of decisions remains visible. Entries superseded in whole or in
part are flagged in the index below and carry a pointer at the top of the entry.

Sections are grouped by aim and, within each group, ordered by date. Historical
entries that name `05_analysis/` or `06_manuscript/` are left as written — they
record where a file was when the entry was made. The mapping to the final layout
is in [Part II](#part-ii--project-layout-scope-and-tooling).

---

## Index

### [Part I — Aim 1 (Protocol v2.0, Phases A–F)](#part-i--aim-1-protocol-v20-phases-af)

| entry | date | status |
|---|---|---|
| [pp. 9-10 — construct building: scripts run instead](#protocol-pp-9-10--construct-building-scripts-run-instead) | — | |
| [pp. 12-13 — AGGRESCAN3D and AGGRESCAN4D submission](#protocol-pp-12-13--aggrescan3d-and-aggrescan4d-submission) | — | |
| [p. 14 — CamSol](#protocol-p-14--camsol) | — | |
| [p. 16 (5.4) — reporting clarification](#protocol-p-16-54--reporting-clarification-2026-08-03) | 2026-08-03 | |
| [p. 17 (5.6) — pre-registration amendment: the 1-119 check](#protocol-p-17-56--pre-registration-amendment-2026-08-03) | 2026-08-03 | stands |
| [p. 17 (5.6) — contingency on the 1-119 amendment](#protocol-p-17-56--contingency-on-the-1-119-amendment-2026-08-03) | 2026-08-03 | |
| [A3D/A4D server TLS certificate expired](#2026-08-03--a3da4d-server-tls-certificate-expired) | 2026-08-03 | |
| [p. 17 (5.6) — provisional transport for the 1-119 check](#protocol-p-17-56--provisional-transport-for-the-1-119-sensitivity-check-2026-08-03) | 2026-08-03 | outcome appended 2026-08-05 |
| [p. 18 (6.1) — factual correction to the protocol](#protocol-p-18-61--factual-correction-to-the-protocol-2026-08-03) | 2026-08-03 | |
| [p. 19 (6.3) — error in the protocol's mutation string](#protocol-p-19-63--error-in-the-protocols-mutation-string-2026-08-03) | 2026-08-03 | |
| [Protocol 7 (Phase E) — scoping decision: MD dropped](#protocol-7-phase-e--scoping-decision-2026-08-03) | 2026-08-03 | |
| [8.2 (Phase F) — script substitution and reporting conventions](#protocol-82-phase-f--script-substitution-and-reporting-conventions-2026-08-03) | 2026-08-03 | |
| [8.2 / addendum 5 — Phase F guard made explicit](#protocol-section-82--addendum-section-5--phase-f-guard-made-explicit-2026-08-05) | 2026-08-05 | |

### [Part II — Project layout, scope and tooling](#part-ii--project-layout-scope-and-tooling)

| entry | date | status |
|---|---|---|
| [p. 5 — directory renumbering](#protocol-p-5-project-layout--directory-renumbering-2026-08-05) | 2026-08-05 | **superseded same day** |
| [Project layout — correction: final directory names](#project-layout--correction-to-the-entry-above-final-directory-names-2026-08-05) | 2026-08-05 | in force |
| [Addendum 0.5 — Aim 3 / Phase I withdrawn before any work](#addendum-v21-section-05--aim-3--phase-i-withdrawn-before-any-work-2026-08-05) | 2026-08-05 | |
| [preregister.py — NP manifest added](#preregisterpy--np-manifest-added-2026-08-05) | 2026-08-05 | |

### [Part III — Aim 2 / Phase H (cathepsin B docking)](#part-iii--aim-2--phase-h-cathepsin-b-docking)

| entry | date | status |
|---|---|---|
| [Four faults in the supplied scripts, fixed before any run](#addendum-v21-phase-h--four-faults-in-the-supplied-scripts-fixed-before-any-run-2026-08-05) | 2026-08-05 | |
| [H7 — exploratory run pair declared before submission](#addendum-v21-section-h7--exploratory-run-pair-declared-before-submission-2026-08-05) | 2026-08-05 | |
| [H1.4 — H5 capability gate, declared before hashing](#addendum-v21-section-h14--h5-capability-gate-declared-before-hashing-2026-08-05) | 2026-08-05 | **superseded 2026-08-10** |
| [H1.4-GATE — H5 capability gate opens](#addendum-v21-section-h14-gate--h5-capability-gate-opens-2026-08-10) | 2026-08-10 | supersedes the above |
| [H3.3 — sampling and clustering raised above defaults](#addendum-v21-section-h33--sampling-and-clustering-raised-above-defaults-2026-08-10) | 2026-08-10 | |
| [The "no molecular dynamics" sentence must be amended](#protocol-v20-section-8--addendum-section-5--the-no-molecular-dynamics-sentence-must-be-amended-2026-08-10) | 2026-08-10 | |
| [HADDOCK job names do not match protocol run numbers](#phase-h--haddock-job-names-do-not-match-protocol-run-numbers-2026-08-10) | 2026-08-10 | |
| [Settings freeze violated: waterrefine 400 vs 200](#phase-h--settings-freeze-violated-waterrefine-400-in-run-1-200-in-the-other-eight-2026-08-10) | 2026-08-10 | deviation stands; **resolution superseded** |
| [waterrefine resolved by re-run, not by truncation](#phase-h--waterrefine-resolved-by-re-run-not-by-truncation-2026-08-10) | 2026-08-10 | supersedes the resolution above |
| [Section 7 was never filled, and the logged hash is stale](#aims-2-and-4-pre-registration--section-7-was-never-filled-and-the-logged-document-hash-is-stale-2026-08-10) | 2026-08-10 | |
| [The starting conformer dominates d_cat](#phase-h--the-starting-conformer-dominates-d_cat-the-effective-sample-size-is-three-not-200-2026-08-11) | 2026-08-11 | post-hoc |
| [Post-hoc explanations for the H4 negative](#phase-h--post-hoc-explanations-for-the-h4-negative-what-was-checked-what-was-rejected-what-remains-untested-2026-08-11) | 2026-08-11 | post-hoc |

### [Part IV — Aim 4 / Phase J (redox)](#part-iv--aim-4--phase-j-redox)

| entry | date | status |
|---|---|---|
| [H6 fails its own criterion because the criterion was badly built](#aims-2-and-4-pre-registration-section-4--h6-fails-its-own-criterion-because-the-criterion-was-badly-built-2026-08-11) | 2026-08-11 | verdict unchanged |
| [Advance declaration: H++ will be run and reported whatever it shows](#phase-j--j1--advance-declaration-h-will-be-run-and-reported-whatever-it-shows-2026-08-11) | 2026-08-11 | binding |
| [H++ attempted, blocked by mandatory login](#phase-j--j1--h-attempted-blocked-by-mandatory-login-2026-08-11) | 2026-08-11 | later run by Eva — see `99_logbook.md` |

### [Part V — Environment and tooling](#part-v--environment-and-tooling)

| entry | date | status |
|---|---|---|
| [Gotchas that would bite a reproducer](#environment-and-tooling--gotchas-that-would-bite-a-reproducer-2026-08-11) | 2026-08-11 | |

---

# Part I — Aim 1 (Protocol v2.0, Phases A–F)

## Protocol pp. 9-10 — construct building: scripts run instead

Ran the following scripts instead:

```bash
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
```

Verification:

```bash
cd /Users/evamoon/Desktop/asyn_project && python3 - <<'EOF'
import glob
def res53(p):
    for l in open(p):
        if l.startswith("ATOM") and l[12:16]==" CA " and int(l[22:26])==53: return l[17:20]
for w in sorted(glob.glob("01_constructs/WT_full/*.pdb")):
    m = w.replace("WT_full/asyn_WT_full_", "A53T_full/asyn_A53T_full_")
    print(f"{w.split('/')[-1]:<34} WT:{res53(w)} A53T:{res53(m)}")
EOF
```

## Protocol pp. 12-13 — AGGRESCAN3D and AGGRESCAN4D submission

### A3D — ran the following scripts instead

```bash
cd /Users/evamoon/Desktop/asyn_project
for C in WT_full A53T_full WT_1-103 A53T_1-103; do
python3 a3d_batch.py submit --indir 01_constructs/$C --outdir 02_predictions/jobs_$C
done

cd /Users/evamoon/Desktop/asyn_project
for C in WT_full A53T_full WT_1-103 A53T_1-103; do
python3 a3d_batch.py collect --outdir 02_predictions/jobs_$C --csv 02_predictions/A3D_$C.csv
done
```

### A4D

24 conformers → stride 3 → 8 kept: `c0001, c0073, c0145, c0217, c0289, c0361, c0433, c0505`

A4D REST upload endpoint returns HTTP 400 server-side (documented example and
empty-options request both fail; A3D control succeeds); submission done manually
via web form; conformer count reduced to 8 by pre-registered stride; pH 7.5
substituted for 7.4 as 7.4 is not on the server grid. (A4D returns a pH series on
a 4.0–9.0 grid at 0.5 steps; 7.4 is not available; 7.5 adopted as the upper
comparison point.)

Collected the jobs with the following script:

```bash
cd /Users/evamoon/Desktop/asyn_project
python3 - <<'EOF'
import a3d_batch as a3d
for C in ["WT_full","A53T_full","WT_1-103","A53T_1-103"]:
    a3d.manifest_from_csv("02_predictions/a4d_submissions.csv",
                        f"02_predictions/jobs_a4d_{C}", construct=C)
    a3d.collect_a4d(f"02_predictions/jobs_a4d_{C}",
                    f"02_predictions/A4D_{C}.csv")
EOF
```

## Protocol p. 14 — CamSol

CamSol run in intrinsic (sequence) mode at pH 5, 7, 8. The CamSol-pH IPC pKa
correction is unavailable — server-side TensorFlow/protobuf incompatibility in the
IPC predictor (FileNotFoundError on `ipc/output.csv`); subsequent attempts also
failed. The runs used are pH-responsive: profiles differ between pH 5 and 7
exclusively at residues 47-54 around His50, the only group titrating in that
range. pH 7 and pH 8 outputs are byte-identical, so pH 7 is an exact rather than
approximate stand-in for the protocol's pH 7.4.

## Protocol p. 16 (5.4) — REPORTING CLARIFICATION, 2026-08-03

Not a change to any pre-registered readout, window, or contrast. The quantities
are exactly those computed by `shared_window.py`; only their verbal summary changes.

`shared_window.py` reports each contrast as "median, IQR, range,
sign-consistency", following 5.4. For the TRUNCATION and INTERACTION contrasts
this summary is misleading, because 8 of 24 conformers have a value of exactly
zero. The median therefore falls inside a block of exact zeros ("median +0.0000")
and the sign-consistency count treats those zeros as disagreeing with it ("5/24,
21%"), which reads as a flat null when the underlying distribution is not one.

From here on the truncation and interaction contrasts are additionally reported as
a three-way split:

```
truncation effect on the primary window (A3D 45-95, WT):
    11 positive / 5 negative / 8 exactly zero  (n = 24)
    mean +0.0060, SD 0.0362, range [-0.1040, +0.1168]
    among the 16 non-zero conformers: mean |effect| 0.0264
```

The median/IQR/range/sign-consistency figures from `shared_window.py` are still
reported unchanged alongside this split.

**REASON, with supporting measurement** (`tail_distance.py`, descriptive
diagnostic, not part of the pre-registered analysis):

- The C-terminal tail (104-140) is within 10 Å of the primary window (45-95) in
  20 of 24 conformers; median minimum heavy-atom distance 4.60 Å, median 5 window
  residues in contact range.
- All 4 conformers with zero contact have an exactly zero effect (4/4).
- Where contact exists, per-residue A3D scores change by up to 1.35 units, but the
  sign of the net effect on the window mean varies by conformer.
- The near-zero ensemble median is therefore cancellation across a heterogeneous,
  conformer-specific effect, NOT an absence of effect and NOT an inability of A3D
  to register the truncation.

An earlier working hypothesis — that the tail is simply too far from the window
for A3D's 10 Å radius to register it — was tested by this measurement and is
WRONG for 20 of 24 conformers. It is recorded here because it was acted on briefly
before being checked.

## Protocol p. 17 (5.6) — PRE-REGISTRATION AMENDMENT, 2026-08-03

Written BEFORE the 1-119 constructs were built or scored. No 1-119 aggregation
value has been computed or seen at the time of writing.

**ADDITION** to `05_analysis/PREREGISTRATION.md`: the optional 5.6 sensitivity
check is adopted. Undertaken because molecular dynamics has been dropped, which
removes the study's other robustness route, and because both cut sites (1-103 and
1-119) appear in the literature.

**WHAT WILL BE BUILT.** WT_1-119 and A53T_1-119, by deleting residues 120-140 from
the SAME full-length FoldX-repaired constructs used throughout, by the same PyMOL
procedure as 3.6. Same 24 conformers, same one-to-one pairing.

**WHAT WILL BE COMPUTED.** Identical to the pre-registered analysis, with the
truncated member of each pair replaced by its 1-119 counterpart:

```
primary readout   A3D mean over residues 45-95, per conformer
shared window     1-119 for any whole-window comparison
contrasts         D_full(i), D_trunc119(i), I_119(i) = D_trunc119 - D_full
```

Reported as median / IQR / range / sign-consistency, plus the three-way positive /
negative / exactly-zero split adopted above.

**WHAT COUNTS AS AGREEMENT** — fixed now, before seeing any result:

1. **DIRECTION.** The median of I_119 has the same sign as the median of I_103, OR
   both are exactly zero. This is the criterion 5.6 itself names.
2. **HETEROGENEITY.** The positive / negative / zero split of the truncation effect
   at 1-119 is qualitatively similar to 1-103 (majority positive, a minority
   negative, a block of exact zeros).

Criterion 1 failing means the interaction result is cut-site dependent and must be
reported as such. Criterion 2 failing means the sign heterogeneity is a property of
where the chain is cut rather than of tail removal, which changes the
interpretation logged above and will be stated plainly.

**NOT A THIRD FACTOR LEVEL.** 1-119 is a sensitivity analysis. It does not enter
the 2x2, and no 1-119 number will be reported as a main effect or interaction of
the study proper.

## Protocol p. 17 (5.6) — CONTINGENCY ON THE 1-119 AMENDMENT, 2026-08-03

Recorded so that a commitment made in the amendment above is not silently dropped.
The amendment is NOT withdrawn.

**WHAT WAS COMPLETED**

```
01_constructs/WT_1-119/    24 files
01_constructs/A53T_1-119/  24 files
```

Built by `build_1119.py` from the same full-length FoldX-repaired constructs used
throughout, by the same PyMOL procedure as 3.6. Every file verified to have exactly
119 CA atoms and the correct residue 53 (ALA in WT, THR in A53T). Conformer IDs
verified one-to-one across all six construct sets.

**WHAT IS BLOCKED, AND WHY.** Scoring. The AGGRESCAN server's TLS certificate
expired 2026-07-29 (see the certificate entry in this file) and every REST
submission fails certificate verification. Both 1-119 job manifests contain 0 jobs;
nothing was submitted. The block is external and total: it is not a partial run.

Certificate verification was NOT disabled to work around it. The results in this
study are scientific measurements, and none was retrieved over a channel whose
endpoint could not be authenticated. This was a deliberate choice and is stated in
the README.

**OPTIONS CONSIDERED AND REJECTED**

- Manual submission through the web interface by accepting the browser's
  certificate warning: 48 uploads, reintroducing exactly the settings-drift risk
  4.1 warns about, and collection would still fail over the same channel.
- AGGRESCAN3D installed locally: the PyPI package is version 1.0.2 and is Python 2
  code (SyntaxError on import under Python 3.8). Even installed, 1.0.2 is not the
  A3D 2.0 the server runs, so its output could not be compared against the
  pre-registered 1-103 results. Version mismatch would confound the cut-site
  comparison with an implementation change.

**DECISION RULE**, fixed now rather than after seeing whether the server returns:

- **A.** If the certificate is renewed before submission, run the check exactly as
  pre-registered: submit both 1-119 sets to A3D with the same settings (stability
  off, dynamic off, distance at server default), collect, and run
  `sensitivity_1119.py`. Report against the two agreement criteria already fixed in
  the amendment above.
- **B.** If it is not renewed in time, report the check as ATTEMPTED AND BLOCKED,
  naming the cause. The built constructs and `sensitivity_1119.py` are deposited so
  that any reader can complete it in one pass once the server returns. The 5.6
  robustness question is then explicitly OPEN, not answered and not quietly
  omitted.

Under B, no wording anywhere may imply the cut-site robustness question was
settled. The manuscript limitation reads: the 1-119 sensitivity check was
pre-registered and built but could not be scored because the prediction server was
unavailable; robustness of the interaction result to the choice of cut site is
untested.

**REVIEW DATE:** *&lt;set a date before manuscript submission and record the outcome
here — either "renewed, ran as option A on &lt;date&gt;" or "not renewed, reported under
option B"&gt;.*

## 2026-08-03 — A3D/A4D server TLS certificate expired

A3D/A4D server TLS certificate expired 2026-07-29 (ZeroSSL DV,
CN=biocomp.chem.uw.edu.pl, issuer ZeroSSL RSA DV SSL CA 2, serial
A28DB5CBE02207A41FEE5FC8A927C0C4, SHA-256 fingerprint
`4C:E0:B4:8B:AC:7C:E4:12:56:88:25:1F:2E:EC:E0:D0:49:9E:36:CA:A0:3F:C0:17:68:DF:7B:8C:1B:A6:B2:28`).
All REST access fails certificate verification; curl confirms independently of
Python. Nothing was submitted — both 1-119 manifests contain 0 jobs. The 5.6
sensitivity submissions are deferred until the certificate is renewed. Reported to
maintainers together with the A4D upload-endpoint fault. Certificate verification
was NOT disabled; no result in this study was retrieved over an unauthenticated
channel.

## Protocol p. 17 (5.6) — PROVISIONAL TRANSPORT FOR THE 1-119 SENSITIVITY CHECK, 2026-08-03

**DECISION.** The 5.6 sensitivity check was run over a TLS connection whose
certificate expiry was deliberately bypassed. This is a considered choice, taken
with the alternative (waiting indefinitely for a third party to renew a
certificate) judged worse for the project. It is recorded here in full so a reader
can discount the affected numbers if they disagree.

**WHAT WAS BYPASSED, AND WHAT WAS NOT.** The server certificate (ZeroSSL DV,
CN=biocomp.chem.uw.edu.pl, serial A28DB5CBE02207A41FEE5FC8A927C0C4) expired
2026-07-29 and was still expired at the time of this run. `a3d_batch.py` gained an
`--insecure-pinned` option which:

1. opens a raw TLS socket and compares the certificate's SHA-256 fingerprint
   against the value recorded from this same server on 2026-08-03, BEFORE any data
   is transferred;
2. aborts outright on mismatch — it does not fall back to unverified transport;
3. only then disables `requests`' verification, whose sole remaining objection is
   the expiry date.

```
Pinned fingerprint:
  4C:E0:B4:8B:AC:7C:E4:12:56:88:25:1F:2E:EC:E0:D0:
  49:9E:36:CA:A0:3F:C0:17:68:DF:7B:8C:1B:A6:B2:28
```

The live fingerprint was confirmed identical immediately before the run.

**HONEST LIMITS OF THIS.** Pinning establishes CONTINUITY — the same host
presenting the same certificate as when the fingerprint was recorded. It is
trust-on-first-use: the fingerprint was taken from the already-expired certificate,
so it carries no third-party attestation. It is materially stronger than a blanket
`verify=False` and materially weaker than a valid chain.

**SCOPE.** This transport was used ONLY for the 1-119 sensitivity check (WT_1-119,
A53T_1-119). Every result in the study proper — all four 2x2 constructs, A3D and
A4D — was retrieved earlier over a fully verified connection, before the
certificate lapsed. No pre-registered primary result depends on this transport.

**OUTCOME, 2026-08-05: THE CHECK WAS NOT COMPLETED.** The pinned transport worked
and all 48 jobs were accepted (WT_1-119 at 2026-08-03T01:24:11Z, A53T_1-119 at
01:26:36Z), but every job has stayed in "pending" for over 48 hours without
advancing to "queue" or "running". Re-sampled 2026-08-05T01:26Z: 12/12 still
"pending". The server's job worker is stalled. This is a THIRD concurrent fault on
that host, alongside the expired certificate and the broken A4D upload endpoint.

**CONSEQUENCE.** No 1-119 scores exist and none are reported. The 5.6 sensitivity
check remains outstanding and the cut-site robustness question is open. The
amendment above stands as written — if the server recovers, the check runs exactly
as pre-registered, with both agreement criteria still fixed in advance and no 1-119
result yet seen.

Since no data were retrieved, the provisional-transport caveat has no bearing on
any reported number. It is retained because the submission did occur over that
transport and the record should show it.

Submission settings match the study proper exactly (script_version v2.2, foldx
False, dynamic False, ph False, same endpoint). The server's echoed
`applied_settings` could not be captured, because that happens at collect time.

**NOTE ON THE SUBMITTING SCRIPT.** Submission was performed with an external
variant, `a3d_batch_fixed.py`, held outside the project tree, whose contents could
not be audited. Should the check ever be completed, COLLECTION must be run with the
project's own `a3d_batch.py` so the response-parsing path is identical to the one
that produced the 1-103 data, and the echoed `applied_settings` must be confirmed
as `{aggregation_distance: 10, stability_calculations: 0, dynamic_mode: 0}`.

## Protocol p. 18 (6.1) — FACTUAL CORRECTION TO THE PROTOCOL, 2026-08-03

2N0A as deposited contains coordinates for residues 1-140 in ALL TEN chains (A-J),
with no REMARK 465 missing-residue records. The 6.1 CHECK, which expects "first 38
... last 97", returns "first 1 ... last 140". The protocol's premise is wrong for
this file.

The ordered core IS 38-97, as the literature states. Evidence from the entry
itself:

- SHEET records span 38-55, 61-66, 70-78, 81-83, 88-97. Nothing outside 38-97 has
  defined secondary structure.
- Measured on the deposited coordinates, residues 104-140 of chain A lie 18.87 Å
  from chain B, while the core packs at 1.80 Å. The tail is splayed away from the
  fibril, not part of it.

So the residues outside 38-97 have coordinates but no experimental restraints
behind them.

**CONSEQUENCE, which is the opposite of what 6.1 assumed and more dangerous.** 6.1
reasons that FoldX "would compute Delta-Delta-G on an identical atom set before and
after truncation and return the same number" — harmlessly blind. In fact FoldX
would see a DIFFERENT atom set and return a DIFFERENT number, computed from
coordinates carrying no experimental information. A blind readout returns nothing;
this one would return a plausible-looking artefact.

6.1's CONCLUSION is retained — fibril Delta-Delta-G is a mutation-only readout, and
nothing about truncation or any interaction term is claimed from it — but for this
corrected reason rather than the stated one.

**WHAT WAS RUN**

- `2N0A_core.pdb`: 2N0A trimmed to residues 38-97 in all 10 chains
  (`03_ddg/trim_core.py`), so the energy rests only on restrained coordinates.
- Single model. The file contains no MODEL/ENDMDL records, so 6.3's "which model"
  decision does not arise; it is not a selection of model 1.
- All ten chains mutated in one FoldX mutation block (AA53T,BA53T,...,JA53T;
  comma-separated, single terminating semicolon), `--numberOfRuns=5`. Total and
  per-chain values both reported.
- Residue 53 verified as ALA in all ten chains before mutation.

**LIMITATION:** trimming creates artificial chain termini at residues 38 and 97 in
every chain, which FoldX treats as charged. This cancels in the A53T-minus-WT
difference, because both models are built from the same trimmed structure, but it
would NOT cancel in an absolute stability figure.

**CROSS-CHECK:** the same mutation is being run on the untrimmed `2N0A.pdb`. If the
per-chain Delta-Delta-G is similar, trimming did not distort the local energetics
around residue 53; a large difference is itself reportable.

## Protocol p. 19 (6.3) — ERROR IN THE PROTOCOL'S MUTATION STRING, 2026-08-03

6.3 gives the multi-chain mutation string as:

```bash
printf 'AA53T,BA53T,CA53T,DA53T,EA53T;\n' > individual_list.txt
```

This is malformed for every chain after the first, and FoldX rejects it:

```
Reading AA53T,BA53T,...
Residue to Mutate ALAA53 has residue index 15
BA53T   Specified residue not found.
no mutations performed.
```

FoldX parses each term as `<wild-type residue><chain><position><mutant>`, so
"BA53T" means wild-type B (Asx) at position 53 of chain A — which does not exist.
The chain letter is the SECOND character, not the first. The protocol's string
happens to work for chain A only because the wild-type residue there is also
alanine, which masks the error.

CORRECT string for alanine 53 across chains A-J:

```
AA53T,AB53T,AC53T,AD53T,AE53T,AF53T,AG53T,AH53T,AI53T,AJ53T;
```

Verified: FoldX resolves all ten, at residue indices 15, 75, 135, 195, 255, 315,
375, 435, 495, 555 — i.e. 53-38=15 plus 60 per chain, consistent with the trimmed
38-97 core.

The comma-and-single-semicolon syntax in 6.3 is correct and was kept: one mutation
block containing ten substitutions, not ten separate mutants.

## Protocol 7 (Phase E) — SCOPING DECISION, 2026-08-03

Molecular dynamics is dropped in full. No benchmark was run and the 7.4 gate was
not evaluated; this is an a priori scoping decision, not a Tier C outcome, and must
be described as such in Methods.

Consequences, all of which follow from 1.6 and 8.3:

- No inferential statistics anywhere in the study. Inferential tests were permitted
  only on independent MD seeds. Every readout is unit_type "conformer" or
  "sequence", so the statistics script's refusal is correct and expected behaviour,
  not an error.
- H3 (interaction / additivity) is not tested. The interaction contrast from
  predictor outputs is uninformative for the reason logged above, and MD was the
  route that would have resolved it.
- The 3.6 limitation stands unresolved: truncated constructs are sub-chains of
  full-length conformers and never relaxed into the ensemble a genuine 1-103 chain
  would sample. The conformer-specific contact geometry driving the sign
  heterogeneity above is inherited from the full-length conformer.

## Protocol 8.2 (Phase F) — SCRIPT SUBSTITUTION AND REPORTING CONVENTIONS, 2026-08-03

`stats.R` was never delivered with the protocol (nor were `shared_window.py` or
`a3d_batch.py`; all three were written for this project). Phase F is implemented as
`phase_f.py`, in Python, for consistency with the rest of the pipeline. R 4.6.1 is
installed but unused. The 8.2 guard is preserved and is the reason the script
exists: it reads `unit_type` and refuses inferential tests on non-independent
units. With MD dropped there are zero `md_seed` rows, so the refusal fires and no
p-value appears anywhere in this study.

**TWO REPORTING CONVENTIONS**, not pre-registered thresholds. Nothing is
dichotomised on them and every underlying number is printed in full.

```
SIGN_HIGH = 0.80        at or above this, a contrast is called resolvable
SIGN_UNRESOLVED = 0.70  at or below this, 8.5's "near 50%" row applies
```

They exist only to make the selection of an 8.5 outcome row reproducible rather
than a judgement call made silently.

**SIGN-CONSISTENCY IS UNDEFINED WHEN THE MEDIAN IS EXACTLY ZERO.** An earlier
version of `phase_f.py` counted exact zeros as agreeing with a zero median, which
turned the interaction contrast's 19-of-24 exact zeros into "79% sign-consistency"
and caused the script to select 8.5 ROW 2, "departure from additivity" — the
opposite of the truth. Corrected: sign-consistency is reported as undefined when
the median is zero, and the three-way split is reported instead.

**A SECOND GUARD WAS ADDED** for the same reason. 8.5 rows 1 and 2 both open with
"both main effects present", so if either main effect is unresolvable neither row
can be selected, whatever the interaction contrast looks like. `phase_f.py` now
tests that before anything else. Without it, a near-zero interaction built from an
unresolvable truncation effect reads as confirmed additivity — the same trap as net
charge in 0.4 item 2, where a null is produced by construction rather than by
biology.

**PHASE F OUTCOME AS SELECTED BY 8.5**

```
mutation main effect    median -0.0071, 20/24 (83%), direction NEGATIVE
                        - present and sign-consistent, but OPPOSITE to H1
truncation main effect  median +0.0000, 11 positive / 5 negative / 8 zero
                        - NOT RESOLVABLE; both 8.5 pipeline checks pass
                          (shared window applied; net charge swing
                          +13.9986 at pH 7.4), so not a pipeline error
interaction             median +0.0000, 2 positive / 3 negative / 19 zero
                        - NOT INTERPRETABLE
H3 IS NOT TESTED - neither confirmed nor refuted.
```

## Protocol section 8.2 / addendum section 5 — PHASE F GUARD MADE EXPLICIT, 2026-08-05

`phase_f.py` iterated a hard-coded tuple of four `unit_type`s. A `docking_model`
row entered the tally dict but was never printed and never refused — it simply
vanished. The addendum's own description was right: a guard that refuses by
accident is not a guard.

**CHANGES.** `docking_model` added to the vocabulary with an explicit licensing
string. Every non-licensed `unit_type` present is now REFUSED BY NAME in the report
rather than merely omitted from the licensed list. Any `unit_type` the script has
not been told about is now a hard abort with exit 1, instead of falling through —
licensing by omission is the exact failure this section exists to prevent.

**TESTED.** Synthetic `docking_model` row → "REFUSED explicitly:
unit_type=docking_model (1 rows)", exit 0. Synthetic unrecognised `unit_type` →
"ABORT. Unrecognised unit_type(s): ['bilayer_seed']", exit 1.

**NO AIM 1 NUMBER CHANGED.** The regenerated `phase_f_report.txt` was diffed
against the copy committed at f8e6ba1: the only differences are column padding, the
new `docking_model` line, and the two explicit refusal lines. Every computed value
is identical.

---

# Part II — Project layout, scope and tooling

## Protocol p. 5 (project layout) — DIRECTORY RENUMBERING, 2026-08-05

> **Superseded the same day** by "CORRECTION TO THE ENTRY ABOVE: FINAL DIRECTORY
> NAMES" below, which supplies the layout actually in force. The integrity check
> recorded here still stands.

The empty `04_md/` directory was removed and every later directory renumbered down
by one:

```
04_md/          -> deleted (molecular dynamics was dropped a priori;
                   the empty directory served no purpose)
05_analysis/    -> 04_analysis/
06_manuscript/  -> 05_manuscript/
```

**WHY THIS NEEDS AN ENTRY.** `04_analysis/PREREGISTRATION.md` is the frozen Aim 1
pre-registration. Moving a frozen document is exactly the kind of change that can
quietly become an edit, so the move was verified rather than assumed.

**INTEGRITY CHECK, 2026-08-05.** Every moved file was compared byte-for-byte
against its committed copy at f8e6ba1 (`git show HEAD:05_analysis/<file>`):

```
PREREGISTRATION.md      bb283709f772128a2560b82d8b2409912e7e3b6d6b5f059ff9f86b050e1286e5
analysis_table.csv          identical
analysis_table_full.csv     identical
contrasts_A3D.csv           identical
diagnostics_res53.csv       identical
diff_profile.csv            identical
phase_c_report.txt          identical
phase_f_report.txt          identical
tail_distance_perres.csv    identical
tail_distance_summary.csv   identical
06_manuscript/novelty_search.md -> 05_manuscript/  identical
```

All eleven match. The pre-registration was moved, not edited. Its content hash is
recorded above so the move can be audited after the rename is committed and git
rename-detection collapses the delete/add pair.

`python3 preregister.py --verify` passes against the new path: 13 input tables, all
matching the pre-registered hashes, exit 0.

**SCRIPTS UPDATED.** `preregister.py`, `shared_window.py`, `phase_f.py`,
`tail_distance.py`, `sensitivity_1119.py` and `figures_export.py` already write to
`04_analysis/`. `README.md` and `JEI_Protocol_v2.1_NP_Addendum.md` still referred to
the old paths and were corrected on 2026-08-05; no output path changed as a result,
only documentation.

**CONSEQUENCE FOR DEPOSITION.** The Zenodo record (10.5281/zenodo.21772425) was
deposited under the old numbering. If the renumbered tree is re-deposited, the
version note must state that `05_analysis/` and `06_manuscript/` were renamed and
that their contents are unchanged, so that a reader holding the earlier version can
map the two.

**NEW DIRECTORIES FOR PHASES H AND J.** The v2.1 addendum specified `07_docking/`
and `09_redox/`, numbers derived from the old scheme (07 after 06_manuscript, with
08 implicitly the withdrawn carrier-bilayer aim). Under the new numbering these
become:

```
06_docking/     Phase H, Aim 2
07_redox/       Phase J, Aim 4
```

No directory is reserved for the withdrawn aim, because no directory was ever
created for it. The retired labels Aim 3 and Phase I remain retired (addendum
section 0.5); this renumbering does not reuse them.

## Project layout — CORRECTION TO THE ENTRY ABOVE: FINAL DIRECTORY NAMES, 2026-08-05

The "DIRECTORY RENUMBERING" entry earlier today proposed `06_docking/` and
`07_redox/` for the two new aims, and recorded the manuscript directory as
`05_manuscript/`. That proposal was superseded the same day. This entry is APPENDED
rather than edited into the one above, so the sequence of decisions stays visible.

**FINAL LAYOUT, now in force:**

```
00_ensemble/     01_constructs/    02_predictions/   03_ddg/
04_analysis/     PREREGISTRATION.md, PREREGISTRATION_NP.md, analysis output
05_docking/      Phase H, Aim 2   (contains structures/)
06_redox/        Phase J, Aim 4
07_manuscript/   novelty search, manuscript drafts
```

So relative to the earlier entry: `06_docking` → `05_docking`, `07_redox` →
`06_redox`, `05_manuscript` → `07_manuscript`. The numbering is contiguous 00-07
with no gaps.

**NOTHING ABOUT THE AUDIT TRAIL CHANGES.** `04_analysis/` and the frozen Aim 1
pre-registration were not touched by this second rename; the integrity check
recorded in the earlier entry still stands, and `04_analysis/PREREGISTRATION.md`
still hashes to
`bb283709f772128a2560b82d8b2409912e7e3b6d6b5f059ff9f86b050e1286e5`.
`07_manuscript/novelty_search.md` is unchanged content under a new name.

**UPDATED.** `JEI_Protocol_v2.1_NP_Addendum.md`, `PREREGISTRATION_NP_template.md`,
`README.md` and `preregister.py` (INPUTS_NP glob) all now use the final names.
Historical entries in `99_logbook.md` that name `05_analysis/` or `06_manuscript/`
are LEFT AS WRITTEN: they record where a file was at the time the entry was made,
which is what a logbook is for. This entry is the map between them.

**ZENODO.** The existing record (10.5281/zenodo.21772425) was deposited under the
ORIGINAL scheme (`05_analysis/`, `06_manuscript/`). The next version's description
must state the mapping to the final layout above and that all contents are
unchanged, so a reader holding the earlier version can follow it.

## Addendum v2.1 section 0.5 — AIM 3 / PHASE I WITHDRAWN BEFORE ANY WORK, 2026-08-05

An earlier draft of the v2.1 nanoparticle addendum specified a third new aim: a
Martini coarse-grained simulation of the NP2 carrier bilayer (POPC/DOPC/cholesterol
patch, CTSB association, three independent seeds), labelled Aim 3 / Phase I.

IT WAS WITHDRAWN DURING DRAFTING, on 2026-08-04, BEFORE ANY WORK WAS DONE. No
bilayer was built. No topology was generated. No job was submitted. No trajectory
was run. NO RESULT WAS SEEN AT ANY POINT. This is an a priori scoping decision,
taken at the same stage and on the same basis as the a priori decision to drop
molecular dynamics from Aim 1, and it must be described that way in Methods if it
is described at all. It is NOT a result that was obtained and set aside.

**REASONS, in order of weight** (addendum 0.5):

1. It could not fail. A POPC/DOPC/cholesterol bilayer would have equilibrated to a
   known area per lipid and stayed intact. No outcome would have changed a sentence
   elsewhere in the paper.
2. It would have confirmed, not predicted. Jeon et al. built these liposomes,
   loaded them with cathepsin B and used them in cells.
3. It contained no alpha-synuclein — the only planned aim not connected to the
   study's spine.
4. The physics did not match the question. The payload sits in the vesicle lumen; a
   planar patch with CTSB above it models surface adsorption, not encapsulation.
5. It cost a rigour differentiator. Its three seeds were the only independent
   replicates anywhere in the study, and therefore the only thing forcing the "no
   p-values anywhere" claim to be qualified.

**CONSEQUENCE FOR THE STATISTICS CLAIM.** With the aim withdrawn, no unit of
analysis anywhere in the study is an independent replicate. The v2.0 Methods
sentence stands UNAMENDED and now covers the whole paper:

> No p-value is reported anywhere in this study. Every unit of analysis is a
> conformer, a sequence, or a docking model, none of which are independent
> replicates. Inferential statistics were licensed only for independent molecular
> dynamics seeds, and no molecular dynamics was performed.

*(Later amended on 2026-08-10 — see "THE 'NO MOLECULAR DYNAMICS' SENTENCE MUST BE
AMENDED" in Part III.)*

**RETIRED IDENTIFIERS.** The labels Aim 3 and Phase I are permanently retired and
must not be reused. Aim 4 and Phase J keep their labels for the same reason: a
reader comparing the protocol against this logbook must never find two different
things under one label. The numbering gap is deliberate. The manuscript presents
three aims in prose and does not expose the internal protocol numbering.

**THREE v1 ERRORS FOUND AND NOW MOOT**, retained so the audit trail shows they were
found rather than missed:

- "Martini 3 via CHARMM-GUI Martini Maker": Martini Maker's protein models are
  Martini 2.2 / ElNeDyn; Martini 3 protein topologies come from martinize2.
- "Reproduce the Jeon lipid ratio including NBD-PC": NBD-PC is a fluorescent
  reporter with no Martini parameters — a label, not a functional component.
- "CG-MD on Colab is a matter of installing GROMACS": conda-forge GROMACS is a CPU
  build; GPU requires a ~60 min source compile per session.

**IF REVISITED.** The version worth running is not a stability check but a
contrast: the carrier bilayer with and without peroxidized lipid species, asking
whether NP1's oxidative chemistry destabilises NP2's vehicle. That could fail, and
it belongs in Future Work, not in this paper. Per the Aims 2 and 4 pre-registration
section 6, it would be a new study with its own pre-registration, and it will not be
reinstated after any Aim 2 or Aim 4 result is seen.

## preregister.py — NP MANIFEST ADDED, 2026-08-05

Section 7 of the NP pre-registration template instructed
`python3 preregister.py --verify --manifest np`. That flag did not exist; argparse
defined only `--verify`, so the command exited 2. `verify()` was also hard-wired to
the Aim 1 document and its 13 input tables.

**ADDED.** `--manifest {aim1,np}`, defaulting to `aim1` so the existing Aim 1
command is unchanged, and `--emit-hashes` to produce the section 7 block in the
exact format `--verify` parses (raw shasum output does not parse). The NP inputs are
globbed — `06_docking/structures/*.pdb` plus the two scripts — because the peptide
file count depends on the conformer count. The script refuses to GENERATE the NP
document: it is written by hand from the template, and `preregister.py` only hashes
and verifies it.

The two manifests are independent. Neither command can modify the other's document,
so Aim 1 stays frozen while the second pre-registration is written.

**TESTED.** Aim 1 `--verify` unchanged (13 tables, exit 0). `--manifest np
--emit-hashes` then `--verify` against a filled-in document: 4 files, exit 0. One
input tampered with: "CHANGED", exit 1.

---

# Part III — Aim 2 / Phase H (cathepsin B docking)

## Addendum v2.1 Phase H — FOUR FAULTS IN THE SUPPLIED SCRIPTS, FIXED BEFORE ANY RUN, 2026-08-05

Found by review and by running the scripts on synthetic inputs, before any HADDOCK
job was submitted and before the NP pre-registration was hashed. No docking result
existed at any point, so nothing here was informed by data.

**1. `dock_geometry.py` COULD NOT MEASURE RUN 5 AT ALL.** `identify_chains()` found
the light chain by requiring a CYS at residue 29 bearing an SG atom. The C29A
catalytic-null control has neither, by design, so every model was skipped and the
script exited 1 with "no model could be measured". Reproduced on a synthetic C29A
complex.

Underlying problem, which is not just a parsing bug: `d_cat` is measured from the
catalytic sulfur, so for C29A it is UNDEFINED BY CONSTRUCTION — there is no sulfur,
therefore no bond to form. The protocol listed "C29A shows comparable engagement to
wild type" as an expected outcome without specifying a readout that exists in both
files.

FIX. The light chain is now identified by Gln23 plus residue 29 being CYS or ALA,
with no SG requirement. Gln23 rather than Asp22 because glutamine has no titratable
side chain, whereas a protonated aspartate is renamed ASH/ASPP at the acidic pH
most of the run matrix uses. A second readout was added, `d_cat_cb` = residue-29 CB
→ P1 carbonyl carbon, which exists in both CYS and ALA. Run 5 is read on `d_cat_cb`
against run 2, as a distribution with NO threshold and NO fraction. Fixed in the
pre-registration before any run.

**2. UNDEFINED MODELS WERE REPORTED AS "NOT ENGAGED".** The summary printed "not
engaged" as n − competent − near, which absorbed the "undefined" class. The CSV was
correct; the summary was not. Since the fractions are read off the summary, a parse
failure would have entered the manuscript as a genuine negative and inflated the H4
denominators with fake negatives. Reproduced on a model with the P1 carbonyl
removed. Undefined is now counted and printed separately, with a warning.

**3. THE HEAVY CHAIN WENT UNIDENTIFIED WHENEVER HISTIDINE NAMING CHANGED.**
`identify_chains()` required `resname == "HIS"` at 110 and 111. Histidine
protonation is precisely what runs 6 and 7 vary, and force fields encode it in the
residue name (HSD/HSE/HSP, HID/HIE/HIP). Any such output would have silently
emptied the two runs that test H5. Now accepts the three-character variants; the
four-character CHARMM names truncate to "HIS" in the PDB resname field and were
already covered.

**4. `prep_ctsb.py` WROTE NO TER RECORDS.** H1.1 stresses that the 47→50 break is
the excised maturation dipeptide and must not be "repaired"; with no TER, a
downstream parser may treat 47 and 50 as sequential and close it. TER is now written
after each chain and the count is checked.

Also in `prep_ctsb.py`: Glu245 is now verified as a landmark (it was restrained in
every run under H3.1 but never checked); chain breaks are now a FAIL when they touch
a restrained residue or the occluding loop 102-128 and a report otherwise, instead
of a bare warning; and the output SHA-256 checksums the success message always told
the user to record are now actually computed.

**VERIFICATION.** Synthetic 1CSB (chains A/B/D/E, CA030, waters) → ALL CHECKS
PASSED, exit 0, two TER records, HETATM count 0, mutant exactly one atom smaller.
Gap on the occluding loop → FAIL, exit 1. Gap at 60-62 → PASS, exit 0. Prepared
output fed to `dock_geometry.py` as a mock complex: wild type reports `d_cat` and
`d_cat_cb`, C29A reports `d_cat_cb` with `d_cat` undefined and an explicit note,
both exit 0.

## Addendum v2.1 section H7 — EXPLORATORY RUN PAIR DECLARED BEFORE SUBMISSION, 2026-08-05

**DECLARED IN ADVANCE.** This entry is written BEFORE the NP pre-registration is
hashed, BEFORE the peptides are built, and BEFORE any HADDOCK job of any kind is
submitted. No docking model of any peptide existed when it was written. That
ordering is the entire point of the entry.

**THE OBSERVATION, made 2026-08-05.** While extracting the complete CtsB
cleavage-site list from the McGlinchey & Lee 2015 SI Appendix (see the
`99_logbook.md` entry of the same date), it emerged that cathepsin B cleaves
alpha-synuclein at T54/V55. P1 is Thr54, so P2 is Ala53 — the residue mutated in
Aim 1. P2 is the side chain read by CTSB's S2 subsite, which is the
specificity-determining pocket of the enzyme. A53T therefore substitutes the P2
residue of a cathepsin B cleavage site.

**THE DECISION.** Two additional HADDOCK runs will be performed:

```
E1  CTSB_wt + pep_T54_WT    (residues 51-58, GVATVAEK, P2 = Ala53)
E2  CTSB_wt + pep_T54_A53T  (residues 51-58, GVTTVAEK, P2 = Thr53)
```

Both at pH 5, CTSB_wt, restraints and non-default settings IDENTICAL to runs 1-5,
peptide active residues 54 and 55, analysed with `--p1 54`.

**BOTH PEPTIDES ARE ENSEMBLE-DERIVED; NEITHER IS MUTATED IN SILICO.** They are
extracted from Aim 1's existing WT_full and A53T_full construct sets, which FoldX
built on the same 24 conformers, paired within conformer. The three conformers used
(c0001, c0217, c0433) are the same three used for every other Phase H peptide. The
pair therefore differs by the substitution and by nothing else — no rotamer choice,
no minimisation, no modelling artefact. Verified 2026-08-05: WT 51-58 = GVATVAEK
with Ala53; A53T 51-58 = GVTTVAEK with Thr53, in all three conformers.

**STATUS: EXPLORATORY.** These runs test NO hypothesis in
`04_analysis/PREREGISTRATION_NP.md`. H4, H5 and H6 were written before this
observation existed and are UNCHANGED by it — not reworded, not extended, not
reinterpreted. E1 and E2:

- contribute to no fraction reported for H4, H5 or H6;
- have NO support criterion, NO threshold and NO predicted direction, deliberately,
  because specifying one would make this a test in all but name;
- are lettered E1/E2 rather than numbered 8/9 so that no reader and no later script
  can mistake them for pre-registered runs;
- are written to `explor_geom_*.csv` and carry the label prefix `EXPLORATORY_` in
  every output row.

**THEY WILL BE REPORTED WHATEVER THEY SHOW**, including a null result. An
exploratory comparison reported only when it is interesting is not exploratory, it
is selective, and the pre-commitment here exists to remove that option.

**PERMITTED CLAIM.** Only that, having observed Ala53 at P2 of a reported CtsB site,
the docked geometry of the two peptides was compared descriptively. NOT permitted:
that A53T alters cathepsin B cleavage (nothing here measures cleavage); that the
result bears on any pre-registered hypothesis; that it was predicted. Two runs on
three conformers cannot establish a specificity effect, and the S2 preference for
this substrate is not independently known. Verbatim Discussion wording is fixed in
section H7.2 of the protocol.

**RUN COUNT.** Seven pre-registered runs plus two exploratory = nine. This is the
ceiling; no further runs are added without a further dated entry here.

## Addendum v2.1 section H1.4 — H5 CAPABILITY GATE, DECLARED BEFORE HASHING, 2026-08-05

> **Superseded 2026-08-10** by "H5 CAPABILITY GATE OPENS" below: the premise —
> that HADDOCK 2.4 has no histidine protonation control — was wrong. Retained
> unedited, as written.

**DECLARED IN ADVANCE**, as with the exploratory pair above: written BEFORE the NP
pre-registration is hashed and BEFORE any HADDOCK job is submitted. No docking model
exists. This is a technical capability of the server, known in advance, not a
response to any result.

**THE FINDING.** The HADDOCK 2.4 submission form was inspected in full, on this
account, BOTH before and after uploading `CTSB_wt.pdb` (Molecule 1) and
`pep_G14_ens3.pdb` (Molecule 2). All three tabs — Input data, Input parameters,
Docking parameters — were read. THERE IS NO HISTIDINE PROTONATION CONTROL. The
post-upload Molecule 1 panel offers only the interactive sequence viewer,
active/passive residue text fields, and solvent-accessibility filters.

**ACCESS LEVEL IS "EASY"**, confirmed by the on-form notice "At the easy level, you
must supply active and/or passive residues for your first protein." The form states
elsewhere that docking parameters can be changed only at EXPERT or GURU level.

**WHY THIS MATTERS.** H5 is defined as a two-run contrast in which runs 6 and 7
differ ONLY in the His110/His111 protonation states. If those states cannot be set,
that contrast cannot be constructed, and H5 AS SPECIFIED CANNOT BE RUN.

**THE GATE, fixed now:**

> H5 is tested as specified IF AND ONLY IF explicit per-residue histidine
> protonation control is available at submission time.
> IF IT IS NOT: runs 6 and 7 are NOT performed, H5 is NOT TESTED, and the pep_CT
> anchoring fraction from a single run at the server's default protonation is
> reported descriptively as a one-condition structural observation, with NO pH CLAIM
> OF ANY KIND.

**WHY A GATE IS LEGITIMATE HERE.** The condition is a property of the server,
knowable and known before any data exist, and it is being fixed in advance rather
than chosen after seeing runs 1-5. This is the same construction Aim 1 used twice:
H3 was reported as NOT TESTED when the truncation main effect proved unresolvable,
and the 1-119 sensitivity check was reported as BUILT BUT UNSCORED when the
AGGRESCAN server failed. An untested hypothesis declared in advance and reported as
untested costs nothing. A pH contrast run WITHOUT protonation control and reported
as one would be a different experiment wearing H5's label, and that is the outcome
this entry forbids.

**ACTION.** EXPERT/GURU access is being requested from the Bonvin lab. That is the
only route that preserves H5 as designed. If it is granted, the Molecule 1 panel
must be RE-INSPECTED and the control CONFIRMED to exist before the gate is treated
as open — an upgrade is not by itself evidence that the field appeared.

**UNAFFECTED.** Runs 1-5 and the exploratory pair E1/E2 are all at pH 5 and require
no protonation control. H4, H6 and the C29A comparison are untouched.

**ONE CONSEQUENCE TO REPORT HONESTLY.** At EASY level the docking parameters cannot
be altered at all, so every run necessarily uses identical server defaults. The H3.3
requirement that settings be frozen across runs is therefore satisfied
automatically. This must be described as a consequence of the access restriction,
NOT claimed as a control that was deliberately imposed.

**SETTINGS OF RECORD at EASY level**, identical for both molecules, every run:

```
remove buried active/passive residues            ON
minimum RSA to consider a residue accessible      15.0
automatically define passive around active        ON
radius around active residues                     6.50 A
automatically define surface residues as passive  OFF
minimum RSA for surface neighbours as passive     40.0
```

## Addendum v2.1 section H1.4-GATE — H5 CAPABILITY GATE OPENS, 2026-08-10

**SUPERSEDES** the entry "H5 CAPABILITY GATE, DECLARED BEFORE HASHING, 2026-08-05".
That entry recorded that no histidine protonation control existed and
pre-registered a contingency in which H5 would not be tested. THE PREMISE WAS WRONG,
and this entry corrects it. Appended rather than edited, so the sequence stays
visible.

**WHAT WAS WRONG.** The control is not absent from HADDOCK 2.4. It is the `run.cns`
"histidine patches" block, gated behind `autohis=false`, which the EASY access level
does not expose. The account is now at GURU, and the HADDOCK 2.4 manual documents it
directly:

> "If this automatic option is turned off (autohis=false), you should specify the
> protonation state of histidines for each protein. If not defined all histidines
> will be protonated and thus carry a net positive charge."

The HISD / HISE / HIS+ dropdown maps onto this exactly: HIS+ is the absence of a
patch, because the CNS topology builds histidine doubly protonated by default; HISD
and HISE are the two neutral patches.

**GATE STATUS: OPEN.** H5 is tested as originally specified. Runs 6 and 7 are
performed. The contingency branch (H5 not tested, single-condition descriptive
report) does not execute.

**NOTHING WAS SEEN BEFORE THIS CHANGED.** No HADDOCK job of any kind has been
submitted. No docking model exists. The pre-registration has NOT been hashed. This
correction is therefore made in advance of all data, and H5's wording, thresholds
and support criteria are UNCHANGED from the versions fixed on 2026-08-05 — only the
question of whether the run is possible has changed.

**A CONFOUND THE DEFAULT WOULD HAVE CAUSED SILENTLY.** `autohis` defaults to TRUE.
Left at the default, the server assigns histidine states "based on energetics"
independently per run, so runs 6 and 7 could have differed at histidines other than
110/111 while still presenting as a clean two-level contrast — the exact failure the
pre-registration was written to prevent. `autohis=false` with all eight histidines
specified explicitly is therefore MANDATORY, not merely preferable.

## Addendum v2.1 section H3.3 — SAMPLING AND CLUSTERING RAISED ABOVE DEFAULTS, 2026-08-10

Declared before any submission; no model exists.

**SAMPLING.** HADDOCK divides sampling across ensemble combinations: with sampling
X, n peptide conformers and m protein conformers, each pair is sampled X/(n*m)
times. At the default it0=1000 with our 3 conformers that is 333 rigid-body models
per conformer, against the documented rule of "1000 rigid-body models per member of
the ensemble". The HADDOCK2.4 protein-peptide tutorial uses 10000 / 400 / 400.

```
ADOPTED, identical in all nine runs:
    rigid body (it0)          10000
    semi-flexible (it1)         400
    water refinement            400
```

Side effect: n per run rises from ~200 to 400 measured models, which is reported in
every figure legend.

**CLUSTERING.** Defaults (FCC, 0.60) are optimised for protein-protein docking; the
documentation states the protein-protein cutoff "is very likely too large in the
case of protein-peptide complexes" and recommends RMSD clustering for peptides.

```
ADOPTED: method RMSD, cutoff 5.0 A, minimum cluster size 4.
```

This does NOT change the pre-registered readout, which is computed over ALL
water-refined models rather than cluster representatives. It is set correctly
because the system is a peptide, and because reporting a "best model" figure panel
from mis-clustered output would be misleading.

**BURIED-RESIDUE FILTER TURNED OFF.** The form defaults to "Remove buried
active/passive residues from selection" ON, with a 15% relative solvent
accessibility threshold. Cys29 sits at the base of the active-site cleft and several
of the nine restrained enzyme residues are expected to fall below that threshold.
Allowing the server to silently drop a restrained residue would delete the central
restraint of the entire study without any error.

```
ADOPTED: the filter is turned OFF, and the AIR definition in the returned
job_params.json is checked against the nine intended residues before any run
is analysed. This is a deliberate non-default and is recorded as such.
```

**ALL THREE CHANGES APPLY IDENTICALLY TO ALL NINE RUNS**, so the H3.3 settings
freeze is preserved. At EASY level the freeze had been satisfied trivially because
nothing could be changed; at GURU it becomes a real obligation and is met by using
one saved parameter set for every run.

## Protocol v2.0 section 8 / addendum section 5 — THE "NO MOLECULAR DYNAMICS" SENTENCE MUST BE AMENDED, 2026-08-10

Found by reading the HADDOCK 2.4 protocol documentation before any run.

**THE PROBLEM.** The study's Methods sentence reads "The study therefore contains no
molecular dynamics of any kind", and the statistics sentence reads "Inferential
statistics were licensed only for independent molecular dynamics seeds, and no
molecular dynamics was performed." HADDOCK's three-stage protocol is:

```
it0    rigid-body ENERGY MINIMISATION in Cartesian space
it1    "semi-flexible simulated annealing (SA) IN TORSION ANGLE SPACE"
water  "The default in HADDOCK2.4 is to perform only a final energy
        minimisation. But it is also possible to perform a short MD
        refinement in an explicit solvent layer"
```

Stage it1 is simulated-annealing molecular dynamics. It is intrinsic to HADDOCK and
cannot be skipped. A reviewer who knows HADDOCK would catch "no molecular dynamics
of any kind" immediately, and would be right.

**DECISION 1 — THE OPTIONAL WATER MD IS LEFT OFF.** HADDOCK 2.4's final stage
defaults to energy minimisation only; the explicit-solvent MD is an opt-in toggle on
the submission form. It stays OFF in all nine runs. This is the default, it is
recorded as a setting of record, and it keeps the only MD in the study confined to
the unavoidable it1 stage.

**DECISION 2 — THE SENTENCE IS AMENDED, NOT DEFENDED.** Replacement wording, to be
used verbatim:

> No p-value is reported anywhere in this study. Every unit of analysis is a
> conformer, a sequence, or a docking model, none of which are independent
> replicates. Inferential statistics were licensed only for independent molecular
> dynamics seeds, and no molecular dynamics simulation was performed as a source of
> data. HADDOCK's semi-flexible refinement stage performs simulated annealing in
> torsion angle space internally as part of model generation; no trajectory from
> that stage is retained, analysed, or treated as a replicate.

**WHAT IS PRESERVED.** The statistical argument is untouched: the licensing
criterion was always INDEPENDENT MD SEEDS AS UNITS OF ANALYSIS, and HADDOCK's
internal annealing produces neither seeds nor independent units — every model in a
run shares a starting structure and a scoring function. The categorical "no p-values
anywhere" claim stands. What changes is only the flat assertion that no MD of any
kind occurs, which was inaccurate.

**WHAT IS LOST.** The clean one-line claim. That is the correct trade: an accurate
sentence a reviewer cannot puncture beats a tidy one that is wrong.

Corrected BEFORE the NP pre-registration was hashed and before any run.

## Phase H — HADDOCK JOB NAMES DO NOT MATCH PROTOCOL RUN NUMBERS, 2026-08-10

Two jobs were submitted under names that disagree with the pre-registered run
matrix. HADDOCK job names cannot be edited after submission, so the mapping is fixed
here and is authoritative.

| protocol run | server job id | server runname | |
|---|---|---|---|
| 1 | 745546 | `run1_wt_pepG14` | |
| 2 | 745585 | `run2_wt_pepA90` | |
| 3 | 745591 | `run3_wt_N103` | ← "pep" omitted |
| 4 | 745594 | `run4_wt_pepSCR` | |
| 5 | 745598 | `run4_C29A_pepA90` | ← MISNUMBERED "run4" |
| 6 | 745622 | `run6_wt_pepCT` | |
| 7 | 745760 | `run7_wt_pepCT` | |
| E1 | 745762 | `runE1_wt_pepT54_wt` | |
| E2 | 745765 | `runE2_wt_pepT54_A53T` | |

**THE DANGEROUS ONE** is protocol run 5, the C29A catalytic-null control, which was
submitted as `run4_C29A_pepA90`. Protocol run 4 is the pep_SCR scramble control,
submitted as `run4_wt_pepSCR`. TWO different jobs therefore begin `run4_`, and naming
downloaded files by server job name would conflate the scramble control with the
catalytic-null control — two runs that test completely different things.

**WHY THIS IS RECOVERABLE, AND VERIFIED.** Run identity does not depend on the name.
Every run was re-identified from its CONTENT by `audit_runs.py`:

- residue 29 in the uploaded enzyme is ALA in exactly one job (745598), which is
  therefore the C29A run, i.e. protocol run 5;
- the uploaded peptide ensemble was matched by coordinate hash against the local
  ensemble files, which disambiguates runs 2 and 4 (both have molecule-2 active
  residues [90,91]) and E1 from E2 (both [54,55]);
- run 7 is the only job with neutral histidines.

All nine runs were uniquely identified this way. `dock_geometry.py` also records
`enzyme_res29` in every output row, so the C29A run remains self-identifying
downstream.

**ACTION.** Downloaded archives are renamed to protocol run numbers on extraction
(`run5_c29a_A90/`, not `run4_...`). The server job id is retained in the directory
name so the mapping back to the server record is unambiguous.

## Phase H — SETTINGS FREEZE VIOLATED: waterrefine 400 IN RUN 1, 200 IN THE OTHER EIGHT, 2026-08-10

> **The deviation stands as recorded. The RESOLUTION below (truncation) was
> superseded the same day** by "waterrefine RESOLVED BY RE-RUN, NOT BY TRUNCATION".

Detected by `audit_runs.py` before any `d_cat` was computed. No geometric readout has
been produced from any run.

**THE FACTS.** `structures_0` = 10000 and `structures_1` = 400 in ALL nine runs, as
pre-registered. `waterrefine`, the number of models carried through final refinement
and written out, is:

```
run 1                          400   (as pre-registered)
runs 2,3,4,5,6,7,E1,E2         200   (deviation)
```

**WHY IT MATTERS MORE THAN A DIFFERENT DENOMINATOR.** The water-refined set is the
TOP N models by HADDOCK score from it1. Run 1 therefore reports all 400 it1 models,
while the other eight report only the better-scoring half. The eight are
score-enriched relative to run 1. Since run 1 is pep_G14 — a reported CtsB site and
an H4 test peptide — the bias runs AGAINST the hypothesis: run 1's attack-competent
fraction is diluted by 200 models the other runs discarded. Reporting fractions
across a mixed selection depth would not be comparing like with like.

**RESOLUTION ADOPTED: TRUNCATE RUN 1 TO ITS TOP 200 BY HADDOCK SCORE.** This
reproduces exactly what the server did for the other eight runs — keeping the top 200
of 400 by score — and yields nine runs at identical selection depth. It is declared
here BEFORE any `d_cat` is computed, so no readout influenced the choice. n = 200 per
run is reported in every figure legend and table.

**ALTERNATIVES CONSIDERED AND REJECTED:**

- Re-run the eight at waterrefine=400: strictly restores the pre-registered value,
  but costs eight full re-runs and changes nothing about the comparison, since a
  fraction over the top 200 is as valid as one over the top 400 provided the depth is
  the same everywhere.
- Analyse as-is: rejected. It is the one option that leaves a known, directional bias
  in an H4 comparison.
- Re-run run 1 alone at 200: equivalent in result to truncation but wastes compute;
  truncation is deterministic and auditable.

**THE PRE-REGISTERED VALUE WAS 400 AND EIGHT RUNS DID NOT USE IT.** That is the
deviation, and it is not excused by the fix. It is recorded as a departure from the
settings freeze, with the cause most likely being that the saved parameter set was
not reloaded for every run after run 1.

## Phase H — waterrefine RESOLVED BY RE-RUN, NOT BY TRUNCATION, 2026-08-10

**CORRECTS** the resolution recorded in the entry "SETTINGS FREEZE VIOLATED:
waterrefine 400 IN RUN 1, 200 IN THE OTHER EIGHT". That entry adopted truncating run
1 to its top 200 by HADDOCK score. That is NOT what was done.

**WHAT WAS DONE.** Protocol run 1 was RE-SUBMITTED as job 746074 with `waterrefine =
200`, matching the other eight runs. Verified from its `job_params.json`:

```
structures_0 10000, structures_1 400, waterrefine 200
clustering RMSD / 5.0 / 4,  iniseed 917 (same as the original)
mol1 active [22,23,29,110,111,199,219,221,245], auto_his False,
filter_buried False, all eight histidines HIS+, nter/cter both charged
mol2 active [14,15], nter/cter both uncharged
uploaded coordinates identical to CTSB_wt.pdb and pep_G14_ens3.pdb
```

Every setting therefore matches the other eight runs exactly.

**THIS IS THE BETTER RESOLUTION** and supersedes the truncation plan. A re-run at
matched settings needs no post-hoc surgery on the model set, and the selection depth
is produced by the server rather than imposed afterwards. Truncation was proposed
only to avoid the compute cost; the cost was paid.

**SUPERSEDED SUBMISSION.** Job 745546, the original run 1 at `waterrefine = 400`, is
RETAINED but NOT ANALYSED. Its `job_params.json` stays in `05_docking/` as part of the
record. `audit_runs.py` detects duplicate submissions of the same protocol run, keeps
the highest job id, and prints the superseded one rather than dropping it silently.
No `d_cat` was ever computed from job 745546.

**STATUS AT TIME OF WRITING:** job 746074 is still running. Nothing from run 1 can be
analysed until it completes and its archive is downloaded.

**THE ORIGINAL DEVIATION STANDS AS RECORDED.** The pre-registered value was 400 and
eight runs used 200. The final analysis uses 200 across all nine, which is internally
consistent but is NOT the pre-registered number, and is reported as such.

## Aims 2 and 4 pre-registration — SECTION 7 WAS NEVER FILLED, AND THE LOGGED DOCUMENT HASH IS STALE, 2026-08-10

Recorded plainly because it is the most serious procedural finding in Phase H and
because the recovery, while good, is not the same thing as having done it right.

**WHAT WAS SUPPOSED TO HAPPEN.** `04_analysis/PREREGISTRATION_NP.md` was to be
completed, its section 7 filled with a SHA-256 manifest of every input file, the
document itself hashed, that hash recorded here, and the document deposited — ALL
BEFORE HADDOCK run 1 was submitted.

**WHAT ACTUALLY HAPPENED.**

- A document hash was recorded in `99_logbook.md` on 2026-08-05 23:59:30:
  `bb0927fa6e00e6755192b6e64afa8468988e86ec3a56efc9059db5d07fc0969b`
- The document was then legitimately EDITED on 2026-08-10, before any submission, to
  record the GURU access upgrade, the opening of the H5 capability gate, the
  `autohis=false` mechanism, the raised sampling and clustering settings, and the
  terminal-charge decisions. Every one of those edits is a dated entry in this file.
- The document now hashes to
  `6735a6f3af8be427af08850bc38556c372a18602cab28874b0ed5d96c961fe16`
  so the hash recorded on 2026-08-05 no longer identifies it.
- SECTION 7 WAS NEVER FILLED. The placeholder is still in place. No input hash
  manifest was ever frozen.
- All nine runs were then submitted.

**WHAT IS NOT COMPROMISED.** No hypothesis, threshold, support criterion, analysis
rule or run-matrix entry was changed at any point after 2026-08-05. H4, H5 and H6 are
word-for-word as first written. The 0.20 H4 margin, the 4.0/6.0 Å `d_cat` classes, the
`d_ct` anchoring threshold, the `d_cat_cb` rule for run 5, the pep_N103 decision, the
pep_SCR disclosure and the exploratory status of E1/E2 were all fixed before any job
existed and are unaltered. Every 2026-08-10 edit concerned FEASIBILITY and SETTINGS,
not predictions.

**WHAT IS COMPROMISED, STATED WITHOUT SOFTENING.** There is no self-declared,
pre-submission hash of the finished document, and no pre-submission input manifest. A
reader cannot verify from this project's own records alone that the document was in
its final state before run 1.

**THE RECOVERY, WHICH IS INDEPENDENT AND STRONGER THAN THE MISSING MANIFEST.**
HADDOCK's `job_params.json` embeds the coordinates actually uploaded, in
`partners.N.raw_pdb`. `audit_runs.py` compares those against the local files for all
nine runs and both molecules — eighteen comparisons — on ATOM records (atom name,
residue name, residue number, x/y/z). ALL EIGHTEEN MATCH. The provenance of every
docking input is therefore established from the SERVER'S OWN RECORD rather than from
a self-declared manifest, which is a stronger form of evidence than section 7 would
have provided. What it cannot establish is the state of the prose in the document at
submission time.

**ACTIONS NOW:**

1. Fill section 7 from `preregister.py --manifest np --emit-hashes` and mark it
   explicitly as a POST-SUBMISSION manifest, dated, not a pre-registration freeze.
2. Hash the completed document and record that hash here and in the logbook.
3. State this limitation in the manuscript Methods in one sentence: the Aims 2 and 4
   pre-registration was written and its hypotheses fixed before any docking job was
   submitted, but the final document hash and input manifest were completed after
   submission; input provenance is instead verified against the server's own record of
   the uploaded coordinates.
4. Deposit the document with that wording, not without it.

**DO NOT BACKDATE ANYTHING.** The 2026-08-05 hash stays in the logbook exactly as
written, with this entry beside it explaining what it does and does not cover.

## Phase H — THE STARTING CONFORMER DOMINATES d_cat: THE EFFECTIVE SAMPLE SIZE IS THREE, NOT 200, 2026-08-11

Found while building the Aim 2 figure. The `d_cat` distributions are visibly BANDED,
and the bands are the three starting conformers.

**METHOD.** Each docked model was assigned to its nearest input conformer by peptide
end-to-end CA distance (a proxy; it1 flexes the peptide, so this is used for display
and description only and NEVER to compute a pre-registered quantity). Table:
`07_manuscript/figures/fig6C_per_conformer.csv`

**RESULT.**

```
pep_G14   c0001  n= 12   0/12  competent   median d_cat 13.28
          c0217  n= 88   0/88  competent   median d_cat 11.36
          c0433  n=100  44/100 competent   median d_cat  4.20
pep_A90   c0001  n=  0   (no models survived into the top 200)
          c0217  n=118   0/118              median d_cat 10.55
          c0433  n= 82   0/82               median d_cat  7.04
pep_N103  0 competent in all three conformers
pep_SCR   c0001 14/126,  c0217 0/70,  c0433 1/4
```

ALL 44 of pep_G14's attack-competent models come from a SINGLE conformer. The other
two contribute zero. The same pattern holds for pep_SCR, where almost everything comes
from c0001.

**WHAT THIS MEANS, AND IT IS NOT SMALL.** The pre-registered fraction *f* is computed
over 200 models, but the 200 models descend from only three starting conformations,
and the starting conformation — not the sampling — determines whether attack geometry
is reached at all. "44/200 = 0.220" reads as though 200 attempts were made; in
substance it is "one of three conformers reached attack geometry, and within that
conformer 44 % of models did". The design has roughly THREE units of resolution per
peptide, not 200.

**THE H4 VERDICT DOES NOT CHANGE.** It was NOT SUPPORTED and it remains NOT
SUPPORTED; this finding makes the negative more robust rather than less, since pep_A90
failed in every conformer it had. What changes is the INTERPRETATION of the fractions,
and the strength of the limitation.

**THIS IS POST-HOC** and is labelled as such. It was not pre-registered, it was found
while plotting, and it is reported as a limitation and a diagnostic — never as a
re-analysis and never as a reason to recompute *f*.

**ACTIONS TAKEN:**

1. Panel B of the Aim 2 figure encodes starting conformer as marker shape, so a
   reader sees the banding rather than being told about it.
2. `fig6C_per_conformer.csv` reports the full per-conformer breakdown.
3. The Limitations must state: three conformers per peptide is too few for the
   fraction to carry the resolution its denominator implies, and a properly powered
   follow-up needs many more starting conformations.
4. It reinforces, rather than weakens, the "no independent replicates" position
   already taken throughout: not only are models within a run non-independent, they
   collapse onto three starting structures.

## Phase H — POST-HOC EXPLANATIONS FOR THE H4 NEGATIVE: WHAT WAS CHECKED, WHAT WAS REJECTED, WHAT REMAINS UNTESTED, 2026-08-11

ALL OF THIS IS POST-HOC. It was generated after seeing the H4 result, it changes no
verdict, and it is reported as diagnosis and future work only. H4 remains NOT
SUPPORTED on the pre-registered criterion.

**CANDIDATE 1 — OCCLUDING-LOOP CAPTURE OF THE ARTEFACTUAL C-TERMINUS. CHECKED AND
REJECTED.**

Hypothesis: the internal 8-mers have a free C-terminus that is a truncation artefact;
cathepsin B's occluding loop binds C-terminal carboxylates; so the peptides might be
caught in the exopeptidase mode by an artefactual chain end, holding the scissile bond
away from Cys29.

Test, descriptive only: median `d_cat` for models whose C-terminus is within 4 Å of a
His110/His111 nitrogen, versus those beyond it.

```
pep_G14   anchored n= 16  median d_cat  8.33   |  beyond n=184  9.17
pep_A90   anchored n= 47  median d_cat  6.99   |  beyond n=153  9.50
pep_N103  anchored n=  9  median d_cat 12.65   |  beyond n=191 12.69
pep_SCR   anchored n=  3  median d_cat  5.77   |  beyond n=197  5.98
```

THE PREDICTION FAILS. Models with the C-terminus near the loop have SHORTER median
`d_cat`, not longer, in every peptide where the comparison has any weight. Every
attack-competent model of pep_G14 is in the NON-anchored group. Exopeptidase-mode
capture does not explain the H4 negative and this explanation is dropped.

**CANDIDATE 2 — THE OCCLUDING LOOP WAS SHUT IN EVERY H4 RUN. NOT TESTED, AND IT CANNOT
BE TESTED FROM THIS DATA.**

Runs 1-5 all set His110/His111 to HIS+, the closed-loop condition, and the
Asp22-His110 latch is present in the input structure at 2.65 Å. All four H4 peptides
are centred on INTERNAL scissile bonds, which require endopeptidase geometry, and
endopeptidase activity is associated with loop OPENING. The design therefore asked
whether cathepsin B reaches internal bonds while holding the gate shut.

This is a genuine confound, but it is NOT supported by anything in the present data —
it is an argument from the enzymology, not a measurement. Testing it needs runs at
HISE for the internal peptides, which were not performed and must not be added to this
study post-hoc. It is FUTURE WORK and is stated as such.

Note the asymmetry it would explain if true: pep_CT, which needs only the
exo/anchoring mode, gave the study's cleanest positive (H5, 148/200), while every
internal-site peptide failed.

**CANDIDATE 3 — FLANKING SIDE CHAINS (pep_A90 vs pep_SCR). CONFOUNDED, AND WITHDRAWN
AS AN EXPLANATION.**

pep_SCR was built on pep_A90's backbone with identical P1 and P1' residues, and scored
15/200 against pep_A90's 0/200, which looked like clean evidence that flanking side
chains govern access.

IT IS NOT CLEAN. The per-conformer breakdown shows the two runs do not share a
conformer composition at all:

```
pep_A90   c0001 n=  0    c0217 n=118   c0433 n= 82
pep_SCR   c0001 n=126    c0217 n= 70   c0433 n=  4
```

pep_A90 contributed NO c0001-derived models to the top 200, while 14 of pep_SCR's 15
attack-competent models are c0001-derived. The comparison is therefore between
different starting conformations as much as between different side chains, and the
side-chain interpretation is WITHDRAWN. This was noticed only because the conformer
assignment was done; it would otherwise have reached the manuscript as a finding.

**WHAT SURVIVES AS THE DIAGNOSIS.** The one well-supported statement is the
conformer-dominance finding logged separately on this date: the starting conformation,
not the sampling, determines whether attack geometry is reached, and the design
carries roughly three units of resolution per peptide rather than 200.

---

# Part IV — Aim 4 / Phase J (redox)

## Aims 2 and 4 pre-registration section 4 — H6 FAILS ITS OWN CRITERION BECAUSE THE CRITERION WAS BADLY BUILT, 2026-08-11

**RESULT FIRST, VERDICT UNCHANGED.** H6 is NOT SUPPORTED as pre-registered. That is
what the criterion says and it is what will be reported. Nothing below alters the
verdict, and the criterion is NOT being amended after seeing the result.

**THE NUMBERS.**

```
literature pKa 3.00   pH 5.0  99.0099 % thiolate   passes
literature pKa 3.00   pH 7.4  99.9960 % thiolate   passes
PROPKA     pKa 11.23  pH 5.0   0.0001 % thiolate   FAILS
PROPKA     pKa 11.23  pH 7.4   0.0148 % thiolate   FAILS
```

The pre-registered criterion required >90 % at both pH values on BOTH sources. It
therefore fails.

**WHY THE PROPKA VALUE IS NOT CREDIBLE — DEMONSTRATED, NOT ASSERTED.**

1. PROPKA also predicts the catalytic partner His199 at pKa 4.63. Taking PROPKA's OWN
   two numbers together, the fraction of enzyme with both a thiolate nucleophile and a
   protonated general-acid histidine is 0.000018 % at pH 5.0 and 0.000025 % at pH 7.4.
   Under its own assignment cathepsin B would be catalytically dead at its own pH
   optimum. Cathepsin B is a demonstrably active protease at lysosomal pH. The
   assignment is falsified by the enzyme's known activity, not by a preference for the
   literature number.
2. His199 does NOT appear anywhere in PROPKA's listed determinants for Cys29. The
   thiolate-imidazolium ion pair — the entire reason the catalytic cysteine has a
   depressed pKa — was never modelled. PROPKA saw only a buried cysteine (desolvation
   +2.98, 571 contacts) and shifted it UP from its model value of 9.00 to 11.23.
3. Every other free cysteine in the structure returns 99.99, PROPKA's marker for a
   disulfide-bonded, non-titratable cysteine. Only Cys29 and Cys240 are free. So the
   parse is correct and the 11.23 is a genuine prediction, not an artefact of
   misreading the file.

**THIS WAS PRE-ANTICIPATED, WHICH IS WHY IT IS NOT A POST-HOC EXCUSE.** Protocol
section J3 and the pre-registration both state, before any calculation, that "PROPKA
is an empirical predictor and is known to be unreliable for catalytic residues with
strongly perturbed pKa values, precisely because those pKa shifts arise from the
electrostatic environment it approximates." The prediction failed in exactly the
manner and for exactly the reason recorded in advance.

**THE REAL FAULT IS IN THE CRITERION, AND IT IS MINE TO OWN.** Section 4 required
agreement between a literature value and a predictor that the SAME document declared
unreliable for this exact residue. That is self-defeating: it made H6 conditional on a
tool already flagged as untrustworthy here. A criterion that cannot be satisfied when
the science is right is a badly built criterion. It should have read something like
"supported if the thiolate fraction exceeds 90 % at both pH values on the literature
pKa, with the PROPKA value reported alongside as a robustness check and its known
failure mode assessed." It does not say that, so H6 fails.

**WHAT IS REPORTED:**

- H6 NOT SUPPORTED, per the pre-registered criterion. Stated plainly, in the abstract
  if H6 is mentioned there at all.
- Both pKa values, both thiolate fractions, in full.
- The catalytic-viability calculation above, as the evidence that the PROPKA
  assignment is not physically tenable.
- An explicit statement that the criterion was poorly constructed, and how.

**WHAT SURVIVES.** The Aim 4 compatibility argument (protocol J2/J4) does NOT depend
on H6's verdict. It rests on the literature pKa, on the enzyme's established activity
at acidic pH, and on the reported pro-oxidant behaviour of nanoceria in the same
compartment. The finding — that the catalytic cysteine is essentially fully thiolate
at lysosomal pH and is therefore in its most oxidant-reactive form where NP1 is
reported to be pro-oxidant — stands on the literature value, and the robustness
calculation shows it holds anywhere below pKa 4.0, a full unit above the top of the
reported 2.5-3.5 range.

**A CONSISTENCY POINT A REVIEWER MAY RAISE.** Phase H set His199 to HIS+ (protonated)
in all nine docking runs, on the ion-pair argument. PROPKA predicts 4.63, i.e.
neutral. These are the same disagreement, not two: both follow from PROPKA not
modelling the ion pair. The docking assignment is the defensible one, for the reason in
item 1 above, and this should be stated rather than left for a reviewer to find.

**STRUCTURE CAVEAT, worth stating in Limitations.** `CTSB_wt.pdb` derives from 1CSB, an
inhibitor-bound complex: CA030 was covalently attached to Cys29 and was removed during
preparation. Cys29's side-chain geometry is therefore that of the covalent adduct
rather than of the free enzyme, which may contribute to the large desolvation term
PROPKA computed. This applies to Phase H as well.

## Phase J / J1 — ADVANCE DECLARATION: H++ WILL BE RUN AND REPORTED WHATEVER IT SHOWS, 2026-08-11

**WRITTEN BEFORE THE CALCULATION.** No H++ submission has been made. No H++ output has
been seen. This entry exists so that the commitment below is verifiable rather than
asserted afterwards.

**WHY H++ IS BEING RUN AT ALL.** The pre-registration and protocol section J3 both name
"PROPKA3 ... or submit CTSB_wt.pdb to the H++ server" as the pKa source, so H++ was a
licensed alternative from the outset and is not a tool reached for after an unwelcome
result. PROPKA returned 11.23 for Cys29, a value falsified by the enzyme's own
catalytic activity (see the H6 entry above). The open question is whether that is a
PROPKA-specific failure or whether structure-based pKa predictors as a class miss the
thiolate-imidazolium ion pair. H++ uses a Poisson-Boltzmann treatment rather than
PROPKA's empirical one, so it is an informative second opinion.

**WHAT THIS CANNOT DO, STATED FIRST.** H6's verdict is FIXED at NOT SUPPORTED. The
pre-registered criterion was applied to the pre-registered sources and it failed.
Running H++ CANNOT change that, and no H++ result will be used to revisit it.
Specifically:

- if H++ returns a low pKa, H6 is STILL NOT SUPPORTED;
- H++ is NOT substituted for PROPKA in the criterion;
- the criterion is NOT amended;
- H++ is NOT described anywhere as a re-test of H6.

It is reported as an additional predictor, in a Discussion sentence, and nowhere else.

**THE COMMITMENT, BINDING WHATEVER THE OUTPUT.**

1. The H++ Cys29 pKa will be reported in full, alongside PROPKA's 11.23 and the
   literature 3.0, in the same table, with equal prominence.
2. This holds if H++ agrees with PROPKA (high pKa), if it agrees with the literature
   (low pKa), and if it lands anywhere between.
3. The catalytic-viability check applied to PROPKA — does the predictor's OWN Cys/His
   pair permit catalysis at the enzyme's pH optimum — will be applied identically to
   H++, using H++'s own His199 value.
4. ONE submission. The first completed run is the run of record. Settings are fixed in
   advance (below) and will not be varied to obtain a different answer. If a submission
   fails technically, the retry uses identical settings and both attempts are logged.
5. If H++ cannot be run — registration, server availability, upload limits — that is
   recorded here as an attempted-and-failed step, not quietly dropped.

**SETTINGS FIXED IN ADVANCE, before submission:**

```
input          05_docking/structures/CTSB_wt.pdb, unmodified, the exact
               file hashed in section 7 of the pre-registration
               (sha256 d7df226634df258219227edc81dc0f6fe6c79e8a8f62ebc35318c6d44ea57123)
pH             the server's calculation pH set to 5.0, the lysosomal
               value already used throughout Phase J
salinity       server default
internal /
external
dielectric     server defaults
everything else default; no parameter tuned
```

Non-default choices: none. The output `.pka` / summary is saved to `06_redox/` as
`CTSB_wt_Hpp.*` and the residue of interest is Cys29, with His199 recorded alongside
for the viability check.

**INTERPRETATION FIXED IN ADVANCE, so that neither outcome can be spun:**

- **H++ LOW** (near the literature 2.5-3.5): PROPKA failed specifically; the ion pair
  is recoverable by a Poisson-Boltzmann treatment. Reported as evidence that the
  literature value is structurally reproducible.
- **H++ HIGH** (near PROPKA's 11.23): structure-based predictors as a class miss this
  ion pair from a static inhibitor-derived structure. Reported as a genuine limitation
  of static pKa prediction for catalytic cysteines, which STRENGTHENS the case for
  relying on the experimental literature value and makes the H6 criterion's design
  fault sharper.
- **H++ INTERMEDIATE:** reported as intermediate, with no attempt to argue it toward
  either neighbour.

In all three cases the Aim 4 compatibility argument continues to rest on the literature
pKa and on the enzyme's established acidic activity, exactly as section J4 already
states.

## Phase J / J1 — H++ ATTEMPTED, BLOCKED BY MANDATORY LOGIN, 2026-08-11

Recorded per item 5 of the advance declaration above, which committed to logging a
failed attempt rather than dropping it quietly.

**ATTEMPTED.** `http://biophysics.cs.vt.edu/H++/`, which redirects to
`http://newbiophysics.cs.vt.edu`. The landing page carries the notice:

> "4/3/2023 - DUE TO SECURITY ISSUES YOU MUST LOGIN TO USE H++"

The page presents only a username field, a password field, a Login button and a
Register button. There is no anonymous submission route; the structure-upload workflow
(`step1.php`) sits behind the login.

**NOT DONE, AND WHY.** Creating an account and entering credentials is not something
the assistant performs on the researcher's behalf. NO ACCOUNT WAS CREATED, NO
CREDENTIALS WERE ENTERED, AND NO STRUCTURE WAS UPLOADED. The H++ calculation has
therefore NOT been run and no H++ result has been seen by anyone at the time of
writing.

**STATUS OF THE ADVANCE DECLARATION.** It remains live and binding. If H++ is run
later — by Eva, with an account of her own — every commitment in it applies unchanged:
one submission, settings as fixed there (pH 5.0, otherwise defaults, input
`CTSB_wt.pdb` sha256 `d7df2266...`), the result reported in full whatever it shows, the
catalytic-viability check applied identically, and H6's verdict unaffected.

**H6 IS UNAFFECTED EITHER WAY.** Its verdict was fixed at NOT SUPPORTED before H++ was
ever considered, and nothing about this attempt bears on it.

*(H++ was subsequently registered and run by Eva on 2026-08-11 under this declaration;
the result is logged in `99_logbook.md`.)*

---

# Part V — Environment and tooling

## Environment and tooling — GOTCHAS THAT WOULD BITE A REPRODUCER, 2026-08-11

None of these changed a result. All of them cost time or would have caused a silent
error, and none is discoverable from the protocol, so they are recorded for anyone
re-running this work.

1. **`pymol` IS NOT ON PATH.** PyMOL 3.1.8 is installed as an `.app` bundle. The
   headless binary is `/Applications/PyMOL.app/Contents/bin/pymol`. Every protocol
   command that said `pymol -cq` failed with "command not found" until corrected.

2. **UNDER PyMOL, `__file__` POINTS INTO PyMOL's OWN PACKAGE DIRECTORY**, not at the
   script being run. `build_pep_scr.py` initially resolved its output path from
   `__file__` and tried to write into
   `/Applications/PyMOL.app/Contents/lib/python3.10/site-packages/pymol/`. Scripts run
   under PyMOL must resolve paths from `os.getcwd()` and CHECK the result, which is the
   same class of trap as the protocol's own warning about PyMOL's save path.

3. **`sys.exit(0)` UNDER PyMOL PRINTS A TRACEBACK.** PyMOL surfaces SystemExit even on
   success, so a clean run looks like a crash. Scripts exit non-zero on failure only and
   simply return on success.

4. **HADDOCK RESULT ARCHIVES ARE UNCOMPRESSED TAR DESPITE THE `.tgz` EXTENSION.**
   `file` reports "POSIX tar archive (GNU)"; `gzip -t` fails with "not in gzip format";
   macOS tar auto-detects and reads them anyway, which hides it. Python's `tarfile`
   needs mode `"r:*"`. The nine archives total ~19 GB uncompressed. `extract_runs.py`
   opens them tolerantly and reports empty or truncated downloads instead of crashing.

5. **ONE DOWNLOAD SILENTLY PRODUCED A 0-BYTE FILE.** The re-run of run 1 (job 746075)
   appeared in the directory listing at 0 bytes; the job had completed on the server.
   Always check archive sizes before extracting.

6. **`job_params.json` FILES WERE LATER MOVED** to `05_docking/parameters/`.
   `audit_runs.py` originally globbed `05_docking/*-job_params.json` only and failed
   with "no job_params.json" after the move. It now searches both `05_docking/` and
   `05_docking/parameters/`, de-duplicated by job id. A verification script that
   silently finds nothing is worse than one that errors, which is why it exits rather
   than passing vacuously.

7. **H++ WRITES TWO DIFFERENT RESIDUE NUMBERINGS IN ONE RUN.** `.sites` is renumbered
   with the 48-49 maturation gap closed; `.pkout` and `.summ` keep the original
   numbering. Recorded in full in the 2026-08-11 logbook entry.

8. **PROPKA MARKS DISULFIDE-BONDED CYSTEINES AS pKa 99.99.** Twelve of the fourteen
   cysteines in cathepsin B return that sentinel. A parser that averaged or plotted raw
   PROPKA cysteine values without filtering would produce nonsense.
