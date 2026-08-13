#!/usr/bin/env python3
"""
audit_runs.py -- Verify every submitted HADDOCK run against the pre-registration.

    python3 05_docking/audit_runs.py

WHAT THIS IS FOR
    The pre-registration fixes a run matrix, a settings freeze, an explicit
    histidine assignment, and a rule that runs 6 and 7 differ ONLY at His110 and
    His111. Those commitments are worth exactly as much as the check that they
    were honoured. HADDOCK returns a job_params.json per run that records every
    setting it actually used, including the uploaded coordinates in `raw_pdb`,
    so the check can be made against what the server did rather than against
    what the submission form was believed to say.

WHAT IT CHECKS
    1. Job name -> protocol run mapping, from `runname`.
    2. The uploaded structures, by comparing raw_pdb ATOM records against the
       local files. This is the input-provenance check that section 7 of the
       pre-registration was meant to provide.
    3. The settings freeze: sampling, clustering, buried-residue filter,
       autohis - identical across all runs.
    4. The enzyme active-residue list survived in every run.
    5. Terminal charges per molecule.
    6. The histidine assignment, and specifically that runs 6 and 7 differ at
       His110/His111 and nowhere else.

No third-party dependencies. Pure standard library.
"""

import glob
import hashlib
import json
import os
import sys

D = "05_docking"
STRUCT = f"{D}/structures"
ENS = f"{D}/ensembles"

# Protocol run -> (enzyme file, peptide ensemble, molecule-2 active residues)
EXPECTED = {
    "1":  ("CTSB_wt.pdb",   "pep_G14_ens3.pdb",       [14, 15]),
    "2":  ("CTSB_wt.pdb",   "pep_A90_ens3.pdb",       [90, 91]),
    "3":  ("CTSB_wt.pdb",   "pep_N103_ens3.pdb",      [103, 104]),
    "4":  ("CTSB_wt.pdb",   "pep_SCR_ens3.pdb",       [90, 91]),
    "5":  ("CTSB_C29A.pdb", "pep_A90_ens3.pdb",       [90, 91]),
    "6":  ("CTSB_wt.pdb",   "pep_CT_ens3.pdb",        [139, 140]),
    "7":  ("CTSB_wt.pdb",   "pep_CT_ens3.pdb",        [139, 140]),
    "E1": ("CTSB_wt.pdb",   "pep_T54_WT_ens3.pdb",    [54, 55]),
    "E2": ("CTSB_wt.pdb",   "pep_T54_A53T_ens3.pdb",  [54, 55]),
}
ENZYME_ACTIVE = [22, 23, 29, 110, 111, 199, 219, 221, 245]
HIS_ALL = ["45", "97", "110", "111", "145", "190", "199", "239"]
# waterrefine is 200, not the originally pre-registered 400: eight of the nine
# runs used 200, and run 1 was RE-RUN at 200 to match rather than leaving a
# mixed selection depth. See 99_deviations.md, 2026-08-10.
FROZEN = {"structures_0": 10000, "structures_1": 400, "waterrefine": 200,
          "clust_meth": "RMSD", "clust_cutoff": 5.0, "clust_size": 4}

fails = []


def check(ok, msg):
    print(f"  [{'PASS' if ok else 'FAIL'}] {msg}")
    if not ok:
        fails.append(msg)
    return ok


def atom_sig(text):
    """SHA-256 over ATOM records only: name, resname, resseq, x/y/z.

    HADDOCK strips REMARK headers and rewrites TER, so a whole-file hash would
    differ for reasons that carry no meaning. The coordinates and the residue
    identities are what must match.
    """
    rows = []
    for l in text.splitlines():
        if l[:6] == "ATOM  ":
            rows.append(l[12:16] + l[17:20] + l[22:26] + l[30:54])
    return hashlib.sha256("\n".join(rows).encode()).hexdigest(), len(rows)


def load_local(path):
    return atom_sig(open(path).read())


def main():
    # job_params.json files live in 05_docking/parameters/; the extracted run
    # directories also each carry a copy. Search both, de-duplicated by job id.
    files = sorted(set(glob.glob(f"{D}/*-job_params.json"))
                   | set(glob.glob(f"{D}/parameters/*-job_params.json")))
    if not files:
        sys.exit(f"ERROR: no *-job_params.json in {D}/. Download them first.")

    runs, superseded = {}, []
    print(f"JOB NAME -> PROTOCOL RUN  ({len(files)} job files)\n")
    for f in files:
        d = json.load(open(f))
        name = d.get("runname", "?")
        jobid = os.path.basename(f).split("-")[0]
        # identify the protocol run from CONTENT, not from the job name
        p1, p2 = d["partners"]["1"], d["partners"]["2"]
        res29 = None
        for l in p1["raw_pdb"].splitlines():
            if l[:6] == "ATOM  " and l[12:16] == " CA " and int(l[22:26]) == 29:
                res29 = l[17:20].strip()
        act2 = p2["activereslist"]
        hp = p1.get("his_patch", {})
        neutral = sorted(k for k, v in hp.items() if v in ("HISD", "HISE"))
        # Identify the peptide by its actual uploaded coordinates. Active-residue
        # lists are NOT unique (runs 2 and 4 share [90,91]; E1 and E2 share
        # [54,55]), so matching on them alone would silently conflate runs.
        up2 = atom_sig(p2["raw_pdb"])[0]
        pepname = next((os.path.basename(f) for f in sorted(glob.glob(f"{ENS}/*.pdb"))
                        if load_local(f)[0] == up2), None)
        cand = [r for r, (e, pep, a) in EXPECTED.items()
                if pep == pepname
                and (("C29A" in e) == (res29 == "ALA"))
                and ((r == "7") == bool(neutral))]
        run = cand[0] if len(cand) == 1 else "?"
        # A run may have been submitted more than once (run 1 was re-run to fix
        # waterrefine). The HIGHEST job id wins; earlier ones are superseded and
        # reported, never silently dropped.
        if run in runs and int(runs[run][0]) > int(jobid):
            superseded.append((jobid, name, run))
            continue
        if run in runs:
            superseded.append((runs[run][0], runs[run][1], run))
        runs[run] = (jobid, name, d)
        print(f"  job {jobid}  runname={name:<24} -> protocol run {run:<2}"
              f"  res29={res29}  peptide={pepname}  neutralHis={neutral or '-'}")

    for jid, nm, r in superseded:
        print(f"  job {jid}  runname={nm:<24} -> SUPERSEDED re-submission of run {r}")
    print(f"\n  identified {len([r for r in runs if r != '?'])}/9 runs by content"
          + (f"; {len(superseded)} superseded submission(s) ignored" if superseded else ""))
    check(set(runs) == set(EXPECTED), "all nine protocol runs present and uniquely identified")

    print("\nUPLOADED STRUCTURES vs LOCAL FILES  (section 7 provenance, recovered)")
    for run in [r for r in EXPECTED if r in runs]:
        jobid, name, d = runs[run]
        enz, pep, _ = EXPECTED[run]
        for part, local in (("1", f"{STRUCT}/{enz}"), ("2", f"{ENS}/{pep}")):
            up_h, up_n = atom_sig(d["partners"][part]["raw_pdb"])
            lo_h, lo_n = load_local(local)
            check(up_h == lo_h,
                  f"run {run:<2} mol{part}: uploaded == {os.path.basename(local)} "
                  f"({up_n} vs {lo_n} atoms)")

    print("\nSETTINGS FREEZE  (identical across all runs)")
    for k, want in FROZEN.items():
        got = {run: runs[run][2].get(k) for run in runs}
        uniq = set(got.values())
        odd = {r: v for r, v in got.items() if v != want}
        check(uniq == {want}, f"{k} == {want} in every run"
              + (f"  --> DIFFERS IN: {odd}" if odd else ""))

    print("\nPER-RUN MOLECULE SETTINGS")
    for run in [r for r in EXPECTED if r in runs]:
        d = runs[run][2]
        p1, p2 = d["partners"]["1"], d["partners"]["2"]
        _, pep, act2 = EXPECTED[run]
        ok = (p1["activereslist"] == ENZYME_ACTIVE and p2["activereslist"] == act2
              and p1["auto_his"] is False and p2["auto_his"] is False
              and p1["filter_buried"] is False and p2["filter_buried"] is False
              and p1["charged_nter"] and p1["charged_cter"]
              and p2["charged_nter"] is False
              and p2["charged_cter"] is (pep == "pep_CT_ens3.pdb")
              and p1["cg"] is False and p2["cg"] is False
              and p1["cyclic"] is False and p2["cyclic"] is False)
        check(ok, f"run {run:<2}: enzyme active {ENZYME_ACTIVE} intact; mol2 active {act2}; "
                  f"autohis off; buried filter off; cter(mol2)="
                  f"{p2['charged_cter']}; CG/cyclic off")

    print("\nHISTIDINE ASSIGNMENT")
    for run in [r for r in EXPECTED if r in runs]:
        hp = runs[run][2]["partners"]["1"].get("his_patch", {})
        check(sorted(hp, key=int) == HIS_ALL,
              f"run {run:<2}: all eight histidines assigned ({sorted(hp, key=int)})")
        want = {h: ("HISE" if (run == "7" and h in ("110", "111")) else "HIS+")
                for h in HIS_ALL}
        check(hp == want, f"run {run:<2}: states as pre-registered")

    if "6" in runs and "7" in runs:
        h6 = runs["6"][2]["partners"]["1"]["his_patch"]
        h7 = runs["7"][2]["partners"]["1"]["his_patch"]
        diff = sorted(k for k in set(h6) | set(h7) if h6.get(k) != h7.get(k))
        check(diff == ["110", "111"],
              f"THE H5 CONTRAST: runs 6 and 7 differ at His110/His111 and nowhere "
              f"else (differ at: {diff})")

    print()
    if fails:
        print(f"{len(fails)} CHECK(S) FAILED — resolve before analysing.")
        sys.exit(1)
    print("ALL RUNS MATCH THE PRE-REGISTRATION.")


if __name__ == "__main__":
    main()
