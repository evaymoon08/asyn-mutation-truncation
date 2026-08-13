#!/usr/bin/env python3
"""
extract_runs.py -- Unpack the nine HADDOCK result archives into a layout keyed by
PROTOCOL run number, identified by content rather than by file name.

    python3 05_docking/extract_runs.py            # extract
    python3 05_docking/extract_runs.py --dry-run   # identify only, touch nothing

WHY IDENTIFY BY CONTENT
    The server's own job names disagree with the pre-registered run matrix: the
    C29A control (protocol run 5) was submitted as "run4_C29A_pepA90", and
    protocol run 4 is the scramble control, so two different jobs begin "run4_".
    Trusting a name would silently swap the catalytic-null control for the
    sequence control. Each archive is therefore identified from the job_params.json
    INSIDE it:
        - residue 29 of the uploaded enzyme is ALA in exactly one run -> run 5;
        - the uploaded peptide is matched by coordinate hash against the local
          ensembles, which separates runs 2 and 4 (both active [90,91]) and E1
          from E2 (both [54,55]);
        - run 7 is the only run with neutral histidines.

WHAT IS EXTRACTED
    Only what the analysis and the audit trail need. The archives hold ~20000
    it0 files each, which are rigid-body intermediates that no readout uses.
        water/*.pdb                     the 200 water-refined models  <- the data
        file.list, *_haddock-sorted.stat  HADDOCK scores and rankings
        job_params.json, run.cns        the complete settings record
    it0 and it1 intermediates are deliberately left in the archive. The archives
    themselves are the primary record and are kept.

OUTPUT
    05_docking/runs/run<N>/water/*.pdb
    05_docking/runs/run<N>/{job_params.json,run.cns,file.list,...}
    05_docking/runs/EXTRACTION_MANIFEST.txt
"""

import argparse
import glob
import hashlib
import json
import os
import sys
import tarfile

D = "05_docking"
ENS = f"{D}/ensembles"
OUT = f"{D}/runs"
EXPECT_MODELS = 200

# protocol run -> (enzyme is C29A?, peptide ensemble filename)
EXPECTED = {
    "1":  (False, "pep_G14_ens3.pdb"),
    "2":  (False, "pep_A90_ens3.pdb"),
    "3":  (False, "pep_N103_ens3.pdb"),
    "4":  (False, "pep_SCR_ens3.pdb"),
    "5":  (True,  "pep_A90_ens3.pdb"),
    "6":  (False, "pep_CT_ens3.pdb"),
    "7":  (False, "pep_CT_ens3.pdb"),
    "E1": (False, "pep_T54_WT_ens3.pdb"),
    "E2": (False, "pep_T54_A53T_ens3.pdb"),
}
KEEP_TOP = ("job_params.json", "run.cns", "clusters_haddock-sorted.stat_best4")
KEEP_WATER_AUX = ("file.list", "structures_haddock-sorted.stat",
                  "file.nam_haddock-score", "ambig.tbl", "unambig.tbl")


def atom_sig(text):
    rows = [l[12:16] + l[17:20] + l[22:26] + l[30:54]
            for l in text.splitlines() if l[:6] == "ATOM  "]
    return hashlib.sha256("\n".join(rows).encode()).hexdigest()


def peptide_hashes():
    return {atom_sig(open(f).read()): os.path.basename(f)
            for f in sorted(glob.glob(f"{ENS}/*.pdb"))}


def identify(params, pep_by_hash):
    p1, p2 = params["partners"]["1"], params["partners"]["2"]
    res29 = None
    for l in p1["raw_pdb"].splitlines():
        if l[:6] == "ATOM  " and l[12:16] == " CA " and int(l[22:26]) == 29:
            res29 = l[17:20].strip()
    pep = pep_by_hash.get(atom_sig(p2["raw_pdb"]))
    hp = p1.get("his_patch", {})
    neutral = bool([k for k, v in hp.items() if v in ("HISD", "HISE")])
    cand = [r for r, (is_mut, want_pep) in EXPECTED.items()
            if want_pep == pep
            and is_mut == (res29 == "ALA")
            and (r == "7") == neutral]
    return (cand[0] if len(cand) == 1 else None), res29, pep, neutral


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    archives = sorted(glob.glob(f"{D}/*.tgz") + glob.glob(f"{D}/runs/*.tgz"))
    if not archives:
        sys.exit(f"ERROR: no .tgz archives under {D}/")
    pep_by_hash = peptide_hashes()

    found, lines, problems = {}, [], []
    for arc in archives:
        # The server's files carry a .tgz extension but are UNCOMPRESSED POSIX
        # tar. tarfile's transparent mode handles that; an empty or truncated
        # download is reported rather than crashing the whole extraction.
        if os.path.getsize(arc) == 0:
            msg = f"{os.path.basename(arc)}: EMPTY FILE (0 bytes) - download failed"
            print(f"  {msg}")
            problems.append(msg)
            continue
        try:
            tf = tarfile.open(arc, "r:*")
        except tarfile.ReadError as e:
            msg = f"{os.path.basename(arc)}: unreadable archive ({e})"
            print(f"  {msg}")
            problems.append(msg)
            continue
        with tf:
            root = os.path.commonprefix(tf.getnames()).rstrip("/").split("/")[0]
            jp = f"{root}/job_params.json"
            try:
                params = json.load(tf.extractfile(jp))
            except KeyError:
                problems.append(f"{os.path.basename(arc)}: no {jp}")
                continue
            run, res29, pep, neutral = identify(params, pep_by_hash)
            models = [m for m in tf.getnames()
                      if m.startswith(f"{root}/structures/it1/water/")
                      and m.endswith(".pdb") and m.count("/") == 4]

            tag = run or "UNIDENTIFIED"
            line = (f"  {os.path.basename(arc):<34} -> run {tag:<12} "
                    f"res29={res29:<4} pep={pep or '?':<24} "
                    f"neutralHis={'yes' if neutral else 'no':<4} "
                    f"models={len(models)}")
            print(line)
            lines.append(line.strip())

            if run is None:
                problems.append(f"{os.path.basename(arc)}: could not identify run")
                continue
            if run in found:
                problems.append(f"run {run}: two archives claim it "
                                f"({found[run]} and {os.path.basename(arc)})")
                continue
            if len(models) != EXPECT_MODELS:
                problems.append(f"run {run}: {len(models)} water models, "
                                f"expected {EXPECT_MODELS}")
            found[run] = os.path.basename(arc)

            if args.dry_run:
                continue

            dest = f"{OUT}/run{run}"
            os.makedirs(f"{dest}/water", exist_ok=True)
            for m in models:
                with tf.extractfile(m) as src, \
                     open(f"{dest}/water/{os.path.basename(m)}", "wb") as dst:
                    dst.write(src.read())
            for name in KEEP_TOP:
                try:
                    with tf.extractfile(f"{root}/{name}") as src, \
                         open(f"{dest}/{name}", "wb") as dst:
                        dst.write(src.read())
                except KeyError:
                    pass
            for name in KEEP_WATER_AUX:
                try:
                    with tf.extractfile(f"{root}/structures/it1/water/{name}") as src, \
                         open(f"{dest}/{name}", "wb") as dst:
                        dst.write(src.read())
                except KeyError:
                    pass

    missing = sorted(set(EXPECTED) - set(found))
    print()
    if missing:
        problems.append(f"no archive for run(s): {missing}")
    if not args.dry_run and found:
        os.makedirs(OUT, exist_ok=True)
        with open(f"{OUT}/EXTRACTION_MANIFEST.txt", "w") as fh:
            fh.write("Archive -> protocol run, identified by content\n")
            fh.write("(server job names disagree with the run matrix; see "
                     "99_deviations.md)\n\n")
            fh.write("\n".join(lines) + "\n")
        print(f"wrote {OUT}/EXTRACTION_MANIFEST.txt")

    if problems:
        print("\nPROBLEMS:")
        for p in problems:
            print(f"  - {p}")
        sys.exit(1)
    print(f"All {len(found)} runs extracted to {OUT}/run<N>/water/ "
          f"({EXPECT_MODELS} models each).")


if __name__ == "__main__":
    main()
