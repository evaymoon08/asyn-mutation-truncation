#!/usr/bin/env python3
"""
tango_run.py - run TANGO on the four constructs at both protocol pH values.

Protocol B3. TANGO is a SEQUENCE-level tool: it returns one profile per
construct, not one per conformer. Four constructs x two pH values = eight runs,
no spread and no error bars. Plot the aggregate numbers as points, never as
bars with whiskers.

SETTINGS (all fixed here so they cannot drift between constructs):
    te   310    K, physiological
    io   0.15   M, physiological
    ph   7.4 and 5.0, matching B2
    nt   N      N-terminus FREE (no protection)
    ct   N      C-terminus FREE (no protection)
    tf   0      no TFE
    stab 0      alpha-synuclein is intrinsically disordered - there is no
                folded state to stabilise. Verified to have no effect on the
                Aggregation column when `conc` is not supplied, but fixed
                anyway so all four constructs are treated identically.
    conc unset  left at the tool default, identically for all constructs.

WHY THE TERMINI SETTING MATTERS (protocol B3): the 1-103 construct is a
proteolytic product with a genuinely free C-terminal carboxylate at residue
103. TANGO's capping settings change local charge and therefore the predicted
beta-aggregation of nearby residues. Capping one construct and not another
would turn part of the truncation "effect" into a terminus artefact. Both
termini are free for all four constructs, and that is logged.

NOTE ON THE MANUAL: TANGO_Instructions.pdf describes `nt` as "protection at the
C-terminus" and `ct` as "protection at the N-terminus" - the labels and the
described termini are swapped relative to each other. It does not bite here
because both are set to N (free), which is unambiguous either way. Do not
assume the manual's mapping if you ever cap a terminus; test it first.

The manual also says outputs land in .out files; TANGO 2.3.1 writes .txt.

Usage:
    python3 tango_run.py [--exe /Applications/tango2_3_1] [--outdir 02_predictions/tango]
"""
import argparse
import csv
import os
import re
import subprocess
import sys

FASTA = "00_ensemble/P37840.fasta"
PH_VALUES = ["7.4", "5.0"]
FIXED = {"te": "310", "io": "0.15", "nt": "N", "ct": "N", "tf": "0", "stab": "0"}
SUMMARY_RE = re.compile(
    r"AGG\s+([-\d.eE+]+)\s+AMYLO\s+([-\d.eE+]+)\s+TURN\s+([-\d.eE+]+)\s+"
    r"HELIX\s+([-\d.eE+]+)\s+HELAGG\s+([-\d.eE+]+)\s+BETA\s*([-\d.eE+]+)")


def load_constructs(fasta):
    seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">"))
    if len(seq) != 140 or seq[52] != "A" or seq[102] != "N" or seq[103] != "E":
        raise SystemExit(
            f"{fasta} is not the expected P37840 sequence "
            f"(len={len(seq)}, 53={seq[52:53]}, 103={seq[102:103]}, 104={seq[103:104]})"
        )
    a53t = seq[:52] + "T" + seq[53:]
    return {"WT_full": seq, "A53T_full": a53t,
            "WT_1-103": seq[:103], "A53T_1-103": a53t[:103]}


def ph_tag(ph):
    return "pH" + ph.replace(".", "")


def run_one(exe, outdir, construct, seq, ph):
    ident = f"asyn_{construct}_TANGO_{ph_tag(ph)}"
    cmd = [exe, ident] + [f'{k}={v}' for k, v in FIXED.items()] + \
          [f"ph={ph}", f"seq={seq}"]
    proc = subprocess.run(cmd, cwd=outdir, capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"TANGO failed for {ident}:\n{proc.stderr[:800]}")
    out = os.path.join(outdir, ident + ".txt")
    if not os.path.exists(out):
        raise SystemExit(
            f"TANGO produced no {ident}.txt.\n"
            f"  stdout tail: {proc.stdout[-500:]}\n"
            f"  Check that the executable is the expected TANGO 2.3.1 build."
        )
    m = SUMMARY_RE.search(proc.stdout)
    summary = dict(zip(("AGG", "AMYLO", "TURN", "HELIX", "HELAGG", "BETA"),
                       (float(x) for x in m.groups()))) if m else {}
    if not summary:
        print(f"  WARNING: no summary line parsed for {ident}; "
              f"per-residue table still written.")
    rows = []
    with open(out) as fh:
        header = fh.readline()
        for line in fh:
            f = line.split()
            if len(f) < 7:
                continue
            rows.append({"construct": construct, "pH": ph,
                         "residue": int(f[0]), "aa": f[1],
                         "beta": float(f[2]), "turn": float(f[3]),
                         "helix": float(f[4]), "aggregation": float(f[5]),
                         "conc_stab_aggregation": float(f[6])})
    if not rows:
        raise SystemExit(f"{out} parsed to zero rows; header was: {header!r}")
    if len(rows) != len(seq):
        raise SystemExit(
            f"{ident}: {len(rows)} residues parsed but sequence is {len(seq)}."
        )
    seen = "".join(r["aa"] for r in rows)
    if seen != seq:
        raise SystemExit(
            f"{ident}: sequence in TANGO output does not match the input.\n"
            f"  first mismatch at {next(i for i,(a,b) in enumerate(zip(seen,seq),1) if a!=b)}"
        )
    return rows, summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default="/Applications/tango2_3_1")
    ap.add_argument("--outdir", default="02_predictions/tango")
    ap.add_argument("--fasta", default=FASTA)
    args = ap.parse_args()

    if not os.access(args.exe, os.X_OK):
        raise SystemExit(f"{args.exe} is not executable. Run:  chmod +x {args.exe}")
    os.makedirs(args.outdir, exist_ok=True)
    constructs = load_constructs(args.fasta)

    all_rows, summaries = [], []
    for construct, seq in constructs.items():
        for ph in PH_VALUES:
            rows, summary = run_one(args.exe, args.outdir, construct, seq, ph)
            all_rows.extend(rows)
            summaries.append({"construct": construct, "pH": ph,
                              "n_residues": len(rows), **summary})
            print(f"  {construct:<12} pH {ph}: {len(rows)} residues, "
                  f"AGG={summary.get('AGG', 'n/a')}")

    per_res = "02_predictions/TANGO_perres.csv"
    with open(per_res, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_rows[0]))
        w.writeheader(); w.writerows(all_rows)

    summ = "02_predictions/TANGO_summary.csv"
    keys = ["construct", "pH", "n_residues", "AGG", "AMYLO", "TURN",
            "HELIX", "HELAGG", "BETA"]
    with open(summ, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader(); w.writerows(summaries)

    settings = "02_predictions/TANGO_settings.txt"
    with open(settings, "w") as fh:
        fh.write("TANGO run settings (protocol B3)\n")
        fh.write(f"executable: {args.exe}\n")
        fh.write(f"fasta: {args.fasta}\n")
        for k, v in FIXED.items():
            fh.write(f"{k} = {v}\n")
        fh.write(f"ph = {', '.join(PH_VALUES)}\n")
        fh.write("conc = unset (tool default, identical for all constructs)\n")
        fh.write("termini: BOTH FREE for all four constructs (nt=N, ct=N)\n")

    print(f"\nWrote {per_res} ({len(all_rows)} rows)")
    print(f"Wrote {summ} ({len(summaries)} rows)")
    print(f"Wrote {settings}  <- LOG THIS")


if __name__ == "__main__":
    main()
