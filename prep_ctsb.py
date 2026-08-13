#!/usr/bin/env python3
"""
prep_ctsb.py  --  Prepare human cathepsin B (PDB 1CSB) for HADDOCK docking.

WHY THIS SCRIPT EXISTS
    1CSB is NOT a single-chain enzyme file. It contains TWO copies of the
    two-chain mature enzyme:
        chain A = light chain  (mature residues 1-47)
        chain B = heavy chain  (mature residues 50-254)
        chain D = light chain  (second copy)
        chain E = heavy chain  (second copy)
    It also contains the covalent epoxysuccinyl inhibitor CA030 bound at the
    catalytic Cys29, plus waters.

    Handing the raw file to HADDOCK docks a dimer-of-dimers with an inhibitor
    in the active site. This script produces the correct input: ONE enzyme
    copy (chains A+B), no heteroatoms, with every assumption checked.

    Residues 48-49 are excised during proenzyme maturation, so a genuine
    chain break between residue 47 (chain A) and residue 50 (chain B) is
    EXPECTED and is not an error.

USAGE
    python3 prep_ctsb.py --pdb 1CSB.pdb --outdir .
    python3 prep_ctsb.py --pdb 1CSB.pdb --outdir . --copy2   # use chains D+E

OUTPUTS
    CTSB_wt.pdb    wild-type, chains A+B, no HETATM
    CTSB_C29A.pdb  catalytic-null control (Cys29 -> Ala)
    prep_ctsb.log  every check and its result

No third-party dependencies. Pure standard library.
"""

import argparse
import hashlib
import os
import sys
from datetime import datetime, timezone

# ----------------------------------------------------------------------
# Expected features of 1CSB, from the RCSB/PDBe entry records.
# Every one of these is CHECKED at runtime, not assumed.
# ----------------------------------------------------------------------
EXPECTED = {
    "light_chain_range": (1, 47),
    "heavy_chain_first": 50,
    "heavy_chain_last": 254,
    # (chain_key, resseq, expected 3-letter code, why it matters)
    "landmarks": [
        ("light", 22,  "ASP", "Asp22: salt bridge to His110, holds occluding loop closed"),
        ("light", 23,  "GLN", "Gln23: oxyanion hole"),
        ("light", 29,  "CYS", "Cys29: catalytic nucleophile"),
        ("heavy", 110, "HIS", "His110: occluding loop, binds substrate C-term carboxylate"),
        ("heavy", 111, "HIS", "His111: occluding loop, binds substrate C-term carboxylate"),
        ("heavy", 116, "ARG", "Arg116: salt bridge to Asp224"),
        ("heavy", 199, "HIS", "His199: catalytic general acid/base"),
        ("heavy", 219, "ASN", "Asn219: catalytic triad"),
        ("heavy", 221, "TRP", "Trp221: catalytic site"),
        ("heavy", 224, "ASP", "Asp224: salt bridge to Arg116"),
        ("heavy", 245, "GLU", "Glu245: S2 subsite, restrained in every docking run"),
    ],
}

# Residues declared ACTIVE in every HADDOCK run (protocol H3.1), plus the
# occluding loop. A chain break inside this set is disqualifying rather than
# merely notable: it would mean restraining a residue that is not there, or
# docking against a loop with a hole in it. Breaks outside it are reported but
# do not stop the run.
CRITICAL_LIGHT = {22, 23, 29}
CRITICAL_HEAVY = {110, 111, 199, 219, 221, 245} | set(range(102, 129))

# CYS -> ALA is exact: delete the sulfur, keep the backbone and CB.
CYS_ATOMS_TO_DELETE_FOR_ALA = {"SG"}


class Log:
    def __init__(self, path):
        self.lines = []
        self.path = path
        self.failures = 0

    def say(self, msg):
        print(msg)
        self.lines.append(msg)

    def check(self, ok, msg):
        tag = "PASS" if ok else "FAIL"
        if not ok:
            self.failures += 1
        self.say(f"  [{tag}] {msg}")
        return ok

    def write(self):
        with open(self.path, "w") as fh:
            fh.write("\n".join(self.lines) + "\n")


def parse_pdb(path):
    """Return the ATOM/HETATM lines, and a first-model-only flag."""
    atom, het, other = [], [], []
    in_first_model = True
    saw_model = False
    with open(path) as fh:
        for line in fh:
            rec = line[:6]
            if rec == "MODEL ":
                saw_model = True
            elif rec == "ENDMDL":
                in_first_model = False
            elif rec == "ATOM  " and in_first_model:
                atom.append(line.rstrip("\n"))
            elif rec == "HETATM" and in_first_model:
                het.append(line.rstrip("\n"))
            elif rec in ("SSBOND", "SEQRES") and in_first_model:
                other.append(line.rstrip("\n"))
    return atom, het, other, saw_model


def field(line):
    """Extract the fixed-column PDB fields this script needs."""
    return {
        "name":   line[12:16].strip(),
        "altloc": line[16],
        "resname": line[17:20].strip(),
        "chain":  line[21],
        "resseq": int(line[22:26]),
        "icode":  line[26],
    }


def ca_residues(lines, chain):
    """{resseq: resname} for CA atoms of one chain."""
    out = {}
    for ln in lines:
        f = field(ln)
        if f["chain"] == chain and f["name"] == "CA" and f["altloc"] in (" ", "A"):
            out[f["resseq"]] = f["resname"]
    return out


def write_chains(lines, light_id, heavy_id):
    """
    Serialise atoms chain by chain with a TER after each, then END.

    The TER matters. HADDOCK section H1.1 stresses that the break between
    residue 47 and residue 50 is genuine - residues 48-49 are excised during
    proenzyme maturation - and must not be "repaired". Without a TER, a parser
    is entitled to treat 47 and 50 as sequential residues of one chain and close
    the gap, which is exactly the repair the protocol forbids.
    """
    out, serial = [], 0
    for ch in (light_id, heavy_id):
        sub = [l for l in lines if l[21] == ch]
        if not sub:
            continue
        out.extend(sub)
        last = sub[-1]
        serial += len(sub) + 1
        # TER: serial, resname (cols 18-20), chain (22), resseq (23-26).
        out.append(f"TER   {serial:>5}      {last[17:20]} {ch}{last[22:26]}")
    return "\n".join(out) + "\nEND\n"


def count_ter(path):
    with open(path) as fh:
        return sum(1 for l in fh if l[:3] == "TER")


def contiguous_report(resnums):
    """Describe first, last, and internal gaps."""
    s = sorted(resnums)
    if not s:
        return "EMPTY", []
    gaps = []
    for a, b in zip(s, s[1:]):
        if b != a + 1:
            gaps.append((a + 1, b - 1))
    return f"first {s[0]}, last {s[-1]}, {len(s)} residues", gaps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True, help="path to 1CSB.pdb as downloaded from RCSB")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--copy2", action="store_true",
                    help="use the second enzyme copy (chains D+E) instead of A+B")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    log = Log(os.path.join(args.outdir, "prep_ctsb.log"))
    log.say(f"prep_ctsb.py  run {datetime.now(timezone.utc).isoformat(timespec='seconds')}")
    log.say(f"input: {os.path.abspath(args.pdb)}")

    light_id, heavy_id = ("D", "E") if args.copy2 else ("A", "B")
    log.say(f"using light chain '{light_id}', heavy chain '{heavy_id}'")

    atom, het, other, saw_model = parse_pdb(args.pdb)
    log.say("")
    log.say("STEP 1  file inventory")
    log.check(len(atom) > 0, f"{len(atom)} ATOM lines read")
    log.say(f"  note: {len(het)} HETATM lines present; all will be discarded")
    if saw_model:
        log.say("  note: MODEL records present; only the first model was read")

    chains = sorted({field(l)["chain"] for l in atom})
    log.check(light_id in chains and heavy_id in chains,
              f"chains present {chains}; requested {light_id}+{heavy_id}")
    if log.failures:
        log.say("\nABORTING: requested chains not found. Inspect the file.")
        log.write()
        sys.exit(1)

    # ------------------------------------------------------------------
    log.say("")
    log.say("STEP 2  chain composition")
    light = ca_residues(atom, light_id)
    heavy = ca_residues(atom, heavy_id)
    ldesc, lgaps = contiguous_report(light.keys())
    hdesc, hgaps = contiguous_report(heavy.keys())
    log.say(f"  light chain {light_id}: {ldesc}")
    log.say(f"  heavy chain {heavy_id}: {hdesc}")

    lo, hi = EXPECTED["light_chain_range"]
    log.check(min(light) == lo and max(light) == hi,
              f"light chain spans {lo}-{hi} (mature numbering, Leu1 = first residue)")
    log.check(min(heavy) == EXPECTED["heavy_chain_first"],
              f"heavy chain starts at {EXPECTED['heavy_chain_first']}")
    log.check(max(heavy) == EXPECTED["heavy_chain_last"],
              f"heavy chain ends at {EXPECTED['heavy_chain_last']}")

    # Zero-occupancy atoms are positions the depositors could not place with
    # confidence. Harmless at a disordered chain terminus; disqualifying on a
    # residue we restrain or on the occluding loop, where a docking restraint
    # would then point at a coordinate nobody stands behind.
    zero = {}
    for ln in atom:
        f = field(ln)
        if f["chain"] in (light_id, heavy_id) and float(ln[54:60]) == 0.0:
            zero.setdefault((f["chain"], f["resseq"], f["resname"]), []).append(f["name"])
    if zero:
        log.say(f"  note: {sum(len(v) for v in zero.values())} zero-occupancy atoms "
                f"in {len(zero)} residue(s)")
        for (ch, ri, rn), names in sorted(zero.items()):
            crit = ((ch == light_id and ri in CRITICAL_LIGHT)
                    or (ch == heavy_id and ri in CRITICAL_HEAVY))
            log.check(not crit,
                      f"zero-occupancy {rn}{ri} (chain {ch}) is not a restrained "
                      f"residue or occluding loop: {names}")
    else:
        log.say("  note: no zero-occupancy atoms")

    overlap = set(light) & set(heavy)
    log.check(not overlap,
              "light and heavy residue numbers do not overlap "
              "(required: HADDOCK needs unique numbering within one molecule)")

    # Gaps: report all of them, but only FAIL when one lands on a residue this
    # study actually restrains or on the occluding loop. A break elsewhere in a
    # 2.0 A structure is common and does not invalidate the docking input.
    for label, gaps, critical in (("light", lgaps, CRITICAL_LIGHT),
                                  ("heavy", hgaps, CRITICAL_HEAVY)):
        if not gaps:
            continue
        log.say(f"  internal gaps in {label} chain: {gaps}")
        for lo_g, hi_g in gaps:
            hit = sorted(set(range(lo_g, hi_g + 1)) & critical)
            log.check(not hit,
                      f"{label} chain gap {lo_g}-{hi_g} does not touch a "
                      f"restrained residue or the occluding loop "
                      f"(overlap: {hit if hit else 'none'})")
    log.say("  note: the 47->50 break between chains is the excised "
            "maturation dipeptide and is expected")

    # ------------------------------------------------------------------
    log.say("")
    log.say("STEP 3  catalytic and occluding-loop landmarks")
    for which, num, expect, why in EXPECTED["landmarks"]:
        table = light if which == "light" else heavy
        got = table.get(num)
        log.check(got == expect, f"{which} chain residue {num} is {expect} "
                                 f"(found {got}) - {why}")

    if log.failures:
        log.say("\nABORTING: one or more STEP 2/3 checks failed. Read the [FAIL] "
                "lines above: either the file does not use mature cathepsin B "
                "numbering (wrong entry downloaded), or a chain break or a "
                "zero-occupancy atom falls on a residue this study restrains. "
                "Do NOT proceed to docking. Record this in 99_deviations.md.")
        log.write()
        sys.exit(1)

    # ------------------------------------------------------------------
    log.say("")
    log.say("STEP 4  write wild-type file")
    keep = []
    dropped_alt = 0
    for ln in atom:
        f = field(ln)
        if f["chain"] not in (light_id, heavy_id):
            continue
        if f["altloc"] not in (" ", "A"):
            dropped_alt += 1
            continue
        if f["altloc"] == "A":
            ln = ln[:16] + " " + ln[17:]      # blank the altLoc flag
        keep.append(ln)

    wt_path = os.path.join(args.outdir, "CTSB_wt.pdb")
    with open(wt_path, "w") as fh:
        fh.write("REMARK   1 Prepared by prep_ctsb.py from 1CSB\n")
        fh.write(f"REMARK   1 Chains kept: {light_id} (light, 1-47) + "
                 f"{heavy_id} (heavy, 50-254)\n")
        fh.write("REMARK   1 All HETATM records (CA030 inhibitor, waters) removed\n")
        fh.write("REMARK   1 TER after each chain: the 47->50 break is the excised\n")
        fh.write("REMARK   1 maturation dipeptide and must NOT be repaired\n")
        fh.write(write_chains(keep, light_id, heavy_id))
    log.check(os.path.getsize(wt_path) > 0,
              f"wrote {wt_path}: {len(keep)} atoms, {dropped_alt} altloc atoms dropped")
    log.check(count_ter(wt_path) == 2,
              f"two TER records written, one per chain (found {count_ter(wt_path)}) "
              "- without them a downstream tool may bond residue 47 to residue 50 "
              "and silently 'repair' the maturation break")

    # ------------------------------------------------------------------
    log.say("")
    log.say("STEP 5  build C29A catalytic-null control")
    # CYS -> ALA needs no rebuilding: delete SG, rename CYS to ALA.
    mut, removed = [], 0
    for ln in keep:
        f = field(ln)
        if f["chain"] == light_id and f["resseq"] == 29:
            if f["name"] in CYS_ATOMS_TO_DELETE_FOR_ALA:
                removed += 1
                continue
            ln = ln[:17] + "ALA" + ln[20:]
        mut.append(ln)

    log.check(removed == 1, f"exactly one SG atom removed from Cys29 (removed {removed})")

    mut_path = os.path.join(args.outdir, "CTSB_C29A.pdb")
    with open(mut_path, "w") as fh:
        fh.write("REMARK   1 Prepared by prep_ctsb.py from 1CSB\n")
        fh.write("REMARK   1 Catalytic-null control: Cys29 -> Ala "
                 "(SG deleted, residue renamed)\n")
        fh.write("REMARK   1 d_cat is UNDEFINED for this file - there is no SG.\n")
        fh.write("REMARK   1 Read run 5 on d_cat_cb; see dock_geometry.py\n")
        fh.write(write_chains(mut, light_id, heavy_id))

    check_mut = ca_residues(mut, light_id).get(29)
    log.check(check_mut == "ALA", f"residue 29 in mutant file is ALA (found {check_mut})")
    log.check(len(mut) == len(keep) - 1,
              f"mutant has exactly one fewer atom than wild type "
              f"({len(mut)} vs {len(keep)})")

    # ------------------------------------------------------------------
    log.say("")
    log.say("STEP 6  output checksums")
    for p in (wt_path, mut_path):
        with open(p, "rb") as fh:
            log.say(f"  sha256  {hashlib.sha256(fh.read()).hexdigest()}  "
                    f"{os.path.basename(p)}")

    log.say("")
    if log.failures:
        log.say(f"FINISHED WITH {log.failures} FAILED CHECK(S) - do not proceed.")
    else:
        log.say("ALL CHECKS PASSED.")
        log.say("Next: paste the active residues into the HADDOCK 'active residues' "
                "field per protocol section H3, and record the checksums above "
                "in 99_logbook.md.")
    log.write()
    sys.exit(1 if log.failures else 0)


if __name__ == "__main__":
    main()
