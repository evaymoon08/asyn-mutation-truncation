#!/usr/bin/env python3
"""
preregister.py - write the Phase C pre-registration (protocol section 5.3).

This script RECORDS a commitment. It deliberately computes NO contrasts and NO
comparisons between constructs. Its only outputs are a dated pre-registration
document and a SHA-256 manifest of the input tables, so that afterwards it can
be shown that (a) the readouts were fixed before the contrasts were computed
and (b) the data were not altered between pre-registration and analysis.

It REFUSES to overwrite an existing pre-registration. A pre-registration you can
silently rewrite is not a pre-registration. If something genuinely must change,
write a dated amendment into 99_deviations.md explaining why, and leave the
original file untouched.

Usage:  python3 preregister.py
        python3 preregister.py --verify     # re-check hashes against the file
"""
import argparse
import glob
import hashlib
import os
import sys
import time

OUT = "04_analysis/PREREGISTRATION.md"

# Aims 2 and 4 (Phases H and J). This document is written by hand from the
# template that accompanies the v2.1 addendum; this script only hashes its
# inputs and verifies them afterwards. It is a SEPARATE manifest - the Aim 1
# pre-registration above stays frozen and untouched.
OUT_NP = "04_analysis/PREREGISTRATION_NP.md"

# Globbed, because the peptide file count depends on how many conformers are
# extracted (protocol H2.3, default 3 per peptide).
INPUTS_NP = [
    "05_docking/structures/*.pdb",
    "05_docking/ensembles/*.pdb",   # what is actually uploaded to HADDOCK
    "prep_ctsb.py",                 # produced the enzyme structures
    "build_pep_scr.py",             # produced pep_SCR
    "05_docking/make_ensembles.py", # packed the conformers into ensembles
    "dock_geometry.py",             # will produce the readouts
]

# Input tables whose contents are frozen by this pre-registration.
INPUTS = [
    "02_predictions/A3D_WT_full.csv",
    "02_predictions/A3D_A53T_full.csv",
    "02_predictions/A3D_WT_1-103.csv",
    "02_predictions/A3D_A53T_1-103.csv",
    "02_predictions/A4D_perres_WT_full.csv",
    "02_predictions/A4D_perres_A53T_full.csv",
    "02_predictions/A4D_perres_WT_1-103.csv",
    "02_predictions/A4D_perres_A53T_1-103.csv",
    "02_predictions/TANGO_perres.csv",
    "02_predictions/CamSol_perres.csv",
    "02_predictions/net_charge.csv",
    "00_ensemble/selection.json",
    "00_ensemble/selection_a4d.json",
]

BODY = """# Pre-registration - Phase C analysis

**Study:** Familial mutation x C-terminal truncation in alpha-synuclein aggregation,
a fully in silico 2x2 factorial study.
**Protocol:** Execution Protocol v2.0, section 5.3.
**Written:** {stamp}

This document fixes the analysis before any cross-construct contrast is computed.
It is not to be edited. Changes go in `99_deviations.md` as dated amendments.

---

## 1. The shared-window rule (section 5.2)

Every comparison between constructs is made over the shared residue window,
**residues 1-103**. For full-length constructs this means summing or averaging
only the first 103 per-residue values and discarding 104-140 from the
comparison. The full 1-140 profile is still reported descriptively, as a figure
showing where the C-terminal tail sits. It is never used in a cross-construct
comparison.

Justification, recomputed from this study's own data (section 5.1):
naive per-residue normalisation produces a spurious truncation effect of
**+0.3089** (SD 0.0361 across 24 conformers) against a true shared-window effect
of **+0.0226** - a roughly 14-fold inflation arising from zero conformational
change.

## 2. Primary readout - PRE-REGISTERED

**Mean AGGRESCAN3D score over residues 45-95, computed on the shared window,
per conformer.**

Rationale (section 5.3): a single-residue substitution diluted into a window mean
scales as delta_local / L. Against a conformer-to-conformer standard error of
roughly 0.02-0.04 on a window mean, a whole-protein average cannot resolve A53T
at all. The 45-95 window spans pre-NAC and NAC while remaining narrow enough for
a local change to survive dilution.

## 3. Mandatory companion diagnostics - PRE-REGISTERED

1. Per-residue A3D score at **residue 53**.
2. Per-residue profile **difference plot (A53T minus WT)** across the shared window.

These are reported whatever the primary readout shows.

## 4. Contrast definitions - PRE-REGISTERED

All contrasts are **paired within conformer**. Conformer identity is matched
one-to-one across all four construct sets.

Let M(c, construct) be the primary readout for conformer c.

- Mutation main effect, full-length:  M(c, A53T_full)  - M(c, WT_full)
- Mutation main effect, truncated:    M(c, A53T_1-103) - M(c, WT_1-103)
- Truncation main effect, WT:         M(c, WT_1-103)   - M(c, WT_full)
- Truncation main effect, A53T:       M(c, A53T_1-103) - M(c, A53T_full)
- **Interaction contrast (H3):**
      [M(c, A53T_1-103) - M(c, WT_1-103)] - [M(c, A53T_full) - M(c, WT_full)]

Reported per conformer, then summarised as median and range across conformers,
together with **sign consistency** (the number of conformers in which the
contrast has the same sign).

## 5. Pre-registered sensitivity analyses

1. **Truncation-boundary check.** The primary readout is recomputed over
   residues **45-90**, excluding the zone adjacent to the new chain terminus.
   In the 1-103 constructs, residues near 103 sit at a free chain end with no
   atoms where the tail used to be, so their scores fall partly for geometric
   rather than chemical reasons. If the truncation effect survives the 45-90
   window it is not a boundary artefact; if it shrinks substantially, that is
   reported.
2. **pH crossover (H2).** AGGRESCAN4D shared-window means at **pH 5.0 and pH 7.5**.
   pH 7.4 is not on the server's grid (4.0-9.0 in 0.5 steps); 7.5 is the nearest
   available point and is inside the 1-103 window of 5.6-8.0. The full 4.0-9.0
   curve is reported, with 5.0 and 7.5 marked as the pre-registered points.

## 6. Statistical policy - PRE-REGISTERED

**No p-values on predictor outputs.** AGGRESCAN, TANGO and CamSol are
deterministic: they return the same number for the same input every time.
Conformers drawn from one ensemble sample a conformational distribution, not
independent experiments. Analysis of predictor outputs is descriptive only -
medians, ranges, sign consistency, paired per-conformer contrasts.

Inferential statistics are permitted only on independent molecular-dynamics
seeds, and only if the section 7 gate clears.

## 7. Role of each readout

| readout | role |
|---|---|
| AGGRESCAN3D (static, 24 conformers) | **primary** |
| AGGRESCAN4D (8 conformers, pH series) | pH-dependence, H2 |
| TANGO (4 sequences, 2 pH) | cross-validation |
| CamSol (4 sequences, pH 5/7) | cross-validation |
| net charge | truncation covariate ONLY - never an interaction readout |
| fibril ddG | mutation-only, secondary; blind to truncation |

## 8. Hypotheses being tested (protocol section 1.4)

- **H1 (mutation).** A53T raises aggregation-propensity scores locally around
  residue 53 and in the pre-NAC/NAC window relative to WT.
- **H2 (truncation).** Removal of residues 104-140 raises aggregation-propensity
  scores across the retained window, and shifts the pH-dependence upward.
- **H3 (interaction).** The two effects are predicted to be approximately
  **additive**, because A53T acts on monomer-to-nucleus conversion and truncation
  acts on autocatalytic surface-mediated processes - distinct kinetic steps. A
  departure from additivity would indicate the perturbations are not acting
  independently at the molecular level. Either outcome is publishable.

## 9. Disclosure of what has already been observed

Full disclosure, so this pre-registration is not overstated:

- Shared-window (1-103) **whole-window** means have been seen for all four
  constructs as a by-product of recomputing the section 5.1 length-normalisation
  bias. The pre-registered primary readout (45-95) has **not** been computed.
- TANGO per-residue output has been inspected: aggregation concentrates at
  14-19, 36-42, 52-56 and 66-78, peaking at residue 74. It was noted that A53T
  *lowers* local TANGO aggregation at 52-56, opposite in direction to H1, and
  that the removed tail contributes zero TANGO aggregation.
- CamSol whole-protein variant scores have been seen; the pH 5 vs 7 difference
  localises to residues 47-54 around His50.
- One A4D job (1ywo, a server test structure, not a study construct) was
  inspected in full to determine the pH-series schema.

No contrast between study constructs on the pre-registered primary readout has
been computed at the time of writing.

---

## Input data frozen by this pre-registration

SHA-256 of each input table at the time of writing:

{hashes}

Verify at any later point with:

    python3 preregister.py --verify
"""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def gather():
    missing = [p for p in INPUTS if not os.path.exists(p)]
    if missing:
        raise SystemExit(
            "Cannot pre-register - these input tables do not exist yet:\n  "
            + "\n  ".join(missing)
            + "\n\nPre-registration freezes the data. Finish Phase B first."
        )
    return {p: sha256(p) for p in INPUTS}


def gather_np():
    """
    Resolve the Aim 2 / Aim 4 inputs. Unlike Aim 1's fixed table list, the
    Phase H inputs are globbed, because the number of peptide files depends on
    how many conformers are extracted.
    """
    paths = []
    for pat in INPUTS_NP:
        hits = sorted(glob.glob(pat))
        if not hits:
            raise SystemExit(
                f"No file matches {pat!r}.\n"
                "The NP pre-registration freezes the docking inputs, so the\n"
                "prepared structures and peptides must exist before it is hashed.\n"
                "Run prep_ctsb.py and build the peptides first (protocol H1-H2)."
            )
        paths.extend(hits)
    return {p: sha256(p) for p in paths}


def emit_hashes(which):
    """
    Print the hash manifest block for pasting into section 7 of the NP
    pre-registration. The format matches exactly what verify() parses, so the
    document stays machine-checkable after it is filled in by hand.
    """
    hashes = gather_np() if which == "np" else gather()
    for p, h in hashes.items():
        print(f"- `{p}` : {h}")
    print(f"\n# {len(hashes)} input file(s) hashed {time.strftime('%Y-%m-%d %H:%M:%S %Z')}",
          file=sys.stderr)
    print("# Paste the lines above into section 7, then do not edit them.",
          file=sys.stderr)


def verify(out_path=None):
    OUT = out_path or globals()["OUT"]
    if not os.path.exists(OUT):
        raise SystemExit(f"No pre-registration at {OUT}.")
    recorded = {}
    for line in open(OUT):
        line = line.strip()
        if line.startswith("- `") and "` : " in line:
            path, h = line[3:].split("` : ")
            recorded[path] = h.strip()
    if not recorded:
        raise SystemExit(f"No hashes found in {OUT}.")
    bad = []
    for path, h in recorded.items():
        if not os.path.exists(path):
            bad.append(f"{path}: MISSING")
        elif sha256(path) != h:
            bad.append(f"{path}: CHANGED")
    print(f"Checked {len(recorded)} input file(s) against {OUT}")
    if bad:
        print("\nMISMATCHES:")
        for b in bad:
            print("  ", b)
        sys.exit(1)
    print("All inputs match the pre-registered hashes.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true",
                    help="re-check input hashes against an existing pre-registration")
    ap.add_argument("--manifest", choices=("aim1", "np"), default="aim1",
                    help="which pre-registration to act on: aim1 (the frozen "
                         "Phase C document, default) or np (Aims 2 and 4)")
    ap.add_argument("--emit-hashes", action="store_true",
                    help="print the hash manifest block for section 7 of the NP "
                         "pre-registration, in the format --verify parses")
    args = ap.parse_args()

    if args.emit_hashes:
        return emit_hashes(args.manifest)

    if args.verify:
        return verify(OUT_NP if args.manifest == "np" else OUT)

    if args.manifest == "np":
        raise SystemExit(
            "The Aims 2 and 4 pre-registration is written by hand from\n"
            "JEI_Protocol_v2.1_Addendum/PREREGISTRATION_NP_template.md, not\n"
            "generated. This script only hashes and verifies it:\n\n"
            "  python3 preregister.py --manifest np --emit-hashes   "
            "# for section 7\n"
            "  python3 preregister.py --manifest np --verify        "
            "# to re-check later\n"
        )

    if os.path.exists(OUT):
        raise SystemExit(
            f"{OUT} already exists. Refusing to overwrite.\n"
            "  A pre-registration that can be silently rewritten is not one.\n"
            "  Record any change as a dated amendment in 99_deviations.md."
        )

    hashes = gather()
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    stamp = time.strftime("%Y-%m-%d %H:%M:%S %Z", time.localtime())
    hash_block = "\n".join(f"- `{p}` : {h}" for p, h in hashes.items())
    with open(OUT, "w") as fh:
        fh.write(BODY.format(stamp=stamp, hashes=hash_block))
    print(f"Wrote {OUT}")
    print(f"  {len(hashes)} input tables hashed and frozen")
    print(f"  written {stamp}")
    print("\nDo not edit this file. Amendments go in 99_deviations.md.")
    print("Commit or deposit it now, before computing any contrast.")


if __name__ == "__main__":
    main()
