#!/usr/bin/env python3
"""
net_charge.py - protocol B5 (section 4.5).

Net charge is a TRUNCATION-ONLY covariate. Use it to EXPLAIN the truncation
main effect. Never place it in the interaction analysis: Ala and Thr are both
neutral, so A53T changes net charge by exactly zero and its interaction term is
identically zero by construction. That would look like a real null result and
is not one (protocol 0.4, item 2).

Henderson-Hasselbalch with context-free model-compound pKa values. LIMITATION
worth stating in Methods: no charge-charge interactions are modelled. In a tail
carrying 14 acidic and zero basic residues the true pKa values are upshifted by
mutual repulsion, so the real charge is slightly less negative than reported
here. This does not affect the +14 swing, which is a counting argument.

Usage:  python3 net_charge.py
"""
import csv

FASTA = "00_ensemble/P37840.fasta"
OUT = "02_predictions/net_charge.csv"
PKA = {"D": 3.65, "E": 4.25, "H": 6.00, "C": 8.18,
       "Y": 10.07, "K": 10.53, "R": 12.48}
NEG, POS = set("DECY"), set("HKR")
N_TERM_PKA, C_TERM_PKA = 8.0, 3.1
PH_VALUES = [7.4, 5.0]


def net(seq, pH, nterm=N_TERM_PKA, cterm=C_TERM_PKA):
    q = 1 / (1 + 10 ** (pH - nterm)) - 1 / (1 + 10 ** (cterm - pH))
    for aa in seq:
        if aa in POS:
            q += 1 / (1 + 10 ** (pH - PKA[aa]))
        elif aa in NEG:
            q -= 1 / (1 + 10 ** (PKA[aa] - pH))
    return q


def main():
    seq = "".join(l.strip() for l in open(FASTA) if not l.startswith(">"))
    if len(seq) != 140 or seq[52] != "A" or seq[102] != "N" or seq[103] != "E":
        raise SystemExit(f"{FASTA} is not the expected P37840 sequence")

    tail = seq[103:140]
    acid = sum(tail.count(x) for x in "DE")
    base = sum(tail.count(x) for x in "KR")
    print(f"removed tail 104-140: {len(tail)} residues, {acid} acidic, {base} basic")
    ok = (len(tail), acid, base) == (37, 14, 0)
    print(f"CHECK (protocol B5): expect 37 / 14 / 0 -> {'PASS' if ok else 'FAIL'}")
    if not ok:
        raise SystemExit("Composition check failed - stop and inspect the sequence.")

    rows = []
    for label, s in [("full", seq), ("1-103", seq[:103])]:
        vals = {f"net_pH{ph}": net(s, ph) for ph in PH_VALUES}
        de = sum(s.count(x) for x in "DE")
        kr = sum(s.count(x) for x in "KR")
        print(f"  {label:<6} D+E={de:2} K+R={kr:2} " +
              "  ".join(f"net(pH{ph})={vals[f'net_pH{ph}']:+.4f}" for ph in PH_VALUES))
        # A53T is charge-identical to WT by construction; emit both rows so the
        # table has one line per construct and the zero is explicit, not implied.
        for mut in ["WT", "A53T"]:
            rows.append({"construct": f"{mut}_{label}", "D_E": de, "K_R": kr,
                         **{k: f"{v:.4f}" for k, v in vals.items()}})

    for ph in PH_VALUES:
        swing = net(seq[:103], ph) - net(seq, ph)
        print(f"  net-charge swing on truncation at pH {ph}: {swing:+.4f}")

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
