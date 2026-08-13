# Phase J / J4 — NP1 / NP2 redox compatibility

**Draft for the Discussion. Protocol §J4.**
Status: qualitative mechanistic argument. **No thermodynamic calculation is performed and none may be added.**

---

## What this section claims

That co-delivering a CeO₂ nanozyme (NP1) with a cathepsin B payload (NP2) is predicted to risk **oxidative inactivation of the payload**, because the catalytic cysteine of cathepsin B is in its most oxidant-reactive form in exactly the compartment and pH range where nanoceria is reported to act as a pro-oxidant.

This inverts the v1 design's assumption that the two particles are orthogonal. It is a **de-risking prediction**, and it is falsifiable by a straightforward experiment.

---

## The three facts it rests on

**1. Nanoceria switches from antioxidant to pro-oxidant at acidic pH.**
CeO₂ nanoparticles are reported to show superoxide-dismutase- and catalase-like antioxidant behaviour at neutral pH, but **oxidase-like, pro-oxidant behaviour under acidic conditions**, including in the lysosomal compartment.
*Source: Asati et al., Angew Chem Int Ed 48:2308 (2009); reviews 2021–2026.*

**2. The catalytic cysteine of cathepsin B is inactivated by oxidation.**
Cys29 is oxidised first to sulfenic and then to sulfinic acid. H₂O₂-mediated inactivation of papain-family catalytic cysteines is documented. The sulfenic stage is reversible by cellular reductants; **the sulfinic stage is not.**
*Source: PLoS ONE 6:e27197 (2011).*

**3. Cys29 is essentially fully thiolate at lysosomal pH — the form most reactive toward oxidants.**
From J1, using the literature pKa of 3.0 for a papain-family catalytic cysteine: **99.01 % thiolate at pH 5.0 and 99.996 % at pH 7.4.**

The conclusion does not depend on the exact pKa. Across the full reported range (2.5–3.5) the least-thiolate corner is pKa 3.5 at pH 5.0, giving **96.93 %**, and the >90 % threshold would only fail if the pKa rose above **4.0** — a full unit above the top of the reported range.

**The point is the one that is easy to miss:** the thiolate fraction is essentially unity at *both* pH values. The catalytic cysteine is **not protected by lysosomal acidity**. Whatever protects cathepsin B from oxidation inside a lysosome, it is not the pH.

---

## The caveat, which must be stated plainly and must not be quietly dropped

Aqueous Ce(IV)/Ce(III) reduction potentials span roughly **+1.44 V in sulfuric acid to about +1.72 V in perchloric acid**. That spread is driven by **complexation of the cerium ion, not by pH**, and none of these values transfers to a nanoceria **surface**, where the redox-active species is a surface Ce site adjacent to an oxygen vacancy.

Any calculation built on the aqueous couple would look quantitative and mean nothing. **This is a mechanistic compatibility argument, not a thermodynamic calculation, and is labelled as such throughout.**

---

## Permitted claim — verbatim

> The catalytic cysteine of cathepsin B is predicted to be >99 % thiolate at lysosomal pH, the form most reactive toward oxidants, in the same compartment and pH range where nanoceria is reported to act as a pro-oxidant. Co-delivery of a CeO₂ nanozyme with a cathepsin B payload is therefore predicted to risk oxidative inactivation of the payload. This is a mechanistic prediction requiring direct experimental test.

**Not permitted:** a rate, an extent of inactivation, an IC₅₀, a Nernst potential, or any claim that inactivation *will* occur in cells.

---

## Required disclosure attached to this section

**H6 was not supported as pre-registered**, and this section must say so where it is first mentioned rather than leaving the reader to find it.

The pre-registered criterion required >90 % thiolate at both pH values on **both** the literature pKa **and** the PROPKA prediction. PROPKA returned **11.23** for Cys29, giving 0.0001 % thiolate at pH 5.0, so the criterion fails.

**A second, independent predictor agrees with the first — and that is the interesting part.** H++ (Poisson–Boltzmann, run at pH 5.0 with default salinity and dielectrics under an advance declaration made before submission) returns **Cys29 pKa 11.73**, essentially PROPKA's answer by different physics. So this is not a PROPKA bug. **Static structure-based pKa prediction, as a class, fails on this residue.**

| source | Cys29 pKa | thiolate at pH 5.0 | at pH 7.4 |
|---|---|---|---|
| literature | 3.00 | 99.0099 % | 99.9960 % |
| PROPKA (empirical) | 11.23 | 0.0001 % | 0.0148 % |
| H++ (Poisson–Boltzmann) | 11.73 | 0.0000 % | 0.0047 % |

The argument above nonetheless stands, and the reason is not special pleading:

- PROPKA also predicts the catalytic partner **His199 at pKa 4.63**. Combining PROPKA's own two values, the fraction of enzyme carrying both a thiolate nucleophile and a protonated general-acid histidine is **0.000018 % at pH 5.0** — a catalytically dead enzyme at its own pH optimum. Cathepsin B is a demonstrably active protease at lysosomal pH, so the assignment is falsified by the enzyme's known activity.
- **His199 does not appear anywhere in PROPKA's determinant list for Cys29.** The thiolate–imidazolium ion pair, which is the entire reason a catalytic cysteine has a depressed pKa, was never modelled. PROPKA saw a buried cysteine (desolvation +2.98 over 571 contacts) and shifted it *upward* from its 9.00 model value.
- The same catalytic-viability test applied to **H++** gives the same answer: Cys29 11.73 with His199 6.02 puts both required species together in **0.000017 %** of enzyme at pH 5.0. Two predictors, two different physical models, both describing a dead enzyme.
- This failure mode was recorded **in advance**, in protocol §J3 and in the pre-registration, before any calculation was run.
- **Why both fail is diagnosable, and it points at the structure rather than the software.** H++ demonstrably *can* model site–site coupling: it raised His110 from an intrinsic 4.79 to 9.26, a +4.5-unit shift attributable to the Asp22 salt bridge this study measured at 2.65 Å. It nonetheless shifted Cys29 *upward*, and no His199 term appears in the Cys29 block of its decomposition. The most economical explanation is that the ion pair is **not present in the coordinates**: `CTSB_wt.pdb` derives from 1CSB, in which CA030 was covalently bonded to that very sulfur, so Cys29's geometry is the adduct's rather than the free enzyme's. Neither tool can find an interaction the structure does not contain.
- The criterion itself was badly constructed: it made H6 conditional on a predictor the same document had already declared unreliable for this exact residue. That is a design error, it is owned as one, and the criterion was **not** amended after the result was seen.

**Structure caveat.** `CTSB_wt.pdb` derives from 1CSB, an inhibitor-bound complex; CA030 was covalently attached to Cys29 and removed during preparation. Cys29's side-chain geometry is therefore that of the covalent adduct rather than the free enzyme, which may contribute to the large desolvation term.

---

## What would test this properly

A direct experiment, and it is cheap: incubate purified cathepsin B with CeO₂ nanoparticles at pH 5.0, and assay residual activity against a standard substrate (Z-RR-AMC), with and without a reducing agent to distinguish the reversible sulfenic stage from the irreversible sulfinic one. That single experiment would confirm or refute the prediction outright.

This belongs in the manuscript as the named next step. It is what makes the prediction a prediction rather than a speculation.
