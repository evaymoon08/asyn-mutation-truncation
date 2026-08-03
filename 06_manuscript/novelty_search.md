# Novelty search — familial PD mutation combined with C-terminal truncation on the same α-synuclein chain

Protocol reference: §10.4 (Appendix D, literature ground truth); Appendix G items 3 and 4.
Search performed: **2026-08-03**
Searcher: Claude (Claude Code session), on behalf of E. Moon.

Literature retrieved via **PubMed** (NCBI E-utilities, through the bio-research PubMed MCP
server) and **Europe PMC** (REST API, `search` and `citations` endpoints). Europe PMC was
added deliberately because it indexes **full text**, not only titles/abstracts — a combined
construct is far more likely to appear in a Methods section than in an abstract. PubMed alone
would not have found the two positive hits reported below.

---

## 1. Databases and queries

### 1.1 PubMed (abstract/title/MeSH indexing)

| # | Query | Hits |
|---|---|---|
| P1 | `alpha-synuclein AND A53T AND truncation` | 39 |
| P2 | `(alpha-synuclein OR synuclein) AND (A30P OR E46K OR H50Q OR G51D OR A53E OR A53T) AND (truncated OR truncation OR C-terminal truncation)` | 49 |
| P3 | `alpha-synuclein AND (1-103 OR 1-115 OR 1-119 OR 1-122 OR 1-124 OR 1-125 OR 1-129 OR 1-133 OR 1-135) AND familial mutation` | 1 |
| P4 | `alpha-synuclein AND ("A53T 1-103" OR "A53T 1-119" OR "A53T 1-120" OR "A53T 1-122" OR "A53T truncated" OR "truncated A53T" OR "A53T Delta" OR "1-103 A53T")` | 41 |
| P5 | `alpha-synuclein AND ("syn119" OR "syn120" OR "syn122" OR "SynT" OR "alphaSyn110") AND (A53T OR A30P OR E46K)` | 0 |

All 49 unique records from P1+P2 were retrieved as full metadata and their abstracts screened
individually for co-occurrence of a familial mutation with a truncation on one chain.

### 1.2 Europe PMC (full-text indexing)

Exact-phrase queries for construct naming conventions. **Every one of these returned zero hits
except where noted:**

| Query | Hits |
|---|---|
| `"A53T 1-103"` / `"1-103 A53T"` / `"A53T 1-119"` / `"A53T 1-120"` / `"A53T 1-108"` / `"A53T 1-110"` | 0 each |
| `"A53T-1-119"` | 0 |
| `"A30P 1-108"` / `"E46K 1-119"` | 0 each |
| `"A30P ΔC"` / `"E46K ΔC"` / `"G51D ΔC"` / `"H50Q ΔC"` / `"A53E ΔC"` / `"ΔC A53T"` | 0 each |
| `"truncated A30P"` / `"truncated G51D"` | 0 each |
| `"delta104-140"` | 0 |
| `"Δ104-140"` | 4 |
| `"truncated A53T"` | 4 |
| `"A53T truncated"` | 5 |
| `"truncated E46K"` | 1 |
| `"A53T ΔC"` / `"A53T-ΔC"` | 1 (same paper) |
| `"A53T" AND "1-103" AND synuclein` | 45 |
| `(SRC:"PPR") AND synuclein AND ((A53T OR A30P OR E46K OR G51D OR H50Q) AND ("C-terminal truncation" OR truncated OR "1-103" OR "1-119"))` | 12 (preprints only) |

### 1.3 Forward citation sweep

Europe PMC `citations` endpoint, all citing records enumerated and title-screened:

- **Ohgita et al. 2022** (PMID 35474118) — **69 citing works** reviewed.
- **Sorrentino et al. 2018** (PMID 30327435) — **84 citing works** reviewed.

153 citing records screened in total. Candidates flagged from this sweep were retrieved in full
text and checked individually (see §2).

---

## 2. Relevant hits

### 2.1 POSITIVE — the double perturbation HAS been built, twice, incidentally

These two papers each constructed an α-synuclein chain carrying **both** a familial point
mutation **and** a C-terminal truncation. Neither was found through PubMed; both required
full-text search. **These must be cited and distinguished in the introduction.**

---

**[H1] Sot B, Rubio-Muñoz A, Leal-Quintero A, Martínez-Sabando J, Marcilla M, Roodveldt C,
Valpuesta JM.** The chaperonin CCT inhibits assembly of α-synuclein amyloid fibrils by a
specific, conformation-dependent interaction. *Sci Rep* 7:40859 (2017).
DOI: [10.1038/srep40859](https://doi.org/10.1038/srep40859) · PMID 28102321 · PMC5244355

- **Double perturbation on one chain: YES.** The paper's deletion constructs are built **on the
  A53T background**, stated explicitly: *"we constructed three α-syn A53T deletion mutants
  (Fig. 2a), α-syn ΔN (lacking the N-terminal region), α-syn ΔC (lacking most of the C-terminal
  part) and α-syn NAC."* Later confirmed: *"the α-syn A53T mutants that lack the C-terminal
  part (α-syn A53T ΔC and NAC)."*
- **Experimental** (recombinant protein, ThT fibrillation kinetics, EM, crosslinking-MS).
- **Concluded:** *"Deletion of the acidic C-terminal region (α-syn ΔC, Fig. 2a) accelerated
  fibre assembly (Fig. 2b)"* — i.e. C-terminal truncation accelerates aggregation **on an A53T
  background**. The paper's own question, though, is CCT chaperonin inhibition: CCT inhibited
  A53T ΔC less effectively than full-length A53T (33%/58% vs 11%/23% at 1:10 and 1:50
  CCT:α-syn).
- **Truncation boundary NOT stated numerically in the text.** It is drawn only in the Fig. 2a
  scheme. Two constraints from the paper: the C-terminal region is defined as residues 95–140,
  and the reported extinction coefficient for ΔC is 1400 M⁻¹cm⁻¹ (≈ one tyrosine, i.e. Y39
  only, having lost Y125/Y133/Y136), which places the truncation N-terminal to residue 125 and
  is consistent with ≈1–95. **This is my inference from ε, not a statement in the paper** — if
  this construct is cited as a specific boundary, Fig. 2a must be read directly.
- **How it differs from this study:** no WT-ΔC arm exists, so there is **no 2×2 and no
  interaction term** — every deletion sits on A53T. It is a fibril-kinetics + chaperone study,
  not a monomeric-ensemble aggregation-propensity study, and it computes nothing about whether
  the combined effect departs from additivity.

---

**[H2] Chlebowicz J, Russ W, Chen D, Vega A, Vernino S, White CL, Rizo J, Joachimiak LA,
Diamond MI.** Saturation mutagenesis of α-synuclein reveals monomer fold that modulates
aggregation. *Sci Adv* 9(43):eadh3457 (2023).
DOI: [10.1126/sciadv.adh3457](https://doi.org/10.1126/sciadv.adh3457) · PMID 37889966 · PMC10610913
(Diamond lab, UT Southwestern. Author list verified against the PubMed record.)

- **Double perturbation on one chain: YES.** Explicit: *"Addition of the disease-linked
  mutations (E46K, H50Q, and A53T) slightly increased seeding capacity of the truncated
  sequence (fig. S3A)."* Also: *"Two truncated biosensors discriminated LBD and MSA fibrils:
  E46K and A53T"*, referring to *"the truncated version (amino acids 35 to 110)."*
- **Experimental**, cell-based (HEK293T aSyn-mEos FRET biosensor, seeding assay).
- **Caveat that limits the overlap:** the truncation is **35–110**, i.e. an N-terminal *and*
  C-terminal truncation, not the clean C-terminal-only 1–103 construct. The readout is
  cellular seeding capacity, not the aggregation propensity of the isolated monomeric ensemble
  and not fibril-core energetics.
- **Concluded:** familial mutations added to the truncated backbone *slightly* increased
  seeding — i.e. a small, same-direction, sub-additive-looking effect, reported in a
  supplementary figure with no interaction analysis.
- **Directly relevant to this study's own findings** beyond the novelty question: the paper's
  central claim is a **monomer fold that modulates aggregation**, and it reports the N-terminus
  and residues 65–78 as dominant. Worth reading in full against the A3D/TANGO monomer results.

---

### 2.2 NEAR MISSES — both factors in one paper, but never on one chain

**[N1] Ohgita T, Namba N, Kono H, Shimanouchi T, Saito H.** Mechanisms of enhanced aggregation
and fibril formation of Parkinson's disease-related variants of α-synuclein. *Sci Rep*
12(1):6770 (2022). DOI: [10.1038/s41598-022-10789-6](https://doi.org/10.1038/s41598-022-10789-6)
· PMID 35474118 · PMC9043213
Anchor paper. Tests WT, **A30P, A53T, Δ123–140, Δ104–140** — five singly-perturbed states, same
assay/buffer. **No combined construct.** Confirms the missing cell precisely. Key mechanistic
result to engage with: *"the A53T mutation markedly increases nucleation rate whereas the
Δ123–140 or Δ104–140 truncation significantly increases both nucleation and fibril elongation
rates"*, and truncation *"enhance[s] autocatalytic aggregation on existing fibrils."* Different
kinetic mechanisms — which is the study's premise.

**[N2] Sorrentino ZA, Vijayaraghavan N, Gorion K-M, Riffe CJ, Strang KH, Caldwell J, Giasson BI.**
Physiological C-terminal truncation of α-synuclein potentiates the prion-like formation of
pathological inclusions. *J Biol Chem* 293(49):18914–18932 (2018).
DOI: [10.1074/jbc.RA118.005603](https://doi.org/10.1074/jbc.RA118.005603) · PMID 30327435 · PMC6295729
Anchor paper. Eight C-truncations (1–115, 1–119, 1–122, 1–124, 1–125, 1–129, 1–133, 1–135) vs
full-length. **No familial mutation studied experimentally; no combined construct.** See §3.

**[N3] Ray S, Kunka A, Hertel S, Chiodaroli C, Schott K, Farzadfard A, Mojtic K, Klausen LK,
Marlet FR, Galvagnion C, Buell AK.** Divergent effects of pathological α-synuclein truncations
and mutations on phase separation. *Nat Commun* (2026), advance online.
DOI: [10.1038/s41467-026-74627-3](https://doi.org/10.1038/s41467-026-74627-3) · PMID 42350393
Tests truncations **and** familial mutations (A30P, H50Q, G51D, A53T) side by side on phase
separation and amyloid formation. *"Sequence truncations exert the strongest influence on
condensate thermodynamics, material properties, and amyloid aggregation, whereas familial point
mutations impart minimal effects."*

**FULL TEXT CHECKED 2026-08-03 (PDF supplied by E. Moon) — NO COMBINED CONSTRUCT. CLEARED.**
Verified at the **amino-acid sequence level**, not merely from the construct list: the paper
prints every sequence used (Methods, "Amino acid (protein) and nucleotide sequences used in this
study"). Parsed programmatically:

| Construct | Length | Residue 53 | C-terminal residues |
|---|---|---|---|
| WT | 140 | Ala | …DYEPEA |
| A30P | 140 | Ala | …DYEPEA |
| H50Q | 140 | Ala | …DYEPEA |
| G51D | 140 | Ala | …DYEPEA |
| **A53T** | **140** | **Thr** | …DYEPEA |
| ΔC1-125 | 125 | **Ala** | …VDPDNEAY |
| ΔC1-110 | 110 | **Ala** | …EGAPQE |
| Core (≈31–110) | 81 | — | …EGAPQE |
| Crev (charge-reversed C-term) | 140 | Ala | …DYKPEA |
| A140C (labelling variant) | 140 | Ala | …DYEPEC |

**Every familial mutant is full-length 140 aa; every truncated construct carries wild-type Ala at
position 53.** The two factors are never crossed. There is no additivity, interaction or
combined-effect analysis anywhere in the paper — searching the full text for
*combined / additive / synergistic / interplay* returns only the statement that they *"combine a
battery of biophysical techniques… to elucidate the effects of terminal truncations **and**
familial point mutations"* — i.e. in parallel, not in combination.

This paper is therefore a **near miss, not a scoop**, and it is now the strongest available
independent support for the study's framing. Its conclusion — truncation ≫ point mutation, with
the authors urging the field to focus *"away from single point mutations"* — is congruent with
this study's monomer-ensemble result (truncation the larger factor; A53T small and
sign-inverted). It is also a different observable (phase separation / condensate
thermodynamics), which further separates it from this work.

**[N4] Li W, West N, Colla E, Pletnikova O, Troncoso JC, Marsh L, Dawson TM, Jäkälä P,
Hartmann T, Price DL, Lee MK.** Aggregation promoting C-terminal truncation of α-synuclein is a
normal cellular process and is enhanced by the familial Parkinson's disease-linked mutations.
*PNAS* 102(6):2162–2167 (2005).
DOI: [10.1073/pnas.0406976102](https://doi.org/10.1073/pnas.0406976102) · PMID 15684072 · PMC548541
Studied **A53T and A30P** (not E46K) in cells and transgenic mice. **No engineered double
construct** — they did not build or biophysically characterise e.g. A53T 1–119. Truncation
sites identified by MS: **ending at Asp-119, Asn-122, and possibly Glu-123**.
**Important nuance for the introduction:** in their A53T transgenic mice, the α-SynΔC species
generated *are* doubly-perturbed molecules in vivo (A53T protein that has been C-terminally
truncated). The paper does not isolate or characterise them as such, but a reviewer can
reasonably raise this, so the novelty claim should be framed around the *deliberately
constructed and characterised* double variant, not around the molecule never existing.

**[N5] Cherny D, Hoyer W, Subramaniam V, Jovin TM.** Double-stranded DNA stimulates the
fibrillation of α-synuclein in vitro and is associated with the mature fibrils. *J Mol Biol*
344(4):929–938 (2004). DOI: [10.1016/j.jmb.2004.09.096](https://doi.org/10.1016/j.jmb.2004.09.096)
· PMID 15544803
Uses A30P, A53T **and** C-terminally truncated variants (1–108, 1–124) — but as **separate
constructs**, all four assayed against dsDNA binding. No combination.

**[N6] Mahul-Mellier A-L, Altay MF, et al. (Lashuel lab).** Differential role of C-terminal
truncations on alpha-synuclein pathology and Lewy body formation. *NPJ Parkinsons Dis* (2025).
DOI: [10.1038/s41531-025-01084-y](https://doi.org/10.1038/s41531-025-01084-y) · PMID 40858624 · PMC12381302
Large truncation panel (1–101, 1–103, 1–110, 1–111, 1–114, 1–115, 1–119, 1–120, 1–122, 1–124,
1–125, 1–129, 1–130, 1–133, 1–135). **Checked directly: A30P and G51D appear only in the
reference list — no familial mutation construct, no combination.**

**[N7] Liu C-W, Giasson BI, Lewis KA, Lee VM, DeMartino GN, Thomas PJ.** A precipitating role for
truncated α-synuclein and the proteasome in α-synuclein aggregation. *J Biol Chem*
280(24):22670–22678 (2005). DOI: [10.1074/jbc.M501508200](https://doi.org/10.1074/jbc.M501508200)
· PMID 15840579
Truncated α-syn induces aggregation of full-length; A53T discussed as exacerbating insoluble
α-syn accumulation in transgenic mice. Two factors, **separate molecules** (the paper's point is
co-aggregation of truncated *with* full-length, not one chain bearing both).

**[N8] Choi D-H, Kim Y-J, Kim Y-G, Joh TH, Beal MF, Kim Y-S.** Role of matrix metalloproteinase 3-
mediated α-synuclein cleavage in dopaminergic cell death. *J Biol Chem* 286(16):14168–14177
(2011). DOI: [10.1074/jbc.M111.222430](https://doi.org/10.1074/jbc.M111.222430) · PMID 21330369
MMP3 cleaves both WT and A53T α-syn; **A53T yields significantly more** of the 1–78, 1–91, 1–93
C-terminal truncation products. Again a doubly-perturbed molecule arising enzymatically from an
A53T substrate, not an engineered and characterised construct. Same reviewer risk as [N4].

**[N9] Lewis KA, Yaeger A, DeMartino GN, Thomas PJ.** Accelerated formation of α-synuclein
oligomers by concerted action of the 20S proteasome and familial Parkinson mutations.
*J Bioenerg Biomembr* 42(1):85–95 (2010).
DOI: [10.1007/s10863-009-9258-y](https://doi.org/10.1007/s10863-009-9258-y) · PMID 20148295 · PMC3266686
20S proteasome generates C-truncated fragments from A30P/E46K/A53T α-syn — mechanistically the
same in-vivo-generated double perturbation as [N4]/[N8], not an engineered construct.
**Also directly relevant to this study's discussion:** they report that the familial mutations
"have very different effects on the amyloidogenicity and vesicle-binding activity" and that there
was "no clear correlation between the PD-associated mutations and amyloid formation" — prior
support for the position that a familial mutation need not raise an aggregation readout, which is
the direction this study finds for A53T in the monomeric ensemble.

**[N10] Closest computational analogue.** *Exploring the Impact of Physiological C-Terminal
Truncation on α-Synuclein Conformations to Unveil Mechanisms Regulating Pathological Aggregation.*
*J Chem Inf Model* (2024). PMID 39504036.
Computational, conformational-ensemble treatment of C-terminal truncation **without** familial
mutations. This is the nearest methodological neighbour to the present work and should be cited
in the Methods rationale. Not read in full for this search.

---

## 3. Deliverable 2 — the "faster than even A53T or any PTM" claim

**Verdict: the sentence must be removed as written, or re-attributed. It is not a Sorrentino et
al. result.**

The claim does appear in Sorrentino et al. 2018, but in the **Introduction**, as a review of
prior literature — not as data generated in that paper:

> "C-terminal truncation of αsyn has been repeatedly shown to promote *in vitro* fibril formation
> more promptly than even αsyn harboring the familial A53T mutation or any other post-translational
> modification (35–41)."

Verified directly against the full text (PMC6295729):

- The paper contains **no experiment** comparing C-truncated α-syn against A53T or any familial
  mutant. Its entire experimental comparison is **eight C-truncations versus full-length**.
- It contains **no experiment** comparing truncation against phosphorylation or other PTMs.
- It constructs **no** variant bearing both a familial mutation and a truncation.

So the original project note — that Sorrentino compares eight C-truncations against full-length
with no head-to-head against A53T — was **correct**. The sentence in the manuscript attributes to
Sorrentino a claim Sorrentino themselves attribute to refs 35–41.

Of those, the citations partially recovered are:
- [35] Hoyer W, Antony T, Cherny D, Heim G, Jovin TM, Subramaniam V. *J Mol Biol* 322:383–393 (2002)
- [36] Uéda K, et al. *PNAS* 90:11282–11286 (1993)
- [37] Giasson BI, Duda JE, Quinn SM, Zhang B, Trojanowski JQ, Lee VM-Y. *Neuron* 34:521–533 (2002)
- [38]–[41] not recovered.

**Recommended action, in order of preference:**
1. **Drop the sentence.** Nothing in the study depends on it, and the ranking claim
   ("faster than even A53T") is not needed once Ohgita [N1] is cited — Ohgita measured A53T and
   Δ104–140 head-to-head in one buffer and is the defensible primary source for the comparison.
2. If the ranking is wanted, cite **Ohgita 2022** directly rather than Sorrentino, and state
   what Ohgita actually measured (truncation raises both nucleation *and* elongation; A53T raises
   nucleation only).
3. Do **not** cite Sorrentino 2018 for this claim in any form.

Per the instruction not to soften: **the sentence as written is unsupported by its cited source
and should be removed.**

---

## 4. Deliverable 3 — Li W et al. 2005 citation check

**VERIFIED — the protocol's volume and pages are correct.**

> Li W, West N, Colla E, Pletnikova O, Troncoso JC, Marsh L, Dawson TM, Jäkälä P, Hartmann T,
> Price DL, Lee MK. Aggregation promoting C-terminal truncation of alpha-synuclein is a normal
> cellular process and is enhanced by the familial Parkinson's disease-linked mutations.
> *Proc Natl Acad Sci U S A.* 2005;**102**(6):**2162–2167**.

- PMID **15684072** · PMC **548541** · DOI [10.1073/pnas.0406976102](https://doi.org/10.1073/pnas.0406976102)
- Volume 102 ✓ · Issue 6 · Pages 2162–7 ✓ · Year 2005 ✓
- Confirmed against PubMed record metadata (`citation.volume` = 102, `citation.pages` = "2162-7").

The protocol flag can be cleared.

---

## 5. Verdict

**The double perturbation has been constructed before — twice — but has never been characterised
as a factorial question, and never in the monomeric conformational ensemble.**

Precisely what can and cannot be said:

**Defensible:**
> Two studies have constructed α-synuclein bearing both a familial PD mutation and a C-terminal
> truncation on the same chain. Sot et al. (*Sci Rep* 7:40859, 2017) built C-terminal deletions on
> an A53T background as substrates for a chaperonin-inhibition study, and reported that deletion
> of the acidic C-terminus accelerates fibril assembly on that background; no wild-type truncated
> control was included, so the two factors cannot be separated. A saturation-mutagenesis study
> (*Sci Adv* 9:eadh3457, 2023) added E46K, H50Q or A53T to a doubly truncated 35–110 backbone in a
> cellular seeding biosensor, reporting a slight increase in seeding in a supplementary figure.
> Neither study crossed the two factors in a design permitting an interaction to be estimated,
> and neither examined the monomeric conformational ensemble. We are not aware of a study that
> places the doubly perturbed molecule relative to all three singly perturbed states.

**NOT defensible — do not write:**
- "This is the first study to characterise the doubly perturbed molecule." **False** — [H1] and
  [H2] built it.
- "No one has combined a familial mutation with C-terminal truncation." **False.**
- Any first-ever claim resting on this search. Two databases were searched; Scopus, Web of
  Science and Google Scholar were not.

**Additional framing risk to manage:** the doubly perturbed molecule also arises *in vivo* and
enzymatically — from A53T substrate via cellular proteolysis [N4], MMP3 [N8] and the 20S
proteasome [N9]. The novelty must be framed on the deliberate factorial characterisation, never
on the molecule being unprecedented.

**Bearing on the study's own results:** [N3] — verified at sequence level as a near miss, not a
scoop — independently reports that truncation effects dominate familial point-mutation effects on
aggregation, congruent with this study's monomer readout (A53T small and sign-inverted; truncation the larger factor). No prior report of the
specific **monomer/fibril sign dissociation** — A53T lowering monomeric aggregation propensity
while stabilising the fibril core — was located. That dissociation appears to be the more
genuinely novel element of the study, and is a better place to anchor the contribution than the
2×2 design itself.

---

## 6. Limitations of this search

1. **Two databases only** (PubMed, Europe PMC). No Scopus, Web of Science, Google Scholar, or
   SciFinder. A single-database negative is not a first-ever claim, and this is a two-database
   *positive-and-partial-negative*.
2. ~~[N3] Ray et al. 2026 full text unread.~~ **Resolved 2026-08-03** — full text obtained and
   verified at the sequence level; no combined construct. No longer a gap.
3. **[H1] Sot et al. ΔC boundary is inferred** from the extinction coefficient and the paper's
   own 95–140 definition of the C-terminal region, not stated numerically in the text. Read
   Fig. 2a directly before citing a residue number.
4. Non-English literature not searched. Patents, theses and conference abstracts not searched.
5. Forward citations were **title-screened**, not read in full; a combined construct disclosed
   only in a supplementary methods file of one of the 153 citing works could have been missed —
   which is exactly how [H2] surfaced (supplementary fig. S3A), so this risk is real.
6. Preprint coverage is via Europe PMC's `SRC:"PPR"` index only.

*Literature retrieved from PubMed and Europe PMC. DOIs linked inline above.*
