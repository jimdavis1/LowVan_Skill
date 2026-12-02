# Polyomaviridae — literature survey for a LowVan annotation module

Survey date: 2026-12-01. Every PMID below was found with PubMed `esearch` and confirmed
with `esummary` (title / first author / journal / year recorded in §10); nothing is quoted
from memory. Every coordinate set was re-translated locally from the accession fetched by
`efetch` (`lit/scripts/pyv.py`, `lit/scripts/verify.py`); the results are in
`lit/refs/lit_ref_coords.tsv` and `lit/refs/lit_ref_proteins.faa`. **85/85 coordinate sets
pass** (ATG start, single terminal stop, no internal stop, GT..AG at every junction, length
matching the published value). RefSeq `join()`s that no paper supports are labelled
**database-only** and are not used as anchors.

---

## 1. Summary — what the module(s) must carry

| Product | Genera | Spliced? | Anchor accession + coordinates (verified) | PMIDs | Carry |
|---|---|---|---|---|---|
| **LT** (large T antigen) | all 8 | **yes, 2 exons** (3 exons in Epsilon) | J02400 `complement(join(2691..4571,4918..5163))` 708 aa | 206891, 205802 | **yes** |
| **sT** (small t antigen) | all 8 | **no — CDS collinear** (mRNA intron lies 3′ of the sT stop) | J02400 `complement(4639..5163)` 174 aa | 206891 | **yes** |
| **MT** (middle T antigen) | Alpha only (MuPyV, HaPyV; TSPyV asserted) | **yes** | J02288 `join(175..748,811..1502)` 421 aa | 6286820, 6265803, 6328036, 2988942 | **yes, Alpha** |
| **ALTO** | Alpha ("Almi" clade: MCPyV, TSPyV, +relatives) | **no — collinear**, overprinted +1 frame of LT exon 2 | HM355825 `880..1626` 248 aa | 23847207, 39141346, 33999949, 39074144 | **yes, Alpha** |
| **17kT** | SV40 only (Beta) | **yes, 3 exons** | J02400 `complement(join(3665..3679,4425..4571,4918..5163))` 135 aa | 8223482 | **yes, SV40** |
| **57kT** | MCPyV only (Alpha) | **yes, 3 exons** | HM355825 `join(196..429,861..1622,2778..3080)` 432 aa | 18812503, 23514892 | **yes, MCPyV** (2nd intron derived, see §4.4) |
| **T′135 / T′136 / T′165** | JCPyV only (Beta) | **yes, 3 exons** | J02226 `complement(join(2907..2918,4274..4426,4771..5013))` 135 aa etc. | 9222358, 11517399, 17162659 | **yes, JCPyV** |
| **truncT** | BKPyV only (Beta) | **yes, 3 exons** | V01108 `complement(join(2951..2962,4411..4566,4911..5153))` 136 aa | 19264611 | **yes, BKPyV** |
| **tiny T / 21kT** | TSPyV | yes (RNA) | **not resolvable** | 26136575 | **no** — RNA only |
| **superT** | SV40, BKPyV, MCPyV | yes, but **wraparound** | **cannot be written as a genomic join** | 35363834 | **no** (§4.8) |
| **SELP** ("SV40 early leader protein") | — | no | J02400 `complement(join(5188..5243,1..16))` 23 aa, crosses the origin | none | **no — database-only** |
| **VP1** | all 8 | no | J02400 `1499..2593` 364 aa | 205802, 6251237 | **yes** |
| **VP2** | all 8 | no | J02400 `562..1620` 352 aa | 205802, 3031509, 2166822 | **yes** |
| **VP3** | all except MCPyV and the fish genera | no — in-frame internal Met of VP2, **same stop** | J02400 `916..1620` 234 aa (= VP2 + 354 nt) | 205802, 23990782 | **per-genus** |
| **VP4 (SV40-type viroporin)** | SV40 (contested); BKPyV/JCPyV predicted | no — 2nd internal Met of VP2, same stop | J02400 `1243..1620` 125 aa (= VP2 + 681 nt) | 17658947, 21738474, 23651212, 27630227, 32188744, 32188752 | **no** (§6.3) |
| **agnoprotein** | Beta: SV40, BKPyV, JCPyV **only** (not WU/KI); Epsilon: deposit-level | no | J02400 `335..523` 62 aa | 6262654, 15573377, 22726243 | **yes, SV40/BKV/JCV** |
| **VP4 / agno-1a (avian)** | Gamma | **yes, 3 exons** | NC_004764 `join(290..331,408..569,634..960)` 176 aa | 7844527, 11257197, 10769059, 10644834 | **yes, Gamma** |
| **VP4Δ / agno-1b (avian)** | Gamma | **yes, 3 exons** | NC_004764 `join(290..331,408..569,826..960)` 112 aa | 7844527, 10769059 | **yes, Gamma** |
| **agno-2a / agno-2b (avian)** | Gamma (BFDV) | **yes, 2 exons** | NC_004764 `join(379..569,826..964)` 109 aa / `join(379..569,634..682)` 79 aa | 7844527, 10595409 | **marginal, BFDV** |
| **ORF-X** | Gamma (GHPV, crow, finch, canary…) | **yes, 2–3 exons** | NC_004800 `join(349..426,500..931)` 169 aa | 12706079, 16537620, 34545745 | **yes, Gamma** |
| **sVP1 / sLT (black sea bass)** | Theta | yes (predicted) | NC_025790 `join(1386..1732,3458..4424)` 437 aa | none | **no — database-only** |
| mature peptides / cleavage | — | — | **none exist** | §8 | **no** |
| transcript editing / frameshift / readthrough | — | — | **none described** | §8 | **no** |

---

## 2. Genera, references and genome orientation

NCBI Taxonomy (checked 2026-12-01) lists **eight** ICTV genera:
*Alphapolyomavirus*, *Betapolyomavirus*, *Gammapolyomavirus*, *Deltapolyomavirus*,
*Epsilonpolyomavirus*, *Zetapolyomavirus*, **Etapolyomavirus**, **Thetapolyomavirus**.
Eta and Theta are the fish genera erected after Buck 2016 (PMID 27093155); the ICTV online
report chapter still summarises six in its prose while its own Table 1 says eight — that
inconsistency is in the source, not here. Genus assignment of every accession below was read
from the deposit's own lineage.

| Genus | Reference accessions used here | Notes |
|---|---|---|
| Alphapolyomavirus | MCPyV **HM355825** / NC_010277 / JN707599 / EU375803 / EU375804; TSPyV **GU989205** = NC_014361; MuPyV **J02288** / NC_001515; HaPyV **X02449** / NC_001663 | MT and/or ALTO live here |
| Betapolyomavirus | SV40 **J02400** = NC_001669; BKPyV **V01108** = NC_001538 (= KP412983); JCPyV **J02226** = NC_001699; WUPyV NC_009539; KIPyV NC_009238; AGMPyV NC_004763 | agnoprotein in SV40/BKV/JCV only |
| Gammapolyomavirus | BFDV/APV **NC_004764**; GHPV **NC_004800**; crow NC_007922; finch NC_007923 | avian VP4/agno set + ORF-X; **no mammalian-type agnoprotein** |
| Deltapolyomavirus | HPyV6 NC_014406; HPyV7 NC_014407; MWPyV NC_018102; STLPyV NC_020106 | LT + sT + VP1/2/3 only |
| Epsilonpolyomavirus | BPyV **NC_001442**; Capra NC_055557; Potamochoerus NC_040634 | **two introns in LT, and sT is spliced** |
| Zetapolyomavirus | dolphin NC_025899 | partial deposit |
| Etapolyomavirus | giant guitarfish **NC_026244** | LT **unspliced** in the deposit; **no VP3** |
| Thetapolyomavirus | black sea bass **NC_025790**; Trematomus NC_026944/NC_040638; Sparus NC_030838 | 5.5–7.4 kb; **no VP3**; predicted spliced VP1 |

**Strand and origin conventions are not stable and must not be used as constraints.**
Measured: `NC_010277` and `JN707599` are the **reverse complement** of `HM355825` with an
origin shift of +5192 — the same MCPyV strain (R17b) is deposited with the early region on
the plus strand in one accession and on the minus strand in the other. In most mammalian
deposits the early region is on the **minus** strand and the late region on the plus strand
(SV40, BKV, JCV, TSPyV, Delta, Epsilon, Gamma); in MCPyV HM355825/EU375803 it is the other
way round. The SV40 **SELP** CDS `complement(join(5188..5243,1..16))` crosses the origin —
genes crossing position 1 do occur and the translator must wrap.

Numbering offsets measured on the sequence: `J02400` ≡ `NC_001669`; `V01108` ≡ `NC_001538`
≡ `KP412983`; `J02226` ≡ `NC_001699`; `GU989205` ≡ `NC_014361`; `NC_001515` and
`NC_001663` begin at the same base as `J02288` and `X02449` respectively but are 10 and 6 nt
longer (regulatory-region length variation). **EU375803 (MCC350) uses the same early-region
numbering as HM355825** (both annotate the LT donor after 429 and the acceptor at 861), but
EU375803 carries the tumour-derived LT truncation and so must not be used as the LT anchor.

---

## 3. The universal early architecture

One early pre-mRNA; alternative splicing makes everything else (PMID 206891 for SV40;
PMID 6286820 for MuPyV; PMID 28640744 for the family). The invariants, all re-verified:

* **LT** = exon 1 (the shared N-terminal J/DnaJ domain) + a long exon 2. Verified two-exon
  LT on SV40, BKV, JCV, MCPyV, TSPyV, MuPyV, HaPyV, BFDV, GHPV, crow, finch, HPyV6, MWPyV.
* **sT** = the *unspliced* early mRNA. Its ORF reads straight through the LT intron and
  stops inside it, so **the sT CDS is collinear and must not be modelled with a splice**.
  Verified on every mammalian and avian reference above. The two exceptions are
  *Epsilonpolyomavirus* (§5) and the fish genera (§7).
* The LT **donor** sits a fixed ~78–82 codons into the protein. Exon 1 lengths measured:
  SV40 246 nt (82 codons), BKV 243, JCV 243, MCPyV 234 (78), TSPyV 240, MuPyV 237,
  HaPyV 231, BFDV 249, GHPV 297. Useful as a sanity bound when building the splice set.

---

## 4. The extra early products

### 4.1 SV40 17kT — verified
Zerrahn 1993 (PMID 8223482) states: *"using a splice donor site at position 4425 and a
splice acceptor site at position 3679 of the SV40 genome. The 17kT protein consists of 135
amino acids. Of these, 131 correspond to the amino-terminus of large T, while the four
carboxy-terminal amino acids are unique and encoded by a different reading frame."*
Those numbers are in the standard SV40 numbering, which is exactly `J02400`/`NC_001669`.
Re-translated here: `complement(join(3665..3679,4425..4571,4918..5163))` — donor GT and
acceptor AG confirmed at both junctions, **135 aa**, residues 1–131 identical to LT, the
last four `A L L T`, single terminal stop. The 3′ exon end (3665) is set by the first stop
after the acceptor and is not stated in the paper.

### 4.2 JCPyV T′135, T′136, T′165 — verified
Trowbridge & Frisque 1995 (PMID 9222358): *"excision of a second intron from the large T
mRNA using a common donor splice site at JCV nucleotide 4274 and three unique acceptor
splice sites at nucleotides 2918, 2777 and 2704 for T'135, T'136 and T'165."* Mad-1
numbering = `J02226` = `NC_001699`. Re-translated:

| Product | Coordinates on J02226 | aa | Junctions |
|---|---|---|---|
| T′135 | `complement(join(2907..2918,4274..4426,4771..5013))` | 135 | GT^AG, GT^AG |
| T′136 | `complement(join(2763..2777,4274..4426,4771..5013))` | 136 | GT^AG, GT^AG |
| T′165 | `complement(join(2603..2704,4274..4426,4771..5013))` | 165 | GT^AG, GT^AG |

All three start with LT's first 141 residues (exon 1 + 4426..4274) and then change frame.
**T′165 ends at 2603, the LT stop** — it re-enters the LT frame. The paper's mutant
(G4274→A) abolishes all three without changing any protein sequence, which independently
fixes 4274 as the last exonic base. Function: PMID 11517399, 17162659, 12709866.

### 4.3 BKPyV truncT — verified
Abend 2009 (PMID 19264611), on the Dunlop sequence *"GenBank accession number V01108"*:
*"The sequences flanking these donor and acceptor sites (nt 4413–4405 and 2977–2962,
respectively)"*, and *"BKV truncTAg consists of 136 aa"*, *"identical to BKV TAg up to a
lysine residue at position 133"* plus three new residues. Those are consensus **flanks**,
not the junction itself. Re-derived and verified: exon 2 ends at **4411** (inside the
4413–4405 window) and exon 3 begins at **2962** (the last base of the 2977–2962 window);
`complement(join(2951..2962,4411..4566,4911..5153))` gives exactly **136 aa**, GT^AG at both
junctions, residues 1–133 identical to TAg, then `D E I`. The alternative acceptors 2963 and
2964 give 134 aa and 213 aa and are excluded by the published length.
Evidence: RT-PCR + cloned cDNA sequencing, cDNA expression, PAb416 western.

### 4.4 MCPyV 57kT — length published, junction **derived here**
Shuda 2008 (PMID 18812503) mapped *"transcripts in MCCs similar to large T (LT), small T
(ST), and 17kT transcripts of SV40"*; Cheng 2013 (PMID 23514892) characterised the
*"alternatively spliced 57kT"* protein. **The donor/acceptor nucleotides are in figures I
could not retrieve** (PNAS and JVI full text are behind a captcha/paywall; Europe PMC's
`fullTextXML` service was returning HTTP 500 throughout this survey).

What is available: UniProt D6QWE7 (LT_MCPYV, curated from PMID 18812503 / 23514892) records
isoform 57kT as `VAR_SEQ 333..717 Missing`. On **HM355825** that predicts a second intron
after codon 332 and resuming at codon 718, i.e. donor after nt **1622**, acceptor at nt
**2778**. Verified on the sequence: donor `GT` at 1623–1624, acceptor `AG` at 2776–2777,
product `join(196..429,861..1622,2778..3080)` = **432 aa**, no internal stop, and identical
to LT with residues 333–717 deleted. **Independent corroboration:** Theiss 2015
(PMID 26218535), RACE + RNA-seq on MCVSyn/R17b, reports an observed early splice acceptor
**a2778**. An exhaustive scan of exon 2 found 517 in-frame GT..AG introns giving 400–600 aa,
so the scan alone proves nothing — it is the UniProt deletion plus Theiss's a2778 that fix
this one. Record it as **derived, sequence-verified, two independent supports**.

*Disagreement recorded:* the ICTV report chapter's Table 2A gives MCPyV 57kT as **532 aa**.
That is irreconcilable with the UniProt 333–717 deletion (which gives 432) and I could not
find a 532-aa junction with any independent support. The ICTV table's columns were visibly
misaligned when read (it also lists SV40 sT as 172 aa where the sequence gives 174), so I
treat 532 as a table artefact and carry 432 — flagged.

### 4.5 MCPyV ALTO and TSPyV ALTO — verified, and **collinear**
Carter 2013 (PMID 23847207), on *"accession no. HM355825"*: ALTO is *"translated from an
internal start site in an alternate ORF of the second exon of LT"*; *"validated that ALTO
translation initiates at position 880 in the genome"*; *"we predicted that ALTO encodes a
248- or 250-residue protein depending on the 3′ splice variant"*; detected *"at the expected
size (27.6 kDa)"* and lost in the `880ko` start-codon mutant.

Verified: `HM355825 880..1626` = **248 aa**, ATG start, single stop. **Because 880 lies
inside LT exon 2 (861..3080), the ALTO ORF is contiguous on the genome — ALTO must be
modelled as a plain collinear CDS, not as a splice feature.** Its *mRNA* is the spliced LT
mRNA, but LowVan annotates the CDS.

TSPyV: van der Meijden 2015 (PMID 26136575) demonstrated ALTO protein (acetylated N-terminal
peptides by MS) and showed *"ALTO is encoded by the same splice product that encodes LT and
uses internal start codons for initiation"*. ICTV gives TSPyV ALTO as 131 aa. A frame scan
of TSPyV LT exon 2 (complement 2528..4381 of GU989205) returned exactly **one** ORF ≥ 80 aa
in the +1 frame: `complement(3985..4380)` = **131 aa** — the published length, uniquely.
Carried as verified.

**Scan across genera (measured here, `lit/scripts`):** an ORF ≥ 80 aa in the overprinted
+1 frame of LT exon 2 exists in MCPyV (248 aa), TSPyV (131 aa), MuPyV (214 aa, `858..1502`)
and HaPyV (205 aa, `838..1455`), and is **absent** in SV40, BKV, JCV, WUPyV, KIPyV, HPyV6,
HPyV7, MWPyV, STLPyV, BPyV, BFDV and the guitarfish virus. In MuPyV and HaPyV that ORF ends
at the **MT stop codon** — it *is* the MT second-exon frame.

### 4.6 Is ALTO the MT homologue? — yes, with a different gene structure
Carter 2013: *"ALTO is evolutionarily related to the middle T antigen of murine
polyomavirus despite almost no sequence similarity. ALTO/MT arose de novo by overprinting of
the second exon of T antigen in the common ancestor of a large clade of mammalian
polyomaviruses"*, proposed name **Almipolyomaviruses** *"(for ALTO or middle T containing
polyomaviruses)"*; viruses outside it *"contain several stop codons in this frame"*. ALTO was
found *"exclusively present in MCPyV and three other hominoid polyomaviruses (ChimpPyV1,
ChimpPyV2, and GorillaPyV1)"* in the initial search, the clade also including raccoon,
rodent, bat and TSPyV viruses.

Salisbury 2024 (PMID 39141346) states the distinction the module must encode: *"MTs are a
splice variant of the early transcript whereas ALTOs are overprinted on the second exon of
the LT transcript in an alternate reading frame and are translated via an alternative start
codon"*, and shows they are functionally different (ALTOs activate NF-κB via NTAR1+2 motifs,
MTs do not). **Consequence for LowVan: MT = `special:splice`; ALTO = an ordinary collinear
CDS. They are not the same feature and must not share a PSSM.** TSPyV expresses *both*
(PMID 26136575), which is why TSPyV, not MCPyV, is the taxon that proves they coexist.
MCPyV also has a membrane-bound "MT"/alternate-LT-ORF product reported by Peng 2023
(PMID 38079542) *"generated as multiple isoforms through internal methionine translational
initiation"* — i.e. N-terminal variants of the same ALTO ORF, not a splice product.

### 4.7 MT in MuPyV and HaPyV — verified
Treisman 1981 (PMID 6286820) determined the structures by S1 mapping plus *"cloning and
sequencing partial cDNA copies of the mRNAs"* and reports **two splice donors and two splice
acceptors** producing small-T, middle-T and large-T mRNAs. Nilsson & Magnusson 1983
(PMID 6321148) mutagenised *"the two 5' splice sites utilized in the maturation of early
RNA"* and showed one is LT-specific and the other shared by sT and MT. Zhu 1984
(PMID 6328036) built genomes expressing each T separately; Treisman 1981 (PMID 6265803)
showed MT alone transforms rat cells.

*J Mol Appl Genet* 1981 is not online and I could not retrieve Treisman's own nucleotide
numbers. The `J02288` (strain A2) joins reproduce exactly the two-donor/two-acceptor topology
the abstract describes, and all three pass every sequence check:

| Product | J02288 | aa | donor / acceptor |
|---|---|---|---|
| LT | `join(175..411,797..2917)` | 785 | d411 / a797 |
| MT | `join(175..748,811..1502)` | 421 | d748 / a811 |
| sT | `join(175..748,797..810)` | 195 | d748 / a797 |

The published lengths (785, 421, 195 aa) match. **Note: `NC_001515` (strain BG) annotates sT
as `join(175..748,794..810)`, whose acceptor dinucleotide is `TA`, not `AG` — it fails the
splice test. Use J02288, not NC_001515, for MuPyV sT.** HaPyV (Delmas 1985, PMID 2988942,
*"the second example of a papovavirus coding for a middle T antigen"*, sequence `X02449`):
LT 761 aa, MT 401 aa, sT 194 aa on NC_001663, all GT/AG-verified.

**MuPyV/HaPyV sT is spliced** (tiny 62/63 nt intron) — unlike every other genus, where sT is
collinear. The module must not assume one rule.

*STLPyV "middle T antigen"* `complement(join(3972..4090,4206..4776))` on NC_020106 is
**database-only** and **fails** the test: the donor dinucleotide is `TA`. ICTV lists it as
"putative, 229 aa". Do not carry.

### 4.8 superT — do not model
Nomburg 2022 (PMID 35363834), Nanopore long reads on SV40, BKPyV Dunlop and Dik, JCPyV,
MPyV, MCPyV, HPyV7 and bark scorpion polyomavirus 1: *"superT contains a duplication in part
of the LT second exon that includes the RB-binding LxCxE motif"*; *"The superT-specific
splice originates from a splice donor canonically associated with a conserved truncated LT
antigen"* *"but uses the LT second exon acceptor available due to wraparound transcription"*.
Wraparound transcription *"runs through the polyA site and circles the genome multiple
times"*. **A transcript that traverses the genome more than once produces a CDS that cannot
be written as a non-overlapping `join()` on the genome**, so superT is out of scope for a
positional annotator. The paper's own numbers are 0-indexed intron positions on
`NC_001669.1` *"The first 100 nucleotides were moved to the end of the sequence"* and on
`KP412983.1` — note that offset if anyone revisits this. Wraparound transcripts are also now
reported for JCPyV (PMID 40788165).

### 4.9 "tiny T" and 21kT (TSPyV) — RNA only
van der Meijden 2015 (PMID 26136575): six splice products *"that potentially encode the
antigens small T (ST), middle T (MT), large T (LT), tiny T, 21kT, and alternative T
(ALTO). Except for 21kT, these splice products were also detected in skin of TSPyV-infected
patients"*; protein was demonstrated only *"for LT, ALTO, and possibly MT"*. ICTV lists
21kT at 184 aa and MT at 332 aa for TSPyV. **The paper's junction coordinates could not be
retrieved** (JVI/PMC blocked). A constrained scan of GU989205 found multiple GT/AG solutions
at 332 aa and at 184 aa, so neither can be fixed from sequence alone. **Carry: no**, for
tiny T, 21kT and TSPyV MT.

### 4.10 SELP — database-only
`NC_001669` annotates `complement(join(5188..5243,1..16))`, 23 aa, `/note="early leader
protein (SELP; [133])"`. Reference [133] in that record is Dhar 1975 on the 3′ terminus of
SV40 transcripts and says nothing about such a protein; searches for "SV40 early leader
protein / SELP" return no paper. It is a two-piece **origin-crossing** ORF, not a splice.
**Carry: no.**

---

## 5. Epsilonpolyomavirus — the genus with two introns in LT

The ICTV report names exactly one architectural exception across the family: *"the presence
of two introns in the LTAg coding sequence of members of the genus Epsilonpolymavirus"*
(sic). The anchor is Schuurman 1992, *"Analysis of splice sites in the early region of
bovine polyomavirus: evidence for a unique pattern of large T mRNA splicing"*
(PMID 1279101); the genome is Schuurman 1990 (PMID 2167926), `NC_001442`.

Verified on NC_001442:

| Product | Coordinates | aa | Junctions |
|---|---|---|---|
| LT | `complement(join(2690..4345,4423..4502,4574..4697))` | 619 | GT^AG, GT^AG |
| sT | `complement(join(4252..4502,4574..4697))` | 124 | GT^AG |
| agnoprotein | `220..576` | 118 | — |
| VP2 / VP3 / VP1 | `618..1679` / `981..1679` / `1540..2637` | 353 / 232 / 365 | — |

**Both LT and sT are spliced here, and LT has a 3-exon structure.** A module built on the
2-exon assumption will mis-call every Epsilonpolyomavirus genome. The 118-aa "agnoprotein"
is a deposit annotation; no paper shows the protein, so carry it only as a prediction.

---

## 6. The late region

### 6.1 VP1, VP2 — collinear everywhere
All three structural CDSs are collinear in every genus checked; the late mRNAs *are* spliced
(leader introns, PMID 206891, 7844527), but the introns lie in the 5′ leader, outside the
ORFs. **Do not model a late splice for VP1/VP2/VP3.** (The one exception, the predicted
`sVP1` of black sea bass polyomavirus, is database-only — §7.)

### 6.2 VP3 — an internal in-frame Met of VP2, same stop
Measured offsets from the VP2 start to the VP3 start (all share VP2's stop codon):

| Virus | VP2 start | VP3 start | offset | VP2 aa | VP3 aa | VP3 Met # in VP2 |
|---|---|---|---|---|---|---|
| SV40 | 562 | 916 | **+354 nt (118 codons)** | 352 | 234 | Met119 |
| BKPyV | 624 | 981 | +357 (119) | 351 | 232 | Met120 |
| JCPyV | 526 | 883 | +357 (119) | 344 | 225 | Met120 |
| MuPyV | 5004 (−) | 4659 (−) | +345 (115) | 319 | 204 | Met116 |
| HaPyV | 5084 (−) | 4712 (−) | +372 (124) | 345 | 221 | Met125 |
| TSPyV | 407 | 761 | +354 (118) | 312 | 194 | Met119 |
| BFDV | 977 | 1295 | +318 (106) | 341 | 235 | Met107 |
| GHPV | 1085 | 1412 | +327 (109) | 326 | 217 | Met110 |
| BPyV | 618 | 981 | +363 (121) | 353 | 232 | Met122 |
| HPyV6 | 374 | 737 | +363 (121) | 336 | 215 | Met122 |

**VP3 is absent in MCPyV.** Schowalter & Buck 2013 (PMID 23990782) state it flatly:
*"we show conclusively that MCV lacks a VP3 minor capsid protein"*, *"VP3 protein was not
detected in MCV-infected cells or in purified MCV virions"*, *"MCV VP2 does not encode any
sequence with homology to this conserved VP3 N-terminal motif"*; the proposed Met46 has
*"very weak"* Kozak context, and mutating both internal Mets (Met46, Met129) cut infectivity
only ~4-fold. HM355825 annotates no VP3; EU375803/EU375804 do annotate a 196-aa "VP3" — that
is **database-only and contradicted by the literature**. Buck 2016 (PMID 27093155) defines
the **"Monominor"** group as species that *"encode a recognizable large ALTO but lack VP3"*.
VP3 is likewise absent from the fish genera (§7).

### 6.3 VP4 (the SV40-type viroporin) — real literature, unsettled, do not carry
Daniels 2007 (PMID 17658947) reported *"a novel later protein termed VP4"* whose
*"synthesis initiates from a downstream AUG start codon within the VP2 transcript"*;
Raghava 2011 (PMID 21738474) called it *"a 125 amino acid protein with a central hydrophobic
domain"* (GenBank protein `DAA06058.1`) and showed pore formation, extended in 2013
(PMID 23651212). Henriksen 2016 (PMID 27630227) tested it genetically — SV40 `VP2M228I/A`
and BKPyV `VP2M229I/A` mutants *"were released at the same level"*, and *"Mass spectrometry
analysis of nuclear extracts from SV40-infected cells failed to identify VP4"*. The 2020
mSphere pair (PMID 32188744 vs 32188752) is an explicit, unresolved dispute.

Measured here: SV40 VP2 has internal Mets at residues 119, 228, 295; **Met228 → `1243..1620`
= exactly 125 aa**, matching Raghava. BKPyV VP2 has Mets at 120, 229, 262, 294;
**Met229 → `1308..1679` = 123 aa**. ICTV lists a putative JCPyV VP4 of 116 aa. There is no
protein-level demonstration for BKPyV or JCPyV at all, and the SV40 protein itself has never
been detected by MS. **Carry: no.** A third nested CDS sharing VP2's stop would also collide
with VP3 containment for little gain.

### 6.4 agnoprotein — Beta, and only SV40/BKV/JCV
The ICTV report: *"SV40, BKPyV and JCPyV express a peptide, designated agnoprotein."* The
protein was identified by Jay 1981 (PMID 6262654, *"Identification of the SV40 agnogene
product: a DNA binding protein"*); reviewed by Khalili 2005 (PMID 15573377) and Gerits &
Moens 2012 (PMID 22726243), which notes that *"Some mammalian polyomaviruses encode an
additional protein, referred to as agnoprotein"* — i.e. it is not a family-wide feature.

Verified lengths: SV40 `335..523` **62 aa**; BKPyV `388..588` **66 aa**; JCPyV `277..492`
**71 aa**. WUPyV and KIPyV, although Beta, have **no** agnoprotein ORF annotated and none was
found; their deposits instead label the minor capsid CDS `VP2/VP3`. Bovine PyV has a 118-aa
agno ORF annotated (§5) with no protein evidence. **Carry agnoprotein per-species, not
per-genus.**

### 6.5 Avian "agnoproteins" — a different gene, and one of them is a capsid protein
Luo 1995 (PMID 7844527) mapped the BFDV-1 transcriptome in infected chicken embryo
fibroblasts (*"Two early and 18 late BFDV-1 mRNAs were defined according to their 5' ends and
internal splice patterns"*; the early region carries *"an incomplete splice reaction covering
195 nt"*; late intron 2 is spliced alternatively, *"deletion of either 64 nt in intron 2a or
of 256 nt in intron 2b"*). **The `NC_004764` joins trace directly to that paper** — it is
cited in the deposit (J Gen Virol 76:161–166, 1995) — so these are literature-backed, not
gene-caller output. All four pass the sequence test:

| Product | NC_004764 | aa | Introns |
|---|---|---|---|
| VP4 / agno-1a | `join(290..331,408..569,634..960)` | 176 | 76 nt, 64 nt |
| VP4Δ / agno-1b | `join(290..331,408..569,826..960)` | 112 | 76 nt, 256 nt |
| agno-2a | `join(379..569,826..964)` | 109 | 256 nt |
| agno-2b | `join(379..569,634..682)` | 79 | 64 nt |

Johne & Müller 2001 (PMID 11257197) renamed agno-1a **VP4**: it is *"demonstrated in the
nucleus of APV-infected cells and in purified APV particles"*, binds VP1 by co-IP and dsDNA,
*"whereas agnoprotein 1b failed to bind"*, and they conclude it should be renamed VP4
*"indicating its function as a fourth structural protein of APV"* — explicitly noting
*"the absence of any structural or functional homologies between APV agnoprotein 1a and the
agnoproteins of mammalian polyomaviruses"*. **The avian VP4 is therefore a different gene
from both the mammalian agnoprotein and the SV40 VP4 viroporin and needs its own feature and
its own PSSM.** Further: agno-1a/1b are apoptosis inducers (PMID 10769059); agno-1a is
phosphorylated on 4 Ser + 3 Thr and is required for virus propagation (PMID 10644834);
agno-2a/2b were expressed recombinantly (PMID 10595409); all late mRNAs are bicistronic with
an agno gene upstream of VP2/VP3 or VP1, translated by leaky scanning (PMID 19329136).
Genome: Rott 1988 (PMID 2838972). ICTV names these VP4 (176 aa) and VP4Δ (112 aa).

### 6.6 ORF-X — a Gammapolyomavirus-specific spliced late ORF
Johne & Müller 2003 (PMID 12706079) sequenced GHPV and described it as a new avian
polyomavirus; crow and finch polyomaviruses followed (PMID 16537620). Verified:

| Virus | Accession | Coordinates | aa |
|---|---|---|---|
| GHPV | NC_004800 | `join(349..426,500..931)` | 169 |
| Crow PyV | NC_007922 | `join(283..405,476..718,803..889)` | 150 |
| Finch PyV | NC_007923 | `join(360..368,436..588,659..1114)` | 205 |

All GT/AG. Note the **finch first exon is 9 nt** — a module that screens for collinearity at
95 % identity will not see it (and a 9-nt first exon cannot be recovered by extension).
Transcript evidence: Kaszab 2021 (PMID 34545745) measured GHPV mRNA kinetics in goose embryo
fibroblasts — *"high level expression of the capsid protein encoding VP1-VP3, and ORF-X mRNAs
was first detected at 24 hpi"*. **RNA, not protein.** Carry as a feature with that limit
stated. GHPV/crow/finch have ORF-X where BFDV has the agno/VP4 set; ICTV tabulates ORF-X at
205–432 aa across gamma species, so the length window must be wide.

---

## 7. The fish genera (Eta, Theta) and the arthropod sequences

Buck 2016 (PMID 27093155) established these: *"polyomaviruses have been gradually
co-evolving with their animal hosts for at least half a billion years"*. Measured on the
deposits:

* **Etapolyomavirus**, giant guitarfish `NC_026244` (3,962 nt — the smallest polyomavirus
  genome): LT is annotated **`complement(2169..3962)`, unspliced, 597 aa**; sT 74 aa;
  **VP2 242 aa with no VP3**; VP1 277 aa; no agnoprotein, no ALTO-frame ORF ≥ 80 aa.
  Buck notes the guitarfish and scorpion LTs retain the `HPDKGG` DNAJ motif.
* **Thetapolyomavirus**, black sea bass `NC_025790` (7,369 nt), Trematomus, Sparus
  (5.5–7.3 kb): LT `complement(5018..7369)` **783 aa unspliced**, plus a predicted spliced
  `sLT` `complement(join(5104..5511,5624..7369))` and a predicted spliced `sVP1`
  `join(1386..1732,3458..4424)`; VP2 599 aa, no VP3. Buck: *"the predicted sea bass and
  notothen polyomavirus LT proteins lack HPDKGG motifs"*, and *"the predicted proteins are
  hypothetical and do not necessarily account for possible spliced transcripts"*.
  **The sVP1 and sLT joins are database-only predictions — carry neither as an anchor.**
* **Arthropods** are not a genus: the scorpion sequences are WGS contigs (`AXZI01204118`;
  EMBL `LN846618`, `LN846619`) and the spider/bristletail material is transcript fragments
  (*"Nearly a dozen transcripts with clear similarity to LT proteins"*). Nothing here is
  annotatable.

**Consequence: the module cannot require a spliced LT.** Eta and Theta LTs are single-exon
in every deposit, and sT in the guitarfish is 74 aa.

---

## 8. Cleavage, mature peptides, frameshifting, editing — explicitly none

* **No proteolytic processing anywhere in the family.** No polyprotein, no protease, no
  `mat_peptide` in any Polyomaviridae RefSeq checked. Every product above is an independent
  translation initiation or splice product, never a cleavage product.
* **VP2 is N-myristoylated** (Streuli & Griffin 1987, PMID 3031509, *"Myristic acid is
  coupled to a structural protein of polyoma virus and SV40"*; Krauzewicz 1990,
  PMID 2166822). That is a co-translational lipid modification at Gly2 after initiator-Met
  removal — **not a cleavage and not a mature peptide**. Do not model it as one.
* **VP3 and VP4 are not cleavage products of VP2.** They are separate initiations at internal
  in-frame AUGs sharing VP2's stop codon (§6.2, §6.3) — nested CDSs, which in LowVan means
  containment must be expected, not flagged.
* **No ribosomal frameshifting, no stop-codon readthrough, no transcript/RNA editing** is
  described for any polyomavirus. Every frame change in the family (17kT, truncT, T′135/136,
  MT, Rep-like products) is produced by **splicing**; ALTO's frame change is produced by
  **overprinting plus internal initiation**. The only thing that resembles readthrough is
  **wraparound transcription** (PMID 35363834, 40788165), which is transcriptional, not
  translational, and is not modellable (§4.8).

---

## 9. Sequence verification log

All checks were run locally on `efetch`-ed FASTA in `lit/refs/raw/` with
`lit/scripts/pyv.py` (own genetic-code table, own reverse-complement, circular-aware
substring). Output: `lit/refs/lit_ref_coords.tsv` (85 rows) and
`lit/refs/lit_ref_proteins.faa` (85 sequences).

Per product the checks are: starts `ATG`; exactly one stop, at the end; no internal stop;
length ≡ 0 mod 3; **`GT` at every donor and `AG` at every acceptor, read on the coding
strand** (for minus-strand genes the dinucleotides are reverse-complemented before testing);
and length equal to the published aa count where one exists. **85/85 PASS.**

Failures found and recorded (not carried):

| Accession | Annotated feature | Failure |
|---|---|---|
| NC_001515 | small T antigen `join(175..748,794..810)` | acceptor dinucleotide `TA`, not `AG` |
| NC_020106 | middle T antigen `complement(join(3972..4090,4206..4776))` | donor dinucleotide `TA`, not `AG`; no paper |
| NC_001669 / J02400 | SELP `complement(join(5188..5243,1..16))` | not a splice — an origin-crossing join; no paper |
| EU375803 / EU375804 | VP3, 196 aa | contradicted by PMID 23990782 |
| NC_025790 | `sVP1`, `sLT` | prediction only, no paper |

---

## 10. Verified PMID register

Each line was confirmed with `esummary` (PMID → first author, journal, year, title). Raw
output: `lit/refs/pmid_register.txt`.

| PMID | First author | Journal | Year | Title |
|---|---|---|---|---|
| 206891 | Berk AJ | Proc Natl Acad Sci U S A | 1978 | Spliced early mRNAs of simian virus 40. |
| 205802 | Fiers W | Nature | 1978 | Complete nucleotide sequence of SV40 DNA. |
| 8223482 | Zerrahn J | EMBO J | 1993 | Independent expression of the transforming amino-terminal domain of SV40 large I antigen from an alternatively spliced third SV40 early mRNA. |
| 228391 | Yang RC | Science | 1979 | BK virus DNA: complete nucleotide sequence of a human tumor virus. |
| 19264611 | Abend JR | J Gen Virol | 2009 | A truncated T antigen expressed from an alternatively spliced BK virus early mRNA. |
| 9222358 | Trowbridge PW | J Neurovirol | 1995 | Identification of three new JC virus proteins generated by alternative splicing of the early viral mRNA. |
| 11517399 | Prins C | J Neurovirol | 2001 | JC virus T' proteins encoded by alternatively spliced early mRNAs enhance T antigen-mediated viral DNA replication in human cells. |
| 17162659 | Bollag B | J Neurovirol | 2006 | JC virus T'135, T'136 and T'165 proteins interact with cellular p107 and p130 in vivo and influence viral transformation potential. |
| 12709866 | Frisque RJ | J Neurovirol | 2003 | T' proteins influence JC virus biology. |
| 18812503 | Shuda M | Proc Natl Acad Sci U S A | 2008 | T antigen mutations are a human tumor-specific signature for Merkel cell polyomavirus. |
| 23514892 | Cheng J | J Virol | 2013 | Merkel cell polyomavirus large T antigen has growth-promoting and inhibitory activities. |
| 23847207 | Carter JJ | Proc Natl Acad Sci U S A | 2013 | Identification of an overprinting gene in Merkel cell polyomavirus provides evolutionary insight into the birth of viral genes. |
| 39141346 | Salisbury NJH | Proc Natl Acad Sci U S A | 2024 | Polyomavirus ALTOs, but not MTs, downregulate viral early gene expression by activating the NF-κB pathway. |
| 33999949 | Yang R | PLoS Pathog | 2021 | Characterization of ALTO-encoding circular RNAs expressed by Merkel cell polyomavirus and trichodysplasia spinulosa polyomavirus. |
| 39074144 | Wang R | PLoS Pathog | 2024 | Merkel cell polyomavirus protein ALTO modulates TBK1 activity to support persistent infection. |
| 41277846 | Senay TE | J Virol | 2025 | A short intrinsically disordered domain of MCPyV ALTO regulates TBK1 signaling during MCPyV infection. |
| 38079542 | Peng WY | Proc Natl Acad Sci U S A | 2023 | Membrane-bound Merkel cell polyomavirus middle T protein constitutively activates PLCγ1 signaling through Src-family kinases. |
| 26218535 | Theiss JM | PLoS Pathog | 2015 | A Comprehensive Analysis of Replicating Merkel Cell Polyomavirus Genomes Delineates the Viral Transcription Program and Suggests a Role for mcv-miR-M1 in Episomal Persistence. |
| 23990782 | Schowalter RM | PLoS Pathog | 2013 | The Merkel cell polyomavirus minor capsid protein. |
| 26136575 | van der Meijden E | J Virol | 2015 | Characterization of T Antigens, Including Middle T and Alternative T, Expressed by the Human Polyomavirus Associated with Trichodysplasia Spinulosa. |
| 26519899 | Kazem S | Virology | 2016 | Limited variation during circulation of a polyomavirus in the human population involves the COCO-VA toggling site of Middle and Alternative T-antigen(s). |
| 6286820 | Treisman R | J Mol Appl Genet | 1981 | The structures of the spliced mRNAs encoding polyoma virus early region proteins. |
| 6265803 | Treisman R | Nature | 1981 | Transformation of rat cells by an altered polyoma virus genome expressing only the middle-T protein. |
| 6321148 | Nilsson SV | EMBO J | 1983 | T-antigen expression by polyoma mutants with modified RNA splicing. |
| 6328036 | Zhu ZY | J Virol | 1984 | Construction and functional characterization of polyomavirus genomes that separately encode the three early proteins. |
| 6243401 | Soeda E | Nature | 1980 | Coding potential and regulatory signals of the polyoma virus genome. |
| 6251237 | Soeda E | J Virol | 1980 | Polyoma virus DNA: complete nucleotide sequence of the gene which codes for polyoma virus capsid protein VP1 and overlaps the VP2/VP3 genes. |
| 2988942 | Delmas V | EMBO J | 1985 | A new member of the polyomavirus family: the hamster papovavirus. Complete nucleotide sequence and transformation properties. |
| 1279101 | Schuurman R | J Gen Virol | 1992 | Analysis of splice sites in the early region of bovine polyomavirus: evidence for a unique pattern of large T mRNA splicing. |
| 2167926 | Schuurman R | J Gen Virol | 1990 | The complete nucleotide sequence of bovine polyomavirus. |
| 6262654 | Jay G | Nature | 1981 | Identification of the SV40 agnogene product: a DNA binding protein. |
| 15573377 | Khalili K | J Cell Physiol | 2005 | The agnoprotein of polyomaviruses: a multifunctional auxiliary protein. |
| 22726243 | Gerits N | Virology | 2012 | Agnoprotein of mammalian polyomaviruses. |
| 17658947 | Daniels R | PLoS Pathog | 2007 | A very late viral protein triggers the lytic release of SV40. |
| 21738474 | Raghava S | PLoS Pathog | 2011 | The SV40 late protein VP4 is a viroporin that forms pores to disrupt membranes for viral release. |
| 23651212 | Raghava S | Biochemistry | 2013 | SV40 late protein VP4 forms toroidal pores to disrupt membranes for viral release. |
| 27630227 | Henriksen S | J Virol | 2016 | The Presumed Polyomavirus Viroporin VP4 of Simian Virus 40 or Human BK Polyomavirus Is Not Required for Viral Progeny Release. |
| 32188744 | Henriksen S | mSphere | 2020 | Does the Evidence Support the Existence of the Simian Polyomavirus SV40 Vp4 Viroporin? |
| 32188752 | Daniels R | mSphere | 2020 | In Support of Simian Polyomavirus 40 VP4 as a Later Expressed Viroporin. |
| 3031509 | Streuli CH | Nature | 1987 | Myristic acid is coupled to a structural protein of polyoma virus and SV40. |
| 2166822 | Krauzewicz N | J Virol | 1990 | Myristylated polyomavirus VP2: role in the life cycle of the virus. |
| 7844527 | Luo D | J Gen Virol | 1995 | Early and late pre-mRNA processing of budgerigar fledgling disease virus 1: identification of viral RNA 5' and 3' ends and internal splice junctions. |
| 11257197 | Johne R | J Gen Virol | 2001 | Avian polyomavirus agnoprotein 1a is incorporated into the virus particle as a fourth structural protein, VP4. |
| 10769059 | Johne R | J Gen Virol | 2000 | Agnoprotein 1a and agnoprotein 1b of avian polyomavirus are apoptotic inducers. |
| 10644834 | Liu Q | J Gen Virol | 2000 | Agnoprotein-1a of avian polyomavirus budgerigar fledgling disease virus: identification of phosphorylation sites and functional importance in the virus life-cycle. |
| 10595409 | Liu Q | Virus Genes | 1999 | Recombinant expression of late genes agno-2a and agno-2b of avian polyomavirus BFDV. |
| 19329136 | Li J | Virology | 2009 | Avian polyomavirus expression patterns of bicistronic late mRNAs. |
| 2838972 | Rott O | Virology | 1988 | The genome of budgerigar fledgling disease virus, an avian polyomavirus. |
| 12706079 | Johne R | Virology | 2003 | The genome of goose hemorrhagic polyomavirus, a new member of the proposed subgenus Avipolyomavirus. |
| 16537620 | Johne R | J Virol | 2006 | Characterization of two novel polyomaviruses of birds by using multiply primed rolling-circle amplification of their genomes. |
| 34545745 | Kaszab E | Avian Pathol | 2021 | Viral gene expression profile of goose haemorrhagic polyomavirus in susceptible primary cells. |
| 27093155 | Buck CB | PLoS Pathog | 2016 | The Ancient Evolutionary History of Polyomaviruses. |
| 26923930 | Polyomaviridae Study Group of the ICTV | Arch Virol | 2016 | A taxonomy update for the family Polyomaviridae. |
| 28640744 | Moens U | J Gen Virol | 2017 | ICTV Virus Taxonomy Profile: Polyomaviridae. |
| 31658738 | Ehlers B | Viruses | 2019 | Novel Polyomaviruses in Mammals from Multiple Orders and Reassessment of Polyomavirus Evolution and Taxonomy. |
| 35363834 | Nomburg J | PLoS Pathog | 2022 | Long-read sequencing reveals complex patterns of wraparound transcription in polyomaviruses. |
| 40788165 | Iida S | J Med Virol | 2025 | Identification of Novel Wraparound Transcripts in JC Polyomavirus. |
| 22740408 | Siebrasse EA | J Virol | 2012 | Identification of MW polyomavirus, a novel polyomavirus in human stool. |
| 16189011 | Cantalupo P | J Virol | 2005 | Complete nucleotide sequence of polyomavirus SA12. |

---

## 11. Gene symbols as used in the literature

Symbols below are the forms that appear in the PubMed-checked papers; deposit synonyms are
listed in `probes.json` under `names`.

`LT` / `LTAg` / `TAg` (large T antigen) · `sT` / `ST` / `STAg` / `tAg` (small t antigen) ·
`MT` / `MTAg` / `middle T` · `ALTO` (alternate large T open reading frame; also "alternative
T antigen") · `17kT` · `57kT` · `T'135`, `T'136`, `T'165` (collectively `T'`) · `truncTAg` ·
`superT` · `VP1`, `VP2`, `VP3`, `VP4` · `agnoprotein` (SV40 synonyms `lp-1`, `VCP`,
`agnogene product`) · avian `agno-1a` = `VP4`, `agno-1b` = `VP4Δ`, `agno-2a`, `agno-2b` ·
`ORF-X`.

---

## 12. What could NOT be resolved

1. **MCPyV 57kT donor/acceptor from the primary paper.** Shuda 2008 (PNAS) and Cheng 2013
   (JVI) are behind a captcha/paywall; Europe PMC's `fullTextXML` endpoint returned HTTP 500
   for every PMCID throughout this survey and the NCBI BioC OA service had no record for
   them. The junction carried (1622/2778) is **derived** from UniProt D6QWE7's
   `VAR_SEQ 333..717 Missing` and corroborated by Theiss 2015's observed acceptor a2778.
   ICTV's 532-aa figure disagrees and could not be reconciled.
2. **TSPyV MT, tiny T and 21kT junctions** (van der Meijden 2015). The paper states three
   donors and three acceptors but the coordinates are in inaccessible figures. Multiple
   GT/AG solutions exist at the published lengths (MT 332 aa, 21kT 184 aa), so none can be
   fixed. Not carried.
3. **Treisman 1981's own nucleotide numbers for MuPyV.** *J Mol Appl Genet* 1981 is not
   online. The J02288 joins are carried because they reproduce the two-donor/two-acceptor
   topology stated in the abstract, pass every sequence test, and give the published 785 /
   421 / 195 aa.
4. **superT coordinates** (Nomburg 2022, supplementary tables S1/S2). Not needed — superT
   is unmodellable regardless (§4.8).
5. **Whether the Epsilonpolyomavirus agnoprotein (118 aa in NC_001442) is expressed.**
   Schuurman 1990's full text was not retrievable; no protein-level paper found.
6. **Whether GHPV/crow/finch ORF-X makes a protein.** Only mRNA has been measured
   (PMID 34545745). Carried with that limit stated.
7. **Zetapolyomavirus (dolphin, NC_025899)** is deposited as "partial sequence" and was not
   used as an anchor for anything.
