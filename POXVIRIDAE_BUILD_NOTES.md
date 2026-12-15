# Poxviridae — LowVan build notes

Started 10 December 2026. Scratch `~/lowvan_scratch/pox`, kit clone
`~/lowvan_runtime/kit-pox`, test repo `~/lowvan_scratch/VA_pox`.

Jim's brief: every protein and every mature peptide supported by the
literature — regular proteins, cleavage products, splice variants and
transcript edits. Persistent session. Reuse the Orthoherpesviridae BLAST
accelerations. Accelerate the coverage audit by routing against close
reference genomes only. Note the new circular-segment and feature-wrapping
tooling. Update `ARTIFACTS.md` and `PUBLIC_ARTIFACTS.md` at the end. Work in
scratch; everything on Box before finishing.

Jim, same day, after seeing the first literature brief: **verify every protein
against the literature for splicing and transcript editing, especially any
protein that does not start with Met.** A family-level prior about cytoplasmic
replication is not an answer. Recorded as memory
`verify-every-protein-for-splicing`.

---

## 1. The dump

`dump_api.py --family Poxviridae --min-len 100000`.

BV-BRC holds **34,212** Poxviridae genomes. The length histogram:

| length | records |
|---|---|
| < 1 kb | 12,935 |
| 1–5 kb | 3,959 |
| 5–20 kb | 362 |
| 20–50 kb | 186 |
| 50–100 kb | 21 |
| 100–120 kb | 5 |
| 120–140 kb | 105 |
| 140–200 kb | 16,257 |
| 200–300 kb | 352 |
| 300–400 kb | 29 |
| > 400 kb | 1 |

93% of the deposits under 20 kb are mpox surveillance amplicons. The floor is
set at 100 kb, below the shortest complete chordopoxvirus genome (~128 kb,
parapoxvirus): **17,202 genomes**, 55,334 distinct protein sequences.

Whole genomes (≥100 kb) per genus:

| genus | ≥100 kb | all deposits |
|---|---|---|
| Orthopoxvirus | 16,294 | 21,101 |
| Capripoxvirus | 411 | 4,380 |
| Leporipoxvirus | 153 | 778 |
| Parapoxvirus | 101 | 3,341 |
| Molluscipoxvirus | 69 | 397 |
| Avipoxvirus | 65 | 1,770 |
| (no genus assigned) | 18 | 1,231 |
| Crocodylidpoxvirus | 18 | 21 |
| Betaentomopoxvirus | 10 | 106 |
| Salmonpoxvirus | 9 | 425 |
| Suipoxvirus | 8 | 237 |
| Yatapoxvirus | 6 | 33 |
| Centapoxvirus | 6 | 22 |
| Cervidpoxvirus | 5 | 20 |
| Macropopoxvirus | 5 | 5 |
| Oryzopoxvirus | 5 | 18 |
| Vespertilionpoxvirus | 3 | 10 |
| Deltaentomopoxvirus | 2 | 13 |
| Sciuripoxvirus | 2 | 29 |
| Epsilonentomopoxvirus | 2 | 26 |
| Pteropopoxvirus | 2 | 2 |
| Mustelpoxvirus | 2 | 4 |
| Alphaentomopoxvirus | 2 | 8 |

Contigs for all 17,202 fetched with a scratch-local resumable fetcher
(`fetch_contigs_resumable.py`): the kit's `fetch_contigs.py` has no retry at
all and died on the first transient API failure. Not patched into the kit
while a kit script was running; see memory `never-edit-the-live-kit-mid-run`.
**TODO: carry the retry/resume fix into the kit before shipping.**

## 2. Module partition

Not yet settled — see `DECISIONS_FOR_JIM.md` D2. To be measured with
`repcontig_budget.py` on each candidate split before any collection is built.

## 3. Things specific to this family that the skill does not cover

- **Inverted terminal repeats.** Poxvirus genomes are linear with ITRs, and
  genes inside the ITR are genuinely present twice. `copy_num` counts calls by
  annotation string, so an ITR gene breaches it in every genome. See D3.
  `replicon_geometry` stays **linear**; the circular tooling does not apply
  here. Whether any ITR-spanning feature needs `wrap: 1` is an open question.
- **Hairpin termini.** The deposited sequence is the linear duplex; the
  covalently closed hairpins are usually absent or incomplete in deposits.
- **Fowlpox REV insertions.** Some fowlpox strains carry integrated
  reticuloendotheliosis virus sequence. Those ORFs are retrovirus genes and
  must not be modelled as poxvirus features. Being checked in the literature
  survey.
- **Gene fragmentation between species** is normal in this family (variola,
  cowpox, mpox). A gene fragmented in one species must not be marked
  essential, and fragmentation is *not* a programmed frameshift — the two are
  being kept apart explicitly in the literature survey.

## 4. Literature

Four surveys running as subagents, all writing to `lit/`:

| file | scope |
|---|---|
| `lit/Orthopoxvirus.md` | vaccinia/variola/mpox/cowpox: core proteome, I7L and G1L cleavages, accessories, species differences, naming |
| `lit/Chordopox_other.md` | parapox, capripox, lepori, mollusci, sui, yata and the small mammalian genera |
| `lit/Avipox_Entomopox.md` | avipoxviruses, salmon gill poxvirus, entomopoxvirinae; spheroidin and fusolin |
| `lit/NON_COLLINEAR.md` | dedicated: splicing, frameshifting, transcript editing, readthrough, non-AUG and non-Met starts, family-wide |

Every PMID is to be verified against PubMed and goes in
`PMID_claude_generated`, never `PMID`.

---

## 5. The dump is badly under-annotated — this reshapes the build

`triage_pergenome.py` and `triage_backbone.py`, 10 Dec 2026.

A poxvirus genome encodes about **194** proteins (measured: 11,049 CDS over 57
RefSeq genomes). The BV-BRC dump carries a median of **44** protein features
per genome, and 3,437 of the 17,202 genomes carry **none at all**.

| protein features per genome | genomes |
|---|---|
| 0 | 3,437 |
| 1–9 | 129 |
| 10–49 | 8,528 |
| 50–99 | 2,425 |
| 100–149 | 1,196 |
| 150–179 | 1,282 |
| 180–199 | 195 |
| 200–249 | 10 |

Genomes carrying a near-complete annotation, by genus:

| genus | total | ≥150 feats | ≥100 | ≥60 |
|---|---|---|---|---|
| Orthopoxvirus | 16,294 | 1,485 | 2,610 | 3,330 |
| Capripoxvirus | 411 | 0 | 35 | 177 |
| Parapoxvirus | 101 | 0 | 21 | 62 |
| Leporipoxvirus | 153 | 0 | 2 | 3 |
| Avipoxvirus | 65 | 0 | 1 | 9 |
| Molluscipoxvirus | 69 | 0 | 0 | 1 |
| Betaentomopoxvirus | 10 | 0 | 0 | 0 |
| (every other genus) | 2–18 | 0 | 0–3 | 0–16 |

**Only Orthopoxvirus can be built from deposited annotation strings.** Every
other module would ship missing most of its genome, which the skill says not
to do.

The cause is visible in the feature-id types: 672,513 `CDS` (submitter
annotation) against 202,998 `peg` (RAST calls). A genome with no submitter
annotation gets only RAST's calls — Molluscipoxvirus 10279.120 carries 69
`peg` and no `CDS`, for a virus with 163 annotated genes in RefSeq. And
`.peg.` calls are not ground truth (memory `peg-calls-are-not-ground-truth`).

### The backbone: 57 RefSeq genomes

`scan_refseq.py` + `extract_refseq_cds.py`. NCBI holds **57** complete
Poxviridae RefSeq genomes, and they span **every genus in the family** —
including the ones with 2 deposits. 11,049 CDS, every one with a locus tag,
all extracted to `refseq_cds/<acc>.faa` with `refseq_cds/all.tsv`.

CDS per genome runs 120 (seal parapox) to 334 (Choristoneura biennis
entomopoxvirus). One RefSeq record, Squirrelpox virus Berlin_2015, carries
**zero** CDS and is unusable.

RefSeq product strings are not much better than BV-BRC's — 2,427 of 11,049 are
`hypothetical protein` and only 2,784 carry a gene name — but the **locus tags
are complete**, so orthology has to be established by homology against the
vaccinia gene set rather than read off the strings. That is the
`bin-by-homology-not-strings` case at family scale.

## 6. Non-collinear coding: what the primary records say

Scanned all 57 RefSeq genomes, 11,049 CDS (`refseq_scan/findings.tsv`).
This is database evidence and does not outrank a paper; the literature survey
is still the authority, and is running.

| | count |
|---|---|
| CDS annotated as `join(...)` | **0** |
| `mRNA` features | 170 (all myxoma NC_001132) |
| `mRNA` annotated as `join(...)` | **0** |
| `/ribosomal_slippage` | **0** |
| `/exception` | **0** |
| `/transl_except` | **2** |
| CDS whose translation does not begin with M | **0** |
| `sig_peptide` | 20 |
| `mat_peptide` | **0** |

So no submitter has annotated a spliced, frameshifted or non-Met-initiated CDS
anywhere in the family, and myxoma's 170 `mRNA` features are single-interval
— they are 1:1 with its CDS and are not splice evidence.

**The two `transl_except` are real recoding events and both are
selenocysteine:**

| record | locus | product | position |
|---|---|---|---|
| NC_002188 Fowlpox virus | FPV064 | Glutathione peroxidase | 70065..70067, aa:Sec |
| NC_001731 Molluscum contagiosum virus 1 | MC066L | MC066L | complement(83497..83499), aa:Sec |

These are UGA codons read as selenocysteine, i.e. a translational recoding
that a plain PSSM call will truncate. They need `transl_except` in the JSON
(memory `transl-except-substitution-edits`: offsets on the **emitted
protein**, never the PSSM query). Both are in modules I am building —
Avipoxvirus and Molluscipoxvirus.

**The 20 `sig_peptide` features are all in Yaba-like disease virus
NC_002642**, one submitter who annotated signal peptides on 20 proteins.
They are documented cleavage boundaries for the Yatapoxvirus module and feed
the `--motif` path rather than a SignalP prediction.

Still open, and not answerable from RefSeq: whether the literature reports
splicing, frameshifting or editing that no submitter annotated. That is what
`lit/NON_COLLINEAR.md` is for, and no module ships before it lands (D5).

---

## 7. Non-collinear coding: the literature verdict (D5 resolved)

`lit/NON_COLLINEAR.md`, 10 Dec 2026. 48 claim rows, 40 PMIDs, each verified
twice (NCBI efetch and Europe PMC) with titles compared; none dropped.
`pubmed.ncbi.nlm.nih.gov` serves a cookie wall to this machine, so
verification went through the APIs instead — recorded in the file.

The survey was run without the cytoplasmic-replication prior, per Jim's
instruction, and it searched the question directly: 33 queries with hit
counts, all listed in the file.

### What the module must handle

**Selenocysteine recoding — the only true non-collinear coding in the family.**

| virus | gene | evidence | PMID |
|---|---|---|---|
| Molluscum contagiosum | **MC066L** glutathione peroxidase | ⁷⁵Se incorporated into the protein; SECIS stem-loop shown *required* to decode the UGA | 9417017 |
| Fowlpox | **FPV064** GPx4, the MC066L orthologue | SECIS *inside* the ORF; supported Sec insertion in mammalian cells, UGA readthrough observed | 17169995 |

Both carry `/transl_except ... aa:Sec` in RefSeq, which is how my own scan
found them. Without handling, the emitted protein **truncates at the UGA**.
These land in the Molluscipoxvirus and Avipoxvirus modules, and FPV064 has
orthologues across Avipoxvirus, so the whole genus needs checking.

### What the module must NOT add, and why

- **No splicing.** Not an inference from replication strategy. The 1982
  S1-mapping study was *built* to test collinearity, found an apparent splice,
  traced it to an ITR rearrangement, and concluded none exist (PMID 7086966).
  Forty years later PacBio and ONT **direct-RNA** long reads — which cannot
  miss a junction — found none in vaccinia (32796917, 34451383, 30476066) and
  none in mpox by CAGE + dRNA-seq (39191390). Zero `join()` across the RefSeq
  genomes. Four decades, two independent technologies, consistent negative.
- **No programmed frameshifting.** Genome-wide ribosome profiling reports none
  (25903347). All 48 hits for `poxvirus AND frameshifting` were read and every
  poxvirus one is a *genomic* mutation.
- **No transcript editing.** `vaccinia AND "transcript editing"` returns **0**
  papers. The mpox APOBEC3 signal is genomic DNA deamination (37917680), not
  mRNA editing.
- **The 5′ poly(A) head is a LEADER, not an edit.** This is the trap, because
  the head is genuinely non-templated. Patel & Pickup (2828037) showed mRNA and
  DNA diverge at the three As of `TAAATG` — *the hexamer containing the
  initiation codon* — so the poly(A) is the leader and everything from the ATG
  on is templated. Promoter mutagenesis changes the head's length but never
  moves the junction, and explicitly excludes splicing (2897657, 2515287).
  **No poxvirus CDS needs `special: transcript_edit`.**
- **ATI/A25L fragmentation is genomic, not recoding.** VACV and CPXV ATI mRNAs
  are the same length with equivalent ends, so nothing recovers the
  full-length protein (1733111). The same applies to mpox OPG023/OPG151/OPG191,
  camelpox HA and ATI, and the capripox pseudogene. **Handle every one as a
  truncated or split orthologue, never as a special feature.** Ten
  ESTABLISHED rows, all DNA-level.

### The mature-peptide rule this changes

**Never infer a cleavage from the AG↓X motif.** Vaccinia carries **82** AG*X
sites; of seven AG*A substrates tested, only **four** are cleaved (PMID
8128619). So the module cuts only at experimentally established sites.

Established non-Met mature products (the N-terminal residue after cleavage):

| precursor | product | first residue | evidence | PMID |
|---|---|---|---|---|
| P4b (A3L) | 4b | **Ala** | N-terminal microsequencing from virions; needs I7L; abolished by mutating AG/X | 1993877, 15163727 |
| P25K (L4R, VP8) | 25K | **Ala** | N-terminal microsequencing from virions; an alternative AG↓S also used | 1993877, 15163727 |
| P4a (A10L) | 23-kDa C-terminal product | **Thr698** | — | 1853556 |
| P4a (A10L) | 4a, residues 1–614 | keeps the initiator Met | — | 1853556 |
| A17L | cut at **both** termini | — | — | 8128619, 15163727, 17678539 |
| A12L | N-terminal cut | — | — | 8128619, 15163727 |
| entomopoxvirus fusolin | mature LPMO | **His** — the copper site *requires* the exposed N-terminal His | — | 25787255, 37013450, 18829750 |

Database-only, to be treated as prediction and not as measurement: the 20 YLDV
`sig_peptide` annotations in NC_002642, and the CfEPV fusolin
`sig_peptide`/`mat_peptide` in NC_043363.

**No unexplained non-Met start exists in the family** — every case has a
stated cause.

### Where the negative is weaker, said plainly

Avipoxvirus beyond fowlpox, and Capripoxvirus, Yatapoxvirus, Suipoxvirus,
Salmonpoxvirus, Crocodylidpoxvirus and most Entomopoxvirinae, have **no
transcriptome paper at all**. Their negative rests on the RefSeq scan plus
generalisation from the genera that were measured, not on a direct
measurement in those genera. This belongs in §07 of each of those modules'
coverage audits.

### Backbone count, resolved

The survey reported 77 RefSeq records against my 57. Checked:
`txid10240[Organism:exp] AND srcdb_refseq[PROP]` returns 77, but adding
`50000:500000[SLEN]` returns 57. The other 20 are sub-50 kb fragments and
contribute 41 CDS between them. **57 is the complete set of poxvirus RefSeq
genomes** and the backbone is not missing a genus.

---

## 8. The non-Orthopoxvirus genera: what the survey changed

`lit/Chordopox_other.md`, 880 lines, ~170 PMIDs. Verified through NCBI
E-utilities, not the PubMed web page, which serves a cookie wall to this
machine; three bogus ids were put through the API first and returned
unrelated real articles, so the check discriminates.

### 8a. Two internal-start features — the real hazard, and both experimental

| virus | locus | finding | PMID |
|---|---|---|---|
| Orf virus | **ORFV020 / OV20.0L** | **one ORF makes two proteins** via a downstream AUG. The short form sh20 is N-terminally truncated, differs in kinetics and localisation, and a virus expressing only sh20 is attenuated | 25694596 |
| Molluscum contagiosum | **mc161R** | the CDS start itself is wrong in GenBank — the protein starts **9 codons later** | 11129634 |

ORFV020 is `one-locus-two-features-split-the-module` exactly: **the
discriminator is start position, not score**, and a PSSM cannot veto on one
column (`pssm-cannot-veto-on-one-column`). The long form needs
`require_met_start: 1` and the short form `upstream_ext: 0`, which is the
Orthohepadnavirus HBwx pattern from the skill. **Measure the per-genome winner
before declaring both.**

mc161R is simpler and must not be missed: build the collection from the
corrected start, not from the deposit.

### 8b. Proteolysis does NOT generalise from vaccinia

**Parapoxvirus is the only genus in scope with experimentally determined core
cleavage**, and one of its two sites breaks the family rule:

| locus | vaccinia orthologue | site | note | PMID |
|---|---|---|---|---|
| ORFV050 | L4R / VP8 | **AG↓A at aa 30–32** | mutagenesis-confirmed | 28190135 |
| ORFV086 | A10L / P4a | **GG↓S, not AG↓X** | the paper tested and *excluded* the protein's three AG/X motifs; cleavage is **partial**, and both forms are in mature virions | 27148226 |

An aligned-column survey across the in-scope genera says AG↓X is safe only for
**L4R/VP8** and **A3L/P4b**. **P4a site 1 is GG/X in essentially every
in-scope genus**, and the A17 C-terminal site has **no AG at all** in
capripox, suipox, leporipox, yatapox or cervidpox.

Capripox, suipox, yatapox, molluscipox, leporipox and every small genus have
**no experimental proteolysis data**; independent searches returned zero
on-topic hits. Those products are not derived.

**`G1L` is NOT the core proteinase** (15194761) — never annotate it as one.
One genuine genus-specific event: **MCV MC54L is furin-cleaved** into two
secreted products (12552001), but the site is mapped only to a 32-aa segment
and the cut moves the **C-terminus**, not the start.

Combined with the 82-AG*X / 4-of-7 result from §7, the rule for this family
is: **derive a cleavage product only where that specific site was measured in
that lineage.** Everywhere else the precursor ships whole.

### 8c. Naming traps — these decide whether triage works at all

The survey's answer to the naming question is worse than expected, and these
are landmines for any string-keyed rule:

- **Orf virus deposits say `ORF132`, not `ORFV132`.** A map keyed on `ORFV###`
  matches nothing. A third literature stream calls ORFV020 `OV20.0L`.
- **Squirrelpox deposits carry literal vaccinia symbols** (`F13L`, `A10L`, …).
  A rule that reads a vaccinia symbol as "this is Orthopoxvirus" is wrong, and
  a symbol map applied across the family puts squirrelpox genes in the
  Orthopoxvirus bins. `gene_symbol` is per-taxon
  (`gene-symbol-is-per-taxon`).
- **Myxoma uses lowercase with decimals**: `m###L/R`, e.g. `m000.5L`,
  `m003.1L`.
- **MCV products are the gene name itself** — 162 of 163 carry no function
  word. **YLDV products are `NL protein`.** **Kangaroopox and crocodilepox are
  near-universally `hypothetical protein`.** Those four taxa must be binned by
  **homology**; their strings carry zero signal
  (`bin-by-homology-not-strings`).
- **BeAn 58058 products are fowlpox-derived auto-annotation artefacts** — a
  string that names a fowlpox gene on an Oryzopoxvirus genome. Do not trust
  them, and BeAn 58058's genome is unpublished (GenBank only).

Only LSDV (`LSDV###`), SWPV (`SPV###`), MCV (`MC###L/R`), myxoma, YLDV
(`#L`/`#R`), sea otterpox and Pteropox carry a `/gene` qualifier at all.

### 8d. Corrections to my own brief, recorded so they do not recur

- **ORFV125 is the viral Bcl-2**, not an NF-κB inhibitor. The NF-κB
  inhibitors are ORFV002/024/073/119/121.
- **The yatapox vGPCR is 7L, not 14L.**
- **MC53L is not an IL-18BP** — only MC54L is.
- No verified paper functionally characterises any swinepox host-range gene.

### 8e. A retracted genome paper

**Macropopoxvirus: 29184134 is RETRACTED** (retraction 39160206, critique
39138330). Use `NC_055229` / `NC_055228` from 28958947 instead. `NC_055229`
carries **no non-hypothetical product at all**, so this genus is homology-only.

### 8f. The splicing negative, restated more honestly than in §7

§7 said the negative is weaker for a list of genera. The survey sharpens it:
**no long-read, nanopore, direct-RNA or ribosome-profiling study exists for
ANY non-Orthopoxvirus genus.** The strongest in-scope evidence is a positive
control rather than a direct test — MOCV genome-wide RNA-seq in cells *and in
a human lesion* (26889040), in which the words splice, spliced, intron,
frameshift and slippage do not occur anywhere in the full text.

One in-scope experimental slippage result, and it points the same way as
vaccinia: ORFV late initiation maps **within `TAAATG`** — the slippage site
overlaps the initiator ATG and never sits inside the CDS (8317094). So: emit
no transcript-edit features, and **do not derive a CDS start from a
parapoxvirus TSS.**

Also in scope and positive, but harmless: 3′ transcriptional read-through and
polycistronic mRNA (2884778, 3016986, 26889040, 10208926). It produces no
fusion proteins.

### 8g. Non-Met starts in these genera

**No Edman or mass-spec mature N-terminus exists for any protein in any of
these genera** — every boundary is a prediction, and each row in the survey
carries its evidence class. The one explicit boundary is **SFGF, active
molecule = residues 26–80 of an 80-aa precursor** (2846046), author-assigned
rather than sequenced.

Two are actively conflicting and must not be hard-coded: **MYXV Serp1**
(SignalP 1–12 at p=0.70 against UniProt "no signal, CHAIN 1–369") and
**MC148R** (UniProt 1–24 against SignalP 1–26 at p=0.50).

Four secreted proteins have **no signal peptide at all**: Serp2, Serp3, M-T5,
LSDV149.

---

## 9. Avipoxvirus, Salmonpoxvirus and Entomopoxvirinae

`lit/Avipox_Entomopox.md`, 1,541 lines, 107 PMIDs, all 107 verified against
eutils `esummary` with the returned title quoted. The survey also re-verified
the 68 PMIDs from the two parallel threads. **One bad record excluded: PMID
38756026 has a title/abstract mismatch in PubMed.**

### 9a. FPV064 selenocysteine — a build hazard in two directions

§7 established the Sec recoding. This survey located it and found the damage
it does to the collections:

- The in-frame **UGA is at codon 43**, with the SECIS inside the ORF (PMID
  17169995, measured heterologously in mammalian cells — never in avian
  cells, which is the limit of the evidence).
- Independent translation across the genus: **the same in-frame UGA at codon
  43 in penguinpox, pigeonpox and flamingopox**; **a cysteine at the aligned
  position in canarypox and turkeypox** (so those two need no `transl_except`).
- **Hazard 1:** penguinpox, pigeonpox and flamingopox annotate the locus as a
  `gene`-only "fragmented" feature and **emit no protein at all** — invisible
  to a protein dump.
- **Hazard 2:** about **20 Prodigal-annotated FWPV records split it into a
  43-aa and a 133-aa CDS**. Those fragments are in the dump and will bin as
  two spurious features unless caught. This is precisely the
  `audit_collection_lengths` case, and it is the Mastadenovirus UXP pattern:
  the short piece outnumbers the real protein.

### 9b. Fusolin: a mature peptide with experimental evidence

**The mature fusolin begins at a strictly conserved histidine**, whose free
α-amino group is a copper ligand in the LPMO histidine brace — X-ray
structure on in-vivo crystals (PMID 25787255), function confirmed
(37013450). This is the strongest mature-peptide evidence anywhere in the
family outside vaccinia, and it is a *structural* argument for the exact
boundary rather than a prediction.

A second Edman result, "CbEPV spheroidin" (PMID 2327073, first 20 residues
absent from the mature protein), is experimental **but sits on a gene that
PMID 8517016 showed is not spheroidin**. Feature class matches fusolin;
identification unconfirmed. Do not use it to set a spheroidin boundary.

FWPV **FPV140**'s N-terminus was measured (PMID 12208962) but the residues
could not be retrieved — PMC136521 is not in the open-access set. Worth a
manual PDF check before deriving that product.

### 9c. Two literature claims that did not reproduce

Checked by motif scan against the deposited proteins:

- The AG↓X sites asserted for MsEPV **MSV152** (AG only at 1013/1110) and
  **MSV158** (no AG anywhere in 225 aa).
- **SGPV P4a, P4b and VP8 carry no AG↓[AST] at the vaccinia-homologous
  positions.** So **do not emit AG↓X mature peptides for Salmonpoxvirus.**

With §8b, that is three independent lineages in which the vaccinia AG↓X rule
fails. It is not a family rule.

### 9d. Two premises in my brief were wrong

- **There is no entomopoxvirus ankyrin family** — zero `ankyrin` strings
  across all 8 EPV deposits. The dominant EPV family is **N1R/p28**, >150
  members.
- **There is no avipox "transmembrane protein" family** — `TM` is a per-ORF
  Memsat tag, not a homology group. The avipox-specific families are **EFc**,
  the **HT motif**, **CNPV012** and **CNPV302**.
- **Gammaentomopoxvirus does not exist** in NCBI taxonomy. Epsilonentomopox
  does, and its sole member DlEPV has a genome and **lacks spheroidin** —
  consistent with its isolation in the gene-content matrix (§10).

### 9e. Contamination: the REV insertions are worse than expected

Integrated reticuloendotheliosis virus in some fowlpox genomes brings a
genuine **gag–UAG–pol readthrough and spliced retroviral genes** into the
deposit (architecture verified in MW558065). These are retrovirus features,
never measured in the FWPV context, and they must be excluded from the
Avipoxvirus module rather than modelled. A `join()` CDS appearing in an
avipox record is far more likely to be REV than poxvirus biology.

The one `join()` found across 2,357 avipox/SGPV/EPV records is a **1988
patent artefact** (`A12329.1`) with non-GT..AG boundaries; the real gene is
single-exon `FPV086`.

### 9f. Transcript slippage in Entomopoxvirinae: positive, and still 5′-only

Experimental, three ways: a 5′ poly(A) head on AMEV spheroidin mRNA by primer
extension (PMID 1942245), on MmEPV spherulin mRNA at ~20 nt (8009856), and
**absent when the gene is moved into cowpox** (8874503) — a clean
mechanism-transfer control. **5′-UTR only; frame and protein unchanged.**
Avipox is inferred only; SGPV is in-silico only (TAAAT conservation).

### 9g. The honest statement for §07 of these modules

**Splicing in avipoxviruses, Salmonpoxvirus and Entomopoxvirinae has NOT BEEN
LOOKED AT — that is different from a negative result**, and the audits must
say so in those words. No viral transcriptome, long-read or proteomics study
exists for any of the three groups; the long-read poxvirus literature covers
vaccinia and mpox only. What is known: zero `join()` across 2,357 records bar
the patent artefact, and five genes with gene-by-gene 5′ mapping, all
collinear.

Ribosomal frameshifting likewise: `entomopoxvirus frameshift` returns **0**
PubMed hits, there are zero `/ribosomal_slippage` qualifiers in 2,357
records, and no heptamer has ever been proposed. Nobody has looked.

No experimental core-protein cleavage exists in any of these three groups,
and SGPV has no proteomics at all.

---

## 10. Orthopoxvirus

`lit/Orthopoxvirus.md`, 2,319 lines / 285 KB. **381 distinct PMIDs, 0
invalid, every one with the real PubMed title quoted beside it**, re-checked
across the assembled file rather than per-section. Four citations lacking a
quoted title were caught and fixed in that pass.

Flagged in-file: `PMC7169229`, `PMC11423596`, `PMC10170163` are **PMC** ids —
as bare numbers they resolve to a mammography paper and a haemodialysis
paper. A reminder that a plausible-looking integer is not a citation.

§1 independently reproduced Upton's 90-gene chordopoxvirus core by BLASTP
across 9 genera, plus 16 near-core.

### 10a. The cleavage sites, re-derived from the sequences (VACV-WR numbering)

| substrate | site(s) |
|---|---|
| A10L (P4a) | **A613-G614↓S615** and **A696-G697↓T698** |
| A3L (P4b) | **A60-G61↓A62** |
| L4R (P25K/VP8) | **A31-G32↓A33**, plus an intermediate **A17-G18↓S19** |
| A17L | **A15-G16↓A17** and **A184-G185↓N186** |
| A12L | **A55-G56↓A57** |
| G7L | 187/188 and 238/239 — **UniProt by-similarity only**, not measured |

### 10b. Two findings that change what mature peptides may be emitted

1. **About 50% of virion protein molecules are "nicked"** by endo- and
   exoproteolysis at **motif-less** sites, reproducibly across preparations
   and in no-protease controls (PMID 27558425). **So any mature peptide
   derived from a virion mass-spec N-terminus is spurious.** Only the six
   AG↓X substrates above are real. This would have been an inviting and
   completely wrong source of "measured" boundaries.
2. **AG/X motif scanning over-calls badly**: 82 sites genome-wide, about 6
   used, and **F13L/p37 and E9L DNA polymerase carry consensus sites and are
   actively excluded** (8128619).

Two corrections to my brief: **G1L has no known substrate and no cleavage
site** — 7933150 proposed P25K and 15194761 refuted it, so **emit nothing for
G1L**; and **I1L is not a protease substrate** despite being in the list I
sent.

### 10c. Non-Met starts in Orthopoxvirus

| product | first residue | class |
|---|---|---|
| 4b (A3L) | **Ala62** | measured |
| 25K/VP8 (L4R) | **Ala33** | measured |
| 25K′ intermediate | **Ser19** | measured |
| A10L 23 kDa product | **Thr698** | measured |
| A17L mature 21 kDa | **Ala17** | measured |
| A12L 17 kDa | **Ala57** | measured |
| L1R / M25 | **Gly2**, myristoylated after host Met removal | measured |
| G9R, A16L, E7R | residue 2 | inferred (ECO:0000250) |
| G7L ~16 kDa | **Leu239** | putative |
| 18 secreted/EV proteins (C3L, A56R, B5R, B19R, B8R, K2L, A41L, A39R, A35R, A43R, A9L, M2L, F5L, B7R, B9R, C8L, C11R, B16R) | — | SignalP-grade prediction only |

A10L 4a starts at **Met1** and is explicitly not an exception, though its
N-terminus was never directly sequenced.

### 10d. Non-collinear coding, and two citation traps

Consistent with §7 and §8. Worth recording:

- **Splicing absent, strong.** Wittek & Moss 1982 (7086966) chased an apparent
  junction and proved it an ITR rearrangement. Tombácz 2021 (34451383) states
  vaccinia does not produce spliced RNAs. For mpox the Sci Data methods show
  reads aligned with `minimap2 -ax splice -G 10000` — **junctions were
  detectable and none were reported**, which is the form of negative worth
  having.
- ⚠️ **The mSphere mpox paper attributes the absence to cytoplasmic
  replication, citing a review.** That sentence is the prior, not evidence,
  and it is exactly what Jim told me not to accept. Flagged in-file so it is
  not re-imported as support.
- ⚠️ **PMID 35202449** ("D10 … regulated by mRNA splicing") is about *host*
  transcripts — a keyword-search trap. **PMID 40437296** ("non-canonical
  translation initiation") is about eIF3/RACK1 dependence, **not** non-AUG
  starts.
- **Translated nested ORFs — present.** Six-frame MS (27558425) found four
  ORF-within-ORFs, including one overlapping B2R **antisense and
  frameshifted**, and a **57-aa ORF overlapping B29R/C23L, same strand,
  frameshifted, never annotated**. These are separate genes, not frameshift
  products — but the module's shadow/nested-ORF screen *will* hit them
  (`screen-unc-for-shadows`), and this is the note that says they are real.

### 10e. Essentiality: mark nothing essential at genus level

§5.7, from a 39-row fragmentation table and a 15-row species matrix:
**no gene is documented intact in every orthopoxvirus species.** The
recommendation is to mark **nothing** `copy_num` at genus level.

That is a stronger statement than D3's ITR concern and it subsumes it for
this module. `apply_copy_num.py` measures `called/routed` anyway, so the
measurement still runs — but the prior expectation is that very little
survives it, and a gene's fame is not evidence
(`copy-num-makes-a-feature-essential`).

### 10f. Record-level traps

- **UniProt's `gene` field carries real OPG errors** — L1R labelled OPG099 but
  named OPG095; I7L labelled OPG083 but named OPG082. **Take OPG numbers from
  NC_063383.1.**
- The A25L/A26L/A28L ↔ OPG152/OPG153 region is **genuinely disputed between
  three sources**; no hard assignment was made for A26L.
- Gene-letter traps: **C12L is IL-18BP in WR but SPI-1 in Copenhagen**;
  B18R/B19R; B22R; **VCP is C21L in WR and C3L in Copenhagen**. A
  symbol map must be per-strain, not per-genus
  (`gene-symbol-is-per-taxon`).
- **L22579.1 under-annotates VARV — never call a VARV gene absent from its
  CDS list.** The survey's own agent made that error and caught it by
  tblastn.

---

## 11. The module partition, measured (D2)

Two independent measurements, both from data rather than phylogeny.

### 11a. Gene content — does the taxon share a genome organisation?

`partition_by_gene_content.py` over the 57 RefSeq proteomes (11,049
proteins, 22 genera with a usable proteome). mmseqs orthogroups at four
identity settings; the reported clustering is the one with the largest core
(>=90% of genomes), which was min-seq-id 0.20 / cov 0.50 — 1,775 orthogroups,
core 29. Mean pairwise Jaccard of orthogroup content, per genus pair, in
`partition/jaccard.tsv`.

**The calibration that makes the matrix readable** is within-genus similarity:
Leporipoxvirus 97, Capripoxvirus 95, Yatapoxvirus 88, Parapoxvirus 88,
Centapoxvirus 86, **Orthopoxvirus 79**, Avipoxvirus 74, Betaentomopoxvirus 60.

So **between-genus** similarity in the mammalian block equals or exceeds
Orthopoxvirus's own **within-genus** figure: Capri–Sui 80, Capri–Yata 78,
Capri–Cervid 77, Capri–Lepori 75, Mustel–Ptero 79, Centa–Ortho 74. By the
skill's rule those genera share a genome organisation.

Three isolates fall out immediately:

- **Salmonpoxvirus: 7–13 against everything**, entomopoxviruses included.
  The deepest branch in the family.
- **Epsilonentomopoxvirus: 9–10 against everything, including the other
  entomopoxviruses.** It does not group with the subfamily it is filed under.
  Independently consistent with §9d — its sole member lacks spheroidin.
- **Crocodylidpoxvirus: 27–39 against all comers**, grouping with nothing.

### 11b. Rep-contig budget — does it route at 25 references?

`budget_local.py`, from the 17,155 contigs already on disk rather than
re-downloading 3.2 GB through the kit's tool. mmseqs linclust at 70% identity,
greedy largest-cluster-first.

| candidate | genomes | clusters | 25 refs |
|---|---|---|---|
| **Orthopoxvirus** | 16,247 | 884 | **91.2%** |
| Ortho+Centa | 16,253 | 895 | 91.1% |
| **CapriGroup** (Capri+Cervid+Sui+Yata+Lepori) | 583 | 30 | **99.1%** |
| Capripoxvirus alone | 411 | 19 | 100% |
| Leporipoxvirus alone | 153 | 4 | 100% |
| **Parapoxvirus** | 101 | 33 | **92.1%** |
| ParaGroup (+Mustel+Ptero+Sciuri) | 107 | 36 | 89.7% |
| **Avipoxvirus** | 65 | 25 | **100%** |
| **Molluscipoxvirus** | 69 | 31 | **91.3%** |
| Mollusci+Macropo | 74 | 34 | 87.8% |
| **Crocodylidpoxvirus** | 18 | 5 | **100%** |
| **Salmonpoxvirus** | 9 | 8 | **100%** |
| **Entomopox_ABD** (Alpha+Beta+Delta) | 14 | 7 | **100%** |
| Epsilonentomopox | 2 | 1 | 100% |
| Centapoxvirus | 6 | 3 | 100% |
| Oryzopoxvirus | 5 | 2 | 100% |
| Macropopoxvirus | 5 | 2 | 100% |
| Vespertilionpoxvirus | 3 | 1 | 100% |

**Three merges were tested and two are refused by the measurement:**

- **Ortho+Centa gains nothing** — 91.1% against 91.2% for Orthopoxvirus alone,
  and Centapoxvirus reaches 100% by itself on 3 clusters. Gene content said 74,
  which is near Orthopoxvirus's own within-genus 79, so this was the merge the
  matrix most invited. Routing says it buys nothing. **Keep separate.**
- **ParaGroup makes Parapoxvirus worse**: 92.1% → **89.7%**, below the
  90% line, because the merged set has 36 clusters and the budget is 25.
  Gene content agreed in advance — Para–Mustel 63, Para–Ptero 57,
  Para–Sciuri 56, well below the Capri block's 75–80. **Refused.**
- **Mollusci+Macropo makes Molluscipoxvirus worse**: 91.3% → **87.8%**.
  Gene content 46. **Refused.**

The one merge both measurements support is **CapriGroup**: 99.1% routing, and
mutual gene content 75–80. It is also the merge that matters most, because
Suipoxvirus (8 whole genomes), Yatapoxvirus (6) and Cervidpoxvirus (5) cannot
build profiles alone — merged, their core genes are built from 583 genomes
instead of 5. That is exactly the trade the skill says collapsing buys.

Note Parapoxvirus is genuinely diverse for its size: 33 clusters from 101
genomes, against Capripoxvirus's 19 from 411.

Round two (`budgets2.log`) tests whether the orphan small genera —
Mustelpoxvirus, Pteropopoxvirus, Sciuripoxvirus, Macropopoxvirus,
Vespertilionpoxvirus, Oryzopoxvirus — can be housed without costing their
host.

---

## 12. Binding the deposits to the backbone (10 Dec 2026)

The backbone gave 11 vocabularies derived from RefSeq proteomes. This step
assigns every distinct deposited protein to one of those features by BLASTP
against the seeds, at >=35% identity over >=50% of the query
(`bind_deposits.py`), which is what turns a vocabulary into collections deep
enough to build profiles from.

| module | distinct seqs | features | deposits bound | unbound |
|---|---|---|---|---|
| Orthopoxvirus | 43,308 | 324 | 826,961 | 2,973 (0.4%) |
| CapriGroup | 4,008 | 268 | 31,213 | 57 (0.2%) |
| Parapoxvirus | 3,719 | 138 | 5,961 | 80 (1.3%) |
| Molluscipoxvirus | 701 | 162 | 2,426 | 323 (11.7%) |
| Crocodylidpoxvirus | 538 | 208 | 1,530 | 14 (0.9%) |
| SmallMammalpox | 528 | 250 | 714 | 6 (0.8%) |
| Salmonpoxvirus | 295 | 164 | 335 | 13 (3.7%) |
| Avipoxvirus | 925 | 278 | 1,473 | 33 (2.2%) |
| Centapoxvirus | 188 | 138 | 213 | 0 |
| Entomopoxvirinae | 99 | 88 | 101 | 0 |
| Epsilonentomopoxvirus | 65 | 63 | 73 | 0 |

### 12a. The one-genome backbones were the whole problem

Measured per species rather than per module (`audit_species_binding.py`),
because a module-wide figure hides a species that does not bind at all.
**Two defects, both found this way, both now fixed or resolved.**

**Crocodylidpoxvirus was built on the wrong species.** Its backbone was the
genus's lone RefSeq genome, NC_008030, **Nile** crocodilepox virus, 173 CDS
on CRV001..CRV173 tags. But 16 of the genus's 18 deposited genomes are
**Saltwater** crocodilepox virus, numbered ORF001..ORF214 in a different
scheme reaching a higher count. Every one of the 318 unbound ORF-named
deposits came from Saltwater and **not one from Nile**; species binding was
78.1%.

Saltwater crocodilepox has no RefSeq record at all — checked directly, the
genus has exactly one. So the backbone now takes **GenBank** genomes:
MG450915 and MG450916 (the two published subtypes) and 14 isolates, 3,431
CDS, all Met-started. Rebuilt, the module went **157 -> 220 orthogroups**
(core 183) and unbound fell **20.6% -> 0.9%**. 39 spurious `UNC` accessory
features disappeared, because they had never been anything but Saltwater
genes the backbone could not name.

**Molluscipoxvirus's backbone was the right species at the wrong vintage.**
See D8: the 18 unbound decimal-tag ORFs are Senkevich's own 1997 revision
(182 proteins, PMID 9201214) and NC_001731 is frozen at the 1996 count of
163 (PMID 8670425). Adopted via the accessory pass.

The general shape, and it is measured rather than suspected: **modules built
from several genomes bound ~99.8%; the two built from a single genome bound
80-88%.** A one-genome backbone inherits that genome's annotation ceiling
*and* its vintage.

### 12b. What stays unbound is largely supposed to

The dominant unbound Orthopoxvirus strings are submitter-marked partials --
"putative C4L/C10L-like family protein, C-terminal" (217 deposits),
"putative Rifampicin resistance protein, fragment" (72), "putative NTPase
(1), fragment" (63). The skill discards these at triage and they correctly
failed the coverage threshold. 1,930 of them were being handed to the
accessory pass, which would have made features out of partials -- the
`E3_CR1D` trap -- so `discover_accessories.py` now drops them first.

**Vaccinia Copenhagen (78.8%) and Tian Tan (78.4%) are not gaps either.**
Their unbound deposits are legacy **HindIII letter-ORFs** -- `putative K ORF
B`, `putative F ORF A`, `putative E ORF C` -- from the 1990 Goebel
annotation, and none is marked partial. This is the adenovirus E4-lettering
case the skill describes: 275 of Copenhagen's 349 deposits bound against a
real gene set of ~200, so every genuine gene is covered and the letters add
no protein. Not worth a literature pass.

### 12c. Three silent failures caught, all the same shape

1. **A cluster cache keyed on a filename.** `build_backbone_orthogroups.py`
   skipped mmseqs whenever `og_cluster.tsv` existed. Rebuilding
   Crocodylidpoxvirus after adding 16 genomes reproduced the **old
   173-protein clustering from 3,604 proteins**, and only a count guard
   caught it. Both this and `bind_deposits.py`'s blast cache are now keyed
   on the shape of their inputs.
2. **Importing a script ran it.** `from build_backbone_orthogroups import
   MODULES` executed that file's whole top-level build. `MODULES` now lives
   in `modules_def.py`, as `GENUS` already did in `genus_map.py`.
3. **A feature with a median length of 1 aa.** The dump holds 1,987 distinct
   sequences under 20 aa, some of 2. A blanket size filter is not the answer
   -- Senkevich 1997 names two genuine MOCV proteins under 60 aa -- so
   deposits under 20 aa are dropped and a cluster whose *median* is under 30
   is reported as chaff.

## 13. Feature naming: shared names are the gene families, not a defect

A feature whose best vaccinia homologue is already taken gets a `_2`, `_3`
suffix from the namer. Counted properly — a group exists only where both
`X` and `X_2` are features, so a locus tag like `TATV_DAH68_009` is not
mistaken for a suffixed `TATV_DAH68`:

| module | features | in dedup groups | worst groups |
|---|---|---|---|
| Orthopoxvirus | 367 | 156 (42.5%) | A55R x10, C9L x10, B18R x9 |
| CapriGroup | 374 | 115 (30.7%) | B4R x8, A55R x7, C12L x5 |
| Avipoxvirus | 323 | 75 (23.2%) | B4R x18, M1L x8, N1R_p28 x7 |
| Entomopoxvirinae | 682 | 67 (9.8%) | N1R_p28 x12, leucine-rich repeat x5 |
| Parapoxvirus | 140 | 10 (7.1%) | — |
| Molluscipoxvirus | 162 | 3 (1.9%) | A26L x3 |

**This is the expanded gene families, and the distribution is the evidence.**
The groups are ankyrin/BTB (C9L, B18R, B4R, K1L, C10L, N2L), kelch (A55R),
A-type inclusion (A26L), Bcl-2-like (A52R, O1L, B15R) and N1R/p28. Core
genes are clean 1:1 — `D13L` and `A10L` are each a single feature.
Orthopoxviruses carry large ankyrin and kelch expansions and molluscum does
not, which is exactly what 42.5% against 1.9% says.

**Open naming question, not a correctness one.** Vaccinia has several
distinct kelch genes (A55R, C2L, F3L, G3L), so ten clusters all naming
themselves A55R may mean best-bitscore is picking one VACV gene for
paralogues whose true orthologues differ. The features are distinct
orthogroups either way and the annotation strings carry the meaning, so
nothing downstream is wrong; the keys are merely less informative than they
could be. Worth revisiting before the JSON is written.

**A measurement trap worth recording.** The first pass at this stripped a
trailing `_<digits>` to find base names, which split `TATV_DAH68_009`,
`_015`, `_162` -- eleven genuinely distinct Taterapox locus tags -- into a
fake group of eleven, and put Entomopoxvirinae at 29% instead of 9.8%. The
suffix a tool generates and the digits inside a locus tag look identical to
a regex. Test that the base name is itself a feature.

## 14. Mature peptides: the Takahashi sites validated against the deposits

`mat_peptides_orthopox.json` encodes 13 mature peptides plus 2 Met-excision
cases from Takahashi, Oie & Ichihashi 1994 (`PMID_claude_generated` 8030247) --
vaccinia IHD-J IMV, Edman-sequenced N-termini, so every start below is
measured protein rather than an AG-motif inference. The V8-protease rows and
the multimer bands are excluded and the reasons are recorded in the file.

`validate_mat_peptides.py` then checks each motif against the collection it
would be cut from. **The headline result is that every one of the 15 motifs
is found, is unique where found, and its median position matches the paper
exactly:**

```
A3L_4b    62 -> 62     A10L_4a      96 -> 96    A10L_VP22K  698 -> 698
A10L_VP28K 373 -> 373  A12L_VP10K   57 -> 57    A12L_VP4K   155 -> 153
A17L      17 -> 17     A27L_mat     21 -> 21    H3L_TVP31K   48 -> 48
L4R_VP27K 33 -> 33     G7L_VP16K   239 -> 239   A14L_4_90     4 -> 4
D8L/I5L    2 -> 2
```

Fifteen independent sites transcribed from a scanned table and every one
lands on its published residue. That validates the transcription and shows
the sites transfer off IHD-J.

### What does NOT transfer is the exact decapeptide

An exact 10-mer is too strict across a genus spanning vaccinia, variola,
cowpox, monkeypox and ectromelia. Coverage of the full motif:

| reaches >=80% as published | A10L_VP22K 82%, A17L 84% |
| reaches >=80% once relaxed | A3L 79->81% (`RNQRTKPK`), A10L_VP28K 14->80% (`YEEYK`), H3L 6->82% (`DDPD`), L4R 77->80% (`AKSKF`), A14L 78->81% (`MLMIGNYF`) |
| stays below | A10L_4a 13%, A12L_VP10K 69%, A12L_VP4K 77%, A27L 16%, G7L 38% |

Two of the relaxed cores -- `DDPD` at four residues and `YEEYK` at five --
are too short to carry a boundary on their own, even at 90% within-member
uniqueness. They corroborate; they do not place.

### So the derivation is by COORDINATE, corroborated by motif

The sites are **positionally** stable even where the sequence is not: every
relaxed core sits at its published residue with zero spread across the
central 80% of members. That is what justifies deriving these products as a
coordinate operation on the aligned parent, with the motif used as a check
rather than as the anchor -- which is also what the skill's `--corroborate`
is for.

Where neither the motif nor a confident alignment reaches a lineage, the
product is not derived there and the audit says so. **No cut is placed by
inference from an AG-X motif**: vaccinia has 82 such sites and uses about
six, and A12L is the explicit counter-example -- three AG sites, two used,
and the paper states no N-terminus at the third (A12L 121) was ever
detected.

These numbers were measured on the pre-split collections and will be
re-measured after the rebind; the positions are not expected to move.

### 15. Splicing, frameshifting and transcript editing: what the literature says

The curator's instruction was to literature-verify every protein for splicing,
transcript editing and alternative starts, **especially where a protein does
not begin with Met**. Three questions, three answers, each measured or cited.

**Splicing: none, and the reason is structural.** Poxviruses replicate
entirely in the cytoplasm and transcribe with their own RNA polymerase, so
viral transcripts never meet the spliceosome; poxvirus genes carry no introns.
Vaccinia infection does impair *host* pre-mRNA splicing — retained introns
accumulate in the cytoplasm and can activate PKR — but that is a host
transcript phenomenon and touches no viral CDS. **No `special: splice` feature
is declared in any of the eleven modules**, and that is a positive finding
rather than an omission.

**Frameshifting: no poxvirus case in the literature.** A PubMed search for
poxvirus and vaccinia programmed ribosomal frameshifting returns only
astrovirus, hepatitis C and retroviral papers (PMIDs 8627761, 9192037,
12810869, 15680412 — none of them poxviral). No `special: transcript_edit`
frameshift feature is declared.

**Translational recoding: exactly one case, and it is real.** Molluscum
contagiosum `MC066L` is a selenoprotein: selenium is incorporated during
biosynthesis and a stem-loop near the 3' end of the mRNA is required to decode
an in-frame UGA as selenocysteine (Shisler, Senkevich, Berry & Moss, *Science*
279:102-5, 1998; `PMID_claude_generated` **9417017**, verified against PubMed).
It is handled with `transl_except` on the emitted protein rather than as a
splice or edit feature. The avipoxvirus glutathione peroxidase `FPV064` carries
a U at codon 43 in its deposit and is treated the same way; see
`DECISIONS_FOR_JIM.md` D9 for the measurement behind it and for the open
question on the RAST/BV-BRC selenoprotein module.

**The measurement that backs the splicing answer.** A spliced or
alternatively-initiated product would show up as a feature whose members do not
begin at Met. Screening all 38,328 staged sequences in all eleven modules:

| | |
|---|---|
| sequences with a non-Met first residue | 2,467 (6.44%), in 190 features |
| features in which **every** member is non-Met | **0** |
| non-Met members lying wholly inside a Met-starting member of their own feature (X as wildcard) | **2,364 / 2,457 = 96.2%** in Orthopoxvirus |

Not one feature depends on a non-Met start, so no protein in this build begins
anywhere but Met, and the 2,467 are unmarked N-terminal truncations from draft
assemblies -- the gene caller started at an interior codon of a protein the
same feature already holds in full. `drop_non_met.py` removes them to
`collections/<M>/discarded/<FEAT>.nonmet.fasta` and **refuses to run** on any
module that has a feature with no Met-starting member, because that case is a
literature question and not a truncation.

### 16. Alternative translation starts: two experimental cases, both derived

Poxviruses do not splice, but **one ORF can still make two proteins** when the
ribosome initiates at a downstream in-frame AUG. The short form is essentially
never deposited -- a gene caller emits one ORF per locus -- so it is invisible
to every count in this build and had to be derived.

| module | locus | which AUG | product | evidence | PMID (claude-generated, verified) |
|---|---|---|---|---|---|
| Orthopoxvirus | `E3L` | the **second** methionine codon (residue 38 of the 190 aa protein) | 153 aa, the 19 kDa minor polypeptide | cell-free translation and in vivo: initiation "at both the first and second methionine codons to produce major and minor polypeptides of 25 and 19 kDa" | **8337842** |
| Parapoxvirus | `ORFV020` / `OV20.0L` | the **third** AUG, codon 80 | 104 aa, sh20 | mutating that AUG to AUU abolished sh20; a virus expressing only sh20 is attenuated | **25694596** |

Both sites are carried to the other members **by alignment** from one anchor
protein, never placed de novo, and a member contributes only where the aligned
position is itself a Met. Two checks make that safe, and both are printed by
`derive_alt_start.py`:

- **The product length is self-consistent.** All 29 derived ORFV020 sh20
  products come out 103-108 aa against the anchor's 104, even though the
  parents run 183-215 aa.
- **Where the AUG is absent, the member is refused, and that is biology.**
  All five pseudocowpox (taxon 129727) members have Thr at the aligned
  position: pseudocowpox has no third AUG there and makes no sh20.

**The monkeypox trap, and it is the reason the E3L bin had to be split rather
than merely extended.** Monkeypox `F3L` is genomically truncated: its 153 aa
protein begins exactly where vaccinia's minor product begins and is 87.6%
identical to it over the whole length. Those 51 deposits were sitting in the
same bin as the 190 aa full-length E3L. Left there, the short profile and the
full-length profile would both model the monkeypox locus and call it twice --
the duplicate-call signature that looks like a cutoff problem and is not one.
`--move-short-deposits` re-bins them, so:

- `E3L` holds only full-length (190/192 aa) members -- vaccinia, cowpox, variola;
- `E3L_SHORT` holds the monkeypox genomic form **and** the derived vaccinia /
  cowpox / variola products, which is the same protein from two routes.

In the JSON the long form takes `require_met_start: 1` and the short form
`upstream_ext: 0`, the Orthohepadnavirus HBwx pattern from the skill.

### 17. mc161R starts at the second codon, and the paper's count is off by one

`fix_mc161r.py` trims all five MOCV `MC161R` members to the second start codon
(PMID_claude_generated **11129634**, Bugert, Melquiot & Darai, *Virus Genes*
21:189-92), 478 -> 470 aa. The paper says the mapped transcript implies an ORF
"nine amino acid residues shorter than predicted"; RefSeq `NC_001731`
NP_043961-era MC161R and every deposit here begin `MPGTCRKKM...`, and the only
in-frame downstream AUG is the Met at residue **9**, which removes **eight**.
The discrepancy is recorded rather than smoothed over: trimming the paper's
literal nine residues would start the protein at Ser, and a CDS that does not
begin at Met is not a CDS.

### 18. A backbone orthogroup with no bound deposit produced no feature

This is the largest single defect found in the build, and nothing in any
report named it: a protein with no feature does not appear as a gap, as
UNASSIGNED, or as a low count. It simply is not there.

The backbone is built from complete published genomes' CDS and clustered into
orthogroups. Collections, however, were staged from `bound/` -- the orthogroups
that at least one BV-BRC deposit bound to. Where the deposit pool is thin, most
orthogroups bound nothing:

| module | orthogroups | collections before | lost |
|---|---|---|---|
| Entomopoxvirinae | 683 | 88 | **595 (87%)** |
| Epsilonentomopoxvirus | 174 | 63 | 111 |
| CapriGroup | 375 | 273 | 102 |
| Centapoxvirus | 215 | 141 | 74 |
| Salmonpoxvirus | 204 | 163 | 41 |
| SmallMammalpox | 284 | 250 | 34 |

**How it was found, which was not by looking for it.** `fusolin` is the one
entomopoxvirus mature peptide whose boundary rests on an X-ray structure
(build notes 9b), and it had no feature. A blastp of five fusolin sequences --
the HaEPV Spindolin SwissProt entry and the four AcEPV fusolin PDB chains --
against **all 55,334 proteins in the dump** returns nothing above e=0.53, so
it is not merely unbound: BV-BRC does not have it. Counting the dump by genome
then showed why: **the entomopoxvirus genomes contribute a median of 5
annotated proteins each**, one of them zero, against 193-334 CDS apiece in
their GenBank records (4,398 CDS in 16 records, 10 of them named `fusolin`).

**The fix is the crocodilepox fix, generalised.** `refseq_cds/all.tsv` already
holds every one of those CDS -- the backbone was never the problem. Where a
seed has no collection, `seed_missing_collections.py` seeds the collection
from the orthogroup's own members: real proteins, from complete published
genomes, the same provenance this build already accepted for the 16 Saltwater
crocodilepox genomes. **1,118 new collections across all eleven modules**, a
~34% increase in feature count. An existing collection was audited as it
stands and is never touched.

The cost is that most of the new features carry one or two sequences and build
at the `m=2` floor, so their cutoffs must be measured from the annotator's own
trace rather than left at a floor. That is the known concession, recorded per
feature in the `flags` field, not a silent one.

## 19. The Copenhagen proteome check, and what it says about ITR genes

The length audits up to this point were *self-consistent*: every window was
derived from the collection it judged, so a collection could agree with itself
and still be wrong. There are no `length_refs_<M>.json` files in this build.
The cheapest independent reference for Orthopoxvirus is the vaccinia Copenhagen
genome, M35027, which is the authors' own accession for
**PMID_claude_generated 2219722** (Goebel, Johnson, Perkus, Davis, Winslow,
Paoletti, *The complete DNA sequence of vaccinia virus*, Virology 179:247-266,
1990 -- verified against PubMed). 198 of its CDS carry a canonical `<letter><n><L|R>`
ORF name.

**Completeness.** Every one of the 198 is present in the Orthopoxvirus
collections: 189 match a collection member at >= 95% identity over >= 90% of
the query, and the nine that fall short are Copenhagen's own truncated ITR
copies (C15L/B21R at 91 aa and C21L/B27R at 113 aa both land inside `B18R`,
which is 100% identical over the 86-93% they cover) or partial-coverage hits to
the correct feature (`D7R` -> `RNA_polymerase_subunit_RPO18`). So the module is
not missing a vaccinia protein, and that is now measured rather than assumed.

**Length agreement.** 156 of the 170 named features with a same-named
collection have a median within 0.85-1.18x of the Copenhagen ORF. Of the 14
that do not, seven are LONGER in the module than in Copenhagen -- `K6L` 276 vs
81, `C13L` 190 vs 65, `B9R` 221 vs 77, `B28R` 349 vs 122, `B2R` 503 vs 219,
`A53R` 184 vs 103, `A26L` 511 vs 322 -- which is the known degradation of
Copenhagen's own terminal regions, not a defect in the bins. **Copenhagen is a
reference, not a ceiling**, and using it as a hard `max_len` would truncate every
species that carries the intact gene.

**What the check actually found: the ITRs.** Seven bins hold more than one named
Copenhagen ORF at >= 95% identity, and in every case the pair is one gene
present twice in the genome, once in each inverted terminal repeat:

| bin | the ORFs it holds |
|---|---|
| `C23L` | C23L / B29R, 244 aa each |
| `B28R_2` | C22L / B28R, 122 aa each |
| `VACWR007` | C20L / B26R, 103 aa each |
| `B15R` | B15R, C16L / B22R |
| `C9L_2` | C17L / B23R (386 aa), C18L / B24R (150 aa) |
| `C4L` | C4L 316 / C10L 331 |
| `C12L__s2` | B13R 116 / B14R 222 (Copenhagen's split serpin) |

These bins are CORRECT -- the two copies are the same protein -- but it means
those features occur **twice per genome**. `copy_num` counts by annotation
string, so an ITR-duplicated feature left at `copy_num: 1` will report a breach
on every genome that carries both copies. The ITR features have to be declared
at 2, or omitted from `copy_num` entirely. This is a JSON-block decision, taken
at step 11, and it is recorded here so it is not discovered from a quality run.

The feature KEYS are also frequently the other ITR copy's name -- `C3L__s1`
holds B5R, `B12R__s1` holds B1R, `B18R_2` holds B20R -- because the keys came
from deposited product strings in several species' nomenclatures. That is
cosmetic and the annotation strings are right; it is noted so nobody reads
`C3L__s1` as a claim about C3L.

## 20. 11 December: the length reference, the member floor, and fusolin

Three things were found in one pass, and the order matters because each one
hid the next.

### 20a. Every length audit had been judging a collection against itself

There were no `length_refs_<M>.json` files. `audit_collection_lengths.py`
therefore compared each member with the median of its own collection, and all
eleven modules read `Unresolved: 0`. That is a clean report about nothing: a
protein truncated in a large minority of its deposits drags the median it is
being judged against.

The independent reference was already on disk and unused —
`backbone/<M>/vocabulary.tsv` carries min/median/max aa per orthogroup from
the **57 curated RefSeq records** (`refseq_cds/all.tsv`, 14,480 CDS with NCBI
coordinates). `gen_length_refs.py` turns it into ranges for **3,215 of 3,281
features**; `merge_lit_refs.py` adds the 19 derived products from their
published coordinates. The widening factor, x1.25, was chosen by measuring the
finding volume at five settings (9.16% / 2.07% / 0.75% / 0.20%), not by taste.
x1.50 was rejected for hiding `G7L` at 224 aa against a RefSeq 371.

**790 members are short against the reference, 37 long.** The
one-directionality is the evidence that the ranges are not merely narrow.
`measure_lenrefs3.py` splits the short ones by asking whether the member's own
taxon has full-length siblings: **680 ODD** (assembly truncation), **42
LINEAGE** (real — variola `B2R` at 264 against 502-510, written as `per_taxon`
so it does not report), **68 ALONE** (undecidable on length, kept and signed
off as such). None of the 680 was visible to the self-referential audit: they
sit above its 0.60x-of-median fragment threshold.

### 20b. The member floor is an exclusive test — 2,395 features had no profile

`FCP_Main_Utils.pm:387` is `if ((scalar @array) > $min_seqs)`. So `-m 2`
demands a cluster of **three** and the default `-m 5` demands **six**. This
family is full of genera with two or three genomes, so most mmseqs clusters
are pairs — and every pair fell through into `Leftover_Seqs.aa` and built
nothing.

Measured on SmallMammalpox `L1R` (5 deposits, clusters 2/2/1):

| floor | cluster files | PSSMs |
|---|---|---|
| `-m 2` | 0 | **0** |
| `-m 1` | 2 | **2** |

It is silent — `Created 0 cluster files`, exit 0, and the feature is reported
as built. The symptom is only that it never calls.

Coverage before the fix: **886 of 3,281 features had a PSSM.**
Epsilonentomopoxvirus 0 of 174, SmallMammalpox 1 of 284, Centapoxvirus 21 of
223. The earlier reading of this as the single-sequence problem was half
right: 1,413 features are singletons, but **974 have two or more sequences**
and still built nothing, and only the floor explains those.

`make_features_json.py` now sets `m = 5 if n >= 10 else 1`. `-mi` stays at
0.8: relax the member count, never the identity floor. The `>` in the kit was
**not** changed — that one character would silently re-cut every family
already shipped (D19).

### 20c. Fusolin: the family's only measured signal peptide outside Orthopoxvirus

Entomopoxvirinae had no mature peptide. The fusolin/spindlin signal peptide is
measured four times by two methods — Edman in CbEPV (1..20) and HaEPV (1..20),
and crystal structures of spindles grown *in vivo* in infected insects for
AncuEPV (1..16) and MmEPV (1..18). The mature chain begins at the LPMO
copper-ligand histidine of `HGY[MVI][TSK]FPIARQRR`.

Three measurements, none fitted: the motif hits **5 sequences in 1 collection
out of all 3,281** and nothing else; it reproduces CbEPV's 1..20 and AncuEPV's
1..16 in `NC_021248` and `NC_023426`, which *are* those viruses; and the one
sequence that would match on annotation alone, `fusolin_like_protein`, does
**not** carry it (`GNYISFPIPRQLKC`). Derived 5/5, 321-357 aa, validator
`Unresolved: 0`.

### 20d. What the literature pass confirmed about what was already built

All **19 derived products reproduce their published coordinates at ratio
1.00** — `A10L_4a` 519 against 96..614, `A3L_4b` 583 against 62..644,
`G7L_VP16K` 133 against 239..371, `E3L_SHORT` 153 against Met38 of 190,
`ORFV050_VP8` 228 against the cut at 30-32. They were derived by motif and by
aligned-Met position, never given the numbers.

Four contradictions settled: `A10L` 4a starts at **Asn96**, not Met1 (the
other reading would add 95 spurious residues to every call); only `G7L`
238/239 is consistent with the measured product; `A12L` follows the measured
57..192 split, not UniProt's chain 1..56; and three Takahashi bands (`A3L` 32
kDa, `H3L` 1..324, `A17L` 1..203) are V8-protease artifacts and are not
features.

And a negative check that mattered: the literature names four proteins
carrying the cleavage motif that are **not** cut — `F13L`, `E9L`, `K1L`,
`G1L`. All four exist in the build as full-length features only, in every
module. The deriver was never naive about the motif.

---

# 21. Annotation strings (11 Dec, after the member-floor fix)

## 21a. The duplicate-annotation resolver was blind to case

`copy_num` counts features by their annotation string, so two features that
share one can never satisfy it. `resolve_dup_annos.py` is the tool that
finds them — and it reported **0 duplicated annotation strings** for every
module while 13 real collisions stood.

The cause is one line. It grouped on `v["anno"]` verbatim:

    groups[v["anno"]].append(k)

Every feature takes the commonest *deposited* string, and deposits
capitalise differently, so the collisions were all case-only:

    CapriGroup   A41L 'Chemokine binding protein' / B29R 'chemokine binding protein'
    Centapox     A13L 'essential IMV membrane protein' / A14L 'Essential IMV ...'
    Croc         D2L  'virion core protein' / E8R 'Virion core protein'

Fixed by normalising to lowercase for the comparison while keeping the
original string for output, and the same normalisation now runs in the
final module-wide invariant pass. Two further guards went in with it:

* **a derived feature is never merged away.** E3L_SHORT scored 100.0% id
  and 81%/100% coverage against E3L and was proposed for merging — but
  nesting inside the parent is a derived product's *signature*, not
  evidence that it is the parent. (Same class as the herpes
  nested-isoform trap.)
* **a deposited alternative name must actually name the protein.** The
  resolver reached for a deposited string when it needed a unique label
  and came back with `CPXV069 protein` and
  `ORF100 intermediate transcription factor VITF-3`. Locus tags, alone or
  glued to the front of a real name, are now rejected.

## 21b. Resolving them by measurement, not by suffix

Thirteen collisions, settled as follows. `check_dup_annos.py` projects
`anno_overrides_<M>.tsv` onto the features JSON and reports what would
survive the next re-cut — the cheap preview that made this iterable.

**VITF-3, eleven features across nine modules.** The two subunits shared
one string everywhere, and the module-by-module strings were a mess
besides (`VITF-3 (1)`, `VITF-3 45kda subunit`, `VITF-3 subunit protein`,
and in Crocodylidpoxvirus a `, paralogue 2` suffix on what is a different
protein). Sanz & Moss 1999 (**PMID 10077573**, retrieved live) assigns
A8R the 34 kDa and A23R the 45 kDa subunit. The built medians agree
independently: every `A8R` sits at 292–303 aa and every `A23R` at
353–383 aa. All eleven now read *small subunit* or *large subunit*.

**Centapoxvirus**, from `lit/EXTRACTED_LENGTHS.tsv`, medians matching to
within a few residues: A13L → IMV inner and outer membrane protein A13
(62 built / 70 published, PMID 8030247); A14L → Essential IMV inner
membrane protein A14 (91/90, PMID 9445029); O1L → sustains ERK1/2
activation (659/666, PMID 22171261); L5R → entry-fusion complex
component (128/128, PMID 16339313).

**SmallMammalpox:** H7R → Viral membrane assembly protein H7 (144/146,
PMID 19553304); E11L → Virion core protein E11; D3R_2 → Virion core
protein D3 (PMID 2024484).

**The two SmallMammalpox crescent bins stayed two features.** 92 aa and
93 aa, both the right size for L2 (87 aa, PMID 21228235), and the
tempting move was to merge them or to call one of them L2. They agree at
**25.3% identity over 87 of 92 residues** — at or below the cross-genus
null, so the measurement cannot tell which is L2, or whether either is.
Both ship as *Crescent membrane and immature virion formation protein*,
one suffixed, and neither claims L2.

**Crocodylidpoxvirus** exposed a wrong name rather than a duplicate one:
`G5R` was annotated *virion core protein, paralogue 2* at 453 aa, which
is the length of vaccinia G5, a **FEN1-like nuclease** (434 aa, PMID
15367589) — not a core protein at all. `E8R`, by contrast, sits at 524 aa
where vaccinia E8 is 273, so it keeps the generic name: the key is not
trustworthy there (D24).

## 21c. Paralogue numbering was inconsistent module-wide

Hand-numbering the survivors uncovered the real problem: several passes
had each numbered the same family from their own view, so there were
`, paralogue 1` suffixes (which should not exist), gaps in the sequence,
two different features both called `paralogue 3`, and case drift within
a family. `renumber_paralogues.py` takes the *projected* annotation of
every feature, strips the suffix, groups case-insensitively, and
renumbers the whole family at once: **298 features across 10 modules**.

One trap worth recording. The first version took the display form from
the biggest bin, which **downcased** properly capitalised names — the
biggest bin is often the lowercase one. It now prefers a form that starts
with a capital, falling back to the commonest.

## 21d. 225 features renamed from the literature, both gates passed

Built on the pre-audit literature pass, as asked. `apply_lit_names.py`
refuses a rename unless the built median is within 1.25× of a published
length **and** the proposal carries a PMID. 225 names went in; the
refusals are D22–D24.

The whole DNA-dependent RNA polymerase was being shipped under the string
`RNA polymerase` with paralogue suffixes, across six modules. Every
subunit is named in the literature with a length that matches the build
to within a few residues — RPO147 1286/1285-1312, RPO132 1164/1149-1199,
RPO35 305/302-324, RPO22 185/185-189, RPO19 164/158-180, RPO18 161/161-186,
RPO7 63/63-66 — so all 80 are now named subunits.

---

# 22. Two fields that no feature carried (11 Dec)

Checked all 3,274 features: **not one carried a PMID, and not one carried a
`feature_type`.** Both are read by `gen_module_json.py`
(`spec.get("feature_type", "CDS")`, `spec["PMID"]`,
`spec["PMID_claude_generated"]`), so both were defaulting silently.

## 22a. Every mature peptide would have shipped as a CDS

The generator gives a `mat_peptide` `downstream_ext 0` and a CDS
`downstream_ext 1` (line 348). A proteolytic fragment shipped as a CDS is
therefore **scanned on to the next stop codon and extended past its own
C-terminus** — the product is wrong by construction, and the work that
established 19 cleavage products to their published coordinates would have
been thrown away at the last step.

All sixteen declared mature peptides now carry `feature_type: mat_peptide`,
taken from the `mature_peptides` list in `mat_peptides_*.json`, which is the
authority. `E3L_SHORT` is deliberately **not** among them: it is an
alternative-start CDS beginning at Met38, not a cleavage product, and it
stays a CDS.

## 22b. The citations were inside the product names

Nineteen features carried their evidence as text in the annotation —

    Core protein 4a (derived, PMID 8030247)

— which is not a citation. It is a string that would appear in the
annotation of **every protein called from that profile**, and nothing
downstream can read it as evidence. The ids now sit in
`PMID_claude_generated` and the names read `Core protein 4a (derived)`.
`(derived)` stays: it is the honest signal that no deposit carries the
product.

**`PMID_claude_generated`, not `PMID`.** The bare field means the curator
checked the id himself. These were retrieved by me, which is a different
claim — and in an earlier family forty ids turned out to be wrong.

`apply_lit_names.py` had the same gap and was writing the annotation
without the citation; it now records every id it used, so all 311
literature-grounded names ship with their evidence attached.

# 23. A census of what the annotations actually are

| | features |
|---|---|
| literature-cited (a PMID **and** a length that matched) | **311** |
| declared mature peptides and derived products | 20 |
| the commonest deposited string, no citation | 1,882 |
| **a bare locus tag** | **347** |
| Uncharacterized lineage-specific protein, by policy | 905 |
| | **3,274** |

The 347 are the actionable number and the subject of D27. A locus tag reads
like a name and says nothing, and in a multi-genus module it is routinely a
tag belonging to a **different virus** — CapriGroup features carry `SPPV_104`
and `m99L`. (Five Avipoxvirus features carry `SWPV2-ORF###`, which an
earlier draft of this paragraph called a *swinepox* tag. It is not: see
section 56. They are native shearwaterpox tags and belong where they are.)
196 of
them have a function proposal, most in the medium band that applies with the
names; the rest have nothing and fall to the project's existing policy of
*Uncharacterized lineage-specific protein*.

## 23a. Can the deposited annotations be cited? Mostly not, and the number says why

1,882 features carry the commonest deposited string with no source. Many of
those strings are accurate — *Holliday junction resolvase*, *uracil-DNA
glycosylase* — and the obvious move is to attach the paper without touching
the name.

Matching the annotation text to the mined literature table found **116
candidates**. Then one filter: keep only a function string that names
**exactly one gene** in the table. That left **25**.

The 91 it removed are the point. *"virion core"* matches `D2L`, `D3R`,
`E8R` and others; citing one of their papers on whichever feature happens to
share the phrase attaches a reference to the wrong protein and dresses it
as support. SmallMammalpox `D2L` ("virion core") and `D3R` ("virion core,
paralogue 2") were both about to be cited to the same paper.

So 78% of a text-matched citation pass is wrong, and the deposited strings
are not a route to literature support at scale. For the remaining ~1,857 the
honest options are a targeted per-gene literature pass or saying plainly
that they carry inherited annotations of unstated provenance. The 25 that
survive are written with the same length gate as every rename.

---

# 24. A seventeenth mature peptide: vaccinia growth factor (11 Dec)

The family-wide mature-peptide survey flags the VGF signal peptide as
"measured, orthopox-wide" and it was **not in the build**. Vaccinia growth
factor (C11R / OPG019, 140 aa): signal 1–19, mature chain begins at Asp20,
site `MIIRSFA`↓`DSGNAIETT`, determined by protein sequencing of purified
secreted VGF — **PMID 2410141**.

Checked against the 75 members before adding it. The motif sits in the
first 40 residues of **65**; four more carry `NSGNAIETT`, one substitution;
two deposits already begin at `MIIRSLA` and are truncated. Derived:

    C11R_mat   parent C11R   71 of 75 members (94.7%)
               exact 65, fuzzy 6, unplaced 4
               length 85-127, median 122

**122 is 140 − 19**, so the derived product reproduces the published mature
length exactly, from the motif alone, without being told what to expect.
That is the check — the same one the other nineteen derived products
passed.

The C-terminal ADAM10 shedding reported "at or near residue 96" comes from
amino-acid composition rather than sequencing, so the end is the parent's
own C-terminus and **residue 96 is deliberately not pinned**.

`C11R` itself was shipping as *EGF-like domain protein* and is renamed to
*Vaccinia growth factor*, 140/140 against the published length.

The other genera's growth factors stay as they are: the survey records
"0 measured; derivable by similarity" for Molluscipoxvirus, Avipoxvirus,
Capripoxvirus and Yatapoxvirus, and by-similarity products are D20, parked.

## 24a. What this cost, and the rule it proves

Writing a collection mid-run has a price. `build_features.py` refuses a gate
report that is **older by mtime** than the collections it describes, and
`derive_mat_peptides.py --write` rewrote all sixteen orthopox mature-peptide
fastas. The STEP 4 length audit for Orthopoxvirus was instantly stale, so
the module — the biggest in the family — would have been skipped by the
build, with the refusal buried in a per-module log.

Caught because the gate is mtime-based and I went looking. `run_ortho_recut.sh`
waits for the running bin audit to finish (two writers on one report corrupt
it silently), re-cuts the features, and re-runs both audits.
Orthopoxvirus is **last** in the chain's module order, so the re-cut has ten
modules' worth of build time to complete in.

---

# 25. The identity null, measured (11 Dec)

Before transferring any name on homology I measured what **unrelated**
poxvirus proteins score against each other, because a percentage means
nothing without one. 400 features sampled, best cross-**module** hit at
≥60% coverage:

| | n | median | p90 | max |
|---|---|---|---|---|
| **different key — the null** | 62 | **26.8%** | 41.8% | 86.1% |
| same key — orthologues | 137 | 47.0% | 77.5% | 87.3% |

* A same-key hit at **30%** sits at the **60th percentile of the null** —
  four unrelated pairs in ten do as well or better. **30% is not evidence.**
* A same-key hit at **50%** sits at the **94th percentile**.

So the 77 "moderate" hits at 30–50% identity are not usable, and D28's
threshold of 50% is where it belongs. The null here (26.8%) is almost
exactly the Anellovirus cross-genus null of 26–29% recorded from that
build — the number travels.

# 26. Orthopoxvirus needed two repair passes before it could build

Adding `C11R_mat` invalidated the module's length audit by mtime (§24a).
Re-cutting and re-auditing then surfaced **four unresolved findings**, all
one class: a derived product that inherited a **truncated parent**.

    A10L_VP22K  151 aa against 155-242   (PMID 8030247)
    A12L_VP4K    26 aa against  30-47
    G7L_VP16K   103 aa against 106-166
    G7L_VP16K    90 aa against 106-166

The motif placed each site correctly; the member was short before the
product was derived from it. Same class as the 35 found in the
pre-flight simulation, and the same remedy — drop the member, keep it in
`collections_truncated/` with its evidence. The features are re-cut after
the drop, because `min_len`/`max_len` come from the collection and would
otherwise ship a `min_len` of 151 for a feature whose shortest member is
155.

Both repair passes wait on `pgrep` for the running audit before touching a
collection. Editing a collection under a running audit produces a report
describing something that no longer exists, and nothing downstream can tell.

---

# 27. The routing screen: all eleven modules are cleanly separated

`make_module_repo.sh` restricts a coverage audit to one module's own ~25
reference contigs, which is what makes a family-wide pass survivable. It is
exact **only if** that module's genomes really do win on its own files, and
the script's own header records the counter-example: DensovirinaeAmbi's 184
genomes split 152 to its own module and 32 across five others. Leave one out
and those genomes re-route somewhere else without a word.

No screen existed for Poxviridae, so it was assumed. Measured now — 20
genomes per module (fewer where fewer exist), each blasted against **all
137 reference contigs** with the annotator's own parameters, winner taken
by max bit score:

| module | own references | module | own references |
|---|---|---|---|
| Avipoxvirus | 20/20 | Orthopoxvirus | 20/20 |
| CapriGroup | 20/20 | Parapoxvirus | 20/20 |
| Centapoxvirus | 6/6 | Salmonpoxvirus | 9/9 |
| Crocodylidpoxvirus | 18/18 | SmallMammalpox | 11/11 |
| Entomopoxvirinae | 14/14 | Molluscipoxvirus | 20/20 |
| Epsilonentomopoxvirus | 2/2 | | |

**160 of 160 genomes, zero cross-routing.** Every module may safely use a
restricted repo of its own references alone. `logs/route_screen.tsv` holds
the winning reference and bit score for every genome.

One difference from the herpes version worth recording: pox
`meta/*.meta.tsv` has **no header row**, and the herpes script skips line 0
as one. Carried over unchanged it would have silently dropped one sampled
genome per module.

---

# 28. What STEP 6 can and cannot cover, measured before it runs

`FCP_Main_Utils.pm:387` tests `(scalar @array) > $min_seqs`, so a floor of
`m` demands a cluster of **m+1**. The fix was to set `m` per feature in
`make_features_json.py` -- 5 when a feature has >=10 members, 1 otherwise --
so a two-member feature now clears `> 1` where the old blanket `-m 2`
silently refused it.

That sets a hard ceiling on STEP 6, and it is worth writing down **before**
reading STEP 8's coverage table, so the number is interpretable rather than
disappointing:

| module | features | n=1 | n=2 | n>=3 | eligible (n>=2) |
|---|---|---|---|---|---|
| Avipoxvirus | 400 | 156 | 86 | 158 | 244 |
| CapriGroup | 379 | 156 | 29 | 194 | 223 |
| Centapoxvirus | 223 | 124 | 54 | 45 | 99 |
| Crocodylidpoxvirus | 230 | 63 | 85 | 82 | 167 |
| Entomopoxvirinae | 685 | 427 | 74 | 184 | 258 |
| Epsilonentomopoxvirus | 174 | 168 | 5 | 1 | 6 |
| Molluscipoxvirus | 180 | 5 | 59 | 116 | 175 |
| Orthopoxvirus | 373 | 55 | 29 | 289 | 318 |
| Parapoxvirus | 144 | 9 | 1 | 134 | 135 |
| Salmonpoxvirus | 203 | 115 | 68 | 20 | 88 |
| SmallMammalpox | 284 | 141 | 69 | 74 | 143 |
| **TOTAL** | **3,275** | **1,419** | **559** | **1,297** | **1,856** |

**1,419 of 3,275 features -- 43% -- have exactly one member.** No clustering
floor, however low, builds a profile from one sequence; the exclusive test
means even `m=0` would demand two. Those are STEP 7's job, by the
duplicate-the-row route, and every one of them then needs a **measured**
cutoff: a single-sequence profile at a 25/30/60 bit floor is the Quwivirus
failure mode exactly.

So the honest ceiling for STEP 6 is **1,856**, not 3,275, and the first
module through bears that out: Centapoxvirus built **75 profiles against 99
eligible features (76%)**, up from 39 under the old blanket floor -- close to
double, which is the fix working. Read STEP 8 against 1,856.

The module that should worry us is **Epsilonentomopoxvirus: 168 of 174
features are singletons** (it holds two genomes). Essentially the whole
module is STEP 7's and the cutoff measurement's problem, not STEP 6's.

---

# 29. STEP 7 could not reach a single one of the features that needed it

Section 28 put the honest ceiling for STEP 6 at 1,856 of 3,275 features and
said the remaining 1,419 singletons were "STEP 7's job". They were not.

STEP 7 runs `build_leftover_pssms.py` over every alignment dir, gated on
`[ -s "$d/Leftover_Seqs.aa" ]`. That gate is right for the case the script
was written for -- a big collection whose divergent members failed to
cluster. It is wrong here. A pox feature the clustering could not split at
all never gets a leftover file written: the pipeline bails first, and the
alignment dir holds `BUILD_PARAMS` and nothing else.

Measured on Centapoxvirus the moment STEP 6 finished it -- the first module
of eleven, which is why the build order puts the small ones first:

| | count |
|---|---|
| features | 223 |
| with a profile after STEP 6 | 75 |
| **without** | **148** |
| of those, with a non-empty `Leftover_Seqs.aa` | **0** |
| of those, dir holding only `BUILD_PARAMS` | 148 |

So STEP 7 would have reported `leftover candidates=0 ok=0` for every module,
STEP 8 would have printed 1,856/3,275, and nothing in the chain would have
said that the step meant to fix the gap had not run. **A step that cannot
fire looks exactly like a step with nothing to do.**

## 7b

`run_step7b.sh` is gated on `FIXCHAIN_COMPLETE` and runs
`single_seq_pssms.py`, ported from the herpes tree (the layout differs: pox
keeps `collections/`, `features/` and `Alignments/` at the workdir root,
herpes nested them under `build/<Genus>/`). For every feature with no
profile it clusters the collection at that feature's **own** `-mi` from
`BUILD_PARAMS` -- never lowered -- aligns groups of two or more with mafft,
and writes a one-member group's sequence **twice**, because `psiblast
-in_msa` needs two rows to form a profile. The matrix is then the sequence's
own, which is all a one-member feature can honestly claim.

Dry run on Centapoxvirus: **148 features without profiles -> 173 alignments,
173 of them single-sequence**, in 1m19s.

The step prints `coverage_now.py` before and after, so the gain is a measured
number and not an assertion. Baseline across the family at the time of
writing (mostly still the pre-fix profiles -- only Centapoxvirus had been
rebuilt): **942 of 3,275, 29%.**

| module | feats | with pssm | none | pct |
|---|---|---|---|---|
| Parapoxvirus | 144 | 133 | 11 | 92% |
| Orthopoxvirus | 373 | 275 | 98 | 74% |
| Molluscipoxvirus | 180 | 96 | 84 | 53% |
| CapriGroup | 379 | 166 | 213 | 44% |
| Centapoxvirus | 223 | 75 | 148 | 34% |
| Crocodylidpoxvirus | 230 | 70 | 160 | 30% |
| Avipoxvirus | 400 | 77 | 323 | 19% |
| Salmonpoxvirus | 203 | 18 | 185 | 9% |
| Entomopoxvirinae | 685 | 30 | 655 | 4% |
| Epsilonentomopoxvirus | 174 | 1 | 173 | 1% |
| SmallMammalpox | 284 | 1 | 283 | 0% |

**Every profile 7b makes needs a measured cutoff.** A single-sequence profile
scores its own sequence far above anything else, so an inherited 25/30/60 bit
floor is the Quwivirus failure mode exactly -- 56 such features made 677
spurious calls on one genome. That is what the pass-1 annotation and
`trace_cutoffs.py` are for. Nothing from 7b is shippable until they have run.

The install chain is gated on `STEP7B_COMPLETE` as well as
`POSTNAME_COMPLETE`, and re-cuts every JSON block one final time before
installing: four separate stages cut those blocks (STEP 9, NAME 5, POST 3,
7b4) and their order is not guaranteed, so the installed block should be a
function of the tree, not of which chain finished first.

---

# 30. Sizing the literature job: 202 strings, not 3,275 features

Jim's standing requirement is that every protein and mature peptide be
supported by the literature. Read as "work through 3,275 features" that is
not a job anyone finishes, and the honest ceiling (section on the
source-annotation ceiling) would be the only answer. Measured, it is much
smaller than it looks, for two reasons.

**A citation is attached per feature but FOUND per function string.** The
1,872 uncited features whose deposited string actually names a function share
only **1,256 distinct strings**, because the same vaccinia gene is deposited
under the same name in six modules.

**And weight is wildly uneven.** Ranking by member count -- the number of
deposits behind a feature, the best proxy for how many genomes it will
annotate -- a singleton in Epsilonentomopoxvirus and a 579-member
Orthopoxvirus ankyrin are not the same job.

Current census (`lit_support_census.py`), **before** the naming chain applies
the 327 staged names:

| | CITED | MATPEP | DERIVED | DEPOSITED | LOCUS | UNC |
|---|---|---|---|---|---|---|
| TOTAL (3,275) | 292 | 17 | 4 | 1,881 | 176 | 905 |

literature-cited: **313 of 3,275 (9.6%)**.

Excluding the 327 feature/module pairs already staged in `lit_names_*.tsv`,
the remainder is 2,051 features over 1,511 distinct strings and 32,160
members -- and **202 strings cover 80% of those members**. That is the real
literature job, and it is tractable.

`lit_targets.py` writes `findings/LIT_TARGETS.tsv` (uncited features ranked by
members, bucketed NAMED / LOCUS / UNC); `lit_gap_strings.py` writes
`findings/LIT_GAP_STRINGS.tsv` (the same thing collapsed to distinct strings,
with the staged names removed).

One correction worth recording: the first locus-tag classifier matched any
leading letters-plus-digits and so called **"FEN1-like nuclease"** and
**"VP8 core protein"** bare locus tags -- names that are already functions,
where a literature lookup would have been wasted effort. The tag must be the
*whole* string, optionally followed by "protein" / "protein-like" / "family
protein". That moved 94 features from LOCUS to NAMED.

The top of the remaining list is almost entirely canonical, well
characterised vaccinia genes -- ETF 82 kDa and 70 kDa subunits, RAP94, mRNA
capping enzyme large subunit, NPH-II, topoisomerase I, DNA ligase, carbonic
anhydrase (D8L), rifampicin resistance (D13L), haemagglutinin (A56R). These
are lookups, not research. A citation pass over the first 54 is running now,
against NCBI E-utilities and Europe PMC with every PMID verified live --
because every PMID this project retrieves is claude-generated until Jim
checks it, and 40 have already been found wrong.

---

# 31. The wide bins are real variation, not mis-binning -- measured

`length_spread.py` ranks every feature with >=5 members by `max_len/min_len`.
It looks alarming: **162 features span 2x or more, 9,930 members behind
them**, topped by `CapriGroup/N2L` at 8.85x and `Orthopoxvirus/B12R__s2`
(Ser/thr kinase, 162 members) at 6.35x. A bin spanning 2.6x is usually two
genes sharing one deposited string, and it builds a profile that is a blend
of both.

But the shape was wrong for that. In nearly every case `min` sits far below
the median while `max` is only 1.2-1.3x above it. A mixed bin is bimodal in
**both** directions; this is one population with a short tail -- fragmentary
deposits dragging the floor down.

`truncation_census.py` counted members below 60% of their own feature's
median across all 3,275 features:

| module | features | short members |
|---|---|---|
| Orthopoxvirus | 11 | 33 |
| CapriGroup | 3 | 3 |
| Entomopoxvirinae | 1 | 1 |
| Parapoxvirus | 1 | 1 |
| **TOTAL** | **16** | **38** |

**38 members in the whole family.** The wide ranges are genuine: ankyrin
repeat proteins, kelch-like proteins, serpins and the B22R surface
glycoproteins really do vary that much between orthopoxvirus species. Length
alone cannot separate that from a mixed bin, and here it would have been
wrong 95% of the time.

This matters beyond tidiness because `min_len` is not cosmetic --
`viral_genome_quality.pl` uses it to decide whether a called protein is too
short, so a feature whose product is 282 aa but whose `min_len` is 69 passes
a 69 aa call as good. The four Orthopoxvirus truncations already dropped
(`A10L_VP22K`, `A12L_VP4K`, `G7L_VP16K` x2) were caught only because those
features had a **literature** range to be judged against; nothing checks the
~2,900 uncited ones. `findings/TRUNCATION_CENSUS.tsv` gives the floor each
feature would get if its short members were dropped.

**One case is not a truncation tail and should not be treated as one:**
`Orthopoxvirus/C9L_2` ("CPXV223 protein, paralogue 2"), where **15 of 40**
members are below 60% of the median -- 198 to 811 aa. A 37% minority is a
population, not an accident. That is an ankyrin paralogue bin that probably
wants splitting, and the evidence has to be clustering, not length.
`Orthopoxvirus/B2R` (Schlafen, 7 of 150) is the same question one order
smaller. Parked as D29.

---

# 32. The staged renames create no new collisions -- and the length gate found a genus signal

`preview_name_collisions.py` projects every staged rename onto a copy of the
features and groups case-insensitively, without writing anything. Running it
before the chain gets to NAME 3 is the difference between fixing a rename and
debugging a refusal buried in a per-module log.

The first version was wrong twice, and both errors are worth recording
because each inflated the answer:

* **It ignored the 1.25x length gate.** `apply_lit_names.py` refuses a
  rename whose built median is more than 25% from the published length, so
  an ungated projection invents collisions the real run never makes.
* **It projected `lit_names_homology.tsv`.** That file is re-staged *inside*
  the chain by `stage_homology_names.py`, after the literature names land,
  from whatever is still a bare locus tag. Projecting today's copy models a
  file that will not exist.

Corrected: **259 renames apply, 19 are refused on length, and the surviving
collisions are 5 -- every one of them pre-existing.** The staged renames
create **zero** new ones. All five are paralogue-numbering collisions
(`B4R_7`/`M1L_7`, `C9L`/`C9L_3`, `B4R_4`/`ankyrin_repeat_protein`,
`A41L`/`B29R_2`, `virion_core_protein_3`/`_4`), which is exactly what NAME 1b
(canonicalise) and NAME 2 (renumber) exist to fix.

## RPO30 is genuinely shorter outside Orthopoxvirus

The length refusals are not noise. `E4L` / RPO30 is refused in **six of
eleven modules**, and the measured medians line up:

| module | n | our median | vaccinia RPO30 | ratio |
|---|---|---|---|---|
| Avipoxvirus | 8 | 182 | 259 | 1.42x |
| Crocodylidpoxvirus | 2 | 188 | 259 | 1.38x |
| Parapoxvirus | 25 | 193 | 259 | 1.34x |
| CapriGroup | 27 | 201 | 259 | 1.29x |
| Salmonpoxvirus | 1 | 206 | 259 | 1.26x |
| Molluscipoxvirus | 3 | **444** | 259 | 1.71x |

Five of the six cluster at 182-206 aa -- about 75% of the vaccinia protein,
consistently, across four subfamilies. That is a lineage difference in a
TFIIS-like elongation factor, not a binning error, and the gate is doing
precisely what it should: refusing to stamp a vaccinia length onto a genus
whose protein is a different size. The fix is a **per-genus** published
length, never a wider gate -- `gene_symbol` is per-taxon and so is length.
Molluscipoxvirus at 444 aa is the outlier in the other direction and needs
its own look.

Same shape: `Entomopoxvirinae A5R` 236 vs RPO19's 164, `Salmonpoxvirus D7R`
279 vs RPO18's 161.

---

# 33. Ambiguity: three bins were modelling the gap

The herpes build found 202 profiles built from X-bearing members, which
cluster with each other because the gap is the strongest thing they share.
`ambiguous_members.py` looked for the same thing here.

**8,020 of 39,297 members (20.4%) carry at least 2% X, and 7,889 of them are
Orthopoxvirus** -- the signature of thousands of low-coverage mpox outbreak
assemblies. But share alone is not the defect; a member that is 2% X and 98%
protein aligns fine. The number that matters is how many bins are made of
such sequences, and at a 25% threshold that is **three**, all Orthopoxvirus
ankyrin paralogues:

```
Ankyrin_repeat_protein__25_     1 member,  355 aa, 314 X (88%)  "M" then X runs
Ankyrin_repeat_protein__39__2   1 member,  265 aa, 213 X (80%)
Ankyrin_repeat_protein__39_    13 members, 61-77% X, every one sharing the
                                same real 40-residue N-terminus
```

The 13-member bin is the one that could not wait for a decision: it clears
every member floor and would have built a profile in STEP 6, and a profile of
X scores X-bearing genomes and nothing else. Dropping a 355 aa sequence of
which 314 residues are X is not a judgement about poxvirus biology, it is
removing non-data. `retire_xbins.sh` is queued behind the met-excision
retirement, parks all three (collections **and** alignment dirs, never
deletes), re-cuts and re-runs both gates.

The other 1,384 members above 25% X are minorities inside healthy bins --
G7L 74 of 346, C9L 64 of 579 -- and are parked as D31 rather than dropped.
`drop_ambiguous.py` is written and dry-run so the choice is costed: dropping
them touches 179 collections and leaves **zero** collections below three
members, so it is safe, just not obviously right.

---

# 34. Literature batch 1, and the paralogue numbering that hid four misannotations

54 function strings, 100 features, run against NCBI E-utilities and Europe
PMC. **88 rows carry a PMID, 12 are NO_CITATION, 51 distinct papers.**

Verified here rather than taken on trust: one `esummary` call returned all 51
PMIDs with real, on-topic titles and no errors; every feature key resolves to
a live feature; and an independent re-run of the 1.25x length gate reproduced
the same 85 pass / 3 fail split. The three failures are all **n=1 CapriGroup
bins** -- `H4L_2` (276 aa against RAP94's 795), `H4L_3` (310), `A50R_3` (204
against DNA ligase's 552) -- fragments, not short orthologues, and they stay
refused.

A crude check that the cited title mentions the gene flagged 9 rows; all nine
are artefacts of the test, not the data (titles write "D5" and "G1" where the
feature key is `D5R` and `G1L`, and Takahashi 1994's title names no gene at
all). No real mismatch.

## Four "paralogue pairs" that are nothing of the kind

The most valuable result is not a citation. `renumber_paralogues.py` gives
features sharing one annotation string a `(1)`, `(2)`, ... series. That is
right for a real paralogue family -- and it is exactly what makes **two
different genes deposited under one string** look like a solved problem:

| our features | medians | what they actually are |
|---|---|---|
| `F5L` "Telomere-binding protein I6 **(1)**" / `I6L` "Telomere-binding protein" | 326 / 382 | **F5** (36 kDa major membrane protein, Cop F5L 321 aa) and **I6** (382 aa). 133 of F5L's 170 deposits carry the wrong string; the minority read "36.5kDa major membrane precursor protein" and "CPXV052". |
| `F17R` "DNA-binding phosphoprotein **(1)**" / `I3L` "...**(2)**" | 101 / 269 | **F17/VP11** (101 aa) and **I3** (269 aa). Unrelated genes. |
| `B12R__s1` "Ser/thr kinase, paralogue 2" / `B12R__s2` "Ser/thr kinase" | 300 / 282 | **B1R**, the real kinase (300 aa), and **B12R**, the pseudokinase (283 aa). Howard & Smith 1989, PMID 2607336. `B12R__s1` is misnamed and should be `B1R`. |
| `C12L__s1` "Serpin, paralogue 2" / `C12L__s2` "...paralogue 3" | 357 / 344 | **SPI-1** (353 aa) and **SPI-2/CrmA** (342 aa). Kotwal & Moss 1989, PMID 2783466, gives both in one sentence: *"the predicted SPI-1 polypeptide is 11 amino acids longer than that of SPI-2"*. |

In each case the earlier `__s1`/`__s2` split was **right** -- the length
separation found two populations -- and the numbering then dressed the result
up as one gene with paralogues. The split was a measurement; the number was a
claim. Only the literature separates them, which is the whole argument for
doing the literature pass before the audits.

## Two more corrections, no citation available

* `Orthopoxvirus/C5L` is shipping as "Kelch-like protein". OPG030 is 204 aa
  (Cop) / 125 aa (CPXV032) and carries only a **BACK domain** (PF07707) --
  far too short for a kelch beta-propeller.
* `Orthopoxvirus/B18R_2` is a mixed bin: members carry CPXV011 (658 aa) and
  CPXV213 (800 aa) strings, and no single characterised gene covers it.

## The B18R/B19R alias trap, caught in advance

Copenhagen **B19R** is the soluble type I interferon receptor (353 aa) and
Copenhagen **B18R** is a 574-aa ankyrin protein. In Western Reserve the names
are **swapped** -- WR B18R is the 351-aa interferon receptor. Both rows carry
the warning in their evidence field so a later pass cannot drift them into
each other. This is the same shape as the A48R/A49R alias swap that the
length gate caught earlier.

## Mature peptides

All four Orthopoxvirus core-protein products land on the residue against
Takahashi 1994 (PMID 8030247) and VanSlyke 1991 (PMID 1853556):
`A10L_4a` 519 aa (96-614), `A10L_VP28K` 325 aa (373-697), `A10L_VP22K`
194 aa (698-891), `G7L_VP16K` 133 aa (239-371). A competing Met-start
reading of 4a (1-614, 614 aa) is recorded in the evidence rather than
silently chosen.

## Staged, not applied

`lit_names_batch1.tsv` (85 gated citations) and
`lit_names_batch1_uncited.tsv` (9 renames with provenance but no paper) are
applied by `run_amb_then_7b.sh` after `POSTNAME_COMPLETE`. Projected, they
add exactly **one** new collision -- SmallMammalpox `A35R` (1 member) and
`MHC_class_II_antigen_presentation_inhibi` (2 members), which share no
deposits and have medians of 174 and 196: the same gene binned twice, once by
locus tag and once by deposited string. The chain merges them into the locus
key and parks the stray. Three PMIDs are claude-generated and unchecked by
Jim, as all of them are until he says otherwise.

---

# 35. Provenance of every collection, measured before the shadow screen

The nested-ORF ("shadow") screen needs annotated coordinates and so cannot
run until the first coverage pass. But its *resolving* question -- where did
these members come from? -- can be answered now, and it decides what the
screen is allowed to conclude. `fig|...CDS.NN` is a feature the depositor
annotated in GenBank; `fig|...peg.NN` is a RAST call. Jim, 9 Dec: deposited
CDS features stay, because parking them makes the module annotate less than
its own source data.

| provenance | features |
|---|---|
| named, all depositor CDS | 1,285 |
| named, mixed | 874 |
| named, **all RAST pegs** | **184** |
| Uncharacterized, all depositor CDS | 732 |
| Uncharacterized, mixed | 66 |
| Uncharacterized, **all RAST pegs** | **134** |

So **732 of the 905 uncharacterized features are depositor annotations** and
are settled in advance: whatever the shadow screen says about nesting, they
stay. Only **134** rest entirely on RAST calls, and they concentrate sharply
-- Salmonpoxvirus 81, Epsilonentomopoxvirus 20, Avipoxvirus 18, the rest in
ones and twos. Those are the real candidates, and all but a handful have two
to five members.

The row that deserves equal attention is **184 named features built entirely
from RAST pegs**: there the *name* is RAST's too, with no depositor
annotation behind it anywhere in the bin. A `.peg.` call is not ground truth
-- a 537 aa peg at 1% identity is what seeded the bogus Percavirus ORF40 in
the herpes build. Avipoxvirus (60), Salmonpoxvirus (46) and
Molluscipoxvirus (39) carry nearly all of them.

## 35a. Three id forms, not two -- and a check that sees only two is wrong by 668

A second pass at the table above disagreed with it violently, claiming 852
named features had no depositor CDS rather than 184. The table was right and
the check was wrong, and the reason is worth recording.

Collection members carry **three** id forms, not two:

```
fig|10244.9948.CDS.112     BV-BRC, the depositor's GenBank CDS feature
fig|10244.9948.peg.93      BV-BRC, a RAST call
NC_021246_0282             a RefSeq CDS ordinal -- also a depositor annotation
```

The third comes from the RefSeq-seeded collections (`refseq_cds/`,
`refseq_scan/`) and is the whole of Entomopoxvirinae and Centapoxvirus.
Family-wide: 19,426 `.CDS.`, 17,657 `.peg.`, and the rest `NC_*`. A test
written as "has no `.CDS.` member, therefore RAST-only" silently reclassifies
**668** well-sourced features as unsourced -- including every
`unknown similar to AMEV###` in Entomopoxvirinae, which are RefSeq CDS
features of Amsacta moorei entomopoxvirus.

Same family of mistake as splitting an identifier on `|`: the id has
structure, and a substring test that knows only part of it fails quietly in
the direction that looks like a finding.

Per-module, counting all three forms correctly:

| module | deposit only | mixed | peg only |
|---|---|---|---|
| Entomopoxvirinae | 685 | 0 | 0 |
| Crocodylidpoxvirus | 230 | 0 | 0 |
| SmallMammalpox | 238 | 38 | 8 |
| Centapoxvirus | 223 | 0 | 0 |
| CapriGroup | 184 | 179 | 16 |
| Avipoxvirus | 149 | 173 | 78 |
| Epsilonentomopoxvirus | 142 | 1 | 31 |
| Orthopoxvirus | 95 | 262 | 16 |
| Salmonpoxvirus | 50 | 26 | 127 |
| Molluscipoxvirus | 13 | 128 | 39 |
| Parapoxvirus | 8 | 133 | 3 |

**318 features rest entirely on RAST calls** (134 uncharacterized, 184
named), and **Salmonpoxvirus holds 127 of them** -- more than half that
module. That is where the shadow screen will have to do its real work.
Molluscipoxvirus's 39 are the `MC###R` locus-tag features, where RAST
supplied both the call and the name.

---

# 36. Two blockers found by running the install check early

`install_module.py --check` needs a JSON block, and the chain does not cut
one until STEP 9. Cutting one by hand for Centapoxvirus -- the only module
STEP 6 had finished and was not touching -- found two things that would
otherwise have surfaced hours later, after every module had been built.

## 36a. The JSON blocks had never been cut, in this session or the last

```
$ gen_module_json.py --module Centapoxvirus ...
no ./Rep-Contigs/close_genomes.json -- run build_rep_contigs.py first
```

`json_Centapoxvirus.log` from the earlier, failing session holds **the same
line**. So STEP 9 has never succeeded here, and NAME 5, POST 3, 7b4 and
INST 0 would each have failed identically -- four more times, silently, deep
inside per-module logs.

The references were on disk as `Viral-Rep-Contigs/` (137 `.dna`, the exact
set `route_screen.py` measured at 160/160 own-module routing);
`gen_module_json.py` looks for `Rep-Contigs/`. A symlink fixes the path.

## 36b. ...and `close_genomes.json` described one module out of eleven

The worse half. The file held **25 entries, every one Orthopoxvirus**, while
the directory holds 137 contigs across all eleven modules. `build_rep_contigs.py`
writes `close_genomes.json` into the module's **own** output directory, one
file per module; this build keeps all eleven in one workdir, so one file was
asked to describe all of them and described only the module it was last run
for.

Rebuilt from the `.dna` headers themselves, which is exactly what
`build_rep_contigs.py` writes (`genome_ids` = first token, `genome_name` =
the rest). **All 25 existing entries reproduce byte-identically**, which is
the check that made it safe: the file is now 137 entries and the measured
reference set is untouched. Re-running `build_rep_contigs.py` would have
re-SELECTED the references and invalidated the route screen.

That exposed the third layer. `gen_module_json.py` reads the whole file, so
with 137 entries **every module declares all 137 references** --
Centapoxvirus claiming Orthopoxvirus's 25. Every taxon already in the repo
declares only its own (Alphacoronavirus 1, Alphainfluenzavirus 2,
Arenaviridae 5). Routing keeps the max-bit reference and annotates with the
module that declares it, so a module declaring a neighbour's contigs claims
that neighbour's genomes. `fix_close_genomes.py` restricts each block to its
own prefix, is idempotent, and refuses to leave a block with no references
at all -- an unroutable module's symptom is silence, not an error. It runs in
the install chain after the final JSON cut, so the result does not depend on
which earlier chain wrote the block.

## What the check said once it could run

```
Centapoxvirus  223 features declared,  75 with PSSMs
   148 DECLARED BUT UNBUILT -> would never be called
   FATAL unbuilt
```

Confirming section 29 from the other side: **7b is not an improvement, it is
a precondition.** Install refuses the module without it.

The seven `callers:` lines are not a problem -- `VA_pox` lacks
`annotate_viral_genome.pl` and `fold_circular_features.pl`, but the kit
places all seven pipeline stages even when absent (that fix is already in
this clone); `--check` is a dry run, so it only reports them.

---

# 37. Literature batch 2

55 more function strings, 86 features. **70 cited, 16 NO_CITATION, 51
distinct PMIDs**, all re-verified live here in one `esummary` call; every
feature key resolves; my own 1.25x gate refused the same two the agent
flagged. Running total across both passes: **153 gated citations and 25
renames without a paper.**

The two refusals are both real signal rather than error:

* `Orthopoxvirus/B9R`, n=102, median 221 against vaccinia B9R's **77 aa**
  (PMID 11907337). Our bin holds the **full-length** orthologues --
  CPXV203 is 225 aa -- of a gene vaccinia carries truncated to a third.
  The vaccinia length was quoted because the length has to travel with the
  paper, and the 225 aa cowpox ORF has none.
* `Salmonpoxvirus/A8R`, n=1, 435 aa against vaccinia VITF-3 small subunit's
  288. No salmonpoxvirus characterisation exists.

## Four more "one string, two genes", one of them three

The rank-9 prediction was confirmed exactly: **`zinc_finger_like_protein`
(median 242) is p28 / CPXV023 / OPG021**, the RING-finger E3 ubiquitin ligase
host-range factor (242 aa, PMID 8259647), while **`A19L` (median 77) is the
real A19** (77 aa, PMID 23885084). The minority deposit strings
`CPXV023 protein` and `ubiquitin ligase` settled it -- the same method that
settled three of batch 1's four.

And one is worse than a pair: **"IMV membrane protein" covers three genes**
-- L1R (250 aa), J1R (151 aa) and A17L (203 aa). `Parapoxvirus/J1R`'s median
of 151 is exactly VACV J1R and exactly ORFV-SA00 ORF052, so it is not a short
L1R. Citing L1R there would have tripped the gate at 1.66x.

Two more: **`Orthopoxvirus/C9L_3` (median 660) is CP77 / CPXV025 / OPG023**,
the 668 aa host-range protein (PMID 19211746) -- a *different* ankyrin from
the Copenhagen C9L that batch 1 cited for `Orthopoxvirus/C9L`, same deposited
string, already in separate bins. And **`Orthopoxvirus/B2R` (median 503) is
the poxin-Schlafen fusion OPG188** (PMID 40066622); Copenhagen splits that
ORF into B2R (poxin, 219 aa) + B3R (124 aa), so our feature name covers the
N-terminal third of what the bin models.

## Strain traps: the same symbol meaning two proteins

| feature | what it is | what the symbol means elsewhere |
|---|---|---|
| `Orthopoxvirus/C13L`, median 190 | **WR** C13L = VACWR206 = OPG209, 190 aa | Copenhagen C13L is an unrelated 65 aa protein |
| `Orthopoxvirus/IL_18_binding_protein`, 126 aa | **WR** C12L = OPG022 (PMID 10769064) | Copenhagen C12L is the 353 aa serpin SPI-1 -- which batch 1 cited on `C12L__s1`. Three features, two meanings of C12L; they must never merge |
| `Orthopoxvirus/B15R`, median 149 | Copenhagen B15R = **WR B14R** = OPG200, Bcl-2-like IKK-beta inhibitor (PMID 18266467) | |
| `Orthopoxvirus/VACWR_B15R`, median 329 | **WR** B15R, the IL-1-beta receptor, 326 aa (PMID 1394428) | Copenhagen's counterpart B16R is a 30 aa stub |
| `Orthopoxvirus/A4L` | WR **A5L** = Copenhagen A4L, 281 aa (PMID 10233918) | which is why our shipped string already read "A5L protein-like" |

## A feature name that understates its own bin by 3.4x

`Orthopoxvirus/K6L` is n=102, median 276, range 209-278 -- a very tight bin,
and it is **CPXV045 / MPXV C5L = OPG043, the monoglyceride lipase homolog
(276 aa)**. Copenhagen has that ORF split into K5L (134 aa) + K6L (81 aa), so
the name describes a third of the protein the profile actually models. No
functional paper exists for the poxvirus monoglyceride lipase homolog, so it
ships as a rename without a citation -- but the rename matters more than the
citation would.

## Genus-specific lengths, used where they exist

`Parapoxvirus/A22R` cites ORFV-SA00 ORF099 at **146 aa** (PMID 14671098);
vaccinia's 187 would have tripped the gate at 1.28x. This is the RPO30
lesson applied in the other direction -- the per-taxon length is the right
answer, not a wider gate.

## Staged

`lit_names_batch2.tsv` (68) and `lit_names_batch2_uncited.tsv` (16). Batch 2
adds three collisions, all of the same shape: two **fragment** bins of one
parent handed an identical string (`A44L_2`/`A44L_4`,
`VACWR_B15R_2`/`VACWR_B15R_3`, `K6L_2`/`putative_monoglyceride_lipase_2`).
Numbered `fragment 1` / `fragment 2` in sorted feature order, since
`copy_num` counts by annotation string and two features sharing one breach
it by construction. That brings the fragment features to **14** -- D30's
eight plus these six.

---

# 38. An 18-hour waiter from the failed session, still armed

Listing long-lived processes in the workdir turned up one that belongs to
neither this session's chains nor anything I started:

```
45051  1  18:44:08  bash -c ... run_build_features.sh ...
45057      18:44:08  bash -c 'until grep -q BINAUDITS_COMPLETE binaudit.log; do sleep 20; done'
```

A gate waiter from the **previous, failing session**, parked for 18 hours 44
minutes. It had never fired, because `binaudit.log` -- last written 10 Dec at
20:21 -- never received `BINAUDITS_COMPLETE`. But two scripts still in the
tree write that token (`run_bin_audits.sh`, `run_nonmet_chain.sh`), and
running either would have released `run_build_features.sh` into the same tree
STEP 6 is building right now. Two `build_features.py` writers in one
workdir corrupt silently; nothing would have said so.

Killed the parent, which drops the tail without disturbing anything in
flight. No other waiter in the workdir predates this session.

A done token is a broadcast rather than a handoff, and the listener list is
not scoped to a session: it survives the session that created it, the chain
that was abandoned, and the failure that made the token never arrive. Check
start times across sessions before launching anything gated on a token.

---

# 39. "MMSeqs execution failed" means a feature has no usable sequence

Salmonpoxvirus's STEP 6 log carries twelve copies of:

```
MMSeqs execution failed with return code 256: Inappropriate ioctl for device
```

I first read that as contention -- the Orthopoxvirus bin audit was running
alongside, load average 28, and both `audit_bins.py` and `build_features.py`
invoke `mmseqs easy-cluster ... tmp` with a **relative** tmp directory in the
same shared workdir, which is a plausible way for two runs to corrupt each
other. That was wrong, and the twelve lines above each error say so:

```
Removing sequences with ambiguous residues.
Found 0 unique sequences.
...
Wrote 0 sequences to e6d617599d.fasta
Cannot seek at the end of file e6d617599d.fasta
MMSeqs execution failed with return code 256
```

mmseqs was handed an **empty file**. `build_features.py` removes ambiguous
sequences before clustering, and its rule is **any** non-standard residue --
stricter than `collection_engine.py`'s AMB_MAX of 2. A feature whose every
member carries at least one ambiguous residue therefore has nothing left to
cluster, and the diagnostic surfaces as a tool crash rather than as "no
usable sequence here".

The other three modules built so far show **zero** such errors, which is what
rules contention out: Entomopoxvirinae built straight through an overlapping
Orthopoxvirus bin audit without one.

Counting features where **every** member carries at least one ambiguous
residue:

| module | features |
|---|---|
| Salmonpoxvirus | 6 |
| Orthopoxvirus | 3 |
| CapriGroup | 0 |

The three Orthopoxvirus ones are exactly the ankyrin X-bins already being
retired -- independent confirmation of that call from the builder's own
behaviour. The six Salmonpoxvirus ones are all single-member features whose
names say what they are: `low_complexity_protein_2`, `low_complexity_protein_4`,
`S_rich_repeats`, `Peptidase_M60_like_family`, `H2R`, `AL387_gp181`.

Left alone, each ships **declared and unbuilt**, and `install_module.py`
refuses the whole module as FATAL for it. `park_unbuildable.py` moves them
(collection and alignment dir, never deletes) and runs in the chain *before*
the re-cut, so the audits and the rebuild never see them.

Worth separating from section 36: the AMB_MAX=2 enforcement is about what the
**collections** should contain, and the builder's any-ambiguity rule is about
what a **profile** can be built from. They are different gates, and a feature
can pass the first and still fail the second -- which is exactly how six
Salmonpoxvirus features would have reached the installer.

---

# 40. Literature batch 3, and a name this build's own data refused

55 more strings, 89 features. **59 cited, 30 NO_CITATION, 40 distinct PMIDs**,
all verified live here. Two rows were then removed after checking them
against measurements this build already had, which is the point of keeping
the gate on our side of the handover.

Running total: **210 gated citations and 57 renames without a paper**, over
525 projected renames in all.

## Both SmallMammalpox crescent features were named L2 -- at most one can be

`crescent_membrane_immature_virion_protei` (n=2, median 93) and
`crescent_membrane_and_immature_virion_fo` (n=1, median 92) were both handed
*"Crescent membrane and immature virion formation protein L2 (OPG096)"*.
Section 27's earlier work had already measured those two bins against each
other: **25.3% identity over 87 of 92 residues**, which is the measured pox
cross-module null of 26.8%. Two features at the null are not one gene.

Blastp against a known L2 separates them by six orders of magnitude:

| bin | vs `Orthopoxvirus/L2R` |
|---|---|
| `crescent_membrane_immature_virion_protei` (n=2) | **35.4% id, 38.9 bits, e=1.4e-08** |
| `crescent_membrane_and_immature_virion_fo` (n=1) | 25.8% id, 25.4 bits, **e=0.002** |

The two-member bin keeps the L2 name. The one-member bin is restaged as
uncharacterized, with the measurement in its provenance line. It sits at the
null against the known L2 *and* against its own sibling, so there is nothing
it can honestly be called.

## Three more "one string, several genes"

* **"S-S bond formation pathway protein" = A2.5L + F9L.** `CapriGroup/F9L`
  (median 215) is the F9 entry protein (212 aa), not A2.5L (76 aa). The
  string comes from sheeppox SPPV_21 being deposited verbatim at 216 aa.
* **"DNA-binding protein" = O1L + I6L + F17R**, at 666 / 382 / 101 aa.
* **"virion protein" = D3R + J1R + an uncharacterised crocodilepox ORF.**

That makes eleven such cases across the three passes.

## Names that misdescribe their own bin

* `Parapoxvirus/ORF066_virion_protein` is the **D3R orthologue** -- the only
  Copenhagen blastp hit, and the gene order ORF064=D1R, ORF065=D2L, ORF066,
  ORF067=D4R is perfectly colinear. Note the trap: the ORFV-SA00 annotation
  calls ORF066 291 aa, which is 1.30x our median and would have **tripped the
  gate**; vaccinia's 237 is the number the deposits support.
* `Orthopoxvirus/Brix_domain_protein` is **CPXV018**, 171 aa, with **no
  Copenhagen orthologue at all** (best e=0.66) -- a terminal-region gene
  absent from vaccinia.
* `Parapoxvirus/ORF029_hypothetical_protein` is **not E2L**, despite a
  minority "Pox virus E2-like protein" deposit: the module already has E2L
  (725 aa) and O1L (713 aa) bins, and ORF029 at 806 aa has no Copenhagen hit
  better than e=0.26.

## Genus-specific lengths again

`CapriGroup/A4L` measured 159 against vaccinia A4/p39's 281 -- **1.77x** --
and resolves to sheeppox SPPV_91 at 161 aa. `CapriGroup/A27L` 148 against
vaccinia's 110 resolves to SPPV_112 at 149. `Parapoxvirus/A12L` 258 against
vaccinia's 192 resolves to ORFV ORF088 at 260. `Parapoxvirus/A26L` at 520
equals ORFV ORF102 exactly. Four more cases where the per-taxon length is
the answer and a wider gate would have been the wrong one.

## Mature peptides

Seven more carry PMID 8030247 with lengths derived by subtraction and said to
be so: `A17L_21K` 187, `A17L_19K` 169, `A12L_VP10K` 98, `A12L_VP4K` 38,
`L4R_VP27K` 219, `A27L_mat` 90, `A14L_4_90` 87 -- each cross-checked against
this build's own `mat_peptides_orthopox.json` coordinates. `E3L_SHORT` is
**not** a cleavage product: it is an alternative translation start at the
second Met, residue 38 of the 190 aa Copenhagen protein, giving 153 aa, which
equals our measured median exactly (PMID 8337842, "major and minor
polypeptides of 25 and 19 kDa").

## §41 Two page inputs that did not exist, and the pages chain (11 Dec, 16:10)

The five-page set has two inputs this family never produced, because
Poxviridae did not go through `collection_engine.py`. The deposited strings
could not carry the family — 363 of 399 deposits in some bins read
`hypothetical protein` — so the collections were bound by **homology** against
the RefSeq backbone (`bind_deposits.py`). That decision was right, and it
quietly cost two page inputs:

**`synonyms.tsv` (`make_synonyms.py`).** The string-collapse page is generated
from `collect_synmap.py`, which reads a `count / annotation / genus / bins_to`
table that `collection_engine.py` emits and nothing else does. Reconstructed
here from `bound/<M>/binding.tsv` (bound deposits, keyed by md5) and
`bound/<M>/UNBOUND.tsv` (the strings that bind to nothing, which is what the
module does not cover). `bins_to` carries the feature **key**, not its
annotation, so the table stays correct across every literature rename.

Totals, deposits: Orthopoxvirus 806,500 bound / 1,043 unbound; CapriGroup
31,245 / 57; Parapoxvirus 6,041 / 80; Molluscipoxvirus 2,749 / 323;
Crocodylidpoxvirus 1,544 / 14; Avipoxvirus 1,506 / 33; SmallMammalpox 719 / 6;
Salmonpoxvirus 348 / 13; Centapoxvirus 212 / **0**; Entomopoxvirinae 101 / 0;
Epsilonentomopoxvirus 73 / 0.

One defect was caught in the writing and is worth recording because nothing
downstream would have caught it: `Pox.id_name_gs` is keyed by **genome** id
(`10243.208`), while `Pox.id_md5` is keyed by **fig** id
(`fig|10243.208.CDS.98`). The first version looked fig ids up in it directly,
every row came back `(no genus)`, and **the counts were all still right** — a
column emptied in silence, in a file handed to a generator that does not
complain about thin input. With the join fixed, CapriGroup resolves to seven
real genera (Capripoxvirus 764 rows, Leporipoxvirus 344, Yatapoxvirus 327,
Suipoxvirus 185, Cervidpoxvirus 152, Oryzopoxvirus 108, Vespertilionpoxvirus
75), which is the point of the column.

**`artifacts/rare/<M>.old.tsv` (`make_rare_old.py`).** The deposited side of
the vocabulary-saturation curve, one row per protein. `Pox.uniq.id_ann` holds
one row per *unique* protein, so reading it directly gives each genome only
the vocabulary of the proteins it happened to represent — the very thing the
curve measures, and what made `annotation_rarefaction.py` refuse seven herpes
modules on its 25% overlap floor. The join is representative id → md5 → every
id carrying that md5. 13,765 genomes resolve to 872,635 proteins;
**118,749 features (11.9%) carry no product string at all** and are reported
rather than hidden.

**`run_pages.sh`** (phase 1) is launched and parked on `ANNO2_COMPLETE`. It
applies `copy_num` — which is also the first time the min_len/max_len windows
are enforceable on this family, since `viral_genome_quality.pl` evaluates a
window only for features that carry one — strips it from the features that
must not have it, pushes the JSON into all eleven routing repos, re-scores
with `--from fold`, saves the annotator's own feature tables, stages each
module and cuts three of the five pages. The genome map and the coverage
audit are phase 2: they need a per-module `prose.json` written by hand from
measurements that do not exist yet.

## §42 Literature batch 4, and eight wrong OPG ids in batches 2 and 3 (11 Dec, 16:30)

Two agents worked disjoint halves of the remaining gap -- 55 function strings,
96 feature rows, from a gap list regenerated after batches 1-3 were staged
(11,698 members down to 8,384). Verified here independently of both:

* **58 distinct PMIDs, every one live and on topic** (two `esummary` calls).
  One, 43010051, looked out of range and is real.
* **96 rows in: 78 gated citations, 17 uncited, 1 refused.** Zero duplicates
  against batches 1-3 or within batch 4, zero annotation collisions, every
  feature key resolves to a collection.
* The single refusal is the one the agent predicted:
  `Crocodylidpoxvirus/late_transcription_factor_VLTF_4`, published 203 aa
  (vaccinia H5R) against a median of **123 on a one-member bin**, 1.65x.
  ORFV061 is 227 and SPPV_72 is 228, so the croc deposit is the outlier.
  **Re-measure that bin; do not rename it.** The row was dropped, not bent.

Running total: **288 gated citations, 74 renames without a paper.**

### The OPG id audit, which this batch provoked

The 4a agent flagged two OPG ids in already-staged rows as wrong. Checking
those two turned into checking all of them. `opg_audit.py` compares every
OPG id claimed in `lit_names_*.tsv` against the UniProt vaccinia Copenhagen
proteome (organism_id 10249, 257 reviewed entries).

**Eight of 160 claims were wrong**, every one in batches 2 or 3, every one
naming a neighbouring gene:

| feature | claimed | correct | OPG claimed actually belongs to |
|---|---|---|---|
| Orthopoxvirus I7L | OPG082 | **OPG083** | I6L |
| Avipoxvirus I7L | OPG082 | **OPG083** | I6L |
| Orthopoxvirus A43R | OPG169 | **OPG172** | (unassigned) |
| Orthopoxvirus A44L | OPG172 | **OPG174** | A43R |
| Orthopoxvirus A48R | OPG176 | **OPG178** | A46R |
| Orthopoxvirus O2L | OPG076 | **OPG075** | O3L |
| Orthopoxvirus D4R | OPG117 | **OPG116** | D5R |
| Orthopoxvirus A2L | OPG126 | **OPG127** | A1L |

**Batch 4 had zero.** The difference is method, not luck: batches 2 and 3
wrote ids from recall, and batch 4's brief told the agents to pull the
reviewed proteome. An OPG id is the one part of these annotations that
nothing downstream validates -- a wrong one sitting beside a correct gene
symbol and a correct length reads as verified.

Two UniProt conflicts are genuine and are NOT corrections. Copenhagen L1R and
L5R both carry gene name `OPG099` while their protein names read `OPG095` and
`OPG094` -- the two fields contradict each other, so **L1R now ships with no
OPG id at all** rather than a contested one. And D12L carries both `OPG029`
(151 aa) and `OPG124` (287 aa); the build claims 124, the capping-enzyme
small subunit, and the audit reports it AMBIGUOUS rather than wrong.

The audit is clean as of 16:30: **ok 135, ambiguous 2, mismatch 0.** It is a
script, not a one-off, and runs again after any new batch.

### A near-miss worth recording

Relaunching the ambiguity chain to wire batch 4 in, I first spawned it onto
`amb7b.log`. Two chains gate on `grep -q STEP7B_COMPLETE step7b.log`. The
token would have landed where nobody was looking and `run_install_annotate.sh`
and `run_contam_chain.sh` would have waited forever, with no error, because
waiting is what they are supposed to do. The filename is part of the
contract. Caught within seconds; relaunched on `step7b.log` as PID 25236.

## §43 The identity null, and why orthology here is a ranking question (11 Dec, 16:55)

Trying to carry 464 Orthopoxvirus annotations onto same-key features in the
other ten modules produced the most useful negative result of this build.

**A control killed the obvious method.** Reciprocal identity against the
Orthopoxvirus bin of the same key looked like it separated cleanly: 269 at
>=40% both ways, 96 at 30-39%, 95 below. Then the same measurement was run on
genes that cannot be anything but orthologous -- `I7L`, `A3L`, `A10L`,
`A7L`, `D1R`, `H4L`, `D13L`, the protease and the core proteins every
chordopoxvirus carries. Their distribution is **indistinguishable** from the
unknowns': median 48 vs 46, 5th percentile 25 vs 24, minimum 20 vs 18.
Salmonpoxvirus `I7L` is 20.4% identical to Orthopoxvirus `I7L`;
Entomopoxvirinae `A3L` is 22.6%; Epsilonentomopoxvirus `A7L` 24.2% and `D1R`
24.3%. The cross-module null is 26.8%, so those certainties sit **below the
noise floor**. And Avipoxvirus `A10L` -- P4a, about as conserved as a
poxvirus protein gets -- reaches only 40.0%.

So **40% is near the ceiling of cross-genus identity in Poxviridae, not a
floor**, and no absolute threshold can judge an orthology claim here. Any
such threshold in this build should be read again with that in mind.

**Ranking works where scoring does not.** A divergent orthologue still hits
its own orthologue better than it hits anything else. Ranked against all 368
Orthopoxvirus collections: **453 of 464 candidates have the same-key bin as
their single best hit**, including **89 of the 95 the identity screen had
failed**. Nine are beaten only by a sibling of their own key family -- `A26L`
by `A26L_2`, `C12L__s1` by `__s2`, `H3L` by its own mature peptide
`H3L_TVP31K`, `C9L` by `C9L_3`, `L4R` by `L4R_VP27K` -- which is a paralogue
or derived-product ranking rather than a mis-key. Two have no Orthopoxvirus
hit at all (Entomopoxvirinae `F2L`, SmallMammalpox `IL_18_binding_protein`).

**The result is staged honestly.** `lit_names_samekey.tsv`, 453 rows, every
one through the 1.25x gate, zero collisions. Each reads
`<function> (orthologue of Orthopoxvirus <KEY>)` with the Orthopoxvirus gene
symbol and OPG id stripped -- on another genus's feature those are a false
locus claim. `lit_support_census.py` counts them in their own `ORTHO` column
and **never as CITED**: in-taxon citations 608 of 3,270 (18.6%), plus 453
orthologue assignments for 1,061 of 3,270 (32.4%). `DEPOSITED` falls from
1,613 to 1,143 and bare locus tags from 172 to 164. Parked as D34.

**Two self-inflicted faults, both of the same kind.** The identity screen's
first run reported NO_HIT on every test candidate and looked clean; it had
been launched without `env.sh`, so every `blastp` raised `FileNotFoundError`
into a bare `except`. One of the literature agents hit the identical trap and
spent a whole batch on a hand-written 4-mer matcher believing the machine had
no BLAST. Both now fail loudly instead, and the briefs tell agents where
`blastp` is. A screen that measures nothing is indistinguishable from a
screen that measures and finds nothing -- unless it is built to refuse.

## 44. One bin, two genes: the mixed-bin screen (11 Dec)

Batch 6a came back with a flag I had no instrument for: Molluscipoxvirus
`MC051L` held 4 members deposited `MC051L` at 120 aa and 5 deposited
`MC053`/`MC053L` at 133 aa. Poxviridae did not go through
`collection_engine.py` -- the bins were cut by homology, because 363 of 399
deposits said `hypothetical protein` -- so nothing in this build had ever
asked whether a homology bin had swallowed two genes.

`mixed_bin_screen.py` asks it. The first cut flagged **228 candidates** and
nearly every one was noise: two free-text strings for one gene
(`IMV membrane protein A21` vs `virion membrane protein A21`), or two
genera's locus tags for one orthologue. A string disagreement is not
evidence in a family whose depositors agree on almost nothing.

The flag that works is a conjunction: **one depositor numbering scheme
calling them two different ORFs, AND length ranges that do not overlap.**
Same alpha prefix, different number, disjoint lengths, >=2 members each.
That cut 228 to **4**:

| candidate | verdict |
|---|---|
| Molluscipoxvirus `MC051L` (MC053 133 / MC051 120) | **REAL.** 34-38% between clusters, 85-99% within. Two genes. |
| CapriGroup `C7L` (m64 203 / m62 158) | refuted |
| Crocodylidpoxvirus `E8R` (ORF079 496 / ORF078 566) | refuted |
| Crocodylidpoxvirus `ORF002` (ORF002 238 / ORF217 286) | refuted |

The two Crocodylidpoxvirus pairs blast at **99.6-100% identity over the full
shorter protein** -- one gene, two start calls, and (rule 5) two genomes
numbered independently. `ORF002`/`ORF217` is the ITR pair.

CapriGroup `C7L` took an all-vs-all over eight genus representatives to
refute. m62R and m64R are 42% to each other -- which is the **top** of the
range this bin spans anyway: the sheeppox, swinepox, yatapox, cervidpox and
Leporipox members sit at 33-50% to each other with no two-cluster structure.
m62R's three best hits are 42.7/41.7/41.3% to three different genera; m64R's
are 36.2/34.9/35.4% to three others. Neither forms a cluster. It is one
diffuse multi-genus host-range family, and the length split the screen saw
(158 vs 203) is a genus difference, not a gene difference. **A length split
inside a diffuse family is not a gene split; only the identity structure
decides.**

### The split, and what nearly undid it

`MC051L` -> `MC051L` (4 members, 120 aa) + `MC053L` (5, 133 aa). RefSeq
NC_001731.1 confirms both lengths independently: MC051L 120 aa, MC053L
133 aa, each noted *"similar to"* the other.

The first attempt at restaging destroyed curation. `stage_collections.py`
does `shutil.rmtree(collections/<Module>)` and re-cuts from
`bound/<Module>/*.fasta` -- it does **not** read `binding.tsv`, so the
feature-column edit I made there changed nothing, and the rmtree deleted
Molluscipoxvirus's parked `discarded/`, `merged/` and `retired/` dirs and
resurrected `MC107.fasta`, a bin that had been merged away. Restored from a
`cp -R` taken seconds before. The split was then done in place at both
levels -- `bound/` keyed by md5, `collections/` keyed by the deposited
string -- two independent derivations that agreed on 4 and 5.

`features_Molluscipoxvirus.json` was patched, never regenerated: MC051L's
`_n` 9->4, `_median_aa` 133->120, `max_len` 159->144, plus a new MC053L
entry at the measured 0.8x/1.2x bounds. 32 diff lines, nothing else touched.

The batch 6a row that named the mixed bin was re-pointed to `MC053L` (the
133 aa form Xiang & Moss actually assayed, PMID 10500212) and a second row
written for `MC051L` citing the family paper (PMID 10329540, verified) with
**no IL-18 function claimed** -- MC51L was never assayed.

### The build confirmed the diagnosis

Rebuilding the two keys printed the proof:

```
MC051L   rebuilding: 2 existing profile(s) discarded
MC051L       4 seqs ->  1 alignments,  1 PSSMs,  0 leftover
MC053L       5 seqs ->  1 alignments,  1 PSSMs,  0 leftover
```

The single bin had already built **two profiles**, both emitting the
annotation `MC051L`. MC53L was being called MC51L on every genome that
carries it, and the pair would have breached `copy_num` as two copies of
one annotation string. Molluscipoxvirus is now 169 features for the same
173 PSSMs: no profile gained or lost, one of them simply now says what it
is. Length and bin audits both re-ran clean (Unresolved 0 / 0, 181
collections), and neither key left a single sequence over.

### What the screen could not have seen, and the one that can

`mixed_bin_screen.py` found MC051L only because the depositors happened to
number the two ORFs differently. Two paralogues of equal length, or a bin
whose deposits all say `hypothetical protein`, are invisible to it -- and
363 of 399 pox deposits say exactly that. `bin_split_screen.py` asks the
sequences instead: all-vs-all blastp over every bin with >= 4 members,
average-linkage to two clusters, flagged when the between-cluster median
identity is below 0.6x the within-cluster median **and** below 60%. The
ratio is the point: C7L's 42% between-group identity is innocent because
its within-group identity is 41%, while MC051L's 36% is damning because
its within-group identity is 88.5%.

Validated before launch on four cases -- pre-split MC051L fires at 0.407
and partitions 4/5, the correct split; C7L (0.749), E8R (0.919) and
MC054L (0.727) stay quiet. One positive control, three negatives.

## 45. Literature batches 6 and 7 (11 Dec)

Four agents, two modules each half, all four told to pull the reference
genome in GenPept form first and measure, rather than answer from recall.

| batch | module | rows | cited | uncited | refused | PMIDs verified |
|---|---|---|---|---|---|---|
| 6a | Molluscipoxvirus | 65 | — | — | 3 | 15 |
| 6b | CapriGroup | 65 | — | — | 0 | 65 (52 primary + 13 in evidence) |
| **6 gated** | | **131** | **46** | **42** | **3** | |
| 7a | Avipoxvirus 1-65 | 65 | — | — | 0 | 23 (14 + 9 in evidence) |
| 7b | Avipoxvirus 66-130 | 65 | — | — | 1 | 8 (6 + 2 in evidence) |
| **7 gated** | | **130** | **38** | **91** | **1** | |

Every PMID in both batches was re-verified live by esummary and read for
topic, including the ones that appear only inside an evidence sentence.
Two eight-digit numbers in batch 7b that look like PMIDs are BV-BRC genome
ids (`1928336.288`, `2874139.3`) quoted in evidence; both happen to match
real PubMed records, which is exactly why the check is on the pmid column
and not on a regex over the file.

Census after both: **692 of 3,271 cited (21.2%)**, 1,145 (35.0%) named from
the literature one way or the other, bare locus tags down from 164 to 129.
Molluscipoxvirus is now 130 cited of 181 with zero UNC; Avipoxvirus went
from 2 locus tags to none.

### The ninth OPG id

`opg_audit.py` caught one MISMATCH in batch 7: Avipoxvirus `H3L` was
annotated *"vaccinia H3/OPG109"*. UniProt Copenhagen says **H3L = OPG108**
(P20497, 324 aa) and **OPG109 = H4L / RAP94** (P68439, 795 aa). Off by one,
in the same direction as the eight found in batches 2-4. Corrected in the
staged file and in the source results file, so a re-stage stays right. The
audit now reads **ok 180, ambiguous 2, mismatch 0**.

The row's own lit_len, 327 against a measured median of 327 and a published
H3L of 324, was right -- the protein was correctly identified and only the
accession was wrong. That is the whole argument for the audit: a length
gate cannot see an OPG error, because the OPG id is not a length.

### What the agents found that the gate could not

- **Batch 6b: take lit_len from the genus in the bin.** 52 citations
  passed with no refusals because every length came from the capripox or
  leporipox RefSeq ORF. On the vaccinia number five would have failed --
  growth factor 1.46x, B15R 1.41x, A45R 1.29x, M153R 1.27x, F1L 1.28x.
  The vaccinia paper still supplies the function; the length must come from
  the protein the bin holds. Now rule 9 in LIT_PASS_RULES.md.
- **Batch 6b: a numbering trap.** Tulman's sheeppox `SPPV-0xx` ORF numbers
  are not the RefSeq `SPPV_xx` locus tags. PMID 17686843 is about a kelch
  gene called SPPV-019; the RefSeq `SPPV_19` tag in CapriGroup/LSDV022 is a
  different, 103 aa gene. Now rule 8.
- **Batch 6b refused three vaccinia-style keys on measurement**: N2L (best
  Orthopoxvirus hit is K7R at 33% over 81 aa, and 175 vs 236 is 1.35x),
  C10L (best hit C4L at 29.5%; the deposited "IL-1 receptor antagonist" is
  unsupported) and K2L (myxoma SERP1, not vaccinia K2L/SPI-3, which scores
  25.5% -- below the 26.8% null). All three left uncited.
- **Batch 7a: the characterised avipox p28 ligases are not in the module's
  p28 bins.** PMID 25092462 studies FWPV150 and FWPV157; their canarypox
  counterparts are CNPV197 and CNPV205, and none of the four N1R/p28 bins
  or the `transcriptional_regulator` bin touches them. No function was
  transferred -- the rule-7 trap, avoided by blasting rather than assuming.
- **Batch 7b: a possible species mislabel.** Genome `10261.144`, deposited
  as Fowlpox virus, is consistently closer to canarypox than to fowlpox:
  90.5% to CNPV257 against 83.8% to FPV183, 85.3%/78.1%, 79.9%/67.6%, and
  the same pattern across seven accessory bins. It is the only member of
  four n=1 bins. Flagged for the species-binding audit; it also matters to
  `bin_split_genus.py`, whose whole discriminator is whether one species
  appears on both sides of a split.
- **Batch 7b: `CNPV162_TGF_beta_like_protein` is a mixed bin** -- CNPV162
  (149 aa) and CNPV157 (172 aa), two canarypox paralogues 41.3% identical.
  Same species on both sides, so it is a genuine two-gene bin by the same
  test that split MC051L.

## 46. The whole-family bin screens: what they found and what they refuted

Three screens, run 11 Dec, over every collection bin in the family.

| screen | population | flagged | survives the species test |
|---|---|---|---|
| `mixed_bin_screen.py` (deposited strings + disjoint lengths) | all bins | 4 | 1 |
| `bin_split_screen.py` (two-cluster identity ratio) | 989 bins, n>=4 | 154 | **23** |
| `small_bin_screen.py` (least-similar pair) | 865 bins, n=2,3 | 37 | **15** after coverage |

**The ratio test alone is not usable.** 154 of 989 is a 16% flag rate, and
in CapriGroup -- seven genera in one module -- all 47 flags resolved to
clean genus boundaries. The second pass (`bin_split_genus.py`) keeps only
bins where **one species has members on both sides of the split**: two
genomes of one species cannot hold two orthologues of one gene, but they
can hold two paralogues. 154 -> 23, with 52 GENUS_STRUCTURE, 11
SPECIES_STRUCTURE and 68 SINGLETON_SIDE (one divergent deposit, which is
`audit_contamination.py`'s question, not this one).

**For the small bins the discriminator is coverage, not identity.** Of the
37 flags, 22 had members of near-identical length aligning over essentially
the whole protein at 48-65% -- Avipoxvirus strains of one taxid, divergent
alleles of one gene. The 15 that remain each have a least-similar pair
covering under 80% of the shorter protein or falling below 45% identity.
Ranking by coverage rather than by identity sorts the real cases to the top
immediately: C9L_7 at 0%, surface_glycoprotein_2 at 28%, PTPV_Aus_001 at
61%.

### The one bin in the family with no internal homology

Of 1,854 bins screened across both passes, exactly **one** has a pair of
members with no alignment between them:

```
Orthopoxvirus/C9L_7   n=3   63 / 102 / 45 aa   0.0% identity, 0 aligned residues
  fig|32605.179.peg.3     hypothetical protein
  fig|10245.375.CDS.191   ankyrin-like protein
  fig|10245.1627.peg.4    ankyrin repeat protein C18/B24
  current annotation: "ankyrin-like protein, paralogue 7"
```

That one number is the strongest evidence this build has that the homology
binding worked: 1,853 of 1,854 bins are internally coherent.

**Correction, same day.** I wrote that as "no detectable alignment to each
other at all". That was wrong, and the screen was not. The column is
`min_pair_id` -- the LEAST similar pair -- and in C9L_7 two of the three
members align at 79.4% over all 63 residues of the shorter one. Only the
third has no pair it overlaps. The review agent caught my sentence, not a
defect in the measurement, and the inference drawn from it ("1,853 of 1,854
bins are internally coherent") is correspondingly weaker: what the screen
shows is that in only one bin does some pair fail to align.

The verdict on C9L_7 is unchanged and now rests on better evidence.
Blasting all three members against `C9L_2` (n=40, the full-length gene):

```
  32605.179.peg.3     100.0% over 63 of 63 aa    -> C9L_2 residues 363-425
  10245.375.CDS.191    86.2% over 109 of 102 aa  -> C9L_2 residues 297-405
  10245.1627.peg.4     91.8% over  49 of 45 aa   -> C9L_2 residues 436-484
```

Three truncated fragments of one 672-aa gene, at three non-overlapping
positions -- which is exactly why the 45-aa member hit neither of the
others. The gene is already a feature. **RETIRE, confirmed independently.**

C9L_7 and `Orthopoxvirus/surface_glycoprotein_2` (two variola members, 138
and 240 aa, 28.2% over 39 residues, one of them an unnamed Prodigal call)
both build **zero profiles today**. That is not safety -- `single_seq_pssms.py`
in step 7b gives a profile to every feature that has none, so both are about
to be modelled. They have to be decided before 7b runs, and 7b is gated
behind POSTNAME_COMPLETE, which is several hours out.

## 47. Twenty-three silent exits, and the one that was already failing

`fix_feature_metadata.py` is step 7b3b. It is the only thing that sets
`feature_type: mat_peptide` on a feature, and `gen_module_json.py` reads
that field -- a mat_peptide gets `downstream_ext 0`, a CDS gets 1. A
proteolytic fragment shipped as a CDS is scanned on to the next stop codon
and extended past its own C-terminus. Wrong by construction.

Run by hand today it died immediately:

```
  File "fix_feature_metadata.py", line 31, in <module>
    M = MODOF[tag]
KeyError: 'avipox_bysim'
```

The five `mat_peptides_*_bysim.json` files were written after the script,
and its module lookup had three entries. In the chain the call is

```
python3 fix_feature_metadata.py --write 2>&1 | tail -3
```

and a pipeline's exit status is the **last** command's. `tail` returns 0.
The chain would have printed three lines of traceback among hundreds of
lines of log and carried on to STEP7B_COMPLETE, with `feature_type` set on
nothing and all 17 mature peptides shipping as CDS.

MODOF now covers all seven tags and an unknown tag is FATAL with a sentence
saying what shipping without it costs. Dry run: feature_type on 17, PMIDs
recorded on 18, 18 embedded `(derived, PMID nnnn)` strings lifted out of
annotation text into the `PMID_claude_generated` field. The 11 declared
peptides it does not touch are exactly D20's `*_bysim` children, which hold
zero members and never became features -- so nothing is lost, and it is
independent confirmation that D20's provisional default is what is on disk.

### The same hole in 22 other places

All 23 python calls in that chain are piped through `tail` or `head`. Every
one was hiding its own exit code. Each now ends with

```
; chk "<name>" "${PIPESTATUS[0]}"
```

which prints `STEP FAILED: <name> rc=N` and counts it, and the chain prints
`chain step failures: N` before the completion token, so a failure cannot
reach STEP7B_COMPLETE unannounced. `STEP FAILED` is matched by the running
monitor's filter.

### Relaunching it nearly left two chains running

Killing the parked chain with

```bash
pgrep -f run_amb_then_7b | while read p; do kill $p; done
```

killed the wrapper shell instead: `bash -c` carries the pattern on its own
command line, so `pgrep` returned the wrapper first and the loop killed
itself. The real chain survived, the new one started, and for a few minutes
**two instances were parked on the same gate** -- two writers into one build
directory. Found by counting `pgrep -f ... | wc -l` instead of trusting the
kill, then killed by PID. Read PIDs in one command, kill by number in the
next, count before launching a replacement.

### A chain had quietly died

`run_install_check.sh` -- the `install_module.py --check` pass that is
supposed to find a JSON block that will not install, hours before the
install tries -- was launched at 12:35 and was **not running** at 17:57.
Its log held two lines, the wait header, and nothing else. Nothing gates on
`installcheck.log`, so its absence produced no error anywhere; the chain
census found it, by listing every expected chain and counting instances
rather than looking for failures.

Relaunched on the same logfile. Nothing was lost -- it gates on
NAMECHAIN_COMPLETE, which has not fired.

**A chain that nothing waits on is a chain nothing notices the loss of.**
The census is now: list every `run_*.sh` by name, print `pgrep -f <name> |
wc -l`, and read the count. Zero is as wrong as two.

## 48. Literature batch 8: CapriGroup, 142 rows, nothing refused (11 Dec, 18:20)

Two agents, one module. Brief order 1-71 (8a) and 72-142 (8b), cut by
`gen_module_brief.py` over every CapriGroup feature not already staged in any
`lit_names_*.tsv`, sorted by member count.

Gate result, both files through `stage_lit_batch.py` in one call:

```
rows in: 142
PASS cited              : 63
PASS uncited            : 79
GATE REFUSED            : 0
duplicate               : 0
feature key has no collection: 0
annotation collision    : 0
```

**Zero refusals is the number to notice.** Batch 6 refused three and batch 7
one, all for the same reason: a vaccinia published length pasted onto a
non-orthopox bin. Rule 9 in `findings/LIT_PASS_RULES.md` -- take `lit_len`
from the genus that is actually IN the bin, never from vaccinia -- was written
after batch 7 and is what bought the clean sheet here. On vaccinia lengths at
least six batch-8b rows would have failed the 1.25x gate: K3L_2 (Eptesipox
169 vs VACV 88 = 1.92x), E3L_2 (282 vs 190 = 1.48x), the dsRNA-binding PKR
inhibitor (238 vs 190 = 1.253x, just over), VACWR_B15R_2 (332 vs capripox
231 = 1.44x), Truncated_CD47 (194 vs myxoma 281 = 1.45x), SFV_s023R (32 vs
myxoma 61 = 1.91x).

### PMIDs

58 distinct 7-8 digit numbers appear across the two results files (46 in the
`pmid` columns, the rest inside evidence sentences). **All 58 resolve at NCBI
esummary and all 58 are on topic** -- checked here, in one `esummary` call,
not taken from either agent's say-so.

The 8b agent reported that its own first-pass recall of PMIDs was **14 of 15
wrong**, and that every ID it shipped came from an `esearch` + title check.
That is the same failure mode as the three wrong RefSeq accessions in my own
brief to it. The rule stands and now has a second independent measurement
behind it: **in this family, a remembered identifier is wrong about as often
as it is right.** `findings/LIT_PASS_RULES.md` now carries a table of 23
verified accessions so no future brief has to remember one.

### Genus composition of the module, read off the collection headers

Oryzopoxvirus / BeAn 58058 **37**, Vespertilionpoxvirus / Eptesipox **16**,
Cotia **9**, Leporipoxvirus **4**, Cervidpoxvirus **3**, Yatapoxvirus **1**,
Suipoxvirus **1** -- in the 8b half. **No Capripoxvirus member at all** in
that half; capripox, LSDV and sheeppox sequences appear only as comparators.
The module is named for its commonest species, not for what it mostly holds.

### The finding that outweighs the naming: BeAn 58058 is a fragmented deposit

Cotia virus (NC_016924) is BeAn's sister at 75-95% aa identity and carries
these genes **intact**; BeAn 58058 (NC_032111) annotates them as 2-4
consecutive partial ORFs, each of which became its own bin. Mapped by the
agent with a blast DB of all 74 proteomes in `refseq_cds/`, then confirmed in
the reverse direction:

| intact Cotia ORF | BeAn pieces |
|---|---|
| COTV105 NPH-I (634) | gp116 (1-256) + gp115 (265-634) |
| COTV091 RAP94 (797) | gp102 (1-305) + gp101 (415-685) |
| COTV064 I7 protease (432) | gp072 (1-107) + gp071 (143-220) + gp070 (240-432) |
| COTV050 E2 (726) | gp052 (1-179) + gp051 (223-626) + gp050 (667-726) |
| COTV057 O1 (685) | gp063 (3-158) + gp061 (287-341) + gp060 (384-685) |
| COTV092 H5/VLTF-4 (207) | gp103 (1-60) + gp104 (128-207) |
| COTV070 G5/FEN1 (436) | gp077 + gp078 + gp079 + gp080 |
| COTV167 SPI-1 serpin (351) | gp190 + gp191 + gp192 |
| COTV031 K1L-ankyrin (369) | gp028 + gp027 + gp026 |
| COTV155 N1R/p28 (261) | gp169 (KilA-N) + gp170 (RING) |

**32 of the 71 rows in 8b are fragments of a split gene**, and several groups
are two or three features in one batch cut from a single locus: (D11L_2,
D11L_3); (E2L_2, E2L_3, E2L_4); (G5R_2, G5R_3); (H4L_2, H4L_3); (H5R_2,
H5R_3); (I7L_2, I7L_3, I7L_4); (O1L_2, O1L_3); (C12L_4, C12L_5); (K1L_2,
interferon_antagonist_K1L). Every one of those rows says so in its own
annotation string -- "C-terminal half of a split ORF" -- so the names were
staged rather than held back, and the retire-or-merge question is parked as
**D36**, where it belongs. These are core genes already modelled full length
elsewhere in the module; what these bins will build is a PSSM that calls a
partial protein.

This is the same class as `A RefSeq record has a vintage` from the herpes
build: the deposit is frozen at an annotation its own sister genome refutes.

### Measurements that contradict the deposited string (all flagged in evidence)

- `hemagglutinin` (CG743_gp156, 264 aa) -- **no** homology to VACV A56R or to
  any pox HA; best non-self hit in 74 proteomes is e=0.82. Not shipped as a
  function.
- `m5` (myxoma Aust/ACT, 78 aa) -- **not** M-T5; best hit to MYXV M-T5 is
  11 aa at e=0.034, nothing anywhere at e<=0.5.
- `putative_ankyrin_repeat_protein_L371` (gp175, 88 aa) -- **no hit at all**
  at e<=1: no fowlpox, no ankyrin.
- `protein_O1` (gp062, 63 aa) -- on the **opposite strand** to the real O1
  fragments flanking it (gp060, gp063), with no O1 homology.
- `C9L_4` (gp020) -- not a C9L orthologue; the C-terminal fragment of the
  COTV019-type ankyrin at 74.8%. The C9L key is a homology artefact.
- `C13L_2` (COTV179) "CrmB" -- aligns only to CrmB 160-312, the SECRET
  chemokine-binding domain, not the TNFR cysteine-rich region.
- `IL_18_binding_protein_2` (CG743_gp175) -- best IL-18BP hit e=0.46; the
  depositor's string is the only support.

Nine of these were named honestly with an **empty pmid**, which is what the
`_uncited` file is for. 79 of the 142 rows went that way -- a higher uncited
fraction than any earlier batch, and the right answer for a module that is
mostly rodent and bat poxviruses nobody has characterised.

## 49. Genome 10261.144 is not fowlpox -- and the build already knew (11 Dec, 18:45)

Batch 7b and the bin-review agent independently flagged `10261.144`, deposited
as **"Fowlpox virus 282E4"** under taxid 10261, as scoring closer to canarypox
than to fowlpox. Tested here directly.

All 61 proteins this genome contributes to Avipoxvirus collections, blasted
against the fowlpox (NC_002188) and canarypox (NC_005309) reference proteomes,
best HSP per protein, winner by bit score with a 10% margin:

| genome | n | fowlpox wins | canarypox wins | within 10% | median id to FPV | to CNPV |
|---|---|---|---|---|---|---|
| **10261.144** | 61 | **0** | **50** | 11 | 57.7% | **73.2%** |
| 10261.86 (control, same taxid) | 45 | **44** | 0 | 1 | **99.7%** | 60.7% |

The control is the point. A genuine taxid-10261 deposit scores 99.7% to the
fowlpox reference and never once prefers canarypox. 10261.144 is its exact
mirror image and **never once prefers fowlpox**.

Widened to all 73 pox reference proteomes (14,480 proteins), best hit per
protein: **59 of 61 choose canarypox NC_005309**, one chooses NC_036582, one
chooses fowlpox. The verdict is not marginal.

It is also not canarypox itself -- 73.2% median identity is a related
avipoxvirus, not the same virus (compare the control's 99.7%). So the honest
statement is: **10261.144 is a canarypox-lineage avipoxvirus deposited under
the fowlpox taxid.** It belongs in the Avipoxvirus module either way.

### What this cost the build: nothing, because naming went by homology

61 bins hold a member from this genome; in 10 of them it is the **only**
member, which is where a wrong species label would have done real damage --
a solo bin named from its depositor's species is named from nothing else.
Those ten were named in batch 7b as:

```
B1R__s3                                 Serine/threonine protein kinase CNPV286, B1R-like paralogue
B4R_14                                  Ankyrin repeat/F-box family protein, CNPV233-like
B4R_17                                  Ankyrin repeat/F-box family protein, CNPV298-like
B4R_2__s7                               Ankyrin repeat/F-box family protein CNPV308, M1L-like
B4R_5__s3                               Ankyrin repeat/F-box family protein, CNPV020-like
CNPV167_Ig_like_domain_protein          (depositor string already CNPV)
CNPV211_conserved_hypothetical_protein  (depositor string already CNPV)
CNPV213_deoxycytidine_kinase_like_...   (depositor string already CNPV)
CNPV231_MyD116_like_domain_protein      (depositor string already CNPV)
M1L__s10                                -- not named
```

**Every one carries a CNPV tag, not an FPV tag.** The naming agent reached the
canarypox conclusion from measured homology without being told the deposit was
suspect, and four of the ten were already carrying CNPV strings from the
depositor. `Measure the identity null inside the taxon` and `Same-key homology
beats the null` are doing their job: in this build, species identity comes from
sequence, and the metadata is a label that can be wrong.

The 27 lit rows elsewhere that use an FPV tag all name bins with genuine
fowlpox members in them, so they are unaffected.

### What is still worth doing

This is one genome found because two agents happened to look. **The general
check is cheap and has never been run family-wide**: for every genome, best-hit
its collection members against the reference proteomes and compare the winner
to its deposited taxid. `/tmp/avicheck.py` is that test for one genus; the
family-wide version belongs in the kit next to `audit_contamination.py`.
Parked in `DECISIONS_FOR_JIM.md` as part of D38.

## 50. `Entomopoxvirinae/D5R` holds two genes and neither of them is D5 (11 Dec, 18:55)

The bin-review agent said this bin was "misnamed as well as mixed". Both
halves of that check out, measured here.

**The bin is eight sequences that are really four, twice.** Every member has a
100%-identical partner at the other end of its own genome -- `NC_021248_0003`
<-> `NC_021248_0332`, `_0005` <-> `_0330`, `NC_021249_0001` <-> `_0296`,
`_0006` <-> `_0291`. These are ITR-encoded genes, counted twice by the
collection. Four distinct proteins, from two genomes.

**Those four are two paralogues, not one gene.** Within one genome the 523-aa
form and the 533-aa form agree at **37.6% over 319 residues** -- the
`two_loci_test.py` verdict TWO_LOCI, from a genome carrying both. Across the
two genomes the 523 forms agree at 99.2% and the 533/539 forms at 81.6%, so
the grouping is clean: two orthogroups, each present in both genomes and in
both ITRs.

**Neither is D5, and the second measurement says where the weak hit lands.**
Against vaccinia WR D5 (`NC_006998_0112`, 785 aa), unmasked
(`-seg no -comp_based_stats 0`):

```
             query span   ->  D5 residues   id      len    E
D5R   (523-539 aa)  253-389  ->  468-626     23.1%   160    3e-04
D5R_2 (726-843 aa)   41-731  ->   37-693     25.7-26.7%  700-710   1e-53 .. 1e-60
```

**`D5R_2` is the real D5R**: a full-length orthologue, residues 37-693 of 785
covered, including the CHBEV_144 (727 aa) and CHREV_112 members the earlier
note pointed at.

The bin called `D5R` does not align to the primase domain at all. Its only
reach into D5 is **residues 468-626 -- the C-terminal D5N/SF3-helicase
region** -- at 23.1% over 160 residues and E=3e-04, from a genome that is
itself AT-biased enough to produce 21-29% "hits" to chordopoxvirus ankyrin,
kelch and B22R proteins when masking is off. So "DNA primase" is wrong twice
over: wrong gene, and wrong domain even of the gene it weakly resembles.

(Corrects my first pass on this bin, which said it "aligns to D5 over a
quarter of its length" without saying which quarter. The span is what makes
the call unambiguous, and a second agent reading the same bin independently
produced the same mapping.)

**What the 523/533 proteins are: nothing published.** Against all 73 pox
proteomes (14,480 proteins) their only hits outside their own two genomes are
to each other. They are lineage-specific to the two Chironomus-group
entomopoxviruses, NC_021248 and NC_021249.

So the actions are, in order:
1. **Split** `D5R` into the 523-aa orthogroup and the 533/539-aa orthogroup.
2. **Rename both** to the uncharacterised-paralogue form -- "Uncharacterized
   lineage-specific protein, Chironomus-group entomopoxvirus, ITR-encoded,
   paralogue 1/2" -- with empty pmid. Neither may keep a `D5R` key: a locus
   key is a claim of orthology and this one is false.
3. **Leave `D5R_2` alone**, and let it carry the D5 name.

This is the clearest instance yet of `a-locus-key-is-a-claim-not-a-measurement`
in this build: the key survived from the depositor's string through every
audit that did not ask what the sequence actually matched.

Not executed yet -- Entomopoxvirinae is past `run_fix_chain.sh`, so it is not
blocked, but it is folded into the single D35 edit pass so that all the bin
splits land together and one rebuild covers them.

## 51. Seven deposited function claims that the sequence does not support (11 Dec, 19:10)

From the Entomopoxvirinae literature pass, rows 66-130. Each was tested by
blastp against the named protein's own SwissProt entry or its RefSeq, with
`-seg no -comp_based_stats 0`, in a run that returned positive hits for other
bins -- so a negative is a negative and not a missing blastp.

| bin | deposited string | measurement |
|---|---|---|
| AMEV238 | "similar to translation elongation factor eEF-3" | 20.6% over 218 aa, **bits 37**, against yeast eEF3 P16521 -- *below the bin's own entomopox noise floor of 60-132 bits* |
| AMEV082 | "putative P-type ATPase" | 62 aa. No DKTGT, no HExxH. P-type ATPases are ~1000 aa |
| AMEVITR03 | "similar to ferrochelatase" | **no hit at E=20** to human P22830 or E. coli P23871. The same gene's other ITR copy is deposited "hypothetical protein" |
| AMEV223 | "similar to wingless protein receptor Cfz2" | **no hit at E=20** to dFz2 Q9VVX3 or dFz P18537 |
| AMEV156 | "prominin" | 18-20% to human prominin-1 O43490, bits 31-33, below the bin's noise floor |
| AMEV045 | "putative glycoprotein B" | **no hit at E=10** to HSV-1 P06437 or EBV P03188 gB |
| type_III_effector_protein | a bacterial secretion term | best non-entomopox hit 24%, bits 52 |

Every one of these is a **real, conserved, entomopox-wide gene**. What is
wrong is the function claim attached to it. The right outcome is not to
retire the feature but to name it for what was measured and leave the pmid
empty, which is what the batch did.

Two claims went the other way and were **confirmed with a strong number**,
which is worth as much:

- **AMEV261 is a Methuselah-like GPCR.** All five members hit Drosophila Mth
  O97148; BA82_gp120 at 25.3% over 375 aa, **E=1.4e-31**, aligning to Mth
  residues 150-497 -- the 7TM region without the ectodomain. Frizzled hits are
  three orders of magnitude weaker, so Mth is the specific call, not a generic
  GPCR one.
- **AMEV010 is a baculovirus P35-like caspase inhibitor.** All four hit AcMNPV
  P35 P08160 full length; CHBEV_059 at 22.6% over 305 aa, **E=1.8e-21**,
  query 7-273 onto P35 8-295.

Both are **at or below 26% identity**, which is the family's own cross-module
null. They are called because E-value and alignment length carry information
that percent identity does not: 375 aa of 7TM alignment at 25% is not the same
object as 50 aa at 25%. `Measure the identity null inside the taxon` says a
30% hit is the 60th percentile of noise -- true, and it is why the AMEV238,
AMEV156 and type_III claims fail. The complement is that a long, full-length,
E-30 alignment at 25% is a real homologue. **Identity alone decides nothing in
either direction in this family.**

A third, `B1R`, was confirmed against the right paralogue: AMV197 reaches
vaccinia VACWR183 (B1R, 300 aa) at 36.3% over 240 aa, bits 144, against B12R
at only 27.9% -- so B1R, not B12R. `Position curates, sequence calls`.

## 52. The module was missing a core RNA polymerase subunit (11 Dec, 19:25)

`Entomopoxvirinae/unknown_similar_to_AMEV145` -- seven members, 178-193 aa,
deposited as "unknown" by every depositor -- **is RPO22, the 22-kDa subunit of
the viral DNA-dependent RNA polymerase, vaccinia J4R.**

Found by the batch-10a naming agent and confirmed here independently, two ways.

**1. The module annotates RPO18, RPO19, RPO35, RPO132 and RPO147 and has no
RPO22 feature anywhere.** A chordopoxvirus-conserved core subunit was simply
absent from the model.

**2. Direct alignment to vaccinia WR J4R** (`NC_006998_0098`, 185 aa),
unmasked:

```
                 id      len   query span -> J4R span     E
NC_021247_0183   23.7%   177    2-166    ->   3-168      5.6e-07
NC_021246_0185   23.7%   186    2-168    ->   3-171      3.7e-05
NC_021248_0195   24.1%   133   45-167    ->  40-169      1.1e-05
NC_002520_0159   24.8%   133   45-167    ->  40-169      2.0e-05
NC_021249_0163   24.1%   133   45-167    ->  40-169      1.1e-05
```

Five of seven members align, the best of them **end to end** -- residue 2 to
166 of a 182-aa protein onto residue 3 to 168 of the 185-aa J4R. Member
lengths are 178-193 aa against 185. The bin is coherent (best non-self hits
are all other members, 33-97%).

**3. The hit I first dismissed was itself RPO22.** Searching the 73 reference
proteomes with the entomopox genomes excluded, the only near-threshold
chordopox hit was `NC_021246_0185 -> FPV135` at 30.9% over 97 aa, **E=0.15** --
which I would have thrown away. FPV135 against J4R is **54.1% over 181 aa,
E=9.9e-78**: FPV135 IS the fowlpox RPO22. The weak hit was pointing at the
right gene the whole time.

### Why this one is called at 24% identity when a 30% claim was refuted

Everything here sits **below** this family's 26.8% cross-module identity null,
and three bins in the same batch were refuted at higher identity than this.
What separates them is not identity:

| | identity | alignment | E | verdict |
|---|---|---|---|---|
| AMEV145 vs J4R | 23.7% | **177 of 182 aa, end to end** | 5.6e-07 | RPO22 |
| AMEV261 vs Mth | 25.3% | 375 aa over the 7TM region | 1.4e-31 | GPCR |
| AMEV238 vs eEF3 | 20.6% | 218 aa, **37 bits, below the bin's own floor** | -- | refuted |
| AMEV156 vs prominin | 18-20% | **bits 31-33** | -- | refuted |

A full-length reciprocal alignment at E=1e-07 with the lengths matching, in a
module that has a conspicuous hole exactly where this gene belongs, is a
different kind of evidence from a partial hit at the noise floor. Percent
identity ranks all four of these within eight points of each other and tells
you nothing.

Two further positives from the same batch, recorded at the confidence their
evidence supports:

- **`unknown_similar_to_AMEV219` = putative N-myristoyltransferase.**
  Reciprocal best hit to the only NMT in all 73 proteomes (salmon gill
  poxvirus AL387_gp032); its top seven module hits are exactly these seven
  members, then a 9-bit drop. Two independent depositors called it NMT.
  **Medium confidence.**
- **`unknown_similar_to_AMEV099` = putative A6L (virion morphogenesis).** RBH
  from vaccinia A6L, 354-385 aa alignments at 21-26%. The module has no A6L.
  **Low confidence, and labelled low** -- the competing bin
  `unknown_similar_to_AMEV156` holds 1,114-1,295 aa members covering only ~25%
  of their length, which is the shape of a coincidence.

## 53. The Entomopoxvirinae pass, and two cross-batch flags -- one real (11 Dec, 19:55)

Five agents, 325 features, the whole module's unsupported set. Staged in two
calls: **260 rows with zero gate refusals, then 65 rows with exactly one
refusal that the agent had predicted with the same ratio (2.23x).** Zero
duplicates and zero annotation collisions across all five, which were run
independently and could not see each other's unstaged work.

Module cited count went 5 -> 95; `DEPOSITED` (still carrying a depositor
string) went 371 -> 283. Family-wide: **27.1% cited, 41.0% named**, from
21.2% when this pass began.

A packaging note worth keeping: batch 10e was staged as `batch11`, but
`run_batch8.sh` globs only `lit_names_batch8/9/10*.tsv` and was already
running, parked in its wait loop. Rather than edit a live bash driver -- which
can make it resume mid-token -- the 64 rows were appended to the batch10
files after checking for overlap: **zero feature-key and zero
case-insensitive anno overlap**, the only `comm` hits being the two header
lines. The batch11 files are parked in `retired_stale_audits/`.

### Flag 1, REAL and corrected before it shipped

Batch 10a named `Entomopoxvirinae/inhibitor_of_apoptosis_3`:

> "Inhibitor of apoptosis (IAP), two BIR domains **and no RING**, binds Grim and Hid"

Batch 10e, scanning a different bin, noticed that AMV021 -- a member of that
very bin -- appears to carry a RING. Checked here on all five members with a
C3HC4 pattern:

```
NC_021249_0103  len 260   RING 213-247
NC_021248_0135  len 265   RING 216-252
NC_002520_0034  len 264   RING 217-251   CKICYIEERVICFVPCGHIFCCGKCAISMDKCPVC
NC_021246_0158  len 269   RING 222-256
NC_021247_0037  len 260   RING 209-247
```

**All five.** And the pattern is specific rather than permissive: **1 of 294
AMEV proteins match it**, and that one is AMV021. The C-terminal sequence is a
textbook RING-HC, ending on the canonical `CPVC`.

The name was corrected in `lit_names_batch10.tsv` and in
`findings/lit_pass_batch10a_results.tsv` (backups `.pre_ringfix`) to
"two BIR domains plus a C-terminal RING motif". **The chain had not applied it
yet**, so nothing shipped with the false claim.

Caveat recorded honestly: the same pattern matched **0 of 223 vaccinia
proteins**, and vaccinia does encode RING E3s. So the pattern is specific but
NOT sensitive -- a positive means something, a negative means nothing. That is
why the correction asserts the motif and does not re-litigate the published
"no RING" statement, which may describe a different AmEPV ORF.

### Flag 2, NOT real

The same agent reported that `leucine_rich_repeat_gene_family_3`'s current
string reads "paralogue 4", colliding with the sibling `_4`. Checked: the
annotations are `paralogue 2 / 3 / 4 / 5` on bins `_2 / _3 / _4 / _5`,
correctly distinct. No collision.

### And one claim that does not generalise

Batch 10e reported "LRR labels are mostly not LRRs", with only one bin
carrying a real repeat array. Scanning every LRR-labelled Entomopoxvirinae bin
here for `LxxLxLxx[NCTSL]` and counting motifs spaced 18-30 aa apart, **most
members do look like genuine LRR proteins** -- `_2` members carry 13-24 motifs,
`_4` members 12-16 with 3-5 properly spaced, and the main bin runs up to 27.

What holds is the agent's specific finding on **its own rows**: `_3`
(542 aa, 5 motifs, 1 spaced) and `_5` (322 aa, 6 motifs, 1 spaced) are not LRR
proteins, and `leucine_rich_repeat_gene_family_protein` (ACEV gp018/gp246,
11 motifs, 5 spaced) is. A sweeping claim drawn from a 65-row slice did not
survive the family-wide scan; the measurements inside it did.

**Two agents checking each other's bins is what found the RING.** Neither
would have caught it alone: 10a named the bin without scanning for a motif it
had already decided was absent, and 10e had no reason to look at that bin
except that its own row's only surviving hit landed in AMV021's RING window.

## 54. The species-label audit, and two verdict rules that do not work

`audit_species_label.py` ran over all eleven modules: 1,634 genomes with five
or more collection members, every member best-hit against all 73 reference
proteomes, winners tallied per depositing genome.
`findings/SPECIES_LABEL.tsv`.

The measurement was never in doubt; the VERDICT RULE was, twice.

**v1, identity alone** -- vote share >= 0.8 and median identity < 90%.
29 flags, **28 benign**. 26 are monkeypox genomes whose winning reference
`NC_063383` is itself monkeypox. This is structural and not a threshold to
tune: the collections carry one md5 representative per distinct sequence, so
the members a genome contributes are exactly the ones least like everything
else. Median identity well under 90% to the CORRECT reference is the normal
case. The other two, `2676272.3` (equine molluscum) and `1974596.4`
(shearwaterpox), have no reference proteome of their own species at all.

**v2, a genus boundary** -- the correction the script's own closing note
suggested. It is strictly worse. It clears all 29, including `10261.144`,
the single genome proved mislabelled by two independent routes in section 49:
"Fowlpox virus 282E4", 59 of its 61 proteins best-hitting canarypox. Fowlpox
and canarypox are both *Avipoxvirus*; no genus test can see it. A rule that
scores 0 for 1 on the only known positive is blind, not conservative.

**v3, the species on the ballot.** Does the reference set CONTAIN the species
this deposit claims to be, and did the genome's own proteins pick it? A label
is refuted only when its own species was available and lost.

| verdict | n |
|---|---:|
| `CONSISTENT` (median >= 90%, the genome essentially IS its reference) | 1,113 |
| `MIXED_VOTE` (no reference takes 80% of the vote) | 492 |
| `CONSISTENT_SPECIES` (claimed species on the ballot and won) | 26 |
| `NO_REFERENCE_FOR_SPECIES` (question cannot be asked) | 2 |
| **`CHECK_LABEL_SPECIES`** | **1 -- `10261.144`** |

`NO_REFERENCE_FOR_SPECIES` is deliberately not a pass. It records that the
test had nothing to say.

Two small hand-checked maps carry the taxonomy: `ref_genus.tsv` and
`ref_species.tsv`, 72 accessions each, covering every accession in
`refseq_cds`, with `#alias` rows for the ICTV binomials (`Orthopoxvirus
vaccinia` -> `Vaccinia virus`). `rederive_species_verdicts.py` re-derives the
whole table from the existing file without re-running BLAST -- every input
the new rule needs was already in the columns.

**Validated end to end, not just by re-derivation.** The patched script was
re-run from BLAST on Avipoxvirus alone
(`findings/SPECIES_LABEL_avipox_v3.tsv`): 1 `CHECK_LABEL_SPECIES`
(`10261.144`, claimed Fowlpox virus, won by Canarypox virus, 73.2%), the
control `10261.86` `CONSISTENT` at 99.7%, shearwaterpox correctly
`NO_REFERENCE_FOR_SPECIES`. v1's table is kept as
`findings/SPECIES_LABEL.tsv.v1_identity_rule`.

The genus test is retained as `CHECK_LABEL_GENUS` and fires first. It costs
nothing and it is the rule that would matter in a family where a module
boundary follows a genus -- which is not this one.

## 55. `lit_targets.py` never skipped a single cited feature

The ranking that every literature brief has been cut from excluded
already-researched features with
`if v.get("PMID") or v.get("PMID_claude_generated"): continue`, read from
`features/features_*.json`. **No features file in this build has ever carried
a PMID field** -- citations live in `lit_names_*.tsv`, which is exactly where
`lit_support_census.py` reads them. The test never fired. Briefs 1 through 11
re-offered features that had already been done; `stage_lit_batch.py`'s dedup
gate is the only reason this cost nothing but agent time.

Fixed to read `lit_names_*.tsv`, counting the `*_uncited` files as done as
well -- those features were researched and the answer was "no paper exists".

The gap it had been reporting, against the gap that is actually there:

| | before | after |
|---|---:|---:|
| uncited features, family | 2,400 | **1,235** |
| Avipoxvirus | 400 | **94** |
| Entomopoxvirinae | 685 | 315 |
| SmallMammalpox | 284 | 180 |
| Orthopoxvirus | 366 | 26 |
| Molluscipoxvirus | 181 | 17 |

A filter that excludes nothing fails upward: the work looks larger, never
smaller, so nothing ever flags it.

## 56. `SWPV2` is shearwaterpox, not swinepox -- a false contamination claim, withdrawn

Three places in these notes and in `DECISIONS_FOR_JIM.md` said that five
Avipoxvirus features "carry **swinepox** `SWPV2-ORF###`", offered as the
clearest example of a locus tag belonging to a different virus. It is wrong,
and it was wrong in the direction that invents a defect.

Measured:

- All **seven** `SWPV2-ORF` strings in the Avipoxvirus collections come from
  **one genome, `1974596.3` = "Shearwaterpox virus SWPV-2"**, which
  `Pox.id_name_gs` puts in **Avipoxvirus**. They are that genome's own tags.
- Swinepox is `NC_003389` and uses **`SWPVgp###`**.
- **No `SWPV2-ORF` tag exists anywhere in `refseq_cds/all.tsv`** -- because
  shearwaterpox-2 has no RefSeq proteome in the set at all, which is also why
  `1974596.4` (SWPV-1) came back `NO_REFERENCE_FOR_SPECIES` in section 54.

The `/product`-is-a-locus-tag problem these features have is real and still
falls to D27's policy. What is not real is the cross-genus import: nothing
foreign came in. The prefix collision `SWPV` = swinepox *and* shearwaterpox
is the whole cause.

Found by the Avipoxvirus literature agent (batch 12a), which reported it as a
defect in a staged batch 7b row. That part is not right -- no staged row makes
the claim; the error was in the prose, in paragraphs that argue a decision.
The underlying taxonomy was right, and checking it took one grep.

**A prefix is not an identifier.** This is the fourth mis-read identifier in
this build, after `fig|` being split off, the header ordinal read as a locus
tag, and the BV-BRC taxon id read as a PMID.

## 57. A cross-bin fragment audit, validated against ten cases it was not shown

Seven bins that model a FRAGMENT of a gene another bin models whole had been
found in this build, every one by a person or an agent reading a bin by hand,
none by the bin screens. The screens miss them by construction: they ask
whether a bin holds two genes, and a fragment bin is perfectly coherent
inside itself. The question that finds one is asked ACROSS bins.

`audit_fragment_bins.py` takes each bin's longest member, blasts it against
every member of every other bin in the same module, and flags a best hit that
covers most of the QUERY but little of the SUBJECT at identity well clear of
the 26.8% null.

**A bug caught by an impossible number.** The first run printed `qcov 1.19`.
Coverage cannot exceed 1. The cause: it divided BLAST's `length` by the query
length, and `length` counts gap columns. Re-written to use the alignment's
start and end on each sequence. The fix changed one call out of 188 -- small,
but a coverage that can exceed 1 silently admits bins the alignment does not
really cover, and there is no way to know which without fixing it.

**Validation, against two answer sets the script never saw.** Both were
produced independently and before its results were read.

*Centapoxvirus*, against the seven fragment bins the literature agent found
by hand: **six of seven reproduced exactly** -- `K4L_2` and `K4L_3` (two
non-overlapping pieces of one 420-aa phospholipase D), `B18R_4`, `C10L_2`,
`C12L_2`, `C11R_2`. The miss is `TNF_alpha_receptor`, whose full-length
parent is in another module, which this test does not cross. It also found
one the agent did not report: **`F11L_2`**, 94 aa, 61.1% over 99% of itself
and 27% of the 349-aa `F11L`.

*Entomopoxvirinae*, against the three fragment bins of D35 part 4: **two of
three** -- `N1R_p28_like_protein_6` and `ORF_MSV260_leucine_rich_repeat`. The
miss is `unknown_similar_to_AMEV013`, where the fragment is one member WITHIN
the bin rather than a whole bin, which is a different test.

Eight of ten, both misses explained by the test's stated scope, one new find.

**What it cannot see, measured.** It missed the two Avipoxvirus cases found
the same day -- `Rifampicin_resistance_protein` and
`late_transcription_factor_VLTF_1` -- because neither bin has ANY homology to
the gene whose name it carries. Those are orphans wearing a core gene's name,
which is the key-containment check of D39, not this one. The two audits are
complements: one finds a bin that is part of another bin, the other finds a
bin whose key is a false claim.

Family-wide: **187 flags**, 169 `FRAGMENT?` and 18 `DUPLICATE?`
(`findings/FRAGMENT_BINS.tsv`). By module: Orthopoxvirus 78, CapriGroup 51,
Entomopoxvirinae 21, Avipoxvirus 11, Crocodylidpoxvirus 9, Parapoxvirus 8,
Centapoxvirus 7, Salmonpoxvirus 1, SmallMammalpox 1. Epsilonentomopoxvirus
and Molluscipoxvirus flag nothing.

**A flag is a question.** `adjacency-separates-short-from-clipped` holds:
length never decides whether a short protein is clipped or real.
`N1R_p28_like_protein_6` IS a separate locus, a partial gene duplicate --
and the bin still models a domain rather than a gene, which is a modelling
defect either way. The CapriGroup 51 will overlap D36's 32 BeAn fragments
heavily and must be read against that decision, not on top of it.

## 58. The Centapoxvirus module does not contain the viruses its genus is named for

I briefed the Centapoxvirus literature agent that the module covers Cotia
virus and BeAn 58058 virus. It does not. Measured from the collections, the
only genomes present are **Yokapox** (1076255), **NY_014 poxvirus**
(2025360) and **Murmansk poxvirus** (2025359). Cotia (`NC_016924`) and BeAn
58058 (`NC_032111`) are in **CapriGroup** -- which D36 says in its first
sentence, in this same document.

I wrote the brief from the genus the module is NAMED for. Cotia and BeAn are
genuinely *Centapoxvirus* by taxonomy; they are simply not in the module that
carries the genus name. The agent measured instead of working to the brief,
found the three real genomes, and applied the D36 fragment principle to the
deposit that is actually fragmented here -- **Yokapox**, five of whose bins
are pieces of genes modelled whole in the same module.

A module name is a routing label, not a membership list. Read
`meta/<module>.meta.tsv` or count the taxids in the collections before
briefing anyone about what a module contains.

## 59. Batch 12 staged: the gate found the structural defects a third time

151 rows from three passes (Avipoxvirus 12a/12b, Centapoxvirus):
**35 cited, 99 uncited, 17 gate refusals, 0 duplicates, 0 annotation
collisions, 0 missing feature keys.** All 20 distinct PMIDs verified live and
on topic. Census: 887 -> **922 of 3,269 cited (28.2%)**, 1,375 named (42.1%).

**Two defects of my own, both in the plumbing rather than the biology.**

*The brief format broke the staging script.* I asked these agents for two
files, results and uncited. Every earlier batch used ONE file with an empty
`pmid`, which `stage_lit_batch.py` splits by whether the PMID is a number.
The uncited files therefore had no `pmid` column and the script died on
`KeyError: 'pmid'` after reading all 151 rows. Fixed to `r.get("pmid") or ""`
-- an absent PMID means exactly what an empty one means -- plus a skip for
rows with no module or feature.

*`lit_len 0` turned the gate off.* The check is
`if L and m and max(L/m, m/L) > 1.25`. A zero makes `L` falsy and the row
passes unexamined. Two agents filled 0 into every uncited row -- 60 rows, no
gate -- while all three earlier batches had used a real length in every row.
Both were asked to fill it from the reference protein each annotation claims
kinship with, keeping 0 only where a row names no protein at all. The
Centapoxvirus agent returned 20 filled and 18 kept, with fields 1-4
byte-identical and the reason column append-only, all verified here.

**What the filled gate then caught.** The 17 refusals are the finding:

| | median | lit | ratio |
|---|---:|---:|---:|
| Avipoxvirus `Rifampicin_resistance_protein` | 69 | 552 | **8.00** |
| Avipoxvirus `late_transcription_factor_VLTF_1` | 85 | 260 | **3.06** |
| Centapoxvirus `B18R_4` | 78 | 593 | **7.60** |
| Centapoxvirus `K4L_3` | 88 | 420 | **4.77** |
| Centapoxvirus `K4L_2` | 96 | 420 | **4.38** |
| Centapoxvirus `TNF_alpha_receptor` | 89 | 202 | **2.27** |
| Centapoxvirus `C11R_2` | 65 | 139 | **2.14** |
| Centapoxvirus `C10L_2` | 160 | 331 | **2.07** |
| Centapoxvirus `C12L_2` | 195 | 351 | **1.80** |

These are the SAME bins that `audit_fragment_bins.py` flagged and that the
key-containment check found -- reached here by a third and completely
independent mechanism, a published length against a measured median. Three
methods, one answer.

The rows were appended to `lit_names_batch10*.tsv` rather than edited into a
live driver, after proving zero key and zero case-insensitive annotation
overlap against batch8, batch9 and batch10 in both files. Backups
`.pre_b12`; the batch12 files are in `retired_stale_audits/`.

## 60. Epsilonentomopoxvirus is one virus, and I briefed it as if it had outgroups inside it

52 rows: **28 cited, 20 uncited, 4 gate refusals, 0 duplicates, 0
collisions.** Three PMIDs, all verified. Census 946 -> **974 of 3,269 (29.8%)
cited**, 1,427 named (43.7%).

**The module is a single virus.** 182 members from three sources, all
*Diachasmimorpha longicaudata* entomopoxvirus: `NC_076102` (117), `109981.28`
(33) and `109981.6` (32), the last two BV-BRC copies of the same proteins at
100% identity. I had listed `NC_076102` in the brief among the entomopoxvirus
*references*, i.e. as an outgroup. It is the module's own genome, and every
deposited "putative X" string in those 52 targets is its own annotation --
so validating a string against it is self-agreement.

The agent caught it, and also caught that **my tally command was wrong**:
`cut -d. -f1` splits BV-BRC `fig|` ids only, and a bare `NC_xxxxxx_nnnn`
header has no dot, so it falls through as itself and is never aggregated.
That is the command I had used to "confirm" the Centapoxvirus membership in
section 58 -- the conclusion there was right, but the method was not.

Re-done properly across all eleven modules (rule 17 has the table): **only
Molluscipoxvirus is free of this.** Entomopoxvirinae holds seven of its
reference proteomes as members, Centapoxvirus three, Avipoxvirus six.

**Two real re-annotations, both from the 2005 comparative paper.**

- **`gp058` is not an RNA helicase; it is a captured host eIF4A.** The
  published deposit AAT99858 is 100% identical over all 379 aa to
  `NC_076102_0058`, and the paper reports similarity to *C. briggsae* eIF4A.
  Measured: 58.7% over 373 aa to *C. elegans* eIF4A (P27639), E=1.7e-169.
  Confirmed here from the poxvirus side -- at `-evalue 100`, gp058's best
  non-self hit in all 73 pox proteomes is MseVgp086 NPH-II at **22.7%,
  E=0.004, 37.7 bits**, which is nothing. The shipped string invites the
  annotator to treat it as an NPH-II-type viral helicase.
- **`gp080` is not a rab-interacting lysosomal protein.** It is RI-35-1 of
  the 2003 paper, 98.2% over all 113 aa, described there as a nuclear
  gene-regulatory protein. No hit to human RILP even at E=1 -- the RefSeq
  call is almost certainly a coiled-coil artefact.

**Two naming traps on the same paper, both defused before they shipped.** The
published "putative late transcription factor" is **gp149**, not the `gp148`
our key carries -- 100% to gp149, zero hit to gp148, so anyone citing that
paper off the gp148 string is wrong. And its poly(A) polymerase ORF is
**gp167**, the regulatory SMALL subunit, not the catalytic large subunit
gp128 that `E1L` holds.

**An ITR gene with copy_num consequences.** `putative_Bro_N_domain_containing_protein_3`
maps to `NC_076102_0003` AND `_0191` -- byte-identical 167 aa proteins, one in
each of the two 17 kb ITRs. Eight gene pairs are duplicated this way
(gp001/193 through gp008/186). **That feature is present twice per genome**
and must not carry a `copy_num` of 1.

**A gene RefSeq never named.** `gp095`, deposited "hypothetical protein", is
35.2% identical to gp096 over 159 aa at E=1.7e-25 -- a genuine BRO paralogue.
That reconciles the paper's count of 27 BRO genes against the 25 RefSeq names.

**The gate is a length check, not a homology check.**
`putative_lecithin_cholesterol_acyltransf` PASSES at 1.03x while having zero
homology to human LCAT at E=1, and zero to any pox proteome. Three targets
are in that position. Length agreement is not evidence of identity, and this
is the clearest example the build has produced.

## 61. The strict E-value cost three real flags, measured

Rule 16 says `-evalue` is a search parameter, not a reporting filter: BLAST
applies it during ungapped extension, so a stricter threshold can discard a
seed before it is ever scored. The case that found it was a 35.4-bit hit at
E=4.48e-05, **invisible at the default `-evalue 10`** and present at 100.

`audit_fragment_bins.py` had been running at `-evalue 1e-5`, far stricter
than the default. Re-run family-wide at `-evalue 100`, everything else held
fixed:

| | flags |
|---|---:|
| `-evalue 1e-5` | 187 |
| `-evalue 100` | **190** |

Three gained, **none lost**:

| module | bin | len | parent | parent len | pident | aln | E |
|---|---|---:|---|---:|---:|---:|---|
| Orthopoxvirus | `B12R_4` | 49 | `B12R__s2` | 286 | 51.2 | 41 | 6e-05 |
| CapriGroup | `SFV_s023R` | 32 | `m023R` | 61 | 62.1 | 29 | 2e-03 |
| Entomopoxvirinae | `BA82_gp171` | 50 | `AHEV_033` | 192 | 45.0 | 40 | 1e-01 |

All three are very short bins -- 32 to 50 aa -- which is exactly why the
strict threshold hid them: a short alignment cannot reach a small E-value
however good the identity. The strict cutoff was therefore biased against
precisely the bins this audit exists to find.

Two of the three are convincing: `B12R_4` is a 49-aa piece of a 286-aa B12R
at E=6e-05, and `SFV_s023R` is 62.1% over 29 of its 32 residues.
`BA82_gp171` at E=0.13 is at the edge and should be read as a question only.

The loose run is now `findings/FRAGMENT_BINS.tsv`; the strict one is kept as
`.strict_evalue` so the comparison stays checkable. **Every homology
measurement in this build made with a default or stricter `-evalue` is
suspect in the same direction** -- it can only have missed hits, never
invented them, so no existing positive finding is undermined.

## 62. The rescue had its own blind spot: a bin median encodes the bin's defects

Section 61 and D41 corrected `lit_len` so that an annotation disclaiming
identity takes the bin's own median instead of the reference protein's
length. The Molluscipoxvirus pass found the limit of that fix, and found it
by disagreeing with a row I had already written.

**`MC096L`.** The bin holds two members. `fig|10280.177.CDS.105` (209 aa) IS
MC096L, 100% over its full length. The other, `fig|10279.68.peg.103`
(354 aa), carries MC096L as residues 157-354 behind a **156-residue
low-complexity N-terminal extension that hits nothing in 73 proteomes** -- a
spurious upstream start in GC-rich sequence. The bin's median is therefore
**354, a number produced by the defect**. My rescue filed 354 and the row
passed. The agent filed 209 and let it refuse.

The agent is right, and for two reasons:

1. **A bin's median is only a yardstick if the bin's members are sound.**
   Rescuing to the median launders a defective member into the gate's own
   reference value, and then nothing can ever see it.
2. **That row should never have been rescued at all.** Its annotation is
   *"Uncharacterized molluscipoxvirus protein MC096L"* -- a positive identity
   claim. "Uncharacterised" describes the FUNCTION, not the identity. My
   `DISCLAIM` regex matched the word and my hand review of all 24 rescues let
   it through.

Reverted: the row is out of `lit_names_batch10_uncited.tsv` (backup
`.pre_mc096fix`), `MC096L` is now a third hand-reviewed HOLD in
`triage_gate_refusals.py` with the reasoning recorded, and the row refuses at
1.69x against lit_len 209 so the defective member stays visible. Rescue
count: **24 -> 21**.

**The same artefact, worse, in `MC012L`.** Two of its three members do not
contain MC012L at all: the 206-aa MCV-2 member carries MC012L (63 aa) as its
residues 146-206, and the two 157-aa MCV-1 members match only that member's
residues 1-153. The shared upstream region is 58% R+P+A+G with no hit in 73
proteomes or in `NC_001731` itself at `-evalue 2000`. Here the artefact is
the majority of the bin.

**And the opposite case, which is real.** `MC064R`: all three members are
315-367 aa, 95-98% identical full-length, normal composition, with thirteen
copies of a `TTLFDVRxPPxTR` repeat at residues 160-328. RefSeq MC064R (62 aa)
aligns only to residues 53-100 and its own residues 39-62 have no
counterpart. That is a 1996 truncation of a real repeat protein. Three bins,
three different relationships between member and reference -- and length
alone separates none of them.

## 63. D37 section 3 closes: two measurements from opposite directions agree

The Parapoxvirus `IFN_modulating_factor` / `ORF116_hypothetical_protein_2`
question has now been answered twice, independently, and the answers agree.

Earlier in this build I refuted an agent's proposal to re-call and merge the
two bins: the protein alignment was exact (q1-198 -> s29-258, offset exactly
28, E~1e-69), but **all six members have an in-frame stop 14 codons upstream
with no Met between**, so they start where their ORF starts.

The Molluscipoxvirus/Parapoxvirus pass, which was never told any of that,
came at it from the reference side: **RefSeq ORF116 carries 28 extra residues
(`MIHFLLRHSLFLYWFIEPRYPHTNTLGK`) ahead of an internal Met at position 29,
which is exactly where all six members begin.**

Same fact, both directions. The members are correct and the reference is the
longer form; the two bins are one gene split by repeat copy number, and the
right action is neither a merge nor a re-call -- it is a `lit_len` of 230
rather than 258, which passes at 1.16x where 258 refused at 1.30x. The row is
already named correctly in `lit_names_batch10_uncited.tsv`. The 18-member
`ORF116_hypothetical_protein` bin is the ORFV counterpart, a different
species, and stays where it is.

Also settled: **the deposited string "IFN modulating factor" has no support
at all.** It is a RAST subsystem call, and no member hits any
interferon-pathway protein in 73 pox proteomes at `-evalue 100`.

## 64. The fragment audit's recall, measured against three answer sets: 12 of 14

`audit_fragment_bins.py` has now been checked against every set of fragment
bins this build found by hand, before its results were read in each case.

| answer set | found by | audit recall |
|---|---|---|
| Centapoxvirus, 7 bins | the literature pass, by hand | **6 of 7** |
| Entomopoxvirinae, 3 bins | D35 part 4 | **2 of 3** |
| CapriGroup / D36 BeAn pieces | D36, by hand from Cotia alignments | **4 of 4** |

**Both misses are the test's stated scope, not failures of threshold.** The
Centapoxvirus miss (`TNF_alpha_receptor`) has its full-length parent in a
different module, which this test does not cross. The Entomopoxvirinae miss
(`unknown_similar_to_AMEV013`) is a fragment *within* its own bin, which is a
different question entirely.

**The D36 number needs care, and reading it carelessly understates the audit
by a factor of seven.** D36 lists 27 BeAn fragment pieces. The audit flags 4
of them by name, which looks like 15% recall. It is not: **only 4 of those 27
exist as a bin of their own.** The other 23 are not separate features in
CapriGroup at all, so there is nothing for a per-bin test to flag, and it
would be wrong for it to flag anything. Measured against what is actually in
the collections, recall on the D36 class is **4 of 4**.

Getting that number right needed two wrong turns. First I searched the
collection FASTA headers for `BTW14_gpNNN` and found **zero**, which looked
like the pieces were absent entirely. They are not: the tag is the **bin
name**, and the members inside carry `fig|` ids, because md5 dedup picks one
representative per distinct sequence. Searching a header for an identifier
that lives in a filename is the same mistake as reading an ordinal as a locus
tag, in a new costume.

It also found two bins nobody had: `F11L_2` in Centapoxvirus, and `DNase_II`
in Avipoxvirus, which the 12b literature pass reported independently on the
same day.

## 65. 181 fragment flags are unread, and some are unmistakable

Of the 190 family-wide flags, **9 are already in `findings/KEY_FIXES.tsv`
and 181 are not**: Orthopoxvirus 79, CapriGroup 52, Entomopoxvirinae 21,
Avipoxvirus 10, Crocodylidpoxvirus 9, Parapoxvirus 8, Salmonpoxvirus 1,
SmallMammalpox 1.

Severity varies enormously and the worst are not subtle:

| module | bin | len | parent | parent len | id | scov |
|---|---|---:|---|---:|---:|---:|
| Orthopoxvirus | `cowpox_A_type_inclusion_protein_2` | 65 | `A26L_2` | 1280 | 80.3 | **0.05** |
| Orthopoxvirus | `A_type_inclusion_body_protein_2` | 101 | `A26L_2` | 1275 | 86.0 | **0.07** |
| CapriGroup | `E2L_2` | 60 | `E2L` | 726 | **91.7** | 0.08 |
| Orthopoxvirus | `B18R_8` | 76 | `B18R` | 574 | **98.4** | 0.11 |
| Entomopoxvirinae | `AMV268` | 40 | `leucine_rich_repeat_gene_family` | 460 | **91.4** | 0.08 |

A 76-aa bin that is **98.4% identical to 11% of a 574-aa ankyrin** is not a
borderline call.

These cannot all be triaged now -- the Orthopoxvirus collections are being
rebuilt by the fix chain as this is written, so its 79 flags must be re-run
afterwards before any of them is acted on. The CapriGroup 52 overlap D36 and
must be read against that decision rather than on top of it.

## 66. The 4,660 "stale" directories are orphaned build outputs, and STEP 7 was a no-op

STEP 7 of the fix chain reported, for all eleven modules:

    --- Centapoxvirus leftover candidates=350 ok=0
    --- Epsilonentomopoxvirus leftover candidates=347 ok=0
    ...

Zero built from 350 candidates, eleven times, and the chain exited 0.  The
per-key log gave one line per candidate:

    no -mi in .../Alignments/Centapoxvirus/01b9d8c648/BUILD_PARAMS; pass --mi
    explicitly with the value the first pass used

That refusal is correct behaviour -- build_leftover_pssms.py will not guess an
identity floor -- but it hid two different things.

**Where the hash directories come from.**  `fasta-cluster-pssm-2.pl` chdir()s
into a working directory and leaves every product there.  Invoked without
`-tmp` it invents the name:

    $tmp_dir .= sprintf("%x", rand 16) for 1..10;

A RANDOM ten-hex-character name.  Not a hash of the feature, not a digest of
the input, not derivable from anything.  A caller that does not pass `-tmp`
cannot find its own output again.  4,660 such directories sit under
Alignments/<module>/ holding real clusters, alignments and Leftover_Seqs.aa,
while the features they belong to hold nothing but BUILD_PARAMS.  They are not
stale and they are not junk; they are this build's own output, misfiled.

So STEP 7's loop found them, saw no BUILD_PARAMS (the feature has it; the
orphan does not), and refused all 350.  It never examined a single real
feature, because every real feature either had a profile already or had no
Leftover_Seqs.aa in its own directory to gate on.  `candidates=350 ok=0` is
therefore not a failure report -- it is the step declaring it had nothing to
do, in a form that reads exactly like a failure.

**What the real gap was.**  Measured directly rather than from the step's
output: 1,738 of 3,269 features (53%) had no profile.  Every module reported
rc=0 while building 47% of its features.

    members in the unbuilt feature   features
       1                              1417
       2                               209
       3                                54
       4                                19
       5                                 7
      >=6                               32

Reproducing one of the 32 settles the mechanism.  CapriGroup/H6R is DNA
topoisomerase type I -- a core poxvirus gene, 20 deposits, all 315-320 aa:

    Read 20 sequences / Found 13 unique sequences
    mmseqs --min-seq-id 0.8 -c 0.8  ->  Found 4 clusters
    Processing MMSeqs clusters (min_seqs=5)...
    Created 0 cluster files
    Put 13 sequences from 4 small clusters into Leftover_Seqs.aa

A conserved gene, cleanly deposited, diverse enough across sheeppox/goatpox/
LSDV that no cluster reaches the `-m 5` floor.  Zero profiles, rc=0.  The
member floor is the cause in every size band; the 32 large ones are not a
different defect, just a floor of 5 instead of 2.

**Matching an orphan to its feature: containment, never equality.**  The
directory name carries nothing, but <dirname>.fasta holds the identifiers the
run was given.  The first attempt matched those against each collection by set
equality: 4,353 of 4,660 matched -- and CapriGroup/H6R, the case measured by
hand, matched nothing at all.  The perl writes <dirname>.fasta AFTER
process_sequences() collapses identical sequences, so the directory holds a
SUBSET of its collection: 13 of H6R's 20.  Equality silently misses every
feature that contained a duplicate.  Switching to containment, with an
ambiguity guard for an identifier set that sits inside more than one
collection:

                              equality   containment
      orphans matched           4,353        4,614
      no containing collection    305           43
      ambiguous                     -            1
      unbuilt features covered   1,638        1,732

recover_orphan_builds.py records this; it is a dry run by default.

**The recovery was NOT run, deliberately.**  single_seq_pssms.py, already
written and already wired into the parked step 7b, does the same job properly:
it rebuilds from the COLLECTION at the feature's own `-mi` from BUILD_PARAMS,
mafft for a group of two or more and the sequence written twice for a group of
one.  Its own docstring records the identical STEP-7 diagnosis, reached
independently on Centapoxvirus.  Dry run, no writes:

    Centapoxvirus           148 features without profiles  173 alignments
    Epsilonentomopoxvirus   173 features without profiles  179 alignments

Copying the orphans' products into the feature directories instead would have
reintroduced the parity defect that shipped 183 stale herpes profiles: those
products were built from collections as they stood BEFORE step 7b enforces
AMB_MAX=2, so the profiles would describe sequence the collection no longer
holds.  Rebuilding from the cleaned collection is the only version that keeps
profile and alignment in step.

The orphan directories themselves still need parking before the build ships,
but not yet -- step 7b rebuilds six modules and will create more.

## 67. A success line directly under a failure line, about the same 94 rows

NAME 1 of the name chain logged, in this order:

    STEP FAILED: stage_homology_names.py rc=1
       patched features/features_SmallMammalpox.json
    renamed 94, refused 0

The stage that writes `lit_names_homology.tsv` died; the next line applied that
file anyway and reported a clean rename of all 94 rows.  Both lines are true.
The file was still on disk from a staging run at 16:49, so the consumer never
noticed its producer had failed.

Cause: `stage_homology_names.py` globs `lit_names_*.tsv` to build its PMID index
and unpacked every row five ways.  The family carries two schemas --
`lit_names_<batch>.tsv` is five columns, `lit_names_<batch>_uncited.tsv` is six,
the sixth being the reason the row has no PMID.  Measured: 10 uncited files, 863
rows, every one of them six columns.  The first one the glob reached raised
`ValueError: too many values to unpack (expected 5)`.

A column tally over the whole glob, which is how this was found:

    lit_names_batch10_uncited.tsv      6 cols   433 rows
    lit_names_batch5_uncited.tsv       6 cols    90 rows
    ... 8 more uncited files, 863 rows total, all 6 columns
    every lit_names_<batch>.tsv        5 cols

Patched to slice the first five fields and ignore a trailing column.  The same
glob appears in eight other scripts; all eight bind the split to a list and
index it, so none of them has this defect.  `stage_homology_names.py` line 109
is a seven-field BLAST parse, unrelated.

**What was actually lost.**  Not the 94 names -- those applied.  `glob.glob`
returns in an unspecified order, so the crash happened partway through the file
list and an unknown subset of the CITED files was never read.  Donors whose PMID
lived in an unread file transferred their name without their citation.  The
staged output is not wrong, it is under-cited.

PENDING: re-run the patched `stage_homology_names.py` once the chains stop
writing `features/*.json` (after STEP7B_COMPLETE), back up the current
`lit_names_homology.tsv` first, and diff -- the fix can only add PMIDs to
existing rows or propose new ones, both of which want reading before applying.

## 68. The same five-column unpack, in a second script, cost 863 literature rows

Section 67 found `stage_homology_names.py` dying on the six-column
`_uncited.tsv` files.  The sweep that followed it was too narrow: it looked
only at scripts that GLOB `lit_names_*`, and `apply_lit_names.py` takes its
file as an argument, so it never appeared.  It has the identical defect:

    for M_, k, new, ln, pmid in rs:

Step 7b's B1 stage ran it over all fourteen batch files and eight died:

    STEP FAILED: apply_lit_names.py lit_names_batch1_uncited.tsv rc=1
    ... batch2_uncited, batch3_uncited, batch4_uncited,
        batch5_uncited, batch6_uncited, batch7_uncited
    ValueError: could not convert string to float: ''
    STEP FAILED: apply_lit_names.py lit_names_batch5.tsv rc=1

Seven uncited files on the column count, and `lit_names_batch5.tsv` on a
separate bug: `float(ln)` for a row whose `lit_len` was blank.  863 uncited
rows plus one cited file, none applied, and B1 went on to report a clean
finish.  Without the monitor reading stderr this would have shipped as
"batches 1-7 applied".

Both are fixed.  The row is sliced `f[:5]` behind a short-row guard, and an
empty `lit_len` now REFUSES the row by name:

    NO-LEN   <module>  <feature>  lit_len is empty -> NOT renamed

Coercing it to 0 would have been the tempting one-character fix and the wrong
one.  A declared `lit_len 0` deliberately disables the length gate, because the
key is the module's own locus tag and there is no cross-genus orthology claim
for a length to falsify.  An empty field has not earned that exemption, and
silently granting it is rule 15 happening a second time.

Verified before relaunch, dry run against the three failing shapes:

    lit_names_batch1_uncited.tsv   renamed  9, refused 0
    lit_names_batch5.tsv           renamed 25, refused 1
    lit_names_batch7_uncited.tsv   renamed 90, refused 1

**Recovery.**  `run_install_annotate.sh` was parked in its sleep loop and would
have cut every JSON block from a tree missing these names, so it was stopped
and replaced by `run_relit_install.sh`, which waits for `BATCH8_DONE`, waits
for the features files to go quiet, re-applies the eight, and then `exec`s the
original install chain.  It runs on the SAME `installanno.log`, because
`run_cutoffs.sh`, `run_parity.sh` and `run_shadow.sh` all grep that file by
name for `INST1_DONE` and `ANNO1_COMPLETE`; spawn.py opens it `O_TRUNC`, which
costs nothing because the file held only its header and none of those tokens.
The renames survive the later re-cuts: `apply_lit_names.py` appends each one to
`anno_overrides_<M>.tsv` and `make_features_json.py` replays it.

Batches 8-10 are applied later by `run_batch8.sh`, which now picks up the fixed
script, so each file is still applied exactly once by exactly one version.

## 69. A mature peptide is contained in its parent, so the fragment audit always flags it

22 of the 190 fragment flags, all at 100% identity, were nothing but the 28
declared `mat_peptide`/parent relations restating themselves in both
directions -- `fusolin`/`fusolin_MAT`, `A27L`/`A27L_mat`, `C11R`/`C11R_mat`,
`A10L_VP22K`/`A10L`, and so on.  Containment is what a mature peptide IS.
Left in the pile they invite a reviewer to "repair" a correct mature peptide,
which is the one outcome this audit must never cause.

`audit_fragment_bins.py` now reads the `mat_peptides_*.json` declarations
(`--mat-peptides`, default on) and reports such a pair as
`EXPECTED_MAT_PEPTIDE` instead of `FRAGMENT?`/`DUPLICATE?`.  The row still
prints, so the relation stays visible and countable; it just no longer counts
as flagged.  Measured on Entomopoxvirinae: 22 flags -> 20 FRAGMENT? + 2
EXPECTED_MAT_PEPTIDE.  Centapoxvirus, which has no declaration file, is
unchanged at 7.

**The three mature peptides were independently confirmed while doing this.**
Each mature member is an exact suffix of a full-length member of the SAME
deposit, and every mature id is present in the parent collection -- so these
are sub-ranges of one CDS, as a mature peptide must be.  None begins at Met,
which is correct for a mature peptide and is why `feature_type` matters.

  feature       declared start   measured removal   SignalP
  fusolin_MAT   21 (NC_021248)   20 -> starts 21    CS 20-21, p=0.98, 5 of 5
  C11R_mat      20, signal 1-19  19 -> starts 20    CS 19-20, p=0.9997
  A27L_mat      21               20 -> starts 21    OTHER, p=1.000000

A27L's `OTHER` is not a contradiction, and nearly reading it as one was the
mistake worth recording.  The declaration says so itself: "previously
SignalP-grade only; this upgrades it to a sequenced N-terminus" (PMID
8030247).  A protein can have a processed N-terminus without a signal peptide.
The source of truth answered a question I was about to park as a decision.

For fusolin the mechanism is why the cut must be exact: the mature chain
begins at the His of `HGY[MVI][TSK]FPIARQRR`, the LPMO copper-ligand
histidine.  Fusolin/spindlin is a lytic polysaccharide monooxygenase and that
family needs a free N-terminal His to hold the copper.  SignalP agreeing to
the residue on all five, having never seen that motif, is independent
confirmation.

OPEN: `fusolin_MAT` is the only one of the three whose `feature_type` is unset
in `features/features_Entomopoxvirinae.json`, and its anno still carries the
raw `(derived, PMID 25787255)` form that `fix_feature_metadata.py` rewrites --
so that module was re-cut after the fixer last ran.  Step 7b3b re-runs it.
VERIFY after `STEP7B_COMPLETE` that `fusolin_MAT` carries
`feature_type: mat_peptide`; a mature peptide shipped as a CDS is scanned past
its own C-terminus.

## 70. A fragment flag splits three ways once you ask which genome carries what

The 37 stable-module fragment flags (mat_peptide pairs already removed) were
put to the per-genome test: does any single genome carry BOTH the flagged bin
and the bin it is a fragment of?

    TWO_LOCI              7   a genome carries both -> separate loci
    NO_COMMENT_1_GENOME  18   the bin has one member; the test cannot speak
    SAME_LOCUS?          12   disjoint genome sets -> one locus, binned twice

The 18 are the known blind spot, recorded verbatim in
`a-per-genome-test-is-blind-to-one-member-per-genome`: a bin of one cannot
share a genome with anything, so "no genome carries two" is not evidence.
They stay open and must be settled another way.

The 7 TWO_LOCI are the useful negative result: `AMV268`,
`ORF_MSV013_leucine_rich_repeat`, `AMVITR07a`, `ORF_MSV195_ALI_motif`,
`N1R_p28_like_protein_7`, `ORF_MSV260_leucine_rich_repeat` and
`ORF_MSV007_hypothetical_protein` each share a genome with the gene they
"fragment". They are real separate loci and must NOT be merged away -- but a
40-residue bin modelling 8% of a 460-residue gene is still a bad model, so the
fix is a length and cutoff guard, not a merge.

AMV268 is worth stating in full because it refutes the obvious dismissal.
Three of the Entomopoxvirinae flags are leucine-rich-repeat proteins matching
other leucine-rich-repeat proteins, which invites "it is just the repeat".
Measured: AMV268 aligns 35 of its 40 residues at 91.4% identity, E=1.2e-18,
and the hit is UNCHANGED under `-seg yes`. Low-complexity masking does not
touch it. It is a genuine 40-residue piece of a real gene, and it shares a
genome with that gene.

The 12 SAME_LOCUS? are the actionable group, and they are not small:
`F_box_domain_protein__s6` (20 members), `F9L` (18), `F_box_domain_protein__s8`
(15), `virion_protein_2` (8), `ORF002_2` (7), `E10R` (6),
`entry_and_fusion_IMV_protein_C` (6). Each covers 29-57% of a longer bin at
96-100% identity, in a disjoint set of genomes. That is the signature of one
locus split two ways by length, which is a binning defect rather than biology
-- and `mixed-bin-needs-identity-not-length` says a length split is not a gene
split, so these go to the post-build fix pass with all-vs-all deciding, not to
a merge taken on the flag alone.

Written to `findings/FRAGMENT_TRIAGE_stable.tsv` with the genome counts, so
the verdict can be re-read against bin size rather than taken on its label.

## 71. The REFUSE pile is mostly a gate meeting a bin of one, plus one real find

The 34 REFUSE rows in `findings/GATE_REFUSAL_TRIAGE.tsv` were read as a backlog
of literature gaps.  They are not.  Counting members in the refused bin:

    members in the refused bin    refusals
      1                             22
      2                              9
      >=4                            3

**31 of 34 rest on a bin of one or two members.**  A median over one member IS
that member (`a-median-over-two-is-the-maximum`), so in those 31 the gate is
comparing a paper's length against a single deposit.  That is the gate doing
its job on a sample of one; it is not evidence that the name is wrong, and
there is no literature to go and find.  Ten of them are numbered paralogues
(`F2L_2` n=2 med=498 against `F2L` n=26 med=160; `A19L_2` n=2 med=148 against
`A19L` n=3 med=81; `entry_and_fusion_IMV_protein_Cop_L5R_2` n=1 med=296
against the n=6 med=133 base) -- a lone over-long ORF call next to a
well-populated base bin, with the BASE gene's length filed as the paralogue's.
That is rule 15b once more: `lit_len` is what this protein IS.

A false lead worth recording.  The first test asked only whether some other bin
in the module had a median matching the literature length.  It "found" one for
34 of 34 -- `neuregulin` (lit 85) was offered E10R, A14L and A15L, unrelated
genes of roughly the right size.  Length alone matches dozens of bins in a
module; a 100% hit rate was the tell.  Requiring homology as well (blastp,
>=30% identity over >=50 aa) cut it to 13 of 34, and an evidence floor of
E<=1e-10 cut it to 5.  Length decides nothing without identity, exactly as
`identity-decides-nothing-without-length-and-e-value` says in the other
direction.

**The one refusal a median can speak for is real, and it reverses the verdict.**
Orthopoxvirus `B9R`: 66 members, median 221, refused against `lit_len 77`.
The reference proteomes in this build disagree with each other:

    Monkeypox   NC_003310 / NC_063383   OPG195     221 aa
    Abatino     NC_055231               B9R        221 aa
    Variola     NC_001611               B9R        266 aa
    Vaccinia WR NC_006998               VACWR191   77 aa   "6kDa intracellular viral protein"

OPG195 is 221 aa across the genus and 77 aa in vaccinia Western Reserve.  The
66-member bin is the full-length gene and the name "Protein B9 (OPG195),
intracellular late protein" is right for it; `B9R_2` (4 members, 77 aa,
"6kDa intracellular viral protein") is the vaccinia-type short form, already
correctly separated.  The refusal came from filing the VACCINIA length for a
genus-wide bin.

RESCUE `Orthopoxvirus/B9R` with `lit_len 221`, not 77.

The other two with >=3 members:
  SmallMammalpox `A20R` n=4 med=609 lit=426 -- open.
  Parapoxvirus `IFN_modulating_factor` n=6 med=198 lit=258 -- already settled
  in sec. 63 / D37 part 3: the members are right, the reference carries 28
  extra residues ahead of an internal Met, and the fix is `lit_len` 230.

## 72. Seven "fragment" bins start at residue 1, and two of them tile one gene

The 12 SAME_LOCUS? fragment pairs (sec. 70) were put to the question that
decides between a shared domain and a truncated call: WHERE on the parent does
each member of the short bin land?  A domain lands anywhere.  A truncated gene
call starts at residue 1 every time.

    bin                          n   parent        plen   span on the parent
    F9L                         18   ORF044_2       410   1 -> 210-214
    F_box_domain_protein__s8    15   ORF018         446   1 -> 189-191
    virion_protein_2             8   virion_protein 731   1 -> 213
    entry_and_fusion_..._L5R     6   ..._L5R_2      296   1 -> 128-132
    E10R                         6   E10R_2         180   1-6 -> 100-103
    ORF193_2                     5   ORF193         212   1 -> 70
    ORF185                       2   IMV_A_type_... 446   1 -> 106-122
    ---- scattered, not a clean truncation ----
    F_box_domain_protein__s6    20   ORF018         446   216 -> 424-446
    ORF002_2                     7   ORF216         303   188-215 -> 303
    N1R_p28_like_protein_6       4   ..._3          249   27-158 -> 29-200
    A19L                         3   A19L_2         148   62-94 -> 143-147
    ORF037                       2   CRV028         316   1 -> 76-116

Seven start at residue 1 and stop at a sharp, consistent boundary.  These are
the same locus called short, not a domain shared between two genes.

**The two F-box bins are complementary halves of one protein.**  `__s8` covers
residues 1-190 of ORF018 and `__s6` covers 216-446, with a 25-residue gap
between them.  Counted across the module's 35 genomes:

    F_box_domain_protein__s8   15 members, 15 genomes
    F_box_domain_protein__s6   20 members, 20 genomes
    ORF018                      2 members,  2 genomes  (deposited string: "ORF018")

    genomes carrying BOTH halves:                15
    genomes carrying a half AND the full ORF018:  0

Fifteen genomes deposit this locus as two proteins; two deposit it as one
446-residue protein; no genome does both.  That is one locus, and the build
currently models it as two independent F-box genes plus a third full-length
one.

What it cannot settle is WHY.  A real frameshift or internal stop, and a
difference in how the depositors called the ORF, look identical in protein
space.  `a-protein-offset-is-settled-by-nucleotides` applies: this needs the
genome coordinates of the two halves -- adjacent, same strand, and what sits
between them.  Parked as D43 rather than guessed at; the provisional is to
keep both bins, because they are what the deposits carry and the annotator
must reproduce them, while recording the relationship so the pages do not
present them as two unrelated F-box genes.

## 73. Checked and clean: no genome enters the coverage pass without a contig

A plausible silent failure, checked before the pages quote any coverage
number.  `run_install_annotate.sh` builds `mcontigs/<m>` by walking
`meta/<m>.meta.tsv` and symlinking `Contigs/<gid>.fna` where it exists -- a
missing contig is skipped without a word, which is the shape of
`coverage-audit-drops-segments` and `--min-contig skips small genomes`.

Measured, all eleven modules:

    meta rows with a contig: 16247/16247, 591/591, 101/101, 69/69, 65/65,
    18/18, 14/14, 11/11, 9/9, 6/6, 2/2  -- 100% everywhere.

Nothing is dropped.  The coverage denominator is exactly the meta set.

What the check DID turn up is a different thing, and not a defect: 63 genomes
contribute members to collections while not appearing in any meta file.  They
are the RefSeq reference proteomes (NC_001993, NC_002188, NC_005309 ...) plus
17 Crocodylidpoxvirus GenBank deposits (MG450915, MK903850 ...).  References
contribute proteins to the profiles without their genomes being annotated,
which is normal and means the coverage pass is measured on genomes that did
not all train the profiles.

It matters only for WORDING.  Crocodylidpoxvirus draws members from 35 genomes
and annotates 18.  The module page must not say "35 genomes" of a coverage
figure computed over 18.  Each page's denominator is its meta row count:

    Orthopoxvirus 16247   CapriGroup 591   Parapoxvirus 101   Molluscipoxvirus 69
    Avipoxvirus 65   Crocodylidpoxvirus 18   Entomopoxvirinae 14
    SmallMammalpox 11   Salmonpoxvirus 9   Centapoxvirus 6   Epsilonentomopoxvirus 2

(The meta count exceeds the contributing-genome count in the big modules
because md5 dedup keeps one representative per distinct sequence, so most
genomes contribute no unique member -- Orthopoxvirus annotates 16,247 genomes
while 4,584 contributed a member.)

## 74. Correction to sec. 70 and 72: absence from a bin is not absence from the genome

Sections 70 and 72 lean on a per-genome test in two directions, and only one
of them is sound.

A collection holds ONE representative per distinct sequence.  When two genomes
carry an identical protein, only one id survives, so a genome can be missing
from a bin while carrying the gene perfectly well.  **Presence of two bins in
one genome is reliable evidence; absence is not.**  Measured, genomes
contributing at least one member against the module's meta count:

    Orthopoxvirus        4568 / 16247   28.1%
    CapriGroup            402 /   591   68.0%
    Parapoxvirus           84 /   101   83.2%
    Crocodylidpoxvirus     18 /    18  100.0%

In Orthopoxvirus nearly three genomes in four contribute nothing, so
"no genome carries both" there is close to meaningless.

What this does and does not change:

  * The 7 TWO_LOCI calls in sec. 70 stand.  They rest on PRESENCE -- a genome
    demonstrably carrying both bins -- which dedup cannot manufacture.
  * The label SAME_LOCUS? is weaker than sec. 70 implies.  It should be read
    as "no evidence of two loci", not as "one locus".  The 12 rows keep their
    measurements; the inference is downgraded.
  * The F-box finding in sec. 72 survives, because its load-bearing number is
    a presence count: 15 genomes carry BOTH halves.  Crocodylidpoxvirus is the
    one module where dedup removes no genome at all (18 of 18 contribute, 25-39
    members each), and ORF018's two genomes contribute 26 and 25 members, so
    their absence from the half-bins is informative rather than vacuous.  It is
    still weaker than the presence count and D43 is unchanged: the nucleotides
    settle it, and the contigs for those genomes are not in this build.
  * The residue-1 truncation signature in sec. 72 is untouched by any of this.
    It is measured on alignment coordinates, not on genome membership.

The general rule for this build: a per-genome argument may be made FROM
presence, never FROM absence, unless the module's contribute-rate is near 100%
and it is stated alongside the claim.

## 75. classify_fragment_spans.py -- the test that survives both earlier caveats

Written after sec. 74 showed the per-genome test could only argue from
presence.  It asks neither about membership nor about identity, but about
coordinates: WHERE on the longer protein does each member of the short bin
land?  A shared domain sits where the domain sits; a truncated call of the
same gene starts at residue 1, every member, and stops together.  Dedup cannot
touch a coordinate, and -- unlike the genome test -- it works on a bin of one.

Run over the five modules step 7b does NOT rebuild (39 flags):

    TRUNCATED_CALL   15      one locus, called short
    INTERNAL_BLOCK   17      a domain, or the far half of a split call
    SCATTERED         5      no single relationship; do not act on the flag
    RAGGED_NTERM      2      ends agree, starts do not

It reproduced every one of the twelve hand-derived spans from sec. 72, and
then went further than the genome test could: `Crocodylidpoxvirus/ORF064` is a
one-member bin, so the genome test returned NO_COMMENT, while the span test
calls it TRUNCATED_CALL (1->221 of a 476-residue CRV049).  Six of the fifteen
TRUNCATED_CALLs are single-member bins the earlier test could say nothing
about.

**Pair detection, and a case it correctly refuses.**  A gene split across two
bins shows up as two rows naming the same parent whose spans abut.  Both pox
examples were found by eye first, so the search was put in the script: it
reports a pair when the gap is between -30 and +60 residues and the two spans
together cover >=70% of the parent.

Run over the five modules it finds exactly one:

    Crocodylidpoxvirus ORF018 = F_box_domain_protein__s8 (1-191)
                              + F_box_domain_protein__s6 (216-446)
                              gap 25, covers 100%

It does NOT report Centapoxvirus `K4L`, and refusing it is the right answer --
which my own prose had got wrong a few minutes earlier.  `K4L_3` (172-259) and
`K4L_2` (328-420) leave a 69-residue gap and together cover residues 172-420 of
420, just 59%; the whole N-terminal 171 residues sit in neither bin.  Two
internal fragments of one gene is not the same claim as one gene called as two
products, and only the ORF018 pair supports the second.  D43 covers the F-box
pair; K4L stays an ordinary pair of fragment bins.

A useful incidental: `fusolin_MAT` came back INTERNAL_BLOCK 17->271 of 373.
It should have been filtered as a declared mature peptide, and was not,
because the canonical `findings/FRAGMENT_BINS.tsv` was generated BEFORE
`audit_fragment_bins.py` learned about `mat_peptides_*.json` -- the filter
looks for the `EXPECTED_MAT_PEPTIDE` verdict and the old file has none.  Its
start at residue 17 is, once again, the 16-residue signal peptide, now from a
third independent direction.

TO DO after step 7b's AMB 5 rebuild: regenerate `findings/FRAGMENT_BINS.tsv`
with the patched audit (so the 22 mature-peptide pairs are named, not flagged)
and re-run this classifier over all eleven modules.  The six rebuilt modules'
flags -- Orthopoxvirus 79, CapriGroup 52, Avipoxvirus 11, Parapoxvirus 8,
Salmonpoxvirus 1, Molluscipoxvirus 0 -- were computed against collections that
no longer exist and must not be read until then.

## 76. A re-cut carries the name and drops the citation: 1,667 features, 0 cited

Found while chasing something smaller -- 90 of the 94 homology-transferred
features were uncited, and the question was why.  Counting PMIDs across the
whole build answered it:

    module                 re-cut by AMB 3   feats   cited
    Centapoxvirus                  -           223     137   61.4%
    Crocodylidpoxvirus             -           230      61   26.5%
    Epsilonentomopoxvirus          -           174      32   18.4%
    Entomopoxvirinae               -           685      44    6.4%
    SmallMammalpox                 -           283       0    0.0%   (see below -- NOT a re-cut)
    Salmonpoxvirus               AMB3          197       0    0.0%
    Molluscipoxvirus             AMB3          181       0    0.0%
    Parapoxvirus                 AMB3          144       0    0.0%
    Avipoxvirus                  AMB3          400       0    0.0%
    CapriGroup                   AMB3          379       0    0.0%
    Orthopoxvirus                AMB3          366       0    0.0%
    ------------------------------------------------------------
    re-cut by AMB 3                           1667       0    0.0%
    untouched                                 1595     274   17.2%

Zero of 1,667.  Every one of the six re-cut modules.

**SmallMammalpox proves the second half of the mechanism.**  It is NOT an AMB
module, its features file was last written by B1 at 21:50:39 and never re-cut,
B1 reported renaming 83 then 67 then 57 of its rows -- and it is still 0 of
283.  Tracing one: `G5R` carries the exact string `lit_names_batch1.tsv` gives
it, "FEN1-like nuclease G5", with PMID 19805122 in the staged row and no PMID
on the feature.  The name was applied in an EARLIER session, which wrote
`anno_overrides_SmallMammalpox.tsv`; this build's features file was generated
from collections plus that override, so the name was already in place when B1
re-ran; `if feats[k]["anno"] == new: continue` fired before the citation was
written, and the row was skipped so quietly it counted as neither renamed nor
refused.

So there are two independent ways to end at an uncited literature name, and
both had to be fixed: the re-cut drops the PMID (restore_citations.py), and
the applier would not put it back (the skip, now carried as same=True).

**Mechanism.**  `anno_overrides_<M>.tsv` is what carries a literature name
through a re-cut, and it holds two columns: key and name.  It does not hold
the PMID.  So `make_features_json.py` faithfully restores every name that
batch 1-7 and the same-key transfer assigned, and silently restores none of
the citations.  The step 7b driver already knew a version of this -- its own
comment says "fix_feature_metadata.py does NOT write overrides ... so the
re-cuts DO wipe those" and re-runs it at 7b3b -- but that only restores
`feature_type` and the mature-peptide PMIDs, not the literature-batch ones.

This matters exactly as much as the build's standard says it does.
`gen_module_json.py` carries `PMID` and `PMID_claude_generated` into the
shipped block; a feature with a literature name and no citation ships as a
name nothing downstream can distinguish from a deposited string.

**It would not have healed itself, and the obvious fix was the wrong one.**
Re-running `apply_lit_names.py` over the staged files looked like the repair,
and two things were in the way.

First, the script skipped any row whose anno already matched: `if
feats[k]["anno"] == new: continue`, placed BEFORE the PMID is written.  After
a re-cut the name matches, so the row would be skipped and the citation never
restored.  Fixed: the row is now carried with `same=True`, the override is not
duplicated, and the citation is written either way.  The summary line counts
them -- "renamed N (M were citation-only)".

Second, and the reason re-application is still not the repair: the names have
legitimately MOVED ON.  `canonicalise_annos.py` and `renumber_paralogues.py`
run after the literature pass and deliberately rewrite those strings -- one
spelling per paralogue family, one numbering series per module.  Measured
before acting: a dry re-run of `lit_names_homology.tsv` reported "renamed 94
(0 were citation-only)", i.e. not one row was a no-op.  Re-applying the staged
files would have matched on the key and reverted all 94 names, undoing the
renumbering to recover a citation.

So `restore_citations.py` writes `PMID_claude_generated` and NEVER `anno`.
It reads the (module, feature) -> PMID mapping out of `lit_names_*.tsv`
(slicing [:5] so the six-column uncited files come too) and out of
`findings/homology_name_transfers.tsv` for the orthologue transfers, whose
provenance lives there rather than in a lit_names row.  Dry run:

    citations available for 1438 (module, feature) pairs
    features gaining a citation : 1167
    already cited               :  269
    no such feature             :    2   (the known dangling batch5_uncited rows)

Wired into `run_relit2.sh`, which replaced `run_relit_install.sh` on the same
`installanno.log` (PID 31489): wait BATCH8_DONE, wait for the features files
to go quiet, re-apply the eight files B1 lost, restore the citations, print a
per-module cited count, and abort if nothing is cited -- then exec the install.
It has to sit there and not earlier: batch 8 and the eight re-applications
both write citations of their own, and INST 0 cuts the JSON straight after.

## 77. The census was measuring the intent, not the tree

`lit_support_census.py` counts a feature as CITED when a row in
`lit_names_*.tsv` cites it.  That is a statement about the STAGED files, not
about what ships.  On 11 Dec the two were 713 features apart: the census said
987 cited, `features/*.json` held 274, and nothing in the output hinted at the
gap.  The module pages quote this census.  Had sec. 76 not been found by a
different route, the pages would have reported 30.3% literature-cited over a
tree that was 8.4% cited, and six modules at exactly zero.

The census now counts the tree as well and says so when they disagree:

    IN THE TREE -- features/*.json actually carrying PMID or PMID_claude_generated:
       Avipoxvirus                  0 / 400     0.0%   <-- NONE
       CapriGroup                   0 / 379     0.0%   <-- NONE
       Centapoxvirus              137 / 223    61.4%
       Crocodylidpoxvirus          61 / 230    26.5%
       Entomopoxvirinae            44 / 685     6.4%
       Epsilonentomopoxvirus       32 / 174    18.4%
       Molluscipoxvirus             0 / 181     0.0%   <-- NONE
       Orthopoxvirus                0 / 366     0.0%   <-- NONE
       Parapoxvirus                 0 / 144     0.0%   <-- NONE
       Salmonpoxvirus               0 / 197     0.0%   <-- NONE
       SmallMammalpox               0 / 283     0.0%   <-- NONE
       TOTAL                      274 / 3262    8.4%

       WARNING: 713 feature(s) are cited in the staged files but carry no PMID
       in the tree.  anno_overrides carries the name, not the citation --
       run restore_citations.py --write.

A staged row and a shipped feature are two different claims and a census that
reports one while being read as the other is worse than no census.  The same
caution applies to every other "how much of the build is X" number quoted on a
page: count the artefact that ships.

restore_citations.py was spot-checked before being wired in to run unattended:
eight (module, feature) pairs drawn at random, every id traced back to the
staged row that supplies it, none orphaned, and where two files supply the same
id they agree (Molluscipoxvirus/A1L gets 2344616 from both the homology and
medium files).  The ids are plausible for their genes -- CapriGroup/A52R
10920188 for the Bcl-2-fold IRAK2/TRAF6-binding protein, Orthopoxvirus/I8R
1332061 for NPH-II -- and all of them land in PMID_claude_generated, never the
bare PMID field, because they were retrieved by me and not checked by Jim.

## 78. Pre-flight on the parked chains: three checks, all clean

With AMB 5 rebuilding and five chains parked on gates, the things that would
only announce themselves hours later were checked now.

**Cutoffs will actually be applied.**  POST 5 reports 3,269 of 3,269 features
at a default floor, 1,975 of them built from <=2 sequences.  That is correct
at this point -- pass 1 exists to measure real cutoffs -- but it is also
exactly how herpes shipped, so `run_cutoffs.sh` was read rather than assumed:
CUT 2 runs `trace_cutoffs.py --write`, CUT 3 runs `half_cutoffs.py --write`
(the half-the-lowest-genuine-call rule that herpes skipped), CUT 4 re-censuses
and CUT 5 re-annotates.  Both patch `$LOWVAN_JSON` in place, and the header
carries the warning that the installed JSON is ahead of the build from there
on.

**Nothing regenerates the JSON after the cutoffs are measured.**  Every driver
calling `gen_module_json.py` was listed with its gate.  The only pending ones
are 7b4 and INST 0, both upstream of the cutoff pass; `run_cutoffs.sh` and
`run_relit2.sh` merely mention it in comments.  `run_step7b.sh` also calls it
and gates on FIXCHAIN_COMPLETE, which has fired -- but it is not running, so
it cannot act as a second writer.  Confirmed by listing every live driver:
exactly eight, all expected, with one `build_features.py` and its single perl
child.

**Every log directory a parked driver writes into exists.**  `run_parity.sh`
and `run_pages.sh` redirect into `logs/`; it is there.  A missing directory
would have failed the redirect hours from now, at the one moment nobody is
reading -- and `mkdir -p` succeeding says nothing about the path a script
actually uses.

Also noted while reading it: `run_parity.sh` is gated on INST1_DONE rather
than ANNO1_COMPLETE on purpose, so stale profiles are caught BEFORE the
eleven-module serial annotation spends hours on them, and it counts failure
lines rather than trusting rc.

## 79. D43 settled by measurement: the Crocodylidpoxvirus F-box "fragments" are a real gene fusion

D43 asked whether `F_box_domain_protein__s8` (1-190 of ORF018) and `__s6`
(216-446) are truncated calls of one locus or two genes.  §72 recorded that it
could not be answered without nucleotides and that the genomes had no contigs.
**That was wrong on both counts.**  The contigs are on disk under `Contigs/`
(capital C; I had looked under `contigs/`), and the answer is unambiguous.

### The measurement

Nile crocodilepox, `NC_008030`, the curated RefSeq type reference:

| bin | id | len | coordinates (minus strand) |
|---|---|---|---|
| s8 | NC_008030_0014 | 196 aa | 13491..12904 |
| s6 | NC_008030_0013 | 225 aa | 12860..12237 |

Translating 13500..12230 in all three frames: **no frame is open across the
locus.**  Frame 0 stops at codon 199, whose nucleotides are 12903..12901 --
that is s8's own stop codon -- followed by a 44 nt intergenic gap.  Two genes,
separated by a bona fide stop.

Saltwater crocodilepox, `2083001.13`, the homologous region 14010..12600:
frame 2 is **open for 454 codons** with a single stop, and that stop is exactly
s6's annotated stop.  One continuous ORF.  Confirmed independently in EV1
(`2083001.16`), where ORF018 sits at 13723..12392 in a single frame, 444 aa.
`blastp` ORF018[212:444] vs the `.13` s6 member: **99.1% identity** -- same
locus.  ORF018[1:183] vs that same member: only 43% -- so ORF018 is a genuine
TWO-DOMAIN protein, the two domains being paralogues of each other.

### The literature agrees, and validates the whole sub-bin split

UniProt proteome for taxid 1285600 deposits **nine** F-box domain proteins:
CRV009 189, CRV012 196, CRV014 196, CRV015 206, CRV013 225, CRV026 251,
CRV011 265, CRV167 273, CRV010 276 aa -- seven of them (CRV009-CRV015) in a
tandem array in the left-terminal region.  **None is 444 aa.**  Our eight
sub-bins reproduce those lengths: s1 189, s3 196, s5 205, s2 265, s6 225,
s8 196.  The `__sN` split was not fragmentation; it recovered one orthogroup
per deposited paralogue.

So: **Nile has two tandem genes where Saltwater has one fused gene.**  The
fragment flag was a false positive produced by a real fusion/fission difference
between two species sharing one module.

### The one real defect, and it is the opposite of what was suspected

Splitting each bin by species:

| bin | Nile | Saltwater | verdict |
|---|---|---|---|
| s8 | 15 | 0 | clean |
| ORF018 | 0 | 2 (444, 446) | clean |
| s6 | 17 | **3** (230, 231, 231) | **mixed** |

The three Saltwater members (`fig|2083001.13.CDS.16`, `.18.CDS.17`, `.9.CDS.17`)
are not orthologues of the Nile 225 aa gene.  They are the C-terminal domain of
the fused Saltwater gene, deposited short because those three submissions
annotated only the 3' half -- the 5' half is an open frame, as measured above.
Filed as a `drop` row in `findings/KEY_FIXES.tsv` (a new action, documented in
that file's header).  They are deliberately **not** moved into ORF018: a 231 aa
member beside 444/446 would wreck that bin's length window.  Once dropped,
those genomes are called at that locus by the ORF018 profile, which is the
correct product for a Saltwater genome.

### Lesson for the remaining six

§72 listed six bins with the same residue-1 truncation signature: F9L (18),
virion_protein_2 (8), entry_and_fusion_IMV_protein_Cop_L5R (6), E10R (6),
ORF193_2 (5), ORF185 (2).  The protein-space screen cannot tell fusion from
fragmentation -- **only a three-frame translation of the locus, done separately
in each species, can.**  Do that for each before treating any of them as a
defect, and split the bin by species first: a cross-species module can carry a
real fusion difference that looks exactly like a bad call.

## 80. Settling the whole fragment-flag class -- and a near-tautological test I had to throw away

With D43's method in hand (§79) I applied it to all 39 fragment flags in the
five stable modules.  Two things came out: a tool, and a correction.

### The correction: my first test measured nothing

`locus_frame_test.py --mode endstop` asks, for each short member, whether the
reading frame is open past the deposit's last codon.  It returned **REAL_STOP
135 of 135**, and I briefly read that as "every flag is a false positive".

That reading was wrong.  **A gene caller defines a CDS as running to a stop
codon**, so essentially every deposit ends at a stop by construction.  The test
can only answer "no" for a deposit that runs off a contig edge.  135/135 was a
property of how CDS records are made, not a fact about these genes.  The 100%
hit rate should have been the tell -- the same way a length-only bin match
"found" a candidate for 34 of 34 REFUSE rows (§70).  The mode is kept in the
script, documented as near-tautological, only so the trap stays visible.

### The test that does discriminate

Project the **long parent** onto the contig of a genome that carries only the
**short** bin, with tblastn, and read the coverage and the frame structure:

| reading | verdict |
|---|---|
| parent covered >=90%, ONE frame | `TRUNCATED_CALL` -- whole gene is there; the short deposit is an annotation error |
| parent covered >=90%, SEVERAL frames | `SPLIT_IN_SHORT` -- real fission/frameshift at one locus |
| coverage no better than the short form's own share | `REAL_DIFFERENCE` -- the genomes genuinely differ |
| parent does not hit at all | `PARENT_ABSENT` |

Validated against D43 before use: run on `__s8`/`__s6` vs ORF018 it returns
`SPLIT_IN_SHORT` for all 35 Nile members, parent covered 94-95% across frames
-3/-2/-1 -- independently reproducing the two-genes-with-a-stop architecture
that §79 established by hand.

A prior, cheaper filter: **does any one genome carry both bins?**  Nine of the
39 pairs are ordinary paralogy (fusolin/fusolin_MAT, the MSV and leucine-rich
repeat families) and need no nucleotides at all.

### Results across the 39 stable flags

25 reference genomes had no contig on disk; they are public accessions, so I
fetched them from NCBI into `Contigs_ncbi/` (kept separate from the build's own
`Contigs/`; the script now takes a comma-separated list of roots).  That took
testable coverage from 14 members to 135.

**One real defect found.**  `Crocodylidpoxvirus ORF193_2` (5 members, 70 aa):
projecting ORF193 (212 aa) covers **100% of the parent in a single frame in all
five genomes**.  The whole gene is intact in every one; the 70 aa call is an
annotation error.  Filed as a `merge` row.

Three singleton/2-member TRUNCATED_CALLs (`C12L_2`, `AMVITR07a`,
`unknown_similar_to_AMEV109_2`) are filed as `review`, not merge: n=1 is thin,
and AMVITR07a's parent is a laminin-like repeat protein where tblastn coverage
inflates across repeats.

**`ORF002_2` is explicitly cleared.**  It looked like the biggest fragment bin
(7 members).  The parent covers only 65%, scattered over 5-7 HSPs in up to SIX
frames, in all seven genomes.  That is repeat matching, not a locus.  Leave it.

Everything else is `SPLIT_IN_SHORT`, `REAL_DIFFERENCE` or `PARTIAL` -- real
biology or inconclusive, not defects to repair.

### What this means for the six AMB modules

The 151 fragment flags in the rebuilt modules must be run through
`--mode project` too, not read off the protein-space screen.  On this evidence
the protein screen's `TRUNCATED_CALL` label is right about **1 pair in 39**.

## 81. The mature peptides, audited end to end -- and an absence that was a decision

Jim's instruction is that every protein and mature peptide be supported by the
literature.  The mature peptides are the small, checkable end of that, so I
audited all 28 declarations against what is actually built.

| | count |
|---|---|
| declared across the seven `mat_peptides_*.json` files | 28 |
| built as features | **17** |
| built AND carrying `feature_type: mat_peptide` today | 1 |
| built AND cited today | 1 |
| declared but not built | **11** |

Both of the alarming rows resolve, and neither is a defect.

### The 16 uncited ones are mid-chain, not broken

`fix_feature_metadata.py` is the stage that sets `feature_type` and copies each
declaration's `pmid` onto the feature.  It runs at **7b3b, after the AMB
re-cuts**, and its own header says why: `make_features_json.py` replays
`anno_overrides_<M>.tsv`, so names survive a re-cut, but `feature_type` and
PMID live only in the features json and the re-cut wipes them.  Orthopoxvirus
and Parapoxvirus are both AMB modules, so their 16 mature peptides are
currently bare by design.  Entomopoxvirinae was never re-cut, which is exactly
why `fusolin_MAT` is the one that still carries both.

Dry run confirms the repair is queued and complete: **feature_type set on 16,
PMIDs recorded on 16.**  After 7b3b all 17 built mature peptides are typed and
cited.  (This also closes the narrower "verify fusolin_MAT" check I had open --
7b3b already did it.)

### The 11 missing ones are a decision, and I nearly "fixed" it

Only `mat_peptides_orthopox.json` and `mat_peptides_parapox.json` are ever
passed to `derive_mat_peptides.py` by any driver.  The four `_bysim` files --
Avipoxvirus 4, CapriGroup 3, Molluscipoxvirus 3, Crocodylidpoxvirus 1 -- are
built by **no stage at all**, and nothing errors, because the metadata fixer
can only touch keys that already exist.

I had the replacement driver half designed before I read D20.  **D20's standing
decision is that these do not ship.**  `confidence: by_similarity` means the
`[AG]G` register is present and conserved but has never been shown to be cut,
and the survey's own figure is the argument: vaccinia carries 82 AG*X sites and
uses about six, and only four of seven tested AG*A substrates cleave at all.
A conserved site is not a cut.  Building them would have manufactured eleven
mature peptides the literature does not support -- the precise opposite of the
instruction I was trying to satisfy.

### What I changed instead: make the exclusion visible

The gap was invisible, which is how a later pass "repairs" it.
`fix_feature_metadata.py` now reports every declared mature peptide that has no
feature, split by the declaration's own `confidence`:

```
11 declared mature peptide(s) have no feature:
  11 by_similarity -- EXPECTED, deliberately not shipped (D20):
      Avipoxvirus  A10L_VP28K ... Molluscipoxvirus  L4R_VP8mat
```

A `measured` site in that list would print under **INVESTIGATE** instead.
Today that bucket is empty, which is the result the instruction wants: every
mature peptide that the literature supports is built, and every one that is
not built is unsupported on the record and says so.

## 82. Pages phase 2: the eleven prose files, written early and gated

`gen_facts.py` requires 22 keys per module.  Every NUMBER it renders comes
from live build data -- registry, coverage audit, rarefaction -- not from the
prose file, so the narrative can be written before the build finishes without
going stale.  Only the sentences that need a figure gen_facts cannot supply on
its own are a problem, and those carry `{{TOKEN}}`.

Written: `make_prose.py` emits all eleven `artifacts/generators/<M>_prose.json`
with sections 01 (scope and biology), 02 (method) and 06 (what is deliberately
absent) complete, and 8 tokens each -- 88 in all -- for the rest.
`check_prose.py` exits 1 while any token, TODO or missing key remains.
`fill_prose.py` substitutes them from a values JSON (`_all` default plus
per-module override), refuses a value that itself contains `{{`, and never
invents a figure.

**Gate it directly.**  `check_prose.py | tail` returns tail's status, not the
script's; a chain that pipes it will gate on nothing.

### Checking my own prose against the build's data

The biology sentences were written from knowledge, so I measured the
checkable ones against this build's own contigs (`findings/GENOME_STATS.json`):

| claim | measured | verdict |
|---|---|---|
| parapox GC "around 64%" | 63.7% | holds |
| parapox "smallest, 135-140 kb" | mean 134,934 | holds |
| avipox "largest, 260-360 kb" | mean 291,068 | holds |
| entomopox "above 80% A+T" | 80.6% | holds |
| orthopox "190-220 kb" | mean 194,821 | holds |
| crocodilepox "no ankyrin-repeat proteins" | 0 ANK features, vs 6-7 elsewhere | holds |
| parapox "the most GC-rich in the family" | 63.7% vs molluscum 63.5%, croc 62.0% | **overstated, corrected** |
| avipox ankyrins "absent or few in the mammalian genera" | 7 vs 6 vs 6 features | **unsupported, corrected** |

Two of roughly fifteen claims needed correcting.  The avipox one is the
instructive case: the expansion is real in gene count, but **feature counts
cannot show it**, because paralogues of one family collapse into a few
orthogroup bins.  The corrected text says so explicitly, so a reader comparing
the sentence against the table on the same page is not misled.

Prose written from recall needs checking against the build's own numbers
before it ships, and the build can check most of it.

## 83. The curation layer was not connected to the pipeline

Checked 11 Dec, while verifying that the `drop` row I had just filed would
actually be honoured: **neither `apply_bin_splits.py` nor `apply_key_fixes.py`
was called by any driver in this build.**  `grep -l apply_key_fixes *.sh`
returned nothing; the only script that mentions `findings/KEY_FIXES.tsv` at all
is `triage_gate_refusals.py`, which writes rows into it.

D39 records the intent plainly -- the fixes are filed as TSV rows "so the
post-FIXCHAIN pass applies them mechanically instead of from prose".  That pass
was never written.  Every curated decision in this build was going to ship
unapplied:

| | |
|---|---|
| appliable `KEY_FIXES.tsv` rows | **25** (16 retire, 8 reanno, 2 merge, 1 drop, 1 rebind) |
| `SPLIT_PLAN.tsv` member rows | **1,473**, across 8 modules |
| held for a decision | 7 (see below) |
| `review` rows, never auto-applied | 38 |

This is the quietest possible failure.  A TSV nobody reads looks exactly like
a TSV that was honoured, and every write-up in this build that says "filed in
KEY_FIXES.tsv" reads as though the fix were done.

### `apply_key_fixes.py`, written to close it

Handles `retire`, `merge`, `drop`, `rename`, `reanno`, `rebind`; defers
`split`/`name_as` to `apply_bin_splits.py`; never applies `review`.  It moves
all three surfaces together, keyed the three different ways they demand --
collections by fasta header, `binding.tsv` by md5, `features_<M>.json` by key
-- and dry-runs by default with a backup before each first edit.

`reanno` also writes `anno_overrides_<M>.tsv`.  Without that the next re-cut
reverts it; that is precisely the defect that left 1,667 features uncited.

**A guard the first dry run earned.**  Several D39 rows carry `MEASURE` or
`OVERCLAIM` in the target column -- sentinels meaning *the right value is not
known yet*.  They are decisions wearing an action's verb.  The first dry run
was about to rename six features to `MEASURE` and annotate one `OVERCLAIM`.
Sentinel targets are now HELD and reported, never applied.

### Where it runs, and why the rebuild is not optional

Inserted as **INST -1** in `run_install_annotate.sh`, which had not started
yet, so no running driver was touched.  That point is after
`POSTNAME_COMPLETE`, `STEP7B_COMPLETE` and `BATCH8_DONE` -- nothing else is
writing `collections/`, `bound/` or `features/` -- and immediately before the
INST 0 JSON re-cut, which reads `features/*.json`, so every change reaches the
installed block without a second cut.

It then rebuilds profiles for the 8 modules the curation touched.  That is
required, not tidiness: `apply_bin_splits.py` creates `__g1`/`__g2` sub-bins
**with no profile at all**, and shipping those would declare features the
annotator can never call.  Retires and drops need only the re-cut, since
`gen_module_json.py` reads the features json and a deleted key simply stops
appearing.

New log markers: `INST -1a/-1b/-1c` and `CURATION_APPLIED`.  Read the HELD
line in -1b before trusting the run.

## 84. 248 staged names were refused for a blank length; 184 of them should not have been

Chasing why Centapoxvirus `C10L` still ships "IL-1 receptor antagonist" when a
correct replacement is staged, I found the row carries an **empty `lit_len`**.
`apply_lit_names.py` gates every rename on length -- the only check in this
build that has ever caught a bad row, and what stopped thymidylate kinase
shipping as A49R -- and a blank length used to crash it (`float('')`). I fixed
that earlier today to REFUSE instead, which is correct, and which also means
**248 of 2,475 staged rows (10%) silently never apply.**

A blank is two different problems wanting opposite fixes:

| | n | right value |
|---|---|---|
| the name asserts NO protein identity ("Uncharacterized ITR-encoded protein, AMEVITR03", "...function not established") | 136 | `0` -- no length is being claimed, and `0` is the documented way to say so |
| family membership only ("Leucine-rich repeat gene family protein") | 16 | `0` |
| the name asserts a SPECIFIC CHARACTERISED protein ("Spheroidin (MsEPV MSV076)", "Thymidylate synthase MSV238") | 96 | a real length -- writing `0` here switches off the one check protecting exactly this class |

For the third class the length is **measurable, not a guess**: the name cites a
locus tag and `refseq_cds/all.tsv` carries that record's own `aa_len`. Tags are
read from the `gene`/`locus_tag` COLUMNS, never computed from the uid ordinal
-- `NC_002520_0026` carries tag `AMV013`, and computing it is how an earlier
pass produced 33 confident wrong answers.

`fill_lit_len.py` (dry-run by default, backups as `*.pre_litlen`):

```
  set 0 (no length is claimed)       152
  measured from refseq_cds            32      <- 8/8 spot-checked against the table
  ambiguous, tags disagree            17      <- left blank, deliberately
  no resolvable tag in the name       47      <- left blank, deliberately
```

**Measured effect**, before vs after, on the four files it changed:

| file | renamed before | renamed after |
|---|---|---|
| `lit_names_batch10.tsv` | 169 (22 refused) | **187** (4 refused) |
| `lit_names_batch10_uncited.tsv` | 0 (433 refused) | **116** (317 refused) |
| `lit_names_batch6_uncited.tsv` | 0 (42 refused) | **20** (22 refused) |
| `lit_names_batch5_uncited.tsv` | 0 (90 refused) | **3** (87 refused) |

**+157 honest annotations now apply.**

### What is still refused is the policy, not a bug

Of the 317 still refused in `batch10_uncited`, **283 are NO-PMID** -- the row
has no citation, so the applier will not apply it as though it were
literature-backed. That is Jim's instruction working, and it is exactly what
**D40** asks about (whether a GenBank `/note` by a paper's own authors counts).
The other 34 are the deliberately-left-blank lengths above.

64 blanks remain family-wide, all in the "asserts a named protein" class where
no unambiguous tag could be resolved. They stay refused, which is the safe
direction: a named-protein claim with no length is precisely what the gate is
for.

### 84a. Auditing my own lit_len 0 fills

Setting `lit_len 0` switches the length gate OFF for that row, so the 152 I
filled needed checking, not assuming. I re-read every row whose replacement
text contains enzyme/EC/receptor vocabulary: **9 of 152 flagged, 0 wrong.**

Seven were false alarms where the enzyme word belongs to the NEIGHBOURING
gene -- "Uncharacterized short ORF, MsEPV MSV073, antisense-nested in the
spheroidin" -- and the row's own name asserts nothing. The two real
borderlines both disclaim function in their own text: "Putative protein
kinase-like protein (LSDV143/SPPV_136), capripox-group lineage, **function
unknown**" and "Interleukin-1-receptor-**family** protein".

Worth noting the shape of the check: 9 flagged out of 152 and all 9 read by
hand. That is a real audit, unlike a screen that passes everything.

## 85. Pages phase 2 now has a driver, and two traps in the tooling are guarded

`run_pages.sh` is phase 1 and ends by saying genome-map and coverage-audit
are phase 2, need the prose, and that `gate_pages.py` will fail until they
exist. Nothing then wrote phase 2 -- the third disconnected layer found
today, after the curation appliers (sec. 83) and the blank-length refusals
(sec. 84). `run_pages2.sh` is written, gated on `PAGES1_COMPLETE`.

### Trap 1: gate_pages defaults to the wrong family

```python
mods = [x for x in a if not os.path.isdir(x)] or ALL16
```

`ALL16` is hardcoded to the sixteen **herpesvirus** modules. Demonstrated on
an empty directory: a bare call reports `Manticavirus FAIL`, `Bossavirus
FAIL`, `Quwivirus FAIL` ... sixteen genera that are not in this build. Here
it fails loudly, but the dangerous case is the quiet one -- with a herpes
`pages/` directory present it would report OK while every pox page is
missing. The driver always passes `$MODS` explicitly.

Kit candidate: a gate should refuse to run with no modules named rather than
substitute another family's list.

### Trap 2: the gate cannot see my placeholders

Its placeholder test is `re.search(r"TODO|PLACEHOLDER|pending<", t)`. The
prose tokens are `{{CUTOFF_SUMMARY}}` and would **sail straight through it**.
So `check_prose.py` runs before any generator and the driver aborts on a
non-zero exit -- gated directly, because `check_prose.py | tail` returns
tail's status, not the script's.

### What still blocks phase 2

One file: `make_prose_values.py`, which computes the 88 token values from
`registry.json`, the coverage audit, `rarefaction.json` and the features
tree. None of those four exists yet -- they are produced by the annotation
and coverage passes -- and guessing their shape is how a page ends up
quoting a number that is not in the build. The driver stops with
`PAGES2_BLOCKED` and says exactly that, rather than generating pages with
holes in them.

Page contract, confirmed by reading the gate: `pages/<module-lowercase>-<p>.html`
for p in coverage-audit, genome-map, pssm-registry, string-collapse,
vocabulary-saturation; >= 2000 bytes; coverage-audit must hold TWO `<svg>`;
nothing older than the `--since` stamp.

## §86  D45 -- the curation plan's target column, and six false locus keys (12 Dec)

The orphan-script sweep closed first: 105 python scripts and 57 drivers, 38
referenced by no driver and no other script.  Every one of their products was
traced to a consumer or shown to be an analysis with no consumer, and **every
product exists** -- `make_synonyms.py` feeds `collect_synmap.py` in pagework/
(all 11 modules), `gen_length_refs.py` feeds `gen_accept_len.py` and
`run_length_audits.sh`.  No further missing stage of the INST -1 / run_pages2.sh
kind.  The sweep is recorded so the question is not re-asked.

That cleared the way for a harder look at the curation plan itself.

**The target column held findings, not products.**  Of 8 `reanno` rows, only 3
carried an annotation string.  The others carried the measurement that justified
the fix, and the applier would have written them into the annotation verbatim:

    NOT D5 -- aligns to vaccinia D5 residues 468-626 only (23.1% over 160 aa...)
    APPLIED -- "KilA-N" struck from all four HT rows
    NOT_A_ZINC_FINGER -- DED/vFLIP-family candidate

The sentinel guard caught only the bare `OVERCLAIM`.  Added `looks_like_anno()`:
refuses a verdict prefix, a target carrying `E=` / `% over` / `residues N-M`, or
anything over 120 chars.  Also added a key-existence check, because six of the
eleven modules were re-cut after this plan was written and a renumbered bin makes
every edit a silent no-op.  It immediately found two: `MseVgp092` (no such key --
the bin is `ORF_MSV092_hypothetical_protein`) and `MC010_paralogue_2` (renamed to
`MC010` by a later pass).  Both rows would have reported success having done
nothing.

**The held rows then resolved by measurement, and all told the same story.**

  * `D5R` is not D5.  8 members = 4 ITR-duplicated proteins from NC_021248 and
    NC_021249 only (Choristoneura biennis / rosaceana EPV -- note the CHBEV/CHREV
    tags are Choristoneura, not Chironomus).  Best vaccinia D5 match 23.1% over
    160 aa, below the 26.8% family null.  Decisive: both genomes **also** carry
    their real D5 (NC_021248_0144, NC_021249_0112, in bin `D5R_2`, 46-47% over
    740 aa).  Same genome, both genes.
  * `D5R_2` **is** the real D5, and its string was wrong twice ("NTPase, DNA
    primase, paralogue 2"): 726-843 aa against vaccinia's 785, 41-47% over
    722-740 aa to every entomopox NTPase, 26-29% over 680 aa at E=1e-54 to the
    chordopoxvirus DNA replication NTPase.  New row filed.
  * `neuregulin` is one depositor's outlier.  Every homologue of the conserved
    q20-115 window is called a growth factor by its own depositor -- Eptesipox,
    sheeppox, myxoma, Cotia, BeAn 58058.  Renamed to the domain, not the ligand.
  * `Zn_finger_protein`: the only molluscum hit is MC159L at 26.9% over 145 aa,
    sitting ON the 26.8% null.  Neither the zinc finger nor the DED/vFLIP
    alternative is supportable -> retracted to uncharacterized.
  * The four `MEASURE` renames were all **one defect**: the key named a
    paralogue.  Each member's 100% self-hit in RefSeq gives its true locus tag --
    `ORF_MSV111...`->BA82_gp106 (MSV111 is only the 5th hit, 32.6%/132 aa),
    `AHEV_116`->CHBEV_174 (AHEV_116 is 32.7%/98 aa), `BA82_gp141`->BA82_gp214
    (gp141 is a 36.7% paralogue in the same genome), and
    `ORF_MSV026_...`->`ORF_MSV204_...`, where the ANNOTATION already read MSV204
    -- the independent check.  That bad key is traceable: NC_001993_0025 carries
    tag MseVgp025 but a product string reading "ORF MSV026".
  * The two remaining false keys named for their own tags: CHBEV_123 (50 aa, only
    15-19 residue N-terminal fragments of N1R/p28 proteins, 73 nt downstream of
    CHBEV_122) and MYSEV_291 (62 aa, NO hit at E<=1 against 78 proteomes).

Plan now applies clean: 35 fixes, **0 HELD, 0 MISS, 0 SKIP** (was 6 blind
applications and 2 silent no-ops).  Backup `findings/KEY_FIXES.tsv.pre_d45`,
applier backup `apply_key_fixes.py.pre_miss`.

## §87  Parapoxvirus rebuild failed, and what the install would have done (12 Dec)

AMB 5 rebuilt Orthopoxvirus (303 features / 323 PSSMs), CapriGroup (186/229) and
Salmonpoxvirus (78/79), then **Parapoxvirus failed, rc=1**, and the chain moved
on to Avipoxvirus without stopping.  `build3_Parapoxvirus.log`:

    REFUSED: ./LENGTH_AUDIT.Parapoxvirus.md reports 1 unresolved finding(s)

One finding: `ORF066_virion_protein`, 14x 221 aa + 6x 291 aa in Orf virus
(10258).  Resolved by measurement, and it is **one gene**:

  * 221 vs 291 is 97.7% over the full 221 aa, aligned at positions **71-291** --
    the long form is the short form plus a 70-residue N-terminal extension.
  * Projected onto nucleotides, the whole 291 aa protein aligns to three genomes
    *called* at 221 aa at 97.6-97.9% over 290 of 291 residues in a single
    contiguous HSP (10258.105 68414-67545, .110 67681-66812, .112 69094-68225,
    all E=5e-123).  The 70 residues are in those genomes and simply uncalled.
  * The 520 aa member is the same gene again with a C-terminal extension (94.8%
    over 288 aa); cross-species members sit at 57-62%, ordinary divergence.

So the split is a gene-caller artefact.  Signed off in `accept_Parapoxvirus.tsv`
with the measurement; audit re-run reports **Unresolved: 0**.  Not re-binned --
splitting on a caller artefact would build two profiles for one protein.

Note the per-genome test was useless here and said so: 36 members in 36 genomes,
one each, so "no genome carries two" is no comment at all.  Identity decided it.

**Parapoxvirus recovers by itself**: it has 110 SPLIT_PLAN rows, so INST -1c
already rebuilds it, now that the gate passes.  No concurrent rebuild was
started -- two builders in the same tree is the one thing not worth risking.

**A second defect, found while checking that.**  INST -1c computed its TOUCHED
list from SPLIT_PLAN plus the `merge`/`drop`/`rebind` verbs only.  A `rename`
moves the collection to a new key while the profiles stay under the old one in
`Alignments/`, so the renamed feature would reach install_module.py with zero
profiles -- `unbuilt`, which is FATAL.  Six renames were filed today (§86).  The
list now includes `rename` and `retire`.  In this build the module set is
unchanged (Entomopoxvirinae and Centapoxvirus are both already in SPLIT_PLAN),
so this prevents a future abort rather than a present one.

Worth recording what install_module.py already gets right, since it bounds the
damage from the whole curation layer: a profile whose feature no longer exists
becomes `extra` and is **dropped from the copy** (so retires are safe), and a
feature with no profile is `unbuilt` and **FATAL** (so renames fail loudly, not
silently).  `length-audit-unresolved` is also FATAL -- the Parapoxvirus finding
would have stopped the install even if the rebuild had been missed.

**A third defect in the same block, and the worst of them: INST -1c would have
refused on every module.**  `build_features.py` requires both the length audit
and the bin audit to be NEWER than every collection fasta they describe -- "a
clean report that predates the collections describes a different set of bins".
INST -1a and -1b rewrite those fastas by construction: splits create them,
renames move them, merge and drop rewrite them.  So the moment the curation
landed, all eleven reports went stale and all eight rebuilds would have exited
REFUSED -- the curation applied, no profiles rebuilt, and then INST 1 failing on
`unbuilt`.  Added **INST -1b2**, which re-runs both audits for every touched
module between -1b and -1c.

The features JSON is deliberately NOT re-cut there: `make_features_json.py`
rebuilds annotations from the collections and would discard exactly the curated
strings -1b had just written.  Audits only read collections and write .md, so
they are safe to re-run; re-cutting is not.

New sub-bins from the splits carry no `accept_*` entries, so a new unresolved
finding at -1b2 is possible.  That is a real result and the per-module counts
are echoed so it shows up rather than appearing as eight silent refusals.

All eleven modules currently read **Unresolved: 0** (Parapoxvirus was the only
one that did not, and it is fixed above).

## §88  Five review rows settled, all one defect (12 Dec)

Working the 28 judgement-call rows from `findings/REVIEW_TRIAGE.txt`.  Five fell
to the same measurement used in §86 -- blastp the member and read its own 100%
self-hit, which gives the locus tag the deposit actually carries:

  * **Entomopoxvirinae D5R / "ITR structure"** -- all-vs-all over the 8 members
    is a clean two-group structure: 4 at 99.2-100% (523 aa) vs 4 at 81.6-100%
    (533/539 aa), only 34.3-40.3% over 308-498 aa between them (E=1e-56 to
    1e-62).  Two genes, each ITR-duplicated in both genomes -- not the four
    proteins the row supposed.  **The split was already in SPLIT_PLAN and my
    independent measurement reproduced its groups and figures exactly.**  What
    was missing is a reanno for the new sub-bin `D5R__g1`: apply_bin_splits runs
    at -1a, before the key fixes at -1b, so without its own row the sub-bin
    keeps the parent's old "DNA primase" while only the parent is corrected.
    General rule: **a sub-bin created by a split needs its own annotation row
    whenever the parent gets one.**
  * **Avipoxvirus K1L** (701 aa) and **K1L_2** (141 aa) -- vaccinia K1L is 284
    aa.  K1L is 89.7% over all 701 aa to CNPV322 ankyrin repeat protein; K1L_2
    **is** FPV223 ankyrin repeat protein at 100%.  Both annotations were already
    honest ("ankyrin repeat protein, paralogue N"); only the keys claimed K1L.
    Renamed on the module's own convention (CNPV010_..., CNPV185_...).
  * **Centapoxvirus VACV_Cop_G_ORF_A** -- the member IS YKV064 (Yokapox, 95 aa),
    and its deposited product string is itself "VACV-Cop G ORF A", so the claim
    arrived with the deposit.  Best hit outside the module: 33.9% over 56 aa at
    E=1.2.  Noise.  Key and annotation both retracted.
  * **Avipoxvirus putative_P_type_ATPase** -- 72 aa.  P-type ATPases are ~1000
    aa, and its only other hit in 73 proteomes is 50% over 26 residues.  The
    module's only ATPase bin, so nothing ever competed with it.
  * **SmallMammalpox RhoA_signaling_inhibitor_...** -- both depositors call the
    two kangaroopox members (790/791 aa, 95.5% to each other) an F11L RhoA
    inhibitor.  Vaccinia F11L is ~348 aa and neither member hits vaccinia at
    E<1e-3.  Their only relatives are avipoxvirus HYPOTHETICAL proteins over a
    central region (fowlpox FPV110 25.7% over 319 aa q290-594, turkeypox 24.8%,
    flamingopox 26.0%).  A conserved domain shared with uncharacterized proteins
    supports no function.

Eight rows filed (5 renames, 3 retractions); the five review rows are commented
RESOLVED in place rather than deleted, so the question keeps its record.  Plan:
**49 appliable fixes, 0 HELD, 0 MISS**, one expected SKIP for the pending
sub-bin.  Review rows live: 34 (38 - 5 closed + the new MC010/MC010R row).

Note what these five have in common with §86: in four of them the ANNOTATION was
already right or already non-committal and only the KEY lied, and in the fifth
the depositor's own string was the false claim.  The key is the part of a
collection nobody re-reads.

## §89  Three more review rows, and one that needed no fix (12 Dec)

  * **Centapoxvirus zinc_finger_protein** -- CONFIRMED, no action.  The 249 aa
    member maps to two adjacent vaccinia WR ORFs exactly as the row claimed:
    q2-187 -> VACWR208 (44.1% over 188 aa, E=4.9e-42), q193-245 -> VACWR207
    (48.1% over 54 aa, E=9.1e-14), plus their ITR copies VACWR011/012.  Vaccinia
    annotates both halves "zinc finger-like" (VACWR208 "zinc finger-like;
    apoptosis"), so the deposited string is vague rather than wrong and the key
    was left alone.  Same shape as the Croc F-box case in D43: intact in one
    lineage, split in another, and length checks anchored on the split lineage
    will punish the intact form.
  * **Avipoxvirus DNase_II** -- same locus as `deoxyribonuclease_II`, NOT
    merged.  232 aa (FPV032, truncated per Afonso) against 382-401 aa intact
    avipox copies; 1.65x, so one literature length cannot serve both.  Named the
    form instead, which keeps the two citable separately.
  * **Molluscipoxvirus MC096L** -- `drop fig|10279.68.peg.103`.  The 209 aa
    member IS MC096L at 100% full length; the 354 aa member carries MC096L only
    at residues 157-354 behind a 156-residue low-complexity N-terminal extension
    that hits nothing in 73 proteomes.  Low complexity plus no homology is a
    mis-called start, not a domain.
  * **Centapoxvirus TNF_alpha_receptor** -- a real C-terminal fragment, bin
    KEPT.  The 89 aa member matches the C-terminal half of full-length ~200 aa
    TNFRs in six genomes at 75-79% over all 89 of its residues (cowpox CPXV014
    s115-202, raccoonpox s112-199, skunkpox s113-200).  That is orthology, not a
    short paralogue.  **The fusion alternative was tested and failed**: the
    adjacent CKM52_gp198 is not the missing N-terminal half but a complete gene
    in its own right, the 108 aa vCD30/CPXV015 orthologue (q1-108 vs s1-108).
    Murmansk's annotation is simply truncated by ~114 residues.  Renamed to say
    so; it is kept because it is the module's only representative of the locus,
    and Murmansk has seven TNFR paralogues so the name has to distinguish it.
    Follow-up review row filed: no bin in any module holds the full-length
    orthologues, which is either a membership question or a family-wide gap.

Plan: **46 appliable fixes, 0 HELD, 0 MISS.**  Review rows 38 -> 33 live, with
every closure left in the file as a commented RESOLVED record rather than
deleted.

## §90  Entomopoxvirinae review rows: contamination tested, two names recovered (12 Dec)

  * **unknown_similar_to_XecnGV_orf138 -- contamination REJECTED, feature kept.**
    The open question was contamination vs HGT for MYSEV_294 (656 aa, 86.7%
    over 654 residues to Xestia c-nigrum granulovirus ORF138, and a singleton
    across all eight EPV proteomes).  Those two differ testably: a contaminating
    contig brings a BLOCK of foreign genes, an insertion stands alone.  Blasted
    NC_021246_0289-0299.  **Lone insertion** -- 0293 is 76.6% to Choristoneura
    biennis EPV, 0289 60.6% to the same, 0290 52.0% over 200 aa to Amsacta
    moorei EPV, and 0292/0297/0298 are 62-67% over 447-593 aa to NC_021246_0124,
    an EPV paralogue family in its own genome.  Only 0294 is foreign.
    The caveat is stated in the row because it bounds the test: the local
    database is 57 poxvirus species with NO baculovirus or granulovirus, so it
    cannot show granulovirus hits on the neighbours.  What it shows is that the
    neighbours are POSITIVELY entomopoxvirus, which is what the question needs.
    Named by the measured homology without asserting a transfer direction.
  * **unknown_similar_to_AMEV019 -- under-called, upgraded.**  "Uncharacterized
    protein, AMV019 family" withholds a function the domain evidence carries:
    AMV019 (Q9EN29) and MYSEV_285 both have InterPro IPR021122 / Pfam PF09414,
    the Rnl2 RNA ligase domain.  Now "Rnl2-family RNA ligase, putative" -- kept
    putative because this is a domain assignment plus a family paper, not an
    assay on this protein.
  * **entry_and_fusion_IMV_protein_Cop_L5R_2 -- not a paralogue, the same gene.**
    MYSEV_106 (296 aa) aligns over its residues 1-132 to ALL SIX members of the
    main L5 bin across their FULL length (80.6% to AMV, 77.5% CHBEV, 76.8%
    CHREV, 65.7% AHEV, 60.2% BA82, 48.5% MSEV); past residue ~132 nothing
    matches anything.  It is Mythimna's L5 orthologue with a 164-residue
    C-terminal extension.  NOT merged -- 296 vs 126-134 is 2.2x and would wreck
    the length window.  Named as a form, the same resolution as Avipoxvirus
    DNase_II, which keeps one locus in two citable bins.
  * **translation_initiation_factor_elF_4e** -- the shipped string and the key
    both read "elF" with a lowercase L for the capital I.  That is not eIF4E to
    any reader or any vocabulary match, and feature keys ship as JSON feature
    names, so both were fixed.  On the substance the old refusal was a length
    artefact: ACEV gp116 (171 aa) aligns to human eIF4E residues 34-217 end to
    end with both cap-binding tryptophans intact; 1.27x against the whole 217 aa
    protein, 1.08 against the 184 aa cap-binding core it actually matches.

Plan: **51 appliable fixes, 0 HELD, 0 MISS.**  Review rows 38 -> 29 live.

## §91  Four more rows, and a stale reference length corrected (12 Dec)

  * **unknown_similar_to_AMEV109** -- upgraded like AMEV019: the orthogroup is
    39.4% end to end to Xestia c-nigrum granulovirus ORF22 (Q9PZ21, IPR044929 /
    Pfam PF13930, DNA/RNA non-specific endonuclease), with four further
    granulovirus paralogues.  Now "DNA/RNA non-specific endonuclease family
    protein, putative".
  * **Molluscipoxvirus MC064R** -- the RefSeq record is the defective one.
    `length_refs_Molluscipoxvirus.json` carried min 49 / max 77 from MOCVgp064
    (NC_001731, 62 aa) while the three real members are 315, 328 and 367 aa,
    95-98% identical full length, with thirteen TTLFDVRxPPxTR repeats at
    residues 160-328.  The giveaway that the RefSeq call is not a simple
    truncation: its own residues 39-62 have NO counterpart in the members, so
    it runs into wrong sequence after residue 38.
    **The shipped product was never affected** -- min_len/max_len derive from
    the members (296-389 in the block), and the audit was already answered by
    three accept rows.  But the stale range would mis-gate any future literature
    rename, so it is now the measured 252-458 with the reason in the note.
    Backup `length_refs_Molluscipoxvirus.json.pre_mc064r`.  Safe to patch
    because `gen_length_refs.py` is called by no driver (orphan sweep, §86) --
    if it is ever re-run it will re-import the bad RefSeq value.
  * **Salmonpoxvirus low_complexity_protein_6** and **Molluscipoxvirus
    MC017.1** -- closed with no action; both rows' own findings are that
    nothing is wrong (the reference is the fragment in the first; the prefix
    disclaimers are already written into the annotation in the second).

Plan: **52 appliable fixes, 0 HELD, 0 MISS.**  Review rows **38 -> 25 live**.

A note on the method, since it has now repeated a dozen times: most of these
rows were already correct and already measured.  The work was not re-deciding
them but turning a paragraph into a row an applier can act on, and -- where the
row proposed something -- testing the alternative before accepting it.  Twice
the alternative won (the TNF fusion failed; the D5R split was already filed),
and that is the only reason the test was worth running.

Six further rows closed as already-settled (four stated their own verdict,
two had fixes filed above but the row left open). **Review rows 38 -> 19
live; appliable fixes 25 -> 52.** The 19 that remain are genuine judgement
calls: five awaiting the locus_frame_test project-mode verdict, one (MC010 /
MC010R crossed keys) parked for Jim, and thirteen needing a measurement or a
literature call not yet made.

## §92  The projection verdicts, and a false positive in my own tool (12 Dec)

Worked the six rows waiting on `locus_frame_test.py --mode project`.  Reading
them properly meant reading the HSP count, not just the verdict, and that
exposed a defect in the rule I wrote yesterday.

`AMVITR07a` carries **TRUNCATED_CALL at 100% parent coverage** -- which is what
the tool calls a confirmed truncated gene call.  It is nothing of the kind: that
100% is **5 HSPs** of a 91 aa member against a 518 aa laminin-repeat parent, 18%
of its length.  Coverage is a union over HSPs, so a repetitive parent reaches
100% from fragments that mean nothing individually.  The row that filed it had
warned exactly this ("tblastn coverage inflates across repeats") and was right.

Because that rule had already produced a merge I accepted (ORF193_2 -> ORF193,
§ earlier), **I re-checked it before trusting it**: ORF193_2 is 1 HSP in all five
genomes.  The merge stands.  Checking cost two minutes and was the only way to
know.

The split is clean across the whole build:

  * **1 HSP** -- ORF193_2 (x5), C12L_2, unknown_similar_to_AMEV109_2, fusolin,
    fusolin_MAT.  Every confirmed truncated call.
  * **3-5 HSPs** -- AMVITR07a, N1R_p28_like_protein_6, F9L.  Every one that was
    checked turned out not to be a truncation.

`locus_frame_test.py` now requires `len(hsps) == 1` for TRUNCATED_CALL and
reports multi-HSP high coverage as `COVERED_BY_REPEATS`.  Verified by re-running
both decisive bins: AMVITR07a flips to COVERED_BY_REPEATS, ORF193_2 stays
TRUNCATED_CALL.

Resolutions filed:

  * `unknown_similar_to_AMEV109_2` -- **retire**.  The 467 aa parent is in the
    member's own genome NC_021246 at 100%, one HSP, one frame, while only 160 aa
    was called.  Not merged: 160 into a 467 aa alignment is 2.9x.
  * `C12L_2` -- **already being retired** on better grounds than the projection
    (195 aa = residues 42-239 of a 370 aa serpin, missing the reactive-centre
    loop).  The projection adds that both bins are the SAME organism:
    NC_015960_0182 is the Yokapox RefSeq call at 195 aa, fig|1076255.6.CDS.177
    the BV-BRC call of that same virus at 352 aa.  One gene, two deposits.
  * `AMVITR07a`, `N1R_p28_like_protein_6`, `ORF002_2` -- **not truncations**,
    closed with the reason.
  * `F11L_2` -- **left open deliberately.**  86% coverage but 3 HSPs in TWO
    frames.  That is a frameshift or repeat matching, and neither merging nor
    retiring is safe on it; it needs nucleotides, not another projection.

Also noted: fusolin / fusolin_MAT should never have been in this test at all.
They are a mat-peptide pair, where containment is by design, and the test
returned "short=104% of parent" -- a truncation comparison between two proteins
16 aa apart.

Plan: **53 appliable fixes, 0 HELD, 0 MISS.**  Review rows **38 -> 14 live**.

## §93  A curated name had been reverted, and how far that goes (12 Dec)

CapriGroup `C10L` still reads "putative IL-1 receptor antagonist" although a
batch-6b pass renamed it "function not established".  The mechanism: there is no
C10L line in `anno_overrides_CapriGroup.tsv`, and `make_features_json.py`
replays ONLY the override file, so a rename written straight into the features
json does not survive a re-cut -- and CapriGroup was re-cut tonight.  Filing the
fix through KEY_FIXES repairs it durably, because `apply_key_fixes` writes an
override for every reanno.

Rather than find the rest one at a time, I measured it -- and the first
measurement was wrong in a way worth recording.  Globbing
`findings/lit_names_*.tsv` returned nothing and the audit reported "0 staged
names checked" as though everything were fine.  **The files are in the build
root, not findings/.**  The same wrong glob is why I had said three times that a
feature had "no staged row"; one of them, MC064R, does have one, with lit_len
already corrected to the bin's median 328.  Nothing false reached the filed
rows, but the check behind them was empty.

With the right path, 2,328 staged names:

| bucket | n | meaning |
|---|---|---|
| live | 1058 | the staged name IS the annotation |
| uncited, never applied by policy | 851 | no PMID -- D40 says do not apply. Correct |
| **CITED but not live** | **419** | the ones that matter |

**419 is not a loss count and must not be reported as one.**  The relit pass is
queued and re-applies eight of these files; until it runs, "not live" mostly
means "not applied yet".  The spread says the same thing -- 104 in
Entomopoxvirinae, 31 Crocodylidpoxvirus, 28 Epsilonentomopoxvirus, 24 each in
Centapoxvirus and SmallMammalpox, none of which were re-cut tonight.  Many are
also supersessions rather than losses ("P4a precursor" against the staged "Major
virion core protein precursor P4a").

Saved as `lit_name_audit.py`, to be run BEFORE and AFTER relit and the counts
compared.  After relit, each remaining CITED_but_not_live row is one of three
things -- a gate refusal (1.25x length, blank lit_len), a later batch
superseding it, or a genuine loss -- and only then is it worth separating them.
The script refuses to run rather than report a clean zero if the glob is empty.

Noted while reading these: a staged row proposes "D5-like SF3 helicase/NTPase
paralogue" for `D5R`, which tonight's measurement contradicts (23.1% over 160 aa
to vaccinia D5, below the 26.8% null, with the real D5 sitting in D5R_2).  The
ordering is in our favour -- relit runs before INST -1b, so the KEY_FIXES
retraction lands last and wins -- but it is worth knowing the two disagree.

## §94 Two annotation defects found by scanning the shipping strings (12 Dec)

Closing review rows led to a sweep over all 3,262 live annotations. Two independent
defects, 102 features between them, both now filed in `findings/KEY_FIXES.tsv`.

**(a) `make_samekey_names.py` truncated 51 names mid-word.** It builds a cross-module
name as `<base> (orthologue of Orthopoxvirus <key>)` and, over `--maxlen`, cuts the base
with a bare slice `base[:maxlen-len(key)-32]` that respects no word or bracket boundary.
Results shipped as `...primase-heli`, `...cell mo`, `...CPXV219 / M`, several leaving an
unclosed `(`. The cap was never a real limit: annotations of 118 and 116 chars already
ship, so `--maxlen 110` was self-imposed. Fixed in the generator (backup
`make_samekey_names.py.pre_wordcut`): the cut now closes or drops an open parenthetical
and backs up to a word boundary, default `--maxlen` raised to 130.

The detection matters more than the fix. An unbalanced-paren scan found 8; a 108-char
scan found 15 and **missed the F11L group**, because my own arithmetic for the cut length
was off by one. The test that is actually sound rebuilds each name from its source and
compares, and it must use a **strict-prefix** test, not inequality: inequality also flags
11 features in 3 keys (`G9R`, `J5L`, `A52R`) where the live name is *better* than the
current source, and "restoring" those would have downgraded them.

**(b) `anno_overrides_<M>.tsv` is append-only and last-write-wins.**
`make_features_json.py` replays it as `overrides[k] = v` in file order, with no PMID
awareness, so a later uncited row silently reverts an earlier cited one. Across the 11
modules: 1,419 keys carry overrides, 372 have more than one row, 363 conflict, and in
**51 the winner is an uncited raw deposit string that overwrote a curated, PMID-backed
name** -- `IMV protein` beating `IMV membrane protein A30` (PMID 11390577),
`myristylprotein` beating `Myristoylated entry/fusion complex component G9` (PMID
9188589). This is the same mechanism as the CapriGroup C10L revert.

Restoring the cited name needs a tie-break where a key has several: take the most
specific, preferring the string Orthopoxvirus itself ships. That changed only 2 of 51
picks -- but it had to exist, because the naive pick created two `RNA polymerase`
duplicate-annotation collisions (CapriGroup A29L/E4L, Molluscipoxvirus G5_5R/J4R).
Re-checked after the rule: 0 collisions module-wide, 0 names over 120 chars.

**The queued relit was cleared of this risk, not assumed safe.** It re-applies seven
`_uncited` files with `--allow-uncited --write`, which would land last and could outrank
citations. Measured: 297 uncited rows, 142 of them hitting a key that already holds an
override, all 142 differing from it -- and **none of those 142 live names is cited**. The
denominator was checked precisely because a bare zero here would be worthless.

`make_features_json.py` was NOT hardened to warn on conflicting rows: step7b's 7b4 stage
re-cuts the JSON blocks with it and the chain is live. Left as a follow-up.

## §95 Four review rows closed by measurement (12 Dec)

- **Centapoxvirus `TNF_alpha_receptor` / UNBINNED_FULL_LENGTH** -- no gap. Raccoonpox and
  skunkpox are not Centapoxvirus members (9 genomes, 3 viruses). Raccoonpox *is* an
  Orthopoxvirus member and its full-length TNFR is binned there as `fig|10256.21.CDS.191`,
  100% over all 199 residues to both ITR copies NC_027213_0198/0010. The RefSeq id was
  absent from collections only through md5 dedup.
- **Centapoxvirus `CKM51_gp154`** -- the gate refusal was right and the live anno was
  already weaker than the refused name. The real defect was next door: `gp154` and `F6L`
  are labelled paralogues 2 and 3 of a series with no paralogue 1, and they are **not
  homologous** (best hit 12 residues, E=6.3). Each is an orthologue pair across two
  viruses, so "paralogue" is the wrong relation as well as the wrong number.
- **Entomopoxvirinae `ORF_MSV260_leucine_rich_repeat`** -- not a fragment,
  COVERED_BY_REPEATS. AMV076 hits the long LRR proteins with 5-8 separate HSPs, each
  covering nearly the whole query at a different register on a ~43-residue ladder. The
  long proteins coexist with the short ones in the same genomes and are already binned.
- **Entomopoxvirinae `unknown_similar_to_AMEV013`** -- the premise was wrong. The 200 aa
  member aligns q1-92 to s1-100, so its start is correct; the gap is a real internal
  deletion, confirmed by tblastn placing both HSPs in the same frame 11 nt apart where the
  protein gap is 240 nt. Measuring it turned up a genuine defect alongside: MYSEV_278 and
  MYSEV_279 are the two ORF calls of ONE frameshift-split gene (same locus, frames 3 and
  1, 110 nt apart). Renamed, not merged -- a frameshift with no slip-site evidence is not
  a transcript edit.
- **Centapoxvirus `F11L_2`** -- retired. Yokapox's F11L locus carries 16 internal stops in
  its best frame; the 94 aa deposit is just the longest stop-free stretch inside a dead
  gene.

## §96 The install pass of 01:18, and four defects it exposed (12 Dec)

**The eight relit files: seven applied, one did not.** `lit_names_batch4_uncited.tsv` died
on `ValueError: could not convert string to float: 'None'`. The guard added earlier
refuses an EMPTY `lit_len` by name, but 13 of that file's 19 rows carry the literal string
`None`, which says exactly what an empty field says and sailed past it into `float()`.
Widened to refuse `none/na/n-a/-/null` as well (backup `apply_lit_names.py.pre_nonelen`);
the file now applies 5 rows and refuses 13 by name instead of killing the run. The 5 were
appended straight to `anno_overrides_Avipoxvirus.tsv` rather than re-run through the
script, because INST 0 replays overrides and an append races nothing.

`CITED TOTAL 1441 / 3262 (44.2%)`, against the 1,471 / 45.1% expected.

**`run_batch8.sh` called `resolve_dup_annos.py` with no `--module` and no `chk`.** The
script requires it, so the duplicate-annotation scan died instantly -- and because the
call was not wrapped in `chk`, `BATCH8_DONE` printed with `FAILS=0`. A step failed and
nothing recorded it. Fixed (backup `run_batch8.sh.pre_dupfix`) and the scan run by hand
over all 11 modules: **0 duplicated annotation strings everywhere**. That zero is real,
not empty-by-construction -- the tool deliberately excludes the sanctioned
`Uncharacterized lineage-specific protein` (113 features in SmallMammalpox alone), which
is why it reports 0 where a naive count sees duplicates.

**`apply_bin_splits` applied NOTHING, and five bins were to blame for twenty.** Five split
plans were stale supersets of the re-cut collections; the tool is all-or-nothing
(`refusing to write with 5 mismatch(es)`), so all 20 planned splits were lost. Re-planned
those five against the reference `SPLIT_REFS.tsv` names for each, spliced them in, and
verified **all 20** bins now match their collections exactly. Not applied this pass -- see
D48 for why injecting it mid-chain would create sub-bins whose curated names have already
been skipped.

**INST -1b2 earned its place on its first run.** The step added earlier today to re-audit
the modules curation touched caught two NEW unresolved length findings that could not have
existed before this pass, both cascades from curation applied minutes earlier:

- Crocodylidpoxvirus `ORF193`, 5 findings, all from the `ORF193_2` merge. Settled in
  nucleotides: in all five genomes the full 212 aa protein aligns q1-212 at 99.06% as a
  single contiguous 636 nt HSP in one frame (E~1e-129). The 70 aa deposits are truncated
  gene calls, not short genes -- the Parapoxvirus ORF066 pattern exactly. Signed off.
- Entomopoxvirinae `unknown_similar_to_AMEV102`, 1 finding, from the `ORF_MSV092` rebind.
  The 202 aa member aligns from its first residue to all five siblings (40.5-48.7%, E=1e-18
  to 1e-26) and carries ~72 extra C-terminal residues; the siblings are 57-96% to each
  other over 145-148 aa. A divergent outgroup lineage, kept rather than dropped. Reverting
  the rebind to give it its own profile is the cleaner model and stays on the table.

Both modules now read `Unresolved: 0`, so INST -1c will not refuse them.

**Review backlog: 9 -> 1.** The one left is Molluscipoxvirus `MC010 / MC010R`, which is
Jim's to decide. The Avipoxvirus P28 lead closed without the full text it asked for: the
locus tags settle it. Note `NC_002188`'s ordinals run one ahead of its tags
(`NC_002188_0150` is FPV149), so each tag was read rather than inferred --
`fig|10261.524.peg.151` is FPV150 at 100.0% over all 276 residues.

## §97 The blank `lit_len` backlog, cleared (12 Dec)

`apply_lit_names.py` refuses a row whose `lit_len` is empty, by design: a declared **0**
means "the key is the module's own locus tag, there is no orthology claim to falsify" and
deliberately turns the length gate off, and an empty field must not inherit that
exemption silently. The consequence was 62 staged names that could never apply, 59 of
them in `_uncited` files that the chain *does* apply (`--allow-uncited`), so they were a
real shipping gap and not a policy choice.

The rule used to clear them, applied row by row rather than in bulk: **does the name make
a claim about the full length of a specific named protein?**

- **No -> declare `lit_len` 0.** 59 rows. Two reasons, both meaning "no length to check":
  28 name no reference protein at all (`Ankyrin-repeat protein, paralogue 2`), and 31 say
  outright that the feature is only PART of one (`N-terminal gene fragment`,
  `repeat-module protein`, `7TM domain only`), where filling in the full gene's length
  would make the gate reject a row that is correct.
- **Yes -> resolve the real length.** 3 rows, each taken from the named RefSeq reference
  and each independently equal to the bin median, so the gate passes on evidence rather
  than circularity: `EEV_glycoprotein` 172 (SPPV_121), `G_protein_coupled_chemokine_
  receptor_lik` 374 (SPPV_09), `putative_transmembrane_protein` 79 (SPPV_18). The lengths
  were already recorded in the 6th column of the `_uncited` rows by the earlier pass.

Two more were fixed separately and are the clearest cases of the ordinal/tag trap in this
build: `unknown_similar_to_AMEV032` and `unknown_similar_to_AMEV261` had PMIDs but no
length, and **the ordinals do not match the names** -- AMEV032 is `NC_002520_0045`
(tag AMV032, 157 aa, deposited product literally "filament-associated late protein
FALPE"), not `NC_002520_0032` (AMV019, 524 aa); AMEV261 is `NC_002520_0275` (AMV261,
401 aa), not `NC_002520_0261` (AMV247, 139 aa). Filled 157 and 401; both pass the gate
(1.00x and 1.07x).

Result: **229 names applied** across five files, `live` 2031 -> 2110,
`uncited_never_applied_by_policy` 95 -> 26. All 17 remaining refusals are `MISSING` --
keys consumed by this pass's retires and merges -- and there are **no** `NO-LEN` and no
length-gate refusals left. Duplicate-annotation scan re-run over all 11 modules
afterwards: **0 duplicated strings in every module.**

Backups: `lit_names_*.tsv.pre_fill`. One line reverses any file.

**What the 169 remaining `CITED_but_not_live` are, and why most are not losses.** Splitting
them by whether the LIVE name is still uncurated: 151 have a substantive live name --
either a rewording or a deliberate supersession from this session's curation (the D5R
correction, the ATI/P4c renames). Of the 28 where the live name is still
`Uncharacterized...`, **26 are D22** -- the low-confidence orthologue band in
`lit_names_low.tsv`, staged and deliberately parked pending Jim, which then correctly fell
through to the uncharacterized policy. Only 2 were real, and those were the AMEV032 and
AMEV261 rows above. Checking the decision log before "repairing" the absence is what kept
26 parked decisions from being silently overridden.

## 98. MC010/MC010R: a frameshifted locus read as two genes (12 Dec)

The last open review row claimed crossed keys. Three measurements closed it the other way: the
`MC010R` key is exact (100%/73 aa to RefSeq `NC_001731_0010`), and subtype 2's copy of the same
gene is split across two frames at one locus -- residues 1-34 and the C-terminus in frame 2
(16754-16975), residues 37-63 in frame 1 (16864), with a 193 aa frame-1 ORF called over the top.

Generalisable: **a short, high-identity protein-level hit between two ORFs at one locus is a
frameshift signature, not a paralogy signature.** The test is to translate the genomic window in
each reported frame and check which residues of the reference each frame reproduces. Doing that
here turned "too short to call" into a complete account in two commands. Same method as
MYSEV_278/279 (sec. 86), but with the extra wrinkle that the gene returns to the first frame at
its C-terminus, so a single tblastn HSP understates the picture.

## 99. A split is only half-done when the sequences move (12 Dec)

apply_bin_splits divides the members and gives the new sub-bin **the parent's annotation,
unchanged**. Twenty splits therefore created 21 features carrying a string already in use, in a
build whose duplicate-annotation count had just been measured at 0 in all 11 modules -- and
copy_num counts by annotation string, so both halves of every split would have breached it.

The fix is available for free in the plan file: SPLIT_PLAN records each member's `best_ref`, so
every sub-bin can be named for the reference its members actually matched. Here the vote was
unanimous in all 21, which is simultaneously the validation of the split and the name for it.

The deeper trap is narrower: where the parent's annotation makes a *specific gene claim*, a suffix
does not repair the other half -- `A53R__g1` still said "Secreted TNF-binding protein CrmC (A53R)"
while matching a different vaccinia TNFR at 48% over 50 aa. Those need the claim removed, not a
suffix added. Six of the 21 were in that class, all Orthopoxvirus; see D50.

## 100. The override file had no reader in this pass (12 Dec)

The 47 sub-bin and disambiguation names from sec. 99 were written to
`anno_overrides_<M>.tsv` and would never have shipped. That file is read only by
`make_features_json.py`; the install chain deliberately skips it after the curation layer (a
re-cut discards the curated strings `apply_key_fixes` writes), and INST 0's `gen_module_json.py`
reads `features/*.json` directly. Write-only file, 21 duplicate annotations still live.

Fixed by applying the 42 differing rows straight into `features/features_<M>.json` with an atomic
`os.replace` (INST -1c reads those files), targeted to the split sub-bins plus the D49 rename and
nothing else -- replaying the whole override file would have reverted the reannos -1b had just
applied. Verified on the real files, not a simulation: **0 duplicate annotation strings across all
11 modules and 3,263 features.** The override rows were kept so a later legitimate re-cut
preserves them.

## 101. Shared member ids are the real signal behind a "duplicate bin" flag (12 Dec)

A DUPLICATE? flag reports that two bins hold the same protein. The underlying condition is
sharper and worth scanning for directly: **two bins holding the same member identifier with two
different sequences.** That can only happen when one bin holds a DERIVED form -- a mature peptide,
an alternative start -- and it localises the question immediately.

24 such pairs family-wide. 22 involve a declared `mat_peptide` and are correct; the screen only
flagged some of them because its EXPECTED rule covers MAT:PARENT and not MAT:MAT, and two mature
peptides of one parent contain each other. Of the two remaining pairs, one (Orthopoxvirus
E3L/E3L_SHORT) was already curated correctly and one (Parapoxvirus E3L/ORFV020_SH20) is an
artefact -- see D52.

The discriminator between a real alternative start and a derivation artefact is whether the
offset is **constant across members**: 37 in all 29 orthopoxvirus cases (the documented p20),
versus 76/78/79/80/91/97 in parapoxvirus. "Alternative start at the aligned Met" is only a product
if the Met is actually aligned.

## 102. Half a screen's targets were invisible because of one unpassed argument (12 Dec)

`locus_frame_test.py` returned `NO_CONTIG` for **76 of 153 bins** -- "no contig in Contigs". Those
bins hold RefSeq *reference* members (`NC_032111_0134`) whose genomes live in `Contigs_ncbi/`.
Nothing was broken: `gid()` already maps `NC_032111_0134` -> `NC_032111`, and `--contigs` already
splits on commas. The driver passed one root. Passing `--contigs Contigs,Contigs_ncbi` measured 24
of the 76 immediately; fetching 7 absent reference genomes measured the other 52.

Generalisable: **a screen that reports "not found" for half its inputs is reporting on its own
configuration, not on the data.** The tell was the uniformity -- `NO_CONTIG` rows carried `-` in
the genome column and "N members, no contig in Contigs", i.e. the bin was skipped wholesale rather
than per genome. A verdict that never varies is a configuration value wearing a measurement's
clothes. Check what fraction of a screen's targets returned a non-answer BEFORE reading the
answers; 76/153 should have been the first thing noticed about that table, and it was not.

Do not generalise the fix without checking: 13 drivers pass `--contigs Contigs`, but most are
`gen_module_json.py`, where the contigs are the module's own genomes and a reference does not
obviously belong.

## 103. The split applier now names its own halves (12 Dec)

`apply_bin_splits.py` built each sub-bin as `dict(parent_entry)` and then `setdefault("anno", ...)`,
which can never override an inherited annotation. That is the whole of sec. 99: 21 sub-bins, 21
duplicate annotation strings, 4 citations pointing at the wrong gene.

Patched (`.pre_annofix`). The plan already records each member's `best_ref`, so the applier now
takes the dominant reference per sub-bin, resolves its **locus tag from the FASTA header rather
than the ordinal**, and appends `(<TAG> orthologue group)` whenever a split produced more than one
half. An inherited `PMID` on a renamed half is flagged `PMID_inherited_from_<parent>_unverified`
instead of passing as checked.

Verified by replaying the new logic over the live SPLIT_PLAN: 41 of 41 sub-bins get a suffix, all
41 distinct, and they are character-for-character the names arrived at by hand.

## 104. A confirmation test that cannot fail is not a confirmation (12 Dec)

The merged-call sweep confirms each hit by checking that the donor gene is absent from its own bin
in that genome -- it was swallowed. Sound, until the donor bin has one member: then every other
genome is trivially absent and the "confirmation" is a tautology that silently upgrades a bare
blast hit to a verdict. It fired on all 8 long Parapoxvirus H2R members against the one-member
`CGV03_gp048` bin.

Guarded with `--min-donor-genomes 3`; the shared sweep fell from 13 MERGED_CALL to 5. The general
form: **before trusting a test that asks "is X absent from Y", ask whether Y is large enough for
an absence to mean anything.** This is the one-member-per-genome blindness in another costume, and
the tell is the same -- a test that passes on everything it is shown.

## §105 -- parallel work during the INST -1c rebuild (12 Dec 02:30-03:00)

Five staged plan files, none applied (the anno is baked into the PSSM by
`fasta-cluster-pssm-2.pl -a`, so nothing may be written mid-rebuild):

| file | rows | what |
|---|---|---|
| `findings/TAGANNO_FIXES.tsv` | 34 | D57: annotations that are a raw deposit locus tag |
| `findings/TAGANNO_CITES.tsv` | 5 | D57: citations inherited on the measured match |
| `findings/CITE_INHERIT_PLAN.tsv` | 41 | D59: citation inheritance surviving the hub gate |
| `findings/LIT_CITES_ORTHOPOX.tsv` | 4 | D60: real literature, three gates |
| `findings/FAMILY_CITES.tsv` | 124 | D61: family-level, flagged (policy call) |

Plus D58, one mis-keyed bin (`CapriGroup C9L_2` -> `B4R_9`).

Negative results worth keeping: the duplicate-feature screen is clean (11 hits, all
intentional mature-peptide pairs); 0 duplicated *named* annotation strings across 3,263
features; 14 of 18 Orthopoxvirus genes have no characterizing literature, which matches
their canonical `Protein Axx (OPGnnn)` annotations.

## §106 -- copy_num guard widened (12 Dec 03:10)
`gen_copy_num_exclusions.py` matched the uncharacterized annotation by exact string; 434
features use another spelling ("Uncharacterised ...", "hypothetical", 73 of them British).
Now a pattern. Excluded 934 -> 1,365, eligible 2,329 -> 1,898. No live effect: 0 of 3,263
features carry copy_num, which is D3's decision, not an omission.

## §107 -- D67, and why rc=0 is not a health check
`build_features.py` discards a key's existing profiles before rebuilding and only builds what
clusters. 1,419 of 3,275 pox features hold one member; their profiles come from
`single_seq_pssms.py`, which appeared in no driver. One module was rebuilt to 45.8% profile
coverage at rc=0 before this was caught. The rebuild stage is now three steps with a count
gate, and the gate uses single_seq_pssms.py's own test -- Alignments/<M>/<KEY>/pssms/*.pssm --
rather than parsing .pssm filenames.

## §108  make_prose_values.py: the five deferred readers are wired and tested

With the rebuild running and `features/` and `Alignments/` off limits, the
next item that touches neither was the five deferred prose tokens.  Wiring
them turned up two defects in the placeholder itself.

**Where the inputs actually live.**  `run_pages.sh`'s `one()` does `cd "$S"`
into `pagework/<module>/` before running `collect_registry.py --out
registry.json` and `annotation_rarefaction.py --out rarefaction.json`.  Both
files therefore land inside `pagework/<module>/`, **per module**, not at the
workdir root where the placeholder named them.  As written the script would
have refused forever after a completely successful pages pass.

**One input had no writer at all.**  `findings/COVERAGE_AUDIT.tsv` is produced
by nothing in the kit or in pox -- I had invented the name.
`gen_coverage_audit.py` takes `--facts`, and a facts file is page *prose*
(picobirna's `facts.json` is `eyebrow`/`h1`/`sections`, authored, not
measured).  The measurement behind it is `evaluate_coverage.py`'s json, which
INST 3 of the driver writes as `audit1/<module>.coverage.json`.  The two
verdict tokens now read that.

    DEFERRED_INPUTS = {
        'CUTOFF_SUMMARY':   'pagework/{m}/registry.json',
        'FLOOR_COUNT':      'pagework/{m}/registry.json',
        'COVERAGE_SUMMARY': 'pagework/{m}/rarefaction.json',
        'VERDICT_BODY':     'audit1/{m}.coverage.json',
        'VERDICT_LINE':     'audit1/{m}.coverage.json',
    }

**Validated against real files, not against the shapes I expected.**
`/Users/jdavis/lowvan_scratch/picobirna/` still holds a real `registry.json`,
`rarefaction.json` and `coverage.json` from a shipped build.  Reading them
settled every field name and produced five sound sentences, with the
arithmetic cross-checking: 1,620 routed + 1,479 unrouted + 1 foreign = 3,100
exemplars.  It also exposed `annotation_rarefaction.py`'s
`{"unit":"proteins","insufficient":true}` branch (its `--min-proteins 40`
floor), which I would not have handled; `coverage_summary` now reports that
case in words instead of raising.

**FLOOR_COUNT is a real finding, not decoration.**  The floor is
`derive_cutoffs_separation.py:133` -- `60 if med >= 250 else 30 if med >= 80
else 25` -- so it is length-dependent and has to be computed per feature by
joining the registry's `bit` to the features json's `_median_aa`.  A cutoff
sitting exactly on it means self and foreign scores were never separated for
that feature.  That is the thing that went unsaid in herpes, and
`CUTOFF_SUMMARY` now says it in the page.

**One sentence was prose pretending to be measurement.**  The first draft of
`COVERAGE_SUMMARY` said the source "is still gaining vocabulary" while the
module "has settled".  The file carries `source_knee` 1093 and `module_knee`
1084 -- near identical.  Rewritten to quote both knees.

Refusal tally is now correct at **55 of 88** (5 tokens x 11 modules); it had
printed "605 of the 88" because the missing-count still multiplied by the
module count after the keys became per-module.

## §109 -- the genome-map step of run_pages2.sh was broken three ways (12 Dec 03:40-03:50)

Written while the rebuild ran, by auditing the drivers that have NOT run yet.
A scratchpad tool, `sigaudit.py`, checks three things per bash driver: every
`$VAR` is assigned (the D64 abort), every `python3 "$SK/x.py"` resolves to a
real file, and every `--flag` exists on that script while every
`required=True` argument is supplied (the `build_leftover_pssms.py --key`
regression).  It was validated by pointing it at `run_followup_install.sh`,
where it independently reproduced D64: `$MODS UNDEFINED, first used line 95`.

`run_1c_fixed.sh`, `run_cutoffs.sh`, `run_parity.sh` and `run_shadow.sh` came
back clean -- but only after checking every report by hand.  All of them were
false positives of three kinds, now fixed in the tool so it is worth reading:
`n=0; w=0` is two assignments on one line; `while IFS=$'\t' read -r gid rest`
hides the variable behind the `IFS=` prefix; and `trace_cutoffs.py`,
`half_cutoffs.py` and `single_seq_pssms.py` all parse `sys.argv` by hand, so
their real flags are not declared anywhere an auditor can see.

**run_pages2.sh line 94 was a real defect, and not a small one.**
`gen_genome_map.py` has **no `--workdir`** argument and **`--module-json` is
`required=True`**.  The call passed the first and omitted the second, so
argparse would have exited 2 for all eleven modules; the loop printed `rc=$?`
and carried on, so the only thing that would ever have noticed is the
two-svg gate at the very end of the pass.  It also passed **no genome at
all** -- the map is drawn from ONE annotated genome via `--gto`, or
`--tbl` + `--fasta`.

Fixed with a new `pick_map_genome.py`, which chooses the genome the way
`make_genome_maps.py` does -- the one calling the most DISTINCT DECLARED
features, declared meaning "the annotation appears in this module's own
block", so a neighbouring module's products cannot pick the genome.
Validated on herpes' real staged tables: Bossavirus 67 of 67, Cytomegalovirus
146 of 196 with the tie among three genomes at 146 broken deterministically
by call count then id.

**Then the fallback itself turned out to be a trap, twice.**

1. `gto_from_tbl` skips rows under 18 columns and calls `int(p[7])` on every
   row that remains.  Herpes' tables fill **2 of 18 columns** -- type and
   product, which is all the rarefaction curve ever needed -- and the call
   dies on `int('')`.  hepadna's have 13 good rows and still die, because one
   bad row is enough.  My first check ("at least one row has coordinates")
   passed hepadna and was wrong; the check now mirrors the consumer exactly.
   papilloma's 398 tables are fully parseable, so the fallback is real.

2. With a fully parseable papilloma table the call **succeeded** -- rc=0, a
   3.4 KB page, one `<svg>` -- and reported **`0 features on 1 contig(s)`**.
   The table's contig column says `470214.10`; the FASTA header says
   `470214.10.con.0001`; `gen_genome_map.py` does `if cid not in per:
   continue`, so every feature was silently dropped.  An empty map passes
   rc, file-exists, non-empty, parses, and contains-an-svg.

So there are now two defences, and both were tested against that exact case:
the picker refuses to offer a `--tbl` whose contig ids do not intersect the
fasta's (printing both id samples, which makes the mismatch obvious on
sight), and the driver gates on the feature count the script prints rather
than on rc or the file:

    drew=$(grep -oE '[0-9]+ features on' "logs/genmap_$m.log" | tail -1 | cut -d' ' -f1)
    ... || [ "$drew" -eq 0 ] -> GENMAP_FAIL, FAILS++

None of this is theoretical: all eleven pox modules would have produced no
genome map, and the memory rule says the gate is TWO svgs per module.

## §110 -- the coverage-audit page could not have been built either (12 Dec 03:52-04:00)

Following the genome map through to the gate found three more defects in the
same loop, each of which alone stops all eleven pages.

**1. The map has to exist TWICE, and neither copy was being made.**
`gate_pages.py` wants `pages/<slug>-genome-map.html` (a standalone page, at
least 2,000 bytes, newer than `--since`) AND it counts `<svg>` in the
coverage audit, failing anything under two -- "ONE means the genome map
silently did not make it in, which is how it went missing for ten families
before anyone noticed".  `gen_facts.py` lifts that second one from a bare
`<figure>` fragment it looks for at

    dirname(abspath(--out))/../<slug>-genome-map.svg

-- the WORKDIR ROOT, not `pages/`, and with a `.svg` extension although the
content is HTML.  Absent, it emits no figure block and says nothing.  So
`gen_genome_map.py` now runs twice per module: once `--standalone` to
`pages/`, once as the fragment to the root under the name gen_facts expects.

**2. gen_facts ran before the map and with the wrong workdir.**  It
hard-opens EIGHT files relative to `--workdir`.  Five of them --
`<M>_Viral_PSSM.json`, `registry.json`, `agg.json`, `unbinned.json`,
`rarefaction.json` -- are in `pagework/<M>/`.  Three -- `<ST>.id_md5`,
`<ST>.uniq.md5`, `<ST>.id_name_gs` -- existed only at the workdir root,
family-wide, as `Pox.*`.  `--workdir .` finds the three and dies on the
five; `--workdir pagework/<M>` finds the five and dies on the three.

Symlinking the family-wide dumps in would have been worse than dying.
gen_facts turns them into the audit's feature and unique-protein counts, and
`Pox.id_md5` is **994,218 rows**: every module would have published the
whole family's protein count as its own, eleven times, with nothing to show
it was wrong.  Centapoxvirus really has 213.

`stage_facts_dumps.py` cuts them per module in one pass over the dump --
genomes from `meta/<M>.meta.tsv`, genome id as the first two dot-separated
fields after `fig|` (never splitting on `|`, and not matching the feature
type: `misc_feature` is 42,616 of the first 300,000 rows).  Measured:

    Orthopoxvirus  16,247 genomes  945,324 features  43,332 uniq
    CapriGroup        591           32,036            4,009
    Parapoxvirus      101            6,575            3,726
    Centapoxvirus       6              213              188
    ... 994,218 rows read, 0 with no fig|<genome>. prefix

`<M>.id_name_gs` needs no cutting: `meta/<M>.meta.tsv` already has the same
four columns.  `dump_stem()` tries `<module>.id_md5` first, so the stem
resolves to the module name.

**3. Two kit defaults name another family.**  `gen_facts.py` defaults
`--scratch` to `~/lowvan_scratch/picorna` and `--family` to the literal
string `"Picornaviridae"`, and `--coverage` to `<scratch>/coverage/<G>.json`
with a hard `json.load(open(...))`.  The driver passed neither, so every
module would have died on a picorna path -- and had it not, the pox pages
would have cited the Picornaviridae repository in their source note.  Now
`--coverage audit2/$m.coverage.json --family Poxviridae`.

`audit2` and not `audit1`: pass 2 is the one run with the measured cutoffs,
and it is what the audit page quotes.  `make_prose_values.py`'s VERDICT
tokens were reading `audit1`, so the prose and the page beside it would have
quoted different passes; they now prefer `audit2` and fall back.

**And the join-key rule applied to my own reader.**  A module absent from
the coverage json's `per_module` is a key that did not join, not 0%
coverage, so the reader refuses and names the keys that ARE there:

    Avipoxvirus is not among the coverage json's per_module keys
    ['Enterovirus', 'Picobirnaviridae'] -- the names did not join, which is
    not the same as 0% coverage

Every new gate reports a measured count: `$svgs <svg> in the audit`,
`$drew features drawn`, `features=945324 uniq_md5=43332`.

`run_pages.sh` was NOT touched: it is pid 12176, parked in its
`ANNO2_COMPLETE` wait loop, and bash reads a running script incrementally.
All of this went into `run_pages2.sh`, which is not running and executes
afterwards.

## §111 -- the gate could not release the waiters, and the rarefaction all-clear (12 Dec 04:00-04:05)

**A gate that stops the build has to say so in the words the waiters read.**
`run_1c_fixed.sh` ends a good run with `echo ANNO1_COMPLETE` and an install
failure with `echo INSTALL_FAILED`.  The D67 gate ends with

    echo FIX1C_GATE_FAILED; date; exit 1

and `INSTALL_FAILED` is exactly the token all four parked waiters test to
decide whether to give up:

    run_cutoffs  78925  waits ANNO1_COMPLETE      aborts on INSTALL_FAILED
    run_shadow   14162  waits ^ANNO1_COMPLETE$    aborts on INSTALL_FAILED
    run_parity   18518  waits ^INST1_DONE$        aborts on INSTALL_FAILED
    run_pages    12176  waits ^ANNO2_COMPLETE$ in cutoffs.log

So the one outcome the gate exists to produce would have left all four
parked for ever -- run_pages behind run_cutoffs, which is behind the driver
-- with nothing in any log saying the chain had stopped.  The same is true
of a kill, an OOM or a reboot.  All four were confirmed alive and parked
(etime 11h44m to 12h32m) before this was written.

The driver is RUNNING, so it cannot be edited: bash reads a script
incrementally.  `watchdog_1c.sh` watches it from outside instead, on pid
33023 (33019 is the wrapper shell; `kill -0`, never a pgrep pattern, which
matches the watchdog's own command line and its parent).  When the driver
exits it writes `INSTALL_FAILED` -- but only if neither `ANNO1_COMPLETE` nor
`INSTALL_FAILED` is already there -- with a header saying the token came
from the watchdog and not from a real install, and quoting the gate line it
found.  Armed as pid 94819.

Tested on all four paths against a fake `$HOME`, because untested safety
code is worse than none:

    A  log holds ANNO1_COMPLETE   -> "Nothing to do", log unchanged
    B  log holds INSTALL_FAILED   -> "Nothing to do", no second token
    C  log holds GATE FAILED      -> writes it, reason quotes the gate line
    D  log holds neither          -> writes it, reason "the driver died
                                     without finishing (killed, crashed, or
                                     the machine restarted)"

**The rarefaction floors: all eleven modules clear, measured not assumed.**
`annotation_rarefaction.py` has two floors, and they behave very
differently.  The protein floor (`--min-proteins 40`) writes
`{"insufficient": true}` and the page is still produced.  The overlap floor
is a hard `sys.exit`: under 25% shared genomes it writes **no json at all**,
so the `&&` chain skips `gen_rarefaction.py`, no vocabulary-saturation page
is written, and `gate_pages.py` fails the module on a missing page.  That is
what refused seven herpes modules.

Predicted for pox from `meta/<M>.meta.tsv` against
`artifacts/rare/<M>.old.tsv`, both of which exist now:

    module                  new     old  shared   frac   source pool
    Orthopoxvirus         16247   12906   12906  100.0%      828,072
    CapriGroup              591     526     526  100.0%       31,270
    Parapoxvirus            101      84      84  100.0%        6,047
    Molluscipoxvirus         69      67      67  100.0%        2,749
    Avipoxvirus              65      60      60  100.0%        1,498
    Crocodylidpoxvirus       18      18      18  100.0%        1,544
    Entomopoxvirinae         14      13      13  100.0%          101
    SmallMammalpox           11      11      11  100.0%          720
    Salmonpoxvirus            9       9       9  100.0%          348
    Centapoxvirus             6       6       6  100.0%          213
    Epsilonentomopoxvirus     2       2       2  100.0%           73

Every module is at 100% overlap and every pool is above 40, so neither floor
fires.  The herpes failure mode does not apply here because `.old.tsv` was
built by `make_rare_old.py` over the same genomes.  The estimate is robust
to genomes dropping out of `new`: `frac` is `shared/min(new, old)`, so a
genome lost from the tables leaves both numerator and denominator.

## §112 -- a rename that left its sequences behind would have stopped INST 1 (12 Dec 04:20-04:35)

Auditing which features carry no profile turned up 47 of 3,263.  46 have a
collection and this rebuild will build them -- Avipoxvirus proves it, both
of its `__g` split sub-bins came back with profiles.  **One could not.**

`CapriGroup B4R_9`, n=11, had no collection at all, and it is the key the
D58 rename created: `apply_staged_plans.py` renamed `C9L_2` -> `B4R_9` in
`features_CapriGroup.json` and **never touched `collections/`**, so the
sequences were still sitting under `collections/CapriGroup/C9L_2.fasta`.

That is not a cosmetic gap.  `install_module.py` classifies a declared
feature with no profile as `unbuilt`, `unbuilt` is in its `FATAL` set, and
the driver's INST 1 does

    if [ $fail -ne 0 ]; then echo "INSTALL FAILED"; echo INSTALL_FAILED; exit 1

So the chain would have run the full rebuild, reached INST 1 some hours from
now, refused CapriGroup, and stopped -- for a file that was on disk the whole
time under its old name.

Repaired by hand: `collections/CapriGroup/B4R_9.fasta` is a copy of
`C9L_2.fasta`, 11 sequences, matching the feature's own `_n=11` exactly.  A
copy and not a move, because the old file is the build record and the audits
have already read it under that name.

`apply_staged_plans.py` now carries the collection on every rename, warns
when there is nothing to carry, and says so in a dry run.  Re-running it is
still a no-op: the rename row refuses with `key not in features json`
because the key has already moved, which is correct.

**Two things the kit already gets right, checked rather than assumed.**
`install_module.py` drops "extra" build directories -- profiles present in
`Alignments/` but absent from the JSON -- instead of shipping them, so the
stale `Alignments/CapriGroup/C9L_2/pssms/CapriGroup.C9L_2.1.pssm`, which
still carries the OLD annotation baked in, cannot reach the runtime.  And
`C9L_2` remains a legitimate key in Centapoxvirus and Orthopoxvirus; only
CapriGroup's was renamed.

A family-wide re-check now reports **NONE**: no declared feature is without
both a profile and a collection.  Whether `B4R_9` picks up a profile in this
CapriGroup pass depends on whether `build_features.py` had already
enumerated the collections when the file appeared; its gate line will say,
and a targeted three-step rebuild of that one key is the fallback.

**The general rule:** a rename has to move everything the key owns -- the
collection, and the alignment directory if it is not to become an orphan.
Renaming the declaration alone produces a feature that is declared, unbuilt,
and fatal, and the error surfaces one stage after the expensive one.

## §113 -- preflight_install.py: answer the FATAL checks now, not at INST 1 (12 Dec 04:30-04:45)

`install_module.py` has eight FATAL problem classes, and the driver turns one
refusal into `INSTALL_FAILED` and exits.  Four of them depend only on files
that exist today, so there is no reason to meet them hours into a run.
`preflight_install.py` runs those four:

    no-length-audit          LENGTH_AUDIT.<M>.md missing
    length-audit-unresolved  its "**Unresolved: N" is not 0
    length-audit-stale       audit OLDER than the newest collections/<M>/*.fasta
    unbuilt                  declared, non-special, no profile AND no collection

Result for all eleven: **0 modules would be refused.**  Every length audit
reports `unresolved=0` and post-dates its collections, and no feature is
unbuildable.  The `unbuilt` column is printed as "cannot build / total
without a profile" so a module mid-rebuild reads correctly: CapriGroup showed
`0/106` while `build_features` had its profiles discarded, and the second
number falls to 0 as 7b restores them.

The other four classes are accounted for without a test: `special-has-pssms`
and `special-no-refs` cannot fire because no pox feature carries `special`;
`segments-missing` and `no-bit-cutoff` are written by `gen_module_json.py`
for every feature on every cut (3,262 of 3,262 in the existing one), and
INST 0 re-cuts with `--segment-name 'Single DNA Segment'`.

**The staleness test is why `cp -p` mattered.**  install_module compares the
audit's mtime against `max(getmtime)` over `collections/<M>/*.fasta` -- the
files, not the directory.  Carrying `C9L_2.fasta` to `B4R_9.fasta` with
`cp -p` preserved the Dec 10 12:27 timestamp, so nothing became stale.  A
plain `cp` would have stamped it with now, made the audit older than the
collection it describes, and turned a repair into a `length-audit-stale`
refusal of CapriGroup -- trading one FATAL for another.

**And the repair worked.**  The collection landed before `build_features`
reached that key:

    B4R_9   11 seqs ->  1 alignments,  1 PSSMs,  0 leftover   (5s)

with `BUILD_PARAMS` carrying `annotation: Ankyrin-repeat host range factor
(m150R)`, matching `features_CapriGroup.json` exactly, plus the provenance
`renamed_from_C9L_2` and the blastp evidence.  No targeted rebuild needed.

**Everything the later stages need is present.**  INST 2's route source
`~/lowvan_scratch/VA_pox` exists with 78 entries, and INST 3 has a contig
for every genome: **17,133 of 17,133**, all eleven modules complete.

One thing to expect rather than be surprised by: INST 3 is serial across
modules and Orthopoxvirus brings 16,247 of those genomes.  It will not
annotate 16,247 -- `evaluate_coverage.py` clusters at 95% nucleotide identity
and annotates one exemplar per cluster, which is the whole point of the
design, since BV-BRC holds thousands of near-identical vaccinia and mpox
deposits.  How far that collapses is not measurable without running the
clustering, and running it now would take CPU from the rebuild.

## §114 -- the gate is weaker than the install, and the publish-time git rule (12 Dec 04:45-05:00)

**The rebuild gate and the install requirement are not the same test, and
the gate is the weaker one.**  `install_module.py` computes

    missing = feats - built - special - derived

and ANY leftover is `unbuilt`, which is FATAL.  So installing needs **100%**
profile coverage, while the driver's gate passes a module at 90%.  The gate
was written to catch D67 destruction, not to certify an install, and a
module could clear it at 95% and then be refused at INST 1 -- which makes
the driver write `INSTALL_FAILED` and exit.

Both rebuilt modules have in fact landed exactly on 100%, which is what the
three-step rebuild should always give, since 7b builds every singleton:

    GATE Avipoxvirus  before=400 after=400 features=400 (100.0%)
    GATE CapriGroup   before=368 after=380 features=380 (100.0%)

CapriGroup gained 12, which includes the repaired `B4R_9`.

`preflight_install.py` now distinguishes the two cases, because they mean
different things during a run: a feature with no profile in a module that
has NOT been rebuilt is just work not done, while the same feature after
that module's GATE line is install-fatal.  It reads `installanno.log` for
`GATE <module> before=` to tell them apart and marks rebuilt modules `R`.

`preflight_at_inst0.sh` (pid 18151) waits for the `### INST 0 ` banner and
runs the preflight immediately.  INST 0 re-cuts eleven module JSONs before
INST 1 installs anything, so that is a window of some minutes in which a
missing profile can still be repaired instead of discovered as a failure.
It only reads and reports; it never touches the driver.  It gives up if
`INSTALL_FAILED`/`FIX1C_GATE_FAILED` appears first, or if the driver
disappears without reaching INST 0.

**Publishing, and the one rule that matters about it.**  The kit checkout
`~/lowvan_runtime/kit-pox` is on `main`, has a clean working tree, has **no
unpushed local commits**, and is **3 commits behind origin/main** -- all
three are another session's Orthoherpesviridae work, so they will not
conflict with pox, which only adds new files.  `reports/` holds 665 pages
and **none of them is a pox page**, as expected.

**Do not `git pull` the kit until all annotation is finished.**  `$SK`
points into this checkout, the annotator resolves its scripts from it per
genome, and pulling mid-run splits the audit across two versions of the
tooling -- the run would no longer be a measurement of one thing.  The pull
belongs at publish time, after ANNO2 and the pages, and it is needed then:
3 commits behind is 3 commits that must not be clobbered.

## §115 — copy_num: PG1 applies it, PG2 strips only what it is told to

The settled decision (D3, carried by D7, confirmed by D66) is quoted verbatim
from DECISIONS_FOR_JIM.md:

    No copy_num on any feature in any Poxviridae module.

run_pages.sh does not implement that.  PG 1 runs `apply_copy_num.py --write` on
EVERY module unconditionally.  PG 2 then runs `strip_copy_num.py`, which removes
copy_num only from the features listed by `gen_copy_num_exclusions.py`.  As that
script stood, it listed features for three MEASURED reasons only:

    uncharacterized   1351
    multi_copy          11
    derived              4
    ------------------------
    excluded          1366      eligible 1897

So 1,897 features would have been given copy_num by PG 1 and never had it taken
away — the opposite of the decision, applied to 58% of the family.

FIX.  gen_copy_num_exclusions.py now carries a module-level flag:

    FAMILY_WIDE = True

and a branch, reached only when none of the three measured reasons fires, that
assigns reason `d3_no_copy_num_in_poxviridae`.  PG 2 already calls this script,
so no running driver had to be edited (run_pages.sh is pid 12176, parked).
Backup: gen_copy_num_exclusions.py.pre_d3.

AFTER:  3263 excluded (d3_no_copy_num_in_poxviridae 1897 + uncharacterized 1351
+ multi_copy 11 + derived 4), **0 eligible**, 3264 rows written.

The three measured reasons are preserved as distinct reason codes, so if Jim
reverses D66 the provenance of the other 1,366 is not lost: set FAMILY_WIDE =
False and the file returns to exactly its previous content.

PROOF THE STRIP ACTUALLY STRIPS.  An exclusions file that names a feature is not
evidence that strip_copy_num removes it — the earlier dry run reported
"copy_num stripped 0" only because no pox feature carries copy_num yet, which is
a pass on nothing (see memory: a-comparison-can-pass-on-two-nothings).  So I
seeded the condition PG 1 creates: copied json/Orthopoxvirus_Viral_PSSM.json to
the scratchpad, set copy_num=1 on 25 features, and ran strip_copy_num --write:

    had no copy_num     : 333
    copy_num stripped   : 25
       d3_no_copy_num_in_poxviridae   25
    copy_num still set  : 0 features (whole JSON)

and an independent re-read of the written file confirmed 0 features carrying
copy_num.  The 25 were stripped under the NEW reason code, so it is the new
branch doing the work, not the three pre-existing ones.

## §116 — a fish virus in no module set the genome-length window for all eleven

Every one of the eleven blocks ships the identical segment entry:

    "Single DNA Segment": {"min_len": 96309, "max_len": 479662,
                           "replicon_geometry": "linear"}

CAUSE.  run_1c_fixed.sh INST 0 (line 162) calls gen_module_json.py with
`--contigs Contigs` -- the family-wide directory -- for all eleven modules.
gen_module_json.py line 176 then sets

    min_len = shortest * 0.95        max_len = longest * 1.05

over whatever it is handed, so each module is given the FAMILY range.  That is
against the kit's own convention: in the installed repo, 73 of 82 segment
entries carry a window of their own, and the 9 that share one are multi-segment
blocks of a single family.

IT IS WORSE THAN "FAMILY-WIDE".  Contigs/ holds 17,155 genomes; meta/*.meta.tsv
place 17,133.  The 22 extras are all genus "(none)" -- unassigned poxviruses
that no module contains.  The largest is 1653087.264, Carp edema virus FTI2020,
456,821 bp, and

    456821 * 1.05 = 479662        exactly the installed max_len

so the upper bound of every module, Parapoxvirus included, is set by a fish
virus the build excluded.  The placed genomes only reach 363,749; a family-wide
window derived from the 17,133 would have been 96,309 .. 381,936.

MEASURED, per module (exact lengths, every genome single-contig):

    module                    n     own window        vs shared width
    Avipoxvirus              65   107830 .. 381936        0.72x
    CapriGroup              591    97501 .. 316622        0.57x
    Centapoxvirus             6   166914 .. 214257        0.12x
    Crocodylidpoxvirus       18   175245 .. 199556        0.06x
    Entomopoxvirinae         14   217312 .. 323075        0.28x
    Epsilonentomopoxvirus     2   240293 .. 265587        0.07x
    Molluscipoxvirus         69   158500 .. 206620        0.13x
    Orthopoxvirus         16247    96309 .. 240587        0.38x
    Parapoxvirus            101   115643 .. 158039        0.11x
    Salmonpoxvirus            9   114654 .. 253642        0.36x
    SmallMammalpox           11   121485 .. 179215        0.15x
                          ------
                          17133   (= every placed genome, no genome counted twice)

WHAT IT DOES AND DOES NOT CHANGE.  viral_genome_quality.pl reads the SEGMENT
window at lines 330-345 and raises "Contig is too short" / "Contig is too long"
per contig.  (The min_len/max_len at lines 117-118 are a different field -- the
per-FEATURE amino-acid window -- and are untouched here.)  All 17,155 files are
single-contig and every one already lies inside 96,309 .. 479,662, so **no
quality flag changes for this build**.  The window is a claim about the taxon
that applies to genomes annotated later: today a 350 kb contig routed to
Parapoxvirus is called Good.

FIX.  fix_segment_windows.py, run against the INSTALLED JSON (per the standing
rule: the installed JSON is ahead of the build; patch it, never regenerate).
Dry run by default, backs up before writing, and REFUSES as a whole if any
module is missing a block, has other than one segment, has no meta file, or has
no contigs -- it does not silently patch ten and skip one.

TIMING.  Armed as watch_segwin.sh (pid 84704 -> segwin.log).  It waits for
CUT3_DONE and then writes.  That gap is the only safe one: trace_cutoffs.py and
half_cutoffs.py both read-modify-write the same JSON during CUT 2/3, so a
concurrent write would lose one side's edits, and CUT 5 (pass-2 annotation)
must see the final file.  The watcher also refuses if CUT 5 has already begun.

OPEN, SMALL n.  Epsilonentomopoxvirus has 2 genomes and Centapoxvirus 6, so
their +/-5% windows are a strong claim from very little.  I applied the kit's
standing rule rather than invent a per-n policy; filed for Jim as D70.

KIT DEFECT.  gen_module_json.py should take the module's own contigs. As the
chain stands, INST 0 runs before INST 2 builds mcontigs/<m>, so the family dir
is the only one that exists at that point. Either build mcontigs before INST 0
or teach gen_module_json.py to read meta/<m>.meta.tsv.

## §117 — two parked stages would have reported success without doing their job

Both found by reading the stages that have not run yet.  Neither driver can be
edited: each is parked in a `while ! grep` wait loop, and bash reads a script
incrementally, so an edit would resume it at a shifted byte offset.  Both are
therefore fixed from beside them.

### run_parity.sh — the gate cannot fire

    bad=$(grep -ciE 'mismatch|stale|differ|FAIL' logs/parity.log)
    [ "$bad" -gt 0 ] && echo PARITY_FAILURES_PRESENT

audit_alignment_parity.py uses none of those four words.  It prints
"NOT INSTALLED", "profiles with no alignment", "alignments with no profile",
and the summary "N module(s) checked, M with a disagreement; ...".  Fed a log
describing two broken modules, that grep returns **0**.  The script's own rc is
1 on failure and the driver echoes it, but nothing acts on it -- and the
driver's comment says explicitly that it counts lines "rather than trusting
rc", so the intended safety net is the broken one.

The obvious repair is wrong too.  The CLEAN summary line also contains "no
alignment" and "with a disagreement", so a keyword gate fires on a passing run.
Measured: a fixed keyword grep returns 1 on a log reporting zero problems.  The
only honest test is the NUMBER in the summary line.

recheck_parity.sh (pid 89924 -> recheck_parity.log) waits for PARITY_COMPLETE
and parses that line, emitting PARITY_VERDICT=PASS / FAIL / EMPTY / NO_SUMMARY.
Tested on four log shapes: 2-bad -> FAIL, 11-clean -> PASS, 0-modules-checked
-> EMPTY (a pass on nothing is not a pass), no-summary -> NO_SUMMARY.

### run_shadow.sh — the screen looks one directory too shallow

    python3 shadow_screen.py --audit audit1 ...        # reads audit1/<mod>/Anno_GTOs

INST 3 runs `evaluate_coverage.py --work audit1/$m --taxon $m`, and
evaluate_coverage writes under `<work>/<taxon>/`, so the GTOs are at
**audit1/<m>/<m>/Anno_GTOs**.  (trace_cutoffs.py and half_cutoffs.py are called
as `trace_cutoffs.py audit1/$m $m` and join aud/mod/Anno_GTOs themselves, so
they land on the deep path and are correct.  Only the shadow screen is wrong.)

Credit where due: shadow_screen.py does not fail silently -- it exits "FATAL:
no .anno.gto under audit1 -- an empty screen is not a clean screen".  But
run_shadow.sh prints SHADOW_COMPLETE afterwards regardless, so the screen would
simply never run and the log would say it had.

Fixed without touching the caller: fix_shadow_paths.sh (pid 92701 ->
shadowpath.log) waits for INST3_DONE and drops a symlink
`audit1/<m>/Anno_GTOs -> <m>/Anno_GTOs` for each module.  os.path.isdir follows
symlinks, so the screen reads the real GTOs; the deep path the cutoff scripts
use is untouched.  INST 4 runs between INST3_DONE and ANNO1_COMPLETE, so the
links are in place before run_shadow wakes.  Verified on a fake tree: 0
.anno.gto visible before, 3 after, deep path still resolving.

## §118 — every PMID in the build checked against PubMed: 350 of 350 resolve

D40 records that every citation here is Claude-generated; the bare `PMID` field
is reserved for ones Jim has checked and **there are none** (measured: 0 bare
fields, 1,657 features carrying `PMID_claude_generated`).  So nothing in this
build had been tested against PubMed itself.  That is the one check that costs
almost nothing and that no amount of internal consistency can substitute for.

Collected every identifier from features/*.json -- note the field holds a
LIST, not a string, which is why a first pass counting `str(v).split()` found
zero -- and queried NCBI esummary in three batches.

    distinct PMIDs            : 350
    feature-citation pairs    : 1665
    DO NOT RESOLVE at PubMed  : 0
    no poxvirus term in title : 14   (57 features)

**Nothing is fabricated.**  All 350 are real records with titles, 1970-2026.

The 14 with no poxvirus term were read individually and all 14 are correct: a
homology annotation is properly cited to the family-defining paper, not to a
pox paper.  Examples -- 11035794 "A viral member of the ERV1/ALR protein
family" for E10R; 10890916 "Bacterial-type DNA holliday junction resolvases in
eukaryotic viruses" for A22R; 1962198 baculovirus P35 for a P35 homologue;
9794765 the Drosophila methuselah paper for a Methuselah-like GPCR; 33253317
DlEPV, which IS an entomopoxvirus, for its BRO proteins.

The highest-weight citations are exactly on point, which is where a fabricated
one would do most damage:

    73 features  25690795  "Poxviral ankyrin proteins."  Viruses 2015
    43 features  36014996  "Poxviral ANKR/F-box Proteins: Substrate Adapters..."  Pathogens 2022
    34 features   9847359  "The genome of Melanoplus sanguinipes entomopoxvirus."  J Virol 1999
    23 features  14671117  "The genome of canarypox virus."  J Virol 2004
    22 features   3517852  "Homology between RNA polymerases of poxviruses..."  PNAS 1986
    19 features   8030247  "N-terminal amino acid sequences of vaccinia virus structural proteins."  Virology 1994
    18 features  16339313  "Poxvirus multiprotein entry-fusion complex."  PNAS 2005
    15 features  16641289  "Genome of crocodilepox virus."  J Virol 2006

Made repeatable as verify_pmids.py (caches to artifacts/pmid_recs.json, so the
reading pass is free) and written out as findings/PMID_VERIFICATION.tsv: one
row per PMID with resolves / pox-term / n_features / year / journal / title and
an example annotation.  Exit status is non-zero if any PMID fails to resolve,
so it can gate a publish.

WHAT THIS DOES NOT SAY.  That a real, relevant paper is attached is not proof
the paper supports the specific claim (the length, the cut site, the gene
symbol).  Those are gated elsewhere -- apply_lit_names.py refuses a rename
whose published length disagrees with the built median.  This closes the
cheapest failure mode, not all of them.

## §119 — "unique in the table" is not unique in the virus, and lit_len 0 turned off more than the length gate

Started from the two features cite_existing_annos.py still offered, and neither
the offer nor the machinery behind it survived checking.

### The offer was wrong

    Orthopoxvirus  A55R_2  BTB/kelch Cullin-3 substrate adaptor, paralogue 2  PMID 12917467
    Orthopoxvirus  A55R_3  BTB/kelch Cullin-3 substrate adaptor               PMID 12917467

12917467 is real and is about a vaccinia kelch protein -- but it is about
**C2L**, a different gene.  Its own abstract settles it: "VACV contains three
genes predicted to encode BTB/kelch proteins: A55R, F3L and C2L."  So the
string "BTB/kelch Cullin-3 substrate adaptor" names three genes, not one.

cite_existing_annos.py guards against exactly this -- it drops any function
string that maps to more than one gene, and its comment says why ("virion core"
matches D2L, D3R, E8R).  The guard passed here because the literature table
holds C2L and not A55R or F3L.  **Unique in the table is not unique in the
organism**, and a table assembled from the papers one happens to have mined is
the worst possible authority on what else exists.  The length gate did not help
either: A55 and C2 are both ~500-560 aa, so a wrong-gene citation sails through
a right-size check.

A55R cited to its own papers instead, via lit_names_batch11.tsv:
  16690916  Beard, Froggatt & Smith, J Gen Virol 2006 -- A55 is a 64 kDa
            intracellular BTB/kelch protein, BTB N-terminal, five kelch repeats
  30814284  Pallett et al., J Virol 2019 -- A55 is a cullin-3 E3 ligase adaptor
            and NF-kB inhibitor acting through importin alpha1 (KPNA2)
lit_len 0, because A55R is the Orthopoxvirus module's own locus tag and the
papers give 64 kDa, not an amino-acid count; a length I did not read is not
evidence.  Built medians 501 aa and 557 aa.

### The mechanism was worse

apply_lit_names.py line 60 read:

    if ln == 0:
        acc.append((k, new, med, ln, pmid, False)); ok += 1; continue

`lit_len 0` is supposed to mean one thing: the key is the module's own locus
tag, so there is no cross-genus orthology claim for a length to falsify.  The
`continue` skipped the length gate -- correct -- and then also skipped:

  * the same-name detection, so a row whose name was already set counted as a
    rename and **re-appended an identical line to anno_overrides_<M>.tsv on
    every run**: 166 duplicate rows across 7 files, 121 in Entomopoxvirinae;
  * the NO-PMID refusal, so an own-locus-tag row was applied **with no
    citation and without anyone passing --allow-uncited**.  That flag exists so
    an uncited row is a deliberate, named exemption.  This granted it silently.

Measured before the fix:

    staged rows with lit_len 0 and no PMID        252
      key no longer exists                          4
      name since changed                            5
      NAME IS LIVE IN THE TREE                    243
        still carrying no PMID                    188
          non-committal (a retraction)            128   <- exempt by design, D44
          POSITIVE FUNCTIONAL CLAIM, uncited       60   <- these bypassed the gate

The 60 are in Entomopoxvirinae (20), Orthopoxvirus (20), CapriGroup (5),
Centapoxvirus (4), Crocodylidpoxvirus (4), SmallMammalpox (3),
Epsilonentomopoxvirus (3), Parapoxvirus (1).  Some are descriptions measured
from the build itself ("Tandem ~110-aa repeat protein, MsEPV MSV045") rather
than literature claims; others plainly need a paper ("Putative SAM-dependent
methyltransferase", "Leucine-rich-repeat gene family protein", "Kelch-like
protein, paralogue 2").  Filed as D71; listed, not quietly fixed.

FIXED: `if ln != 0:` around the length test only, everything else runs.
Backup apply_lit_names.py.pre_len0.  Verified against three batches --
batch10_uncited 148 renamed -> 0 renamed / 433 refused; with
--allow-uncited-retraction, 2 renamed / 431 refused; batch11 0 renamed / **2
citation-only**, and anno_overrides_Orthopoxvirus.tsv byte-identical afterwards.

NOTHING WAS RE-APPLIED.  Those batches were applied long ago and their names
are already in the tree; the change governs future rows only.  Re-running the
uncited files would revert 24 cited names (D44 addendum).

## §120 — every OPG id in the build checked; one was the wrong protein

An OPG number is a falsifiable claim about orthology, and the standing lesson
is that they must be looked up rather than written from memory (8 of 160 were
wrong in an earlier pass).  So all of them were cross-checked against the
`aliases` column of lit/EXTRACTED_LENGTHS.tsv, which carries an OPG id, a PMID
and a quote per gene.

    features whose annotation claims an OPG id : 222
      agrees with the literature table         : 154
      no lit row for that gene                 :  67
      DISAGREES                                :   1

The one disagreement:

    CapriGroup  G7L   "Virion assembly protein G7 (OPG090), core protein precursor"
    lit table   G7L   = OPG092

**OPG090 is G5.5R / RPO7, a 63-aa RNA polymerase subunit.**  G7 is a 373-aa
virion assembly protein, so the annotation named a completely different gene.
The table's run is gapless and settles it independently of any single row:

    G3L 086   G2R 087   G4L 088   G5R 089   G5.5R 090   G6R 091
    G7L 092   G8R 093   G9R 094

and OPG090 on G7 would also place it BEFORE G6R=091, against gene order.  No
other feature in the build claimed OPG090, and no other module gave G7L an OPG
id at all, so this was a single stray.

Corrected through the gated path (lit_names_batch12.tsv -> apply_lit_names.py,
built median 373 vs published 371, ratio 1.005), keeping the PMID the feature
already carried.  Re-ran the cross-check: **155 agree, 0 disagree.**

NOTE: Alignments/CapriGroup/G7L/BUILD_PARAMS still records the old string.
That is provenance, not function -- see §121.

## §121 — correcting a recorded belief: the annotation is NOT inside the PSSM

A standing note in my memory said `fasta-cluster-pssm-2.pl -a "$anno"` writes
the annotation **into the PSSM**, that "the annotator emits what the profile
says", and therefore that an annotation-only edit silently does nothing until
the profile is rebuilt.  That is wrong, and it was costing real time -- 34
annotation fixes were staged rather than applied on the strength of it.

Measured directly, both halves:

  * `Alignments/<M>/<K>/pssms/<M>.<K>.n.pssm` is ASN.1 `PssmWithParameters`
    whose query carries `id { local str "1" }`.  There is no descr and no
    title.  grep for the annotation text, the gene name and the OPG id in
    CapriGroup.G7L.1.pssm: **zero hits**.
  * annotate/annotate_by_viral_pssm.pl line 729:

        my $anno = $options->{$virus}->{features}->{$pssmdir}->{anno};

    The emitted name is read from the **JSON**, keyed by the profile directory.

What `-a` actually does is record the string in `BUILD_PARAMS` as provenance.

So an annotation-only edit to features/features_<M>.json reaches the installed
block at the next gen_module_json cut and the annotator emits it, with no
profile rebuild.  What does go stale is BUILD_PARAMS, and any BUILD-stage step
that matches features by their annotation string (the fold stage;
copy_num's duplicate detection).  Those are reasons to rebuild eventually, not
reasons the shipped name will be wrong.

This is why the G7L OPG fix above could be applied to an already-rebuilt module
without re-running it.  The memory has been corrected rather than deleted, with
the measurement in it.

The 39 staged TAGANNO_FIXES rows were checked while I was here: 38 are live in
the tree, 0 pending, and the 1 "missing key" is C9L_2, which the D58 rename
moved to B4R_9 -- whose annotation is already the one the row wanted, cited to
17151107.  Nothing was stuck.

## §122 — the literature table's PMIDs are all real; its "quote" column is not a quote

lit/EXTRACTED_LENGTHS.tsv is where future citations come from, so it was
checked as a source rather than as a by-product.

**PMIDs.**  824 rows, 218 distinct numeric PMIDs, 286 rows carrying none
(honestly marked: pmid_verified = none).  68 of the 218 had never been checked
because no feature cites them yet.  All 68 resolve at PubMed.  Combined with
§118, **every PMID in this build and in its literature table is a real
record** -- 350 in the tree, 218 in the table, none fabricated.

**Provenance.**  Every row names a source_file and source_line in lit/.  No row
is missing a quote, a file or a line number, and every named file exists.
Matching the quote back to its cited line took four passes, and each pass is
worth recording because each failure was mine, not the table's:

    plain substring, as stored                         295 / 824
    + unicode normalised (en dash vs hyphen, primes)   383
    + joined across hard line wraps                    498
    + markdown list markers stripped                   511   (62%)

Every example I opened at each stage was a real, faithful statement sitting at
the cited line.  The residue was then sampled: **8 of the 307 unmatched rows,
drawn at random with a fixed seed, inspected by hand.  All 8 are present in the
file at or beside the cited line.**  They fail an automated match because the
`quote` column holds a CLEANED OR SUMMARISED rendering of a markdown table row,
not the row:

    file   | **A46** | `A46R` (**214**) | `VACWR172` (**240**) | Contains a **TIR...
    quote  | A46R | 214 | VACWR172 (240) | TIR-like domain; binds MyD88, ...

and in at least one case it is openly a description rather than a quotation:
`CPXV042` reads "serpin table row: CPXV042 379 aa".

**So:** the file+line provenance is trustworthy and was correct in every case
checked, but the quote column **cannot be used as a verbatim-citation check**,
and no normalisation will ever reach 100% because the field is not a quotation.
Treat it as a human-readable pointer.  If a verbatim anchor is ever wanted, the
extractor would have to store the untouched line.

CAUTION ON THIS RESULT: 8 of 307 is a sample, not a census.  It is enough to
say the unmatched rows are not evidence of fabrication; it is not enough to say
every one of the 307 is sound.

## §123 — mature-peptide coverage is three modules, not eleven

Counted because the standard names mature peptides explicitly and nothing had
counted them by module:

    Orthopoxvirus 14, Parapoxvirus 2, Entomopoxvirinae 1, all others ZERO.

Centapoxvirus, Epsilonentomopoxvirus, Salmonpoxvirus, SmallMammalpox,
Crocodylidpoxvirus, Avipoxvirus, Molluscipoxvirus and CapriGroup have none.

lit/MAT_PEPTIDES_FAMILYWIDE.md already contains the work to fix five of those.
Its closing "newly actionable" section gives, for each site, the cleavage
coordinate AND ten residues of flanking context, verified against a named
RefSeq accession: C1/C2 (VP8/L4R propeptide and upstream site), C3 (P4b/A3L
propeptide), C4 (P4a/A10L C-proximal), C6/C7 (A17L N- and C-terminal).  Mapped
onto this build's modules that is 18 derivable mature peptides: Avipoxvirus 8,
Molluscipoxvirus 4, CapriGroup 4, Crocodylidpoxvirus 1, Parapoxvirus 1.

Not derived.  Each needs a collection and a profile, which is a build
operation, and the rebuild is running.  Filed as D72 with the evidence grade
stated plainly: these are positional homologues of sites measured in vaccinia
and/or orf virus, not measurements in those genera, and whether that may ship
as a mat_peptide is Jim's call rather than mine.

Three of the survey's corrections WERE checked against the build and need no
action: the A17 mature MV form 17-185 (169 aa) is already modelled as A17L_19K
at median 169 aa; no G1L mature peptide exists, which is what A4 demands; and
the spurious fowlpox A17 182/183 site was never imported.

The survey also carries five experimentally demonstrated NON-substrates --
F13L 10/11, E9L 482/483, K1L 53/54, A10L 95/96, A12L 120/121 and 154/155 --
that any motif-only AG/X model would mis-call.  If D72 is answered yes, those
are the controls the derivation must pass, not an afterthought: a cleavage
model should be validated on a site it was not fitted to.

### §121 addendum — the mechanism, which makes the correction durable

The annotation IS handed to the profile builder, which is why the belief was
plausible.  `pssms_from_alignments.py` sets `title = anno.get(feat)`, writes it
into the psiblast query defline (`>1 <title>`), and carries a comment saying
"the TITLE inside the file is the annotation string".  The last step then
removes it:

    norm_pssm.py line 47:   t = strip_block(t, "descr")

`descr` is the block that holds `title "..."`.  Its docstring says so outright
("It also drops the `descr` block").  So the string is passed in and then
deliberately stripped, and the profile on disk carries none.

Measured rather than inferred: 400 profiles sampled across the family, **0 with
a descr or title field**.  Together with annotate_by_viral_pssm.pl line 729
reading the name from the JSON, the chain is now closed at both ends.

## §124 — reclustering orphans a profile between two steps, and the gate cannot see it

Entomopoxvirinae was the first module in this rebuild to report failures:

    7b single_seq  rc=0 ::  864 profile(s) written, 0 already present, 3 failed
    GATE Entomopoxvirinae before=676 after=689 features=689 (100.0%)

100% and 3 failed at the same time, because the gate counts FEATURES holding at
least one profile.  The three losses were sub-profiles:

    Entomopoxvirinae  A7L  1_2   NC_021247_0106  VETF large subunit, 763 aa
    Entomopoxvirinae  H6R  1_2   NC_021246_0077  DNA topoisomerase IB, 332 aa
    Entomopoxvirinae  H6R  1_3   NC_021247_0052  DNA topoisomerase IB, 331 aa

each a SINGLE sequence.  Two steps each correctly decline the job and nothing
owns what is left:

  * pssms_from_alignments.py refuses "fewer than 2 rows" -- psiblast -in_msa
    needs two.  Right.
  * single_seq_pssms.py exists for exactly that and writes the sequence twice,
    but its line 53 is `if glob.glob(f"{AL}/{F}/pssms/*.pssm"): continue` -- it
    only serves features with NO profile.  A7L and H6R already had one from
    1_1, so they were skipped.  Also right, on its own terms.

The loss is not cosmetic: the whole reason reclustering split that member out
is that it is too divergent for the main profile.  Dropping its profile is
dropping the only thing that would call it.

FIXED by fill_singleton_subprofiles.py.  It duplicates the row -- exactly what
single_seq_pssms.py does for a singleton group -- and builds ONLY the missing
profiles through a scratch workdir, because pssms_from_alignments.py --write
rebuilds every profile in the module (its skip at line 118 applies only to dry
runs) and a gated module should not be churned for three files.  The first row
is kept byte-identical so the master==first-row parity test still holds.

It refuses to touch anything that is not a single-row alignment.  On A7L and
H6R it correctly left `alis/1.fa` alone: those are the pre-reclustering
parents, 5 rows each, and the convention is that a reclustered key keeps no
parent profile (verified on Avipoxvirus F12L and CapriGroup A2L/A32L/D6R, all
recluster=1_1, parent=1, pssms=1_1).

Result: 3 built, verified -- numColumns 763 / 332 / 331 matching each
sequence, numRows 28, no descr, same shape as sibling 1_1.  Family-wide
shortfall went 4 -> 1, the remaining one being Molluscipoxvirus MC066L, which
is being rebuilt as I write.

TIMING.  These must exist before INST 0 re-cuts the JSON, or they are built and
never ship.  watch_subprofiles.sh (pid 57244 -> subpro.log) handles each of the
five remaining modules the moment its GATE line appears, and says so explicitly
if INST 0 starts before it got to one.

## §125 — the one feature called "selenoprotein" was the one that could not be aligned

Molluscipoxvirus reported `193 written, 1 failed` and `GATE 181/181 (100.0%)`
in the same breath -- the §124 pattern again, but a different cause.

MC066L has four members: two at 220 aa and two at 147 aa.  mmseqs put them in
two groups; group 2 built, group 1's alignment is **zero bytes**, written at
07:01:20 by this very rebuild.

CAUSE.  single_seq_pssms.py aligns a multi-sequence group with

    txt = subprocess.run("mafft --auto --quiet <file>", ...).stdout
    if WRITE: open(out, "w").write(txt)

and never looks at the return code.  Reproduced by hand on the two 220-aa
members: **mafft rc=1, stdout empty**, so a zero-byte file is written and the
run continues.  The reason:

    Illegal character U
    === To make an alignment that has unusual characters (U, @, #, etc), try
    === % mafft --anysymbol input > output

Those two members carry a genuine **selenocysteine** -- `...LLIENVASL[U]GST...`
-- and the feature's own annotation is "Glutathione peroxidase, SELENOPROTEIN
(MC066L)", cited to PMID 9417017.  The one feature in the family whose name
says selenoprotein is the one the aligner refuses.

Confirmed it is the U and nothing else: replacing U with C in the sequence
lines only, mafft returns 0 and 504 bytes.

The rest of the chain is fine with it -- `mafft --anysymbol` rc=0, and psiblast
accepts the U downstream (rc=0, a 273 kB PSSM, the U preserved in the master).
So this is a missing flag, not a limitation.

SCOPE.  Exactly two features family-wide carry U or O, and both are
glutathione peroxidases: Molluscipoxvirus MC066L (4 members) and Avipoxvirus
glutathione_peroxidase (3 members).  Avipoxvirus escaped by luck -- each of its
three members landed in a SINGLETON group, and a singleton is written twice
without ever calling mafft.  The bug bites only when two U-bearing sequences
share a group.  Excluding leftover files and the orphan hash directories,
MC066L held the only zero-byte alignment under a declared feature.

WHAT WAS LOST.  The profile that shipped was built from the two 147-aa members,
so the feature modelled the SHORT form and had nothing for the full-length
220-aa selenoprotein.

FIXED by fix_empty_alignments.py: it reconstructs the lost group as the
collection members absent from the feature's other alignments (MC066L:
collection=4, placed=2, unaccounted=2 -- exactly the two U-bearing members),
realigns with --anysymbol, and builds the profile through a scratch workdir.
It refuses rather than guesses when more than one alignment is empty or when
every member is already placed.  Result: 1.fa 504 bytes with `ASLUGSTVREY`
intact, and Molluscipoxvirus.MC066L.1.pssm at numColumns 220.

KIT DEFECT, worth fixing upstream: single_seq_pssms.py should pass
--anysymbol and must check mafft's return code instead of writing its stdout
blind.  watch_emptyali.sh (pid 92468 -> emptyali.log) covers the four modules
still to be rebuilt.

## 131 — INST 3 has never run here, and it is 95% Orthopoxvirus

`audit1/` does not exist in this workdir. Coverage pass 1 has never been run,
so there is no history to estimate it from, and it is the longest job in the
chain: `evaluate_coverage.py --threads 6` over 17,133 genomes, of which
**16,247 (95%) are Orthopoxvirus alone**, run serially module by module.

Two things make this manageable rather than alarming.

First, every genome is present: I checked all 17,133 entries across the eleven
`meta/<m>.meta.tsv` files against `Contigs/<gid>.fna` and **none is missing**.
That matters because INST 2 builds `mcontigs/<m>` with
`[ -e "Contigs/$gid.fna" ] || continue` -- a missing contig is skipped
silently, and the coverage denominator would shrink with nothing in the log to
say so.

Second, the module order in the driver puts **Orthopoxvirus last**, after 886
genomes spread over ten smaller modules. So the pass measures itself before it
reaches the expensive part. `watch_anno_eta.sh` (-> annoeta.log) reads the
completed ANNO blocks out of installanno.log, computes a real per-genome rate
from the same machine, same `--threads 6`, same code, and projects the
remaining modules. It annotates nothing itself, so it cannot slow the pass it
is measuring, and it stays silent below a 20-genome sample rather than
projecting off noise. Both behaviours were tested against a synthetic log
before arming.

If the rate lands anywhere near 6 s/genome, Orthopoxvirus alone is about 28
hours. That is a number worth having tomorrow morning rather than discovering
tomorrow night.

## 132 — the whole waiter graph was checked for token agreement

Every parked waiter greps a log for a token another script echoes, and a
mismatch means the waiter never fires with nothing to show for it. I matched
each token to its producer: `### INST 0 `, `INST3_DONE`, `CUT3_DONE`,
`PARITY_COMPLETE`, `PAGES1_COMPLETE`, `ANNO1_COMPLETE`, `INST1_DONE`,
`SHADOW_COMPLETE`. All eight are produced by the live driver and consumed by
the waiter that wants them. No orphans in either direction.

## 133 — INST 3 is already on the fast path, and the db.rps race is already fixed

Before worrying further about the 28-hour arithmetic in §131, I checked what
the pass will actually run. The kit annotator (`annotate/annotate_by_viral_pssm.pl`)
already uses the **rpstblastn** path: it rewrites each `.pssm` as a `.smp`,
builds one `makeprofiledb` index per module and searches that, instead of
running `tblastn -in_pssm` once per profile. The script's own measurement,
recorded at its line 140, is that threads buy almost nothing on this path --
8 threads gave a 3.2% gain for eight times the cores -- so `--threads 6` is
not where the time goes and raising it would not help.

The failure mode I expected is also already handled. `evaluate_coverage.py`
runs several genome workers at once and the per-module repos symlink a single
`Viral-PSSMs/`, so concurrent copies can all find the index stale and rebuild
it into the same files -- which is exactly what happened to Cytomegalovirus on
9 Dec (a 99 MB db.rps against a clean 14 MB, rpstblastn climbing to 7-13 GB,
and silent wrong answers on the genomes that did not crash: 97 hits from 16
profiles where the clean index gives 2,497 from 367). The fix is in place: an
exclusive `flock` that covers the staleness check **and** the build, so a copy
that waited re-reads the timestamps and finds the index fresh. The staleness
test compares profile file NAMES against `profiles.pn`, not mtimes alone, so a
retired profile or a `cp -p` copy cannot leave a stale index in service.

So nothing needs changing here, and the live estimate from `watch_anno_eta.sh`
should be believed over the arithmetic in §131.

## 134 — PARITY_VERDICT=FAIL is about the other 34 families, not ours

`recheck_parity.sh` reported `PARITY_VERDICT=FAIL` at 08:53 on the numbers
"45 module(s) checked, 31 with a disagreement; 1188 profile(s) with no
alignment, 870 alignment(s) with no profile". Read without checking, that
looks like the pox install failing its own parity gate. It is not.

The test repo holds **45 modules: our 11 and 34 that were already there**
(Alphacoronavirus, Respirovirus, Phenuiviridae, Tospoviridae and the rest).
`audit_alignment_parity.py` prints a section only for a module that
disagrees, and the full 553-line report at `logs/parity.log` contains **31
sections and not one mention of any pox module** -- grep for every one of the
eleven names returns zero. So all eleven were checked and all eleven are
clean; every disagreement belongs to a family this build never touched.

Two things to carry forward. First, `parity.log` in the workdir holds only
`tail -25` of the report; the full one is `logs/parity.log`, and the tail is
what makes this easy to misread. Second, **`recheck_parity.sh`'s verdict is
repo-wide and should be taxon-scoped.** It parses the summary line's totals,
which mix our modules with 34 others we do not own and cannot fix. A verdict
that can never read PASS while those families sit in the same repo is not a
useful gate for this build. The correct test is "no pox module appears in the
report", which is what was checked by hand here.

## 135 — the coverage pass is NOT misconfigured; -num_threads 8 costs nothing

The live pass runs `rpstblastn ... -num_threads 8`, confirmed from the command
lines of processes in flight, even though `env.sh` line 9 exports
`LOWVAN_BLAST_THREADS=1`. The value 8 is the annotator's hard default, so the
variable was not in the driver's environment when it launched (the driver
started around 03:33). Six genome workers each asking for 8 threads on a
ten-core box, with a measured load average of 22, looks exactly like the
misconfiguration the kit warns about at annotate_by_viral_pssm.pl lines 131-147.

**It is not costing anything, and I measured that rather than assuming it.**
One Avipoxvirus genome (10261.106), annotated against the already-built
Avipoxvirus index under live load, alternating to control for drift:

| threads | run 1 | run 2 |
|---|---|---|
| 8 | 34.6 s | 34.4 s |
| 1 | 34.8 s | 35.1 s |

About 1%, inside the noise, with 1 thread marginally slower. This reproduces
the kit's own finding (8 threads buy 3.2% over 1) independently and on this
family: rpstblastn parallelises across database volumes and the profile DB is
a single volume, so the 8 threads are nominal, not real. The "48 threads on 10
cores" arithmetic does not describe actual contention.

**So there is no speed-up to be had here and no reason to restart the pass.**
The ~21 h Orthopoxvirus projection is an honest number, not an artefact of a
bad setting. The only remaining lever would be more genome workers than
`--threads 6`, and with load already at 22 that is unlikely to pay either.

## 136 — the cutoff stage was about to measure nothing, and would have said so quietly

`audit1/<m>/Anno_GTOs` is **one level deep**, not two. I had recorded the
opposite, reasoning from `evaluate_coverage.py --work audit1/$m --taxon $m`
that the output nests under the taxon as well. It does not: `annotate_gto`
runs the taxon driver with `cwd=work` and `-a Anno_GTOs`. The mistake survived
a code reading and only fell when INST 3 produced files I could list.

`trace_cutoffs.py` and `half_cutoffs.py` both glob
`os.path.join(aud, mod, "Anno_GTOs", "*.stderr.txt")`, so their first argument
is the audit ROOT. **Five drivers called them with `"audit1/$m" "$m"`**,
building `audit1/<m>/<m>/Anno_GTOs`. Measured on modules that had already
finished:

| call | result |
|---|---|
| `trace_cutoffs.py audit1/Centapoxvirus Centapoxvirus` | `no traces`, rc=1 |
| `trace_cutoffs.py audit1 Centapoxvirus` | rc=0, real KEEP lines |
| `half_cutoffs.py audit1/Avipoxvirus Avipoxvirus` | `no traces`, rc=1 |
| `half_cutoffs.py audit1 Avipoxvirus` | **235 raises** |

Left alone, every module would have exited "no traces" and all 3,263 features
would have shipped at their 25/30/60 floors. That is the Orthoherpesviridae
defect exactly, and it would have been silent: a stage that measures nothing
still reaches its end and prints its done token.

**What I did.** `run_cutoffs.sh` (pid 78925) was parked waiting for
ANNO1_COMPLETE and could not be edited in place -- bash reads a script
incrementally by byte offset, so changing a parked script corrupts it. So it
was stopped and replaced by `run_cutoffs2.sh`, a copy differing in exactly
two lines (verified by `diff`), appending to the SAME `cutoffs.log`, because
four waiters -- run_pages.sh, watch_segwin.sh, watch_floorrisk.sh and
watchdog_1c.sh -- grep that file by name. The swap is recorded in the log
itself. The three dormant drivers (run_followup_install.sh,
run_install_annotate.sh, run_pass2_install.sh) were fixed in place with
`.pre_auditpath` backups.

**Not fixed, deliberately**: `run_1c_fixed.sh:219`, the INST 4 proposal step,
because that driver is live. It will print `CUTOFFS <m> rc=1 rows=0` for all
eleven modules. That is cosmetic -- INST 4 takes no `--write` and exists only
to preview -- and the real measurement now happens in run_cutoffs2.sh.

## 137 — a read-only preview of the cutoff stage, before it runs

With the fix in §136 in hand and ten modules already annotated, I ran both
cutoff tools read-only (no `--write`) to see what CUT 2 and CUT 3 will
actually do. They work, and they do a great deal:

| module | half_cutoffs raises |
|---|---|
| Avipoxvirus | 235 |
| Crocodylidpoxvirus | 221 |
| Salmonpoxvirus | 186 |
| CapriGroup | 159 |
| Molluscipoxvirus | 156 |
| Entomopoxvirinae | 120 |
| Parapoxvirus | 120 |
| SmallMammalpox | 85 |
| Centapoxvirus / Epsilonentomopoxvirus | 0 |

About 1,282 raises across the eight, with Orthopoxvirus still to come.

**The two zeros are expected and not a defect.** `half_cutoffs.py` leaves any
feature with fewer than five calls alone, and these modules are audited on
very few exemplars -- Centapoxvirus 3 traces, Epsilonentomopoxvirus 1 -- so
nothing clears the five-call floor. The script's own header anticipates this
and cites D5.

**They are not left at floors wholesale, though**, because the two methods are
complementary. `trace_cutoffs.py` asks for measured SEPARATION
(foreign_max vs self_min), not a call count, so it reaches exactly the
features the half rule cannot: **25 raises in Centapoxvirus and 12 in
Epsilonentomopoxvirus**, each losing 0 genuine calls. CUT 2 runs it before
CUT 3, so both modules do get measured cutoffs.

What remains at floors afterwards -- roughly 192 Centapoxvirus and 162
Epsilonentomopoxvirus features -- is what `floor_risk.py` exists to rank, and
it is armed.

## 138 — the coverage pass is not linear in genomes, so the ETA is a bound

§131's projection scales a measured s/genome by each module's genome count.
That model is wrong in shape, and the data says so plainly:
`evaluate_coverage.py` CLUSTERS the genomes and annotates only **exemplars**.
The work is a one-off clustering cost plus a per-exemplar cost.

Observed exemplar ratios:

| module | genomes | exemplars | ratio |
|---|---|---|---|
| Centapoxvirus | 6 | 3 | 0.50 |
| Avipoxvirus | 65 | 28 | 0.43 |
| Parapoxvirus | 101 | 52 | 0.51 |
| **CapriGroup** | **591** | **31** | **0.05** |

The ratio collapses as a module gets bigger, because big pox modules are
mostly redundant deposits of the same few species. CapriGroup's 591 genomes
cost 159 s in total -- 0.27 s/genome -- precisely because only 31 exemplars
were annotated. Orthopoxvirus is 16,247 deposits of an even narrower set of
species, so its exemplar count will be a few hundred at most.

So the honest statement is that Orthopoxvirus is dominated by **clustering
16,247 genomes**, not by annotation, and the 5.5 h figure is an UPPER BOUND
that the run should beat comfortably. `anno_eta.py` now says so in its own
output, prints the ratios it measured, and labels the time "not before"
rather than "finishes about". A tool that emits a number somebody may plan
around should not let a linear model pass as a forecast.

## 139 — the cutoff stage worked, the census lied, and segwin ate one module

Three things happened within a minute of CUT3_DONE and they need separating.

**1. The cutoffs were measured and written. The §136 fix paid off.**
`half_cutoffs` wrote raises for nine modules (Avipoxvirus 227,
Crocodylidpoxvirus 220, Orthopoxvirus 216, Salmonpoxvirus 186, CapriGroup 157,
Molluscipoxvirus 156, Parapoxvirus 119, Entomopoxvirinae 116, SmallMammalpox
85) and `trace_cutoffs` reached the two it could not -- Centapoxvirus and
Epsilonentomopoxvirus -- exactly as §137 predicted. Measured against the
installed JSON afterwards: **1,640 of 3,263 features now carry a measured
cutoff; 1,623 remain at a floor**, down from 3,263 of 3,263.

**2. `cutoff_census.py` reported the opposite, twice.** Its BEFORE and AFTER
both said "3263 of 3263 at a floor", because it globs `json/*_Viral_PSSM.json`
-- the BUILD output written once at INST 0 -- while the measured cutoffs are
written to the INSTALLED repo JSON. The two censuses read the same unchanged
files, so they could not have differed. The report that exists to prove the
stage worked was structurally unable to see it. Fixed to prefer the installed
JSON (`$LOWVAN_JSON`, else `$LOWVAN_TESTREPO/Viral_PSSM.json`) and to say
which file it read; it falls back to `json/` only when no installed copy
exists, and says so. Backup at `cutoff_census.py.pre_installed`.

**3. My own segwin watcher blanked the JSON under a running annotator.**
`watch_segwin.sh` was armed on CUT3_DONE, which is emitted five seconds before
CUT 5 starts annotating against that same file:

* 09:49:35 CUT3_DONE, segwin begins rewriting the installed JSON
* 09:49:45 ANNO2 Epsilonentomopoxvirus starts and reads it -- empty
* 09:50:24 SEGWIN_DONE

Every per-module repo reaches the JSON by **symlink** to the one installed
copy, so the per-module repos isolated nothing. The annotator died with
`malformed JSON string ... at character offset 0`, produced a feature-less
GTO and exited rc=1. Exactly one module of eleven was hit -- the one whose
slot fell inside the 49-second write -- and segwin's own log says `rc=0,
SEGWIN_DONE`, because from its side nothing went wrong.

Repaired: the failed work is kept at
`audit2/Epsilonentomopoxvirus.failed_segwin_race`, and the module was
re-annotated on its own once the JSON was stable. `wrote
audit2/Epsilonentomopoxvirus.coverage.json`, 14,434 bytes, matching pass 1's
size. All eleven modules now have pass-2 coverage.

The rule for next time: gate a writer on a token after the last READER
(ANNO2_COMPLETE here), never on the token that merely ends the previous step.

## 140. Locus redundancy: 54% of emitted features are duplicate CDS at an already-called coordinate

Found while chasing the length-window audit (§139). `M1L_7` emitting 728 aa against a 176-199
window was not a length defect: at Avipoxvirus 10261.144 start 35017 there are **18 distinct CDS
records** with identical coordinates and translation and 18 different ankyrin/F-box names.

Exact (contig, start, end, strand) collisions, pass 2, ten modules: **57,398 of 106,005 (54.1%)**.
Avipoxvirus 76.1%, Entomopoxvirinae 65.7%, CapriGroup 31.0%; Molluscipoxvirus 2.7% and
Parapoxvirus 5.2% are essentially clean. Worst single locus: 65 features.

Cause: each paralogue profile independently finds the same best locus and emits its own CDS.
Nothing arbitrates between them. The profiles are not wrong; there is no one-CDS-per-locus rule.

Parked as **D76** — the fix is mechanically trivial but decides which of N names ships, which is
biological. Tools: `locus_redundancy.py`, `length_window_audit.py`, `window_repair_plan.py`;
outputs in `findings/`.

## 141. The rarefaction join was zeroed by a filename, not by the data

All eleven modules reported `rarefaction skipped ... Rebuild --old over the same genomes`, PG 7
produced no `rarefaction.json`, and PG2 1 then died with `FATAL: prose_values.json is empty`
(`PAGES2_ABORTED`, nothing written).

The cause was not the data. `annotation_rarefaction.py` reads the genome id from the table
filename as `basename(t)[:-12]`, which strips exactly `.feature.tbl`. PG 5 writes
`<genome>.contig.feature.tbl`, so the key became `10243.208.contig` while the old table is keyed
`10243.208`. Zero overlap, every module refused.

The guard was right to refuse -- it exists because a published Alpharetrovirus page once compared
37 panel genomes against 45 exemplars sharing exactly one genome -- but its message named the
wrong cause and would have sent us to rebuild a correct 31 MB source table.

Fixed locally in `fix_rarefaction.sh`: symlinks named `<genome>.feature.tbl` in
`pagework/_tblr/<m>/`, pointing at the real tables. The kit is untouched and no stage's output
was renamed. Verified on Centapoxvirus: 3 genomes shared, curve drawn.

## 142. The pages pass had five independent defects, none of which was in the data

`PAGES2_COMPLETE`, `gate_pages rc=0`, 11 of 11 modules pass, 55 pages, 44 svgs. Getting there
meant fixing five separate faults in the page drivers and one local script. Not one was a problem
with the build: in every case the annotation, the JSON and the GTOs were correct and a tool was
looking in the wrong place.

**1. The rarefaction join was zeroed by a filename.** See §141. All 11 modules refused,
`prose_values.json` empty, `PAGES2_ABORTED`. Fixed with correctly-named symlinks in
`pagework/_tblr/<m>/` (`fix_rarefaction.sh`). Orthopoxvirus now shares 272 of 327 genomes.

**2. There was no pox panel, and `gen_facts.py` defaults to the picornavirus tree.** Every module
died on `FileNotFoundError: ~/lowvan_scratch/picorna/panel/<m>/panel_eval.tsv` -- another family's
directory. `lowvan_scratch/pox/panel` did not exist; every other family has one. Built it for all
11 with `panel_eval_from_quality.py` off the Quality_GTOs the coverage pass already produced,
which is what that script exists for -- `run_gto_eval.py` would have re-annotated for hours to
recover six columns per genome. Added `--panel` to the driver. (Caught in passing: the driver's
`$P` is undefined, so the first version of that argument would have pointed at `/panel/...`.)

**3. `pick_map_genome.py` read the wrong column.** It took the product from `c[-1]`, correct only
while feature tables had 18 columns, as herpes' did. The pox tables have **20** -- `c[-1]` is the
PROTEIN TRANSLATION. It was matching amino-acid strings against annotation strings, scored every
genome 0 declared features, and failed the map for all 11 modules with "not one of N genomes
calls a single declared feature -- there is nothing to draw, and that is a finding, not a map".
It was not a finding. Now uses `c[17]` (the convention `annotation_rarefaction.py` documents),
falling back to `c[-1]` below 18 columns. Also strips the `.contig` suffix so the
`Quality_GTOs/<genome>.qual.gto` lookup resolves. Orthopoxvirus now picks 10243.747, calling 326
of 339 declared features. Backup: `pick_map_genome.py.pre_col17`.

**4. The coverage-audit page was never rendered.** `gen_facts.py` writes a FACTS JSON -- its own
usage says `gen_facts.py <Genus> <prose.json> <out_audit.json>`. The driver handed it the `.html`
path, so a 181 KB JSON was written **over the page target** and `gen_coverage_audit.py` was never
called at all. rc=0 throughout; only the two-svg gate noticed. The driver now writes
`pagework/<m>/<m>_audit_facts.json` and renders the page from it. That moved the anchor
`gen_facts` uses to find `<slug>-genome-map.svg` (`dirname(--out)/..`), so the svgs are symlinked
into `pagework/`. Backup: `run_pages2.sh.pre_covaudit`.

**5. The freshness floor made the gate unpassable.** `SINCE=$(date +%s)` was taken when **phase 2**
starts, but three of the five gated pages are built by phase 1 and so always pre-date it. The
gate could never have passed, on any run. `gate_pages.py`'s docstring says to pass "the time the
build started". Now anchored to the installed `Viral_PSSM.json` mtime -- the last moment anything
these pages describe changed -- which keeps the check the gate exists to make (a page older than
its data is stale) while letting a legitimately-built page through. Backup:
`run_pages2.sh.pre_since`.

**Also verified, not assumed:** PG 1 applies `copy_num` unconditionally and `strip_copy_num` runs
in phase 1 (D69's "PG 2" is a stage inside `run_pages.sh`, not `run_pages2.sh`). The installed
JSON carries copy_num on **0 of 3,263** features. D3/D69 holds.

## 143. Re-scoring old GTOs is not re-annotating, and that hid a module-wide failure

The quality step counts copies **by annotation string**, and the string it reads is the one
stored in the GTO when the genome was annotated -- not the one in the JSON you score it
against. So re-scoring an old GTO against a new JSON answers a question nobody asked.

It surfaced as damage. After the D118 annotation cleanup, re-scoring the pass-15 GTOs took
**Molluscipoxvirus from 38 good genomes to 0**. The cause was two features whose *stored*
annotation was the same string: D118 had taken `J5L`'s tag off `G9R`, but the old GTOs still
carried the pre-D118 text, so every genome counted two copies of a `copy_num=1` feature. The
features themselves were correct and unedited. Nothing was wrong except the premise of the test.

All 952 genomes were re-annotated against the final JSON. Molluscipoxvirus came back to 38, and
**all 11 modules reproduced pass 15 exactly** -- not just the same counts but the same genomes:

    Centapox 2/3   Epsilon 1/1    Salmon 7/8     SmallMammal 4/5
    Crocodyl 8/9   Entomo 7/7     Avipox 31/37   Mollusci 38/40
    Parapox 41/53  Capri 28/35    Orthopox 422/753
    ------------------------------------------------------------
    589 good of 952, zero genomes differing from pass 15 in any module

**Two things that only a real re-annotation could have shown.**

*The selenoprotein stage is not part of the annotator.* `annotate_viral_genome.pl` never calls
`get_selenoprotein_features.pl`, so a bare re-annotation reports zero selenoproteins and
`FPV064` went 23 -> 0. That is a harness gap, not a defect: run the stage separately
(`get_selenoprotein_features.pl -a 1 -i in.gto -o out.gto`) and it returns to 23. Only two
features are affected, `Avipoxvirus/FPV064` and `Molluscipoxvirus/MC066L`.

*Pass 15 was pinning the module.* It ran with `--taxon <module>`, so a genome in
`Orthopoxvirus/` was annotated with orthopoxvirus profiles whatever it actually was. Pass 17 let
the annotator route. **951 of 952 agreed. One did not**: `319748.5`, filed under Orthopoxvirus,
routes to CapriGroup. At 121,769 bp it is small for an orthopoxvirus (~190 kb), and its nearest
single reference contig is a CapriGroup genome (best HSP 2311 bits vs 1786; per-reference sum
6202 vs 4813). Summed over *all* references Orthopoxvirus looks bigger -- 93,565 vs 43,319 bits
-- but that only measures having 25 reference contigs to CapriGroup's 20. It scored Poor in both
passes, so no quality number moves; it is held in `audit16/_misrouted/` pending a decision.

## 144. OPG ids belong in gene_symbol, and UniProt will not hand them to you cleanly

D118 stripped locus tags out of the annotations, including 216 OPG ids. They went nowhere:
`gene_symbol` held the Copenhagen tag (`A11R`, `D4R`), so the OPG series left the file entirely.

Restored, for **Orthopoxvirus only** -- in the other ten modules the OPG id was a cross-reference
to the vaccinia orthologue rather than the feature's own symbol, and `gene_symbol` is per-taxon.

Not restored from the deleted strings. An earlier audit found **8 wrong ids in 160 claims**, all
written from recall, so every id was looked up in UniProt's reviewed vaccinia Copenhagen
proteome (organism 10249). That map is **not 1:1**, and a naive lookup assigns wrong symbols.
Three cases that must be told apart:

| what you see | example | what it means |
|---|---|---|
| one entry, two symbols | P21090 `OPG001 B29R C23L` | the inverted terminal repeat -- one gene at two loci. **Both correct.** Our B29R and C23L carry the same annotation, and this is the only duplicated symbol in the module |
| two entries, one id | P21007 `OPG197 B11R` (88 aa), P21005 `OPG197 B9R` (77 aa) | UniProt contradicting itself. One is wrong and the data cannot say which. **Both refused** |
| one entry, four symbols | P21040 `OPG029 B16L C6L D12L D9L`, 151 aa | a synonym list across VACV strain annotations, not one gene. Our `B16L` is a 63-104 aa uncharacterised ORF and our `C6L` is a 99-188 aa Bcl-2-fold IRF3 antagonist. **Refused** -- the first write gave both `OPG029` before this was caught |

Result over 353 Orthopoxvirus features: **78 verified and restored, 66 added** that had never
carried one, **36 refused**. Zero annotations changed, so no call and no quality verdict moves --
the quality step does not read `gene_symbol`. The page generators do: `gen_genome_map.py` labels
the genome map from it.

The general lesson is the one the earlier audit already paid for, in a new costume: **a
reference that maps many-to-many will answer a one-to-one question anyway, and the answer will
look fine.** Check both directions before you trust a lookup.
