# Jingmenvirus build notes — Jingmen tick virus and Alongshan virus

Started 18 Dec 2026. Kit clone: `~/lowvan_runtime/kit-jingmen` (at `95167284`).
Workdir: `~/lowvan_scratch/jingmen`. Runtime repo: `~/lowvan_runtime/VA_jingmen`.
Genomoviridae is running in `~/lowvan_scratch/genomo` / `kit-genomo` / `VA_genomo` —
nothing here touches those paths.

## §1 Intake

BV-BRC taxon **2982806 "Jingmenvirus group"** (under `unclassified Flaviviridae`).
9,393 genome RECORDS — this is a **4-segment taxon stored one record per segment**.

    Shuangao insect virus 7   6,701 (6,693 Deprecated)
    Jingmen tick virus        1,157
    Alongshan virus             783
    Yanggou tick virus          225
    Guaico Culex virus          171
    Jingmenvirus sp.            101
    ... 18 more species, <=85 each

Dump built here rather than with `query_PATRIC_bob.pl`: `fetch_bvbrc.py` on
`genome_feature` keyed by `genome_id`. 13,851 protein features, **1,884 unique
sequences**. `check_dump.py` PASSes. Two md5s (two partial NS5 fragments of
JMTV) have no row in `feature_sequence` and were dropped from `id_md5`.

`id_name_gs` column 4 (the "genus" column the engine reads) carries the
**species**, because BV-BRC assigns no genus anywhere in this group.

### A kit defect found at intake — `fetch_bvbrc.py` resume is keyed on the wrong column

`--out` is scanned for keys already present using **the first column of the
output file**, but the key being fetched is `--key`. With
`--key genome_id --fields patric_id,...` the first column is `patric_id`, so
every genome_id reads as "not present", the whole fetch repeats and the output
file **doubles** with no error. Caught by `wc -l` returning exactly 2x the
reported row count. Fix: resume must look up the column of `fields` whose name
equals `--key`, and refuse when `--key` is not in `--fields`.

## §2 Genome organisation — this is what decides the modules

One record per segment; four segments, all plus-sense, ~2.6–3.1 kb each,
~11.4 kb merged.

    JMTV   NC_024113  3114 nt   NSP2   914 aa  (NS5-like: MTase + RdRp)
           NC_024114  2824 nt   NSP1   808 aa  (NS3-like: protease + helicase)
           NC_024112  2847 nt   VP1    754 aa  ONE ORF, frame 3 (174..2438)
                                nuORF  106 aa  frame 2 (167..487) — NOT ANNOTATED
           NC_024111  2794 nt   VP2    254 aa  frame 2 (146..910)
                                VP3    538 aa  frame 1 (880..2496), 31 nt overlap

    ALSV   PV183293   2985 nt   NSP2   914 aa
           PV183292   2768 nt   NSP1   810 aa
           PV183291   2762 nt   VP1a   498 aa  frame 2 (143..1639)
                                VP1b   335 aa  frame 1 (1393..2400), 246 nt overlap
                                nuORF  132 aa  frame 1 (160..558)
           PV183290   2704 nt   VP2    252 aa  frame 1 (106..864)
                                VP3    484 aa  frame 2 (996..2450), 131 nt GAP

**Two modules, and the data says so, not the request.** JMTV's segment 2 is a
single 754 aa VP1 ORF; ALSV's is two ORFs, VP1a (498) + VP1b (335), in
different frames. JMTV's VP2/VP3 overlap by 31 nt in different frames; ALSV's
are separated by a 131 nt intergenic gap. The protein SET and the ORF layout
both differ, which is the partitioning rule.

Measured identity to the ALSV clade (best blastp, canonical references):

    protein   ALSV vs Baishan / Takachi / Yanggou      ALSV vs JMTV
    NSP1            86% / 84% / 83%                    27–30%
    NSP2            86% / 84% / 80%                    (NSP2 n/a, see below)
    VP2             83% / 85% / —                      76%
    VP3             82% / 78% / 72%                    63%
    nuORF           —   / —   / 69%                    66%

Baishan forest tick virus, Takachi virus and Yanggou tick virus all carry the
**ALSV layout** (VP1a + VP1b + nuORF). Guaico Culex virus has a different one
again (VP1-3 / VP1 / VP2 / VP4 / VP5-6 / VP5). See DECISIONS_FOR_JIM.md §1.

## §3 The nuORF is real and is MISSING from the deposits

A conserved, Met-started, stop-terminated ORF overlapping the 5' end of
VP1/VP1a **in a different frame**:

    NC_024112 (JMTV RefSeq)   167..487   106 aa   MANDTIATTINNAAEKIQAVVQKLLGG...
    NC_034225 (MGTV RefSeq)    44..364   106 aa   MANDTIANTINNAAEKVQAVVQRLLGG...
    PV183291  (ALSV)          160..558   132 aa   MASQTISDTINNAANQVQNLLRRLMGS...

63.8% identity JMTV↔ALSV over 105 residues; hydrophobic, looks membrane-bound.
**Neither JMTV RefSeq record annotates it.** ALSV has 36 deposits
(`hypothetical protein` x29 at 132 aa, `putative nuORF protein` x6); JMTV has
**one**. This is the §2b case exactly — a real protein invisible to the dump —
and it will be built for JMTV by extraction (`extract_by_ref.py`).

## §4 NSP1 is the POLYMERASE and NSP2 is the HELICASE

I had this backwards for the first two hours of the build and wrote a section
claiming the submitters had inverted it. They have not; the flavivirus analogy
misled me. `NC_034222` (Mogiana tick virus segment 1) carries
`/note="NSP1" /product="putative NS5-like protein"` and `NC_034223` carries
`/note="NSP2" /product="putative NS3-like protein"`.

Cross-tabulating every annotation string against best-blastp to the reference
proteins, the deposits agree with that completely:

    string in the JMTV dump          actually is                  deposits
    "NS5-like protein"               NSP1 = MTase + RdRp              189
    "NSP1" / "NSP1 protein"          NSP1 = MTase + RdRp               26
    "NS1"                            NSP1 = MTase + RdRp               31
    "nonstructural polyprotein 1"    NSP1 = MTase + RdRp                3
    "NS3-like protein"               NSP2 = protease + helicase       223
    "NSP2"                           NSP2 = protease + helicase         9

So one consistent scheme, and the rules are written on it. The length windows
(NSP1 800-1000, NSP2 700-900) are the backstop if a future deposit disagrees.

**The lesson is the general one.** A number in an annotation string is a claim
about somebody's numbering, and the only thing that settles which protein it
names is homology to a reference whose identity is independently known. I
resolved it the right way (blastp against the RefSeq proteins) and then
labelled the result from habit instead of from the RefSeq `/note`.

## §5 Misfiled genomes inside the "Jingmen tick virus" species bin

13 BV-BRC genomes labelled *Jingmen tick virus* carry ALSV-clade proteins.
`JMTV/I.ricinus/France` (MN095519-22) is 94–99.6% identical to ALSV across all
four segments — it is Alongshan virus. `Jingmen tick virus 018`
(MT747997-MT748000, segments 3.3–3.7 kb, NS5 1034 aa at 33.8% to ALSV) is
neither JMTV nor ALSV. Full list in `misfiled_jmtv.tsv`.

## §6 Rep-contig budget (step 6c), merged whole genomes

`repcontig_budget.py --merge-by-name --min-len 9000 --budget 25`:

    Jingmen tick virus   186 merged genomes,  4 clusters at 70% id   25 refs -> 100.0%  SHIP
    Alongshan virus      122 merged genomes,  1 cluster  at 70% id   25 refs -> 100.0%  SHIP

Co-deposition is good: 181 of 439 JMTV genome names and 120 of 303 ALSV names
carry four or more long (>=2000 nt) segments, so whole-genome reference files
are achievable (cf. Picobirnaviridae, where only 1.7% were co-deposited).

## §7 Literature: what this group does and does not do

Surveyed 18 Dec 2026 against PubMed, GenBank and the ICTV Master Species List.
Every PMID below was read from its PubMed record.

### Taxonomy (ICTV MSL41, ratified February 2026; PMID 43109559)

*Flaviviridae* was reorganised into three families. Genus **`Jingmenvirus`**
was created, with one ratified species, **`Jingmenvirus rhipicephali`** = JMTV.
Genus `Guaicovirus` holds `Guaicovirus culicis` = Guaico Culex virus. There is
**no genus "Orthojingmenvirus"**. **Alongshan virus is not assigned to any
ratified species** — it sits in the genus without one, which is why this module
is named for the virus and not for a binomial.

Species demarcation (PMID 42101460) needs all four segments and <76/75/76/75.5%
nucleotide, <88/84/89/89% amino acid per segment. By those criteria *Mogiana
tick virus*, *Kindia tick virus*, *Amblyomma virus*, *Sichuan tick virus*,
*Guangxi tick virus* and *Manych virus* are all **the same species as JMTV**.

### Mature peptides: none exist, and this is a ceiling not an omission

Across 2,308 GenBank records for JMTV + ALSV + Yanggou + Kindia + GCXV,
**zero** carry `mat_peptide`, **zero** `sig_peptide`, **zero** `proprotein`.
Segments 1 and 3 are monocistronic; NSP1 and NSP2 are each one chain that is
never cleaved. Jingmenviruses *segmented* the flavivirus polyprotein instead of
processing one, so the single best-known Flaviviridae mature-peptide event —
furin cleavage of prM — has no counterpart, there being no prM homologue.

The protease is real (Asp-His-Ser triad, PMID 36299728) but **no substrate and
no cleavage site has ever been reported for it**. The residue ranges that do
exist are crystallography constructs and must not be mistaken for cut sites:
ALSV helicase 322–810 (PMID 32431821 — and that paper's word "cleaved" refers
to SUMO-tag removal during purification, which it calls an artefact), JMTV RdRp
308–915 (PMID 38296832), RdRp domain 294–914 (PMID 42904039), ALSV MTase
(PMID 37831643).

Signal peptides on the glycoproteins are **predicted only**, published as a
26–42 aa *range* with no per-virus coordinate (PMID 32120884), and PMID 32224888
reports failing to find one in VP1a or VP2 at all. SignalP is installed on this
machine and was not the constraint; the constraint is that there is nothing to
check a prediction against. **No `_SP` and no `_MAT` feature is declared.**

### Splicing, editing, readthrough, selenocysteine: all absent

    PubMed  jingmenvirus/JMTV/ALSV AND (splicing|RNA editing|readthrough)   0 records
    PubMed  selenocysteine AND (jingmenvirus|JMTV|ALSV)                     0 records
    PubMed  SECIS AND (flavivirus|Flaviviridae)                             0 records
    GenBank JMTV+ALSV+YGTV AND transl_except                                0 records
    GenBank JMTV+ALSV+YGTV AND exception                                    0 records
    GenBank no spliced CDS on any record

These are cytoplasmic, capped, polyadenylated plus-strand RNA viruses with
mono- or bicistronic segments. There is no nuclear phase, so splicing is not
expected and none is reported. The twelve `selenoprotein AND Flaviviridae`
hits are all host glutathione-peroxidase / oxidative-stress papers; the three
that propose a viral selenoprotein (PMIDs 10535520, 10554520, 15530818) are
1999–2004, purely computational, concern HCV and JEV, and were never
substantiated. **No splice, transcript-edit-by-insertion, readthrough or
selenoprotein feature is declared on those grounds.**

### What IS non-collinear: two -1 ribosomal frameshifts

PMID 40297511 (*Virus Evol* 2025), verbatim: *"in JMTV, Alongshan virus and
Wuhan cricket virus between ORFs coding for VP2 and VP3; in ALSV between ORFs
coding for VP1a and VP1b"*, with heptamers *"segment 2 VP1a-b AAAAAAC; segment
4 VP2-3 GGUUUUU or AAAUUUU"*. PMID 32224888 gives the registers: `G GTT TTT`
for VP2/VP3 and `A AAA AAC` for VP1a/VP1b.

    virus / accession          heptamer   position   fusion CDS                    product
    JMTV  NC_024111  seg 4     GGTTTTT    898-904    join(146..904,904..2496)      783 aa
    MGTV  NC_034224  seg 4     GGTTTTT    883-889    join(131..889,889..2481)      783 aa  <- GenBank's own
    ALSV  MH158418   seg 4     GGTTTTT    849-855    join(103..855,855..2447)      781 aa
    ALSV  MH158416   seg 2     AAAAAAC   1431-1437   join(211..1437,1437..2417)    735 aa

The MGTV row is the validation: the rule reproduces an annotation GenBank
already carries with `/ribosomal_slippage`. Confirmed here independently by the
step-6b test — the deposited 783 aa MGTV product returns two tblastn HSPs
against its own genome, residues 1–279 in frame 2 and 253–783 in frame 1.

**Only the GCXV homologue has experimental support** (mass spectrometry,
PMID 27569558). The JMTV and ALSV frameshifts are strong predictions from three
groups plus the stop-free-fusion test, and the audit says so.

Only **3 of 1,155** JMTV records and **0 of 775** ALSV records carry
`/ribosomal_slippage`, so these products are almost entirely absent from the
dump — the same shape of gap as the nuORF.

### nuORF = VP4, reached by leaky scanning

PMID 40297511: *"the first AUG in the segment corresponds to the methionine
START of the first ORF to be translated (nuORF for tick-associated
jingmenviruses), while the second AUG corresponds to the methionine START of
the second ORF (VP1 or VP1a)"*. Measured here: NC_024112 has ATGs at **167**
(nuORF) and **174** (VP1), 7 nt apart in different frames. Predicted N-terminal
signal sequence plus three transmembrane regions (PMID 32224888). Expression
has never been demonstrated for any tick-clade jingmenvirus, and GCXV virion
mass spectrometry found no peptides from the equivalent ORF — so if it is made
it is not structural. The annotation hedges accordingly.

### Deposits that must not be trained on (PMID 42101460)

Endogenous viral elements — tick genomic DNA, not virus — and mislabelled
records. 20 records of the two modules' bins were removed at intake; see
`EXCLUDED_AT_INTAKE.tsv`. The EVE list is MT822179, MT822180, OQ162438,
ON933885–ON933950, MZ676705, OR114850–OR114911, OQ716542, OP863304,
OP244356, OP244397–402, OP244412–14, PQ043852. MG880118/MG880119 are labelled
JMTV and are Yanggou tick virus. MN095519–22 and MH678646–48 are labelled JMTV
and are Alongshan virus — the homology pass had already moved all five of those
genome names before the paper was read, which is the independent check.

---

## 9. Two kit defects found in this build

### 9.1 `fetch_bvbrc.py` resume keys on the wrong column

With `--key genome_id --fields patric_id,...` the resume scan reads **column 0**
of the existing output — which is `patric_id` — and compares it to the
`genome_id` keys it is resuming. Nothing ever matches, so the whole fetch
repeats and the output file **silently doubles**. Found because `wc -l` returned
83,538 rows for a reported 41,769. Repaired locally with `sort -u`; the kit is
not patched and this needs fixing upstream.

### 9.2 `rescue_unassigned.py` does not re-apply the ambiguity gate

`collection_engine.py` drops any member carrying more than `AMB_MAX=2`
non-standard residues, because a profile built from those models the N gap and
not the protein. `rescue_unassigned.py` adopts members by homology **without
that gate**, so the gate's verdict is true only of the collections as the engine
left them.

Measured here on 18 Dec 2026, by re-running `build_collections.py` alone into a
scratch directory: the engine wrote **AlongshanVirus VP1A with 71 members and 0
ambiguous**; after the rescue the shipped file held **98 members, 25 of them
ambiguous, one carrying 16 X**. `install_module.py` reports the count but does
not refuse, so the module would have shipped profiles trained on ambiguity and
nothing would have failed.

`filter_ambiguous.py` in this workdir re-applies the gate after every rescue and
writes `collections/AMBIGUOUS_POST_RESCUE.tsv`. It removed 9 members from
JingmenTickVirus and 38 from AlongshanVirus. Both modules were re-audited and
rebuilt afterwards.

What remains is within the documented tolerance: 30 JingmenTickVirus and 56
AlongshanVirus members carry **one or two** ambiguous residues, which is what
`AMB_MAX=2` permits. `install_module.py` counts every one of them, so its
warning is stricter than the gate and is expected here.

## 10. Rep contigs: segments assigned by homology, not by name

`merge_segments.py` groups on the genome name and gates on a segment count, so
it cannot tell two copies of one segment from two different segments: a name
carrying S1 twice and no S4 passes a count of four and ships a genome that does
not exist. `merge_genomes.py` in this workdir assigns every contig to S1–S4 by
its best tblastn hit to the four canonical segment markers first, and merges a
name group only when it holds exactly one contig of each of the four.

Result: 171 whole JingmenTickVirus genomes from 208 name groups (7 groups held
two copies of one segment and were refused), and 120 AlongshanVirus genomes from
173 groups (2 refused).

Budget at 25 references, measured by `build_rep_contigs.py` itself:

| module | clusters at 70% | references | coverage |
|---|---|---|---|
| JingmenTickVirus | 29 | 25 | 167/171 = **97.7%** |
| AlongshanVirus | 10 | 10 | 120/120 = **100.0%** |

`AlongshanVirus.7.dna` is `MN095531`, whose deposited genome name says *Jingmen
tick virus*. It is one of the eleven genome names the homology pass moved to
Alongshan virus before the literature was read, and PMID 42101460 names the same
records independently. The reference is correct; its name is not.

## 11. Transcript editing: three frameshift products, all self-validated

`build_transcript_edit_refs.py` scans candidate insertion points and keeps only
one whose translation reproduces a protein the genome itself deposits, so a
genome that cannot reproduce its own protein donates no reference. Every
reference in all three sets was additionally required to carry the duplicated
base **inside the slippery heptamer** (`--heptamer`).

| module | feature | heptamer | references | protein length |
|---|---|---|---|---|
| JingmenTickVirus | VP23 | `G_GTT_TTT` | 145 | 783 aa, range 783–783 |
| AlongshanVirus | VP23 | `G_GTT_TTT` | 100 | 781 aa, range 781–781 |
| AlongshanVirus | VP1AB | `A_AAA_AAC` | 75 | 735 aa, range 735–735 |

Each set reports **100% of its references with the slip site confirmed at the
insertion**, and each converges on a single product length across every donor
genome. The VP1AB heptamer matters most: PMID 32224888 names the heptamer class
but not the ALSV nucleotide, so this is the first measurement of it, confirmed
independently on 75 genomes.

**Evidence class, stated plainly.** Duplicating the slipped base gives the
tandem-slippage product. That junction was shown by mass spectrometry for
SARS-CoV (PMID 15680415), and among jingmen-group viruses only the GCXV
homologue of VP2-3 has been confirmed by mass spectrometry (PMID 27569558). No
JMTV or ALSV frameshift product has ever been sequenced. So VP23 in both modules
is an inference from a shared heptamer and a shared mechanism, and VP1AB rests
on the general tandem-slippage rule alone — `A_AAA_AAC` is the Serpentovirinae
form, not a heptamer anyone has sequenced a product from. The pages say so.

Submitters are nearly silent on this: 3 of 1,155 JMTV records and 0 of 775 ALSV
records carry `/ribosomal_slippage`. That is a deposition convention, not
evidence against the product.

## 12. Mature peptides, splicing and selenoproteins: declared absent, and why

The build was asked to capture cleavage products, splice variants, transcript
edits and selenoproteins. Three of those four are absent from this group, and
the absence is a measurement rather than an assumption:

- **No mature peptides.** 0 of 2,308 GenBank records in the Jingmenvirus group
  carry `mat_peptide`, `sig_peptide` or `proprotein`. Both replicase segments
  are monocistronic; there is no polyprotein, no prM and no furin site. The
  published residue ranges that look like boundaries — ALSV helicase 322–810
  (PMID 32431821), JMTV RdRp 308–915 (PMID 38296832) and 294–914 (PMID
  42904039) — are **crystallography constructs**, not cut sites. Signal peptides
  on VP1/VP1a are predicted only as a 26–42 aa range (PMID 32120884) and PMID
  32224888 disputes that a cleaved peptide exists, so no `_SP` or `_MAT` product
  is declared. The source never annotated one and this build does not invent
  one.
- **No splicing.** These are cytoplasmic positive-sense RNA viruses with no
  nuclear phase. No spliced CDS is deposited anywhere in the group, no
  `exception` or `ribosomal_slippage`-adjacent splice qualifier appears, and a
  PubMed search returns nothing. `check_literature_gaps.py` probes for it
  explicitly and returns ABSENT in both modules.
- **No selenoproteins.** No selenoprotein has been reported in any jingmenvirus.
  The three Flaviviridae selenoprotein papers (PMID 10535520, 10554520,
  15530818) are 1999–2004 computational predictions about HCV and JEV and were
  never substantiated. ABSENT in both modules.

The fourth — transcript editing — is present three times over, and is §11.

## 13. Circular segments and feature wrapping: not applicable

`annotate/fold_circular_features.pl` and the `annotate/tests/wrap_and_chain/`
regression were installed into the runtime repo by `install_module.py` (the
checkout had no copy, so the pipeline had been running without that stage). They
do nothing here: all eight segments across the two modules are **linear**
positive-sense RNA, `segments.json` declares `replicon_geometry: linear` on every
one, and no feature in either module wraps an origin. The stage is installed and
inert, which is the correct outcome, not an untested one.

## 14. Literature probe verdicts

Written per module as `probes.json` and scored by `check_literature_gaps.py`;
the full tables are in each module's `LITERATURE_GAPS.md`.

JingmenTickVirus: NSP1, NSP2, VP1, VP2 and VP3 PRESENT; nuORF BELOW_FLOOR (one
deposit — the collection is built by extraction, not from deposits); VP2-3
RECOGNISED (bound to NOT_MODELLED, which is the deliberate call for a feature
declared `special: transcript_edit`); selenoprotein and spliced product ABSENT.

AlongshanVirus: NSP1, NSP2, VP1a, VP1b, VP2, VP3 and nuORF PRESENT; VP2-3,
VP1a-b, mature peptide, selenoprotein and spliced product ABSENT. The two
frameshift fusions are ABSENT **in the deposited vocabulary** and present in the
module: no ALSV record annotates either product, and both are built from the
genomes themselves. That is the Betaretrovirus Rem case — the answer to ABSENT
was to go and get the sequences, and the probe will report ABSENT forever.

## 15. Every CDS starts at Met: what it took, and what it cost

The first taxon-wide run called 324 features across 47 exemplars and **35 of them
did not begin with a methionine** — 10 of 13 VP1b, 8 of 33 VP1, 6 of 41 Membrane
protein. One VP1b call was 377 aa beginning at proline. A PSSM scores homology,
not a start codon, so a profile built on a long-form initiator will happily open
its HSP in the middle of a short-form protein and the emitted "CDS" is then a
fragment wearing a full protein's name.

`require_met_start: 1` was set on **every CDS in both modules**. It is a veto,
not a repair: the annotator takes the single best-scoring profile for a feature
in a genome, and if that profile's hit does not begin at ATG the hit is dropped
and **no other profile is tried**. Four features whose members start at two
different in-frame ATGs therefore had to be handled one at a time.

| feature | two initiators | what shipped | panel |
|---|---|---|---|
| JMTV VP1 | 754 / 741 aa | two profiles, merged | 36/38 |
| JMTV VP3 | 538 / 501 aa | three profiles, merged | 28/38 |
| ALSV VP1a | 498 / 481 aa | **one** collection, 481-form only | 22/22 |
| ALSV VP1b | 335 / 266 aa | **one** profile, 266-form only | 22/22 |

**ALSV VP1a: the split made it worse, and the split was reverted.** Built as
`VP1A_L` + `VP1A_S` and merged, the 498-form profile outscored the 481-form on
481-form genomes — it has 17 more columns and they all align — opened its HSP
upstream of the short form's own initiator, and was vetoed. The feature fell
from 100% of the panel to **22.7%**. The 59 members that begin at the first Met
are now the whole collection; the 25 × 498 aa members sit in
`VP1A.outliers.fasta` as the record.

**ALSV VP1b: only the short initiator is modelled, and the cost is stated.**
104 genomes deposit 266 aa beginning `MATPLSSAIPPA`; 53 deposit 335 aa beginning
`MAGVQCDKKRHQ`, 69 codons upstream in the same frame. No genome deposits both,
and in a 266-form genome the upstream position is **not an ATG at all** —
verified on `2269360.129`, which reads `...WGFVVGVQCDKK...` where the long form
reads `MAGVQCDKK`. With both profiles shipped, VP1b was called on **56 of 318**
complete genomes. With the short profile alone it is called on **22 of 22**
panel genomes and **143 of 146** ALSV genomes taxon-wide, every call Met-started
at 266 aa. The cost: on the 53 long-initiator genomes the call is 69 residues
short of that genome's own deposit. Every residue emitted is in frame and real;
nothing spurious is added, which is the trade this project takes.
`VP1B_L` stays in `collections/` as the build record.

### The transcript-edit stage could still emit a headless CDS

With `require_met_start` in force on every PSSM feature, two panel calls were
still headless — both `Capsid-membrane transframe fusion protein`, 779 aa
instead of 783, beginning `TALLLATL`, on JMTV genomes `1491393.253` and
`.254`. Neither is a caller error: contigs `MK174238` and `MK174239` **begin
inside the VP2 ORF**, the call starts at contig base 1, and VP2 itself is not
called in either genome. The protein is real; it is not the protein.

`require_met_start` is a PSSM-stage flag and transcript-edit features have no
PSSM, so nothing screened them. `annotate/get_transcript_edited_features.pl`
already screens the corrected product for ambiguous residues and for an internal
stop, and demotes a region that fails to `partial_cds` /
`Uncorrected <product> encoding region`. A third screen was added beside those
two:

```perl
if ($ft eq 'CDS' && $aa_body !~ /^M/i)
{
    $n_nomet++;
    $first_reason ||= "gap-filled sequence translates without an initiator Met";
    next CANDIDATE;
}
```

`mat_peptide` is exempt — a cleavage product has no initiator. The failure
counter is reported in the existing demotion message. This is a **kit change**,
committed to `annotate/get_transcript_edited_features.pl`, not a local patch.

## 16. Cutoffs measured from the annotator's own trace

`gen_module_json.py` writes a floor, not a threshold, and both modules shipped
their first panel with every CDS at **60 bits** (NUORF at 30) — which is the
floor, unchanged. The SKILL rule is to set each feature's cutoff to **half the
lowest score among its genuine panel calls**, capped at 500, and to leave alone
any feature with fewer than five panel calls.

The scores are not in the GTO. They are printed to stderr by
`annotate_by_viral_pssm.pl` (`Choosing <profile> <bits>`), so the whole 60-genome
panel was re-annotated with the base annotator straight onto the merged contig
FASTAs, keeping stderr:

```
annotate_by_viral_pssm.pl -i merge/Contigs.<M>/<gid>.fna -j <repo>/Viral_PSSM.json \
   -c <repo>/Viral-Rep-Contigs -pssm <repo>/Viral-PSSMs -threads 1 -no -tbl
```

Three wrong invocations preceded the right one, and each is worth recording:
`annotate_by_viral_pssm.pl` takes FASTA, not a GTO; the flag is `-t`, not
`-threads`, on the `-GTO` wrapper; and the `-GTO` wrapper's `-d` dumps its own
argument list, not the child annotator's trace. Only the base script on a FASTA
prints the per-hit scores.

| | feature | n | lowest panel score | was | now |
|---|---|---|---|---|---|
| JMTV | NSP1 | 38 | 1479.9 | 60 | **500** (capped) |
| JMTV | NSP2 | 38 | 989.6 | 60 | **495** |
| JMTV | VP1 | 38 | 1053.9 | 60 | **500** (capped) |
| JMTV | VP2 | 38 | 441.4 | 60 | **221** |
| JMTV | VP3 | 38 | 770.8 | 60 | **385** |
| JMTV | NUORF | 37 | 146.7 | 30 | **73** |
| ALSV | NSP1 | 21 | 1727.6 | 60 | **500** (capped) |
| ALSV | NSP2 | 22 | 1522.3 | 60 | **500** (capped) |
| ALSV | VP1a | 22 | 770.8 | 60 | **385** |
| ALSV | VP1b | 22 | 506.9 | 60 | **253** |
| ALSV | VP2 | 22 | 451.4 | 60 | **226** |
| ALSV | VP3 | 22 | 577.8 | 60 | **289** |

The counts are of `Choosing` events, which the annotator prints **before**
`require_met_start` and the length window can veto the hit. A rejected hit's
score is therefore inside the minimum, which makes the floor conservative in
the only direction that is safe: a cutoff below the lowest hit the annotator
ever chose cannot delete a call it would otherwise have made.

`measure_cutoff_from_trace.py` was not used: it hard-codes
`JSON_PATH = ~/lowvan_scratch/VA_herpes/Viral_PSSM.json`, so it reads another
family's module block whatever module you name on the command line. Reported
below with the other kit defects.

**The three JSONs were patched in place, never regenerated.** Regenerating
would have reset `replicon_geometry` to linear-by-default and dropped
`copy_num`, which was applied from a measurement two stages earlier.

## 17. Transcript-edit reference coverage is the limit on VP1AB

`VP1AB` is corrected on **7 of 21** AlongshanVirus panel genomes that carry the
region; the other 14 degrade to `Uncorrected envelope glycoprotein transframe
fusion protein encoding region`. The reason is in the annotator's own message:

```
VP1AB: none of 75 matching reference(s) produced a clean product
       (67 below the gates, 0 internal stop, 5 ambiguous, 3 mixed-direction,
        0 no initiator Met); demoting to partial_cds
```

**below the gates**, not a failed translation: the correction gate is 95%
identity at `-word_size 28`, and no donor in the set sits within 5% of those
genomes. The donor pool was tested for a thin-input defect and is not one.
`prep_te_inputs.py` drew the component proteins from the *curated*
collections — which deliberately exclude the 498 aa VP1a form
(`VP1A.outliers.fasta`) and the 335 aa VP1b form (`VP1B_L`). Rebuilt from the
**deposits** instead (`prep_te_inputs2.py`: 136 VP1a and 125 VP1b deposits,
124 genomes carrying both), the builder produced **74** references against the
75 already shipped. The pool is not thin; the population is divergent.

The set was not grown from this module's own VP1a/VP1b calls. That would have
added references for exactly the genomes being measured and turned the panel
number into self-agreement. The number stands as measured.

ALSV VP23 (100 refs) is corrected on 17 of 21, and JMTV VP23 (145 refs) on 17
of 37 — same mechanism, same reading. `partial_cds` with an `Uncorrected ...`
annotation is the kit's designed answer to "the region is located and no
reference can be trusted across the frame jump", and it is what both modules
ship where the reference set does not reach.

## 18. JMTV VP3 is called on 73.7% of the panel, and every miss is right

`Membrane protein` is the lowest PSSM call rate in either module: **28 of 38**
JingmenTickVirus panel genomes. All ten misses were traced to the nucleotide.

```
genome        contig      VP3 HSP start   codon there   in-frame upstream
1491393.314   MH155893      863           GTG -> V      ...RVGRQEGL*N
1491393.329   MH155908      874           CGA -> R      ...G*ERL*NV*S
1491393.578   ON186520      872           CTA -> L      ...*KRL*NM*SE
1491393.579   ON186521      872           CTA -> L      ...*ERL*NM*SE
1491393.580   ON186524      872           CTA -> L      ...*ERL*NM*SE
1491393.581   ON186523      872           CTA -> L      ...*ERL*NM*SE
1491393.582   ON186526      872           CTA -> L      ...*ERL*NM*SE
1491393.583   ON186525      872           CTA -> L      ...*ERL*NM*SE
1491393.584   ON186522      872           CTA -> L      ...*ERL*NM*SE
1172985.129   (BK082905-8)  --            every profile scores stop-free 0
```

In **every** case the profile finds the locus cleanly — 770 to 1073 bits — and
`require_met_start` then vetoes it, because the codon at the initiator is not
ATG and the nearest in-frame ATG upstream is behind a stop. The tenth,
`JMTV_SRR6912096`, deposits `undefined gap` five times and every VP3 profile
scores **stop-free 0**: the locus is there and it is interrupted.

**Seven of the ten submitters say so themselves.** The deposits for
`1491393.599`–`.605` — Jingmen tick virus MT290, MT293, MT297, MT299, MT304,
MT308 and MT328 — carry the product string

    nonfunctional VP3 due to mutation

and those seven are exactly the seven `ON1865xx` panel genomes above. The other
two, `JTMV_1` and `JTMV_100`, deposit a protein they call `membrane protein`
that is **254 aa beginning `MPNTRTALLLVTLAGLALGG`** — the capsid, not the
membrane protein. No genuine VP3 is deposited for either.

So the honest reading of 73.7% is that the module declines to call VP3 on
**ten genomes that do not have one**, and calls it on every panel genome that
does. This is also the clearest argument for `require_met_start`: without it,
all ten would have shipped a confident 530-residue "Membrane protein" starting
at valine, leucine or arginine.

### 16a. The panel was the wrong sample: cutoffs re-measured over all 318 genomes

Applying half-the-lowest-panel-score cost **two calls on one genome**:
`2982807.223`, *Jingmenvirus sp.* MTG, lost `Capsid protein` and
`Membrane protein`. At the old floors those hits score 198.7 and 100.5 bits
against panel minima of 451.4 and 577.8 — MTG is the most divergent genome
routing to AlongshanVirus, and the 60-genome panel does not contain it.

A 60-genome panel is a sample; the taxon is 318 genomes and every one of them
was already being annotated. So the floor was re-measured there, over
`Choosing` events that **produced an emitted feature** rather than over every
hit the annotator considered:

| | feature | calls | lowest kept score | at genome | cutoff |
|---|---|---|---|---|---|
| JMTV | NSP1 | 166 | 1435.2 | `2824649.7` | **500** |
| JMTV | NSP2 | 165 | 1129.8 | `2824649.7` | **500** |
| JMTV | NUORF | 158 | 115.5 | `2824649.7` | **57** |
| JMTV | VP1 | 167 | 656.8 | `2824649.7` | **328** |
| JMTV | VP2 | 167 | 441.4 | `1172985.129` | **220** |
| JMTV | VP3 | 155 | 968.4 | `1172985.173` | **484** |
| ALSV | NSP1 | 141 | 888.6 | `2982807.223` | **444** |
| ALSV | NSP2 | 140 | 1392.5 | `2560020.142` | **500** |
| ALSV | NUORF | 142 | 156.4 | `2560020.122` | **78** |
| ALSV | VP1A | 136 | 496.9 | `1491393.218` | **248** |
| ALSV | VP1B | 143 | 382.9 | `2560020.181` | **191** |
| ALSV | VP2 | 144 | 198.7 | `2982807.223` | **99** |
| ALSV | VP3 | 144 | 100.5 | `2982807.223` | **50** |

Three genomes set most of the floors: `2982807.223` (*Jingmenvirus sp.* MTG),
`2824649.7` and `2560020.x` — the divergent species the module covers but is
not named for. JMTV VP3 moves the other way, **385 to 484**, because the lowest
panel score for it (770.8) belonged to a hit `require_met_start` later vetoed;
no VP3 call that survived to a feature table scores below 968.4 anywhere in the
taxon.

ALSV VP3 lands at **50 bits**, below the generated floor of 60. That is what the
measurement says: MTG's genuine membrane protein scores 100.5. A cutoff is only
worth raising when something is competing for the locus, and the routing screen
found no module outside these two producing even an E<1e-5 hit on any of the
8,826 contigs.

## 19. A merged feature has no collection file, and the registry read the outliers

`collect_registry.py` reads a feature's collection as `<KEY>.fasta` plus
`<KEY>.outliers.fasta`, and takes its in-range self-recall from `<KEY>.fasta`
alone. A feature built by `merge_feature_profiles.py` has **no `<KEY>.fasta`**:
its members live in `<KEY>_L.fasta` and `<KEY>_S.fasta`. So for the three merged
features here the registry silently scored the **outliers** — the sequences
curation threw out — and called that the module's self-recall:

| | reported before | what it was reading | after |
|---|---|---|---|
| JMTV VP1 | n=36, called=31, in-range `None` | `VP1.outliers.fasta` | n=153, called=148, **117/117** |
| JMTV VP3 | n=27, called=13, in-range `None` | `VP3.outliers.fasta` | n=131, called=117, **104/104** |
| ALSV VP1b | n=12, **called=0**, in-range `None` | `VP1B.outliers.fasta` | n=42, called=30, **30/30** |

`called=0` on a feature that calls on 143 of 146 genomes taxon-wide is the tell,
and `in-range None` is the symptom to look for: it means `<KEY>.fasta` does not
exist, not that the feature has no window.

Fixed here by writing `<KEY>.fasta` as the concatenation of the sources
`MERGED_FROM` already names, which is what the file would have held had the
feature not been split. **Every feature in both modules now self-recalls
100% in range** at the measured cutoffs:

```
JingmenTickVirus  NSP1 135/135  NSP2 131/131  NUORF 46/46
                  VP1  117/117  VP2   89/89   VP3  104/104
AlongshanVirus    NSP1  82/82   NSP2  58/58   NUORF 32/32
                  VP1a  59/59   VP1b  30/30   VP2   29/29   VP3 45/45
```

The proper fix belongs in the kit: `collect_registry.py` should read
`MERGED_FROM` when `<KEY>.fasta` is absent, and should never fall back to the
outliers file on its own. Reported below with the other defects.

## 20. Kit defects found in this build

Five, with the measurement behind each. None is fixed in the kit except the
third, which is a one-line screen and is committed with this module.

1. **`fetch_bvbrc.py` resume keys on the wrong column.** With
   `--key genome_id --fields patric_id,...` the resume scan reads column 0
   (`patric_id`) and compares it to `genome_id`, so nothing ever matches and the
   output **silently doubles**: 83,538 rows for a reported 41,769. Worked around
   with `sort -u`.

2. **`rescue_unassigned.py` does not re-apply the ambiguity gate.** Proved by
   re-running `build_collections.py` alone into a scratch directory: the engine
   wrote ALSV VP1a with **71 members, 0 ambiguous**; the shipped file held
   **98 members, 25 ambiguous**, one of them carrying 16 X. `install_module.py`
   reports this and does not refuse. Worked around with `filter_ambiguous.py`
   (removed 9 JMTV and 38 ALSV members).

3. **`get_transcript_edited_features.pl` could emit a headless CDS.** Fixed:
   §15. A corrected product whose translation does not begin at Met is now
   demoted to `partial_cds` beside the ambiguous-residue and internal-stop
   screens. `mat_peptide` is exempt.

4. **`measure_cutoff_from_trace.py` hard-codes another family's JSON.**
   `JSON_PATH = ~/lowvan_scratch/VA_herpes/Viral_PSSM.json` at module scope, so
   whatever module you name on the command line, the script reads the herpes
   block. Not used here; cutoffs were measured directly from the trace (§16).

5. **`collect_registry.py` reads the outliers when a feature is merged.** It
   takes a collection as `<KEY>.fasta` plus `<KEY>.outliers.fasta`, and a
   feature built by `merge_feature_profiles.py` has no `<KEY>.fasta` — so it
   scored the sequences curation threw out and reported ALSV VP1b as
   **called=0** on a feature that calls on 143 of 146 genomes. §19. It should
   read `MERGED_FROM` when `<KEY>.fasta` is absent, and never fall back to the
   outliers alone.

Two more are behaviours rather than defects, and both cost a pass here:

- **`merge_segments.py` cannot tell two copies of one segment apart**, so it
  cannot assemble a jingmenvirus genome from BV-BRC's per-segment deposits.
  Replaced with a homology-based merge (§10).
- **`build_rep_contigs.py --close-genomes` excluded 0 genomes**, because
  `close_genomes.json` stores accessions while the contig files are named by
  genome id. Worked around with `--exclude-ids`.
