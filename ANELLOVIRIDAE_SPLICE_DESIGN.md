# What the six anellovirus modules should declare

4 Dec 2026. Written after the splice references were built; the one open
decision is at the bottom.

## What the features actually are

Every feature we currently call inside ORF1 is **the second exon of a spliced
product**, not a gene. The evidence, in the order it was obtained:

1. **Initiator Met.** 21.6–53.1% of calls begin at Met, against 89–100% for
   ORF1, ORF2, Alpha ORF4, Gyrovirus and IotaKappa ORF1/1. A real CDS starts at
   its own start codon; an exon does not.
2. **Frame.** They split into exactly two frames relative to ORF1, and the two
   groups never mix within a genome.
3. **Literature coordinates.** 24 of 179 Anelloviridae RefSeq records deposit
   two spliced CDS, every one with a PMID, across *Torque teno virus* (Alpha)
   and *Torque teno midi virus* (Gamma). All 23 clean pairs put the first
   acceptor's exon in ORF1's frame and the second one codon over — and exon 1
   is 350 nt (≡2 mod 3) in 59 of 63 spliced CDS, so the *products* read in the
   two frames we measured.
4. **Homology.** Blastp of the deposited proteins against our collections maps
   each feature onto one of the two products, and exon 1 matches our Alpha ORF2
   collection at 100%.

## Current features, and what each one is

| module | feature | pos. fraction | frame | what it is |
|---|---|---|---|---|
| Alpha | ORF1 | — | — | capsid |
| | ORF2 | 0.898 | +1 | the spliced products' exon 1; uncharacterized alone |
| | **ORF3** | 0.555 | +1 | ORF2/2 exon 2 — **886 exact-start collisions with UNC** |
| | **UNC** | 0.555 | +1 | the same protein under a second name |
| | **ORF3_LONG** | 0.599 | +2 | ORF2/3 exon 2 — **312 collisions with ORF3_SHORT** |
| | **ORF3_SHORT** | 0.657 | +2 | the same protein, truncated |
| | ORF4 | 0.933 | +2 | a small protein overlapping ORF2. Its own gene |
| Beta | ORF3 | 0.574 | +1 | ORF2/2 exon 2 |
| | ORF4 | 0.695 | +2 | ORF2/3 exon 2 |
| | UNC | 0.277 | antisense | left alone; calls 14.0% |
| Gamma | UNC | 0.593 | +1 | ORF2/2 exon 2 |
| | ORF3 | 0.689 | +2 | ORF2/3 exon 2 |
| Lambda | ORF3 | 0.469 | +1 | ORF2/2 exon 2 |
| | UNC | 0.869 | +2 | Alpha ORF4's locus, not an ORF2/3 exon |
| IotaKappa | ORF2/2 | 0.516 | +1 | ORF2/2 exon 2 — the name is a claim, not a measurement: it shares only the initiator Met with that genome's own ORF2 |

**Two pairs are one protein under two names** (Alpha ORF3/UNC and
ORF3_LONG/ORF3_SHORT). That is a defect whatever else is decided.

**Alpha ORF4, Lambda UNC and Beta UNC are each their own gene**, measured
4 Dec 2026: blastp against the literature's ORF2/2 and ORF2/3 second exons
returns nothing at e-value 1e-3, and relaxed to 10 the best hit is 20-25
aligned residues at 44-55% -- noise for a 54 aa median protein. They are not
exon fragments. Alpha ORF4 and Lambda UNC share a locus (0.933 and 0.869,
both frame +2, both overlapping ORF2) but are not homologous to each other
either, so each stays an uncharacterized lineage-specific protein under its
own name.

## Functions, with verified PMIDs

| | annotation | evidence |
|---|---|---|
| ORF1 | **capsid protein** | single jelly-roll, the only structural protein; non-enveloped, so there is no glycoprotein. PMID 41910247 (ICTV Profile 2026) |
| ORF2/2 | **serine-rich phosphoprotein** | phosphorylated on C-terminal serines, two phospho-forms, HCV NS5A-like. PMID 11500036 (Asabe 2001). Corroborated without being asked: across the 24 deposited pairs ORF2/2's second exon is 13.8–24.4% serine and ORF2/3's is 0.7–8.8% |
| ORF2/3 | **replication initiation protein** | necessary and sufficient from the minimal origin in Alpha and Beta. PMID 41433061 (PNAS 2025) |
| ORF2, ORF4, Lambda UNC, Beta UNC | **Uncharacterized lineage-specific protein** | no verified function. The "protein phosphatase-like" string was an unverified motif claim and has been removed |

Nomenclature note: Kamahora 2000 and Asabe 2001 call the two spliced products
**ORF3** and **ORF4**, which collide with our module's own ORF3 and ORF4 for
different proteins. The deposits' own names — `ORF2/2` and `ORF2/3`
(NC_014081), `orf2/4` and `orf2/5` (AB041007) — are unambiguous and are what
we ship.

## Proposed final feature set

Per module: `ORF1` (PSSM, capsid), `ORF2` (PSSM, uncharacterized),
`ORF2_2` and `ORF2_3` (**splice**, with the annotations above), plus the
genuinely separate small proteins (Alpha `ORF4`, Lambda `UNC`, Beta `UNC`).

Retired, because the splice features call the whole protein that each of these
calls a piece of: Alpha `ORF3`, `ORF3_LONG`, `ORF3_SHORT`, `UNC`;
Beta `ORF3`, `ORF4`; Gamma `ORF3`, `UNC`; Lambda `ORF3`;
IotaKappa `ORF2/2`.

## The decision, made 4 Dec 2026: no fragment features

**Curator's call: full-length calls only. Every fragment feature is retired.**

A fragment PSSM calls a piece of a protein beginning at no particular codon.
It raises the call rate and it is not an annotation. Where a full-length call
cannot be made, the module declares nothing there and the gap is documented.

Retired, all of them second exons of a spliced product:

| module | retired |
|---|---|
| Alphatorquevirus | `ORF3`, `UNC`, `ORF3_LONG`, `ORF3_SHORT` |
| Betatorquevirus | `ORF3`, `ORF4` |
| Gammatorquevirus | `UNC`, `ORF3` |
| Lambdatorquevirus | `ORF3` |
| IotaKappatorquevirus | `ORF2_2` (rebuilt from the literature instead) |

Lambdatorquevirus loses `ORF3` with nothing to replace it, because no splice
is documented in that genus. That is the cost of the rule and it is accepted.

### ORF2 is NOT a splice, and it stays

Asked directly whether ORF2 is itself a spliced feature, measured 4 Dec 2026
on the annotated genomes:

| | Alpha (n=118) | Beta (n=41) |
|---|---|---|
| ORF2 start == exon 1 start | 114 of 118 | 41 of 41 |
| **ORF2 stop DOWNSTREAM of the splice donor** | **118 of 118** | **41 of 41** |
| nt from the donor to ORF2's own stop | median 4 | 4, all of them |

ORF2 is a complete unspliced CDS -- Alpha median 152 aa, Beta 98 aa -- that
reads through the donor site to its own stop codon, typically 4 nt past it.
The spliced products borrow its 5' end as exon 1 and continue downstream.
**ORF2 is full-length in its own right. It is not a fragment and it is not an
exon.**

It is not strongly conserved. Within-genus pairwise identity averages 47.4%
(Alpha) and 51.2% (Beta), with the lowest pairs at 24-27% -- the same range as
the cross-genus null measured for the capsid. A real but fast-evolving
protein, which is why it needs a set of orthogroup PSSMs rather than one
profile.

### Where a splice is not documented, we do not go looking for one

Lambdatorquevirus has no published splicing study, and no deposited spliced
product anywhere in the genus. **We are not equipped to discover splice sites
that nobody has published**, and this project does not try: de novo junction
calling was measured on divergent anellovirus genomes earlier in this build
and placed 130 of 136 junctions wrongly. A junction comes from the literature,
or it is carried by alignment from a literature-anchored reference, or the
feature is not declared.

So Lambdatorquevirus ships with `ORF1`, `ORF2` and its own `UNC`, and no
spliced features. That is a documented limit of the sources, not a defect in
the module.

## The recovered Gammatorquevirus ORF2

Built 4 Dec 2026 from 445 unique proteins recovered as exon A of the spliced
products, after finding that the genus declares no ORF2 at all and that its
whole BV-BRC dump holds **two** ORF2 deposits. 27 PSSMs; three clusters
dropped as TRUNCATED (24, 15 and 4 members at 77-83 aa consensus), which are
the reconstructions whose ATG walk stopped short.

Measured on 120 genomes with bit=30, cov=0.65, window 76-124:

| feature | call rate |
|---|---|
| ORF1 | 100.0% |
| UNC | 100.0% |
| ORF3 | 98.3% |
| **ORF2 (new)** | **97.4%** |

Called length 64 / **122** / 134 aa against the literature's 123
(NC_009225 `217..588`). Frame +1 relative to ORF1 in 109 of 117, which is the
literature's own figure (120 of 132 across the deposited records).

### A cutoff flag not to act on

`derive_cutoffs_separation.py` calls both the new ORF2 **and the already
shipping UNC** inseparable from ORF1:

    feature   self  foreign | cutoff | collides with
    ORF2     108.0    189.0 |     97 | ORF1 INSEPARABLE
    UNC       86.1    104.0 |     77 | ORF1 INSEPARABLE

**The annotator does not reproduce it.** Across 120 genomes there were
**zero** ORF1/ORF2 and zero ORF1/UNC exact-start collisions, every feature
called in one frame, and UNC has been shipping at bit 30 with a 98.8% call
rate and no collisions in the full 4,006-genome run.

The two flagged features are the arginine-rich ORF1 neighbourhood and the
serine-rich ORF2/2 exon -- both low-complexity -- so the most likely reading
is composition bias in unfiltered profile scoring, not a real overlap.
Raising ORF2 to the suggested 97 against a self score of 108 would repeat the
Adenoviridae mistake exactly. **Cutoff left at 30**, and the flag is recorded
here rather than acted on; it wants a composition-filtered re-measurement.

## What the deposit test measured, 4 Dec 2026

The 23 RefSeq genomes that deposit a spliced product were annotated against
the installed splice references and compared with the deposited `join()`.

**21 of 23 got no splice call, and that is the threshold working.** Their best
reference match is 63.7-86.6% identity against a `splice_id` of 90. RefSeq
holds one record per species, at the family's edges; the references are grown
from the dump, which is dense in the middle. The deposit test is a reach test,
not a coverage measure.

**On the two genomes that did call, the junctions were mostly wrong — and the
proteins looked right anyway.**

| genome | called | deposited | |
|---|---|---|---|
| NC_002076 ORF2/2 | `join(107..711, 2374..2875)` | `join(353..711, 2374..2875)` | junction exact, start 82 codons upstream |
| NC_002076 ORF2/3 | `join(107..602, 2575..3077)` | `join(353..711, 2564..3077)` | donor off 109 nt, acceptor off 11 nt |
| NC_038343 ORF2/2 | `join(164..630, 2302..2737)` | `join(245..630, 2275..2737)` | donor exact, acceptor off 27 nt |
| NC_038343 ORF2/3 | `join(164..630, 2705..2951)` | `join(245..630, 2510..2951)` | donor exact, acceptor off **195 nt** |

All four end on the deposit's **exact C-terminus**. Three of the four put a
donor or an acceptor 11-195 nt away from the deposited one and still ran to the
same stop, because in a genome with one long ORF and no competing stop almost
any in-frame acceptor does.

**So a matching C-terminus is not evidence of a correct junction**, and neither
is a clean translation, nor a canonical GT..AG, nor the right product length.
Every one of those passed on all four calls. The junction has to be compared
with a junction.

Both genomes sit at the edge of reach (NC_038343's best reference match is
86.6%, below `splice_id` 90; it called because individual SD/SA windows clear
90 even where the genome-wide match does not). That is the expected failure
mode for a projected junction on a divergent genome, and it is now measured
rather than assumed.

Two genomes cannot settle how often this happens. The held-out junction test
(`heldout.py`) does: hold out 120 genomes per genus from the reference set,
annotate them from their neighbours alone, and compare the projected donor and
acceptor with the junction already confirmed for each. That is the production
case for the genomes with no reference of their own.

## An acceptor gate inside the growth loop: tried, and rejected

`grow.py` claims a genome the first time any query projects a clean junction
onto it, and never revisits it. Because ORF2/2 and ORF2/3 share exon 1
entirely, a query often lands on the WRONG acceptor and shuts that genome for
good; the end-of-run classifier then deletes the reference without reopening
the genome. Measured: **286 of 377** Betatorquevirus round-0 candidates were
wrong-acceptor projections sitting on genomes that had a real ORF2/3 junction
to find.

Moving the gate inside the loop, so a failing candidate does not claim its
genome, **lost on two genera of three**:

| | gated | shipped (gate after growth) |
|---|---|---|
| Alpha ORF2/3 | 1,302 | **1,569** |
| Beta ORF2/3 | 38 | **73** |
| Gamma ORF2/3 | **666** | 633 |

The wrong-acceptor products are also doing useful work as **queries**: they
broaden each round's reach into genomes that then yield correct junctions.
Cutting them out narrows the query pool faster than it frees genomes --
Beta grew 398 ungated against 108 gated.

The gate does make the set pure. Final classification kept 1302/1302, 38/38
and 666/666, against 96-98% for the ungated runs. Purity was not the binding
constraint; reach was. **The shipped sets are the ungated ones**; the gated
sets are kept in `out3/` and `final3/` and nothing was overwritten.

## The held-out junction test, 4 Dec 2026

281 genomes (120 Alpha, 41 Beta -- all that hold a confirmed reference for both
features -- and 120 Gamma) had their OWN references removed from the repo and
were annotated from their neighbours alone. The junction the annotator
projected was then compared, coordinate for coordinate, with the junction
already confirmed for that genome.

This is the production case for the genomes that have no reference of their
own: 17-29% of each genus.

| genus | feature | junction exact | junction wrong | not called |
|---|---|---|---|---|
| Alpha | ORF2/2 | 82 | 25 | 13 |
| Alpha | ORF2/3 | 83 | 22 | 15 |
| Beta | ORF2/2 | 11 | 0 | 30 |
| Beta | ORF2/3 | 6 | 0 | 35 |
| Gamma | ORF2/2 | 89 | 11 | 20 |
| Gamma | ORF2/3 | 88 | 17 | 15 |

**359 of 434 calls exact (82.7%); 75 wrong (17.3%).** Where the junction was
right, the start was right too in 357 of 359.

How wrong, by the larger of the two offsets:

| | |
|---|---|
| <= 20 nt, a neighbouring splice site | 15 |
| 21-200 nt | 47 |
| 201-1000 nt | 6 |
| > 1000 nt, a different locus | 7 |

Donor exact and acceptor wrong 24; acceptor exact and donor wrong 10; both
wrong 41.

**68 of the 75 wrong junctions preserve the reading frame** (acceptor offset
minus donor offset is a multiple of 3), against 1 in 3 expected by chance.
That is the mechanism behind the deposit test's C-terminal agreement: a
junction pair that breaks the frame produces internal stops and is rejected by
the builder, so the only wrong junctions that survive are the ones that look
right -- clean translation, canonical GT..AG, correct C-terminus.

Betatorquevirus got zero wrong junctions, but it called 17 of 82 (its
reference sets are the thinnest and its held-out sample is 41, not 120); the
0% is not comparable with the other two.

## Lambdatorquevirus and IotaKappatorquevirus: the literature, 4 Dec 2026

Neither genus yielded a splice reference by projection -- not from the 23
deposits, not from 20 representatives of the whole grown pool. Asked whether
the literature covers them, the answer differs for the two.

### Lambdatorquevirus: nothing. Document the gap.

No splicing study names this genus. Searches return the human genera
(Alpha/Beta/Gamma) and the porcine ones, and nothing genus-specific. There is
no literature donor/acceptor to carry, and no deposit to project from, so
Lambdatorquevirus ships **without spliced features**. That is a documented
limit of the sources, not a build failure.

### IotaKappatorquevirus: the literature DOES cover it, and it is buildable.

Huang YW et al., *J Virol* 2012;86(11):6042-6054, **PMID 22491450**, maps two
introns in Torque teno sus virus 2 by RT-PCR and sequencing from transfected
full-length clones. TTSuV2 is *Kappatorquevirus*, which this module covers.

Numbered against the authors' own isolate **PTTV2c-VA, GenBank GU456386**
(2,803 nt; their paper's data, so the accession is that paper's evidence):

| | coordinates | verified |
|---|---|---|
| intron 1 | 648..1988 (1,341 nt) | **GT..AG** |
| intron 2 | 2103..2193 (91 nt) | **GT..AG** |

Both boundaries were checked against the fetched sequence on 4 Dec 2026 and
both are canonical.

Products, in the paper's own names: removing intron 1 gives **ORF1/1** and
**ORF2/2**; removing intron 2 as well gives **ORF1/1/2** and **ORF2/2/3**,
switching reading frame 1->2 and 2->3. mRNA1 (unspliced) was looked for and
**not detected**. The module already declares `ORF1_1` and `ORF2_2` as PSSM
features, which is the same nomenclature.

Three things make this a different build from the human genera:

1. It is a **two-intron** case. The splice caller has handled N introns since
   1 Dec 2026 (`multi_splice()`), and `annotate/tests/splice_multi_intron/run.sh`
   is the regression test.
2. The architecture is not the human one. There is no single donor splicing to
   two acceptors; the two products differ by whether a *second* intron is
   removed. The acceptor-classifier logic built for Alpha/Beta/Gamma does not
   transfer.
3. The coordinates are for TTSuV2 only. TTSuV1 (*Iotatorquevirus*) is reported
   to make two spliced mRNAs against TTSuV2's three, with **no coordinates
   published**. Whether one set of references reaches both genera in this
   module is a measurement, not an assumption -- and the module is 136 genomes
   spanning both.

### What happened when the mRNA3 pair was built (4 Dec 2026)

All four products are now declared. Three things are worth keeping:

**The builder was the limit, and it was invisible.** `multi_splice()` had read
N SD/SA pairs since 1 Dec, but `build_splice_refs.py` could only write one
pair. A product that cannot be written down is never asked for, so nothing in
the pipeline reports it: the module simply had four features instead of six and
every page was internally consistent. `--introns N` closes it, and the
regression test at `skill/scripts/tests/build_splice_refs_introns/run.sh`
asserts the one-intron path is **byte-identical** to `28647ae8`, because every
reference set already in `Splice-Variants` was built by that path.

**A short first exon defeats a genome-wide tblastn.** ORF1/1/2's exons are 40,
38 and 203 aa. At 1e-5 tblastn reported only the last two *on the genome the
junctions were taken from*, and every genome was dropped as "without 3 usable
HSPs". The one-intron path had a rescue for exactly this -- re-search the
uncovered N-terminal residues against the sequence upstream of the exon that
was found -- and it is now the N-intron rescue. Only the FIRST exon is rescued:
a missing internal exon would have to be placed between two known boundaries,
which is the junction the method exists to measure.

**The projection answered question 3 on its own.** Every *Torque teno sus
virus 1a* genome in the module yields no two-intron reference; nearly every
TTSuV2 genome yields one. The paper maps TTSuV2, and the references stop where
the paper does without being told to. The derivation was also checked before it
was trusted: splicing GU456386 at the published coordinates reproduces the
shipped ORF1/1 and ORF2/2 seeds byte for byte, which is what licenses taking
the two-intron seeds the same way. The paper does not state the products'
lengths, so 141 aa and 224 aa are **derived here**, and labelled as such.

## The defect the coverage audit actually found (4 Dec 2026)

Not a splice problem, but it was found by this work and it changes the numbers
on every page, so it belongs here.

Alphatorquevirus ORF4 reported a **2.1% call rate** (8 of 373 exemplars) for a
protein tblastn finds in **276 of 373** at a median 77% identity over 53 aa,
every hit above the declared 30-bit floor.

The attractive diagnosis was the coverage cutoff: the ORF4 collection is
bimodal (a 50–59 aa class and a 90–109 aa class) under one 48–133 aa window,
and a 56 aa protein scored against a ~100 aa profile covers 0.56 against a
cutoff of 0.65. A two-arm 120-genome experiment was built to test it. **It was
the wrong diagnosis**, and two cheaper measurements said so:

- the 18 ORF4 clusters are each length-homogeneous — fifteen at 50–59 aa,
  three at 99–108 — so a short protein meets a short profile;
- the registry recalls **279 of ORF4's own 280** sequences.

Running the PSSM stage by itself, with stderr unsuppressed, took one command:

    Alphatorquevirus.ORF4.9.pssm   123.901   stop-free 123.901
    Choosing Alphatorquevirus.ORF4.9.pssm   123.901
    136966.138.con.0001  Uncharacterized lineage-specific protein  358  534  1  123.901

ORF4 is found and chosen. The **fold** stage then deletes it:

    fig|136966.138.CDS.2 (Uncharacterized lineage-specific protein) lies wholly
    inside a longer call of the same feature; dropped as the leftover piece of a
    gene the doubled contig recovered whole

`fold_circular_features.pl` keyed both of its de-duplication passes on
`function` — the annotation string. Every feature this project refuses to
invent a function for carries the same string, so ORF2 and ORF4 were one
feature to that test, and ORF4 nests inside ORF2 in a different frame.

Fixed in kit commit `98cd65dc`: identity is the family assignment, with the
annotation string kept only as a fallback for features carrying no assignment.
`annotate/tests/fold_feature_identity` asserts that ORF2 and ORF4 both survive
*and* that a call of ORF1 contained in another ORF1 call is still dropped; it
fails against the previous revision.

**Why this is written down at length.** The wrapper suppresses each stage's
stderr, so a feature that was scored, chosen and then deleted is
indistinguishable from one that was never found. A low call rate is not
evidence about a threshold until the PSSM stage has been run alone and read.

The pre-fix audit GTOs and pages are kept as `audit/anno.prefold_1204/` and
`pages.prefold_1204/`.
