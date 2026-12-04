# Anelloviridae — what it took to make this family tractable

4 December 2026. This build started from a different place than the others in
this project: two previous attempts produced nine modules that did not work,
and the third attempt began by throwing the inputs away rather than by fixing
the modules. This note records what the complexity actually was and what
reduced it, because the same shape will recur in any family whose deposits are
mostly amplicons.

## The starting point was not a dump, it was a pile of fragments

Measured 2–3 Dec 2026 on the second attempt's inputs — 32,584 assigned
genomes across nine modules:

| module | n | median length | < 1500 nt |
|---|---|---|---|
| Alphatorquevirus | 11,836 | **404 nt** | 61% |
| IotaKappatorquevirus | 1,406 | 716 nt | 82% |
| Gyrovirus | 2,060 | 1,340 nt | 63% |
| Gyrovirus_galga1 | 341 | 2,034 nt | 45% |
| Betatorquevirus | 6,818 | 2,789 nt | 6% |
| Gammatorquevirus | 5,809 | 2,582 nt | 4% |

A complete anellovirus is 2.0–3.9 kb. **Alphatorquevirus was the largest
module by deposit count and the smallest by whole genome count**: its 3.5–3.8
kb mode held roughly 1,500 genomes out of 11,836. A 1.2–1.4 kb spike of about
770 "genomes" is an amplicon size, not a genome class, and 17 deposits over
4 kb cannot be real circles at all.

Everything downstream was sized, partitioned and budgeted off the raw count.
Clustering at 95% quietly removed the fragments from the audit exemplars, so
the audits looked at whole genomes while the module had been built for a
population that was 61% fragments.

**Lesson: print the length distribution before partitioning or budgeting.**
Deposit count is not module size.

## The names were wrong often enough to be unusable as the binning key

Routing its own exemplars, second attempt:

| assigned name | exemplars | own module | elsewhere |
|---|---|---|---|
| Alphatorquevirus | 969 | 828 (85%) | 57 Beta, 30 unrouted, 26 Anello, 21 Gamma |
| `Anelloviridae` catch-all | 229 | 132 (**58%**) | 69 unrouted, 28 across six modules |
| Etatorquevirus | 170 | 156 (92%) | 14 unrouted |
| Beta / Gamma / Lambda / IotaKappa / Gyro | — | 92–100% | — |

About **520 pig-host genomes deposited as "Torque teno virus"** sat inside the
human Alphatorquevirus module; pig TTV is Iota/Kappa. The `Anelloviridae`
catch-all routed 58% of its own exemplars and was not a coherent module at
all.

Worse, scope itself had been decided on the name. **3,105 genomes were marked
OUT_OF_SCOPE and the modules annotated them anyway** — 1,424 of their 1,456
exemplars routed straight into Alpha/Beta/Gamma. They were excluded from the
training sets while still being called by the profiles built without them.

## What reduced the complexity

Four changes, in the order they mattered.

### 1. A length floor at the intake, not a filter at the audit

The third attempt downloaded fresh and admitted **only sequences ≥ 2000 nt**.
That one line converts a 32,584-deposit pile into a genome collection, and it
is what makes every count downstream mean what it says.

### 2. Bin by homology; read the names afterwards

Full-length nucleotide clustering with MMseqs2 at 70% identity (20,717
sequences, 2,244 clusters), then at 80% keeping clusters with ≥ 11 members
(173 clusters), and **only then** the module label assigned from each
cluster's taxon composition.

The clusters show exactly why the names could not be the key — a single
80%-identity cluster routinely mixes them:

    2055263.69   Torque teno virus(81) + Anelloviridae sp.(23) + SEN virus(5)
                 + Alphatorquevirus homin15(1) + homin18(2) + Alphatorquevirus sp.(2)

### 3. Homology binning rescues the unclassified instead of discarding them

**417 of the 4,006 genomes in the final six modules — 10.4% — carry an
unclassified `… sp.` name.** Under a name-driven intake rule every one of them
is dropped before the build starts.

| module | genomes | unclassified by name | |
|---|---|---|---|
| Alphatorquevirus | 1,896 | 311 | 16.4% |
| Betatorquevirus | 406 | 47 | 11.6% |
| Gammatorquevirus | 777 | 48 | 6.2% |
| Gyrovirus | 686 | 10 | 1.5% |
| IotaKappatorquevirus | 136 | 1 | 0.7% |
| Lambdatorquevirus | 105 | 0 | 0.0% |
| **total** | **4,006** | **417** | **10.4%** |

This is the part worth carrying to other families. The project's standing rule
drops `<taxon> sp.` at intake, because an `sp.` bin is usually a catch-all of
unrelated environmental assemblies. In Anelloviridae that rule is wrong in one
direction and right in the other: the `Anelloviridae sp.` **module** was
incoherent and had to go, but 417 individual `sp.` **genomes** sit inside
tight 80% clusters with named viruses and are perfectly good training data.
**Test the genome's homology, not its name — then let the name describe the
cluster.**

### 4. Nine modules became six

`Anelloviridae` (the catch-all) and `Etatorquevirus` were dissolved;
`Gyrovirus_galga1` was absorbed into `Gyrovirus`, where its 91 genomes sit in
one cluster. The surviving six are each a genome-organisation group, which is
what a module is supposed to be.

**32,584 deposits across 9 modules → 4,006 genomes across 6 modules.**

## Two defects that only showed up because the counts got honest

**ORF1 clustering had splintered into noise.** Beta carried 886 profiles and
Gamma 609 for one hypervariable gene. De-fragmenting at `-mi 0.6` cut Beta to
294 and Gamma to 139 with **byte-identical output** on 24 stratified genomes,
so the fragmentation had been pure noise all along.

**A two-member cluster can decide thousands of calls.** Betatorquevirus ORF3
cluster 7, with two members, won **1,191 genomes**, and cluster 6, also two
members, won 514 — every one of them emitting a protein that does not begin
with Met. Cluster size has no relationship to cluster influence, so the
`check_met_start` test belongs at build time, not at the audit.

## What was retired on 4 Dec, and why

Ten features across five modules were removed because each was **the second
exon of a spliced product** — a fragment PSSM that calls a piece of a protein
beginning at no particular codon. They inflated the call rate and annotated
nothing.

| module | retired |
|---|---|
| Alphatorquevirus | `ORF3`, `UNC`, `ORF3_LONG`, `ORF3_SHORT` |
| Betatorquevirus | `ORF3`, `ORF4` |
| Gammatorquevirus | `UNC`, `ORF3` |
| Lambdatorquevirus | `ORF3` |
| IotaKappatorquevirus | `ORF1_1`, `ORF2_2` (rebuilt from the literature) |

In their place the modules declare the whole protein as a `special: splice`
feature wherever the literature documents a junction, and declare nothing
where it does not. Lambdatorquevirus loses `ORF3` with no replacement,
because no splicing study covers that genus; that is a documented limit of
the sources and the module ships without it.

Full detail of the splice work, the deposit test, the held-out junction
measurement and the rejected in-loop acceptor gate is in `splice/DESIGN.md`.

## A third defect, found by the audit and not by the build

The coverage audit on 985 exemplars reported **Alphatorquevirus ORF4 calling
2.1%** — 8 of 373 — for a protein that tblastn finds in 276 of those 373 at a
median 77% identity over 53 aa, every hit clearing the declared 30-bit floor.

The first diagnosis was a coverage cutoff. ORF4's collection is bimodal, a
dominant 50–59 aa class and a 90–109 aa class under one 48–133 aa window, and
a 56 aa protein against a ~100 aa profile covers 0.56 against a cutoff of
0.65. That story is coherent, it was tested with a 120-genome two-arm run, and
it is **wrong**. Two measurements killed it:

- ORF4's 18 clusters are *already* length-homogeneous — fifteen at 50–59 aa,
  three at 99–108. A short protein is scored against a short profile.
- The registry says ORF4 recalls **279 of its own 280** sequences.

Running the PSSM stage alone, with its stderr unsuppressed, settled it in one
command:

    Alphatorquevirus.ORF4.9.pssm   123.901   stop-free 123.901
    Choosing Alphatorquevirus.ORF4.9.pssm   123.901
    136966.138.con.0001   Uncharacterized lineage-specific protein  358  534  1  123.901

ORF4 is found, scored at 123.9 bits, chosen, and extended to its stop. It is
then **deleted by the last stage of the pipeline**:

    fig|136966.138.CDS.2 (Uncharacterized lineage-specific protein) lies wholly
    inside a longer call of the same feature; dropped as the leftover piece of a
    gene the doubled contig recovered whole

`fold_circular_features.pl` de-duplicates twice, and both passes decided
whether two calls were the same feature from `function` — **the annotation
string**. This project deliberately gives every feature no paper assigns a
function to the same string, "Uncharacterized lineage-specific protein", so
ORF2 and ORF4 are one feature to that test. ORF4 sits wholly inside ORF2 in a
different frame, and was deleted in every genome where the two nest.
Betatorquevirus `UNC` and Lambdatorquevirus `UNC` nest with their ORF2 the
same way.

Fixed in kit commit `98cd65dc`: `feature_identity()` keys on the family
assignment, falling back to the annotation string only where a feature carries
no assignment — which keeps the hepadnavirus surface-ORF case the containment
rule was written for. `annotate/tests/fold_feature_identity` asserts both
directions and fails against the previous revision. The whole audit was
re-run against the fixed pipeline; the pre-fix GTOs and pages are kept beside
it as `*.prefold_1204`.

**Two lessons, and the second is the expensive one.**

1. A low call rate is not evidence of a threshold. Run the PSSM stage alone
   and read its stderr before changing a cutoff — the wrapper suppresses every
   stage's output, so a feature that was scored, chosen and then deleted looks
   exactly like one that was never found.
2. **An annotation string is not an identifier.** The convention that makes
   this project honest — refusing to invent a function, so many features share
   one string — is precisely what broke a tool that used the string as a key.
   Anywhere the pipeline asks "is this the same feature?", the answer has to
   come from the family assignment.

A fourth item belongs here too, smaller: `finalize.py` retired ten features by
renaming their directories **in place**, inside the live `Viral-PSSMs` tree.
The annotator still walked every one of them on every genome. They are now
parked in `retired_pssms_parked/` with a README; they are the build record and
are not deleted.

## A fourth kind of defect: a feature nobody could ask for

Added 4 Dec 2026, after the six modules shipped.

The three defects above were wrong numbers. This one was a *missing question*,
and it is the harder shape to notice.

`IotaKappatorquevirus` shipped with four features. The paper it is built from,
Huang *et al.* 2012 (PMID 22491450), describes **six** products across two
transcripts: mRNA2 removes one intron and gives ORF1/1 and ORF2/2, mRNA3
removes a second and gives ORF1/1/2 and ORF2/2/3. The module had the first
pair and not the second.

Nothing was wrong with the biology, the references, the caller, or the pages.
`get_splice_variant_features.pl` had handled N introns since 1 December.
**`build_splice_refs.py` could only write one SD/SA pair**, so a three-exon
product could not be expressed in the reference format — and a feature that
cannot be written down is never asked for, never dropped, and never counted.
Every page was internally consistent with a module that was missing a third of
its published products.

The two lessons are both about where to look:

**A tool's input format is a silent scope limit.** The caller's capability was
measured and documented; the *builder's* was not, and the builder is what
decides which features can exist. When a pipeline has an asymmetry like that,
the narrower half sets the scope and nothing announces it.

**The drop counters only count things that were tried.** ORF1/1/2's exons are
40, 38 and 203 aa, and a genome-wide tblastn at 1e-5 finds only the last two —
on the genome the junctions came from. Every genome was then dropped as
"without 3 usable HSPs", which reads as a biological negative and is a search
threshold. The one-intron path already had the rescue (re-search the uncovered
N-terminal residues against the sequence upstream of the exon that was found);
it now applies at any intron count.

Both products now call as three-exon features on exactly the genomes their
one-intron siblings are called on, and reproduce the published-coordinate
products byte for byte on GU456386. Every *Torque teno sus virus 1a* genome in
the module yields no two-intron reference at all, which is the right answer:
the paper maps TTSuV2.

The one-intron path is unchanged, and that is asserted rather than assumed —
`skill/scripts/tests/build_splice_refs_introns/run.sh` requires its output to
be **byte-identical** to commit `28647ae8`, because every reference set already
shipped in `Splice-Variants` was built by it.

## A fifth defect: a homology count quoted as a protein count

Added 4 Dec 2026, and this one was mine.

`Betatorquevirus` UNC called 11.4% of exemplars. The build record said the
protein was "found in 229 of 406 genomes" by tblastn and concluded that the
feature was limited by **sampling** — four deposits behind one profile — and
that the repair was to extract the protein from the genomes.

The first number is a homology count. tblastn finding a feature's sequence in a
genome says the DNA is similar; it says nothing about whether the genome can
translate a protein there. Asked the second question — is there a Met-started
ORF, running to its own stop, reaching the declared 75 aa minimum, in the frame
the homology sits in? — the answer is **33 of 406**. The median stop-free
stretch in that frame is **41 codons**, for a 105 aa protein.

So the recommendation was backwards. Extracting would have built a collection
out of stop-interrupted DNA, and a profile trained on it would have called
UNC-like fragments across the genus with a healthy-looking rate.

What the measurement found instead was the opposite defect, sitting in plain
sight: **9 of UNC's 20 calls began at no initiator.** `upstream_ext` extends a
hit to the upstream stop codon and `scan_to_met_start` looks for a Met; where
it finds none, the extension is kept and the emitted protein starts immediately
after a stop. All 9 were in genomes with no ambiguity codes and no ATG upstream
before a stop — fragments, which this family does not ship.
`require_met_start: 1` refuses them, and UNC now calls **11 exemplars, every
one Met-started**, 10 of them in a genome that demonstrably holds the ORF.

`Alphatorquevirus` ORF4, checked the same way, needed nothing: 282 of 373
exemplars hold the ORF and 279 are called. **Three genomes of headroom.**

Three things to carry forward:

**Homology is not a protein.** The question is whether the genome can encode
the thing, and it costs one more pass over the same HSPs to ask.

**The 2x2 is the unit, not the rate.** ORF present/absent against called/not
called has four cells, and only one of them — ORF present, not called — is
improved by a better collection. A call rate collapses all four into a number
that cannot tell you which problem you have.
`skill/scripts/audit_feature_presence.py` prints the cells.

**A low rate and a wrong call look the same from the outside.** UNC's 11.4%
looked like under-calling. Nearly half of it was over-calling.
