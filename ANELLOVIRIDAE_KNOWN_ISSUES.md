# Anelloviridae — what is open

4 December 2026. Six modules shipped. These are the things a reader should
know before trusting a call, in the order they are likely to matter.

## 1. ~~Two published TTSuV2 products cannot be expressed~~ — CLOSED 4 Dec 2026

`IotaKappatorquevirus` now declares all four products of the transcription map
in Huang *et al.* 2012 (PMID 22491450): `ORF1_1` and `ORF2_2` from mRNA2, and
`ORF1_1_2` and `ORF2_2_3` from mRNA3, which removes both introns (648–1988 and
2103–2193 on GU456386) and shifts the frame at the second junction.

It was never a biology question and never the caller: `multi_splice()` has read
N SD/SA pairs since 1 December, but `build_splice_refs.py` could only *write*
one pair, so a three-exon product could not be put into the reference format
and was never asked for. The builder takes `--introns N` as of 4 December;
`skill/scripts/tests/build_splice_refs_introns/run.sh` asserts both that the
two-intron case works and that the one-intron path is byte-identical to
`28647ae8`, since every reference set in `Splice-Variants` was built by it.

Measured on the 60 exemplars: ORF1/1/2 at 50.0% and ORF2/2/3 at 58.3%, each on
**exactly the genomes** its mRNA2 sibling is called on, each as a three-exon
feature, and both reproducing the published-coordinate products byte for byte
on GU456386. Every *Torque teno sus virus 1a* genome yields no two-intron
reference at all — the paper maps TTSuV2, and the projection agrees.

What remains open here is the same thing that is open for the mRNA2 pair: all
four sets descend from one genotype's map, so the rate is bounded by that and
not by the biology (see §4).

## 2. Lambdatorquevirus ships with no spliced feature at all

Its `ORF3` was a second-exon fragment PSSM and was retired. Nothing replaces
it, because **no splicing study covers this genus**. Every other anellovirus
genus with a published transcription map has spliced products, so
*Lambdatorquevirus* very likely has them too — the module does not say so,
because the sources do not.

Growing a reference set from a homology guess was measured elsewhere in this
project and produced 130 wrong junctions out of 136. An absent spliced feature
here means *not determined*, never *not present*.

## 3. The junctions that are called are right most of the time, not all of it

Held out — each genome's own reference removed, then re-called — across the
three human genera:

| genus | feature | exact | wrong | declined |
|---|---|---|---|---|
| Alphatorquevirus | ORF2/2 | 82 | 25 | 13 |
| Alphatorquevirus | ORF2/3 | 83 | 22 | 15 |
| Betatorquevirus | ORF2/2 | 11 | 0 | 30 |
| Betatorquevirus | ORF2/3 | 6 | 0 | 35 |
| Gammatorquevirus | ORF2/2 | 89 | 11 | 20 |
| Gammatorquevirus | ORF2/3 | 88 | 17 | 15 |

359 of 434 exact (82.7%). Of the 75 wrong, **68 preserve the reading frame** —
which is a selection effect of the builder rejecting frame-breaking pairs, not
evidence that a wrong junction is harmless.

Against 23 RefSeq deposits, 21 got no splice call, which is the
`splice_id` threshold of 90 behaving correctly against best reference matches
of 63.7–86.6% identity. Of the four junctions called, **three were wrong by
11–195 nt while matching the deposit's exact C-terminus**. A matching
C-terminus is not junction evidence.

## 4. Betatorquevirus declines more junctions than it calls

316 ORF2/2 references and 73 ORF2/3, against Alphatorquevirus's 1,495 and
1,569. The held-out table above shows what that buys: every junction it called
was exact, and it declined most of them. The repair is more references grown
from more literature footholds, **not** a lower `splice_id`.

## 5. Four features are called and have no function

`Alphatorquevirus` ORF2 and ORF4, `Betatorquevirus` UNC and ORF2,
`Gammatorquevirus` ORF2, `Lambdatorquevirus` ORF2 and UNC are all declared
*Uncharacterized lineage-specific protein* with no PMID. Their boundaries are
measured; what they do is unknown, and no paper says otherwise.

`Gammatorquevirus` ORF2 is worth singling out: it was on the retirement list
with the fragment features and was taken off it, because in **159 of 159**
genomes its stop codon lies downstream of the splice donor — median 4 nt past
— so it terminates before any splice could reach it and is a complete protein
rather than exon 1 of something longer.

## 6. ORF4's training set is 280 sequences from 27 genomes

`Alphatorquevirus` ORF4 is present in roughly three quarters of exemplars by
tblastn and almost nobody deposited it. 280 of its collection's sequences come
from **27 distinct genomes**, so the profiles describe a narrow slice of a
widespread protein. It calls; treat its boundaries with more caution than
ORF1's.

## 7. Gyrovirus's exemplar set is a top-up, not a clustering result

686 genomes collapse to **four** clusters at 95% identity. The 60 exemplars on
its audit page are those four plus a deterministic seeded draw from the rest,
so its call rates describe the module's population and not its diversity. A
high number there is a statement about a narrow genus.

## 8. Fixed on 4 Dec, recorded because it will recur elsewhere

`fold_circular_features.pl` identified a feature by its **annotation string**,
and this project gives every feature with no published function the same
string. Alphatorquevirus ORF4, which nests inside ORF2 in a different frame,
was deleted as a contained duplicate of it in every genome where the two nest
— a reported call rate of 2.1% for a protein found at 123.9 bits and chosen by
the PSSM stage moments earlier.

Fixed in kit commit `98cd65dc`; `annotate/tests/fold_feature_identity` fails
against the previous revision. Re-measured here, the Alphatorquevirus ORF4
call rate goes **2.1% → 82.4%** and no other feature moves.

**Which other shipped modules were exposed, and what measuring them showed.**
Across all 120 modules in the kit, 18 groups of features share an annotation
string — but the fold stage only runs on circular replicons, which narrows it
to two: `Alphapolyomavirus` (`ST` / `ST_SPLICED`) and `Cyclovirus` (`REP` /
`REP_SPLICED`). Both were run through the old and the new fold stage:

| module | genomes | result |
|---|---|---|
| `Cyclovirus` | 24 | **identical** — REP 18, REP_SPLICED 5, CAP 23 in both. REP and REP_SPLICED never co-occur, which is biology and not the defect. |
| `Alphapolyomavirus` | 8 | identical — but `ST_SPLICED` was not called in any of the eight, so the nesting case never arose and this is **not a clean bill of health**, only a null on a small sample. |

So: no other shipped module is known to be affected, one of the two is
measured clear, and the other is untested where it matters. If
`Alphapolyomavirus` is revisited, run a panel that actually calls
`ST_SPLICED`.

Full detail: `ANELLOVIRIDAE_BUILD_NOTES.md`, and
`ANELLOVIRIDAE_SPLICE_DESIGN.md` for the splice work.

## 9. Alphatorquevirus calls a spliced product twice in ~7% of genomes

About 27 of 373 exemplars carry two `ORF2/2` calls (and a handful two
`ORF2/3`). They are the **same acceptor reached from a different donor**, not
two unrelated calls — and in **28 of 30** cases measured on the first pass,
exactly one of the two begins at the genome's own called `ORF2` start.

So there is a rule that would resolve almost all of them: *the exon-1 start of
a spliced ORF2 product is the genome's own ORF2 start*. The splice caller does
not apply it, and adding it is a change to shared machinery with a blast
radius well beyond this family, so it is written down rather than done here.
Until then, a duplicated spliced call should be resolved by preferring the one
that starts at the called ORF2.

## 10. Several features are present in genomes the module does not call them in

Measured by tblastn of each feature's own collection against its module's
genomes, above that feature's own bit cutoff. The gap is almost always
**sampling**, not thresholds — these are proteins that few people deposited:

- `Betatorquevirus` **UNC**: the entire collection is **4 sequences behind 1
  profile**, and the protein is found in **229 of 406** genomes at a median
  47.7% identity over 98 aa. No cutoff change touches this; the repair is to
  extract the protein from the genomes instead of waiting for deposits.
- `Alphatorquevirus` **ORF4**: 280 sequences from **27 distinct genomes**.

A feature that cannot be trained is not a feature that is absent. Where this
page says a protein is "not called", read it as *not determined*.
