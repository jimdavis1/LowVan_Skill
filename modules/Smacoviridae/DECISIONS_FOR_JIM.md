# Smacoviridae — decisions parked for Jim

Each item records the measurement, the provisional decision I built on, and what
would change it. The build is complete under these provisionals; none of them
blocks shipping.

---

## 1. The deposited "spliced Rep" is almost certainly not a splice. I did not build it.

**Provisional decision: no `REP_SPLICED` feature. Smacoviridae ships with a single
`REP`.** This reverses my own earlier reading, which had the splice as real.

Two deposits annotate Rep as a two-exon `join()` on the minus strand:

| accession | virus | CDS | "intron" |
|---|---|---|---|
| KP233189 / NC_026317 | *Porprismacovirus howas1* | `complement(join(1718..1879,1952..2485))` | 72 nt |
| ON623842 | *Porprismacovirus humas1* Amapa | `complement(join(1814..1945,2030..2563))` | 84 nt |

Splicing does remove a real in-frame **TAG** — the unspliced frame has exactly one
internal stop, at **codon 179** in both, and the spliced products have none. That
much is true, and is what I originally took as proof.

Five measurements say the intron is nonetheless a device placed to step over that
stop, not a biological junction:

1. **The junctions are not GT..AG.** Read on the gene's own strand (minus), they are
   `TA`..`AA` (KP233189) and `TA`..`AG` (ON623842). Neither donor is canonical.
2. **Both "introns" are an exact multiple of three** (72 and 84 nt). An intron has
   no reason to preserve frame; an excision designed to skip a stop does.
3. **The excised block is conserved coding sequence elsewhere in the family.**
   Against an independent colinear Rep (`fig|2496634.5.peg.1`, 243 aa, 65–72% id),
   the **unspliced** product aligns with **3 gaps**; the **spliced** product with
   **27**. The residues the splice removes are present in every colinear relative.
4. **Each intron begins exactly at the stop codon** (locus nt 535 = codon 179 in
   both), and then runs to a different length in each genome.
5. **The column is not special.** Across all 1,310 genomes the aligned position is an
   ordinary variable sense codon — G in 109 genomes, C in 67, E in 38, K in 13,
   and ten other residues. Close relatives of these two carry **C**, in the context
   `VAS[C]Y`; these carry `VAS[*]Y`.

**How many genomes are affected: 4 of ~400** — `2170112.3`, `2170112.4` (the two
KP233189/NC_026317 assemblies), `2170113.3` (ON623842) and `2972855.3`. They are two
lineages about 93.5% identical at the protein level, so one ancestral substitution
accounts for all of them. The three submitters handled it three different ways: a
72 nt intron, an 84 nt intron, and (for `2972855.3`) simply annotating the truncated
166 aa ORF that ends at residue 178. **That disagreement is itself evidence** — a
real splice site would have been annotated consistently.

It is also **not a selenoprotein and not an edit**: selenocysteine is UGA, and this
codon is **UAG** in both genomes.

**Consequence of the provisional.** These 4 genomes will be called by the ordinary
`REP` profiles, scan to the stop (`downstream_ext: 1`), and emit roughly 178 aa —
below the `REP` `min_len` of 187, so they will be flagged short rather than silently
mis-called. That is the honest outcome for a lineage carrying a nonsense codon.

**What would change it:** evidence of stop-codon readthrough in a smacovirus — an
RNA-seq or proteomics observation, or a conserved readthrough context. If
readthrough is real, the right feature is a `transl_except` readthrough Rep (giving
the full colinear ~243 aa protein), **not** the deposited splice, because the
deposited splice deletes conserved coding either way.

---

## 2. The Rep CDS is annotated as beginning at CTG

In both spliced deposits the annotated CDS starts at **CTG**, with an in-frame stop
6 codons upstream and no upstream ATG. GenBank renders any initiator as `M`, so the
deposited `MSTT…` is a convention, not a measurement. There is a Met at residue 13.

Moot under decision 1 — no feature is built from these coordinates — but it is the
reason the collection's Rep sequences were anchored on the ICTV representative
genomes rather than on these deposits.

---

## 3. One genome is knowingly misrouted, and it is the partition's fault, not a bug

The module split is on genome organisation: `Felismacovirus` (Rep and CP
unidirectional) vs `Smacoviridae` (ambisense), following PMID 39167240.
Assignment is by **measured strand**, not the BV-BRC genus column, which is
stale.

**`2213169.3`** is a unidirectional *Felismacovirus* by measurement. It is
**1,276 bits** similar to ambisense Smacoviridae genomes and only **308** to its
own module's references, so the router sends it to Smacoviridae. Adding it as a
Felismacovirus reference fixes itself and captures more Smacoviridae genomes
than it rescues — measured, not assumed — so it is left misrouted.

This is the structural tension in the partition: **routing follows phylogeny,
the module split follows genome organisation.** Where a close relative pair
differs in organisation, the two criteria disagree and one genome loses. One of
396 is the price here. If you would rather the partition followed phylogeny, say
so and the two modules merge into one with both layouts.

**What is already fixed:** `2530496.10` was the same class of problem and *was*
a defect. The orientation survey could not call 47 of 438 genomes (Rep or CP not
locatable), and an uncalled genome fell through to Smacoviridae by default
regardless of what its taxon-mates said. `2530496.10` became a Smacoviridae
reference and captured seven Felismacovirus genomes at up to 3.6x their own
module's score. It, `2762496.3` and `2762497.3` were reassigned on direct
measurement. Cross-module routing went from 13 of 145 to 0.

---

## 4. The dromedary group is the limit of what this family can be annotated to

Taxon **1574422** (dromedary stool-associated viruses) is the most divergent
lineage in the family and it sets the ceiling on three separate measurements:

- **No capsid in any collection.** tblastn cannot reach their CP at the family's
  13.9% identity floor. ORF-calling them circularly does find a capsid-sized ORF
  (290-364 aa) in each, so the protein is there; nothing in the collection
  recognises it. They were **not** quarantined.
- **Four of them cannot route at all** — `1574422.5`, `1574422.8`, `1574422.9`
  (with `2077298.3`) score **0 bits against every other genome in the family**.
  Seven of the 25 Smacoviridae reference contigs are already spent on this one
  taxon and it is still not covered.
- **`1574422.3` routes at 4,098 bits and yields no feature at all.** Its 19 ORFs
  of 100 aa or more produce **no hit** to the Rep collection at E<1e-3. It is a
  real smacovirus by nucleotide identity to `1574422.11`, and unannotatable.

**What would change it:** curated Rep and Cap sequences for this lineage, from
the literature or from calling ORFs and binning them by position rather than by
homology. That is a decision about how much invention is acceptable, which is
why it is here rather than done.

---

## 5. UNC1 (Smacoviridae) is called on 0% of the panel and I kept it

All four members come from taxon `1699316` — **837-860 nt fragments**, excluded
from the panel by the 2,250 nt segment floor — and from `1574422`, which largely
cannot route. So the panel can never exercise it.

It is not a broken profile: tested directly against its contributor genomes the
profiles fire at **356-358 bits at 100% identity over 174-175 aa**, against a
29-bit off-lineage maximum. Cutoff set at half that, 178.

**Provisional decision: keep it.** It is a real protein family with real
profiles whose host genomes happen to be fragments. Retiring it would discard
curated content to make a call-rate table look tidier. Say the word and it goes.

---

## 6. 42 of 410 Smacoviridae deposits are fragments, and they stay in scope

The segment floor is 2,250 nt. 42 assigned genomes are below it: the whole
`1699316` group (837-860 nt), `2762494`-`2762499` (735-816), `1249501.3/.4`
(398). They are excluded from reference selection and from the panel
(`--min-len 2250`), and the annotator will not treat them as complete genomes.

Their **proteins** remain in the collections, which is why UNC1 exists at all.
That is deliberate: a fragment's protein is still a real protein. If you would
rather the collections were restricted to complete genomes, it is a one-line
change and UNC1 goes with it.

---

## 7. Resolved, recorded here only so the change is visible

**UNC3 was the capsid.** The first build declared five uncharacterized features.
`UNC3` fired on 89 of 106 panel genomes at up to 426 bits, which is impossible
for a two-sequence lineage-specific feature. blastp shows both members hit the
CP collection over their **full length** at 61.8% (427 bits) and 46.2% (295
bits). They were merged into `CP`, `UNC3` was retired, and `UNC4`/`UNC5` were
renumbered so the `gene_symbol` series stays contiguous. The retired bin is in
`retired/unc3/`.

**The REP cutoff was rejecting real Reps.** The generated cutoff was 400.
`2213167.4` scores **357** and *its own Rep is in the collection at 100%
identity*, yet the genome annotated with no features. The annotator prints 0 for
any profile below the cutoff, so no trace from that run could ever have shown
it. Every cutoff was re-measured by dropping them all to 25, re-running the
panel, and reading the real distribution. REP is now 75.

---

## 8. Three post-ship findings, raised and ACCEPTED AS THEY STAND (17 Dec 2026)

Raised after the modules shipped, on a check of what was left. Jim's answer:
leave all three. Recorded here so the state is deliberate and not an oversight.

**8a. Four features share one annotation string.** All four uncharacterized
proteins in `Smacoviridae` are annotated `Uncharacterized lineage-specific
protein`. On `702718.3`, `702718.6` and `702718.7` two of them are called on
the same genome — roughly position 1,688 minus strand and 2,358 plus strand —
so the output cannot distinguish the loci. `copy_num` is not set on any of
them, so the quality step is not affected. Two of the four carry a unanimous
deposited name (`ORF3` on every member of one, `ORF4` on every member of the
other) and could be separated on that evidence alone, the way Circoviridae
already is; the other two read `hypothetical protein` in every deposit and
would need a naming decision.

**8b. UNC1 rests on fragments.** Three of its four members come from genomes of
837, 849 and 860 nt (taxon 1699316), below the module's own 2,250 nt floor, so
those genomes can never be annotated. The fourth, `fig|1574422.8.peg.2`, is
from a real 2,922 nt genome and is 39% identical over ~125 aa to the others.
UNC1 is called on 0 of 226 evaluated genomes. This is a stronger reason than
§5 had for doubting the feature, and §5's decision to keep it stands anyway.

**8c. Taxon 1574422 does not route.** `1574422.8` is complete and in range at
2,922 nt, and scores **27 bits** against the best of the 25 references where
the annotator's floor is 150. It receives no features at all. It is also the
one genuine genome UNC1 could have fired on, so 8b and 8c are the same gap seen
twice. Adding a reference for the lineage would likely recover both; not done.
