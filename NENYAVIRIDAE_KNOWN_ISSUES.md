# Nenyaviridae — what is open

24 December 2026. One module shipped, `Nenyaviridae_G0`: 2 features, 275 PSSMs,
25 references routing 256 of 282 group-0 genomes. These are the things a reader
should know before trusting a call, in the order they are likely to matter.

Each item below was a decision taken provisionally during the build and parked
in `DECISIONS_FOR_JIM.md` (D2–D7) rather than stalling the run. None has been
overruled; none is settled by measurement alone. They are listed here as
pitfalls because every one of them is a place where a later reader could be
misled by what the module does *not* say.

## 1. A de novo feature can be a shadow of its partner — it happened here

**This is the pitfall most likely to recur in another family, and the one that
cost the most to find.** The first `Cap` bin was not a capsid. It was a
sense-nested, alternate-frame reading of the *rep* locus.

It was invisible in every per-bin statistic. The bin clustered, aligned, built
profiles and passed the length and bin audits. It was only visible **after the
install**, by running all 282 genomes at probe cutoffs (bit 40 / cov 0.40) and
comparing the *emitted* call positions:

| | |
|---|---|
| genomes calling both features | 159 |
| …placing both at the same locus, same strand, different frame | **149** |

The collections themselves carried the overlap, so the annotator was faithful
to the build. The discriminator was motif content, not score:

| | REP (n=185) | old CP bin |
|---|---|---|
| SF3 Walker A `GxxxxGK[ST]` | 184 (99%) | — |
| arginine-rich N-terminus (R+K ≥0.20 over first 40 aa) | 3% | **1%**, median 0.10 |

A circovirus-like capsid carries an ARM. That bin had none, and was
serine/proline rich and low complexity.

**Rebuilt** from six-frame ORFs (min 150 aa, circularity handled by doubling the
contig), discarding every ORF overlapping the REP call by >50%, ranking each
genome's remainder by cross-genome blastp support and keeping non-overlapping
loci greedily. Same-strand overlap fell **149 → 4**. The new component
representatives all begin with a textbook ARM.

The old bin is parked at `work/Nenyaviridae_G0/_dropped/shadow_CP/`.

**The lesson for the next family**: a de novo module built from ORFs, with no
deposited proteins to bin against, cannot be validated from its collections. It
must be validated from the *positions the annotator emits*. Overlap must be
measured with strand held — these genomes are ambisense, so plus/minus overlap
at one locus is normal architecture and is not the defect. The first pass here
flagged 201 of 215 collisions by ignoring strand; the genuine figure was 149.

## 2. Two parked gene candidates, both unbuilt

`Nenyaviridae_G0` ships **two** features. A third may exist and is not called.

| parked | n | what was measured |
|---|---|---|
| secondary non-REP loci | 54 loci in 53 genomes | survived the capsid rebuild as a second supported locus; not clustered into a feature |
| short 214–240 aa class | 11 members | blastp does **not** link them to the long capsids — 1 of 11 hits at all, and that one aligns internally |
| `1954248.3029_orf0` | 16 contigs | 549 aa, no homology to either slot, co-occurs with REP in 16 of 16 — a genuine third-gene candidate |
| `1954248.2251_orf1` | 19 contigs | 107 bits to REP but shares a contig with REP in 74% — Rep paralogue, or Rep fragment off a broken contig |
| `1954248.1862_orf1` | 17 contigs | 82 bits to REP, co-occurs 88% — same question |

Until the two-REP-ORF contigs (36 of them) are resolved as split calls or real
duplication, a third feature would inherit that ambiguity. Both shipped
features carry `copy_num: 1`; an exact count that is wrong is worse than none,
so nothing further was declared.

## 3. The `Cap` bin is hypervariable and the bin audit says so

`audit_bins.py` reports `CP` as *"133 groups, largest holds 7% of the bin — this
is more than one protein and resembles no named feature."*

That verdict is **expected** for a CRESS capsid and was not overridden lightly:
every member is one per genome, at a locus distinct from rep, ARM-initiated.
It is treated as one feature carrying 197 profiles. A reader who runs the bin
audit against this module will see a failure-shaped message about a bin that is
correct; this is why.

## 4. There is no source vocabulary, so no collapse curve was computed

The collapse and rarefaction pages normally compare the module's vocabulary
with BV-BRC's. For this module there is almost nothing on the other side:

- of the 829 protein rows belonging to the module's 282 genomes, **5** carry an
  md5 — BV-BRC holds the feature record but no sequence;
- the whole of taxon 1954248 returns 956 PATRIC + 956 RefSeq CDS;
- intersected with the 253 genomes the module annotates: **1 genome in common**.

`annotation_rarefaction.py` refuses, correctly. The module calls 484 proteins
across 253 genomes where BV-BRC calls 10 across 2. The published collapse
figure (37 strings → 2, 13.6× at equal depth) was therefore built from the
**family's** 924 unique annotated proteins binned against the module's
collections by blastp — not from the module's own genomes. §07 of the coverage
audit states that measurement rather than implying a curve was drawn. Do not
quote the collapse ratio as if it came from the module's own source set.

## 5. The module name asserts nothing, and that is deliberate

All 282 genomes carry the organism name `Circoviridae sp. <isolate>` under
taxon id 1954248. BV-BRC's species label for that id is `Galvornvirus isengard`
and its genus column does say `Galvornvirus`; **NCBI still calls the organism
`Circoviridae sp.`, rank *no rank***.

The module is named `Nenyaviridae_G0` — routing group 0 of Nenyaviridae — which
claims only what was measured. Naming it `Galvornvirus` would assert a genus
assignment for 282 unclassified environmental assemblies that nobody has made.
Open for Jim to overrule.

Related: the family as a whole is **not routable at any sane budget**. The
routing cut gave 1,522 components, 1,233 of them singletons; group 0 is 282
genomes, 8.8% of the family. A 25-reference budget reaches 13.9% family-wide.
The coverage audit over 2,624 exemplars routes 244 and leaves 2,380 unrouted
(90.8%). That tail is a documented gap, not a defect in the module.

## 6. The annotation string is generic on purpose, and the symbols are kit convention

`check_annotations.py` flags `rep` and offers `ORF1`/`P1` — both rows are plant
RNA viruses (Umbravirus ORF1, Luteovirus P1) and mean nothing for a circular
ssDNA virus. Every CRESS module already in the kit (Circovirus, Cyclovirus,
Smacoviridae, Felismacovirus) uses `Rep` and `Cap`; this module conforms.

The Circovirus string `Replication initiator protein Rep (HUH endonuclease and
SF3 helicase)` was **not** taken, because over the 185 REP members:

| motif | present |
|---|---|
| SF3 Walker A | 184 (99%) |
| SF3 Walker B | 153 (83%) |
| RCR motif I `FTxNN` | **3 (2%)** |
| RCR motif II `HUH` | **10 (5%)** |

Consistent with the non-orthologous replacement of the rep gene recorded for
this family. The annotation stays `Replication-associated protein`.

## 7. Every citation is Claude-found; no human has read the papers

Both features carry `PMID_claude_generated`, not `PMID`. The three are
36098801 (Krupovic & Varsani 2022, family description and the non-orthologous
rep replacement), 39671105 (Varsani *et al.* 2024, Rep motifs and GC range) and
32934242 (Kinsella *et al.* 2020, *Entamoeba* host assignment). See
`LITERATURE.md` in the scratch tree for what each supports and what was measured
against it.

**The uncited-module blocker is lifted only as far as Claude-found citations
lift it. That remains Jim's call.**

One measurement against the literature does **not** confirm: the 2024 update
gives nenyavirid GC as 33–44%; group-0 genomes run 34.7–51.3%, median 43.8, and
only 146 of 282 (52%) fall inside the published range. Recorded honestly rather
than dropped.
