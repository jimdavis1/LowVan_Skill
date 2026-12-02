# Kirkoviridae build notes

Built 1-2 December 2026. Two modules: **Aglavirus** (5 features) and
**Melianvirus** (3 features). Pages: five per module in `reports/`.

## Why two modules and not one

Genome organisation, measured and then confirmed against the taxonomy.

| | Aglavirus | Melianvirus |
|---|---|---|
| genome | ~3.9 kb, **ambisense** | ~2.8 kb, **unisense** |
| genomes in BV-BRC | 79 | 12 |
| species | 1 | 3 |
| features | REP, CAP, ORF3, ORF1, ORF4 | REP, CAP, ORF3 |

The 162 aa ORF1 family and the 112 aa ORF4 are **absent from every
Melianvirus genome**. Declared in one module across both genera, either would
have to ship without `copy_num` or would flag all 12 Melianvirus genomes as
missing an essential feature. ICTV demarcates these genera on genome
organisation relative to *rep*; the measurement agrees.

## The strings could not be used

Most deposits say only `hypothetical protein`, `unknown`, or a positional ORF
number **that changes between deposits of the same species**. The collections
were built by **homology** into orthogroups and the assignment was then
validated against whatever labels do exist. That validation found **six
deposits labelled `Cap` whose sequence belongs to the ORF3 family** — the
mislabelling is in the source. `KU043416` labels two different proteins `Cap`.

## Three things that would have shipped silently

1. **Fourteen circular-wrap deposits.** Eight Melianvirus deposits at `1..389`
   on 389 nt records begin with W, not M: 5′ halves of a protein whose other
   half lies at the far end of the circle. They clustered together and would
   have become a spurious **sixth feature**. Removed by a ≥1800 nt
   source-record floor plus a Met-start test.
2. **A stripped initiator Met in Melianvirus REP.** Every collection member
   begins with Met and MAFFT aligned them correctly, but the reclustering pass
   stripped the leading column — a gap in only 2 of 5 members — deleting the
   Met from the other 3. The two N-terminal clades (`MSQRVRATRW…` 319 aa and
   `MSSKRVIATRW…` 320–327 aa) are **split at `-mi 0.9` rather than trimmed**.
   A profile starting one residue in calls the wrong start codon on every
   genome it matches, and nothing downstream reports it.
3. **A 106 aa ORF annotated antisense-nested inside *rep*** in JF713716 and
   MH316857. An annotation artefact; excluded, and recorded here so the next
   build does not re-adopt it.

## Build parameter departures

Melianvirus is built at **`-m 2`** on all three features: 12 genomes yield 7–9
unique sequences per feature, and at the default `-m 5` mmseqs produced zero
clusters and the build produced **zero profiles**. `-mi` stays at 0.8, so only
the member count is relaxed. REP additionally uses `-mi 0.9`, for the reason
above. Several profiles are single-sequence with the row duplicated for
psiblast; their cutoffs were measured, not inherited.

## Cutoffs

Half the lowest genuine panel call, read from the annotator's stderr trace.
Checked against two foreign scores, six-frame:

| | cutoff | lowest genuine | other CRESS families | sister genus |
|---|---|---|---|---|
| Aglavirus REP | 285 | 570.1 | 105 | 257 |
| Aglavirus CAP | 163 | 326.3 | 24.3 | 135 |
| Melianvirus REP | 324 | 649.8 | 134 | 291 |
| Melianvirus CAP | 160 | 321.8 | 25.9 | 136 |

The sister-genus margin is narrow by construction — Aglavirus and Melianvirus
share these proteins — but every cutoff sits **above** it, so a mis-routed
genome fails to call rather than calling wrongly.

`copy_num` on REP and CAP only. ORF3, ORF1 and ORF4 are uncharacterized and
never carry it.

## Hard negatives, measured

**No splicing, no intron in *rep*, no frameshift, no transcript editing, no
mature peptides.** No kirkovirus has ever been cultured; the ICTV family table
gives *Translation: unknown*; there is no transcript map, no RACE, no RT-PCR of
transcripts and no reverse-genetics system for any member. Across 28 GenBank
records: **zero** `join(...)` CDS locations, **zero** `/transl_except`, **zero**
`/ribosomal_slippage`, **zero** `/exception`.

One false lead to discard: PMID 34322538 says *"the encoding Rep gene of CJY2
and CJY3 contains an intron"* — **CJY2 and CJY3 are genomoviruses** in that same
raccoon-dog study, not CJY10, the kirkovirus. Do not carry that across.

## Not modelled

| genus | reason |
|---|---|
| Edravirus | one genome in BV-BRC (2829140.3). It is the single unrouted exemplar in the coverage run. |
| Halavirus | one genome reachable in BV-BRC (1673637.3). It routes to Aglavirus and gets **only Rep** called, 1 of 5. |

**Halavirus is a decision for the curator, not a gap to close silently.** It
carries the strongest disease association in the family — 149/149 diarrhoeic
piglets against 1/261 healthy, PMID 38526778 — and GenBank holds **8 genomes
with 5 ORFs** (KR902498, MK520880, MW147101-3, MW504209-11). Seven of the
eight are invisible to a taxonomy-keyed BV-BRC dump because they are still
filed under the provisional name "Kirkovirus group", which is why only one
reached this build. A Halavirus module would have to be built from GenBank
directly.

## Contamination route checked and closed

MW881205 was reassigned by NCBI to *Galvornvirus isengard*, outside
Kirkoviridae. It is **not** in the BV-BRC Kirkoviridae holding, so it did not
enter any collection.

## Reference choice

Prefer **JF713717** over JF713716 as the Aglavirus reference. JF713716 is the
ICTV exemplar but annotates the ORF3 family truncated at 107 aa where its
JF713717 ortholog is 186 aa, and adds the spurious antisense ORF above. The
declared ORF3 length window (175–220) excludes the truncated deposit anyway.

## Citations

Every PMID in both modules is model-proposed and carried in
`PMID_claude_generated`. None has been read and confirmed by a curator.
