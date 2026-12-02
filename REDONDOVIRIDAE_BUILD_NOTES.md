# Redondoviridae build notes

Built 1-2 December 2026. One module, three features: **REP**, **CAP**, **ORF3**.
Five pages in `reports/`. Circular genome, `replicon_geometry: circular`,
segment window 2,800–3,300 nt.

## Scope

Six genomes whose organism name is `Redondoviridae sp.` were dropped **at
intake**, taking the dump from 161 unique sequences to 145. An `sp.` bin is a
catch-all taxon id, not a virus, so its deposits are not homologous.

## Features

| key | annotation | copy_num |
|---|---|---|
| REP | Replication initiator protein Rep (HUH endonuclease and SF3 helicase) | 1 |
| CAP | Capsid protein | 1 |
| ORF3 | Uncharacterized lineage-specific ORF3 protein | — |

**ORF3 deliberately carries no `copy_num`.** It is uncharacterized, and it is
genuinely absent from PoSCV-5 (KJ433989) and from Apis mellifera virus 1
(MH973742). With `copy_num` it would flag every genome that truly lacks it.

ORF3 is nested entirely within the 5′ half of *Cap*, same strand, **+13 nt
offset**, so it is read in a different frame. It has never been shown to be
expressed.

## Cutoffs

Half the lowest genuine call on the 21-genome panel, from the annotator's
stderr trace. Foreign score measured six-frame against the Circovirus and
Cyclovirus rep contigs (50 contigs):

| | cutoff | lowest genuine | best foreign |
|---|---|---|---|
| REP | 265 | 530.8 | 99.0 |
| CAP | 442 | 886.0 | 29.7 |
| ORF3 | 182 | 364.9 | 0 |

REP is the feature at risk — the HUH endonuclease and SF3 helicase are
homologous across every CRESS family — and its cutoff sits 2.7-fold above the
best circovirus hit.

## Hard negatives, measured

**No mature peptides, no splice variants, no transcript edits.** Redondoviridae
encodes no protease and no polyprotein; no cleavage product of any redondovirus
protein has been reported; there is no published transcript map; and no
deposited record in the family carries a `join(...)` CDS, a `/transl_except` or
a `/ribosomal_slippage` qualifier.

Cap carries a basic arginine-rich N-terminal arm ending in the invariant
`KRAKRQY`, but **no paper gives a boundary for it** and no virion has been
purified, so no mature peptide is derived. The capsid fold is a PHYRE2
prediction only (ICTV Redondoviridae chapter).

## Results

- Coverage: **32 of 32 exemplars routed**, zero unrouted. Rep 32/32, Cap 32/32,
  ORF3 31/32 (the one without it does not encode it). 30 good / 2 poor.
- Panel: 21 genomes, **19 clean (90.5%)**. The 2 flagged are the same two
  truncated contigs below the 2,800 nt floor — incomplete deposits, not
  mis-annotated ones.
- Registry: 14 PSSMs, 3/3 features with a profile, 100% of 140 sequences
  callable.

## Citations

Every PMID is model-proposed and carried in `PMID_claude_generated`. None has
been read and confirmed by a curator.
