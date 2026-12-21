# Length audit -- PeaEnationMosaicVirus

Collections: `/Users/jdavis/lowvan_scratch/dumps/Solemoviridae/work/PeaEnationMosaicVirus/collections/PeaEnationMosaicVirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `34_5KDA_PROTEIN` | 30 | 303 | 303 | 333 |  |  |  |  | — |
| `APHID_TRANSMISSION_PROTEIN` | 22 | 492 | 493 | 508 |  |  |  |  | — |
| `COAT_PROTEIN` | 21 | 134 | 189 | 303 |  | 1 |  |  | — |
| `P3A_PROTEIN` | 6 | 34 | 34 | 45 |  |  |  |  | — |
| `REPLICASE_PROTEIN` | 29 | 760 | 760 | 791 |  |  |  |  | — |
| `RNA_DEPENDENT_RNA_POLYMERA` | 31 | 1181 | 1181 | 1214 |  |  |  |  | — |

## Features with no literature range (6)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`34_5KDA_PROTEIN`, `APHID_TRANSMISSION_PROTEIN`, `COAT_PROTEIN`, `P3A_PROTEIN`, `REPLICASE_PROTEIN`, `RNA_DEPENDENT_RNA_POLYMERA`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `COAT_PROTEIN` | fig|193121.31.peg.5 | 303 aa vs 193121 median 189 | orf_extent.py: MINOR_EXTENSION -- ends at a stop with 26 spare codons 5p and 0 3p. A readthrough-form deposit left in the terminated bin by the stop census (no in-frame stop measurable in its own span); kept rather than dropped because the ORF is complete. |
