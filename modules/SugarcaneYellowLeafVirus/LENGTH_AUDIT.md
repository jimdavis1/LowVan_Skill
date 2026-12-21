# Length audit -- SugarcaneYellowLeafVirus

Collections: `/Users/jdavis/lowvan_scratch/dumps/Solemoviridae/work/SugarcaneYellowLeafVirus/collections/SugarcaneYellowLeafVirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `APHID_TRANSMISSION_FACTOR` | 94 | 673 | 676 | 678 |  |  |  |  | — |
| `COAT_PROTEIN` | 25 | 196 | 196 | 196 |  |  |  |  | — |
| `MOVEMENT_PROTEIN` | 2 | 44 | 47 | 51 |  |  |  |  | — |
| `MOVEMENT_PROTEIN_2` | 31 | 144 | 150 | 150 |  |  |  |  | — |
| `MULTIFUNCTIONAL_PROTEIN` | 119 | 572 | 650 | 702 |  |  |  |  | — |
| `P0_PROTEIN` | 2 | 272 | 272 | 272 |  |  |  |  | — |
| `P0_PROTEIN_2` | 2 | 247 | 247 | 247 |  |  |  |  | — |
| `P3_COAT_PROTEIN` | 6 | 207 | 207 | 207 |  |  |  |  | — |
| `P3_P5_FUSION_PROTEIN` | 16 | 667 | 668 | 669 |  |  |  |  | — |
| `P3_P5_FUSION_PROTEIN_2` | 2 | 204 | 437 | 671 | 1 |  |  |  | — |
| `P4_MOVEMENT_PROTEIN` | 9 | 185 | 185 | 185 |  |  |  |  | — |
| `RNA_DEPENDENT_RNA_POLYMERA` | 116 | 1035 | 1070 | 1139 |  |  |  |  | — |
| `RNA_SILENCING_SUPPRESSOR` | 88 | 256 | 256 | 256 |  |  |  |  | — |
| `UNC4` | 13 | 254 | 254 | 254 |  |  |  |  | — |
| `VPG_LINKED_PROTEIN` | 2 | 151 | 151 | 151 |  |  |  |  | — |

## Features with no literature range (15)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`APHID_TRANSMISSION_FACTOR`, `COAT_PROTEIN`, `MOVEMENT_PROTEIN`, `MOVEMENT_PROTEIN_2`, `MULTIFUNCTIONAL_PROTEIN`, `P0_PROTEIN`, `P0_PROTEIN_2`, `P3_COAT_PROTEIN`, `P3_P5_FUSION_PROTEIN`, `P3_P5_FUSION_PROTEIN_2`, `P4_MOVEMENT_PROTEIN`, `RNA_DEPENDENT_RNA_POLYMERA`, `RNA_SILENCING_SUPPRESSOR`, `UNC4`, `VPG_LINKED_PROTEIN`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| FRAGMENT | `P3_P5_FUSION_PROTEIN_2` | fig|2420235.3.peg.5 | 204 aa vs 2420235 median 437 | orf_extent.py: COMPLETE_ORF_KEEP -- starts at Met, ends at a stop, 0 spare codons either way, so the 204 aa is the whole ORF in that genome and not a clipped call |
