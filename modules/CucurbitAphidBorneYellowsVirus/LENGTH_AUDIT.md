# Length audit -- CucurbitAphidBorneYellowsVirus

Collections: `/Users/jdavis/lowvan_scratch/dumps/Solemoviridae/work/CucurbitAphidBorneYellowsVirus/collections/CucurbitAphidBorneYellowsVirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `APHID_TRANSMISSION_PROTEIN` | 18 | 601 | 612 | 672 |  |  |  |  | — |
| `COAT_PROTEIN` | 15 | 201 | 204 | 206 |  |  |  |  | — |
| `COAT_PROTEIN_2` | 145 | 195 | 201 | 206 |  |  |  |  | — |
| `LUTEO_PO` | 3 | 250 | 250 | 250 |  |  |  |  | — |
| `MOVEMENT_PROTEIN` | 150 | 136 | 175 | 193 |  |  |  |  | — |
| `P0_PROTEIN` | 5 | 239 | 239 | 239 |  |  |  |  | — |
| `P0_PROTEIN_2` | 2 | 246 | 246 | 247 |  |  |  |  | — |
| `P0_PROTEIN_3` | 8 | 251 | 256 | 256 |  |  |  |  | — |
| `P0_PROTEIN_4` | 9 | 232 | 246 | 247 |  |  |  |  | — |
| `P0_PROTEIN_5` | 32 | 261 | 261 | 263 |  |  |  |  | — |
| `P0_PROTEIN_6` | 25 | 249 | 249 | 254 |  |  |  |  | — |
| `P0_PROTEIN_7` | 2 | 252 | 252 | 253 |  |  |  |  | — |
| `P0_PROTEIN_8` | 2 | 247 | 247 | 247 |  |  |  |  | — |
| `P0_PROTEIN_9` | 110 | 238 | 238 | 243 |  |  |  |  | — |
| `P1_P2_FUSION_PROTEIN` | 236 | 739 | 1060 | 1143 |  |  |  |  | — |
| `P1_PROTEIN` | 225 | 606 | 635 | 717 |  |  |  |  | — |
| `P3A_PROTEIN` | 36 | 43 | 45 | 92 |  | 1 |  |  | — |
| `P3_P5_FUSION_PROTEIN` | 202 | 471 | 671 | 738 |  |  |  |  | — |
| `P3_P5_FUSION_PROTEIN_2` | 3 | 681 | 682 | 682 |  |  |  |  | — |
| `P3_P5_READTHROUGH_PROTEIN` | 2 | 659 | 659 | 660 |  |  |  |  | — |
| `P3_P5_READTHROUGH_PROTEIN_2` | 9 | 663 | 664 | 682 |  |  |  |  | — |
| `P4_PROTEIN` | 37 | 151 | 156 | 161 |  |  |  |  | — |
| `UNC19` | 1 | 253 | 253 | 253 |  |  |  |  | — |
| `VIRAL_SUPPRESSOR_OF_RNA` | 1 | 252 | 252 | 252 |  |  |  |  | — |

## Features with no literature range (24)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`APHID_TRANSMISSION_PROTEIN`, `COAT_PROTEIN`, `COAT_PROTEIN_2`, `LUTEO_PO`, `MOVEMENT_PROTEIN`, `P0_PROTEIN`, `P0_PROTEIN_2`, `P0_PROTEIN_3`, `P0_PROTEIN_4`, `P0_PROTEIN_5`, `P0_PROTEIN_6`, `P0_PROTEIN_7`, `P0_PROTEIN_8`, `P0_PROTEIN_9`, `P1_P2_FUSION_PROTEIN`, `P1_PROTEIN`, `P3A_PROTEIN`, `P3_P5_FUSION_PROTEIN`, `P3_P5_FUSION_PROTEIN_2`, `P3_P5_READTHROUGH_PROTEIN`, `P3_P5_READTHROUGH_PROTEIN_2`, `P4_PROTEIN`, `UNC19`, `VIRAL_SUPPRESSOR_OF_RNA`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `P3A_PROTEIN` | fig|1862685.9.peg.4 | 92 aa vs 1862685 median 45 | orf_extent.py: MINOR_EXTENSION -- Met start, ends at a stop, 4 spare codons. |
