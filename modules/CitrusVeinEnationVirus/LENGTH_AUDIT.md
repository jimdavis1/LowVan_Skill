# Length audit -- CitrusVeinEnationVirus

Collections: `/Users/jdavis/lowvan_scratch/dumps/Solemoviridae/work/CitrusVeinEnationVirus/collections/CitrusVeinEnationVirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `39_KDA_PROTEIN` | 23 | 354 | 354 | 354 |  |  |  |  | — |
| `APHID_TRANSMISSION_ASSOCIA` | 20 | 466 | 524 | 546 |  |  |  |  | — |
| `APHID_TRANSMISSION_PROTEIN` | 32 | 451 | 494 | 494 |  |  |  |  | — |
| `APHID_TRANSMISSION_PROTEIN_2` | 5 | 202 | 393 | 593 | 2 |  |  |  | — |
| `COAT_PROTEIN` | 10 | 208 | 208 | 208 |  |  |  |  | — |
| `COAT_PROTEIN_2` | 17 | 191 | 191 | 297 |  |  |  |  | — |
| `CP_RTP_PROTEIN` | 12 | 493 | 493 | 502 |  |  |  |  | — |
| `MAJOR_COAT_PROTEIN` | 17 | 194 | 197 | 209 |  |  |  |  | — |
| `P0_PROTEIN` | 4 | 247 | 247 | 247 |  |  |  |  | — |
| `P0_PROTEIN_2` | 6 | 313 | 314 | 314 |  |  |  |  | — |
| `P0_PROTEIN_3` | 12 | 330 | 330 | 330 |  |  |  |  | — |
| `P0_PROTEIN_4` | 4 | 331 | 336 | 344 |  |  |  |  | — |
| `P0_SUPPRESSOR_OF_RNA` | 10 | 300 | 300 | 300 |  |  |  |  | — |
| `P1_PROTEIN` | 68 | 739 | 813 | 908 |  |  |  |  | — |
| `P5_PROTEIN` | 10 | 717 | 717 | 717 |  |  |  |  | — |
| `RNA_DEPENDENT_RNA_POLYMERA` | 73 | 932 | 1274 | 1327 |  |  |  |  | — |
| `UNC14` | 1 | 324 | 324 | 324 |  |  |  |  | — |
| `UNC5_SHORT` | 6 | 193 | 193 | 193 |  |  |  |  | — |

## Features with no literature range (18)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`39_KDA_PROTEIN`, `APHID_TRANSMISSION_ASSOCIA`, `APHID_TRANSMISSION_PROTEIN`, `APHID_TRANSMISSION_PROTEIN_2`, `COAT_PROTEIN`, `COAT_PROTEIN_2`, `CP_RTP_PROTEIN`, `MAJOR_COAT_PROTEIN`, `P0_PROTEIN`, `P0_PROTEIN_2`, `P0_PROTEIN_3`, `P0_PROTEIN_4`, `P0_SUPPRESSOR_OF_RNA`, `P1_PROTEIN`, `P5_PROTEIN`, `RNA_DEPENDENT_RNA_POLYMERA`, `UNC14`, `UNC5_SHORT`

## Findings

**Unresolved: 0.**

## Signed off (2)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| FRAGMENT | `APHID_TRANSMISSION_PROTEIN_2` | fig|2057935.3.peg.3 | 202 aa vs 2057935 median 393 | orf_extent.py: MINOR_EXTENSION -- Met start, ends at a stop, 6 spare codons; a genuinely short form, not a clipped call. |
| FRAGMENT | `APHID_TRANSMISSION_PROTEIN_2` | fig|3377355.3.peg.4 | 203 aa vs 3377355 median 393 | orf_extent.py: MINOR_EXTENSION -- Met start, ends at a stop, 5 spare codons. |
