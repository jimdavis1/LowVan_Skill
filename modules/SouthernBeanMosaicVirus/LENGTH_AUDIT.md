# Length audit -- SouthernBeanMosaicVirus

Collections: `/Users/jdavis/lowvan_scratch/dumps/Solemoviridae/work/SouthernBeanMosaicVirus/collections/SouthernBeanMosaicVirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CAPSID_PROTEIN` | 13 | 229 | 266 | 279 |  |  |  |  | — |
| `MOVEMENT_PROTEIN` | 13 | 147 | 148 | 162 |  |  |  |  | — |
| `MOVEMENT_PROTEIN_2` | 1 | 160 | 160 | 160 |  |  |  |  | — |
| `MOVEMENT_PROTEIN_3` | 2 | 185 | 185 | 185 |  |  |  |  | — |
| `P10_PROTEIN` | 2 | 95 | 95 | 96 |  |  |  |  | — |
| `P8_PROTEIN` | 3 | 73 | 74 | 74 |  |  |  |  | — |
| `POLYPROTEIN_P2A` | 11 | 571 | 575 | 956 |  | 1 |  |  | — |
| `POLYPROTEIN_P2AB` | 12 | 956 | 962 | 962 |  |  |  |  | — |
| `UNC2` | 6 | 88 | 88 | 109 |  |  |  |  | — |
| `UNC7` | 2 | 122 | 122 | 122 |  |  |  |  | — |

## Features with no literature range (10)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`CAPSID_PROTEIN`, `MOVEMENT_PROTEIN`, `MOVEMENT_PROTEIN_2`, `MOVEMENT_PROTEIN_3`, `P10_PROTEIN`, `P8_PROTEIN`, `POLYPROTEIN_P2A`, `POLYPROTEIN_P2AB`, `UNC2`, `UNC7`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `POLYPROTEIN_P2A` | fig|196398.10.peg.2 | 956 aa vs 196398 median 575 | orf_extent.py: MINOR_EXTENSION -- Met start, ends at a stop, 12 spare codons (1.3% of its length). A real full-length deposit, not a merged call. |
