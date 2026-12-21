# Length audit -- RiceYellowMottleVirus

Collections: `/Users/jdavis/lowvan_scratch/dumps/Solemoviridae/work/RiceYellowMottleVirus/collections/RiceYellowMottleVirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CAPSID_PROTEIN` | 15 | 252 | 254 | 258 |  |  |  |  | — |
| `COAT_PROTEIN` | 70 | 239 | 239 | 240 |  |  |  |  | — |
| `MOVEMENT_PROTEIN` | 9 | 108 | 108 | 108 |  |  |  |  | — |
| `POLYPROTEIN` | 79 | 568 | 605 | 999 |  | 1 |  |  | — |
| `POLYPROTEIN_2` | 83 | 157 | 157 | 157 |  |  |  |  | — |
| `POLYPROTEIN_P2AB` | 76 | 942 | 999 | 1040 |  |  |  |  | — |
| `PX_PROTEIN` | 4 | 99 | 99 | 99 |  |  |  |  | — |
| `SILENCING_SUPPRESSOR` | 4 | 109 | 109 | 112 |  |  |  |  | — |
| `UNC4` | 2 | 122 | 122 | 122 |  |  |  |  | — |
| `UNC5` | 6 | 84 | 85 | 87 |  |  |  |  | — |

## Features with no literature range (10)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`CAPSID_PROTEIN`, `COAT_PROTEIN`, `MOVEMENT_PROTEIN`, `POLYPROTEIN`, `POLYPROTEIN_2`, `POLYPROTEIN_P2AB`, `PX_PROTEIN`, `SILENCING_SUPPRESSOR`, `UNC4`, `UNC5`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `POLYPROTEIN` | fig|31744.566.peg.2 | 999 aa vs 31744 median 605 | orf_extent.py: COMPLETE_ORF_KEEP -- starts at Met, ends at a stop, 2 spare codons 5p and 0 3p. The 999 aa is the whole ORF in that genome; the 605 aa median is the pre-shift product, and this genome deposits the fused form under the same name. |
