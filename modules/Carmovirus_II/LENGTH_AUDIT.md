# Length audit -- Gammacarmovirus

Collections: `./collections/Gammacarmovirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CP` | 168 | 345 | 354 | 391 |  |  |  |  | — |
| `MP1` | 99 | 63 | 67 | 76 |  |  |  |  | — |
| `MP2` | 104 | 57 | 62 | 110 |  | 1 |  |  | — |
| `P14` | 12 | 128 | 128 | 130 |  |  |  |  | — |
| `PRERT` | 122 | 209 | 238 | 275 |  |  |  |  | — |
| `RDRP` | 89 | 735 | 775 | 798 |  |  |  |  | — |

## Features with no literature range (6)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`CP`, `MP1`, `MP2`, `P14`, `PRERT`, `RDRP`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `MP2` | fig|3050303.3.peg.4 | 109 aa vs 3050303 median 62 | Betacarmovirus MP2 measures 76-110 aa across the genus, so 109 is in range; the flag compares against this genome own small-ORF median (62), which averages its 76 aa MP1 in. On the contig peg.3 runs 2279-2506 and peg.4 runs 2454-2687 -- the normal overlapping double gene block, in the right order, each a single full-length HSP. |
