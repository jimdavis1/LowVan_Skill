# Length audit -- Alphacarmovirus

Collections: `./collections/Alphacarmovirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CP` | 193 | 334 | 345 | 351 |  |  |  |  | — |
| `MP1` | 111 | 55 | 62 | 106 |  | 2 |  |  | — |
| `MP2` | 86 | 56 | 84 | 114 |  |  |  |  | — |
| `PRERT` | 88 | 234 | 244 | 257 |  |  |  |  | — |
| `RDRP` | 85 | 756 | 763 | 777 |  |  |  |  | — |

## Features with no literature range (5)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`CP`, `MP1`, `MP2`, `PRERT`, `RDRP`

## Findings

**Unresolved: 0.**

## Signed off (2)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `MP1` | fig|676234.3.peg.3 | 106 aa vs 676234 median 62 | Macanavirus carries the long ORF of the double gene block FIRST: on its own contig peg.3 runs 2203-2520 (106 aa) and peg.4 runs 2525-2692 (56 aa), consecutive and non-overlapping, so by gene order the 106 aa protein is MP1. Every other genus in this module has the short ORF first. Two genomes, one genus; the length is real, not a merged call -- it maps to the contig as a single HSP over its full length. |
| GIANT | `MP1` | fig|676234.8.extracted.88|Furcraea_necrotic_streak_virus_Cauca|676234.8.con.0001:2203-2523 extracted by tblastn to fig|676234.3.peg.3 (met offset +0) | 106 aa vs 676234 median 62 | Same protein as fig|676234.3.peg.3, extracted from the sister genome at identical coordinates. |
