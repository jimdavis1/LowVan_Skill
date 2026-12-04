# Length audit -- Alphatorquevirus

Collections: `./collections/Alphatorquevirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `ORF1` | 1672 | 621 | 760 | 843 |  |  |  |  | PMID 10423143 |
| `ORF2` | 107 | 104 | 150 | 202 |  |  | 1 |  | PMID 17686849 |
| `ORF3` | 38 | 101 | 115 | 147 |  |  | 1 |  | PMID 11500036 |
| `ORF3_LONG` | 9 | 171 | 187 | 187 |  |  |  |  | — |
| `ORF3_SHORT` | 8 | 54 | 57 | 65 |  |  |  |  | — |
| `ORF4` | 18 | 103 | 107 | 107 |  |  |  |  | PMID 11161277 |
| `UNC` | 12 | 104 | 121 | 185 |  |  | 1 |  | — |

## Features with no literature range (3)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`ORF3_LONG`, `ORF3_SHORT`, `UNC`

## Findings

**Unresolved: 0.**

## Signed off (3)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| SPLIT | `ORF2` | 68887 | 26x 128-156 aa + 4x 202-202 aa | 26x 128-156 aa and 4x 202 aa never co-occur: 0 of 107 genomes carry two ORF2 copies, so these are divergent forms of one locus and each gets its own PSSM. |
| SPLIT | `ORF3` | 2055263 | 3x 101-109 aa + 3x 142-147 aa | 101-109 aa and 142-147 aa never co-occur: no genome in taxon 2055263 carries two ORF3 copies, so these are divergent forms of one locus, each with its own PSSM. |
| SPLIT | `UNC` | 2809145 | 2x 104-107 aa + 3x 136-139 aa + 3x 174-185 aa | UNC is the uncharacterized grab-bag by construction; its length classes are separate orthogroups, one PSSM each. No literature range exists or should. |
