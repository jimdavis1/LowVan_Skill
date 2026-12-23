# Length audit -- Machlomovirus

Collections: `./collections/Machlomovirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CP` | 18 | 236 | 236 | 236 |  |  |  |  | — |
| `P111` | 54 | 965 | 965 | 965 |  |  |  |  | — |
| `P31` | 31 | 279 | 279 | 279 |  |  |  |  | PMID 27242072 |
| `P32` | 50 | 289 | 289 | 289 |  |  |  |  | — |
| `P50` | 40 | 438 | 438 | 438 |  |  |  |  | — |
| `P7A` | 2 | 68 | 68 | 68 |  |  |  |  | PMID 27242072 |
| `P7B` | 116 | 64 | 64 | 66 |  |  |  | 1 | PMID 27242072 |

## Features with no literature range (4)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`CP`, `P111`, `P32`, `P50`

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| LITERATURE | `P7B` | fig|3022814.3.extracted.116|Poaceae_Liege_machlomovirus_Heron|3022814.3.con.0001:3187-3387 extracted by tblastn to fig|12138.100.peg.6 (met offset +0) | 66 aa outside 64-64 aa (PMID 27242072) | Poaceae Liege machlomovirus p7b is 66 aa against the cited 64. PMID 27242072 treats Machlomovirus as monotypic, so 64 is MCMV length only and a length belongs to one species. The member is a full ORF from a CTG initiator to its own stop, qcov 1.00, first residue L -- the same non-canonical start as all 116 members. A second species, not a defect. Citation is model-found via Europe PMC, not curator-read. |
