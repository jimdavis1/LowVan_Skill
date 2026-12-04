# Length audit -- Lambdatorquevirus

Collections: `./collections/Lambdatorquevirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `ORF1` | 61 | 455 | 462 | 513 |  |  |  |  | PMID 24091363 |
| `ORF2` | 35 | 93 | 95 | 108 |  |  |  |  | PMID 24091363 |
| `ORF3` | 46 | 73 | 85 | 173 |  | 3 | 2 |  | PMID 24091363 |
| `UNC` | 22 | 67 | 73 | 83 |  |  |  |  | — |

## Features with no literature range (1)

Not a defect. It records that these have been checked for internal
consistency only, so that what is verified stays distinguishable
from what has merely not failed yet.

`UNC`

## Findings

**Unresolved: 0.**

## Signed off (5)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| SPLIT | `ORF3` | 2012677 | 2x 107-107 aa + 8x 154-154 aa | 73-86 aa and 107-173 aa classes never co-occur: 0 of 46 genomes carry two ORF3 copies, so these are divergent forms of one locus across clades, each with its own PSSM. |
| GIANT | `ORF3` | fig|3020418.27.peg.4 | 129 aa vs 3020418 median 73 | The 129-173 aa members are a coherent length class across several genomes, not ragged singletons; multiplicity makes them a FORM. |
| GIANT | `ORF3` | fig|3020418.61.peg.4 | 153 aa vs 3020418 median 73 | The 129-173 aa members are a coherent length class across several genomes, not ragged singletons; multiplicity makes them a FORM. |
| GIANT | `ORF3` | fig|3020418.36.peg.4 | 173 aa vs 3020418 median 73 | The 129-173 aa members are a coherent length class across several genomes, not ragged singletons; multiplicity makes them a FORM. |
| SPLIT | `ORF3` | 3020418 | 14x 73-86 aa + 4x 108-173 aa | Same measurement: mutually exclusive length classes, one locus. |
