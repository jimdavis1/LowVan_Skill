# Literature proteins vs BV-BRC calls — Alphapolyomavirus

Collections are built from deposited strings, so a protein that is
real biology but unannotated in these genomes is invisible to the
build. This records what was probed for and what was found.

| protein | deposits | verdict | binds to | source | note |
|---|---|---|---|---|---|
| LT | 540 | PRESENT | LT, DISCARDED, UNASSIGNED, ALTO | Berk & Sharp 1978 PMID 206891 |  |
| sT | 473 | PRESENT | ST, UNASSIGNED | PMID 206891 |  |
| MT | 57 | RECOGNISED | NOT_MODELLED | Treisman 1981 PMID 6286820 |  |
| ALTO | 54 | PRESENT | ALTO, UNASSIGNED | Carter 2013 PMID 23847207 |  |
| 57kT | 0 | ABSENT | — | Shuda 2008 PMID 18812503 |  |
| VP1 | 562 | PRESENT | VP1, NOT_MODELLED, DISCARDED, UNASSIGNED | PMID 205802 |  |
| VP2 | 324 | PRESENT | VP2, UNASSIGNED, NOT_MODELLED | PMID 3031509 |  |
| VP3 | 181 | PRESENT | VP3, UNASSIGNED, NOT_MODELLED | PMID 27093155 |  |

## Curator decisions, 1 Dec 2026

- **Large T stays literature-only.** Junctions are carried only from published maps by alignment; a genome's own GenBank join is a submitter's claim and is never used to place one. Where no published junction reaches, large T is left uncalled and the coverage audit says so.
- **VP3 on Merkel cell polyomavirus is accepted as a stated limit.** MCPyV makes no VP3 (PMID 23990782), but its VP2 region scores 338 bits against genuine VP3s of 153-481 and no cutoff separates it. The feature is kept because it is called correctly on the rest of the genus; read VP3 on an MCPyV genome as a reading frame, not a protein.
