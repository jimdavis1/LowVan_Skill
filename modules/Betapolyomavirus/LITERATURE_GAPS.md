# Literature proteins vs BV-BRC calls — Betapolyomavirus

Collections are built from deposited strings, so a protein that is
real biology but unannotated in these genomes is invisible to the
build. This records what was probed for and what was found.

| protein | deposits | verdict | binds to | source | note |
|---|---|---|---|---|---|
| LT | 2738 | PRESENT | LT, NOT_MODELLED, UNASSIGNED, DISCARDED | Berk & Sharp 1978 PMID 206891 |  |
| sT | 2370 | PRESENT | ST, NOT_MODELLED, UNASSIGNED | PMID 206891 |  |
| 17kT | 0 | ABSENT | — | Zerrahn 1993 PMID 8223482 |  |
| T' | 0 | ABSENT | — | Trowbridge & Frisque 1995 PMID 9222358 |  |
| truncTAg | 4 | RECOGNISED | DISCARDED | Abend 2009 PMID 19264611 |  |
| agnoprotein | 2101 | PRESENT | AGNO, UNASSIGNED, DISCARDED | Jay 1981 PMID 6262654 |  |
| VP1 | 7130 | PRESENT | VP1, NOT_MODELLED, UNASSIGNED | PMID 205802 |  |
| VP2 | 2469 | PRESENT | VP2, NOT_MODELLED, UNASSIGNED, DISCARDED | PMID 3031509 |  |
| VP3 | 2305 | PRESENT | VP3, NOT_MODELLED, UNASSIGNED | PMID 27093155 |  |
| SV40-type VP4 (not carried) | 0 | ABSENT | — | Daniels 2007 PMID 17658947 -- contested, not carried |  |

## Curator decisions, 1 Dec 2026

- **Large T stays literature-only.** Junctions are carried only from published maps by alignment; a genome's own GenBank join is a submitter's claim and is never used to place one. Where no published junction reaches, large T is left uncalled and the coverage audit says so.
- **Agnoprotein cutoff stays.** Agnoprotein is claimed only where a paper shows the protein (SV40, BK, JC). The homologous ORFs of SV12, baboon, chimpanzee and cercopithecine polyomaviruses score 98-100.5 bits against 119.8-141.8 for the three established species and are not called; add them when a paper shows the protein.
