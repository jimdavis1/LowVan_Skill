# Orthocurvulavirus -- deposits the module does not call, and why

`install_module.py` reports an UNASSIGNED pool for this module. Every member of
it was identified individually. **None is a protein the module is missing.**

## 45 polymerase-named deposits outside the RDRP collection

| n | what they are | disposition |
|---|---|---|
| 42 | RdRp FRAGMENTS, 135-494 aa, against a literature window of 592-718 aa | excluded by the explicit window |
| 2 | `980634.55`, `980634.60`, both 606 aa | full length, but each carries an ambiguous (X) residue; dropped before the final build so no profile models an N gap. 45 other full-length RdRps remain, including 12 more at 606 aa |
| 1 | `3068670.24`, 716 aa | NOT excluded -- superseded. Its deposited start is a TTG the contig carries no ATG at; the re-anchored 709 aa form IS in the collection (see build notes section 10) |

The 42 fragments break down as the partial deposits identified at triage:

- **~30 Heterobasidion RNA virus 6 records at 201-224 aa**, submitted for
  phylogeny. Their genome records are below 1,000 nt and were never fetched as
  contigs, so they are not genomes either.
- **3 Curvularia thermal tolerance virus records at 363 aa** on 1089 nt
  contigs -- 363 codons exactly, the bare ORF with no UTR. blastp places them
  at RdRp residues 206-568 at 61% identity over the full query.
- **The CThTV split RdRp**, 371 aa (residues 3-343) + 282 aa (residues
  343-588), which PMID 41406013 independently attributes to "the deletion of a
  nucleotide at map position 1,227 or 1,278".
- **`1803570.3`, 428 aa**, Lactarius rufus TP2: RdRp residues 1-403 at 99.8%
  identity, a truncated deposit on a 1,286 nt contig.
- **`980634.3` 494 aa and `980634.75` 434 aa**: RdRps running off the end of a
  1,556 nt and a 1,368 nt contig. The module calls these at 493 and 433 aa,
  reproducing the submitters' own truncated proteins, and
  `viral_genome_quality.pl` flags both as too short -- correctly.

None of these is a singleton string hiding a real protein, which is what the
UNASSIGNED warning exists to catch. They are one protein, deposited partially.

## 11 ORF3 sequences with no profile

ORF3 has no cross-species homology (build notes section 4): 25 extracted
sequences give 11 clusters at 80% identity and still 11 at 30%. Four clusters
reach the `-m 2` floor and build; the other 11 sequences are one-per-species
and cannot. They are left in the collection as provenance and are the reason
ORF3 self-recall is 13 of 25 rather than higher.

This is a documented limit of the taxon, not of the build, and it is why ORF3
carries no `copy_num`.

## The `ship_module.py` UNASSIGNED warning is expected here

`ship_module.py` reports `51 features / 31 uniq / 6 not already called` under
`putative RNA-dependent RNA polymerase` and `4 / 2 / 2` under `putative
replicase`, and tells you to run `filter_unchar.py`. **Do not.** The warning is
generic: it counts unassigned strings and cannot read this file.

Re-measured 21 Dec 2026, the full uncalled set under those two strings is 26
unique sequences and every one is in the table above:

| n | length | what |
|---|---|---|
| 19 | 215 aa | *Orthocurvulavirus annosi* (Heterobasidion RNA virus 6) phylogeny submissions |
| 3 | 363 aa | *O. curvulariae* (CThTV) bare-ORF fragments, RdRp residues 206-568 |
| 2 | 371 + 282 aa | the CThTV split RdRp. Confirmed structurally: a blastx of contig `421976.20` against the RDRP collection gives two HSPs, nt 341-1228 and 1227-1964, **in different frames** — the single-nucleotide deletion PMID 41406013 describes |
| 1 | 494 aa | `980634.3`, running off a 1,556 nt contig end |
| 1 | 272 aa | `421976.10` fragment |

`putative` goes to UNASSIGNED by design and must be earned back by homology;
25 of the 31 unique sequences were, and these 26 are partial deposits of a
protein the module already calls.
