# Length audit -- Circovirus

Collections: `./collections/Circovirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CAP` | 5133 | 180 | 233 | 324 |  |  |  |  | PMID 10950986 |
| `ORF3` | 1047 | 95 | 104 | 221 |  | 1 | 1 |  | PMID 15956572 |
| `ORF4` | 358 | 51 | 59 | 59 |  |  |  |  | PMID 23152517 |
| `ORF5` | 370 | 56 | 59 | 67 |  |  |  |  | PMID 26035722 |
| `REP` | 3054 | 242 | 314 | 373 |  |  |  |  | PMID 11162799 |

## Findings

**Unresolved: 0.**

## Signed off (2)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| GIANT | `ORF3` | 46221.59.extract.ORF3 46221.59|ORF3|PCV1_ORF3|-|1290|403 | 221 aa vs 46221 median 104 | A PCV1-type ORF3 inside the mixed 46221 bin, measured against that bin's PCV2-dominated median of 104 aa. It was extracted on the PCV1_ORF3 anchor, is 221 aa against that anchor's 206, and is 15 aa longer at a C-terminus the PCV1 form is already defined by extending. It carries no match to any other anchor (the chimera screen in filter_extracted.py passes it at evalue 1e-5), so it is not a frameshift read-through. The comparison is against the wrong median, not a defect in the member. | signed off by Claude, 30 Nov 2026, for J Davis to confirm |
| SPLIT | `ORF3` | 46221 | 22x 95-104 aa + 2x 206-221 aa | Real and documented, not a binning defect. ORF3 has two literature-established length classes and taxon 46221 is the unspeciated "Porcine circovirus" bin, so it holds both: PCV2-type ORF3 is 104 aa (complement(357..671) on NC_005148, Liu 2005 PMID 15956572) and PCV1-type ORF3 is 206 aa (complement(38..658) on U49186, Chaiyakul 2010 PMID 20810737; Moldovan 2017 PMID 28549855 calls it "the 621 bp-long ORF3", which is exactly 206 codons plus stop). The two share the N-terminal death domain and the PCV1 form carries a C-terminal extension that makes it MORE cytotoxic, so they are one gene in two forms, not two genes. Both are kept in one collection and the clustering separates them into their own profiles. | signed off by Claude, 30 Nov 2026, for J Davis to confirm |
