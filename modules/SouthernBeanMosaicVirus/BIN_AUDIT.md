# Bin audit -- SouthernBeanMosaicVirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 1, signed off 1, paralogues 0, collections 10)

## FRAGMENT -- 1 bin(s), 3 sequence(s)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `P8_PROTEIN` | 3 | 74 | partial of POLYPROTEIN_P2A (100.0% id over 13% of POLYPROTEIN_P2A) -- identity only, no co-deposit to confirm it | VPg mature peptide, not a clipped call. All 3 members are mat_peptide deposits lying at residues 498-571 of the 571 aa POLYPROTEIN_P2A -- its C-terminus -- at 100% identity. The 503-526 unused upstream codons are the rest of the polyprotein ORF, which is what a cleavage product must look like; orf_extent cannot judge a mat peptide, since it is never its own ORF. |

