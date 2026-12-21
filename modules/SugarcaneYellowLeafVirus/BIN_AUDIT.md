# Bin audit -- SugarcaneYellowLeafVirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 3, signed off 3, paralogues 0, collections 15)

## FRAGMENT -- 3 bin(s), 150 sequence(s)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `COAT_PROTEIN` | 25 | 196 | partial of APHID_TRANSMISSION_FACTOR (100.0% id over 29% of APHID_TRANSMISSION_FACTOR) -- identity only, no co-deposit to confirm it | Readthrough architecture, not a fragment: the coat protein is the TERMINATED product and APHID_TRANSMISSION_FACTOR reads through its stop. Measured -- in 8 of 8 genomes the coat protein ends at exactly the codon carrying the readthrough protein internal stop (4140/4141, 4169/4170, 4235/4236 ...), and 17 genomes deposit BOTH proteins, which is the co-deposit this finding says it lacks. |
| `MULTIFUNCTIONAL_PROTEIN` | 119 | 650 | partial of RNA_DEPENDENT_RNA_POLYMERA (94.5% id over 62% of RNA_DEPENDENT_RNA_POLYMERA) -- identity only, no co-deposit to confirm it | -1 frameshift architecture, not a fragment: this is the PRE-SHIFT product (P1) and RNA_DEPENDENT_RNA_POLYMERA is the P1-P2 fusion that continues past it in a second frame. Measured -- all 116 fusion members return two tblastn HSPs in DIFFERENT frames against their own genome while all 115 of these return ONE, and 111 genomes deposit BOTH proteins, which is the co-deposit this finding says it lacks. 94.5% identity over 62% is exactly what a frameshift pair predicts. |
| `P3_COAT_PROTEIN` | 6 | 207 | partial of P3_P5_FUSION_PROTEIN (100.0% id over 31% of P3_P5_FUSION_PROTEIN) -- identity only, no co-deposit to confirm it | Same readthrough architecture against P3_P5_FUSION_PROTEIN: the coat protein terminates at the leaky stop that the readthrough form reads through. 100% identity over 31% is what readthrough predicts, not a clipped call. |

