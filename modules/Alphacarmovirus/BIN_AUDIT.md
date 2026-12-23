# Bin audit -- Alphacarmovirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 1, signed off 1, paralogues 0, collections 5)

## FRAGMENT -- 1 bin(s), 88 sequence(s)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `PRERT` | 88 | 244 | partial of RDRP (100.0% id over 32% of RDRP) -- identity only, no co-deposit to confirm it | Expected, and confirmed by co-deposit. RDRP is the amber readthrough of PRERT, so PRERT is an exact prefix of RDRP wherever both are carried -- 100% identity over 32% of RDRP is that prefix, not a fragment bin. Measured 22 Dec 2026: 85 genomes deposit both a PRERT and an RDRP, and PRERT is an EXACT string prefix of RDRP in 85 of 85 pairs. The audit reported "no co-deposit to confirm it" because its co-deposit test matches on the .peg. id form only and the Alphacarmovirus collections also carry .extracted. and .rt. ids. RDRP is protected as the readthrough partner. |

