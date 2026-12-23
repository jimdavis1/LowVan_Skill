# Bin audit -- Luteovirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 1, signed off 1, paralogues 1, collections 7)

## FRAGMENT -- 1 bin(s), 738 sequence(s)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `CP` | 738 | 200 | partial of CPRT (99.5% id over 31% of CPRT) -- identity only, no co-deposit to confirm it | Expected. CPRT is the amber readthrough of CP, built from the CP references themselves, so CP is an exact prefix of CPRT in every genome that carries one -- 99.5% identity over 30% of CPRT is that prefix, not a fragment bin. The readthrough codon is TAG in 250 of 250 genomes the builder solved, and in 271 of 271 CP/CP-RTD deposit pairs measured on their contigs (DECISIONS_FOR_JIM.md T11). CP is protected as the readthrough partner. |

## SPLIT -- 1 bin(s), 289 sequence(s)  (reported, not retired)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `P1` | 289 | 340 | 6 groups, largest holds 63% of the bin -- this is more than one protein and resembles no named feature | Species-level divergence of one gene, not a mixed bin. Reclustered at 50% id / 70% cov it gives 7 groups and every one is a single species complex: Barley yellow dwarf and its Luteovirus pashordei/pavhordei isolates (180), Soybean dwarf virus with Luteovirus glycinis (62), the Prunus-infecting luteoviruses -- peach, cherry, mume (22), Nectarine stem pitting with Almond luteovirus 1 (21), Blueberry virus L (8), a second Barley yellow dwarf group (3), Flumine luteovirus 3 (1). No group mixes distant species and the length range is 308-364 aa throughout. The groups contribute separate PSSMs to one feature. |

