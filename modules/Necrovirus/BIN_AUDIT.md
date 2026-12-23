# Bin audit -- Necrovirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 0, signed off 0, paralogues 3, collections 10)

Protected pairs (not judged): P23/P82

## SPLIT -- 3 bin(s), 91 sequence(s)  (reported, not retired)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `MP1` | 25 | 73 | 2 groups, largest holds 68% of the bin -- this is more than one protein and resembles no named feature | One gene, two genus orthogroups. Alphanecrovirus 72-74 aa and Betanecrovirus 63-100 aa do not meet at 35% identity, but sit at the same offset from the coat protein start (Alpha -417, Beta -419) in every species measured. They contribute separate PSSMs to one feature; splitting the key would give one gene two annotation strings. |
| `MP2` | 22 | 65 | 2 groups, largest holds 68% of the bin -- this is more than one protein and resembles no named feature | Same as MP1: Alphanecrovirus 56 aa and Betanecrovirus 56-66 aa, the last ORF before the coat protein in both genera (offsets -195 and -226). Two orthogroups, one slot, one gene. |
| `P23` | 44 | 202 | 2 groups, largest holds 55% of the bin -- this is more than one protein and resembles no named feature | The two genera diverge across the whole replicase, not just the small proteins. P23 is an exact prefix of P82 in every genome measured, in both genera, and P82 does not split -- the group boundary is genus, not gene. |

Every collection is one protein and its own protein.

