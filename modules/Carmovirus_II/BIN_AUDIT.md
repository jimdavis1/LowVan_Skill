# Bin audit -- Gammacarmovirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 3, signed off 3, paralogues 1, collections 6)

## FRAGMENT -- 3 bin(s), 325 sequence(s)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `MP1` | 99 | 67 | partial of P14 (98.5% id over 51% of P14) -- identity only, no co-deposit to confirm it | Expected. P14 is the MP1 readthrough product, not a bin that swallowed MP1. In 11987.102 p7A is 66 aa, p7B is 62 aa, and p14 is 130 aa = p7A + the suppressed codon + one residue + p7B, in one frame; the same genome deposits all three. The codon under the X is TAG in 10 of 12 p14 deposits and TGA in 2, measured on the contigs. MP1 is the pre-readthrough form and is protected as the readthrough partner. |
| `MP2` | 104 | 62 | partial of P14 (100.0% id over 48% of P14) -- identity only, no co-deposit to confirm it | Expected, same locus as the MP1 finding. MP2 is a separate Met-started ORF nested in frame inside P14, beginning two codons after the MP1 stop, which is why it matches P14 at 100% identity over its C-terminal half. All three are deposited together in the same genomes; the length windows (MP1 59-80, MP2 53-116, P14 122-137) separate them. |
| `PRERT` | 122 | 238 | partial of RDRP (100.0% id over 34% of RDRP) -- identity only, no co-deposit to confirm it | Same measurement as CP, on the same genomes. 12 groups at 50% id / 70% cov, every one of them one or two taxids; three of them are Hibiscus chlorotic ringspot isolates alone, which is within-species divergence. This module spans two genera whose replicase diverges across its whole length, so the group boundary is species, not gene. PRERT is an exact prefix of RDRP in every genome and RDRP is protected as the readthrough partner. |

## SPLIT -- 1 bin(s), 168 sequence(s)  (reported, not retired)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `CP` | 168 | 354 | 5 groups, largest holds 39% of the bin -- this is more than one protein and resembles no named feature | Species-level divergence of one gene, not a mixed bin. Reclustered at 50% id / 70% cov it gives 7 groups and EVERY group is one to three closely related taxids: (Cowpea mottle + Soybean yellow mottle), (Melon necrotic spot + Cucurbit carmovirus), (Turnip crinkle + Cardamine chlorotic fleck), Hibiscus chlorotic ringspot alone, (Betacarmovirus iridis + Japanese iris necrotic ring), Pea stem necrosis alone, Hibiscus betacarmovirus alone. No group mixes distant species, and the length range is 330-400 aa throughout. The groups contribute separate PSSMs to one feature. |

