# Bin audit -- Umbravirus

Does every collection hold ONE protein, and its OWN protein?

**Unresolved: 0**  (defects 0, signed off 0, paralogues 1, collections 3)

Protected pairs (not judged): ORF1/RDRP, ORF3/ORF4

## SPLIT -- 1 bin(s), 93 sequence(s)  (reported, not retired)

| bin | n | median aa | finding | signed off |
|---|---|---|---|---|
| `ORF1` | 93 | 315 | 8 groups, largest holds 42% of the bin -- this is more than one protein and resembles no named feature | Species-level divergence of one gene, not a mixed bin. ORF1 is defined by architecture, not by similarity: it is the 5'-proximal ORF and the collinear pre-shift part of RDRP, so every member is a prefix of its own genome's frameshift construct by construction. Reclustering at 50% id / 70% cov gives 12 groups and EVERY group is one or two closely related taxids (193120+2301725, 68033+2950848, 47740+1538549, 1817526+2950853, then seven singletons) -- no group mixes distant species. This genus spans ~20 species and ORF1 is its fastest-diverging protein; the groups contribute separate PSSMs to one feature. |

Every collection is one protein and its own protein.

