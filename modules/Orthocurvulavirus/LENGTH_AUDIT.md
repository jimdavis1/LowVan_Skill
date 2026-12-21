# Length audit -- Orthocurvulavirus

Collections: `./collections/Orthocurvulavirus`

| feature | n | min | median | max | frag | giant | split | lit | reference |
|---|---|---|---|---|---|---|---|---|---|
| `CP` | 30 | 314 | 337 | 501 |  |  | 1 |  | PMID 41406013 |
| `ORF3` | 25 | 104 | 140 | 239 |  |  |  |  | PMID 41406013 |
| `RDRP` | 47 | 592 | 669 | 718 |  |  |  |  | PMID 41406013 |

## Findings

**Unresolved: 0.**

## Signed off (1)

Checked and accepted, with the reason. These still describe the
collections -- they are not suppressed, only answered.

| kind | feature | member | measurement | why it is correct |
|---|---|---|---|---|
| SPLIT | `CP` | 3068670 | 5x 328-375 aa + 9x 494-501 aa | Two genuine length classes in Rhizoctonia cerealis, 328-375 aa and 494-501 aa, and NOT a mixed bin: both are the dsRNA2 ORF2 capsid protein, differing only in whether the ORF runs through into the ORF3 region in a shared reading frame. Measured: every deposit at or above 460 aa aligns to the short form over its N-terminal ~300 residues (35.4-44.0% identity, E-50 to E-77) and its remaining ~190 residues match nothing -- not the short CP and not any ORF3. Those ~190 residues fall exactly where ORF3 sits in the two-ORF isolates. PMID 41406013 describes this arrangement directly: the dsRNA2 small ORFs are "situated in the same frame as or in frames different from the preceding large capsid protein-encoding ORFs". Splitting the bin would build two profile sets for one gene; downstream_ext (scan to stop) reproduces both forms from one set, which is why the module declares CP once at 314-501 aa. The two classes became visible only after four over-extended CTG/TTG-initiated deposits were re-anchored to their real ATG (363 -> 328 aa), which removed the 363 aa mode that had been bridging them. |
