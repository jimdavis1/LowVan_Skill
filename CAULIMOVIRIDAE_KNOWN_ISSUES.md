# Caulimoviridae — known issues and pitfalls

Written 24 December 2026, at the end of the build of `Caulimoviridae_G0`,
`Caulimoviridae_G1` and `Caulimoviridae_G2`. Everything below is measured, not
inferred. The decision record with the full tables is
`~/lowvan_scratch/caul/DECISIONS_FOR_JIM.md`.

## 1. The routing groups are the ICTV genera — but the names do not claim that

`route_groups.py` at the annotator's own blastn settings, cut at 150 bits, put
764 of 784 usable contigs into four components, and those components fall out
along the genera without being told them: G0 = Badnavirus 429 / Tungrovirus 28
/ Dioscovirus 2 / unassigned 38; G1 = Caulimovirus 199 / Ruflodivirus 2 /
unassigned 21; G2 = Soymovirus 31 (pure); G3 = Cavemovirus 9 / Solendovirus 5.

The modules are still named `G0..G2`, because two of the four were not a single
genus and a name that is right for half the modules is worse than one that
claims nothing. **Do not rename them to genera without re-counting membership.**

## 2. G3 did not cluster and is NOT shipped

`build_features.py` refused all three `Caulimoviridae_G3` features at `-m 5`
and again at `-m 2` — "Found 0 alignments to evaluate". *Cavemovirus* and
*Solendovirus* never put three members into one cluster at the 0.8 identity
floor. The only remaining path was single-sequence profiles (11 of 16), whose
`bit_cutoff` cannot be inherited and has to be measured against a foreign set.

By Jim's ruling of 24 Dec it was dropped. The build sits in
`~/lowvan_scratch/caul/_excluded/Caulimoviridae_G3/` and its 14 genomes are a
documented coverage gap. **Family coverage after the exclusion: 750 of 784
genomes (95.7%) in three modules on four reference contigs.**

If it is ever revived, the cutoffs are the work, not the profiles.

## 3. `bin_by_cluster.py` does not clear its output directory

Run it twice and BOTH runs' bins stay on disk under generated `_2` names. In G1
that produced 90 files for 45 collections, and `merge_split_orthogroups.py`
then reported 26 merges in perfect mirrored pairs (`UNC3 <- UNC23_2`,
`UNC3_2 <- UNC22`) — which reads as a real orthogroup split and is not one. The
sequence md5s were byte-identical.

`bins.json` is rewritten whole each run, so it is the authoritative count.
**Gate `len(bins.json) == ls *.fasta` before staging.** This bit three times in
one build (G1, then G2 and G3, when a background run's log lagged behind the
run itself and I re-launched it).

## 4. The bins are one gene per genus — bind by homology and by the GAP

After merging, G1 still held 32 bins for a seven-ORF virus. They are not an
accident of triage: over the six candidate ORF VI bins **all 15 pairs share
ZERO genomes**, and the same holds for the four capsid bins. One gene, split by
divergence across *Caulimovirus*, *Strawberry vein banding* and *Dahlia*.

Seeds = the bins with the most genomes that are pairwise non-homologous (best
blastp between representatives under 50 bits). Everything else goes to the seed
it hits best at >= 45 bits, provided the genome sets are disjoint. That bound
32 bins into 12.

Three bins reached no seed at all (UNC7 116 aa, UNC6 162 aa, UNC10 107 aa). The
evidence that placed them was **absence**: their genomes carry POL, MP, CP and
TAV but **0 of ORF III, ORF II and ORF VII**. And UNC7 and UNC6 co-occur in 14
genomes, so they are two genes in those genomes, not one gene twice. Lengths
116 / 162 / 107 against feature medians 129 / 159 / 96 forced the mapping.
Every graft was refused unless no genome would end up with two copies.

**Pitfall: homology alone leaves short, divergent genes unplaced, and the
annotation string will not place them either. The gap does.**

## 5. G0's genes had to be settled by POSITION

G0 holds Badnavirus and Tungrovirus together and both are small-ORF viruses:
ORF1 and ORF2 are 120–180 aa and look alike to any length test. Co-occurrence
says only which bins cannot be the same gene. The groups were placed by the
deposit's own ordinal on the contig — group 0 → peg.1 (79%) = ORF1, group 2 →
peg.2 (94%) = ORF2, group 1 → peg.3 (96%), median 1,866 aa = ORF3.

The ORF3 assignment is the control: position and length agree unprompted, and
the literature says the same (PMID 24005374, the 218.6 kDa polyprotein).

**This is the only module in the series where position decided a gene call.**
It is safe here because the family's organisation is fixed; do not generalise
it.

## 6. The fused ORF3 absorbed two deposit defects

`UNC3` and `UNC11` hit the polyprotein seed at 1,521 and 1,957 bits but shared
four genomes each, so the disjointness rule refused them. Measured, those
overlaps are records, not genes: in `2020956.3` the short member is **279 aa
against a median of 1,866** (a fragment), and in `647294.4` `peg.3` (1,170 aa)
and `peg.4` (771 aa) are **adjacent and sum to the full length** — one gene
called as two. One member per genome, longest kept, nothing under 55% of the
median: 321 of 337 kept, 16 named and dropped.

## 7. A 30-bit FLOOR was imposed under the half-lowest rule

The convention is `bit_cutoff` = half the lowest in-window winning score from
the annotator's trace. Over the 750-genome probe at bit 40 / coverage 0.40 that
rule puts **nine of the 22 features at 20–28 bits**, because these are small
proteins: G0 ORF1 is 143 aa and its lowest in-window winner scores 51.2.

A cutoff of 20 is blastp noise. A floor of 30 was applied and every departure is
recorded in D7 of the decision file. **If a later family shows the same
pattern, the floor needs to become a documented kit convention rather than a
per-build judgement.**

## 8. G0 ORF6 over-calls when the gate is low

Of its 215 calls at the probe cutoff, **165 carried no emitted length and 120
scored below the lowest in-window winner**. Its in-window scores jump from 57.4
(two calls) straight to 187.2. At the shipped cutoff it calls 52 genomes
against 30 collection members, which is acceptable — but it is the first
feature to raise if the module is ever re-measured.

## 9. `copynum_audit.py` has a 12,000 nt completeness floor

Caulimoviridae genomes are 7.1–9.8 kbp, so **every genome was skipped** and the
audit returned the vacuous verdict "every copy_num feature is called in every
complete genome" over a population of zero. The script takes an optional 5th
positional `min_nt`; this build used 6000.

**Any small-genome family will hit this.** Read the "skipped N under 12000 nt"
line before believing the verdict.

## 10. `copy_num` is set on 13 of 22 features, and G0 ORF1 was deliberately left off

Measured on complete routed genomes, one copy or none everywhere — never two.
Set: G0 ORF3; G1 ORF1–ORF6; G2 ORF1, ORF3, ORF4, ORF5, ORF6, ORF7.

G0 ORF1 reaches 87.1% overall, above the 0.85 line, but is **never called in 10
taxa (33 genomes), including taxon 1476909 with 18 genomes**. A feature absent
from whole taxa is not essential, and flagging 33 genomes to gain nothing is
the wrong trade. Left without `copy_num` and recorded here.

The rule applied, stated so the next family can follow it: **a feature earns
`copy_num` when it is called in >= 85% of complete routed genomes, is never
found twice in one genome, and is not entirely absent from any taxon of five or
more genomes.** G0 ORF1 fails only the third clause. The remaining
never-called genomes — 8 of 497 for G0 ORF3, 2–9 of 222 per feature for G1,
2–3 of 31 for G2 — are flagged as missing an essential feature, which is the
honest signal and not a defect to tune away.

Expect the exemplar-level coverage page to look worse than the module run:
`evaluate_coverage.py` scores the 95%-identity exemplars, which are by
construction the divergent genomes. G1 reads 23 good / 13 poor over 36
exemplars where the module's own 222 genomes read 91% good.

G0 ORF4–ORF7 carry the Tungrovirus names from the deposits (`p46`, `P24`,
`p12`, `p194`) — RTBV's four-ORF organisation sitting inside a mostly-Badnavirus
module. They are present in a subset and earn no `copy_num` by rate alone.

## 11. Met-start was measured, not assumed

I had planned `require_met_start: 0` on G0 ORF1 from PMID 22160939's non-AUG
claim for BSV. **The deposits say 266 of 266 start with M.** Measured rates put
every feature at >= 98% except G0 ORF4 (94.5%) and G0 ORF7 (86.4%), which are
the only two built with the gate off.

**The literature claim was about one species; the module spans 111 taxa.**

## 12. All citations are model-found

Every PMID on the Caulimoviridae pages sits in `PMID_claude_generated`. Nothing
here has been read by a person. The module must not ship without Jim's
approval of that.
