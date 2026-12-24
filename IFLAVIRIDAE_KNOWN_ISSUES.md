# Iflaviridae — known issues and pitfalls

Written 24 December 2026, during the build of `Iflaviridae_G0`, `G1`, `G2`,
`G3`, `G5` and `G15`. Everything below is measured. The decision record is
`~/lowvan_scratch/ifla/DECISIONS_FOR_JIM.md`; the citations are in
`~/lowvan_scratch/ifla/LITERATURE.md`.

## 1. The family is ONE gene, and triage will not tell you that

Every classified iflavirus genome is a single ORF encoding one polyprotein of
roughly 2,850–2,990 aa (PMID 28382900, PMID 21939663, PMID 34705109,
PMID 34075444). Counted over the dump: 515 of G0's 630 genomes deposit exactly
one protein, and in G2 and G15 `polyprotein` is the ONLY deposited string.

Triage still cut G0 into **28 bins**. Every one of them carries `polyprotein`
as its modal label and sits at 2,700–3,100 aa. They are one gene split by
divergence — the same shape as Caulimoviridae G1, where six candidate bins
shared zero genomes.

**Do not read a bin count as a gene count in this family.** Fuse, one member
per genome, longest kept, nothing under 60% of the fused median.

## 2. Everything the fuse drops is a deposited mature peptide

26 drops in G0 and 11 in G3, and every one is a `mat_peptide` record sitting
beside the full-length call in the same genome. `1675864.3` deposits the
polyprotein (3,185 aa) AND eight mature peptides of 63–1,218 aa.

They are real cleavage products — the polyprotein is processed into VP1–VP4, a
helicase/AAA-ATPase, protease 2A and a 3C-like cysteine protease
(PMID 21939663, PMID 25557929). **No mature peptide is declared**, because
LowVan needs cleavage SITES with literature coordinates and no paper found
gives them for a species in these routing groups. The deposits are where that
work would start.

## 3. 70 routing components, and one holds two thirds of the family

`route_groups.py` at 150 bits produced **70 components from 396 exemplars**,
44 of them singletons. Six modules hold 803 of 949 kept contigs (84.6%).

**G0 needs 23 reference contigs against a budget of 25** — the largest
reference set in this series, and the reason its probe run took 20 minutes for
803 genomes. A family that routes this way will be slower at every annotation
step; budget for it.

Routing does NOT recover genera here, unlike Caulimoviridae. ICTV has assigned
almost nothing in this family: 565 of G0's 630 genomes are `Iflavirus`, one
genus, and most of the rest are unassigned. The split is divergence.

## 4. The Met-start gate costs 42 genomes outright

Because each module declares ONE feature, a genome whose polyprotein is refused
comes back with **nothing**. At the probe cutoffs 42 of 803 (5.2%) called no
feature, every one rejected by `require_met_start`.

Measured by walking the contig in frame from each rejected start: a Met does
exist downstream in 27 of the 30 resolvable cases, but 11–60 codons away —
taking it would truncate the N-terminus. 19 of the 42 start within 12 nt of
the contig edge, where the AUG is off the 5' end of the record.

**The default kept is: gate on, 42 genomes declared as a gap.** It never
fabricates (`start_to_met` rewrites the first residue to M) and never
truncates. This is D4 and it is Jim's call.

## 4b. At the shipped cutoffs the no-feature count rises from 42 to 71

The final run scored **732 of 803 good (91.2%), 0 poor, 71 (8.8%) with no
feature**. 42 of those are the Met refusals of section 4. The other 29 are new,
and they are NOT the bit cutoff: `1916690.32` scores **1,177.93 against G2's
cutoff of 1,129** and still calls nothing, because its emitted protein is
~1,925 aa against a window of 2,548-3,473 and a `coverage_cutoff` raised from
the probe's 0.40 to the shipped 0.65.

They are partial genomes, and 0.65 coverage is the gate that says so. Per
module: G0 23, G2 4, G5 3.

**Read a jump in "no features called" between probe and final as a coverage
effect first, not a bit-score one.** The probe's low coverage cutoff is what
let them through.

## 5. Met-start was measured per module, and G1 is the exception

G0 98.2%, G1 **89.7%**, G2/G3/G5/G15 100%. Same rule as Caulimoviridae — the
gate goes on at >= 98%. G1 is the only module built with it off.

## 6. The cutoffs are very high, and that is the rule working

Half the lowest in-window winning score gives G0 255, G5 580, G2 1,129,
G3 1,505, G1 1,566, G15 1,706. These are large (2,900 aa), well-conserved
proteins inside tight routing groups, so the lowest winner is already in the
thousands. **No floor was needed here**, unlike Caulimoviridae where nine of
22 features landed in blastp noise.

G2 is the one module where the window did real work: its lowest winning score
of any kind was 624.0, but the lowest from a call whose emitted protein falls
inside the declared window was **2,258.8**. Halving the raw minimum would have
set the cutoff a third of what it should be, on five calls the window already
rejects.

## 7. Four G0 contigs are longer than the family's stated range

ICTV gives 9–11 kb. G0 holds four contigs above 11 kb, the longest 12,863 nt,
which widens the declared segment window to 7,605–13,506 nt. They have not
been examined for host or carrier sequence. The window is a summary of what is
in the module, not a bound.

## 8. All citations are model-found

Every PMID on the Iflaviridae pages sits in `PMID_claude_generated`. Nothing
has been read by a person, and the modules must not ship without Jim's
approval of that.
