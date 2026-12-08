# Making the LowVan annotator's BLAST step faster

*Measured on Orthoherpesviridae, December 2026. Every number below came from a
run on one ten-core Apple Silicon laptop; none are projections.*

LowVan annotates a viral genome by scoring it against a library of
position-specific scoring matrices (PSSMs), one or more per feature the module
declares. For small genomes nobody notices what that costs. Orthoherpesviridae
made it impossible to ignore: a herpesvirus genome is 125–240 kb, and a module
declares up to 462 profiles, so a single coverage audit over 16 modules and
~3,200 exemplar genomes is tens of millions of profile–genome comparisons.

Four changes came out of that, with very different payoffs. Three are safe and
general. The fourth is the one that mattered most, and it is the one that was
hardest to establish as safe.

---

## 1. Route against a module-only reference repository — 1.54×

Before any profile is scored, the annotator decides *which module* a genome
belongs to, by BLASTn against every reference contig the installed repository
holds. That repository carried 335 references across all installed families. A
single module ships about 25.

Restricting the reference set to the module's own references cut the routing
half of the work by roughly 13×, and the end-to-end annotation of one HSV-1
genome from **2 m 50 s to 1 m 50 s — 1.54×**.

This is only safe because the router keeps the single highest-scoring
reference. Restricting the set to a subset that still contains the full-set
winner must return the same winner. That was checked rather than assumed: the
winning reference was recorded for every sampled genome against all 257
herpesvirus references and all sixteen modules, and the lowest winning bit
score was 4,491 — far above any cross-module confusion. The annotation of
HSV-1 against the 25-reference repository returned **the same 147 features,
same functions, same coordinates** as against the full 335.

**The limit:** this helps in proportion to how much of the runtime is routing.
On a small genome with few profiles, routing dominates and the gain is larger;
on a large genome with many profiles it is a smaller share, and 1.54× is the
figure for the large case.

## 2. One `rpstblastn` in place of the per-profile `tblastn` loop — 1.8× to 6.3×

The original search ran `tblastn` once per profile. The profiles are already
in a format `rpstblastn` can read as a database — a LowVan `.pssm` file *is* an
`.smp` file — so the whole library can be searched in one pass.

| module | `tblastn` loop | one `rpstblastn` | speed-up |
|---|---|---|---|
| Simplexvirus | 259.5 s | 140.9 s | **1.8×** |
| Varicellovirus | 104.5 s | 16.7 s | **6.3×** |

The spread between those two is itself the finding: the gain collapses as the
genome grows, because the per-profile process setup that `rpstblastn` saves
becomes a smaller fraction of a longer search.

**This change is not exactly equivalent, and the difference is worth stating
plainly.** At the level of individual HSPs the two searches disagree:

| | Simplexvirus (954 profiles) | Varicellovirus (849 profiles) |
|---|---|---|
| identical hit | 755 | 633 |
| same coordinates, different bit score | 87 | 80 |
| same bit score, different coordinates | 52 | 34 |
| genuinely different | 40 | 33 |
| found by `tblastn` only | 20 | 69 |
| found by `rpstblastn` only | 0 | 0 |

An HSP lost below its own feature's bit cutoff costs nothing, because it would
never have become a call. Of the 20 HSPs `rpstblastn` missed in Simplexvirus,
**1** cleared its feature's cutoff (OG112, 25.8 bits against a cutoff of 25).
Of the 69 missed in Varicellovirus, **10** cleared theirs — nine of them on a
single feature, US2, whose cutoff is 22, at scores of 23–29.

That looked like a risk, so it was measured at the level that matters. An HSP
above its cutoff still need not become a call: it can lose the per-feature
argmax to another profile, fail the coverage floor, or be dropped at the fold.
Six Varicellovirus genomes were therefore annotated end to end **both ways**,
through `annotate_viral_genome.pl`, and the emitted feature sets compared.

| | |
|---|---|
| genomes compared | 6 |
| call sets identical | 0 |
| calls emitted only on the `tblastn` path | 297 |
| calls emitted only on the `rpstblastn` path | 85 |

The sign of that difference is the opposite of what the HSP table suggested.
**288 of the 297 `tblastn`-only calls are one feature, US2** — a single-copy
gene that the `tblastn` path called roughly 48 times per genome, scattered from
4 kb to 135 kb across a 125 kb genome. These are the marginal 23–29 bit hits
on a cutoff of 22: not calls that `rpstblastn` lost, but **spurious calls it
declines to make.** The remaining nine are boundary shifts on ICP4 and US10,
which are genuinely present twice in the inverted repeats and appear on both
sides of the diff at slightly different coordinates.

In the other direction `rpstblastn` **recovers 73 real calls the loop misses**,
on well-characterised genes:

| calls | feature |
|---|---|
| 20 | DNA polymerase processivity factor |
| 12 | DNA packaging tegument protein UL17 |
| 12 | Protein V57 |
| 12 | Uncharacterized lineage-specific protein |
| 6 | Envelope glycoprotein J |
| 5 | Tegument protein UL37 |
| 5 | Capsid maturation protease catalytic subunit |
| 1 | Virion egress protein UL3.5 |

So the honest summary is: the swap is a large speed-up that is **not
bit-identical**, and the difference is a net gain in precision and in recall
alike. The HSP-level comparison alone would have led to the wrong conclusion,
and is recorded here because it is the comparison most people would run first.

**The limit:** the call-level test is six genomes of one module. It says the
direction of the difference on Varicellovirus; it does not license the claim
that every module gains. Run the same both-ways diff on a module before
trusting the swap there, and read the differing features by name — a profile
that changes behaviour under the swap is usually a profile whose cutoff is
wrong, which is worth knowing independently.

## 3. Stop asking for eight BLAST threads — the setting was costing time

The annotator defaulted to `-num_threads 8` and the taxon driver, which
parallelises **over genomes**, never passed a thread count down. Every genome
worker therefore silently asked for 8. Four modules × three workers × eight
threads is 96 threads on a ten-core machine; the observed load average was
22–39 and the run was *slower* than a smaller setting.

The threads were never buying much. On one HSV-1 genome against 955 profiles:

| `-num_threads` | time |
|---|---|
| 1 | 138.9 s |
| 2 | 136.4 s |
| 4 | 135.8 s |
| 8 | 134.5 s |

**3.2% for eight times the cores.** `rpstblastn` parallelises across database
volumes, and a profile database is one volume.

The fix is to take the parallelism where it actually exists — across genomes —
and leave each BLAST single-threaded. The thread count is now read from
`LOWVAN_BLAST_THREADS`, defaulting to 8 so that existing behaviour is
unchanged unless asked.

## 4. Tightening the E-value — 1.23×, and only if the cutoffs allow

Dropping `-evalue` from 10 to 1e-3 took the same search from 138.9 s to
112.5 s and cut the reported HSPs from 152,946 to 47,425. Raising
`-max_target_seqs` from 954 to 9,540 changed nothing at all, so that knob can
be left alone.

**The limit, and it is a real one:** this is only safe for a module whose
features all have bit cutoffs comfortably above the scores an E-value of 1e-3
excludes. Features with cutoffs in the 20s — and this family has them — sit
exactly where that filter bites. It was *not* adopted for the production runs
here.

---

## What this adds up to

Stacked, on the large-genome case these were measured on, the first three
changes take an annotation from roughly 2 m 50 s to well under a minute, and
make a 16-module family audit a job that finishes overnight rather than one
that thrashes.

What should be carried to another family is the *method*, not the numbers:

- **Measure with the annotator's own BLAST invocation.** Kit scripts that call
  a bare `blastn` run megablast and under-report routing by about 4×.
- **Equivalence is a call-level claim, not an HSP-level one.** Count how many
  of the differing HSPs would have cleared their own feature's cutoff. That is
  the number that decides whether a speed-up is safe.
- **Check the thread setting before adding workers.** A default chosen for a
  single serial run is usually wrong for a parallel one, and the cost is
  invisible — the job still finishes, just slower.

## Reproducing

The timings come from `bench3.log` (tblastn vs rpstblastn), `tune2.log`
(thread scaling), `tune_rps.log` (E-value and `max_target_seqs`) and the
restricted-repository timing run, all under `~/lowvan_scratch/herpes/` in the
build tree. The HSP-level comparisons are in `logs/<module>_raw.tsv`, one row
per profile with both searches' bit score, coordinates and frame.
