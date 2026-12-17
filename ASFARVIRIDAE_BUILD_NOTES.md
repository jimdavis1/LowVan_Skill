# Asfarviridae — LowVan build notes

One module, **Asfivirus**, 215 protein features + 8 mature peptides.

## 1. BV-BRC could not build this family

In aggregate the dump looks usable: 19,745 genomes, 27,001 protein features.
Per complete genome it is not. The 598 genomes over 150 kb carry a mean of
**8.6 protein features each**, against the 150-200 ORFs ASFV encodes. 18,760
of the 19,745 records are sub-2-kb p72/p54/B602L typing amplicons, and they
dominate the distinct-sequence pool.

A string triage over that dump builds a five-feature module, and every
quality number on it reads clean.

So the module was built from **GenBank**: 808 complete-genome accessions,
132,262 CDS in 724 genomes, 7,499 distinct proteins, `check_dump.py` PASS.
The BV-BRC dump is kept for the collapse and rarefaction pages.

`check_dump.py` on the BV-BRC dump failed on 12 of 3,053 md5s with no
sequence; re-querying `feature_sequence` directly returned 0 rows, so it is a
genuine 0.4% gap in BV-BRC, not a filter bug.

## 2. Partitioning

One genome organisation, one module. Abalone asfa-like virus (LC506465,
155 kb/159 CDS; LC637659, 281 kb/309 CDS) is excluded: no assigned genus, no
species binomial, 126 kb apart from each other, and 379 of 468 CDS are
`hypothetical protein`. Recorded as a gap, not annotated.

## 3. The vocabulary had to come from homology

ASFV product strings are locus tags or `hypothetical protein`, so
`collection_engine.py`'s string rules cannot bin this family. The Poxviridae
backbone/bind architecture was reused instead: a Georgia 2007/1 scaffold
extended by BA71V, a greedy blastp walk at 80% identity / 70% coverage, then
per-protein binding with identity, coverage and E-value gated together.

mmseqs was tried first and abandoned: at 0.4/-c 0.6 it collapsed all MGF 360
paralogues into one 106-member group. Sweeping identity 0.5-0.9 and counting
*groups holding two CDS of one genome* (the real paralogue-merge test, not
gene-name purity) gave 16 groups/161 excess at 0.5 and 7/11 at 0.9 — never
clean enough.

**Independent validation: 91.0%.** 127,772 CDS carry a submitter gene name;
the binder, which never saw those names, agrees on 116,233 of them.

## 4. ASFV gene names encode protein length

`B646L` is 646 codons, so the name checks against the thing it names. 164 of
the keys carry a length-encoding name and 113 agree within 2 aa. The 51
disagreements found real errors, including Georgia 2007/1 naming **two**
genes `D205R` (447 deposits inherit the wrong one) and scaffold seeds entered
truncated at 29 aa (KP93L) and 60 aa (A118R).

## 5. Both audits are clean

`BIN_AUDIT` 15 unresolved -> 0; `LENGTH_AUDIT` 427 -> 0. Neither was reached
by widening a threshold. See BIN_RESOLUTION.md and LENGTH_RESOLUTION.md —
the short version is that identity alone cannot separate a fragment from a
tandem paralogue in a family that is five multigene families, so every
finding was re-tested against adjacency, synteny and co-occurrence.

## 6. Special features

See LITERATURE_ASFIVIRUS.md. Eight mature peptides built from the two
polyproteins with curated coordinates and two independent validations; no
selenoproteins and no transcript editing (both measured, not assumed); one
documented splice candidate (B169L mRNA2) not built, with reasons.

## Tooling notes

* `WebSearch` refuses African swine fever virus queries with an `[bio]`
  classifier error. All literature work went through NCBI eutils and the
  UniProt REST API instead, which is better anyway: a PMID that comes back
  with its title attached cannot be fabricated.
* `audit_bins.py` crashes on its last line if the module output directory
  does not exist — the measurement completes and the report is lost. It cost
  a day here. `mkdir -p <Module>` before running it.
* macOS has no `timeout`; the anaconda perl on PATH cannot spawn git.
* `python3 -I` strips the script's own directory from `sys.path`, so kit
  scripts importing `fig_ids` must be run from the scripts directory.

## 7. The coverage audit found what the panel could not

Routing was perfect — 109 exemplars clustered from 3,301 genomes at 95%/80%,
**0 unrouted, 0 not annotated, 0 routed-with-no-calls, 0 flags.** But the
per-feature call counts exposed two defects the 100-genome panel had hidden,
because a panel reports medians and a coverage audit reports totals.

### 7.1 Every `bit_cutoff` was still sitting on the floor

`gen_module_json.py` writes 30 (or 25) as a *floor*, not a threshold, and the
half-lowest rule had never been applied. `86R` is the worked case. It was
called **683 times across 109 exemplars — 6.3 per genome** — always on the +
strand, 1 kb apart, through the 4–15 kb MGF 110 array, which runs on the −
strand. Eight calls, none starting with Met: the profile was reading the
reverse complement of the MGF 110 conserved core.

Its deposits say otherwise. Every one of the 15 members is a single copy per
genome at ~10.5 kb on the + strand, named `86R`/`p86R` by the submitter. It is
a real gene being called eight times.

The annotator's own trace settles it:

```
    Asfivirus.86R.1.pssm        175.637            <- declared cutoff: 25
    10497.11375  86R  10124..10369   175.637       <- the deposited locus
    10497.11375  86R   7606..7827     48.136       <- antisense, MGF 110-8L
    10497.11375  86R   5968..6180     48.136       <- antisense, MGF 110-3L
    10497.11375  86R  11276..11497    52.758       <- antisense, 110-10L/14L
```

**Fitting the rule needs an independent definition of "genuine".** The first
attempt took the top-N hits per panel genome and halved the minimum. For 86R
that returned 48.5 — the noise score — because 86R is deposited in only 91 of
722 genomes, so in a genome that lacks it the top hit *is* noise. Restricting
the genuine set to panel genomes **whose own GenBank deposits carry that key**
fixed it: floor 175.6, cutoff 87.8.

`N`, the copies per genome, comes from the same independent place: deposits
per genome at the 90th percentile, never from the annotator's own calls.

Result across the panel: 202 of 215 CDS cutoffs raised, **46% of all
non-genuine hits now fall below threshold**, `86R` 585 → 77 calls, and **no
feature lost entirely and none gained**.

One honest casualty. `B385R` (copy_num 1) is refused in 10497.28076 and the
genome now reports `missing essential feature`. That genome carries 10,220 Ns;
its B385R hit is 188 aa against a 235–428 aa window — a fragment, not a gene.
Refusing it is correct, and the genome is flagged for ambiguous bases anyway.

For `copy_num: 1` features the deposit set is too narrow by construction — the
ambiguity filter drops exactly the N-rich genomes — so those 8 features took a
floor from the lowest **in-window** panel call instead.

### 7.2 14.6% of calls did not start with Met

Measured on the coverage exemplars: 3,258 of 22,244. The 859 mature-peptide
calls are correctly non-Met — a cleavage site is not a start codon — leaving
~11% of CDS.

Three mechanisms, and they need different fixes:

1. **26 profiles were trimmed past their own initiator.** `KP177R` (p22) is
   the clear case: the collection reads `MFNIKMTISTLLIAL…`, the corrected
   alignment starts at `ISTLLIAL…`. `FLAGGED_NTERM` records why — the
   N-terminal corrector trimmed to column 27, the first fully-occupied,
   high-identity column, because a few members carry spurious N-terminal
   extensions. It overshot the real Met by 26 columns. With `upstream_ext: 0`
   the annotator can never walk back, so **93% of KP177R calls began at I**.
2. **The HSP starts internally** where a genome's homologue diverges.
3. **The call is spurious** — the 86R antisense hits had no Met because they
   were not genes. Raising the cutoffs alone took non-Met from 13.1% to 10.7%.

`upstream_ext: 1` across all 215 CDS gives 9.9% but costs three points of
"genuinely clean" and pushes 18 features out of their length window, so it was
**applied per feature instead**: a feature takes it where it removes ≥50% of
that feature's non-Met calls and does not increase the fraction of calls
outside `min_len`/`max_len` by more than 2 points. 18 features qualified.
`KP177R` goes 100/101 non-Met to **0/101**, `MGF_110-13Lc` 47 → 1,
`ASFV_G_ACD_01940` 13 → 0, `MGF_360-1Lb` 24 → 0, all inside their windows.

The features it does *not* fix (86R, ACD00350, MGF_110-8L) have no upstream
Met in frame — those calls are genuinely N-truncated loci, not mis-started
ones. The flag is not the answer there, and pretending otherwise with
`start_to_met` would fabricate a start codon.

## 8. Four annotations were wrong, and one was a typo

The coverage audit prints feature keys, which is how these surfaced.

| key | shipped as | deposits say | action |
|---|---|---|---|
| `D205R` | mRNA-decapping protein g5R | **D250R**, pD250R, nudix hydrolase, 250 aa | renamed `D250R` |
| `D205R_1` | DNA-directed RNA pol RPB5 homolog | **D205R**, i2R, 205 aa | renamed `D205R` |
| `I12R_1` | **Protein MGF 110-1L** | I12R / pI12R, 91–109 aa | renamed `I12R`, anno fixed |
| `MGF_110-3L_1` | MGF 110-3L **1** family protein | MGF 110-3L, 124–125 aa | merged into `MGF_110-3L` |
| `hypthetical` | gene_symbol `hypthetical` | — | renamed `UNC2`, symbol dropped |

`D205R`/`D250R` is the one that matters: the ASFV decapping enzyme g5R is
D250R, and it was shipping under a 205-codon locus key while the real D205R
(RPB5 homolog) carried a generated `_1` suffix. Every deposit of both bins
says so unambiguously; the keys were a claim, and the deposits were the
measurement.

`MGF_110-3L_1` was a bin-split artefact, not a gene: its 6 members sit ~700 bp
from a `MGF_110-3L` call in the same genome, which is the known tandem
duplication — the feature already carries 2 copies per genome. Its profile was
kept as `MGF_110-3L.2.pssm` rather than discarded, so no sensitivity was lost.

Three keys named for submitter product strings (`hypothetical`, the misspelled
`hypthetical`, `hypthetical_1`) became `UNC1`–`UNC3` with no `gene_symbol` at
all: a gene symbol is the community's short name, and these ORFs have none.
Inventing one would be worse than omitting it. The feature keys are
user-visible — they appear in the feature table and in every PSSM filename —
so a misspelling in a key ships to users.

After the renames: **222 features, 0 duplicate annotation strings.**

## 9. Two kit defects worth carrying forward

* **`local id` vs `local str`.** The 14 profiles built by the fallback
  (single-cluster) builder write `local id 1` where the kit's own builder
  writes `local str "1"`, and the annotator reads the profile number from the
  `local str` line. They had been patched in the runtime once; **reinstalling
  from the workdir silently reverted all 14**, and nothing failed until the
  RPS database was rebuilt from scratch, which stopped at the 21st profile.
  Patch both trees, or the next install undoes it.
* **A stale RPS database outlives a rename.** `Asfivirus.rps/` is keyed by
  `<FEATURE>~<file>.smp`. After renaming feature directories it still held the
  old names and had to be removed and rebuilt. Rebuild it with a **single**
  annotator before launching parallel jobs — concurrent rebuilds corrupt it.

## 10. Nomenclature, and the ORFs inside other ORFs

**A locus tag is a coordinate, not a name.** `B646L` says "the 646-codon
leftward ORF of restriction fragment B"; it does not say "major capsid
protein". The MGF designations are the same thing with a family number in
them -- `MGF 110-8L` is a tag. All of them were moved out of the annotation
string into `gene_symbol`. 111 annotations changed; **0 annotation strings
now contain a locus tag or an MGF designation**, and 54 gene symbols carry
an MGF designation where it belongs.

`Uncharacterized protein` is banned: it is `hypothetical protein` with a
longer name. The form used is `Uncharacterized lineage-specific protein n`
-- 113 features over 110 loci.

**Stripping a tag can empty a string.** `MGF 110-13L-14L fusion family
protein` is a tag followed by the word *family*. With the tag gone, five
features had nothing left that described a protein, and took the
uncharacterized form rather than a dressed-up tag. Watch for this on any
family whose submitter names are built from tags.

The eight mature peptides name their polyprotein by its **protein** name:
`Polyprotein pp220 mature peptide p14`. `pp220`, `pp62` and `p14` are kDa
names, not locus tags, so they stay. The first strip pass removed
`CP2475L` and left `polyprotein p14`, which names nothing.

### Verifying a feature whose only name is a tag

27 features carried nothing but a Georgia-annotation tag (`ASFV_G_ACD_*`,
`URF*`). Each was measured against its own deposits.

| verdict | n | evidence |
|---|---|---|
| clean intergenic ORF | 20 | 96-100% of deposits lie in the gap between two named genes, in a fixed syntenic slot, across 78-611 distinct genomes |
| intergenic, convergent tail overlap | 5 | overlap a neighbour by 20-60%, almost always antisense |
| nested inside a named gene | 2 | see below |

**Measure overlap extent, not overlap.** The first pass asked "does this
ORF overlap a named feature at all" and flagged 7 of 27 as suspect. In a
190 kb genome carrying 190 genes, a 120 nt ORF touching its neighbour is
ordinary crowding. Asking instead "what fraction of this ORF is covered"
moved 5 of those 7 back to clean and left the 2 that are genuinely nested.

**Length fixation distinguishes a real overlapping gene from an artefact.**
`ASFV_G_ACD_00160` lies entirely inside `285L` in a different reading frame
(offset +1 in all 213 overlapping deposits); `ASFV_G_ACD_00360` is 70-79%
antisense-nested in `X69R`. Neither has a paper. What settles them:

| feature | deposits | % at the modal length |
|---|---|---|
| `ASFV_G_ACD_00160` | 270 | **97.8%** at 42 aa |
| `ASFV_G_ACD_00360` | 409 | **99.0%** at 38 aa |
| `B646L` (major capsid) | 710 | 99.4% at 646 aa |
| `X69R` | 628 | 99.2% at 69 aa |

An ORF that is an artefact of its host gene's frame is not length-fixed
across hundreds of independently sequenced genomes -- stops drift in and
out. Both were kept. **Measure this on the deposits, not on the
collection**: the clustered rep set for these features is 4-8 sequences,
where 75% at the mode means nothing.

**A locus number need not be the codon count.** `285L` is **94 aa** in 438
deposits, and 265 of them call it `285L`. The binding is right; the name is
an established community name, like `l10L` and `I12R`. Do not "fix" a key
against its own codon count without checking what the deposits call it.

## 11. Kit defects found in this pass

* **`ship_module.py --check` reported `placed everywhere` while the kit's
  own copy of the module JSON was stale in 179 annotations.** The check
  compares the workdir JSON against the *installed* JSON and never against
  `modules/<M>/<M>_Viral_PSSM.json`, which is the thing being shipped. A
  check that passes on a stale artefact is worse than no check.
* **The annotator has no `-d`.** The repo comes from `LOWVAN_DATA_DIR`;
  `-t` is threads, not `-threads`. `-threads 1` is parsed as `-t hreads`.
* **`gen_genome_map.py` takes the genome id from column 0 of the
  `.feature.tbl`**, which is the LV working id, not the genome id in column
  2. Two pages drawn from two different tbl sets showed the same genome
  under two different ids.
* **A regenerated map reintroduces `<meta charset>`**, which the artifact
  HTML gate rejects as an unknown tag, and loses `--caption`. Both have to
  be re-applied after every regeneration.

## 12. D13 resolved: the start-codon defect that was not one

`MGF_110-8L` was carried as a known limitation -- 94% of calls not starting
with Met, blamed on a profile trimmed three residues past the initiator.
Three fixes were tried before the measurement was made, and the first two
were wrong in instructive ways:

* **Swapping the profile's master changed nothing.** The emitted protein is
  translated from the **genome**, not from the profile's query row. Which
  residue the master contributes at column 1 is irrelevant to what is called.
* **Extending the profile three columns left made it worse.** It dragged
  `VAT` into calls that began correctly at their own Met, and
  `upstream_ext: 1` walked four genomes clean past the locus into the
  upstream gene (`CRVATIKVLILV`) because those genomes have **V**, not M,
  and the next Met in frame is in the neighbour.
* **A form split did not hold either.** The long profile is a superset of
  the short one, so it out-scores it even on short-form genomes; three
  extra matching columns beat one mismatching residue at position 4.

**What settled it: read the deposits.** All 218 GenBank deposits at this
locus, first residue:

| deposit length | n | begins |
|---|---|---|
| 127 aa | **113** | 102 `VAT...`, 11 `MAT...` |
| 121 aa | 38 | `MIL...` |
| 124-126 aa | 21 | `MKV...` |
| 25 aa | 45 | `MDC...` -- the protein's own C-terminal tail, below `min_len`, never called |

**103 of 218 deposits carry no initiator Met at all.** The premise was
false: the profile was never mis-trimmed. It had been built on the 124-aa
minority form and truncated the 113-deposit majority by three residues,
matching no deposit exactly. Rebuilt on the majority form, checked against
each genome's own deposit: **12 of 18 exact, where the old profile gave 4**,
and every 127-aa genome exact. The six that still differ are the 124-126
form (+3) and the 121-aa `MIL` form, which starts elsewhere entirely.

**Validate against the deposit, not against a rule.** "Every CDS starts at
Met" is a good default and it is not true of this locus. A rule applied
without measuring the source turned a correct profile into a defect report
and nearly into three bad fixes.

**A 25-aa "deposit" can be a fragment of the real protein.** Those 45
deposits are the C-terminal tail `MDCANPTSHTYPHREYMKIYERDDL`. Where the
module calls 127 and the deposit says 25, the module is right.

## 13. A stale RPS index silenced six declared features

Deploying the fix required rebuilding `Asfivirus.rps`. That exposed a
defect nothing else had caught: `A118R_long_form`, `DP71L_long_form`,
`KP93L_short_form`, `MGF_110-10L-14L_long_form`, `MGF_360-16R_short_form`
and `URF23_long_form` had profiles and JSON entries but were **never being
searched**. Every one of them had made zero calls for the whole build.

The failure compounds: a silent feature draws no panel calls, and the
cutoff-fitting pass skips any feature with fewer than five, so all six were
left on their floor cutoffs of 25-60 -- never measured, because they were
never called. When the index was rebuilt they began to call at the floor.

Four now call entirely inside their own length windows. Two called **only**
outside theirs and were retired: `KP93L_short_form` (a one-sequence profile
at cutoff 25, 0 of 14 calls in its 27-30 aa window) and
`MGF_360-16R_short_form` (0 of 1 in its 122-138 aa window). `KP93L` is also
closer to its expected TIR copy number afterwards, 2.7 per genome against
3.4 before.

**Check a form sibling's call count, not just its existence.** A sibling at
zero across the whole panel is not evidence that the split was unnecessary;
it may be evidence that it is not being searched.

**`ship_module.py` adds alignments and never removes them.** After retiring
two features the kit still held 310 alignment directories against 308 in
the workdir. Compare the two counts after every ship.

Residual: `MGF_110-8L` keeps `bit_cutoff: 137.9`, fitted against the old
124-column profile. It calls correctly on all 18 test genomes with no
quality flags, but it has not been refitted to the 127-column profile.

## 14. ASFV_G_ACD_00350 is an internal G-homopolymer slippage site

**This locus is, in my reading, an internal transcriptional-slippage site**, and
the module now models it with two features rather than one.

### The evidence

The feature used to emit 32-39 aa proteins beginning inside a run of Gs. No
submitter ever did that: all 217 GenBank deposits at this locus begin with Met.
Reading the DNA rather than the protein, over the 51 non-Met calls on the
18-genome panel:

* **51 of 51** have an ATG within 75 nt upstream, and it is **never in our
  reading frame** -- +1 in 33 of them, +2 in 18.
* **51 of 51** sit immediately 3' of a G homopolymer, 8-16 nt long (10 nt in 22).
* Translating from that upstream ATG gives the deposit's own N-terminus --
  `MFDSLLPTIT...`, `MFHSLLSTIT...`, `MLNLSSMLIK...` -- which then runs into the
  G tract and stops.
* **Changing the run length by 1-2 Gs reproduces a full-length deposited protein
  EXACTLY in 17 of the 51**, and reproducibly: a run of 9 plus one G yields
  `MFHSLLSTITGGGSPLIALVLLWFTNYYVEFIEAYVPESIPTL` in seven different genomes.

So the deposited protein can only exist if the mRNA carries a different number
of Gs than the genome. The deposits themselves carry both states: **198 at 38-47
aa** (read-through) and **19 at 12-26 aa** (terminating at the tract).

### The caveat, stated plainly

Two mechanisms fit the data equally well and sequence alone cannot separate them:

1. **Transcriptional slippage.** ASFV RNAP slippage is documented (PMID
   32075923) but only promoter-proximal -- quasi-templated AU/AUAU 5'
   extensions, not internal homopolymers. No paper describes this locus.
2. **Homopolymer miscounting in the assemblies.** A 9-16 nt G run is the
   commonest long-read sequencing error, and the submitters' pipeline would then
   have "corrected" the frame.

I believe (1), because the run length is stable within lineages and the required
edit is reproducible across independent genomes, but it is a belief, not a
measurement, and it is NOT asserted in the module: no `special:transcript_edit`
is declared, because that would claim a mechanism we have not proven.

### What the module does

Two FEATURES, one profile each:

| feature | calls | window | guard |
|---|---|---|---|
| `ASFV_G_ACD_00350` -- complete, read-through | 50 (28 Met) | 37-47 | `coverage_cutoff` 0.75 |
| `ASFV_G_ACD_00350_short_form` -- genomic frame, stops at the tract | 11 (11 Met) | 12-30 | `bit_cutoff` 35.0, `coverage_cutoff` 0.90 |

They call the in-frame and out-of-frame states of one locus, which is what the
two-profile design is for.

**A kit fact this exposed, and it is general.** The annotator chooses ONE profile
per feature per genome -- the trace prints `Choosing <file> <bits>` -- and
discards the rest. Multiple `.pssm` files in a feature directory are
ALTERNATIVES, not a set applied together. Splitting this feature's single
general profile into six subfamily profiles therefore collapsed its calls from
79 to 25: only the top scorer was ever used. The single general profile is
restored. **Two forms need two FEATURES, never two profiles in one feature.**

`coverage_cutoff` 0.75 was measured, not assumed:

| coverage | complete Met-started | complete headless | short |
|---|---|---|---|
| 0.65 | 28 | 51 | 11 |
| **0.75** | **28** | **22** | **11** |
| 0.85 | 8 | 11 | 11 |

0.75 keeps every Met-started call and removes 29 of the 51 headless ones; 0.85
starts destroying real calls. Fourteen headless fragments remain at this locus
and are the residual defect.

## 15. Signal peptides: why only one pair ships

SignalP 6.0 predicted a signal peptide on 17 of 214 CDS features, 11 of them in
>= 85% of their collection members. Only **one** survived the skill's gate.

The method was per-member, not per-master: SignalP was run on all 488 collection
sequences and each member cut at its own predicted site, so `_SP` and `_MAT` sum
to the precursor by construction rather than by luck.

**The gate that mattered was not the sum rule — it was cross-reactivity.** The
sum rule passed at 79% of parent loci on first build, and the residual failures
were mostly an off-by-one that turned out to be the parent's trailing stop
codon. The real defect only appeared when I counted calls that landed *away*
from their own parent's locus:

```
MGF_110-3L_SP   38.891 bits at 7867   <- its own locus
MGF_110-3L_SP   38.506 bits at 7179   <- a sibling paralogue
MGF_110-3L_SP   33.883 bits at 8679   <- another sibling
```

A 0.4-bit margin is not a discriminator. The MGF110 genes are a paralogous
family whose members all begin with a near-identical 17-20 aa hydrophobic
signal, so no `_SP` profile can tell them apart, and a `_MAT` profile is the
parent minus 18 residues, so it cross-reacts with every sibling at hundreds of
bits. Spurious rates reached 99%. **No bit_cutoff fixes this**: the competing
hits are the same protein family, not noise.

I329L is the exception because it is not an MGF110 paralogue — it has no
cross-reacting family. `I329L_SP` / `I329L_MAT` call 16/16 panel genomes, once
each, summing to the precursor every time, with zero off-locus calls.

**Rule learned:** before building a mature-peptide feature from a predicted
cleavage, ask whether the parent belongs to a paralogous family. If it does, the
fragment profiles inherit the family's cross-reactivity and the cleavage cannot
be annotated independently, however good the prediction is.

Also note that the deposited evidence was no help, and would have been
misleading if trusted: the four GenBank `mat_peptide` N-terminal trims all fail
signal-peptidase chemistry, and the UniProt sites carry ECO:0000255 (predicted)
and cut after acidic residues. The skill's "a documented cleavage site beats a
prediction" rule needs a prior check that the documented site is an observation.

## 16. B169L: a reported splice that does not touch the coding sequence

Cackett 2020 (PMID 32075923) reports an alternatively spliced B169L mRNA
encoding tpB169L, aa 92-169. That is the only splicing claim in ASFV that bears
on this module, and it does not produce a spliced CDS.

Cao 2024 (PMID 39066221) names the mechanism without drawing the conclusion:
they test the short product by mutating "the second ATG in B169L". Checked
against our own data, residue 92 is Met in **every** collection member and is
exactly the second ATG of the ORF; the CDS is a continuous 495 nt ORF that
translates base-for-base to the deposited 164 aa protein. There is no intron in
the coding sequence. The splice sits in the transcript's 5' region -- the B438L
distal promoter lies inside B169L -- and the short protein arises from
initiation at the second in-frame ATG.

**Rule:** "alternatively spliced mRNA" in a paper is a statement about the
transcript, not about the ORF. Before building a `special:splice` feature,
translate the locus and check whether the CDS is continuous. Here it is, so the
product is an alt-start isoform, and 0 of 704 deposits carry it.

## 17. What Cackett 2020 changed, and what it did not

Reading the primary transcriptome paper (PMID 32075923) settled three things.

**It contains no splicing.** Zero occurrences of "splic", "intron" or a real
"exon"/"junction" in 22 pages. Cao 2024's phrase "the alternatively spliced
B169L mRNA", cited to this paper, is a mis-citation: Table 1 lists B169L under
*alternative transcription start sites*, giving a 169-aa ORF from the early
pTSS and a **78-aa** ORF from the late one. 169 - 92 + 1 = 78 -- exactly the
internal-Met product we had already derived. Two independent routes to the same
answer, and neither is a spliced CDS.

**Table 1 is a list of alternative pTSSs, not of corrections we are missing.**
Every full-length form it gives is inside our declared window (KP93L 83,
F165R 136, C84L 76, G1211R 1207, CP204L 196, CP312R 307, B169L 169, I243L 243
and 191). The out-of-window entries -- I177L 66, EP402R 115/148, C84L 38,
B169L 78, KP93L 36 -- are all the short alternative-start products, the same
derived class as tpB169L, and no deposit carries any of them. DP93R, which the
table also lists at 83 aa with the identical comment to K93L, is the right
terminal-repeat copy of KP93L; our KP93L cutoff of 50.0 already excludes it.

**Table 3 found seven short genes, and we already call six.** pNG7 is our UNC1
at 32 aa, pNG2 is ACD_00600 at 50 aa, pNG3 and pNG4 are both ACD_00320 at 44 aa,
pNG6 falls inside the KP93L terminal-repeat call, and pNG1 is our
ACD_00350_short_form. pNG5 is the one we do not call, and deliberately so -- see D17. Cackett does
not demonstrate its expression: it has no homology, no terminator T-run, is
not the gene illustrated in Fig 3c, and its transcription unit is a near-exact
antisense mirror of pNG2 (TSS 10 nt past pNG2's 3' end, 3' end 11 nt short of
pNG2's TSS). It escaped the antisense filter only because that filter ran
against annotated U18466.2 ORFs and pNG2 is itself novel.

**pNG1 is the one that changed a decision.** It is 25 aa, homologous to
ASFV-G-ACD-00350, carries its own TSS and TTS, and sits in the top 20 most
expressed genes at both early and late infection. That is independent evidence
that the short Met-started product at the G-homopolymer is the real gene, and
therefore that the headless 41-aa call in the shifted frame is an artifact.
`require_met_start: 1` on ASFV_G_ACD_00350 removed all 22 headless panel calls
and kept all 28 genuine ones; module-wide non-Met CDS calls fell 136 -> 114.

**Rule:** when a paper cites a claim to another paper, read the paper that
measured it. The promoter study's one sentence about splicing sent me looking
for a junction that the transcriptome study never reported.


## 18. An antisense "gene" needs strand-specific evidence, not conservation

pNG5 is the cautionary case. Conservation said yes loudly -- present in 815 of
821 contigs carrying the locus, 99.3%, many at 100% identity -- and it was
worthless, because pNG5 is antisense-nested inside ASFV_G_ACD_00600. An
antisense ORF inside a conserved gene cannot help but look conserved; the host's
constraint carries it. Holding host divergence fixed narrowed it but did not
settle it.

The transcriptional evidence looked strong in summary and dissolved on reading:
a CAGE TSS and an RNA-seq 3' end, but no homology, no terminator T-run (five of
the other pNGs have 5-8 Ts), no appearance in the figure that shows coverage
across a pNG, and a transcription unit that mirrors its antisense partner to
within ~10 nt at both ends.

**Rule:** for a nested antisense candidate, conservation is not evidence and a
coverage-based TSS/TTS call is not evidence. Ask what would distinguish the
candidate from strand leakage of the gene it sits inside -- and check whether
the source's own antisense filter could even have been applied to it. Here it
could not: the filter ran against the annotated ORF set, and the host gene was
itself unannotated.
