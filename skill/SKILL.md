---
name: lowvan-module
description: Build a complete LowVan viral annotation module for a taxon - triage BV-BRC annotation strings into feature collections, cluster and align them, curate the alignments, build PSSMs, write the Viral_PSSM.json block, then install into a Viral_Annotation checkout and run the annotator to test it. Use when asked to build, extend, rebuild, or QC a LowVan/PSSM annotation module for any viral family, subfamily, or genus.
---

# Building a LowVan module

A LowVan module makes one viral taxon annotatable. You start from a BV-BRC
protein dump and finish with four things the annotator loads at runtime:

| Artifact | Path in the repo | What it does |
|---|---|---|
| JSON block | `Viral_PSSM.json` → `"<Module>"` | per-feature cutoffs, lengths, annotation strings |
| PSSMs | `Viral-PSSMs/<Module>.pssms/<FEAT>/` | the profiles that call features |
| Rep contigs | `Viral-Rep-Contigs/<Module>.<n>.dna` | BLASTn subjects that route a genome to the module |
| Alignments | `PSSM-Alignments/<Module>/<FEAT>/` | provenance; not read at runtime |

**It is not a discovery tool.** It calls proteins that a curator decided exist.
Every judgement is yours; the scripts only make judgements cheap to check.

## Where the truth comes from

**The literature is the authority. BV-BRC and RefSeq are evidence.**

Both are databases of submissions. Neither is complete, neither is guaranteed
correct, and **RefSeq is not more authoritative than BV-BRC** — an `NC_`
accession means a curator passed over a submission, not that the biology was
established there. What a protein is, where its boundaries fall, and how it is
spliced are settled in papers.

So:

- State a finding from a paper with a verified PMID, and cite the database
  record as corroboration — "one intron in the CDS, per PMID nnnnnnn; the
  RefSeq annotation agrees".
- When a database and a paper disagree, **the paper wins**, and the
  disagreement is written down rather than quietly resolved.
- When no paper covers the point, say the claim rests on database annotation
  alone. Do not launder it into a fact.
- A sequence deposited **by** the paper — the authors' own accession — is that
  paper's data and is strong evidence. A RefSeq record assembled later is not
  the same thing.

This is easy to agree with and easy to skip. On 27 Oct 2026 the HTLV-1 *tax*
and *rex* exon structures were read straight out of a RefSeq `join()`, cited to
no paper, and reported as settled — in the same session that added the
literature check at step 2b. A tidy `join(4829..4832,6951..8008)` is a
submitter's claim with a curation pass over it.

Citations go in `PMID_claude_generated`, never `PMID`, which is the curator's
field. Verify every one against PubMed before it enters a file: of three
written from memory that day, **all three** resolved to unrelated papers.

## The one rule that matters most

**A module is defined by genome organisation, not phylogeny.** One module per
group of taxa that share a gene layout. Genera whose genomes carry the same five
core genes collapse into one module even across subfamilies; a genus with an
extra segment or a different accessory set gets its own. Getting this wrong is
expensive later, so settle it before building collections
(`references/module-partitioning.md`).

**And gate the split before you build.** Several families share one
organisation across every genus and still should not be one module, because 25
references are chosen greedily and a divergent genus absorbs the ones a tight
genus needed. Quinvirinae lumped routes 81.0%; split, Foveavirus goes 94.6% →
100% and Carlavirus 65.5% → 76.3% — *every* genus improves. Closteroviridae
77.0% → 95.8% / 89.5% / 99.4%. Tymoviridae was tabled at 74.6% and each of its
genera clears alone. The measurement is cheap and it is the difference between
a module and a documented gap.

## Never leave the machine idle, and never stop to report

A family build is tens of hours of compute. The only thing that should ever
halt it is a decision that genuinely belongs to a human — a curator call on
what a feature *is*, not a question you could answer by measuring. Everything
else you work out yourself and keep going.

Three habits, in order of how much time they save:

**Launch before you write up.** Start the next long job, *then* report on the
last one. A status message costs minutes of wall clock if the machine is
running and hours if it is not. Chain the stages in one driver script so a
single launch carries the build through several steps unattended.

**Always hold a second problem.** While a job runs, work a defect that does not
touch the same files — a cutoff measurement, a literature lookup, a window
triage. Never sit watching a log. Audits, builds and reference construction all
have long serial stretches where the other cores are free.

**Blocking is the last resort, and it blocks nothing else.** If one question
needs the curator, ask it and carry on with every part of the work that does
not depend on the answer. Deliver the rest in full and say plainly what is
waiting. A question is not a reason for the machine to stop.

A run ends when the modules are built, audited clean, the pages are published
and indexed, and the work is pushed and synced — not when there is something
interesting to say.

## Read this before you trust a number

**`references/silent-failures.md`.** Every failure recorded there produced no
error message: the build completed, the numbers looked plausible, and something
was wrong. A malformed `segments` block that kills quality scoring on every
genome while annotation succeeds. A `copy_num` on a genus-specific accessory
that drove genuinely-clean to 0.0% on a module whose features call at 98–100%.
A dump whose three index-aligned files arrive misaligned — on *every* taxon so
far — attaching the wrong annotation to the wrong sequence. A staleness check
that flagged 399 of 808 profiles when none were stale.

The defence is always the same: **check the thing you care about, not a proxy
for it.** Zero quality failures does not mean the features were called.

## Workflow

Work through these in order. Do not skip 2a, 7 or 9 — they catch defects the
earlier steps cannot see.

**2a is the cheapest step in this file and skipping it is the most expensive
mistake in it.** Contamination that reaches a PSSM is invisible to every
later check and surfaces only as duplicate calls in a coverage run, by which
point everything downstream has to be rebuilt. `build_features.py` refuses to
run without it.

### 0. Prerequisites

```bash
git clone https://github.com/CEPI-dxkb/Viral_Annotation.git
export LOWVAN_DATA_DIR=$PWD/Viral_Annotation
```

Needs `perl` with `JSON::XS File::Slurp Getopt::Long Cwd`, plus `gjoseqlib.pm`
and `BlastInterface.pm` from <https://github.com/TheSEED/seed_gjo/> on
`PERL5LIB`; and `blastn tblastn psiblast makeblastdb mmseqs mafft` on `PATH`.
Full check and install notes: `references/install-and-test.md`.

**SignalP 6.0 is installed on this project's machine and is on `PATH` as
`signalp6`.** Just run it:

```bash
signalp6 -ff Alignments/<M>/G_SIGNALP_QUERIES.faa -od out \
         --organism eukarya --mode fast --format none
```

So **a taxon with a cleaved precursor gets a predicted signal peptide by
default.** Never record "no SignalP licence", or "SignalP is unavailable", as a
reason for dropping an `_SP` feature — run `command -v signalp6` first. Two
Bornaviridae builds in a row skipped signal-peptide prediction on that
assumption and both were wrong.

`/Users/Shared/bin/signalp6` is a wrapper, installed 18 Nov 2026, that execs the
`signalp` conda env's own interpreter, so it needs no `conda activate` and works
from any shell or subprocess. It is also what made SignalP findable at all: the
package lives in `~/anaconda3/envs/signalp`, which is on nobody's `PATH`, and
the project's `env.sh` adds the `lowvan` env and not that one. Point
`SIGNALP_ENV` elsewhere if the env ever moves.

**Only `--mode fast` works here.** The licensed tarball on this machine is the
*fast* distribution and carries `distilled_model_signalp6.pt` but not
`ensemble_model_signalp6.pt`, so `--mode slow` fails by design, not by accident.

**If it ever stops predicting**, the model weights are the thing to check: pip
installs the code and not the weights, and the failure is a `FileNotFoundError`
naming a missing `.pt`. The wrapper detects that case and prints the fix. The
licensed tarball is already on this machine, so it is a five-minute repair and
nothing needs re-downloading:

```bash
#  signalp-6.0i.fast.tar.gz, downloaded 10 Sep 2026, lives under
#  LowVan_Skill_Development/Rhabdoviridae/box_folder/Claude/
tar -xzf <that tarball> -C /tmp/sp
cp /tmp/sp/signalp6_fast/signalp-6-package/models/*.pt \
   ~/anaconda3/envs/signalp/lib/python3.10/site-packages/signalp/model_weights/
```

**Then gate what the prediction produces, because a verified cut is not yet a
good feature.** Bornaviridae G needed three gates in series and ended up calling
on a third of genomes rather than all of them: `apply_signalp.py` withheld one
cluster whose profile could not recall its own training sequences above the
caller's floor; two more were withheld because their profiles disagreed with the
*mature* feature about where the protein starts and called signal peptides of up
to 52 aa; and a bit cutoff was then set from the measurement that calls scoring
39.6-56.2 bits tile the precursor exactly while calls at 25.7-31.5 bits drift by
3-15 nt. **Check the signal peptide against its mature neighbour on every panel
genome** — `_SP` + `_MAT` must sum to the precursor — and keep only the part of
the prediction that passes.

**Never block the build on it.** Step 6 has a decision table for the case where
the user does not have SignalP and cannot easily get it: a documented cleavage
site beats a prediction anyway, and where neither exists the cleaved products are
dropped and the module ships without them. Everything else in the workflow runs
unchanged.

### 1. Take delivery of the inputs

Five tab-separated files from BV-BRC, named for the taxon. The three `uniq.*`
files are **line-index aligned** — that alignment is the join key, so never sort
them independently.

```
<T>.id_md5        feature_id \t md5                     every feature
<T>.id_name_gs    genome_id \t genome_name \t family \t genus
<T>.uniq.md5      md5                                  one per unique sequence
<T>.uniq.id_ann   representative_feature_id \t annotation
<T>.uniq.seq      md5 \t sequence
```

```bash
python3 scripts/check_dump.py --workdir .
```

#### Unclassified viruses are out of scope — drop them here, at intake

**Curator's rule. A genome whose organism name is `<taxon> sp.` has no assigned
species and LowVan does not build modules for it.** Drop it before the
collections are built, not later as a fix. The test is the organism name in
`<T>.id_name_gs`, not the species label:

```bash
# out of scope -- every one of these
awk -F'\t' '$2 ~ /\<sp\.($|[[:space:]])/' <T>.id_name_gs
```

| | |
|---|---|
| `Ambidensovirus sp. 203_98688` | **out** — no species was assigned |
| `Densovirinae sp. gct065den1` | **out** — not even a genus |
| `Parus major densovirus PmDNV-JL` | **in** — a named virus, even though its species label reads `Blattambidensovirus incertum1` |

**Keep a named virus whose species label is `incertum`.** That label means the
species assignment is unsettled, which is normal and is not the same thing as
an unclassified isolate. Testing the species label instead of the organism name
drops real viruses and keeps the `sp.` ones — exactly backwards.

**Keep an `sp.` isolate that BV-BRC has assigned to a real ICTV species.** The
awk test above catches the organism name, and some deposits carry `sp.` in the
isolate name while their species label is a proper binomial. Those are
classified viruses, not catch-all bins: list every hit's species label before
dropping it, and keep the ones with an assigned binomial. Curator's decision,
Tobaniviridae, 18 Nov 2026:

| organism name | species label | |
|---|---|---|
| `Serpentovirinae sp. isolate C18` | *Sertovirus cona* | **in** |
| `Serpentovirinae sp. isolate K48` | *Septovirus foka* | **in** |
| `Serpentovirinae sp. isolate L25` | *Infratovirus latu* | **in** |

Each was the only genome of its genus in the dump, so the awk test alone would
have deleted three of Serpentovirinae's seven genera. The other 125 `sp.`
records in that family had no assigned species and stayed out.

**Why this is an intake rule and not a cleanup.** An `sp.` bin is a catch-all:
BV-BRC files unrelated environmental assemblies under one taxon id, so the
"taxon" is not a virus and its deposits are not homologous. Measured in
DensovirinaeAmbi, taxon 2050976 (`Ambidensovirus sp.`, 50 genomes) holds capsid
deposits of 536–942 aa in classes that share **27–38% identity between classes
and 78–86% within** — far below the 80% this project requires before anything
shares an alignment, and with **zero of 29** shorter deposits sharing a
C-terminus with the longest, so they are not nested alternative starts either.
One profile built from such a bin, `VP.12`, then matched other genomes' VP2
frame and produced 36 of that module's 40 VP1/VP2 coordinate collisions.

That module took in **88 of 184 genomes** from three `sp.` taxa. None of them
should have been there, and no amount of re-binning downstream fixes a bin
whose members are not the same virus. See `lowvan-out-of-scope-taxa` for the
other descoping decisions already made.

**Fetch the dump with `fetch_bvbrc.py`, not a per-line loop.**
`query_PATRIC_bob.pl` opens a new `P3DataAPI` object and issues one `eq` query
for every input line: 268 keys/min, which put the Hepacivirus dump at 4h17m for
the genome lookups and six hours more for the annotations. The API takes
`in(field,(v1,...,v150))`, so batching cuts round trips ~150x and threads do the
rest -- the same two steps then took **0.8 minutes each, ~110,000 keys/min**.

```bash
python3 scripts/fetch_bvbrc.py --core genome_feature   --key patric_id \
        --fields patric_id,product  --in rep_ids.txt --out <T>.uniq.id_ann
python3 scripts/fetch_bvbrc.py --core feature_sequence --key md5 \
        --fields md5,sequence       --in <T>.uniq.md5 --out <T>.uniq.seq
```

Values are **percent-encoded**, which is not optional and is not obvious:
measured against the API, a bare `patric_id` returns HTTP 400 because of the
pipe, `"double-quoted"` returns 400 for every key type, and percent-encoded
returns 200. It resumes from a partial output file, so it can take over from an
interrupted serial run.

**Realign the three `uniq.*` files after any resumed or mixed fetch.** They are
joined by line index, and appending to a partial file destroys that: the
Hepacivirus dump came back 100,855 / 103,166 / 100,290. Rebuild all three in
one pass from `uniq.md5` order, dropping md5s with no sequence, and keep the
originals in `pre_realign/`.

**Run that before anything else.** It checks that every protein md5 named in
`id_md5` actually has a sequence, and that the three `uniq.*` files are
line-aligned. The step that builds `uniq.md5` selects protein-coding features
with a positive filter on the feature id, and omitting one shape — `peg` — cost
this project 45% of its protein diversity with no error anywhere. The commands
that produce the dump, and the safer form of that filter, are in
`references/inputs.md`.

### 2. Triage the annotation strings

Histogram every annotation string by genus, then write rules mapping strings to
feature keys. This is the step that determines everything downstream, and the
step where mistakes are least visible.

**Discard anything the source annotates as partial or incomplete.** Not binned,
not rescued, not parked in outliers — a deposit that says `, fragment`,
`, N-terminal`, `, C-terminal` or `truncated X` is the submitter telling you the
sequence is not the whole protein. `collection_engine.py` enforces this before
any rule is tried. No length window can substitute for it: rotavirus VP7 is
326 aa in RVA and 244–251 in RVB/RVG/RVJ, so the window has to reach down to
~195, and a *truncated RVA* VP7 at 276 passes it — there were 10,105 of those
against 5,461 full-length RVA records. **`truncated` is always discarded**, in
either shape. **`putative` is kept but must be earned** -- it claims uncertain
identity, not incompleteness, so the record goes to UNASSIGNED and the homology
rescue adopts it only at >=80% identity over >=60% of the query, rather than
being binned on the submitter's guess.

Read `references/annotation-triage.md` before writing rules — it covers the
**U-number trap** (positional labels like `U1`/`ORF3`/`VP2` are not homology
groups, and **neither is a mass**: "p22" is four different proteins in
Crinivirus while "p59" and "p60" are one), genus-dependent synonyms, why every
rule needs a genus column, why a **bimodal** feature needs an explicit length
window rather than a median, and how to **discover** accessory features by
clustering instead of naming them off the source's masses.

**The deposited NAME is a submitter claim, like every other field.** The
literature-authority rule at the top of this file is usually applied to
boundaries and splicing. It applies just as hard to which protein a sequence
*is*. Submitter names are frequently wrong, and a name rule that is right about
the string can still put the sequence in the wrong collection.

This bites hardest on **nested alternative-start forms** — VP1/VP2/VP3,
Rep78/68/52/40 — because the forms are ~100% identical where they overlap, so
nothing downstream can separate them once they are mixed. Get the literature's
size for each form, then check the collection against it:

```bash
#  length classes per collection, per species -- a nested form carrying its
#  parent's length class is the defect, and it is visible nowhere else.
python3 scripts/capsid_length_audit.py --workdir . --module <Module>
```

Measured on Parvoviridae, 30 Oct 2026. B19 VP1 is 781 aa and VP2 is 554 aa —
VP2 is VP1 without the 227-residue VP1u (PMID 11799199; RefSeq NC_000883
`VP1 2624..4969`, `VP2 3305..4969` agrees). **40 unique deposits named "VP2"
were 781 aa**: VP1 under the wrong name.

That alone would be survivable. What made it fatal is a build-time
interaction: `fasta-cluster-pssm` drops any cluster whose consensus is a
**substring** of another cluster's, and the real 554 aa VP2 *is* a substring of
VP1. Its log said `1 clusters kept, 2 dropped as truncated (1 within 2, 3
within 2)` — the two genuine VP2 clusters were discarded and **VP2 shipped as a
VP1 profile**. The module then called VP2 at VP1's exact coordinates in
**281 of 295** genomes. Every QC step passed: the profile recalled its own
training data perfectly, the call rate was 99%, and the annotation string was
correct. Nothing but the length distribution showed it.

TetraCopiparvovirus had the same defect at larger scale and in both
directions: **66 of 89** Tetraparvovirus "VP2" members were VP1-length
(914/925/931/933 aa, one class per species) while 26 VP1-length-named deposits
were the 555 aa VP2. 117 of 269 genomes called VP2 at VP1's coordinates.

**The test that settles it, and it is structural rather than nominal:** VP2 is
an exact C-terminal substring of VP1 from the same genome. Where a genome
deposits both forms, the longer is VP1 and the shorter is VP2 **whatever the
labels say** — 34 of 34 pairs nested exactly, and in 22 of them the labels were
inverted.

Two consequences, and both are required:

1. **Re-bin on the literature's size, not the name.** A mislabelled deposit is
   moved, and the move is logged with its count.
2. **Rebuild the alignment and the PSSM from pure examples.** A contaminated
   collection does not become clean by renaming rows in a report — the profile
   was built from the mixed set and has to be rebuilt once each collection
   holds one form only.

Compare lengths **per species**, never per module or per genus. Tetraparvovirus
alone spans VP1 at 914 (human parvovirus 4), 925 (porcine parvovirus 3 and the
hokoviruses), 931, 933 and 1032 aa (porcine parvovirus 2), so a genus median of
1032 declares every real VP1 below it a VP2, and a module-wide one is worse.

**Anchor on a measured pair, never on a ratio of the parent's length.** The
tempting rule — "a VP2 at ≥ 0.85 × its species' VP1 is really a VP1" — was
simulated before it was written and would have moved **143 genuine
Amdoparvovirus VP2 deposits**. The VP1→VP2 offset is family-specific: 227 aa
in Erythroparvovirus, ~370 in Tetraparvovirus, ~42 in Amdoparvovirus
(689 → 647). No single fraction separates the forms across a family. What does
work: where one genome deposits two forms, the shorter an exact C-terminal
substring of the longer **and** the existing labels already agree with that
order, that pair *measures* both forms for that species. Assign every member of
the species to the nearest anchor in **relative** distance, so a 42 aa offset
separates as cleanly as a 370 aa one.

A length-**class** ranking is only the fallback, and it fails quietly when a
species shows more classes than there are forms. Porcine parvovirus 3 deposits
VP1 at 925, 883 and 880 aa and "VP2" at 806, 804, 688 and 513 aa; that split
into four classes, a `2 <= classes <= forms` guard skipped the whole species,
and a VP1-length VP2 profile called VP2 at VP1's coordinates in 23 genomes.
The anchor from its one both-forms genome (VP1 = 883, VP2 = 513, nested)
resolves all seven deposits.

**Then ask which END the member shares with the parent.** A nested form is an
alternative *start*: it carries the parent's C-terminus and is missing the
parent's N-terminus. A deposit that begins at the parent's **residue 1** and
stops short is the opposite — a truncated parent under the wrong name — and no
length rule can tell the two apart, because both are merely "shorter".

Every "VP2" deposit of porcine parvovirus 2 (606, 654, 713 aa) and of porcine
parvovirus 4 (394, 427, 485 aa) starts at VP1 residue 1. Neither species has a
genome depositing both forms, so no anchor reaches them; the six built two VP2
profiles out of VP1's N-terminus, which then called VP2 at VP1's own
coordinates in **132 genomes**. Send them back to the parent form, where the
ordinary truncation QC drops them — `fasta-cluster-pssm` already discards a
cluster whose consensus is a substring of another's. Never leave them in a
sub-form.

Both tests are in `capsid_length_audit.py`, which compares a form only against
the forms it actually **nests with**, as connected components of the nesting
graph. A flat set is not enough: Bocaparvovirus nests VP/VP2 and, in two
deposits, NS1/NP1, and with one combined set NS1 and VP1 — both ~685 aa in
porcine bocavirus 3 and entirely unrelated — reported each other.

The logic lives in `scripts/collection_engine.py`; a taxon's
`build_collections.py` declares only its own rules and calls `run()`.

Output: `collections/<Module>/<FEAT>.fasta`, plus `synonyms.tsv`,
`UNASSIGNED_TRACKING.tsv` and `NOT_MODELLED.tsv`.

#### 2a. DECONTAMINATE THE COLLECTIONS AGAINST THE LITERATURE, BEFORE ANY PROFILE EXISTS.

**This step is not optional and it does not move later in the pipeline.**

> *"You need to decontaminate the pssms using the literature as your guide
> earlier in the pipeline before we start evaluating coverage etc. This is
> costing too much time."* — the curator, 5 Nov 2026, after the second
> contaminated bin in one family.
>
> *"The lengths, etc. need to be cross checked with the literature before
> binning or at the time you are checking the alignments, not after you have
> done successive coverage runs."* — same day.

**The profile is where contamination becomes permanent.** Once a mixed
collection is a PSSM, every later check agrees with it — the profile recalls
its own training data, the call rate is unaffected or better, and the
annotation string is correct. The only symptom is duplicate calls, which look
exactly like a cutoff problem. Chasing it there means a coverage run to find
it and a rebuild of everything downstream to fix it, which is the most
expensive possible place to learn that two genes shared a bin.

#### The frame of a call is the hardest evidence you have

A protein cannot occupy two reading frames. So the frame of each call,
measured relative to the module's main ORF on the same strand, separates
coding units that nothing else separates — not identity, not length, not
position. It costs one pass over the feature tables:

```bash
#  (start - mainORF_start) % 3, per feature, plus whether the call lies
#  inside the main ORF's span. One frame per feature is the clean result.
python3 scripts/frame_audit.py --ann <annotation_dir> --main ORF1
```

**A feature whose calls split across two frames is a mixed collection**, and
its profiles are calling two different proteins under one name. **Two features
at the same position fraction *and* the same frame are one protein under two
names** — the U-number trap in its structural form.

Measured on Anelloviridae, 3–4 Dec 2026. Alphatorquevirus carried four feature
names on one locus inside ORF1, which is two coding units:

| feature | calls | frame rel. ORF1 |
|---|---|---|
| UNC | 1852 | +1 (99%) |
| ORF3_LONG | 653 | +2 (97%) |
| ORF3_SHORT | 1830 | +2 (97%) |
| ORF3, before growth | 1429 | +1 (97%) — a duplicate of UNC in 893 genomes |
| ORF3, after growth | 1878 | **+1 in 946, +2 in 924** |

That last row is the trap, and it is worth more than the rest of the table.
Growing ORF3's collection from proteins extracted out of the genomes it had
**failed** on took the call rate from 76.1% to 99.9% — and made the feature
incoherent, because the genomes it failed on carried the *other* frame's
protein at that locus. **Coverage went up while the feature got worse.**
Position agreed, length agreed, and mmseqs at 25% identity agreed; only frame
dissented.

So when a bootstrap grows a collection from its own failures — which is the
right way to widen a thin profile — **audit the frame of the result before you
believe the new call rate.** The same pass then does the cross-module work for
free: tabulating position-in-main-ORF and frame across six Anelloviridae
modules showed one orthologue named `UNC` in two modules, `ORF3` in two more
and `ORF2/2` in a fifth, which cross-module search then confirmed at 40–58%
identity against a 26–29% cross-genus null.

So: **write down what the literature says each named feature measures, with a
PMID, before you build anything.**

```bash
#  1. one entry per NAMED feature; every range needs a pmid, and the tool
#     refuses an entry without one.
#     {"FIBER_SHORT": {"min": 250, "max": 460, "pmid": "8263936",
#                      "note": "HAdV-40 NC_001454 28751..29914 = 387 aa"}}
$EDITOR length_refs_<Module>.json

#  2. audit, with --require-refs once the vocabulary is settled: a named
#     feature with no literature range is then a finding in its own right.
python3 scripts/audit_collection_lengths.py --workdir . --module <Module> \
        --refs length_refs_<Module>.json --accept accept_<Module>.tsv \
        --require-refs --write-md <Module>/LENGTH_AUDIT.md
```

Resolve every finding by re-binning, or sign it off with a reason via
`--accept`. A signed-off finding **stays in the report** with its reason
beside it — grade it honestly, `PROVISIONAL` or `UNEXPLAINED` where that is
the truth, because an exception list that hides its own entries is the same
failure this step exists to prevent.

**Two gates enforce it, and the first is at the build:**

- `build_features.py` **refuses to build profiles** without a current report
  saying `Unresolved: 0`. `--force-uncurated` overrides, for an experiment.
- `install_module.py` refuses to install on the same condition.

A clean report that is older than the collections is treated as missing, so
re-run the audit after every re-bin.

Three traps, each of which cost a rebuild in Adenoviridae:

- **Key species on the taxon id**, which is the genome id's prefix —
  `10524.1311` → `10524`. Not on the genome NAME: "Human adenovirus 41
  Hannover_2022" and "Human adenovirus 41 DOM03186" are one species under two
  strings, and the name key reported 53 within-species matches as
  cross-species *while this very defect was being diagnosed*.
- **A label is a claim about a gene, and two schemes can disagree.**
  "fiber-1" is positional, "long fiber" descriptive. They agree in
  Aviadenovirus and are INVERTED in Mastadenovirus, where `NC_001454` puts
  the 387 aa SHORT fiber first. One regex shared between the two genera put
  two proteins across three bins, at 95-99% identity to each other.
- **Short is not the same as partial.** A filter at 60% of the species median
  deleted 578 sequences, most of them real — 197 `E4ORF67` deposits at
  exactly 83 aa. A length repeated across unrelated genomes is a FORM; an
  unmarked fragment is a ragged singleton. Judge on multiplicity, not size.

What it finds is not always a fragment. Mastadenovirus `UXP` held **1,206
copies of a 55 aa exon beside 65 copies of the real 217 aa spliced protein**
(PMID 17881437), so the profile was trained on the exon. The giveaway was
structural, not numeric: 17 of 25 long members begin with a short member's
exact sequence, which is what "initiating in the U exon" predicts.

#### 2a-ii. Then ask whether each bin should exist at all.

The length audit asks whether a collection's **members** are the right size.
`audit_contamination.py` moves individual mislabelled sequences **between**
collections. Neither can see a collection that **should not exist**, and that
is a third defect with the same invisible signature.

The accessory-discovery pass declares every unassigned cluster that reaches
the member floor as `UNC1..UNCn`. It cannot tell a pile of partials, or a
second copy of a protein that already has a name, from a new protein. Each of
those becomes a feature, gets a PSSM, and then calls real loci belonging to
somebody else.

```bash
python3 scripts/audit_bins.py --workdir . --module <Module> \
        --protect K22:K33 --protect UXP:U_EXON \
        --accept accept_bins_<Module>.tsv --write-md <Module>/BIN_AUDIT.md
```

Measured on Mastadenovirus, 5 Nov 2026 — **25 of 115 collections, 293
sequences**:

| verdict | n | example |
|---|---|---|
| DUPLICATE | 3 | `UNC16` was `POL` at 99.8% identity, 1187 aa against POL's 1190 |
| FRAGMENT | 15 | `UNC23` was 100% identical to `E1B55K` over 95% of itself and **17%** of E1B55K |
| INCOHERENT | 3 | `UNC34`'s seven members fall into three groups sharing 23–32% |

Aviadenovirus adds 14 more (2 + 9 + 3), Siadenovirus one, Barthadenovirus
none.

`E3_CR1D` is the one to remember: a **named** feature, 29 members, median
**46 aa**, 96.6% identical to `E3_CR1B`. A fragment wearing a feature name.
Partials are discarded at triage, and **a partial that became its own feature
is still a partial**.

**This cannot be fixed with a cutoff, which is the trap.** A cutoff separates
a profile's true loci from its false ones. These profiles score *higher* on
the foreign locus than on their own, because the foreign protein is what they
were built from — `UNC34` reached **80 bits on E1B19K's locus against 33 on
its own** and produced 90 false E1B19K calls. Across three modules only
**8 of 53** contested cutoffs could safely be raised at all. The symptom is
duplicate calls, which look exactly like a cutoff problem, so it gets chased
through coverage runs: the most expensive place in the pipeline to find this
and the least likely place to understand it.

**Measure the bin against itself before you judge it against anything else.**
The first version of this test asked only "does this bin match a named feature
at 25–55% across its full length". That is *symmetric*, so it flagged both
halves of every divergent paralogue pair — Aviadenovirus `ORF12`/`UNC8` at
44–46%, `ORF20`/`UNC47`, `ORF9`/`UNC4`, Barthadenovirus `RH4` and `RH6`
against `RH2` — and proposed retiring `ORF20`, a named feature with 99
members. Divergent paralogues are *supposed* to sit at 30–45%; that is what
makes them paralogues. What separates `UNC34` from `ORF20` is not its distance
to `E1B19K` but its distance to **itself**. So the tool measures within-bin
identity first and reports a coherent divergent bin as `PARALOGUE` —
information, never retired.

**Measure that coherence by connectivity, not by an average.** The first fix
used median within-bin identity, and `UNC34` passed it as "coherent at 50%":
three near-identical sequences pulled the median above the margin while the
bin was still three groups. Single-linkage answers the actual question — at
least `--min-component` (default 70%) of the bin in one component at 40%
identity over half the query. `UNC34`'s largest component holds 3 of 7.

**A bin can be several proteins without resembling any named one, and that is
a question, not a defect.** `SPLIT` reports it and never blocks, because no
linkage threshold both holds a real family together across host species and
detects a mixed bin: at 40% it flagged Barthadenovirus `FIBER`, `K22`, `LH1`
and `LH2`, every one of them real. Discarding such a bin would throw away
novel proteins; splitting it is a curator's call.

#### The order these checks run in, and it is not negotiable

**Nothing is retired until steps 1–3 have been done on it.** Each step can
only *clear* a bin for the next one; none of them can skip ahead. Written out
because the first draft of this section put step 4 at the top, where it reads
as a shortcut past the two checks that protect real proteins:

1. **Drop members below the 0.80 identity floor.** They violate the binning
   rule and should never have clustered together, so no genome or literature
   check is owed to them. If nothing survives, the bin dies here.
2. **Locate the survivors in a genome.** Viruses rarely carry blank sequence.
   Unoccupied space → keep. Overlapping another ORF → step 3.
3. **Check the literature for the overlapping case.** An overlap can be real
   biology or an errant submitter's ORF call, and only a paper separates them.
4. **Only then may region coverage retire what is left as chaff.**

Skipping 2 and 3 is how a real protein gets deleted: `UNC58` would have looked
like chaff in a complete E1B region, and locating it showed it *was* E1B 19K
at its canonical locus.

**When a region's bins already match the taxon's genome organisation, the
leftovers in that region are chaff — discard them and move on**, once steps
1–3 above have cleared them. This is a budget rule as much as a correctness
one, and it is the curator's, 5 Nov 2026:

> "It is often more expedient to throw away proteins that are odd if you have
> a good clean verified set of bins that match the genome organization of the
> taxon. Scrutinizing the chaff — and what an errant researcher may have named
> these incorrect ORFs — is not worth our time if the bins for regions like E4
> are already clean, in place, and match the adenovirus genome structure."

Worked example. Mapping one Mastadenovirus genome's E4 region onto the
features showed only `E4 34K` binding correctly, because "34K" is a known
synonym for E4orf6; `E4 ORF A`–`ORF F` and `E4 17K` had scattered into
`UNC29`, `UNC19`, `UNC43`, `UNC51` and two unbound strings, with **`UNC19`
holding two different E4 ORFs** — which is why it produced 31 false `E4ORF6`
calls. About 64 deposits across the dump use that lettering.

The tempting move is to establish which letter is which E4orf number and
re-bin them. Don't, unless the region is actually short of something. Check
coverage first:

```
E4ORF1  251 seqs / 112 taxa      E4ORF5   68 /  31
E4ORF2  275 / 122                E4ORF6  370 / 148
E4ORF3  161 /  86                E4ORF67 233 / 100
E4ORF4  217 / 101                union: 188 taxa
```

Every canonical E4 ORF is present and deeply sampled, so the letters add no
protein the module lacks — only the risk of putting four proteins in the wrong
four bins, which is how the fiber problem began.

So the letters are not worth a literature pass **as a naming question**. They
are still worth steps 1–3 **as ORFs**: locate each surviving bin in a genome
first, because a complete region tells you the chaff adds no protein, not that
a particular bin is chaff. Retire what those steps clear, and nothing else.

**The test is coverage against the known organisation, not bin count.** Run it
before spending a literature pass on an odd bin: if the region is complete,
the odd bin is chaff; if the region is *missing* a protein the taxon is known
to encode, the odd bin may be it, and then step 2b applies.

**A mutual duplicate must not retire both halves.** Aviadenovirus `UNC11` (15
members) and `UNC15` (13) are the same protein at 98.9%, so each is the
other's duplicate and each earns a DUPLICATE verdict — retiring the pair
deletes the protein from the module. The larger bin is reported as `KEPT` and
only the smaller is retired.

**A FRAGMENT verdict needs structural support, or at least no structural
contradiction.** Cross-genome identity cannot tell *a piece of that protein*
from *a relative that shares a conserved region*, and for a conserved-domain
family it reliably says the wrong thing. `E3_CR1D` — 29 deposits, median 46 aa,
96.6% identical to `E3_CR1B` over 7% of it — is a textbook fragment by
identity, and **not one of the 29 is a substring of a `CR1B` from its own
genome**, with nine of them having a same-genome `CR1B` available to be a
substring of. CR1 stands for *conserved region 1*: the CR1-α/β/γ/δ proteins
share a conserved region by definition, so the rule was measuring the very
thing that makes them a family. Retiring it would have deleted a real protein.
The tool now reports that case as `CONSERVED-REGION` and never retires it.

What `E3_CR1D` did need was a re-bin, not a retirement: 12 of its 29 members
match the masses its own submitters gave (66–109 aa for "7.7 kDa"/"11 kDa")
and 17 are a ragged 29–57 aa spread, almost all from one taxon — unmarked
fragments by the multiplicity rule. Drop those and the profile rests on 12
sequences that are certainly the same protein.

**Members below the 0.80 identity floor are discarded before anything else is
asked.** They violate the binning rule and should never have clustered
together; no genome or literature check is owed to them. Applied to four
flagged bins this resolved one outright — Barthadenovirus `RH6`'s three
members have best siblings at 74%, 74% and 40%, so the bin dies on the floor
alone — and it shrank the rest to a conserved core worth asking about:
`UNC58` 4 → 3, `UNC29` 9 → 4, `UNC5` 5 → 2.

**Then ask where the surviving ORF sits in the genome, because viruses rarely
carry blank sequence.** If it occupies unoccupied space, keep it. If it
overlaps another ORF, the literature decides. `UNC5` sits with a 53 bp
abutment on one side and an **893 bp gap** on the other — its own space, so it
stays. `UNC58` turned out to be `fig|47680.6.CDS.2`, product **"small E1B"**,
immediately downstream of `E1A` and overlapping the 5′ end of "large E1B" by
61 bp: that is the textbook E1B arrangement, 19K and 55K sharing a promoter
and overlapping in different frames. So it is real — and real *as E1B 19K*,
38% identity being a divergent species. It merges into `E1B19K` rather than
surviving as a feature of its own.

Declare nested and spliced forms with `--protect`: `K22`/`K33`,
`UXP`/`U_EXON`, `E1A`/`E1A_243R`, `E4ORF67`/`E4ORF6` and the nested capsid
forms all trip FRAGMENT by construction. Nothing is protected by default,
because getting that list wrong deletes real biology — the curator names them.

**Put the pairs in `collections/<Module>/protected_pairs.json`, not in flags.**
A flag list is re-typed from memory on every run, and the pair you forget is
reported as a defect you then have to re-investigate. Orthohepadnavirus,
24 Nov 2026: a 2 h 12 m run returned three findings — `S` matching `M`, `M`
a partial of `L`, `PRECORE` the same protein as `C` — every one of them a
nested in-frame isoform sharing a stop, and every one of them a pair that was
simply never declared. The file is read automatically and merges with
`--protect`.

Protection **suppresses findings**, so write down why each pair is protected,
with evidence that does not come from the audit. For the envelope family it
was length: S 210–249, M 255–299, L 360–431 aa are three disjoint windows, so
a misfiled M would be a 255+ aa member of a bin whose largest is 249.

**Adding a pair is free; re-measuring is not.** `--protect` is applied in
`verdict()` and never touches the blast, so pass `--cache <file>` and a
protection change re-judges in seconds:

```bash
python3 scripts/audit_bins.py --workdir . --module <Module> \
        --cache .binaudit_cache.json --write-md <Module>/BIN_AUDIT.md
```

The key is the content of every collection plus the measure thresholds —
editing a collection or a threshold invalidates it, editing the protections
does not. Nothing is keyed on mtime, because a Box sync touches files that
have not changed.

`ship_module.py` copies `BIN_AUDIT.md`, `LENGTH_AUDIT.md` and
`protected_pairs.json` into the module directory in the repo. Without the
pairs file the audit is not reproducible: re-run elsewhere it reports the
defects that were deliberately waived.

`build_features.py` **refuses to build profiles** until this report exists and
reads `Unresolved: 0`, on the same terms as the length audit, and a report
older than the collections counts as missing. `--write` **moves** a retired
bin to `collections/retired/` with its verdict in `RETIRED.tsv`; it is never
deleted, so the decision can be read back and reversed.

#### 2b. Check the literature against the calls. This step is not optional.

Everything above is built from deposited annotation strings. **A protein that is
real biology but was never annotated in the genomes you dumped is invisible to
this build.** It does not appear as a gap, as UNASSIGNED, or as a low count — it
simply never appears, and the module ships without it while every number on the
page looks clean. No amount of staring at `synonyms.tsv` will find it, because
it is not in `synonyms.tsv`.

So write down what the group is **known** to encode, from the literature, with a
citation per protein, and score the vocabulary against that list:

```bash
python3 $LOWVAN_KIT/skill/scripts/check_literature_gaps.py \
    --module <Module> --probes probes.json --verify-pmids \
    --write-gaps LITERATURE_GAPS.md
```

Probe for accessory and regulatory genes, oncogenes, alternative-start products,
cleavage products that carry their own names, and spliced fusions. Verdicts:
`PRESENT`, `RECOGNISED` (bound to NOT_MODELLED — a deliberate call), `UNBOUND`
(deposits exist but your rules missed them), `BELOW_FLOOR`, and `ABSENT`.
**`ABSENT` and `UNBOUND` stop the run**, but they mean different things.
`UNBOUND` is a defect in your rules — the deposits are in the dump and triage
missed them. `ABSENT` is not a defect in anything: **BV-BRC is never complete or
correct relative to the literature, and is not expected to be.** It is a prompt
to decide whether the protein belongs in the module and, if it does, to source
it elsewhere. `--allow-absent` records that decision.

The case that put this in the skill: **Betaretrovirus Rem**, a described MMTV
Rev-like nuclear export factor, has **zero** calls across the module's 129
genomes. Nothing in the build would ever have mentioned it. It is now a declared
`special: splice` feature with 7 references built from NCBI — so the answer to
ABSENT was to go and get the sequences, not to record a shortfall. The same pass
caught glyco-Gag and R-peptide sitting unbound in Gammaretrovirus and lifted
bound-by-rule from 88.6% to 94.6%.

**A CDS with more than one intron: `--introns N`.** N introns means N+1 exons
and N SD/SA pairs per reference, which is what `multi_splice()` in
`get_splice_variant_features.pl` consumes. Count the junctions the **coding
sequence** crosses, not splice events in the transcript: a leader junction
upstream of the start codon is not one of these.

Until 4 Dec 2026 the builder wrote one pair only, while the caller had read N
since 1 Dec — and that asymmetry is the thing to take from it. **A product that
cannot be written down is never asked for**, so it is never dropped and never
counted: TTSuV2's published ORF1/1/2 and ORF2/2/3 were simply absent from
`IotaKappatorquevirus` while every page about that module stayed internally
consistent. When one half of a pipeline is narrower than the other, the narrow
half sets the scope and nothing announces it.

Expect the **first exon** to be the obstacle. ORF1/1/2's exons are 40, 38 and
203 aa, and a genome-wide tblastn at 1e-5 reports only the last two — on the
genome the junctions were taken from — so every genome drops as "without N+1
usable HSPs", which reads like biology and is a search threshold. The builder
re-searches the uncovered N-terminal residues against the sequence upstream of
the exon it did find. Only the first exon is rescued: a missing internal exon
would have to be placed between two known boundaries, which is the junction the
method exists to measure.

**Building the references: raise `--nudge` before you conclude anything.**
`build_splice_refs.py` defaults to 12 nt, and that default decided the answer
for Parvoviridae: Amdoparvovirus NS2 gave **14** references at 12 and **227** at
24; Protoparvovirus NS2 gave **1** and **162**. A build that returns a handful
of references is usually this, not biology.

**Then check the product against the deposit, not just the junction.** A
canonical GT..AG with a clean translation is not proof — see
`splice-ref-junction-is-not-proof`. Protoparvovirus NS2 splices at a **GC..AG**
donor at intron 1472 nt, and `build_splice_refs.py` can never find it, because a
GT sits inside the same window and wins; `--noncanonical` does not help, since
it only fires when no GT..AG is there at all. Every canonical build came out 10
to 11 residues short and looked perfectly healthy. What found it was comparing
the spliced product to **that genome's own deposited protein**: 22 of the 24
genomes that have one reproduce it byte-for-byte at that junction.

`build_second_acceptor.py` is for the other half of the problem — a second
product sharing one donor, whose exon B is too short for tblastn to place.
Amdoparvovirus NS3 is 71 aa with a ~61 aa first exon, so exon B is about ten
residues and the two-HSP build found 7 references where NS2 found 227. It scans
acceptors from a reference set that already built, and it scores **exon B
only**: exon A is shared, so whole-protein identity is ~0.77 for almost any
acceptor that yields the right length, and scoring on it picked a 428 nt intron
in 135 of 173 genomes against the 1333 nt the two-HSP build had measured. Pass
`--deposits` and `--intron`, and take the intron from references that built
from two HSPs or that reproduce a deposit — never from the scan's own output.

**A product with more than one intron takes one reference with several SD/SA
pairs.** Since 1 Dec 2026 `get_splice_variant_features.pl` reads any number of
`SD:` / `SA:` pairs from a header, in transcript order, one per intron. Windows
are pooled per junction index across the set, the stop must fall in the last
exon, and the call carries one location tuple per exon. A one-pair header takes
the original code path unchanged, so existing sets need nothing. Polyomavirus
17kT, T′ and the Epsilon sT exon sets, and adenovirus `UXP_SPLICED`, are built
this way. Format and an example are in `Splice-Variants/README.md`
("More than one intron").

Carry literature junctions to other genomes by alignment:
`extend_anchor.py` aligns the whole region around a paper's genome (good when
the region is one HSP), and `extend_windows.py` aligns each SD/SA window
separately (needed when the region breaks into several HSPs; adenovirus UXP spans
7.4 kb). **Do not place junctions de novo** by the nearest GT..AG or a
pyrimidine tract: on Polyomaviridae Large T that disagreed with the genome's own
deposit in 130 of 136 genomes. Check every set with the deposit-reproduction
test before installing it. Where no reference reaches a genome, the product is
not called there, and the audit says so.

#### Grow the reference set: one genome's product is the next genome's query

A literature isolate is one point in a genus, and projecting it onto the genus
reaches only its own neighbourhood. But every genome the projection *does*
reach yields a new protein that is closer to the rest -- so the set grows
itself. Seed round 0 with the authors' own deposited `join()` proteins, run
`build_splice_refs.py`, cluster the products, and use the cluster
representatives as round 1's queries, repeating until a round adds nothing.

Measured on Alphatorquevirus, 4 Dec 2026, over 150 genomes: 2 literature
queries reached **28.0%**, their products as 12 queries reached **82.0%**, and
round 2 added nothing. The whole gain is in the first bootstrap.

**Guard it against drift** -- a round-5 query descends from a round-0 one
through four intermediates, and nothing in the junction test notices if the
protein has wandered. Every accepted product must still blastp back to the
**original literature seeds**, not to the query that found it. Transitive
discovery is the point; transitive redefinition is not.

**One foothold is enough, and no foothold is fatal.** The same run, seeded with
23 Alpha and Gamma literature proteins:

| genus | round 0 | after bootstrap |
|---|---|---|
| Betatorquevirus | 1 of 406 (0.2%) | **129 (31.8%) in one round** |
| Lambdatorquevirus | 0 of 105 | 0 -- nothing to bootstrap from |
| IotaKappatorquevirus | 0 of 136 | 0 -- nothing to bootstrap from |

A single cross-genus hit carried a whole genus. Two genera got none, which is
the cross-genus identity null doing exactly what it is measured to do -- so for
those, retry seeded with ANOTHER genus's grown set before concluding anything,
and if that still returns nothing, the module ships without the feature and the
audit says why.

#### Check exon A against the genome's own upstream CDS, and repair it

**`build_splice_refs.py` sees only the PLUS strand.** It keeps HSPs where
`send > sstart` and discards the rest, so a gene on the minus strand reports
"no two usable HSPs" in every genome and reads as collinear. EBV LMP-1 came
back 1,437 genomes without a solution for a three-exon gene whose two HSPs are
plainly there, on the minus strand. `build_splice_refs_multi.py` chains either
strand — use it even for a single intron, passing `--introns 1`, unless the
gene is known to be on the plus strand.

`build_splice_refs.py` picks exon A's initiator by walking upstream from the
tblastn HSP and offering every in-frame ATG. On a divergent genome that walk
stops at an **internal** methionine, and the reference carries a truncated
N-terminus that the caller then reproduces on every genome it wins. The
junction is right and the translation is clean, so nothing downstream objects.

The genome itself holds the answer, because exon A belongs to a CDS the module
already calls. Measured on 60 Alphatorquevirus references, every projected
exon A aligned to **that same genome's independently called ORF2 at 100%
identity** over its whole length -- the builder knew nothing of those calls, so
that agreement is the junction's independent confirmation *and* the repair:
where exon A is short, slide its 5' end back to the called start codon, keep
the donor and acceptor exactly where they are, and re-translate.

`splice/repair_refs.py` in the Anelloviridae workdir does this. On 123 grown
references: 82 already had exon A at the right length (100-140 codons, against
117 in the literature), **18 were repaired**, and 23 were dropped -- 13 because
the called start was not in exon A's frame, 9 because the longer product did
not translate, 1 because exon A was too long. The 100 that survived are 100%
GT..AG, 100% stop-free, exon A 112-123 codons against the literature's 117-124,
and products 249-279 aa against the literature's 256-294.

**Do not skip the repair and just drop the short ones**, and **do not gate it
on a length window**. Exon A is the upstream CDS truncated at the donor, and
that CDS is 117 codons in *Torque teno virus* and 91 in *Torque teno mini
virus*: a window taken from one genus dropped **313 of 352 correct**
Betatorquevirus references. The test is an identity, not a range -- exon A
must begin at the anchor CDS's own called start codon. On the grown Beta set
349 of 352 already did, which is the projection and the module's ORF2 profile
agreeing on a start codon independently.

#### When two products share a first exon, score the SECOND exon alone

A whole-product homology guard cannot tell them apart. Anelloviruses splice one
donor to two acceptors ~200 nt apart; ORF2/2 and ORF2/3 share exon 1 entirely,
so a reference that took the *other* acceptor still blasts back to the seeds on
exon 1 and is accepted. Every one of them is a canonical GT..AG with a clean
translation, so nothing else objects, and **4 of 10 test calls came back on the
wrong acceptor.**

Scoring exon 2 by itself separates them, and the deposits already draw the
line. Across the 24 deposited pairs, the second exon of ORF2/2 is **13.8-24.4%
serine** (median 19.2) and that of ORF2/3 is **0.7-8.8%** (median 5.0) -- no
overlap, and that is Asabe 2001's serine-rich phosphoprotein falling out of the
records by itself. `classify_splice_acceptor.py` scores exon 2 against both
literature sets and keeps the one the feature is named for:

| | kept as ORF2/2 | took the other acceptor | exon-2 serine, kept vs strays |
|---|---|---|---|
| Alphatorquevirus | 97 of 120 | 18 | 20.4% vs 7.2% |
| Betatorquevirus | 314 of 351 | 32 | 16.7% vs 4.5% |

It holds in Betatorquevirus, which has **no deposited spliced product at all**
-- all 25 of its RefSeq records, against 24 across TTV and TTMDV that have two.

**And the strays are the other product's reference set.** One growth run gives
both: grow with one product's seeds, repair, then classify twice. Do not run
the second product separately -- seeded on its own it found nothing in
Betatorquevirus, while the same run that built ORF2/2 carried 32 ORF2/3
references along with it.

#### Measure `splice_id` before you believe a coverage number

`get_splice_variant_features.pl` defaults to 95% identity and 95% query
coverage. That is sized for a short, conserved reference like influenza M2,
and on a divergent family it is a **silent coverage ceiling**: the feature is
declared, the references are installed, and the genomes that need them are
simply never called.

Measure it as a hold-out -- for each sampled genome, blastn every reference
**except its own** against it, and take the best match. That is exactly what
the caller sees on a genome it has no reference for.
`scan_splice_thresholds.py` does it. Anelloviridae, 4 Dec 2026:

| genus | id>=95 (default) | id>=90 | id>=85 |
|---|---|---|---|
| Alphatorquevirus | 96.0% | **100.0%** | 100.0% |
| Betatorquevirus | **76.0%** | **94.0%** | 100.0% |
| Gammatorquevirus | **76.7%** | **96.7%** | 100.0% |

**Coverage never binds** -- 100% at the 10th percentile in all three genera --
so only identity moves, and the default was costing Beta and Gamma 18-20
points apiece. 90 is where the curve flattens; 85 buys the last few points and
loosens the guard for nothing. Set it per module (`splice_id`), which
overrides the CLI and is itself overridden per feature.

**A RefSeq type genome is not the right yardstick for this.** The same Gamma
set matches `NC_009225`, the TTMDV type genome, at 84.9% identity over 24% of
the reference -- RefSeq is one record per species and those records sit at the
far edges of the family, not in the dump's dense regions. Measure the
threshold on the population you are annotating, and report the type genomes
separately as what they are: a reach test.

`annotate/tests/splice_multi_intron/run.sh` is the regression test (an SV40
genome rotated so 17kT exon 2 crosses the origin). Run it after any merge that
touches the splice caller: a whole-file "take theirs" from an older checkout
drops the multi-intron path silently.

**Verify every PMID; do not write one from memory.** Of three written from
memory on 27 Oct 2026, two resolved to unrelated papers — an Italian cardiology
trial and an SV40 T-antigen study — and both looked entirely plausible as bare
numbers. `--verify-pmids` resolves each against PubMed and prints the title.
These go in `PMID_claude_generated`, not `PMID`.

This check is bounded by what you thought to probe for; it cannot find a protein
that is both unannotated and absent from your own list. Say in
`LITERATURE_GAPS.md` what you probed, so the next person can see the edge.

**`UNASSIGNED_TRACKING.tsv` is a list of unfinished work, not a resolution.**
Writing it does not mean nothing vanished — everything in it *did* vanish from
the module, and the file is the record of that, not the remedy. A string in
there with more than a handful of occurrences is a protein the taxon really
encodes and the module does not call.

**So the accessory-discovery pass is mandatory, not optional.** Cluster the
unassigned pool by identity with `mmseqs` and declare each group that reaches
the member floor as an uncharacterized lineage-specific feature
(`filter_unchar.py` splits them into `UNC1..UNCn`). Only a **true singleton**
is left out. Velarivirus shipped with 125 unassigned strings including
`putative transmembrane protein` x43, `p4` x28, `p21` x28, `p25` x26 and
`p60` x25 — none of them singletons, all of them real proteins — because this
pass was never run and nothing objected. Ampelovirus and Closterovirus
shipped the same way.

**The test, before a module is finished:** does any row of
`UNASSIGNED_TRACKING.tsv` reach the member floor? If so the module is not
finished, whatever its quality figures say. `collection_engine.py` now says so
in its own output and `install_module.py` refuses to install silently.

**Read `<FEAT>.outliers.fasta` broken down by genus before accepting a length
window.** A window set from the two biggest genera deletes any genus whose
protein is genuinely a different size, and it does so quietly. Trivirinae
CP was built at 150-280 because Vitivirus and Trichovirus sit at 193-198;
Citrivirus coat protein is ~41 kDa, median 363, so 90 real Citrivirus CPs went
to the outliers file and the collection kept 5 atypical short ones. The
profiles were built with almost no Citrivirus, and the quality run then
flagged Citrivirus CP "too long" against a `max_len` computed from the same
truncated collection — every number self-consistent and wrong. Widening to
150-400 took it from 5 sequences to 95. The same check found the
Mandarivirus coat protein in Alphaflexiviridae, 90 residues longer than the
potexvirus form.

> **This check only started working in October 2026.** Until then
> `<FEAT>.outliers.fasta` was written *only* by `rescue_unassigned.py`, so it
> held the homology-rescued strays and never the sequences the window itself
> removed — the one population the check exists to catch was the one it could
> not see. Those were discarded with no record but a count in
> `RUNT_DROPPED.tsv` / `GIANT_DROPPED.tsv`. Bavovirus VP2 was windowed at
> 250-320 from a median of 287 and lost all six 215 aa VP2s that way: a whole
> divergent clade, annotated `VP2` by the source, Met-initiated, none marked
> partial, and genuine homologs at 25% identity over 192 residues. The
> collection engine now parks window-dropped sequences in that file and prints
> the count, the length range and the filename. **Any module built before this
> may have lost a clade the same way; the cheap test is to re-run
> `build_collections.py` and read the file it now writes.**

**A rescue invalidates `min_len`/`max_len`.** Those bounds are derived from
the collection, so adding sequences to it makes them wrong, and the stale bound
makes `viral_genome_quality.pl` report "Feature is too short" against a protein
the module now models correctly. Refresh them from the collections between the
PSSM rebuild and the evaluation — `work/fix_bounds.py` in the Alsuviricetes
project does exactly this and touches nothing else.

**Re-running `build_collections.py` discards the homology rescue.** It
truncates the collection files that `rescue_unassigned.py` appends to, so a
re-run to adjust one window silently drops every rescued sequence:
Trivirinae VITI_ORF2 fell from 289 to 48 and NABP from 470 to 424
after a change that touched only CP. **Re-run the rescue immediately
afterwards with the same windows, and compare every collection's count
against the previous build before moving on.**

### 3. Build the alignments and PSSMs

#### A collection holds clean, full-length protein — nothing else

A member carrying non-standard residues (`X`, `B`, `Z`, `J`, `U`, `O`, or an
internal `*`) is not sequence. It is gap translation: an `N` run in the
deposited genome, read through. A profile built from it models the gap.

`collection_engine.py` enforces this with `AMB_MAX` — at most 2 non-standard
residues per member, plus a sole-representative exception capped at 1% so that
a taxon with no clean deposit is not silently lost. **Any other path that
writes a collection must gate the same way, and must do it BEFORE clustering**,
not after: ambiguous members *cluster by their shared gaps*, so they do not
merely pollute a bin, they form whole bins of their own, which then build
profiles and call.

In the herpes build an accessory-discovery helper skipped this gate. It put
5,147 ambiguous members (11.5% of all collection members) and **202 profiles
built entirely from gap translation** into 16 modules — including 10 profiles
in HSV `RS1` (ICP4) and 5 in `RL1` (ICP34.5), the real features. One collection
was five copies of a 248-residue "protein" of which 187 residues were `X`.
Nothing downstream catches this: the profiles reproduce from their alignments,
the length audit passes, and the co-call report sees no tie.

`install_module.py --check` now reports any ambiguous member in
`collections/`, as problem `ambiguous-members`. That is the backstop, not the
rule; the rule is that the collection was clean when it was written.

Do not repair such a member by trimming it. A deposit that cannot be read
through has nothing a clean deposit does not, and where no clean deposit
exists, the honest module does not declare the feature.

**Steps 2a and 2a-ii must both be clean first.** `build_features.py` checks
for a current `LENGTH_AUDIT` **and** a current `BIN_AUDIT`, each reporting
`Unresolved: 0`, and refuses otherwise. A profile built from a mixed
collection cannot be detected afterwards by anything except a coverage run,
and a profile built from a bin that should not exist cannot be fixed by a
cutoff even once you have found it.

```bash
cat collections/<Module>/<FEAT>.fasta \
  | fasta-cluster-pssm-2.pl -a "<Annotation string>" -p <Module>.<FEAT> \
      -m 5 -f 0.33 -n 0.75 -c 0 -fd 0.20 -e 3 -efo 0.15 -mi 0.8 -mc 0.8 \
      -p_nterm 65 -n_nterm 3 -nterm_eval_length 10 -nterm-mmseq-id 0.7
```

Those are the documented defaults. `-m 5` is a floor to aim for, not a law: drop
to `-m 2` rather than lose a taxon, and record every departure in a
`BUILD_PARAMS` file next to the feature. When coverage is poor, `-mi` (clustering
identity) is usually the binding constraint, not `-m`.

The upstream pipeline has seven bugs worth knowing about, with patches in
`assets/patches/`. Read `references/pipeline.md` before the first run.

#### Then build profiles for the leftovers

`Leftover_Seqs.aa` holds everything that reached no cluster. It is tempting to
read that as noise. It is the opposite: the leftovers are the **divergent
members**, which is precisely the population a profile set most needs to cover,
and dropping them silently caps what the module can ever call.

```bash
python3 scripts/build_leftover_pssms.py --workdir . --module <M> --key <FEAT>
python3 scripts/build_leftover_pssms.py ... --write
```

It re-clusters the leftovers on their own at the **same** `-mi` — the identity
floor is never lowered — so they get their own chance instead of competing with
the dense clusters that won the first pass. New profiles are numbered `lo1`,
`lo2` … so they cannot collide with first-pass cluster ids.

**The member floor drops to 2 here, and only here.** That is not the same
concession as lowering `-mi`. The leftover pool is *defined* by having failed
the feature's `-m`, so reapplying that `-m` guarantees nothing comes back:
adding 21 sequences to Alpharhabdovirinae P moved exactly one group over the
`-m 5` line in the main pass. Identity still does the quality work — two
sequences that cluster at 0.6 are genuinely related — while the member count
is only asking whether a profile can be built at all.

The evidence this matters is not theoretical. Alpharhabdovirinae P held 2727
sequences, 2231 inside one of 24 profiles and 282 left over, and the module
called a phosphoprotein in only 68% of genomes against 99% for N. Taking the
115 genomes that had a called N and M but no P, and ORF-calling the interval
between them:

```
N->M interval present           115/115   median 1018 nt
contains an ORF                 115/115   median  296 aa
ORF matches the P collection    109/115   median bitscore 513

closer to a LEFTOVER P            85      (no profile covers it)
closer to a CLUSTERED P            0      (a profile exists)
```

Zero. Every uncalled gene was full length, unambiguous, recognisably the right
protein — and none of them resembled anything a profile was built from. The
uncovered population and the uncalled genes are the same set, so the leftovers
are a direct readout of what the module will miss in the wild.

**Check the leftovers before concluding a feature is finished**, and note that
neither self-recall nor a reference panel would have shown this: the profiles
find their own training data perfectly, and the eight-genome panel scores 39/41.

### 4. Curate the alignments

The pipeline produces drafts. Curation is the work, and it is manual — open
`corrected_alis/*.fa` in Jalview and fix them. Non-negotiable checks, from the
LowVan curator's checklist:

- every profile starts at the right Met, or you know why it does not
- no PSSM is a truncated version of a longer one
- the sequences actually encode the protein the key claims
- ends are as similar as possible; a jagged N-terminus means split the cluster

`references/curation.md` has the mechanics: N-terminal splitting, the
truncation QC, identical-sequence collapse, mature-peptide and signal-peptide
derivation, and the Met rule (**flag, never delete**). A precursor often yields
several mature peptides — GPC to signal peptide + Gn + Gc, HA0 to HA1 + HA2 —
and each product's `upstream_ext` / `downstream_ext` follow from its own two
termini; see `references/json-schema.md`.

### 5. Rebuild PSSMs after curating

```bash
python3 scripts/rebuild_pssms.py            # audit
python3 scripts/rebuild_pssms.py --write    # rebuild the stale ones
```

Rebuilds every PSSM from its current alignment and compares bytes, so it finds
alignments edited since their profile was built. Do not trust file timestamps —
cloud-synced directories flatten them. Do not trust the PSSM's embedded query
either: deleting a non-master sequence leaves the query untouched and still
changes every score.

### 6. Derive the cleaved products

Signal peptides and mature chains have no collection of their own — nothing in
BV-BRC is annotated as "mature G". They are a coordinate operation on the parent
CDS you just curated, so they come after the parent is final and must be redone
whenever it changes.

**Re-stage the queries every time the parent is rebuilt.** The ids carry cluster
numbers, and re-clustering renumbers them. A prediction keyed to a cluster that
has since been split would be applied to the wrong sequences, silently.

```bash
python3 scripts/apply_signalp.py --workdir . --parent G \
        --stage-queries Alignments/G_SIGNALP_QUERIES.faa
```

#### First: can the cut site be read from the literature?

**`references/deriving-mature-peptides.md`.** For a polyprotein virus, the
source annotation is the weakest input in the chain. Where a cleavage site is
published, cut there rather than modelling the product — it is better evidence
than the records and it reaches lineages that have none. Pestiviridae NS2 has
69 database records of which 10 end in the right residue; cut at the
protein-sequenced Arg1589–Gly1590 site instead, **110 of 111 derived products
end in the correct Arg**.

It is not automatically better. The same method on Npro *lost* — 58% ending in
the conserved Cys168 against the PSSM's 96% — because a derivation inherits its
anchor's boundary and the capsid profile does not place that junction reliably.
Measure both and keep the winner.

#### Then decide whether you need SignalP at all

**SignalP is optional, and a module without cleaved products is still a valid
module.** Work down this list and stop at the first one that applies:

| situation | what to do |
|---|---|
| the mature N-terminus is documented for a reference protein | use `--motif`. No predictor needed, and this is the *better* answer even when SignalP is available — see below |
| RefSeq carries a `mat_peptide` on a reference genome of this taxon | read the cut site off it, turn it into a motif, use `--motif` |
| neither, and SignalP genuinely cannot run | **drop the `_SP` / `_MAT` features** from the JSON and say so in the build notes. On this machine that should never happen: `signalp6` is on `PATH`. Check `command -v signalp6` before writing that sentence |
| neither, and SignalP is available | run it, then apply it with the checks below |

If the user does not have SignalP, do not stall the build waiting for it. Ask
whether a documented cleavage site exists for any protein in the taxon; if one
does, the motif path is strictly better. If none does, drop the features, finish
every other step, and record the omission so it can be revisited.

**Do not skip the decision silently.** A `_MAT` feature declared in the JSON with
no profiles behind it is worse than no feature at all — the annotator will report
it as missing on every genome.

**Getting SignalP on a machine that does not have it.** On *this* machine it is
already installed and on `PATH` — `command -v signalp6` — so this section is for
a new machine only. It is academic-licensed: the tarball is behind a form the
user submits themselves (name, institution, acceptance of the terms). **Do not
attempt to download it for them and do not accept a licence on anyone's
behalf** — walk them through the form and wait.
`scripts/apply_signalp.py --help-install` prints the steps. Once they have it:

```bash
conda create -y -n signalp python=3.10 pip
conda run -n signalp pip install signalp-6-package/
conda run -n signalp pip install "numpy<2"   # torch <2 cannot use numpy 2
conda run -n signalp signalp6 -ff Alignments/G_SIGNALP_QUERIES.faa -od out \
     --organism eukarya --mode fast --format none \
     --model_dir signalp-6-package/models
```

Then put it on `PATH` rather than leaving it buried in the env, which is the
mistake that cost this project two builds. A three-line wrapper in a directory
the user already has on `PATH` is enough; `/Users/Shared/bin/signalp6` on this
machine is the worked example.

`--model_dir` avoids copying 1.5 GB of weights into the working tree. Without the
numpy pin every prediction dies with `RuntimeError: Numpy is not available`.

**The weights are a separate step from the package, and skipping it fails late.**
`pip install signalp-6-package/` installs the code and leaves
`model_weights/` empty; `signalp6_convert_models` (or `--model_dir` pointing at
the tarball's own `models/`) is what puts the weights in place. A SignalP that
answers `--help` is not a SignalP that can predict, so run one real sequence
through it before building a `_SP` feature into a module's plan.

**Applying it is where the judgement lives.** A prediction is made from one
consensus sequence; the cut is then applied to every member of the cluster, so it
has to be checked against them:

```bash
python3 scripts/apply_signalp.py --workdir . --signalp out/prediction_results.txt \
        --parent G --self-cutoff 30 --corroborate '[KED]FP[ILM]YTIP'
python3 scripts/apply_signalp.py ... --write
```

The tool refuses a cluster when SignalP's probability is below 0.70, when the
first mature residue is not the modal residue in at least 90% of the cluster,
when any member lacks residues on both sides of the cut, or when the rebuilt
consensus no longer matches what SignalP was given. On Rhabdoviridae that
refused 11 of 53 — the correct outcome, not a shortfall.

`--self-cutoff` is the one that catches a real shipping error. A 15-25 residue
profile can fail to score its own training sequences above the feature's
`bit_cutoff`, which means the annotator could never call it. Two Alpharhabdovirinae
clusters scored 27.5 and 28.4 bits against a cutoff of 30 and were withheld; the
mature chains were still built. Measure with `-comp_based_stats 0` — see the CBS
trap in `references/curation.md`.

**Prefer a measured site to a prediction, and record which you used.** This is
also the whole no-SignalP path: where a mature N-terminus is known
experimentally, or is recorded as a `mat_peptide` in RefSeq, `--motif` cuts by
locating that motif and needs no predictor at all:

```bash
python3 scripts/apply_signalp.py --workdir . --parent G --write \
        --motif 'KFP[ILM]YTIP' --motif-evidence "RABV G, 19 aa signal + 505 aa
        mature, N-terminus confirmed by direct sequencing (PMID 6897030)"
```

This matters beyond provenance. A cleavage site recorded as a column number is
true of exactly one clustering; expressed as a motif it re-locates itself after
any rebuild. The Rhabdoviridae `G_MAT` derivation named ten clusters, and one
rebuild later five had ceased to exist and the other five had different
membership — the profiles were being carried forward against a clustering that
was gone. `--corroborate` marks clusters whose predicted mature N-terminus
matches a measured one, so PROVENANCE distinguishes a prediction that agrees with
an experiment from one standing alone.

**A precursor cleaved more than once** — GPC into signal peptide + Gn + Gc, HA0
into HA1 + HA2 — needs each internal product bounded by *both* neighbours. This
tool derives only the leading product. Align the rest by hand from published
sites and set both extensions to 0; see `cleave=` in `references/json-schema.md`.

### 6b. Handle anything that is not collinear with the genome

Before writing the JSON, settle whether the taxon has a protein that a PSSM
cannot call. Three symptoms, all cheap to check and all expensive to miss:

- **A mature peptide is short by a constant number of residues across most of
  the taxon.** A readthrough stop is cropping the match. Set `internal_stop: 1`
  and rebuild that feature's alignments so they span the stop.
- **tblastn of a protein against its own genome returns two HSPs in different
  frames.** A ribosomal frameshift or an edited transcript. Declare
  `special: transcript_edit`, build a nucleotide reference set, no PSSM.
- **A reference genome annotates a `join(...)` CDS.** Same thing, already
  documented by someone else.

```bash
# the frameshift test, on one genome
tblastn -query protein.faa -db genome -outfmt "6 qstart qend sstart send pident sframe"
# two HSPs, frames 1 and 3 -> -1 frameshift.  1 and 2 -> +1.  One HSP -> collinear.
```

**Do not skip this because the source annotation is silent.** BV-BRC held four
records for alphavirus TF and two of them were mis-annotated 6K-E1 fusions in
frame 0; the protein is nonetheless real, mass-spec confirmed in three species,
and is the form predominantly incorporated into the virion. The source cannot
be used to check this class of work, and its absence is not evidence.

Everything about both cases — phase of the slip site, the trailing `*`
convention, CDS vs mat_peptide, how many references, and which evaluation tools
are blind to the result — is in `references/special-features.md`.

### 6c. Choose and write the rep contigs

The JSON's `close_genomes` block is built from these, so they come before it.

**Measure first, and be willing to walk away.** The question is not "how many
references cover every genome" — for a divergent taxon that is one per species
and the answer is always "too many". It is: *with a budget of N references
chosen greedily largest-cluster-first, what fraction of the taxon routes?*

```bash
python3 scripts/repcontig_budget.py --meta <class>.full.tsv \
        --family <Family> --genera <g1,g2,...> --min-len 6000 --budget 25
```

The project budget is **25 references per module**. A taxon that cannot reach
most of its genomes inside that budget is tabled, not forced: Endornaviridae
has 141 species in 141 clusters and reaches ~30% at 25, so it does not ship
however easy its single ORF would be to model. Closteroviridae and Tymoviridae
were tabled at 74.6% pending a split.

A long tail of singletons is not disqualifying on its own — it is a documented
gap, and §07 of the coverage audit is where it gets named.

**Splitting is the lever that usually works**, and it is the same lever as
module partitioning. Betaflexiviridae lumped routes 75.3%; split on genome
organisation into a triple-gene-block half and a single-movement-protein half,
the MP half routes **91.6%** and the TGB half 81.0%. If a module misses the
budget, try splitting it before spending more references.

Then write them:

```bash
python3 scripts/build_rep_contigs.py --contigs Contigs --meta <taxon>.meta.tsv \
        --module <Module> --budget 25 --min-len 6000 --out Rep-Contigs
```

Same selection rule as the budget script, so the shipped set is the set that
was measured — it reproduces the budget figure exactly, and if it does not,
one of the two is wrong. It writes `<Module>.<n>.dna` and the
`close_genomes.json` the JSON block is built from, and reports how many
clusters and genomes the budget left uncovered.

### 7. Write the JSON

**Order matters here and it is not the obvious one.** Collections decide what
the JSON declares (uncharacterized homology groups are discovered from
`collections/UNC*.fasta`), and the JSON decides what the PSSM build targets. So
the cycle is **build collections -> write the JSON -> build features**, not the
reading order of these steps. Building features first simply finds nothing for
any feature the collections just created.

One block per module: `close_genomes`, `segments`, `features`. Set `min_len` and
`max_len` from the collection's own length distribution, and keep `bit_cutoff`
high enough that a genus-specific accessory cannot fire on a sibling genus.
Schema and every field: `references/json-schema.md`.

**The generated `bit_cutoff` is a floor, not a threshold. Raise it from
measured scores once the panel has run.** For a ~230-residue protein
`gen_module_json.py` writes 30 bits. In Tobaniviridae's whole-taxon run that
let a second *Membrane glycoprotein* call land inside the Berne virus replicase
at **30.34 bits**, while the genuine M on the same genome scored 476.8. Self-recall
and the held-out panel cannot see this: both test sequences that really are the
protein. What Tobaniviridae shipped, measured rather than guessed:

- set each feature's cutoff to **half the lowest score among its genuine panel
  calls**;
- **cap it at 500**. Uncapped, ORF1a's cutoff came out at 3,000 and Piscanivirinae
  ORF1a fell from 70% to 33% of the divergent genomes the profile exists to find;
- leave features with **fewer than five panel calls** alone, since one low score
  is not a distribution.

The false call disappeared, no genuine call was lost, and self-recall stayed at
100% on every feature. **After any cutoff change, re-run `collect_registry.py`
and regenerate the registry page.** It reads `bit` from the JSON at the moment
it runs, so a page generated earlier keeps showing the old cutoffs. Tobaniviridae's
first registry went out stale exactly that way.

**Generate it, do not hand-write it:**

```bash
python3 scripts/gen_module_json.py --workdir <M> --module <M> \
        --features <M>/features.json --out <M>/<M>_Viral_PSSM.json \
        [--segments <M>/segments.json]
```

Every number then comes from an artifact on disk — `min_len`/`max_len` from
the built collection's own range **in amino acids**, `close_genomes` from
`Rep-Contigs/close_genomes.json`, `segments` from measured contig lengths in
the dict form the quality script needs. Hand-writing it is how Pestiviridae
shipped with `segments` as `{"Single RNA Segment": 1}`: annotation worked and
quality scoring was dead on every genome.

**Set `copy_num` AFTER the module has been run, never before.** `copy_num` is
what marks a feature essential, so a feature that carries it flags every
genome that lacks it — and essentiality is `called/routed >= 0.85`, which is a
measurement, not a property you can read off a gene's reputation. Deciding it
from the gene's fame put three shipped modules at 0.0% clean. So:

1. `gen_module_json.py` writes the block with **no `copy_num` at all**
2. install, then `run_gto_eval.py` measures `called/routed` per feature
2b. **`qc_duplicate_calls.py` first** — a feature firing inside a longer one
   is present on nearly every genome and will earn `copy_num` it has not
   earned. `apply_copy_num.py` now blocks that case itself: it measures a
   raw and a standalone rate per feature and uses them **asymmetrically** —
   an ADD needs both over the threshold, a DROP uses the raw rate only.
   Adding on a raw rate grants essentiality on another feature's locus;
   dropping on a standalone rate demotes genuine overlapping ORFs, and
   Capillovirus CP sits inside its own polyprotein at a 2% standalone rate.
   Pass `--expected CP:POLY` for architecture that is real
3. `apply_copy_num.py` adds it to the features that clear 0.85, and
   removes it from any that do not:

```bash
python3 scripts/apply_copy_num.py --eval <M>/eval \
        --json <M>/<M>_Viral_PSSM.json --module <M>          # report
python3 scripts/apply_copy_num.py ... --write                 # apply
```

A missing `copy_num` costs nothing. A wrong one fails every genome in the
taxon. Do it in the order where the cheap mistake is the possible one.

**The threshold guards against false flags, not true ones.** When the genomes
lacking a feature are genuinely defective, flagging them is correct, and the
curator can hold the feature essential on biology with `--require ENV`: it is
marked whatever its rate and never dropped by a later `--write`. Retroviridae
ENV is the standing case (curator, 28 Oct 2026): Betaretrovirus ENV calls on
50% of exemplars, but 18 of its 26 non-callers are deposits their own
submitters label "truncated env" or "nonfunctional env". Check the non-callers
before requiring: a non-caller that carries an intact gene is a profile gap,
and requiring the feature will flag it poor.

**Bound segment windows robustly.** They are computed from observed contig
lengths, so one bad record sets them for everybody: a single 16,522 nt
Crinivirus record — both segments on one contig — pushed RNA2's `max_len` to
17,348, which is not a loose bound but no bound at all for the other 276
records, all between 6,575 and 8,672 nt. Discard anything past 1.5x the 95th
percentile and name what you excluded in the build notes.

**Write it in one canonical format** — JSON::XS `pretty` + `canonical`: 3-space
indent, `" : "`, sorted keys. Perl randomises hash order, so without sorted keys
any Perl tool that rewrites the file reorders every line on every run and the
diff is useless. `scripts/json_canon.py --check` verifies it; `--write` fixes
it; `install_module.py` already writes the master this way.

Then check the annotation strings and the citations:

```bash
python3 scripts/check_annotations.py --json <T>_Viral_PSSM.json
python3 scripts/check_dlits.py       --json <T>_Viral_PSSM.json
```

**Never invent a designation.** The `U1` in
`Uncharacterized lineage-specific U1 protein` goes in only where the source
data or a DLIT already uses it for that taxon; keep the tag in the feature key
and gene symbol instead. Expect many features to share
`Uncharacterized lineage-specific protein` — that is correct, not lazy. A
functional claim likewise needs a citation a human has read; if the only DLIT
is model-proposed, fall back to the uncharacterized form and keep the citation
for checking. **Every citation a model supplied goes in `PMID_claude_generated`, and nowhere
else.** The two lists are **disjoint**: `PMID` holds only ids a human curator
chose and confirmed, `PMID_claude_generated` holds the model's proposals, and no
id appears in both. `check_dlits.py` reports an overlap as an error.

The test is **who supplied the id**, not how much work went into it. A model
that searched PubMed, matched the title, and read the abstract has still only
proposed a citation — so it is still flagged. Reading the paper does not clear
the flag; a human curator deleting the entry from the generator's registry is
the act that clears it. Expect a new module to ship with `PMID` absent on every
feature, as Matonaviridae did.

#### The rule is enforced, because writing it down did not work

```bash
python3 $SK/audit_pmids.py --strict            # every module in the kit
python3 $SK/audit_pmids.py --module X --fix    # move the offenders
```

This paragraph has existed, in three places in this file, since the kit was
written. On 24 Nov 2026 an audit found **40** model-written citations sitting in
the curated `PMID` field anyway — Alpharhabdovirinae 14, Betarhabdovirinae 9,
Dichorhavirus 6, Novirhabdovirus 6, Togaviridae 4, Norovirus 1. A rule that is
only documented is not an invariant.

`audit_pmids.py` compares each module JSON against **git HEAD**. A `PMID` that
is already committed is the curator's and is left alone; one that is new or
changed in the working tree was written by whoever is running now, and on this
path that is a model. That distinction needs no honour system and no memory of
who typed what. `ship_module.py` refuses to ship a module that fails it.

Never type into `PMID`. If a citation feels certain enough to belong there,
that feeling is the failure mode — put it in `PMID_claude_generated`, put the
reasoning in the feature's `comment`, and let Jim promote it.

Drive it from a registry in the generator so it cannot drift, and never put a
flagged id into `assets/annotation-vocabulary.tsv` — that table has no
provenance column, so a proposed citation entering it silently becomes a curated
one. Leave the `PubMed IDs*` cell empty instead. `check_dlits.py` also catches DOIs in the PMID field and ids
that do not resolve in PubMed.

Reuse a vocabulary string wherever one exists — shrinking the vocabulary is the
point of LowVan, and the whole controlled set is only 153 strings. The
annotation records **what the protein does**; the short community name goes in
`gene_symbol`, never in the string ("RNA-dependent RNA polymerase" + symbol
"L", not "L protein"). The vocabulary carries **no taxon prefix** — that was removed
in the current revision, so "Paramyxoviridae C protein" is now just "C protein".
Add genuinely new strings to `assets/annotation-vocabulary.tsv` with Taxon / Annotation / Symbol /
Feature Type / Segment / Used for Genome Quality / PubMed IDs.
`references/annotation-vocabulary.md` covers the conventions.

### 8. QC before installing

```bash
python3 scripts/qc_cross_feature.py --workdir .
```

Finds clusters binned under the wrong feature — a mislabelled source annotation
puts a protein in the wrong collection, and its PSSM then out-scores the correct
one at the *other* protein's locus. On Rhabdoviridae this found nine rabies
glycoproteins labelled "nucleoprotein" in BV-BRC; the resulting profile called
`Nucleocapsid protein` on the G coordinates and N was never called at all.
Length gates do not catch this class — 524 aa is inside the range a real
nucleocapsid can occupy.

**If it reports anything, follow it with the whole-collection audit.**
`qc_cross_feature` compares one cluster master at a time, so a collection
contaminated by a handful of mislabelled deposits gets fixed one cluster per
rebuild — Orbivirus reported 10 collisions, then 4 after a rebuild, then more,
because each re-clustering exposes the next layer.

```bash
python3 scripts/audit_contamination.py --workdir . --module <M>
python3 scripts/audit_contamination.py --workdir . --module <M> --write
#  then REBUILD every affected feature, and re-audit until it comes back clean
```

It asks the question once of every sequence: 49 contaminating Orbivirus VP2
records came out in one pass. **Compare to the canonical, never to the
collection you are auditing** — the collections contaminate each other, so a
true VP2 scored 1881 bits against the VP2 collection and 1872 against VP3, a
9-bit margin that decides nothing, while the same comparison against each
feature's canonical (the median member of its largest cluster) returns 400–2000
bits. After the fix the Orbivirus collection medians landed exactly on the
expected 961 and 901.

### 9. Install

```bash
python3 scripts/install_module.py --workdir . --repo $LOWVAN_DATA_DIR --check
python3 scripts/install_module.py --workdir . --repo $LOWVAN_DATA_DIR
```

`--check` refuses to install a module whose JSON and PSSMs disagree. A feature
declared with no PSSM is never called; a PSSM with no JSON entry is never
loaded. Both are silent at runtime.

**`--repo` selects the annotator, not just the data.** `run_gto_eval.py` builds
its child environment as `PATH = <repo> + ":" + PATH`, so the perl that runs is
the **repo's** copy of `annotate_by_viral_pssm.pl`, not the kit's — whatever
version that directory happened to be created with. The install now copies the
kit's `annotate/*.pl` over the repo's and names every file it updated;
`--no-sync-callers` reports the drift without fixing it.

This is worth a paragraph because the failure is invisible from the log.
Adenoviridae, 5 Nov 2026: two repos existed, one synced by hand on 3 Nov and one
never synced. The 3 Nov fix derives the contig-length gate from the JSON's
`segments` instead of a 40000 constant. Panels against the synced repo scored
**89/89**; the same modules installed into the unsynced one and re-run scored
**13/89** — 76 of the 89 Aviadenovirus contigs are 43–45 kb and died on the
constant *before routing*. The log reported `0 annotation failure(s)`, which was
true: a genome never offered to any module has not failed, it has called
nothing. Nothing in the install mentioned the annotator, so a stale caller and a
fresh module looked exactly like a module that does not work.

**So do not keep more than one checkout per taxon.** The second repo is what
makes this reachable: `$LOWVAN_TESTREPO` points at one of them, and the panel
inherits whichever that is. If a stale repo must be kept, delete its `*.pl`
rather than leaving an older annotator where `--repo` can find it.

#### Then preserve the build tree. It is not in the module.

Build in scratch — Box sync turns many-small-file I/O into load average with
the job itself at single-digit CPU. That is right for speed and wrong for
memory: scratch is `/private/tmp`, a reboot takes it, and **the build tree is
the only record of how the module was made**. `clusters/` says what grouped
with what, `alis/` is before correction and `corrected_alis/` after,
`Curation_Report` and `Truncation_Report` and `FLAGGED_NTERM` say what the
pipeline flagged for a curator, `BUILD_PARAMS` records every departure from the
documented defaults, `Leftover_Seqs.aa` is the pool the second pass drew from.
None of it is reconstructible from the installed module, and nobody can check
the work without it.

```bash
python3 scripts/archive_workdir.py --workdir $LOWVAN_SCRATCH \
        --module <Module> --dest <where you keep builds> --repo $LOWVAN_DATA_DIR
```

`--dest` is required and has no default: where the archive lives is your
decision, not the script's. It writes `<dest>/<Module>/`, matching how every
taxon already stores it:

```
<Taxon>/work/<Module>/Alignments/<Module>/<FEATURE>/{alis, clusters,
    corrected_alis, reclustered_alis, Curation_Report, Truncation_Report,
    FLAGGED_NTERM, BUILD_PARAMS, Leftover_Seqs.aa, pssms, ...}
```

With `--repo` it checks the thing that is easy to get wrong: that the preserved
alignments account for **every installed PSSM**. `corrected_alis/` alone does
not — the leftover pass and the N-terminal re-clustering write to
`reclustered_alis/`, and on Enterovirus that was 67 of 701 profiles, 32 of them
in 3D alone, with nothing reporting the shortfall. `install_module.py` says so
after any install run out of scratch, and `--archived-to` silences it once the
archive exists.

**The archive is local; the module is the git artifact.** The repo carries the
JSON, the rep contigs, and the alignments behind the shipped profiles under
`modules/<Module>/PSSM-Alignments/<FEAT>/{corrected_alis,reclustered_alis}/`.
The rest of the build tree stays wherever `--dest` put it — `.gitignore`
excludes `Alignments/` and `collections/` so it cannot be committed by
accident.

### 10. Run it and score it

```bash
python3 scripts/check_rep_contigs.py --repdir Rep-Contigs --acc-file accs.txt
python3 scripts/validate_calls.py   --repo $LOWVAN_DATA_DIR --fasta genome.fna

#  score a held-out panel -- from the contigs the build already downloaded
python3 scripts/make_panel.py    --contigs Contigs --metadata Contigs.metadata \
        --close-genomes Rep-Contigs/close_genomes.json --out Panel --tsv panel.tsv
python3 scripts/make_gto.py      --fasta-dir Panel --metadata panel.tsv --out gto
python3 scripts/run_gto_eval.py  --gto-dir gto --repo $LOWVAN_DATA_DIR \
        --out gto_out --jobs 8 --report eval.tsv --tbl-dir tbl
```

`validate_calls.py` asks whether one genome's output is *internally* sound —
does every protein start with M, is any truncated by an internal stop, is the
length inside what the JSON declares, did two features land on the same
coordinates. It needs no reference annotation, so it works on a genome nobody
has annotated before.

**Score the held-out panel from BV-BRC, not from NCBI.** Step 6c already
downloaded every contig in the taxon to build the rep contigs, and BV-BRC
carries the feature table too, so the panel costs nothing: hold out the
genomes that became references, and `make_gto.py` + `run_gto_eval.py` do the
rest locally.

`evaluate_module.py` is the exception, not the default. It fetches sequence and
GenBank CDS coordinates from NCBI eutils, one accession at a time, and exists
for the narrow case where you want to compare against a **submitter's**
annotation rather than BV-BRC's. A 48-accession panel on it spent six minutes
of wall clock to accumulate 1.3 seconds of CPU — it is blocked on the network
start to finish, and it is rate-limited, so it does not parallelise out of the
problem. Reach for it only when the GenBank comparison is the point.

Holding the panel out is the part that actually matters, and it is easy to get
wrong in the other direction: the closterovirid transcript-edit reference sets
were extracted from the very panels the quality run scores, which is self-recall
wearing different clothes. Exclude the reference genomes explicitly, by
accession, and say in the audit how the panel was drawn.

Check routing first. Routing is a **nucleotide** BLASTn against rep contigs, so
a divergent group needs more of them than you expect — one per genus was not
enough for the plant rhabdoviruses, and an unrouted genome is rejected before
any PSSM runs.

Then score the calls on held-out genomes. Two outcomes matter more than the
recall percentage:

- **duplicates** — two features on identical coordinates. Always a defect; go
  back to *Write the JSON* and check `cleave=` on the mature peptide, then
  rerun `qc_cross_feature.py` and `filter_unchar.py`.
- **misses** — a reference CDS with no call. Either an unbuilt feature or a
  `bit_cutoff` set too high.

### 11. Evaluate coverage over the whole taxon

Step 10 scores a handful of reference genomes. That is a correctness check, and
it flatters the module: the panel is small, curated, and usually made of the
same genomes the profiles were built from. Before shipping, run the module over
everything BV-BRC holds for the taxon.

```bash
# download every genome in the length window, and stop
perl Other_Scripts/New-annotate-viral-taxon.pl -i <Taxon> \
     -download-only -d Contigs -metaout <Taxon>.metadata -min 1000 -max 50000

# cluster, pick exemplars, annotate, report
python3 scripts/evaluate_coverage.py --contigs Contigs \
        --repo $LOWVAN_DATA_DIR --min-complete 10000 --out coverage.json
```

#### Gate the genomes at 1% ambiguous bases — they do not belong in module development

`evaluate_coverage.py` excludes any genome whose non-ACGT fraction exceeds
`--max-ambiguous` (default **0.01**) **before clustering**, and writes the
excluded set to `<work>/excluded_ambiguous.tsv`. Do not raise it to make a
module look better.

A padded genome is not a weak data point, it is a source of false defects. An
N run inside a CDS stops the tblastn extension, so these genomes *manufacture*
"feature is too short" flags, and the feature gets blamed for the assembly.

Measured on Orthoherpesviridae, 8 Dec 2026. Lymphocryptovirus came back
**2 good / 967 poor** with 1,460 too-short flags. Genome `10376.10363` is 45%
non-ACGT; its major capsid call was 1,005 aa against a 1,296–1,463 window with
284 X residues in it. The worst genome in that module is **86% N**. 61% of
Lymphocryptovirus, 56% of Simplexvirus and 52% of Rhadinovirus sit over 1% —
and those were exactly the three modules whose audits were slowest and
worst-behaved. The same pattern had already been recorded on
Alphapapillomavirus a fortnight earlier: 1,340 of 1,536 exemplars poor for
ambiguity alone, against 112 clean of 123 once restricted.

**The gate runs before clustering, not at exemplar selection.** The
resolved-bases completeness floor stops a padded genome clearing the floor on
padding, but that is too late: the genome still clusters, and can still be
chosen to REPRESENT its cluster. One 86%-N genome then speaks for every
genome that clustered with it.

Two consequences worth planning for:

- **It removes about a third of a family's genomes, and that is a gain.** The
  Orthoherpesviridae dump goes 5,622 → 3,627. Those 1,995 genomes were
  producing flags that had to be investigated and discarded one at a time. The
  audit also runs roughly twice as fast.
- **What is left is readable.** Proboscivirus went 41 flags to 23, and with
  the padding gone a single feature — EE20 — was 19 of the remaining 23. It
  turned out to be a spliced gene whose C-terminal 80 aa were present at 100%
  identity in every genome that called it short. That diagnosis was not
  available while the noise was there.

`viral_genome_quality.pl` carries the same idea one level down: it does not
evaluate the length of a protein that is more than `--prot-ambiguous` (default
**0.05**) X residues. Use the looser figure there deliberately — the contig
default of 0.01 would unevaluate a 500 aa protein over five X's, and between
1% and 5% the length is still informative. The contig ambiguity flag still
fires either way, so the genome is still reported poor; what changes is that
the FEATURE stops being blamed for it.

#### Route against the FAMILY's rep contigs — not the whole repository, and not one module

**First, make the routing repo SHARE the module file.** A routing repo is a
separate checkout, so it keeps whatever module was installed in it first —
old generated bit cutoffs, no `copy_num` — and a run against it **completes
cleanly and reports plausible numbers**. Measured on Circoviridae, 1 Dec 2026:
`VA_circo_route` still read `ORF4: 25, ORF5: 25, REP: 400` where the installed
module said `53 / 66 / 203`, and two PCV2-only accessory proteins were firing
across half the family at ~300 calls each. Nothing announced it; it surfaced
only by tracing one over-length call back to its stderr and reading `bit 25`.

Do not fix that by remembering to re-install. Make the file impossible to
fork:

```bash
#  the routing repo holds the SAME module definition, not a copy of it
ln -s ../$(basename $LOWVAN_DATA_DIR)/Viral_PSSM.json <route-repo>/Viral_PSSM.json
```

What legitimately differs between the two is `Viral-Rep-Contigs/`: the routing
repo carries the family's other modules' references so a misrouting genome has
somewhere to go instead of being absorbed. That is a different directory.
**The JSON is the thing that must not fork; the rep contigs are the thing that
must.** Where the two repos cannot share the file, diff
`{k: v['bit_cutoff']}` and the `copy_num` list on both sides before launching,
and treat any difference as a stop.

**Curator's rule.** `--repo` must point at a repository whose
`Viral-Rep-Contigs/` holds the rep contigs of **the taxon's family**, and
nothing wider or narrower. For Parvoviridae that is `VA_parvo_route`: **176
files**, against the repository's full 1,271. Build one with
`make_module_repo.sh <Module>[,<Module>...] <dest>`, naming every module in the
family.

This is the single dial that decides whether a long run survives, because
**routing is one `blastn` per reference file per genome** and it is the
dominant cost of the whole pipeline.

| references | vouchers per genome | 300 genomes |
|---|---|---|
| 1,271 — the whole repository | ~2,600 process launches | panics |
| **176 — the family** | **~450** | **~135,000** |
| 27 — one module | ~80 | ~24,000 |

**Do not narrow to one module.** The cheapest column is a trap for any run
whose routing numbers get published. You cannot know in advance which genomes
misroute — that is what the run measures — and a module-only repository has
nowhere else to send them, so a misrouting genome is absorbed into the module
under test and the routing table comes out better than the truth. Reading
`logs/route_screen.tsv` for "the winners" does not rescue this: that file only
records where the already-correctly-routed genomes land.

`make_module_repo.sh` narrowed to a single module is for a re-run where routing
is **not** the question — a prose fix, a page regeneration — never for the run
behind a published routing figure.

**The vouchers are not a leak and a reboot is not required.** They are held for
the life of a run and released once annotation stops; measured 2 November 2026,
165,701 fell to 746 within minutes of the last run exiting. They do *not* fall
between back-to-back runs. So budget each run against **~245,000 counting from
whatever the counter reads at launch**, and give the machine a quiet minute
between runs rather than restarting it:

```bash
zprint | awk '/^ipc.vouchers /{print $7}'     # before launching, and while running
pgrep -fl blastn | grep -o 'Viral-Rep-Contigs/[A-Za-z]*' | sort | uniq -c
```

The second command prints the reference file in each live `blastn` command
line: it is the only honest check that a run is routing against what you think
it is. Run it in the first minute of any long job. Three kernel panics
(`Cannot grow ipc space beyond IVAC_ENTRIES_MAX`) came from getting this wrong,
and one wasted half-run came from assuming it rather than looking.

#### Pass `-threads 1` and parallelise across genomes

`annotate_by_viral_pssm.pl` sets its own default at line ~129:

```perl
unless ($threads){$threads = 8}
```

That value goes to `-num_threads` on **every** `blastn` (one per reference file
per genome) and **every** `tblastn` (one per PSSM). So a driver running
`xargs -P 8` over genomes is not asking for 8 threads — it is asking for
**64 on a 10-core machine**. The job count looks like the dial and it is not;
the thread default is, and it is invisible unless you read the perl.

Pass `-threads 1` explicitly and let the job count carry the parallelism, since
genomes are the axis that actually has independent work to divide:

```bash
cat ids | xargs -P 8 -n 1 ./ann_one.sh     # ann_one.sh passes -threads 1
```

**What it is worth, measured.** Anelloviridae v3 bootstrap, 3 Dec 2026, 10-core
machine, 80 genomes per trial run to completion, configurations interleaved
`A B A B` so drift is controlled by adjacent pairs:

| jobs | threads | g/s |
|---|---|---|
| 8 | **1** | **0.45**, **0.37** |
| 8 | 8 (the default) | 0.39, 0.33 |

`-threads 1` is ahead in both pairings, by 15% and 12%. Throughput also decayed
monotonically across the run regardless of configuration, which is why the
pairing matters: a single A-then-B comparison on this machine would have been
read as a much larger effect than the real one.

**Benchmark the annotator honestly or not at all.** Four runs in that session
produced numbers that had to be discarded, and not one of them errored:

- Killing the parent `xargs` leaves `blastn` children running into the next
  trial. Read load at trial start — 36 and 61 meant the previous trial was
  still draining. Wait for `blastn` and `tblastn` to disappear, not just for
  the perl that launched them, and **never** `pkill` a blast on a shared
  machine.
- The drivers skip a genome that already has a `.feature.tbl`. A slice of
  already-done genomes therefore completes in 0s and measures nothing, while
  reporting a confident `80/80 genomes`. Build the todo list by subtracting
  **every** directory already annotated, the benchmark's own included.
  `80/80 in 0s` is the tell; `80/80` by itself reads like success.
- Fixed wall-clock with a variable genome count is noisier than fixed work run
  to completion. Use the latter.

**Then budget the real run from it.** Per-genome cost scales with the reference
count, not genome size: a family repo of 73 references is 73 process launches
per genome before any PSSM is tried. At 0.4 g/s a 4,000-genome bootstrap
iteration is about 2.8 hours — time a slice and project before launching, not
after.

**Merge segmented genomes first.** A segmented virus is stored one record per
segment, so every genome counts as several and a fully annotated one looks like
a handful of partials. 56 Dichorhavirus records are 28 genomes; scoring them as
56 halves the apparent completeness of a module that did nothing wrong.

```bash
python3 scripts/merge_segments.py --json <T>_Viral_PSSM.json --fasta-dir Contigs \
        --metadata <T>.metadata --out Contigs-merged/
```

Merging is gated on the segment count the module declares (`"segments": N` in
the module block). More parts than declared is a name collision between
isolates; fewer is a genuinely incomplete genome. Only an exact match merges —
everything else passes through untouched and is logged.

**Cluster before annotating.** BV-BRC holds thousands of near-identical genomes
for the well-sequenced species — 25,237 Rhabdoviridae records collapse to 1,983
clusters at 95% nucleotide identity. Annotating all of them measures sequencing
effort, not module coverage. One exemplar per cluster gives each distinct genome
type one vote.

**Restrict to near-complete genomes for the protein-distribution question.**
Most records in a family-wide download are single-gene partial submissions: the
median Rhabdoviridae record is 1,575 bases, and only 9,007 of 25,237 reach
10 kb. Partials are flagged poor for missing essential features, which is
correct and says nothing about the module. Of the 1,983 clusters, 657 had no
near-complete member at all.

Four questions, and what each one tells you:

**1. How many genomes does BLASTn routing miss — and can it be fixed?** It is
not enough to count them. Work out the *minimal set of new reference contigs*
that would close the gap, because that turns a complaint into a work order.

```bash
python3 scripts/minimal_refs.py --unrouted unrouted.ids --clusters clu_cluster.tsv \
        --json <T>_Viral_PSSM.json --metadata <T>.metadata --max 10
```

Greedy set cover: take the exemplar routing the most still-unrouted genomes,
remove what it covers, repeat. The script excludes any candidate whose taxon
the module has no profiles for — **a reference contig for an uncovered taxon is
worse than none**, because it routes the genome to a module that then calls
nothing, converting a visible gap into a silent one.

It prints the curve and stops there. **The cutoff is yours**: the shape of the
curve decides whether the gap is worth closing, and how many references you are
willing to carry forever is a judgement the script cannot make.

On Rhabdoviridae the curve was almost flat — 5 references bought 17% of the
gap, 50 bought 44%, and full coverage needed 243. That is the signature of a
long tail of singletons: 200 of 346 unrouted genomes hit no other unrouted
genome at all. You cannot reference-your-way out of that, and trying would
double the rep-contig set to chase the last few percent.

So this is a judgement call about where the curve stops paying: take the
references whose marginal coverage is still large, stop when it flattens. The
first one alone covered 31 genomes; by the tenth the increment was down to two
or three. Add the head of the curve, leave the tail, and record the decision.

Also check the opposite lever before adding anything. Blast the unrouted
genomes against the **existing** rep contigs and look at the best-score
distribution. If they cluster just under the threshold, lowering
`-min_contig_bit` is one cheap change instead of many new files. If they have
no hit at all, lowering it buys nothing. On Rhabdoviridae 313 of 346 had **no
BLASTn hit whatsoever** to the existing references, so dropping the threshold
to 50 would have recovered 10% and loosened routing for everything else — a bad
trade, and only measurement showed it.

**Beware the genomes that hit a reference and still produce nothing.** A genome no rep contig claims
is never annotated at all, however good the profiles are. This is the failure
that hid Rice yellow stunt until a sixth Betarhabdovirinae rep contig was added.
Break the misses down by genus: scattered singletons are divergent outliers,
but a cluster of them in one genus is a missing rep contig, and that is cheap
to fix.

**2. Good versus poor quality** — and this must come from the GTO, never from
the feature table.

`annotate_by_viral_pssm.pl` writes a flat table, and reimplementing the quality
rules against it looks easy: compare each row's length to `min_len`, count
copies. It is wrong twice over.

The table is one row per called region, not per feature. A polymerase broken by
a frameshift returns several rows with separate feature ids — L was fragmented
in **18%** of Rhabdoviridae genomes, G in 5% — so comparing each fragment to the
full-length floor produces a flood of "Feature is too short" that is an artefact
of the comparison, not a property of the genome.

Worse, the flat table cannot represent **special features**. Splice variants and
transcript-edited products are absent from it, so a taxon that has them is
scored as though those features do not exist. Rhabdoviridae happens to ship no
special features in its four modules, which is luck, not design — the shortcut
appeared to work here and would have failed silently on Paramyxoviridae.

So run the real pipeline:

```bash
python3 scripts/make_gto.py --fasta-dir Contigs-merged \
        --metadata <T>.metadata --out gto --jobs 24
python3 scripts/run_gto_eval.py --gto-dir gto --repo $LOWVAN_DATA_DIR \
        --out gto_out --jobs 8 --report quality.tsv \
        --perl /Applications/BV-BRC.app/runtime/bin/perl \
        --perl5lib /Applications/BV-BRC.app/deployment/lib
```

The Quality GTOs carry `genome_quality`, `feature_quality` and
`feature_quality_flags` as the annotator computed them.

**Use `rast-create-genome`; never hand-write the GTO JSON.** It issues the
genome id from the ID server, and `new_feature_id` numbers every feature the
annotator adds off that id, so a GTO carrying a reused or invented id produces
feature ids that collide with a real genome's. `make_gto.py` fails loudly rather
than falling back. Most of each call is the round trip to the ID server, so
`--jobs 24` is reasonable.

The BV-BRC side of this is **bundled** in `vendor/bv-brc/`, so no BV-BRC
installation is required; `make_gto.py` finds the vendored `rast-create-genome`
on its own and refuses to start if the perl it will use is missing `File::Slurp`
or a UUID module. Three things still go wrong, and all three are flags rather
than edits:

| symptom | cause and flag |
|---|---|
| `Can't locate GenomeTypeObject.pm` / `IDclient.pm` | the kit bundles these in `vendor/bv-brc/lib`; `make_gto.py` finds them itself. Only needed if you are calling the perl directly — `--perl5lib vendor/bv-brc/lib` |
| `No UUID generator found` | `GenomeTypeObject` needs `Data::UUID` or `UUID`. The BV-BRC runtime perl has one; a conda perl usually has neither — `--perl <kit>/runtime/bin/perl` |
| `rast-create-genome: command not found` | the macOS bundle ships `plbin/rast-create-genome.pl` without its `bin` wrapper; `make_gto.py` writes it from the bundle's own pattern |

The `--perl` split matters: only the GTO wrapper and the quality script run
under the dev-kit perl. The inner `annotate_by_viral_pssm.pl` resolves through
`PATH`, so it keeps the interpreter its own dependencies are installed under.

**3. Which flags fire on the poor ones.** This is the audit of `min_len`,
`max_len` and `copy_num`. "Feature is too short" dominating means the length
bounds are wrong, not the genomes — see the percentile rule in
`references/json-schema.md`.

**4. The distribution of called proteins.** In complete genomes the core
proteins should appear in near-equal numbers, because every genome has one of
each. A core protein lagging the others is a coverage hole in that feature's
profiles, and the gap size estimates how many genomes it costs.

Question 4 is the one that catches what nothing else does. Self-recall says a
profile finds its own training data; per-genome counts say whether it finds the
protein in genomes nobody curated.

### 12. Publish the artifacts

**Four pages, not three.** The coverage audit is the one that gets forgotten,
because it has no single input file and reads numbers from steps 10, 11 and 12
at once. Rhabdoviridae and Togaviridae each shipped one and Matonaviridae did
not, purely because this list used to stop at three.

**And every coverage audit carries a genome map.** This is not optional and it
is not a nice-to-have: it is the only thing on any page that shows what the
module actually *does* to a genome — where the features sit, which are
essential, which are cleavage products of which precursor, and, on a segmented
taxon, which segment carries what. A reader cannot get that from a table of
bit cutoffs.

It was missing for ten families in a row because the only generator that
existed was written for adenoviruses, against that build's own directory
layout and palette, and nothing in this list said to make one. Jim asked for
the diagram across several sessions before it was finally written in. The
generator is now `gen_genome_map.py`, it takes paths on the command line, and
it handles multi-contig genomes.

Pick the panel genome for the map deliberately: one where **every declared
feature is called exactly once**, and prefer a well-known isolate over a
metagenomic contig. On a segmented taxon the genome must be a **merged whole
genome**, not a lone segment.

```bash
python3 scripts/collect_synmap.py .                       # then gen the collapse page
python3 scripts/collect_registry.py --workdir . --out registry.json
#  notes.json carries the per-feature reasons the page shows beside each row.
#  Build it FROM THE MODULE JSON: a reason written in a feature's `_note` ships
#  with the profiles, and this is what carries it onto the page. Without this
#  step every one of those reasons lives only in a file nobody opens, and the
#  registry shows a bare row. Hand-written prose in notes.json is preserved.
python3 scripts/notes_from_json.py --json <Module>_Viral_PSSM.json \
    --module <Module> --out notes.json
python3 scripts/gen_registry.py --registry registry.json --taxon <Family> \
    --notes notes.json --out registry.html
python3 scripts/annotation_rarefaction.py --new coverage_eval/ann \
    --old bvbrc_products.tsv --out rarefaction.json --replicates 100
python3 scripts/gen_rarefaction.py --rarefaction rarefaction.json \
    --taxon <Family> --out rarefaction.html

#  the genome map, FIRST -- the audit embeds it as a figure block
python3 scripts/gen_genome_map.py --gto panel/<best_genome>.qual.gto \
    --module-json <Module>_Viral_PSSM.json --module <Module> \
    --out <taxon>-genome-map.html

#  no panel GTO to hand? annotate a rep contig and feed the feature table.
#  This needs no ID server -- make_gto.py registers a new genome id for every
#  genome it builds, which is the wrong trade for a picture. Route against the
#  module's own references only, or you pay 1,400 blastn calls for one genome.
mkdir -p refs && cp $LOWVAN_DATA_DIR/Viral-Rep-Contigs/<Module>.*.dna refs/
perl $LOWVAN_DATA_DIR/annotate_by_viral_pssm.pl -i <Module>.1.dna -p m \
    -c refs -max 500000 -min 200
python3 scripts/gen_genome_map.py --tbl m.feature.tbl --fasta <Module>.1.dna \
    --module-json $LOWVAN_DATA_DIR/Viral_PSSM.json --module <Module> \
    --out <taxon>-genome-map.html
#  then in the audit facts file, in the first section, after the feature table:
#      {"type": "figure", "from": "<taxon>-genome-map.html"}
python3 scripts/gen_coverage_audit.py --facts <taxon>_audit.json \
    --out coverage-audit.html          # <- write the facts file by hand

python3 scripts/check_artifact_html.py *.html    # <- REQUIRED before publishing

#  to publish the map as its own page too, give the fragment the audit's own
#  styles first. Published bare it draws every feature in black: the fills are
#  var(--built) and an undefined custom property invalidates the declaration.
python3 scripts/wrap_figure_page.py --figure <taxon>-genome-map.html \
    --audit <taxon>-coverage-audit.html --title "<Taxon> Genome Map" --write
#  a family built as several modules gets one map per module, each titled by
#  its MODULE ("Torovirinae Genome Map", not "Tobaniviridae Genome Map").
#  gen_artifacts_index.py matches pages on the taxon in the <title>, so four
#  maps all titled by the family collapse to whichever was published last.
```

A `figure` block resolves `from` **relative to the current directory**, so run
the audit generator from the directory holding the pages.

**The gate is in `check_artifact_html.py`, not in your memory of this
paragraph.** It fails any `*-coverage-audit.html` that does not carry a genome
map, and the skill already requires that linter before publishing. Writing the
step down was not enough the first time: the map was asked for across several
sessions, agreed to, and still not produced, because nothing *checked*. If you
find yourself about to publish an audit the linter rejects, generate the map —
do not reach for `--quiet` or publish around it.

A map drawn from a feature table shows each feature as the span the PSSM
matched. For a module with spliced features, draw it from a GTO produced by
the full pass instead, so the exon structure is real.

### Lint every page before publishing it

`check_artifact_html.py` is not optional and it is not a formality. Every
defect it tests for has shipped to a published URL, and two of them shipped
**twice**, because the only check being applied was reading the page — and a
page that is 50 kB of correct numbers reads fine while a tile says
`10.8&times;`.

    double-escaped entity        "&amp;times;" renders as the text "&times;"
    placeholder left in text     %s, %d, nan, None, (not in JSON), undefined
    angle placeholder in prose   "the explicit VP<n> forms" reads as markup
    unknown tag                  anything a generated page should not emit
    empty section                a heading with no body: a missing prose key

The first is the one that keeps recurring, and it is structural rather than
careless. A facts file writes HTML entities throughout because most of what it
emits is **prose, which renderers insert raw** — but titles, eyebrows, tile
values, table headers and table cells go through `html.escape()`, which turns
the entity into its own source text. `esc()` in `gen_coverage_audit.py` now
restores character references after escaping, so new entities are safe; the
lint is what proves it for any page, including ones from the other three
generators.

Exit status is 1 if anything is reported, so gate the publish on it:

```bash
python3 scripts/check_artifact_html.py --quiet artifacts/*.html && echo OK to publish
```

- **String collapse** — how many BV-BRC strings each annotation absorbs. This is
  the number the LowVan manuscript reports.
- **Vocabulary rarefaction** — the same claim as a curve, and the more
  convincing form of it. **Rarefy over proteins, not genomes**: pool every
  annotated protein, shuffle, draw them one at a time and count distinct
  strings, averaged over replicates. The x-axis is proteins sampled and both
  curves start at (0, 0) -- k proteins can carry at most k strings. Shuffling
  whole genomes starts the curve at one genome's vocabulary (13, 15) and is
  wrong; every page built before 4 October 2026 used it. A controlled
  vocabulary saturates, because the Nth protein reuses a name already seen;
  free text keeps climbing, because every submitter spells it a new way.

  ```bash
  python3 scripts/annotation_rarefaction.py --new coverage_eval/ann \
          --old bvbrc_products.tsv --out rarefaction.json --replicates 100
  ```

  Report the ratio, not just the picture, and report it at equal depth: the
  source and the module hold different numbers of proteins (a polyprotein-only
  source record against a dozen mature-peptide calls), so compare distinct
  strings at the protein count both curves reach.
- **PSSM registry** — every declared feature, its profiles, and what fraction of
  its own collection it recovers.
- **Coverage audit** — the whole module in nine questions: what it covers, how it
  was built, where the cutoffs sit, does it route, does it call the proteins, are
  the calls right, what it cannot do, what the run found, what the vocabulary
  bought. This is the page a reviewer reads first, and the only one that puts the
  limitations beside the results.

  `gen_coverage_audit.py` is driven by a **facts file you write**, not by
  scraping the working directory — the numbers come from six different tools and
  a page that silently picks up whatever files are lying around is worse than one
  whose inputs are written down. Copy a shipped facts file from
  `example-hepeviridae/` or `example-matonaviridae/` and replace the numbers.
  Every figure in the rendered page appears in that JSON, so the page can be
  audited against `BUILD_NOTES.md` line by line.

  **Section 07 is the point of the exercise.** "What it cannot do" is written
  from the measurements, names the gap, and says why tuning will not close it —
  a coverage hole with two training sequences is not a threshold problem. A page
  without a populated §07 has not been written honestly.

Write the `--notes` prose. Auto-generated counts without commentary explain
nothing. `references/artifacts.md` has the note schema and what to say.

### 13. Chase any feature losing 20% or more

Step 11 gives you a per-protein call rate. Where one core protein trails the
others by 20 points or more, **do not accept it and do not guess at the
cause.** The gene is either absent from those genomes or invisible to the
profiles, and those demand opposite responses. The check is cheap and it is
decisive.

**First, ask whether the genome can encode the protein at all — and do not
answer with a homology count.** tblastn finding a feature's sequence in a
genome says the DNA is similar. It says nothing about whether there is a
reading frame there. Betatorquevirus UNC called 11.4%, and this project's own
build record said the protein was "found in 229 of 406 genomes" and was
therefore limited by sampling, with the repair being to extract it from the
genomes. Asked the second question — a Met-started ORF, running to its own
stop, reaching the declared `min_len`, in the frame the homology sits in —
the answer was **33 of 406**, with a median stop-free stretch of **41 codons**
for a 105 aa protein. Extraction would have built a collection out of
stop-interrupted DNA.

```bash
python3 scripts/audit_feature_presence.py --module <M> --feature <F> \
        --collection <workdir>/collections/<M>/<F>.fasta \
        --contigs <contigs> --ids <exemplars> --anno <annotated gtos> \
        --min-len <the feature's declared min_len> [--circular]
```

It prints a 2x2 — ORF present or not, against called or not — and **only one
cell is a profile problem**:

| | called | not called |
|---|---|---|
| **ORF present** | working | **headroom** — the only cell a better collection fixes |
| **no ORF** | a call the genome cannot encode | correctly silent |

If the headroom cell is small, no rebuild can raise the rate, whatever the
homology count says. Alphatorquevirus ORF4, which had the same "thinly
trained" story attached to it, measured 282 of 373 exemplars holding the ORF
and 279 called: **three genomes of headroom**, and nothing to do.

The same script reports the **N-terminus of every call**, which is where UNC's
real defect was. `upstream_ext` extends a hit to the upstream stop codon and
`scan_to_met_start` then looks for an initiator; **where it finds none the
extension is kept**, and the emitted protein begins immediately after a stop,
at no initiator at all. 9 of UNC's 20 calls were like that, in clean genomes
with no upstream ATG. A low rate and a wrong call look identical from the
outside: nearly half of that 11.4% was over-calling.

Two causes, told apart by LENGTH against the feature's own Met-started calls,
and they need opposite repairs:

- **Untrimmed length fits the distribution** → the product is full-length and
  its initiator is absent. Alphatorquevirus ORF1: 49 of 54 fit untrimmed,
  0 of 54 fit trimmed. `require_met_start` here would delete 54 correct capsid
  calls.
- **Trimmed length fits** → the call is over-extended and the real start is the
  first internal Met. Alphatorquevirus ORF2: 7 of 27 untrimmed, 17 of 23
  trimmed.

Check the start codon before calling either one alternative initiation: a
near-cognate (CTG/TTG/GTG/ACG) is a documented way to begin a CDS, and **none**
of ORF1's 54 was near-cognate — they were GCC, TCC, CCC, ACC and the like.

Take the genomes that called the protein's two genomic neighbours but not the
protein itself, and look in the interval between them.

```bash
python3 scripts/analyze_feature_gap.py --workdir . --module <Module> \
        --key P --left N --right M \
        --ann-dir coverage_eval/ann --genome-dir coverage_eval/ex \
        --save-extracted
```

It selects the genomes, cuts the interval, ORF-calls it in six frames, blasts
the longest ORF against the feature's collection and then against
`Leftover_Seqs.aa` versus the clustered members, and prints a verdict. What it
cannot do is pick the flanking features: **you supply `--left` and `--right`
from the genome organisation**, which is taxon-specific knowledge and does not
transfer.

Four outcomes, four different conclusions:

| what you find in the interval | means |
|---|---|
| interval short, or full of ambiguous bases | genome quality — nothing to fix |
| no ORF | the gene really is absent |
| ORF present, matches the collection, closest to a **clustered** member | profile threshold or coverage cutoff is wrong |
| ORF present, matches the collection, closest to a **leftover** | the profile set does not cover that variant |

The last one is the common case and the easy fix: build leftover profiles
(`build_leftover_pssms.py`, step 3) rather than touching any threshold.

Worked example, Alpharhabdovirinae P at 68% against N at 99% — a 31-point gap:

```
N->M interval present           115/115   median 1018 nt   (P needs ~600-1100)
ambiguous bases                   8/115
contains an ORF                 115/115   median  296 aa   (P bounds 174-359)
ORF matches the P collection    109/115   median bitscore 513, 82 above the 80-bit cutoff

closer to a LEFTOVER P            85
closer to a CLUSTERED P            0
```

The prior expectation was genome quality. It was wrong: every gene was there,
full length and unambiguous, and **not one** resembled a sequence a profile was
built from. The fix was 19 more profiles from sequences already in the
collection, not a threshold change and not more reference contigs.

ORF-calling also recovers proteins the source does not have at all — 21 of
those 115 phosphoproteins appear in no BV-BRC protein record. Put them in
`Extracted/<Module>.<KEY>.faa`, which `build_collections.py` merges into the
collection, so the recovery survives the next rebuild.

**Then go back to step 3 and rebuild the feature.** This is the loop that ends
the work: measure, find the gap, learn which of the four things it is, fix that
one, measure again.

### 14. Verify that every cleaved end is actually crisp

`cleave=` sets `upstream_ext` and `downstream_ext` to 0, which tells the
annotator not to scan outward for a start or a stop. That is right for a
protease cut site, whose position no codon marks — and silently wrong for any
terminus that is not one, where the boundary then drifts with whatever the
tblastn alignment happened to do.

```bash
python3 scripts/check_cleaved_ends.py --json <T>_Viral_PSSM.json \
        --ann-dir coverage_eval/ann --precursor G --products G_SP,G_MAT
```

A clean cut is a spike at one offset. A spread is creep. An offset of +3 at a
precursor's C-terminus is its stop codon and is expected.

Worked example: Alpharhabdovirinae `G_MAT` carried `downstream_ext: 0`, which
asserts its C-terminus is a cut site. It is not — signal peptidase removes the
leader and nothing else, so the mature chain runs to the precursor's own stop.
Over 1,108 genomes, **40% of mature G calls ended somewhere other than the
precursor's stop**, median 28 codons short and out to 1.2 kb. Setting
`downstream_ext: 1` fixed it.

**Check this every time, and check it hardest on polyproteins.** A precursor
with three internal products has six cleaved termini, and every one left to
drift compounds along the chain. Only genuine protease sites keep a 0; give
every other terminus a 1 and let the annotator find the codon.

#### The same error runs the other way, and it is bigger

`upstream_ext: 1` on a cleaved N-terminus is the mirror image, and it costs
more. It runs `scan_to_met_start`, which walks **left** in 3-nt steps until it
meets a Met or a stop. An internal mature peptide never begins with Met, so the
scan fires on every call — and inside a polyprotein ORF there is no stop to halt
it, so it runs into the upstream neighbour until it reaches an arbitrary Met.
A cleaved terminus has no codon to find; the scan invents one.

Norovirus declared six mature peptides in a row and shipped with the flag on
all six, putting that scan in front of five cleaved N-termini at once:

```
                 up=1          up=0       literature
NS6               345           180          181
NS7               561           510          510
junctions     200/200 ovl     2/200           0
sum - POLY      +371 aa       -4 aa           0
```

Nothing errored, every profile self-recalled, and the eight-genome spot checks
looked fine. **So run the whole-panel tiling test, which is one line and
catches both directions at once:** sum a precursor's products across every
panel genome and subtract the precursor. It should be about zero.

```bash
python3 scripts/check_cleaved_ends.py --json <T>_Viral_PSSM.json \
        --ann-dir panel/gto_out --precursor POLY --products NS1_2,NS3,NS4,NS5,NS6,NS7
```

**This is a gate, not a diagnostic.** Any module declaring two or more mature
peptides on one precursor runs it before shipping, and a non-zero median
sum-minus-precursor blocks the ship until the flags are right.

#### A nested isoform needs `require_met_start`, not `upstream_ext`

The two flags above move a start codon. This one refuses a call that has none.

When a feature differs from a shorter sibling **only** by an N-terminal
extension — same frame, same stop, a second ATG further up — the extension's
initiator is the entire difference between the two proteins. A PSSM cannot
defend it, because a PSSM cannot veto on one column: when that ATG mutates, the
longer profile still matches the still-open frame at full length and full
coverage, and the annotator emits a protein whose first residue is whatever the
mutated codon encodes.

Orthohepadnavirus HBwx is the worked case. It is X plus 56 upstream codons, and
13.7% of complete HBV genomes have that frame open. Of 29 genomes scored as
negative, **6 were called, every one of them L-initiated** — clean, stop-free
210 aa ORFs with no start codon:

```
                      called   first residue   real?
has ATG, open frame     29/29        M          yes
no ATG, open frame       6/29        L          no
```

Neither existing flag helps. `upstream_ext: 1` only fires when the hit does
*not* already begin with Met, so it fires on exactly these six and walks left to
some further Met, emitting something longer and equally wrong.  `start_to_met`
is worse: it rewrites the first residue to M and fabricates the start codon.

```json
"WHOLEX": { "upstream_ext": 0, "require_met_start": 1 }
```

`require_met_start: 1` drops any hit whose first codon is not ATG. It is
**default off** — absent from the JSON nothing changes — and it belongs only on
a feature whose identity *is* an upstream initiation codon. Do not put it on a
mature peptide, which never begins with Met and would vanish entirely.

The sibling takes `upstream_ext: 0` at the same time, for the reason in the
section above: with extension on, the shorter form's Met-walk climbs into the
extension on precisely the genomes where it is open, and the two features
collide.

### 15. Ship it — kit, Box, runtime, commit

**A module is not built when its PSSMs exist in a temp directory.** Twice in
this project a module was measured, reported as finished, and found later to
exist only under `/tmp` — not in the kit, not in Box, not in the runtime repo,
not committed. The curator had to ask both times.

```bash
python3 scripts/ship_module.py --module <M> --workdir . --panel <panel> --check
python3 scripts/ship_module.py --module <M> --workdir . --panel <panel>
git -C $LOWVAN_KIT add -A modules/<M> && git -C $LOWVAN_KIT commit && git push
```

**Then sync the indexes. Every time, not when you remember.**

```bash
python3 scripts/sync_indexes.py --record     # after EVERY publish or republish
```

This regenerates `ARTIFACTS.md`, `PUBLIC_ARTIFACTS.md` and `index.html`
together, and reports whether the repository copy of each page still matches
what was published.

**`PUBLIC_ARTIFACTS.md` is not a second copy of the index for tidiness. It is
the only index anyone else can use.** Every `claude.ai/artifact/...` link in
`ARTIFACTS.md` is private: this organization has public artifact links turned
off, so those URLs cannot be opened from outside it and cannot be made public,
whatever the Share menu suggests. The repository copy served by GitHub Pages
at `https://jimdavis1.github.io/LowVan_Skill/reports/<page>.html` is the only
public one. A page republished on claude.ai and not re-committed here is, for
every reader but you, still the old page.

So the two must mirror each other, and that is a three-part obligation:

1. **Publish the page AND write the same HTML into `reports/`.** Not a
   regenerated near-copy -- the file you published. `Artifact read` with
   `path: index.html` saves the published page if you need to recover it.
2. **Refresh `reports/published.tsv`** from an `Artifact list` call whenever a
   page is published or republished. It is the only record of what exists and
   it is maintained by hand, so it drifts silently.
3. **`--record` the hashes** right after, while the two are known to agree.
   `sync_indexes.py` compares `reports/mirror.sha256` on every later run and
   reports anything that has drifted apart since.

`sync_indexes.py` **refuses to regenerate `ARTIFACTS.md` if doing so would
lose anything** -- a date moving backwards, or a source link disappearing --
and keeps the committed file instead. That guard is not hypothetical: on
30 Nov 2026 regenerating rolled five Kolmioviridae dates back a day and
dropped a source link, because that day's republishes had never been pasted
into `published.tsv`. Without the guard that regression would have been
committed as routine housekeeping. When it refuses, refresh `published.tsv`
and run it again; do not edit `ARTIFACTS.md` by hand to paper over it, because
the next regeneration undoes the edit.

`--check` reports the three placements — kit alignments, Box working copy,
runtime JSON — and exits non-zero while any is missing, so it can gate a loop.
It deliberately does **not** try to detect git state: `git` invoked from a
Python subprocess on macOS can die with `xcrun: error: unable to load
libxcrun` and return failure whatever the tree looks like, and a check that
lies is worse than no check. Confirm the commit yourself with
`git -C $LOWVAN_KIT status --porcelain modules/<M>`.

### 16. Log what you analysed, then delete the bulk

Annotating a taxon leaves hundreds of megabytes of GTOs behind. Orthoflavivirus
left **788 MB** across `gto/`, `gto_out/`, the transcript-edit pass and three
test panels. All of it regenerates from `Contigs/` plus the installed module,
and every figure the audit quotes has already been extracted, so keeping it
costs storage and buys nothing.

What must not be lost is **which genomes were analysed**. Without that the
measurements are unreproducible in principle, not merely expensive to redo.

```bash
python3 scripts/log_and_clean.py --workdir . --module <M> --box <boxdir> \
        --note "what this run measured and where the results live"
python3 scripts/log_and_clean.py ... --write
```

It writes `ANALYSED_GENOMES.<M>.json` and `.txt` before deleting anything, and
refuses to delete if the manifest cannot be written. The manifest carries every
genome id per panel, the regeneration commands, and a checksum of each kept
file so a later reader can tell whether what it describes is what is still on
disk.

**Run this when a module's testing is finished**, not at the end of the
project. The output of one module is dead weight while the next one is being
built.

## Reference files

| File | Read it when |
|---|---|
| `references/silent-failures.md` | **before trusting any number** — failures that produce no error |
| `references/deriving-mature-peptides.md` | cutting a mature peptide at a published cleavage site |
| `references/inputs.md` | taking delivery of the BV-BRC dump |
| `references/module-partitioning.md` | deciding what the modules are (step 2, before rules) |
| `references/annotation-triage.md` | writing classification rules |
| `references/annotation-vocabulary.md` | choosing annotation strings |
| `references/pipeline.md` | first pipeline run; parameter tuning; upstream bugs |
| `references/curation.md` | curating alignments; splitting; mat_peptides |
| `references/json-schema.md` | writing the JSON block |
| `references/special-features.md` | a protein is short by a constant amount, or is not collinear with the genome |
| `references/install-and-test.md` | installing, running, scoring |
| `references/annotator-regression.md` | **before committing any change to `annotate_by_viral_pssm.pl`** — old vs new over a fixed cross-family genome set |
| `references/artifacts.md` | writing the two reports |

## Scripts

All take `--workdir` pointing at the module working directory, which looks like:

```
<workdir>/
  <T>.id_md5  <T>.id_name_gs  <T>.uniq.{md5,id_ann,seq}   inputs
  <T>_Viral_PSSM.json                                     the module JSON
  collections/<Module>/<FEAT>.fasta                       binned sequences
  Alignments/<Module>/<FEAT>/{corrected_alis,pssms}/      pipeline output
  Rep-Contigs/<Module>.<n>.dna                            routing subjects
  Reports/                                                artifacts
```

| Script | Purpose |
|---|---|
| `rebuild_pssms.py` | find alignments edited since their PSSM was built; rebuild |
| `build_sp_pssms.py` | derive per-cluster signal-peptide PSSMs from a parent CDS and its mature peptide |
| `evaluate_coverage.py` | gate out genomes over `--max-ambiguous` (default 1%) non-ACGT, cluster the taxon's whole BV-BRC holding, annotate one exemplar per cluster, and report routing, quality and protein distribution |
| `apply_signalp.py` | stage consensus N-termini for SignalP, then cut verified `_SP` / `_MAT` products from a parent CDS |
| `norm_pssm.py` | normalise `psiblast -out_pssm` output to the pipeline's format |
| `test_profile_specificity.py` | can this feature's profiles call it? measure on real precursors instead of assuming from length |
| `qc_cross_feature.py` | find clusters binned under the wrong feature |
| `check_artifact_html.py` | lint a rendered artifact page before publishing |
| `audit_contamination.py` | test every sequence in every collection against each feature's canonical |
| `qc_nterm_cross_cluster.py` | find clusters that start upstream of the rest of their feature |
| `check_annotations.py` | check annotation strings and gene symbols against the vocabulary |
| `check_dlits.py` | verify DLIT citations resolve, and that model-proposed ones are flagged |
| `check_dump.py` | verify the BV-BRC dump is complete and line-aligned |
| `extend_anchor.py` | carry literature splice junctions to other genomes by whole-region alignment (one or many introns) |
| `build_splice_refs_multi.py` | build a splice reference set for a product with MORE THAN ONE intron — and the only builder that chains HSPs on EITHER strand |
| `convert_to_splice.py` | turn a collinear CDS feature into `special: splice`: reduce the JSON block, install the references, park the profile |
| `refine_splice_junction.py` | move each reference's junction to the GT..AG that best reproduces the deposit |
| `lift_noise_cutoffs.py` | raise only the cutoffs sitting at or inside their own profile's noise |
| `extend_windows.py` | the same by per-junction window alignment, for regions that break into several HSPs |
| `json_canon.py` | one canonical JSON format so diffs show only real changes |
| `repcontig_budget.py` | go/no-go: what fraction routes on a fixed reference budget |
| `collection_engine.py` | the binning engine: rules, length windows, ambiguity, chemistry, accessory discovery, tracking files |
| `gen_module_json.py` | write the module JSON from what was actually built, with no `copy_num` |
| `rescue_unassigned.py` | adopt unbinned sequences into a collection by homology |
| `qc_duplicate_calls.py` | find features called on a locus another feature already occupies |
| `apply_copy_num.py` | mark essential only the features that measured >= 85% on real genomes |
| `synmap_from_collections.py` | reconstruct `synonyms.tsv` for a module built before the engine wrote it |
| `build_rep_contigs.py` | write the rep contigs that budget implies, largest cluster first |
| `check_rep_contigs.py` | check that rep contigs route the taxon's genomes |
| `make_module_repo.sh` | build the FAMILY routing repo a coverage run blasts against — the one dial that keeps a long run under the voucher ceiling (§11) |
| `install_module.py` | validate and install into a Viral_Annotation checkout |
| `validate_calls.py` | is one genome's output internally sound? no reference needed |
| `evaluate_module.py` | score against **GenBank** CDS via NCBI eutils — slow, rate-limited; use the GTO path unless the submitter comparison is the point |
| `collect_registry.py` | measure per-feature self-recall |
| `gen_registry.py` | render the PSSM registry artifact |
| `notes_from_json.py` | build the registry's notes.json from the module JSON's `_note` fields |
| `gen_genome_map.py` | to-scale genome map of one annotated panel genome, as a `<figure>` for the coverage audit — REQUIRED on every module |
| `collect_synmap.py` | gather data for the string-collapse artifact |
| `build_leftover_pssms.py` | second-pass profiles from `Leftover_Seqs.aa` at a member floor of 2 |
| `filter_unchar.py` | split uncharacterized proteins into `UNC1..UNCn` by homology |
| `analyze_feature_gap.py` | why is this feature called less often than its neighbours? |
| `audit_feature_presence.py` | can the genome encode this protein at all, and does every call begin at an initiator? |
| `extract_by_ref.py` | pull a protein off the genomes by homology when the databases barely hold it (`--circular` for circular replicons) |
| `check_cleaved_ends.py` | are `cleave=` termini crisp, or is the alignment drifting? |
| `check_met_start.py` | does every **CDS** profile begin at the protein's start? |
| `merge_segments.py` | reassemble multi-segment genomes split one record per segment |
| `minimal_refs.py` | greedy set cover for the fewest reference contigs that close a routing gap |
| `annotation_rarefaction.py` | vocabulary growth curve, controlled versus free text |
| `fetch_bvbrc.py` | batched, resumable BV-BRC fetch; ~400x faster than a per-line loop |
| `log_and_clean.py` | log the genomes a module was tested on, then delete the regenerable bulk |
| `archive_workdir.py` | preserve the scratch build tree where you keep builds, and verify every installed PSSM has its alignment |
| `make_panel.py` | draw a held-out panel from the build's own contigs, excluding the reference genomes |
| `make_gto.py` | contig FASTAs -> GTOs, with genome ids issued by the ID server |
| `run_gto_eval.py` | annotate and quality-score GTOs; the good-vs-poor breakdown |
| `verify_rep_contigs.py` | does every reference belong where its NAME filed it? all-vs-all blastn at the annotator's own settings; a reference whose nearest neighbour sits in another module captures that module's genomes at routing time |
| `wrap_figure_page.py` | make a `<figure>` fragment publishable on its own by prepending the audit's own `<style>`; a fragment published bare loses every fill to an undefined custom property and draws in black |
| `facts_from_html.py` | recover a lost facts file by inverting `gen_coverage_audit.py` |
| `recover_facts.py` | keep a recovered facts file only when the page regenerates **byte-identically** |
| `sync_runtime.py` | build a local copy of the runtime, merging the upstream repo with whatever Box will serve; resumable, judged on file count |
| `make_genome_maps.py` | run `gen_genome_map.py` across every module whose runtime is readable |

## What "done" looks like

- every module in the JSON has PSSMs, or is deliberately declared and recorded
  as unbuildable with the reason
- `qc_cross_feature.py` reports no MISLABEL rows
- `audit_contamination.py` comes back clean (run it after any MISLABEL fix)
- `rebuild_pssms.py` reports 0 stale
- the build tree is archived (`archive_workdir.py --repo` reports every
  installed profile has its alignment)
- `install_module.py --check` reports no problems
- `json_canon.py --check` reports every JSON canonical
- `check_rep_contigs.py` routes every test genome
- the held-out panel (`run_gto_eval.py`) reports **0 duplicates**, and the
  misses are all features you know you did not build
- `check_cleaved_ends.py` shows a single spike at every `cleave=` terminus
- `check_met_start.py` is clean, or every finding is a documented non-AUG start
- no feature trails its neighbours by 20 points with the cause unexplained
- `check_artifact_html.py` passes on every page **before** it is published
- **all four** artifacts published, with prose: PSSM registry, string collapse,
  vocabulary rarefaction and the coverage audit

If you cannot call all of a taxon's proteins, you do not have a module for that
taxon. Say so and record why, rather than shipping a module that silently
misses half a genome.
