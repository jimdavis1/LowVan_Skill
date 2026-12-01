# Circoviridae LowVan build — notes (started 30 Nov 2026)

Scratch: `~/lowvan_scratch/circo`. Kit clone: `~/lowvan_runtime/kit-circo` (private
clone so the Anelloviridae session's `kit-anello` is untouched). Test repo:
`~/lowvan_scratch/VA_circo` (real files, no symlinks into shared repos).
The nine uncommitted Anello-session fixes to kit scripts (make_panel --exclude-ids,
build_splice_refs --min-id/--min-cov and one-query guard, install_module
special-no-refs, …) were COPIED into kit-circo's working tree so this build
benefits; they are not committed from here and remain that session's to push.

## 1. Intake

BV-BRC dump via `dump_api.py --family Circoviridae`: 21,872 genomes,
32,292 feature rows, 11,909 unique proteins; `check_dump.py` PASS.

Scope (`Circo.mod.id_name_gs`, dropped genomes in `INTAKE_DROPPED.tsv`):

| reason | genomes |
|---|---|
| no ICTV genus (CRESS-DNA, "circular virus", unclassified) | 419 |
| `sp.` with no ICTV binomial | 529 |
| misfiled non-circovirid name (gemycircularvirus etc.) | 10 |
| **in scope: Circovirus** | **20,344** |
| **in scope: Cyclovirus** | **570** |

Genome length: 9,302 genomes are 1.5–2.5 kb (complete); the rest are mostly
PCV2 ORF2 genotyping amplicons (600–800 nt).

## 2. Partition — two modules, measured

Annotator's own blastn (`-evalue 0.5 -reward 2 -penalty -3 -word_size 11
-soft_masking false`, queries doubled because the replicon is circular),
`-mcb 150`, 25 references chosen largest-cluster-first at 70%:

| candidate | genomes (1.5–2.6 kb) | routed | p10 best bit |
|---|---|---|---|
| whole family, one module | 9,131 | 97.6% | 1340 |
| **Circovirus** | 8,726 | **98.6%** | 1442 |
| **Cyclovirus** | 405 | **84.9%** | 114 |

Routing alone would allow one module. The split is on GENOME ORGANISATION:
the two genera carry Rep and Cap on opposite strands relative to the origin,
and Cyclovirus Rep is spliced in a large fraction of genomes (below) while
Circovirus Rep is collinear.

`build_rep_contigs.py --budget 25 --min-len 1500`: Circovirus 25 refs, cluster
cover 8514/8688 = 98.0% (103 clusters / 174 genomes uncovered); Cyclovirus 25
refs, cluster cover 260/383 = 67.9% (64 clusters / 123 genomes uncovered;
blastn routing at 150 bits is 84.9%, the cluster cover is the stricter proxy).

### Neighbour modules (routing repo)

646 circovirid contigs (every 15th) blastn'd against every rep contig in the
local runtime (471 files) plus VA_anello (236): 215 genomes hit anything; the
only foreign module reaching 150 bits was **Anelloviridae (minor pool) —
`Anelloviridae.10` = 3116016.3, BK066324 "Anellovirus procyon3206"**, which
carries a 167 nt stretch 87% identical to canine circovirus and pulls all 21
sampled canine circoviruses at 153–172 bits. A genuine Circovirus reference
scores ~2,000 bits, so best-bit routing is unaffected once Circovirus is
installed; but it is a contaminated reference in the Anello build and is
reported to that session, not edited from here. Other hitters, all below 150:
Gyrovirus_galga1 (best 82), Bocaparvovirus (37), TetraCopiparvovirus (38).
One 7,400 nt "Porcine circovirus" record (46221.29) is a foamy-virus/vector
chimera (3,021 bits to Spumaretrovirinae) — outside the length window.

## 3. Triage (first pass)

Rep and Cap strings are consistent. Accessory ORFs are positional (ORFn, Cn,
Vn, masses) — not bound by name (U-number trap). Windows from per-species modal
lengths: Circovirus REP 240–380, CAP 180–330; Cyclovirus REP 240–360, CAP
190–340. Homology rescue (80% id / 85% qcov) added 252 REP + 287 CAP to
Circovirus, 8 REP + 6 CAP to Cyclovirus.

The ~373–448 aa "capsids" parked in CAP.outliers are from 2.2–3.2 kb genomes
filed under Circovirus without ICTV binomials (Molossus molossus associated
circovirus 1–3, giant/red panda circovirus 1/3/5, Sichuan tick-associated
circovirus 1/2/4, "Porcine circovirus 5") — a documented gap, not this module.

## 4. Splicing, measured on the deposits (before the literature)

Exact-match exon test (C-terminal 40 aa located in the genome, extended
leftward while residues match exactly; leftover = first-exon contribution),
then a brute-force junction solver over the tripled contig:

* **Cyclovirus Rep**: 81/202 deposits spliced, first exon 54–55 aa, junction
  **GT..AG in 73**, intron 98–240 nt (modes 185, 240, 166, 98). 116 collinear.
  Collinear deposits carry RCR motif I at residue ~10 and are full length, so
  they are genuinely intronless, not mis-called. Species are consistently one
  or the other (foca, nhanloai spliced; kisikisi, ibimonyo, kacsa collinear).
* **Circovirus Rep / Cap**: the apparent "spliced" calls have introns equal to
  the genome length — genes spanning the contig origin. Collinear.
* **BFDV (parrot) and pigeon circovirus Cap**: 262 + 51 deposits differ from
  their own genome at residue 1 only — the deposit writes M over a CTG (147) /
  TCT (105) codon in BFDV and ATA in pigeon. A non-AUG start or a spliced
  first exon; question sent to the literature survey.
* ~20 PCV2 deposits labelled Rep carry a 147 aa exon from elsewhere — to be
  tied to Cheung's Rep3 transcripts by the literature survey.

Design for Cyclovirus Rep: a PSSM `REP` for intronless genomes plus a
`special: splice` `REP_SPLICED` with the SAME annotation. The splice caller
retires a same-function single-interval call that shares an exon boundary with
the join (Merhavirus L precedent, `get_splice_variant_features.pl` ~l.489), so
the PSSM's exon-2 fragment on a spliced genome is removed when the join is
made.

## 5. Bin audit (2a-ii)

Both modules: every collection is one protein. CAP flagged SPLIT (Circovirus
10 groups, largest 60%; Cyclovirus 25 groups, largest 43%) — informational;
circovirid capsids are highly divergent between species.

## 6. The literature survey, and what it changed

`lit/LITERATURE.md` + `lit/probes.json`: 68 PMIDs, each confirmed by esummary
(title / first author / journal / year recorded). Every coordinate set was
re-translated from the accession here before use (`lit/refs/lit_ref_proteins.faa`):

| product | accession | coordinates | aa | checks |
|---|---|---|---|---|
| PCV2 Rep | NC_005148 | 51..995 | 314 | M, single stop |
| PCV2 Rep' | NC_005148 | join(51..416,800..970) | 178 | M, GT..AG, intron 383 |
| PCV1 Rep' | U49186 | join(47..403,787..936) | 168 | M, GT..AG, intron 383 |
| PCV2 Cap | NC_005148 | complement(1034..1735) | 233 | M, single stop |
| PCV2 ORF3 | NC_005148 | complement(357..671) | 104 | M, single stop |
| PCV1 ORF3 | U49186 | complement(38..658) | 206 | M, single stop |
| PCV2 ORF4 | NC_005148 | complement(386..565) | 59 | carries the published KSSASPR epitope |
| PCV2 ORF5 | NC_005148 | 553..732 | 59 | M, single stop |
| DuCV ORF3 | NC_007220 | complement(423..827) | 134 | M, single stop |
| cyclovirus Rep | KF031466 | join(55..218,385..1099) | 292 | M, GT..AG |

**Left out, on the literature:** Rep3a/3b/3c and NS0/NS515/NS672 are RNAs with
no protein shown; PCV2 ORF6 is reported (PMID 29177583) but its coordinates are
paywalled and the deposits named ORF6 are 27-30 aa, so it is `NOT_MODELLED`
with the reason rather than guessed; BFDV ORF3/V2, goose ORFC1/C2 and pigeon
ORFC2-4 have no expression evidence at all; PCV3 and PCV4 have no accessory
protein in any paper. There are **no mature peptides, no cleavage, no
frameshift and no transcript editing anywhere in the family** -- the Rep->Rep'
frame change is splicing.

**Two start-codon anomalies, both real and both unexplained by any paper.**
BFDV Cap deposits write Met over a genomic CTG (147) or TCT (105) codon and
pigeon circovirus Cap over ATA (43; NC_002361 carries `/transl_except` with the
note "alternative start codon", not a join). No BFDV or pigeon transcript map of
any kind exists, so the recollection that these are spliced is NOT supported.
PCV3 Rep has the same shape -- its ORF 216..1106 has no ATG and every deposit
annotates `<216..1106`. Consequence for the module: `require_met_start` must
stay OFF on REP and CAP.

## 7. Splice references built (step 6b)

* **`Circovirus/REP_PRIME.fasta` -- 2,634 references.** The kit's
  `build_splice_refs.py` cannot build this: exon B is 56 aa against exon A's
  122, so every one of 40 test genomes returned "without two usable HSPs". The
  junction was instead extended from the two verified literature anchors by
  mapping the donor and acceptor through a blastn alignment
  (`splice_probe/extend_splice_refs.py`), requiring GT..AG at the mapped sites,
  a Met start, no internal stop, length within 8% and >=85% identity to the
  anchor product. Rejected: 15 non-canonical junctions, 23 out of length range,
  3 divergent, 18 ambiguous, 5 with a cut falling in an alignment gap.
* **`Cyclovirus/REP_SPLICED.fasta` -- 76 references over 38 species**, built
  from junctions measured on the deposits themselves
  (`splice_probe/make_splice_refs.py`). 76 of 79 reproduce their own deposited
  protein byte-for-byte; the 3 that do not were dropped.

Three bugs were found and fixed while building these, each of which produced a
plausible-looking but wrong answer:

1. **The donor and acceptor can sit in different copies of a tripled genome**
   when the gene crosses the origin, so adding the same offset to both rebuilt
   a different gene. Placing the acceptor from the INTRON LENGTH fixed it.
2. **Exon 1 is not a whole number of codons.** A phase-1 or phase-2 intron
   splits a codon, so stepping the start back in threes can never find it:
   6 junctions of 79 reproduced before this, 76 after.
3. **The reference must be the GENOMIC gene region, intron included** -- not
   the spliced product. With the intron already removed, the caller's own
   `ref[..sd_last] + ref[sa_first..]` rejoins to the whole sequence and the
   round-trip check passes vacuously.

## 8. Extraction of the proteins nobody deposits (ORF3, ORF4, ORF5)

ORF4 and ORF5 are essentially never deposited under a usable name, so their
collections are cut from the genomes at the published coordinates
(`extract_orfs.py`): tblastn the literature protein, take the codon aligned to
its residue 1, require ATG, read to the first stop, and accept only a
Met-started, unambiguous product within tolerance of the reference length.
Result: **ORF3 4,604 genomes, ORF4 4,443, ORF5 4,459** (358-1,047 unique
sequences after deduplication).

**Three frameshift chimeras had to be screened out, and finding them took
three attempts.** A genome with an indel inside ORF3 reads the first ~67
residues in frame and the rest in ORF4's frame; the product still starts at
Met, ends at a stop, is the right length and aligns to its own anchor over
most of its length. Neither a length window nor an unaligned-tail test sees
it -- blastp extends straight through the junction and reports the member as
clean. What does see it: **any significant hit to another protein's anchor**,
because the reference proteins have no hit to each other at evalue 100. At
1e-5 that caught exactly 3 of 4,607 and nothing else.

Those 3 of 4,607 were not a rounding error: one of them, sharing 22 residues
at 100% with ORF4, was enough to make `audit_bins.py` report the ENTIRE 360-member
ORF4 collection as "a partial of ORF3 (94.2% id over 55% of ORF3)". Bin audit
went to `Unresolved: 0` the moment they were removed.

## 9. Duck circovirus ORF3 is a documented gap, not a feature

The protein is real -- Xiang 2012 (PMID 22537707) expressed it and showed it is
recognised by sera from DuCV-infected ducks. Its published coordinates do not
transfer to the deposited population:

* NC_007220 `complement(423..827)` translates cleanly to 134 aa **there**;
* of 406 duck circovirus genomes in this dump, **not one** carries ATG at the
  homologous position -- the codon is AAG (29/60 sampled), CAA (23), CAG (6) or
  GAG (2), with an in-frame stop immediately upstream, and tblastn aligns from
  reference residue 2 in all 60;
* of 28 duck non-rep/cap deposits in the whole family, **exactly one** matches
  that protein (fig|324685.172.peg.3, 100% over 134 aa).

One sequence cannot train a profile and a start codon nothing else carries
cannot be projected onto 406 genomes. ORF3 therefore ships covering PCV1 and
PCV2 only, and this measurement goes in §07 of the coverage audit.

## 10. Audits

Both gates clean for both modules. The two Circovirus length findings are
signed off in `ACCEPT_lengths.tsv` with their measurement: taxon 46221 is the
unspeciated "Porcine circovirus" bin and holds BOTH literature length classes
of ORF3 (104 aa PCV2-type, 206 aa PCV1-type), which is the documented biology
of one gene in two forms, not a mixed bin.

## 11. Cutoffs measured from the annotator's own trace (step 10)

Panel v4. Every cutoff is half the lowest genuine call in the panel trace,
capped at 500; features with fewer than 5 calls were left alone. What the
measured cutoffs changed, against the generated ones:

| | generated | measured |
|---|---|---|
| Circovirus REP / CAP | 100% | 100% -- nothing lost |
| Circovirus ORF3 | 22 calls, incl. duck, zebrafinch, PCV3, PCV4 | 15, PCV1/PCV2 only |
| Circovirus ORF5 | 12 calls, incl. mink, canine | 6, PCV2 only |
| Cyclovirus REP (both forms) | 90.4% | 97.3% (100% on the re-scored panel, §19) |

The cyclovirus gain is the one worth reading twice. The generated REP floor was
400; the measured one is 203, and the generated floor had been sitting ABOVE
most of the genuine distribution, so raising coverage meant LOWERING the cutoff.

Final panel: Circovirus 74 genomes, Cyclovirus 73, **0 duplicate calls on
either**. (Circovirus was 71 before the re-score of §19; the replacement rep
contig recruited three panel genomes that had not routed.) copy_num applied to Circovirus CAP and REP and to Cyclovirus CAP.
Cyclovirus REP deliberately has none: it calls 76.7% (56 of 73) because REP_SPLICED
carries the rest, and marking it essential would flag every spliced genome.

## 12. The coverage run found two defects. Both are fixed.

The first whole-taxon pass (983 exemplars, 30 Nov, kept in
`qc11.before_ref_swap/`) reported 292 genomes as unrouted. Reading the per-
genome stderr instead of trusting the count separated them into three groups,
and two of the groups were defects in the build, not in the genomes.

### 12a. 289 are a real limit, and the limit is measured

289 genomes genuinely have no reference above the annotator's 150-bit floor.
150 of them carry no ratified genus at all -- `Circovirus sp.`, Avon-Heathcote
Estuary associated, CRESS metagenome assemblies. The other 142 do carry
Circovirus or Cyclovirus in their lineage, and blastn under the annotator's own
settings against all 50 references peaks at a **median 64 bits** for them.

A greedy set-cover over those 142, at the 150-bit floor, needs **18 additional
references to recover 57**, and leaves **85 singleton lineages** that would
each need a reference of their own. That cannot be bought inside a 25-contig
budget, so it is recorded in the coverage audit as a stated limit. It is not a
cutoff that can be lowered: these are not weak hits, they are absent ones.

### 12b. Circovirus.23.dna was a dead slot -- replaced

`Circovirus.23.dna` was canine circovirus 1194757.290 at 1785 nt. The species
is 2063 nt in 225 of the 318 deposits in this dump, so the reference was 87% of
a genome.

Two measurements condemned it. It **cannot be annotated**: the coverage run
routed its own genome to it at 2834.98 bits and then called nothing, every one
of the 43 CAP and 38 REP profiles scoring 0, because the truncation cuts both
genes (longest stop-free runs on the doubled contig are 232 aa and 140 aa,
against a canine Rep of 303 and Cap of 270). And it **recruits nothing new**:
rebuilding the reference set without it and re-routing all 41 canine exemplars
gives the identical 33 routed / 5 below floor / 3 no-hit split, because
`Circovirus.6.dna` is the same species at full length.

Replaced in the same slot by 2911955.3, *Tadarida brasiliensis* associated
circovirus 1 MAVG-09, whose Rep is in the REP collection at full length
(301 aa) and which recruits 6 previously-unrouted exemplars. Annotating those
7 genomes confirms the trade: 5 call Rep at full length (296, 287, 292, 302 aa)
and one calls Cap as well. The old file is in `Rep-Contigs.replaced/` with its
own README. Budget unchanged at 25.

### 12c. A kit bug: a routed genome that calls nothing CRASHED the pipeline

The two genomes that routed and called nothing did not produce an empty
annotation -- they produced a **zero-byte** one, because
`get_transcript_edited_features.pl` and `get_splice_variant_features.pl` both
`die "No features in GTO"`, taking `annotate_viral_genome.pl` down with exit
255. The consequence is that a genome which **routed correctly** is
indistinguishable from one that never routed, which is exactly how these two
hid inside the 292.

`viral_genome_quality.pl` already handles the same case gracefully ("No
features in GTO; scoring it as a genome that called nothing"), so one of the
three stages had been fixed for it and two had not. Both now pass the GTO
through untouched, which is what every other "nothing found" branch in those
same scripts already does. Verified: the two genomes now finish with rc=0,
0 features, `viral_family` recorded, and a quality GTO written.

A genome that never routed still fails the chain, now at the quality stage's
`viral_family` check rather than the transcript-edit stage. That outcome is
correct -- it was never annotated -- and `evaluate_coverage.py` classifies it
the same way, so the coverage figures for genuinely unrouted genomes are
unchanged.

The whole-taxon pass was relaunched against the fixed references and the fixed
pipeline; `qc11.before_ref_swap/` keeps the run that found all of this.

## 13. What the Met-start check found, and why most of it is left alone

`check_met_start.py`: Circovirus 89 alignments, 7 findings (NON_MET 4,
TRIMMED 3); Cyclovirus 41 alignments, 1 finding (NON_MET 1).

Most are not defects. `Circovirus.REP.4` is 305 sequences with a 100% V start:
that is the PCV3/BFDV non-AUG start this module already declares, and it is why
`require_met_start` is off for REP. The emitted proteins are the check on
whether the trimmed alignments cost anything, and they do not -- across the
whole-taxon pass, REP calls have a median of 314 aa and CAP 234 aa, with 1.9%
and 1.4% respectively outside their windows. `upstream_ext: 1` is recovering
the N-terminus the alignments trim.

**One finding is real and becomes a stated limit: BFDV capsid starts.**
`Circovirus.CAP.3` is the genus's dominant Cap profile and its alignment begins
20 residues into its members. On beak-and-feather disease virus, where the
deposited Cap is 250 aa and the genome carries **no ATG at the start** -- the
deposits write Met over a genomic CTG or TCT, with the first in-frame Met at
residue 108 -- the calls scatter:

    171 BFDV Cap calls: min 181, p25 250, median 253, p75 276, max 377
    only 80 of 171 land within 240-260
    12 distinct first residues: N 51, M 35, R 29, S 21, L 9, A 8, G 7, ...

The median is right and the start is not. The module CALLS BFDV capsid and
**cannot reproduce its start codon, because there is not one**: no BFDV
transcript map of any kind is published, so there is no evidence for a spliced
Cap mRNA and no `transl_except` coordinates to declare. Rebuilding CAP.3 off
an untrimmed N-terminus is the obvious thing to try and is NOT done here,
because the profile set is live under a running coverage pass and the shared
module file would invalidate it mid-run. It is recorded as a follow-up, with
the measurement above as the baseline any rebuild has to beat.

## 14. A procedural error worth recording: the routing repo was stale

The first two whole-taxon passes measured the wrong module. `VA_circo_route`
is a separate checkout from the test repo, and it still held the module as the
GENERATOR first wrote it -- `ORF4: 25, ORF5: 25, REP: 400` where the installed
module says `53 / 66 / 203`, and no `copy_num` at all.

Nothing announced it. Both runs completed cleanly and produced plausible
numbers. Under the stale cutoffs the two PCV2-only accessory proteins fired
across half the family -- ORF4 and ORF5 at ~280-300 calls each, in beak-and-
feather, canine, mink and bat genomes -- and the only reason it surfaced is
that the over-length calls looked wrong and the per-genome stderr reads
`bit 25` against an installed cutoff of 66.

Fixed structurally rather than by discipline: `VA_circo_route/Viral_PSSM.json`
is now a **symlink** to the test repo's, so the two cannot fork. What
legitimately differs between the repos is `Viral-Rep-Contigs/` -- the routing
repo carries 91 files to the test repo's 50, holding Anelloviridae and
Gyrovirus references so a misrouting genome has somewhere to go instead of
being absorbed. That is a different directory. The JSON must not fork; the rep
contigs must. Written up in SKILL.md at the head of the coverage-routing
section, with the measurement attached.

Both earlier passes are kept: `qc11.before_ref_swap/` (the run that found the
reference and pipeline defects) and `qc11.stale_cutoffs/`.

## 15. Two kit gates were unreachable; both fixed

**`ship_module.py` refused every module that had never shipped.** Both
Circoviridae modules were blocked with "carries a citation in the curated
`PMID` field that is not in git HEAD" while carrying no bare PMID at all.

The cause is that `audit_pmids.py` globs only
`<kit>/modules/<Module>/*_Viral_PSSM.json` -- which is where a module lands
AFTER `ship_module.py` puts it there. On a first ship the glob matches
nothing, the script exits 1 on "no module JSON found", and the gate reads that
non-zero as the defect it was written to catch. The message then names the one
problem the module does not have.

What makes it worth fixing rather than working around: a first ship is
precisely when a model-written citation is most likely to be sitting in
`PMID`, and that was the only case the check could not see. It has been
passing on every module already shipped and refusing every module that was
not.

`audit_pmids.py` now takes `--workdir` and audits the module under
construction as well. A workdir module is not in git, so there is no HEAD to
diff against and `relpath(...).split("/")[1]` is not a module name; both are
handled explicitly. With no HEAD, every bare PMID counts as NEW, which is the
strict reading and the right one for a first ship. Finding no JSON at all is
now a clean exit with a note rather than a failure. `ship_module.py` passes
`--workdir` through.

Both modules now audit clean: 0 bare PMIDs, 0 malformed
`PMID_claude_generated` blocks.

## 16. Working-tree audit before the commit

Three things were checked, because this build has already produced one silent
cross-checkout error (§14).

**Nine of the kit scripts in this checkout are another session's uncommitted
work.** `audit_contamination.py`, `build_rep_contigs.py`,
`build_splice_refs.py`, `derive_cutoffs_from_panel.py`, `gen_module_json.py`,
`install_module.py`, `make_panel.py`, `rebuild_pssms.py` and
`run_gto_eval.py` are byte-identical to `kit-anello` and all carry the same
mtime, 30 Nov 15:12 -- pulled in bulk that afternoon to get fixes this build
needed. **They are not committed from here.** They are still uncommitted in
their own checkout and several carry measurements still being taken.

This commit carries only this build's own work: the two `annotate/*.pl`
pass-throughs (§12c), the SKILL.md routing-repo section (§14),
`audit_pmids.py` and `ship_module.py` (§15), eight Circoviridae rows in
`annotation-vocabulary.tsv`, and the modules and pages.

**No repo-only edits.** Every `.pl` and `.pm` in `VA_circo` and
`VA_circo_route` is byte-identical to its kit counterpart. This matters
because `install_module.py` syncs callers by default -- the repo copy is
downstream of the kit copy, not the source of truth -- so a fix hand-patched
into a repo is reverted by the next install and returns as a regression with
no visible cause.

**The panels are per-module, not a union.** Circovirus and Cyclovirus are 79
rows each with **zero overlap**. 71 and 73 of those scored; the shortfall is
accounted for rather than silent -- they are divergent genomes that do not
route, the same ones in the unrouted set, and the eval log records them as
quality failures. Panel figures in the audit are therefore quoted over the
genomes that routed, and the denominator is stated.

## 17. The kit fix moved 283 unrouted genomes into the wrong column

Fixing the two middle annotation stages so a feature-less GTO passes through
(§15) had a consequence a long way from where the fix was made.

`evaluate_coverage.py`'s GTO path decided "unrouted" by **the absence of a
usable GTO**. Its own comment said so in as many words: *"A GTO that exists and
parses means the genome WAS routed and annotated; it just came out with nothing
above threshold."* That was true only because an unrouted genome used to leave a
zero-byte file. Once both stages passed such a genome through, every unrouted
genome arrived with a parsable, empty GTO and was filed as "routed, called
nothing".

The v3 pass reported **0 unrouted** and 290 routed-with-no-calls, all of them
under a module named `(none)`. The truth, read from each genome's own stderr:

| | |
|---|---|
| unrouted — `No matching reference contigs ... 150` | **283** |
| routed, nothing above threshold | **6** |
| never offered to routing | **1** |

A 28.8% routing miss had been reported as 0%. Nothing errored, and the
`(none)` module was the only visible trace.

The module name is useless as a discriminator here: it is read off the feature
family assignments, which a genome with no features does not have. The
annotator's stderr is the only thing that separates the three, exactly as on
the flat path, which has distinguished them since Adenoviridae. `report_gto`
now reads it, and recovers the module for the six genuine no-call genomes from
the sentinel line that names it (`recorded the Cyclovirus match ...`), so they
are not filed beside the unrouted ones under `(none)`.

The one genome that never reached routing is **46221.865**, a 134,448 nt contig
refused on the annotator's 300–35,000 length gate — sixty-five times a
circovirus genome, and correctly excluded. It is now reported separately and
taken out of the routing denominator, where it would have flattered the module
by one genome.

**A fix in one file invalidated a measurement in another, and the second file's
reasoning was correct when it was written.** The comment that justified the old
behaviour is the thing that made it hard to see.

## 18. `refs_used` is per module now

`scan_refs` collapsed to the single module that won the most rows. For a
one-module family that is right; Circoviridae runs two modules through one
pass, and the Cyclovirus audit would have published Circovirus's "25 of 49" as
its own. It now also reports per module, and `gen_facts` prefers this taxon's
entry:

| module | own rep contigs that won ≥1 exemplar | all rep contigs that won |
|---|---|---|
| Circovirus | 25 of 25 shipped | 25 |
| Cyclovirus | 24 of 25 shipped | 24 |

Worth noting on its own account: **no genome routed across the module
boundary.** Every exemplar that routed won against a rep contig of its own
genus, in both directions. The two-module partition is doing real work.

## 19. The panel was re-scored against the module as it now stands

`qc10/eval.*.tsv` was written 30 Nov 17:59. The installed module JSON was
rewritten 1 Dec 08:57 — the `Circovirus.23` rep-contig swap, and before it the
measured bit cutoffs. Publishing a panel number from a run that predates the
module it claims to measure is the same class of error as the stale routing
repo in §14: nothing announces it and the figures look reasonable.

The panel draw and its Contig GTOs were reused unchanged, so only the
annotate-and-score half was repeated (`run_step10b.sh`). The previous tables
are kept beside the new ones in `qc10.pre_refswap/`. The replacement genome
`2911955.3` is not in either panel, so the swap introduced no self-recall.
