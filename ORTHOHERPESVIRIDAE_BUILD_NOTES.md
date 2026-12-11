# Orthoherpesviridae LowVan build — notes (started 4 Dec 2026)

Scratch `~/lowvan_scratch/herpes` (env.sh), kit clone `~/lowvan_runtime/kit-herpes`
at 83dedf96, test repo `~/lowvan_scratch/VA_herpes` (not yet created).

## 1. Intake

- BV-BRC files the family as **Orthoherpesviridae** (77,701 genomes). 621 more sit
  under the pre-2023 name *Herpesviridae*; none is >= 50 kb, so none is a genome.
- 93% of records are < 5 kb (gB/UL55/UL73 typing amplicons, polymerase PCR).
  Dump taken from genomes **>= 50 kb only**: `dump_api.py --min-len 50000`
  -> 5,650 genomes, 266,229 feature rows, 50,048 distinct proteins, 5,418 strings.
  `check_dump.py` PASS. Contigs: 5,649 (one genome returned no sequence, 32604.435).
- **Out of scope (`sp.`, no ICTV species): 4** — Roseolovirus sp. WMB/129127,
  Gammaherpesvirinae sp. pool45, Alphaherpesvirinae sp. CBAZ_Bird_55_herp,
  Macavirus sp. pool43.
- **Genus-less: 25.** Assigned by best-hit genus over all their proteins against the
  118 RefSeq proteomes: median identity 40-55% to the nearest genus — no closer than
  genera are to each other (bat/seal/marmot gammaherpesviruses, anatid
  alphaherpesviruses 2/3, bat betaherpesvirus 3, psittacid AHV-6, otarine GHV-4).
  ICTV leaves them unassigned. **Default: out, logged** (curator may overrule).

## 2. Partition — 16 genus modules

One module per ICTV genus. Herpes genera differ in accessory gene sets even inside a
subfamily (VZV vs PRV/EHV-1, MDV vs HVT/DEV, HCMV vs HHV-6/7), so genus is the
layout unit; small genera stay separate (Papillomaviridae precedent).

| genus | genomes >=50 kb | species | budget@25 (mmseqs, see below) |
|---|---|---|---|
| Lymphocryptovirus | 1,457 | EBV 1,444 | (not measured) |
| Simplexvirus | 1,256 | HSV-1 620, HSV-2 577 | (not measured) |
| Varicellovirus | 1,074 | 14 | 67.1% — artefact |
| Cytomegalovirus | 496 | HCMV 439 | 81.9% |
| Rhadinovirus | 420 | KSHV 364 | 96.4% |
| Roseolovirus | 305 | HHV-6A/6B/7 | 100% |
| Mardivirus | 231 | MDV-1 181 | 87.4% |
| Iltovirus | 132 | ILTV 125 | 100% |
| Muromegalovirus | 126 | | 100% |
| Percavirus / Proboscivirus | 36 / 36 | | 100% / 100% |
| Macavirus | 24 | | 100% |
| Quwivirus / Bossavirus / Scutavirus / Manticavirus | 10 / 9 / 9 / 4 | | 100% |

**`repcontig_budget.py` is wrong for large genomes.** mmseqs `easy-cluster` defaults to
`--max-seq-len 10000`, so on 150 kb genomes it clusters the first 10 kb only and splits
species: Varicellovirus came back as 290 clusters, 101 of them PRV singletons and VZV in
three pieces. Routing will be measured with the annotator's own blastn instead
(lowvan-rep-contig-budget: the routing number governs, not the budget number).
To go into silent-failures.md at ship time.

## 3. Literature surveys — `lit/Alpha|Beta|Gamma/`

Run as three parallel agents. Every PMID esearch+esummary-confirmed; every
coordinate set re-translated from the efetched accession.

- Alpha: 288 probes, 113 PMIDs, 89 coordinate sets (88 PASS + 1 PASS_NONCANONICAL).
  Binding findings: **PRV UL15 uses a GC..AG intron** (Kaplan and Becker); **ChHV5
  UL15 junction not derivable** (26 equally valid GT..AG) — anchor Scutavirus on
  TeHV-3; **X04370 mis-starts VZV gB** (868 vs 931 aa).
- Beta: 1,133 probes, 81 PMIDs, 190 coordinate sets (185 PASS / 5 FAIL: four
  documented non-AUG starts, and RhCMV `rh10` in NC_006150 with five non-GT..AG
  junctions — NC_006150 is not a splice anchor). MCMV spliced genes from BK063394
  (Lodha 2023); NC_004065 annotates no spliced ie1/ie3. No betaherpesvirus glycoprotein
  has an experimentally determined mature N-terminus.
- No transcript editing, frameshifting or readthrough in either subfamily.

## 4. Binning by homology, not strings

Names mix UL/US numbers, EBV BamHI names and functional strings, and ORF numbers
mean different genes in different genera. So:

1. `orthogroups.py` — RBH orthogroups over each genus's RefSeq proteomes
   (118 RefSeq genomes from NCBI; BV-BRC carries no RefSeq cross-reference).
2. `probe_seqs.py` — every literature probe translated from its own accession.
3. `keymap.py` — orthogroup -> probe key by **sequence** first (blastp probe vs
   RefSeq members), names second; generic names never match.
4. `bin_homology.py` — every deposit (source-partial and internal-stop dropped
   first) -> best reference; references = RefSeq CDS + gene probes. Nested in-frame
   forms assigned structurally (deposit starts at its own residue 1 and aligns to the
   parent's C-terminal part -> child). Labels used to validate: `LABEL_CHECK.tsv`.

Measured on Simplexvirus: 12,184 of 14,047 unique proteins binned; 142 features
labelled "UL27" bin to UL28 (a submitter shift the homology rule corrects).
UL26 633-638 aa / UL26.5 316-329 aa after the structural nested test.
Mardivirus: literature probes as references cut unassigned features 2,350 -> 1,179
(RefSeq does not annotate MDV001-009 / HVT repeat ORFs).

## 5. Blast speed (for the audit) — measured 4 Dec

Mastadenovirus PSSMs (378 profiles) on one 36.7 kb genome, load ~70:
one tblastn per profile 79-81 s; **one rpstblastn against a makeprofiledb RPS
database of the same profiles 3.4 s (23x)**. `-comp_based_stats 0` required (profiles
carry no frequency ratios). Best bitscore identical within +/-1 bit (median 0.0) on all
334 profiles scoring >= 40; top-HSP coordinates identical 334/334; the 27 profiles rps
did not report all scored < 27 bits in tblastn. To be re-measured on herpes PSSMs.

## 5b. Blast speed, herpes profiles — first measurement (4 Dec, `speed_herpes/`)

Bossavirus, 74 profiles, one 169 kb genome, `-num_threads 1`:

| method | wall |
|---|---|
| `tblastn -in_pssm` once per profile (what the annotator does) | 13.5 s |
| one `rpstblastn` against a `makeprofiledb` RPS database of the same 74 | **3.1 s** |

Best bitscore **identical to the digit on all 74 profiles**, and the top HSP's
genome coordinates identical 74/74. `-comp_based_stats 0` on both sides; the
LowVan `.pssm` files are already ASN.1 `PssmWithParameters`, so they are
`makeprofiledb` input as they stand — only the `local str` id has to be made
unique (the builder writes `"1"` in every file).

4.4x here against 23x on Mastadenovirus's 378 profiles: the RPS database is
scanned once whatever its size, so the gain scales with the number of profiles.
To be re-measured on Cytomegalovirus (365 features, ~1.5k profiles, 236 kb).

## 6. Mature peptides to derive (from the surveys, after the parents are final)

| module | parent | products | site |
|---|---|---|---|
| all 5 alpha genera | UL26 | VP24 1-247, VP21 248-610 | R site, N-terminal sequencing (PMID 8380586) |
| all 5 alpha genera | UL26.5 | VP22a 1-304 of 329 | M site, same paper |
| Varicello, Mardi, Ilto | gB | furin N/C subunits | per-virus RxxR, VZV/PRV/BoHV-1/EHV-1 measured; MDV/HVT/ILTV motif only |
| Cytomegalovirus | UL80 | assemblin 1-256, 50 kDa C-term 257-708, 65 aa M peptide (too short to model) | PMIDs 1961747, 8230459 |
| Cytomegalovirus | UL80.5 | mature AP, UL80 336-643 | M site AQAGVVNA\|SCRL |
| Cytomegalovirus | UL55 gB | gp116 1-460, gp55 461-907 | furin R457-T-K-R460 |

Not shippable, documented instead: **HSV-2 gG** (processed, but the scissile bond was
never mapped -- carry gG as one CDS); **EBV gp42** (soluble form is real, the site is
not published anywhere retrievable -- UniProt's 33/34 is ECO:0000305 with no PubMed).

## 7. Accessory discovery (step 2b) -- 93 candidates over 13 genera

`accessory_discovery.py` then `accessory_triage.py`. Of the unassigned pool, anything
covering >= 50% of a protein the module already calls is dropped, the rest clustered at
50% id, and clusters seen in >= 3 distinct genomes kept. Roseolovirus is the extreme:
631 unassigned -> 39 candidates, the largest a 265 aa protein called in 59 genomes that
every depositor labelled "hypothetical protein" and no RefSeq proteome annotates.
Triage then separates KNOWN_GENE (fold in) / FAMILY_HOMOLOG / NOVEL / SHORT.

## 8. Binning coverage is the UNION of the HSPs (4 Dec)

`bin_homology.py` gated on the best SINGLE HSP's coverage, so a protein whose alignment
breaks into pieces never reached `--min-qcov 0.5`. Every repeat-carrying herpes protein
does exactly that: a Simplexvirus deposit labelled *transcriptional regulator ICP4*
aligns to RS1 members in three HSPs covering residues 278-1318 (79% of it) at 85-90%
identity, largest single HSP 36% -- and sat in the unassigned pool, in 50-72 genomes.
The accessory pass is what surfaced it: a core gene cannot be a novel accessory gene.

Coverage is now the union of the HSP intervals on both sides; bits and the nested-form
test still use the best single HSP. Simplexvirus RS1 316 -> 491 members, unassigned
1873 -> 1799; Roseolovirus 631 -> 616, Lymphocryptovirus 298 -> 217, Muromegalovirus
169 -> 164, Proboscivirus 149 -> 143.

**mmseqs `--max-seq-len` does NOT bite `build_rep_contigs.py`** (checked 4 Dec: 40 HCMV
genomes, 13 clusters with and without `--max-seq-len 300000`). The 10 kb truncation
seen earlier was `repcontig_budget.py`'s own call; do not generalise it to the whole kit
without re-measuring.

## 9. The blast speed-up: one rpstblastn per module, not one tblastn per profile

### What the annotator does now

`annotate_by_viral_pssm.pl` line 518, inside a loop over every profile of every
feature:

    tblastn -outfmt 15 -db $s_file -in_pssm $pssm_file -seg no -num_threads $threads

One operating-system process per profile. Each one starts up, opens the subject
database, reads the genome, spawns `-num_threads` workers (default 8), searches a
single profile, and exits. On a 5 kb polyomavirus with 77 profiles that overhead is
invisible against the rest of the pipeline. On Cytomegalovirus it IS the pipeline:
roughly 1,500 profiles x a 236 kb genome x 5,649 genomes in the family dump.

### What replaces it

A LowVan `.pssm` file is already an ASN.1 `PssmWithParameters` -- byte-for-byte the
thing `makeprofiledb` consumes as a `.smp`. Nothing is rebuilt, re-scored or
re-derived. One line has to change, and only one: every LowVan profile carries

    local str "1"

because psiblast wrote each from a one-query alignment, so all 1,500 would collide in
a single database. `pack_profiles.py` rewrites that line to the profile's own name
(`UL123/Cytomegalovirus.UL123.3`), copies every other byte untouched, and runs
`makeprofiledb`. The scoring matrix, the query sequence, the length and the
Karlin-Altschul parameters are not touched. The directory structure on disk does not
change; the database is a derived index beside it, the way `makeblastdb` writes an
index beside a fasta. **The PSSM structure Jim asked to keep is kept exactly.**

Then one search per module per genome:

    rpstblastn -query GENOME -db <module>.rps/db -seg no -comp_based_stats 0

### Two things that had to be true, and were tested rather than assumed

**1. `-comp_based_stats 0` is mandatory, not a tuning choice.** LowVan profiles carry
no frequency ratios (`grep -c freqRatios` on a .pssm returns 0), so rpstblastn refuses
to run with its default: *"contains no frequency ratios needed for composition-based
statistics"*. This does NOT change the scores -- tblastn on the same profiles returns
identical bit scores and coordinates under `-comp_based_stats 0`, `1` and `2`, because
the scores come from the PSSM.

**2. The genome and the profile swap sides, and the stop character survives.** In
tblastn the genome is the SUBJECT; in rpstblastn it is the QUERY. Every field the perl
parser reads has an exact counterpart, so `matching_tblastn_hsps_json` needs a shim,
not a rewrite:

| `annotate_by_viral_pssm.pl` reads (tblastn) | rpstblastn equivalent |
|---|---|
| `hits[k].description[0].title` (contig) | `search.query_title` |
| `hsp.hit_from` / `hit_to` (genome nt) | `hsp.query_from` / `query_to` |
| `hsp.hit_frame` | `hsp.query_frame` |
| `hsp.hseq` (translated genome AA, with `*`) | `hsp.qseq` |
| `hsp.query_from` / `query_to` (profile aa) | `hsp.hit_from` / `hit_to` |
| `search.query_len` (coverage denominator) | `hits[k].len` |
| the profile's identity | `hits[k].description[0].id` |

Getting that inversion wrong is how this would go quietly wrong, so it is written out
once here and tested rather than reasoned about at the call site.

The stop character was the one thing that could have sunk it. LowVan ranks profiles on
the best STOP-FREE bit score and honours `internal_stop`, all of which depends on
seeing `*` in the translated genome. I planted a single in-frame TAA at residue 200 of
VP1 in Alphapolyomavirus.1 (plus-strand 3824-3826 -> TTA, minus-strand codon TAA) and
ran both tools:

    tblastn      841 bits   4426..3158  frame -3   hseq carries 1 '*'
    rpstblastn   841 bits   4426..3158  frame -3   qseq carries 1 '*', same column

Both align straight THROUGH the stop, to the same bit score and the same coordinates,
and both report it. (An earlier reading of mine, that rpstblastn truncates at stops,
was wrong: the `*`-bearing tblastn HSPs that had no rps counterpart were 16-19 bit
junk below rps's reporting threshold, not truncations.)


### 9b. `-max_target_seqs` default 500 silently drops whole features

This is the trap, and it does not appear until the profile count is large -- which is
exactly where this change is worth making. Scaling the test to **Hepaciviridae, 808
profiles in 11 features**, the first run looked fine and was not:

    features: SAME_CALL 8   ONLY_ONE_SIDE 2   SAME_COORDS_OTHER_PROFILE 1
    profiles with a hit: tblastn 808   rpstblastn 500

NS4A (113 bits) and P7 (144 bits) were found by tblastn and **not called at all** by
rpstblastn. Two complete features gone, with no error and no warning.

The cause is not the e-value: raising `-evalue` to 100,000 recovered nothing. It is
`-max_target_seqs`, whose default is 500. In the loop the genome is the SUBJECT and
each profile is its own query, so the cap never binds. Under rpstblastn **the genome is
one query and every profile is a subject**, so the cap becomes "report at most 500
profiles" -- and `rpstblastn 500` in that output is the cap, not a coincidence. E2 alone
contributes 330 profiles and NS2 another 112, so the short features ranked out of the
window and vanished.

Proof it is the cap and not the profiles: packing P7 and NS4A alone into a 120-profile
database returns them at 144 and 114 bits, the same scores and the same coordinates
tblastn gives.

    rpstblastn ... -max_target_seqs 5000      # >= the number of profiles in the DB

With that set, the same run:

    features: SAME_CALL 9   SAME_COORDS_OTHER_PROFILE 2
    profiles with a hit: tblastn 808   rpstblastn 776
    time: tblastn loop 97.4s    rpstblastn 2.2s    speed-up 44x

All 11 features called, every one at the same bit score and the same genome
coordinates. The two `SAME_COORDS_OTHER_PROFILE` are ties -- E2.42 and E2.88 both score
764.0 over 7924..6839, P7.65 and P7.93 both 144.0 over 6838..6650 -- so the extracted
feature is byte-identical and only the recorded profile name differs.

**Any shim must set `-max_target_seqs` from the database's own profile count.** A fixed
number is a landmine: Cytomegalovirus will have roughly 1,500 profiles, so a cap left at
500 would drop two thirds of them, and the features that disappear are the short
accessory ones -- the hardest to notice missing and, on herpesviruses, a large part of
what this build exists to capture.

### Measured, on Alphapolyomavirus (77 profiles, 5 features, 5 kb genome, 1 thread)

| genome | tblastn loop | rpstblastn | speed-up | per-feature calls |
|---|---|---|---|---|
| Alphapolyomavirus.1 | 8.6 s | 0.16 s | 54x | 5/5 identical |
| Alphapolyomavirus.5 | 8.7 s | 0.16 s | 54x | 5/5 identical |
| Alphapolyomavirus.9 | 8.6 s | 0.15 s | 57x | 5/5 identical |
| Hepaciviridae (808 profiles, 9.6 kb) | 97.4 s | 2.2 s | 44x | 11/11 identical |

Per PROFILE, 56-70 of 77 agree to the digit, 5-18 differ by <= 1 bit on identical
coordinates, and 1-3 differ in extent. **Every one of those disagreements is a losing
profile.** The number that decides a call is the per-feature winner and the HSP it is
extracted from, and that was identical on 15 of 15 feature calls. `bench_blast.py`
reports both tables, because a speed-up that changes a call is not a speed-up.

This matches the earlier herpes measurement on Bossavirus (74 profiles, 169 kb genome,
1 thread): 13.5 s -> 3.1 s, bit scores identical to the digit, top-HSP coordinates
identical 74/74.

### Why the gain should grow, not shrink, on Cytomegalovirus

The loop pays per-process startup x N profiles; rpstblastn pays it once. The 54x on
polyoma is nearly all startup, since a 5 kb genome takes no time to search. On a
236 kb genome the search itself is real work -- but RPS-BLAST does ONE pass of the
translated genome against all 1,500 profiles at once, where the loop makes 1,500
passes. To be measured on Cytomegalovirus as soon as its profiles are built; that
measurement is the one to hold the proposal to.

### A second, independent saving

`-num_threads` defaults to 8. In the current loop that is 8 threads x 1,500 sequential
processes, which on a many-genome run is 8-way oversubscription per genome on top of
whatever parallelism the driver already has. With one search per genome the right
setting is `-threads 1` and parallelism ACROSS genomes.

### Status

`pack_profiles.py` and `bench_blast.py` are written and proven on a real shipped
module. The annotator patch is a shim in `matching_tblastn_hsps_json` plus a
one-search-per-module call site; it has NOT been written yet, and nothing is to be
installed until the Cytomegalovirus parity run is read.

## 10. Rep-contig "coverage" is a clustering statistic, not routing

`build_rep_contigs.py` reports coverage as the share of genomes sitting in the top-25
`mmseqs easy-cluster` clusters (`--min-seq-id 0.7 -c 0.5 --cov-mode 1`). Scoped to its
own genus -- which is the only way to run it, since `--meta` SELECTS -- the family came
back uneven:

    Bossavirus 100%   Iltovirus 100%   Macavirus 100%   Manticavirus 100%
    Muromegalovirus 100%   Percavirus 100%   Roseolovirus 100%
    Mardivirus 87.4%   Cytomegalovirus 82.5%   Lymphocryptovirus 46.7%

46.7% reads like a module that cannot ship. It is not. The first guess -- partial
deposits padding the cluster count -- is wrong: the Cytomegalovirus subset has a median
length of 235 kb and only 5 genomes of 496 below 200 kb. These are near-complete
genomes.

What is actually happening is that mmseqs alignment coverage over a quarter-megabase
splits strains that are >95% identical to one another. 492 HCMV genomes came out as 93
clusters for that reason alone. A split cluster is not an unroutable genome, and on a
5 kb polyomavirus -- where the proxy was validated -- the two never come apart.

So measure the thing itself. 40 genomes per module, each scored exactly the way
`annotate_by_viral_pssm.pl` routes it (one blastn per reference, query=reference,
subject=genome, `-evalue 0.5 -reward 2 -penalty -3 -word_size 11 -soft_masking false`):

| module | repcontig coverage | genomes routed | lowest best bit |
|---|---|---|---|
| Cytomegalovirus | 82.5% | 40/40 | 1,370 |
| Lymphocryptovirus | 46.7% | 40/40 | 32,310 |
| Simplexvirus | 68.3% | 40/40 | 6,252 |
| Varicellovirus | 67.2% | 40/40 | 4,568 |
| Mardivirus | 87.4% | 40/40 | 12,209 |

Every module below 90% is measured, none inferred.

A first run of this check reported 0/40 on the last three. That was the check failing,
not the modules: it was backgrounded without sourcing `env.sh`, so blastn was not on
PATH, `2>/dev/null` hid the error and `${b:-0}` turned a missing binary into a score of
zero. A failed run and an unroutable genome produced identical output. `route_check.sh`
now sources env.sh, dies if blastn is absent, and writes NO_HIT rather than 0; the bad
run is kept under `routecheck_bad/` with a README recording why its numbers mean
nothing.

Five orders of magnitude above any routing threshold. The budget of 25 stands; the
clustering artifact, not the percentage, is what goes in each coverage audit.
`route_check.sh <Genus> [N]` is the check.

## 11. Bin retirement cascades, so the audit has to loop

`binaudit_one.sh` ran two passes: audit with `--write` (which retires every unresolved
defect), then re-audit to report. That is one pass short, and Simplexvirus showed it.

Pass 1 retired OG094 (`INCOHERENT -- members agree with each other no better (0%) than
with OG131 (28%)`) and OG127 (`DUPLICATE -- same protein as ICP4, 99.3% id`). Removing
OG127 changed what ICP4 was measured against, and pass 2 flagged **ICP4 itself** as a
fragment of RS1 -- a finding that could not exist until pass 1 had run. Pass 2 carries
no `--write`, so it named the defect and left it in place, and the module finished at
`Unresolved: 1`.

`build_features.py` refuses to build profiles while a module is unresolved. The whole of
Simplexvirus would therefore have failed at the PSSM stage, hours later, for a defect
already named in a report on disk. Retirement is cascading by nature -- every removal
changes the comparison set -- so the driver now loops write/check up to four times and
stops when the report is clean.

### The ICP4 bin itself: retire

One sequence, `fig|481315.6.CDS.67`, 828 aa. It is not a protein:

* 62.4% of its residues are R, A, G or P, and the bias worsens along the sequence --
  51.0% over the first 300 residues, 76.7% over the last 300.
* It carries 4 `X` residues and begins with `MQTSLAPPPPRKR` repeated three times.
* Against RS1 it aligns as two short blocks in different register -- 201 aa at 76.1%
  identity, then 84 aa at 83.3% -- not as a truncation.

That is a frameshifted or misassembled deposit translating into a GC-rich tail, and the
audit's own words for it ("partial of RS1, 89.2% id, 18% of RS1 -- identity only, no
co-deposit to confirm it") understate it. Retired, not signed off. RS1 holds 491
members and loses nothing by it.

## 12. Literature gaps: nothing absent, but the small genera sit below the floor

`check_literature_gaps.py` over all 16 modules (run before the resync; to be re-run on
the final collections):

    ABSENT 0 in every module.

Every gene the literature probes for is present somewhere in the dump. What is not
uniform is whether enough genomes carry it to build a profile:

| module | below floor | present | genomes in module |
|---|---|---|---|
| Quwivirus | 130 | 49 | 10 |
| Scutavirus | 43 | 93 | 9 |
| Proboscivirus | 28 | 161 | 36 |
| Cytomegalovirus | 26 | 201 | 496 |
| Muromegalovirus | 21 | 173 | 126 |
| Mardivirus | 5 | 139 | 231 |
| Bossavirus | 2 | 7 | 9 |
| Macavirus, Roseolovirus | 1 each | | |
| the other 7 | 0 | | |

The counts track genome count, not biology: Quwivirus has 10 genomes, so most of its
features cannot reach a member floor no matter how real they are. That is what
`single_seq_pssms.py` exists for -- it clusters each profile-less feature at its own
`-mi`, aligns groups of two or more, and writes singletons twice so psiblast will take
them. On Bossavirus it turned 63 features without profiles into 74 profiles.

**To check after PSSM_DONE:** the below-floor list and the `without_profile` count that
`pssm_one.sh` prints should agree, and anything still without a profile needs a written
decision rather than silence. Cytomegalovirus's 26 are the ones to look at hardest --
that module has 496 genomes, so a below-floor feature there is not a small-sample
artifact and may be a genuinely rare gene or a binning problem.

## 13. The speed-up measured on the real modules (5 Dec) — and a false 53x

The figures in §9 came from small families. Measured on the herpes modules themselves,
1 thread, one rep contig each, best HSP per profile:

| Module          | Profiles | Genome  | tblastn loop | rpstblastn | Speed-up |
|-----------------|---------:|--------:|-------------:|-----------:|---------:|
| Hepaciviridae   |      808 |  ~10 kb |       97.4 s |      2.2 s |     44 x |
| Cytomegalovirus |      468 |  248 kb |       62.1 s |     12.0 s |    5.2 x |
| Varicellovirus  |      849 |  128 kb |      104.5 s |     16.7 s |    6.3 x |
| Simplexvirus    |      954 |  176 kb |      259.5 s |    140.9 s |    1.8 x |

The factor tracks NEITHER profile count NOR genome length. CMV has the largest genome
and is among the fastest. Three of four herpes modules sit at 5-6x, which is the real
expectation for this family.

**Simplexvirus is a single pathological module, and the cause is the genome, not the
tool.** Both arms are slow on it: its tblastn loop is also 2.5x Varicellovirus's. Self
blastn finds 18 non-diagonal matches over 1 kb in the Simplexvirus rep contig against
2 in Varicellovirus — HSV's large inverted repeats. A repetitive genome multiplies the
HSP list for every profile that lands in a repeat, in either tool.

### The 53x that was not real

The first CMV bench reported `tblastn 0 hits, rpstblastn 382` and a 53.5x speed-up.
A control arm scoring ZERO on 468 profiles is a broken control, not a result.
`bench_blast.py` listed `src/<FEAT>/<file>` — the INSTALLED layout — while a module in
the build tree is `Alignments/<Taxon>/<FEAT>/pssms/*.pssm`. It was handing tblastn the
sibling directories (`alis`, `clusters`, `tmp`, ...), each dying in 0.1 s with
"Unsupported format for PSSM" while still burning the time that made the denominator
look plausible: 353 features x ~13 entries x 0.1 s = the 599 s it "spent".

Two lessons, both cheap to apply: walk for `*.pssm` files skipping a `pssms` path
component, as `pack_profiles.py` already did; and treat an empty control arm as a bug.

"Unsupported format for PSSM" now has two known causes — Box I/O on a placeholder
file, and a DIRECTORY passed to `-in_pssm`.

### Parity is scored against the cutoffs, not by eye

On CMV 113 of 468 profiles disagreed between the tools, which looks alarming until it
is scored. Every disagreement topped out at 62.4 bits, and the number where EITHER arm
cleared its own feature's `bit_cutoff` was **zero** (module minimum 24, UL148; nearest
miss UL146 at 34.7 against a cutoff of 35). The annotator discards all of it. Compare
against `bit_cutoff` from the module JSON, never against intuition.

## 14. Splicing, wrapping and HSP chaining are three different things (9 Dec)

The splice caller had one JSON flag, `splice_wrap`, controlling two unrelated
behaviours. It is now two, and the vocabulary is fixed (Jim, 9 Dec: "use the
word splice for splicing only, and wrap for wraping only"):

| term | meaning | flag |
|---|---|---|
| splicing | introns removed from a transcript | `special: splice` |
| wrapping | the contig joined end-to-start, for exons crossing position 0 | `wrap` |
| chaining | several collinear BLAST HSPs joined into one alignment | `chain_hsps` (default on) |

**Why chaining was needed.** `-qcov_hsp_perc` is a PER-HSP filter, not a total.
LMP-2A's reference is 6,729 nt of which only 1,494 (22%) is coding; intron 1
alone is 4,771 nt and carries two pure-N gaps of 63 and 45 nt. BLAST scores N
as a mismatch, so the alignment broke into three HSPs, the largest covering
56% — and every one of them was discarded by a per-HSP coverage filter set for
a single whole-reference hit. The call failed not because the gene was absent
but because the *intron*, which is removed from the product anyway, could not
be aligned in one piece.

**Chaining does not require wrapping,** which is what Jim asked. Measured: 63
calls are recoverable by chaining alone and not one of them wraps. ICP0/RL2
2 -> 23, vMIA/UL37 0 -> 14, K8.1 2 -> 13, UL8 0 -> 7.

**It is additive by construction.** The old single-HSP path runs first and
unchanged — `filter_by_qcov()` reproduces `-qcov_hsp_perc` in perl so it sees
exactly what it saw before — and a chained call is taken only where that path
produced nothing. A chain is accepted only if every splice-site window and
every interior exon base lies inside a real HSP, so the gaps can fall only in
introns; coverage is scored over exon bases, not reference length.

Verified: leave-one-out over 174 reference/genome pairs (167 identical,
0 different); old-vs-new over 32 genomes in 7 modules (146 splice calls
identical, 0 lost, 3 gained). Kit `6d008039`; tests `wrap_and_chain` and
`splice_multi_intron` both pass.

## 15. The ambiguity gate was not being applied to accessory collections (9 Dec)

See DECISIONS_FOR_JIM.md D11 for the full account. In short: a collection holds
clean, full-length protein, `collection_engine.py` has always enforced that
(`AMB_MAX`), and `add_unc_features.py` — written in this session — did not.

- 5,147 of 44,643 collection members (11.5%) carried non-standard residues.
- **202 profiles were built entirely from gap translation**, 121 in
  Simplexvirus, including 10 in `RS1` (ICP4) and 5 in `RL1` (ICP34.5).
- Worst case: `UNC44`, five members of 248 aa of which 187 residues were `X`.

The mechanism worth remembering: **ambiguous members cluster by their shared
gaps**, so they form whole bins of their own rather than merely diluting a bin.
Nothing downstream catches it — the profiles reproduce from their alignments,
the length audit passes, and the co-call report raises no tie.

Repaired by pruning the rows from the alignments and dropping the columns that
went all-gap, then rebuilding each PSSM: that keeps the curated cluster
structure, the profile names and the measured cutoffs, which re-clustering
would have destroyed. Profiles 6,731 -> 6,529. Four features lost every profile
and are retired: Manticavirus `VV3`, Simplexvirus `OG111`, `OG122`, `UNC44`.

Checked afterwards, because pruning rows could in principle have left a wave of
impoverished single-sequence profiles: 41.6% of alignments in gated features
hold one real row, against 59.1% in features the gate never touched. The gate
did not impoverish anything; 52% is this pipeline's normal singleton rate.

Also confirmed: all 22 restored shadow features (D9) survive the gate with
clean members and at least one profile each. Three are thin — UNC10 (2
members), UNC51 (1), UNC56 (2).

Fixed in the kit at `da01f3ca`: `install_module.py --check` reports
`ambiguous-members`; SKILL.md step 3 states the rule, which had been enforced
in code and written down nowhere.

## 16. Call rates need the eligible denominator (9 Dec)

A rhesus-CMV feature cannot be called on a human CMV genome. Counting its calls
against every audited genome in the module understates it to the point of
looking broken. `eligible_denom.py` scores each splice feature against the
genomes whose SPECIES appears among that feature's own references.

Eight features looked like they called zero. Measured properly: `HVT079` is
2/2, `TIO_STP` is 1/1, and `CALHV3GP01`/`GP46` have an eligible denominator of
**zero** — there is no CalHV-3 genome in the audited set at all. Across the
twelve modules audited at the time, splice features call at **73-100%** within
their eligible set.

Genuinely low, and each for a known reason: ICP0/RL2 22% and K8.1 28% (both
largely recovered by chaining), EBNA-3A 9% (the weakest, unexplained), LMP-2A
0% in an audit that predates wrapping. Table:
`findings/splice_eligible_denominator.txt`.

## 17. Shipping: what travels, and what the gates actually check

`stage_kit.py` (scratch) copies each module into `<kit>/modules/<M>/` in the
layout the already-shipped modules use — JSON, `BIN_AUDIT.md`,
`LENGTH_AUDIT.md`, `PSSM-Alignments/<FEATURE>/<winning-subdir>/*.fa`,
`Rep-Contigs/`, `Splice-Variants/`. Three things were measured while writing
it, and each changed what ships.

**One alignment subdir per feature, the one the PSSM came from.** The build
tree keeps `alis`, `alis-for-reclustering`, `truncated_alis`,
`reclustered_alis` and `corrected_alis` side by side; the PSSM builder takes
the first of corrected / reclustered / truncated / alis that exists. Shipping
all of them would hand the next rebuilder 1,034 `alis` directories that no
shipped profile was built from, and the rebuild would silently differ. The
same precedence is applied at staging and only the winner travels.

**The feature list comes from the JSON, not from `listdir`.**
`build/<M>/Alignments/<M>/` also holds md5-named clustering bins — 204 in
Quwivirus, 146 in Cytomegalovirus — which were never features. Walking the
directory reported every one as a missing alignment and buried the five that
mattered. Asking the opposite question (does every DECLARED feature have an
alignment?) leaves 61 features without one across all 16 modules, and 56 of
those are `special: splice` features whose evidence is a splice reference,
not an alignment. The remaining 5 were features the installed JSON had
already dropped.

**The installed JSON is the only authority, and only one of the two copies
of it was current.** `sync_back.py` writes installed -> `build/<M>/`, and all
16 build copies matched exactly. `pagework/<M>/` is cut by `stage_pages.sh`
and nothing re-cut it: all 16 were stale, 13 by feature attributes alone and
three by whole features the installed JSON had dropped (Simplexvirus
OG111/OG122/UNC2/UNC44, Lymphocryptovirus UNC1, Rhadinovirus UNC1). So the
kit was never at risk — `ship_module.py` reads `build/<M>/` — but the pages
were, and that is section 18.

The guard is worth having regardless, because nothing in `ship_module.py`
compared the two. Added in kit `2685c739`: it refuses any module whose
workdir JSON differs from the installed one, and reports it as a fourth
placement in `--check`.

**The PMID gate was passing on nothing.** `ship_module.py` calls
`audit_pmids.py --module <M> --workdir <W> --strict` and reads rc=0 as "no
citation sits in the curated `PMID` field". The no-JSON branch returned 0
unconditionally, so a `--workdir` that does not contain
`<M>_Viral_PSSM.json` turned the one gate that can refuse a ship into a pass
that had inspected nothing — which is what all 16 modules did, because the
herpes JSONs live in `pagework/<M>/`, not the workdir root. Fixed in kit
`051a8978`: a named module with no JSON is now a refusal; the survey form
(no `--module`) still succeeds on an empty tree. Re-run against the real
paths, all 16 modules are clean: 0 curated `PMID` fields, 65 citations in
`PMID_claude_generated`.

**Splice references, checked end to end.** 46,110 junction pairs across the
16 modules: every donor GT, every acceptor AG, and no IUPAC ambiguity code
in any junction window. The only non-canonical donors anywhere in
`Splice-Variants/` belong to pre-existing influenza sets (PA-X, which is a
frameshift and not a splice at all, plus NS3 and M42).

**`dup_dropped` is benign, and it measures repeat content.** The annotator's
dedup key is contig + start + end + strand + profile, so only byte-identical
calls are removed; no locus is lost. The counts are large where the protein
is repeat-rich, exactly the case the dedup was written for: Roseolovirus
drops 2,930 across 67 genomes, and `ORF104` accounts for 615 of them from a
single profile against 10 kept calls — 61 HSPs of one profile extending to
the same Met and the same stop. `UNC2` (6 profiles, 1,329 drops, 52 kept)
and `UNC5` (9 profiles, 799 drops, 65 kept) are the same shape. It is
wasted extension work, not a wrong call, and it is not profile redundancy:
the single-profile case produces the worst ratio.


## 18. The pages were about to be built from a stale JSON

`run_pages_args.sh` cd's into `pagework/<M>` and reads
`<M>_Viral_PSSM.json`. That file is a snapshot `stage_pages.sh` wrote the
last time it ran, and neither `notes_then_pages.sh` nor `pages_big5.sh`
re-cut it. Caught on 9 Dec 2026 while the audit chain was still running and
all three page waiters were still idle with empty logs.

Had it gone through, every page in the family would have rendered the
pre-gate cutoffs, the `copy_num` fields that were deliberately removed with
measurements, four features that no longer exist, and none of the `_note`
reasons `note_splice_rates.py --apply` writes immediately beforehand —
1,389 of which had already failed to reach a page once this week, for a
different reason (`gen_registry.py --notes` was never fed). Nothing
downstream would have objected: the generators read whatever JSON is in
front of them and a stale page looks exactly like a fresh one.

`notes_then_pages.sh` now re-cuts all 16 from the installed file after
`sync_back.py`, verifies each `pagework/` block is byte-equal to the
installed block, and **withholds the `NOTES_DONE` token** if any is not.
Both page builders wait on that token, so a failed restage stops the page
build rather than producing finished-looking output from the wrong input.

## 19. What the coverage audit is measured on

`evaluate_coverage.py` drops any genome more than 1% ambiguous
(`--max-ambiguous 0.01`, the default) before it annotates anything, and
writes the casualties to `audit6/<M>/excluded_ambiguous.tsv`. That is the
right default — a gapped assembly depresses a call rate for reasons that
have nothing to do with the module — but it is worth knowing how much of
each genus it removes, because the call rates on the pages are rates over
what survived:

| module | annotated | excluded | excluded N-fraction (min / median / max) |
|---|---|---|---|
| Roseolovirus | 67 | 42 | 1.05% / 3.85% / 16.4% |
| Proboscivirus | 20 | 9 | 3.71% / 10.3% / 36.7% |
| Mardivirus | 142 | 4 | — |
| Macavirus | 11 | 2 | — |
| Bossavirus | 1 | 1 | 36.3% |

Bossavirus is the one to keep in view: the genus has two genomes and one of
them is 36% N, so every Bossavirus number in this build rests on a single
annotated genome. Nothing is wrong with the exclusion; the module simply
cannot be measured more thoroughly than that until another genome is
deposited. The other twelve modules lose nothing or almost nothing.

## 20. A spliced gene modelled as a plain CDS, and how it was found

Reading `genome_quality` (section 18 of DECISIONS) turned up 202 Poor
genomes. One cause was an unsatisfiable `copy_num` (Mardivirus MDV079, now
removed). Another was a class of length breach that led somewhere else
entirely.

**The scan.** Ask which annotation strings are `special: splice` in one
module and a plain CDS in another, then measure how often each plain one
crops at an internal stop. Cropping is the signature: the profile matches
straight across an intron, meets the in-frame stop inside it, and the
product is truncated or thrown onto a paralogue. Exclude
`Uncharacterized lineage-specific protein` from the scan — it is a
placeholder shared by hundreds of unrelated features and swamps everything.

**Measure the blocks correctly.** The annotator writes a `-----------`
separator after a feature it CALLS and none after one it SKIPS. Delimiting
trace blocks by that separator — or by a fixed line count — makes a block
absorb its successors. Both wrong versions were run here before the right
one, and the error inflated Rhadinovirus `JM87` from 0% to 90% and
Mardivirus `ICP0` from 2 calls to 142. Split on the feature-header line
(`\t<Module>\t<FEATURE>\t...bit\t`).

**What survived.** Lymphocryptovirus `HHV4TP2_GP29` (EBNA-3B) at 186/194,
and Muromegalovirus `R118` at 14/25. Everything else cleared, including
several that fit the pattern on biology alone — EBV BCRF1 is intronless and
VZV ORF61 is unspliced unlike its HSV counterpart, so the pattern without
the measurement would have been wrong in both directions.

**Solving a junction a sweep cannot find.** `build_splice_refs.py` returned
zero for EBNA-3B at every intron count and tolerance; the first genome tried
offered 56 GT..AG candidates. Three measurements pinned it instead: the
matched region carries exactly ONE stop (codon 123); it is exactly 26 codons
(78 nt) longer than the depositor's protein, in two independent genomes
(1132 vs 1106, 1232 vs 1206); and requiring a 78-nt GT..AG that removes the
stop and reproduces the deposit length leaves a unique answer, the same in
both — SD 357, SA 435. The paralogues confirm the geometry: `EBNA_3A` is
339/428 (intron 89), `CEHV15GEBNA_3C` is 360/435 (75).

**Anchor the locus by homology, never by motif scan.** With the junction
right, finding the gene by scanning for the first ATG that admits it
produced 1,443 references across 1,457 genomes — and 0 of 228 matched the
depositors' proteins. A 170 kb genome holds thousands of ATGs. The tell was
visible before the validation: donor positions spanned the entire ±30 search
window. `anchored_splice_refs.py` locates the gene by tblastn, solves only
inside the best HSP, requires the junction to be unique in that genome, and
**refuses to write unless the products reproduce the deposits at ≥95%**.
Result: 1,331 references, donor span 12 in a 60-wide window, 216 of 226
exact and 98.2% agreement.

**R118 is left alone, deliberately.** Its region is 321 codons, Met-started,
with two stops three codons apart in every genome — an intron is likely. But
no Muromegalovirus genome deposits a UL119 protein, so there is no length
anchor, and the scan leaves 88-92 candidates. Cytomegalovirus `UL119` is
spliced at 421/510, but that is another genus with a different exon 1.
Shipping a guessed junction would undo the whole point of the validation
above.

## 21. Percavirus ORF40, and what a splice reference set has to prove

Percavirus came back from the 9 Dec re-audit **unchanged at 29/29 Poor**, and
one feature accounted for all of it: `ORF40`, "Feature is too short" x29. The
five fixes applied before that audit had not touched it.

ORF40 is the gammaherpesvirus UL8 helicase-primase subunit, and it is already
`special: splice` in **Bossavirus and Rhadinovirus**. Percavirus was the
outlier -- the same gene modelled as an unspliced CDS in one genus of three.

### The intron length is not constant

Four genomes with depositor CDS annotations each admit exactly one GT..AG that
reproduces the deposited protein byte for byte:

| genome | donor | intron |
|---|---|---|
| 10371.242 | 1530 | 147 |
| 2054179.6 | 1428 | 91 |
| 12657.492 | 1536 | 136 |
| 12657.230 | 1548 | 136 |

A single `--sd`/`--intron` anchor cannot serve the genus, so
`anchored_splice_refs.py` grew `--sd-window` and `--intron-range`: the junction
length is solved per genome rather than carried.

### Why uniqueness alone, and global identity, both failed

Opening the window to 300 nt x 131 intron lengths made every genome admit many
Met-started, stop-free, in-window products, so **uniqueness by construction
returned 0 references from 36 genomes**. Scoring candidates by identity to the
query protein did little better (3 references): rival junctions differ in about
25 residues out of ~700, so they all score within noise of each other and no
margin test can separate them. **The discriminator for a junction has to be
local to the junction.** Selection now compares the ~50 residues spanning the
junction against the junctions of genomes already resolved, and grows outward.

### The 100% that meant nothing

The first run of the two-pass builder reported **19 references, 100% agreement
against 19 depositor proteins** -- and it was circular twice over. The
"depositor" set had been pulled by annotation string without filtering on
`.CDS.`, so 16 of the 19 were `fig|...peg.` RAST calls, and pass 1 had *chosen*
the candidate matching each one. Among them, `fig|3050281.3.peg.23` was 537 aa
against a 701-711 aa distribution and shared a **one-residue** longest common
block with real helicase-primase subunits. It had been accepted as truth.

The builder now refuses `.peg.` as a seed. See
`memory/peg-calls-are-not-ground-truth.md`.

### Final set, with held-out controls

**32 of 36 genomes (88.9%)**, grown from **4** depositor-anchored seeds.

- **Non-seed agreement** (`--validate-all-calls`: validate against all 20
  annotated proteins while seeding from only the 4): **19 exact, 1 mismatch,
  95.0%**. ~15 grown junctions independently reconstruct an annotation the
  build never saw. The single mismatch is the bogus 537 aa `.peg.`.
- **Leave-one-out** over the 4 depositor anchors (`--holdout 0.25`, seeds
  1-8): **4 recovered exactly, 0 wrong.**

Both controls are held out. The self-agreement number is not reported as
evidence, because pass 1 selects on the very sequence it would be scored
against.

## 22. Two chains released by the same token

At 19:11:38 the last audit wrote `ALL_AUDITS_DONE`, and **two** things woke on
it. `orf40_then_notes.sh`, launched 25 minutes earlier to land the ORF40
conversion before any page was cut, did its job: patched the installed JSON,
parked the stale 18:37 Percavirus audit, started the re-audit. But
`pages_big5.sh` had been parked since **15:12** on `until grep -q NOTES_DONE`,
and an older waiter ran `notes_then_pages.sh` at 19:11:44 -- six seconds after
the patch -- which released it.

It came out right by luck of ordering: the re-stage happened *after* the ORF40
patch, so `RESTAGE_CHECK stale=0` was true and the pages describe the module as
it now is. Six seconds the other way and every page would have described ORF40
as an unspliced CDS, with a green gate to say so.

The actual damage would have come next: `orf40_then_notes.sh` ends by running
`notes_then_pages.sh` itself, which re-runs `sync_back.py` and `stage_pages.sh`
-- rewriting `pagework/` while `pages_big5.sh` reads it to build panels. Two
writers, silent corruption, exactly the failure in
`memory/killing-a-driver-leaves-its-xargs.md`. Fixed by killing the parent
(pid 1510) and leaving its child audit running: a parent's death does not take
the child, so the re-audit continued and the redundant second notes run never
happened.

**The lesson is about the token, not the scripts.** A completion token in a log
is a broadcast, not a handoff: anything may be listening, including a waiter
started hours ago and forgotten. Before launching a chain gated on a token,
`pgrep` for what is already waiting on it -- `ps -eo pid,lstart,command` shows
start times, and a process parked since lunchtime is the one that will surprise
you.

## 23. The night the flags went quiet

Two defects tonight shared one shape: **a measurement disappeared and the
disappearance looked like progress.**

The first was mine. `anchored_splice_refs.py` wrote the splice donor as the
exon-1 *length* where the caller wants its *last nucleotide*, and a splice
conversion drops `min_len`/`max_len` by design. So the length flag vanished at
the same moment the call became wrong. Percavirus went 29/29 Poor to 16/29 and
I reported it as the fix working. The annotator was emitting 558 aa against a
706 aa deposit, and EBNA-3B 131 aa against 938-1206 across 1,457 genomes --
every gate green, because the only gate that could have seen it had been
removed as part of the change. Corrected: ORF40 now emits 710 and 706 aa,
byte-exact; EBNA-3B 7/7. `verify_splice_products.py` now measures the
**annotator's** output, because the builder's own validation was 98.6% while
the product was wrong.

The second was not mine but the same shape. Four modules' facts generation
died on a missing rarefaction input; the chain reported success and three
modules ended with **no coverage audit page at all**. `annotation_rarefaction.py`
had refused correctly -- its 25% overlap floor exists because an
Alpharetrovirus page once shipped curves drawn through a one-genome
intersection -- and the input was wrong, not the guard. `bvbrc_products.tsv`
covered 1,642 of the family's genomes; rebuilding it from depositor `.CDS.`
annotations added 2,736 disjoint ones, and every module then cleared the floor
with none worse than before.

**What this costs if it is not built in:** rc=0 means a generator ran, never
that it produced anything. `gate_pages.py` now checks what the pages CONTAIN
-- five pages, a byte floor, no placeholders, and two `<svg>` in the coverage
audit, because one means the genome map silently did not make it in. All 16
modules pass it.

Three claims I made tonight and had to withdraw, each caught by re-reading my
own output rather than by anything downstream:

  * "EBNA-3B 98.2% agreement" -- measured the references, not the product.
  * "Quwivirus PENTAMER_UL130, 74 calls per genome" -- counted by annotation,
    and 153 features share the placeholder string. The tell was that
    PENTAMER_UL128 had a byte-identical total. Counted by profile it is below
    the reporting floor; the real worst case is 24.7.
  * "Varicellovirus ORF65 wants a wider window" -- it emits ELEVEN US9 calls
    in one genome from a repeat region. No window fixes that.

Identical numbers for two different things are not a coincidence; they mean
the key is shared.

## 24. Final cleanup and shipping (10 Dec 2026)

**State shipped.** audit9 (10 Dec 01:07-04:45, all 16 modules, rc=0) is the final full audit. It includes the
Met-start guard on spliced products (D26: 29,424 fragment calls removed, no real splice call lost).

**fix10: JSON-only fixes, retested on the affected genomes only (Jim, 10 Dec).** Each changed feature carries
a `_fix10_note` recording the old value, the new value and the measurement. Thresholds were measured from the
audit9 annotator traces on the EMITTED protein length (fix10/cut_eval.py, sweep.py, covsweep.py), not on the
HSP length.

| module | feature | change | effect on the retested genomes |
|---|---|---|---|
| Percavirus | E10 (Bcl-2 homolog) | bit 76 to 250, cov 0.65 to 0.80 | 6 off-target ~510 aa calls in taxon 10371 removed; 19/19 real calls kept; flags 7 to 1 |
| Muromegalovirus | R133 (m133) | bit 53 to 90, cov 0.65 to 0.75 | partial 258 aa hit rejected and a full-length 322 aa product called instead; flags 3 to 0 |
| Muromegalovirus | R123_EX4 (IE1) | bit 52 to 390, cov 0.65 to 0.75 | 7 junk calls removed; 19/19 real calls kept; flags 7 to 0 |
| Mardivirus | RLORF4, MDV084, MDV005, MDV088 | copy_num removed | copy number differs between MDV and HVT; calls are correct; 4 of 21 genomes Poor to Good |
| Rhadinovirus | ORF67A | max_len 137 to 145 | genuine 271-277 bit calls emit 140 aa after scan-to-stop; flags 8 to 1 |
| Varicellovirus | ORF16 | window 330-452 to 315-1000 | genuine 469-665 bit calls emit 606-998 aa in three taxa |
| Varicellovirus | ORF65 (US9) | bit 37 to 45, cov to 0.70 | 37-42 bit secondary calls removed |
| Varicellovirus | US1 (ICP22) | bit 68 to 90, cov to 0.70 | 69-89 bit junk (213 aa short copies, 1,464 aa run-ons) removed |
| Simplexvirus | US11 | bit 84 to 90, cov to 0.70 | calls 41 to 37, flags 25 to 19; a higher cutoff would remove the only call in four divergent simplexviruses |
| Cytomegalovirus | UL146 | bit 35 to 45, cov to 0.80 | calls 64 to 36, flags 51 to 2; 5 more genomes lose a low-scoring call (UL146 is hypervariable) |

No other feature changed in any retested genome. `fix10/unselected_check.py` showed that no genome outside the
retest has a call the new cutoffs would remove. So **audit10** = audit9 with the retested genomes' annotations
swapped in and the quality step re-run on every genome (`fix10/requality.sh`). Controls: the same procedure with
no swap reproduces audit9's coverage JSON exactly for Bossavirus and Roseolovirus.

**Staging fixes.** 188 alignments whose profiles had been retired were still in the installed alignment tree.
They are parked in `VA_herpes/retired_ambiguous/_orphan_alignments`. Ten alignments that a merge had left behind
(Percavirus ORF75 2-8, Rhadinovirus GAMMAHV_ORF73 4, Lymphocryptovirus EBNA_1 12 and 18) were recovered from the
build tree, each matched to its profile by the profile's embedded query sequence. After that, every module
stages with one alignment per live profile.

**Write-up.** `WRAPPING.md` in the kit root (public) describes circular doubling and folding, the `wrap` view
for linear genomes, and HSP chaining.

**Stale genome maps (found by Jim, 10 Dec).** `pages_final.sh` had reused `pages/maps_src` from audit6, so 7 of
16 maps showed old calls. The Lymphocryptovirus map, for example, drew dozens of LMP-1/LMP-2A copies that later
audits had removed. The live map genome (10376.1624) carries one LMP-1 (381 aa) and one LMP-2A. The commit
message of 91c27872 says 371 aa, which is wrong. `pages_final.sh` now rebuilds every map from the audit being
paged. `gate_pages.py` now fails a module whose map source is missing or older than the page run.

**Shipped.** All 16 modules are staged in `modules/`, and their 80 pages are published and indexed in
ARTIFACTS.md. Nine modules ship at audit9. The seven fix10 modules (Percavirus, Muromegalovirus, Mardivirus,
Rhadinovirus, Simplexvirus, Cytomegalovirus, Varicellovirus) ship at audit10, with maps built from audit10.
Genome quality at audit10, good/poor: Percavirus 13/16, Muromegalovirus 15/12, Mardivirus 112/30,
Rhadinovirus 62/41, Simplexvirus 232/167, Cytomegalovirus 0/337 (286/51 after fix10b, section 25), Varicellovirus 211/242. PMIDs still carry the
claude-generated marker (Jim, 10 Dec: not a blocker).

**Superseded (fix10b, below).** At audit9 and audit10 Cytomegalovirus was 0 good / 337 poor. The diagnosis
then was ULb' copy_num and length windows. The fix found a second, larger cause: spliced genes called as a lone
second exon.

## 25. fix10b: Cytomegalovirus (10 Dec)

Jim: "go ahead and fix cytomegalovirus." Then: "There are real non-Met starting proteins in real-life, but those
need literature verification." Work is in `~/lowvan_scratch/herpes/fix10b/`. The installed JSON was patched
(`patch.py`), never regenerated. Every changed feature carries `_fix10b_note`.

**Why the genomes were poor.** 7,349 CDS calls in audit10 began without a Met (6,028 of them on
Uncharacterized features). Each named non-Met feature was classified against the deposits and the literature
(`nonmet_table.tsv`, `nonmet_verdicts.tsv`, `lit_nonmet.tsv`).
- gp24/UL74A, UL33, UL22A (OG428) and IE1 (UL123) are spliced. They had been called as exon 2 alone.
- UL30A is a real ACG start (Gatherer 2011, PMID 22109557).
- The rest were shadow calls (a profile calling a neighbouring gene's locus), strain deletions, or
  copy-number variation.

**Splice references by exact reconstruction** (`exact_splice_refs.py`). Find the fewest GT..AG introns that
reproduce a depositor's .CDS. protein byte for byte, and keep the solution only if it is unique at that intron
count. Parsimony was essential: without it, repeats gave hundreds of equivalent paths. `.peg.` ids (RAST's own
calls) are never used.

The old splice_build pipeline had silently SKIPped UL123 ("no intron count reproduced a deposit"; the refiner
also choked on a 3-intron header). It never queued UL33 at all.

**Growing the references** (`grow_refs.py`). Genomes without a deposit get references by carrying the closest
reference's junctions through a blastn alignment. A candidate is accepted only with canonical sites, an ATG, a
stop, the length window, and at least 90% aa identity. Held-out control: 328 exact, 0 wrong.

The caller (get_splice_variant_features.pl) needs the 21-nt SD/SA windows to match a reference exactly, so one
SNP in a window drops the call; growing is what restores those genomes.

Reference counts: UL74A 98, UL33 117, OG428 78, UL123 106. The four PSSMs were parked in
`retired_splice_pssms/Cytomegalovirus`.

**OG027 retired.** A second "Glycoprotein UL22A" profile only ever called the human exon-2 fragment (217/217
non-Met in audit10). The grower's miss list keyed on the function string, so OG027's fragment hid 10 genomes
from it. Splice validation now keys on the splice caller's family_assignments tag.

**UL30A** has upstream_ext 0 and start_to_met 1. The profile was rebuilt with Thr in column 1: without it,
start_to_met gave MCRDARW (78 aa). It now emits MACRDARW (79 aa, the deposit), from ACG in every lineage. The
control rebuild of the original profile was byte-identical.

**copy_num** was removed from:
- 23 lineage-specific features;
- 13 strain-variable features (ULb' and US deletions confirmed by the deposits: 0 of ~150 missing gene-genome
  pairs are annotated by the depositor);
- pp65, RL1 and TRS1, which vary in copy number.

**Cutoffs.**
- UL10 100, RL13 120, TRS1 1250: these profiles were calling neighbouring loci.
- 71 Uncharacterized cutoffs were raised (`unc_sweep.py`). Each removes at least 95% of that feature's non-Met
  calls and keeps at least 95% of its Met-started in-window calls.

**Windows.** min_len lowered for UL139 (115), UL147A (62) and US2 (165).

**Result.**
- audit11: 286 good / 51 poor (from 0/337). Non-Met CDS 7,349 -> 1,488.
- audit12, with grown refs and UL30A: non-Met CDS 1,170.
- audit13 (shipped), with OG027 retired and 9 more UL22A refs: 286 good / 51 poor, non-Met CDS 1,160. Human
  genomes with no spliced call: UL74A 3, UL33 4, UL22A 4, IE1 8; all but one are Poor assemblies.
- Every called genome with a deposit reproduces it exactly: UL74A 60/60, UL33 66/66, OG428 48/48, UL123 61/61.
- The remaining poor genomes lack core genes (incomplete assemblies).

**Known limits.**
- UL74A in macaque-lineage CMVs is deposited unspliced (56 aa) and is not modelled.
- TRS1 loses its macaque-lineage calls at the 1250 cutoff.
- RL13 loses 21 weak macaque-lineage calls.
- UL51 and UL73 are a macaque-lineage recall gap (copy_num dropped).
- 28 Uncharacterized features have non-Met calls that no cutoff separates.
- GRH38 (macaque-lineage UL22A homologue): 8 of 28 calls are non-Met. One deposit supports an internal Met
  start 23 aa downstream. Open.

**The rest of the family.** The same check on 22 more non-Met features found further spliced genes:
- RTA and MTA (ORF50/ORF57) in Rhadino-, Perca- and Macavirus;
- Muromegalovirus R36, E73_5 and R118;
- Proboscivirus U12, U42, EE23 and E24B;
- Scutavirus ORF13;
- EBNA-LP, whose 2-nt first exon needs a literature-anchored reference.

It also found ATG start errors in Simplexvirus UL9, Varicellovirus UL56 and Scutavirus UL5. All of these are
proposed in DECISIONS_FOR_JIM.md and not yet done.

## 26. fix10c: splices and non-Met starts in ten more modules (10 Dec)

Jim: "double check the other 23 non-Mets", then "go for it". Work is in `~/lowvan_scratch/herpes/fix10c/`. The
installed JSON was patched (`patch10c.py`, backup `Viral_PSSM.json.pre_fix10c_20261210`), never regenerated.
Every changed feature carries `_fix10c_note`. Provisional choices are in DECISIONS_FOR_JIM.md under "fix10c".

**Fourteen spliced genes.** These had been called as exon 2 alone, which gave a non-Met start: Scutavirus
ORF13; Macavirus BoHV-6/OvHV-2 ORF50 and ORF57; Muromegalovirus R33 and R36; Percavirus ORF50 and ORF57;
Proboscivirus E24B, EE2, EE23, U12 and U42; Rhadinovirus ORF50 (RTA) and ORF57 (MTA).

- References were built by exact reconstruction from deposits (fix10b `exact_splice_refs.py`), then grown with
  a held-out control (`grow_one.sh`, `grow_summary.txt`).
- The Rhadinovirus refs were widened to every deposit annotated RTA/MTA: ORF50 42 exact refs (351 after
  growing) and ORF57 47 (372). Both controls were all exact (40/40, 45/45).
- Some of these genes are spliced in one lineage and not in another. Each gets a new `<K>_SPL` key
  (special:splice). The original PSSM key keeps `require_met_start 1`, so unspliced lineages still get a
  Met-started call and the exon-2 fragments are dropped. copy_num was removed from both keys.

**Seven features now require a Met start.** E73_5, R118 and E124A (Muromegalovirus); EBNA_LP
(Lymphocryptovirus); EE62A (Proboscivirus); MDV098 (Mardivirus); and OG139 (Varicellovirus). Their non-Met calls
were fragments with no supporting splice in any deposit. EBNA-LP is a multi-exon repeat gene that this pass
does not model; it is no longer called (8 non-Met calls before). copy_num was removed from all seven.

**UL9 (Simplexvirus) and UL5 (Scutavirus): profile starts.**
- UL9.1 carried 22 leading columns upstream of the true Met. Trimmed; Met-started calls went from 121 to 392.
- UL5.2 was rebuilt on the TeHV-3 protein (851 aa, MTTDNIKEF...). It now gives a Met start in 8/8 genomes. The
  control rebuild of UL5.1 was byte-identical.

**Parity defect (183 profiles).** The UL9 control rebuild did not match the installed profile, because the
installed alignment was stale. `parity.py` checks every herpes profile: the embedded master must equal the
ungapped first row of its alignment, and a rebuild must be byte-identical to the installed profile.
- 183 mismatches were found. All 183 were recovered from build-tree alignments (`fix_parity.py`,
  `parity_fix.tsv`) with byte-identical rebuilds. Stale alignments are parked in `parity_parked/`.
- The profiles were always correct. Only the shipped alignments were wrong.
- Bossavirus, Iltovirus and Roseolovirus are re-staged for their alignments only.
- Parity is now 0 mismatches in every module.

**audit14** (previous audit → audit14). No genome went from Good to Poor and no Met-started call was lost in
any module.

| Module | Good/Poor | Non-Met CDS | Spliced calls (exact vs deposit) |
|---|---|---|---|
| Scutavirus | 5/2 = | 34 → 23 | ORF13 5 (1/1) |
| Macavirus | 6/5 = | 41 → 24 | ORF50 9 (1/3), ORF57 7 (1/1) |
| Proboscivirus | 14/6 = | 131 → 74 | EE2 11 (3/5), EE23 10 (4/4), U12 15 (4/4), U42 15 (2/2), E24B 1 (1/1) |
| Muromegalovirus | 15/12 = | 417 → 340 | R33 16 (2/2), R36 8 (2/2) |
| Percavirus | 13/16 = | 52 → 9 | ORF50 26 (2/2), ORF57 28 (3/3) |
| Rhadinovirus | 62/41 → 63/40 | 598 → 444 | ORF50 73 (26/29), ORF57 81 (25/26) |
| Mardivirus | 112/30 = | 2,179 → 2,091 | |
| Lymphocryptovirus | 103/107 = | 2,626 → 2,614 | |
| Simplexvirus | 232/167 = | 14,547 → 14,274 | |
| Varicellovirus | 211/242 = | 2,391 → 2,377 | |

**Known limits.**
- Rhadinovirus ORF50 is no longer called in 24 genomes from 10 non-KSHV species. Those calls were non-Met
  exon-2 fragments, no reference reaches 90% aa identity, and the BoHV-4 deposits are unspliced.
- Macavirus ORF50 matches its deposit in only 1 of 3 cases. The OvHV-2 deposits disagree with each other at
  residues 17-20.
- Proboscivirus EE2 matches its deposit in only 3 of 5. One mismatch is the deposit dropped as the provisional
  choice; the other is unchecked.
- Mardivirus still has 2,091 non-Met CDS on other features, and Simplexvirus 14,274, mostly Uncharacterized.
  These are left for a later pass.

**Measured limits on the pages.** After shipping, the coverage-audit pages for Rhadinovirus, Macavirus,
Proboscivirus, Mardivirus and Simplexvirus gained the measured limits above. Rhadinovirus's stale "20 of 20" held-out figure was
replaced. Of the remaining non-Met calls, 1,867 of 2,091 (Mardivirus) and 13,821 of 14,274 (Simplexvirus) are on
Uncharacterized features.
