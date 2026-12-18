# Genomoviridae LowVan build — notes

Build started 18 Dec 2026. Workdir `~/lowvan_scratch/genomo`, kit
`~/lowvan_runtime/kit-genomo` (clone of jimdavis1/LowVan_Skill at `95167284`),
runtime repo `~/lowvan_runtime/VA_genomo`.

## 1. Inputs

BV-BRC taxon **1910928** (`Genomoviridae`), fetched 18 Dec 2026.

| | |
|---|---|
| genome records in BV-BRC | 2,207 |
| dropped at intake as `sp.` (no assigned species) | 984 |
| **in scope** | **1,223** |
| in-scope near-complete (>= 1800 nt) | 1,077 |
| protein features (in scope) | 1,926 |
| unique protein sequences (whole dump) | 2,385 |

The three `uniq.*` files arrived **misaligned** (2,372 / 2,370 mismatches) — the
failure `references/silent-failures.md` says happens on every taxon. All three
were rebuilt in `uniq.md5` order; originals kept in `pre_realign/`.
`check_dump.py` now PASSes.

### The `sp.` drop

All 984 organism-name hits were tested against their BV-BRC **species** label,
per the Tobaniviridae exception (keep an `sp.` isolate that BV-BRC has assigned
to a real ICTV binomial). **Zero** qualified: every one carries an `sp.` species
label too (`Genomoviridae sp.` 943, `Gemycircularvirus sp.` 19,
`Gemykibivirus sp.` 4, and singletons). All 984 are out of scope.

### Genome length

In-scope records: min 231, p5 1,028, p25 2,142, **median 2,192**, p75 2,222,
p95 2,288, max 2,826 nt. 146 records fall below 1,800 nt (partial submissions).
One contig per genome; the family is **monopartite**.

### In-scope genus

| genus | genomes |
|---|---|
| Gemycircularvirus | 534 |
| (blank in BV-BRC) | 296 |
| Gemykibivirus | 198 |
| Gemykolovirus | 61 |
| Gemygorvirus | 34 |
| Gemykrogvirus | 33 |
| Gemyduguivirus | 32 |
| Gemykroznavirus | 21 |
| Gemytripvirus | 6 |
| Gemytondvirus | 5 |
| Gemyvongvirus | 3 |

296 in-scope genomes carry no genus in BV-BRC — named viruses with assigned
species (`Botrytis cinerea ssDNA virus 1` 66, `finch CRESS-DNA virus` 27, …).
BV-BRC's genus column is stale against ICTV, so **nothing in this build is
partitioned on the genus label**.

## 2. Genome organisation — measured, not assumed

Measured on BV-BRC feature coordinates for every in-scope genome carrying both
a Rep-keyed and a CP-keyed CDS:

| organisation | genomes |
|---|---|
| **ambisense** (Rep and CP on opposite strands) | **903** |
| unidirectional (same strand) | 3 |
| missing one of the two genes | 272 |

The family is ambisense essentially throughout. Unlike Smacoviridae — where the
2024 update splits Felismacovirus out on exactly this criterion — Genomoviridae
offers no organisational split. **One module** on the one rule that matters, and
the rep-contig budget (§3) does not force a split either.

## 3. Rep-contig budget — the mmseqs proxy is wrong here by 52 points

`repcontig_budget.py` clusters genomes with mmseqs at 70% nucleotide identity
and reports coverage of the largest clusters. On this family it says:

| partition | clusters | coverage at 25 refs | verdict |
|---|---|---|---|
| whole family, one module | 375 / 1,077 genomes | **30.6%** | TABLE |
| Gemycircularvirus alone | | 37.0% | TABLE |
| Gemykibivirus alone | | 72.7% | MARGINAL |
| Gemykolovirus / Gemygorvirus / Gemykrogvirus / Gemyduguivirus / Gemykroznavirus | | 100% each | SHIP |

That would table the family. **It is not what routing does.** Routing is one
`blastn` per reference per genome at the annotator's own settings —
`-evalue 0.5 -reward 2 -penalty -3 -word_size 11 -soft_masking false`, accepted
at `-mcb 150` — which is far more sensitive than a 70%-identity mmseqs cluster.

Measured directly: the **25 references the module ships** — the set
`build_rep_contigs.py` produced — blastn'd against all 1,077 near-complete
in-scope genomes.

| `min_contig_bit` | genomes routed | |
|---|---|---|
| **150 (the annotator's default)** | **874 / 1,077** | **81.2%** |
| 125 | 927 / 1,077 | 86.1% |
| 100 | 994 / 1,077 | 92.3% |
| 75 | 1,031 / 1,077 | 95.7% |
| 50 | 1,059 / 1,077 | 98.3% |

Every genome has *some* blastn hit to the 25 references; none is unreachable.
**81.2% at the project budget of 25 clears the 80% ship line**, so the family
ships as one module and the mmseqs figure is recorded as a proxy artefact, not
a result.

An earlier version of this table read 82.7%, from a set of 25 I had picked
greedily to maximise routed genomes over these same 1,077. That is an in-sample
number: a set chosen by a measurement cannot lose on the genomes it was chosen
from. Run on the 166-genome panel, which holds out every genome either set was
built from, the two sets are **identical at every threshold** — 120/166 at
-mcb 150 for both, and not one genome routed by one and not the other. The
clustering set is shipped; the greedy set bought nothing. (`compare_ref_sets.py`.)

The panel's own figure is **72.3%** at -mcb 150, lower than 81.2% because the
panel deliberately excludes the 862 genomes that contributed a splice reference
— the well-sampled ones — so it is enriched for the divergent tail. It is a
floor, not an estimate. 81.2% is the module's routing coverage. (Memory: `measure-with-the-annotators-own-blast`,
`repcontig-coverage-is-a-cluster-statistic`.)

## 4. What the family encodes, and what it does not

Surveyed across **all 2,206 GenBank flatfiles** (`all.gb`, fetched from NCBI by
accession 18 Dec 2026), and across the BV-BRC feature table.

### 4a. The Rep intron is real, and it is the family's defining feature

**1,281 CDS deposits carry an internal `join()`** — 1,229 on the minus strand,
52 on the plus — and every one of them is the replication-associated protein.

| measurement | result |
|---|---|
| deposits with an internal intron | **1,281** |
| donor..acceptor read on the gene's own strand | **1,161 GT..AG (90.6%)**; the remaining 120 are scattered one-offs, no second motif |
| intron length | min 23, p5 103, **median 149**, p95 256, max 531 nt |
| intron length mod 3 | **452 / 388 / 441** — uniform |
| spliced Rep product | n=1,476, min 186, p5 296, **median 326**, p95 345, max 380 aa |

The mod-3 result is the one that settles it against the Smacoviridae finding
(`SMACOVIRIDAE_BUILD_NOTES.md` §4): there, two deposits annotated a "spliced
Rep" whose introns were exact multiples of three with non-canonical junctions,
placed to step over a stop codon — a submitter's device, and no feature was
built. Here the intron length is uniform mod 3, the junctions are canonical in
9 deposits of 10, and 1,281 independent submissions agree. **This is a real
intron and `REP` is built as `special: splice`.**

### 4b. The unspliced ORF is deposited under its own name

466 Rep-keyed deposits are **collinear**, and 182 of them are named `RepA`
(plus `repA` 4, `replication-associated protein A` 4,
`replication-associated protein B` 6, `Rep1` 13, `Rep2` 12). Collinear Rep
lengths: min 77, p5 103, median 237, p95 357 aa. This is the geminivirus-style
arrangement — the unspliced transcript yields a shorter product, the spliced one
the full Rep. Whether `REPA` ships as its own feature is settled in §6 against
the literature and a per-species length audit, not on the deposited name.

### 4c. Everything else the family does NOT have

Searched in all 2,206 GenBank records:

| searched for | hits | conclusion |
|---|---|---|
| `mat_peptide` | **0** | no cleaved mature peptides anywhere in the family |
| `sig_peptide` | **0** | no signal peptides |
| `/ribosomal_slippage` | **0** | no frameshifting |
| `/exception=` | **0** | — |
| "RNA edit" | **0** | no transcript editing |
| selenocysteine / `Sec)` | **0** | no selenoproteins |
| "ribosomal frameshift" in any field | **0** | — |
| `/transl_except` | 4 | all `aa:TERM` — a partial stop-codon convention on two genomes, not a substitution edit |

So of the five classes asked for, **Genomoviridae has exactly one**: splice
variants. There is nothing to cleave (no polyprotein — Rep and CP are separate
genes with their own initiators), nothing edited, and no UGA-Sec. These are
negatives from a search of the whole family's records, recorded as such rather
than assumed; they are restated in the coverage audit's §07.

### 4d. Origin-crossing CDS — wrapping, not splicing

3 CDS deposits carry `join(<near end>..L, 1..n)`: a circular genome cut at an
arbitrary point. Handled by `replicon_geometry: circular` on the segment block
(see `WRAPPING.md` §1), which doubles the contig before search and folds the
coordinates back afterwards. Not a splice feature, and not `wrap: 1` either —
that flag is for a *linear* genome whose transcript crosses its own terminal
repeats.

## 5. Annotation-string histogram (in-scope, 1,926 features)

```
 702  capsid protein                     88  RepA
 467  replication-associated protein     78  Replication-associated protein
 219  replication associated protein     63  capsid
  43  hypothetical protein               39  Rep protein
  28  Cap                                27  coat protein
  27  Rep                                23  Cap protein
  21  putative capsid protein            18  putative ORF3 protein
   9  spliced replication-associated protein
   8  putative coat protein               8  rep
   7  Rep2                                6  spliced replication associated protein
   5  Rep1                                3  replication-associated protein B
   2  putative V3/V2/protein/replication-associated protein, repA, CP, REP, rep protein
   1  replication-associated protein A / replication initiation associated protein 1,2 /
      DNA replication protein / putative C2 protein / putative replication initiation
      protein / replication-related protein
```

15 deposits say **"spliced replication-associated protein"** outright.

Accessory candidates to resolve in the discovery pass: `hypothetical protein`
(91 CDS), `putative ORF3 protein` (45), `putative V2/V3/C2 protein` (10).

## 6. Module scope — 1,151 genomes

`module_scope.py` applies two exclusions and rebuilds the dump from them.

| | records |
|---|---|
| BV-BRC records in taxon 1910928 | 2,207 |
| dropped: `sp.`, no assigned species | 984 |
| dropped: the two MULTIPARTITE lineages | 72 |
| **module scope** | **1,151** |
| protein features | 1,847 |
| unique protein sequences | 1,361 |

The multipartite exclusion is new in this build and is explained in
`DECISIONS_FOR_JIM.md` **D1**: *Gemytripvirus fugra1* (6 records, median 1,316 nt,
tripartite, PMID 32284975) and *Botrytis cinerea ssDNA virus 1* (66 records,
median 1,629 nt, tetra-segmented, PMID 38114992). A module's `segments` block
declares one ~2.2 kb circular replicon and that declaration is the gate deciding
whether a contig is doubled; a 1.3 kb segment falls below it. Both lineages were
found by their deposit shape (>= 3 records, median length well under the
monopartite floor, one CDS per record) and the literature names both.

Two other species with short records are **not** multipartite and were kept:
`Gemycircularvirus environmental sample` (44 records, median 334 nt) and
`Cattle plasma-associated gemycircularvirus` (4 at 295 nt) are genotyping
fragments of a monopartite genome, which the ordinary length floor handles.

## 7. The three features, and how Rep was split

The deposits use ONE string for the replication-associated protein whether or
not the submitter modelled the intron, so no name rule can separate the spliced
product from the unspliced ORF — and mixing them is permanent, because they are
~100% identical over the whole of RepA. `assign_rep_forms.py` therefore runs
before any profile exists and assigns every Rep-keyed sequence from the
deposits' own coordinates:

| | rule | unique seqs |
|---|---|---|
| `REP` | deposited as a `join()` and never collinear — the submitter modelled the intron | **607** |
| `REP` | collinear, but the alignment reaches a spliced Rep's C-terminus | (included above) |
| `REPA` | collinear, aligned at a spliced Rep's N-terminus | **97** |
| discarded | collinear, aligned at a spliced Rep's C-terminus (exon-2 only) or internally | 44 |

The C-terminal test is asked of the **subject**, and that is the whole point of
it: Rep's SF3 helicase domain lies downstream of the intron, the intron is not a
multiple of three in 89% of records, so in the unspliced transcript that
sequence is read in a shifted frame. **RepA cannot encode Rep's C-terminus.** A
collinear deposit whose alignment reaches it is that genome's own intron-less
Rep — which is real: SsHADV-1's Rep has no intron (PMID 20404139, stated twice),
and neither does *Gemytondvirus*'s.

Getting that test wrong cost three iterations and each failure was visible only
in an audit, never as an error:

- resolving "deposited both ways" as spliced by fiat put a **204 aa** RepA into
  REP, where the length window then parked it in `REP.outliers` and it was lost
  from both features;
- `(sl - se) <= 10` as the C-terminal test, and then adding
  `(ql - qe) <= 0.10 * ql`, both misread a **384 aa** *Gemytondvirus* Rep that
  covers 96% of a 320 aa spliced relative and runs 56 residues further. The
  query's own extension says nothing about which form it is.

Fixed, the length audit goes to **Unresolved: 0** and the three collections land
on the independently-measured RefSeq distributions:

| feature | n | min | median | max | RefSeq (n) | reference |
|---|---|---|---|---|---|---|
| `CP` | 573 | 231 | **308** | 432 | 231–432, median **308** (246) | PMID 34132570 |
| `REP` | 607 | 186 | **326** | 384 | 223–395, median **327** (227) | PMID 34132570 |
| `REPA` | 97 | 164 | **217** | 304 | 192–377, median **218.5** (48) | PMID 30635078 |

Three medians agreeing with an independent measurement to within 1 aa is the
check that the structural split is right; nothing in this build was tuned to
them.

### Two window corrections, both caught by reading the outliers file

- **`REP` 250→180.** The first window parked 10 sequences at 186–249 aa as
  "exon-1 length". All ten are deposited `join()`s on **full-length** genomes
  (1,957–2,413 nt) and **six independently clear every gate of the reference
  builder**, reproducing their own deposited translation byte for byte. They are
  genuine short spliced Reps in divergent lineages.
- **`REPA` 290→400.** The literature is explicit that the unspliced ORF is not
  reliably the shorter product (PMIDs 33975945, 38114992). Separation is
  structural; the window only bounds.

### The accessory pool was the U-number trap, not new proteins

Every one of the 11 sequences the discovery pass had split into `PUTATIVEA` /
`PUTATIVEB` — deposited as `putative ORF3 protein`, `putative V2/V3/C2 protein`
— aligns at the **N-terminus** of a REP or REPA member, query start 1–18 against
subject start 1–18, at 32–98% identity. They are RepA under a position label.
The gate applied is positional, not an identity threshold: the family's own
species demarcation is 78% genome-wide (PMID 28458911), so identity decides
nothing here.

After the multipartite exclusion and that merge, the module declares exactly
**three** features and no `UNC` bin at all.

| | |
|---|---|
| `audit_collection_lengths.py` | **Unresolved: 0** |
| `audit_bins.py` | **Unresolved: 0**, protected pair REP/REPA |
| binned | 1,741 of 1,847 features = **94.3%** |

## 8. The REP splice reference set — built from 946 deposited junctions

`splice/build_rep_refs.py`. The usual path projects a few literature junctions
onto a genus by tblastn; this family does not need that. Each accepted deposit
becomes one reference in gene orientation starting at its own start codon, with
SD/SA windows of ±5 nt, and must clear five gates — canonical GT..AG on the
gene's strand, Met start, no internal stop, no ambiguous base, and **the spliced
product must reproduce the deposited `/translation` byte for byte.**

| | |
|---|---|
| accepted as deposited | **849** |
| rescued by `splice/refine_rejects.py` after a ±1–2 nt shift | **13** |
| **references installed** | **862** (one per genome) |
| could not be reproduced by any GT..AG within ±12 nt | 84 |
| rejected: no Met start / ambiguous base | 9 |

The 13 rescues all took **symmetric** shifts — (+1,+1) ×7, (−1,−1) ×3,
(+2,+2) ×2, (−2,−2) ×1 — i.e. a coordinate-convention off-by-one, not a
different intron. The 84 that no shift reproduces are left out (`DECISIONS_FOR_JIM.md`
D3).

Product 186–374 aa, median 326. Intron 23–504 nt, median 150.

**What gate 5 does and does not prove.** Every one of the 849 passed it, which
is expected — the submitter computed that translation from that join — so what
it validates is this builder's coordinate arithmetic, not the junction
independently. The independent test is the hold-out, in §11.

## 9. Profiles

`-mi 0.8`, the documented floor, **never lowered**. The family is far more
divergent than that floor, which is a property of the family and not a tuning
problem: the CP is family-private (PMID 27343045 — no recognisable similarity to
any other virus group) and the species demarcation is 78% genome-wide.

| feature | main pass | leftover pass (floor 2) | single-sequence | total |
|---|---|---|---|---|
| `CP` | 8 profiles / 60 seqs | 83 / 200 | 313 | **404** |
| `REPA` | 1 / 6 | 14 / 35 | 56 | **71** |
| `REP` | `special: splice` — no profile; 862 nucleotide references | | | |

`single_seq_pssms.py` is adapted from the Smacoviridae script of 17 Dec 2026,
which met the same wall. A member alone in its cluster at 80% identity cannot be
reached by any clustering pass; its sequence is written twice so `psiblast
-in_msa` can form a profile, and the matrix is then its own. **Their bit cutoffs
must be measured from the annotator trace, never generated** — a
single-sequence profile scores its own sequence far above anything else.

Leaving that tail out would not be neutral: it is 55% of the CP collection, and
the leftovers are by construction the divergent population the profiles most
need to cover.

## 10. The `putative` pool — 21 sequences the kit's rescue could not earn

`install_module.py` reported four annotation strings at or above its floor of
five uncalled sequences:

| uncalled | string |
|---|---|
| 14 | `putative capsid protein` |
| 8 | `hypothetical protein` |
| 6 | `putative coat protein` |
| 6 | `putative ORF3 protein` |

Thirty-seven sequences in all. They are not a defect in the triage rules: the
CP rule matches `capsid` and `coat protein` perfectly well, but
`annotation_rules.PUTATIVE` fires first and routes every
putative/probable/possible/predicted string to UNASSIGNED **on purpose**, to be
earned by homology rather than taken at face value. `rescue_unassigned.py`
earns it at ≥80% identity over ≥60% of the query.

That bar is above this family's own between-species divergence. ICTV demarcates
genomovirid species at 78% genome-wide identity (PMID 28458911), and the capsid
has no recognisable similarity to any protein outside the family
(PMID 27343045), so there is no outgroup to calibrate against. The capsids sat
below the bar and stayed unplaced.

### The wrong-protein null, measured inside the taxon

Identity is the wrong quantity. The question is not how similar these are but
whether they could be anything else, so the control is a *wrong-protein*
search: 100 CP sequences against the whole REP collection, at `-evalue 10`.

```
261 HSPs. Exactly ONE at E < 1e-3:
    26.3% identity over 118 of 348 residues  (coverage 0.34)  E = 6.6e-04
```

A wrong-protein hit in this family cannot reach coverage 0.80 and cannot reach
E = 1e-30. So the adoption rule is written in those terms and does not mention
identity at all:

> Adopt into feature F when the best hit over all three collections is a member
> of F; there are **zero** hits at E < 1e-3 to any other collection (REP and
> REPA are a protected pair and count as one); alignment coverage ≥ 0.80 of the
> query; and E ≤ 1e-30.

Each of the last two clears the measured null on its own. Requiring both, plus
exclusivity, is deliberately redundant.

### Result

The partition is clean in a way identity alone would never have shown: **all 23
capsid/coat queries hit CP and only CP** — not one has a single hit at E < 1e-3
to REP or REPA — and all 6 `putative ORF3 protein` queries hit the Rep family
and never CP.

| | |
|---|---|
| adopted into `CP` | **20** (3 more were byte-identical to members the rescue had already adopted) |
| adopted into `REPA` | **1** |
| tabled | 18 |

The weakest adopted CP is 35.1% identity — meaningless on its own, decisive at
coverage 1.01 and E = 1.5e-36. The medians did not move: CP 308 aa before and
after, REPA 216 against 217. Twenty new members changed nothing about the
distribution, which is what an adoption of ordinary members should look like.

### What was tabled, and why

- **5 × `putative ORF3 protein`** (194–292 aa) and 7 bare `hypothetical
  protein`: Rep-family or no homology at all, at coverage 0.46–0.76. Short of
  the bar, so not adopted.
- **`fig|2004487.3.peg.3`** is the instructive one. Its best hit is a RepA at
  79.6% identity over coverage 0.84, E = 4.2e-88 — 75 orders of magnitude
  stronger than anything it finds in REP. It still fails, because *every* one
  of its alignments begins at its own residue 12 and at subject residue 38–53.
  It does not share exon 1 with anything. A 79.6% orthologue hit would have
  adopted it; the structural question refused it, and the structural question
  is the right one.
- **`fig|1367218.3.peg.2`** (`putative V2 protein`, 118 aa) and
  **`fig|1367218.3.peg.5`** (`putative V3 protein`, 106 aa), at coverage
  0.13/0.16 and E ≈ 0.3 — noise, correctly refused.

### The protected pair does not take a bitscore answer

Run on best-hit, the rule put `fig|1708653.4.peg.3` — deposited as
`hypothetical protein`, 191 aa — into **REP**, because REP is the larger
collection and RepA shares its first exon. That is the same failure that put a
204 aa RepA into REP earlier in this build (§7), where the length window parked
it in `REP.outliers` and it was lost from both features.

Inside the pair the form is decided structurally, by the test §7 already
established: does the sequence carry the **spliced** Rep's C-terminus? It cannot
unless it is spliced, because the intron is not a multiple of three in 89% of
records, so the unspliced frame is shifted past the donor. Asked that way,
`fig|1708653.4.peg.3` aligns residue 1 to residue 1 with a 188 aa RepA member
(E = 2.8e-28, 0.97 of the subject) and reaches only 203 of 269 of a spliced Rep.
It is a RepA, and it ships as one.

The test is asked of **every** hit, not the top one. Its top REP hit begins at
subject residue 33 and would have said "not N-terminal"; the next hit down
aligns its residue 4 to that Rep's residue 7 and says the opposite. One clean
N-terminal alignment is evidence that the sequence shares exon 1; another hit's
offset is only that reference being partial.

Full record: `collections/Genomoviridae/PUTATIVE_ADOPTION.md`, written by
`adopt_putative.py`, with every adoption and every refusal and its reason.

### Collections after adoption

| feature | n | min | median | max |
|---|---|---|---|---|
| `CP` | 591 | 231 | 308 | 432 |
| `REP` | 607 | 186 | 326 | 384 |
| `REPA` | 98 | 164 | 216 | 304 |

Length audit **Unresolved: 0**.

## 11. The splice call, tested against the deposits

§8 built 862 references and noted the limit honestly: gate 5 passing on all of
them validates my coordinate arithmetic, not the junctions independently. The
independent test is a hold-out, and this is it.

The question that matters is not "does the caller fire" but **"does what it
emits reproduce the submitter's own `/translation`, byte for byte?"** That is
the one gate arithmetic cannot satisfy.

### Two populations, measured separately

The 166-genome panel excludes every genome that contributed a reference, so it
measures the caller where it has *no* reference for the genome in front of it.
A 25-genome control was drawn from the reference genomes themselves to measure
the other case.

| | control (own reference) | panel (no reference) |
|---|---|---|
| genomes with a deposited internal `join()` | 22 | 56 |
| **EXACT** | **17 — 77.3%** | 2 — 3.6% |
| MISMATCH | 1 — 4.5% | 9 — 17.9% |
| NOCALL | 4 — 18.2% | 44 — 78.6% |

The caller reproduces the deposit on three genomes in four when it has that
genome's reference, and almost never when it does not. That is
`de-novo-junctions-fail-on-divergent-genomes` restated for this family, and it
is why the references are carried rather than derived.

### The panel is a worst case by construction, and the mismatches are not errors

**Two measurements changed the reading of this, and both were my own bugs.**

The first run reported **0% EXACT, 78.6% MISMATCH**, with every mismatch about
100 aa short. `"Replication initiator protein Rep"` is a *prefix* of the RepA
annotation `"Replication initiator protein RepA (HUH endonuclease)"`, so a
substring test was comparing every **RepA** call against a spliced **Rep**
deposit — and RepA is about 100 aa shorter. Matching the whole string fixed it.

The second run still reported **0% EXACT**, now with the control at 18 of 18
MISMATCH and *every one off by exactly +1 aa*. The annotator emits the protein
with its terminal stop; GenBank's `/translation` omits it. A control that fails
uniformly by one residue is not a finding about the caller, it is a finding
about the comparison.

Which leaves the 9 real disagreements on held-out genomes. **Every one of them
is a call against a deposit whose junction is not canonical:**

| genome | deposited junction | canonical GT..AG? |
|---|---|---|
| 1634488.3 | CC..TA | no |
| 1985380.3 / .4 | AG..GA | no |
| 2016461.30 | GG..CG | no |
| 2293274.3 | TG..TA | no |
| 2584384.4 | TG..AG | no |
| 2584402.3 | AT..AG | no |
| 2584403.4 / .20 | AA..AG | no |

**Canonical deposits contradicted: 0 of 9.** These are the caller placing a
canonical GT..AG junction where the submitter annotated an unsupported one —
the opposite of a defect, and exactly the population `build_rep_refs.py`
refused (88 of 946 in-scope deposited joins are non-canonical, D3's 84).

So on held-out genomes the caller never overrode a credible deposit. Its
failure mode here is silence, not error.

### Where the silence comes from

Of 946 in-scope genomes with a deposited Rep `join()`, 862 have a reference and
~84 do not — the non-canonical ones. The panel was drawn from genomes *without*
references, so 56 of those ~84 landed in it. The panel's 78.6% NOCALL is
therefore almost entirely the deliberate refusal recorded in D3, measured back
at us, not a shortfall in reach.

### What splice_id costs

`get_splice_variant_features.pl` defaults to 95% identity and 95% query
coverage, sized for a short conserved reference. Measured as a leave-one-out
over 200 reference genomes (`scan_splice_thresholds.py`):

| | cov≥95 | cov≥80 | cov≥60 |
|---|---|---|---|
| **id≥95 (default)** | **72.5%** | 73.5% | 73.5% |
| id≥90 | 80.0% | 82.5% | 82.5% |
| id≥85 | 84.0% | 87.5% | 88.5% |
| id≥80 | 85.0% | 90.0% | 91.0% |

The default is a real ceiling: 27.5% of genomes are out of reach of any
reference but their own. Whether relaxing it is safe is a precision question,
not a coverage one, and it is tested in §12.

## 12. splice_id stays at the default, because relaxing it was measured

§11 shows the 95/95 default leaves 27.5% of genomes out of reach of any
reference but their own. The obvious move is to relax it, and the module
declares `splice_id`/`splice_cov` per feature precisely so a divergent family
can. So it was tried: the whole 166-genome panel re-annotated at
**splice_id 85, splice_cov 80**, and re-validated against the deposits.

| held-out panel, 56 genomes with a deposited `join()` | 95 / 95 | 85 / 80 |
|---|---|---|
| REP called (of routed genomes) | 19.7% | **31.6%** |
| **EXACT** | **2** | **2** |
| MISMATCH | 9 | **13** |
| NOCALL | 44 | 41 |
| called where there is no deposit to check | 11 | 22 |
| **canonical GT..AG deposits contradicted** | **0** | **1** |

Relaxing bought **not one additional correct call**. The call rate rose by 12
points, and every point of it was either a disagreement with a deposit or a
call on a genome with nothing to check it against. And it cost the clean record:
`fig|2582879.3` has a deposited **GT..AG** junction — a credible one — and at
85/80 the caller contradicts it. At 95/95 no canonical deposit is contradicted
at all.

A threshold that adds no correct answers and subtracts a correct one is not a
trade-off. **The module ships with no `splice_id`/`splice_cov` override**, at
the caller's 95/95 default, and the 27.5% is recorded as a known ceiling rather
than bought off with precision.

This is the measurement `scan_splice_thresholds.py` cannot make: it reports
what fraction of genomes a threshold can *reach*, which here would have argued
for 85. Reach is not accuracy. The deciding instrument was the deposited
`/translation`.

## 13. bit_cutoff, measured from the panel trace

383 of 492 profiles are single-sequence (§9), and a single-sequence profile
scores its own sequence far above anything else — so an inherited or
length-derived cutoff means nothing for it. `run_gto_eval.py` keeps the
annotator's stderr per genome, and that trace carries the winning profile and
its bitscore for every accepted locus, which the GTO does not.

`measure_cutoffs_panel.py` reads those traces. One wrinkle is specific to a
circular module: **the annotator doubles the contig, so every locus appears
twice at an identical score** before `fold_circular_features.pl` collapses it.
Counting both would make a three-call feature look like six and defeat the
"leave features with fewer than five panel calls alone" rule, so duplicate
(feature, score, strand) triples within a genome are collapsed.

| feature | declared | panel calls | genomes | in-window | lowest genuine | **shipped** |
|---|---|---|---|---|---|---|
| `CP` | 80 | 113 | 112 | 110 (97%) | 188.7 | **94** |
| `REP` | — | — | — | — | — | `special: splice`, no cutoff |
| `REPA` | 30 | 116 | 115 | 112 (97%) | 52.0 | **30** |

**CP 80 → 94.** Half the lowest genuine call, as the rule says. Nothing on the
panel is lost: the weakest real CP call scores 188.7, twice the new cutoff.

**REPA stays at 30.** The arithmetic gives 25, which would be a *lowering*.
SKILL.md frames the rule as "the generated `bit_cutoff` is a floor, not a
threshold — **raise** it from measured scores", and its worked example is a
false call that cleared a too-low cutoff. On a feature whose generated floor
already sits below everything genuine, taking half the lowest call only widens
the gap false calls arrive through. The rule is applied as
`max(declared, floor/2)`.

### What a cutoff cannot fix here

Both features are 97% in-window. The out-of-window calls are not low-scoring:

| feature | out-of-window calls | their scores |
|---|---|---|
| `CP` (window 217–457) | 3, at 199–216 aa | **360.1, 383.3, 386.3** |
| `REPA` (window 154–322) | 4, at 111–139 aa | **140.2, 154.5, 156.8, 213.4** |

Every one scores far above any cutoff either feature could carry, so no cutoff
removes them — raising CP's to 94 removes none of its three. This is the
`measure_cutoff_from_trace.py` lesson in miniature: a longer hit covers more of
the profile and therefore scores higher, so score and correct-length are not
correlated, and length noise has to be caught by the length window, which
`viral_genome_quality.pl` enforces. These are short calls on truncated
genomes, and they are flagged there, which is the right place.

## 14. Cross-feature QC: 51 flags, all the protected pair

`qc_cross_feature.py` reports 51 pairs where a REPA master is 90–100%
identical to a REP member and concludes one of the two annotations is wrong.
For this module it is not: RepA is the unspliced product of the same gene and
shares exon 1 with Rep by construction.

Two flagged pairs, each a RepA and a Rep from the same genome, are
byte-identical for **217** and **206** residues and then part company exactly
at the junction — the Rep continuing into the SF3 helicase with an intact
Walker A motif (`GKSRTGKT`, `GESRTGKT`, PMID 28458911), the RepA into the
shifted unspliced frame. All 51 flags are `REPA -> REP`; **none involves CP**,
which is the result that would have mattered.

Signed off in `collections/Genomoviridae/CROSS_FEATURE_SIGNOFF.md`, on the
alignment rather than on the protection.

## 15. Every CDS profile starts at Met — after one repair

`check_met_start.py` found one profile whose sequence does not begin with Met:
`CP/reclustered_alis/112`, from `fig|1542744.102.peg.1`, a 307 aa capsid
beginning `PPPNPEM…`.

Two independent homologues align their **residue 1 to this sequence's residue
7** — the Met — and nothing aligns to the six residues before it. The deposit's
CDS begins at **contig position 1**, which on a circular genome is where the
linear representation was cut, not where the gene starts. So the six residues
are an artefact of linearisation, and `PPPNPE` is not protein.

Trimmed to 301 aa at the Met, the alignment rewritten and the profile rebuilt.
`check_met_start.py` now reports *every CDS profile begins at its protein's
start* across all 492.

## 16. copy_num, and the tension with the nesting rule

`qc_duplicate_calls.py` on the panel: **no EXACT, no NESTED.** The one report is

```
SPLICED inside a PSSM feature -- overlapping genes, not a duplicate call
unless the two are the same protein:
  REP   91% of 23 calls inside REPA   6 different, 15 same frame
```

which is this module's architecture stated back: one locus, two readings. §14
shows they are not the same protein — they share exon 1 exactly and then
diverge, one into the SF3 helicase and one into the shifted unspliced frame.

`apply_copy_num.py --expected REPA:REP` (REPA is the **shorter** feature nested
in REP; passing the pair the other way round leaves REPA BLOCKED at 82.9%
standalone):

| feature | called | verdict |
|---|---|---|
| `REPA` | 98.3% | **copy_num 1** |
| `CP` | 95.7% | **copy_num 1** |
| `REP` | 19.7% | never — `special: splice` |

**The tension, recorded because it is a real one.** The project rule for a
nested pair is that `copy_num` goes to the major, characterized, larger
feature. Here that is REP — and REP is `special: splice`, which the tool
refuses `copy_num` for, correctly, because a spliced feature is emitted by
another program and a genomovirus whose Rep carries no intron has no spliced
Rep at all (SsHADV-1, PMID 20404139).

So the rule's preferred recipient cannot take it. The choice is between giving
it to REPA and giving it to nothing. REPA is called on 98.3% of routed genomes
precisely because its profiles recover **both** the unspliced RepA and the
collinear full-length Rep of intron-less genomes, so marking it essential
asserts "every genomovirus genome carries a Rep-family protein at this locus",
which is true. Leaving it unmarked would mean `viral_genome_quality.pl` never
checks that a genome has a Rep in any form — the worse error by far.

`copy_num 1` on `CP` is unambiguous: conserved, single-copy, not nested.

## 17. Contamination and cleavage

`audit_contamination.py`: 689 sequences against 109 cluster references across
2 features — **no cross-feature contamination above 50 bits**.

`check_cleaved_ends.py` is **not applicable and was not run**. It requires a
`--precursor` and its `--products`, and this family has neither: the GenBank
survey of all 2,206 records (§4) found **0** `mat_peptide` and **0**
`sig_peptide` features, and no feature in this module declares `cleave=`.
Recorded rather than skipped, so the absence is a finding and not an omission.
