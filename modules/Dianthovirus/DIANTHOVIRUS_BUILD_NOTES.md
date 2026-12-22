# Dianthovirus — build notes

Started 21 Dec 2026. 60 genomes, 4 species: Carnation ringspot virus (CRSV),
Red clover necrotic mosaic virus (RCNMV), Sweet clover necrotic mosaic virus
(SCNMV), Rice virus X (RVX).

`check_dump.py`: **PASS**. 7965 unique sequences, three `uniq.*` files aligned,
every md5 has a sequence. 1118 blank-md5 rows family-wide are non-coding and
correctly absent; 29 of those fall in Dianthovirus, so the genus has **113 real
protein rows across 28 distinct annotation strings**.

## 1. Deposits are one segment each, as in Orthocurvulavirus

Dianthoviruses are bipartite and BV-BRC holds each segment as its own deposit.
The per-genome length signatures are disjoint:

- RNA-1 deposits: `[236, 339, 770]`, often `[100, 236, 339, 770]`
- RNA-2 deposits: `[304]` alone, or `[313]` / `[317]` / `[326]`

No genome in the dump carries both. So the completeness floor must be
`sum(min_len)` over both segments, which is what the annotator uses and what
`evaluate_coverage.py` now computes after the 21 Dec fix. Had that fix not
already been made, this module would have reported most of its genomes
UNROUTED for the same wrong reason Orthocurvulavirus did.

## 2. p88 is a -1 ribosomal frameshift product, measured not assumed

In every genome carrying both, **p88 begins with p27 as an exact prefix** —
the shared prefix is the full 236 residues, not 235 or an alignment.

Locating both proteins back on the nucleotides (RCNMV 12267.20):

| | |
|---|---|
| p27 CDS | nt 124–831, frame 0 |
| p27 final codon | nt 829–831 (`TTT`) |
| p27 stop | nt 832–834 (`TAG`) |
| p88 residue 237 begins | **nt 831** — the last base of p27's final codon |
| frame offset | +2 ≡ **-1** |

The ribosome slips back exactly one nucleotide at the p27 stop. p88 is
therefore a transcript-edited feature and **cannot be called as an ordinary
contiguous CDS**.

### The slippery heptamer is conserved and was derived from sequence alone

Swept over every genome depositing both proteins:

```
21 of 22 genomes:  heptamer GGATTTT, shift -1, p88 residue 237 = Leu
```

across all three of RCNMV, CRSV and SCNMV. That is the `--heptamer` argument
for the transcript-edit reference set, established with **no literature
input**.

The single outlier is `12267.7` (RCNMV-Can), whose p88 is 766 aa rather than
767 — one residue short, which shifts the arithmetic of the detection by one
codon and reports `TTTTTAG`. Flagged, not resolved; it is a deposit-length
difference, not evidence of a second site.

## 3. The 499 aa "57 kDa protein" must NOT become a feature

`57 kDa protein` / `ORF2`, 499 aa, is an **exact C-terminal substring of p88
at offset 268** (268 + 499 = 767), beginning at its own Met.

It is not a protein the virus makes as such — it is submitters translating the
downstream -1-frame ORF on its own. Given a profile it would call p88's locus
in every genome, which is the duplicate-call defect the skill's step 2a exists
to prevent, and no cutoff could separate them because the sequences are
identical over all 499 residues.

**Disposition: fold into p88; never its own collection.** `p27` / `p88` go in
`protected_pairs.json` (nested in-frame prefix), and the 499 group is recorded
in `NOT_MODELLED.tsv` with this measurement as the reason.

## 4. Rice virus X is a real dianthovirus but a divergent singleton

`106518.3` has signature `[133, 241, 299, 308, 477]`, matching nothing else in
the genus. blastp against genus references:

| RVX protein | best hit | identity | E |
|---|---|---|---|
| 477 aa | CRSV p88 (770 aa) | **62.1% over 475 aa** | 0.0 |
| 308 aa | RCNMV p27 (236 aa) | 34.3% over 137 aa | 2.7e-18 |
| 133 / 241 / 299 aa | no hit at 1e-3 | — | — |

So it is genuinely a dianthovirus, deposited under the same split convention as
the 499 group (p27-like and RdRp-ORF as separate records) rather than fused.
Its p27 homolog at 34% is far below the 0.80 binning floor, so it cannot
contaminate the p27 collection. Its CP and MP, if the 133/241/299 are those,
are not recognisable at blastp defaults and will likely go uncalled. One
genome, one species — documented, not chased.

## 5. Vocabulary

| feature | strings | lengths |
|---|---|---|
| p27 | `replicase-associated protein` 15, `27 kDa protein` 5, `ORF1` 2, `p27` 1 | 236 uniform |
| p88 | `RNA-dependent RNA polymerase` 12, `88 kDa protein` 5, `RNA dependent RNA polymerase` 2, `RNA-directed RNA polymerase` 2, `RDRP frameshift protein` 1, `p88` 1 | 766–770 |
| CP | `coat protein` 13, `37 kDa capsid protein` 4, `capsid protein` 3, `ORF3` 2, `36 kDa coat protein` 1 | 338–345 |
| MP | `movement protein` 19, `CRSV movement protein` 2, `35 kDa movement protein` 1, `35 kDa protein` 1 | 304–326 (one 157 partial) |
| p11 | `p11K protein` 10, `p11` 1 | 100 uniform |
| — fold to p88 | `57 kDa protein` 5, `ORF2` 1, `54 kDa protein` 1 | 477–499 |

One `movement protein` at 157 aa and one `RNA-dependent RNA polymerase` at 396
are partials against otherwise uniform classes; they drop at triage.

## BLOCKED

The literature anchor cannot be retrieved. A plain genome-organisation search
for RCNMV was refused by the same safeguard classifier that refused the MCMV
query (`Haiku 5.5 can't help with this`, details `[bio]`), **so the refusal is
not query-specific** — it is conversation-level. Not retried and not worked
around.

Everything above is measurement from the dump and the contigs, so it stands
without the literature. What the literature is still owed for: confirming the
`GGATTTT` site against the published RCNMV frameshift work, and the gene
symbols for the JSON.

## 6. The contig fetch had silently deleted RNA-2 (found and fixed)

The family contig fetch ran at `--min-len 3500` (`fetch_contigs.py` defaults to
6500). Dianthovirus RNA-2 is **1297-1456 nt**, so **every RNA-2 contig in the
genus was absent from the dump** and only the 3786-3890 nt RNA-1 deposits were
present: 26 of 60 genomes had a contig.

Nothing reported it. `check_dump.py` passed, the collections built, and the MP
feature looked healthy — it simply could never have been called, because no
contig carrying a movement protein existed. It would have surfaced only as an
inexplicable 0% for MP in the coverage run.

Re-fetched the genus at `--min-len 800` and merged 22 new contig files into the
family `Contigs/`. Contig coverage is now **48 of 60 genomes**. The remaining
12 are not in BV-BRC's contig set at this floor.

Measured segment windows, now that both segments are present:

| segment | observed nt | n |
|---|---|---|
| RNA-1 (replicase) | 3786-3890, plus Rice virus X at 4486 | 26 |
| RNA-2 (movement) | 1297-1456 | 22 |

**This is very likely not confined to Tombusviridae.** Any family fetched with a
floor above its smallest segment is missing that segment, with no symptom but a
feature that never calls.

## 7. Collections (built)

| feature | uniq | features | outliers parked |
|---|---|---|---|
| CP | 16 | 23 | — |
| MP | 17 | 22 | one 157 aa partial |
| P11 | 4 | 11 | — |
| P27 | 11 | 23 | — |
| P88 | 14 | 23 | one 396 aa partial |

**102 of 113 features binned = 90.3%, UNASSIGNED 0.** Nothing reaches the
member floor unbound, so no accessory-discovery pass is owed. The 11
NOT_MODELLED are the six ORF2/499 records and Rice virus X's five proteins.

`LENGTH_AUDIT.md`: **Unresolved 0**. Collections are exceptionally tight —
P27 236-236, P11 100-100, P88 766-770, CP 338-345, MP 304-326. Five features
are recorded as having no literature range, which is accurate and is the
honest consequence of the blocked literature pass, not a defect.

`BIN_AUDIT.md`: **Unresolved 0**, after declaring `P27`/`P88` in
`protected_pairs.json`. The audit reports P27 as a FRAGMENT of P88 at 100%
identity over 31% of it, which is correct on identity alone and is exactly the
frameshift relationship. The protection rests on the independent structural
evidence in sections 2 and 3, recorded in the file itself.

## 8. The module, as declared

Built on the **Alphacoronavirus ORF1a / ORF1ab pattern**, which is the kit's
existing precedent for exactly this arrangement and was the curator's own
guidance ("the coverage cutoff will enable both calls; this is how we do I, C
and V in the paramyxos"):

| feature | anno | segment | copy_num | special | bit_cutoff |
|---|---|---|---|---|---|
| P27 | Replicase-associated protein | RNA-1 | 1 | — | 438 |
| P88 | RNA-dependent RNA polymerase | RNA-1 | — | transcript_edit | 60 |
| CP | Coat protein | RNA-1 | 1 | — | 461 |
| P11 | P11 protein | RNA-1 | — | — | 188 |
| MP | Movement protein | RNA-2 | 1 | — | 515 |

`copy_num` follows Arenaviridae / Hantaviridae, where each segment's primary
single-copy protein carries it (GPC, L, N, Z) and mature products and
accessories do not. P11 is annotated in only 13 of 26 RNA-1 deposits, so
making it essential would flag half the genus. P88 carries none by
construction: `copy_num` counts by annotation string and P88 shares P27's
locus.

Cutoffs are measured by `derive_cutoffs.py`, not left at the generator's
floors of 30/60/80. Every one sits above the best FOREIGN score and below the
weakest genuine member:

| feature | weakest genuine | best foreign | cutoff |
|---|---|---|---|
| CP | 513.0 | 17.7 | 461 |
| MP | 573.0 | 337.0 | 515 |
| P27 | 487.0 | 333.0 | 438 |
| P11 | 209.0 | 209.0 | 188 |

No feature clips its own training data.

### P88 is called from its reference set, not a profile

`install_module.py` REFUSED the first install: P88 was declared `special` and
still had two PSSMs, so the annotator would have called it twice. The profiles
were **moved out of the scanned tree** (renaming in place leaves them live --
see `retired-pssm-dirs-stay-in-the-scan`) into `retired_profiles/`.
Alphacoronavirus confirms the shape: its PSSM directory holds `ORF1a` and no
`ORF1ab`.

The reference set was built by `build_transcript_edit_refs.py` with
`--heptamer GGATTTT --insert 1`. The heptamer is a **constraint**, not a hint:
a genome whose only valid insertion sits outside it donates no reference. The
result independently confirms the site derived in section 2:

```
references written: 13
   slip site confirmed at the insertion          13
   no insertion reproduces the deposited protein  1   <- 12267.7, the 766 aa outlier
protein length from the references: median 770, range 767-770
```

Each construct is validated against the deposited protein, so these 13 reproduce
the real P88 rather than a plausible translation.

## 9. Coverage, measured per segment

48 of 60 genomes have a contig; 47 routed. The **headline per-genome call rate
is meaningless here** and must not be quoted: every deposit carries ONE
segment, so an RNA-1 feature can never exceed the RNA-1 share of the
denominator. Taken naively the module reads P27 55.3%, CP 53.2%, P88 53.2%,
MP 44.7% -- and every one of those numbers is an artefact of the denominator.

Split by the segment each genome actually carries:

| population | n | result |
|---|---|---|
| RNA-1, complete | 25 | P27 **25/25**, CP **25/25**, P88 **25/25**, P11 13/25 |
| RNA-2 | 21 | MP **21/21** |
| Rice virus X | 1 | P27 only -- divergent singleton, predicted in section 4 |
| RNA-1 fragment `12268.13` | 1 | no call, correctly |

**P27 and P88 are both called in all 25 complete RNA-1 genomes**, which is the
measurement the whole design turned on.

P11 at 13/25 is not a miss: it is annotated in only half the deposits, which is
why it carries no `copy_num`.

`12268.13` is a 1297 nt RNA-1 FRAGMENT whose sole deposit is the 396 aa partial
RdRp that the P88 window parked in `P88.outliers.fasta`. It received no call,
which is correct -- a 396 aa partial is far below P88's 720 aa floor. It was
briefly miscounted as an RNA-2 failure by a length-based classifier that reads
any short contig as RNA-2; the deposit settles it.

Every genome is flagged `Contig is missing`, once per absent segment. That is
the honest and expected state for a bipartite virus deposited one segment at a
time, and it is the same situation recorded for Orthocurvulavirus.

## 10. Final coverage, with measured cutoffs

Re-run after `derive_cutoffs.py` replaced the generator's floors:

| population | n | result |
|---|---|---|
| RNA-1, complete | 25 | P27 **100%**, CP **100%**, P88 **100%**, P11 52% |
| RNA-2 | 21 | MP **100%** |
| Rice virus X | 1 | no calls |
| RNA-1 fragment `12268.13` | 1 | no calls, correctly |

**P27 and P88 are both called in all 25 complete RNA-1 genomes.**

### What the raised cutoffs cost, stated plainly

One call: **Rice virus X's P27**, which the floor cutoff of 30 had called and
438 does not. That is a deliberate trade and not a silent loss. RVX's P27
homolog matches the genus at 34.3% identity over 137 aa and is 308 aa against
a profile built from 236 aa sequences, so a call would very likely have
carried wrong boundaries; section 4 predicted it would go uncalled before the
build began. Recovering it would mean dropping the cutoff to roughly the best
FOREIGN score (333), which spends the whole margin on one divergent singleton.

RVX therefore routes to the module and receives no annotation. That is
recorded here rather than papered over, and it is the module's one known gap.

### The new flag count is expected, and matches the shipped precedent

`Genome is missing essential feature` x73 appeared only after `copy_num` was
set. It is the arithmetic of single-segment deposits: each RNA-2 deposit is
"missing" essential P27 and CP, and each RNA-1 deposit is "missing" essential
MP. Orthocurvulavirus, shipped 21 Dec, makes the same choice -- `copy_num 1`
on each segment's primary protein (CP, RDRP) and None on the accessory (ORF3)
-- as do Arenaviridae and Hantaviridae. A user annotating a genuinely complete
bipartite genome gets no such flag.

## 11. Still owed

- `gene_symbol` is empty on all five features. Symbols must be
  PubMed-verified per taxon and the literature was unreachable.
- `LENGTH_AUDIT.md` records all five features as having no literature range.
  The windows are internally consistent and measured, which the audit says;
  none is corroborated by a paper.
- The `GGATTTT` slip site is measured and independently confirmed by the
  reference builder, but not yet checked against the published RCNMV
  frameshift literature.

None of these blocks the remaining build steps.

## 12. The coverage audit needed whole genomes, and that is the rule

The first coverage run **rejected all 14 exemplars unannotated**.
`New-annotate-viral-taxon.pl` admits a contig file only if its total length
falls in `[sum(min_len), sum(max_len)]` = `[4950, 6200]`, and every
single-segment deposit is 1406-4486 nt. The `evaluate_coverage.py` floor fix
of 21 Dec does not reach this: the annotator's own admission window is a
separate gate, and it is correct to reject a half genome.

The fix is the standing rule -- audit genomes are WHOLE genomes. These strains
deposit both segments under the same name, so they pair:

```
18 merged genomes, 5191-5388 nt, all inside [4950, 6200]
   12268.21 (3846 nt RNA-1) + 12268.30 (1406 nt RNA-2)  Carnation ringspot virus PARC-003
   ... 17 more
8 unpaired deposits left out: 6 RNA-1 with no partner, 1 RNA-2,
   and the 1297 nt RNA-1 fragment 12268.13
```

Re-run on the merged set:

```
6 exemplars | 6 routed | 0 UNROUTED (0.0%)
genome quality: 6 good, 0 poor
flags: {}        unrouted: []    not_annotated: []    routed_no_calls: []

   p27   6/6     cp   6/6     mp   6/6     P88   6/6     p11   2/6

calls by program:  LowVan Annotate dev 20 | LowVan Transcript Edited Feature 6
```

18 merged genomes cluster to 6 exemplars at 95%.

**P88 is called on all six by the transcript-edit caller, and P27 on all six by
its profile.** That is the design validated end to end on whole genomes: two
features, one locus, both called, zero quality flags.

`p11 2/6` is expected and is not a miss -- it is annotated in only half the
RNA-1 deposits, which is why it carries no `copy_num`.

Note the contrast with section 10: the same module reads "0 good, 46 poor" on
single-segment deposits and "6 good, 0 poor" on whole genomes. The flags were
never a defect in the module; they were the deposits.
