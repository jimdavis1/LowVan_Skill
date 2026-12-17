# Smacoviridae LowVan build — notes

Build started 17 Dec 2026. Workdir `~/lowvan_scratch/smaco`, kit
`~/lowvan_runtime/kit-smaco`, runtime repo `~/lowvan_runtime/VA_smaco`.

## 1. Inputs

BV-BRC taxon **2169574** (`Smacoviridae`), fetched 17 Dec 2026.

| | |
|---|---|
| genome records in BV-BRC | 1,310 |
| dropped at intake as `sp.` (no assigned species) | 872 |
| **in scope** | **438** |
| protein features (in scope) | 664 |
| unique protein sequences (whole dump) | 1,277 |

The three `uniq.*` files arrived **misaligned** (1,268 / 1,266 mismatches) —
the failure `references/silent-failures.md` says happens on every taxon. All
three were rebuilt in `uniq.md5` order; originals kept in `pre_realign/`.
`check_dump.py` now PASSes.

### The `sp.` drop, and why it is this large

All 872 hits of the organism-name test also carry an `sp.` **species** label
(`Smacoviridae sp.` 843, `Porprismacovirus sp.` 17, `Huchismacovirus sp.` 7,
`Smacovirus sp.` 5). None has an assigned ICTV binomial, so the Tobaniviridae
exception — keep an `sp.` isolate that BV-BRC assigned to a real species —
reaches none of them. Every one is out of scope.

## 2. What the literature says

**Varsani & Krupovic, 2024 Smacoviridae family update.** Arch Virol 169:184.
PMID **39167240**. Open access PDF read in full.

- 12 genera, **143 species**; genomes **2297–3028 nt**, GC 40–55%.
- Encode "at least two proteins", the rolling-circle replication associated
  protein (**Rep**) and the capsid protein (**CP**).
- **"Felismacoviruses encode the Rep and CP in a unidirectional orientation,
  whereas in members of the other 11 genera, the two genes are in an ambisense
  orientation."** ← the module partition, see §3.
- Rep is more conserved than CP. Pairwise aa identity across representative
  smacovirids: **CP median 30.16%, min 13.92%; Rep median 33.6%, min 16.24%.**
  That is the family's identity null and no bin audit should be read without it.
- Species demarcation: 77% genome-wide pairwise identity.
- Host unknown; Díez-Villaseñor & Rodriguez-Valera (PMID **30655519**) argue
  from CRISPR spacers for methanogenic archaea (*Methanomassiliicoccus*).

Other verified PMIDs: founding family paper **29572596** (+ correction
**30054745**), 2021 update **34546431**, Ng et al. 2015 **27774288** (coined
"smacovirus"), human smacovirus 1 Rep crystal structure **38051309**,
Zambian NHP smacoviruses **30962460**.

## 3. Module partition — TWO modules

The one rule that matters most is genome organisation, and the 2024 update
states the split outright. Measured directly on the genomes as well (§6).

| module | organisation | genera |
|---|---|---|
| `Smacoviridae` | **ambisense**: Rep and CP on opposite strands | 11 genera |
| `Felismacovirus` | **unidirectional**: Rep and CP on the same strand | Felismacovirus |

BV-BRC's genus column is stale against ICTV 2024 (it knows 6 Felismacovirus
genomes; ICTV recognises 23 species), so genomes are assigned to a module by
**measured strand**, not by the genus label.

## 4. The deposited "spliced Rep" is a device, not a splice — no REP_SPLICED is built

Surveying the GenBank feature tables of all 1,310 records (`all.gb`) found 24
`join()` CDS features, of two kinds.

**(a) Two deposits annotate Rep as two exons** — KP233189/NC_026317
(*Porprismacovirus howas1*, `complement(join(1718..1879,1952..2485))`, 72 nt
intron) and ON623842 (*Porprismacovirus humas1* Amapa, PMID 35891454,
`complement(join(1814..1945,2030..2563))`, 84 nt intron). Both `gene="rep"`.

Splicing does remove a real in-frame **TAG**: the unspliced frame carries exactly
one internal stop, at codon 179 in both, and the spliced products carry none.
**That is not sufficient**, and five measurements say the intron was placed to
step over the stop rather than observed:

1. the junctions, read on the gene's own (minus) strand, are `TA`..`AA` and
   `TA`..`AG` — neither donor canonical;
2. both introns are an exact multiple of three (72, 84), which an intron has no
   reason to be and a frame-preserving excision does;
3. the excised block is conserved coding elsewhere — against an independent
   colinear Rep (`fig|2496634.5.peg.1`, 243 aa, 65-72% id) the **unspliced**
   product aligns with **3 gaps**, the **spliced** product with **27**;
4. each intron begins exactly at the stop codon (locus nt 535 = codon 179) and
   then runs to a different length in each genome;
5. the aligned column is an ordinary variable sense codon family-wide — G in 109
   genomes, C in 67, E in 38, K in 13, plus ten other residues. The relatives of
   these two carry `VAS[C]Y`; these carry `VAS[*]Y`.

**4 genomes of ~400 are affected** (`2170112.3`, `2170112.4`, `2170113.3`,
`2972855.3`) — two lineages ~93.5% identical, so one ancestral substitution
explains all of them. The three submitters handled it three ways: a 72 nt intron,
an 84 nt intron, and simply annotating the truncated 166 aa ORF that stops at
residue 178. That disagreement is itself evidence against a real junction.

Not a selenoprotein and not an edit either: selenocysteine is UGA, this codon is
**UAG** in both.

**Decision: no `REP_SPLICED` feature.** These 4 genomes are called by the ordinary
`REP` profiles, scan to the stop, and emit ~178 aa - below `REP` `min_len` 187, so
they are flagged short rather than silently mis-called. Parked for Jim in
`DECISIONS_FOR_JIM.md` §1, with the evidence that would reverse it (a readthrough
observation, which would call for a `transl_except` Rep, never for this splice).

**(b) Origin-crossing CDS — not splicing, wrapping.** GQ351273-GQ351277,
NC_039069, JQ023166/NC_017916, KX838317 all carry `join(<near end>..<L>,1..n)`
features. These are circular genomes cut at an arbitrary point. Handled by
`replicon_geometry: circular` (see `WRAPPING.md`), not by a splice feature.

## 5. What Smacoviridae does NOT have

Surveyed across all 1,310 GenBank records:

| | count | conclusion |
|---|---|---|
| `mat_peptide` | **0** | no cleavage products are annotated anywhere in the family |
| `ribosomal_slippage` | **0** | no programmed frameshift |
| `/exception` (RNA editing) | **0** | no transcript editing |
| selenocysteine / `Sec` | **0** | no selenoprotein |
| `transl_except` | 12 | all `aa:Met` start-codon declarations, not Sec |

Rep and CP are not polyprotein precursors; neither is described as cleaved in
any of the 48 PubMed records for this family.

**Signal peptide: measured, not assumed.** SignalP 6.0 (`--mode fast`,
`--organism other`) was run on all **210** capsid sequences of both modules.
**209 are `OTHER`.** One is called `SP` — `fig|702718.6.peg.4` at
P(SP) = 0.635 against P(OTHER) = 0.354, CS 46-47 at Pr 0.58. A single borderline
call in 210, with more than a third of the probability mass on no-signal, is
noise rather than a finding, and smacovirus capsid is a nucleocapsid that is
never secreted. **No signal-peptide or cleavage feature is built.** Raw output:
`signalp/out/prediction_results.txt`.

The spliced Rep was also tested and rejected on measurement, not assumption -
see §4.

## 6. Rep contigs and routing

The budget script reported **40.5%** at 25 references and a `TABLE` verdict.
That is the mmseqs clustering proxy, not routing — the failure already recorded
in `lowvan-rep-contig-budget` for Anelloviridae. Rejecting it was right, but the
first replacement measurement was wrong in three ways, each of which inflated
the result. All three were found by running the annotator and reading what it
actually did.

**(a) The threshold has to be the annotator's.** `annotate_by_viral_pssm.pl`
rejects a genome outright with `No matching reference contigs with bit score
greater than 150`. Coverage measured at a 60-bit floor said 100%; at the real
**>150** it is 95.7% for the same 25 references. 43 of 120 panel genomes were
refused annotation before this was fixed.

**(b) The routing input was incomplete.** `rt/all_genomes.fna` held 398 of the
438 in-scope genomes, and only 2 of the 22 in taxon 1699316 — so the genomes
that fail routing were the very ones the measurement could not see. Self-scores
of 0 in the all-vs-all matrix are what exposed it.

**(c) 42 of 410 "genomes" are fragments.** The segment floor is 2,250 nt. The
whole 1699316 group is 837-860 nt, 2762494-2762499 are 735-816 nt, and
1249501.3/.4 are 398 nt. They cannot route, cannot be references, and must not
sit in the panel (`make_panel.py --min-len 2250`). Smacoviridae holds 368
complete genomes, not 410.

**And the installed set was not the measured one.** The 25 references actually
in `Rep-Contigs/` were the cluster-based set; 15 of 25 differed from the greedy
set the 96.5% figure was computed on. The measurement had never reached the
module.

**What ships.** References chosen to maximise genomes that route **to their own
module** at **>150 bits**, over the complete genomes of both modules:

| | Smacoviridae | Felismacovirus |
|---|---|---|
| references | 25 (the budget) | 3 |
| route correctly | — | — |
| **both modules: 381 of 396 = 96.2%, cross-module 0, unroutable 15** | | |

The 15 that cannot route are irreducible at this budget: `1574422.5`,
`1574422.8`, `1574422.9` and `2077298.3` score **0 bits against every other
genome in the family**. No reference set reaches them short of shipping each
one. The rest sit at 34-141 bits, below the annotator's 150.

**Cross-module routing was a real defect, and it was an assignment error.**
Before the fix, 13 of 145 panel genomes routed to the sister module. The cause
was `2530496.10`: the orientation survey never called it (47 of 438 genomes got
no call, because Rep or CP could not be located), so it fell through to
Smacoviridae by default, although all seven of its taxon-mates are
unidirectional *Felismacovirus*. It was then chosen as a Smacoviridae reference
and captured seven Felismacovirus genomes at up to 3.6x the score of their own
module's references. `2530496.10`, `2762496.3` and `2762497.3` were reassigned
on direct measurement (tblastn for Rep, circular ORF-calling for CP). Final
cross-module routing: **0**.

One genome is knowingly left misrouted: **`2213169.3`**, a unidirectional
*Felismacovirus* that is 1,276 bits similar to ambisense Smacoviridae genomes
and only 308 to its own module's references. Adding it as a reference fixes
itself and captures more Smacoviridae genomes than it rescues, so it is left.
This is the structural tension in the partition: routing follows phylogeny, the
module split follows genome organisation, and where a close relative pair
differs in organisation the two disagree.

**The acceleration is validated, not assumed.** Every panel genome was routed
against the full 104-reference repo first: **0 of 144 win on a reference outside
these two modules**. Restricting the repo to the 28 own references therefore
returns the same winner for every one, which is the condition
`make_module_repo.sh` documents and is the only thing that makes the restriction
safe. The restricted repo is `~/lowvan_runtime/VA_smaco_route`.

## 7. Features, and how the bit cutoffs were measured

### 7a. UNC3 was the capsid

The first build declared five uncharacterized features. `UNC3` fired on **89 of
106 panel genomes at up to 426 bits** — impossible for a feature built from two
sequences and declared lineage-specific. blastp against the CP collection
settles it: both members hit `fig|1843757.3.peg.1` over their **full length**,
at **61.8%** (427 bits) and **46.2%** (295 bits) identity. `UNC3` was capsid,
deposited as hypothetical and never binned with CP.

Both sequences were merged into `CP` (190 -> 192 members) as single-sequence
profiles, `UNC3` was retired, and `UNC4`/`UNC5` were renumbered to `UNC3`/`UNC4`
so the `gene_symbol` series stays contiguous. The retired bin is kept in
`retired/unc3/`.

The other four were checked the same way and are clean: no blastp hit to CP or
REP at E < 1e-3.

### 7b. The annotator's trace cannot show you a cutoff that is too high

`annotate_by_viral_pssm.pl` prints **0** for every profile scoring below the
feature's `bit_cutoff`. So the trace from a run can only ever show you scores
*above* the current cutoff, and the minimum it reports is an artefact of that
cutoff, not a measurement. The first REP distribution read `min 401.0` against a
cutoff of 400 — which says nothing at all.

`2213167.4` proved the cost: its Rep scores **357 bits** by direct rpstblastn,
and **its own Rep is in the collection at 100% identity**, yet the genome was
annotated with no features because the generated cutoff was 400.

**Method actually used:** set every `bit_cutoff` to 25, re-run the panel,
collect the max-per-genome score per feature, then set the cutoff from the
distribution. Repeat the run from the shipped configuration so the published
numbers come from what ships.

### 7c. The cutoffs, and what each is measured against

| module | feature | cutoff | basis |
|---|---|---|---|
| Smacoviridae | CP | 80 | lowest genuine call 162.9 over 102 genomes; half |
| Smacoviridae | REP | 75 | lowest genuine 145; half. The 35.8 outlier is `1574422.3`, which has no Rep among any of its 19 ORFs >= 100 aa |
| Smacoviridae | UNC1 | 178 | see 7d |
| Smacoviridae | UNC2 | 72 | lowest call 144.4 over 9 genomes (tight, 144-282); half |
| Smacoviridae | UNC3 | 100 | own-lineage 200-209 vs foreign max 36.2: set in the measured gap |
| Smacoviridae | UNC4 | 300 | own-lineage 624-816 vs foreign max 149.8: set in the measured gap |
| Felismacovirus | CP | 44 | lowest genuine 88.6, called on 25/25; half |
| Felismacovirus | REP | 181 | lowest genuine 362.5, called on 25/25; half |
| Felismacovirus | UNC1 | 175 | own-lineage 184.5-224.6 vs **foreign max 164.1**. Half-lowest (92) would sit BELOW the foreign maximum and make false calls, so the gap governs, not the halving rule |

The halving rule is a floor-setting heuristic, not a licence: where a measured
foreign score sits above half the lowest genuine call, the gap wins.

### 7d. A feature called on 0% of the panel can still be sound

`UNC1` is called on **0 of 105** routed Smacoviridae genomes. That is not a
broken profile. All four members come from taxon `1699316` (837-860 nt
fragments, excluded from the panel by `--min-len 2250`) and `1574422` (mostly
unroutable). Tested directly against the contributor genomes, the profiles fire
at **356-358 bits at 100% identity over 174-175 aa**, against a 29-bit
off-lineage maximum. The feature is real; its host genomes simply cannot reach
the panel or the router. Cutoff set at half the measured genuine call, 178.

### 7e. copy_num does not survive regeneration

`gen_module_json.py` carries `special`, `internal_stop`, `translate`,
`require_met_start`, `splice_id` and others forward, but **not `copy_num`** — a
bare regeneration drops it silently. `finalize.sh` exists so that regeneration,
`apply_copy_num.py --write` and installation always happen together.

`copy_num: 1` is set on **CP and REP in both modules** (100%, 97.1%, 100%,
100%). It is never set on an uncharacterized feature.
