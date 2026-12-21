# Curvulaviridae -> module `Orthocurvulavirus`

Built 21 Dec 2026. One family, one genus, one genome organisation, one module.

Literature anchor: **PMID 41406013** -- Shahi S, Hisano S, Sa'diyah W, Takaki Y,
Kondo H, Suzuki N. "Thorough characterization of a new curvulavirid from a
Japanese strain of *Cryphonectria nitschkei*." *J Gen Virol* 2025 Dec
17;106(12):002177. Verified against PubMed by `check_literature_gaps.py
--verify-pmids`. Its subject virus, CnCvV1, is **in this dump**, depositing
592 + 331 + 145 aa, which is exactly what the paper reports -- so the module's
organisation is anchored on a genome it can be checked against.

## 1. Intake

`check_dump.py`: **PASS**. 212 feature rows, 193 genome records, 153 unique
proteins, three `uniq.*` files line-aligned, every md5 has a sequence.

**Zero `sp.` records** -- unusually clean. 187 of 193 records carry the genus
`Orthocurvulavirus`, 6 are blank-genus but all are named viruses. Nothing was
dropped at intake on the `sp.` rule.

128 of 193 records have a contig at >= 1000 nt. The other **65 are partial
deposits** -- short RdRp fragments submitted for phylogeny, whose records are
below the fetch floor. Every one of the 65 is a short protein; none is a
genome. They are not a coverage gap.

## 2. Genome organisation  (PMID 41406013)

    dsRNA1   2.0-2.4 kb   ORF1   RdRp                  592-718 aa
    dsRNA2   1.6-2.0 kb   ORF2   capsid protein (P2)   314-501 aa
                          ORF3   hypothetical (P3)      90-239 aa

Measured here: dsRNA1 1846-2383 nt (n=69), dsRNA2 1605-2049 nt (n=39). The
paper gives CnCvV1 at 2028 and 1762 bp.

BV-BRC files **each segment as its own genome record**, so 128 segment records
are 73 virus isolates: 38 complete bipartite genomes and 35 single-segment
deposits. Rep contigs were built from merged pairs, not from segment records.

## 3. Three defects in the deposits, each measured before a rule was written

**(a) 363 aa is two different proteins.** It is the capsid protein in
*Rhizoctonia cerealis* and an **RdRp fragment** in *Curvularia thermal
tolerance virus*: seven CThTV records are exactly 1089 nt -- 363 codons, the
bare ORF with no UTR -- and blastp places them at RdRp residues 206-568 at 61%
identity over the full query. Both carry polymerase-like annotation strings.
So RDRP takes an **explicit length window**, and the annotation string alone
never decides. This is `bin-by-homology-not-strings` in its sharpest form.

**(b) CThTV deposits a SPLIT RdRp.** 371 aa = RdRp residues 3-343 and 282 aa =
residues 343-588, adjacent, in different frames. The paper reaches the same
conclusion independently: "the deletion of a nucleotide at map position 1,227
or 1,278 ... would lead to the creation of one single ORF". A sequencing
artefact in a reference deposit. Excluded by the window; never trained on.

**(c) The ~500 aa "hypothetical protein" is not a third protein.** Every
deposit at or above 460 aa aligns to CP over its N-terminal ~300 residues and
its remaining ~190 match nothing -- not CP, not any ORF3. Those ~190 residues
fall exactly where ORF3 sits. It is the capsid ORF **read through into the
ORF3 region in a shared frame**, which is what the paper describes: the small
ORFs are "situated in the same frame as or in frames different from the
preceding large capsid protein-encoding ORFs". So CP stays ONE feature at
314-501 aa with `downstream_ext`, and scan-to-stop reproduces both forms from
one profile set rather than two features fighting over one locus.

## 4. ORF3 is real, conserved, and has no orthologues

The paper is explicit that ORF3 is "well conserved in curvulavirids" and
equally explicit that it is invisible in the databases: "Although 3'-proximal
small ORFs of dsRNA2 have not always been documented in the databases or
publications". Only 18 deposits name it. That is the step-2b case exactly -- a
real protein that string triage can never find.

It was therefore built **by position**: extracted from each dsRNA2 contig as
the longest Met-started ORF >= 90 aa downstream of the capsid ORF.

But it has **no cross-species homology**, and that is a measurement, not an
impression:

| identity floor | clusters from 25 extracted sequences |
|---|---|
| 0.8 | 11 |
| 0.5 | 11 |
| 0.3 | 11 |

Lowering the floor from 80% to 30% merges **nothing**. One cluster per virus
species, near-identical within a species and undetectable between them. The
paper reports the same: "we did not observe sequence similarity with an
optimal score over 75, even among curvulavirus ORF3-encoded proteins."

Consequences, both deliberate:

- ORF3 is built at `-m 2`, and only **four species** reach a profile floor.
- ORF3 carries **no `copy_num`**. It cannot be called family-wide, so its
  absence must never score as a quality failure (`copy-num-makes-a-feature-essential`).

## 5. ORF3 start codons come from the contigs, not the deposits

The deposit-reproduction test: 12 of 17 extractions reproduce their deposit
byte-for-byte. The 5 that differ are all *Rhizoctonia cerealis*, all short by
exactly ten residues at the N-terminus, all in the same way.

The contig settles it. At the deposited start it reads

    ... A P P A  L  S P E E E L R G L  M  E S V T ...

and the deposit reads `M S P E E E L R G L M E S V T ...`. **There is no ATG
where the deposit starts** -- the contig has a leucine codon -- and the first
real Met is ten residues downstream. Consistent across all five records.

The annotator calls against contigs, so a profile trained on the deposited
start would emit ten residues the genome does not encode. The contig-derived,
Met-started form is used. All 102 sequences in all three collections start at
Met, with no internal stops.

## 6. Two full-length RdRps rescued below the 80% bar

`rescue_unassigned.py` adopts a `putative`-annotated sequence only at >= 80%
identity. That bar is right for taxa where `putative` may be a misassignment
and **wrong for this family**, whose members sit at 25-62% identity. Two
genuine full-length RdRps were left out:

| deposit | aa | best hit to the RDRP collection |
|---|---|---|
| `1895000.3` *Sclerotium hydrophilum virus 1* | 624 | 62.7% id over 611 of 624 aa, E = 0.0 |
| `687918.5` *Fusarium graminearum dsRNA mycovirus 4* | 712 | 42.2% id over 552 aa, E = 9e-149 |

Both are inside the literature window and both are **rep-contig species**
(`Orthocurvulavirus.11/.12` and `.16`), so leaving them out would have left
routing targets with no callable RdRp -- a coverage hole that looks like a
cutoff problem. Added on the measurement above.

Still uncalled and deliberately so: the CThTV 363 aa RdRp C-terminal fragments
(x3), the 272 aa fragment, and the 371 + 282 aa split-RdRp halves. Every one is
a measured fragment of a protein the module already calls, not a missing
protein. Recorded here rather than clustered into a feature.

## 7. Collections and profiles

| feature | n | range | -m | profiles |
|---|---|---|---|---|
| RDRP | 47 | 592-718 aa | 5 | 9 (2 first-pass + 7 leftover) |
| CP | 30 | 314-501 aa | 2 | 7 (4 + 3) |
| ORF3 | 25 | 104-239 aa | 2 | 4 (2 + 2) |

20 PSSMs, all reproducing from their current alignments (`rebuild_pssms.py`:
0 stale). Two RDRP members carrying an ambiguous residue were dropped before
the final build.

`LENGTH_AUDIT.md` **Unresolved: 0** (every feature carries a PMID range).
`BIN_AUDIT.md` **Unresolved: 0**, with two SPLIT findings reported and not
retired -- expected and explained: CP genuinely spans 25-44% identity across
species, and ORF3's one-group-per-species structure is section 4.

## 8. Rep contigs

Built from the 73 **merged** genomes, not the 128 segment records
(`rep-contigs-are-whole-genomes`).

**16 references cover 73 of 73 genomes = 100.0%**, well inside the budget of 25.

## 9. The annotation passes, and what each one found

The module was annotated over all 73 merged genomes three times. Each pass
found something the previous one could not see.

### Pass 1 -- 19 proteins with an invented N-terminus

123 features called, **zero internal stops**, most calls inside their length
window, bit scores 218-1484. And **19 of 115 emitted proteins began at a
non-Met residue**: 8 ORF3, 5 CP, 5 RDRP, including a 258 aa ORF3 beginning
`GGA`. Nothing else in the pipeline flagged them. Only tabulating the first
residue of every emitted CDS showed it.

The mechanism is in `annotate_by_viral_pssm.pl`. When `upstream_ext: 1` fires,
`scan_to_met_start` walks left codon by codon; on a Met it stops **at** the
Met, but on a stop codon it stops while **keeping the last non-Met codon as
the start**. So where no Met lies between the profile hit and the upstream
stop, it emits a start that is not a start.

`upstream_ext: 0` is not the fix -- where a hit genuinely begins a few residues
inside the protein, that extension is what reaches the real Met, and disabling
it truncates instead. The kit already carries the right flag,
**`require_met_start: 1`**, added 23 Nov 2026 for the same failure on
Orthohepadnavirus HBwx. It is now set on all three features.

### Cutoffs, measured from the traces rather than defaulted

The trace prints every profile's score per genome, so the honest quantity is
the **best** score per genome, and it separates cleanly:

| feature | lowest best-per-genome | next | anything between it and 0 |
|---|---|---|---|
| CP | 122.9 | 157.5 | none |
| ORF3 | 218.4 | 219.6 | none |
| RDRP | 434.9 | 483.0 | none |

- **RDRP 300** and **CP 80** already sit between half the lowest genuine score
  and the lowest genuine score. `qc_duplicate_calls.py` reports **zero** exact
  and **zero** nested calls at those values, so neither is over-calling. Kept.
  `derive_cutoffs.py` proposed 339 for RDRP from collection self-recall; 300 is
  kept because 63 of 63 genomes call at either value and the lower figure
  leaves more room for genomes outside the panel.
- **ORF3 raised 30 -> 109.** 30 was an unmeasured default sitting far below
  anything real. ORF3 profiles are species-specific and score either strongly
  or not at all -- 21 genuine calls at 218.4-472.2 bits and every other
  evaluation exactly 0.0. 109 is half the lowest genuine score and costs zero
  calls.

### Pass 2 -- clean, and it exposed the real defect

**0 non-Met starts, 0 internal stops**, ORF3 back inside its window at
129-239 aa. The cost was 10 real calls (5 CP, 5 RDRP) now dropped rather than
emitted wrongly -- which is the right trade, but it pointed at a cause.

Only two profiles had produced those: CP.2 and RDRP.5, and both involved
`3068670.*`, *Rhizoctonia cerealis*.

## 10. Four deposits start at CTG, one at TTG, and a sibling isolate proves it

Testing **every** collection member's deposited start codon against its own
contig: **5 of 77 do not begin at ATG** -- 4 CP (three CTG, one TTG) and 1 RDRP
(TTG), every one *Rhizoctonia cerealis*. In each case there is **no in-frame
ATG upstream before a stop**, so the submitter had no Met available.

| feature | genome | deposit | codon | first real ATG | re-anchored |
|---|---|---|---|---|---|
| CP | 3068670.14 | 363 aa | CTG | +35 | 328 aa |
| CP | 3068670.18 | 363 aa | CTG | +35 | 328 aa |
| CP | 3068670.26 | 363 aa | CTG | +35 | 328 aa |
| CP | 3068670.30 | 411 aa | TTG | +36 | 375 aa |
| RDRP | 3068670.24 | 716 aa | TTG | +7 | 709 aa |

Three things say this is a submitter's choice of a near-cognate start, not
assembly noise, and together they settle it:

1. **The offsets are conserved** -- 35, 35, 35, 36. Noise does not repeat.
2. **A sibling isolate deposits the same protein correctly.** `3068670.4`
   deposits it as **328 aa from a genuine ATG**, and the 363 aa deposits
   trimmed to their first internal Met are 328 aa at **99.1% identity over all
   328 residues**. One correctly-started deposit measures the form for its
   species.
3. **It explains the ragged alignment.** The RDRP offender was the very member
   that made RDRP.5 jagged -- `MFERTHN|MDRPNSP...` against two siblings
   starting `MDRPNSP`. Trimming it made the alignment flush **and**
   Met-started, at 709 aa, a length already in the collection.

All five were re-anchored to their first genuine ATG. **No non-AUG start is
declared**: that is a real phenomenon, and the annotator's own source says
`upstream_ext` "must be turned off if there is a non-AUG start", but no
literature reports it in this family and inferring one from deposits alone
would invent biology.

Re-anchoring then **exposed a length split the over-extended deposits had been
bridging**: with the 363 aa mode gone, *Rhizoctonia cerealis* CP resolves into
328-375 aa and 494-501 aa. That is the read-through arrangement of section 3c,
and it is signed off in `accept_lengths.tsv` with the measurement rather than
re-binned.

After the correction every alignment is flush and Met-started (0 of 20 with a
leading gap or a non-Met first residue), and all 20 PSSMs reproduce from their
alignments.

## 11. The coverage audit was scoring its own rejects as routing failures

The first three coverage runs reported `9 UNROUTED (30.0% of 30 scored)`. The
figure was false and the first two explanations for it were wrong.

**What it was not.** Not a `--taxon` error (that run died outright, with
`No segments entry for 'Curvulaviridae'`). Not the `rast-create-genome` network
cache either: seeding `Contigs_merged.contig_gtos/` from the 73 GTOs already on
disk filled the cache to 30/30, and the re-run failed on exactly the same nine.

**What gave it away.** Two of the nine, `1895000.4` and `1895000.5`, are
`Orthocurvulavirus.11.dna` and `.12.dna` — the module's own rep contigs. A
BLASTn subject cannot fail to route to the module it is a subject for. And all
nine had been annotated normally in pass 3.

**The cause.** `cov/Orthocurvulavirus.rejected` held all nine, with their
lengths: 1089, 1556, 1953, 1957, 2031, 2108, 2121, 3118, 3120 nt.
`New-annotate-viral-taxon.pl` admits a contig file only if its **total** length
lies in `[sum(min_len), sum(max_len)]` across all declared segments — here
`[3270, 4650]` — and writes everything else to `<taxon>.rejected` without
annotating it. Every one of the nine is a single-segment deposit of a bipartite
virus, which is an incomplete genome and is *supposed* to be refused.

`evaluate_coverage.py` took its own completeness floor as
`min(v["min_len"] ...)` = **1520**, not the sum. So the nine cleared the audit's
gate, were refused by the annotator, and were counted as routing failures.

Fixed in the kit (`evaluate_coverage.py`, the `floors[m]` line) to sum, matching
the perl. For a single-segment module the two are identical, which is why this
survived every monopartite build. **Thirteen other installed modules are
multipartite and carry the same inflated figure** — see `DECISIONS_FOR_JIM.md`
item C1.

**After the fix**: 30 clusters become 21 exemplars, 0 rejected, 21 processed.
The 43 of 73 merged genomes that fall below 3270 nt are partial deposits and are
now excluded from the denominator rather than counted as failures.
