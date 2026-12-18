# Genomoviridae — decisions for Jim

Each has a provisional default already applied, chosen so it is reversible and
touches nothing else. Nothing is blocked on an answer.

---

## D1. The two multipartite lineages are excluded from the module

**Provisional: excluded, and recorded as a documented gap (§07 of the audit).**

The family is monopartite in all but two lineages, and both are in the dump:

| lineage | records here | median nt | CDS per record | literature |
|---|---|---|---|---|
| *Gemytripvirus fugra1* (Fusarium graminearum gemytripvirus 1) | 6 | 1,316 | 1 | PMID 32284975 — tripartite, infectious as cloned DNA and purified virions; DNA-A Rep, DNA-B CP 215 aa, DNA-C p26/p18/p9. PMID 39584833 — p18 is SPLICED, RT-PCR confirmed |
| Botrytis cinerea ssDNA virus 1 | 66 | 1,629 | 1 | PMID 38114992 — tetra-segmented: DNA-A Rep, DNA-B CP, DNA-C/D HP1/HP2. PMID 33975945 — first description |

72 of 1,223 in-scope records, about 16–20 actual genomes once segments are
merged.

**Why they cannot sit in this module.** A module's `segments` block declares
one ~2.2 kb circular replicon, and that declaration is the gate that decides
whether a contig is doubled for the circular search (`WRAPPING.md` §1). A
1.3–1.7 kb segment falls below `min_len`, so it is annotated as deposited —
correct behaviour, deliberately — and then scored poor for the genes its sister
segments carry. Folding them in would make the module's quality figures a
statement about segmentation rather than about the profiles.

They also account for a whole accessory bin that would otherwise have shipped:
every one of the 13 sequences the discovery pass put in `HYPOTHETICAL` was a
BcssDV1 HP1/HP2, and the bin blasts to no named Genomoviridae feature at all.

**The question for you:** is a second module worth building for them? It would
be `DNA-A (Rep) / DNA-B (CP) / DNA-C (p26) / DNA-D (HP)` segments named for
their primary protein, and BcssDV1's Rep is itself spliced (8 deposits here say
"spliced replication associated protein"). Against it: one ICTV species each,
and FgGMTV1 is a single isolate deposited twice, so most features would be
single-sequence PSSMs with no population to measure a cutoff from.

**Reversing this costs nothing in the main module** — it is a line in
`module_scope.py` and a rebuild of the collections.

---

## D2. `REPA` ships, with the caveat that no RepA protein has ever been observed

**Provisional: built as an ordinary CDS feature, and the caveat is written into
the feature's `_note` and onto the coverage-audit page.**

RepA is structurally unambiguous in this dump. Of the 122 module genomes that
deposit both a spliced and a collinear Rep CDS, **106 share the start
coordinate**; the collinear form runs from Rep's own initiator into the intron
and stops there. 97 unique sequences, median 217 aa against Rep's 326.

What is missing is protein-level evidence. The only transcript-level experiment
in the family (PMID 34132570, SlaGemV-1, RT-PCR + Sanger) detected the
**spliced** Rep. No paper reports a genomovirus RepA protein, antibody, tag or
mutant. The family-level claim rests on Zhao et al. 2019 (PMID 30635078), which
itself hedges — "known **or predicted** to express both spliced and non-spliced
forms" — and on the mastrevirus analogy.

So the module calls a real ORF whose translation is inferred. That seems right
to me — it is the same standing as most accessory features — but it is your
call whether the annotation string should say so more loudly than a note does.

---

## D3. 84 deposited Rep junctions could not be reproduced and are not used

**Provisional: dropped from the reference set; the genomes are still called by
other genomes' references.**

Of 946 module-scope Rep `join()` deposits, 862 became references. The gate is
that the spliced product must reproduce the submitter's own `/translation`
byte for byte, from the submitter's own genome.

- 849 passed as deposited.
- 13 passed after shifting the junction by ±1 or ±2 nt — symmetric shifts
  (+1,+1) ×7, (−1,−1) ×3, (+2,+2) ×2, (−2,−2) ×1, i.e. a coordinate convention
  error, not a different intron.
- **84 could not be reproduced by any GT..AG within ±12 nt.** These look like
  guessed junctions in metagenomic submissions; the agreement rate elsewhere is
  too high for them to be a real second class.

Nothing is lost by dropping them unless one of those 84 genomes is the only
member of its lineage. That is measured in the hold-out (§ coverage audit), and
if it bites, the answer is to solve those junctions from the protein rather
than to lower the gate.

---

## D4. The module ships as ONE module at 81.2% routing

**Provisional: one module.**

`repcontig_budget.py` says 30.6% at 25 references and would table the family.
That figure is an mmseqs-at-70%-identity proxy. Measured with the annotator's
own routing blastn (`-evalue 0.5 -reward 2 -penalty -3 -word_size 11`, accepted
at `-mcb 150`), the same 25 references route **891 of 1,077 near-complete
genomes = 82.7%**, and every genome has some hit. Splitting by genus does not
beat that overall: the small genera reach 100% alone but Gemycircularvirus —
half the family — only reaches 37% by the proxy and would still need the
sensitive measurement.

Genome organisation says the same thing: 903 of 906 module genomes carrying
both genes are ambisense, 3 are not.

Flagging it because the proxy and the measurement disagree by 52 points, which
is worth knowing about generally, not only here.

## D5. I replaced the rescue's 80%-identity bar with a bar measured in this family

**Provisional decision: adopted 21 sequences the kit's rescue refused. Reversible — `collections/Genomoviridae/PUTATIVE_ADOPTION.md` lists every one, and removing them is a one-line filter.**

`annotation_rules.PUTATIVE` routes every `putative`/`probable`/`possible`/
`predicted` string to UNASSIGNED on purpose, so a submitter's hedge cannot
train the profile that propagates it. `rescue_unassigned.py` then earns the
name back at **≥80% identity over ≥60% of the query**.

That constant is above this family's own species boundary. ICTV demarcates
genomovirid species at 78% genome-wide identity (PMID 28458911), and the capsid
has no recognisable similarity to anything outside the family (PMID 27343045),
so there is no outgroup to calibrate against. The bar left **23 full-length
capsid sequences** unplaced — 3.9% of the capsid collection — and the install
gate reported them.

I did not lower the bar. I replaced the quantity. The question is not how
similar these are but whether they could be anything else, so I measured what a
*wrong-protein* hit looks like here: 100 CP sequences against the whole REP
collection produced **one** hit at E < 1e-3, at 26.3% identity over 118 of 348
residues — **coverage 0.34, E = 6.6e-04**.

So the rule I applied names coverage and E-value, and never identity:

> best hit in F; **zero** hits at E < 1e-3 to any other collection; coverage
> ≥ 0.80; E ≤ 1e-30. (REP and REPA are a protected pair and count as one.)

Every adopted sequence sits at coverage ≥ 0.86 and E ≤ 3.2e-66 — sixty-two
orders of magnitude clear of the null — and the partition is exact: all 23
capsid/coat queries hit CP and only CP, all 6 `putative ORF3` queries hit the
Rep family and never CP. **Adopted: 20 CP, 1 RepA. Tabled: 18.** The medians
did not move (CP 308 before and after; RepA 216 against 217), which is what an
adoption of ordinary members should look like.

**The judgement call I am flagging.** The kit's bar is deliberately
conservative, and I have overridden it on a measurement of my own. If you would
rather the module shipped exactly what the kit's own rescue allows, say so and
I will drop the 21 — the capsid collection goes back to 571 and the gate goes
back to reporting a 23-sequence pool. My reason for adopting is that tabling
3.9% of the capsid collection because a global constant does not fit this
family costs real coverage, and the exclusivity test (zero foreign hits at
E < 1e-3) is a stronger claim than 80% identity ever was.

**What stays tabled, and I think rightly:** 7 bare `hypothetical protein` with
no homology to anything, and 6 `putative ORF3 protein` at coverage 0.46–0.76.
Both strings still appear at the install gate, which is correct — they are
tabled, not solved.

**One of them is worth your eye.** `fig|2004487.3.peg.3` hits a RepA at 79.6%
identity over coverage 0.84, E = 4.2e-88 — 75 orders of magnitude better than
anything it finds in REP. An orthology rule would have adopted it instantly. It
is tabled because *every* alignment it makes begins at its own residue 12 and
at subject residue 38–53: it does not share exon 1 with anything, so it is not
a RepA by the structural test this build uses everywhere else. I think the
structural test is right and the orthology score is the trap, but it is the one
refusal where a reasonable person could disagree.

### D4 addendum — the 82.7% figure was in-sample, and the shipped set is right

D4 was written against 82.7%, which came from a set of 25 references I picked
**greedily, by maximising routed genomes over the 1,077** near-complete in-scope
genomes. The set `build_rep_contigs.py` actually produced — the one installed —
measures 81.2% on those same genomes.

A set chosen by a measurement cannot lose on the genomes it was chosen from, so
that 1.5-point gap was not evidence of anything. The 166-genome panel was drawn
after both sets existed and holds out every genome either was built from, which
makes it a fair test of both. Routed at the annotator's own blastn settings:

| `-mcb` | shipped (clustering) | greedy (fitted) |
|---|---|---|
| **150** (default) | **120 / 166 = 72.3%** | **120 / 166 = 72.3%** |
| 125 | 129 / 166 = 77.7% | 129 / 166 = 77.7% |
| 100 | 140 / 166 = 84.3% | 140 / 166 = 84.3% |
| 75 | 145 / 166 = 87.3% | 145 / 166 = 87.3% |
| 50 | 152 / 166 = 91.6% | 152 / 166 = 91.6% |

Identical at every threshold, and **no genome at all is routed by one set and
not the other**. The greedy set's advantage was entirely in-sample. The shipped
set stays, and `build_rep_contigs.py` needs no second-guessing here.

**Which number to quote.** 81.2% is the figure for the module: all 1,077
near-complete in-scope genomes, shipped references, real routing blastn. The
panel's 72.3% is lower because the panel deliberately excludes the 862 genomes
that contributed a splice reference — the well-sampled ones — so it is enriched
for the divergent tail and is a floor, not an estimate. Both are honest; they
answer different questions, and I have quoted 81.2% as the module's routing
coverage with the panel figure beside it wherever it appears.

Measured by `compare_ref_sets.py`.
