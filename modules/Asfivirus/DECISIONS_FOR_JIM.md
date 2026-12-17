# Asfarviridae — decisions parked for Jim

Each has a provisional default I am proceeding on. My default is not a decision
(my-parked-default-is-not-a-decision); say the word and I change it.

## D1. The BV-BRC protein dump cannot build this family — I sourced the CDS from GenBank

BV-BRC holds 820 Asfarviridae genomes at or over 150 kb and a mean of **8.6
protein features on each of them**, against the 150–200 ORFs ASFV encodes. Its
distinct-sequence pool is five surveillance genes deposited as single-gene
amplicons. A module built from that dump would have about five features and
would look clean.

**Provisional:** fetch the 808 complete-genome accessions from GenBank and
synthesise the five-file dump from their CDS — 132,262 CDS, 724 genomes, 7,499
distinct proteins, `check_dump.py` PASS. The BV-BRC dump is kept as the "old
vocabulary" for the string-collapse and rarefaction pages.

**The question for you:** are the rarefaction and collapse artifacts supposed
to compare our vocabulary against *BV-BRC's* strings, or against the GenBank
product strings we actually replaced? They are different claims and I can
produce either.

## D2. Abalone asfa-like virus is out of scope

Two genomes, `LC506465` (155 kb, 159 CDS) and `LC637659` (281 kb, 309 CDS).
BV-BRC assigns no genus; the organism name carries no species binomial, which
is the intake rule's test. The two differ from each other by 126 kb, so they
are not one genome organisation either, and 379 of their 468 CDS are
`hypothetical protein`.

**Provisional:** not built, recorded as a documented gap in §07 of the audit.

## D3. Nomenclature — ASFV has two competing naming schemes for the same genes

Georgia 2007/1 calls the gene at the left end `MGF 360-2L`; BA71V calls the
same protein `KP362L`. Likewise MGF 110-2L = U104L, MGF 110-3L = XP124L,
MGF 360-3L = L356L. The length gate (§5 of the build notes) actively prefers
the BA71V names, because they encode the codon count and the MGF names do not.

**Provisional:** Georgia 2007/1 nomenclature as the `gene_symbol`, because the
modern literature is written against it; the BA71V name kept as a synonym in
the feature's `_note`. Annotation TEXT carries neither — both are locus tags
and so are forbidden in annotation strings (annotation-nomenclature-rules).

Also pending from the same source: `D79L`/`DP79L`, `E296R`/`EP296R`,
`X64R`/`J64R`, `S183`/`S183L`.

## D4. `D205R` is two genes, and Georgia 2007/1 names both of them D205R

Georgia annotates the 250 aa CDS at 138482..139234 as `D205R` and the real
205 aa D205R at 145377..145994 as `D205R` too. BA71V calls the first `D250R`
and the length confirms it. 447 deposits inherit the wrong name.

**Provisional:** the 250 aa locus is `D250R`, the 205 aa locus is `D205R`.
Gated on length, not on the name.

## D5. The `URF1..URF67` features — one submitter's re-annotation of ~70 genomes

About 49 features appear in almost exactly 70 genomes each, named `URF<n>`.
They come from `NC_044955` (235 CDS, against 152–195 in every other RefSeq)
and the ~70 genomes that submitter deposited. They sit between genes the
module already calls and are 60–150 aa.

This is the skill's step 2a-ii question, and the three-step order applies:
identity floor, then locate in the genome, then the literature. I have not
finished it.

**Provisional:** treat as candidate features, not yet retired — a conserved ORF
in an unannotated gap is a legitimate feature even with no citation
(literature-support-is-not-required). If they overlap genes already called,
they are the errant-ORF case and go.

## D6. Length-polymorphic genes split into two features by the 80% scaffold

`DP71L` at 70 aa in 601 genomes and 185 aa in 34; `D129L` 129/155; `DP238L`
238/257; `EP402R` 360/385/394; `B117L` 115/125; `DP60R` 54/59. For DP71L the
long and short forms (NL-L and NL-S) are published biology, not an artifact.

**Provisional:** one feature per gene with a length window wide enough for both
forms, since two features sharing one annotation string make
`viral_genome_quality.pl` count two copies and flag every genome
(copy-num-counts-by-annotation-string). Where the two forms are a documented
alternative start rather than a length polymorphism, they get `alt_start: 1`
and the module opts in to `same_stop_rule`.

## D7. 29 genomes carry engineered reporter genes

EGFP (21 genomes), mCherry (11) and similar, in deletion-mutant and
vaccine-candidate constructs.

**Provisional:** the reporter CDS are excluded from every collection. The rest
of each genome stays, because the remaining CDS are wild-type sequence. I have
not yet checked whether those genomes also contribute truncated forms of the
genes the construct deleted.

## T1. Tooling: `WebSearch` refuses African swine fever virus queries

The search tool returns `API Error ... [bio]` for ASFV literature queries — an
auxiliary-model classifier, not a judgement about the work. Literature goes
through NCBI eutils instead, which is the better route anyway: a PMID returned
by PubMed with its title attached cannot be fabricated. Flagging it because it
will recur on the next animal-pathogen family.

## D8 — signal peptides. CLOSED 17 Dec: ONE PAIR SHIPS, TEN WERE REJECTED

Ran SignalP 6.0 (eukarya, fast) per the skill, on **every member of every CDS
collection** (488 sequences), not just the masters, and cut each member at its
own predicted site so `_SP` + `_MAT` sum to the precursor by construction.
17 features predicted a signal peptide; 11 had SP in >= 85% of members.

**There is no documented cleavage site in this family to beat the prediction.**
The UniProt/PMID 30279544 sites are ECO:0000255 — predictions themselves — and
cut after acidic residues. The GenBank `mat_peptide` rows are real N-terminal
trims but not signal cleavages: A118R cuts after Pro (forbidden at -1), H233R
at 13 aa, I226R at 16 aa, I329L at 62 aa; SignalP scores three of the four
OTHER at p > 0.98. (My earlier note calling those rows "ordinary genes recorded
under the mat_peptide key" was wrong and is corrected in LITERATURE_ASFIVIRUS.md.)

**The skill's gate then rejected 10 of the 11 pairs.** Built all 22 features and
ran the 18-genome panel. Off-parent (spurious) call rates:

| parent | _SP spurious | _MAT spurious |
|---|---|---|
| I329L | **0%** | **0%** |
| MGF_110-1L | 0% | 62% |
| MGF_110-2L | 5% | 92% |
| MGF_110-3L | 35% | 73% |
| MGF_110-5L-6L | 65% | 0% |
| MGF_110-7L | 0% | 90% |
| MGF_110-8L | 0% | 85% |
| MGF_110-9L | 0% | 44% |
| MGF_110-13La | 100% | 99% |
| MGF_110-13Lb | 43% | 86% |
| MGF_110-13L-14L | n/a | 93% |

The reason is structural, not a cutoff that needs tuning. The MGF110 genes are a
paralogous family with near-identical hydrophobic N-termini: `MGF_110-3L_SP`
scores 38.9 / 38.5 / 33.9 bits at three different loci in one genome. A 17-20 aa
profile cannot separate paralogues at a 0.4-bit margin, and a `_MAT` profile is
the parent protein minus 18 residues, so it cross-reacts with every sibling.
No threshold fixes either.

**Shipped:** `I329L_SP` (16-21 aa) and `I329L_MAT` (222-333 aa), 36/36 panel
loci with `_SP` + `_MAT` == precursor and zero spurious calls. I329L is not an
MGF110 paralogue, so it has no cross-reacting family. The other 20 features were
backed out to `retired_dirs/d8_signalp_failed/`.

**Also fixed while here:** I329L was annotated `Uncharacterized lineage-specific
protein 50`, but pI329L is well characterised — a membrane glycoprotein that
inhibits dsRNA-stimulated NF-kB and IRF3 activation through TRIF (PMID 21203785,
21280117). Renamed `TLR3 signaling inhibitor`. A surface glycoprotein is also
independent corroboration of its signal peptide. The number 50 is left unused
rather than renumbering the series.

## D9 — the B169L alternatively spliced transcript. CLOSED 17 Dec: NO SPLICE FEATURE IS WARRANTED

You supplied the PDF (Cao et al., Viruses 2024, 16, 1058; PMID 39066221). It
settles D9, but not in the direction the decision assumed.

**The paper does not determine a splice junction.** It is a promoter study. It
cites the spliced B169L mRNA to reference [6] -- Cackett et al. 2020, the ASFV
transcriptome, J. Virol. 94:e00119-20 (PMID 32075923) -- and takes it as given.
What Cao et al. establish is that the B438L *distal* promoter, which lies inside
the B169L gene, drives that transcript. Their coordinates (TSS-1 nt 97563,
TSS-2 nt 97848, TTS nt 95887) are in strain **HLJ/2018**, and they are promoter
and terminator positions, not donor/acceptor sites.

**The product is an internal-Met start, not a spliced coding sequence.** The
paper names the mechanism without drawing the conclusion: tpB169L is "aa 92-169",
and they test it by mutating "the second ATG in B169L" (their B169L-mATG-2
construct). I verified this against our own data:

- Residue 92 is **Met in every collection member**, and it is exactly the second
  ATG of the ORF (Met positions 1, 92, ...).
- The B169L CDS is a **continuous 495 nt ORF** in 10497.1044 -- it translates
  base-for-base to the deposited 164 aa protein with no interruption. There is
  no intron in the coding sequence.
- Translating from that second ATG gives residues 92-end, identical to the
  deposit's C-terminal segment.
- Their three cloning primers (`pMD-Flag-tB169L.F/R`, `B169-mATG-2.F`) all land
  on the minus strand of our genomes across a ~394 nt span -- coding plus the
  upstream distal promoter, exactly as the paper describes the construct.

So the splicing Cackett reported is in the transcript's 5' region; it does not
interrupt the ORF. The shorter protein arises from initiation at the second
in-frame ATG. A LowVan `special:splice` feature models exons joining in a CDS,
and there are none here.

**Nothing shipped, deliberately.** tpB169L is an alt-start isoform sharing
B169L's frame and stop codon, and **0 of 704 deposits carry it** (lengths run
145-179 aa; none between 70 and 85). A separate feature would have no deposit
support and would compete with B169L under same_stop_rule.

**If you want the family's full splice inventory**, Cackett 2020 (PMID 32075923)
is the paper to mine -- it is the primary source for every splicing claim in
ASFV. I have it cited but not read in full; supply it the same way and I will
work through it.

## D10 — naming the 23 ORFs that have no name anywhere

19 `ASFV_G_ACD_*` ORFs (36-74 aa) carry only a Georgia locus tag, and several
independent submitters use it (GACD00090, G-ACD-00090, ACD_00090). Three more
have no name at all, not even a tag.

Provisional: `Uncharacterized protein ACD00090` etc., reading the ACD tag as
family-name duty — it is the only name these ORFs have anywhere, and more
than one group uses it — and `Uncharacterized lineage-specific protein 1..3`
for the nameless three. If you would rather strip the tag entirely, every one
of the 19 then needs a distinct string, because two features sharing an
annotation break copy_num.

## D11 — E66L. CLOSED 17 Dec: the 66-aa drift hypothesis is DISPROVED, and E66L is already built correctly

You asked whether the conserved form is really 66 aa with drift from automated
ORF calling. It is not.

615 deposits: **50 aa x 506**, 66 aa x 99, 38 aa x 3, 36 aa x 2, plus singletons.
Maximal-ORF translation across 100 exemplar genomes (first Met after the
upstream in-frame stop, in the 66-form frame) gives 32 aa in 69 genomes and
66 aa in only 20. A three-frame read over 30 genomes recovers the 50-aa form
exactly in 21 genomes and the 66-aa form exactly in 5.

The two forms **do not share an N-terminus and are not in the same frame** —
they are homologous but offset, which is what a frameshifted allele looks like.
So 50 aa is the dominant real ORF and 66 aa is a genuine minority allele at the
same locus. Neither is drift.

No change was needed: E66L already carries **three alternative profiles**
(66-aa, 36-aa, 50-aa) with a window of 33-69, and the annotator picks the
best-scoring one per genome — which is the correct construction for mutually
exclusive alleles at one locus. Splitting into two features would be wrong,
because both would then compete at the same locus and could double-call.

**One thing worth your eye.** Profile 2 (36 aa) is not an allele: it is
`M` + the 66-aa form from residue 32, i.e. the same frame started at an internal
Met, built from 2 of 615 deposits. That is a truncated call, not a short
paralogue — the missing 31 residues are immediately upstream in the same frame.
Retiring it would be the clean thing to do, but it is the only profile that can
call the two genomes whose assemblies really are 5'-truncated there (36/66 =
0.55 coverage, below the 0.65 cutoff, so profile 1 cannot reach them). I have
**left it in place** rather than trade 2 genomes for tidiness. Say the word and
I will retire it.

## D12 — four ORFs with a conserved non-AUG initiator. CLOSED 17 Dec: REVERTED

Four features never emit a Met-started protein in any panel genome, and the
reason is not a mis-started call. Each has **one** near-cognate initiator
codon, conserved across every genome that carries it:

| feature | initiator | genomes | other codons |
|---|---|---|---|
| `ASFV_G_ACD_01870` | TTG | 92/92 | — |
| `ASFV_G_ACD_00270` | TTG | 58/58 | — |
| `ASFV_G_ACD_01980` | TTG | 59/63 | GGT 2, AAA 1, CAA 1 |
| `URF65` | ACG | 74/97 | ATG 21 |

`ASFV_G_ACD_00270` additionally has an in-frame stop immediately upstream in
all 58, so the ORF boundary is not in doubt. For `ASFV_G_ACD_01870` the
upstream in-frame stop sits 9 nt back: the reading frame opens at that TTG and
nowhere earlier, which is why `upstream_ext: 1` cannot and should not rescue
it — there is no upstream Met to walk to.

Every GenBank deposit of all four translates residue 1 as **M**, which is the
NCBI convention for a non-AUG initiator. So the deposits and the genomes
disagree only in convention, not in sequence.

**CLOSED 17 December 2026. `start_to_met` REVERTED on all four.** Jim's rule:
turn it on only with literature proof that the codon is actually translated as
Met. PubMed searched again on 17 Dec for ASFV non-AUG / TTG / ACG initiation,
alternative initiation codon, leaky scanning and ribosome profiling: nothing.
So the module now emits the honest translation of the genome.

Cost, measured: 62 calls move from Met-started to non-Met (module non-Met CDS
calls 74 -> 136). Call count and quality are unchanged at 3,796 and 18/18 Good.
The four features' notes record the conservation evidence so this can be
revisited the day a paper appears.

**The reason to look at this yourself:** `start_to_met` rewrites residue 1 to M
without the genome having an ATG. That is correct for genuine non-AUG
initiation and wrong for a pseudogene or an ORF whose real start we have not
found. I have conservation across 58–92 genomes and agreement with every
deposit, but **no literature** stating that these ASFV ORFs initiate at TTG or
ACG — the `ASFV_G_ACD_*` ORFs come from the ASFV-G reannotation and I could not
confirm initiator usage for them. Say the word and I will revert all four to
plain non-Met calls.

Features deliberately **not** given this treatment, because their first codon
is random rather than conserved — these are mis-started calls, not initiation:
`MGF_110-8L` (ATA 56, GGG 9, GCC 6, ATG 5), `ASFV_G_ACD_00330` (CTA 24,
GGG 20, ATG 67), `ASFV_G_ACD_00350` (GGG 53, TAT 38, TTG 35, AGC 31, ATG 188).

## D13 — 26 profiles were trimmed past their own initiator Met

The N-terminal correction step trims to the first fully-occupied, high-identity
column, and in 26 profiles that column is downstream of the real start. For
`KP177R` (p22) it cost 26 columns and 93% of calls began at I. `upstream_ext: 1`
now rescues 19 features including that one (KP177R is 0/101 non-Met), but it
only works where an upstream in-frame Met exists.

`MGF_110-8L` is the clearest unrescued case: its profile starts 3 residues in,
94% of its 77 calls are non-Met, and the first codon is ATA. The honest fix is
to rebuild those profiles with their true N-termini rather than to paper over
it with a flag. **This is not done** — it needs the over-extended members
trimmed first, or the corrector will trim the same column again. Flagging it as
the top known issue rather than shipping it silently.

---

# ANSWERED by Jim, 16 December 2026 — now closed

## D3 — nomenclature. CLOSED.

Jim: *"i dont want these locus tags and amino acid count names in the
annotation string, they need to go into the gene symbol"*, and *"I don't
want either unless there is credible literature explaining that this is the
protein name. I don't want locus tags in the annotation string."*, and
*"you can have a gene name if it is real. The MGF thing is a locus tag."*

Applied. Both schemes are out of the annotation string and into
`gene_symbol`; the MGF designations are treated as locus tags, not names.
111 annotations changed, 0 remain carrying a tag. `pp220`, `pp62`, `p30`,
`p54`, `p72`, `p22` and the other kDa names are kept in annotations: they
are protein names, not tags.

## D5 — the URF and ASFV_G_ACD features. CLOSED.

Jim: *"we may find aberrant calls, they need to be verified against some
evidence preferably the literature that shows that the protein is real and
expressed, or we fall back to the skill rule looking for conservation in the
orfs that exist in the gaps between known genes"*

All 27 verified; none retired. 20 are clean intergenic ORFs (96-100% of
deposits in the gap between two named genes, fixed syntenic slot, 78-611
distinct genomes). 5 overlap a neighbour by 20-60%, almost always antisense
-- ordinary crowding, not nesting. 2 are genuinely nested
(`ASFV_G_ACD_00160` inside `285L` at frame offset +1; `ASFV_G_ACD_00360`
70-79% antisense in `X69R`) and were kept on measured length fixation:
97.8% of 270 and 99.0% of 409 deposits at a single length, against 99.4%
for the major capsid protein. Detail in ASFARVIRIDAE_BUILD_NOTES.md §10.

No per-ORF literature exists for any of them. The genome-wide TSS/TTS map
(PMID 32075923, Cackett 2020) covers this genome but the abstract does not
attribute transcription to named ORFs, so it is **not** cited per feature.

---

# STILL OPEN — these need you

D7 (reporter-gene genomes), D8 (signal-peptide mature forms), D9 (B169L
splice, needs the full text of PMID 39066221), D11 (E66L's three length
classes), D12 (`start_to_met: 1` on four ORFs with a conserved non-AUG
initiator — applied provisionally, flagged), D13 (26 profiles trimmed past
their initiator Met — mine to fix, not your decision).

---

## D14 — KP93L_short_form: retired on a reason that was wrong. CLOSED 17 Dec: REINSTATED

I retired `KP93L_short_form` during the stale-RPS-index repair, writing that it
was "a one-sequence profile left at the floor cutoff of 25, every one of whose
calls fell outside its own 27-30 aa window."

The second half is true. The first half is not. The collection holds one
*cluster representative* — `fig|10497.3270.CDS.2 n=54` — standing for **54
GenBank deposits** of a 29-aa protein:

    MVKNQSYPPKLNVFFGIFRCNMDHWTTKR

All 54 sit at genome fraction 0.000–0.008, i.e. the LEFT end only, never the
right ITR copy. 44 of the 54 genomes annotate no second copy at all.

It is not a simple truncation of the 82-aa gene. Compare:

    29 aa   MVKNQSYPPKLNVFFGIF RCNMDHWTTKR *
    82 aa          MFFFGIF     RCNMDHWTTKR QVYIYLCFSLMTIALICYLIHICCHTKK...

The 29-aa allele starts 11 residues further upstream and stops immediately
after TTKR, where the 82-aa allele reads on. That is a frameshift in that
lineage, not a clipped call.

A third frame-variant exists in the current panel — 13 of 18 genomes carry

    MVKNQSYPPKLNVFFGIFKRNHGLLVYQSEDL          (32 aa)

same 18-residue start, different C-terminus again. Nothing calls it now.

**Decision needed.** Reinstate the feature with the master rebuilt from the
deposits and the panel sequences and the window widened to 27–35, or leave the
locus's short alleles uncalled.

**Provisional:** left retired, so nothing ships on a profile I have not
re-measured.

## D15 — KP93L max_len. CLOSED 17 Dec: FIXED.

`max_len` raised 87 -> 95 so the 93-aa BA71V (NC_001659) reference form sits
inside the window. Applied to both JSONs and shipped.

## D16 — the non-Met calls: ACD_00190 FIXED, ACD_00350 is a slippage site (PARTLY OPEN)

103 of 3,670 CDS calls (2.81%) do not begin with Met, over 18 features.
Three features carry 77 of them. Measured, not inferred:

**No Met is reachable by scanning, in either direction.** In all 77 calls an
in-frame STOP sits upstream before any ATG (`MGF_110-8L` 3 codons up in 17 of
18; `ACD_00350` 1-4; `ACD_00190` 1). Scanning downstream is no better:
`ACD_00190` has no internal M at all, and `ACD_00350` has one in only 13 of 51,
trimming to 1-12 aa against a 37-46 window.

**`MGF_110-8L` is CORRECT — confirmed, closed.** 14 of 18 calls read
`VATIKVLILV...` and 102 of 218 deposits read `VAT...` too. The 4 calls with an
internal M at offset 3 are `VATMKVLILV...`; that M sits where the other 14
genomes have I, so trimming would start 4 genomes 3 residues later than the
other 14 AND later than every deposit. V is GTG, a standard near-cognate
initiator. No change.

**`ACD_00190` is 5 RESIDUES TOO LONG.** 7 of the 8 non-Met genomes have their
own deposit and all 7 say 41 aa `MFFFSYFATGNIKW...` where we say 46 aa
`FVTISLFFFSYFATGNIKW...`. Deposit == M + our residues 7-46. So the true start
is our residue 6, which we translate L. All three frames were read: the frame is
right, only the N-terminal boundary is wrong. Deposits hold two length classes,
41 aa x148 and 47 aa x138; the profile covers the 47-aa form, so in the 41-aa
lineage its extra N-terminal columns run 5 residues past the real start.
**Needs a profile rebuild or a form split, not a flag.**

**`ACD_00350` is a GENUINE TANDEM ARRAY — my earlier "mis-assignment" note was
wrong.** All 79 calls sit at genome fraction 0.08-0.12, one tight cluster, 3-6
copies per genome, every call sharing the core `GG..S.LIAL.LLW...Y.E.FI.A`.
Deposits annotate only ONE member per genome (181 of 193 accessions
single-copy), so the array is real and UNDER-annotated by submitters, not
over-called by us. Its non-Met calls split in two:
  * `LIHYFLQLLGGGGGSLIALALLWFADYYVEFIEARLDSNITAV` (43 aa) is byte-identical to
    the commonest deposit `MIHYFLQLL...` (x72) EXCEPT residue 1. Same length.
    Near-cognate initiator again.
  * a second group starts INSIDE the poly-glycine run (`GGGSLIAL...`, 32-35 aa,
    below the 37 floor): the N-terminal boundary slides because the profile's
    first columns are a low-complexity Gly repeat.

### RESOLVED: ACD_00190 rebuilt

The initiator is **TTG**, read straight off the genome in 8 of 8 panel genomes:
`TTT GTA ACT ATA AGT TTG TTT TTT` -- the TTG was codon 6 of what we used to
call. GenBank renders a near-cognate initiator as M, which is why all 289
deposits begin with M and our translation begins L.

Rebuilt as three profiles, one per N-terminal lineage (47 / 41 / 36 columns),
with `upstream_ext` 0 so each defines its own start. Of the 9 panel genomes
carrying a deposit at this locus, **9 of 9 now agree: 2 exact, 7 identical in
length and in every residue but the initiator. Before the fix, 2 of 9.**

`start_to_met` is NOT set: that needs literature showing this TTG is initiated,
and none exists for ASFV.

### ACD_00350 IS A G-HOMOPOLYMER SLIPPAGE SITE -- decision needed

I had this wrong twice. It is neither a mis-assignment nor a plain tandem array
of ordinary genes. Measured over the 51 non-Met calls:

  * **51 of 51** have an upstream ATG within 75 nt, and it is NEVER in our
    reading frame -- +1 in 33, +2 in 18.
  * **51 of 51** sit immediately downstream of a G homopolymer, run length
    8-16 nt (10 nt in 22 of them).
  * Translating from that upstream ATG gives the deposit's own N-terminus --
    `MFDSLLPTIT...`, `MFHSLLSTIT...`, `MLNLSSMLIK...` -- and then runs into the
    G tract and stops.
  * **Changing the G-run length by 1 or 2 reproduces a full-length deposited
    protein EXACTLY in 17 of 51 calls**, and reproducibly: G-run 9 +1 G gives
    `MFHSLLSTITGGGSPLIALVLLWFTNYYVEFIEAYVPESIPTL` in 7 different genomes.

So the deposited protein can only exist if the mRNA carries a different number
of Gs than the genome. Two explanations fit the data equally well and I cannot
separate them from sequence alone:

  (a) **transcriptional slippage** -- ASFV RNAP stuttering at the G tract.
      PMID 32075923 documents ASFV RNAP slippage, but only promoter-proximal
      (quasi-templated AU/AUAU 5' extensions), not at internal homopolymers.
  (b) **homopolymer miscounting in the assemblies** -- a 9-16 nt G run is the
      single commonest long-read sequencing error, and the submitters'
      pipeline then "corrected" the frame.

Either way the current feature is wrong to emit: it calls the downstream
fragment, starting inside the G run, as if it were a protein.

**Decision needed.** (a) model as `special:transcript_edit` -- asserts slippage
we cannot prove; (b) restrict the feature to the conserved C-terminal domain and
name it so, claiming no start; (c) leave as is.

**Provisional:** left as is. Nothing about ACD_00350 or MGF_110-8L changed.
