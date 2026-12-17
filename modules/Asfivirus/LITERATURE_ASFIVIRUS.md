# Asfivirus — special features from the literature

All PMIDs below were retrieved from NCBI eutils during this build and carry
their titles; none is recalled from memory. They are written to the JSON as
`PMID_claude_generated`, never `PMID`.

## 1. Mature peptides — polyprotein cleavage (BUILT, 8 features)

ASFV is the first DNA virus shown to use polyprotein processing as a gene
expression strategy (PMID 8335009, EMBO J 1993). Two polyproteins are cleaved
by the viral cysteine protease pS273R at the consensus **Gly-Gly-X**.

| parent | product | parent coords | aa | evidence |
|---|---|---|---|---|
| CP2475L (pp220) | p5   | 2..44     | 43   | sites PMID 30185597; products PMID 8335009 |
| CP2475L (pp220) | p34  | 45..368   | 324  | " |
| CP2475L (pp220) | p14  | 369..522  | 154  | " |
| CP2475L (pp220) | p37  | 523..893  | 371  | " |
| CP2475L (pp220) | p150 | 894..2475 | 1582 | " |
| CP530R (pp62)   | p15  | 2..158    | 157  | sites PMID 30185597; products PMID 12438573 |
| CP530R (pp62)   | p35  | 159..463  | 305  | " |
| CP530R (pp62)   | p8   | 464..530  | 67   | " |

Coordinates are UniProt-curated (Q08358 pp220, Q65179 pp62) and agree across
five isolates each (BA71V, Ken, Mal, Pret, War).

**Two independent validations, neither fitted to the answer.**
1. The four pp220 and two pp62 cleavage sites were each predicted by listing
   every Gly-Gly dipeptide in the Georgia 2007/1 sequence BEFORE the UniProt
   coordinates were read. All six landed exactly on a curated site.
2. Each collection member is cut at its OWN Gly-Gly within +/-30 residues of
   the curated site, not at a fixed coordinate. 52 of 63 pp220 members and
   31 of 41 pp62 members cut cleanly; the rest were dropped, not guessed.
   Every resulting median length reproduces the curated chain length exactly.

## 2. Selenoproteins — NONE (measured negative)

A sweep of all 821 reviewed UniProt entries for taxid 10497 returns zero
non-standard residues: no selenocysteine, no pyrrolysine. A PubMed search for
ASFV selenoprotein/selenocysteine returns zero records. This is a measurement,
not an assumption.

## 3. Transcript editing — NONE found

A PubMed search for ASFV RNA editing / transcript editing returns zero
records. ASFV transcribes in the cytoplasm with its own machinery and no
editing activity is described.

## 4. Splicing — ONE documented candidate, NOT built

PMID 39066221 (Viruses 2024) reports that the distal promoter of B438L also
drives an **alternatively spliced B169L mRNA (mRNA2)** encoding a truncated
pB169L spanning **amino acids 92-169**.

Not built, for three reasons, each of which should be revisited if Jim wants it:
  * the junction coordinates are not in the abstract, and a splice feature
    cannot be built without them (de-novo junction calling across divergent
    genomes fails: 130/136 wrong, see the Alphaherpes work);
  * the evidence is a promoter-reporter/transfection system in HEK293T cells,
    not a demonstration of the spliced product in infected swine macrophages;
  * the product is a C-terminal in-frame portion of B169L, so a PSSM for it
    would be indistinguishable from a truncated B169L call and would collide
    with the parent.

Faustovirus E12, an asfarvirus relative, does show complex capsid-gene
splicing (PMID 30487777) — out of scope for an Asfivirus module, but it means
"this family does not splice" is NOT a safe general claim.

**B169L -- resolved 17 Dec, and it is NOT a coding splice.** Cackett 2020
(PMID 32075923) reports an alternatively spliced B169L mRNA encoding tpB169L
(aa 92-169). Cao 2024 (PMID 39066221) shows the B438L distal promoter, which
lies inside B169L, drives that transcript, and tests it by mutating "the second
ATG in B169L". Residue 92 is Met in every collection member and is that second
ATG; the B169L CDS is a continuous 495 nt ORF translating base-for-base to the
deposited protein. The splice is in the transcript's 5' region and does not
interrupt the ORF -- the short protein is an internal-Met start. No
`special:splice` feature. 0 of 704 deposits carry the short form. See D9.

## 5. Signal-peptide mature forms — RESOLVED (D8), shipped

Signal peptides ship as `mat_peptide` features, `<PARENT>_SP` and `<PARENT>_MAT`.

**There is no experimentally documented cleavage site in this family.** Both
candidate "documented" sources fail on inspection:

1. The UniProt/PMID 30279544 sites — MGF 110-1L (1..26), 110-2L (1..31),
   110-4L (1..28), 110-5L (1..28) — carry evidence code ECO:0000255, i.e. they
   are themselves sequence-model predictions, not experiments. They also cut
   after acidic residues (110-5L position 28 is Glu), which signal peptidase
   does not do.
2. The GenBank `mat_peptide` rows on FN557520 are genuine N-terminal trims that
   run to the protein C-terminus (my earlier note that they were "ordinary genes
   recorded under the mat_peptide key" was wrong), but they are not signal
   cleavages: A118R cuts after Pro (forbidden at -1), H233R after Leu at only
   13 aa, I226R at 16 aa, I329L at 62 aa. SignalP 6.0 scores three of the four
   OTHER with p > 0.98.

So the skill's "a documented cleavage site beats a prediction" rule has nothing
to invoke here, and SignalP 6.0 is the evidence. It is also chemically right
where the propagated annotation is not: on MGF 110-5L it cuts
`...LASQVSS | QLVGQ`, small residues at -3 and -1, a textbook site.

Method: SignalP 6.0 (eukarya, fast) was run on every member of every CDS
collection (488 sequences), not just on the master, and each member was cut at
its own predicted site, so `_SP` + `_MAT` sum to the precursor by construction.
Features were kept only where SignalP called SP in >= 85% of members.
