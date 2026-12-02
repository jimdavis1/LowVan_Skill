# Polyomaviridae LowVan build — notes (started 1 Dec 2026)

Scratch: `~/lowvan_scratch/polyoma` (env.sh there). Kit clone:
`~/lowvan_runtime/kit-polyoma` (private clone of main 75ea7a3b, so the running
Anelloviridae session's `kit-anello` is untouched). Test repo:
`~/lowvan_scratch/VA_polyoma` (real files). The session was held awake with
`caffeinate -dimsu -w <claude pid>`.

**Borrowed, not committed from here:** the Anelloviridae session's uncommitted
batch routing in `annotate/annotate_by_viral_pssm.pl` (`.routing_batch.fasta`:
one blastn per genome instead of one per reference file) and its
`make_panel.py` (`--exclude-ids`, `.contigs` lookup) were copied into this
checkout's working tree. They remain that session's work to push.

## 1. Intake

BV-BRC dump (`dump_api.py --family Polyomaviridae`): 16,071 genomes, 6,328
unique proteins; `check_dump.py` PASS. Contigs >= 1 kb fetched: 5,617.

Scope (`intake.py` -> `PolyMod.id_name_gs`; drops in `INTAKE_DROPPED.tsv`):

| reason | genomes |
|---|---|
| no genus and no LT deposit to assign one (mostly VP1/LT amplicons < 1 kb) | 813 |
| `sp.` with no ICTV binomial | 209 |
| no genus; nearest LT relative < 45% identity (scorpion, eel, divergent bat) | 76 |
| misfiled non-polyomavirus name (papillomavirus) | 2 |
| kept: Beta 13,004 / Alpha 1,051 / Gamma 507 / Delta 317 / Epsilon 78 / Theta 8 / Zeta 3 / Eta 3 | |

**Genus for genus-less named viruses by LT homology** (`assign_genus.py`):
ICTV demarcates genera on LT phylogeny, so the classifier is LT blastp against
every labelled genome's LT, best hit's genus, kept at >= 45% identity. 299
genus-less genomes carried an LT deposit; 233 were assigned.

**Four genomes relabelled** (`relabel.tsv`): BV-BRC files 1891754.54-57 (the
5,231-5,244 nt Chinese isolates) as *Epsilonpolyomavirus bovis*. They are
bovine polyomavirus 2: 99.76-99.84% nucleotide identity over 2.9-5.0 kb to
BPyV-2a 1561703.3, and no blastn hit at all to BPyV-1 FBS2 (1561702.18). BPyV-2's
LT places it in Alphapolyomavirus (57% to its nearest labelled LT).

## 2. Partition — five modules, measured

Annotator's own blastn settings, queries doubled (circular), 25 references per
candidate chosen largest-cluster-first at 70%, then routing measured against the
POOLED references of all candidates (`partition_scan.py`):

| module | complete genomes | routed | owned by own module | median margin |
|---|---|---|---|---|
| Alphapolyomavirus | 276 | 100% | 99.6% | 7,302 bits |
| Betapolyomavirus | 2,800 | 100% | 99.9% | 6,376 |
| Gammapolyomavirus | 149 | 100% | 100% | 7,583 |
| Deltapolyomavirus | 97 | 100% | 100% | 5,801 |
| Epsilonpolyomavirus | 22 | 100% | 100% | 3,510 |

The genera also differ in organisation (Alpha MT/ALTO/57kT, Beta agnoprotein and
the T'/truncT/17kT isoforms, Gamma's spliced late proteins, Epsilon's two-intron
LT and spliced sT), so the split is on both counts. **Deferred:** Theta (fish),
Zeta, Eta — 14 genomes, the same call Jim made for the small papillomavirus
genera.

Rep contigs (`build_rep_contigs.py --budget 25 --min-len 4500`, genomes with
< 1% ambiguous bases): Alpha 25 (cluster cover 83.2%), Beta 25 (98.4%), Gamma 16,
Delta 11, Epsilon 3 (100% each).

### Other modules' references carry polyomavirus sequence

A sample of 959 polyomavirus genomes against every rep contig in the runtimes
(471 + papilloma 183 + anello 236 + circo 50): `HIV1.2.dna` (11676.121725)
scores up to **976 bits** against 253 of them — an SV40 element, most likely a
vector, inside an HIV-1 reference. `Betapapillomavirus.19` (bandicoot
papillomatosis carcinomatosis virus 2, 210 bits), four `Dependoparvovirus`
(AAV) and two `Spumaretrovirinae` references (up to 345 bits) likewise. Genuine
polyomavirus routing scores are in the thousands, so best-bit routing is
unaffected; the HIV1 finding is reported for that module's owner, not edited
from here.

## 3. Literature survey (`lit/`)

`lit/LITERATURE.md`, `lit/probes.json`, 85 products re-translated from their
accessions (`lit/refs/lit_ref_coords.tsv`, 85/85 PASS: ATG, single terminal
stop, GT..AG at every junction read on the coding strand, published length),
59 PMIDs each confirmed by esummary (`lit/refs/pmid_register.txt`). One PMID I
wrote from memory for the Delta LT entry (20188641) was not in the register and
was removed before it reached a file.

What the survey changed:

* **No mature peptides, no cleavage, no frameshift, no readthrough, no editing
  anywhere in the family.** VP2 myristoylation is a lipid modification.
* **Three-exon products are common** — SV40 17kT, JCPyV T'135/136/165, BKPyV
  truncTAg, MCPyV 57kT, avian VP4 / VP4Δ, finch and crow ORF-X — and
  **Epsilonpolyomavirus LT itself crosses two introns** (Schuurman 1992, PMID
  1279101). The splice caller modelled one intron (§4).
* sT is collinear in most genera but **spliced in MuPyV/HaPyV and Epsilon**.
* **MCPyV has no VP3** (Schowalter & Buck 2013, PMID 23990782) — its "VP3"
  deposits are removed from the collection.
* **ALTO is collinear; MT is spliced** — separate features. ALTO is restricted to
  the Almi clade of Alpha.
* Agnoprotein is established for SV40, BKPyV and JCPyV only.
* Left out on the literature: SV40-type VP4 (contested), superT (not writable
  as a join), tiny T / 21kT (RNA only), SELP (database-only).

## 4. The splice caller now handles N introns (kit change)

`get_splice_variant_features.pl` took one SD/SA pair per reference. A reference
header may now carry several pairs in 5'->3' order:

    >id SD:a-b;c SA:d-e;f SD:g-h;i SA:j-k;l

Windows are pooled **per junction index** and matched exactly at every junction;
exons are cut from the alignment by column; the product's first stop must lie in
the last exon (the N-intron form of "exon 1 may carry no stop"); location is one
tuple per exon. A one-pair reference never enters the new code path.

**Regression:** old vs new caller on 43 annotated GTOs across Circovirus,
Cyclovirus, Orthohepadnavirus and ten papillomavirus modules — byte-identical
feature sets, including 31 single-intron splice calls. **Behavioural check:**
SV40 17kT on 1891767.210 called as
`5163..4918 (246) + 4571..4425 (147) + 3679..3665 (15)` = 135 aa + stop, the
exact coordinates of Zerrahn 1993 (PMID 8223482).

`gen_module_json.py` now passes `splice_id` / `splice_cov` through (it dropped
them; Papillomaviridae re-applied them by hand after every regeneration).

## 5. Splice references — literature only

Panels were drawn FIRST and every panel genome and anchor accession is excluded
from every reference set (§6), so the panel stays held out.

**Pass A** (`splice_probe/extend_anchor.py`): the literature anchor's genomic gene
region (ATG..stop, introns included) blastn'd against each genome; every site
mapped through the alignment; the paper's dinucleotides required at every
junction; product translated and required to be Met-started, stop in the last
exon, within 10% of the anchor's length and >= 80-85% identical to it.

**Pass A2, LT only** (`splice_probe/extend_windows.py`): the same anchors carried
SITE BY SITE — start, donor and acceptor windows (+-120 nt) aligned separately,
window identity >= 45%, same checks on the product. Where both reach, A2
reproduces pass A's junction **53/53**.

**Withdrawn, and why.** Pass B (`build_splice_refs.py`, nearest GT..AG to the
tblastn HSP ends) put the acceptor wrong on divergent genomes: tblastn starts the
exon-2 HSP after a divergent low-complexity stretch, and **130 of 136** products
disagreed with the genome's own deposit, by up to 131 residues. Pass C (acceptor
= most upstream in-frame AG, then by polypyrimidine-tract strength) reproduced
the literature-extended junction in only **19 of 53** genomes where it is known.
A transitive chain (reached genomes as anchors for their relatives) reached 3
more genomes in round 1, one of which disagreed with its deposit. **A junction no
literature anchor reaches is therefore not invented**: those genomes carry no LT
reference and LT is not called on them (stated limit, §07 of each audit).

| module | LT references | complete genomes reached | not reached |
|---|---|---|---|
| Beta | 1,092 | 2,082 of 2,800 | 716 (WU/KI and non-primate betas) |
| Alpha | 68 | 107 of 267 | 160 (bat, rodent, other non-anchor alphas) |
| Gamma | 68 | 113 of 153 | 40 |
| Delta | 32 | 38 of 84 | 46 |
| Epsilon | 7 | 7 of 10 | 3 |

**Independent check against each genome's own deposit** (`verify_refs.py`,
corroboration not authority): Beta LT 967 exact / 3 differ; Alpha LT 61 / 0;
Delta 31 / 1; Gamma 51 / 17; Epsilon 4 / 2; ORF-X 17 / 0; VP4Δ 24 / 1; Epsilon sT
5 / 0. Every disagreement was read:

* Gamma (17, all BFDV): those deposits splice to a different acceptor, 12
  residues shorter; the references follow NC_004764 / Luo 1995 (PMID 7844527).
* Epsilon (2): the deposits are TWO-exon; the paper (PMID 1279101) maps three.
* HaPyV spliced sT (2): deposits end differently from the verified anchor.
* Beta (1): one residue at the junction; Delta (1): the deposit lacks its Met.

In every case the reference follows the paper.

## 6. Panels

`make_panel.py --per-species 3 --max 80 --min-len 4500 --seed 7`, holding out
rep-contig genomes and every literature-anchor accession (`panel_exclude.ids`):
Alpha 80, Beta 80, Gamma 33, Delta 19, Epsilon 10.

## 7. Collections and the two gates

Shared core rules (`lib/poly_rules.py`); module accessory rules: ALTO (Alpha),
AGNO (Beta). Spliced-product deposits go to NOT_MODELLED pointing at their splice
features; ALTO and agnoprotein deposits outside their literature range likewise.

* **Gammapolyomavirus "putative X"** — one submitter set names every protein
  "putative"; those species sit below the 80% rescue floor. The kit rescue
  adopts by best hit across collections, and for nested forms that is wrong
  (a VP3 scores higher against VP2: 9 "putative VP3" went to VP2 in a dry run).
  `lib/putative_rescue.py` adopts into the NAMED collection only, gated on that
  collection's length window and >= 35% identity to it: 61 adopted, 1 refused
  (719 aa "LT"). Profiles still cluster at 80%.
* Literature species filters after the rescue (`lib/species_filter.py`): 5 MCPyV
  "VP3" removed; 23 agnoprotein deposits from species other than SV40/BK/JC
  removed.
* Single outliers dropped with reasons (`lib/drop_members.py`, removed sets in
  `mod/<M>/filtered/`): one 307 aa coypu sT; four 48-53 aa JCPyV agnoproteins
  (literature 71 aa); three Epsilon exon-1-only sT deposits.
* Protected pairs VP2/VP3 and LT/ST in every module, with the evidence in
  `protected_pairs.README`.

LENGTH_AUDIT and BIN_AUDIT: **Unresolved 0 in all five modules.** Literature gaps
(step 2b): every probe accounted for; 57kT, 17kT and T' have zero deposits
anywhere and are built from literature junctions (`--allow-absent`), SV40-type
VP4 absent and deliberately not carried.

## 8. Minor isoforms are restricted to the species they are demonstrated in

Extension by alignment carried JCPyV T' junctions onto BKPyV, where T'135 then
called on the same coordinates as BKPyV's own truncTAg (both 137 aa). Each of
these isoforms is named per species in the literature, so references for 17kT
(SV40), T'135/136/165 (JCPyV), truncTAg (BKPyV), 57kT (MCPyV), MT and spliced sT
(MuPyV, HaPyV), avian VP4/VP4Δ/agno-2a/2b (BFDV) and ORF-X (goose, crow, finch)
are kept only from those species (`lib/restrict_refs.py`; removed sets in
`splicework/restricted/`). T'135 and T'136 lost 544 and 553 BKPyV references.

## 9. Cutoffs, measured from the annotator's trace

Half the lowest genuine panel call, capped at 500, features with < 5 calls left
alone (`lib/derive_cutoffs.py`, applied after every JSON regeneration by
`lib/apply_cutoffs.py`). Generated floors were 25-60 bits; measured cutoffs run
58-309 (VP1 204-309, sT 58-106, VP2 104-251, VP3 66-145). Two overrides, both
from a measured gap:

* **AGNO 110.** SV40/BKPyV/JCPyV agnoproteins score 119.8-141.8; the homologous
  ORFs of SV12, baboon, chimpanzee and cercopithecine polyomaviruses 98-100.5;
  sea otter polyomavirus 35 (a 404 aa misfire). Agnoprotein is established for
  the three species only (PMID 6262654, 22726243), so the cutoff sits in the gap.
  The relatives' ORFs may be real; no paper shows the protein.
* **ALTO 98.** Demonstrated MCPyV 496-507 and TSPyV 276-281; species with their
  own deposited ALTO 102-431; MuPyV 39 and HaPyV 82-91 -- the two species where
  that frame encodes the SPLICED middle T -- and stray hits <= 94 fall below.

## 10. ALTO was built without the species that defines it -- twice

1. **No explicit window**: the engine derived one from the modal length and
   parked the 248 aa MCPyV ALTO (and four others) in `ALTO.outliers.fasta`.
   Window set to the literature's 90-300 aa (MCPyV 248, TSPyV 131).
2. **One deposit per species, none within 80%**: no cluster formed for MCPyV or
   TSPyV even with the window fixed (the leftover pass reported 16 clusters of
   one). ALTO is an alternative-frame protein and, like TiLV S9-F3 and okavirus
   px, is essentially absent from the deposits. Extracted from the genomes at
   the literature coordinates (`extend_anchor.py`, zero junctions): 27 distinct
   MCPyV, 4 TSPyV, 1 lung-cancer-associated PyV ALTO, appended after the rescue.
   ALTO now calls at 248 aa on MCPyV and 131 aa on TSPyV -- the published lengths.

Three 96-98 aa Rhinolophus "alternative large T" deposits, whose own species
deposit a 186 aa ALTO, were dropped as fragments.

## 11. Two string collisions the fold turned into silent deletions

`fold_circular_features.pl` groups calls by function string and drops a call
wholly inside a longer call of the same group. Agno-2a, agno-2b and ORF-X all
carried "Uncharacterized lineage-specific protein"; agno-2b shares agno-2a's
first exon, so it was emitted by the splice caller and then **deleted by the
fold on every BFDV genome** (0 of 5 called). The strings now carry the names the
literature and the deposits use -- "Uncharacterized lineage-specific
agnoprotein 2a / 2b", "Uncharacterized lineage-specific ORF-X protein" (the
Circovirus ORF5 form) -- and agno-2b calls 5 of 5. ST and ST_SPLICED share
"Small T antigen (PP2A-binding)" deliberately (one protein, two gene
structures); they never co-occur on a genome. The panel's per-annotation call
rate reports them together, so ST_SPLICED reads "100%" in that table; the
per-feature table (`qc10/calls.*.txt`) is the true count.

## 12. Panel findings that are genome defects, not profile gaps

copy_num (`lib/apply_copynum.py`, measured >= 85%): Beta/Gamma/Delta ST, VP1,
VP2, VP3; Alpha VP1, VP2 only (sT is spliced in MuPyV/HaPyV; MCPyV has no VP3);
Epsilon VP1-3. The poor flags it produces were each read:

* Beta VP2, 10 genomes (squirrel, hare, one bat): the hare panel genome reads
  VP2's first ~70 residues in a different frame from the rest (an indel; a
  non-panel hare genome is collinear) and the squirrel submitters' own VP2
  deposits do not map collinear onto their own genomes. No intact VP2 ORF, so
  the flag is correct. 42 single-sequence VP2 profiles (`--min-seqs 1`) were
  added anyway and recovered Pipistrellus VP2 on 2 of 3 genomes, 0 duplicates.
* Alpha VP1, HPyV14 2734294.4/.5: VP1 straddles the deposit origin and the
  submitter annotated no VP1 -- consistent with a broken circular junction.
* Alpha VP2, HaPyV 1891729.4: no initiator ATG; require_met_start refuses it.

## 13. Stated limits found on the panel

* **VP3 is called on MCPyV**, which encodes none (PMID 23990782): its VP2 carries
  an internal Met at the VP3 position and scores 338 bits against genuine VP3s
  of 153-481. No cutoff separates it; a PSSM cannot be species-gated.
* **sT read-through on two species**: raccoon PyV and *Alphapolyomavirus
  mischreibersii* sT calls run 903 / 369 aa -- the collinear sT frame has no stop,
  which suggests a spliced sT as in MuPyV; no paper maps it, so no reference.
  One *panos* genome's own sT deposit is 838 aa (an indel removes the stop).

## 14. Met-start curation (step 4)

`check_met_start.py`: Alpha VP1 cluster 1 began **82 residues** into its members
and cluster 3 four in; Beta ST cluster 16 began at Ser. Cause: MCPyV VP1 is
deposited from at least six different starts (423 aa x28 -- the literature's
HM355825 length -- and 372, 381, 356, 341 ... from internal Mets), and the mix
made the low-occupancy trim cut the alignment back past the initiator. Called
VP1 then began at an internal Met: MCPyV 361 vs 423 aa, chimpanzee PyV 313 vs
396. Remedy (`lib/drop_suffix_forms.py`): drop any member that is an exact
C-terminal substring of a longer Met-initiated member of the same species.

## 15. Misfiled Epsilon genome, bisulfite records, and an origin-crossing test

**1891754.36 ("Epsilonpolyomavirus bovis A-0V-1-A") is a Betapolyomavirus**:
96.7% nt over 3.6 kb to Polyomavirus bos5168 (3117295.3, LT 68% to Beta), no
blastn hit to BPyV-1. As `Epsilonpolyomavirus.3.dna` it captured bos5168 at
5,105 bits and called nothing on either genome -- a dead slot. Relabelled; the
Epsilon references rebuilt without it (2 references, 20/20), old set kept in
`Rep-Contigs.replaced/` with a README.

**Eight BK/JC records contain no cytosine** (10632.1353/54/56/57,
1891762.707/710/713/714; FV accessions): bisulfite-converted patent
sequences. They routed and called nothing. Dropped at intake (C or G < 2%).

**Multi-intron call across the circular origin.** SV40 1891767.210 rotated so
position 1 falls inside 17kT exon 2, then run through the whole pipeline
(double, annotate, splice, fold, quality). Expected in the new numbering
664..419 + 72..1/5243..5169 + 4423..4409; called exactly that (exon 2 as two
pieces, 72 + 75 nt), 135 aa + stop, identical to the unrotated genome; LT on the
same genome 708 aa with exon 2 split across the origin; genome Good, no flags.
The fold writes some coordinates as strings beside integers -- pre-existing
fold behaviour, not touched here.

The coverage audit waited behind a voucher gate (`run_step11.sh`: below 250k)
while another session's run held 330-375k; it launched at 139,833.

## 16. Curator decisions, 1 Dec 2026

Three open questions settled by the curator and recorded in each module's
`LITERATURE_GAPS.md` and in section 07 of the coverage audits (republished the
same day; only those sentences changed):

1. **Large T stays literature-only** in every genus. Junctions are carried from
   published maps by window alignment; a genome's own GenBank join is never used.
   Genomes no published junction reaches get no large T call.
2. **VP3 on MCPyV is accepted as a stated limit.** No cutoff separates the MCPyV
   VP2 internal-Met region (338 bits) from genuine VP3 (153-481 bits).
3. **The agnoprotein cutoff stays.** Agnoprotein is claimed only in SV40, BK and
   JC; relatives' homologous ORFs (98-100.5 bits) are added if a paper shows the
   protein.

Also on 1 Dec: `annotate/tests/splice_multi_intron/run.sh` guards the
multi-intron splice caller (SV40 17kT across the origin). It fails on any copy
of the caller older than fe6031c4, which is what the Anelloviridae checkout holds
uncommitted; that session was told how to merge (keep main's side of the one
conflicting hunk) and to run the test afterwards.

