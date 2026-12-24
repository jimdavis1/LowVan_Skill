# Dicistroviridae — known issues and pitfalls

Written 24 Dec 2026, when `Dicistroviridae_G0` and `Dicistroviridae_G1` shipped.
Everything here is a measurement made during the build, kept so the next person
does not have to re-derive it. The full reasoning, with the numbers, is in
`DECISIONS_FOR_JIM.md` in the build tree (D1–D10); this file is the short form
plus what to watch out for.

## 1. The modules are cut on the ROUTING graph, not on protein identity

A partition made on 19 Dec 2026 cut twelve groups at 0.30 **protein** identity.
Every one of the twelve reported exactly **two** core clusters — so it was
separating divergence classes, not genome organisations, and it is not what
decides module membership.

Re-measured with `route_groups.py` at the annotator's own blastn settings
(cut at 150 bits): 953 contigs, 847 kept, 394 exemplars, 93 components.

| group | exemplars | genomes | refs | routed |
|---|---|---|---|---|
| G0 | 186 | 415 | 10 | 100% |
| G1 | 51 | 191 | 4 | 100% |

Two components hold **606 of 847 genomes (71.5%) on 14 references**. The other
~241 genomes — eight small groups (2–9) plus 69 singletons — are a **documented
gap**, not a defect. Family coverage is 58.0% of exemplars routed (262 of 452).

**Pitfall:** do not re-cut this family on protein identity. G0 spans three
genera (*Aparavirus*, *Triatovirus*, *Cripavirus*) that routing links and
identity does not.

## 2. Triage bins split by annotation string — merge by homology, never by string

In the 19 December collections, `RNA_HELICASE` (71 genomes) and
`RNA_DEPENDENT_RNA_POLYMERASE` (53) shared **zero** genomes and both had a
median near 2,000 aa. One gene, two submitters' vocabularies. Same shape in old
G2.

The shipped build merged 31 bins (G0) and 8 (G1) into **two features** in three
passes: motif seeds (RdRp `[YSCGF]GDD`, SF3 Walker A, 3C-like `G.CG`),
placement of the rest by blastp against those seeds, then a length gate against
the **seed** median.

**Pitfall:** motif alone is wrong. The N-terminal half of ORF1 has lost the
RdRp, so it reads as motif-free and the motif rule files it as a capsid.
`1955144.112.peg.2` (1,095 aa, no GDD, no Walker A) hits ORF1 at 38% identity
over residues 1–520, 363 bits. **Nine members** were mis-filed by motif alone.

## 3. TWO GENOMES CARRY THE REVERSED GENOME ORGANISATION

Measured by tblastn of the collections against the nucleotide contigs, with the
fused deposits excluded from the query:

| genome | name | capsid | replicase | order |
|---|---|---|---|---|
| 1955144.329 | *Dicistroviridae sp.* ASYGC15_17/1 | 6308–8860 | 1181–8149 | normal |
| **2936551.3** | *Red mite dicistrovirus 1* | **788–3034** | **5867–8443** | **REVERSED** |
| **3083295.3** | *Jingmen bat dicistrovirus 5* | **759–2999** | **4452–8402** | **REVERSED** |

This is the class PMID 37125908 (Zhang *et al.* 2023) called *"candidate
picornaviruses with reversed genome types ... require further investigation."*

It does not break the module — LowVan calls by profile, not by position.

**Pitfall:** any rule that assigns a dicistrovirus feature **by position** is
wrong. The shipped build deliberately uses none.

## 4. The bin audit reports SPLIT on both features; that is expected

`audit_bins.py` on G0: `ORF1` 4 groups, largest 41%; `ORF2` 10 groups, largest
32%. Both read as "more than one protein." They are not — they are divergence
classes of one gene across three genera. Three measurements say so: one member
per genome with **zero surplus** across 637 (G0) and 245 (G1) members; motif
content uniform within a feature and absent from the other (96–100% vs 0–1%);
and the audit itself closes at **Unresolved: 0**.

**Pitfall:** do not split on this finding. Splitting G0 by genus would mean
three modules where routing says one.

## 5. ORF2 is built with the Met-start switch OFF — on purpose

The structural polyprotein is translated from the **intergenic** IRES without
initiator Met-tRNA, at a non-AUG codon: `CAA` (glutamine) in *Plautia stali
intestine virus* (PMID 14581537), a non-AUG codon in the A site in IAPV (PMID
22247292). ORF2 deposits begin with M in only 90.3% (G0) / 79.3% (G1).

**Pitfall:** turning `require_met_start` on for ORF2 would reject the published
mechanism.

## 6. ORF1 KEEPS the Met-start gate, and it refuses 47 genomes

ORF1 is called on 90.8% of routed genomes. 47 genomes produce a high-scoring
call (one at **3,718 bits** against a cutoff of 337) that the Met gate then
discards.

This was checked, not assumed. ORF1 comes from the **5′UTR** IRES, a type III
IRES that *"promotes direct recruitment of the ribosome on the cognate viral AUG
start codon without any scanning step"* (PMID 28911115). ORF1 deposits begin
with M in **98.2%** (G0) / **98.5%** (G1).

The 47: **all 47** have no upstream in-frame Met before a stop; **31** begin
within 3 nt of the contig edge (one at position 2) — the AUG is off the 5′ end
of the record; 15 begin well inside, and their own deposits also start at a
non-Met residue.

**Decision: keep `require_met_start: 1`.** `start_to_met` is NOT an alternative
— it rewrites the first residue to `M`, fabricating the residue in question.

**Consequence:** with `copy_num: 1` these genomes are flagged *"missing
essential feature."* That flag is correct; they are records from which a
complete replicase cannot be read. Do not "fix" the flag count by relaxing the
gate.

## 7. ORFx is real and is NOT declared

A short ORF overlaps the capsid in the **+1 frame** in a subset of the family,
translated from the same IGR IRES (PMID 22247292), ribosomes bypassing 37 nt to
the +1-frame 13th non-AUG codon (PMID 30418631). A stop placed in ORFx but
synonymous in frame 0 **attenuates the virus**, and the IAPV protein binds
honey-bee gut proteins (PMID 40019274). The product is real.

It is not declared because it is nested in the +1 frame of a declared feature
(the same-stop rule; nested products are opt-in per module), it is present only
in a subset (honey bee viruses and CrPV), and **no deposit in this dump carries
it as its own CDS**, so there is no collection to build from.

**Open item, parked for Jim.**

## 8. 40 calls of 1,127 (3.5%) fall outside the declared length window

`min_len`/`max_len` feed the quality step; they are not a bound on the caller.
G0 ORF1 9/379, G0 ORF2 24/396, G1 ORF1 **0**/165, G1 ORF2 7/187.

The overlong ones are not scattered: the worst are the fused-deposit genomes of
§3 — `3083295.3` emits a 2,596-aa *Structural polyprotein*, `2936551.3` 2,593
aa, against a 610–1068 window. The cause is `downstream_ext: 1` scanning to the
stop where the two cistrons sit in one open frame. The quality step catches
every one (27 too long, 13 too short).

**Left as-is and reported.** Narrowing `downstream_ext` would shorten legitimate
calls across the other 1,087. Genome-map exemplars were chosen from **in-window**
genomes.

## 9. Gene symbols NS and P1

From the literature, not invented: Sánchez-Eugenia *et al.* on Triatoma virus
(PMID 25304655) uses exactly `NS` and `P1`, and shows P1 is not processed at all
unless NS is co-expressed, because the protease that cuts it is in ORF1.

The annotation strings `Nonstructural polyprotein` and `Structural polyprotein`
are already in the kit vocabulary (Matonaviridae, Togaviridae, Hepeviridae), so
this module adds **zero new strings**. `gene_symbol` is per-taxon, so the
symbols those other rows carry are irrelevant here.

**Pitfall:** `gen_module_json.py` **resets `gene_symbol` to the feature key and
drops hand-set fields on every regeneration.** Any regen must be followed by
re-applying `gene_symbol`, `require_met_start` and `PMID_claude_generated`.

## 10. Every citation in this module is Claude-found

All PMIDs sit in `PMID_claude_generated`, none in the curated `PMID` field. The
bare `PMID` field means a human read the paper. Nobody has yet.

Papers the build rests on: 28366189 (ICTV profile), 14581537 (PSIV CAA start),
22247292 (IAPV IGR IRES, ORFx), 30418631 (CrPV ORFx bypass), 25089704 (both
frames from one IRES), 40019274 (IAPV ORFx function), 19537993 (HoCV-1 capsid
order CP2–CP4–CP3–CP1 and cleavage sites), 25304655 (TrV NS/P1), 37125908
(reversed genome organisation), 28911115 (5′UTR type III IRES, direct AUG
recruitment), 19889774 (two-IRES architecture).
