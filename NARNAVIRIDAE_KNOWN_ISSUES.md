# Narnaviridae — known issues and pitfalls

Written during the build, 24 Dec 2026. Everything here is measured on this
dump unless it names a paper.

## 1. Routing does not partition this family — the reference budget does

The usual partition is "one module per routing component, merge where the
budget allows". That is not available here. 1,004 exemplars (1,223 contigs
de-duplicated at 95%) fall into **397 blastn components** at the annotator's
own settings cut at 150 bits. The largest holds 39 exemplars; **290 are
singletons**, and **378 of the 397 are routed by a single reference**.

The whole family needs **420 references**; at the 25-per-module budget the
floor is **ceil(420/25) = 17 modules**, and that is what was built.

Two consequences a later builder must not fight:

* **A module here is a routing bucket, not a clade.** The module name claims
  nothing about relatedness, and a feature's length window spans the family
  rather than a lineage.
* **Merging modules buys nothing.** One feature key carries many PSSMs —
  `build_features.py` builds one profile per cluster — so a module holding
  several divergent RdRp lineages still declares **one** `RDRP` feature.
  Homology is not the limit; references are, because a component that brings
  no reference cannot be routed at all.

The only lever is the reference budget. Raising it above 25 is the only way to
get fewer modules.

## 2. Pack the components by deposited protein, not by protein family

The first partition kept protein-family order, so related components sat
adjacent. It failed on a measurement: every protein-poor component landed at
the tail and **two modules came out with zero deposited proteins** — nothing at
all to build a profile from.

`nar_partition.py` now deals components out so the deposited proteins are level
across the modules, inside the same reference budget. Every module holds 59–87
genomes and 74–123 proteins. This costs nothing in routing: the components are
disjoint at 150 bits by construction, so a contig can only be routed by
references from its own component, and a component lies wholly inside one
module.

**Check for this after any re-partition**: a module with `bins=0 seqs=0` is the
symptom, and it is silent until `build_features.py` runs.

## 3. Homology can never find the ambigrammatic reverse ORF — the contig can

An ambigrammatic reverse ORF shares no amino-acid sequence with the gene it
overlaps, by construction. Best blastp between `Narnaviridae_G0`'s RdRp bin and
its reverse-ORF bin is **22.7 bits** — indistinguishable from noise. Every
string-based and homology-based binding step will therefore call the reverse
ORF an unrelated uncharacterized protein.

What settles it is **tblastn placement of both proteins on their own genome's
contig**:

| genome | RdRp span | the other protein |
|---|---|---|
| 2562539.3 | 214 → 3,300 | **3,315 → 205** |
| 2562539.49 | 54 → 3,137 | **3,068 → 45** |
| 2562539.5 | 7 → 3,144 | **3,159 → 52** |
| 2562539.50 | 54 → 3,137 | **3,068 → 45** |

Opposite strand, essentially the same span, 100% identity to its own contig.
`nar_antisense.py` does this family-wide; the screen found **5 antisense bins,
57 proteins** (`G0/UNC1` 45, `G0/UNC2` 4, `G0/UNC3` 2, `G7/UNC1` 3,
`G15/UNC1` 3), bound as `REVERSE_ORF`.

**Do not screen for this with blastp, and do not accept a same-strand bin as
antisense on length similarity alone.** Ten other bins are the same length
class and sit elsewhere on the contig on the same strand — see §4.

## 4. `putative capsid protein` in a family whose literature denies a capsid

The dump deposits 19 `putative capsid protein` and 7 `coat protein` strings,
surviving into `G11`, `G14` and `G16`. The yeast narnavirus work (PMID
25048081, model-found) is explicit that the virion is a ribonucleoprotein of
the genome and its own polymerase and nothing else.

Measured: they are **not** the reverse ORF — all place elsewhere on the contig,
same strand, away from the RdRp. They are a real, separate gene. They ship as
`UNC1`…`UNC3`; the deposited strings are preserved on the string-collapse page.

The likely explanation, if anyone chases it, is that those contigs are
ourmia-like rather than narnavirus (ourmiaviruses do have a coat protein, and
their RdRp is closest to Narnaviridae — PMID 28284246). That is a routing
question, not a naming one.

## 5. A failed feature build leaves its work in a hash-named directory, and the leftover step then cannot find it

`build_features.py` names its output directory after the feature key only once
a profile is built. When no mmseqs cluster reaches the member floor, the
directory keeps its hash name, the key directory holds nothing but
`BUILD_PARAMS`, and `build_leftover_pssms.py` then reports

    no Leftover_Seqs.aa in .../Alignments/<Module>/<KEY>

even though `Leftover_Seqs.aa` exists, in the hash directory, holding every
sequence. **The feature is then declared with no profile and reported missing
on every genome.**

This hit **8 of the 36 features** here, `Narnaviridae_G6/RDRP` among them —
52 sequences, 45 mmseqs clusters at 80% identity, not one reaching the floor.

`nar_fixdirs.py` repairs it: match each hash directory to its key by the
sequence set of its own `<hash>.fasta`, move the contents into the key
directory, re-run the leftover builder, and fall back to `single_seq_pssms.py`
where even a cluster of two does not exist. After the repair all 36 features
carry at least one profile (145 in all).

**Check `ls Alignments/<Module>/` for hash-named directories before the JSON is
generated.** A module whose feature list and profile list disagree installs
cleanly and fails silently.

## 6. The member floor is exclusive — `-m 2` needs THREE members

`params: {"m": 2}` is set on every feature here because the modules are
protein-poor. It still is not enough for a family this divergent: see §5.

## 6a. A lineage represented by ONE deposited protein gets no profile at all

This is the same defect as §5 one level up, and it is the larger of the two.
`build_leftover_pssms.py` by default needs a cluster of **two**, so in a family
of 397 routing components where 290 are singletons, a lineage with one
deposited protein has its protein sitting in the collection and **nothing
searching for it**.

Measured on the probe over all 1,223 contigs at bit 40 / coverage 0.40:

| | |
|---|---|
| called at least one feature | 727 |
| routed, but no profile above threshold | **272** |
| — of those, contributed a collection member | **99** |
| — of those, contributed nothing to any collection | 176 |

The 272 are routed correctly — the stderr records the rep-contig match, often
at thousands of bits — and then nothing in their own module reaches them.

The fix is `build_leftover_pssms.py --min-seqs 1` on every module and key: one
profile per leftover group, groups of one included. That takes the family from
145 profiles to roughly 700 (`Narnaviridae_G6/RDRP` alone goes 7 → 52, one per
sequence). **Its cost is search time**, since a contig is searched against all
of its module's profiles, and **the cutoffs must then be re-measured on a fresh
probe** — a single-sequence profile scores its own sequence far above anything
else, so an inherited cutoff is meaningless.

The 176 that contributed nothing cannot be reached this way and are a declared
gap: no protein was ever deposited for them.

**What the expansion actually bought.** A second probe over the same 1,223
contigs, at 687 profiles with the Met gate off (§9), scored 1,221 genomes:

| | probe 1 (145 profiles, Met gate on) | probe 2 (687 profiles, gate off) |
|---|---|---|
| good | 727 (59.5%) | **1,091 (89.4%)** |
| poor | 0 | 0 |
| no features called | 494 (40.5%) | **130 (10.6%)** |

Of the 494 that called nothing, 364 were recovered. The 130 that remain are
close to the 176 that never contributed a protein, which is the floor this
family allows: a lineage that deposited no protein cannot be given a profile.
`RDRP` is called on 99.6% of the 1,091, and earns `copy_num: 1` in thirteen of
the seventeen modules — G0 (75.9%), G2 (83.1%), G11 (83.8%) and G14 (80.9%)
fall below the 85% floor and ship without it.

The search cost was far smaller than feared: 687 profiles ran at essentially
the rate of 145 (~6.3 genomes/min at `--jobs 8` on ten cores), because the
per-genome cost is dominated by the blast against the rep contigs and by
process setup, not by the profile count.

## 7. `uniq.id_ann` names one fig id per md5 — join through the md5

Every per-module slice of the dump (`nar_dumpslice.py`, `nar_oldanno.py`,
`nar_syn.py`) has to map fig id → md5 → annotation. Reading `uniq.id_ann`
directly as a fig-keyed table silently drops every member whose sequence is
represented by a different fig, and the symptom is a synonyms table or a
rarefaction input full of blanks. With the md5 join, 0 of 1,371 members are
unmapped.

## 8. Robin is not in this build

44 genomes carry a `putative Robin` protein — Culex narnavirus 1's second,
0.8-kb segment. **None of those 44 has a contig in `Contigs/`**, so not one is
in any module. Nothing here declares Robin and nothing should until the contigs
are fetched.

This is also the only thing that saved the family from the Chuviridae segment
trap (`CHUVIRIDAE_KNOWN_ISSUES.md` §1, §11): had the Robin contigs been
present, a module mixing them with RdRp contigs would have scored every genome
Poor.

## 9. Only 77.5% of deposited proteins start at Met

Family 739/953; per module 48.4% (G11) to 96.3% (G0). This family is almost
entirely metagenomic — the dump's commonest organism name is *Narnaviridae
environmental sample* — and a contig assembled from reads often does not reach
the start codon. A deposit that begins mid-gene is a property of the deposit,
not of the virus.

**Do not read a low Met-start rate as a reason to turn the gate off.** Read it
as a reason to measure the walk: how far the annotator moves to find a Met, and
how many calls it loses. Turning the gate off because the references are ragged
fabricates N-termini (`start-to-met-fabricates-the-n-terminus`).

Measured here, with the gate ON, over all 1,223 contigs:

| | |
|---|---|
| calls rejected by the gate | **258**, across **250** genomes |
| of those, starting within 6 nt of the contig edge | **215 (83.3%)** |
| starting in the contig interior | 43 |
| genomes left with no feature at all | **219** |

83.3% of the rejections are an ORF running off the end of the assembly: there
is no Met to walk to, because the contig stops first. That is the case Jim's
23 December ruling covers — take the start that is offered when there is no Met
nearby — so **`require_met_start` ships as 0 here**.

Turning it off does not abandon Met starts. The annotator still scans for a Met
and moves the start to it when one is there; the trace shows the scan moving
the coordinates immediately before the rejection. The switch only decides what
happens when the scan fails.

## 10. All citations are model-found

Every PMID in the Narnaviridae JSONs is in `PMID_claude_generated`. No human
has read these papers for this build.

## 11. A killed run leaves cached annotations, and the next run refuses the lot

`run_gto_eval.py` resumes from whatever is already in `--out`. If any cached
`.ann.gto` there predates the installed `Viral_PSSM.json` it prints

    WARNING: n of n cached annotation(s) PREDATE .../Viral_PSSM.json
    refusing to resume onto annotations older than the installed module

and annotates nothing — **but exits 0**. On this build an earlier final run had
been killed after writing 8 of 1,223 genomes. The next final pass ended in
under a second, the chain's done-token fired anyway, the rates table read
`0 genome(s) annotated` for sixteen of seventeen modules, and the page chain
started building off an empty directory (`NO EXEMPLAR` ×16).

Before any re-run, `mv` the out dir and its `--tbl-dir` aside rather than
trusting resume; a killed run always leaves something. In a chain, gate the
next stage on a count of `*.ann.gto` against the GTO count, not on the
previous stage's token. `--reuse-stale` accepts the old annotations
deliberately and is almost never what you want: the report would then describe
the previous module.

## 12. Single-sequence profiles break the coverage cutoff

`coverage_cutoff` is measured against the **winning profile's** length. That is
a sound completeness test only while a profile is an alignment of many
sequences, so its length is the family's consensus length. Once §6a gave every
singleton lineage a one-sequence profile, profile length became whatever that
one lineage happened to deposit, and the test stopped meaning anything.

Measured here: the final pass at the usual 0.65 scored 83.9% good against the
probe's 89.4% at 0.40. The 64 lost genomes are not fragments — median contig
2,589 nt against 2,711 nt for the genomes kept. Re-running one of them with
nothing changed but the floor:

    Choosing Narnaviridae_G5.RDRP.30.pssm   56.6102
    706 aa, MAEGQGLAQLSY ... GRGRPAG*      (G5 window 493-1238)

A complete, Met-started, in-window polymerase, discarded at 0.65. Its score of
56.6 clears G5's measured bit cutoff of 28 many times over — the bit cutoff was
never involved. It failed only because the profile that won it was built from a
longer relative.

**The trace does not tell you this.** A profile rejected on coverage prints as

    Narnaviridae_G5.RDRP.30.pssm    0       stop-free 0

which is identical to a profile that never hit at all. Only 1 of the 64 ever
printed the explicit `Coverage prior to stop codon (...) is lower than cutoff`
line, so counting rejections from the stderr undercounts this 63 to 1. The way
to find it is to re-run one genome with the floor changed and nothing else.

Narnaviridae therefore ships at **`coverage_cutoff` 0.40**, with the declared
`min_len..max_len` window as the completeness test instead. Checked over all
64: 63 recover, 50 land inside the window, 13 fall short of `min_len` and 1
runs over `max_len`. The short ones carry the annotator's own
`Feature is too short` flag, so they are visible in the coverage audit rather
than passing as whole genes.

**Carry this to any family built with `--min-seqs 1`**: re-measure the coverage
floor on a probe, the same way the bit cutoffs are re-measured. Inheriting 0.65
from a family whose profiles were multi-sequence alignments silently deletes
good calls.
