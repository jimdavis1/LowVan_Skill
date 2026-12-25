# Chuviridae — known issues and pitfalls

Written during the build, 24 Dec 2026. Everything here is measured on this
dump unless it names a paper.

## 1. The family holds TWO genome organisations, and one module cannot hold both

This is the single most important fact about the build. Measured over the 480
kept contigs:

| organisation | n | length | deposited genes |
|---|---|---|---|
| unsegmented | 317 | 8,536–22,791 nt | L **and** G **and** N |
| Segment L | 104 | 5,000–8,500 nt | L only, never G or N |
| Segment S | 34 | 3,192–4,879 nt | G and/or N, never L |

A module JSON gives every feature exactly one `segment`, and the quality step
resolves a feature's completeness floor through the `segments` block, so a
module that mixed the two organisations would declare a floor no genome meets.
`gen_module_json.py` refuses the mismatch outright — that refusal is correct and
should not be worked around by renaming segments.

The split is confirmed independently, after the fact, by the feature
memberships: in Chuviridae_G1 **all 53 L_PROTEIN members sit on a Segment L
contig and all 33 GLYCOPROTEIN / NUCLEOPROTEIN / UNC1 members sit on a Segment S
contig, with zero straddling.** If a later rebuild produces a feature that
straddles, the partition is wrong, not the feature.

## 2. Routing cannot find the second segment — only the deposit can

The two segments of one virus share no nucleotide homology. Of 18 strain names
deposited as a long plus a short contig, **17 put the two contigs in different
blastn components**. Routing is still the right primary partition, but the
segment pairing has to come from the deposit: same strain name, complementary
gene content. Do not expect `route_groups.py` to do it, and do not read a
small orphan component as a distinct virus without checking its gene content
first.

## 3. A short L contig is usually a truncated genome, not a short virus

In Chuviridae_G1 the *Hattula chuvirus* deposits split into 2× 1,713–1,741 aa and
4× 2,218 aa L proteins. The short ones come from 5,244 and 5,415 nt contigs; a
1,713 aa ORF needs 5,142 nt, so the gene **fills the contig and runs off the
end**. They were dropped from the profile collection; their genomes stay in the
module. The same reading applies to the 24 fragments the G0 length audit named
(a 128 aa polymerase against a 2,189 aa taxon median).

## 4. The glycoprotein profile will hit host DNA

Dezordi *et al.* 2020 (PMID 33193616, DOI 10.3389/fgene.2020.542437) found 428
chuvirus-derived endogenous viral elements across 37 mosquito genomes and
**409 of them are glycoprotein-derived**, mostly carried inside BEL-Pao
retrotransposons. This build annotates deposited viral contigs, so it is not
affected, but a GP hit in a host assembly is not evidence of infection.

## 5. Circularity stays undeclared

The original description (Li *et al.* 2015, PMID 25633976) reports "a putative
circular form", and a 2026 tick-virome paper (PMID 43092432) says explicitly
that a chuvirus assembly's "circular configuration remains putative". Every
Chuviridae module therefore ships `replicon_geometry: linear`. Four contigs of
21–22 kb are consistent with a concatemeric assembly of an ~11 kb genome; they
are inside the declared window and are watched, not folded.

## 6. The small modules need `--min-genomes 2` to find their nucleoprotein

The first bind pass over G1, G2 and G3 produced only two features each —
polymerase and glycoprotein — and left every nucleoprotein bin unbound. The
cause is the seed floor: a bin must hold `--min-genomes` genomes to become a
seed, the default is 3, and these modules' NP bins hold 2. Re-run at
`--min-genomes 2` and each gains its NUCLEOPROTEIN and a small ORF. Nothing
about the sequences changed; the floor did.

## 7. Feature keys are not the deposited strings

The deposits call the polymerase `polymerase` (211), `RNA-dependent RNA
polymerase` (199), `L protein` (35) and `RdRp` (13) — four strings for one gene,
plus `glycoprotein`/`putative glycoprotein` and
`nucleoprotein`/`putative nucleoprotein`/`nucleocapsid protein` for the other
two. Binding is by homology, never by string. The shipped keys are
`L_PROTEIN`, `GLYCOPROTEIN`, `NUCLEOPROTEIN` and `UNC<n>`; the ICTV profile
(PMID 38112154) names exactly these three proteins plus "proteins of unknown
function", which is what the UNC features are.

## 8. All citations are model-found

Every PMID in these modules sits in `PMID_claude_generated`. No person has read
these papers. The bare `PMID` field is empty by design.

## 9. Two rep-contig passes into one directory overwrite each other

A segmented module needs one `build_rep_contigs.py` pass per segment — a single
greedy cover spends the budget on whichever segment has more contigs. But both
passes name their output `<Module>.1.dna`, `<Module>.2.dna`, …, so a plain copy
of the second pass's output over the first silently keeps only the files whose
numbers did not collide. Measured here: 10 Segment L references plus 12 Segment
S references came out as **12 files**, 10 of them L, and the module looked
finished.

Renumber the second pass's files from `n+1` before merging, and rebuild
`close_genomes.json` **from the `.dna` headers**, not by merging the two
manifests — the manifests are keyed on the pre-rename names, and a manifest that
names a file the directory does not hold is the orphaned-close-genome defect
`gen_module_json.py` already guards against. Same family as
`generated-suffix-collides-with-dedup`.

## 10. `segment` must be in features.json before the JSON is generated

Setting it afterwards is too late: `gen_module_json.py` refuses with
`feature GLYCOPROTEIN has no 'segment' and the module has 2 segments` and writes
nothing. Put the segment in `features.json` — measured, by reading which contig
each collection member sits on — and pass `--segments` the measured block.

## 11. A two-segment module scores every genome Poor when the deposits are one contig each

This is the trap that decided the final module list, and it was found by reading
the probe's quality flags rather than by reasoning.

`viral_genome_quality.pl` builds `%segs_needed` from the module's `segments`
block and raises `Contig is missing: <segment>` — and sets `genome_quality` to
**Poor** — for any declared segment that no called feature sits on. That is the
right behaviour when BV-BRC deposits a segmented virus as **one genome with
several contigs**, which is what Bromoviridae and Birnaviridae look like.

Chuviridae is not deposited that way. **Each segment is its own BV-BRC genome
id**, so every contig the annotator sees carries one segment and can never
satisfy a two-segment block. Measured on the probe: 25 of the first 26 contigs
of the two-segment `Chuviridae_G1` carried a missing-segment flag — 13 missing
Segment S, 12 missing Segment L. It would have been 116 of 116.

**Resolution:** the bi-segmented half ships as **two single-segment modules** —
`Chuviridae_G1` (Segment L, 82 contigs, `L_PROTEIN`) and `Chuviridae_G5`
(Segment S, 34 contigs, `GLYCOPROTEIN`, `NUCLEOPROTEIN`, `UNC1`). The split is
clean because no feature straddled: all 53 L members were on Segment L contigs
and all 33 others on Segment S contigs. What is lost is the module JSON's
statement that the two are halves of one virus; that now lives here and in the
build notes.

**Before declaring more than one segment in any module, check how the dump
deposits the segments.** One genome id per segment means one module per segment.

## 12. Splitting a module leaves its profiles wearing the old module's name, and leaves the old module's rps directory holding retired features

When `Chuviridae_G1` was split into `Chuviridae_G1` (Segment L, `L_PROTEIN`) and
`Chuviridae_G5` (Segment S, `GLYCOPROTEIN`, `NUCLEOPROTEIN`, `UNC1`), the
profiles for the three moved features had already been built under the parent's
name:

    build/Chuviridae_G5/Alignments/Chuviridae_G5/GLYCOPROTEIN/pssms/Chuviridae_G1.GLYCOPROTEIN.1.pssm

`install_module.py` copies profile files verbatim, and the annotator names its
choice by the profile's file name. The stderr trace therefore reported every
Segment S call as `Chuviridae_G1.GLYCOPROTEIN`, `Chuviridae_G1.NUCLEOPROTEIN`
and `Chuviridae_G1.UNC1`, and **no `Chuviridae_G5.*` line was ever written** —
so the in-window cutoff measurement produced no rows at all for the new module.
Nothing in the module JSON or in `features.json` carried the stale name; it was
only in the file names.

At the same time, `install_module.py` had replaced
`Viral-PSSMs/Chuviridae_G1.pssms/` (which then held `L_PROTEIN` alone) but had
**not** rebuilt `Viral-PSSMs/Chuviridae_G1.rps/`, which still carried the three
retired features' `.smp` files. The rps directory is what `rpstblastn` searches,
so the parent module went on calling features it no longer declared, and the
two sources of `Chuviridae_G1.GLYCOPROTEIN` lines in the trace could not be told
apart by name.

Check after any split or rename:

    for M in <modules>; do
      echo "$M pssms: $(ls $REPO/Viral-PSSMs/$M.pssms/ | tr '\n' ' ')"
      echo "$M rps  : $(ls $REPO/Viral-PSSMs/$M.rps/ | grep '~' | sed 's/~.*//' | sort -u | tr '\n' ' ')"
    done

The two lists must agree, and every profile file name under `<M>.pssms/` must
begin with `<M>.`. The fix is to rename the profile files to the new module's
prefix in the build directory, move the installed `<M>.pssms`, `<M>.rps` and
`<M>.rps.lock` aside for **both** modules, and re-install.
