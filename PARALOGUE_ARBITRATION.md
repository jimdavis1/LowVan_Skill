# Paralogue arbitration — one name per locus

How `annotate_by_viral_pssm.pl` decides which of several competing profile calls
on one ORF reaches the GTO.

Added 14 Dec 2026 (D113/D116) for Poxviridae. Rule 1 is global; rule 2 is opt-in
per module.

---

## 1. The defect

Every HSP that clears its cutoffs becomes a call, and extension to the Met and
the stop then maps several calls onto the same locus. Two distinct causes, both
silent before this change:

**One profile, several HSPs.** A repeat-rich protein, or a match broken by an
indel, produces several HSPs of the *same* profile that extend to identical
coordinates. Nothing removed the copies. Measured on the Orthoherpesviridae
audit, 9 Dec 2026: **6,700 identical duplicates across 13 of 16 modules**
(Roseolovirus `UNC2` 1,520; Simplexvirus `UNC46` 659; Varicellovirus `UL3_5`
237). None were flagged, because the features that repeat most carry no
`copy_num`.

**Several profiles, one locus.** In a paralogue-rich family each paralogue's
profile clears its own cutoff on the same ORF and emits a call under a different
name. Poxviridae, 14 Dec 2026: **55% of Avipoxvirus and 60% of Entomopoxvirinae
calls were such copies, up to 117 names on one ORF.** Avipoxvirus averaged 3.4
calls per locus, Entomopoxvirinae 4.3. The losers reached the GTO as real
features.

No cutoff separates them. In a multi-species module a profile's distant
orthologue can legitimately score below its paralogue in a close species, so
there is no threshold that keeps the right one everywhere. But **within one
genome the locus's own profile out-scores the others**, and that is what the
arbitration uses.

## 2. The rules

Applied to scored calls only, per contig, keyed by feature type. Unscored
anchored features — splice, transcript-edit and selenoprotein products — are
never dropped.

### Rule 1 — exact coordinates (global, always on)

Same contig, start, end, strand and feature type: **the best bit score names the
locus.** Ties break on profile name, so the result is deterministic. Everything
else at those coordinates is dropped.

This is unconditional because two names on one ORF cannot both be right.

### Rule 2 — same stop, different start (opt-in)

One ORF, several profiles placing its start at different Mets. Over the calls
rule 1 kept:

- the **best-scoring** call stands;
- among calls **within 10% of that score**, the **longest** stands;
- the rest are dropped;
- a feature declaring `"alt_start": 1` is **never** dropped.

Score decides first, and that ordering is the whole point. Length-first — the
first cut — handed major genes to weak paralogue profiles that happened to reach
an upstream Met. `B5`, Bcl-2 `C1`, poxin `B2R` and `SPI-1` each lost their locus
in nearly every orthopox genome. Score-first returns them: **`B5` went from 7 to
744 genomes of 754.** The 10% band then still lets the longer start win where the
same gene is called from two Mets, which is the case the rule is actually for.

### Why rule 2 is opt-in

Set `"same_stop_rule": 1` in the module block. Most families carry real
3'-coterminal products that share a stop with a longer gene, and a global rule 2
deletes them:

> polyoma VP3, parvo VP2/VP3, AAV Rep52/40, HBV S/M/L, every herpes capsid
> assembly protein (UL26.5/UL80.5), influenza PA-N155 — **51 features across 36
> shipped modules.**

Measured on CMV UL80.5 before the flag existed.

A module opts in only once its documented short forms carry `"alt_start": 1`.
All 11 Poxviridae modules are opted in; two features are protected:

| Module | Feature | Why |
|---|---|---|
| Orthopoxvirus | `E3L_SHORT` | E3 19 kDa form from the second initiation codon (Yuwen et al. 1993) |
| Parapoxvirus | `ORFV020_SH20` | ORFV020 sh20 alternative-initiation product (Tseng et al. 2015) |

A real duplicate, or a gene broken into two HSPs, sits at a **different stop** and
is untouched by both rules.

## 3. The log

Every call in every collision — kept and dropped alike — is appended to
`<genome>.paralogs.log`, a TSV with a header row:

```
genome  contig  start  end  strand  feature_type  rule  status
pssm  feature  anno  bit  aa_len  winner_pssm  winner_bit
```

`rule` is `exact` or `same_stop`; `status` is `KEPT`, `DROPPED` or
`PROTECTED_ALT_START`. Both the call's own bit score and the winner's are
recorded, so any decision can be re-derived from the log alone without re-running
the annotator. Dropped calls also print to stderr with a pointer to the file.

Pass 15, 952 Poxviridae genomes:

| Module | Log rows | Dropped, rule 1 | Dropped, rule 2 | Protected |
|---|---|---|---|---|
| Orthopoxvirus | 96,078 | 26,980 | 30,698 | 694 |
| Avipoxvirus | 20,601 | 10,434 | 4,422 | 0 |
| Entomopoxvirinae | 12,903 | 7,669 | 2,026 | 0 |
| CapriGroup | 3,636 | 1,600 | 757 | 0 |
| Parapoxvirus | 981 | 278 | 164 | 53 |
| Molluscipoxvirus | 536 | 237 | 59 | 0 |
| Salmonpoxvirus | 108 | 41 | 16 | 0 |
| Crocodylidpoxvirus | 78 | 22 | 20 | 0 |
| SmallMammalpox | 64 | 18 | 14 | 0 |
| Centapoxvirus | 18 | 7 | 2 | 0 |
| Epsilonentomopoxvirus | 0 | 0 | 0 | 0 |
| **Total** | **134,923** | **47,286** | **38,178** | **747** |

## 4. Regression

CMV output is identical to the previous annotator. Adenoviridae differs only by
two exact shadows of `FIBER` — rule 1 removing precisely the class it was written
for.

## 5. Interaction with `copy_num`

`viral_genome_quality.pl` counts copies **by annotation string**, so arbitration
and annotation uniqueness are the same problem seen from two sides. Collapsing
two real features onto one annotation makes the quality step expect one copy and
flag every genome; leaving two names on one locus makes it count two. The
arbitration fixes the second; module-wide annotation uniqueness (D10) fixes the
first. Both are required.
