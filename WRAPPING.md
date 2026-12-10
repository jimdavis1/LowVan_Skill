# Wrapping: features that cross the ends of a deposited sequence

LowVan annotates a genome one contig at a time, and a contig is a linear string
with a first base and a last base. Some real features do not fit inside that
string. Their coding sequence starts near one end of the deposited sequence and
continues at the other end. Searched as deposited, such a feature shows up as
two partial hits, neither of which clears its score cutoff, so it is lost.

The kit handles two situations of this kind. They have different causes and
need different machinery:

| situation | example | how the kit handles it | scope |
|---|---|---|---|
| **circular genome**, cut at an arbitrary point for deposit | HBV polymerase, papillomavirus E1/E2, anellovirus ORF1 | the whole contig is **doubled**, searched, then **folded** back | module-level: `replicon_geometry: circular` |
| **linear genome** whose transcript crosses its own terminal repeats | EBV LMP-2A, CalHV-3 C7 | the splice caller searches a **wrapped view**: the contig's last K nt joined to its first K | feature-level: `wrap: 1` |

A third mechanism, **HSP chaining**, is often confused with wrapping. It has
nothing to do with sequence ends; it is described at the end because the
wrapped splice path depends on it.

The terms are kept separate on purpose. In this kit **splice** means introns
removed from a transcript, **wrap** means joining the two ends of a contig, and
**chain** means joining several BLAST HSPs into one alignment. Before 9 Dec 2026
a single flag, `splice_wrap`, controlled both wrapping and chaining. It was
split into two flags (commit `6d008039`).

---

## 1. Circular genomes: double, search, fold

### The problem

A circular genome reaches GenBank as the loop cut at one arbitrary point, and
any coding sequence that lies across the cut arrives in two pieces. This is
the normal state of the data for some viruses. In 400 near-full-length
hepatitis B deposits, the polymerase crosses the origin in **97.2%** of them
and the large envelope protein crosses it in **all** of them.

### What the annotator does

`annotate_by_viral_pssm.pl` checks the routed module after routing (the module
is not known before then). If the module declares
`replicon_geometry: circular`, it **doubles** each contig: the sequence is
concatenated with itself, and the doubled copy is searched. On the doubled
copy a feature that crosses the cut appears whole and in order. Stop scanning,
Met scanning, subsequence extraction and translation all work unchanged,
because nothing is circular any more. The GTO wrapper doubles the contig in the
GTO to match, so the special-feature callers (splice, transcript editing) see
the same doubled view. That is what makes it possible to find a **spliced**
product across the origin.

Two gates decide whether a contig is doubled:

1. **Every segment of the module must be declared circular.** A module that
   mixes circular and linear segments is refused, not guessed at. The
   annotator never assigns contigs to named segments, so it cannot tell which
   contig is the circular one.
2. **The contig's length must fall inside the module's declared segment
   bounds** (`min_len`/`max_len`). This is the gate that matters most for
   safety:
   - *Below `min_len`:* a partial contig is not a circle. Doubling a fragment
     creates a junction that never existed in the virus and invites an
     invented feature across it.
   - *Above `max_len`:* this is usually a head-to-tail multimer (HBV is often
     deposited as a 1.3-mer or 2-mer construct). Doubling it would report
     every gene twice.

   Either way the contig is annotated as deposited and the reason is written
   to stderr.

### Folding back: `fold_circular_features.pl`

This is the last stage of the pipeline. It runs after the special-feature
callers and before `viral_genome_quality.pl`, and it undoes the doubling. For
each contig carrying `circular_true_length` it:

1. **Folds each piece of each location**, not each feature. Any coordinate
   past the true length becomes a two-part join. A two-exon gene cut partway
   through its first exon folds to three pieces; the per-piece rule produces
   that without knowing anything about splicing.
2. **Drops any feature longer than the replicon.** On a doubled contig a search
   can pair the 5′ end of one copy with the 3′ end of the next and report one
   feature a whole genome long. A real feature on a circle of length L cannot
   be longer than L, so this one comparison removes that whole class of
   artifact. That includes its spliced form, a false "intron" one genome long.
3. **Removes duplicates.** Everything is found once per copy, and two features
   that fold to the same location are the same feature. This is arithmetic,
   not a choice of the better-looking call. A feature genuinely present twice
   survives, because its two copies fold to different locations.
4. **Restores the contig** to its deposited sequence and length.

It **never reorders the pieces of a location.** On a circle cut at an
arbitrary point, the second exon of a gene can have a lower coordinate than
the first. Sorting the pieces into ascending order would silently reverse the
exons and produce a protein that is wrong but still looks plausible. The 5′→3′
order produced upstream is kept exactly.

A contig without `circular_true_length` is left untouched. Running the fold on
a linear genome, or on a GTO annotated before circular support existed,
changes nothing.

### Where it is used

At the time of writing, 30 modules declare a circular replicon:
anelloviruses, circoviruses and cycloviruses, papillomaviruses,
polyomaviruses, hepadnaviruses, the deltaviruses (Kolmioviridae), Redondoviridae
and a few others. The flat feature table that `annotate_by_viral_pssm.pl`
writes stays in doubled coordinates. It has one start and one stop per row and
cannot express a join. The GTO is the authoritative output for circular
genomes.

### How to declare it

```json
"segments": {
   "Single DNA Segment": { "min_len": 3130, "max_len": 3400,
                           "replicon_geometry": "circular" }
}
```

Set `min_len`/`max_len` from the measured length distribution of complete
genomes. They are the circular safety gate, not just a quality check.

**A known hazard.** Regenerating a module JSON from the build tree drops
`replicon_geometry`, so the module silently goes back to linear. Diff the
segment block after any regeneration.

---

## 2. Linear genomes whose transcript crosses the ends: the wrapped view

### The problem

Herpesvirus genomes are linear in the virion. A few transcripts in
gammaherpesviruses start in an exon near one end of the deposited sequence and
splice across the fused terminal repeats to exons at the other end. EBV
**LMP-2A** is the clearest case. Its exon 1 lies to the right of the fused
terminal repeats and exons 2–8 sit at the left end of the deposited genome.
CalHV-3 **membrane protein C7** has the same layout, with 9 exons.

The splice caller aligns nucleotide references, which carry the published
junctions, to the contig. A junction that leaves the right end and re-enters
at the left cannot be aligned to a linear contig. Doubling the whole contig, as
for circular genomes, would be wrong here: the genome is not a circle, and
every other feature near the ends would then be called twice.

### What the splice caller does

`get_splice_variant_features.pl` builds a **wrapped view** of each contig,
but only when some feature in the module carries `wrap: 1`:

- a contig of length L becomes `<id>__WRAP__<L>__<K>`: its last K nt followed
  by its first K nt, with K = min(30,000, L/2) so the two halves never overlap;
- **only features flagged `wrap: 1` are searched against the wrapped view.**
  Every other feature is searched against the contig as deposited, so nothing
  else can be called twice near the ends;
- a call found on the wrapped view is mapped back to the contig's own
  coordinates (`unwrap_loc`): wrapped position p is contig position L−K+p when
  p ≤ K, and p−K otherwise. The result is a multi-part join location in
  deposited coordinates.

A wrapped feature is always **chained** (section 3). The intron that crosses
the repeats varies between deposits: they leave the repeats as runs of N and
carry different numbers of repeat copies. So no single BLAST HSP spans a
reference. Aligned against its *own* reference, EBV genome 10376.11324 gave
three HSPs (3,775 + 761 + 2,085 of 6,729 nt). The 125 shortest distinct
references gave no hit at all at 95% identity and 95% coverage per HSP.

### What was measured

On the Lymphocryptovirus module (EBV and relatives), 1,167 LMP-2A references
built from published junctions (Mamane-Logsdon et al., nanopore RNA-seq):

- **Leave-one-out.** Of 174 genomes that have their own reference, 167 get the
  identical LMP-2A protein when their own reference is removed and only
  *other* genomes' references are used. **None get a different protein.** The
  7 that get no call either carry a splice-site variant that no other genome
  has, or have N runs inside an exon. Those 7 are called with their own
  reference, which is installed.
- **Final audit (10 Dec 2026).** LMP-2A is called in 178 of 210 representative
  genomes, every call 497 aa, which is the published LMP-2A length.
- **Cost.** About 26 s per genome for the wrapped search with 1,167 references.

CalHV-3 C7 has one reference (junctions from Rivailler et al. 2002, RT-PCR and
RACE) and is called in the one CalHV-3 genome the module stages, at 413 aa.

### Alternatives that were rejected

- **Raising BLAST's X-drop (to 5,000)** bridged the N runs but cost about 3 s
  per reference per genome, which is 24 minutes for one EBV genome at 1,167
  references. It still could not bridge a difference in repeat copy number.
- **Leaving LMP-2A declared but uncalled** was the first provisional decision.
  It was reversed once it was settled that positions 0 and N are just
  coordinates, and that a junction across them is still a junction.

### How to declare it

```json
"LMP_2A": { "special": "splice", "wrap": 1, ... }
```

`wrap` applies only to splice features (`special: splice`), because only the
splice caller builds the wrapped view. Use it only for a feature whose
transcript is *documented* to cross the ends of the deposited sequence. It is a
statement about the ends of the contig and nothing else.

---

## 3. HSP chaining: not wrapping, but needed by it

`-qcov_hsp_perc` is a **per-HSP** filter, not a total. If an alignment breaks
into several HSPs, each one is judged alone against a coverage threshold set
for a single whole-reference hit. When the break falls inside an intron (a
strain-variable intron, an N run, an indel), the gene is present but every
piece is discarded.

LMP-2A shows the effect clearly. Its reference is 6,729 nt, of which only 1,494
(22%) is coding. Intron 1 alone is 4,771 nt and carries two pure-N gaps of 63
and 45 nt. BLAST scores N as a mismatch, so the alignment broke into three
HSPs, the largest covering 56%, and all three were filtered out.

`chain_hsps` (default **on** for every splice feature; set `chain_hsps: 0` to
turn it off for one feature) joins collinear HSPs of one reference on one
strand into a single alignment. A chain is accepted only if:

- every splice-site window lies inside a real HSP;
- every exon base between the first and last HSP lies inside a real HSP, so
  gaps can fall only in introns;
- exon bases covered divided by total exon bases is at least the feature's
  coverage threshold (coverage is scored over exons, not reference length);
- identity over the real HSPs is at least the feature's identity threshold.

Unaligned bases between HSPs are written as N against a gap, so every subject
coordinate stays exact. No filler base can reach a protein.

**Chaining is additive.** The old single-HSP path runs first and unchanged
(`filter_by_qcov()` reproduces `-qcov_hsp_perc` exactly). A chained call is
used only where that path found nothing, and only when it joins two or more
HSPs.

**Chaining does not require wrapping.** On the Orthoherpesviridae build, 63
calls were recovered by chaining alone, and none of them wraps:

| gene | calls before | calls after |
|---|---|---|
| HSV-1 ICP0 (RL2) | 2 | 23 |
| HCMV vMIA (UL37) | 0 | 14 |
| KSHV K8.1 | 2 | 13 |
| UL8 | 0 | 7 |
| EBV BZLF1 | — | +4 |
| EBV BBLF2/BBLF3 | — | +2 |

Every miss before the change was a reference whose alignment broke inside an
intron. Verification: leave-one-out over 174 reference/genome pairs gave 167
identical and 0 different. Old against new over 32 genomes in 7 modules gave 146
identical splice calls, 0 lost and 3 gained. Ten of the sixteen herpesvirus
modules showed no change at all.

---

## Tests

| test | what it checks |
|---|---|
| `annotate/tests/wrap_and_chain` | EBV genome 10376.11324, using another genome's reference (10376.4032): LMP-2A called from a wrapped view with chained HSPs whose gaps all fall in intron 1; exon 1 maps back to 162873 and exons 2–8 to the left end |
| `annotate/tests/splice_multi_intron` | the circular path for a spliced product: an SV40 genome rotated so that 17kT exon 2 crosses the origin, doubled for circular routing; the three literature exons must be recovered |
| `annotate/tests/fold_feature_identity` | the fold stage decides "same feature" by the feature's identity, not its annotation string: Alphatorquevirus ORF4 lies inside ORF2 in another frame, and both carry the same placeholder string, yet both must survive |

## Limits

- **Partial circular contigs are not doubled.** A feature across the cut on a
  contig shorter than the segment's `min_len` is not recovered. This is
  deliberate (see gate 2). On those contigs the feature is reported missing,
  which is the true state of the data.
- **Mixed-geometry modules are not doubled at all.** No module in scope needs
  this today.
- **`wrap` is splice-only.** A single-exon CDS on a linear genome that crossed
  the ends would not be found. None is known in the families built so far.
- **A wrapped feature can only be called where a reference's splice-site
  windows align.** In the LMP-2A leave-one-out, 7 of 174 genomes carried a
  site variant that no other genome has. Coverage on genomes from a new
  lineage depends on whether that lineage's references are installed.
- **The flat feature table** written by `annotate_by_viral_pssm.pl` keeps
  doubled coordinates for circular genomes. Read the GTO.

## Commits

- `d54175bc` (9 Dec 2026): splice caller: wrapped features cross the genome
  ends and chain HSPs
- `6d008039` (9 Dec 2026): splice caller: separate wrapping from HSP chaining
- Circular-replicon support and `fold_circular_features.pl`: introduced with
  the Hepadnaviridae build; see `modules/Orthohepadnavirus/BUILD_NOTES.md`.
