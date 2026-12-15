# Selenoprotein features

`special: "selenoprotein"` — how LowVan calls a gene whose in-frame UGA is
selenocysteine rather than a stop.

Added 12–14 Dec 2026 for Poxviridae. Two features use it today: `Avipoxvirus
FPV064` and `Molluscipoxvirus MC066L`.

---

## 1. Why a separate stage exists

A PSSM cannot call these genes, and no cutoff change makes it able to. The
annotator's ORF finder stops at the UGA, so the protein the profile is looking
for is never offered to it.

The deposits show what a gene caller does instead. Measured in this family's own
BV-BRC records:

| Gene | Deposits | What the caller produced |
|---|---|---|
| `MC066L` (molluscum, PMID 9417017) | 4 | 2 full-length 220 aa **with** U; 2 of 147 aa — not ragged ends, but exactly codons 74–220. The caller abandoned the real start at the codon-64 UGA and restarted at the next Met, discarding 73 residues and the selenocysteine with them. |
| `FPV064` (fowlpox, PMID 17169995) | 1 | 42 aa, an exact truncation at the codon-43 UGA. The full-length protein is absent from BV-BRC entirely. A further ~20 records split the locus into a 43-aa and a 133-aa CDS. |

One UGA, three different wrong answers — an upstream fragment, a downstream
fragment, and a two-CDS split — and never the protein. Binning on annotation
strings inherits all three.

This is the transcript-edit stage's shape with a different correction: a curated
reference CDS held in DNA, `blastn` to find it in the genome, and the matched
region translated reading the one designated in-frame UGA as `U`.

## 2. Why it is safe here

Both genes are glutathione peroxidases, and both carry the Sec in the same
catalytic context:

```
  MC066L   L I E N V A S L U G S T V R E Y        Sec at codon 64
  FPV064   I F V N V A S E U R L A D R N Y K      Sec at codon 43
             . . N V A S . U
```

A sequencing error does not place a stop in the conserved catalytic motif of two
different viruses in two different genera. The conserved site is the evidence;
the stage is not a general readthrough rescue and must not be used as one.

## 3. Declaring one

Three fields in the module's feature block, plus a reference file.

```json
"MC066L": {
  "special":      "selenoprotein",
  "sec_codon":    64,
  "anno":         "Glutathione peroxidase, selenoprotein",
  "gene_symbol":  "MC066L",
  "feature_type": "CDS",
  "type":         "CDS",
  "min_len":      209,
  "max_len":      231,
  "segment":      "Single DNA Segment"
}
```

- `special: "selenoprotein"` selects the stage.
- `sec_codon` is the 1-based codon of the Sec **in the reference**.
- `min_len` / `max_len` bound the corrected protein and are enforced (§4).

The reference is one nucleotide CDS, the whole gene, at:

```
Selenoproteins/<Module>/<feature_key>.fasta
```

A feature declared `selenoprotein` with no reference file is skipped with a note
on stderr, not an error — a module can declare the feature before the reference
is staged.

**No PSSM is built for these features.** `Viral-PSSMs/<Module>.pssms/` has no
directory for them, by design: they are called from the fasta. A coverage audit
that counts profiles will show two features short of the feature count across
Poxviridae, and that is the reason.

## 4. What the stage checks before emitting

`get_selenoprotein_features.pl` reads the GTO's own `viral_family` to find the
module, so it needs no `--taxon`. For each declared feature:

1. `blastn` the reference against the genome's contigs — defaults `-perc_identity
   70`, `-qcov_hsp_perc 60`, `-evalue 1e-5`, `-max_hsps 1`. No hit, no call.
2. Take the best HSP by bit score, then **walk the subject span back to the
   reference's own start and out to its end**, so a hit that does not quite reach
   the termini still yields the whole CDS.
3. Refuse if the span runs off the contig, or is not a whole number of codons.
4. Translate, drop a terminal stop, and count internal stops:
   - **none** → refused: this is not the readthrough the reference describes;
   - **more than one** → refused, with the codon positions. A second in-frame
     stop means the assumption has failed, and guessing which one is Sec is not
     a call anyone can defend.
5. The one stop must sit within `--sec_margin` codons of `sec_codon` (default 5,
   allowing for indels), and its codon must literally be `TGA`. Only UGA encodes
   selenocysteine.
6. Substitute `U`, then enforce `min_len`/`max_len`.

Every refusal prints its reason to stderr and moves on. Nothing is guessed.

Measured on pass 15:

| Feature | Genomes in module | Recovered |
|---|---|---|
| `Avipoxvirus FPV064` | 37 | 23 |
| `Molluscipoxvirus MC066L` | 40 | 38 |

The Avipoxvirus shortfall is the module's span of genera, not a stage failure —
the 14 genomes without a call are the ones where the reference does not clear
70% identity over 60% of its length.

## 5. What it emits

A normal CDS feature on the GTO, carrying:

- `protein_translation` with `U` at the Sec position,
- `function` = the feature's `anno`,
- `alias_pairs` `[["gene", <gene_symbol>]]` when a symbol is declared,
- `family_assignments` `[["LOWVAN", "<Module>.<feature>.1", <anno>, "LowVan
  Selenoprotein Features"]]` — the same shape a PSSM call carries, so downstream
  tooling that keys on the family assignment needs no special case,
- its own analysis event, `LowVan Selenoprotein Features`.

## 6. Wiring

The stage sits in both pipeline drivers, after the PSSM pass and alongside the
splice and transcript-edit stages. A GTO with no features is **passed through**,
not treated as an error: a genome can route to a module and match none of its
profiles, and dying here would take `annotate_viral_genome.pl` down with exit 255
and leave a zero-byte output, making a correctly routed genome look unrouted.

A module that declares no selenoprotein feature is likewise passed through.
