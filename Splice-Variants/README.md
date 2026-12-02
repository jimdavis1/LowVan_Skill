# Splice-Variants — hand-curated references for `special: splice`

`annotate/get_splice_variant_features.pl` calls a spliced feature by BLASTn
against the references here and then resolving the junction from coordinates
carried in the FASTA header. Without the reference set the feature is
declared and never fires, silently.

Layout mirrors the runtime: `Splice-Variants/<Module>/<FEATURE>.fasta`, which
is what the program looks for.

Header format, coordinates **local to the reference sequence**:

```
>genome_id SD:SD_start-SD_end;last_nt_kept SA:SA_start-SA_end;first_nt_kept
```

`SD_start-SD_end` and `SA_start-SA_end` are windows matched **exactly**
between reference and subject — that is the conservation check. The two
semicolon values are the last nucleotide kept on the 5' side and the first
kept on the 3' side, so the product is `seq[..sd_last] + seq[sa_first..]`.

### More than one intron

A CDS that crosses several introns carries one SD/SA pair per junction, in
5'->3' order, on the same header line:

```
>genome_id SD:a-b;c SA:d-e;f SD:g-h;i SA:j-k;l
```

The product is `seq[..c] + seq[f..i] + seq[l..]`. Windows are pooled **per
junction index** across a feature's references, so junction 2 of one reference
is only ever compared with junction 2 of another; every junction must match.
The product's first stop must fall in the last exon (the N-intron form of "the
5' piece may carry no stop"), and the feature gets one location tuple per exon.
A one-pair header never enters this code path, so existing references are
called exactly as before (regression: 43 GTOs across Circovirus, Cyclovirus,
Orthohepadnavirus and ten papillomavirus modules, byte-identical).

Added 1 Dec 2026 for Polyomaviridae, whose large T crosses two introns in
*Epsilonpolyomavirus* (PMID 1279101) and whose SV40 17kT, JCPyV T'135/136/165,
BKPyV truncTAg, MCPyV 57kT and avian VP4/VP4-delta are three-exon products.
The SV40 17kT reference reproduces Zerrahn 1993's coordinates exactly:
`5163..4918 + 4571..4425 + 3679..3665`, 135 aa.

**The reference must be the gene region, starting at its own start codon, not
the whole genome.** The program builds the 5' piece from the start of the
*aligned* region and rejects any that translates with a stop, so a
whole-genome reference makes that piece everything upstream of the gene and
the splice is skipped with only a warning on stderr.

These are hand-curated and were previously only in the runtime directory,
which has no remote. They are the input the programs cannot work without.
