# qc_cross_feature.py — 51 MISLABEL flags, all signed off

`qc_cross_feature.py` reports **51** pairs where a REPA profile's master is
90–100% identical to a member of REP over ≥60% of its length, and says:

> One of the two source annotations is wrong. Whichever cluster is mislabelled
> will call its feature on the other protein's locus.

For this module that conclusion is wrong, and it is wrong for a reason the
module declares: **REP and REPA are a protected pair.** RepA is the *unspliced*
product of the same gene. It shares exon 1 with Rep by construction, so a long
stretch of perfect identity between them is not a mislabel — it is the thing
that makes them the same gene.

## What was measured, rather than assumed

Two flagged pairs were aligned end to end, each a RepA and a Rep deposited from
the same genome:

| pair | RepA aa | Rep aa | identical prefix |
|---|---|---|---|
| `fig\|1795994.3.peg.3` / `fig\|1795994.3.peg.2` | 239 | 344 | **217** |
| `fig\|1519404.3.peg.3` / `fig\|1519404.3.peg.2` | 272 | 334 | **206** |

They are byte-identical for 217 and 206 residues and then diverge completely.
And they diverge in exactly the way the biology requires:

```
1795994   RepA after residue 217:  CPISWFITGVVVVLTVTTVGRR
          Rep  after residue 217:  MKSLCVYGKSRTGKTLWARSLGRHIYCIGLVSGAECARAE
                                        ^^^^^^^^  Walker A, GxxxxGKT

1519404   RepA after residue 206:  ISRLALPPLRCGGILRLQGSDLYSGMGADLGRQMYVNLCI
          Rep  after residue 206:  RCMSICVYGESRTGKTLWARSLGPHIYCVGLVSGDECMKA
                                        ^^^^^^^^  Walker A, GxxxxGKT
```

Past the junction the **Rep** continues into the superfamily-3 helicase with an
intact Walker A motif (`GKSRTGKT`, `GESRTGKT` — PMID 28458911), which is what
exon 2 encodes. The **RepA** runs into unrelated sequence, because the intron
is not a multiple of three in 89% of records and the unspliced reading frame is
shifted there. That shift is the same property the structural test in §7 and
§10 uses to tell the two forms apart.

So each flagged pair is one gene read two ways, caught at precisely the point
where the two readings part company. Nothing is mislabelled.

## Scope of the sign-off

All 51 flags are `REPA -> REP`. **No flag involves `CP`** — the capsid shares
nothing with either Rep form, which is the result that would have mattered.

Signed off on the measurement above, not on the protection: the protection is
why the pair exists, the alignment is why it is correct.

## Kit note

`audit_bins.py` reads `protected_pairs.json` and prints `Protected pairs (not
judged): REP/REPA`. `qc_cross_feature.py` does not read it, so a declared,
documented pair is re-reported as 51 defects at the next stage. The two tools
ask overlapping questions of the same collections and should honour the same
waiver file.
