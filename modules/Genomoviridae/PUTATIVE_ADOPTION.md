# Putative-pool adoption -- Genomoviridae

`annotation_rules.PUTATIVE` routes every putative/probable/possible/
predicted string to UNASSIGNED by design, to be earned by homology.
`rescue_unassigned.py` earns it at >=80% identity over >=60% of query.
That bar is above this family's own between-species divergence, so it
left 39 sequences unplaced, and the engine left the bare
`hypothetical protein` deposits unplaced for want of any rule.

## The measured null (what a WRONG-protein hit looks like here)

100 CP sequences vs the whole REP collection: ONE hit at E < 1e-3,
at 26.3%% identity over 118 of 348 residues (coverage 0.34), E = 6.6e-04.

## Rule applied

Adopt into F when the best hit is in F, there are NO hits at E < 0.001 to
any other collection, coverage >= 0.80, and E <= 1e-30. REP/REPA are a
protected pair and count as one collection. Identity is not in the rule.

## Adopted

### CP -- 20 sequence(s)

| feature id | deposited annotation | aa | best hit |
|---|---|---|---|
| `fig|1234884.4.peg.1` | putative coat protein | 289 | id=52.2 cov=0.88 E=2.9e-93 |
| `fig|1234887.4.peg.1` | putative coat protein | 290 | id=63.1 cov=1.01 E=6.1e-136 |
| `fig|1367218.3.peg.1` | putative coat protein | 304 | id=70.1 cov=0.99 E=2.4e-158 |
| `fig|1699094.3.peg.1` | putative capsid protein | 310 | id=66.3 cov=1.01 E=7.4e-146 |
| `fig|1985390.4.peg.1` | putative capsid protein | 315 | id=72.4 cov=0.99 E=3.2e-169 |
| `fig|1985391.4.peg.1` | putative capsid protein | 314 | id=66.3 cov=1.00 E=5.0e-140 |
| `fig|1985391.5.peg.1` | putative capsid protein | 314 | id=66.0 cov=1.00 E=3.0e-139 |
| `fig|1985413.4.peg.1` | putative capsid protein | 299 | id=70.1 cov=0.96 E=2.0e-151 |
| `fig|1986477.3.peg.1` | putative coat protein | 290 | id=66.2 cov=0.90 E=2.5e-126 |
| `fig|1986478.3.peg.1` | putative coat protein | 258 | id=52.2 cov=0.99 E=4.5e-90 |
| `fig|1986479.4.peg.1` | putative coat protein | 318 | id=50.8 cov=0.97 E=2.2e-90 |
| `fig|2108550.3.peg.1` | putative capsid protein | 317 | id=43.0 cov=0.92 E=2.8e-66 |
| `fig|2108550.4.peg.1` | putative capsid protein | 317 | id=43.6 cov=0.86 E=3.2e-66 |
| `fig|2293278.4.peg.1` | putative capsid protein | 301 | id=46.4 cov=1.02 E=1.7e-81 |
| `fig|2293288.4.peg.1` | putative capsid protein | 296 | id=35.1 cov=1.01 E=1.5e-36 |
| `fig|2293293.3.peg.1` | putative capsid protein | 249 | id=54.6 cov=1.00 E=1.4e-84 |
| `fig|2293302.4.peg.1` | putative capsid protein | 316 | id=75.6 cov=0.97 E=1.2e-178 |
| `fig|2293302.5.peg.1` | putative capsid protein | 316 | id=75.6 cov=1.00 E=1.9e-180 |
| `fig|2293308.3.peg.1` | putative capsid protein | 309 | id=51.9 cov=1.02 E=1.7e-109 |
| `fig|2863991.7.peg.1` | putative capsid protein | 358 | id=58.6 cov=0.94 E=6.1e-137 |

### REPA -- 1 sequence(s)

| feature id | deposited annotation | aa | best hit |
|---|---|---|---|
| `fig|1708653.4.peg.3` | hypothetical protein | 191 | id=45.8 cov=0.94 E=1.8e-34 [form by structure: REPA] |

## Tabled

| feature id | deposited annotation | aa | best | why not adopted |
|---|---|---|---|---|
| `fig|1034805.3.peg.2` | hypothetical protein | 200 | - | no homology to any collection |
| `fig|1234886.3.peg.1` | putative coat protein | 309 | CP | sequence already in CP as fig|1234886.3.peg.1|Gemycircularvirus|c8abaf427c0312b95f306588ee04e83c |
| `fig|1367218.3.peg.2` | putative V2 protein | 118 | CP | coverage 0.13 < 0.80; E=2.7e-01 > 1e-30 |
| `fig|1367218.3.peg.5` | putative V3 protein | 106 | REP | coverage 0.16 < 0.80; E=3.6e-01 > 1e-30 |
| `fig|1862824.3.peg.1` | hypothetical protein | 40 | - | no homology to any collection |
| `fig|1862825.4.peg.1` | hypothetical protein | 54 | REP | coverage 0.41 < 0.80; E=3.7e-01 > 1e-30 |
| `fig|1985415.4.peg.3` | putative ORF3 protein | 292 | REP | coverage 0.51 < 0.80; E=1.0e-02 > 1e-30 |
| `fig|2004487.3.peg.3` | putative ORF3 protein | 194 | REP/REPA | Rep-family, but neither spliced Rep nor RepA by the structural test |
| `fig|2016461.13.peg.2` | putative ORF3 protein | 228 | REP | coverage 0.70 < 0.80; E=6.2e-06 > 1e-30 |
| `fig|2016461.15.peg.2` | putative ORF3 protein | 214 | REP | coverage 0.76 < 0.80; E=2.5e-16 > 1e-30 |
| `fig|2016461.18.peg.2` | putative ORF3 protein | 226 | REP | coverage 0.66 < 0.80; E=6.6e-06 > 1e-30 |
| `fig|2016461.6.peg.2` | putative ORF3 protein | 201 | REP | coverage 0.46 < 0.80 |
| `fig|2293282.3.peg.1` | putative capsid protein | 310 | CP | sequence already in CP as fig|2293282.3.peg.1|unclassified|296d4dc5cfadda00460c4ed38207dab9 |
| `fig|2293303.3.peg.1` | putative capsid protein | 313 | CP | sequence already in CP as fig|2293303.3.peg.1|unclassified|c97a3316b4b43cb174ae5442319fbaf2 |
| `fig|2749908.3.peg.1` | hypothetical protein | 97 | - | no homology to any collection |
| `fig|2749908.3.peg.3` | hypothetical protein | 124 | - | no homology to any collection |
| `fig|2781372.3.peg.2` | hypothetical protein | 230 | REP | coverage 0.61 < 0.80; E=2.0e-03 > 1e-30 |
| `fig|2783998.3.peg.2` | hypothetical protein | 129 | - | no homology to any collection |
