# Decisions for Jim — Curvulaviridae / kit

## C1. The coverage completeness floor was wrong on every multipartite module

**Found 21 Dec 2026. Fixed in the kit. The question is what to do about the
modules already shipped.**

`New-annotate-viral-taxon.pl` admits a genome only if its total length falls in
`[sum(min_len), sum(max_len)]` over all declared segments. Anything else goes to
`<taxon>.rejected` and is **never annotated**.

`evaluate_coverage.py` used `min(min_len)` — the smallest single segment. So a
single-segment deposit cleared the audit's floor, was refused by the annotator,
and was then counted as **UNROUTED**. The audit was manufacturing its own
coverage failures.

Caught on Orthocurvulavirus: `9 UNROUTED (30.0%)` on a module with zero routing
failures. Two of the nine were the module's **own rep contigs**.

The floor now sums, matching the perl. For a single-segment module the two are
identical, which is why this survived every monopartite build.

**14 installed modules are multipartite and carry an inflated UNROUTED figure on
their coverage-audit page:**

| module | segs | old floor | correct floor |
|---|---|---|---|
| Alphainfluenzavirus | 8 | 770 | 12530 |
| Betainfluenzavirus | 8 | 1000 | 13550 |
| Isavirus | 8 | 663 | 11670 |
| Gammainfluenzavirus | 7 | 820 | 12090 |
| Deltainfluenzavirus | 7 | 700 | 11880 |
| Fimoviridae | 4 | 260 | 3374 |
| Hantaviridae | 3 | 1500 | 10645 |
| Nairoviridae | 3 | 1439 | 16073 |
| Peribunyaviridae | 3 | 700 | 11009 |
| Phasmaviridae | 3 | 855 | 7856 |
| Tospoviridae | 3 | 2470 | 15520 |
| Arenaviridae | 2 | 3061 | 9617 |
| Phenuiviridae | 2 | 1350 | 7114 |
| Orthocurvulavirus | 2 | 1520 | 3270 — re-measured, this build |

The influenza modules are the worst: a floor of 770 against a true 12,530 means
essentially every lone segment in BV-BRC entered the denominator.

**Provisional default, which I am proceeding on:** Orthocurvulavirus is
re-measured now; the other 13 are left as they are, and their coverage pages
stay in place with the old figure. Re-measuring them is 13 coverage runs and no
rebuild — the profiles, cutoffs and JSON are untouched, only the audit page
changes. Say the word and I will queue them.
