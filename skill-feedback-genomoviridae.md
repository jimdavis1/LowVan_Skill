# Skill feedback — Genomoviridae build, 18 Dec 2026

Five findings. Two are defects that let bad data through silently; three are
gaps where the kit's instructions and its tooling disagree.

---

## 1. `protected_pairs.json` has nowhere to put the reason the skill demands

**Defect — the file format contradicts the instruction.**

SKILL.md §2a-ii says:

> Protection **suppresses findings**, so write down why each pair is protected,
> with evidence that does not come from the audit.

and

> `ship_module.py` copies `BIN_AUDIT.md`, `LENGTH_AUDIT.md` and
> `protected_pairs.json` into the module directory in the repo. Without the
> pairs file the audit is not reproducible.

But `audit_bins.py:131` is

```python
for a, b in json.load(open(p)):
```

so the file must be a list of exactly-two-element lists. Every shipped example
is `[["VP2", "VP3"], ["LT", "ST"]]`. Writing the reason in — as a third element,
or as a `{"REPA:REP": "<reason>"}` mapping — raises
`ValueError: too many values to unpack (expected 2)` and the audit dies.

So the one artifact that ships specifically to make the waiver reproducible is
the one artifact that cannot carry the justification. I wrote the reasoning to
`collections/<M>/PROTECTED_PAIRS_REASONS.md` and duplicated it into the feature's
`_note`, neither of which `ship_module.py` knows about.

**Suggested fix:** accept a mapping as well as a list —

```python
obj = json.load(open(p))
items = obj.items() if isinstance(obj, dict) else ((x[0], x[1]) for x in obj)
for a, b in (tuple(k.split(":")) if isinstance(k, str) else (k, v) ...)
```

or simply accept `[a, b, reason]` and print the reason in the report's
"Protected pairs (not judged)" line, which already exists and currently says
only `REP/REPA`.

---

## 2. `rescue_unassigned.py` does not apply the ambiguity gate

**Defect — a documented invariant has an unguarded back door.**

SKILL.md §3 is explicit:

> `collection_engine.py` enforces this with `AMB_MAX` — at most 2 non-standard
> residues per member … **Any other path that writes a collection must gate the
> same way, and must do it BEFORE clustering.**

`rescue_unassigned.py` is such a path and does not gate. It appended a 310 aa CP
carrying **five** `X` residues (`fig|1128422.3.peg.1`, *Meles meles* fecal virus)
into `collections/Genomoviridae/CP.fasta` — over twice `AMB_MAX`, and reaching
the collection after the engine had finished.

Nothing downstream objected. `install_module.py --check` caught it, which is the
documented backstop, but only after the profiles had been built. Here it cost
nothing because `fasta-cluster-pssm-2.pl` discards `/[BJXZ]/` by default and no
`-x` was set, so no profile was built from it — but a feature declaring
`internal_stop` gets `-x` added automatically by `build_features.py`, and on such
a feature this sequence would have become a profile modelling an N run.

**Suggested fix:** apply the same `AMB_MAX` test in `rescue_unassigned.py` before
adoption, and report the refusals the way the engine does.

---

## 3. `repcontig_budget.py` understated real routing by 52 points

**Gap — the go/no-go gate is a proxy, and on this family the proxy is wrong.**

SKILL.md §6c presents `repcontig_budget.py` as the measurement that decides
whether a module ships:

> The project budget is **25 references per module**. A taxon that cannot reach
> most of its genomes inside that budget is tabled, not forced.

On Genomoviridae it reports **30.6%** of 1,077 near-complete genomes at 25
references, i.e. TABLE, and the per-genus splits do not rescue it
(Gemycircularvirus 37.0%).

Routing is not that measurement. It is one `blastn` per reference per genome at
`-evalue 0.5 -reward 2 -penalty -3 -word_size 11 -soft_masking false`, accepted
at `-mcb 150`. Run with the **25 references the build actually shipped**:

| `min_contig_bit` | routed | |
|---|---|---|
| **150 (the default)** | **874 / 1,077** | **81.2%** |
| 100 | 994 / 1,077 | 92.3% |
| 50 | 1,059 / 1,077 | 98.3% |
| no blastn hit at all | 0 | — |

The proxy clusters with `mmseqs --min-seq-id 0.7 -c 0.5`, and a 2.2 kb genome at
65% identity to a reference clears 150 bits comfortably while failing a 70%
clustering threshold. The gap is largest exactly where it matters most: a small,
divergent genome.

This is the same lesson already in memory as
`measure-with-the-annotators-own-blast` and
`repcontig-coverage-is-a-cluster-statistic`, but §6c does not carry it, and a
reader following §6c alone would have tabled a family that ships at 81%.

**Suggested fix:** have `repcontig_budget.py` do the blastn measurement itself
once candidate references are picked, or at minimum print a line saying the
figure is a clustering proxy and naming the command that measures routing.

---

## 4. `fetch_bvbrc.py --core genome_feature --key genome_id` drops `patric_id` on some rows

**Defect — silent, and it corrupts a join key.**

Fetching the feature table keyed by `genome_id` returned 5,683 rows for 1,223
genomes, of which a number carried an **empty** `patric_id` in the first column
— including the very first row. Those features cannot be joined back to the
protein dump, which is keyed on the feature id.

It surfaced only because a structural assignment keyed on that id came up 29
sequences short and I went looking. Re-fetching the identical fields with
`--key patric_id` over the feature-id list returned **1,926 rows, zero empty**.

**Suggested fix:** `check_dump.py`, or `fetch_bvbrc.py` itself, should refuse a
result whose key field is empty on any row. An empty key is never a valid answer.

---

## 5. There is no kit path for a feature whose members are singletons at the identity floor

**Gap — written twice now, in two taxon workdirs, never in the kit.**

`build_features.py` builds one profile per cluster of `>= -m` members at
`-mi 0.8`. `build_leftover_pssms.py` re-clusters the leftovers at the same `-mi`
with a member floor of **2**. Both are right. Neither can reach a member that is
alone in its cluster at 80% identity — and in a family more divergent than that
floor, that is most of the collection:

| | Genomoviridae CP |
|---|---|
| unique sequences | 571 |
| reached by the main pass | 60 (8 profiles) |
| reached by the leftover pass | 200 (83 profiles) |
| **alone at `-mi 0.8`, reachable by neither** | **313 (55%)** |

Dropping them is not neutral — the skill's own Alpharhabdovirinae P measurement
says the leftovers *are* the population the profiles most need. And lowering
`-mi` is not the answer either, because 0.80 is the project's binning rule.

The answer both times has been a single-sequence profile with the row duplicated
so `psiblast -in_msa` can form a matrix. Smacoviridae wrote
`single_seq_pssms.py` on 17 Dec 2026 for features with **no** profile at all;
Genomoviridae wrote a second one, for features with plenty of profiles and a
long uncovered tail. The two scripts differ only in which pool they read.

**Suggested fix:** fold it into `build_leftover_pssms.py` as a third pass behind
a flag (`--single-seq`), with the BUILD_PARAMS note and the warning that these
cutoffs must be measured rather than generated
(`single-sequence-pssms-need-measured-cutoffs`) emitted automatically.

---

## 6. The putative rescue's 80% bar is above this family's species boundary

**Gap — a global constant that cannot be right for every family, with no way
to state a taxon's own value.**

`annotation_rules.PUTATIVE` is good design: a `putative`/`probable`/`possible`/
`predicted` prefix means the submitter is hedging about *which* protein this is,
so the string is not taken at face value and the record must earn its name by
homology. The comment is right that binning it by name would let one uncertain
submitter's guess train the profile that propagates it.

The bar `rescue_unassigned.py` sets is **≥80% identity over ≥60% of the query**.
That is a reasonable default, but it is a constant, and here it is above the
family's own between-species divergence. ICTV demarcates genomovirid species at
**78% genome-wide identity** (PMID 28458911), so two members of different species
routinely sit below 80% at the protein level, and the capsid has no recognisable
similarity to anything outside the family (PMID 27343045) — there is no outgroup.

The bar left **23 full-length capsid sequences** unplaced, 3.9% of the capsid
collection, and `install_module.py` duly reported them at the gate.

The problem is not that the bar is too high. It is that **identity is the wrong
quantity**, and the kit already knows this elsewhere
(`identity-decides-nothing-without-length-and-e-value`). The question a rescue
must answer is not "how similar is it" but "could it be anything else", and
that is answered by the taxon's own wrong-protein null:

> 100 CP sequences searched against the whole REP collection (1,361 sequences)
> produced **one** hit at E < 1e-3, at 26.3% identity over 118 of 348 residues
> — **coverage 0.34, E = 6.6e-04**.

So in this family a wrong-protein hit cannot reach coverage 0.80 and cannot
reach E = 1e-30. Stated that way the 23 are unambiguous: every one sits at
coverage ≥ 0.86 and E ≤ 3.2e-66, and not one has a single hit at E < 1e-3 to
any collection other than CP. Sixty-two orders of magnitude separate the
weakest adoption from the strongest wrong-protein hit — while on *identity*
the weakest adoption (35.1%) and the null (26.3%) are nine points apart.

`adopt_putative.py` in the Genomoviridae workdir implements the rule and writes
`PUTATIVE_ADOPTION.md` recording every adoption and every refusal with its
reason. It adopted 20 CP and 1 RepA and tabled 18.

**Two things worth taking into the kit:**

1. Let `rescue_unassigned.py` take `--min-cov` / `--max-evalue` and an
   `--exclusive` mode, so a taxon can state a bar it has measured rather than
   inherit one it cannot meet. Keep 80%/60% as the default.
2. **Inside a protected pair, bitscore must not decide the feature.** Running
   the pool on best-hit put `fig|1708653.4.peg.3` — a 191 aa RepA — into REP,
   because REP is the larger collection and shares exon 1. It is the same
   failure that put a 204 aa RepA into REP earlier in this build. The form is
   structural and has to be asked structurally: does the sequence carry the
   *spliced* Rep's C-terminus? It cannot unless it is spliced, because the
   intron is not a multiple of three in 89% of records. Ask that of every hit,
   not the top one — the top hit for this sequence begins at subject residue 33
   and says "not N-terminal", while the next hit down aligns its residue 4 to
   that Rep's residue 7 and says the opposite. One clean N-terminal alignment is
   evidence; another hit's offset is only that reference being partial.

---

## 7. `qc_cross_feature.py` does not read `protected_pairs.json`

**Gap — a documented waiver is honoured by one tool and ignored by the next.**

`audit_bins.py` reads `protected_pairs.json`, prints `Protected pairs (not
judged): REP/REPA`, and the skill requires the file to ship with the module so
the waiver is reproducible.

`qc_cross_feature.py` asks an overlapping question of the same collections and
does not read it. On Genomoviridae it reported **51 MISLABEL findings**, every
one of them the declared pair, with the conclusion:

> One of the two source annotations is wrong.

It is not. RepA is the unspliced product of the rep gene and shares exon 1 with
spliced Rep by construction — two flagged pairs from the same genome are
byte-identical for **217** and **206** residues and then diverge, the Rep
continuing into the SF3 helicase Walker A motif (`GKSRTGKT`, `GESRTGKT`) and
the RepA into the shifted unspliced frame. Perfect identity over most of the
shorter protein is the *definition* of the pair, not evidence against it.

Nothing was wrong with the tool's measurement; the problem is that a curator
who has already answered this question in a file the kit ships has to answer it
again, by hand, 51 times — and the obvious shortcut (skim, see "all REPA/REP",
move on) is exactly how a real CP↔REP collision would be missed. Here there
were none, which I had to check separately to know.

**Suggested fix:** have `qc_cross_feature.py` load `protected_pairs.json` from
the collections directory and report protected pairs in a separate, clearly
labelled section — reported, not suppressed, the way `audit_bins.py` does it.

---

## 8. `measure_cutoff_from_trace.py` hardcodes another family's JSON

**Defect — one line, and it makes the script unusable outside one workdir.**

Line 36:

```python
JSON_PATH = os.path.expanduser("~/lowvan_scratch/VA_herpes/Viral_PSSM.json")
```

There is no flag to override it. The script's own usage line is
`measure_cutoff_from_trace.py <audit_dir> <Module> [FEATURE ...]`, so a caller
has no way to say which module JSON to read, and on any machine without that
herpes workdir it dies on `FileNotFoundError`; on a machine that *has* one it
reads another family's cutoffs and windows and reports confidently against
them.

This is the same shape as `gate_pages.py` falling back to the herpes feature
list. A kit default that names one taxon is a defect in a kit meant for all of
them.

**Suggested fix:** `--json`, defaulting to `<repo>/Viral_PSSM.json` the way
`evaluate_coverage.py` already does — it gets this right and documents why.

Also worth aligning: the script globs `<aud>/<Module>/Anno_GTOs/*.stderr.txt`,
the coverage-audit layout, while `run_gto_eval.py` writes
`<out>/_wd/<genome>/<genome>.stderr.txt`. The panel is the first place a
cutoff can be measured, and the tool cannot read the panel's traces.
(`measure_cutoffs_panel.py` in this workdir reads them directly.)
