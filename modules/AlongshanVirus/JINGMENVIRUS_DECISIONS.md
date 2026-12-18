# Decisions parked for Jim — Jingmenvirus build (18 Dec 2026)

Each has a provisional default already in force, so nothing is blocked.

## D1. Does the Alongshan module take in Yanggou / Baishan / Takachi?

Baishan forest tick virus, Takachi virus and Yanggou tick virus share the
**ALSV genome organisation exactly** — VP1a + VP1b + nuORF on segment 2, VP2
and VP3 separated on segment 4 — and sit at 71–89% protein identity to ALSV,
which is inside the range one module normally spans.

    NSP1 83–86%   NSP2 80–86%   VP2 83–85%   VP3 72–82%   nuORF 69%

Together they are 270 more genome records (225 + 25 + 20).

**Provisional default: the module is Alongshan virus ONLY**, because that is
what was asked for. Including them is a one-line change to the species filter
plus a rebuild of the collections.

**MEASURED AFTER THE BUILD, 18 Dec 2026 — this is better than the paragraph
above predicted.** The prediction was that those three species "will mostly
fail to route". They do not. Every one of them present in the merged set
routes to AlongshanVirus and is fully annotated by its profiles:

    Yanggou tick virus          15 genomes   7 features called on 15, 15, 15, 15, 15, 14, 7
    Baishan forest tick virus    5 genomes   every feature on all 5
    Takachi virus                5 genomes   every feature on all 5

So the real question is narrower than it looked. It is **not** "will they be
annotated" — they are. It is:

1. Should the collections be rebuilt to *include* their sequences, which would
   make the profiles broader and probably raise VP1a (7 of 15 on Yanggou is the
   one soft number above); and
2. Should the module be **renamed**, since "AlongshanVirus" now annotates four
   species and is named for one. See [[D2]] — the same objection, now with a
   measurement behind it.

The cost of doing nothing is a naming problem, not a coverage problem. A
curator looking for Yanggou tick virus would not think to look in a module
called AlongshanVirus, and §07 of the coverage audit says so in those terms.

## D2. Module names — ANSWERED FROM THE LITERATURE, still yours to overrule

ICTV MSL41 (Feb 2026, PMID 43109559) ratifies the genus **`Jingmenvirus`** —
not "Orthojingmenvirus" — holding exactly **one** species,
*Jingmenvirus rhipicephali*, which is Jingmen tick virus. **Alongshan virus has
no ratified species.**

So a genus name exists, but it would be wrong on both modules: naming either
`Jingmenvirus` would claim a genus-wide scope neither has, and the genus's one
species is JMTV alone. Per the standing rule — no ratified genus for the
module's membership, name it for the commonest species — the names stay
`JingmenTickVirus` and `AlongshanVirus`. Renaming is a one-line change until
`ship_module.py` runs.

## D3. Segment naming

Per the standing rule, segments are named for their primary protein:
`NSP1 Segment`, `NSP2 Segment`, `VP1 Segment` (JMTV) / `VP1a Segment` (ALSV),
`VP2 Segment`. Note the deposits number these segments 1–4 inconsistently
between papers, which is why no number appears in the name.

## D4. The nuORF annotation string

The protein is real and conserved (BUILD_NOTES §3) but I have no function for
it yet. Provisional string: `Uncharacterized lineage-specific protein`, symbol
`NUORF`. If the literature names a function it is a one-line JSON edit — the
annotation is not baked into the PSSM.


## D5. Alternative initiators: split, merged, and `require_met_start` on every CDS

Four collections hold two populations that start at two different in-frame
ATGs. Measured on the module's own members, 18 Dec 2026:

| module | feature | long form | short form | offset |
|---|---|---|---|---|
| JingmenTickVirus | VP1 | 754 aa, n=97 | 744 aa, n=20 | 10 |
| JingmenTickVirus | VP3 | 538 aa, n=85 | 501 aa, n=19 | 37 |
| AlongshanVirus | VP1a | 498 aa, n=25 | 481 aa, n=59 | 17 |
| AlongshanVirus | VP1b | 335 aa, n=23 | 266 aa, n=30 | 69 |

Both forms begin at a real ATG, so neither is wrong, and a single alignment of
both frays at the N-terminus. The consequence was measured: with one profile
per feature and no Met gate, **35 of 324 taxon-wide calls did not begin with
Met** — 10 of 13 VP1b calls among them, one of them 377 aa starting at Proline,
41 residues of which the genome does not translate as protein. Turning
`require_met_start` on alone removed every headless call and cost 35 calls,
VP1b falling from 13 to 3.

**Default in force:** split each pair before clustering, build a profile for
each half, and merge the two profiles back into ONE feature with
`merge_feature_profiles.py` — the Orthohepadnavirus P17 pattern. The annotator
scores both and keeps the better, which is that genome's own initiator.
`require_met_start: 1` is set on every CDS feature in both modules, which is
what makes the choice binding. `protected_pairs.json` records the four pairs so
the bin audit does not read them as duplicate bins.

## D6. The VP1a-b frameshift is the weakest claim in the build

`AlongshanVirus VP1AB` is declared `special: transcript_edit` on an
`A_AAA_AAC` heptamer. PMID 32224888 names the heptamer class but not the ALSV
nucleotide, so the slip site was measured here and confirmed on 75 genomes;
the junction itself rests on the general tandem-slippage rule alone, with no
mass spectrometry for this heptamer in any virus. No ALSV record annotates the
product. It is declared, it is built, and every page says what class of
evidence it has. If you would rather it did not ship, deleting it is one JSON
key and one reference file.
