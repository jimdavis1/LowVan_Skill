#!/usr/bin/env python3
"""Build a coverage-audit facts file for one Picornaviridae genus module.

Every number comes from a measurement file; every sentence comes from the
hand-written prose file. Nothing here is inferred.

    gen_facts.py <Genus> <prose.json> <out_audit.json>

Measurement inputs (all under ~/lowvan_scratch/picorna):
  fin/<G>/G.*                 genus-only dump        (section 01)
  fin/<G>/registry.json       collect_registry.py    (02, 03)
  fin/<G>/Alignments/.../BUILD_PARAMS                (02)
  coverage/<G>.json           evaluate_coverage.py   (04, 05)
  panel/<G>/panel_eval.tsv    run_gto_eval.py        (06)
  fin/<G>/agg.json, unbinned.json, rarefaction.json  (09)
"""
import collections, glob, json, os, sys

#  Paths were hardcoded to the Picornaviridae layout (~/lowvan_scratch/picorna,
#  fin/<G>). Every other taxon has a different one -- Sedoreoviridae builds in
#  ~/lowvan_scratch/sedo/rota -- so take them as options and keep the old
#  defaults, which leaves the picornavirus invocations working unchanged.
import argparse
ap = argparse.ArgumentParser()
ap.add_argument("taxon")
ap.add_argument("prose")
ap.add_argument("out")
ap.add_argument("--scratch", default=os.path.expanduser("~/lowvan_scratch/picorna"))
ap.add_argument("--workdir", default=None, help="module working dir; default <scratch>/fin/<taxon>")
ap.add_argument("--coverage", default=None, help="default <scratch>/coverage/<taxon>.json")
ap.add_argument("--contigs", default=None, help="default <scratch>/Contigs.<taxon>")
ap.add_argument("--meta", default=None, help="full.tsv for the species count")
ap.add_argument("--panel", default=None, help="default <scratch>/panel/<taxon>/panel_eval.tsv")
#  Three more things were written for one family. The feature ORDER below is the
#  picornavirus genome layout and means nothing to a segmented virus; the §04
#  routing sentence names the Picornaviridae run; the source note points at
#  Picornaviridae/work. Each is now an option that defaults to what it was.
ap.add_argument("--order", default=None,
                help="comma-separated feature keys, in genome order; the rest sort alphabetically after")
ap.add_argument("--family", default="Picornaviridae", help="for the source note's repository path")
ap.add_argument("--meta-species-col", type=int, default=4,
                help="0-based column of --meta holding the species label")
ap.add_argument("--meta-genus-col", type=int, default=3)
ap.add_argument("--routing-note", default=None,
                help="replaces the sentence in 04 describing what routing was measured against; "
                     "%%d rep contigs and %%d used are substituted in that order")
#  The 06 sentence says the panel is HELD OUT, which is true of the picornavirus
#  panels and false of a coverage sample that still holds rep-contig genomes
#  (Parvoviridae, 31 Oct: 4 to 25 per module). Say what the panel actually is.
ap.add_argument("--panel-note", default=None,
                help="replaces the sentence in 06 describing how the panel was drawn; "
                     "%%d is the panel size")
ap.add_argument("--panel-label", default="held-out genomes",
                help="what the 06 tiles and the headline tile call the panel")
a = ap.parse_args()
G, PROSE, OUT = a.taxon, a.prose, a.out


def fill_note(note, ships, used):
    """Substitute the routing counts, with grammar that follows the numbers.

    The old form was `note % (ships, used)` with the plural frozen into the
    sentence, which published "of which 1 were used by the exemplar set" and
    "of which 0 was used". A note may now instead use named fields --
    %(ships)d, %(used)d, %(contigs)s, %(was)s -- and get "1 reference contig
    ... of which 1 was used" without the author having to guess the count.

    Positional notes still work, so nothing written against the old form
    changes. Prefer putting the note in the prose JSON over passing
    --routing-note: the CLI flag is not recorded anywhere, so a page
    regenerated without it silently falls back to the default, which names
    the ten Picornaviridae modules whatever family you are building.
    """
    if "%(" in note:
        return note % {"ships": ships, "used": used,
                       "contigs": "reference contig" + ("" if ships == 1 else "s"),
                       "was": "was" if used == 1 else "were"}
    return note % (ships, used)
S = a.scratch
F = a.workdir or os.path.join(S, "fin", G)
pr = json.load(open(PROSE))

#  The 04 and 06 notes and the panel label describe how THIS module was built,
#  so they belong beside its prose rather than on a command line nobody records.
#  A CLI flag still wins, for a one-off.
panel_label = a.panel_label if a.panel_label != "held-out genomes" else pr.get("panel_label", a.panel_label)
panel_note = a.panel_note or pr.get("panel_note")
mod = json.load(open(os.path.join(F, "%s_Viral_PSSM.json" % G)))[G]
feats = mod["features"]
reg = {f["key"]: f for f in json.load(open(os.path.join(F, "registry.json")))[G]["features"]}
cov = json.load(open(a.coverage or os.path.join(S, "coverage", "%s.json" % G)))
agg = json.load(open(os.path.join(F, "agg.json")))
unb = json.load(open(os.path.join(F, "unbinned.json")))
rar = json.load(open(os.path.join(F, "rarefaction.json")))

def c(n): return "{:,}".format(n)
def P(x, y): return "%.1f%%" % (100.0 * x / y) if y else "\u2014"

#  NOTE: tile values and table cells are html-escaped by gen_coverage_audit,
#  so they carry LITERAL characters (\u00d7 \u2014 \u2265), not HTML entities.
#  Prose blocks are inserted raw and keep entities. Mixing the two produced a
#  headline tile reading "10.8&times;".
#  order features as the genome is laid out, POLY first
#  Genome order for the tables and bars. Like the notes above, this used to be
#  CLI-only, so regenerating a page without --order silently fell back to the
#  PICORNAVIRUS order below -- which contains VP2, VP3 and VP1, so a parvovirus
#  page came back with its capsid rows shuffled to the top and nothing looked
#  broken enough to notice. Keep it in the prose JSON beside the module's text.
_order = a.order or pr.get("feature_order")
if isinstance(_order, str):
    _order = _order.split(",")
ORDER = [k.strip() for k in _order] if _order else \
        ["POLY", "Ldr", "VP0", "VP4", "VP2", "VP3", "VP1", "2A", "2A1", "2A2", "2A3",
         "2B", "2C", "3A", "VPG", "3C", "3D"]
keys = sorted(feats, key=lambda k: (ORDER.index(k) if k in ORDER else 99, k))

# 01 -- the dump
#  THE DUMP STEM IS NOT "G". These three paths were written as the literal
#  string "G.id_name_gs", which is the Picornaviridae convention and nothing
#  else's: Kolmioviridae's dump is Kolmio.*, Circoviridae's is Circovirus.*
#  and Cyclovirus.*. A literal stem makes this script a FileNotFoundError on
#  every taxon that did not happen to name its dump that way, at the last step
#  of the build, after the whole coverage pass has been paid for.
#
#  Resolve it instead: the module's own name first (the common case), then the
#  old literal, then the only *.id_md5 in the directory. Refuse rather than
#  guess when there are several -- picking the wrong dump would report another
#  module's protein counts under this one's name, and nothing downstream could
#  tell.
def dump_stem(d):
    for cand in (G, "G"):
        if os.path.exists(os.path.join(d, cand + ".id_md5")):
            return cand
    found = sorted(glob.glob(os.path.join(d, "*.id_md5")))
    if len(found) == 1:
        return os.path.basename(found[0])[:-len(".id_md5")]
    raise SystemExit(
        "cannot identify the dump stem in %s: no %s.id_md5 and %d candidates"
        % (d, G, len(found)))

ST = dump_stem(F)
gen_ids = [l.split("\t")[0] for l in open(os.path.join(F, ST + ".id_name_gs"))]
species = {l.rstrip("\n").split("\t")[a.meta_species_col]
           for l in open(a.meta or os.path.join(S, "Picorna.full.tsv"))
           if len(l.split("\t")) > a.meta_species_col
           and l.split("\t")[a.meta_genus_col] == G}
n_feat = sum(1 for _ in open(os.path.join(F, ST + ".id_md5")))
n_uniq = sum(1 for _ in open(os.path.join(F, ST + ".uniq.md5")))
n_contig = len(glob.glob(os.path.join(a.contigs or os.path.join(S, "Contigs.%s" % G), "*.fna")))

# 02 -- departures from the documented defaults
def departures(k):
    p = os.path.join(F, "Alignments", G, k, "BUILD_PARAMS")
    if not os.path.exists(p): return "\u2014"
    for l in open(p):
        if l.startswith("departures:"):
            raw = l.split(":", 1)[1].strip()
            d = {} if raw == "none" else json.loads(raw)
            #  early BUILD_PARAMS recorded dash-keyed defaults as departures
            DEF = {"m": "5", "mi": "0.8", "mc": "0.8"}
            d = {k.lstrip("-"): str(v) for k, v in d.items()}
            d = {k: v for k, v in d.items() if DEF.get(k) != v}
            return ", ".join("-%s %s" % kv for kv in sorted(d.items())) or "defaults"
    return "defaults"

n_pssm = sum(len(reg[k]["pssms"]) for k in keys if k in reg)
build_rows = [[k, feats[k]["anno"], feats[k].get("gene_symbol", ""),
               c(reg[k]["n"] or 0) if k in reg else "0",
               ("\u2014 (special)" if "special" in feats[k]
                else str(len(reg[k]["pssms"])) if k in reg else "0"), departures(k)] for k in keys]

# 03 -- cutoffs and self-recall
def cut(k, f):
    #  a special feature is called by an external program, not scored by a PSSM,
    #  so it declares no bit_cutoff or coverage_cutoff
    if "special" in feats[k]: return "\u2014"
    return str(feats[k].get(f, "\u2014"))
cut_rows = [[k, cut(k, "bit_cutoff"), cut(k, "coverage_cutoff"),
             c(feats[k].get("min_len", 0)), c(feats[k].get("max_len", 0))] for k in keys]
recall = ", ".join("%s %d/%d" % (k, reg[k]["called_inrange"], reg[k]["n_inrange"])
                   for k in keys if k in reg and reg[k].get("n_inrange"))
tot_c = sum(reg[k]["called_inrange"] or 0 for k in keys if k in reg)
tot_n = sum(reg[k]["n_inrange"] or 0 for k in keys if k in reg)

# 04 -- routing
ex = cov["exemplars"]; unr = cov["unrouted"]
rows = [r for r in cov["rows"] if r.get("module") == G]
#  annotate_by_viral_pssm.pl emits a no_features_called sentinel so a routed
#  genome keeps its taxon assignment; it reaches the table as an empty symbol.
#  It is not a feature -- count those genomes separately.
empty = [r for r in rows if not [k for k in r["calls"] if k]]
for r in rows: r["calls"] = [k for k in r["calls"] if k]
other = collections.Counter(r.get("module") for r in cov["rows"]
                            if r.get("module") not in (G, None, "", "UNROUTED"))
routed = len(rows)
#  How many of the module's own rep contigs were the best BLASTn hit for at
#  least one exemplar. This used to be len(cov["flags"]), which worked only
#  because the flat path mistakenly filled 'flags' with rep contig names. The
#  GTO path fills it with real feature_quality_flags, so the same expression
#  silently became "how many distinct quality flags fired" -- and published
#  "of which 0 were used" for Protoparvovirus and "of which 1" for
#  DensovirinaeAmbi. evaluate_coverage.py now measures it directly.
#  AND IT IS PER MODULE. One coverage pass can evaluate a whole family:
#  Circoviridae runs Circovirus and Cyclovirus through a single pass, and the
#  summary `own` collapses to whichever module won the most rows. Published on
#  the other module's page it is simply another module's number -- Cyclovirus
#  would have reported Circovirus's 25 of 49. Prefer this taxon's own entry.
_ru = cov.get("refs_used")
if isinstance(_ru, dict):
    _bm = (_ru.get("by_module") or {}).get(G)
    refs_used = (_bm or _ru).get("own")
else:
    refs_used = _ru
if refs_used is None:
    raise SystemExit(
        "coverage json has no 'refs_used': regenerate it with the current "
        "evaluate_coverage.py. Do not fall back to len(flags) -- it is right "
        "only for the flat path and wrong by construction for the GTO path.")

# 05 -- per-feature presence in routed exemplars.
#  The feature table reports the GENE SYMBOL, not the JSON feature key, and the
#  two differ wherever a key was made filename-safe: Enterovirus VPG/VPg,
#  Cardiovirus LSTAR/L* and 2BSTAR/2B*. Counting by key silently returned 0 for
#  those and dropped full_set to 0 as well.
sym = {k: feats[k].get("gene_symbol", k) for k in keys}
seen = collections.Counter()
for r in rows:
    for k in set(r["calls"]): seen[k] += 1
#  AND THE CALL NAME IS CASE-FOLDED WHEN THE FEATURE HAS NO gene_symbol.
#  evaluate_coverage.py takes the gene symbol from the GTO's alias_pairs when
#  there is one, and otherwise falls back to `rest.lower()` -- the profile name
#  with the module and the numeric id stripped, LOWERCASED. So a module whose
#  features declare no gene_symbol reports its calls as 'rdrp', 'cp', 'orf3'
#  while the JSON declares 'RDRP', 'CP', 'ORF3', and an exact match returns 0
#  for every feature.
#
#  Measured on Orthocurvulavirus, 21 Dec 2026: 20/21, 19/21 and 6/21 would all
#  have been published as 0, and full_set with them. The only symptom was the
#  NOTE below, which is printed to stderr and does not stop the run.
seenl = {str(k).lower(): v for k, v in seen.items()}
pres = {k: max(seen.get(k, 0), seen.get(sym[k], 0),
               seenl.get(str(k).lower(), 0),
               seenl.get(str(sym[k]).lower(), 0)) for k in keys}
_known = {str(x).lower() for x in list(keys) + list(sym.values())}
unknown = sorted(x for x in seen if str(x).lower() not in _known)
if unknown: print("  NOTE: calls with no declared feature: %s" % unknown, file=sys.stderr)
#  Two classes of feature must not count toward "every feature":
#   - special: called by an external program and absent from the flat table
#   - not_universal: named in the prose file, proteins a part of the genus
#     genuinely lacks (cardiovirus L* is absent from EMCV; 2B* exists only there)
NOTU = set(pr.get("not_universal", [])) | {k for k in keys if "special" in feats[k]}
core = [k for k in keys if k not in NOTU]
#  Match on EITHER the key or the gene symbol, exactly as `pres` above does.
#  A coverage run records whatever name the module carried at the time, so a
#  later symbol change leaves the two out of step: renaming the picornavirus
#  polymerase 3D -> RDRP made this subset test match nothing and dropped
#  Enterovirus from "2690 of 2856 get every core feature" to 0 of 2856, with
#  no error anywhere. Nothing had been re-measured; only a label moved.
full = sum(1 for r in rows
           if all((k in r["calls"]) or (sym[k] in r["calls"]) for k in core))
n_empty = len(empty)
#  ONE BAR PER GENE SYMBOL, not per key. Two features may share a symbol on
#  purpose: Cyclovirus declares REP and REP_SPLICED with the same annotation
#  string and the same symbol, so that where the splice caller finds the
#  joined product it retires the collinear fragment instead of reporting one
#  gene twice. The coverage table records the symbol, so `pres` is already the
#  union -- and emitting a bar per key printed that identical union twice,
#  under the same label, which reads as two independent measurements that
#  happen to agree. Fold them, and name the keys in the caption so the reader
#  knows the bar covers both.
_bykey = collections.defaultdict(list)
for k in keys:
    _bykey[sym[k]].append(k)
bars = []
for k in keys:
    s = sym[k]
    if bars and any(b[0] == s for b in bars):
        continue
    share = _bykey[s]
    cap = "%d of %d routed exemplars" % (pres[k], routed)
    if len(share) > 1:
        cap += " (%s together; they share one annotation string)" % " and ".join(share)
    bars.append([s, "%.1f" % (100.0 * pres[k] / routed if routed else 0),
                 round(100.0 * pres[k] / routed, 1) if routed else 0, cap])
cmp_ = [k for k in core if k != "POLY"]
best = max((pres[k] for k in cmp_), default=0)
#  name them the way the bars above do -- the table reports the gene
#  symbol, so reporting the JSON key here printed "VP8STAR, VP5STAR"
#  under a chart labelled VP8*, VP5*.
lagging = [sym[k] for k in cmp_ if best - pres[k] >= 0.20 * routed]

# 06 -- held-out panel through the GTO quality pipeline
pe = a.panel or os.path.join(S, "panel", G, "panel_eval.tsv")
prow = [l.rstrip("\n").split("\t") for l in open(pe)][1:]
n_p = len(prow)
nothing = sum(1 for r in prow if int(r[1]) == 0)
noflag = sum(1 for r in prow if int(r[1]) > 0 and int(r[2]) == 0 and int(r[3]) == 0)
clean = sum(1 for r in prow if int(r[1]) > 0 and int(r[2]) == 0 and int(r[3]) == 0 and int(r[4]) == 0)
flagged = n_p - clean - nothing
ftally = collections.Counter()
for r in prow:
    for f in (r[5] if len(r) > 5 else "").split("; "):
        if f.strip(): ftally[f.strip()] += 1

# 09 -- collapse and rarefaction
bound = [a for a in agg if a["key"] in feats]
#  same definition as gen_collapse.py, so the tile and the collapse page agree
nstr = sum(a["nstrings"] for a in agg)
nanno = len({a["anno"] for a in agg})
collapse = nstr / float(nanno) if nanno else 0
if rar.get("unit") != "proteins": sys.exit("rarefaction.json is genome-level; re-run annotation_rarefaction.py")
n_r = rar["n_genomes"]
#  annotation_rarefaction.py writes a DECLINED record -- {"insufficient": ...,
#  "reason": ...} with no curve -- when the module and the deposited table
#  share too few proteins to rarefy honestly. A one-genome module such as
#  Bossavirus overlaps on 9 proteins against a floor of 40. That is the right
#  output, but this generator used to index the curve keys unconditionally and
#  die with KeyError: 'module_at_common', leaving the PREVIOUS coverage-audit
#  page in place -- which the content gate then passed, because a stale page
#  contains everything it checks for. Say the module is too small instead.
rar_declined = bool(rar.get("insufficient"))
if rar_declined:
    fold = 0
else:
    fold = rar["source_at_common"] / rar["module_at_common"] if rar["module_at_common"] else 0
#  agg["anno"] is frozen into the collapse measurement when it is written, so
#  it goes stale the moment a feature's annotation string is edited -- section
#  02 showed the corrected Amdoparvovirus NS3 string while section 09 still
#  showed the retired one, on the same page. The module JSON is the live truth.
_live = {k: (v.get("anno") or "") for k, v in feats.items()} if isinstance(feats, dict) else {}
agg_rows = [[a["key"], _live.get(a["key"]) or a["anno"], str(a["nstrings"])]
            for a in sorted(bound, key=lambda a: -a["nstrings"])]
others = [o for o in agg if o["key"] not in feats]
#  NOT `for a in ...`: `a` is the argparse namespace at module scope, and a
#  plain for-loop rebinds it (a comprehension would not). Any module with an
#  aggregated key that is not a modelled feature -- Birnaviridae has PEP11,
#  PEP7A and PEP7B -- then died at the next `a.routing_note` with
#  "'dict' object has no attribute 'routing_note'".
for o in others:
    agg_rows.append(["<i>%s</i>" % o["key"].lower(), "not modelled", str(o["nstrings"])])
agg_rows.append(["<i>unbound</i>", "\u2014", str(len(unb))])

slug = G.lower()
facts = {
 "title": "%s Coverage Audit" % G,
 "eyebrow": "LowVan &middot; %s module &middot; %s" % (G, pr["date"]),
 "h1": pr["h1"],
 "standfirst": pr["standfirst"],
 "headline_tiles": [
   [str(len(keys)), "features, all with profiles" if all(k in reg and reg[k]["pssms"] for k in keys) else "features"],
   [str(n_pssm), "PSSMs"],
   ["%d/%d" % (routed, ex), "exemplars routed"],
   [P(clean, n_p), panel_label + " genuinely clean"],
   ["%.1f\u00d7" % collapse, "string collapse"],
   ["\u2014" if rar_declined else "%.1f\u00d7" % fold,
    "too few shared proteins to rarefy" if rar_declined
    else "vocabulary collapse at equal proteins sampled"]],
 "sections": [
  {"num": "01", "title": "What the module covers", "lede": pr["lede01"], "blocks":
    [{"type": "prose", "html": h} for h in pr["p01"][:1]] +
    [{"type": "table", "headers": ["", "count"], "rows": [
       ["genomes in the BV-BRC protein dump", c(len(gen_ids))],
       ["protein features", c(n_feat)],
       ["unique sequences", c(n_uniq)],
       ["genomes with a contig \u2265 5 kb", c(n_contig)],
       ["species", c(len(species))]]}] +
    [{"type": "prose", "html": h} for h in pr["p01"][1:]] +
    #  The genome map, when one has been generated. check_artifact_html.py
    #  fails a coverage audit that has no genome map ("gate is TWO svgs"),
    #  and until now no block type emitted one -- only the saturation curve
    #  in section 09 was lifted, so every audit shipped with a single svg
    #  and had the map pasted in by hand or not at all.
    ([{"type": "figure", "from": "%s-genome-map.svg" % slug}]
     if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(a.out)),
                                    "..", "%s-genome-map.svg" % slug)) else [])},
  {"num": "02", "title": "How it was built", "lede": pr["lede02"], "blocks":
    [{"type": "table", "headers": ["feature", "annotation", "symbol", "collection", "profiles", "departures"],
      "rows": build_rows}] + [{"type": "prose", "html": h} for h in pr["p02"]]},
  {"num": "03", "title": "Where the cutoffs sit", "lede": pr["lede03"], "blocks":
    [{"type": "table", "headers": ["feature", "bit_cutoff", "coverage_cutoff", "min_len", "max_len"], "rows": cut_rows}] +
    [{"type": "prose", "html": h} for h in pr["p03"]] +
    [{"type": "verdict", "kind": "ok", "html":
      "Self-recall against each feature's own in-range collection: <b>%d of %d (%s)</b> &mdash; %s. "
      "This is a floor, not a validation; the genome-level figures are in &sect;05 and &sect;06." % (tot_c, tot_n, P(tot_c, tot_n), recall)}]},
  {"num": "04", "title": "Does it route?", "lede": pr["lede04"], "blocks": [
     {"type": "table", "headers": ["", "count", "%"], "rows": [
       ["genomes \u2265 5 kb, clustered at 95% nucleotide identity", c(ex), "\u2014"],
       ["routed to %s" % G, c(routed), P(routed, ex)]] +
       [["routed to %s" % m, c(n), P(n, ex)] for m, n in other.most_common()] +
       [["unrouted", c(len(unr)), P(len(unr), ex)]]},
     {"type": "prose", "html": fill_note(a.routing_note or pr.get("routing_note") or
       "%d rep contigs ship with the module; %d of them are the best BLASTn hit for at least one exemplar. "
       "Routing was measured against the ten Picornaviridae modules only &mdash; nucleotide BLASTn cannot reach the routing "
       "threshold across virus families, and leaving the other 56 modules' 558 rep contigs out cut the run time four-fold.",
       len(mod.get("close_genomes", {})), refs_used)}] + [{"type": "prose", "html": h} for h in pr["p04"]]},
  {"num": "05", "title": "Does it call the proteins?", "lede": pr["lede05"], "blocks": [
     {"type": "bars", "rows": bars, "unit": "%"},
     {"type": "prose", "html": "<b>%d of %d routed exemplars get every one of the %d core features.</b> %s" % (full, routed, len(core),
       ("Features trailing the best-called core protein by 20 points or more: <b>%s</b>." % ", ".join(lagging))
       if lagging else "No core feature trails the best-called one by 20 points or more.")
       + ("" if not n_empty else " <b>%d routed exemplar(s) cleared no profile at any feature</b> and are counted here as calling nothing." % n_empty)
       + ("" if not NOTU else " Excluded from that count: %s &mdash; %s." % (
           ", ".join(sorted(NOTU)),
           "called by an external program and absent from this table, or a protein part of the genus does not encode"))}] +
     [{"type": "prose", "html": h} for h in pr["p05"]]},
  {"num": "06", "title": "Are the calls right?", "lede": pr["lede06"], "blocks": [
     {"type": "tiles", "items": [[str(n_p), panel_label], [str(noflag), "no genome/contig flags"],
        [str(clean), "genuinely clean"], [str(flagged), "flagged"], [str(nothing), "called nothing"],
        [P(clean, n_p), "clean"]]},
     {"type": "prose", "html": (panel_note or
       "The panel is %d genomes drawn round-robin across species from this genus's own BV-BRC contigs, "
       "with every rep-contig reference genome excluded, built into GTOs with <code>rast-create-genome</code> and scored "
       "by <code>viral_genome_quality.pl</code>.") % n_p +
       #  A panel_note supplied from the prose JSON may already end with this
       #  definition; appending it unconditionally printed it twice in the same
       #  paragraph on the Amdoparvovirus page.
       ("" if "Genuinely clean" in (panel_note or "")
        else " <i>Genuinely clean</i> means no genome, contig or feature flag at all.")}] +
     ([{"type": "pre", "text": "\n".join("%4d  %s" % (n, f) for f, n in ftally.most_common(12))}] if ftally else []) +
     [{"type": "prose", "html": h} for h in pr["p06"]]},
  {"num": "07", "title": "What it cannot do", "lede": pr["lede07"], "blocks":
     [{"type": "prose", "html": h} for h in pr["p07"]] +
     [{"type": "verdict", "kind": "warn", "html": pr["verdict07"]}]},
  {"num": "08", "title": "What the run found", "lede": pr["lede08"], "blocks":
     [{"type": "prose", "html": h} for h in pr["p08"]]},
  {"num": "09", "title": "What the vocabulary bought", "lede": pr["lede09"], "blocks": [
     {"type": "figure", "from": "%s-vocabulary-saturation.html" % slug},
     {"type": "table", "headers": ["feature", "annotation string", "source strings absorbed"], "rows": agg_rows},
     {"type": "prose", "html":
       ("No rarefaction curve is drawn for this module. The module and the deposited annotation table "
        "share %s genome(s), carrying %s module calls against %s source product records &mdash; too few "
        "to shuffle into a curve that would mean anything, so the measurement was declined rather than "
        "estimated. %s The table above still reports what each feature's annotation string absorbed." %
        (c(n_r), c(rar.get("n_proteins_module", 0)), c(rar.get("n_proteins_source", 0)),
         rar.get("reason", "")))
        if rar_declined else
        "Rarefaction over proteins: every annotated protein in the %s genomes both sources annotate "
       "(%s source product records, %s module calls) shuffled %d times and drawn one at a time. Both curves start at zero. "
       "The source vocabulary reaches <b>%d</b> distinct strings, the module's <b>%d</b>. At the depth both reach, %s proteins, "
       "free text has used <b>%.1f strings against %.1f &mdash; a %.1f-fold difference.</b> "
       "The source reaches 95%% of its final size after %s proteins, the module after %s." %
       (c(n_r), c(rar["source"]["n"]), c(rar["module"]["n"]), rar["replicates"], rar["source_total"], rar["module_total"],
        c(rar["common_n"]), rar["source_at_common"], rar["module_at_common"], fold, c(rar["source_knee"]), c(rar["module_knee"]))}] +
     [{"type": "prose", "html": h} for h in pr["p09"]]}],
 "source_note": "Generated from <code>%s_audit.json</code> by <code>gen_coverage_audit.py</code>; the numbers by "
   "<code>gen_facts.py</code> from collect_registry.py, evaluate_coverage.py, run_gto_eval.py, collect_synmap.py and "
   "annotation_rarefaction.py output in <code>%s/work/%s/</code>. All citations in this module are "
   "model-proposed and carried in PMID_claude_generated; none has been read and confirmed by a curator." % (slug, a.family, G),
}
json.dump(facts, open(OUT, "w"), indent=1)

#  the numbers the prose has to agree with
print(json.dumps({"genus": G, "features": len(keys), "pssms": n_pssm, "dump_genomes": len(gen_ids),
  "features_dump": n_feat, "uniq": n_uniq, "contigs": n_contig, "species": len(species),
  "exemplars": ex, "routed": routed, "unrouted": unr, "other_modules": dict(other),
  "presence": {k: pres[k] for k in keys}, "full_set": full,
  "core_features": len(core), "not_universal": sorted(NOTU),
  "routed_called_nothing": n_empty, "lagging": lagging,
  "panel": {"n": n_p, "noflag": noflag, "clean": clean, "flagged": flagged, "nothing": nothing,
            "flags": dict(ftally.most_common(12))},
  "selfrecall": [tot_c, tot_n], "collapse": round(collapse, 1), "nstrings": nstr, "unbound": len(unb),
  "unbound_top": unb[:8],
  "rarefaction": ({"genomes": n_r, "declined": True, "reason": rar.get("reason", ""),
                   "src_prot": rar.get("n_proteins_source", 0),
                   "mod_prot": rar.get("n_proteins_module", 0),
                   "src": rar.get("source_total", 0), "mod": rar.get("module_total", 0)}
                  if rar_declined else
                  {"genomes": n_r, "src_prot": rar["source"]["n"], "mod_prot": rar["module"]["n"],
                   "src": rar["source_total"], "mod": rar["module_total"], "common": rar["common_n"],
                   "src_knee": rar["source_knee"], "mod_knee": rar["module_knee"],
                   "fold": round(fold, 1)}), "departures": {k: departures(k) for k in keys},
  #  THE COLLECTION SIZE IS THE IN-RANGE COUNT, NOT THE POOL.
  #
  #  collect_registry.py records two numbers per feature and its own docstring
  #  says to report both: "n" folds the <FEAT>.outliers.fasta split into the
  #  denominator, "n_inrange" is the collection the profiles were actually
  #  built from. Reporting "n" as "built from N sequences" counts material the
  #  build deliberately excluded.
  #
  #  It is right to fold the outliers in only where they are a length-split of
  #  full-length proteins. Where they are partial single-gene submissions it is
  #  badly misleading -- the case collect_registry cites for Hepeviridae, and
  #  the case here: Orthocurvulavirus, 21 Dec 2026, would have published
  #  "built from 165 sequences" for a build that used 102, because RDRP carries
  #  36 outliers and CP 27.
  "collections": {k: (reg[k].get("n_inrange", reg[k]["n"]) if k in reg else 0)
                  for k in keys},
  "collections_pool": {k: (reg[k]["n"] if k in reg else 0) for k in keys}},
  indent=1))
