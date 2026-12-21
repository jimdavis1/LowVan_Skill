#!/usr/bin/env python3
"""Turn homology bins into a features.json, applying the LowVan annotation rules.

The annotation string says WHAT THE PROTEIN DOES.  It must carry:
  - no locus tag and no ORF number        (a coordinate in one genome)
  - no other group's coined family name   (B22R-family, MC089L homologue)
  - no taxon prefix, no qualifier (partial/truncated)
and it should carry a DOMAIN where one is measured, because a domain is a
checkable property of the sequence rather than a naming convention.

Precedence for the string:
  1. an existing vocabulary string whose protein this clearly is   (reuse first)
  2. the dominant deposited label, if it is a real functional name
  3. "<Domain> domain-containing protein" from the CDD scan
  4. "Uncharacterized lineage-specific protein"

The tag goes in the feature KEY, which is internal. `gene_symbol` is
left EMPTY unless the vocabulary file supplies a real, literature-backed
symbol: a positional ORF number is not a gene symbol.

Usage: make_features.py --work DIR --module M [--vocab TSV] [--out features.json]
"""
import argparse, os, re, json, csv, collections, sys

TAG = re.compile(r"\b(ORF|Allo|AC|BF|MC|CNPV|FPV|MSV|AHEV|OPG)[\s_-]?\d+[A-Za-z]{0,2}(_\d+)?\b", re.I)
VACC = re.compile(r"\b[A-Z]\d{1,3}[LR]\b")              # vaccinia-style locus tag
FAMNAME = re.compile(r"\b[A-Z]{1,3}\d{1,3}[LR]?[-/](family|superfamily|type|like)\b|"
                     r"\b\w+\d+\s+(homologue|homolog)\b", re.I)
QUAL = re.compile(r",?\s*\b(partial|truncated|fragment|putative|probable|predicted)\b\s*", re.I)
GENERIC = re.compile(r"^(hypothetical|unnamed|uncharacteri[sz]ed|unknown|"
                     r"predicted)\s*(protein)?$|^protein\s*-?\d*$|^$|"
                     r"^r?otein\b|^rotein$|"
                     #  What is LEFT once a foreign family name is stripped out
                     #  of "B22R-family protein" or "MC089L-like protein" is
                     #  "Family protein" / "Like protein" -- a fragment of a
                     #  name, not a name. Acipenserid had four features called
                     #  "Family protein". Fall through to the domain or to
                     #  uncharacterized instead.
                     r"^(family|like|type|related|associated|containing)\s*"
                     r"(protein)?$|^(putative|probable)$", re.I)
# CDD short names that name the HUMAN protein a domain was characterised in,
# not this virus's gene -- keep the domain family, drop the instance.
INSTANCE = re.compile(r"_(BRCA1|TRIM\d+|MDM2|CBL|PML|RNF\d+)\b|^(TRIM|BRCA|MDM)\d*", re.I)

def domain_phrase(short, title):
    """A domain name fit for an annotation string, or None."""
    if not short: return None
    s = short
    # strip CDD's subclass machinery: SPRY_PRY_C-I_1 -> SPRY_PRY, RING-HC_BRCA1 -> RING-HC
    s = re.sub(r"_C-[IVX]+(_\d+)?$", "", s)
    s = re.sub(r"_\d+$", "", s)
    s = INSTANCE.sub("", s).strip("_-")
    s = s.replace("_", " ").strip()
    if not s or len(s) < 2: return None
    if re.match(r"^DUF\d+$", s, re.I): return None   # "domain of unknown function" says nothing
    if re.match(r"^(PHA|PRK|PTZ|MTH|COG|CHL|cd|pfam|smart|TIGR)\d+$", s, re.I):
        return None                                   # a CDD model id, not a name
    #  A DOMAIN NAME CAN ITSELF BE A LOCUS TAG.  CDD carries models named
    #  "ORF158L-like", "MC089L", "B22R-family" -- taking those would propagate
    #  exactly the nomenclature the rule excludes, by a different route.
    if TAG.search(s) or VACC.search(s) or FAMNAME.search(s):
        return None
    if re.match(r"^(ORF|Orf)\s*\d+", s): return None
    return s

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True, help="the module work dir holding bins.json")
    ap.add_argument("--module", required=True)
    ap.add_argument("--vocab", default=os.path.expanduser(
        "~/lowvan_runtime/kit-new12/skill/assets/annotation-vocabulary.tsv"))
    ap.add_argument("--out", default=None)
    ap.add_argument("--segment", default="Single DNA Segment")
    ap.add_argument("--vocab-inherit", nargs="*", default=None,
                    help="taxa this module may inherit a gene_symbol from, "
                         "normally its family; without it only the module's "
                         "own vocabulary rows supply a symbol")
    ap.add_argument("--small-bin", type=int, default=12,
                    help="bins smaller than this get -m 2")
    a = ap.parse_args()
    W = a.work
    bins = json.load(open(os.path.join(W, "bins.json")))
    dom = {}
    dp = os.path.join(W, "collections", a.module, "DOMAINS.tsv")
    if os.path.exists(dp):
        for r in csv.DictReader(open(dp), delimiter="\t"):
            if r.get("n_hits") not in ("0", "", None):
                dom[r["collection"]] = (r.get("short_name", ""), r.get("title", ""),
                                        r.get("evalue", ""))
    #  THE VOCABULARY IS KEYED BY TAXON, AND THE TAXON IS THE POINT.
    #  This read used to drop column 1 and key on the annotation string alone,
    #  with setdefault, so the alphabetically first taxon in the file won every
    #  string it shared.  "RNA-dependent RNA polymerase" is listed under
    #  Alphacoronavirus, so EVERY module whose RdRp carried that string
    #  inherited gene_symbol NSP12 -- the coronavirus nsp12 mature peptide
    #  stamped onto the standalone RdRp ORF of three Botourmiaviridae modules.
    #  Measured 20 Dec 2026: 226 features repo-wide hold a symbol that came
    #  from a row for some other taxon.  Most are harmless (Enterovirus VP1
    #  inheriting the Picornaviridae VP1 row is right), which is exactly why it
    #  went unseen for so long.
    #
    #  Key on (taxon, annotation).  Fall back to a row for an ANCESTOR of this
    #  module -- the family row serving its genera is the whole reason the file
    #  has family rows -- and never to an unrelated taxon.  Ancestry is not
    #  derivable here, so the fallback is an explicit opt-in: --vocab-inherit
    #  names the taxa this module may inherit from.  With none given, only the
    #  module's own rows apply and the annotation still comes through; just the
    #  symbol stays empty, which is the safe direction.
    vocab, vocab_anno = {}, {}
    if os.path.exists(a.vocab):
        allow = {a.module} | set(a.vocab_inherit or [])
        for r in csv.DictReader(open(a.vocab), delimiter="\t"):
            an = (r.get("Annotation") or "").strip()
            if not an:
                continue
            tx = (r.get("Taxon") or "").strip()
            sym = (r.get("Symbol") or "").strip()
            #  the canonical spelling of the string is taxon-independent
            vocab_anno.setdefault(an.lower(), an)
            if tx in allow:
                #  the module's own row beats an inherited one
                if an.lower() not in vocab or tx == a.module:
                    vocab[an.lower()] = (an, sym)
        for k, v in vocab_anno.items():
            vocab.setdefault(k, (v, ""))

    CD = os.path.join(W, "collections", a.module)
    feats, stats, renames = {}, collections.Counter(), []
    #  The _2.._N suffixes are handed out in ITERATION ORDER, and bins.json is
    #  written in sorted-FILENAME order. Since the files are then renamed to
    #  match the keys, the next run sorts differently and hands the same
    #  numbers to different bins -- the assignment permutes on every rebuild
    #  and never settles. Anything a curator keys on a feature name
    #  (protected_pairs.json, accepted_*.tsv, a JSON flag) drifts with it, and
    #  a protected pair naming a stale key fails OPEN.
    #
    #  Order the bins by something the rename cannot touch instead: the bin's
    #  own representative sequence. The assignment then depends only on bin
    #  CONTENT, so it reproduces across rebuilds and reaches a fixed point
    #  after the one rename that corrects it.
    bins = sorted(bins, key=lambda b: (str(b.get("rep", "")), str(b.get("key", ""))))
    for b in bins:
        key = b["key"]
        allcount = sum(c for _, c in b.get("top_labels", [])) or 1
        labs = [l for l, c in sorted(b.get("top_labels", []), key=lambda x: -x[1])
                if c >= 2 or c >= 0.2 * allcount]
        top = labs[0] if labs else ""
        # gene_symbol is a GENE SYMBOL, and a positional ORF number is not one.
        # ORF28 is where this gene sits in ONE deposit; the same gene is ORF31
        # in the next strain. Writing it here stamps one genome's coordinate
        # onto every genome annotated -- locus-tag propagation wearing a
        # different field name. Only a curated symbol from the vocabulary file
        # earns this field; otherwise it stays empty.
        symbol = ""
        anno = None; src = None
        # 1/2. a real functional name among the deposited labels
        for l in labs:
            c = QUAL.sub(" ", l)
            c = TAG.sub("", c); c = VACC.sub("", c); c = FAMNAME.sub("", c)
            # Stripping a tag out of the MIDDLE of a label leaves orphaned
            # punctuation: "Membrane ORF59; type 1 membrane protein" became
            # "Membrane ; type 1 membrane protein", which is not a sentence
            # and broke the downstream counting that keys on the annotation
            # string -- the feature read as called on 0% of genomes while it
            # was in fact called on all of them.
            c = re.sub(r"\s+([;:,])", r"\1", c)
            c = re.sub(r"([;:,])\s*(?=[;:,])", "", c)
            c = re.sub(r"^[\s;:,.\-/]+", "", c)
            c = re.sub(r"\s{2,}", " ", c).strip(" ,;:-/.")
            if (c and not GENERIC.match(c) and len(c) > 3
                    and re.search(r"[A-Za-z]{4}", c)
                    and not re.match(r"^[\W\d_]*$", c)):
                v = vocab.get(c.lower())
                if v: anno, src = v[0], "vocabulary"; symbol = v[1] or ""
                else: anno, src = c[0].upper() + c[1:], "deposited name"
                break
        # 3. a measured domain
        if not anno and key in dom:
            d = domain_phrase(dom[key][0], dom[key][1])
            if d: anno, src = "%s domain-containing protein" % d, "CDD domain"
        # 4.
        if not anno:
            anno, src = "Uncharacterized lineage-specific protein", "uncharacterized"
        stats[src] += 1
        if src in ("vocabulary", "deposited name"):
            kk = re.sub(r"\(EC[^)]*\)", "", anno)
            kk = re.sub(r"[^A-Za-z0-9]+", "_", kk).strip("_").upper()
            parts = kk.split("_")
            key = "_".join(parts[:4])[:26].strip("_") or key
        elif src == "CDD domain":
            key = re.sub(r"[^A-Za-z0-9]+", "_",
                         domain_phrase(dom[key][0], dom[key][1]) or dom[key][0]
                         ).strip("_").upper()[:26] or key
        bk, n2 = key, 2
        while key in feats: key = "%s_%d" % (bk, n2); n2 += 1
        #  The COLLECTION FILE must follow the key. build_features.py looks the
        #  collection up by the features.json key and silently reports
        #  "no collection -- skipped" when they diverge; that lost 63 of 102
        #  features on the first Ictalurid build and nothing errored.
        if key != b["key"]:
            renames.append((b["key"], key))
        lo, hi = b["len_min"], b["len_max"]
        pad = max(10, int(0.15 * b["len_med"]))
        f = {
            "anno": anno,
            "gene_symbol": symbol,
            "feature_type": "CDS", "type": "CDS",
            "segment": a.segment,
            "min_len": max(20, lo - pad), "max_len": hi + pad,
            "_note": "bin of %d unique sequences in %d genomes; annotation from %s%s"
                     % (b["members"], b["genomes"], src,
                        ("; CDD %s E=%s" % (dom[key][0], dom[key][2])) if key in dom and src == "CDD domain" else ""),
        }
        #  The documented -m 5 floor is a floor to AIM for, not a law: on a
        #  module of a handful of genomes it silently builds NO profile at all,
        #  reporting only "no output directory carries <KEY> profiles".  Grade
        #  it by bin size and let build_features record the departure in
        #  BUILD_PARAMS.  Measured: MAJOR_CAPSID_PROTEIN (4 sequences) built
        #  0 profiles at -m 2 and 2 profiles at -m 1.
        n = b["members"]
        if n < 6:
            f["params"] = {"m": "1"}
        elif n < a.small_bin:
            f["params"] = {"m": "2"}
        feats[key] = f
    #  Rename in TWO PHASES. These renames are routinely a permutation -- adding
    #  one "Membrane protein" bin renumbers the whole series, so each file's
    #  target is another file's current name. A one-phase rename that skips an
    #  occupied target therefore skips almost all of them, leaving features
    #  whose collection build_features.py will never find. Anguillid: ten of
    #  ten MEMBRANE_PROTEIN renames were refused this way and the build stopped
    #  with "no profile for MEMBRANE_PROTEIN_6".
    staged = []
    for old, new in renames:
        src = os.path.join(CD, old + ".fasta")
        if not os.path.exists(src): continue
        tmp = os.path.join(CD, ".rename.%d.%s.fasta" % (os.getpid(), old))
        os.rename(src, tmp); staged.append((tmp, new))
    blocked = []
    for tmp, new in staged:
        dst = os.path.join(CD, new + ".fasta")
        if os.path.exists(dst):
            #  Not a permutation member: a real collision with a file nobody is
            #  moving. Put it back rather than destroy either side.
            os.rename(tmp, os.path.join(CD, os.path.basename(tmp).split(".", 3)[2] + ".fasta"))
            blocked.append(new)
        else:
            os.rename(tmp, dst)
    if renames:
        print("   renamed %d collection files to match their keys" % (len(staged) - len(blocked)))
    if blocked:
        print("   !! %d rename(s) BLOCKED by an existing file: %s" % (len(blocked), blocked[:6]))
    missing = [k for k in feats if not os.path.exists(os.path.join(CD, k + ".fasta"))]
    if missing:
        print("   !! %d features have NO collection file: %s" % (len(missing), missing[:6]))
    out = a.out or os.path.join(W, "features.json")
    json.dump(feats, open(out, "w"), indent=1, sort_keys=True)
    print("%s: %d features -> %s" % (a.module, len(feats), out))
    for k, v in stats.most_common(): print("   %-18s %d" % (k, v))
    tagged = [k for k, v in feats.items()
              if TAG.search(v["anno"]) or VACC.search(v["anno"]) or FAMNAME.search(v["anno"])]
    print("   annotations still carrying a tag or a foreign family name: %d %s"
          % (len(tagged), tagged[:5]))
    shared = collections.Counter(v["anno"] for v in feats.values())
    dups = [(a, n) for a, n in shared.most_common()
            if n > 1 and not a.startswith("Uncharacterized")]
    if dups:
        print("   SHARED annotations (copy_num counts by string, so these features "
              "must not be marked essential):")
        for a, n in dups[:8]: print("      %3d  %s" % (n, a))
    json.dump({a: n for a, n in shared.items() if n > 1},
              open(os.path.join(W, "shared_annos.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
