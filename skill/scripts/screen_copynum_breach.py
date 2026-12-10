#!/usr/bin/env python3
"""Genomes emitting more calls of an annotation than copy_num allows.

copy_num is counted by ANNOTATION STRING, so a breach has two very different
causes and they need opposite fixes:

  * TWO FEATURES, ONE ANNO -- distinct features whose `anno` happens to match.
    Nothing is wrong with the calls; the annotation needs to distinguish them.
  * ONE FEATURE, MANY CALLS -- a single feature firing repeatedly in one
    genome. Varicellovirus ORF65 "Membrane protein US9" does this in 37
    genomes, once 11 times, with products from 211 to 1420 aa against profiles
    that are 96-220 aa. That is a bad call, not a naming problem.

The report separates them by counting how many DISTINCT features in the module
carry the annotation. Read-only; runs nothing.
"""
import json, glob, os, sys, collections

AUD = sys.argv[1] if len(sys.argv) > 1 else "audit6"
INST = os.path.expanduser("~/lowvan_scratch/VA_herpes/Viral_PSSM.json")
PLACEHOLDER = "Uncharacterized lineage-specific protein"


def main():
    J = json.load(open(INST))
    rows = []
    for mod in sorted(d for d in os.listdir(AUD)
                      if os.path.isdir(os.path.join(AUD, d, "Quality_GTOs"))
                      and "." not in d):
        feats = J.get(mod, {}).get("features", {})
        anno2keys = collections.defaultdict(list)
        cap = {}
        for k, v in feats.items():
            a = v.get("anno")
            if not a:
                continue
            anno2keys[a].append(k)
            cn = v.get("copy_num")
            if cn is not None:
                cap[a] = min(cap.get(a, 99), cn)
        worst = collections.defaultdict(lambda: (0, "", []))
        nbad = collections.Counter()
        for p in glob.glob(os.path.join(AUD, mod, "Quality_GTOs", "*.qual.gto")):
            gid = os.path.basename(p).replace(".qual.gto", "")
            try:
                G = json.load(open(p))
            except Exception:
                continue
            per = collections.defaultdict(list)
            for f in G.get("features", []):
                fn = f.get("function", "")
                if fn and fn != PLACEHOLDER:
                    per[fn].append(
                        len((f.get("protein_translation", "") or "").rstrip("*")))
            for a, L in per.items():
                if a in cap and len(L) > cap[a]:
                    nbad[a] += 1
                    if len(L) > worst[a][0]:
                        worst[a] = (len(L), gid, sorted(L))
        for a, n in nbad.most_common():
            cnt, gid, L = worst[a]
            keys = anno2keys.get(a, [])
            kind = ("%d features share this anno" % len(keys)
                    if len(keys) > 1 else "ONE feature, repeated calls")
            rows.append((n, mod, a, cap[a], cnt, gid, L, kind, keys))
    rows.sort(reverse=True)
    print("%-18s %-44s %4s %5s %6s  %s"
          % ("module", "annotation", "cap", "gnms", "worst", "cause"))
    print("-" * 118)
    for n, mod, a, c, cnt, gid, L, kind, keys in rows:
        print("%-18s %-44s %4d %5d %6d  %s"
              % (mod, a[:44], c, n, cnt, kind))
        print("%18s   worst: %s  lens %s" % ("", gid, L[:9]))
    print("-" * 118)
    one = sum(1 for r in rows if "ONE feature" in r[7])
    print("%d annotation(s) breach copy_num; %d are ONE feature calling "
          "repeatedly" % (len(rows), one))


main()
