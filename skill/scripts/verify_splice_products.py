#!/usr/bin/env python3
"""Do the ANNOTATOR's spliced products match the depositors' proteins?

The reference set reproducing a deposit proves the references are right. It
says nothing about what the annotator emits from them: with the SD off-by-one
the ORF40 references reproduced every deposit exactly while the annotator
emitted 558 aa against a 706 aa protein, and EBNA-3B's emitted 131 aa against
938-1206. Agreement has to be measured where the output is.
"""
import json, glob, os, collections

H = os.path.expanduser("~/lowvan_scratch/herpes")
PAIRS = [("Percavirus", "Helicase-primase subunit", "helicase-primase subunit"),
         ("Lymphocryptovirus", None, "ebna-3b")]
id2md5 = dict(l.rstrip("\n").split("\t")[:2]
              for l in open(H + "/Herpes.id_md5") if l.count("\t") == 1)
seq = dict(l.rstrip("\n").split("\t")[:2]
           for l in open(H + "/Herpes.uniq.seq") if l.count("\t") == 1)


def deps(tag):
    d = {}
    for l in open(H + "/Herpes.uniq.id_ann"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 2 and tag.lower() in f[1].lower() and ".CDS." in f[0]:
            g = f[0].split("|")[1].rsplit(".", 2)[0]
            s = seq.get(id2md5.get(f[0], ""), "")
            if s:
                d.setdefault(g, s)
    return d


bad = 0
for mod, anno, tag in PAIRS:
    dep = deps(tag)
    if anno is None:
        J = json.load(open(os.path.expanduser(
            "~/lowvan_scratch/VA_herpes/Viral_PSSM.json")))
        for v in J[mod]["features"].values():
            if v.get("anno") and "EBNA-3B" in v["anno"]:
                anno = v["anno"]
    n = ex = near = 0
    for p in glob.glob("%s/audit6/%s/Quality_GTOs/*.qual.gto" % (H, mod)):
        g = os.path.basename(p).replace(".qual.gto", "")
        if g not in dep:
            continue
        for f in json.load(open(p)).get("features", []):
            if f.get("function") == anno:
                e = (f.get("protein_translation", "") or "").rstrip("*")
                d = dep[g]
                n += 1
                if e == d:
                    ex += 1
                elif len(e) == len(d):
                    near += 1
    pct = 100.0 * (ex + near) / max(n, 1)
    print("VERIFY %-20s %-32s n=%4d exact=%4d same-len=%3d -> %.1f%%"
          % (mod, (anno or "?")[:32], n, ex, near, pct))
    if n and pct < 90:
        bad += 1
        print("   FAIL: the annotator is not reproducing the deposits")
raise SystemExit(1 if bad else 0)
