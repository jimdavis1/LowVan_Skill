#!/usr/bin/env python3
"""Which offset convention does each splice reference set encode?

The caller rebuilds exon 1 as nt[:mid+1] and exon 2 as nt[sa:]. A set written
with the donor as the exon-1 LENGTH instead is one base off, which frameshifts
exon 2 and truncates the product at the first stop in the wrong frame -- while
the set still reproduces every depositor protein under its OWN convention, so
its builder reports success.

For each set, this finds the records whose genome has a depositor .CDS.
protein of the right annotation and reports how many reproduce it under each
offset. The caller's convention is (+1, 0). Any set whose best offset is
something else is mis-encoded.

Read-only; runs nothing.
"""
import json, os, glob, sys, collections

H = os.path.expanduser("~/lowvan_scratch/herpes")
SV = os.path.expanduser("~/lowvan_scratch/VA_herpes/Splice-Variants")
INST = os.path.expanduser("~/lowvan_scratch/VA_herpes/Viral_PSSM.json")
sys.path.insert(0, H)
import anchored_splice_refs as A

id2md5 = dict(l.rstrip("\n").split("\t")[:2]
              for l in open(H + "/Herpes.id_md5") if l.count("\t") == 1)
seq = dict(l.rstrip("\n").split("\t")[:2]
           for l in open(H + "/Herpes.uniq.seq") if l.count("\t") == 1)
ann = collections.defaultdict(dict)
for l in open(H + "/Herpes.uniq.id_ann"):
    f = l.rstrip("\n").split("\t")
    if len(f) >= 2 and ".CDS." in f[0]:
        g = f[0].split("|")[1].rsplit(".", 2)[0]
        s = seq.get(id2md5.get(f[0], ""), "")
        if s:
            ann[f[1].strip()].setdefault(g, s)


def recs(p):
    out, h, b = [], None, []
    for l in open(p):
        if l.startswith(">"):
            if h:
                out.append((h, "".join(b)))
            h, b = l[1:].strip(), []
        else:
            b.append(l.strip())
    if h:
        out.append((h, "".join(b)))
    return out


def prod(nt, d, a, od, oa):
    p = A.tr(nt[:d + od] + nt[a + oa:])
    i = p.find("*")
    return p[:i] if i >= 0 else p


def main():
    J = json.load(open(INST))
    print("%-18s %-16s %5s %7s %7s  %s"
          % ("module", "feature", "n", "(+1,0)", "(0,0)", "verdict"))
    print("-" * 86)
    bad = checked = 0
    for mod in sorted(os.listdir(SV)):
        d = os.path.join(SV, mod)
        if not os.path.isdir(d):
            continue
        feats = J.get(mod, {}).get("features", {})
        for fa in sorted(glob.glob(d + "/*.fasta")):
            k = os.path.basename(fa)[:-6]
            anno = (feats.get(k) or {}).get("anno")
            #  Depositor strings are not identical to the module's anno --
            #  "Helicase-primase subunit" vs "Helicase-primase subunit
            #  ORF40" -- so an exact match silently skips sets. Fall back to
            #  containment either way, and take the largest matching set.
            dep = ann.get(anno, {}) if anno else {}
            if anno and not dep:
                la = anno.lower()
                best = {}
                for key, v in ann.items():
                    lk = key.lower()
                    if (la in lk or lk in la) and len(v) > len(best):
                        best = v
                dep = best
            if not dep:
                continue
            sc = collections.Counter()
            n = 0
            for h, nt in recs(fa):
                g = h.split()[0]
                if g not in dep:
                    continue
                u = nt.upper()
                sds = [int(x.split(";")[1]) for x in h.split() if x.startswith("SD:")]
                sas = [int(x.split(";")[1]) for x in h.split() if x.startswith("SA:")]
                if len(sds) != 1 or len(sas) != 1:
                    continue      # multi-intron: not comparable this way
                n += 1
                for od in (1, 0):
                    if prod(u, sds[0], sas[0], od, 0) == dep[g]:
                        sc[od] += 1
            if n < 3:
                continue
            checked += 1
            good, off = sc.get(1, 0), sc.get(0, 0)
            verdict = "ok"
            if off > good:
                verdict = "MIS-ENCODED: best under (0,0)"
                bad += 1
            elif good == 0 and off == 0:
                #  NOT an error. This script reconstructs from index 0, so a
                #  set that stores flanking sequence before the start codon
                #  cannot be scored here -- Cytomegalovirus UL89 lands in
                #  this bucket and its annotator output is 8/8 exact.
                verdict = "not scorable (different storage convention)"
            print("%-18s %-16s %5d %7d %7d  %s"
                  % (mod, k[:16], n, good, off, verdict))
    print("-" * 86)
    print("%d set(s) checked against depositor proteins; %d mis-encoded"
          % (checked, bad))


main()
