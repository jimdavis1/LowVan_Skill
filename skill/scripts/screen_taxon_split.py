#!/usr/bin/env python3
"""Find features whose emitted length splits cleanly by TAXON.

Percavirus E10 is the pattern: one feature, two taxa, 270-317 aa against
507-512 aa, and the two sequences share no 6-mer. Both of its profiles were
built from a single taxon, so the other taxon was never modelled and the long
calls are the profile landing somewhere it does not belong.

A split is not by itself a defect. R118 split the same way and was a real
per-species length difference -- the fix there was to widen the window, not to
raise a cutoff. What separates the two cases is whether the profile MODELS the
taxon it is calling in, so this reports that alongside the split and judges
nothing.

Read-only: audit GTOs and installed alignments. Runs nothing.
"""
import json, glob, os, sys, collections, difflib

AUD = sys.argv[1] if len(sys.argv) > 1 else "audit6"
ALI = os.path.expanduser("~/lowvan_scratch/VA_herpes/PSSM-Alignments")
MIN_RATIO = 1.4      # how far apart the two length clusters must be
MIN_PER = 3          # genomes needed on each side
#  WHY NOT 2. With two genomes the median IS the maximum, so a single wild
#  call becomes an entire "taxon cluster". That is how one 2,394 aa
#  glycoprotein J in a 2-genome taxon was reported as a 26x split, when the
#  feature's real median is 92 aa across 438 calls and only 5% are flagged.
#  Three is the smallest n at which one outlier cannot be the median.
PLACEHOLDER = "Uncharacterized lineage-specific protein"
#  A placeholder is not an annotation: 20,215 Simplexvirus calls in one taxon
#  share this string, so grouping by it compares unrelated proteins.


def taxon(gid):
    return gid.split(".")[0]


def ali_taxa(mod, feat):
    d = os.path.join(ALI, mod, feat)
    out = set()
    for f in glob.glob(d + "/*"):
        if not os.path.isfile(f):
            continue
        for l in open(f):
            if l.startswith(">"):
                p = l[1:].split()[0]
                if "|" in p:
                    out.add(taxon(p.split("|")[1]))
    return out


def main():
    #  Parked audit dirs (NAME.preorf40_1911, NAME.TAINTED_*) are snapshots,
    #  not modules. Counting them doubles every finding they contain.
    mods = sorted(d for d in os.listdir(AUD)
                  if os.path.isdir(os.path.join(AUD, d, "Quality_GTOs"))
                  and "." not in d)
    print("%-20s %-14s %-12s %-12s %6s  %s"
          % ("module", "feature", "A med/n", "B med/n", "ratio", "profile models"))
    print("-" * 100)
    n = 0
    for mod in mods:
        per = collections.defaultdict(lambda: collections.defaultdict(list))
        for p in glob.glob(os.path.join(AUD, mod, "Quality_GTOs", "*.qual.gto")):
            gid = os.path.basename(p).replace(".qual.gto", "")
            try:
                G = json.load(open(p))
            except Exception:
                continue
            for f in G.get("features", []):
                fn = f.get("function", "")
                t = (f.get("protein_translation", "") or "").rstrip("*")
                if fn and t and fn != PLACEHOLDER:
                    flags = f.get("feature_quality_flags", []) or []
                    bad = any("too short" in x or "too long" in x
                              for x in flags)
                    per[fn][taxon(gid)].append((len(t), t, bad))
        for fn, bytax in per.items():
            if len(bytax) < 2:
                continue
            med = sorted((sorted(v)[len(v) // 2][0], tx, v)
                         for tx, v in bytax.items() if len(v) >= MIN_PER)
            #  A SPLIT ALONE IS NOT DAMAGE. Taxa legitimately differ in
            #  length, and a PSSM calling outside the taxa it was built from
            #  is generalisation, which is the point of a profile. What makes
            #  E10 a defect is that the split COSTS something: one side of it
            #  breaches the length window and marks its genomes Poor. Require
            #  that, or the screen reports biology as though it were a bug.
            if len(med) < 2:
                continue
            lo, hi = med[0], med[-1]
            if hi[0] < lo[0] * MIN_RATIO:
                continue
            flagged = [x for x in (lo, hi)
                       if sum(1 for e in x[2] if e[2]) >= MIN_PER]
            if not flagged:
                continue
            a, b = lo[2][0][1], hi[2][0][1]
            sm = difflib.SequenceMatcher(None, a, b)
            big = max([x.size for x in sm.get_matching_blocks()] or [0])
            #  which feature key carries this annotation
            feats = []
            try:
                J = json.load(open(os.path.expanduser(
                    "~/lowvan_scratch/VA_herpes/Viral_PSSM.json")))
                for k, v in J.get(mod, {}).get("features", {}).items():
                    if v.get("anno") == fn:
                        feats.append(k)
            except Exception:
                pass
            modelled = set()
            for k in feats:
                modelled |= ali_taxa(mod, k)
            verdict = []
            if hi[1] not in modelled:
                verdict.append("NOT modelled: %s" % hi[1])
            if lo[1] not in modelled:
                verdict.append("NOT modelled: %s" % lo[1])
            if not verdict:
                verdict.append("both modelled")
            #  difflib's longest common block is a weak homology measure on
            #  divergent proteins -- real homologues score 1-3 aa here -- so
            #  it is printed as a hint, never as the verdict.
            verdict.append("flagged: %s" % ",".join(x[1] for x in flagged))
            verdict.append("shared block %d aa" % big)
            print("%-20s %-14s %-12s %-12s %6.2f  %s"
                  % (mod, ",".join(feats)[:14],
                     "%s:%d/%d" % (lo[1][:6], lo[0], len(lo[2])),
                     "%s:%d/%d" % (hi[1][:6], hi[0], len(hi[2])),
                     hi[0] / float(lo[0]), "; ".join(verdict)))
            n += 1
    print("-" * 100)
    print("%d feature(s) split by taxon at >=%.1fx" % (n, MIN_RATIO))


main()
