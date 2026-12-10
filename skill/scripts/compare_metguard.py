#!/usr/bin/env python3
"""Compare a pre-guard audit to a post-guard one, per splice feature.

The Met-start guard (D26) should remove fragments and nothing else. That claim
is checkable rather than assertable, so this reports per feature:

  calls before / after, and the share of surviving calls inside the feature's
  min_len/max_len window -- which should go UP if only fragments were removed;

  genomes that lose the feature entirely, and the median length of what they
  lost -- a genome losing a 39 aa product has lost a fragment, a genome losing
  a full-length product is evidence against the guard.

A feature with no window cannot be scored on purity, so for those the length
of what was removed is the only evidence and it is printed plainly.

usage: compare_metguard.py <before_dir> <after_dir>
"""
import os, sys, json, glob, statistics, collections


def prof(f):
    out = []
    for fa in f.get("family_assignments") or []:
        if len(fa) >= 2 and fa[0] == "LOWVAN":
            p = fa[1].split(".")
            if len(p) >= 2:
                out.append(p[1])
    return out


def load(aud, mod, splice):
    """genome -> feature -> [lengths]"""
    per = collections.defaultdict(lambda: collections.defaultdict(list))
    for p in glob.glob(os.path.join(aud, mod, "Quality_GTOs", "*.qual.gto")):
        g = os.path.basename(p)
        try:
            G = json.load(open(p))
        except Exception:
            continue
        for f in G.get("features", []):
            aa = len(f.get("protein_translation", "").rstrip("*"))
            if not aa:
                continue
            for k in prof(f):
                if k in splice:
                    per[g][k].append(aa)
    return per


def main():
    before, after = sys.argv[1], sys.argv[2]
    J = json.load(open(os.path.expanduser(
        "~/lowvan_scratch/VA_herpes/Viral_PSSM.json")))
    mods = sorted(d for d in os.listdir(after)
                  if os.path.isdir(os.path.join(after, d, "Quality_GTOs")))
    print("%-16s %-14s %7s %7s %12s %10s  %s"
          % ("module", "feature", "before", "after", "in-window", "genomes",
             "what the lost genomes lost"))
    print("-" * 104)
    bad = 0
    for mod in mods:
        F = J.get(mod, {}).get("features", {})
        splice = set(k for k, v in F.items() if v.get("special") == "splice")
        if not splice:
            continue
        B, A = load(before, mod, splice), load(after, mod, splice)
        for k in sorted(splice):
            nb = sum(len(g.get(k, [])) for g in B.values())
            na = sum(len(g.get(k, [])) for g in A.values())
            if not nb:
                continue
            lo, hi = F[k].get("min_len"), F[k].get("max_len")
            av = [x for g in A.values() for x in g.get(k, [])]
            w = ("%3.0f%% -> %3.0f%%"
                 % (100.0 * sum(1 for x in (y for g in B.values()
                                            for y in g.get(k, []))
                                if lo <= x <= hi) / nb,
                    100.0 * sum(1 for x in av if lo <= x <= hi) / len(av))
                 ) if lo and av else "   no window"
            gb = set(g for g in B if B[g].get(k))
            ga = set(g for g in A if A[g].get(k))
            lostg = gb - ga
            lostlen = [x for g in lostg for x in B[g].get(k, [])]
            note = "-"
            if lostlen:
                med = statistics.median(lostlen)
                full = lo and sum(1 for x in lostlen if lo <= x <= hi)
                note = "median %d aa" % med
                if full:
                    note += "  ** %d were IN-WINDOW **" % full
                    bad += 1
            print("%-16s %-14s %7d %7d %12s %6d/%-4d  %s"
                  % (mod[:16], k[:14], nb, na, w, len(ga), len(gb), note))
    print("-" * 104)
    print("%d feature(s) lost an in-window call -- investigate those before "
          "accepting the guard" % bad if bad else
          "No feature lost an in-window call: every removed product was "
          "outside its window or had no window to judge it by.")


if __name__ == "__main__":
    main()
