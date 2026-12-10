#!/usr/bin/env python3
"""Before/after for retiring the PSSM profiles of special:splice features.

Converting a feature to `special: splice` does not retire its PSSM profiles.
The splice caller then finds it from its SD/SA references AND the ordinary
PSSM stage calls it too -- badly, because a PSSM built from the spliced
product matches each exon separately in unspliced genomic sequence. One
Cytomegalovirus genome carried ten UL8 calls: one 324 aa Met-started protein
from the splice caller, and nine PSSM fragments with a median of 101 aa.

The two sources are told apart by family_assignments, NOT by the feature name:

    Module.FEAT      the splice caller      (fa[3] "LowVan Splice Variant...")
    Module.FEAT.N    a PSSM profile         (fa[3] "LowVan Annotate...")

Parsing fa[1] as split(".")[1] maps both onto FEAT and silently sums the two
stages into one feature, which is exactly what hid this; testing with
endswith(".FEAT") matches only the splice call and hides it the other way.

Retirement is correct when the splice count is UNCHANGED and the PSSM count
goes to zero. A drop in splice calls is a regression and is reported as such.

A fall in "genomes with a call" is NOT a regression -- those genomes held a
fragment, not a protein -- but it does expose how many genomes the splice
reference set really reaches, which the fragments had been masking. That
number is printed so the coverage gap is visible rather than inherited.

usage: compare_splice_retirement.py <before_dir> <after_dir> [parked_dir]
"""
import os, sys, json, glob, statistics


def counts(aud, mod, feat):
    """(splice lengths, pssm lengths, genomes with any call)"""
    sp, ps, g = [], [], set()
    for p in glob.glob(os.path.join(aud, mod, "Quality_GTOs", "*.qual.gto")):
        try:
            G = json.load(open(p))
        except Exception:
            continue
        for f in G.get("features", []):
            n = len(f.get("protein_translation", "").rstrip("*"))
            for fa in f.get("family_assignments") or []:
                if len(fa) < 2 or fa[0] != "LOWVAN":
                    continue
                q = fa[1].split(".")
                if len(q) >= 2 and q[0] == mod and q[1] == feat:
                    (ps if len(q) > 2 else sp).append(n)
                    g.add(p)
    return sp, ps, g


def main():
    before, after = sys.argv[1], sys.argv[2]
    park = sys.argv[3] if len(sys.argv) > 3 else os.path.expanduser(
        "~/lowvan_scratch/herpes/retired_splice_pssms")
    J = json.load(open(os.path.expanduser(
        "~/lowvan_scratch/VA_herpes/Viral_PSSM.json")))
    print("%-18s %-12s %9s %9s %9s %9s  %s"
          % ("module", "feature", "splice>", "splice<", "pssm>", "pssm<",
             "genomes with a real call"))
    print("-" * 104)
    removed = lost = 0
    thin = []
    for mod in sorted(d for d in os.listdir(park)
                      if os.path.isdir(os.path.join(park, d))):
        if not os.path.isdir(os.path.join(after, mod, "Quality_GTOs")):
            continue
        for feat in sorted(os.listdir(os.path.join(park, mod))):
            if feat not in J.get(mod, {}).get("features", {}):
                continue
            s0, p0, g0 = counts(before, mod, feat)
            s1, p1, g1 = counts(after, mod, feat)
            if not (s0 or p0):
                continue
            removed += len(p0) - len(p1)
            flag = ""
            if len(s1) < len(s0):
                flag = "  ** REGRESSION: %d splice calls lost **" % (
                    len(s0) - len(s1))
                lost += 1
            ng = len(glob.glob(os.path.join(after, mod, "Quality_GTOs",
                                            "*.qual.gto")))
            share = (100.0 * len(g1) / ng) if ng else 0
            if share < 50:
                thin.append((share, mod, feat, len(g1), ng))
            print("%-18s %-12s %9d %9d %9d %9d  %4d/%-4d (%3.0f%%)%s"
                  % (mod[:18], feat[:12], len(s0), len(s1), len(p0), len(p1),
                     len(g1), ng, share, flag))
    print("-" * 104)
    print("%d fragment calls removed; %d feature(s) lost a real splice call"
          % (removed, lost))
    if thin:
        print("\nReaching under half the MODULE's genomes. This is a pointer, "
              "not a verdict:\nmeasure each against the taxa that carry the "
              "gene before concluding anything.\nMO8 is 1/453 here and 1/1 "
              "within its own taxon.")
        for share, mod, feat, n, ng in sorted(thin):
            print("   %-18s %-12s %4d/%-4d module genomes (%3.0f%%)"
                  % (mod, feat, n, ng, share))


if __name__ == "__main__":
    main()
