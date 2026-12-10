#!/usr/bin/env python3
"""Features that call themselves many times in one genome.

COUNT BY THE PROFILE, NOT THE ANNOTATION. A Quality GTO feature records its
`function`, and in these modules 153 Cytomegalovirus features and 153
Quwivirus features share the single string "Uncharacterized lineage-specific
protein". Counting by function therefore attributes every placeholder call to
every placeholder feature: Quwivirus PENTAMER_UL130 appeared to make 74 calls
per genome when the true figure is below the reporting floor, and the tell was
that PENTAMER_UL128 showed the identical total.

`family_assignments` carries the LOWVAN profile that made the call --
['LOWVAN', 'Quwivirus.GP145.1', ...] -- and that is the only honest key.

Read-only; runs nothing.
"""
import json, os, glob, sys, ast, collections

AUD = sys.argv[1] if len(sys.argv) > 1 else "audit6"
FLOOR = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
INST = os.path.expanduser("~/lowvan_scratch/VA_herpes/Viral_PSSM.json")
SV = os.path.expanduser("~/lowvan_scratch/VA_herpes/Splice-Variants")


def profiles(f):
    fa = f.get("family_assignments")
    if isinstance(fa, str):
        try:
            fa = ast.literal_eval(fa)
        except Exception:
            return []
    out = []
    for e in fa or []:
        if len(e) >= 2 and e[0] == "LOWVAN":
            k = e[1].split(".")
            if len(k) >= 3:
                out.append(".".join(k[1:-1]))
    return out


def mechanism(blk, per):
    """Classify multiplicity: a repeated locus, or calls of the wrong length.

    Counting calls per genome cannot tell those apart, and only the second is
    a cutoff problem. The feature's own min_len/max_len window is the handle;
    the annotator never enforces it, so it is independent evidence.
    """
    lo, hi = blk.get("min_len"), blk.get("max_len")
    if not lo or not hi or not per:
        return "-"
    tot = sum(len(v) for v in per.values())
    inw = sum(1 for v in per.values() for h in v if lo <= h[2] <= hi)
    nl = []
    for v in per.values():
        mg = []
        for a, b in sorted((h[0], h[1]) for h in v if lo <= h[2] <= hi):
            if mg and a <= mg[-1][1]:
                mg[-1] = (mg[-1][0], max(mg[-1][1], b))
            else:
                mg.append((a, b))
        nl.append(len(mg))
    med = statistics.median(nl) if nl else 0
    pct = 100.0 * inw / tot
    if pct >= 85 and med >= 2:
        return "repeated locus (%.0f%% in-window, %g loci/genome)" % (pct, med)
    if pct < 60:
        return "wrong length (%.0f%% in-window)" % pct
    return "mixed (%.0f%% in-window)" % pct


def main():
    J = json.load(open(INST))
    rows = []
    for mod in sorted(d for d in os.listdir(AUD)
                      if os.path.isdir(os.path.join(AUD, d, "Quality_GTOs"))
                      and "." not in d):
        F = J.get(mod, {}).get("features", {})
        cnt, g = collections.Counter(), 0
        hits = collections.defaultdict(lambda: collections.defaultdict(list))
        for p in glob.glob(os.path.join(AUD, mod, "Quality_GTOs", "*.qual.gto")):
            g += 1
            try:
                G = json.load(open(p))
            except Exception:
                continue
            for f in G.get("features", []):
                aa = len(f.get("protein_translation", "").rstrip("*"))
                loc = (f.get("location") or [[None, None, None, 0]])[0]
                try:
                    st = int(loc[1]); ln = int(loc[3])
                except Exception:
                    st, ln = 0, 0
                for k in profiles(f):
                    cnt[k] += 1
                    hits[k][p].append((st, st + ln, aa))
        if not g:
            continue
        for k, v in F.items():
            n = cnt.get(k, 0)
            if n / float(g) <= FLOOR:
                continue
            fa = os.path.join(SV, mod, k + ".fasta")
            nref = sum(1 for l in open(fa) if l.startswith(">")) \
                if os.path.exists(fa) else 0
            rows.append((n / float(g), mod, k, v.get("special") or "-",
                         v.get("copy_num"), nref, n, g,
                         mechanism(v, hits.get(k, {}))))
    rows.sort(reverse=True)
    print("%-18s %-16s %-7s %5s %6s %7s %8s  %s"
          % ("module", "feature", "special", "cap", "refs", "calls",
             "/genome", "mechanism"))
    print("-" * 96)
    for r, mod, k, sp, cn, nref, n, g, mech in rows:
        print("%-18s %-16s %-7s %5s %6d %7d %8.1f  %s"
              % (mod, k[:16], sp, cn if cn is not None else "-",
                 nref, n, r, mech))
    print("-" * 96)
    nrep = sum(1 for x in rows if x[8].startswith("repeated"))
    print("%d feature(s) average >%.1f calls per genome; %d are splice; "
          "%d are a repeated locus, not a defect"
          % (len(rows), FLOOR, sum(1 for x in rows if x[3] == "splice"), nrep))
    print("\nrepeated locus = most calls are the right length at >=2 disjoint\n"
          "loci per genome (a herpesvirus inverted-repeat copy). Raising\n"
          "bit_cutoff on one of these deletes real calls: see\n"
          "measure_cutoff_from_trace.py. Uncharacterized features still take\n"
          "no copy_num -- they are simply not a finding.")


main()
