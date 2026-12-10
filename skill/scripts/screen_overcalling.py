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


def main():
    J = json.load(open(INST))
    rows = []
    for mod in sorted(d for d in os.listdir(AUD)
                      if os.path.isdir(os.path.join(AUD, d, "Quality_GTOs"))
                      and "." not in d):
        F = J.get(mod, {}).get("features", {})
        cnt, g = collections.Counter(), 0
        for p in glob.glob(os.path.join(AUD, mod, "Quality_GTOs", "*.qual.gto")):
            g += 1
            try:
                G = json.load(open(p))
            except Exception:
                continue
            for f in G.get("features", []):
                for k in profiles(f):
                    cnt[k] += 1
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
                         v.get("copy_num"), nref, n, g))
    rows.sort(reverse=True)
    print("%-18s %-16s %-7s %5s %6s %7s %8s"
          % ("module", "feature", "special", "cap", "refs", "calls", "/genome"))
    print("-" * 78)
    for r, mod, k, sp, cn, nref, n, g in rows:
        print("%-18s %-16s %-7s %5s %6d %7d %8.1f"
              % (mod, k[:16], sp, cn if cn is not None else "-", nref, n, r))
    print("-" * 78)
    print("%d feature(s) average >%.1f calls per genome; %d are splice"
          % (len(rows), FLOOR, sum(1 for x in rows if x[3] == "splice")))


main()
