#!/usr/bin/env python3
"""Find features whose min_len/max_len window disagrees with what is called.

min_len/max_len are not enforced at call time -- viral_genome_quality.pl
consumes them. So a window that is wrong does not change the annotation, it
manufactures Poor genomes: a correct call is flagged short or long.

Two different things look alike in a count of out-of-window calls:

  WINDOW SUSPECT   the calls are tightly clustered and consistently outside
                   the window. Cytomegalovirus GRH95 declares 115-130 aa and
                   half its 869 calls are exactly 92 aa. A call that
                   reproduces itself across hundreds of genomes is not noise.
  CALLS DISPERSED  the calls are spread across and beyond the window. Then the
                   profile is matching more than one thing and the window is
                   not the problem.

Tightness is measured as the interquartile range. The verdict is only a
pointer: confirm a WINDOW SUSPECT against the depositor's own .CDS. length at
that locus before changing anything, because the other reading -- that the
profile truncates every call the same way -- fits the same numbers.

usage: screen_length_window.py <audit_dir> [Module ...]
"""
import os, sys, json, glob, statistics, collections

INST = os.path.expanduser("~/lowvan_scratch/VA_herpes/Viral_PSSM.json")
MIN_GENOMES = 10
MIN_OUT = 0.60       # at least this share of calls outside the window
TIGHT = 0.35         # IQR / median below this counts as tightly clustered


def profiles(f):
    out = []
    for fa in f.get("family_assignments") or []:
        if len(fa) >= 2 and fa[0] == "LOWVAN":
            p = fa[1].split(".")
            if len(p) >= 2:
                out.append(p[1])
    return out


def main():
    aud = sys.argv[1]
    J = json.load(open(INST))
    mods = sys.argv[2:] or sorted(
        d for d in os.listdir(aud)
        if os.path.isdir(os.path.join(aud, d, "Quality_GTOs")) and "." not in d)
    rows = []
    for mod in mods:
        F = J.get(mod, {}).get("features", {})
        if not F:
            continue
        L = collections.defaultdict(list)
        for p in glob.glob(os.path.join(aud, mod, "Quality_GTOs", "*.qual.gto")):
            try:
                G = json.load(open(p))
            except Exception:
                continue
            for f in G.get("features", []):
                aa = len(f.get("protein_translation", "").rstrip("*"))
                if aa:
                    for k in profiles(f):
                        L[k].append(aa)
        for k, v in F.items():
            lo, hi = v.get("min_len"), v.get("max_len")
            lens = L.get(k) or []
            if not lo or not hi or len(lens) < MIN_GENOMES:
                continue
            out = sum(1 for a in lens if not lo <= a <= hi)
            if out / float(len(lens)) < MIN_OUT:
                continue
            med = statistics.median(lens)
            q = statistics.quantiles(lens, n=4) if len(lens) > 3 else [med, med, med]
            iqr = q[2] - q[0]
            tight = med and (iqr / float(med)) <= TIGHT
            side = "short" if med < lo else ("long" if med > hi else "straddles")
            rows.append((-out / float(len(lens)), mod, k, lo, hi, int(med),
                         int(q[0]), int(q[2]), len(lens),
                         100.0 * out / len(lens),
                         "WINDOW SUSPECT (%s)" % side if tight and side != "straddles"
                         else "calls dispersed"))
    rows.sort()
    print("%-18s %-14s %-11s %-22s %6s %6s  %s"
          % ("module", "feature", "window", "called len (q1/med/q3)",
             "calls", "out", "verdict"))
    print("-" * 104)
    for _, mod, k, lo, hi, med, q1, q3, n, pct, v in rows:
        print("%-18s %-14s %4d-%-6d %6d /%5d /%5d        %6d %5.0f%%  %s"
              % (mod, k[:14], lo, hi, q1, med, q3, n, pct, v))
    print("-" * 104)
    ws = sum(1 for r in rows if r[10].startswith("WINDOW"))
    print("%d feature(s) call outside their window >=%.0f%% of the time; "
          "%d have tightly clustered calls, so the window is suspect"
          % (len(rows), 100 * MIN_OUT, ws))


if __name__ == "__main__":
    main()
