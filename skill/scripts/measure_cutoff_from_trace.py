#!/usr/bin/env python3
"""Measure a bit_cutoff for a feature from the annotator's own trace.

The audit writes the annotator's stderr per genome, and that trace carries the
per-hit score AND coordinates for every accepted locus -- the GTO carries
neither. So this runs off a finished audit without re-annotating anything.

The first version of this script asked "what cutoff gets calls/genome down to
copy_num?" That question is wrong, and it recommended a cutoff for
Simplexvirus UNC28 whose in-window and out-of-window hits have the SAME median
score (33.5): the cutoff would have deleted real and spurious calls alike.

Score only helps when it correlates with being the RIGHT CALL, and the only
independent handle on that is the feature's own min_len/max_len window -- which
viral_genome_quality.pl enforces but the annotator never does. So this scores
each candidate cutoff by in-window purity and genome retention, and reports the
mechanism first:

  REPEATED LOCUS  most calls are in-window and sit at >=2 disjoint loci.
                  Not a defect -- a herpesvirus inverted repeat carrying the
                  ORF twice. No cutoff should touch it. (Validated against
                  Varicellovirus IE180, which already declares copy_num 2:
                  the method recovers exactly 2 loci at 100% in-window.)
  LENGTH NOISE    most calls are the wrong length. Raising the cutoff helps
                  ONLY if score separates in-window from out-of-window hits;
                  usually it does not, because a longer hit covers more of the
                  profile and therefore scores higher.

usage: measure_cutoff_from_trace.py [--json <Viral_PSSM.json>] <audit_dir> <Module> [FEATURE ...]

The module JSON comes from --json, else $LOWVAN_DATA_DIR/Viral_PSSM.json.
There is no built-in default: one that names a family silently measures the
wrong organism.
"""
import os, re, sys, glob, json, statistics, collections

HDR = re.compile(r"^\t(\w+)\t(\S+)\t.*\tbit\t(\S+)\t")
HIT = re.compile(r"^\t(\S+)\t.*\t(\d+)\t(\d+)\t(-?\d)\t([0-9.]+)\s*$")

#  This was once a hardcoded path to a herpes checkout, which meant that run
#  from any other family the script read the WRONG module JSON -- and because
#  an absent module key only ever produced an empty feature list, it reported
#  nothing at all rather than failing. A default that names one family is worse
#  than no default: resolve it explicitly, and refuse to guess.
def resolve_json(explicit=None):
    """--json, else $LOWVAN_DATA_DIR/Viral_PSSM.json. Never a built-in family."""
    if explicit:
        src = "--json"
        path = os.path.expanduser(explicit)
    else:
        data_dir = os.environ.get("LOWVAN_DATA_DIR")
        if not data_dir:
            sys.exit("measure_cutoff_from_trace: no module JSON. Pass --json "
                     "<Viral_PSSM.json>, or set LOWVAN_DATA_DIR to the "
                     "Viral_Annotation checkout being measured.")
        src = "$LOWVAN_DATA_DIR"
        path = os.path.join(os.path.expanduser(data_dir), "Viral_PSSM.json")
    if not os.path.exists(path):
        sys.exit("measure_cutoff_from_trace: module JSON not found via %s: %s"
                 % (src, path))
    return path


MIN_GENOMES = 10     # below this a "recommendation" is one genome's opinion
MIN_RETAIN  = 0.95   # a cutoff may not silence more than 5% of genomes
MIN_PURITY  = 0.90   # and must leave >=90% of surviving calls in-window


def blocks(path):
    """(feature, declared_bit, [lines]) per feature block in one trace."""
    cur, name, bit, out = [], None, None, []
    for l in open(path, errors="replace").read().split("\n"):
        m = HDR.match(l)
        if m:
            if name:
                out.append((name, bit, cur))
            name, bit, cur = m.group(2), m.group(3), []
        elif name:
            cur.append(l)
    if name:
        out.append((name, bit, cur))
    return out


def hits(lines):
    """(start, end, aa_len, frame, score) for hits the annotator kept -- a hit
    line not followed within two lines by a coverage rejection."""
    out = []
    for i, l in enumerate(lines):
        m = HIT.match(l)
        if not m:
            continue
        if "lower than cutoff" in " ".join(lines[i + 1:i + 3]):
            continue
        s, e = int(m.group(2)), int(m.group(3))
        out.append((min(s, e), max(s, e), (abs(e - s) + 1) // 3,
                    int(m.group(4)), float(m.group(5))))
    return out


def loci(hs, lo, hi):
    """Disjoint in-window loci, by merging overlapping intervals."""
    mg = []
    for a, b in sorted((h[0], h[1]) for h in hs if lo <= h[2] <= hi):
        if mg and a <= mg[-1][1]:
            mg[-1] = (mg[-1][0], max(mg[-1][1], b))
        else:
            mg.append((a, b))
    return len(mg)


def measure(aud, mod, feat, blk):
    lo, hi = blk.get("min_len"), blk.get("max_len")
    if not lo or not hi:
        return None
    per = {}
    for p in glob.glob(os.path.join(aud, mod, "Anno_GTOs", "*.stderr.txt")):
        for name, bit, lines in blocks(p):
            if name != feat:
                continue
            h = hits(lines)
            if h:
                per[p] = h
    if not per:
        return None
    ng = len(per)
    tot = sum(len(v) for v in per.values())
    inw = sum(1 for v in per.values() for h in v if lo <= h[2] <= hi)
    purity = inw / float(tot)
    nloci = statistics.median([loci(v, lo, hi) for v in per.values()])

    r = dict(mod=mod, feat=feat, ng=ng, calls=tot, purity=purity,
             nloci=nloci, lo=lo, hi=hi, declared=blk.get("bit_cutoff"),
             copy_num=blk.get("copy_num"), rec=None, why="")

    if purity >= 0.85 and nloci >= 2:
        r["verdict"] = "REPEATED LOCUS"
        r["why"] = ("%.0f%% of calls are the right length at %d disjoint loci "
                    "per genome -- an inverted-repeat copy, not a defect"
                    % (100 * purity, nloci))
        return r
    r["verdict"] = "LENGTH NOISE" if purity < 0.60 else "MIXED"

    if ng < MIN_GENOMES:
        r["why"] = ("only %d genomes carry a call -- too few to fit a cutoff"
                    % ng)
        return r

    best = None
    for c in sorted(set(h[4] for v in per.values() for h in v)):
        k = {p: [h for h in v if h[4] >= c] for p, v in per.items()}
        kept = sum(1 for v in k.values() if v)
        n = sum(len(v) for v in k.values())
        if not n or kept / float(ng) < MIN_RETAIN:
            break
        i = sum(1 for v in k.values() for h in v if lo <= h[2] <= hi)
        if i / float(n) >= MIN_PURITY:
            best = (c, i / float(n), kept / float(ng), n / float(ng))
            break
    if best:
        r["rec"] = best[0]
        r["why"] = ("bit_cutoff %g -> %.0f%% of surviving HSPs in-window "
                    "(was %.0f%%; OPTIMISTIC -- measured on HSPs, not the "
                    "extended product), %.0f%% of genomes keep a call, "
                    "%.2f calls/genome"
                    % (best[0], 100 * best[1], 100 * purity,
                       100 * best[2], best[3]))
    else:
        r["why"] = ("no cutoff reaches %.0f%% in-window HSP purity while keeping "
                    "%.0f%% of genomes -- score does not separate the right "
                    "call from the noise here"
                    % (100 * MIN_PURITY, 100 * MIN_RETAIN))
    return r


def main():
    argv = sys.argv[1:]
    explicit = None
    if "--json" in argv:
        i = argv.index("--json")
        try:
            explicit = argv[i + 1]
        except IndexError:
            sys.exit("--json needs a path")
        del argv[i:i + 2]
    if len(argv) < 2:
        sys.exit("usage: measure_cutoff_from_trace.py [--json <Viral_PSSM.json>] "
                 "<audit_dir> <Module> [FEATURE ...]")
    aud, mod = argv[0], argv[1]
    json_path = resolve_json(explicit)
    J = json.load(open(json_path))
    if mod not in J:
        sys.exit("measure_cutoff_from_trace: module %r is not in %s. It holds: %s"
                 % (mod, json_path, ", ".join(sorted(J))[:300]))
    sys.stderr.write("module JSON: %s\n" % json_path)
    feats = argv[2:] or sorted(J[mod]["features"])
    for f in feats:
        blk = J[mod]["features"].get(f)
        if not blk:
            continue
        r = measure(aud, mod, f, blk)
        if not r:
            continue
        print("\n%s.%s  declared bit=%s%s  window %d-%d aa"
              % (r["mod"], r["feat"], r["declared"],
                 "  copy_num=%d" % r["copy_num"] if r["copy_num"] else "",
                 r["lo"], r["hi"]))
        print("  %d calls over %d genomes, %.0f%% in-window, "
              "%g disjoint in-window loci/genome"
              % (r["calls"], r["ng"], 100 * r["purity"], r["nloci"]))
        print("  %s: %s" % (r["verdict"], r["why"]))


if __name__ == "__main__":
    main()
