#!/usr/bin/env python3
"""Shipping gate for a module's pages.

Checks what the pages must CONTAIN, not that a generator exited 0. A page
generator writes a thinner page without complaining when an input is missing,
so rc=0 says nothing.

Per module:
  * all five pages exist;
  * the coverage audit holds TWO <svg> elements -- the genome map and the
    rarefaction curve. ONE means the genome map silently did not make it in,
    which is how it went missing for ten families before anyone noticed;
  * no page is an empty shell (a floor on bytes);
  * no page still contains a pending/placeholder marker;
  * no page is OLDER than the build it is supposed to come from.

The freshness check exists because the content checks cannot catch staleness:
a generator that REFUSES to run leaves the previous page in place, and a page
from last week contains every part this gate asks for. On 10 Dec 2026 that let
seven vocabulary-saturation pages a day out of date pass as "clean" -- the
rarefaction tool had declined them on its overlap floor and nothing said so.
Pass --since <epoch-seconds> (or PAGES_SINCE in the environment) with the time
the build started; a page written before it is a FAIL, not an OK.

usage: gate_pages.py [--since EPOCH] [pages_dir] [module ...]
"""
import os, re, sys, time

PAGES = ["coverage-audit", "genome-map", "pssm-registry",
         "string-collapse", "vocabulary-saturation"]
ALL16 = ("Manticavirus Bossavirus Quwivirus Scutavirus Iltovirus Proboscivirus "
         "Macavirus Percavirus Mardivirus Cytomegalovirus Lymphocryptovirus "
         "Muromegalovirus Rhadinovirus Roseolovirus Varicellovirus "
         "Simplexvirus").split()
MINBYTES = 2000


def main():
    a = [x for x in sys.argv[1:]]
    since = None
    if "--since" in a:
        i = a.index("--since")
        since = float(a[i + 1]); del a[i:i + 2]
    elif os.environ.get("PAGES_SINCE"):
        since = float(os.environ["PAGES_SINCE"])
    if since is not None:
        print("freshness floor: pages must post-date %s"
              % time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(since)))
    pdir = a[0] if a and os.path.isdir(a[0]) else "pages"
    mods = [x for x in a if not os.path.isdir(x)] or ALL16
    bad = 0
    for M in mods:
        l = M.lower()
        probs = []
        for p in PAGES:
            f = os.path.join(pdir, "%s-%s.html" % (l, p))
            if not os.path.exists(f):
                probs.append("missing %s" % p)
                continue
            if since is not None and os.path.getmtime(f) < since:
                probs.append("%s is stale (%s)"
                             % (p, time.strftime("%d %b %H:%M",
                                time.localtime(os.path.getmtime(f)))))
            t = open(f, encoding="utf-8", errors="replace").read()
            if len(t) < MINBYTES:
                probs.append("%s is %d bytes" % (p, len(t)))
            if re.search(r"TODO|PLACEHOLDER|pending<", t):
                probs.append("%s holds a placeholder" % p)
            if p == "coverage-audit":
                n = t.count("<svg")
                if n < 2:
                    probs.append("coverage audit has %d <svg>, needs 2 "
                                 "(genome map missing)" % n)
        print("%-20s %s" % (M, "OK" if not probs else "FAIL: " + "; ".join(probs)))
        if probs:
            bad += 1
    print("-" * 60)
    print("%d of %d modules pass" % (len(mods) - bad, len(mods)))
    return 1 if bad else 0


sys.exit(main())
