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
  * no page still contains a pending/placeholder marker.

usage: gate_pages.py [pages_dir] [module ...]
"""
import os, re, sys

PAGES = ["coverage-audit", "genome-map", "pssm-registry",
         "string-collapse", "vocabulary-saturation"]
ALL16 = ("Manticavirus Bossavirus Quwivirus Scutavirus Iltovirus Proboscivirus "
         "Macavirus Percavirus Mardivirus Cytomegalovirus Lymphocryptovirus "
         "Muromegalovirus Rhadinovirus Roseolovirus Varicellovirus "
         "Simplexvirus").split()
MINBYTES = 2000


def main():
    a = [x for x in sys.argv[1:]]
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
