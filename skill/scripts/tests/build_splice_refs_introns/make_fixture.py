#!/usr/bin/env python3
"""Write the two synthetic genomes this test measures against.

Deterministic (random.Random(20261204)), so the fixture is regenerated rather
than committed and tblastn sees the same bytes every run.

Each genome carries one gene whose exon layout is KNOWN, because it was laid
out here: the CDS is built first, cut at chosen offsets, and the pieces are
separated by introns that open GT and close AG. The intron interior is drawn
from C and T only, so no second GT or AG exists inside an intron to compete
with the real boundary -- the test is of the builder's mechanics, not of its
tie-breaking.

    g1   one intron,  two exons
    g2   two introns, three exons   <- the case the builder could not write

The first exon of each is deliberately not a multiple of three, so the
junction falls inside a codon and a builder that re-frames at the acceptor
produces a different protein and fails.
"""
import os, random, sys

OUT = sys.argv[1]
R = random.Random(20261204)

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT",
         "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTT",
         "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT",
         "S": "TCT", "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAT"}


def protein(n):
    return "M" + "".join(R.choice(AA) for _ in range(n - 1))


def cds(prot):
    return "".join(CODON[c] for c in prot) + "TAA"


def intron(n):
    return "GT" + "".join(R.choice("CT") for _ in range(n - 4)) + "AG"


def flank(n):
    #  an in-frame terminator near the 3' end of the upstream flank, so the
    #  start walk stops instead of offering an ATG hundreds of nt upstream
    s = "".join(R.choice("ACGT") for _ in range(n))
    return s[:-9] + "TAA" + s[-6:]


def build(prot, cuts, introns):
    """cuts: nt offsets into the CDS where exons end. Returns (genome, exons)."""
    c = cds(prot)
    bounds = [0] + list(cuts) + [len(c)]
    exons = [c[bounds[i]:bounds[i + 1]] for i in range(len(bounds) - 1)]
    g = [flank(400)]
    for i, e in enumerate(exons):
        g.append(e)
        if i < len(exons) - 1:
            g.append(introns[i])
    g.append(flank(300))
    return "".join(g), exons


os.makedirs(os.path.join(OUT, "c1"), exist_ok=True)
os.makedirs(os.path.join(OUT, "c2"), exist_ok=True)

p1 = protein(170)
g1, _ = build(p1, [182], [intron(240)])
open(os.path.join(OUT, "c1", "g1.fna"), "w").write(">g1\n%s\n" % g1)
open(os.path.join(OUT, "q1.faa"), "w").write(">q1\n%s\n" % p1)

p2 = protein(200)
g2, _ = build(p2, [182, 333], [intron(300), intron(190)])
open(os.path.join(OUT, "c2", "g2.fna"), "w").write(">g2\n%s\n" % g2)
open(os.path.join(OUT, "q2.faa"), "w").write(">q2\n%s\n" % p2)

print("fixture: g1 %d nt / %d aa, g2 %d nt / %d aa"
      % (len(g1), len(p1), len(g2), len(p2)))
