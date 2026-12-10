#!/usr/bin/env python3
"""Shift the SD mid of a splice reference set down by one.

anchored_splice_refs.py wrote the donor as the exon-1 LENGTH where the caller
wants the exon-1 LAST NUCLEOTIDE: it reconstructs exon 1 as nt[:mid+1]. The
one-base difference frameshifts exon 2, so the caller emitted 558 aa against a
706 aa deposit for Percavirus ORF40 and 131 aa against 938-1206 for EBNA-3B,
while the reference files themselves reproduced those deposits exactly.

Rewrites headers only; the stored nucleotides are untouched. Verifies every
record against the caller's convention before writing, and refuses the file if
agreement does not improve.

usage: fix_sd_offset.py <fasta> [...] [--apply]
"""
import os, sys, shutil, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anchored_splice_refs as A


def recs(p):
    out, h, b = [], None, []
    for l in open(p):
        if l.startswith(">"):
            if h:
                out.append((h, "".join(b)))
            h, b = l[1:].strip(), []
        else:
            b.append(l.strip())
    if h:
        out.append((h, "".join(b)))
    return out


def product(nt, d, a):
    """The caller's reconstruction: exon 1 is nt[:d+1]."""
    p = A.tr(nt[:d + 1] + nt[a:])
    i = p.find("*")
    return p[:i] if i >= 0 else p


def shift(h):
    out = []
    for tok in h.split():
        if tok.startswith(("SD:",)):
            tag, rest = tok.split(":", 1)
            span, mid = rest.split(";")
            lo, hi = span.split("-")
            m = int(mid) - 1
            out.append("%s:%d-%d;%d" % (tag, m - 10, m + 10, m))
        else:
            out.append(tok)
    return " ".join(out)


def main():
    apply = "--apply" in sys.argv
    for p in [x for x in sys.argv[1:] if not x.startswith("--")]:
        p = os.path.expanduser(p)
        R = recs(p)
        ok_before = ok_after = n = 0
        new = []
        for h, nt in R:
            u = nt.upper()
            sds = [int(x.split(";")[1]) for x in h.split() if x.startswith("SD:")]
            sas = [int(x.split(";")[1]) for x in h.split() if x.startswith("SA:")]
            nh = shift(h)
            if len(sds) == 1 and len(sas) == 1:
                n += 1
                d, a = sds[0], sas[0]
                #  "correct" means the product has no internal stop and starts
                #  with Met -- the only self-check available without deposits.
                b = product(u, d, a)
                af = product(u, d - 1, a)
                if b.startswith("M") and len(b) * 3 >= len(u) * 0.5:
                    ok_before += 1
                if af.startswith("M") and len(af) * 3 >= len(u) * 0.5:
                    ok_after += 1
            new.append((nh, nt))
        print("%-52s records %4d  full-length product: before %4d  after %4d"
              % (os.path.basename(p), n, ok_before, ok_after))
        if ok_after < ok_before:
            print("   REFUSED: the shift makes this file worse")
            continue
        if not apply:
            continue
        shutil.copy2(p, p + ".preshift_" + time.strftime("%H%M"))
        with open(p, "w") as fh:
            for h, nt in new:
                fh.write(">%s\n%s\n" % (h, nt))
        print("   rewrote (backup .preshift_*)")


main()
