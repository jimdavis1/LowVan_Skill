#!/usr/bin/env python3
"""Move each reference's junction to the GT..AG that reproduces the deposits.

    refine_splice_junction.py --refs UL15_SPLICED.faa --deposits UL15.fasta \
        --out UL15_SPLICED.fixed.faa [--window 60] [--report r.tsv]

THE FAILURE THIS FIXES, and why nothing else sees it.

`build_splice_refs.py` places the boundary at the best canonical GT..AG inside
a nudge window around the tblastn HSP ends. When a second GT..AG sits a few
codons away -- and in a 3.5 kb intron one usually does -- it can win, and the
product it yields is canonical, stop-free, the right length band, and carries
the correct N- and C-termini. Every summary statistic says the set is healthy.

Measured on Simplexvirus UL15, 5 Dec 2026: 1,204 references, median product
735 aa against a 735 aa query, and only **19 of the 45 references from genomes
that also deposited a UL15 protein reproduced that deposit**. Twenty needed the
donor moved +24 and the acceptor +39 -- an intron 15 nt longer -- and the
defect was confined to one lineage, HSV-1, where 4 of 25 were right. On the
intron-length histogram it is plain once you look: 3,571 nt in 313 genomes
against 3,586 in 56, two populations where biology has one. Un-repaired, about
457 of 597 HSV-1 references would have shipped a product carrying five
residues that are not in the protein.

HOW IT DECIDES. Positional identity, not alignment. An insertion of a few
codons at the junction shifts every residue after it, so a gapless
position-by-position comparison collapses from ~99% to ~50% -- which is exactly
the discrimination a gapped aligner would throw away. Nothing beats reproducing
a deposit byte-for-byte, so that returns immediately.

Targets are built in two tiers, as solve_splice_junction.py does:
  1. a genome with its own deposit is solved against THAT deposit;
  2. every other genome is solved against the products validated in tier 1.
A reference whose best candidate does not beat --min-id is left exactly as
built and reported, never dropped: an unrepaired reference is a known quantity,
and silently discarding it shrinks coverage without saying so.
"""
import argparse, collections, re, sys

B = 'TCAG'
AAs = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = {a + b + c: AAs[i] for i, (a, b, c) in
       enumerate((x, y, z) for x in B for y in B for z in B)}


def tr(s):
    s = s.upper()
    return "".join(COD.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def read_fasta(p):
    d, k, s = [], None, []
    for l in open(p):
        if l.startswith(">"):
            if k is not None:
                d.append((k, "".join(s)))
            k, s = l[1:].strip(), []
        else:
            s.append(l.strip())
    if k is not None:
        d.append((k, "".join(s)))
    return d


def ident(a, b):
    """Gapless positional identity, divided by the longer sequence.

    Gapless on purpose: an aligner would open a gap at the junction and report
    99% for a product with five spurious residues in it, which is the very
    thing this script exists to catch.
    """
    return sum(x == y for x, y in zip(a, b)) / max(len(a), len(b), 1)


def product(seq, pairs):
    """Spliced translation over ANY number of (donor, acceptor) pairs, in
    transcript order; donor = last base of the preceding exon, acceptor =
    first base of the next, both 1-based, as the builders write them."""
    out, prev = "", 0
    for d, a in pairs:
        if d <= prev or a <= d:
            return None
        out += seq[prev:d]
        prev = a - 1
    out += seq[prev:]
    p = tr(out)
    stop = p.find('*')
    return p[:stop] if stop > 0 else None


def parse(header):
    """<gid> (SD:lo-hi;donor SA:lo-hi;acceptor)+ -> (gid, [(donor, acceptor)])

    One pair or many: get_splice_variant_features.pl has read any number since
    1 Dec 2026, and HSV-1 ICP0 needs two.
    """
    f = header.split()
    pairs = []
    for i in range(1, len(f) - 1, 2):
        if not f[i].startswith("SD:") or not f[i + 1].startswith("SA:"):
            break
        pairs.append((int(f[i].split(";")[1]), int(f[i + 1].split(";")[1])))
    return f[0], pairs


def best_junction(seq, call, targets, window):
    """Search GT..AG combinations within +/-window of every junction in the
    call. Returns (pairs, product, identity, target) or None."""
    n = len(seq)
    cands = []
    for donor, acceptor in call:
        ds = [d for d in range(max(1, donor - window), min(n - 1, donor + window) + 1)
              if seq[d:d + 2].upper() == "GT"]
        as_ = [a for a in range(max(2, acceptor - window), min(n, acceptor + window) + 1)
               if seq[a - 3:a - 1].upper() == "AG"]
        if not ds or not as_:
            return None
        cands.append([(d, a) for d in ds for a in as_ if a > d + 20])
        if not cands[-1]:
            return None

    best = None
    stack = [[]]
    for c in cands:
        stack = [p + [x] for p in stack for x in c]
    for pairs in stack:
        p = product(seq, pairs)
        if not p or not p.startswith("M") or "X" in p:
            continue
        for tname, T in targets:
            sc = ident(p, T)
            if best is None or sc > best[2]:
                best = (pairs, p, sc, tname)
            if sc == 1.0:
                return best
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refs", required=True,
                    help="build_splice_refs.py output: genomic region per "
                         "genome, junction in the header")
    ap.add_argument("--deposits", required=True,
                    help="the feature's collection FASTA, fig|<gid>.* headers")
    ap.add_argument("--out", required=True)
    ap.add_argument("--window", type=int, default=60,
                    help="how far, in nt, each boundary may move (default 60)")
    ap.add_argument("--min-id", type=float, default=0.95,
                    help="identity to a validated product below which the "
                         "reference is kept as built (default 0.95)")
    ap.add_argument("--report", help="per-reference TSV")
    a = ap.parse_args()

    refs = read_fasta(a.refs)
    dep = collections.defaultdict(list)
    for h, s in read_fasta(a.deposits):
        m = re.search(r"fig\|([0-9]+\.[0-9]+)\.", h)
        if m:
            dep[m.group(1)].append(s.rstrip("*"))
    print("  %d reference(s), %d genome(s) with a deposit" % (len(refs), len(dep)))

    #  TIER 1: genomes that deposited this protein. Their own deposit is the
    #  target and byte-identity is the bar.
    validated, tier1 = [], collections.Counter()
    fixed = {}
    for h, s in refs:
        gid, call = parse(h)
        if gid not in dep or not call:
            continue
        tgt = [("deposit", t) for t in dep[gid]]
        b = best_junction(s, call, tgt, a.window)
        if b and b[2] == 1.0:
            tier1["EXACT" if b[0] == call else "REPAIRED"] += 1
            fixed[h] = (b[0], b[2], "deposit")
            validated.append((gid, b[1]))
        else:
            tier1["UNSOLVED"] += 1
    print("  tier 1 (own deposit): %s" % dict(tier1))
    if not validated:
        sys.exit("no reference reproduces its own deposit -- nothing to "
                 "project from; check the collection and the ref set match")

    #  Keep the target list small and diverse: one per distinct product.
    seen, targets = set(), []
    for gid, p in validated:
        if p not in seen:
            seen.add(p)
            targets.append((gid, p))
    print("  %d distinct validated product(s) to project from" % len(targets))

    #  TIER 2: everyone else, against the tier-1 products.
    tier2 = collections.Counter()
    for h, s in refs:
        if h in fixed:
            continue
        gid, call = parse(h)
        if not call:
            continue
        b = best_junction(s, call, targets, a.window)
        if b and b[2] >= a.min_id:
            tier2["KEPT" if b[0] == call else "MOVED"] += 1
            fixed[h] = (b[0], b[2], b[3])
        else:
            tier2["UNREPAIRED"] += 1
            fixed[h] = (call, b[2] if b else 0.0, "as-built")
    print("  tier 2 (projected): %s" % dict(tier2))

    with open(a.out, "w") as o:
        for h, s in refs:
            if h not in fixed:
                o.write(">%s\n%s\n" % (h, s))
                continue
            pairs, sc, src = fixed[h]
            f = h.split()
            hdr = [f[0]]
            for i, (d, aa) in enumerate(pairs):
                #  Keep each window's width and slide it with its boundary, so
                #  the caller still has the same amount of sequence to match on.
                lo1, hi1 = f[1 + 2 * i][3:].split(";")[0].split("-")
                lo2, hi2 = f[2 + 2 * i][3:].split(";")[0].split("-")
                s1 = d - int(f[1 + 2 * i].split(";")[1])
                s2 = aa - int(f[2 + 2 * i].split(";")[1])
                hdr.append("SD:%d-%d;%d" % (int(lo1) + s1, int(hi1) + s1, d))
                hdr.append("SA:%d-%d;%d" % (int(lo2) + s2, int(hi2) + s2, aa))
            o.write(">%s\n%s\n" % (" ".join(hdr), s))
    print("  wrote %s" % a.out)

    if a.report:
        with open(a.report, "w") as o:
            o.write("genome\tjunctions\tidentity\ttarget\n")
            for h, s in refs:
                if h not in fixed:
                    continue
                pairs, sc, src = fixed[h]
                o.write("%s\t%s\t%.4f\t%s\n"
                        % (h.split()[0],
                           ";".join("%d-%d" % x for x in pairs), sc, src))
        print("  wrote %s" % a.report)


if __name__ == "__main__":
    main()
