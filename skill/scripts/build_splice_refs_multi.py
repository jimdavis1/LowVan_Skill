#!/usr/bin/env python3
"""Build a splice reference set for a product with MORE THAN ONE intron.

    build_splice_refs_multi.py --query ICP0.faa --contigs dir/ \
        --out RL2_SPLICED.faa --name RL2 [--introns 2] [--nudge 30]

WHY THIS EXISTS. Since 1 Dec 2026 `get_splice_variant_features.pl` reads any
number of `SD:`/`SA:` pairs from a reference header, in transcript order --
and **no builder in the kit writes more than one**. `build_splice_refs.py` is a
two-HSP construction: one donor, one acceptor, one intron. So a two-intron
product could be called but could not be built, and the only multi-intron sets
in the project (polyomavirus 17kT and T', adenovirus UXP) were carried over by
hand from literature anchors with `extend_windows.py`.

That gap is not cosmetic. HSV-1 ICP0 is three exons, and the collinear PSSM
calls it at 544 aa against a 775 aa deposit -- 231 residues missing, on a
feature present twice per genome. Nothing reports it as an error.

HOW IT WORKS. tblastn the query against the genome, keep the HSPs that form a
colinear chain on one strand in query order, and treat each adjacent pair as
one intron. For each junction, try every GT..AG inside `--nudge` of the two HSP
ends -- tblastn trims an HSP to its last well-matching codon, so the reported
boundary sits a few codons inside the true site -- and keep the combination
whose spliced translation best reproduces the query, by GAPLESS positional
identity. Gapless is deliberate: an aligner opens a gap at a mis-set junction
and still reports ~99%, which is precisely the error that ships.

The exon chain must use every junction: a candidate whose ORF reaches its stop
before the last donor is an unspliced ORF wearing a spliced header, and that
inflated the counts badly when it was not checked for in the single-intron
builder.

VALIDATE AGAINST THE DEPOSITS AFTERWARDS, always -- a canonical GT..AG with a
clean translation is not proof. See refine_splice_junction.py.
"""
import argparse, difflib, glob, os, subprocess, sys, tempfile

B = 'TCAG'
AAs = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = {a + b + c: AAs[i] for i, (a, b, c) in
       enumerate((x, y, z) for x in B for y in B for z in B)}
RC = str.maketrans("acgtnACGTN", "tgcanTGCAN")


def tr(s):
    s = s.upper()
    return "".join(COD.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def rc(s):
    return s.translate(RC)[::-1]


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
    return sum(x == y for x, y in zip(a, b)) / max(len(a), len(b), 1)


def chain(rows, want, overlap=40, sgap=60):
    """Longest colinear chain of want+1 HSPs on one strand, in query order.

    OVERLAP IS NORMAL AND MUST BE ALLOWED. tblastn does not stop an HSP at the
    splice junction -- it keeps extending into the intron for as long as the
    translated sequence happens to score, so the two HSPs flanking a junction
    routinely overlap in QUERY coordinates. Measured on Roseolovirus U60_66,
    5 Dec 2026: the terminase seed hits an HHV-6 genome at 96-99% identity as
    q1-291 and q275-666, overlapping by 17 residues, with a textbook 3,157 nt
    subject gap. The old tolerance was 10, so this chain was refused and the
    genome counted as "no chain" -- 295 of 303 Roseolovirus genomes dropped for
    a reason that had nothing to do with them.

    Note the knock-on: an overlap of N residues means the HSP end sits 3N nt
    past the true donor, so --nudge must exceed that or the junction is outside
    the search window even once the chain is accepted.
    """
    best = None
    for strand in (1, -1):
        sel = sorted([r for r in rows if r[4] == strand], key=lambda r: r[0])
        #  greedy: take the best-scoring HSP, then extend with HSPs that start
        #  after it in BOTH query and subject coordinates
        sel.sort(key=lambda r: -r[5])
        for seed in sel[:6]:
            ch = [seed]
            for r in sorted(sel, key=lambda r: r[0]):
                if r is seed:
                    continue
                last = ch[-1]
                if r[0] > last[1] - overlap and r[2] > last[3] - sgap:
                    ch.append(r)
                    ch.sort(key=lambda x: x[0])
            ch = sorted(set(ch), key=lambda x: x[0])
            if len(ch) >= want + 1 and (best is None or
                                        sum(x[5] for x in ch) > sum(x[5] for x in best)):
                best = ch[:want + 1]
    return best


def split_hidden_introns(S, rows, Q, slack=20, min_id=0.50):
    """Break an HSP that has swallowed a short intron into the two exons.

    tblastn does not stop at a splice junction and it does not always start a
    new HSP at one either: given a short intron it will open a GAP and report
    ONE HSP spanning both exons. The giveaway is arithmetic -- the subject span
    exceeds three times the query span by exactly the intron's length.

    Measured on Proboscivirus U60, 5 Dec 2026. The gene has two introns, ~80 nt
    and ~3.5 kb. In the 759753 genomes tblastn reports three HSPs and the
    builder solves them. In the twelve 146015 genomes it reports TWO -- q1-285
    over 933 subject nt, where 285 codons need 855, the extra 78 being the
    first intron inside a gapped HSP. A two-intron chain needs three HSPs, so
    all twelve were dropped as "no chain", and no gap penalty BLAST will accept
    splits them (tried: -gapextend 2, -comp_based_stats 0).

    So reconcile the arithmetic directly: find the GT..AG inside the HSP whose
    removal makes the subject span exactly three times the query span, and
    whose spliced translation still reproduces that stretch of the query.
    """
    out = []
    for r in rows:
        qs, qe, ss, se, st, bs = r
        qlen, slen = qe - qs + 1, abs(se - ss) + 1
        excess = slen - 3 * qlen
        if excess < slack or ss > se:
            out.append(r)
            continue
        best = None
        for d in range(ss, se - 1):
            if S[d:d + 2].upper() != "GT":
                continue
            want_a = d + excess + 1
            for aa in range(max(d + 22, want_a - 6), min(se, want_a + 7)):
                if S[aa - 3:aa - 1].upper() != "AG":
                    continue
                seq = S[ss - 1:d] + S[aa - 1:se]
                if len(seq) != 3 * qlen:
                    continue
                sc = ident(tr(seq), Q[qs - 1:qe])
                if best is None or sc > best[0]:
                    best = (sc, d, aa)
        if best and best[0] >= min_id:
            _sc, d, aa = best
            cod = (d - ss + 1) // 3
            out.append((qs, qs + cod - 1, ss, d, st, bs))
            out.append((qs + cod, qe, aa, se, st, bs))
        else:
            out.append(r)
    return out


def find_short_first_exon(S, ch, Q, maxback=2500):
    """Recover a first exon too short for tblastn to report.

    A 19-22 residue first exon is ~60 nt and simply does not survive an
    e-value: HSV-1 ICP0 is three exons and tblastn reports TWO HSPs on its own
    genome, query 23-232 and 242-775, with exon 1 (aa 1-22) invisible. The
    chain then looks like one intron and the product comes out 231 residues
    short -- which is exactly what the collinear PSSM already does, so nothing
    downstream notices the difference.

    The query says what is missing: residues 1..q0-1, where q0 is the first
    HSP's query start. Scan upstream of that HSP for an ATG whose in-frame
    translation reproduces those residues and runs into a GT. Returns a
    synthetic HSP for the chain, or None.
    """
    q0 = ch[0][0]
    if q0 < 2:
        return None
    need = Q[:q0 - 1]
    n = len(need)
    lo = max(1, ch[0][2] - maxback)
    best = None
    for s in range(lo, ch[0][2]):
        if S[s - 1:s + 2].upper() != "ATG":
            continue
        seg = S[s - 1:s - 1 + 3 * n]
        if len(seg) < 3 * n:
            continue
        p = tr(seg)
        if "*" in p:
            continue
        sc = ident(p, need)
        #  demand real agreement: this is the one exon with no HSP behind it,
        #  so a weak match here would invent a start codon out of nothing.
        if sc >= 0.70 and (best is None or sc > best[1]):
            best = ((1, q0 - 1, s, s - 1 + 3 * n, ch[0][4], 0.0), sc)
    return best[0] if best else None


def solve(S, ch, Q, nudge):
    """Pick a GT..AG for every junction in the chain. Returns (product, pairs)."""
    junc = []
    for i in range(len(ch) - 1):
        de, ab = ch[i][3], ch[i + 1][2]          # donor-side end, acceptor-side start
        ds = [d for d in range(max(1, de - nudge), min(len(S) - 1, de + nudge) + 1)
              if S[d:d + 2].upper() == "GT"]
        as_ = [a for a in range(max(2, ab - nudge), min(len(S), ab + nudge) + 1)
               if S[a - 3:a - 1].upper() == "AG"]
        if not ds or not as_:
            return None
        junc.append((ds, as_))

    start = ch[0][2]
    #  walk back to the nearest in-frame ATG, at most 90 nt
    starts = [s for s in range(max(1, start - 90), start + 4)
              if S[s - 1:s + 2].upper() == "ATG" and (start - s) % 3 == 0]
    starts = starts or [start]

    best = None
    for s in starts:
        stack = [(s, [], 0)]
        for ds, as_ in junc:
            nxt = []
            for cur, pairs, _ in stack:
                for d in ds:
                    if d <= cur:
                        continue
                    for a in as_:
                        if a <= d + 20:
                            continue
                        nxt.append((a, pairs + [(d, a)], 0))
            stack = nxt
            if not stack:
                break
        for _cur, pairs, _ in stack:
            seq, prev = "", s - 1
            for d, a in pairs:
                seq += S[prev:d]
                prev = a - 1
            seq += S[prev:prev + 3 * (len(Q) + 80)]
            p = tr(seq)
            stop = p.find('*')
            if stop <= 0:
                continue
            p = p[:stop]
            if not p.startswith("M") or "X" in p:
                continue
            #  every junction must actually be used: the ORF may not reach its
            #  stop before the LAST donor, or the chain is an unspliced ORF.
            if (pairs[-1][0] - (s - 1)) >= 3 * (len(p) + 1):
                continue
            sc = ident(p, Q)
            if best is None or sc > best[2]:
                best = (p, pairs, sc, s)
            if sc == 1.0:
                return best
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--query", required=True, help="protein FASTA, one sequence")
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--introns", type=int, default=2)
    ap.add_argument("--nudge", type=int, default=90,
                    help="how far, in nt, each boundary may move from the HSP "
                         "end (default 90). It was 30, which cannot reach the "
                         "junction when tblastn has run an HSP 17 residues "
                         "(51 nt) into the intron, and it routinely does.")
    ap.add_argument("--split-gapped", action="store_true", default=True,
                    help="break an HSP that has swallowed a short intron into "
                         "its two exons (on by default; --no-split-gapped "
                         "turns it off)")
    ap.add_argument("--no-split-gapped", dest="split_gapped",
                    action="store_false")
    ap.add_argument("--max-overlap", type=int, default=40,
                    help="query-coordinate overlap allowed between consecutive "
                         "HSPs (default 40 residues)")
    ap.add_argument("--short-first-exon", action="store_true",
                    help="recover a 5' exon too short for tblastn to report "
                         "(HSV-1 ICP0 exon 1 is 22 aa and is invisible at any "
                         "e-value). Scans upstream for an ATG whose in-frame "
                         "translation reproduces the query's N-terminus.")
    ap.add_argument("--min-id", type=float, default=0.45)
    ap.add_argument("--len-tol", type=float, default=0.15)
    ap.add_argument("--min-contig", type=int, default=3000)
    ap.add_argument("--skip",
                    help="file of genome ids already covered, one per line; "
                         "they are not scanned. One query never reaches a whole "
                         "taxon -- the HSV-1 ICP0 seed solved 266 of 612 HSV-1 "
                         "genomes and 0 of 576 HSV-2 -- so a reference set is "
                         "GROWN: solve what one query can reach, feed the "
                         "validated products back as queries, and skip what is "
                         "already done so each round costs less than the last.")
    a = ap.parse_args()

    Q = read_fasta(a.query)[0][1].rstrip("*")
    files = sorted(glob.glob(os.path.join(a.contigs, "*.fna")) +
                   glob.glob(os.path.join(a.contigs, "*.contigs")))
    if not files:
        sys.exit("no *.fna or *.contigs under %s" % a.contigs)
    print("  %s: %d genome(s), query %d aa, %d intron(s)"
          % (a.name, len(files), len(Q), a.introns))

    skip = set()
    if a.skip and os.path.exists(a.skip):
        skip = {l.strip() for l in open(a.skip) if l.strip()}
        files = [f for f in files
                 if os.path.basename(f).rsplit(".", 1)[0] not in skip]
        print("  %d already covered, %d genome(s) left to scan"
              % (len(skip), len(files)))

    out = open(a.out, "w")
    kept = 0
    drop = {"no chain": 0, "no junction": 0, "identity": 0, "length": 0}
    for f in files:
        gid = os.path.basename(f).rsplit(".", 1)[0]
        G = "".join(l.strip() for l in open(f) if not l.startswith(">"))
        if len(G) < a.min_contig:
            continue
        r = subprocess.run(["tblastn", "-query", a.query, "-subject", f,
                            "-seg", "no", "-evalue", "1e-5",
                            "-outfmt", "6 qstart qend sstart send bitscore"],
                           capture_output=True, text=True)
        rows = []
        for line in r.stdout.splitlines():
            qs, qe, ss, se, bs = line.split("\t")
            st = 1 if int(ss) < int(se) else -1
            rows.append((int(qs), int(qe), int(ss), int(se), st, float(bs)))
        if not rows:
            drop["no chain"] += 1
            continue
        for strand in (1, -1):
            sub = [x for x in rows if x[4] == strand]
            if not sub:
                continue
            S = G if strand == 1 else rc(G)
            if strand == -1:
                L = len(G)
                sub = [(x[0], x[1], L - x[2] + 1, L - x[3] + 1, strand, x[5])
                       for x in sub]
            if a.split_gapped:
                sub = split_hidden_introns(S, sub, Q)
            ch = chain(sub, a.introns, a.max_overlap)
            if not ch and a.short_first_exon:
                part = chain(sub, a.introns - 1, a.max_overlap)
                if part:
                    ex0 = find_short_first_exon(S, part, Q)
                    if ex0:
                        ch = [ex0] + part
            if not ch:
                continue
            got = solve(S, ch, Q, a.nudge)
            if not got:
                continue
            p, pairs, sc, s0 = got
            #  RANK gapless, ACCEPT indel-tolerant.  solve() has already picked
            #  the junction under the strict gapless rule -- that is what keeps
            #  an aligner from papering over a mis-set site at ~99%, and it is
            #  deliberately unchanged.  The ACCEPTANCE gate must not also be
            #  gapless: a product that is right can still differ from the query
            #  by a real indel, and zip() then compares every residue past it
            #  against the wrong partner.  Measured on Cytomegalovirus UL37,
            #  9 Dec 2026 -- the 491 aa query against HCMV genomes yields a
            #  458 aa product that is Met-started and reproduces the query's N-
            #  and C-termini, scoring 0.360 gapless and 0.885 indel-tolerant.
            #  480 of 496 genomes were dropped as "identity" over a 33-residue
            #  indel in a gene that is known to vary in length.
            if max(sc, difflib.SequenceMatcher(None, p, Q,
                                               autojunk=False).ratio()) < a.min_id:
                drop["identity"] += 1
                continue
            if abs(len(p) - len(Q)) > a.len_tol * len(Q):
                drop["length"] += 1
                continue
            lo = s0 - 1
            hi = pairs[-1][1] - 1 + 3 * (len(p) + 2)
            region = S[lo:hi]
            hdr = [gid]
            for d, acc in pairs:
                hdr.append("SD:%d-%d;%d" % (d - lo - 10, d - lo + 10, d - lo))
                hdr.append("SA:%d-%d;%d" % (acc - lo - 10, acc - lo + 10, acc - lo))
            out.write(">%s\n%s\n" % (" ".join(hdr), region))
            kept += 1
            break
        else:
            drop["no chain"] += 1
    out.close()
    print("  %s references: %d written -> %s" % (a.name, kept, a.out))
    print("  dropped: %s" % ", ".join("%d %s" % (v, k) for k, v in drop.items() if v))


if __name__ == "__main__":
    main()
