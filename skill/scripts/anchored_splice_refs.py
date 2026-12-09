#!/usr/bin/env python3
"""Build a splice reference set with the locus ANCHORED BY HOMOLOGY.

The predecessor of this script located the gene by scanning for the first
ATG that admitted the right intron. That reported 1,443 references across
1,457 genomes and every one that could be checked was wrong -- 0 exact and
228 mismatches against the 228 depositor-annotated proteins. A 170 kb
genome holds thousands of ATGs and many satisfy any motif-plus-length test
by chance.

So the locus comes first and the junction second:

  1. tblastn a known full-length protein against the genome. The best HSP
     is the gene. Nothing outside that region is considered.
  2. Walk upstream from the HSP start to the in-frame ATG.
  3. Solve the junction inside that region alone, requiring a canonical
     GT..AG of the anchor length that leaves a Met-started, stop-free
     product inside the feature's length window -- and requiring the answer
     to be UNIQUE. Two solutions mean the evidence does not choose, so the
     genome contributes nothing.
  4. Validate against the depositors' proteins. This is the step that
     caught the predecessor, and --write refuses unless it passes.

Two things are failure signals, not good news, and both are printed:
a donor spread as wide as the search window (it means the window is being
found, not the gene), and a success rate near 100% of genomes.

Usage:
  anchored_splice_refs.py --module M --feature F --query Q.faa \\
      --contigs DIR --sd 357 --intron 78 [--wiggle 30] \\
      [--min-len N --max-len N] [--write] [--out FILE]
"""
import argparse
import glob
import os
import subprocess
import sys
import tempfile

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TAB = {}
_i = 0
for _a in BASES:
    for _b in BASES:
        for _c in BASES:
            TAB[_a + _b + _c] = AAS[_i]
            _i += 1


def tr(s):
    return "".join(TAB.get(s[j:j + 3], "X") for j in range(0, len(s) - 2, 3))


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def contigs_of(p):
    out, buf, seen = [], [], False
    for line in open(p):
        if line.startswith(">"):
            if seen:
                out.append("".join(buf))
            buf, seen = [], True
        else:
            buf.append(line.strip())
    if seen:
        out.append("".join(buf))
    return out


def best_hsp(query, fna):
    """(sstart, send, sframe) of the top-scoring tblastn HSP, or None."""
    try:
        r = subprocess.run(
            ["tblastn", "-query", query, "-subject", fna, "-evalue", "1e-10",
             "-outfmt", "6 sstart send sframe bitscore", "-num_threads", "1",
             "-max_target_seqs", "5"],
            capture_output=True, text=True, timeout=120)
    except Exception:
        return None
    best = None
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 4:
            continue
        sc = float(f[3])
        if best is None or sc > best[3]:
            best = (int(f[0]), int(f[1]), int(f[2]), sc)
    return best


def solve(region, sd, intron, wiggle, lo, hi, irange=None, swin=None):
    """Every GT..AG junction giving a Met-started, in-window product.

    With irange/swin the intron LENGTH is not fixed. Some genes vary it by
    species -- Percavirus ORF40 runs 91-147 nt across the genus while
    reproducing each depositor's protein exactly -- so a single anchor
    cannot serve the whole module. Which of the candidates is real is
    decided by the caller, against evidence this function does not have.
    """
    hits = []
    d_lo, d_hi = swin if swin else (max(3, sd - wiggle), sd + wiggle)
    i_lo, i_hi = irange if irange else (intron, intron)
    for d in range(max(3, d_lo), d_hi + 1):
        if region[d:d + 2] != "GT":
            continue
        for a in range(d + i_lo, d + i_hi + 1):
            if region[a - 2:a] != "AG":
                continue
            p = tr(region[:d] + region[a:])
            star = p.find("*")
            if star == -1:
                continue
            p = p[:star]
            if not p.startswith("M") or not (lo <= len(p) <= hi):
                continue
            hits.append((d, a, p))
    return hits


def junc_pep(d, prot, flank=25):
    """The product's residues spanning the junction."""
    j = d // 3
    return prot[max(0, j - flank):j + flank]


def local_id(x, y):
    import difflib
    return difflib.SequenceMatcher(None, x, y).ratio()


def build(a):
    """Resolve each genome's junction, then grow from what was resolved.

    Global identity to the query cannot separate rival junctions: they
    differ in a couple of dozen residues out of several hundred, so every
    candidate scores within noise of the others. Two kinds of evidence do
    separate them. A depositor's protein is decisive where one exists --
    exactly one candidate reproduces it byte for byte. Everywhere else the
    discriminator has to be local, so the junction peptides of the genomes
    already resolved become the reference, and a candidate is accepted only
    when its own junction peptide matches one of them and its rivals' do
    not.
    """
    dep = deposits(a.validate_anno) if not a.no_deposits else {}
    #  HELD-OUT CONTROL. Pass 1 chooses the candidate that reproduces the
    #  depositor's protein, so validating those genomes against the same
    #  deposits proves nothing. Withholding a share of the deposits turns
    #  them into a test set: pass 2 must reach them on junction-peptide
    #  evidence alone, and the withheld protein then says whether it was
    #  right. The sample is sorted before shuffling -- iteration order over
    #  a dict is per-process, and a control that moves is not a control.
    held = {}
    if a.holdout:
        import random
        keys = sorted(dep)
        random.Random(a.holdout_seed).shuffle(keys)
        for k in keys[:int(round(len(keys) * a.holdout))]:
            held[k] = dep.pop(k)
        sys.stderr.write("   HOLDOUT: %d of %d deposits withheld from "
                         "pass 1\n" % (len(held), len(held) + len(dep)))
    pend, n_noblast, n_nojunc, n = [], 0, 0, 0
    for fna in sorted(glob.glob(os.path.join(a.contigs, "*.fna"))):
        gid = os.path.basename(fna)[:-4]
        n += 1
        hs = best_hsp(a.query, fna)
        if not hs:
            n_noblast += 1
            continue
        ss, se, fr, _sc = hs
        seqs = contigs_of(fna)
        if not seqs:
            n_noblast += 1
            continue
        s0 = seqs[0].upper()
        g = s0 if fr > 0 else rc(s0)
        if fr < 0:
            L = len(s0)
            ss, se = L - ss + 1, L - se + 1
        lo_pos = min(ss, se) - 1
        start = None
        for back in range(0, 3 * 400, 3):
            i = lo_pos - back
            if i < 0:
                break
            if g[i:i + 3] == "ATG":
                start = i
                break
        if start is None:
            n_nojunc += 1
            continue
        region = g[start:start + (a.max_len + 120) * 3]
        cands = solve(region, a.sd, a.intron, a.wiggle, a.min_len, a.max_len,
                      a.intron_range, a.sd_window)
        if not cands:
            n_nojunc += 1
            continue
        pend.append((gid, region, cands))

    solved, refs = {}, []

    def take(gid, region, c, how):
        d, sa, prot = c
        nt = region[:sa + (len(prot) * 3 - d) + 3]
        solved[gid] = (d, sa, prot, how)
        refs.append((gid, d, sa, nt, prot))

    #  Pass 1 -- the depositor's protein, where there is one.
    left = []
    for gid, region, cands in pend:
        want = dep.get(gid)
        exact = [c for c in cands if want and c[2] == want]
        if len(exact) == 1:
            take(gid, region, exact[0], "deposit")
        elif len(cands) == 1:
            take(gid, region, cands[0], "unique")
        else:
            left.append((gid, region, cands))

    #  Pass 2 -- grow outward from the resolved junctions, re-running while
    #  the reference set keeps growing: a genome resolved this round can be
    #  the one that resolves its neighbour next round.
    while left:
        peps = [junc_pep(d, pr) for d, _sa, pr, _h in solved.values()]
        if not peps:
            break
        still = []
        for gid, region, cands in left:
            sc = sorted(
                ((max(local_id(junc_pep(c[0], c[2]), q) for q in peps), c)
                 for c in cands), key=lambda x: -x[0])
            best = sc[0]
            second = sc[1][0] if len(sc) > 1 else 0.0
            if a.verbose:
                sys.stderr.write("   PASS2 %-14s cands %3d best %.3f "
                                 "second %.3f margin %.3f\n"
                                 % (gid, len(cands), best[0], second,
                                    best[0] - second))
            if best[0] >= a.min_junc_id and best[0] - second >= a.junc_margin:
                take(gid, region, best[1], "grown")
            else:
                still.append((gid, region, cands))
        if len(still) == len(left):
            break
        left = still
    n_nojunc += len(left)
    if held:
        #  Only genomes this module actually staged can be recovered; the
        #  annotation string matches deposits across the whole family, so
        #  the raw withheld count is not the denominator.
        seen_gids = set(g for g, _r, _c in pend)
        held = dict((g, v) for g, v in held.items() if g in seen_gids)
        ok = [g for g in held if g in solved and solved[g][2] == held[g]]
        bad = [g for g in held if g in solved and solved[g][2] != held[g]]
        miss = [g for g in held if g not in solved]
        sys.stderr.write(
            "   HOLDOUT RESULT: recovered exactly %d, WRONG %d, not "
            "reached %d  (of %d withheld)\n"
            % (len(ok), len(bad), len(miss), len(held)))
        for g in bad:
            sys.stderr.write("      WRONG %s: got %d aa, deposit %d aa\n"
                             % (g, len(solved[g][2]), len(held[g])))
    if a.verbose:
        from collections import Counter
        sys.stderr.write("   resolved by: %s\n" % dict(
            Counter(v[3] for v in solved.values())))
    return refs, n, n_noblast, n_nojunc


def deposits(module_tag, cds_only=True):
    H = os.path.expanduser("~/lowvan_scratch/herpes")
    id2md5, seq, dep = {}, {}, {}
    for l in open(H + "/Herpes.id_md5"):
        f = l.rstrip("\n").split("\t")
        if len(f) == 2:
            id2md5[f[0]] = f[1]
    for l in open(H + "/Herpes.uniq.seq"):
        f = l.rstrip("\n").split("\t")
        if len(f) == 2:
            seq[f[0]] = f[1]
    for l in open(H + "/Herpes.uniq.id_ann"):
        f = l.rstrip("\n").split("\t")
        #  Only the depositor's own annotation is evidence. A fig| id with
        #  .peg. in it is RAST's call on the same genome, so believing it
        #  is believing the annotator about the annotator -- and it can be
        #  flatly wrong: a 537 aa .peg. stood in for Percavirus ORF40 in
        #  3050281.3 sharing 1% identity with the real subunit.
        if (len(f) >= 2 and module_tag.lower() in f[1].lower()
                and (not cds_only or ".CDS." in f[0])):
            gid = f[0].split("|")[1].rsplit(".", 2)[0]
            s = seq.get(id2md5.get(f[0], ""), "")
            if s:
                dep.setdefault(gid, s)
    return dep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", required=True)
    ap.add_argument("--feature", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--contigs", required=True)
    ap.add_argument("--sd", type=int, default=0)
    ap.add_argument("--intron", type=int, default=0)
    ap.add_argument("--wiggle", type=int, default=30)
    ap.add_argument("--intron-range", nargs=2, type=int, metavar=("LO", "HI"),
                    help="solve the intron LENGTH in this range instead of "
                         "fixing it; for genes whose intron varies by species")
    ap.add_argument("--sd-window", nargs=2, type=int, metavar=("LO", "HI"),
                    help="absolute donor search window, instead of --sd +/- wiggle")
    ap.add_argument("--min-len", type=int, default=1)
    ap.add_argument("--max-len", type=int, default=5000)
    ap.add_argument("--validate-anno", required=True,
                    help="substring of the depositor annotation, for the "
                         "validation set")
    ap.add_argument("--min-junc-id", type=float, default=0.95,
                    help="floor on junction-peptide identity to a resolved "
                         "genome (pass 2)")
    ap.add_argument("--junc-margin", type=float, default=0.01,
                    help="how far the best junction peptide must beat the "
                         "runner-up before it is believed")
    ap.add_argument("--validate-all-calls", action="store_true",
                    help="validate against every annotated protein, RAST "
                         ".peg. calls included, not just depositor .CDS.. "
                         "Only .CDS. ever seeds the build, so with this flag "
                         "the .peg. sequences are a held-out check on the "
                         "grown junctions rather than an input to them.")
    ap.add_argument("--no-deposits", action="store_true")
    ap.add_argument("--holdout", type=float, default=0.0,
                    help="withhold this fraction of deposits from pass 1 and "
                         "report whether pass 2 recovers them exactly")
    ap.add_argument("--holdout-seed", type=int, default=11)
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--out")
    a = ap.parse_args()

    recs, n, n_noblast, n_nojunc = build(a)
    print("%s.%s  genomes %d   references %d   no blast hit %d   "
          "no unique junction %d" % (a.module, a.feature, n, len(recs),
                                     n_noblast, n_nojunc))
    if not recs:
        return 1
    sds = sorted({r[1] for r in recs})
    span = sds[-1] - sds[0]
    win = (a.sd_window[1] - a.sd_window[0]) if a.sd_window else 2 * a.wiggle
    print("   donor positions: %d distinct, span %d (search window %d)"
          % (len(sds), span, win))
    if span >= win:
        print("   WARNING: donor spread fills the search window -- that is "
              "the signature of finding the window, not the gene")
    rate = 100.0 * len(recs) / n
    print("   coverage %.1f%% of genomes" % rate)

    dep = deposits(a.validate_anno, not a.validate_all_calls)
    got = {r[0]: r[4] for r in recs}
    checked = exact = near = bad = 0
    for gid, ds in dep.items():
        if gid not in got:
            continue
        checked += 1
        p = got[gid]
        if p == ds:
            exact += 1
        elif len(p) == len(ds) and sum(
                x == y for x, y in zip(p, ds)) / len(ds) >= 0.99:
            near += 1
        else:
            bad += 1
    print("   VALIDATION against %d depositor proteins: exact %d  >=99%% %d  "
          "mismatch %d" % (checked, exact, near, bad))
    if not checked:
        print("   REFUSED: nothing to validate against -- a set that cannot "
              "be checked is not installable")
        return 1
    ok = (exact + near) / checked
    print("   agreement %.1f%%" % (100 * ok))
    if ok < 0.95:
        print("   REFUSED: the spliced products do not reproduce the "
              "depositors' proteins. The junction or the anchoring is wrong.")
        return 1
    if not a.write:
        print("   DRY RUN -- pass --write")
        return 0
    out = a.out or ("%s/splice_build/%s_%s.fasta"
                    % (os.path.expanduser("~/lowvan_scratch/herpes"),
                       a.module, a.feature))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as fh:
        for gid, d, sa, nt, _p in recs:
            fh.write(">%s SD:%d-%d;%d SA:%d-%d;%d\n%s\n"
                     % (gid, d - 10, d + 10, d, sa - 10, sa + 10, sa,
                        nt.lower()))
    print("   WROTE %d references -> %s" % (len(recs), out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
