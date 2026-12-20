#!/usr/bin/env python3
"""Merge bins that are one orthogroup split by divergence.

Homology clustering cuts an orthogroup in two when the family spans divergent
species: the ictalurid strains land in one bin, the bullhead/silurid ones in
another, and the module then declares two features for one locus. The annotator
calls both, and validate_calls reports SAME_STOP.

The discriminator is NOT identity -- a diverged orthologue pair and a tandem
paralogue pair both sit near 30%. It is the genome sets:

  disjoint genome sets   -> one gene the genomes split between them. MERGE.
  overlapping sets       -> genomes carrying both are carrying two genes. KEEP.

So a pair is merged only when every one of these holds:

  * no genome appears in both bins
  * a partner chosen by SYNTENY, not by score. Score alone cannot tell an
    orthologue from a tandem paralogue: where a gene duplicated in one lineage,
    the paralogue can outscore the true orthologue (here UNC74 beat UNC82 for
    UNC50 by 15 bits, while UNC82 is the one sitting at the same locus). So
    when a bin has more than one candidate, the partner is the one whose
    members have the same FLANKING bins, and a tie at zero synteny is left
    unmerged as AMBIGUOUS rather than guessed at.
  * the best HSP covers --cov of the shorter sequence, at --evalue or better
  * the best HSP reaches --min-pident. An e-value is NOT an identity test:
    a long alignment at the cross-genus null clears 1e-5 easily, and without
    this the tool merged 14 Cyprinid bin pairs sitting at 24.6-39.6% against
    a family null of 26-29%. Measure the null for your own taxon.
  * the median lengths agree within --len-ratio, so a fragment bin is not
    merged into the full-length gene (resolve_split_calls.py owns that case)

Merges are transitive: A-B and B-C make one bin ABC, and the one-member-per-
genome check is re-applied to the whole group before it is written.

Writes the merged FASTA under the surviving key (the one with more genomes,
ties broken by the more informative annotation), removes the absorbed files,
and records every decision -- including rejected pairs and why -- in
MERGED_ORTHOGROUPS.tsv. Re-run refresh_bins.py afterwards.
"""

import argparse
import itertools
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

UNINFORMATIVE = re.compile(r"^UNC\d+$|^ORF\d+", re.I)

# Suffixes an earlier curation step adds when it splits one bin ON PURPOSE --
# split_length_classes.py separating an alternative start or an N-terminal
# product. Those halves are homologous, one per genome, and similar in length,
# so every filter here passes and the merge would quietly undo the decision.
CURATED = re.compile(r"_(SHORT|LONG|NTERM|CTERM|ALTSTART)$", re.I)


def curated_pair(x, y):
    """True when one key is the other plus a curation suffix."""
    for p, q in ((x, y), (y, x)):
        m = CURATED.search(q)
        if m and q[:m.start()] == p:
            return True
    return False


def read_fasta(path):
    out, hdr, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr is not None:
                    out.append((hdr, "".join(seq)))
                hdr, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if hdr is not None:
        out.append((hdr, "".join(seq)))
    return out


def locus_of(fid):
    """(genome, ordinal) from a feature id. The ordinal is the trailing integer
    of the id -- gene order within the deposit. It is NOT comparable between
    genomes, but which bins sit either side of it is."""
    t = fid.split()[0]
    g = genome_of(t)
    m = re.search(r"(\d+)$", t)
    return (g, int(m.group(1))) if m else (g, None)


def genome_of(fid):
    """fig|10401.31.peg.11 -> 10401.31. Keep 'fig|' out of it but never split on
    '|' to get the genome: the id form varies (.CDS., .peg., NC_xxxxxx_nnnn)."""
    t = fid.split()[0]
    if t.startswith("fig|"):
        t = t[4:]
    m = re.match(r"^(\d+\.\d+)\.", t)
    if m:
        return m.group(1)
    m = re.match(r"^([A-Z]{1,2}_?\d+)[._]", t)
    if m:
        return m.group(1)
    return t


def median(v):
    v = sorted(v)
    return v[len(v) // 2] if v else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--collections", required=True,
                    help="collections/<Module> directory of .fasta bins")
    ap.add_argument("--evalue", type=float, default=1e-5)
    ap.add_argument("--min-pident", type=float, default=50.0,
                    help="minimum identity of the best HSP. Without this the "
                         "tool had no identity test at all, and e-value plus "
                         "coverage do not supply one: a 400-residue alignment "
                         "at the cross-genus NULL clears 1e-5 comfortably. "
                         "Measured on CyprinidHerpesvirus, 20 Dec 2026 -- 15 "
                         "merges accepted, 14 of them at 24.6-39.6% against a "
                         "family null of 26-29%, i.e. no evidence of homology "
                         "at all. The bin audit caught it independently: SPLIT "
                         "bins went from 9 to 18, five of the new ones being "
                         "merge targets. Only the one pair at 68.3% was real. "
                         "Measure YOUR taxon's null before trusting 50 -- the "
                         "point is to sit well clear of it, not to hit a "
                         "universal number.")
    ap.add_argument("--cov", type=float, default=0.5,
                    help="fraction of the SHORTER sequence the HSP must cover")
    ap.add_argument("--len-ratio", type=float, default=2.0,
                    help="max ratio of the two bins' median lengths")
    ap.add_argument("--allow-curated", action="store_true",
                    help="also merge bins an earlier curation step split on "
                         "purpose (_SHORT/_NTERM/...). Read LENGTH_CLASSES.tsv "
                         "first: those halves may be two real products.")
    ap.add_argument("--write", action="store_true",
                    help="without this, report only and change nothing")
    a = ap.parse_args()

    cdir = os.path.abspath(os.path.expanduser(a.collections))
    files = sorted(f for f in os.listdir(cdir) if f.endswith(".fasta"))
    if not files:
        sys.exit("no .fasta in %s" % cdir)

    bins = {}
    for f in files:
        key = f[:-6]
        recs = read_fasta(os.path.join(cdir, f))
        if not recs:
            continue
        bins[key] = {
            "recs": recs,
            "genomes": {genome_of(h) for h, _ in recs},
            "medlen": median([len(s) for _, s in recs]),
        }
    print("%d bins, %d sequences" % (len(bins), sum(len(b["recs"]) for b in bins.values())))

    # Where every gene sits, so synteny can arbitrate between candidates.
    at = {}
    for key, b in bins.items():
        b["loci"] = [locus_of(h) for h, _ in b["recs"]]
        for g, o in b["loci"]:
            if o is not None:
                at[(g, o)] = key

    # canon[] lets an accepted merge rename a neighbour, so that resolving one
    # orthogroup helps resolve the next one along. Rebuilt each round.
    canon = {k: k for k in bins}

    def flanks(key, span=2):
        """The bins before and after this bin's members, kept apart. Sides
        matter: two tandem paralogues share a neighbourhood and score the same
        on an unsided measure, which is exactly the case that needs deciding.

        Ordinals run in deposit order, so "before" means the same thing in two
        genomes only if both were deposited in the same orientation. synteny()
        therefore also scores the sides swapped and takes the better.
        """
        left, right = set(), set()
        for g, o in bins[key]["loci"]:
            if o is None:
                continue
            for d in range(1, span + 1):
                n = at.get((g, o - d))
                if n and n != key:
                    left.add(canon.get(n, n))
                n = at.get((g, o + d))
                if n and n != key:
                    right.add(canon.get(n, n))
        return left, right

    def jac(p, q):
        if not p or not q:
            return 0.0
        return len(p & q) / float(len(p | q))

    def refresh_flanks():
        for key in bins:
            bins[key]["flanks"] = flanks(key)

    def synteny(x, y):
        """How far two bins sit in the same place in the gene order. Each
        other's keys are discounted -- a tandem pair flanks itself."""
        lx, rx = bins[x]["flanks"]
        ly, ry = bins[y]["flanks"]
        drop = {x, y}
        lx, rx = lx - drop, rx - drop
        ly, ry = ly - drop, ry - drop
        same = (jac(lx, ly) + jac(rx, ry)) / 2.0
        flip = (jac(lx, ry) + jac(rx, ly)) / 2.0
        return max(same, flip)

    refresh_flanks()

    # all-vs-all blastp once, then read it per pair
    tmp = tempfile.mkdtemp(prefix="mso.")
    allfa = os.path.join(tmp, "all.faa")
    owner = {}
    with open(allfa, "w") as fh:
        for key, b in bins.items():
            for i, (h, s) in enumerate(b["recs"]):
                tag = "%s__%d" % (key, i)
                owner[tag] = key
                fh.write(">%s\n%s\n" % (tag, s))
    subprocess.run(["makeblastdb", "-in", allfa, "-dbtype", "prot", "-out",
                    os.path.join(tmp, "db")], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    bl = os.path.join(tmp, "hits.tsv")
    subprocess.run(["blastp", "-query", allfa, "-db", os.path.join(tmp, "db"),
                    "-outfmt", "6 qseqid sseqid pident length evalue bitscore qlen slen",
                    "-evalue", "10", "-max_hsps", "1", "-num_threads", "4",
                    "-out", bl], check=True)

    # best cross-bin HSP per bin pair
    best = {}
    with open(bl) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            qk, sk = owner.get(f[0]), owner.get(f[1])
            if not qk or not sk or qk == sk:
                continue
            alen, ev, bits = int(f[3]), float(f[4]), float(f[5])
            qlen, slen = int(f[6]), int(f[7])
            cov = alen / float(min(qlen, slen)) if min(qlen, slen) else 0.0
            pair = tuple(sorted((qk, sk)))
            cur = best.get(pair)
            if cur is None or bits > cur["bits"]:
                best[pair] = {"bits": bits, "evalue": ev, "pident": float(f[2]),
                              "alen": alen, "cov": cov}

    # Pass 1: the hard filters, which depend only on the pair itself and so are
    # scored once.
    rows = []
    viable = {}
    for (x, y), h in best.items():
        if curated_pair(x, y) and not a.allow_curated:
            h["syn"] = 0.0
            h["ratio"] = 0.0
            rows.append(("KEEP", x, y, h, 0.0,
                         "curation split these on purpose (%s). Merging would "
                         "undo split_length_classes.py -- re-read "
                         "LENGTH_CLASSES.tsv, then --allow-curated if it was "
                         "wrong." % CURATED.search(x + " " + y).group(0)))
            continue
        shared = bins[x]["genomes"] & bins[y]["genomes"]
        lo, hi = sorted((bins[x]["medlen"], bins[y]["medlen"]))
        ratio = (hi / float(lo)) if lo else 999.0
        why = []
        if shared:
            why.append("genomes shared: %s" % ",".join(sorted(shared)))
        if h["evalue"] > a.evalue:
            why.append("evalue %.1e > %.1e" % (h["evalue"], a.evalue))
        if h["cov"] < a.cov:
            why.append("coverage %.2f < %.2f" % (h["cov"], a.cov))
        if h["pident"] < a.min_pident:
            why.append("identity %.1f%% < %.1f%%" % (h["pident"], a.min_pident))
        if ratio > a.len_ratio:
            why.append("median length %d vs %d, ratio %.1f" %
                       (bins[x]["medlen"], bins[y]["medlen"], ratio))
        h["ratio"] = ratio
        if why:
            h["syn"] = synteny(x, y)
            rows.append(("KEEP", x, y, h, ratio, "; ".join(why)))
        else:
            viable[(x, y)] = h

    # Pass 2: each bin keeps ONE partner -- the most syntenic, score breaking
    # ties. A bin with several candidates and no synteny to any of them is a
    # paralogue family we cannot resolve; say so rather than guess.
    #
    # Run to a fixed point. Settling one orthogroup renames a neighbour, which
    # can settle the bin next to it: UNC50 ties between the tandem pair
    # UNC74/UNC82 until UNC49+UNC66 merge on the other side and break the tie
    # in UNC82's favour. Each round only adds merges, so it terminates.
    accepted = []
    seen = set()
    for rnd in range(1, 11):
        for k in canon:
            canon[k] = k
        for x, y in accepted:
            canon[y] = canon.get(x, x)
        refresh_flanks()

        live = {p: h for p, h in viable.items() if p not in seen}
        for (x, y), h in live.items():
            h["syn"] = synteny(x, y)

        cand = defaultdict(list)
        for (x, y), h in live.items():
            cand[x].append((y, h))
            cand[y].append((x, h))
        pick = {}
        for k, opts in cand.items():
            opts.sort(key=lambda t: (t[1]["syn"], t[1]["bits"]), reverse=True)
            pick[k] = opts[0]

        gained = []
        for (x, y), h in sorted(live.items(), key=lambda t: -t[1]["bits"]):
            if pick[x][0] == y and pick[y][0] == x and not (
                    h["syn"] == 0 and (len(cand[x]) > 1 or len(cand[y]) > 1)):
                gained.append((x, y))
        if not gained:
            break
        accepted.extend(gained)
        seen.update(gained)
        # a bin that found its partner is off the market
        taken = {k for p in gained for k in p}
        for p in list(viable):
            if p not in seen and (p[0] in taken or p[1] in taken):
                seen.add(p)
                h = viable[p]
                rows.append(("KEEP", p[0], p[1], h, h["ratio"],
                             "round %d: %s already merged elsewhere"
                             % (rnd, "/".join(k for k in p if k in taken))))

    for (x, y) in accepted:
        h = viable[(x, y)]
        rows.append(("MERGE", x, y, h, h["ratio"],
                     "disjoint genomes, synteny %.2f, %.0f%% id over %d aa"
                     % (h["syn"], h["pident"], h["alen"])))
    for p, h in viable.items():
        if p not in seen:
            rows.append(("KEEP", p[0], p[1], h, h["ratio"],
                         "AMBIGUOUS: synteny %.2f could not single out a "
                         "partner among rival candidates. Needs a positional "
                         "call, not a score." % h["syn"]))

    # transitive closure
    parent = {k: k for k in bins}

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for x, y in accepted:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[ry] = rx
    groups = defaultdict(list)
    for k in bins:
        groups[find(k)].append(k)
    groups = {r: sorted(m) for r, m in groups.items() if len(m) > 1}

    # a merged group must still be one gene per genome
    final = {}
    for r, members in groups.items():
        seen = defaultdict(list)
        for k in members:
            for g in bins[k]["genomes"]:
                seen[g].append(k)
        dup = {g: ks for g, ks in seen.items() if len(ks) > 1}
        if dup:
            rows.append(("KEEP", "+".join(members), "",
                         {"bits": 0, "evalue": 0, "pident": 0, "alen": 0, "cov": 0, "syn": 0.0}, 0,
                         "transitive group carries %d genome(s) twice: %s"
                         % (len(dup), ", ".join("%s in %s" % (g, "/".join(ks))
                                                for g, ks in sorted(dup.items())))))
            continue
        # surviving key: most genomes, then the more informative annotation
        def rank(k):
            return (len(bins[k]["genomes"]), 0 if UNINFORMATIVE.match(k) else 1, k)
        keep = sorted(members, key=rank, reverse=True)[0]
        final[keep] = [m for m in members if m != keep]

    out = os.path.join(os.path.dirname(cdir.rstrip("/")) or ".",
                       "MERGED_ORTHOGROUPS.tsv")
    out = os.path.join(cdir, "..", "MERGED_ORTHOGROUPS.tsv")
    with open(os.path.abspath(out), "w") as fh:
        fh.write("verdict\tbin_a\tbin_b\tbits\tevalue\tpident\taln_len\tcov\t"
                 "len_ratio\tsynteny\treason\n")
        for v, x, y, h, ratio, why in rows:
            fh.write("%s\t%s\t%s\t%.1f\t%.1e\t%.1f\t%d\t%.2f\t%.1f\t%.2f\t%s\n"
                     % (v, x, y, h["bits"], h["evalue"], h["pident"],
                        h["alen"], h["cov"], ratio, h.get("syn", 0.0), why))

    nmerge = sum(1 for r in rows if r[0] == "MERGE")
    print("%d bin pairs scored, %d accepted, %d group(s) after transitive closure"
          % (len(rows), nmerge, len(final)))
    for keep, absorbed in sorted(final.items()):
        tot = len(bins[keep]["recs"]) + sum(len(bins[k]["recs"]) for k in absorbed)
        gen = set(bins[keep]["genomes"])
        for k in absorbed:
            gen |= bins[k]["genomes"]
        print("  %-28s <- %-40s %d seqs, %d genomes"
              % (keep, ",".join(absorbed), tot, len(gen)))

    if not a.write:
        print("\nreport only; nothing changed. Re-run with --write to apply.")
        print("decisions: %s" % os.path.abspath(out))
        return 0

    for keep, absorbed in sorted(final.items()):
        kp = os.path.join(cdir, keep + ".fasta")
        with open(kp, "a") as fh:
            for k in absorbed:
                for h, s in bins[k]["recs"]:
                    fh.write(">%s\n%s\n" % (h, s))
        for k in absorbed:
            os.remove(os.path.join(cdir, k + ".fasta"))
    print("\n%d bin(s) merged away, %d collections remain"
          % (sum(len(v) for v in final.values()),
             len([f for f in os.listdir(cdir) if f.endswith(".fasta")])))
    print("decisions: %s" % os.path.abspath(out))
    print("now re-run refresh_bins.py, then make_features.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())
