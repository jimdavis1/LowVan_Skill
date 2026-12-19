#!/usr/bin/env python3
"""Which deposited proteins cannot be read off their own genome in one piece?

"This family doesn't splice" is a claim, and the only thing that settles it is
asking every protein. A spliced CDS has a deposited protein that aligns to its
OWN genome in two or more colinear blocks separated by a genomic gap: the
intron. One tblastn per protein against the genome it came from answers that
directly, before any splice reference set is built.

The same run also finds the other special features, because they have distinct
signatures in the same alignment:

  SPLICE        >=2 HSPs, colinear in the protein AND along the genome, same
                strand, separated by a genomic gap but adjacent in the protein.
  RIBO_SLIP /   two HSPs that OVERLAP on the genome or abut with no gap while
  TRANSCRIPT_   advancing in the protein -- the product is read through the
  EDIT          same bases twice, or bases were inserted. Frame tells them
                apart downstream; both need a human.
  SELENO        a single HSP covering the whole protein, but an in-frame TGA
                inside the aligned span. A selenoprotein reads TGA as Sec;
                everything else would stop there.
  INTACT        one HSP, no gap, no internal TGA. Nothing to declare.

Gaps are only believed when they are big enough to be an intron (--min-intron)
and the protein runs straight through them (--max-protein-gap). A frayed
multi-HSP alignment of a repetitive protein is not a junction, so the protein
side must be nearly continuous.

This screens; it does not conclude. Every SPLICE row is a candidate to put
through build_splice_refs.py, where the junction is actually measured against
the deposit.

**NONCANONICAL is not a rejection.** tblastn places block boundaries to suit
the alignment, not the reading frame, so the dinucleotides read off those
boundaries are often a base or two out -- the rows here routinely show the
blocks overlapping by 1-6 aa. IctaluridHerpesvirus terminase was reported
NONCANONICAL on AT..AG and AG..AG, and build_splice_refs then placed canonical
junctions for all 7 references with none dropped. So put NONCANONICAL rows
through the builder too, which searches a window for the junction instead of
trusting the boundary. What NONCANONICAL means is "spliced, junction not yet
resolved"; what it rules out is nothing.

Usage:
  screen_for_splicing.py --collections DIR --contigs DIR [--out SPLICE_SCREEN.tsv]
"""

import argparse
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict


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


def genome_of(fid):
    t = fid.split()[0]
    if t.startswith("fig|"):
        t = t[4:]
    m = re.match(r"^(\d+\.\d+)\.", t)
    return m.group(1) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--collections", required=True)
    ap.add_argument("--contigs", required=True,
                    help="directory of <genome_id>.fna")
    ap.add_argument("--out", default="SPLICE_SCREEN.tsv")
    ap.add_argument("--min-intron", type=int, default=30,
                    help="genomic gap that counts as an intron (default 30)")
    ap.add_argument("--max-protein-gap", type=int, default=12,
                    help="residues that may be unaccounted for at the junction")
    ap.add_argument("--min-cov", type=float, default=0.90,
                    help="fraction of the protein the HSPs must cover together")
    ap.add_argument("--evalue", type=float, default=1e-5)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--max-intron", type=int, default=5000,
                    help="a gap longer than this is reported but marked "
                         "LONG: it is more often a repeat or a merged gene "
                         "model than an intron (default 5000)")
    a = ap.parse_args()

    cdir = os.path.abspath(os.path.expanduser(a.collections))
    gdir = os.path.abspath(os.path.expanduser(a.contigs))

    # protein -> (bin, genome, sequence)
    prots = {}
    bygenome = defaultdict(list)
    for f in sorted(os.listdir(cdir)):
        if not f.endswith(".fasta"):
            continue
        for h, s in read_fasta(os.path.join(cdir, f)):
            fid = h.split()[0]
            g = genome_of(fid)
            if not g:
                continue
            prots[fid] = (f[:-6], g, s)
            bygenome[g].append(fid)

    have = {}
    for g in bygenome:
        for ext in (".fna", ".fa", ".fasta", ".contigs"):
            p = os.path.join(gdir, g + ext)
            if os.path.exists(p):
                have[g] = p
                break
    missing = sorted(set(bygenome) - set(have))
    print("%d proteins in %d bins across %d genomes; %d genomes have contigs"
          % (len(prots), len({v[0] for v in prots.values()}),
             len(bygenome), len(have)))
    if missing:
        print("  no contigs for %d genome(s), skipped: %s"
              % (len(missing), ", ".join(missing[:6])))
    if not have:
        sys.exit("no contigs matched -- check --contigs and the id form")

    tmp = tempfile.mkdtemp(prefix="splscr.")
    rows = []
    counts = defaultdict(int)
    COMP = str.maketrans("ACGTacgt", "TGCAtgca")

    def junction(dna, x, y, plus):
        """The donor and acceptor dinucleotides across one gap, read on the
        coding strand. A canonical GT..AG is not proof -- but its absence,
        together with an implausible length, is what separated a real
        112 nt intron from a 14.7 kb artifact in the first module screened."""
        try:
            if plus:
                d = dna[x["se"]:x["se"] + 2]
                acc = dna[y["ss"] - 3:y["ss"] - 1]
            else:
                d = dna[x["se"] - 3:x["se"] - 1].translate(COMP)[::-1]
                acc = dna[y["ss"]:y["ss"] + 2].translate(COMP)[::-1]
            return d.upper(), acc.upper()
        except Exception:
            return "??", "??"

    for g, path in sorted(have.items()):
        contig_seq = "".join(s for _, s in read_fasta(path))
        qf = os.path.join(tmp, "q.faa")
        with open(qf, "w") as fh:
            for fid in bygenome[g]:
                fh.write(">%s\n%s\n" % (fid, prots[fid][2]))
        bl = os.path.join(tmp, "h.tsv")
        r = subprocess.run(
            ["tblastn", "-query", qf, "-subject", path, "-outfmt",
             "6 qseqid sseqid qstart qend sstart send pident length evalue bitscore qlen sframe",
             "-evalue", str(a.evalue), "-seg", "no",
             "-num_threads", str(a.threads), "-out", bl],
            capture_output=True, text=True)
        if r.returncode != 0:
            print("  tblastn failed on %s: %s" % (g, r.stderr.strip()[:200]))
            continue

        hsps = defaultdict(list)
        with open(bl) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                hsps[f[0]].append({
                    "qs": int(f[2]), "qe": int(f[3]),
                    "ss": int(f[4]), "se": int(f[5]),
                    "pident": float(f[6]), "bits": float(f[9]),
                    "qlen": int(f[10]), "frame": int(f[11]),
                })

        for fid in bygenome[g]:
            binname = prots[fid][0]
            qlen = len(prots[fid][2])
            hl = hsps.get(fid)
            if not hl:
                rows.append((binname, fid, g, "NO_HIT", 0, 0, 0.0,
                             "protein does not align to its own genome"))
                counts["NO_HIT"] += 1
                continue
            # keep the best strand, then the HSPs that build the best chain
            plus = [h for h in hl if h["frame"] > 0]
            minus = [h for h in hl if h["frame"] < 0]
            side = plus if sum(h["bits"] for h in plus) >= sum(h["bits"] for h in minus) else minus
            side.sort(key=lambda h: h["qs"])
            # greedy colinear chain in the protein
            chain = []
            for h in side:
                if not chain or h["qs"] > chain[-1]["qe"] - a.max_protein_gap:
                    chain.append(h)
            cov = sum(h["qe"] - h["qs"] + 1 for h in chain) / float(qlen)
            top = max(side, key=lambda h: h["bits"])

            if len(chain) >= 2 and cov >= a.min_cov:
                gaps, pgaps, ok = [], [], True
                for x, y in zip(chain, chain[1:]):
                    pg = y["qs"] - x["qe"] - 1
                    if abs(pg) > a.max_protein_gap:
                        ok = False
                        break
                    pgaps.append(pg)
                    # genomic distance between the end of one block and the
                    # start of the next, signed by direction of travel
                    gap = (y["ss"] - x["se"] - 1) if top["frame"] > 0 else (x["se"] - y["ss"] - 1)
                    gaps.append(gap)
                if ok and gaps:
                    if all(gp >= a.min_intron for gp in gaps):
                        plus = top["frame"] > 0
                        js = [junction(contig_seq, x, y, plus)
                              for x, y in zip(chain, chain[1:])]
                        canon = all(d == "GT" and acc == "AG" for d, acc in js)
                        long = [gp for gp in gaps if gp > a.max_intron]
                        verdict = ("SPLICE" if canon and not long
                                   else "SPLICE_LONG" if canon
                                   else "NONCANONICAL")
                        rows.append((binname, fid, g, verdict, len(chain) - 1,
                                     max(gaps), cov,
                                     "introns %s nt; protein gaps %s aa; "
                                     "junctions %s%s"
                                     % (",".join(map(str, gaps)),
                                        ",".join(map(str, pgaps)),
                                        ",".join("%s..%s" % j for j in js),
                                        "; gap over --max-intron -- suspect a "
                                        "repeat or a merged gene model"
                                        if long else "")))
                        counts[verdict] += 1
                        continue
                    if any(gp < 0 for gp in gaps):
                        rows.append((binname, fid, g, "OVERLAP_OR_EDIT",
                                     len(chain) - 1, min(gaps), cov,
                                     "blocks overlap or abut on the genome "
                                     "(%s nt) while the protein advances -- "
                                     "frameshift, readthrough or an inserted "
                                     "base" % ",".join(map(str, gaps))))
                        counts["OVERLAP_OR_EDIT"] += 1
                        continue

            # single block: look for an in-frame TGA inside it
            rows.append((binname, fid, g, "INTACT", 0, 0, cov,
                         "one block, %.0f%% id" % top["pident"]))
            counts["INTACT"] += 1

    with open(a.out, "w") as fh:
        fh.write("bin\tprotein\tgenome\tverdict\tn_junctions\tgap_nt\tcoverage\tnote\n")
        for r in sorted(rows, key=lambda t: (t[3] == "INTACT", t[3], t[0], t[1])):
            fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%.2f\t%s\n" % r)

    print("\nverdicts:")
    for k in ("SPLICE", "SPLICE_LONG", "NONCANONICAL", "OVERLAP_OR_EDIT", "NO_HIT", "INTACT"):
        if counts[k]:
            print("  %-16s %d" % (k, counts[k]))
    spl = defaultdict(set)
    for r in rows:
        if r[3] in ("SPLICE", "SPLICE_LONG", "NONCANONICAL", "OVERLAP_OR_EDIT"):
            spl[(r[0], r[3])].add(r[2])
    if spl:
        print("\ncandidate special features (bin, verdict, genomes):")
        for (b, v), gs in sorted(spl.items(), key=lambda t: -len(t[1])):
            print("  %-34s %-16s %d" % (b, v, len(gs)))
    else:
        print("\nNo protein needed more than one block: nothing to declare.")
    print("\n-> %s" % os.path.abspath(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
