#!/usr/bin/env python3
"""Choose the genome a module's map should be drawn from.

The driver used to take `ls TblFinal/*.feature.tbl | head -1` -- the first
genome in alphabetical order, with nothing asked about it. Across eight
Solemoviridae modules that picked:

    SugarcaneYellowLeafVirus     3 features, 33.8% of the genome covered,
                                 every one of them called by the Citrus module
    CucurbitAphidBorneYellowsVirus  2 features, 34.1%, same
    CitrusVeinEnationVirus       3 features, 49.3%

A genome that routes to a sibling module is a perfectly good annotation --
the sibling holds homologous profiles -- but it is a terrible exemplar,
because the map then shows the sibling's calls and names them with the
sibling's module name. And a genome that happens to be a partial deposit
draws a figure with a third of the molecule empty, which reads as "this
module does not annotate two thirds of its genomes".

So: require every call on the genome to come from this module, then maximise
the fraction of the molecule the features cover, and break ties on feature
count. Print the winner, or exit 1 if the module has no clean genome.

    python3 pick_map_exemplar.py --workdir <work>/<Module> --module <Module>
"""
import argparse
import glob
import os
import sys

#  Columns (0-based), as gen_genome_map.py documents them.
C_CONTIG, C_BEGIN, C_END, C_MODULE, C_PSSM, C_FUNC = 2, 7, 8, 11, 16, 17


def genome_length(fna):
    n = 0
    with open(fna) as fh:
        for line in fh:
            if not line.startswith(">"):
                n += len(line.strip())
    return n


def rows(tbl):
    out = []
    with open(tbl) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 18 or not p[C_BEGIN] or not p[C_END]:
                continue
            out.append(p)
    return out


def covered(rs):
    """Bases covered by the union of the features, so overlap is not counted
    twice -- these genomes are full of nested and frameshifted pairs, and
    summing lengths would report well over 100% and hide a real gap."""
    iv = sorted((min(int(p[C_BEGIN]), int(p[C_END])),
                 max(int(p[C_BEGIN]), int(p[C_END]))) for p in rs)
    merged = []
    for s, e in iv:
        if merged and s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return sum(e - s + 1 for s, e in merged)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--module", required=True)
    ap.add_argument("--tbl-dir", default="TblFinal")
    ap.add_argument("--contig-dir", default="Contigs")
    ap.add_argument("--min-cover", type=float, default=90.0,
                    help="coverage floor (%%) a candidate must clear before "
                         "feature count decides; default 90")
    ap.add_argument("--report", action="store_true",
                    help="list every candidate, best first")
    a = ap.parse_args()

    cands = []
    pat = os.path.join(a.workdir, a.tbl_dir, "*.feature.tbl")
    for tbl in sorted(glob.glob(pat)):
        name = os.path.basename(tbl)[:-len(".feature.tbl")]
        fna = os.path.join(a.workdir, a.contig_dir, name + ".fna")
        if not os.path.exists(fna):
            continue
        rs = rows(tbl)
        if not rs:
            continue
        foreign = sorted({p[C_MODULE] for p in rs if p[C_MODULE] != a.module})
        #  A transcript_edit feature whose edit did not take is emitted as
        #  "Uncorrected <X> encoding region" -- the genomic span, not the
        #  protein. It is a legitimate annotation of a genome whose slippery
        #  site the caller could not use, but as an exemplar it draws the one
        #  gene the module exists to express as a region with no product.
        uncorrected = sorted({p[C_FUNC] for p in rs
                              if "uncorrected" in p[C_FUNC].lower()})
        L = genome_length(fna)
        if not L:
            continue
        pct = 100.0 * covered(rs) / L
        cands.append(dict(name=name, n=len(rs), pct=pct, L=L, foreign=foreign,
                          uncorrected=uncorrected))

    clean = [c for c in cands if not c["foreign"] and not c["uncorrected"]]
    #  Coverage is a floor, not the ranking. Ranking on coverage alone picked
    #  a 4-feature Cymbidium genome at 97.3% over a 5-feature one at 96.2%,
    #  and the point of the figure is the gene repertoire: a sobemovirus has
    #  P1, the P2a polyprotein, the P2ab frameshift fusion, CP and MP, so the
    #  5-feature genome is the honest picture and the 4-feature one is a gene
    #  short. Above the floor, prefer the fuller repertoire.
    floor = [c for c in clean if c["pct"] >= a.min_cover]
    (floor or clean).sort(key=lambda c: (-c["n"], -c["pct"], c["name"]))
    clean = floor or sorted(clean, key=lambda c: (-c["pct"], -c["n"], c["name"]))

    if a.report:
        for c in (clean or cands)[:12]:
            print("%-14s %5d nt  %2d feat  %5.1f%%  %s"
                  % (c["name"], c["L"], c["n"], c["pct"],
                     ",".join(c["foreign"]) or ("UNCORRECTED" if c["uncorrected"] else "own module")))
    if not clean:
        print("no genome in %s is annotated entirely by %s with every transcript "
              "edit applied (%d candidates)"
              % (a.workdir, a.module, len(cands)), file=sys.stderr)
        raise SystemExit(1)
    if not a.report:
        print(clean[0]["name"])


if __name__ == "__main__":
    main()
