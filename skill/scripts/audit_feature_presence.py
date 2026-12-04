#!/usr/bin/env python3
"""Is a low call rate a profile problem or a biology fact?

The question this answers, and the reason it exists: **tblastn finding a
feature's sequence in a genome does not mean the genome can encode that
protein.** Measured on Betatorquevirus UNC, 4 Dec 2026 -- 304 of 406 genomes
carry homology at 1e-5, and only 33 of 406 hold a Met-started ORF reaching the
feature's own minimum length. The median stop-free stretch in the HSP's frame
is 41 codons, for a 105 aa protein. The homology is real; the protein is not
there. A homology count quoted as evidence that a feature is "present but
uncalled" is the mistake this script prevents, and it was made in this project
before it was caught.

Two measurements, both per genome, both cheap:

1. THE 2x2. Is there an ORF where the homology is, and did the module call the
   feature there? The four cells are four different problems and a total hides
   which one you have:

       ORF present, called         working
       ORF present, NOT called     headroom -- a profile problem, worth fixing
       no ORF, called              a call the genome cannot encode
       no ORF, not called          correctly silent

   "Headroom" is the only cell that a bigger or better-trained collection
   improves. If it is small, rebuilding the collection cannot raise the call
   rate, whatever the homology count says.

2. THE N-TERMINUS of every call that does not begin with Met. `upstream_ext`
   extends a hit to the upstream stop codon and `scan_to_met_start` then looks
   for an initiator; where it finds none the extension is KEPT, so the protein
   begins right after a stop, at no initiator at all. Two causes, told apart by
   LENGTH against the feature's own Met-started calls:

       untrimmed length in the distribution  the product is full-length and its
                                             initiator is absent or unreadable
       trimmed length in the distribution    the call is over-extended at the
                                             N-terminus; the real start is the
                                             first internal Met

   Measured in Anelloviridae: Alphatorquevirus ORF1's 54 non-Met calls are the
   first kind (49 of 54 the right length untrimmed, trimming costs ~100
   residues), while Alphatorquevirus ORF2's 27 and Gammatorquevirus ORF2's 13
   are the second (7 of 27 and 0 of 13 right untrimmed; 17 of 23 and 5 of 11
   right trimmed). The same symptom, opposite repairs -- which is why this
   prints the length evidence instead of a verdict.

   The start codon is printed too. A near-cognate initiator (CTG/TTG/GTG/ACG)
   is a documented way for a real CDS to begin; an arbitrary codon is not.
   None of ORF1's 54 was near-cognate.

    python3 audit_feature_presence.py --module Betatorquevirus --feature UNC \\
            --collection mod/Betatorquevirus/collections/Betatorquevirus/UNC.fasta \\
            --contigs repwork/Betatorquevirus/Contigs \\
            --ids splice/audit/Betatorquevirus.exemplars.txt \\
            --anno splice/audit/anno/Betatorquevirus --min-len 75 --circular
"""
import argparse, collections, glob, json, os, subprocess, sys, tempfile

B = 'TCAG'
AAs = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
TAB = {a + b + c: AAs[i] for i, (a, b, c) in enumerate(
    (x, y, z) for x in B for y in B for z in B)}
NEAR = {"CTG", "TTG", "GTG", "ACG"}


def tr(s):
    return "".join(TAB.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def key_of(x):
    for fam in x.get("family_assignments", []):
        n = fam[1]
        return n.split(".")[1] if "." in n else None
    return None


def pct(v, f):
    v = sorted(v)
    return v[int(f * (len(v) - 1))] if v else 0


def orf_here(seq, hs, he, want):
    """Longest M..stop ORF in the HSP's frame overlapping the HSP by >= half.

    Anchored on the HSP rather than on the longest ORF in the frame, so a
    neighbouring gene in the same frame cannot answer for this one.
    """
    lo = hs
    while lo - 3 >= 0 and tr(seq[lo - 3:lo]) != "*":
        lo -= 3
    hi = hs
    while hi + 3 <= len(seq) and tr(seq[hi:hi + 3]) != "*":
        hi += 3
    best = 0
    c = lo
    while c < hi:
        if seq[c:c + 3] == "ATG" and min(he, hi) - max(hs, c) >= 0.5 * (he - hs):
            best = max(best, (hi - c) // 3)
        c += 3
    return best, (hi - lo) // 3


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--module", required=True)
    p.add_argument("--feature", required=True)
    p.add_argument("--collection", required=True,
                   help="the feature's own protein collection, used as the "
                        "tblastn query. Its sequences are what the profiles "
                        "were built from, so this measures the same homology "
                        "the module had available.")
    p.add_argument("--contigs", required=True)
    p.add_argument("--ids", required=True, help="genome ids, one per line")
    p.add_argument("--anno", required=True, help="dir of annotated GTOs")
    p.add_argument("--min-len", type=int, required=True,
                   help="the feature's declared min_len: an ORF shorter than "
                        "this is not this protein")
    p.add_argument("--circular", action="store_true",
                   help="double each replicon before searching, as the "
                        "annotator does, so a CDS crossing the origin is "
                        "contiguous")
    p.add_argument("--evalue", default="1e-5")
    p.add_argument("--out", default=None, help="write the per-genome table here")
    a = p.parse_args()

    called, prot = set(), {}
    for f in glob.glob(os.path.join(a.anno, "*.gto")):
        g = json.load(open(f))
        for x in g.get("features", []):
            if key_of(x) == a.feature:
                called.add(g["id"])
                prot[g["id"]] = (x.get("protein_translation", "").rstrip("*"),
                                 x.get("location", [[None, 0, "+"]])[0])

    gids = [l.split()[0] for l in open(a.ids) if l.strip()]
    cells = collections.Counter()
    rows, orflen = [], {}
    tmp = os.path.join(tempfile.gettempdir(), "afp.%d.fna" % os.getpid())
    for gid in gids:
        fna = os.path.join(a.contigs, gid + ".fna")
        if not os.path.exists(fna):
            continue
        g = "".join(l.strip() for l in open(fna) if not l.startswith(">")).upper()
        gg = g + g if a.circular else g
        open(tmp, "w").write(">g\n%s\n" % gg)
        r = subprocess.run(["tblastn", "-query", a.collection, "-subject", tmp,
                            "-evalue", a.evalue, "-seg", "no", "-outfmt",
                            "6 qstart qend sstart send bitscore"],
                           capture_output=True, text=True)
        h = [l.split("\t") for l in r.stdout.strip().split("\n") if l]
        best = 0
        if h:
            h.sort(key=lambda x: -float(x[4]))
            ss, se = int(h[0][2]), int(h[0][3])
            if ss <= se:
                seq, hs, he = gg, ss - 1, se
            else:
                seq, hs, he = rc(gg), len(gg) - ss, len(gg) - se + 1
            best, _stretch = orf_here(seq, hs, he, a.min_len)
        orf = best >= a.min_len
        if orf:
            orflen[gid] = best
        cells[(orf, gid in called)] += 1
        rows.append((gid, 1 if h else 0, best, 1 if gid in called else 0))

    n = len(rows)
    print("%s %s: %d genomes" % (a.module, a.feature, n))
    print("  homology (tblastn %s):            %4d" % (a.evalue, sum(r[1] for r in rows)))
    print("  ORF present, called               %4d   working" % cells[(True, True)])
    print("  ORF present, NOT called           %4d   headroom: a profile problem"
          % cells[(True, False)])
    print("  no ORF, called                    %4d   a call the genome cannot encode"
          % cells[(False, True)])
    print("  no ORF, not called                %4d   correctly silent" % cells[(False, False)])
    if orflen:
        v = list(orflen.values())
        print("  ORF length: p10 %d med %d p90 %d"
              % (pct(v, .1), pct(v, .5), pct(v, .9)))

    #  --- the N-terminus of every call ---
    met = [(k, v[0]) for k, v in prot.items() if v[0].startswith("M")]
    bad = [(k, v[0], v[1]) for k, v in prot.items() if not v[0].startswith("M")]
    print("\n  calls beginning at Met: %d of %d" % (len(met), len(prot)))
    if not bad:
        print("  no non-Met calls.")
    else:
        ml = [len(s) for _, s in met]
        lo, hi = pct(ml, .05), pct(ml, .95)
        print("  Met calls' own length window (p5-p95): %d-%d" % (lo, hi))
        unt = sum(1 for _, s, _ in bad if lo <= len(s) <= hi)
        trimmed, nom = [], 0
        for _, s, _ in bad:
            i = s.find("M")
            if i < 0:
                nom += 1
            else:
                trimmed.append(len(s) - i)
        tin = sum(1 for v in trimmed if lo <= v <= hi)
        print("  non-Met calls: %d" % len(bad))
        print("     UNTRIMMED length inside that window: %d of %d%s"
              % (unt, len(bad), "   <- full-length; the initiator is absent"
                 if unt > len(bad) / 2 else ""))
        print("     TRIMMED to the first internal Met:   %d of %d%s"
              % (tin, len(trimmed), "   <- over-extended at the N-terminus"
                 if tin > len(trimmed) / 2 else ""))
        if nom:
            print("     no Met anywhere in the called protein: %d" % nom)
        cod = collections.Counter()
        for gid, s, loc in bad:
            fna = os.path.join(a.contigs, gid + ".fna")
            if not os.path.exists(fna):
                continue
            gseq = "".join(l.strip() for l in open(fna) if not l.startswith(">")).upper()
            gg = gseq + gseq
            st, strand = int(loc[1]), loc[2]
            cod[gg[st - 1:st + 2] if strand == "+" else rc(gg[st - 3:st])] += 1
        print("     start codons: %s" % ", ".join(
            "%s x%d%s" % (k, v, "*" if k in NEAR else "") for k, v in cod.most_common(8)))
        print("     near-cognate (* = CTG/TTG/GTG/ACG): %d of %d"
              % (sum(v for k, v in cod.items() if k in NEAR), sum(cod.values())))

    if a.out:
        with open(a.out, "w") as fh:
            fh.write("genome\thomology\torf_len\tcalled\n")
            for r in rows:
                fh.write("%s\t%d\t%d\t%d\n" % r)
        print("\n  wrote %s" % a.out)


main()
