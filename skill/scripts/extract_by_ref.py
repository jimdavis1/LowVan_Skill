#!/usr/bin/env python3
"""Extract a protein from genome contigs by homology to reference proteins.

For a product the databases barely hold. Written for the Nodaviridae build
(B1, B2) and promoted to the kit on 4 Dec 2026 with --circular, because it
was sitting in a scratch tree where the next build could not find it.

BEFORE REACHING FOR THIS, MEASURE WHETHER THERE IS ANYTHING TO EXTRACT.
audit_feature_presence.py answers that: tblastn homology is not a protein, and
a collection built from genomes that do not encode the gene is worse than a
small honest one. Betatorquevirus UNC has homology in 304 of 406 genomes and a
Met-started ORF in 33 -- extraction there would have manufactured a collection
out of stop-interrupted DNA.

Used for products BV-BRC rarely deposits (nodavirus B1, B2): tblastn the
reference protein(s) against each contig, take the best HSP, then place the
product's termini on the GENOME's own codons rather than on the alignment:

  start  the Met codon at the position aligned to reference residue 1, or the
         nearest Met within --met-slack codons of it, staying inside the
         stop-free stretch (B1 begins at an internal Met of protein A, so we
         never walk to the ORF start -- that would be A itself).
  end    the first in-frame stop downstream of the HSP.

A product is rejected (and logged) if: the aligned start cannot be placed on a
Met; the translation contains X; the HSP covers < --min-qcov of the reference;
the length falls outside --min/--max.

Output FASTA headers carry the provenance:
  >fig|<gid>.extracted.<n>|<genome_name>|<start>-<end> extracted by tblastn to <ref>
"""
import argparse, os, subprocess, sys, csv, tempfile

CODON = {}
b = "TCAG"
aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for x in b:
    for y in b:
        for z in b:
            CODON[x + y + z] = aa[i]; i += 1

def rc(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))

def tr(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))

def read_fa(p):
    out = []; h = None; sq = []
    for l in open(p):
        l = l.rstrip("\n")
        if l.startswith(">"):
            if h is not None: out.append((h, "".join(sq)))
            h = l[1:]; sq = []
        else: sq.append(l.strip())
    if h is not None: out.append((h, "".join(sq)))
    return out

ap = argparse.ArgumentParser()
ap.add_argument("--ref", required=True, help="reference protein FASTA")
ap.add_argument("--contigs", required=True)
ap.add_argument("--ids", required=True, help="genome ids, one per line (col 1)")
ap.add_argument("--names", default=None, help="tsv genome_id\\tgenome_name")
ap.add_argument("--out", required=True)
ap.add_argument("--log", required=True)
ap.add_argument("--min", type=int, required=True)
ap.add_argument("--max", type=int, required=True)
ap.add_argument("--min-qcov", type=float, default=0.6)
ap.add_argument("--met-slack", type=int, default=6)
ap.add_argument("--start-mode", choices=("met", "aligned"), default="met",
                help="met: place the start on a Met near the aligned position. "
                     "aligned: take the aligned position itself, for a product "
                     "whose start codon is NOT AUG (Caenorhabditis nodavirus "
                     "capsid, PMID 24503084). 'aligned' trusts the reference's "
                     "own N-terminus, so use it only with a reference whose "
                     "start is literature-verified.")
ap.add_argument("--start-residue", default=None,
                help="with --start-mode aligned, require this residue (e.g. N) "
                     "at the placed start, else reject")
ap.add_argument("--evalue", default="1e-5")
ap.add_argument("--tag", default="extracted")
ap.add_argument("--circular", action="store_true",
                help="the contigs are circular replicons: double each one "
                     "before searching and translating, and report coordinates "
                     "on the ORIGINAL length. Without this a CDS that crosses "
                     "the origin is either missed or logged as no_stop, which "
                     "reads as a defective genome and is a defective search. "
                     "Anelloviridae needs it; Nodaviridae, where this script "
                     "was written, does not.")
ap.add_argument("--threads", default="1")
a = ap.parse_args()

names = {}
if a.names:
    for l in open(a.names):
        p = l.rstrip("\n").split("\t"); names[p[0]] = p[1] if len(p) > 1 else ""
refs = dict(read_fa(a.ref))
reflen = {h.split()[0]: len(s) for h, s in refs.items()}
out = open(a.out, "w"); log = open(a.log, "w")
log.write("genome\tcontig\tstatus\tref\tqcov\tlen\tdetail\n")
n_ok = 0
for gid in [l.split()[0] for l in open(a.ids) if l.strip()]:
    fna = os.path.join(a.contigs, gid + ".fna")
    if not os.path.exists(fna):
        log.write("%s\t-\tno_contig\t\t\t\t\n" % gid); continue
    ctg = {h.split()[0]: s.upper() for h, s in read_fa(fna)}
    truelen = {k: len(v) for k, v in ctg.items()}
    subject = fna
    if a.circular:
        #  Double the replicon, exactly as the annotator does, so a CDS that
        #  crosses the origin is a contiguous ORF to tblastn and to the walk
        #  below. Coordinates are folded back onto the true length at output.
        ctg = {k: v + v for k, v in ctg.items()}
        subject = os.path.join(tempfile.gettempdir(),
                               "extract_by_ref.%d.fna" % os.getpid())
        with open(subject, "w") as fh:
            for k, v in ctg.items():
                fh.write(">%s\n%s\n" % (k, v))
    r = subprocess.run(["tblastn", "-query", a.ref, "-subject", subject, "-evalue", a.evalue,
                        "-outfmt", "6 qseqid sseqid qstart qend qlen sstart send bitscore",
                        "-seg", "no", "-num_threads", a.threads],
                       capture_output=True, text=True)
    hits = [l.split("\t") for l in r.stdout.strip().split("\n") if l]
    if not hits:
        log.write("%s\t-\tno_hit\t\t\t\t\n" % gid); continue
    hits.sort(key=lambda x: -float(x[7]))
    q, sid, qs, qe, ql, ss, se, bit = hits[0]
    qs, qe, ql, ss, se = int(qs), int(qe), int(ql), int(ss), int(se)
    qcov = (qe - qs + 1) / ql
    if qcov < a.min_qcov:
        log.write("%s\t%s\tlow_qcov\t%s\t%.2f\t\t\n" % (gid, sid, q, qcov)); continue
    s = ctg[sid]; L = len(s)
    if ss <= se:
        strand = "+"; seq = s; p0 = ss - 1
    else:
        strand = "-"; seq = rc(s); p0 = L - ss
    # p0 = 0-based nt position (in 'seq' orientation) of the codon aligned to ref residue qs
    start_guess = p0 - 3 * (qs - 1)
    frame = p0 % 3
    # stop-free stretch containing p0
    lo = p0
    while lo - 3 >= 0 and tr(seq[lo - 3:lo]) != "*": lo -= 3
    if a.start_mode == "aligned":
        c = start_guess
        if c < 0 or c + 3 > len(seq):
            log.write("%s\t%s\toff_contig\t%s\t%.2f\t\t\n" % (gid, sid, q, qcov)); continue
        if c < lo:
            log.write("%s\t%s\tstart_before_stop\t%s\t%.2f\t\t aligned start is "
                      "upstream of an in-frame stop\n" % (gid, sid, q, qcov)); continue
        r0 = tr(seq[c:c + 3])
        if a.start_residue and r0 != a.start_residue:
            log.write("%s\t%s\twrong_start_residue\t%s\t%.2f\t\t got %s, want %s\n"
                      % (gid, sid, q, qcov, r0, a.start_residue)); continue
        best = (c, 0)
    best = best if a.start_mode == "aligned" else None
    for k in ([] if a.start_mode == "aligned" else
              range(-a.met_slack, a.met_slack + 1)):
        c = start_guess + 3 * k
        if c < lo or c < 0 or c + 3 > len(seq): continue
        if seq[c:c + 3] == "ATG":
            if best is None or abs(k) < abs(best[1]): best = (c, k)
    if best is None:
        log.write("%s\t%s\tno_met\t%s\t%.2f\t\t aligned start codon %s\n" % (
            gid, sid, q, qcov, seq[max(0, start_guess):start_guess + 3])); continue
    c = best[0]
    e = c
    while e + 3 <= len(seq) and tr(seq[e:e + 3]) != "*": e += 3
    if e + 3 > len(seq):
        log.write("%s\t%s\tno_stop\t%s\t%.2f\t\t runs off contig\n" % (gid, sid, q, qcov)); continue
    prot = tr(seq[c:e])
    if "X" in prot:
        log.write("%s\t%s\tambiguous\t%s\t%.2f\t%d\t\n" % (gid, sid, q, qcov, len(prot))); continue
    if not (a.min <= len(prot) <= a.max):
        log.write("%s\t%s\tlength\t%s\t%.2f\t%d\t\n" % (gid, sid, q, qcov, len(prot))); continue
    if strand == "+": cs, ce = c + 1, e + 3
    else: cs, ce = L - c, L - e - 2
    if a.circular:
        #  fold back onto the replicon's own length; the doubling was a
        #  search convenience and must not reach the output
        tl = truelen[sid]
        cs = (cs - 1) % tl + 1
        ce = (ce - 1) % tl + 1
    n_ok += 1
    out.write(">fig|%s.%s.%d|%s|%s:%d-%d extracted by tblastn to %s (met offset %+d)\n%s\n" % (
        gid, a.tag, n_ok, names.get(gid, "").replace(" ", "_"), sid, cs, ce, q, best[1], prot))
    log.write("%s\t%s\tok\t%s\t%.2f\t%d\tmet offset %+d\n" % (gid, sid, q, qcov, len(prot), best[1]))
sys.stderr.write("extracted %d\n" % n_ok)
