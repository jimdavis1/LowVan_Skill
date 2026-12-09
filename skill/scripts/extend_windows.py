#!/usr/bin/env python3
"""Extend LITERATURE junctions to divergent genomes by aligning the SITES.

extend_anchor.py needs one blastn HSP spanning the whole gene region, which a
genome at 70-75% nucleotide identity rarely gives. Here each site is carried
separately -- the curator's method (splice-junctions-from-literature): align the
splice donor and acceptor regions of the literature anchor to the genome,
pairwise, and accept a site only where its context is conserved.

For each anchor, windows of +-W nt around the start codon, every donor (last
exon nt) and every acceptor (first exon nt) are blastn'd (word 7) against every
target genome doubled (circular), both strands, in ONE call. Per genome the
sites must:
  * all map on one strand, in gene order, within one genome length,
  * fall inside their window's alignment (not in a gap), with window identity
    >= --min-wid,
  * read ATG at the start and the anchor's own dinucleotides at every junction;
then the product (start..donor1 + acceptor1..donor2 + ... + acceptorN..own stop)
must start with M, stop in its last exon, be within --len-tol of the anchor and
>= --min-id identical to it over >= 80% of it.
Several anchors may reach one genome; the one whose windows align best wins.
Output is the caller's reference format, one SD/SA pair per junction.
"""
import argparse, collections, os, re, subprocess, tempfile
B = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = {a + b + c: AA[i] for i, (a, b, c) in enumerate((x, y, z) for x in B for y in B for z in B)}
tr = lambda s: "".join(COD.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
rc = lambda s: s[::-1].translate(str.maketrans("ACGTNRYKMSWBDHV", "TGCANYRMKSWVHDB"))
rd = lambda f: "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()

ap = argparse.ArgumentParser()
ap.add_argument("--anchors", required=True, help="tsv: label acc coords (one per line)")
ap.add_argument("--raw", required=True); ap.add_argument("--contigs", required=True)
ap.add_argument("--ids", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--W", type=int, default=60); ap.add_argument("--min-wid", type=float, default=70.0)
ap.add_argument("--len-tol", type=float, default=0.20); ap.add_argument("--min-id", type=float, default=40.0)
ap.add_argument("--report")
#  --intron-n: accept ambiguity codes INSIDE introns. An intron that spans the
#  fused terminal repeats (EBV LMP2A, 627 of 1,457 genomes) is routinely
#  N-padded in the deposit; the protein does not depend on it. Exons and the
#  splice-site windows must still be clean. Off by default: no existing
#  reference set changes.
ap.add_argument("--intron-n", action="store_true")
a = ap.parse_args()
tmp = tempfile.mkdtemp(prefix="extwin.")

anchors = []
for l in open(a.anchors):
    if not l.strip() or l.startswith("#"): continue
    lab, acc, coords = l.rstrip("\n").split("\t")[:3]
    G = rd(os.path.join(a.raw, acc + ".fna")); L = len(G)
    iv = [tuple(map(int, x.split(".."))) for x in re.findall(r"\d+\.\.\d+", coords)]
    if coords.startswith("complement"):
        S = rc(G); ex = [(L - e, L - s + 1) for s, e in sorted(iv, key=lambda t: -t[1])]
    else:
        S = G; ex = [(s - 1, e) for s, e in sorted(iv)]
    prot = tr("".join(S[s:e] for s, e in ex)).rstrip("*")
    sites = [("start", ex[0][0])]
    for k in range(len(ex) - 1):
        sites.append((f"d{k}", ex[k][1] - 1)); sites.append((f"a{k}", ex[k + 1][0]))
    dn = [(S[ex[k][1]:ex[k][1] + 2], S[ex[k + 1][0] - 2:ex[k + 1][0]]) for k in range(len(ex) - 1)]
    anchors.append(dict(lab=lab, S=S, sites=sites, prot=prot, dn=dn, nj=len(ex) - 1))

ids = [l.split()[0] for l in open(a.ids) if l.strip()]
TT = {}
dbf = f"{tmp}/db.fna"
with open(dbf, "w") as o:
    for g in ids:
        f = os.path.join(a.contigs, g + ".fna")
        if not os.path.exists(f): continue
        T = rd(f)
        if len(T) < 4000: continue
        TT[g] = T; o.write(f">{g}\n{T}{T}\n")
subprocess.run(["makeblastdb", "-in", dbf, "-dbtype", "nucl", "-out", dbf], capture_output=True)

best = {}   # genome -> (score, anchor label, region, header, prot)
why = collections.defaultdict(collections.Counter)
for an in anchors:
    qf = f"{tmp}/q.fna"
    with open(qf, "w") as o:
        for nm, p in an["sites"]:
            o.write(f">{nm}\n{an['S'][max(0, p - a.W):p + a.W + 1]}\n")
    r = subprocess.run(["blastn", "-query", qf, "-db", dbf, "-word_size", "7", "-evalue", "10",
                        "-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2",
                        "-dust", "no", "-soft_masking", "false", "-max_target_seqs", str(len(TT) + 10),
                        "-max_hsps", "4", "-outfmt", "6 qseqid sseqid pident qstart qend sstart send qseq sseq bitscore"],
                       capture_output=True, text=True)
    hits = collections.defaultdict(lambda: collections.defaultdict(list))
    for x in r.stdout.strip().split("\n"):
        if not x: continue
        q, sid, pi, qs, qe, ss, se, qa, sa, bit = x.split("\t")
        hits[sid][q].append((float(pi), int(qs), int(qe), int(ss), int(se), qa, sa, float(bit)))
    for g, T in TT.items():
        L = len(T); h = hits.get(g, {})
        if any(nm not in h for nm, _ in an["sites"]):
            why[an["lab"]]["a site window did not align"] += 1; continue
        # map each site: site position in window = p - max(0,p-W); find in alignment
        done = False
        for strand in ("+", "-"):
            D = T + T if strand == "+" else rc(T + T)
            pos = {}; sc = 0
            ok = True
            for nm, p in an["sites"]:
                woff = p - max(0, p - a.W)                     # 0-based offset of the site in its window
                cand = []
                for pi, qs, qe, ss, se, qa, sa, bit in h[nm]:
                    if pi < a.min_wid: continue
                    plus = se > ss
                    if (strand == "+") != plus: continue
                    qp = qs - 1; sp = (ss - 1) if plus else (2 * L - ss)
                    for xq, xs in zip(qa, sa):
                        if xq != "-" and xs != "-" and qp == woff:
                            cand.append((bit, sp)); break
                        if xq != "-": qp += 1
                        if xs != "-": sp += 1
                if not cand: ok = False; break
                bit, sp = max(cand)
                pos[nm] = sp; sc += bit
            if not ok: continue
            order = [pos[nm] for nm, _ in an["sites"]]
            # unwrap onto one genome copy: allow sites to run past L (gene crossing the origin)
            base = order[0]
            order = [o if o >= base else o + L for o in order]
            if any(order[i] >= order[i + 1] for i in range(len(order) - 1)) or order[-1] - base > L:
                why[an["lab"]]["sites out of gene order"] += 1; continue
            if base + L > len(D): base -= L; order = [o - L for o in order]
            st = order[0]
            if D[st:st + 3] != "ATG": why[an["lab"]]["no ATG at the start site"] += 1; continue
            dd = order[1::2]; aa_ = order[2::2]
            if any((D[dd[k] + 1:dd[k] + 3], D[aa_[k] - 2:aa_[k]]) != an["dn"][k] for k in range(an["nj"])):
                why[an["lab"]]["junction dinucleotides differ from the anchor"] += 1; continue
            exs = [(st, dd[0] + 1)] + [(aa_[k], dd[k + 1] + 1) for k in range(an["nj"] - 1)]
            head = "".join(D[s:e] for s, e in exs)
            last = aa_[-1]
            p = tr(head + D[last:last + 3 * (len(an["prot"]) + 300)]); k = p.find("*")
            if k < 0 or 3 * k < len(head): why[an["lab"]]["stop before the last exon / none"] += 1; continue
            prot = p[:k]
            if not (1 - a.len_tol) * len(an["prot"]) <= len(prot) <= (1 + a.len_tol) * len(an["prot"]):
                why[an["lab"]]["length out of range"] += 1; continue
            region = D[st:last + 3 * (k + 1) - len(head)]
            if a.intron_n:
                cod = [(s_ - st, e_ - st) for s_, e_ in exs] + [(last - st, last - st + 3 * (k + 1) - len(head))]
                sites = [(dd[j] - st - 2, dd[j] - st + 9) for j in range(an["nj"])] + \
                        [(aa_[j] - st - 13, aa_[j] - st + 2) for j in range(an["nj"])]
                if any(re.search(r"[^ACGT]", region[max(0, x):y]) for x, y in cod + sites):
                    why[an["lab"]]["ambiguous base in an exon or site window"] += 1; continue
            elif re.search(r"[^ACGT]", region): why[an["lab"]]["ambiguous base"] += 1; continue
            hdr = " ".join(f"SD:{max(1, dd[j] - st + 1 - 2)}-{dd[j] - st + 1 + 8};{dd[j] - st + 1} "
                           f"SA:{aa_[j] - st + 1 - 12}-{aa_[j] - st + 1 + 1};{aa_[j] - st + 1}" for j in range(an["nj"]))
            if g not in best or sc > best[g][0]:
                best[g] = (sc, an["lab"], region, hdr, prot)
            done = True; break
# homology to the chosen anchor, one blastp per anchor
out = {}; rep = {}
byan = collections.defaultdict(list)
for g, (sc, lab, region, hdr, prot) in best.items(): byan[lab].append(g)
for an in anchors:
    gs = byan.get(an["lab"], [])
    if not gs: continue
    qf = f"{tmp}/c.faa"; open(qf, "w").write("".join(f">{g}\n{best[g][4]}\n" for g in gs))
    pf = f"{tmp}/an.faa"; open(pf, "w").write(f">a\n{an['prot']}\n")
    r = subprocess.run(["blastp", "-query", qf, "-subject", pf, "-outfmt", "6 qseqid pident length", "-max_hsps", "1"],
                       capture_output=True, text=True)
    got = {}
    for x in r.stdout.strip().split("\n"):
        if x:
            q, pi, ln = x.split("\t")
            got.setdefault(q, (float(pi), int(ln)))
    for g in gs:
        pi, ln = got.get(g, (0, 0))
        if pi >= a.min_id and ln >= 0.8 * len(an["prot"]):
            out[g] = best[g]; rep[g] = f"ok {an['lab']} {len(best[g][4])} aa win {best[g][0]:.0f}"
        else:
            why[an["lab"]]["product not homologous enough"] += 1; rep[g] = f"homology {pi} {ln}"
seen = set()
with open(a.out, "w") as o:
    for g, (sc, lab, region, hdr, prot) in out.items():
        if region in seen: continue
        seen.add(region); o.write(f">{g} {hdr}\n{region}\n")
print(f"  windows: {len(seen)} references from {len(out)} of {len(TT)} genomes -> {a.out}")
for lab, c in why.items(): print(f"    {lab}: " + ", ".join(f"{k} {v}" for k, v in c.most_common()))
if a.report:
    open(a.report, "w").write("".join(f"{g}\t{rep.get(g, 'no anchor reached')}\n" for g in TT))
