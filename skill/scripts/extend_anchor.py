#!/usr/bin/env python3
"""Extend a LITERATURE splice anchor (any number of introns) to related genomes.

The anchor is a product whose exon coordinates a paper established, on the
accession that paper's sequence sits on (lit/refs/lit_ref_coords.tsv). For each
target genome:

  1. blastn the anchor's GENOMIC gene region (initiator ATG to stop, introns
     included) against the target genome doubled (circular), both strands;
  2. map the start, every donor's last nt, every acceptor's first nt and the
     stop THROUGH THAT ALIGNMENT (a position that falls in a gap is refused);
  3. require the anchor's own dinucleotides at every donor (GT/GC) and
     acceptor (AG) -- the junction is the paper's, carried by homology;
  4. cut the target's exons, translate, and keep the product only if it starts
     at ATG, its first stop lies in the LAST exon, its length is within
     --len-tol of the anchor's, and it is >= --min-id identical to the anchor
     product over >= 90% of it (blastp);
  5. write the target's genomic gene region from the ATG through its own stop,
     with one SD/SA pair per junction in the caller's header format.

Every drop is counted by reason; the drops are the evidence the extension is
conservative. Identical references are written once.

    extend_anchor.py --anchor-acc J02400 --anchor-coords 'complement(join(3665..3679,4425..4571,4918..5163))'
        --raw lit/refs/raw --contigs Contigs --ids ids.txt --out X.fasta --name T17K
"""
import argparse, collections, os, re, subprocess, sys, tempfile

B = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = {a + b + c: AA[i] for i, (a, b, c) in enumerate((x, y, z) for x in B for y in B for z in B)}
def tr(s): return "".join(COD.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
def rc(s): return s[::-1].translate(str.maketrans("ACGTNRYKMSWBDHV", "TGCANYRMKSWVHDB"))
def rd(f): return "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()

ap = argparse.ArgumentParser()
ap.add_argument("--anchor-acc", required=True); ap.add_argument("--anchor-coords", required=True)
ap.add_argument("--raw", required=True); ap.add_argument("--contigs", required=True)
ap.add_argument("--ids"); ap.add_argument("--out", required=True); ap.add_argument("--name", required=True)
ap.add_argument("--len-tol", type=float, default=0.10); ap.add_argument("--min-id", type=float, default=80.0)
ap.add_argument("--min-len", type=int, default=3000); ap.add_argument("--report")
ap.add_argument("--include-anchor", action="store_true",
                help="also write the anchor accession itself as a reference")
a = ap.parse_args()

# ---- anchor: exons in gene orientation --------------------------------------
c = a.anchor_coords.replace(" ", "")
comp = c.startswith("complement(")
iv = [tuple(map(int, x.split(".."))) for x in re.findall(r"\d+\.\.\d+", c)]
G = rd(os.path.join(a.raw, a.anchor_acc + ".fna")); L = len(G)
if comp:
    GG = rc(G)
    iv = sorted(iv, key=lambda t: -t[1])                       # 5'->3' on the minus strand
    ex = [(L - e, L - s + 1) for s, e in iv]                  # 0-based half-open on rc(G)
    S = GG
else:
    iv = sorted(iv); ex = [(s - 1, e) for s, e in iv]; S = G
g0, g1 = ex[0][0], ex[-1][1]
gene = S[g0:g1]
rel = [(s - g0, e - g0) for s, e in ex]                       # exon spans inside `gene`
aprot = tr("".join(gene[s:e] for s, e in rel)).rstrip("*")
assert gene[:3] == "ATG", "anchor does not start at ATG"
assert "*" not in aprot, "anchor product has an internal stop"
donors = [rel[k][1] - 1 for k in range(len(rel) - 1)]         # last nt of exon k (0-based in gene)
accs = [rel[k + 1][0] for k in range(len(rel) - 1)]           # first nt of exon k+1
dn = [(gene[d + 1:d + 3], gene[x - 2:x]) for d, x in zip(donors, accs)]
print(f"{a.name}: anchor {a.anchor_acc} {len(rel)} exon(s) {len(aprot)} aa, junction dinucleotides {dn}")

tmp = tempfile.mkdtemp(prefix="extanc.")
qf = os.path.join(tmp, "q.fna"); open(qf, "w").write(f">anchor\n{gene}\n")
pf = os.path.join(tmp, "p.faa"); open(pf, "w").write(f">anchor\n{aprot}\n")

ids = set(l.split()[0] for l in open(a.ids)) if a.ids else None
files = sorted(f for f in os.listdir(a.contigs) if f.endswith(".fna"))
stats = collections.Counter(); refs = {}; rep = []
#  ONE blastn for all targets: each genome doubled (circular) in a single
#  subject database. A process per genome cost ~0.5 s wall at high load.
TT = {}
dbf = os.path.join(tmp, "db.fna")
with open(dbf, "w") as o:
    for fn in files:
        gid = fn[:-4]
        if ids is not None and gid not in ids: continue
        T = rd(os.path.join(a.contigs, fn))
        if len(T) < a.min_len: stats["short contig"] += 1; continue
        TT[gid] = T; o.write(f">{gid}\n{T}{T}\n")
subprocess.run(["makeblastdb", "-in", dbf, "-dbtype", "nucl", "-out", dbf], capture_output=True)
r = subprocess.run(["blastn", "-query", qf, "-db", dbf, "-evalue", "1e-10", "-word_size", "11",
                    "-reward", "2", "-penalty", "-3", "-soft_masking", "false", "-dust", "no",
                    "-max_target_seqs", str(len(TT) + 10), "-max_hsps", "1",
                    "-outfmt", "6 sseqid qstart qend sstart send bitscore qseq sseq"],
                   capture_output=True, text=True)
best = {}
for x in r.stdout.strip().split("\n"):
    if not x: continue
    f = x.split("\t")
    if f[0] not in best or float(f[5]) > float(best[f[0]][5]): best[f[0]] = f
cand = []
for gid, T in TT.items():
    if gid not in best: stats["no blastn hit"] += 1; rep.append((gid, "no blastn hit")); continue
    _, qs, qe, ss, se, bit, qa, sa = best[gid]; qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
    plus = se > ss
    D = T + T if plus else rc(T + T)
    s0 = (ss - 1) if plus else (2 * len(T) - ss)
    qmap = {}; qp, sp = qs - 1, s0
    for x, y in zip(qa, sa):
        if x != "-" and y != "-": qmap[qp] = sp
        if x != "-": qp += 1
        if y != "-": sp += 1
    need = [0] + donors + accs + [len(gene) - 1]
    if any(p not in qmap for p in need):
        stats["junction or terminus outside the alignment / in a gap"] += 1
        rep.append((gid, "unmapped")); continue
    t0 = qmap[0]; td = [qmap[d] for d in donors]; ta = [qmap[x] for x in accs]
    if D[t0:t0 + 3] != "ATG": stats["no ATG at the mapped start"] += 1; rep.append((gid, "noATG")); continue
    bad = [k for k in range(len(donors)) if (D[td[k] + 1:td[k] + 3], D[ta[k] - 2:ta[k]]) != dn[k]]
    if bad: stats["dinucleotide differs from the anchor at a junction"] += 1; rep.append((gid, "dinuc")); continue
    exs = ([(t0, td[0] + 1)] + [(ta[k], td[k + 1] + 1) for k in range(len(td) - 1)]) if td else []
    head = "".join(D[s_:e_] for s_, e_ in exs)
    last_start = ta[-1] if ta else t0
    tail = D[last_start:last_start + 3 * (len(aprot) + 200)]
    p = tr(head + tail); k = p.find("*")
    if k < 0: stats["no stop"] += 1; rep.append((gid, "nostop")); continue
    if 3 * k < len(head): stats["stop before the last exon"] += 1; rep.append((gid, "earlystop")); continue
    prot = p[:k]
    if not (1 - a.len_tol) * len(aprot) <= len(prot) <= (1 + a.len_tol) * len(aprot):
        stats["length out of range"] += 1; rep.append((gid, f"len {len(prot)}")); continue
    end = last_start + 3 * (k + 1) - len(head)
    region = D[t0:end]
    if re.search(r"[^ACGT]", region):
        stats["ambiguous base in the reference"] += 1; rep.append((gid, "ambig")); continue
    hdr = []
    for kk in range(len(td)):
        sd = td[kk] - t0 + 1; sa_ = ta[kk] - t0 + 1
        hdr.append(f"SD:{max(1, sd - 2)}-{sd + 8};{sd} SA:{sa_ - 12}-{sa_ + 1};{sa_}")
    cand.append((gid, prot, region, " ".join(hdr)))
#  ONE blastp for every candidate product against the anchor product
cq = os.path.join(tmp, "cand.faa")
with open(cq, "w") as o:
    for gid, prot, _, _ in cand: o.write(f">{gid}\n{prot}\n")
bp = {}
if cand:
    r = subprocess.run(["blastp", "-query", cq, "-subject", pf, "-outfmt", "6 qseqid pident length", "-max_hsps", "1"],
                       capture_output=True, text=True)
    for x in r.stdout.strip().split("\n"):
        if x:
            q, pi, ln = x.split("\t")
            if q not in bp: bp[q] = (float(pi), int(ln))
for gid, prot, region, hdr in cand:
    pi, ln = bp.get(gid, (0, 0))
    if pi < a.min_id or ln < 0.9 * len(aprot):
        stats["product not identical enough to the anchor"] += 1; rep.append((gid, f"id {pi} {ln}")); continue
    stats["written"] += 1; rep.append((gid, f"ok {len(prot)} aa"))
    refs.setdefault(region, (gid, hdr, len(prot)))

with open(a.out, "w") as o:
    for region, (gid, hdr, n) in refs.items():
        o.write(f">{gid} {hdr}\n{region}\n")
print(f"  {len(refs)} distinct references from {stats['written']} genomes -> {a.out}")
for k, v in stats.most_common():
    if k != "written": print(f"  dropped {v:5d}  {k}")
if a.report:
    with open(a.report, "w") as o:
        o.write("".join(f"{g}\t{w}\n" for g, w in rep))
