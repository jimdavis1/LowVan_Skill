#!/usr/bin/env python3
"""Keep only the references that took the acceptor the feature is named for.

Anelloviruses splice one donor to TWO acceptors about 200 nt apart, giving
ORF2/2 and ORF2/3. Both products share exon 1, so exon 1 carries NO information
about which acceptor was used -- and a homology guard that scores the whole
product passes an ORF2/3 reference into an ORF2/2 set on exon 1 alone. Measured
on a grown Alphatorquevirus set: 4 of 10 test calls landed on the wrong
acceptor, every one of them a clean GT..AG with a clean translation.

Score exon 2 ALONE, against the literature's own exon 2 of each product.
In the 24 deposited pairs the two are not close: ORF2/2's second exon is
13.8-24.4% serine (median 19.2) and ORF2/3's is 0.7-8.8% (median 5.0), with no
overlap -- which is also Asabe 2001's serine-rich phosphoprotein falling out of
the deposits by itself.
"""
import argparse, collections, os, subprocess, tempfile

B='TCAG'; AAs='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
TAB={a+b+c:AAs[i] for i,(a,b,c) in enumerate((x,y,z) for x in B for y in B for z in B)}
tr=lambda s:"".join(TAB.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

def read(p):
    d={}; k=None
    for l in open(p):
        if l.startswith(">"): k=l[1:].strip(); d[k]=[]
        else: d[k].append(l.strip())
    return {k:"".join(v) for k,v in d.items()}

a=argparse.ArgumentParser()
a.add_argument("--inp",required=True); a.add_argument("--out",required=True)
a.add_argument("--want",required=True,help="ORF2_2 or ORF2_3")
a.add_argument("--exon2-dir",required=True,help="dir with exon2_ORF2_2.faa, exon2_ORF2_3.faa")
a.add_argument("--margin",type=float,default=1.15,
               help="the winning bitscore must beat the other by this factor")
g=a.parse_args()
other="ORF2_3" if g.want=="ORF2_2" else "ORF2_2"
refs=read(g.inp); tmp=tempfile.mkdtemp(prefix="exon2.")
qf=os.path.join(tmp,"q.faa")
keep=[]; st=collections.Counter(); ser=collections.defaultdict(list)

#  TWO blastp calls for the whole set, not two per reference. Every BLAST
#  binary here is x86_64 under Rosetta, so a per-reference loop over 1,846
#  references is 3,692 process spawns for a few seconds of alignment.
e2s={}
for h,s in refs.items():
    f=h.split()
    last=int([x for x in f if x.startswith("SD:")][0].split(";")[1])
    first=int([x for x in f if x.startswith("SA:")][0].split(";")[1])
    e2=tr(s[:last]+s[first-1:])[last//3:].rstrip("*")
    if len(e2)<60: st["exon 2 too short to score"]+=1; continue
    e2s[h]=e2
idx={}
with open(qf,"w") as fh:
    for i,(h,e2) in enumerate(e2s.items()):
        idx["q%d"%i]=h; fh.write(">q%d\n%s\n"%(i,e2))
best={}
for k in (g.want,other):
    best[k]=collections.defaultdict(float)
    if not e2s: continue
    r=subprocess.run(["blastp","-query",qf,"-subject",
         os.path.join(g.exon2_dir,"exon2_%s.faa"%k),
         "-outfmt","6 qseqid bitscore","-evalue","10","-max_target_seqs","5"],
         capture_output=True,text=True)
    for l in r.stdout.strip().split("\n"):
        if not l: continue
        q,b=l.split("\t"); b=float(b)
        if b>best[k][q]: best[k][q]=b
for qid,h in idx.items():
    s=refs[h]; e2=e2s[h]
    sc={k:best[k].get(qid,0.0) for k in (g.want,other)}
    S=100.0*e2.count("S")/len(e2)
    if sc[g.want] >= g.margin*max(sc[other],1e-9):
        keep.append((h,s)); st["kept"]+=1; ser["kept"].append(S)
    elif sc[other] > sc[g.want]:
        st["took the %s acceptor, dropped"%other.replace("_","/")]+=1; ser["other"].append(S)
    else:
        st["acceptor ambiguous, dropped"]+=1; ser["amb"].append(S)
with open(g.out,"w") as fh:
    for h,s in keep: fh.write(">%s\n%s\n"%(h,s))
med=lambda v: sorted(v)[len(v)//2] if v else float("nan")
print("%s: %d of %d kept as %s"%(os.path.basename(g.out),len(keep),len(refs),g.want))
for k,v in st.most_common(): print("      %-46s %d"%(k,v))
print("      exon-2 serine: kept %.1f%%   other-acceptor %.1f%%   ambiguous %.1f%%"%(
      med(ser["kept"]),med(ser["other"]),med(ser["amb"])))
