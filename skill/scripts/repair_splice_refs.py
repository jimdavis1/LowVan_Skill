#!/usr/bin/env python3
"""Extend a projected reference's exon A back to ORF2's own start codon.

build_splice_refs picks exon A's initiator by walking upstream from the
tblastn HSP, and on a divergent genome that walk stops at an INTERNAL
methionine of ORF2: the reference then carries a truncated N-terminus, which
the caller reproduces on every genome that reference wins (the HTLV-1 Rex
defect this builder already guards against at the junction end).

The genome itself holds the answer. Every projected exon A measured here was
100% identical, over its whole length, to a PREFIX-aligned region of that same
genome's independently called ORF2 -- so where exon A is short, the missing
residues are ORF2's, and the real initiator is ORF2's own start codon.

So: slide exon A's 5' end back to the called ORF2 start, keep the donor and
the acceptor exactly where they were, and re-translate. A repair is accepted
only if the new product still begins with M, carries no internal stop, and is
longer than the one it replaces. Everything else is left alone and counted.
"""
import argparse, collections, glob, os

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
a.add_argument("--contigs",required=True)
a.add_argument("--ann",required=True,help="dir of <genome>.feature.tbl")
a.add_argument("--anchor",default="ORF2")
a.add_argument("--min-exon1",type=int,default=100)
a.add_argument("--max-exon1",type=int,default=140)
g=a.parse_args()

#  called anchor-ORF start per genome, plus strand only
anch={}
for t in glob.glob(os.path.join(g.ann,"*.feature.tbl")):
    gid=os.path.basename(t)[:-len(".feature.tbl")]
    for l in open(t):
        r=l.rstrip("\n").split("\t")
        if len(r)>9 and r[4]=="CDS" and r[6]==g.anchor and r[9]=="+":
            try: anch[gid]=int(r[7]); break
            except ValueError: pass

refs=read(g.inp)
out=[]; st=collections.Counter()
for h,s in refs.items():
    f=h.split(); gid=f[0]
    sd=[x for x in f if x.startswith("SD:")][0]; sa=[x for x in f if x.startswith("SA:")][0]
    last=int(sd.split(";")[1]); first=int(sa.split(";")[1])
    n1=last//3
    if g.min_exon1<=n1<=g.max_exon1:
        st["already right"]+=1; out.append((h,s)); continue
    if n1>g.max_exon1: st["exon A too long, dropped"]+=1; continue
    #  locate the reference inside its genome and slide the 5' end back
    fna=os.path.join(g.contigs,gid+".fna")
    if gid not in anch or not os.path.exists(fna): st["no anchor, dropped"]+=1; continue
    gen="".join(l.strip() for l in open(fna) if not l.startswith(">")).upper()
    off=gen.find(s)
    if off<0: st["reference not found in contig, dropped"]+=1; continue
    back=off+1-anch[gid]                      # nt to prepend, 1-based coords
    if back<=0 or back%3 or off-back<0: st["anchor not in frame, dropped"]+=1; continue
    s2=gen[off-back:off+len(s)]
    last2, first2 = last+back, first+back
    if s2[last2:last2+2]!="GT" or s2[first2-3:first2-1]!="AG":
        st["junction moved, dropped"]+=1; continue
    aa=tr(s2[:last2]+s2[first2-1:]).rstrip("*")
    n2=last2//3
    if not (aa.startswith("M") and "*" not in aa and g.min_exon1<=n2<=g.max_exon1):
        st["repair did not translate, dropped"]+=1; continue
    out.append(("%s SD:%d-%d;%d SA:%d-%d;%d"%(gid,
        int(sd[3:].split("-")[0])+back, int(sd[3:].split("-")[1].split(";")[0])+back, last2,
        int(sa[3:].split("-")[0])+back, int(sa[3:].split("-")[1].split(";")[0])+back, first2), s2))
    st["repaired"]+=1
with open(g.out,"w") as fh:
    for h,s in out: fh.write(">%s\n%s\n"%(h,s))
print("%s: %d of %d kept  %s"%(g.out,len(out),len(refs),
      "  ".join("%s:%d"%(k,v) for k,v in st.most_common())))
