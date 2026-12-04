#!/usr/bin/env python3
"""Make every projected reference's exon A start where the module says it does.

build_splice_refs picks exon A's initiator by walking upstream from the tblastn
HSP and offering every in-frame ATG. On a divergent genome that walk stops at
an INTERNAL methionine of the upstream CDS, and the reference carries a
truncated N-terminus that the caller reproduces on every genome it wins. The
junction is canonical and the translation is clean, so nothing else objects.

The genome answers it, because exon A belongs to a CDS the module ALREADY
CALLS. So the test is not a length window -- exon A is 117 codons in TTV and 91
in TTMV, and a window taken from one genus drops the other's correct references
wholesale -- it is an identity: **exon A must begin at the anchor CDS's own
called start codon.** Where it begins downstream and in frame, slide it back,
keep the donor and acceptor exactly where they are, and re-translate; accept
only if the product still starts at M and carries no internal stop.

A length window survives only as the fallback for a genome where the anchor
CDS was not called, and it is measured from this set, never hard-coded.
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

def hdr(gid, sd, sa, shift, last, first):
    a=[int(x) for x in sd[3:].split(";")[0].split("-")]
    b=[int(x) for x in sa[3:].split(";")[0].split("-")]
    return "%s SD:%d-%d;%d SA:%d-%d;%d"%(gid,a[0]+shift,a[1]+shift,last,
                                         b[0]+shift,b[1]+shift,first)

a=argparse.ArgumentParser()
a.add_argument("--inp",required=True); a.add_argument("--out",required=True)
a.add_argument("--contigs",required=True)
a.add_argument("--ann",required=True,help="dir of <genome>.feature.tbl")
a.add_argument("--anchor",default="ORF2",help="the CDS exon A belongs to")
a.add_argument("--max-back",type=int,default=400,
               help="furthest exon A may be slid back, in nt")
g=a.parse_args()

anch={}
for t in glob.glob(os.path.join(g.ann,"*.feature.tbl")):
    gid=os.path.basename(t)[:-len(".feature.tbl")]
    for l in open(t):
        r=l.rstrip("\n").split("\t")
        if len(r)>9 and r[4]=="CDS" and r[6]==g.anchor and r[9]=="+":
            try: anch[gid]=int(r[7]); break
            except ValueError: pass

refs=read(g.inp)
e1=sorted(int([x for x in h.split() if x.startswith("SD:")][0].split(";")[1])//3
          for h in refs)
lo,hi=(e1[int(len(e1)*0.05)],e1[int(len(e1)*0.95)]) if e1 else (0,0)

out=[]; st=collections.Counter()
for h,s in refs.items():
    f=h.split(); gid=f[0]
    sd=[x for x in f if x.startswith("SD:")][0]; sa=[x for x in f if x.startswith("SA:")][0]
    last=int(sd.split(";")[1]); first=int(sa.split(";")[1])
    fna=os.path.join(g.contigs,gid+".fna")
    if gid not in anch or not os.path.exists(fna):
        #  no anchor to test against: fall back to the set's own window
        if lo<=last//3<=hi: st["no anchor, within the set's window"]+=1; out.append((h,s))
        else: st["no anchor, outside the window, dropped"]+=1
        continue
    gen="".join(l.strip() for l in open(fna) if not l.startswith(">")).upper()
    off=gen.find(s)
    if off<0: st["reference not found in its contig, dropped"]+=1; continue
    back=(off+1)-anch[gid]
    if back==0: st["exon A already at the called %s start"%g.anchor]+=1; out.append((h,s)); continue
    if back<0:
        #  exon A opens UPSTREAM of the called anchor: the anchor call is the
        #  late one. Leave the reference alone, but only inside the window.
        if lo<=last//3<=hi: st["exon A upstream of the call, kept"]+=1; out.append((h,s))
        else: st["exon A upstream of the call, dropped"]+=1
        continue
    if back%3 or back>g.max_back or off-back<0:
        st["called %s start not in exon A's frame, dropped"%g.anchor]+=1; continue
    s2=gen[off-back:off+len(s)]
    last2,first2=last+back,first+back
    if s2[last2:last2+2]!="GT" or s2[first2-3:first2-1]!="AG":
        st["junction moved, dropped"]+=1; continue
    aa=tr(s2[:last2]+s2[first2-1:]).rstrip("*")
    if not (aa.startswith("M") and "*" not in aa):
        st["repaired product did not translate, dropped"]+=1; continue
    out.append((hdr(gid,sd,sa,back,last2,first2),s2)); st["repaired"]+=1

with open(g.out,"w") as fh:
    for h,s in out: fh.write(">%s\n%s\n"%(h,s))
print("%s: %d of %d kept   [window fallback %d-%d codons]"%(
      os.path.basename(g.out),len(out),len(refs),lo,hi))
for k,v in st.most_common(): print("      %-52s %d"%(k,v))
