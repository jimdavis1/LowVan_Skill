#!/usr/bin/env python3
"""Reading frame and locus of every called feature, relative to the main ORF.

A protein cannot occupy two reading frames, so frame separates coding units
that identity, length and position cannot. One frame per feature is the clean
result; a feature split across two frames is a mixed collection calling two
different proteins under one name, and two features sharing both a position
fraction and a frame are one protein under two names.

Reads the annotator's feature tables (no header; r[4]=type, r[6]=feature key,
r[7]/r[8]=start/end, r[9]=strand, r[11]=module). Position is expressed as a
fraction of the genome measured from the main ORF's start, which keeps a
feature past the origin of a circular replicon reading as a small positive
offset.

  python3 frame_audit.py --ann <dir> --main ORF1 [--contigs <dir>] [--module M]
"""
import os,glob,argparse,collections

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--ann",required=True,help="directory of *.feature.tbl")
    ap.add_argument("--main",default="ORF1",help="feature key to measure from")
    ap.add_argument("--contigs",help="directory of <genome>.contigs, for position")
    ap.add_argument("--module",help="restrict to one module")
    a=ap.parse_args()

    Ln={}
    fr=collections.defaultdict(collections.Counter)
    tot=collections.Counter()
    pos=collections.defaultdict(list); lens=collections.defaultdict(list)

    for tbl in sorted(glob.glob(os.path.join(a.ann,"*.feature.tbl"))):
        g=os.path.basename(tbl)[:-len(".feature.tbl")]
        rows=[]; mod=None
        for line in open(tbl):
            r=line.rstrip("\n").split("\t")
            if len(r)<13 or r[4]!="CDS": continue
            mod=r[11]; rows.append((r[6],int(r[7]),int(r[8]),r[9]))
        if not mod or (a.module and mod!=a.module): continue
        m=[(s,e,st) for k,s,e,st in rows if k==a.main]
        if not m: continue
        s1,e1,st1=min(m)

        n=0
        if a.contigs:
            if g not in Ln:
                p=os.path.join(a.contigs,g+".contigs")
                Ln[g]=sum(len(l.strip()) for l in open(p)
                          if not l.startswith(">")) if os.path.exists(p) else 0
            n=Ln[g]

        seen=set()
        for k,s,e,st in rows:
            if k in seen: continue
            seen.add(k); tot[(mod,k)]+=1
            lens[(mod,k)].append(abs(e-s+1)//3-1)
            if n: pos[(mod,k)].append(((s-s1)%n)/float(n))
            if k==a.main:
                fr[(mod,k)]["frame +0 (self)"]+=1; continue
            if st!=st1:
                fr[(mod,k)]["other strand"]+=1; continue
            lo,hi=min(s1,e1),max(s1,e1)
            inside=" (inside %s)"%a.main if lo<=s<=hi and lo<=e<=hi else ""
            fr[(mod,k)]["frame +%d%s"%((s-s1)%3,inside)]+=1

    def q(v,f):
        v=sorted(v); return v[min(len(v)-1,int(f*len(v)))]

    cur=None
    for k in sorted(fr):
        if k[0]!=cur:
            cur=k[0]; print("\n=== %s"%cur)
        counts=fr[k].most_common()
        #  Collapse the "(inside ORF1)" label before testing for mixing:
        #  one frame reported both inside and outside the main ORF is still
        #  one frame, and treating the labels as distinct flags every nested
        #  feature in the module.
        byframe=collections.Counter()
        for lab,c in counts: byframe[lab.split(" (")[0]]+=c
        bf=byframe.most_common()
        mixed=len(bf)>1 and bf[1][1]>=0.10*tot[k]
        line="  %-12s n=%5d  %s"%(k[1],tot[k],
             "  ".join("%s:%d"%(x,y) for x,y in counts))
        if mixed: line+="   <-- TWO FRAMES: mixed collection"
        print(line)
        l=lens[k]
        extra="  aa q1=%d med=%d q3=%d"%(q(l,.25),q(l,.5),q(l,.75))
        if pos[k]:
            p=pos[k]
            extra="  pos q1=%.3f med=%.3f q3=%.3f"%(q(p,.25),q(p,.5),q(p,.75))+extra
        print("              "+extra.strip())

if __name__=="__main__":
    main()
