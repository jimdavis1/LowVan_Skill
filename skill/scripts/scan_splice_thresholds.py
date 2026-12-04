#!/usr/bin/env python3
"""What splice_id / splice_cov does this taxon actually need?

get_splice_variant_features.pl defaults to 95% identity and 95% query
coverage, sized for a short, conserved reference like influenza M2. It calls a
genome only if some reference matches it at those thresholds, so the defaults
are a silent coverage ceiling on a divergent family.

Measure it as a HOLD-OUT: for each sampled genome, blastn every reference
EXCEPT its own against it, and take the best (pident, qcovs). That is exactly
what the caller sees on a genome it has no reference for.
"""
import argparse, os, random, subprocess, collections

a=argparse.ArgumentParser()
a.add_argument("--refs",required=True); a.add_argument("--contigs",required=True)
a.add_argument("--n",type=int,default=100); a.add_argument("--seed",type=int,default=7)
g=a.parse_args()

ids=[l[1:].split()[0] for l in open(g.refs) if l.startswith(">")]
random.seed(g.seed); samp=sorted(random.sample(ids,min(g.n,len(ids))))
rows=[]
for gid in samp:
    fna=os.path.join(g.contigs,gid+".fna")
    if not os.path.exists(fna): continue
    r=subprocess.run(["blastn","-query",g.refs,"-subject",fna,
        "-outfmt","6 qseqid pident qcovs","-evalue","1e-5","-num_threads","4"],
        capture_output=True,text=True)
    best=(0.0,0.0)
    for l in r.stdout.strip().split("\n"):
        if not l: continue
        q,p,c=l.split("\t")
        if q.split()[0]==gid: continue          # hold the genome's own reference out
        v=(float(p),float(c))
        if v[0]*v[1] > best[0]*best[1]: best=v
    rows.append(best)
print("held-out genomes measured: %d"%len(rows))
for pid in (95,90,85,80,75,70):
    for cov in (95,80,60,40,20):
        n=sum(1 for p,c in rows if p>=pid and c>=cov)
        if cov==95: print()
        print("  id>=%-3d cov>=%-3d  %5.1f%%"%(pid,cov,100.0*n/max(len(rows),1)),end="")
    print()
P=sorted(p for p,c in rows); C=sorted(c for p,c in rows)
q=lambda v,x: v[int(len(v)*x)] if v else 0
print("\n  best identity   10th %.1f  median %.1f  90th %.1f"%(q(P,.1),q(P,.5),q(P,.9)))
print("  best coverage   10th %.1f  median %.1f  90th %.1f"%(q(C,.1),q(C,.5),q(C,.9)))
