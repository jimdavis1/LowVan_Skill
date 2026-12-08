#!/usr/bin/env python3
"""Grow a splice-reference set by iterated projection.

Round 0 projects the literature's own spliced proteins (the authors' deposited
join() products) onto every genome in the module with build_splice_refs.py,
which keeps a genome only if its donor/acceptor pair is canonical GT..AG AND
the spliced CDS translates from M to its own stop with no internal stop.

Each genome that passes yields a NEW protein, closer to its neighbours than
the literature isolate is.  Those become round 1's queries, and so on until a
round adds nothing.

The guard against drift: a product is accepted only if it still blastp's back
to the ORIGINAL literature seed set at --anchor-evalue.  Transitive discovery
is allowed; wandering off the protein is not.
"""
import argparse, glob, os, shutil, subprocess, sys, tempfile, collections
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
BSR = os.path.join(HERE, "build_splice_refs.py")
BSR_MULTI = os.path.join(HERE, "build_splice_refs_multi.py")
B='TCAG'; AAs='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
TAB={a+b+c:AAs[i] for i,(a,b,c) in enumerate((x,y,z) for x in B for y in B for z in B)}
def tr(s): return "".join(TAB.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

def read_fa(p):
    out={}; k=None
    for l in open(p):
        if l.startswith(">"): k=l[1:].strip(); out[k]=[]
        elif k is not None: out[k].append(l.strip())
    return {k:"".join(v) for k,v in out.items()}

def product(hdr, seq):
    """Rebuild the spliced CDS from the SD/SA header the builder wrote.

    ANY number of pairs, in transcript order. This used to read sd[0]/sa[0] and
    drop the rest, which silently truncated every multi-intron product to its
    first junction -- and since the caller has read N pairs since 1 Dec 2026,
    the grower was the thing standing between a two-intron gene and a reference
    set. HSV-1 ICP0 is three exons.
    """
    f = hdr.split()
    pairs = []
    for i in range(1, len(f) - 1, 2):
        if not f[i].startswith("SD:") or not f[i + 1].startswith("SA:"):
            break
        pairs.append((int(f[i].split(";")[1]), int(f[i + 1].split(";")[1])))
    if not pairs: return None
    out, prev = "", 0
    for d, acc in pairs:
        if d <= prev or acc <= d: return None
        out += seq[prev:d]; prev = acc - 1
    return out + seq[prev:]

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--seeds", nargs="+", required=True)
    p.add_argument("--contigs", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--min-contig", type=int, default=1800)
    p.add_argument("--len-tol", type=float, default=0.25)
    p.add_argument("--nudge", type=int, default=24)
    p.add_argument("--min-id", type=float, default=30.0)
    p.add_argument("--min-cov", type=float, default=0.55)
    p.add_argument("--rounds", type=int, default=8)
    p.add_argument("--max-queries", type=int, default=12)
    p.add_argument("--cluster-id", type=float, default=0.80)
    p.add_argument("--anchor-evalue", type=float, default=1e-3)
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--introns", type=int, default=1,
                   help="introns in the product (default 1). Above 1 this uses "
                        "build_splice_refs_multi.py, which is the only builder "
                        "in the kit that writes more than one SD/SA pair.")
    p.add_argument("--short-first-exon", action="store_true",
                   help="pass through to the multi-intron builder: recover a 5' "
                        "exon too short for tblastn to report at any e-value.")
    a=p.parse_args()

    os.makedirs(a.work, exist_ok=True)
    anchor=os.path.join(a.work,"anchor.faa")
    with open(anchor,"w") as fh:
        for i,s in enumerate(a.seeds):
            for k,v in read_fa(s).items(): fh.write(">seed%d\n%s\n"%(i,v))

    pool={os.path.basename(f)[:-4]:f for f in glob.glob(os.path.join(a.contigs,"*.fna"))}
    solved={}                      # gid -> (header, nt)
    queries=list(a.seeds)
    for rnd in range(a.rounds):
        todo=os.path.join(a.work,"todo.r%d"%rnd)
        if os.path.isdir(todo): shutil.rmtree(todo)
        os.makedirs(todo)
        rem=[g for g in pool if g not in solved]
        if not rem: break
        for g in rem: os.symlink(os.path.abspath(pool[g]), os.path.join(todo,g+".fna"))
        got=0
        def run(qi_q):
            qi,q=qi_q
            o=os.path.join(a.work,"r%d.q%d.fasta"%(rnd,qi))
            if a.introns > 1:
                cmd=[sys.executable,BSR_MULTI,"--query",q,"--contigs",todo,"--out",o,
                     "--name",a.name,"--introns",str(a.introns),
                     "--min-contig",str(a.min_contig),"--len-tol",str(a.len_tol),
                     "--nudge",str(a.nudge)]
                if a.short_first_exon: cmd.append("--short-first-exon")
            else:
                cmd=[sys.executable,BSR,"--query",q,"--contigs",todo,"--out",o,
                     "--name",a.name,"--min-contig",str(a.min_contig),
                     "--len-tol",str(a.len_tol),"--nudge",str(a.nudge),
                     "--min-id",str(a.min_id),"--min-cov",str(a.min_cov)]
            subprocess.run(cmd,capture_output=True,text=True)
            return o
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            outs=list(ex.map(run,list(enumerate(queries))))
        #  ONE blastp for the whole round, not one per product. The guard was
        #  spawning a process per candidate -- thousands of execs, each one
        #  paying Rosetta translation and a Gatekeeper check on an x86_64
        #  BLAST binary. On Alphatorquevirus round 0 that was ~3,300 spawns
        #  and roughly 40 minutes of wall clock for about 3 seconds of work.
        cand={}
        for o in outs:
            if not os.path.exists(o): continue
            for h,s in read_fa(o).items():
                gid=h.split()[0]
                if gid in solved or gid in cand: continue
                prot=product(h,s)
                if prot is None: continue
                aa=tr(prot)
                if not aa.startswith("M") or aa.rstrip("*").count("*"): continue
                cand[gid]=(h,s,aa.rstrip("*"))
        if cand:
            qf=os.path.join(a.work,"cand.r%d.faa"%rnd)
            with open(qf,"w") as fh:
                for gid,(h,s,aa) in cand.items(): fh.write(">%s\n%s\n"%(gid,aa))
            bb=subprocess.run(["blastp","-query",qf,"-subject",anchor,
                "-outfmt","6 qseqid","-evalue",str(a.anchor_evalue),
                "-num_threads",str(a.jobs),"-max_target_seqs","1"],
                capture_output=True,text=True)
            ok=set(l.split("\t")[0] for l in bb.stdout.strip().split("\n") if l)
            for gid in ok:
                if gid in cand:
                    h,s,_=cand[gid]; solved[gid]=(h,s); got+=1
        print("round %d: %d queries -> +%d  (total %d/%d = %.1f%%)"%(
            rnd,len(queries),got,len(solved),len(pool),100.0*len(solved)/len(pool)),flush=True)
        if got==0: break
        #  next round's queries: cluster the NEW products, take representatives
        nf=os.path.join(a.work,"new.r%d.faa"%rnd)
        with open(nf,"w") as fh:
            for gid,(h,s) in solved.items():
                fh.write(">%s\n%s\n"%(gid,tr(product(h,s)).rstrip("*")))
        cl=os.path.join(a.work,"clu.r%d"%rnd)
        subprocess.run(["mmseqs","easy-cluster",nf,cl,os.path.join(a.work,"mmtmp"),
            "--min-seq-id",str(a.cluster_id),"-c","0.8","--cov-mode","1","-v","1"],
            capture_output=True,text=True)
        reps=read_fa(cl+"_rep_seq.fasta")
        items=sorted(reps.items(), key=lambda kv:-len(kv[1]))[:a.max_queries]
        queries=[]
        for i,(k,v) in enumerate(items):
            qp=os.path.join(a.work,"q.r%d.%d.faa"%(rnd+1,i))
            open(qp,"w").write(">%s\n%s\n"%(k,v)); queries.append(qp)

    with open(a.out,"w") as fh:
        for gid in sorted(solved):
            h,s=solved[gid]; fh.write(">%s\n%s\n"%(h,s))
    print("WROTE %d references -> %s"%(len(solved),a.out))

main()
