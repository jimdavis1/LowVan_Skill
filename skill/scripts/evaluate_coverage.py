#!/usr/bin/env python3
"""Run the finished module over the taxon's whole BV-BRC holding and report.

run_gto_eval.py scores a held-out panel of a few dozen genomes. That is a
correctness check, not a coverage one: the panel is small, curated, and usually
the same genomes the profiles were built from. This runs the module over
everything BV-BRC has for the taxon and answers four questions the small panel
cannot:

  1. How many genomes does the BLASTn routing step miss entirely? A genome no
     rep contig claims is never annotated at all, whatever the profiles can do.
     Misses that cluster in one genus mean a missing rep contig.
  2. How many genomes come out good versus poor quality?
  3. When poor, which flags fire? This is the audit of min_len/max_len and
     copy_num -- if "Feature is too short" dominates, the length bounds are
     wrong, not the genomes.
  4. What is the distribution of called proteins? In complete genomes the core
     proteins should appear in near-equal numbers. A core protein lagging the
     others is a coverage hole in that feature's profiles.

    # 1. download (uses the taxon's min/max from the JSON if it has segments)
    perl Other_Scripts/New-annotate-viral-taxon.pl -i Rhabdoviridae \
         -download-only -d Contigs -metaout Rhabdoviridae.metadata \
         -min 1000 -max 50000

    # 2. cluster, pick exemplars, annotate, report
    python3 evaluate_coverage.py --contigs Contigs --repo ~/Viral_Annotation \
            --min-complete 10000 --threads 6 --out coverage.json

Why cluster first: BV-BRC holds thousands of near-identical genomes for the
well-sequenced species, and annotating all of them measures sequencing effort
rather than module coverage. One exemplar per 95% nucleotide cluster gives each
distinct genome type one vote.

Why --min-complete: most BV-BRC records for a virus family are single-gene
partial submissions. Those are flagged poor for missing essential features,
which is correct and tells you nothing about the module. Restrict to
near-complete genomes and question 4 becomes diagnostic.
"""

import argparse
import collections
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

#  Strips everything that is not an unambiguous base, in either case. Used to
#  measure a genome by what was actually sequenced -- see the completeness
#  floor below.
RESOLVED_SUB = re.compile(r"[^ACGTacgt]").sub


def read_contigs(path):
    seqs, cur = [], []
    for line in open(path, errors="replace"):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def stage(contigs, work):
    """Genomes -> genomes.fna, plus every contig of each genome.

    The longest contig is what goes into genomes.fna, because that is only a
    fingerprint for the redundancy clustering. ANNOTATION must see the whole
    genome: a segmented taxon keeps its genes on separate molecules, and
    staging one contig means only the longest segment is ever annotated.

    That is not hypothetical. Rotavirus has 11 segments and its polymerase sits
    on the longest; evaluated this way the module called RDRP on 82% of routed
    genomes and every other feature on under 11%, because the other ten
    segments were never shown to the annotator. 356 of 391 routed genomes
    scored exactly one feature.
    """
    os.makedirs(work, exist_ok=True)
    fa = os.path.join(work, "genomes.fna")
    n = 0
    seqs = {}
    with open(fa, "w") as fh:
        for f in sorted(glob.glob(os.path.join(contigs, "*"))):
            if os.path.isdir(f):
                continue
            s = read_contigs(f)
            if not s:
                continue
            gid = re.sub(r"\.(contigs|fna|fa|fasta)$", "", os.path.basename(f))
            best = max(s, key=len)
            seqs[gid] = list(s)          # every contig, for annotation
            fh.write(">%s\n%s\n" % (gid, best))   # longest only, for clustering
            n += 1
    print("  staged %d genome(s) -> %s" % (n, fa))
    return fa, seqs


def restage(seqs, work):
    """Rewrite the clustering FASTA after genomes have been gated out.

    stage() writes the LONGEST contig of each genome, because that is the
    redundancy fingerprint mmseqs clusters on; annotation still sees every
    contig through `seqs`. A gate that drops genomes has to rewrite that file
    or mmseqs clusters the ones that were just excluded -- and they would come
    back as cluster representatives, which is the whole thing being prevented.
    """
    fa = os.path.join(work, "genomes.fna")
    with open(fa, "w") as fh:
        for gid in sorted(seqs):
            fh.write(">%s\n%s\n" % (gid, max(seqs[gid], key=len)))
    print("  restaged %d genome(s) after the ambiguity gate -> %s"
          % (len(seqs), fa))
    return fa


def cluster(fa, work, pid, cov, threads):
    pre = os.path.join(work, "clu")
    tsv = pre + "_cluster.tsv"
    if not os.path.exists(tsv):
        subprocess.run(["mmseqs", "easy-cluster", fa, pre, os.path.join(work, "tmp_clu"),
                        "--min-seq-id", str(pid), "-c", str(cov), "--cov-mode", "1",
                        "--threads", str(threads)], capture_output=True)
    members = collections.defaultdict(list)
    for line in open(tsv):
        rep, mem = line.split()[:2]
        members[rep].append(mem)
    print("  %d cluster(s) at %.0f%% nucleotide identity" % (len(members), 100 * pid))
    return members


#  QUALITY MUST COME FROM THE GTO, NOT THE FEATURE TABLE.
#
#  annotate_by_viral_pssm.pl writes a flat feature table, and it is tempting to
#  assess quality straight from it: compare each row's length to min_len and
#  count copies. That reimplements viral_genome_quality.pl badly and it will
#  mislead you in two ways.
#
#  First, the table is one row per called region, not one row per feature. A
#  polymerase broken by a frameshift comes back as several rows with separate
#  feature ids -- L was fragmented in 18% of Rhabdoviridae genomes -- and
#  comparing each fragment's length to the full-length floor reports a flood of
#  "Feature is too short" that is an artefact of the comparison.
#
#  Second, and worse, the flat table has no representation of special features.
#  Rhabdoviridae happens to contain no splice variants or transcript-edited
#  products in the modules that ship, so the shortcut appeared to work. A taxon
#  with a spliced or edited feature would be scored as if those features did
#  not exist.
#
#  So run the real pipeline: New-annotate-viral-taxon.pl in contig-dir mode
#  builds Contig_GTOs, Anno_GTOs and Quality_GTOs, and the Quality GTOs carry
#  genome_quality, feature_quality and feature_quality_flags as the annotator
#  itself computed them.
#
#  This needs the BV-BRC dev kit (GenomeTypeObject.pm, IDclient.pm,
#  rast-create-genome). Those are not on PyPI or CPAN and pulling individual
#  .pm files from GitHub does not work -- the dependency chain keeps going.
#  Build the dev container, or run this step on a machine that has it.


def annotate_gto(contigs_dir, meta, work, repo, taxon, threads):
    """Annotate via the GTO pipeline and return the Quality_GTOs directory."""
    qdir = os.path.join(work, "Quality_GTOs")
    #  The output directories MUST be relative and the process MUST run in
    #  `work`. New-annotate-viral-taxon.pl builds every output path as
    #  "$base/$dir/..." where $base is getcwd at startup, so an absolute -c
    #  lands at /work//work/Contig_GTOs. It does not fail on that: the inner
    #  redirect fails per genome, the pipeline runs to the end, and the script
    #  exits 0 with three empty directories. The only symptom upstream was
    #  "0 routed, 2 UNROUTED (100.0%)".
    os.makedirs(work, exist_ok=True)
    #  -contigs is prefixed with $base too (line 292: "--contigs
    #  $base/$contigDir/$item"), so it must be relative to `work` as well.
    #  -meta and -j are used as given and stay absolute.
    cmd = ["perl", os.path.join(repo, "Other_Scripts", "New-annotate-viral-taxon.pl"),
           "-contigs", os.path.relpath(os.path.abspath(contigs_dir), work),
           "-meta", os.path.abspath(meta), "-t", str(threads),
           "-c", "Contig_GTOs", "-a", "Anno_GTOs", "-q", "Quality_GTOs",
           "-j", os.path.join(repo, "Viral_PSSM.json")]
    if taxon:
        cmd += ["-i", taxon]
    print("  (cwd=%s) %s" % (work, " ".join(cmd)))
    r = subprocess.run(cmd, cwd=work, env=dict(os.environ, LOWVAN_DATA_DIR=repo))
    #  An empty Quality_GTOs is the failure above wearing a success exit code,
    #  so emptiness is checked, not just existence.
    if r.returncode != 0 or not os.path.isdir(qdir) or not os.listdir(qdir):
        raise SystemExit(
            "the GTO pipeline did not produce %s.\n"
            "It needs the BV-BRC dev kit on PERL5LIB/PATH: GenomeTypeObject.pm,\n"
            "IDclient.pm and rast-create-genome. Run this step where that is\n"
            "installed -- do not fall back to parsing the feature table, which\n"
            "cannot see special features and miscounts fragmented ones." % qdir)
    return qdir


def fold_circular(work, repo, perl="perl"):
    """Undo the doubling on a circular replicon, then re-score quality.

    A module declaring `replicon_geometry: circular` is annotated on a DOUBLED
    contig, so a gene crossing the origin is found whole, and the contig stays
    doubled through the special-feature passes so they inherit the same view.
    Something has to fold it back, and NOTHING HERE DID. The pipe inside
    New-annotate-viral-taxon.pl is

        annotate_by_viral_pssm-GTO.pl | get_transcript_edited_features.pl
                                      | get_splice_variant_features.pl

    with no `fold_circular_features.pl` stage at all, and viral_genome_quality.pl
    is then handed the doubled GTO. So this is an upstream defect in the driver,
    not in this script; it is repaired here because the Viral_Annotation
    checkout is read-only to this project.

    The symptom is loud and misreads as a module defect: every Orthohepadnavirus
    exemplar came back `poor`, every feature was flagged "Too many HSPs" because
    it was found twice, and the contig was flagged "too long" -- 6,364 nt
    measured against a 3,400 nt bound. The run reported `0 good, 589 poor` for a
    module whose features were in fact being called correctly.

    Idempotent, and a no-op on a linear taxon: the fold deletes
    circular_true_length when it restores a contig, and a GTO that never carried
    it is passed through unchanged. So this runs unconditionally rather than
    reading replicon_geometry out of the module JSON -- the GTO itself is the
    only honest record of whether a given genome was doubled, and a module can
    declare the key for one segment and not another.
    """
    driver = os.path.join(repo, "annotate_viral_genome.pl")
    annod = os.path.join(work, "Anno_GTOs")
    quald = os.path.join(work, "Quality_GTOs")
    if not os.path.isdir(annod):
        return 0
    #  A MISSING DRIVER IS LOUD, AND THE KIT'S COPY IS THE FALLBACK.
    #  This used to be `if not os.path.exists(driver): return 0`, silently, and
    #  on 24 Nov 2026 that cost a 6.5 h Orthohepadnavirus pass: the driver was
    #  added to the kit after VA_hepadna was created and install_module.py
    #  placed only files a repo already carried, so no repo but the newest two
    #  had it. Every circular genome stayed doubled, every feature was called
    #  twice, and the report said `0 good, 589 poor` with no error.
    #
    #  The fallback is the kit's annotate/ directory. The driver resolves its
    #  four stages as its own siblings, so running the kit's copy runs the
    #  kit's stages -- a consistent set, which is the point of that rule --
    #  rather than mixing a kit driver with a repo's older stages.
    if not os.path.exists(driver):
        kit = os.environ.get("LOWVAN_KIT")
        alt = os.path.join(kit, "annotate", "annotate_viral_genome.pl") \
            if kit else None
        if alt and os.path.exists(alt):
            print("  fold: %s has no annotate_viral_genome.pl -- using the "
                  "kit's at %s. Re-run install_module.py to place it."
                  % (repo, alt))
            driver = alt
        else:
            print("  FOLD SKIPPED: no annotate_viral_genome.pl in %s and none "
                  "in the kit. A circular taxon will be reported DOUBLED."
                  % repo)
            return 0
    env = dict(os.environ, LOWVAN_DATA_DIR=repo)
    n = 0
    for ann in sorted(glob.glob(os.path.join(annod, "*.anno.gto"))):
        gid = os.path.basename(ann)[:-len(".anno.gto")]
        #  Only a doubled genome needs either step, and reading one key is far
        #  cheaper than shelling out on every exemplar of a linear taxon.
        try:
            g = json.load(open(ann))
        except Exception:
            continue
        if not any("circular_true_length" in c for c in (g.get("contigs") or [])):
            continue
        #  -from fold is the repair entry point: the GTO is already annotated,
        #  so only the fold and the re-score are wanted. The driver resolves
        #  both stages next to itself, which is why this does not reimplement
        #  them -- an inline version here was wrong twice over, invoking
        #  viral_genome_quality.pl by bare name through `perl`, where $PATH
        #  does not apply, so the re-score silently did nothing and the stale
        #  Quality GTO from the doubled contig was the one that got reported.
        rf = subprocess.run([perl, driver, "--from", "fold",
                             "-i", ann, "-o", ann + ".folded",
                             "-q", os.path.join(quald, gid + ".qual.gto"),
                             "-x", gid, "--quiet"],
                            capture_output=True, text=True, env=env, cwd=work)
        if rf.returncode != 0 or not os.path.exists(ann + ".folded") \
                or not os.path.getsize(ann + ".folded"):
            print("  FOLD FAILED on %s: %s"
                  % (gid, (rf.stderr or rf.stdout or "")[-300:]))
            continue
        os.replace(ann + ".folded", ann)
        n += 1
    if n:
        print("  folded %d circular genome(s) and re-scored their quality" % n)
    return n


def read_quality(qdir):
    """genome-level and flag-level tallies straight out of the Quality GTOs."""
    good = poor = 0
    flags = collections.Counter()
    per_feature = collections.defaultdict(collections.Counter)
    for f in sorted(glob.glob(os.path.join(qdir, "*"))):
        try:
            g = json.load(open(f))
        except Exception:
            continue
        q = (g.get("genome_quality") or g.get("quality", {}).get("genome_quality"))
        if str(q).lower().startswith("good"):
            good += 1
        else:
            poor += 1
        for feat in g.get("features", []):
            fam = feat.get("function") or feat.get("product") or "?"
            per_feature[fam][feat.get("feature_quality", "?")] += 1
            for fl in feat.get("feature_quality_flags", []) or []:
                flags[fl] += 1
    return good, poor, flags, per_feature


def annotate(exemplars, seqs, work, repo, threads):
    exd = os.path.join(work, "ex"); os.makedirs(exd, exist_ok=True)
    outd = os.path.join(work, "ann"); os.makedirs(outd, exist_ok=True)
    env = dict(os.environ, LOWVAN_DATA_DIR=repo)
    jobs = []
    for g in exemplars:
        fa = os.path.join(exd, g + ".fna")
        if not os.path.exists(fa):
            with open(fa, "w") as fh:
                for i, c in enumerate(seqs[g], 1):
                    fh.write(">%s_%d\n%s\n" % (g, i, c))
        jobs.append((g, fa))

    def one(job):
        g, fa = job
        pre = os.path.join(outd, g)
        if os.path.exists(pre + ".feature.tbl") or os.path.exists(pre + ".NOCALL"):
            return
        r = subprocess.run(["perl", os.path.join(repo, "annotate_by_viral_pssm.pl"),
                            "-i", fa, "-p", pre, "-threads", "1"],
                           capture_output=True, text=True, env=env)
        #  A ZERO-BYTE table counts as no table. The annotator opens its output
        #  files before it decides it has nothing to say, so a genome that dies
        #  in the length gate or finds no reference contig leaves an empty
        #  .feature.tbl behind rather than no file at all. Testing only for
        #  existence threw that stderr away -- and the stderr is the ONLY thing
        #  that separates the two causes, which report() has to tell apart.
        tbl = pre + ".feature.tbl"
        if not os.path.exists(tbl) or os.path.getsize(tbl) == 0:
            with open(pre + ".NOCALL", "w") as fh:
                fh.write((r.stderr or r.stdout or "")[-3000:])

    with ThreadPoolExecutor(max_workers=threads) as pool:
        for i, _ in enumerate(pool.map(one, jobs), 1):
            if i % 100 == 0:
                print("    %d/%d" % (i, len(jobs)), flush=True)
    return outd



def gto_ok(work, g):
    """True when this exemplar actually produced a non-empty annotation."""
    for d in ("Anno_GTOs", "Quality_GTOs"):
        for pat in (g + ".anno.gto", g + ".qual.gto"):
            p = os.path.join(work, d, pat)
            if os.path.exists(p) and os.path.getsize(p) > 0:
                return True
    return False


#  CONTIG GTO CACHE.
#
#  A Contig GTO is built by rast-create-genome, which is a network call to the
#  genome-annotation service (tutorial.theseed.org). It depends only on the
#  contigs and the metadata, so it never needs building twice -- yet every
#  audit rebuilt every one. On 9 Dec 2026 the network went down mid-run and 878
#  genomes came out zero-byte. The cache keeps each non-empty Contig GTO beside
#  the contigs, so re-annotating a module after a profile change makes no
#  network call at all; New-annotate-viral-taxon.pl reuses any non-empty Contig
#  GTO it finds. Only non-empty files are kept, so a failed call is never cached.

def default_gto_cache(contigs):
    return os.path.abspath(contigs).rstrip("/") + ".contig_gtos"


def seed_contig_gtos(ex, work, cache):
    """Copy cached Contig GTOs into work/Contig_GTOs. Returns how many."""
    if not cache or not os.path.isdir(cache):
        return 0
    dst_dir = os.path.join(work, "Contig_GTOs")
    os.makedirs(dst_dir, exist_ok=True)
    n = 0
    for g in ex:
        src = os.path.join(cache, g + ".contig.gto")
        dst = os.path.join(dst_dir, g + ".contig.gto")
        if os.path.isfile(src) and os.path.getsize(src) > 0:
            if not (os.path.isfile(dst) and os.path.getsize(dst) > 0):
                shutil.copy2(src, dst)
            n += 1
    return n


def save_contig_gtos(ex, work, cache):
    """Add new non-empty Contig GTOs to the cache. Returns how many were added."""
    if not cache:
        return 0
    os.makedirs(cache, exist_ok=True)
    n = 0
    for g in ex:
        src = os.path.join(work, "Contig_GTOs", g + ".contig.gto")
        dst = os.path.join(cache, g + ".contig.gto")
        if not (os.path.isfile(src) and os.path.getsize(src) > 0):
            continue
        if os.path.isfile(dst) and os.path.getsize(dst) > 0:
            continue
        tmp = dst + ".tmp%d" % os.getpid()
        shutil.copy2(src, tmp)
        os.replace(tmp, dst)          # atomic: a reader never sees half a file
        n += 1
    return n


def stage_exemplars(ex, seqs, work, sub="ex_gto", meta_name="exemplars.metadata"):
    """One FASTA per exemplar plus the metadata New-annotate needs.

    Contig-dir mode wants `file_name TAB genome_name TAB taxon_id`. The taxon
    id is the part of a BV-BRC genome id before the dot; anything else gets
    10239, the Viruses node, which is only used to stamp the GTO.
    """
    exd = os.path.join(work, sub)
    os.makedirs(exd, exist_ok=True)
    meta = os.path.join(work, meta_name)
    with open(meta, "w") as mh:
        for g in ex:
            fa = os.path.join(exd, g + ".fna")
            if not os.path.exists(fa) or os.path.getsize(fa) == 0:
                with open(fa, "w") as fh:
                    for i, c in enumerate(seqs[g], 1):
                        fh.write(">%s_%d\n%s\n" % (g, i, c))
            head = g.split(".")[0]
            tax = head if head.isdigit() else "10239"
            mh.write("%s\t%s\t%s\n" % (os.path.basename(fa), g, tax))
    print("  staged %d exemplar(s) -> %s" % (len(ex), exd))
    return exd, meta


def scan_refs(tbldirs):
    """Which reference contigs actually won, split own-module vs all.

    Column 13 of the feature table is `$best_rep` -- the reference contig file
    whose BLASTn hit routed the genome. It is NOT a flag, though the flat path
    read it as one for a long time; `gen_facts.py` then used len(flags) as
    "references used" and the accident held together. Count it on purpose.

    Own and all are kept apart because they answer different questions. A rep
    contig belonging to ANOTHER module winning is a routing fact about the
    panel, not a reference this module used -- and conflating them is how
    Hamaparvovirinae came to publish "25 reference contigs ship, of which 28
    were used", which cannot be true of anything.
    """
    reps, mods = set(), collections.Counter()
    #  PER-MODULE TOO, because one coverage pass can evaluate several modules.
    #  The summary below collapses to the single module that won the most
    #  rows, which is right for a one-module family and wrong for every other:
    #  Circoviridae runs Circovirus and Cyclovirus through one pass, and the
    #  Cyclovirus audit would have published Circovirus's 25-of-49 as its own.
    #  gen_facts prefers by_module[<its taxon>] and falls back to the summary.
    per = collections.defaultdict(set)
    for d in tbldirs:
        #  The GTO path writes no *.feature.tbl at all -- the annotator's
        #  per-genome stdout IS the feature table, saved as <genome>.stdout.txt
        #  beside the GTO. Globbing only *.feature.tbl therefore returned an
        #  EMPTY set on every GTO run, and the module published "of which 0
        #  reference contigs were used" with no error anywhere: exactly the
        #  silent zero this function was written to stop, arriving by a second
        #  route. Measured on Arteriviridae, 21 Nov 2026: 0 reported against 25
        #  of 25 actually used.
        for t in (glob.glob(os.path.join(d, "*.feature.tbl"))
                  + glob.glob(os.path.join(d, "*.stdout.txt"))):
            for line in open(t, errors="replace"):
                f = line.rstrip("\n").split("\t")
                if len(f) < 13 or f[4] != "CDS":
                    continue
                rep, mod = f[12].strip(), (f[11] or "").strip()
                if not rep:
                    continue
                reps.add(rep)
                if mod:
                    mods[mod] += 1
                    per[mod].add(rep)
    #  "Own" means this module's rep contigs, so it has to be measured against
    #  the module under evaluation -- not against each row's own module, which
    #  is self-consistent by construction and would call every rep "own".
    #  The module under evaluation is the one most rows routed to.
    me = mods.most_common(1)[0][0] if mods else None
    own = {r for r in reps if me and r.split(".")[0] == me}
    by_module = {m: {"own": len({r for r in rs if r.split(".")[0] == m}),
                     "all": len(rs)}
                 for m, rs in per.items()}
    return {"module": me, "own": len(own), "all": len(reps),
            "by_module": by_module}


def report_gto(ex, seqs, work, out):
    """Same report as report(), read from the GTOs so specials are included.

    Module and feature come from family_assignments, which both the PSSM pass
    and the special passes fill in: 'HIV2.NEF.9' from a profile, 'HIV2.REV'
    from the splice caller. The fourth element names the program, so a feature
    can be attributed to the pass that called it.

    The flat path read its 'flags' out of column 13, which is the reference
    contig, not a flag -- every previous coverage.json carries a flags block
    that is really a tally of which rep contig routed how many genomes. Here
    the flags are the real feature_quality_flags from the Quality GTOs.
    """
    annod = os.path.join(work, "Anno_GTOs")
    quald = os.path.join(work, "Quality_GTOs")
    unrouted, no_calls, not_annotated = [], [], []
    per_mod = collections.Counter()
    feats, flags = collections.Counter(), collections.Counter()
    per_mod_feat = collections.defaultdict(collections.Counter)
    by_caller = collections.Counter()
    rows = []

    #  Exact names only. A glob of "<id>*" is wrong twice here: Anno_GTOs also
    #  holds <id>.stdout.txt and <id>.stderr.txt, which parse as nothing, and
    #  genome ids are prefixes of each other -- 11665.150* also matches
    #  11665.1505. Both failures look identical downstream: "UNROUTED".
    def gto_for(d, g):
        for pat in (g + ".anno.gto", g + ".qual.gto", g + ".gto", g + ".ann.gto"):
            p = os.path.join(d, pat)
            if os.path.exists(p) and os.path.getsize(p) > 0:
                return p
        return None

    for g in ex:
        p = gto_for(annod, g) or gto_for(quald, g)
        if not p:
            unrouted.append(g); continue
        try:
            d = json.load(open(p))
        except Exception:
            unrouted.append(g); continue
        mod = None; calls = []
        for f in d.get("features", []) or []:
            fam = (f.get("family_assignments") or [[None, "", "", ""]])[0]
            key = (fam[1] or "") if len(fam) > 1 else ""
            if not key:
                continue
            #  TWO SHAPES, and only one of them puts the module in fam[1].
            #
            #  The PSSM pass writes ['LOWVAN', '<Module>.<KEY>.<n>', ...].
            #  The special passes -- transcript edit, splice -- write
            #  ['<Module>', '<KEY>', ...]: the module is in fam[0] and the key
            #  carries NO dot. Partitioning fam[1] is correct for the first and
            #  silently wrong for the second, taking the KEY for the module
            #  name. Measured on Arteriviridae, 21 Nov 2026: 563 of 612 genomes
            #  were filed under four "modules" called ORF1AB, NSP9, ORF1AN and
            #  ORF1ATF, which do not exist, leaving 49 under the real one.
            #  Nothing errored -- per_module simply described a module layout
            #  the build does not have, and gen_facts then reported 49 routed
            #  out of 612.
            fam0 = str(fam[0]) if fam and fam[0] else ""
            if fam0 and fam0 != "LOWVAN":
                m0, rest = fam0, ""
            else:
                #  feature = everything between the module and a trailing
                #  numeric profile id; bits[1] truncated
                #  "Erythroparvovirus.7.5K.1" to "7". Leftover profile ids are
                #  compound: "NP1.3_1".
                m0, _, rest = key.partition(".")
                head, dot, tail = rest.rpartition(".")
                if dot and tail.replace("_", "").isdigit():
                    rest = head
            mod = m0 or mod
            gene = dict(f.get("alias_pairs") or []).get("gene")
            calls.append(gene or (rest.lower() if rest else key))
            if len(fam) > 3 and fam[3]:
                by_caller[fam[3]] += 1
        #  A GTO that exists and parses means the genome WAS routed and
        #  annotated; it just came out with nothing above threshold. That is
        #  not the same as unrouted, where no rep contig matched at all, and
        #  merging the two hides a profile problem inside a routing number.
        #  Only gto_for() returning nothing is unrouted -- see the flat path.
        if not calls:
            #  A FEATURE-LESS GTO IS NOT EVIDENCE OF ROUTING. The comment
            #  above was written when the only way to reach this branch was a
            #  genome that routed and scored nothing: an unrouted genome used
            #  to leave a ZERO-BYTE GTO, because the transcript-edit and
            #  splice stages treated a feature-less genome as fatal and took
            #  the chain down with exit 255. Both stages now pass such a
            #  genome through untouched (the right fix: a routed genome with
            #  nothing above threshold must not be indistinguishable from an
            #  unrouted one), and the side effect is that EVERY unrouted
            #  genome now arrives here with a parsable, empty GTO.
            #
            #  Measured on Circoviridae, 1 Dec 2026: this reported 0 unrouted
            #  and 290 "routed, nothing called" where the truth is 283
            #  unrouted, 6 routed with nothing above threshold, and 1 never
            #  offered to routing at all -- a 1,803 nt contig refused on the
            #  300-35000 length gate. A 29.5% routing miss had been reported
            #  as a 0% one. The module name is useless as a discriminator
            #  here because it is read off the family assignments, which a
            #  feature-less GTO does not have.
            #
            #  The annotator's own stderr is what separates them, exactly as
            #  on the flat path: "No matching reference contigs" is a real
            #  routing miss, the no_features_called sentinel line is a profile
            #  result, and anything else never reached routing.
            why = ""
            for cand in (os.path.join(annod, g + ".stderr.txt"),
                         os.path.join(quald, g + ".stderr.txt"),
                         os.path.join(annod, g + ".NOCALL")):
                if os.path.exists(cand):
                    why = open(cand, errors="replace").read()
                    break
            if "No matching reference contigs" in why:
                unrouted.append(g)
                continue
            if "No features called" not in why:
                not_annotated.append(
                    (g, why.strip().splitlines()[-1].strip()
                     if why.strip() else "no stderr captured"))
                continue
            #  The sentinel line names the module it routed to, and that is
            #  the only place it survives: the genome has no feature to carry
            #  a family assignment, so `mod` is None and the genome would be
            #  filed under "(none)" beside the unrouted ones it is not.
            if mod is None:
                m = re.search(r"recorded the (\S+) match", why)
                if m:
                    mod = m.group(1)
            no_calls.append(g)
            per_mod[mod or "(none)"] += 1
            rows.append({"genome": g, "len": sum(map(len, seqs[g])),
                         "module": mod, "n_calls": 0, "calls": []})
            continue
        per_mod[mod or "(none)"] += 1
        for c in calls:
            feats[c] += 1
            per_mod_feat[mod or "(none)"][c] += 1
        rows.append({"genome": g, "len": sum(map(len, seqs[g])), "module": mod,
                     "n_calls": len(calls), "calls": sorted(set(calls))})

    good = poor = 0
    for q in sorted(glob.glob(os.path.join(quald, "*"))):
        if os.path.isdir(q):
            continue
        try:
            d = json.load(open(q))
        except Exception:
            continue
        qa = d.get("genome_quality") or (d.get("quality") or {}).get("genome_quality")
        if str(qa).lower().startswith("good"):
            good += 1
        else:
            poor += 1
        for f in d.get("features", []) or []:
            for fl in f.get("feature_quality_flags") or []:
                flags[fl] += 1

    res = {"exemplars": len(ex), "unrouted": unrouted,
           "not_annotated": [{"genome": g, "stderr": w} for g, w in not_annotated],
           "routed_no_calls": no_calls, "per_module": dict(per_mod),
           "features": dict(feats),
           "per_module_features": {k: dict(v) for k, v in per_mod_feat.items()},
           "flags": dict(flags), "rows": rows,
           #  The feature tables land in a different subdirectory depending on
           #  which runner produced them: "ann" for the exemplar work dir that
           #  evaluate_coverage builds itself, "tbl"/"anno" for a full coverage
           #  run. Naming only two of the three silently returned zero
           #  references used, and the page then printed "of which 0 were used
           #  by the exemplar set" -- the exact wrong number this field was
           #  added to fix. Look in all of them; a missing one globs to
           #  nothing and costs nothing.
           "refs_used": scan_refs([os.path.join(work, d)
                                   for d in ("ann", "tbl", "anno", "Anno_GTOs")]),
           "genome_quality": {"good": good, "poor": poor},
           "calls_by_program": dict(by_caller),
           "source": "GTO pipeline -- special features included"}
    json.dump(res, open(out, "w"), indent=1)
    #  The denominator is the SCORED exemplars, not all of them. A genome the
    #  annotator never offered to routing cannot be a routing miss either way,
    #  and leaving it in the bottom of the fraction makes the module look
    #  better than it is.
    scored = len(ex) - len(not_annotated)
    print("\n  %d exemplars | %d routed | %d UNROUTED (%.1f%% of %d scored)"
          % (len(ex), scored - len(unrouted), len(unrouted),
             100.0 * len(unrouted) / max(scored, 1), scored))
    if not_annotated:
        print("  %d NOT ANNOTATED -- never reached routing:" % len(not_annotated))
        for g, w in not_annotated[:8]:
            print("    %-16s %s" % (g, w))
    if no_calls:
        print("  %d routed but called NOTHING: %s"
              % (len(no_calls), ", ".join(no_calls[:8])
                 + (" ..." if len(no_calls) > 8 else "")))
    if by_caller:
        print("  calls by program:")
        for k, v in sorted(by_caller.items(), key=lambda x: -x[1]):
            print("    %-40s %d" % (k, v))
    print("  genome quality: %d good, %d poor" % (good, poor))
    print("  wrote %s" % out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contigs", required=True, help="directory of per-genome contig files")
    ap.add_argument("--repo", required=True)
    ap.add_argument("--work", default="coverage_eval")
    ap.add_argument("--max-ambiguous", type=float, default=0.01,
                    help="exclude genomes whose non-ACGT fraction exceeds this "
                         "BEFORE clustering (default 0.01). Pass a value above "
                         "1 to disable the gate entirely.")
    ap.add_argument("--pident", type=float, default=0.95)
    ap.add_argument("--cov", type=float, default=0.80)
    ap.add_argument("--min-complete", type=int, default=0,
                    help="completeness floor in bases. Default 0 means take it "
                         "per module from the JSON's declared segment min_len, "
                         "which is the only correct choice for a taxon with "
                         "segmented members -- see --json.")
    ap.add_argument("--json", default=None,
                    help="module JSON, for per-module completeness thresholds and "
                         "special-feature detection. DEFAULTS to <repo>/Viral_PSSM.json, "
                         "which is always present; pass a path only to override it.")
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--out", default="coverage.json")
    ap.add_argument("--taxon", default=None,
                    help="taxon name, passed to New-annotate-viral-taxon.pl")
    ap.add_argument("--gto-retries", type=int, default=3,
                    help="rounds of sequential retry for exemplars whose "
                         "Contig GTO came back empty (ID-server 403).")
    ap.add_argument("--gto-cache", default=None,
                    help="directory of saved Contig GTOs, reused across audits "
                         "so rast-create-genome runs once per genome (default: "
                         "<contigs>.contig_gtos; 'none' to disable)")
    ap.add_argument("--no-special", action="store_true",
                    help="force the flat feature-table path even when the JSON "
                         "declares spliced or transcript-edited features. The "
                         "report then CANNOT contain them -- only use this when "
                         "the BV-BRC dev kit is unavailable.")
    args = ap.parse_args()

    #  CHECK --out BEFORE DOING THE WORK. It takes a file path, and the only
    #  thing that ever noticed a directory there was the final json.dump, which
    #  raises IsADirectoryError after every exemplar has been clustered,
    #  annotated and scored. `--out coverage` cost a full 617-genome pass.
    if os.path.isdir(args.out):
        raise SystemExit("--out is a FILE path and %r is a directory; "
                         "try %s/coverage.json" % (args.out, args.out.rstrip("/")))

    work = os.path.abspath(args.work)
    fa, seqs = stage(args.contigs, work)

    #  GATE ON AMBIGUITY BEFORE CLUSTERING.
    #
    #  A genome that is mostly N does not belong in module development at all.
    #  The resolved-bases floor below stops it clearing the floor on padding,
    #  but that is too late: a padded genome still clusters, can still be
    #  chosen to REPRESENT its cluster, and still manufactures feature flags
    #  that read as module defects.
    #
    #  Measured on Orthoherpesviridae, 8 Dec 2026. Lymphocryptovirus came back
    #  2 good / 967 poor with 1,460 "feature is too short" flags. Genome
    #  10376.10363 is 45% non-ACGT, and its major capsid call was 1,005 aa
    #  against a 1,296-1,463 window with 284 X residues in it -- a statement
    #  about the assembly, not about the profile. The module median was 5.5%
    #  ambiguous and 61% of its genomes were over 1%.
    #
    #  The same cut removes 56% of Simplexvirus and 52% of Rhadinovirus, the
    #  two other modules whose audits were both slowest and worst-behaved, and
    #  takes the family from 5,622 genomes to 3,627. Losing a third of the
    #  dump is not a cost: those genomes were producing flags that had to be
    #  investigated and discarded one at a time.
    #
    #  The threshold is deliberately strict. 1% of a 150 kb herpesvirus genome
    #  is still 1,500 unresolved bases, which is 500 codons -- more than enough
    #  to truncate a real gene.
    dropped_amb = []
    if args.max_ambiguous is not None:
        keep = {}
        for gid, ss in seqs.items():
            tot = sum(len(x) for x in ss)
            res = sum(len(RESOLVED_SUB("", x)) for x in ss)
            frac = (tot - res) / tot if tot else 1.0
            if frac <= args.max_ambiguous:
                keep[gid] = ss
            else:
                dropped_amb.append((gid, frac))
        if dropped_amb:
            print("  %d genome(s) over %.1f%% ambiguous bases, EXCLUDED before "
                  "clustering (worst %.1f%%)"
                  % (len(dropped_amb), 100 * args.max_ambiguous,
                     100 * max(f for _g, f in dropped_amb)))
            with open(os.path.join(work, "excluded_ambiguous.tsv"), "w") as fh:
                fh.write("genome\tambiguous_fraction\n")
                for gid, f in sorted(dropped_amb, key=lambda x: -x[1]):
                    fh.write("%s\t%.4f\n" % (gid, f))
        if not keep:
            raise SystemExit("every genome is over the ambiguity ceiling; "
                             "raise --max-ambiguous or check the dump")
        seqs = keep
        fa = restage(seqs, work)

    members = cluster(fa, work, args.pident, args.cov, args.threads)

    #  A single completeness floor is wrong the moment the taxon contains a
    #  segmented member. Rhabdoviridae looked like it had no complete
    #  Dichorhavirus genome anywhere in BV-BRC -- 23 clusters, all "partial".
    #  They are complete: Dichorhavirus is bisegmented and its segments are
    #  5310-7371 bases, so a 10 kb floor excluded the entire genus by
    #  construction and the evaluation would have silently said nothing about
    #  a module that ships 26 profiles.
    #
    #  So take the floor from each module's own declared segment min_len.
    floors = {}
    specials = {}
    circular = []
    #  BOTH PROTECTIONS BELOW USED TO BE GATED ON AN OPTIONAL FLAG, so omitting
    #  --json silently disabled the per-module completeness floor AND the
    #  special-feature route -- the second of which this file's own comment
    #  calls out as the thing that must never happen quietly. The default floor
    #  then stood in for the measured one, and `specials` stayed empty, so
    #  use_gto was False and the "special:" lines never printed. There was no
    #  warning, because the warning is inside the branch that did not run.
    #
    #  Measured on Arteriviridae, 19 Nov 2026: a 612-genome exemplar run
    #  reported 23 features at 93-100% and NOT ONE of ORF1ab, ORF1aTF, ORF1aN
    #  or nsp9. pp1ab is produced by essentially every complete arterivirus
    #  genome in the panel. The report was not wrong about what it measured; it
    #  measured four declared features' coverage as absent and said nothing.
    #
    #  The repo always carries Viral_PSSM.json at a known path, so default to
    #  it. --json now overrides rather than enables.
    if not args.json:
        cand = os.path.join(os.path.abspath(args.repo), "Viral_PSSM.json")
        if os.path.exists(cand):
            args.json = cand
            print("  module JSON: %s (default)" % cand)
    if args.json and os.path.exists(args.json):
        j = json.load(open(args.json))
        for m, b in j.items():
            segs = b.get("segments") or {}
            if segs:
                #  THE FLOOR MUST BE THE SUM, BECAUSE THAT IS WHAT THE
                #  ANNOTATOR USES.
                #
                #  New-annotate-viral-taxon.pl derives its own admission window
                #  by SUMMING min_len and max_len over every declared segment,
                #  and writes anything outside it to <taxon>.rejected WITHOUT
                #  ANNOTATING IT. Taking min() here admits genomes the
                #  annotator will refuse, and this script then scores them as
                #  UNROUTED -- a coverage failure invented by the audit itself.
                #
                #  Measured on Orthocurvulavirus, 21 Dec 2026. The module is
                #  bipartite: RdRp segment 1750-2500, capsid segment 1520-2150,
                #  so min() gives 1520 and the sum gives 3270. Nine of the 30
                #  exemplars were single-segment deposits 1089-3120 nt. All
                #  nine passed this floor, all nine were rejected unannotated,
                #  and the report read "9 UNROUTED (30.0%)" for a module with
                #  ZERO routing failures. Two of the nine were the module's own
                #  rep contigs, which is how the figure was caught.
                #
                #  For a single-segment module min() == sum(), so this was
                #  invisible until a multipartite taxon was audited.
                floors[m] = sum(v["min_len"] for v in segs.values())
            sp = sorted(k for k, e in (b.get("features") or {}).items()
                        if e.get("special"))
            if sp:
                specials[m] = sp
            if any((v.get("replicon_geometry") or "").lower() == "circular"
                   for v in segs.values()):
                circular.append(m)
    #  This function annotates with annotate(), the flat-feature-table path,
    #  which cannot represent a special feature at all -- see the long comment
    #  above annotate_gto(). If the JSON declares any, say so loudly rather
    #  than silently reporting 0% for them. Togaviridae's TF is called on 293
    #  of 381 genomes by the full pipeline and appears nowhere in this report.
    #
    #  THIS USED TO BE A WARNING AND NOTHING ELSE.
    #
    #  It printed the list and then ran the flat path anyway, so every coverage
    #  audit of a module with a special feature reported that feature at zero
    #  without ever saying zero -- it simply was not a row. The lentivirus
    #  audit of 25 Oct measured HIV2 and EIAV with REV and TAT missing, and the
    #  warning scrolled past in a log. A warning that does not change what the
    #  program does is a comment addressed to no one.
    #
    #  So the declaration now decides the route: if any module in scope
    #  declares a special feature, annotation goes through the GTO pipeline,
    #  which pipes annotate_by_viral_pssm-GTO.pl into
    #  get_transcript_edited_features.pl and get_splice_variant_features.pl.
    #  --no-special restores the old behaviour and says loudly what it costs.
    #
    #  A CIRCULAR MODULE NEEDS THE SAME ROUTE, FOR A DIFFERENT REASON.
    #
    #  fold_circular() is only reachable from the GTO branch, so a circular
    #  module that declares no special feature took the flat path and was
    #  never folded. The annotator doubles a circular contig to find genes
    #  across the origin, and with nothing folding them back every feature is
    #  reported TWICE. Measured on Kolmioviridae, 25 Nov 2026: 660 exemplars,
    #  three features, and 1,240 / 1,273 / 1,234 calls -- 1.9 per genome where
    #  there is one gene. The report looked healthy; 100% routed, every
    #  feature called. Nothing said "doubled", and the only visible symptom
    #  was a call count slightly under twice the genome count.
    #
    #  Hepadnaviridae did not hit this because it declares special features
    #  and so took the GTO route anyway. The geometry, not the feature list,
    #  is what decides whether the fold is needed.
    use_gto = bool(specials or circular) and not args.no_special
    if circular:
        print()
        print("    %-24s circular: %s"
              % (", ".join(sorted(circular)), "folding required"))
        if use_gto:
            print("  -> annotating via the GTO pipeline so the fold can run.")
        else:
            print("  WARNING: --no-special given on a CIRCULAR module. Nothing")
            print("  will fold the doubled contig and every feature will be")
            print("  counted twice.")
    if specials:
        print()
        for m, sp in sorted(specials.items()):
            print("    %-24s special: %s" % (m, ", ".join(sp)))
        if use_gto:
            print("  -> annotating via the GTO pipeline so these are measured.")
        else:
            print("  WARNING: --no-special given. These features are called by an")
            print("           external program and CANNOT appear in this report.")
            print("           Their coverage here is not low -- it is absent.")
        print()
    default_floor = args.min_complete or (min(floors.values()) if floors else 10000)
    if floors:
        print("  completeness floor per module: %s"
              % ", ".join("%s=%d" % kv for kv in sorted(floors.items())))
    print("  floor applied to genomes of unknown module: %d" % default_floor)

    #  THE FLOOR MEASURES RESOLVED BASES, NOT CONTIG LENGTH.
    #
    #  A completeness floor exists to keep partial genomes out of the audit,
    #  and a run of N is not sequence: it is the absence of sequence written
    #  down at full length. Counting it lets a genome clear the floor on
    #  padding, and the audit then scores the deposit's sequencing quality
    #  instead of the module.
    #
    #  Measured on Alphapapillomavirus, 25 Nov 2026: 1,418 of 1,536 staged
    #  exemplars carried non-ACGT bases and 1,340 genomes came back poor for
    #  ambiguity alone -- 1,354 poor against 109 good, where the other nine
    #  papilloma modules were at or near 100% good. One exemplar was 3,562
    #  ambiguous bases of 7,465 (48%) and cleared a 7,000 bp floor. Restricted
    #  to the 123 exemplars with no ambiguity flag, the same module was 112
    #  clean and 11 feature-flagged -- in line with the other nine. The module
    #  was never the finding; the clinical HPV dump was.
    #
    #  Ambiguity is also not a harmless dilution. An N run inside a CDS stops
    #  the tblastn extension, so these genomes manufacture "feature is too
    #  short" flags: the feature-flag rate was 245/1,340 among ambiguous
    #  genomes against 11/123 among clean ones.
    #
    #  So resolve first, then compare. Exemplar choice follows the same
    #  measure, so a cluster is represented by its best-resolved member rather
    #  than its longest padded one.
    def resolved(gid):
        return sum(len(RESOLVED_SUB("", s)) for s in seqs.get(gid, []))

    ex, partial_only = [], 0
    for _rep, mems in members.items():
        cand = [m for m in mems if resolved(m) >= default_floor]
        if not cand:
            partial_only += 1
            continue
        ex.append(max(cand, key=resolved))
    ex.sort()
    print("  %d exemplar(s); %d cluster(s) below every floor, skipped"
          % (len(ex), partial_only))
    print("  floor measured on resolved (ACGT) bases, not contig length")

    repo = os.path.abspath(args.repo)
    if use_gto:
        exd, meta = stage_exemplars(ex, seqs, work)
        cache = None if args.gto_cache == "none" else (
            os.path.abspath(args.gto_cache) if args.gto_cache
            else default_gto_cache(args.contigs))
        print("  contig GTO cache %s: %d of %d exemplar(s) already built"
              % (cache, seed_contig_gtos(ex, work, cache), len(ex)), flush=True)
        try:
            annotate_gto(exd, meta, work, repo, args.taxon, args.threads)
        finally:
            #  Save even if the run dies, so the next one starts further on.
            print("  contig GTO cache: %d new" % save_contig_gtos(ex, work, cache),
                  flush=True)
        #  RETRY THE ID-SERVER 403s.
        #
        #  rast-create-genome registers a genome id, and the service rate
        #  limits on concurrency by answering **403 Forbidden**, not 429 --
        #  so the failure reads like an expired token and is not one.
        #  New-annotate-viral-taxon.pl has no retry: it leaves a zero-byte
        #  Contig GTO, the annotation pipeline runs on nothing, and the
        #  genome surfaces downstream as "UNROUTED". The genus half of the
        #  26 Oct lentivirus audit lost 23 of 101 exemplars that way, with a
        #  token good for another 3,315 hours; re-running one of them by hand
        #  failed once and then succeeded twice.
        #
        #  So retry the failures sequentially. --threads 1 is the point: the
        #  limit is on concurrency, and make_gto.py found that even 4 was
        #  enough to lose 89 of 120 genomes on Trivirinae.
        for rnd in range(1, args.gto_retries + 1):
            bad = [g for g in ex if not gto_ok(work, g)]
            if not bad:
                break
            print("  retry %d/%d: %d exemplar(s) have no annotation"
                  % (rnd, args.gto_retries, len(bad)), flush=True)
            time.sleep(min(30 * rnd, 120))
            rexd, rmeta = stage_exemplars(bad, seqs, work,
                                          sub="ex_retry%d" % rnd,
                                          meta_name="retry%d.metadata" % rnd)
            try:
                annotate_gto(rexd, rmeta, work, repo, args.taxon, 1)
            except SystemExit as e:
                print("  retry %d did not complete: %s" % (rnd, e))
        n_retry_saved = save_contig_gtos(ex, work, cache)
        if n_retry_saved:
            print("  contig GTO cache: %d more from the retries" % n_retry_saved)
        still = [g for g in ex if not gto_ok(work, g)]
        if still:
            print("  %d exemplar(s) still unannotated after %d retries: %s"
                  % (len(still), args.gto_retries, ", ".join(still[:10])))
        fold_circular(work, repo)
        report_gto(ex, seqs, work, args.out)
    else:
        outd = annotate(ex, seqs, work, repo, args.threads)
        report(ex, seqs, outd, args.out)


def report(ex, seqs, outd, out):
    unrouted, no_calls, not_annotated = [], [], []
    per_mod, feats, flags = collections.Counter(), collections.Counter(), collections.Counter()
    per_mod_feat = collections.defaultdict(collections.Counter)
    quality = collections.Counter()
    rows = []
    for g in ex:
        tbl = os.path.join(outd, g + ".feature.tbl")
        #  FOUR outcomes, not three. A table that is absent or ZERO BYTES
        #  means the annotator produced nothing at all for this genome -- it
        #  never got as far as routing, so it is not "unrouted", and the
        #  reason is in its stderr rather than in the rep contigs.
        #
        #  Measured on Adenoviridae, 3 Nov 2026: the sweep reported "297
        #  UNROUTED (50.6%)" and every one of the 297 had an empty table,
        #  because annotate_by_viral_pssm.pl had refused them on a hard-coded
        #  35000 contig-length ceiling before routing. The list included
        #  10535.479 -- the genome Mastadenovirus.1.dna was BUILT FROM, which
        #  cannot fail to route. Folded into the routing number it reads as a
        #  rep-contig problem and sends you looking in the wrong place.
        #
        #  An empty table has TWO causes and they belong in different columns.
        #  "No matching reference contigs with bit score greater than N" is a
        #  real routing miss -- the genome was offered to the rep contigs and
        #  none matched -- and must stay in `unrouted`, where it is actionable.
        #  Anything else (the length gate, a crash) never reached routing.
        #  annotate() writes that stderr to <id>.NOCALL; it is the only thing
        #  that separates them, so a missing NOCALL is NOT assumed benign.
        if not os.path.exists(tbl) or os.path.getsize(tbl) == 0:
            why = ""
            nc = os.path.join(outd, g + ".NOCALL")
            if os.path.exists(nc):
                why = open(nc, errors="replace").read()
            if "No matching reference contigs" in why:
                unrouted.append(g)
            else:
                not_annotated.append((g, why.strip().splitlines()[-1] if why.strip() else "no stderr captured"))
            continue
        mod = None; calls = []; sentinel = False
        for line in open(tbl, errors="replace"):
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            #  Column 5 is the feature type. The annotator writes one sentinel
            #  row per genome it routed but could call nothing in: type
            #  "no_features_called", an empty feature name in column 7, length
            #  0, and the reason in the last column. Appending column 7 from it
            #  gives the genome a phantom call named "" AND keeps it out of the
            #  `if not calls` branch below, so a genome with nothing called
            #  reads as a genome with one call. Two Erythroparvovirus exemplars
            #  did exactly that, and the only visible trace was a feature named
            #  "" in the histogram.
            mod = f[11] or mod
            if f[4] != "CDS":
                if f[4] == "no_features_called":
                    sentinel = True
                continue
            #  COLUMN 7 IS NO LONGER THE FEATURE NAME. The annotator now
            #  leaves it blank and names the winning profile in column 17
            #  ("<Module>.<KEY>.<n>.pssm"), with the annotation string in 18.
            #  `calls.append(f[6])` therefore filed every CDS under "" --
            #  measured on AnguillidHerpesvirus, 20 Dec 2026: 1,812 calls over
            #  15 exemplars, all under a single empty feature name, so the
            #  coverage report named no feature at all and gen_facts had
            #  nothing to tabulate. Fall back to the profile column and reduce
            #  it to the same lowercase key the GTO path emits.
            name = f[6]
            if not name and len(f) > 16 and f[16]:
                prof = f[16].strip()
                if prof.endswith(".pssm"):
                    prof = prof[:-5]
                _m, _d, rest = prof.partition(".")
                head, dot, tail = rest.rpartition(".")
                if dot and tail.replace("_", "").isdigit():
                    rest = head
                name = rest.lower() or prof
            calls.append(name)
        #  Three outcomes, not two. A genome that no rep contig matched is
        #  UNROUTED. A genome that routed but whose every profile fell below
        #  threshold is a different animal -- the module reached it and had
        #  nothing to say -- and calling that "unrouted" hides a profile
        #  problem behind a routing one. The annotator distinguishes them with
        #  the no_features_called sentinel, so keep the distinction.
        if not calls:
            if sentinel:
                no_calls.append(g)
                per_mod[mod or "(none)"] += 1
                rows.append({"genome": g, "len": sum(map(len, seqs[g])),
                             "module": mod, "n_calls": 0, "calls": []})
            else:
                unrouted.append(g)
            continue
        per_mod[mod or "(none)"] += 1
        for c in calls:
            feats[c] += 1
            per_mod_feat[mod or "(none)"][c] += 1
        rows.append({"genome": g, "len": sum(map(len, seqs[g])), "module": mod, "n_calls": len(calls),
                     "calls": sorted(set(calls))})
    res = {"exemplars": len(ex), "unrouted": unrouted,
           "not_annotated": [{"genome": g, "stderr": w} for g, w in not_annotated],
           "routed_no_calls": no_calls, "per_module": dict(per_mod),
           "features": dict(feats),
           "per_module_features": {k: dict(v) for k, v in per_mod_feat.items()},
           "flags": dict(flags), "rows": rows,
           "refs_used": scan_refs([outd])}
    json.dump(res, open(out, "w"), indent=1)
    scored = len(ex) - len(not_annotated)
    print("\n  %d exemplars | %d routed | %d UNROUTED (%.1f%% of %d scored)"
          % (len(ex), scored - len(unrouted), len(unrouted),
             100.0 * len(unrouted) / max(scored, 1), scored))
    if not_annotated:
        print("  %d NOT ANNOTATED -- empty feature table, the annotator "
              "produced nothing.\n"
              "     This is NOT a routing result and is excluded from the "
              "percentage above.\n"
              "     It is a defect in the annotator or its inputs, not in the "
              "rep contigs.\n     %s"
              % (len(not_annotated),
                 "\n     ".join("%s: %s" % (g, w) for g, w in not_annotated[:6])
                 + ("\n     ..." if len(not_annotated) > 6 else "")))
    if no_calls:
        print("  %d routed but called NOTHING: %s"
              % (len(no_calls), ", ".join(no_calls[:8])
                 + (" ..." if len(no_calls) > 8 else "")))
    print("  wrote %s" % out)


if __name__ == "__main__":
    sys.exit(main())
