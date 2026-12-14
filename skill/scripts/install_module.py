#!/usr/bin/env python3
"""Install a built LowVan module into a Viral_Annotation checkout.

Reads a module working directory and writes the four things the annotator
actually loads:

    Viral_PSSM.json                       <- module block merged in
    Viral-PSSMs/<Module>.pssms/<FEAT>/    <- the PSSMs
    Viral-Rep-Contigs/<Module>.<n>.dna    <- BLASTn routing subjects
    PSSM-Alignments/<Module>/<FEAT>/      <- alignments (housekeeping; unused at runtime)

Expected working-directory layout:

    <workdir>/
      *_Viral_PSSM.json                  one or more module blocks
      Alignments/<Module>/<FEAT>/pssms/<Module>.<FEAT>.<n>.pssm
      Alignments/<Module>/<FEAT>/corrected_alis/<n>.fa
      Rep-Contigs/<Module>.<n>.dna

Validation runs first and refuses to install a module whose JSON and PSSMs
disagree, because a feature declared in the JSON with no PSSM behind it is
silently never called, and a PSSM with no JSON entry is silently never loaded.

    python3 install_module.py --workdir . --repo ~/Viral_Annotation
    python3 install_module.py --workdir . --repo ~/Viral_Annotation --check
"""

import argparse
import glob
import json
import os
import re
import shutil
import sys
from collections import OrderedDict

from json_canon import dumps as canon_dumps


def find_module_json(workdir):
    cands = [p for p in glob.glob(os.path.join(workdir, "*_Viral_PSSM.json"))
             if os.path.basename(p) != "Viral_PSSM.json"]
    if not cands:
        sys.exit("no *_Viral_PSSM.json found in %s" % workdir)
    if len(cands) > 1:
        sys.exit("several module JSONs found; pass --json: %s" % ", ".join(cands))
    return cands[0]


def scan_pssms(workdir, module):
    """{feature_key: [pssm paths]} for one module."""
    out = {}
    base = os.path.join(workdir, "Alignments", module)
    if not os.path.isdir(base):
        return out
    for feat in sorted(os.listdir(base)):
        pdir = os.path.join(base, feat, "pssms")
        if os.path.isdir(pdir):
            hits = sorted(glob.glob(os.path.join(pdir, "*.pssm")))
            if hits:
                out[feat] = hits
    return out


def unassigned_pool(workdir, floor=5):
    """Strings still unassigned at or above the member floor.

    The last gate before a module ships. UNASSIGNED_TRACKING.tsv records the
    proteins no rule bound and no clustering claimed; a string in there with
    several occurrences is a real lineage-specific protein the module does not
    call, not a singleton. Velarivirus, Ampelovirus and Closterovirus each
    shipped with such a pool untouched -- Velarivirus with 125 strings, topped
    by `putative transmembrane protein` x43 -- because an unclustered pool
    leaves exactly the evidence an empty one does.

    Reported, not fatal: a genuinely tabled accessory set is a curator's call.
    But it is said out loud at install time, every time.
    """
    p = os.path.join(workdir, "collections", "UNASSIGNED_TRACKING.tsv")
    if not os.path.exists(p):
        return None
    #  GATE ON UNIQUE UNCALLED SEQUENCES WHEN THE FILE REPORTS THEM. The
    #  old two-column file carried a deposit count only, and gating on it
    #  overstates the pool in both of the ways found in Adenoviridae
    #  pre-flight: 16 deposits of Barthadenovirus `core protein 2` are ONE
    #  sequence, and 16 of the 21 `E3 19.4K` sequences are byte-identical to
    #  members already in `E3_CR1A`. Fall back to the deposit count for a
    #  file written by an older engine, and say which column was used.
    big, col = [], "deposits"
    with open(p) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = (hdr.index("not_already_called")
               if "not_already_called" in hdr else 0)
        if idx:
            col = "uncalled sequences"
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= idx:
                continue
            try:
                n = int(f[idx])
            except ValueError:
                continue
            if n >= floor:
                big.append((n, f[-1]))
    return sorted(big, reverse=True), col


def validate(workdir, mod_json):
    """Return {module: pssms} for installable modules, printing every problem."""
    ok, problems = {}, []

    pool, poolcol = unassigned_pool(workdir) or ([], "deposits")
    if pool:
        print("  UNASSIGNED POOL: %d string(s) at >= 5 %s were never "
              "clustered" % (len(pool), poolcol))
        for n, a in pool[:6]:
            print("      %-5d %s" % (n, a[:58]))
        if len(pool) > 6:
            print("      ... and %d more" % (len(pool) - 6))
        print("      These are not singletons. Run filter_unchar.py and declare "
              "each group\n      that reaches the floor, or record the decision "
              "to table them.\n")
    for module, block in mod_json.items():
        feats = set(block.get("features", {}))
        pssms = scan_pssms(workdir, module)
        #  A BUILD DIRECTORY THAT IS NOT A FEATURE DOES NOT SHIP.
        #
        #  A feature built from several collections keeps its sources on disk
        #  as the build record -- Orthohepadnavirus P17 is merged from P17_A
        #  and P17_NONA by merge_feature_profiles.py, and those two stay in
        #  Alignments/ and in collections/ so both audits still see them.
        #  They are NOT features: the module JSON names only P17, and shipping
        #  their profiles put three PSSMs in the runtime that no feature
        #  references. Dead weight at best, and a trap at worst -- the day
        #  someone adds the name back to the JSON they silently activate and
        #  cross-call the merged feature, which is the exact failure the merge
        #  exists to prevent.
        extra = sorted(set(pssms) - feats)
        if extra:
            print("  not features in %s, left in the workdir: %s"
                  % (module, ", ".join("%s (%d profile(s))" % (f, len(pssms[f]))
                                       for f in extra)))
            for f in extra:
                del pssms[f]
        built = set(pssms)

        # A feature declared with "special" is called by an external program
        # (transcript_edit / splice), so it legitimately has no PSSM.
        special = {f for f in feats if block["features"][f].get("special")}
        #  A feature that takes its coordinates from a NEIGHBOUR'S PSSM match
        #  has no profiles of its own and is not missing. annotate_by_viral_pssm.pl
        #  calls these through non_pssm_partner: the partner declares the
        #  partnership and the derived feature declares `begin`/`end` with a
        #  pssm name, a START/STOP anchor and an offset. Pestiviridae NS2 is the
        #  first of them -- it is cut from p7's C-terminus to the residue before
        #  NS3's N-terminal Gly, the Gly1590 of the conserved Arg1589-Gly1590
        #  site -- and without this the installer reported it as "DECLARED BUT
        #  UNBUILT -> would never be called", which is the opposite of true.
        #  The segments block must be {name: {min_len, max_len, replicon_geometry}}.
        #  viral_genome_quality.pl dereferences it as a hash, so a bare scalar
        #  kills quality scoring on EVERY genome with
        #      Can't use string ("1") as a HASH ref ... line 302
        #  while annotation itself succeeds -- so the module looks built and
        #  scores nothing. --check passed this shape until now.
        #  NOTE: essentiality cannot be checked here. The right test is the
        #  fraction of GENOMES carrying the feature, and this script only sees
        #  collections. A collection-size proxy was tried and did not work --
        #  Closterovirus P13 holds 66 sequences against POLY's 187, well above
        #  any sensible threshold, yet appears on 9.5% of genomes. The check
        #  lives in run_gto_eval.py, which has the panel.
        segs = block.get("segments")
        if not isinstance(segs, dict) or not segs:
            print("       segments block is missing or not an object")
            problems.append((module, "segments-missing", []))
        else:
            for sname, sv in segs.items():
                if not isinstance(sv, dict):
                    print("       segment %r is %r, expected an object with "
                          "min_len/max_len/replicon_geometry" % (sname, sv))
                    problems.append((module, "segment-not-object", [sname]))
                    continue
                for need in ("min_len", "max_len", "replicon_geometry"):
                    if need not in sv:
                        print("       segment %r has no %s" % (sname, need))
                        problems.append((module, "segment-field", [sname, need]))
            declared = {v.get("segment") for v in block["features"].values() if v.get("segment")}
            for d0 in sorted(declared - set(segs)):
                print("       feature(s) declare segment %r, which the segments "
                      "block does not define" % d0)
                problems.append((module, "segment-undeclared", [d0]))

        derived = {f for f in feats
                   if block["features"][f].get("begin") or block["features"][f].get("end")}
        missing = feats - built - special - derived
        orphan = built - feats

        n = sum(len(v) for v in pssms.values())
        print("  %-24s %3d features declared, %3d with PSSMs (%d files)"
              % (module, len(feats), len(built), n))
        if special:
            print("       %2d special (no PSSM expected): %s"
                  % (len(special), ", ".join(sorted(special))))

        #  "no PSSM expected" is not the same as "no PSSM present". A feature
        #  that was built as a normal PSSM feature and later redeclared
        #  `special` keeps its old profiles in the workdir, and every install
        #  ships them. The annotator then calls the feature twice -- once from
        #  the stale profiles, once from the special handler -- and the quality
        #  run reports "Genome has too many HSPs for: <that feature>" with no
        #  hint of the cause.
        #
        #  This is not hypothetical. Velarivirus, Ampelovirus and Closterovirus
        #  all shipped RDRP as `special: transcript_edit` while still carrying
        #  10, 18 and 9 RDRP profiles. It cost Velarivirus 64.1% -> 4.7% clean
        #  genomes and Ampelovirus 51.5% -> 2.0%, and it was invisible because
        #  the line above says "no PSSM expected" however many are sitting
        #  there. Count them instead of asserting the expectation.
        stale = sorted(f for f in special if pssms.get(f))
        if stale:
            print("  REFUSING: %d feature(s) are declared special but still have "
                  "PSSMs:" % len(stale))
            for f in stale:
                print("       %-16s %d profile(s) -- delete Alignments/%s/%s "
                      "and rebuild" % (f, len(pssms[f]), module, f))
            print("       The annotator would call each of these twice. Remove "
                  "the profiles,\n       or drop `special` if the PSSMs are "
                  "the intended caller.")
            problems.append((module, "special-has-pssms", stale))

        #  The mirror-image failure, and a SILENT one. A `special` feature is
        #  called from <kind>/<Module>/<FEAT>.fasta, not from a PSSM. Declare
        #  it without staging that file and it can never fire: the install
        #  copies nothing and says nothing, and at runtime
        #  get_splice_variant_features.pl / get_transcript_edited_features.pl
        #  warn on stderr and exit 0. Merhavirus L_SPLICED sat in exactly that
        #  state for the life of the Alpharhabdovirinae module.
        #
        #  The usual cause is not a missing file but a staged one the install
        #  never looks at. The sets are commonly written to
        #  <build root>/Splice-Variants/<Module>/ while --workdir points at
        #  the module's own subdirectory, so the path does not exist and the
        #  copy loop is skipped without comment. Both layouts are accepted
        #  here, exactly as the installer accepts them.
        SPECIAL_KIND = {"splice": "Splice-Variants",
                        "transcript_edit": "Transcript-Editing",
                        "selenoprotein": "Selenoproteins"}
        norefs = []
        for f in sorted(special):
            kind = SPECIAL_KIND.get(
                (block["features"][f] or {}).get("special"))
            if not kind:
                continue
            found = False
            for cand in (os.path.join(workdir, kind, module),
                         os.path.join(workdir, kind)):
                if os.path.exists(os.path.join(cand, f + ".fasta")):
                    found = True; break
            if not found:
                norefs.append((f, kind))
        if norefs:
            print("  REFUSING: %d special feature(s) have NO reference set "
                  "and can never be called:" % len(norefs))
            for f, kind in norefs:
                print("       %-16s expected %s/%s/%s.fasta"
                      % (f, os.path.join(workdir, kind), module, f))
            print("       Nothing else reports this. The install copies "
                  "nothing silently and\n       the annotator warns on stderr "
                  "and exits 0, so the feature is simply\n       never called "
                  "for the life of the module.")
            problems.append((module, "special-no-refs",
                             [f for f, _ in norefs]))
        if derived:
            print("       %2d derived from a neighbour's PSSM (no PSSM expected): %s"
                  % (len(derived), ", ".join(sorted(derived))))
            for f in sorted(derived):
                v = block["features"][f]
                for side in ("begin", "end"):
                    d = v.get(side) or {}
                    anc = d.get("%s_pssm" % side)
                    if anc and anc not in feats:
                        print("          %s: %s anchors on %r, which this module "
                              "does not declare" % (f, side, anc))
                        problems.append((module, "anchor-missing", [f, side, anc]))
                    elif anc and f not in (block["features"][anc].get("non_pssm_partner") or []):
                        print("          %s: %s anchors on %s, but %s does not list it "
                              "in non_pssm_partner" % (f, side, anc, anc))
                        problems.append((module, "anchor-unlisted", [f, side, anc]))
        #  A module with no bit_cutoff ANYWHERE is a generator that forgot the
        #  field, not a curation choice. All four Adenoviridae modules shipped
        #  that way -- Aviadenovirus 0/122, Mastadenovirus 0/96 -- while every
        #  other module in Viral_PSSM.json sets it on essentially all of them.
        #  Nothing reported it. The profiles recalled their own collections,
        #  the call rates looked excellent, and it surfaced only as duplicate
        #  calls: 2,182 co-located loci on one panel against 0 on another.
        pssm_feats = [f for f, v in block["features"].items()
                      if isinstance(v, dict) and not v.get("special")
                      and not (v.get("begin") or v.get("end"))]
        nocut = [f for f in pssm_feats if "bit_cutoff" not in block["features"][f]]
        if pssm_feats and len(nocut) == len(pssm_feats):
            print("       %2d PSSM feature(s) and NOT ONE bit_cutoff -- every profile"
                  " calls at the" % len(pssm_feats))
            print("          annotator's floor, which duplicates calls on overlapping"
                  " loci. Run")
            print("          derive_cutoffs_separation.py --workdir <build> --module %s."
                  % module)
            problems.append((module, "no-bit-cutoff", sorted(nocut)[:12]))
        elif nocut:
            print("       %2d PSSM feature(s) without a bit_cutoff: %s"
                  % (len(nocut), ", ".join(sorted(nocut)[:12])))
            problems.append((module, "bit-cutoff-missing", sorted(nocut)[:12]))
        #  A module whose collections were never length-audited can ship two
        #  genes in one bin, and nothing downstream will say so: the profile
        #  recalls its own training data perfectly, the call rate is fine and
        #  the annotation string is correct. Adenoviridae did it twice -- the
        #  second time, Mastadenovirus FIBER/FIBER1/FIBER2 came out 95-99%
        #  identical to each other because "fiber-1" (positional) and "long
        #  fiber" (descriptive) name OPPOSITE genes in that genus, and the
        #  only symptom was duplicate calls, which cost two full coverage
        #  panels to chase as a cutoff problem.
        #
        #  So the audit is a precondition for installing, not a diagnostic.
        #  The report has to exist, say nothing is unresolved, and be NEWER
        #  than the collections it describes -- a stale clean report is the
        #  failure mode this is here to prevent.
        audit = None
        #  The same three locations build_features.py accepts. It had only
        #  the first two, so a build whose workdir IS the module directory --
        #  which is how the Arteriviridae and Simarterivirinae trees are laid
        #  out -- passed the build gate and then failed the install gate on a
        #  report that was sitting right there. Two gates that disagree about
        #  where a file lives make the second one look like a defect in the
        #  module.
        for cand in (os.path.join(workdir, module, "LENGTH_AUDIT.md"),
                     os.path.join(workdir, "LENGTH_AUDIT.%s.md" % module),
                     os.path.join(workdir, "LENGTH_AUDIT.md")):
            if os.path.exists(cand):
                audit = cand
                break
        cols = None
        for cand in (os.path.join(workdir, module, "collections"),
                     os.path.join(workdir, "collections", module)):
            if os.path.isdir(cand):
                cols = cand
                break
        if audit is None:
            print("       NO LENGTH AUDIT. Run audit_collection_lengths.py"
                  " --workdir <build>")
            print("          --module %s --write-md <build>/%s/LENGTH_AUDIT.md"
                  % (module, module))
            problems.append((module, "no-length-audit", []))
        else:
            text = open(audit, errors="replace").read()
            m = re.search(r"\*\*Unresolved:\s*(\d+)", text)
            n = int(m.group(1)) if m else -1
            newest = 0
            if cols:
                for f in glob.glob(os.path.join(cols, "*.fasta")):
                    newest = max(newest, os.path.getmtime(f))
            if n != 0:
                print("       LENGTH AUDIT reports %s unresolved finding(s): %s"
                      % ("an unparseable number of" if n < 0 else n, audit))
                problems.append((module, "length-audit-unresolved", [audit]))
            elif newest and os.path.getmtime(audit) < newest:
                print("       LENGTH AUDIT is OLDER than the collections it"
                      " describes -- re-run it: %s" % audit)
                problems.append((module, "length-audit-stale", [audit]))
        #  A collection holds clean full-length protein. A member carrying a
        #  non-standard residue is gap translation -- an N run in the deposit,
        #  not sequence -- and a profile built from it models the gap. Worse,
        #  such members CLUSTER BY THEIR SHARED GAPS, so they form whole bins
        #  of their own that then call. collection_engine.py gates this
        #  (AMB_MAX), but collections written by any other path did not, and
        #  202 all-ambiguous profiles reached the herpes modules before it was
        #  caught (9 Dec 2026). Gate here, where every path meets.
        if cols:
            STD = set("ACDEFGHIKLMNPQRSTVWY")
            amb = {}
            for f in sorted(glob.glob(os.path.join(cols, "*.fasta"))):
                n_bad = n_all = 0
                cur = []
                def _tally(seq):
                    return 1 if (seq and set(seq) - STD) else 0
                for line in open(f, errors="replace"):
                    if line.startswith(">"):
                        if cur:
                            n_all += 1; n_bad += _tally("".join(cur))
                        cur = []
                    else:
                        cur.append(line.strip())
                if cur:
                    n_all += 1; n_bad += _tally("".join(cur))
                if n_bad:
                    amb[os.path.basename(f)[:-6]] = (n_bad, n_all)
            if amb:
                tot = sum(v[0] for v in amb.values())
                print("       %d AMBIGUOUS MEMBER(S) in %d collection(s) -- a"
                      " profile built from these models the N gap, not the"
                      " protein:" % (tot, len(amb)))
                for k, (b, a) in sorted(amb.items(), key=lambda kv: -kv[1][0])[:8]:
                    print("          %-22s %d of %d%s"
                          % (k, b, a, "   ENTIRE COLLECTION" if b == a else ""))
                if len(amb) > 8:
                    print("          ... and %d more" % (len(amb) - 8))
                problems.append((module, "ambiguous-members", sorted(amb)))
        if missing:
            print("       %2d DECLARED BUT UNBUILT -> would never be called:" % len(missing))
            print("          %s" % ", ".join(sorted(missing)))
            problems.append((module, "unbuilt", sorted(missing)))
        #  A feature having SOME PSSMs is not the same as its build having
        #  succeeded. fasta-cluster-pssm keeps a cluster, writes its alignment,
        #  then calls psiblast -in_msa to turn it into a profile -- and when
        #  that call fails the builder prints the rc to run.stderr, carries on
        #  to the next cluster and exits 0. The feature still has profiles, so
        #  the `unbuilt` check above is satisfied and nothing else looks.
        #
        #  Measured on Adenoviridae, 3 Nov 2026: six features across the four
        #  modules lost profiles this way. Barthadenovirus RH5 kept 4 of 4
        #  clusters per its own Truncation_Report and shipped with 2 profiles;
        #  it calls in 8 of 23 exemplars (34.8%). The trigger is visible in the
        #  stderr -- "Original_Seqs = 2, Final_Seqs = 1" -- an alignment
        #  trimmed down to a single sequence, which psiblast cannot build from.
        #
        #  Reconcile the kept clusters against the profiles, and read the
        #  stderr rather than inferring: a cluster may legitimately produce
        #  several profiles, so a bare count comparison is not the test.
        #  Walk the build directories rather than the JSON keys: a feature
        #  whose directory is named differently from its key would otherwise
        #  be skipped in silence, which is the failure mode being fixed.
        lost = []
        abase = os.path.join(workdir, "Alignments", module)
        for feat in sorted(os.listdir(abase) if os.path.isdir(abase) else []):
            err = os.path.join(abase, feat, "run.stderr")
            if not os.path.exists(err):
                continue
            try:
                txt = open(err, errors="replace").read()
            except OSError:
                continue
            n = txt.count("alignment_to_pssm: psiblast failed")
            if not n:
                continue
            #  Lost_Clusters is authoritative when the builder wrote one: it
            #  records the clusters that actually ended with no profile. A
            #  raw stderr count also catches the LEFTOVER pass trying a group
            #  that is too small to profile, which loses no cluster and is
            #  not a defect -- Barthadenovirus K22 and Mastadenovirus UNC22
            #  both report failures of that kind while holding every profile
            #  their clusters earned. Counting those cries wolf, and a check
            #  that cries wolf is one people learn to skip.
            lc = os.path.join(abase, feat, "Lost_Clusters")
            if os.path.exists(lc):
                try:
                    rows = [l for l in open(lc, errors="replace").read()
                            .splitlines()[1:] if l.strip()]
                except OSError:
                    rows = None
                if rows is not None:
                    if rows:
                        lost.append("%s (%d)" % (feat, len(rows)))
                    continue
            lost.append("%s (%d, no Lost_Clusters: counted from stderr)"
                        % (feat, n))
        if lost:
            print("       %2d feature(s) LOST PROFILES to psiblast failures -> "
                  "the feature is built but thinner than its clusters:" % len(lost))
            print("          %s" % ", ".join(lost))
            print("          These exit 0 and leave the feature callable, so they "
                  "show up only as a low call rate.")
            problems.append((module, "pssm-build-failed", lost))
        if orphan:
            print("       %2d PSSMs WITH NO JSON ENTRY -> would never be loaded:" % len(orphan))
            print("          %s" % ", ".join(sorted(orphan)))
            problems.append((module, "orphan", sorted(orphan)))

        # rep contigs
        rc = sorted(glob.glob(os.path.join(workdir, "Rep-Contigs", module + ".*.dna")))
        declared = set(block.get("close_genomes", {}))
        have = set(os.path.basename(p) for p in rc)
        if declared - have:
            print("       DECLARED BUT ABSENT rep contigs: %s" % ", ".join(sorted(declared - have)))
            problems.append((module, "repcontig", sorted(declared - have)))
        # The other direction matters just as much: a .dna file that nothing
        # declares still gets BLASTed (the annotator globs the directory), so it
        # routes genomes to this module while carrying no genome_name -- and a
        # regeneration of the JSON will not know it exists. This is how the
        # Rice yellow stunt rep contig went missing from close_genomes while
        # staying installed.
        if have - declared:
            print("       PRESENT BUT UNDECLARED rep contigs: %s" % ", ".join(sorted(have - declared)))
            problems.append((module, "repcontig-undeclared", sorted(have - declared)))
        thin = [k for k, v in block.get("close_genomes", {}).items()
                if not (v.get("genome_ids") or "").strip()
                or not (v.get("genome_name") or "").strip()]
        if thin:
            print("       rep contigs with an empty genome_ids or genome_name: %s"
                  % ", ".join(sorted(thin)))
            problems.append((module, "repcontig-blank", sorted(thin)))
        if not built:
            print("       SKIPPING: no PSSMs at all")
            continue
        ok[module] = pssms
    return ok, problems


#  Problems that make the shipped module WRONG rather than merely untidy, so
#  installing past them is never what the caller meant.
#
#  `unbuilt` is the one that keeps recurring. A feature declared in the JSON
#  with no profile behind it is never called and says nothing at runtime: the
#  annotator simply reports it missing on every genome. It was detected here
#  from the start, but only ever printed -- the module stayed "installable" and
#  shipped anyway. Senecavirus shipped a 2A like that (eight 9-residue StopGo
#  peptides that will not cluster at -mi 0.8), and the four grouped
#  Picornaviridae modules all shipped POLY the same way. In both cases the
#  warning was on screen and scrolled past.
#  `special-no-refs` is `unbuilt` for the features that have no PSSM by
#  design. A spliced or transcript-edited feature is called from its
#  reference set, so a declared one with no set behind it is in precisely the
#  state the paragraph above describes -- never called, silent at runtime --
#  and it must fail the same way rather than print and scroll past.
FATAL = {"unbuilt", "special-has-pssms", "special-no-refs", "segments-missing",
         "no-bit-cutoff", "no-length-audit", "length-audit-unresolved",
         "length-audit-stale"}



def sync_callers(repo, dry=False, sync=True):
    """Bring the repo's annotator perl up to the kit's, and say what moved.

    `run_gto_eval.py` builds the child environment as PATH = <repo> + ":" +
    PATH, so the *repo's* copy of annotate_by_viral_pssm.pl is the one that
    runs -- the --repo argument is the annotator selector, not just a data
    directory. This function used not to exist, and installing a module
    therefore updated the data a repo serves while leaving the program that
    reads it at whatever version the directory was created with.

    Measured on Adenoviridae, 5 Nov 2026. Two adeno repos existed: VA_adeno,
    synced by hand on 3 Nov, and VA_spina, never synced. The 3 Nov fix derives
    the contig-length gate from the JSON instead of a 40000 constant. Panels
    run against VA_adeno scored 89/89; the same modules installed into
    VA_spina and re-run scored 13/89, because 76 of the 89 Aviadenovirus
    contigs are 43-45 kb and died on the constant BEFORE routing. The log said
    `0 annotation failure(s)`: a genome that is never offered to any module is
    not a failure, it is a genome that called nothing. Nothing in the install
    mentioned the annotator at all.

    Copying is the default because the alternative -- warn and continue -- is
    what the old behaviour already amounted to.
    """
    kit = os.environ.get("LOWVAN_KIT") or os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    src = os.path.join(kit, "annotate")
    if not os.path.isdir(src):
        print("  callers: no %s -- cannot check the repo's annotator" % src)
        return []
    #  THE PIPELINE'S OWN STAGES ARE PLACED EVEN WHEN ABSENT. Everything else
    #  obeys the rule below -- only files the repo already carries -- because
    #  the kit holds build-side perl too and an install has no business adding
    #  programs to a checkout. These seven are different: they ARE the
    #  pipeline, annotate_viral_genome.pl resolves the other six as its own
    #  siblings, and a repo missing one of them is not a repo with fewer
    #  programs, it is a repo that runs a SHORTER PIPELINE and says nothing.
    #
    #  Measured 24 Nov 2026. annotate_viral_genome.pl was added after most of
    #  these repos were created, so the `already carries` test skipped it
    #  forever: 22 of 24 local repos had no driver. evaluate_coverage.py's
    #  fold stage looks for it in the repo and returns 0 when it is not there,
    #  so the Orthohepadnavirus coverage run annotated all 589 circular
    #  genomes DOUBLED -- every feature called twice, 18 calls where there are
    #  9 genes -- and reported 0 good / 589 poor without one error line. The
    #  fold had never run in any repo but the two built after it existed.
    PIPELINE = ("annotate_viral_genome.pl", "annotate_by_viral_pssm.pl",
                "annotate_by_viral_pssm-GTO.pl", "fold_circular_features.pl",
                "get_splice_variant_features.pl",
                "get_transcript_edited_features.pl",
                "get_selenoprotein_features.pl",
                "viral_genome_quality.pl")
    drift = []
    for f in sorted(glob.glob(os.path.join(src, "*.pl"))):
        b = os.path.basename(f)
        dst = os.path.join(repo, b)
        if not os.path.exists(dst):
            if b not in PIPELINE:
                continue
            drift.append(b)
            if sync and not dry:
                shutil.copy2(f, dst)
                print("  callers: ADDED %s -- the repo had no copy, so the "
                      "pipeline was running without this stage" % b)
            else:
                print("  callers: MISSING %s -- the repo runs a short "
                      "pipeline without it" % b)
            continue
        import filecmp
        if filecmp.cmp(f, dst, shallow=False):
            continue
        drift.append(b)
        if sync and not dry:
            shutil.copy2(dst, dst + ".bak")
            shutil.copy2(f, dst)
            print("  callers: updated %s from the kit (backup .bak)" % b)
        else:
            print("  callers: STALE %s -- repo differs from the kit" % b)
    if not drift:
        print("  callers: repo annotator matches the kit")
    elif not sync:
        print("  callers: %d stale, NOT synced (--no-sync-callers). The repo's\n"
              "           copy is what runs: PATH puts --repo ahead of the kit."
              % len(drift))
    return drift


def _retire(parent, keep, what, module, dry):
    """Remove feature subdirectories under parent that are not in keep."""
    if not os.path.isdir(parent):
        return
    gone = sorted(d for d in os.listdir(parent)
                  if os.path.isdir(os.path.join(parent, d)) and d not in keep)
    for d in gone:
        print("  %-24s retiring %s/%s (%s no longer built)"
              % (module, os.path.basename(parent), d, what))
        if not dry:
            shutil.rmtree(os.path.join(parent, d), ignore_errors=True)


def install(workdir, repo, modules, mod_json, dry=False):
    vp = os.path.join(repo, "Viral_PSSM.json")
    if not os.path.exists(vp):
        sys.exit("not a Viral_Annotation checkout (no Viral_PSSM.json): %s" % repo)

    for module, pssms in modules.items():
        # 1. PSSMs -> Viral-PSSMs/<Module>.pssms/<FEAT>/
        dest = os.path.join(repo, "Viral-PSSMs", module + ".pssms")
        #  Prune features this build no longer produces, BEFORE copying the
        #  ones it does. Installing without pruning leaves a retired feature's
        #  profiles live in the repo, where the annotator will happily go on
        #  calling them: an Alphagymnorhavirus nucleocapsid kept being emitted
        #  from a profile whose feature had no sequences left anywhere in the
        #  working tree, and the UNCHAR directories outlived the UNC groups
        #  that replaced them. A profile the current build cannot reproduce
        #  must not survive an install of that build.
        _retire(dest, set(pssms), "profiles", module, dry)
        _retire(os.path.join(repo, "PSSM-Alignments", module), set(pssms),
                "alignments", module, dry)
        for feat, files in pssms.items():
            fd = os.path.join(dest, feat)
            if not dry:
                os.makedirs(fd, exist_ok=True)
            #  Prune stale PROFILES inside a feature that is still built.
            #  _retire above only removes whole retired features. A cluster that
            #  was renumbered or dropped leaves its .pssm behind in a directory
            #  that still exists, and the annotator globs that directory, so the
            #  orphan goes on being used. A stale Togaviridae.P123.6.pssm from an
            #  abandoned first build survived exactly this way -- its cluster 1
            #  began 190 residues in and placed P123 122 residues late on
            #  Chikungunya. Nothing reported it; the installed count simply did
            #  not match the built count.
            want = {os.path.basename(f) for f in files}
            if os.path.isdir(fd):
                for old_file in sorted(os.listdir(fd)):
                    if old_file.endswith(".pssm") and old_file not in want:
                        print("  %-24s retiring %s/%s (profile no longer built)"
                              % (module, feat, old_file))
                        if not dry:
                            os.remove(os.path.join(fd, old_file))
            if not dry:
                for f in files:
                    shutil.copy2(f, os.path.join(fd, os.path.basename(f)))
        n = sum(len(v) for v in pssms.values())
        print("  %-24s %3d PSSMs -> Viral-PSSMs/%s.pssms/" % (module, n, module))

        # 2. alignments -> PSSM-Alignments/<Module>/<FEAT>/
        na = 0
        for feat in pssms:
            #  reclustered_alis holds the N-terminal splits, which are live
            #  profiles exactly like corrected_alis. Copying only the latter
            #  shipped Trivirinae with 6 of its 153 PSSMs having no
            #  alignment behind them -- unauditable, and unrebuildable, since
            #  rebuild_pssms.py refreshes an existing profile from its
            #  alignment and cannot recreate one that has none.
            fd = os.path.join(repo, "PSSM-Alignments", module, feat)
            srcs = []
            for sub in ("corrected_alis", "reclustered_alis"):
                src = os.path.join(workdir, "Alignments", module, feat, sub)
                if os.path.isdir(src):
                    srcs.extend(sorted(glob.glob(os.path.join(src, "*.fa"))))
            if srcs and not dry:
                os.makedirs(fd, exist_ok=True)
            #  Prune stale ALIGNMENTS inside a feature that is still built --
            #  the mirror of the profile prune above, which was missing. The
            #  copy below never clears the destination, so every alignment a
            #  previous build wrote survives a rebuild that renumbers or drops
            #  its cluster. Alphaflexiviridae shipped 276 profiles against 289
            #  alignments this way: 13 files from two earlier builds, including
            #  an NABP cluster 14 whose members had since fallen to the leftover
            #  pool. Alignments are provenance, not runtime, so nothing was
            #  miscalled -- but the counts no longer described the module, and
            #  the same gap is what made Hepeviridae read 15 profiles / 13
            #  alignments. Provenance that outlives what it documents is worse
            #  than absent: it is read as current.
            want_ali = {os.path.basename(f) for f in srcs}
            if os.path.isdir(fd):
                for old_file in sorted(os.listdir(fd)):
                    if old_file.endswith(".fa") and old_file not in want_ali:
                        print("  %-24s retiring %s/%s (alignment no longer built)"
                              % (module, feat, old_file))
                        if not dry:
                            os.remove(os.path.join(fd, old_file))
            for f in srcs:
                if not dry:
                    shutil.copy2(f, os.path.join(fd, os.path.basename(f)))
                na += 1
        print("  %-24s %3d alignments -> PSSM-Alignments/%s/" % ("", na, module))

        # 2b. special-feature references
        #
        #  A feature declaring `special: splice` or `special: transcript_edit`
        #  is not called by a PSSM. It is called by
        #  get_splice_variant_features.pl or get_transcript_edited_features.pl
        #  from hand-curated nucleotide references under
        #  <Splice-Variants|Transcript-Editing>/<Module>/<FEAT>.fasta.
        #
        #  Installing without them leaves the feature declared and unable to
        #  fire, and nothing reports it: the programs warn on stderr and exit
        #  0. Merhavirus L_SPLICED sat in exactly that state in
        #  Alpharhabdovirinae for the life of that module.
        #  Selenoproteins (pox D9): get_selenoprotein_features.pl reads
        #  <repo>/Selenoproteins/<Module>/<FEAT>.fasta, same layout.
        for kind in ("Splice-Variants", "Transcript-Editing", "Selenoproteins"):
            src = os.path.join(workdir, kind)
            #  accept both the module-scoped layout used under modules/ and
            #  the runtime layout <kind>/<Module>/
            for cand in (os.path.join(src, module), src):
                if os.path.isdir(cand) and glob.glob(os.path.join(cand, "*.fasta")):
                    dd = os.path.join(repo, kind, module)
                    n = 0
                    for f in sorted(glob.glob(os.path.join(cand, "*.fasta"))):
                        if not dry:
                            os.makedirs(dd, exist_ok=True)
                            shutil.copy2(f, os.path.join(dd, os.path.basename(f)))
                        n += 1
                    print("  %-24s %3d %s reference file(s) -> %s/%s/"
                          % ("", n, kind.split("-")[0].lower(), kind, module))
                    break

        # 3. rep contigs
        nr = 0
        src = sorted(glob.glob(os.path.join(workdir, "Rep-Contigs", module + ".*.dna")))
        keep = {os.path.basename(f) for f in src}
        for f in src:
            if not dry:
                os.makedirs(os.path.join(repo, "Viral-Rep-Contigs"), exist_ok=True)
                shutil.copy2(f, os.path.join(repo, "Viral-Rep-Contigs", os.path.basename(f)))
            nr += 1
        print("  %-24s %3d rep contigs -> Viral-Rep-Contigs/" % ("", nr))

        #  A module that SHRINKS used to leave its dropped references behind.
        #  Copying is not installing: the old file stays on disk, and a routing
        #  subject on disk keeps routing whatever the JSON says. Vesivirus
        #  dropped a reference that turned out to be a nebovirus, and the
        #  runtime repo still held 19 files for an 18-reference module -- the
        #  removed one still sitting there as a live BLASTn subject.
        stale = sorted(
            os.path.basename(f)
            for f in glob.glob(os.path.join(repo, "Viral-Rep-Contigs", module + ".*.dna"))
            if os.path.basename(f) not in keep)
        if stale:
            print("  %-24s %3d STALE rep contig(s) removed: %s"
                  % ("", len(stale), ", ".join(stale[:6])))
            if not dry:
                for b in stale:
                    os.remove(os.path.join(repo, "Viral-Rep-Contigs", b))

    # 4. merge the JSON and write it canonically
    with open(vp) as fh:
        before = fh.read()
    master = json.loads(before, object_pairs_hook=OrderedDict)
    added, replaced = [], []
    for module in modules:
        (replaced if module in master else added).append(module)
        master[module] = mod_json[module]
    after = canon_dumps(master)
    if not dry:
        shutil.copy2(vp, vp + ".bak")
        #  Atomic. Opening the master "w" truncates it in place, and this file
        #  is ~97 modules of JSON that a running annotator re-reads for every
        #  genome -- installing while a coverage run is in flight would hand
        #  some perl process a half-written file and fail that genome with no
        #  trace in the install log. Write a sibling and rename over it.
        tmp = vp + ".tmp.%d" % os.getpid()
        with open(tmp, "w", encoding="utf8") as fh:
            fh.write(after)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, vp)
    print("  Viral_PSSM.json: %d module(s) added %s, %d replaced %s (backup .bak)"
          % (len(added), added or "", len(replaced), replaced or ""))
    # The master is shared. Say plainly when a write reformats the whole file,
    # because that happens exactly once and looks alarming in a diff.
    if before != canon_dumps(json.loads(before, object_pairs_hook=OrderedDict)):
        print("  NOTE: the master was not in canonical form, so this write reformats")
        print("        every line (JSON::XS pretty+canonical). One-time; after this a")
        print("        diff shows only real changes, and Perl tools stop reordering it.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=".", help="module working directory")
    ap.add_argument("--repo", required=True, help="Viral_Annotation checkout")
    ap.add_argument("--json", help="module JSON (default: <workdir>/*_Viral_PSSM.json)")
    ap.add_argument("--force-known-bad", action="store_true",
                    help="install despite a FATAL problem. Only for a module you are "
                         "deliberately shipping incomplete, and say so in the build notes.")
    ap.add_argument("--check", action="store_true", help="validate only, write nothing")
    ap.add_argument("--no-sync-callers", action="store_true",
                    help="do not copy the kit's annotate/*.pl over the repo's. "
                         "The repo's copy is what actually runs -- run_gto_eval "
                         "puts --repo ahead of the kit on PATH -- so this leaves "
                         "a known-stale annotator in place. Report only.")
    ap.add_argument("--only", help="comma-separated module names to install")
    ap.add_argument("--archived-to", default=None,
                    help="where this module's build tree is preserved. Pass it "
                         "once archive_workdir.py has run, to silence the "
                         "scratch note below.")
    args = ap.parse_args()

    workdir = os.path.abspath(args.workdir)
    repo = os.path.abspath(os.path.expanduser(args.repo))
    jf = args.json or find_module_json(workdir)
    with open(jf) as fh:
        mod_json = json.load(fh, object_pairs_hook=OrderedDict)
    print("module JSON: %s (%d modules)\n" % (jf, len(mod_json)))

    print("validating:")
    modules, problems = validate(workdir, mod_json)
    if args.only:
        keep = set(args.only.split(","))
        modules = {k: v for k, v in modules.items() if k in keep}

    fatal = [] if args.force_known_bad else [p for p in problems if p[1] in FATAL and (not args.only or p[0] in set(args.only.split(",")))]
    print("\nannotator:")
    stale = sync_callers(repo, dry=args.check, sync=not args.no_sync_callers)

    if args.check:
        if stale:
            print("   %d stale caller(s): %s" % (len(stale), ", ".join(stale)))
        print("\n--check: nothing written. %d installable, %d problem(s)%s."
              % (len(modules), len(problems),
                 ", %d FATAL" % len(fatal) if fatal else ""))
        for m, kind, items in fatal:
            print("   FATAL %-18s %s: %s" % (kind, m, ", ".join(items)))
        return 1 if fatal else 0
    if fatal:
        for m, kind, items in fatal:
            print("\n   FATAL %-18s %s: %s" % (kind, m, ", ".join(items)))
        sys.exit("\nREFUSING to install: fix these or pass --force-known-bad.\n"
                 "A feature declared with no profile is never called and is silent at runtime.")
    if not modules:
        sys.exit("\nnothing installable")

    print("\ninstalling into %s:" % repo)
    install(workdir, repo, modules, mod_json)
    print("\nrun with:  export LOWVAN_DATA_DIR=%s" % repo)

    #  A module installs fine from scratch and the build tree is gone on the
    #  next reboot -- clusters/, alis/, corrected_alis/, reclustered_alis/,
    #  Curation_Report, Truncation_Report, BUILD_PARAMS. None of it is
    #  reconstructible from what was just installed, and a curator cannot
    #  check the work without it. Installing is the moment the module is
    #  finished, so it is the moment to say so.
    wd = os.path.abspath(workdir)
    if any(wd.startswith(x) for x in ("/tmp/", "/private/tmp/", "/var/tmp/",
                                      "/var/folders/")) and not args.archived_to:
        names = ", ".join(sorted(modules)) or "<Module>"
        print()
        print("  NOTE: built in scratch (%s)." % wd)
        print("        The build tree is not reconstructible from what was just")
        print("        installed. Preserve it wherever you keep your builds:")
        print()
        print("          python3 scripts/archive_workdir.py --workdir %s \\" % wd)
        print("                  --module %s --dest <your work dir> \\" % names)
        print("                  --repo %s" % repo)
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
