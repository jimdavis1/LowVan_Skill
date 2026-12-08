#!/usr/bin/env python3
"""Turn a collinear CDS feature into a `special: splice` feature.

    convert_to_splice.py --workdir build/<M> --module <M> --feature UL15 \
        --refs splice/term/UL15_SPLICED.fixed.faa [--pmid 12345678] [--apply]

THREE THINGS HAVE TO HAPPEN TOGETHER, and install_module.py refuses the job if
any one of them is missed -- which is the only reason the first attempt at this
was caught:

  1. the JSON block is reduced to the minimal special form. A spliced feature
     has no bit_cutoff, no min_len/max_len, no kmers: nothing scores it, an
     external program calls it from the reference set. Leaving the scoring
     fields in place is harmless to the annotator and misleading to every
     reader, because they describe a profile that is no longer consulted.

  2. the reference set is copied to <workdir>/Splice-Variants/<Module>/<F>.fasta
     where install puts it into the repo. A set left at the build root is never
     installed, and the feature then ships declared-but-uncallable. That is how
     MERHA_L_SPLICED went live broken.

  3. the collinear PSSM directory is PARKED OUTSIDE Alignments/<Module>/.
     Renaming it in place leaves it in the scan: the directory is still under
     the tree the builder walks, so the stale profiles are rebuilt and the
     feature ends up both special and PSSM-backed, which install refuses.

THE FEATURE REPLACES ITS COLLINEAR SELF; the two never coexist. No shipped
module anywhere in the repo has a _SPLICED feature beside its collinear base,
and influenza M2 is the precedent: one feature, called by splicing. Keeping
both would let the collinear profile win on genomes where it scores higher and
emit the truncated product this change exists to stop emitting.

Nothing is written without --apply. The default prints the plan.
"""
import argparse, json, os, shutil, sys

#  The scoring fields go; the bookkeeping stays. _concept and _keys record
#  which annotation-string bins this feature was assembled from, and that
#  provenance is as true of a spliced feature as of a collinear one -- dropping
#  it would make the feature look hand-written.
KEEP = ("anno", "feature_type", "gene_symbol", "segment", "PMID",
        "PMID_claude_generated", "_note", "_concept", "_keys",
        "_renamed_from")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--module", required=True)
    ap.add_argument("--feature", required=True)
    ap.add_argument("--refs", required=True,
                    help="the refined reference set for this feature")
    ap.add_argument("--features", help="features_<M>.json (default in workdir)")
    ap.add_argument("--pmid", help="recorded as PMID_claude_generated unless "
                                   "--pmid-verified is given: every PMID this "
                                   "project writes is unverified until a human "
                                   "has checked it")
    ap.add_argument("--pmid-verified", action="store_true")
    ap.add_argument("--note",
                    help="one line of evidence written to _note. Use this, not "
                         "--pmid, when what you have is a measurement rather "
                         "than a citation. A PMID borrowed from a homologue in "
                         "another genus is worse than no PMID: it reads as "
                         "though someone checked this taxon's literature, and "
                         "40 misfiled PMIDs have already had to be found and "
                         "removed from this repo once.")
    ap.add_argument("--park", default="retired_collinear",
                    help="directory, OUTSIDE Alignments/<M>/, to move the "
                         "collinear PSSM directory into (default "
                         "retired_collinear/)")
    ap.add_argument("--apply", action="store_true")
    a = ap.parse_args()

    W, M, F = a.workdir, a.module, a.feature
    fpath = a.features or os.path.join(W, "features_%s.json" % M)
    spec = json.load(open(fpath))
    if F not in spec:
        sys.exit("%s is not in %s" % (F, fpath))
    if not os.path.exists(a.refs):
        sys.exit("no reference set at %s" % a.refs)
    nrefs = sum(1 for l in open(a.refs) if l.startswith(">"))
    if not nrefs:
        sys.exit("%s holds no references" % a.refs)

    old = spec[F]
    new = {k: old[k] for k in KEEP if k in old}
    new["special"] = "splice"
    if a.pmid:
        new["PMID" if a.pmid_verified else "PMID_claude_generated"] = a.pmid
    if a.note:
        new["_note"] = a.note
    dropped = sorted(set(old) - set(new))

    ali = os.path.join(W, "Alignments", M, F)
    park = os.path.join(W, a.park, F)
    dest = os.path.join(W, "Splice-Variants", M, "%s.fasta" % F)

    print("  %s / %s" % (M, F))
    print("    references : %s (%d)" % (a.refs, nrefs))
    print("    install to : %s" % dest)
    print("    JSON keeps : %s" % ", ".join(sorted(new)))
    print("    JSON drops : %s" % (", ".join(dropped) or "-- nothing --"))
    print("    park PSSMs : %s -> %s" % (ali, park if os.path.isdir(ali)
                                         else "(no PSSM directory)"))
    if not a.apply:
        print("  (plan only -- rerun with --apply)")
        return

    os.makedirs(os.path.dirname(dest), exist_ok=True)
    shutil.copyfile(a.refs, dest)
    if os.path.isdir(ali):
        os.makedirs(os.path.dirname(park), exist_ok=True)
        if os.path.exists(park):
            sys.exit("%s already exists -- move it aside by hand first" % park)
        shutil.move(ali, park)
        with open(os.path.join(park, "WHY_PARKED.md"), "w") as o:
            o.write("# %s %s: collinear profiles retired\n\n"
                    "This feature is spliced. The profiles here were built "
                    "from the spliced deposits and could only ever match a "
                    "contiguous genomic ORF, so they called a truncated "
                    "product or nothing at all.\n\n"
                    "They are parked OUTSIDE Alignments/%s/ on purpose: a "
                    "directory renamed in place stays inside the tree the "
                    "builder walks, the profiles are rebuilt on the next pass, "
                    "and install_module.py then refuses the module for having "
                    "PSSMs on a special feature.\n\n"
                    "The feature is now called from "
                    "Splice-Variants/%s/%s.fasta (%d references).\n"
                    % (M, F, M, M, F, nrefs))
    spec[F] = new
    json.dump(spec, open(fpath, "w"), indent=1, sort_keys=True)
    print("  applied; regenerate the module JSON and reinstall")


if __name__ == "__main__":
    main()
