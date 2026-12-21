#!/usr/bin/env python3
"""Give a generated page the head the artifact server requires.

The five page generators each emit a fragment that begins at <title>. That
publishes and renders, but it is missing two things the artifact server asks
for, and neither failure is visible on the page:

  * <!DOCTYPE html>. The server sniffs the content type and refuses anything
    that does not read as HTML. A fragment has been getting through on the
    strength of its <title>, which is luck, not a contract.

  * <meta name="claude:search">. Two to four plain sentences saying what the
    page is, so it can be found later. Without it a published page is a page
    nobody can search for -- and this project publishes five per module across
    dozens of modules.

Idempotent: a page that already has a DOCTYPE keeps it, and an existing
claude:search tag is left alone unless --force is given.

The description names only what the page itself shows. It carries no person,
no institution and no address -- every viewer of the artifact can read it.

usage:
  add_page_head.py --taxon <Module> --kind coverage-audit <file.html> ...
  add_page_head.py --taxon <Module> --auto <dir>/<module>-*.html
"""
import argparse
import os
import re
import sys

#  One sentence per page kind, written to be true of every module's copy.
KIND = {
    "coverage-audit": (
        "A coverage audit for the {t} LowVan viral annotation module: how much "
        "of the taxon it calls, feature by feature, with every number read from "
        "a measurement file rather than estimated. Sections cover the genome "
        "organisation, how the collections were built, where the bit-score "
        "cutoffs sit, routing, per-feature call rates, genome quality, the "
        "module's measured limits, and what the build turned up. Includes a "
        "labelled genome map and a vocabulary saturation curve."),
    "genome-map": (
        "A labelled genome map for one {t} genome, drawn from the LowVan "
        "annotation module's own calls. Each coding sequence is drawn to scale "
        "on its contig and labelled with its feature key, with essential "
        "features, other called CDS and mature peptides distinguished. A gene "
        "diagram or genome diagram."),
    "pssm-registry": (
        "The profile registry for the {t} LowVan viral annotation module: every "
        "PSSM it ships, the feature it calls, its bit-score cutoff and length "
        "window, and how many of the feature's collection sequences fall inside "
        "that window. A reference table for auditing which profiles exist and "
        "what each one is allowed to call."),
    "string-collapse": (
        "How the {t} LowVan annotation module collapses the many different "
        "annotation strings its source database carries into one controlled "
        "name per protein. Shows which deposited strings bind to which feature, "
        "which are left unbound and why, and any near-duplicate spellings. A "
        "vocabulary mapping or synonym table."),
    "vocabulary-saturation": (
        "A rarefaction curve for the {t} LowVan annotation module's vocabulary: "
        "how many distinct protein names appear as more proteins are sampled, "
        "for the source database's strings against the module's controlled "
        "ones. Shows whether the naming has saturated and by what factor the "
        "module reduces it. A species-accumulation style curve applied to "
        "annotation text."),
}

DOCTYPE = ('<!DOCTYPE html>\n<meta charset="utf-8">\n'
           '<meta name="viewport" content="width=device-width,initial-scale=1">\n')


def kind_of(path):
    b = os.path.basename(path)
    for k in KIND:
        if b.endswith("-%s.html" % k):
            return k
    return None


def fix(path, taxon, kind, force=False):
    raw = open(path, encoding="utf-8", errors="replace").read()
    out = raw
    notes = []

    if not re.match(r"\s*<!DOCTYPE", out, re.I):
        out = DOCTYPE + out.lstrip("\n")
        notes.append("doctype")

    if force:
        out = re.sub(r'\s*<meta name="claude:search"[^>]*>', "", out)
    if 'name="claude:search"' not in out:
        desc = KIND[kind].format(t=taxon)
        if len(desc) > 600:
            raise SystemExit("description for %s is %d chars, limit 600"
                             % (kind, len(desc)))
        #  Right after </title>, which is where the server looks.
        m = re.search(r"</title>", out, re.I)
        if not m:
            raise SystemExit("no <title> in %s -- refusing to guess where the "
                             "head is" % path)
        tag = '\n<meta name="claude:search" content="%s">' % desc.replace('"', "&quot;")
        out = out[:m.end()] + tag + out[m.end():]
        notes.append("claude:search")

    if out != raw:
        open(path, "w", encoding="utf-8").write(out)
    return notes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--taxon", required=True,
                    help="module name, as it should read in the description")
    ap.add_argument("--kind", default=None,
                    help="one of %s; omit to take it from each filename"
                         % ", ".join(sorted(KIND)))
    ap.add_argument("--force", action="store_true",
                    help="replace an existing claude:search tag")
    a = ap.parse_args()

    n = 0
    for f in a.files:
        k = a.kind or kind_of(f)
        if not k:
            print("  SKIP %s: cannot tell the page kind from the filename"
                  % os.path.basename(f), file=sys.stderr)
            continue
        notes = fix(f, a.taxon, k, a.force)
        print("  %-52s %s" % (os.path.basename(f),
                              ", ".join(notes) if notes else "already complete"))
        n += 1
    print("  %d page(s) checked" % n)


main()
