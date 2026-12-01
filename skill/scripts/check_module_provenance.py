#!/usr/bin/env python3
"""Refuse to install a module over a DIFFERENT module of the same name.

THE FAILURE THIS EXISTS FOR. A repository holds a module by name, not by
identity, so installing `Circovirus` into a checkout that already has a
`Circovirus` silently replaces it. Every bad outcome in this project that took
hours to find has that shape: something was quietly not the thing it was
believed to be, and the numbers stayed plausible.

  * The ROUTING REPOSITORY went stale (Circoviridae, 1 Dec 2026). It still
    held the module as the generator first wrote it -- ORF4 and ORF5 at bit
    cutoff 25 against the installed 53 and 66, and no copy_num. Two complete
    coverage passes measured it. Nothing announced it; the error surfaced only
    by tracing an 81 aa call on a 59 aa protein back to its stderr.
  * A HAND-PATCHED runtime is reverted by the next install and the fix returns
    as a causeless regression.

What distinguishes those from an ordinary update is that nobody INTENDED them.
So this does not ask "is the repository different" -- it will be, on every
legitimate rebuild -- it asks "does the repository disagree with a record it
itself wrote". A module installed through this script leaves its fingerprint
behind; an installation that would overwrite a module whose on-disk state no
longer matches its own record is refused, because something touched it outside
the tool and whoever is installing now does not know that.

    python3 check_module_provenance.py --repo <repo> --module Circovirus
    python3 check_module_provenance.py --repo <repo> --module Circovirus --record

RULES, deliberately asymmetric:

  no record            WARN ONCE and pass. Every existing repository is in
                       this state and failing them all would make the gate
                       something people route around, which is worse than
                       not having it.
  record agrees        pass, silently. This is the ordinary case.
  record disagrees     REFUSE, and NAME THE DIFFERENCE -- which feature, which
                       field, both values. "Provenance mismatch" sends the
                       reader to the wrong place; "ORF4 bit_cutoff 25 here, 53
                       in the record" is the whole diagnosis.

The fingerprint covers what CHANGES BEHAVIOUR: the module's JSON block and the
set and content of its PSSMs and rep contigs. Alignments are housekeeping and
are excluded, so re-exporting them does not trip the gate.
"""
import argparse
import glob
import hashlib
import json
import os
import sys

RECORD = "provenance.json"


def _md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def fingerprint(repo, module):
    """What the annotator would actually load for this module, hashed.

    The JSON block is hashed from its CANONICAL serialisation, not from the
    file: Viral_PSSM.json holds every module, so hashing the file would make
    one module's fingerprint change whenever any other module was installed.
    """
    out = {"module": module, "json": None, "pssms": {}, "rep_contigs": {}}
    jp = os.path.join(repo, "Viral_PSSM.json")
    if os.path.exists(jp):
        try:
            blk = json.load(open(jp)).get(module)
        except Exception:
            blk = None
        if blk is not None:
            out["json"] = hashlib.md5(json.dumps(
                blk, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    for p in sorted(glob.glob(os.path.join(
            repo, "Viral-PSSMs", "%s.pssms" % module, "*", "*.pssm"))):
        out["pssms"][os.path.relpath(p, repo)] = _md5_file(p)
    for p in sorted(glob.glob(os.path.join(
            repo, "Viral-Rep-Contigs", "%s.*.dna" % module))):
        out["rep_contigs"][os.path.relpath(p, repo)] = _md5_file(p)
    return out


def _describe(repo, module, old, new):
    """Say WHICH feature and WHICH field, not that something differs.

    A gate whose message is "the module changed" costs the reader the whole
    investigation. Where the JSON block is the thing that moved, re-read both
    and diff the per-feature settings that matter -- the cutoffs, copy_num and
    the length window -- because those are what a stale module gets wrong and
    what nothing else notices.
    """
    lines = []
    if old.get("json") != new.get("json"):
        lines.append("  the module JSON block differs")
        jp = os.path.join(repo, "Viral_PSSM.json")
        cur = {}
        try:
            cur = (json.load(open(jp)).get(module) or {}).get("features") or {}
        except Exception:
            pass
        was = (old.get("features_snapshot") or {})
        for k in sorted(set(cur) | set(was)):
            a, b = was.get(k) or {}, cur.get(k) or {}
            for field in ("bit_cutoff", "copy_num", "min_len", "max_len",
                          "coverage_cutoff", "special"):
                if a.get(field) != b.get(field):
                    lines.append("    %-14s %-16s recorded %r, on disk %r"
                                 % (k, field, a.get(field), b.get(field)))
        if not was:
            lines.append("    (the record predates per-feature snapshots, so "
                         "the fields cannot be named; re-record to fix that)")
    for kind in ("pssms", "rep_contigs"):
        o, n = old.get(kind) or {}, new.get(kind) or {}
        gone, added = sorted(set(o) - set(n)), sorted(set(n) - set(o))
        changed = sorted(k for k in set(o) & set(n) if o[k] != n[k])
        for label, items in (("missing since recorded", gone),
                             ("new since recorded", added),
                             ("content changed", changed)):
            if items:
                lines.append("  %s %s: %d (%s%s)"
                             % (kind, label, len(items), ", ".join(items[:4]),
                                " ..." if len(items) > 4 else ""))
    return lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--module", required=True)
    ap.add_argument("--record", action="store_true",
                    help="write the current state as this module's record. "
                         "install_module.py does this AFTER a successful "
                         "install, when the repository is known to be what "
                         "the installer meant to put there.")
    a = ap.parse_args()
    repo, M = os.path.abspath(a.repo), a.module
    rp = os.path.join(repo, RECORD)

    try:
        book = json.load(open(rp))
    except Exception:
        book = {}
    now = fingerprint(repo, M)

    if a.record:
        #  Keep a per-feature snapshot beside the hash. The hash answers "did
        #  it change"; only the snapshot can answer "what changed", and a
        #  refusal that cannot say which feature moved is a refusal the reader
        #  has to re-derive by hand.
        try:
            blk = json.load(open(os.path.join(repo, "Viral_PSSM.json"))).get(M) or {}
        except Exception:
            blk = {}
        now["features_snapshot"] = {
            k: {f: v.get(f) for f in ("bit_cutoff", "copy_num", "min_len",
                                      "max_len", "coverage_cutoff", "special")
                if f in v}
            for k, v in (blk.get("features") or {}).items()}
        book[M] = now
        json.dump(book, open(rp, "w"), indent=1, sort_keys=True)
        open(rp, "a").write("\n")
        print("  provenance: recorded %s (%d pssm, %d rep contig)"
              % (M, len(now["pssms"]), len(now["rep_contigs"])))
        return 0

    old = book.get(M)
    if old is None:
        #  Not a failure. Warn and pass -- see the module docstring.
        if now["json"] is not None or now["pssms"]:
            print("  provenance: %s is installed here with no record; "
                  "recording it on this install" % M)
        return 0

    same = all(old.get(k) == now.get(k) for k in ("json", "pssms", "rep_contigs"))
    if same:
        return 0

    print("REFUSED: %s in %s is not the module this repository recorded.\n"
          % (M, repo))
    for l in _describe(repo, M, old, now):
        print(l)
    print("\nSomething changed it outside install_module.py. Find out what "
          "before overwriting it:\n"
          "  - a hand patch applied to the repo and not to the kit is reverted "
          "by this install\n    and comes back later as a regression with no "
          "cause;\n"
          "  - a ROUTING repo that drifted from the runtime has already made "
          "two completed\n    coverage passes measure the wrong module.\n"
          "Re-record deliberately once you know:\n"
          "  python3 check_module_provenance.py --repo %s --module %s --record"
          % (repo, M))
    return 1


sys.exit(main())
