#!/usr/bin/env python3
"""Build gen_registry's notes.json from a module JSON's own `_note` fields.

A reason for a feature -- why its cutoff moved, why it has no copy_num, why it
was kept despite looking odd -- belongs in the JSON, which ships. But the
registry page reads its per-feature notes from a separate notes.json, so
without this step every one of those reasons lives only in a file nobody
opens, and the page shows a bare row.

Existing prose in notes.json (standfirst, modules, gaps, derived, and any
hand-written entries under "why") is preserved; only the feature notes are
filled in, and a hand-written entry for a feature is overwritten by the JSON's,
because the JSON is the one that ships beside the profiles.

    notes_from_json.py --json <Module>_Viral_PSSM.json --module <Module> \
        --out notes.json
"""
import argparse, json, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--json", required=True, help="the module JSON")
ap.add_argument("--module", required=True)
ap.add_argument("--out", required=True, help="notes.json to create or fill in")
ap.add_argument("--key", default="_note", help="the field to read (default _note)")
a = ap.parse_args()

J = json.load(open(a.json))
blk = J.get(a.module)
if blk is None:
    sys.exit("%s is not in %s -- modules present: %s"
             % (a.module, a.json, ", ".join(sorted(J))))
why = {}
for F, b in (blk.get("features") or {}).items():
    n = (b.get(a.key) or "").strip()
    if n:
        why[F] = n

notes = {}
if os.path.exists(a.out):
    try:
        notes = json.load(open(a.out))
    except Exception as e:
        print("  existing %s is not readable JSON (%s); writing a fresh one"
              % (a.out, e))
        notes = {}
merged = dict(notes.get("why") or {})
merged.update(why)
notes["why"] = merged
json.dump(notes, open(a.out, "w"), indent=2, sort_keys=True)
print("%s: %d feature note(s) -> %s" % (a.module, len(why), a.out))
