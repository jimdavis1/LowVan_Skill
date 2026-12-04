#!/bin/bash
#  Regression test for fold_circular_features.pl: WHICH FEATURE a call is.
#
#  Both de-duplication passes in that script delete a feature that duplicates,
#  or is contained by, "the same" feature. Until 4 Dec 2026 they decided
#  sameness from the ANNOTATION STRING, and this project gives every feature
#  with no literature function the same string -- "Uncharacterized
#  lineage-specific protein" -- so two distinct genes under that string were
#  one feature to those passes.
#
#  Measured on Alphatorquevirus genome 136966.138: ORF4 (358..537) lies wholly
#  inside ORF2 (252..725) in a different frame. The PSSM stage found ORF4 at
#  123.9 bits and chose it; the containment pass then deleted it, in every
#  genome where the two nest. The module reported a 2.1% call rate for a
#  protein tblastn finds in 276 of 373 exemplars, and nothing printed an
#  error. Betatorquevirus UNC and Lambdatorquevirus UNC nest the same way.
#
#  The input below is synthetic but carries those real coordinates on a 3264 nt
#  circle doubled for annotation. It asserts BOTH directions:
#
#    ORF2 and ORF4   survive, once each -- different features, nested, one
#                    annotation string. This is what regressed.
#    ORF1 x2         the inner call is dropped -- SAME feature contained in
#                    itself, which is the case the rule was written for and
#                    must keep doing. A "fix" that simply stops dropping
#                    contained features passes the first check and fails this.
#
#  If this fails, look at feature_identity() at the foot of
#  fold_circular_features.pl before looking anywhere else.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
kit=$(cd "$here/../../.." && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

perl "${FOLD_SCRIPT:-$kit/annotate/fold_circular_features.pl}" \
     -i "$here/nested_same_string.gto" -o "$tmp/out.gto" \
     2> "$tmp/stderr.txt" || { cat "$tmp/stderr.txt"; exit 1; }

python3 - "$tmp/out.gto" <<'PY'
import json, sys, collections
g = json.load(open(sys.argv[1]))
seen = collections.Counter()
for f in g.get("features", []):
    fam = (f.get("family_assignments") or [[None, ""]])[0][1]
    seen[fam.split(".")[1] if "." in fam else fam] += 1

want = {"ORF2": 1, "ORF4": 1, "ORF1": 1}
ok = True
for k, n in sorted(want.items()):
    hit = seen.get(k, 0) == n
    ok &= hit
    print(("PASS" if hit else "FAIL"), k, "expected", n, "got", seen.get(k, 0))
if seen.get("ORF4", 0) == 0:
    print("  ORF4 was deleted as a duplicate of ORF2: the two share an "
          "annotation string and the fold stage is using it as the identity.")
if seen.get("ORF1", 0) > 1:
    print("  the contained ORF1 call survived: containment of a feature in "
          "ITSELF must still be dropped, and no longer is.")
sys.exit(0 if ok else 1)
PY
