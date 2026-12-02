#!/bin/bash
#  Regression test for get_splice_variant_features.pl, multi-intron path.
#
#  Input: an SV40 genome rotated so that 17kT exon 2 crosses the origin,
#  doubled for circular routing, after the annotate and transcript-edit stages
#  (wrap17k.te.gto from the Polyomaviridae build, 1 Dec 2026).
#
#  Uses the kit's OWN Betapolyomavirus JSON and Splice-Variants sets, so a
#  damaged reference set fails here as well as a damaged caller.
#
#  Expected, from the literature junctions (SV40 17kT, three exons):
#    T17K  (5907,-,246) (5315,-,147) (4423,-,15)   -- 3 exons: multi_splice()
#    LT    (5907,-,246) (5315,-,1881)              -- 2 exons: one-pair path
#
#  If T17K comes back with two exons or none, the multi-intron caller has been
#  lost -- most likely a copy of the file from a checkout older than 1 Dec 2026
#  was committed over it. Restore it from git history; do not edit this test.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
kit=$(cd "$here/../../.." && pwd)
tmp=$(mktemp -d)
python3 - "$kit" "$tmp" <<'PY'
import json, sys
kit, tmp = sys.argv[1:]
j = json.load(open(f"{kit}/modules/Betapolyomavirus/Betapolyomavirus_Viral_PSSM.json"))
json.dump(j, open(f"{tmp}/Viral_PSSM.json", "w"))
PY
perl "${SPLICE_CALLER:-$kit/annotate/get_splice_variant_features.pl}" \
     -i "$here/sv40_rotated.te.gto" -o "$tmp/out.gto" \
     -j "$tmp/Viral_PSSM.json" -d "$kit/Splice-Variants" -a 2 -t "$tmp/wd" \
     2> "$tmp/stderr.txt" || { cat "$tmp/stderr.txt"; exit 1; }
python3 - "$tmp/out.gto" <<'PY'
import json, sys
g = json.load(open(sys.argv[1]))
want = {
  "17kT antigen": [(5907, "-", 246), (5315, "-", 147), (4423, "-", 15)],
  "Large T antigen": [(5907, "-", 246), (5315, "-", 1881)],
}
ok = True
for key, exp in want.items():
    got = [[(int(a), s, int(n)) for _, a, s, n in f["location"]]
           for f in g["features"] if f.get("function", "").startswith(key)
           and len(f["location"]) > 1]
    hit = exp in got
    ok &= hit
    print(("PASS" if hit else "FAIL"), key, "expected", exp, "got", got)
sys.exit(0 if ok else 1)
PY
