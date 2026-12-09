#!/bin/bash
#  Regression test for get_splice_variant_features.pl: the wrap path and HSP chaining.
#
#  Input: EBV genome 10376.11324 (166 kb, one contig). LMP-2A exon 1 lies right
#  of the fused terminal repeats and exons 2-8 at the left end, so the product
#  crosses the ends of the deposited sequence. The repeats in this deposit are
#  broken by runs of N and differ in copy number from the reference used here,
#  10376.4032 (NOT the genome's own reference): no single BLAST HSP spans it.
#
#  Exercises: the wrapped view and unwrap_loc (exon 1 maps to 162873, exons
#  2-8 to the left end) and chain_blastn_hsps (the reference is called from
#  several HSPs whose gaps all fall in intron 1).
#
#  Expected (8 exons, 498 aa), from the leave-one-out run of 9 Dec 2026:
#    (162873,+,356) (163,+,215) (465,+,99) (645,+,249) (976,+,81)
#    (1131,+,171) (1385,+,216) (1658,+,107)
#
#  If LMP-2A is missing, the caller has lost HSP chaining for wrapped features
#  or the wrap itself; if exon 1 lands near 0 or past the genome end, unwrap_loc
#  is broken. Restore from git history; do not edit this test.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
kit=$(cd "$here/../../.." && pwd)
tmp=$(mktemp -d)
perl "${SPLICE_CALLER:-$kit/annotate/get_splice_variant_features.pl}" \
     -i "$here/ebv_11324.gto" -o "$tmp/out.gto" \
     -j "$here/Viral_PSSM.json" -d "$here/Splice-Variants" -a 2 -t "$tmp/wd" \
     2> "$tmp/stderr.txt" || { cat "$tmp/stderr.txt"; exit 1; }
python3 - "$tmp/out.gto" <<'PY'
import json, sys
g = json.load(open(sys.argv[1]))
exp = [(162873, "+", 356), (163, "+", 215), (465, "+", 99), (645, "+", 249),
       (976, "+", 81), (1131, "+", 171), (1385, "+", 216), (1658, "+", 107)]
got = [[(int(a), s, int(n)) for _, a, s, n in f["location"]]
       for f in g["features"] if f.get("function", "").startswith("Membrane protein LMP-2A")]
aa = [len(f.get("protein_translation", "")) for f in g["features"]
      if f.get("function", "").startswith("Membrane protein LMP-2A")]
ok = exp in got and 498 in aa
print(("PASS" if ok else "FAIL"), "LMP-2A expected", exp, "aa 498; got", got, aa)
sys.exit(0 if ok else 1)
PY
