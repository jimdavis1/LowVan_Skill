#!/bin/bash
#  Regression test for build_splice_refs.py, --introns.
#
#  Added 4 Dec 2026 with the multi-intron extension. It asserts two things,
#  and the second is the one that matters when this file is next touched:
#
#    1. --introns 2 builds a reference with TWO SD/SA pairs whose junctions
#       reproduce the query protein exactly. Before the extension this case
#       was unbuildable, so the published two-intron products of Torque teno
#       sus virus 2 (ORF1/1/2 and ORF2/2/3, PMID 22491450) could not be
#       written down -- not called wrongly, absent -- even though
#       get_splice_variant_features.pl has handled N introns since 1 Dec.
#
#    2. The one-intron path is BYTE-IDENTICAL to the revision before the
#       extension. Every reference set in Splice-Variants was built by that
#       path; if it moves, they all silently become something else. The old
#       revision is read out of git, so this part skips in a checkout with no
#       history rather than passing vacuously -- it says which it did.
#
#  The fixture is generated, not committed: make_fixture.py is deterministic.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
kit=$(cd "$here/../../../.." && pwd)
bsr="${BSR:-$kit/skill/scripts/build_splice_refs.py}"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

command -v tblastn >/dev/null || { echo "SKIP: no tblastn on PATH"; exit 0; }
python3 "$here/make_fixture.py" "$tmp"

echo "-- one intron (the default path)"
python3 "$bsr" --query "$tmp/q1.faa" --contigs "$tmp/c1" \
        --out "$tmp/one.fasta" --name ONE --min-contig 500 > "$tmp/one.log"
cat "$tmp/one.log"

echo "-- two introns"
python3 "$bsr" --query "$tmp/q2.faa" --contigs "$tmp/c2" --introns 2 \
        --out "$tmp/two.fasta" --name TWO --min-contig 500 > "$tmp/two.log"
cat "$tmp/two.log"

python3 - "$tmp" <<'PY'
import re, sys
tmp = sys.argv[1]
B = 'TCAG'
AAs = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
TAB = {a + b + c: AAs[i] for i, (a, b, c) in enumerate(
    (x, y, z) for x in B for y in B for z in B)}


def tr(s):
    return "".join(TAB.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def one(p):
    ls = open(p).read().split("\n")
    return ls[0][1:], "".join(l for l in ls[1:] if l and not l.startswith(">"))


def query(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">"))


fails = []
for tag, fa, qf, njunc in (("ONE", "one.fasta", "q1.faa", 1),
                           ("TWO", "two.fasta", "q2.faa", 2)):
    hdr, seq = one("%s/%s" % (tmp, fa))
    pairs = re.findall(r"SD:(\d+)-(\d+);(\d+) SA:(\d+)-(\d+);(\d+)", hdr)
    if len(pairs) != njunc:
        fails.append("%s: expected %d SD/SA pair(s), header has %d -- %s"
                     % (tag, njunc, len(pairs), hdr)); continue
    #  splice the reference by its own header, exactly as the caller does
    cuts = [(int(p[2]), int(p[5])) for p in pairs]
    prev, exons = 0, []
    for sd, sa in cuts:
        exons.append(seq[prev:sd]); prev = sa - 1
    exons.append(seq[prev:])
    prot = tr("".join(exons))
    q = query("%s/%s" % (tmp, qf))
    if prot != q + "*":
        fails.append("%s: spliced product does not reproduce the query\n"
                     "   got  %s\n   want %s*" % (tag, prot, q)); continue
    #  the junctions must sit inside codons, or the test is not testing
    if cuts[0][0] % 3 == 0:
        fails.append("%s: fixture junction 1 fell on a codon boundary" % tag)
    print("PASS %s: %d junction(s), %d aa product, exons %s"
          % (tag, njunc, len(q), [len(e) for e in exons]))

if fails:
    print("\n".join("FAIL " + f for f in fails)); sys.exit(1)
PY

echo "-- one-intron output is unchanged from the pre-extension revision"
old="$tmp/old_build_splice_refs.py"
if ( cd "$kit" && arch -arm64 /usr/bin/git show 28647ae8:skill/scripts/build_splice_refs.py ) > "$old" 2>/dev/null \
   && [ -s "$old" ]; then
  python3 "$old" --query "$tmp/q1.faa" --contigs "$tmp/c1" \
          --out "$tmp/one_old.fasta" --name ONE --min-contig 500 > /dev/null
  if cmp -s "$tmp/one.fasta" "$tmp/one_old.fasta"; then
    echo "PASS SAME: byte-identical to 28647ae8 on the one-intron case"
  else
    echo "FAIL SAME: the one-intron path moved"
    diff "$tmp/one_old.fasta" "$tmp/one.fasta" || true
    exit 1
  fi
else
  echo "SKIP SAME: 28647ae8 not readable here (shallow checkout?)"
fi
echo "ALL PASS"
