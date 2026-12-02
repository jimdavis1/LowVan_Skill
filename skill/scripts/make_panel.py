#!/usr/bin/env python3
"""Draw a held-out evaluation panel from the contigs the build already has.

Building the rep contigs (step 6c) downloads every contig in the taxon from
BV-BRC. The held-out panel is therefore free: take genomes from that directory,
stratified across species so one dominant species cannot carry the score, and
**exclude every genome that became a reference**.

That exclusion is the whole point and it is easy to skip. A panel containing
the genomes the references were chosen from measures routing against itself --
self-recall one level up. The same mistake in a different costume cost this
project a real measurement once already: the closterovirid transcript-edit
reference sets were extracted from the very panels the quality run scores, so
the measured RdRp miss rate was a floor rather than an estimate.

    python3 make_panel.py --contigs Contigs --metadata Contigs.metadata \\
            --close-genomes Rep-Contigs/close_genomes.json \\
            --out Panel --tsv panel.tsv --per-species 8 --max 120

Writes <out>/<genome_id>.fna plus the headerless `file, name, taxon_id` TSV
that make_gto.py wants, then:

    python3 make_gto.py     --fasta-dir Panel --metadata panel.tsv --out gto
    python3 run_gto_eval.py --gto-dir gto --repo $LOWVAN_DATA_DIR --out gto_out

Use evaluate_module.py only when comparing against a SUBMITTER's GenBank
annotation is the actual question; it goes to NCBI eutils one accession at a
time and is blocked on the network throughout.
"""
import argparse, collections, json, os, random, shutil, sys

ap = argparse.ArgumentParser()
ap.add_argument("--contigs", required=True,
                help="directory of <genome_id>.fna (or .fa/.fasta/.contigs)")
ap.add_argument("--exclude-ids",
                help="file of genome ids to hold out IN ADDITION to "
                     "--close-genomes: the genomes any reference set was "
                     "extracted from (splice, transcript-edit, second "
                     "acceptor). Leaving them in scores the module against "
                     "its own training material.")
ap.add_argument("--metadata", required=True,
                help="Contigs.metadata from fetch_contigs.py: genome_id, name, "
                     "family, genus, species, length, accession")
ap.add_argument("--close-genomes", default=None,
                help="Rep-Contigs/close_genomes.json -- the genomes to EXCLUDE")
ap.add_argument("--out", required=True)
ap.add_argument("--tsv", required=True)
ap.add_argument("--per-species", type=int, default=8)
ap.add_argument("--max", type=int, default=120)
ap.add_argument("--min-len", type=int, default=0)
ap.add_argument("--seed", type=int, default=11)
a = ap.parse_args()

meta = {}
for line in open(a.metadata):
    f = line.rstrip("\n").split("\t")
    if not f or f[0] in ("genome_id", ""): continue
    meta[f[0]] = {"name": f[1] if len(f) > 1 else "",
                  "species": f[4] if len(f) > 4 else "?",
                  "length": int(f[5]) if len(f) > 5 and f[5].isdigit() else 0,
                  "accession": f[6] if len(f) > 6 else ""}
if not meta: sys.exit("no rows read from %s" % a.metadata)

#  build_rep_contigs.py records the CONTIG it took, not the genome: the value
#  is "130329.74.con.0001", while the metadata and the contig filenames carry
#  the bare genome id "130329.74". Comparing the two as written never matches,
#  so --close-genomes excluded NOTHING and every panel silently contained the
#  reference genomes -- measured on Adenoviridae, 3 Nov 2026: 0 excluded on all
#  four modules. Strip the suffix, and keep the full string too in case a
#  future writer stores the bare id.
def _gid(s):
    i = s.find(".con.")
    return s[:i] if i > 0 else s

refacc, refgid = set(), set()
if a.close_genomes:
    for v in json.load(open(a.close_genomes)).values():
        g = v.get("genome_ids")
        if g:
            refacc.add(g); refgid.add(g); refgid.add(_gid(g))

def _src(gid):
    """Locate a genome's contig file.

    fetch_contigs.py writes `<genome_id>.contigs`, which is the kit's own
    convention, so looking only for `.fna` matches nothing and the script
    exits on "every genome was excluded -- check --close-genomes". That
    message sends you to the wrong file: the panel was empty because no
    contig was ever found, not because the exclusion list was too broad.
    """
    for ext in (".fna", ".fa", ".fasta", ".contigs"):
        p = os.path.join(a.contigs, gid + ext)
        if os.path.exists(p):
            return p
    return None


#  Reference genomes of ANY kind must be held out, not just the rep contigs.
#  Splice, transcript-edit and second-acceptor reference sets are extracted
#  FROM genomes in the dump, so a panel containing them scores the module
#  against its own training material -- self-recall wearing different clothes,
#  which is how the closterovirid transcript-edit sets were measured wrong.
#  --exclude-ids takes those genome ids; Splice-Variants/<M>/<FEAT>.fasta
#  headers begin with one.
skipped_extra = 0
exclude = set()
if a.exclude_ids:
    for line in open(a.exclude_ids):
        s = line.strip()
        if s and not s.startswith("#"):
            exclude.add(s.split()[0])
    #  Guard the ID FORM, not the count. A module with no special features
    #  legitimately excludes nothing, so "0 held out" is not by itself an
    #  error -- but an exclusion file whose ids match no contig ANYWHERE is
    #  a failed join, and then every reference genome silently stays in the
    #  panel and the recall number means nothing.
    if exclude and not any(_src(g) for g in list(exclude)[:200]):
        sys.exit("--exclude-ids: none of the %d ids in %s name a contig in "
                 "%s. This is a failed join, not an empty exclusion -- every "
                 "reference genome is still in the panel. Check the id form "
                 "before trusting any recall number from it."
                 % (len(exclude), a.exclude_ids, a.contigs))

pool = collections.defaultdict(list)
skipped_ref = 0
for gid, m in meta.items():
    if _src(gid) is None: continue
    if m["accession"] in refacc or gid in refgid:
        skipped_ref += 1; continue
    if gid in exclude:
        skipped_extra += 1; continue
    if a.min_len and m["length"] < a.min_len: continue
    pool[m["species"]].append(gid)

if not pool: sys.exit("every genome was excluded -- check --close-genomes")

random.seed(a.seed)
picked = []
for sp in sorted(pool, key=lambda s: -len(pool[s])):
    picked += random.sample(pool[sp], min(a.per_species, len(pool[sp])))
picked = picked[:a.max]

#  --out MUST be empty. This script copies the picks in and never removes
#  anything, so a re-run with different parameters leaves the previous panel
#  sitting beside the new one and make_gto.py reads the DIRECTORY, not the
#  TSV. The printed "panel: 60 genome(s)" then describes the picks while the
#  scored panel is the union of every panel ever written there.
#
#  That is not merely a bigger panel. The exclusions are re-derived each run,
#  so genomes held out NOW can still be present from a run made BEFORE the
#  reference sets existed -- which is exactly the self-recall contamination
#  the rest of this file exists to prevent. Measured on Anelloviridae,
#  30 Nov 2026: the minor pool scored 117 genomes against a 60-genome panel
#  and 5 of the strays were the splice references the module was built from.
if os.path.isdir(a.out):
    stale = [f for f in os.listdir(a.out)
             if f.endswith((".fna", ".fa", ".fasta", ".contigs"))]
    if stale:
        sys.exit("--out %s already holds %d sequence file(s).\n"
                 "  This script only ADDS, and make_gto.py reads the "
                 "directory rather than %s, so the\n  scored panel would be "
                 "this run's picks PLUS whatever is already there -- "
                 "including\n  genomes a previous run was not holding out. "
                 "Move or remove the directory and re-run."
                 % (a.out, len(stale), a.tsv))

os.makedirs(a.out, exist_ok=True)
rows = []
for gid in picked:
    shutil.copy(_src(gid), os.path.join(a.out, gid + ".fna"))
    rows.append("%s.fna\t%s\t%s" % (gid, meta[gid]["name"], gid.split(".")[0]))
open(a.tsv, "w").write("\n".join(rows) + "\n")

print("panel: %d genome(s) across %d species, drawn from %d available"
      % (len(picked), len({meta[g]["species"] for g in picked}), sum(map(len, pool.values()))))
if a.exclude_ids:
    print("held out %d genome(s) named in %s (reference sets)"
          % (skipped_extra, a.exclude_ids))
if a.close_genomes:
    #  A zero here is never good news. It means the join failed, not that the
    #  references happen to be absent -- the references were CHOSEN from this
    #  contig directory, so at least one of them is always in it. Reporting it
    #  as a count let a non-held-out panel pass for a held-out one.
    if not skipped_ref:
        sys.exit("ERROR: --close-genomes was given and 0 genomes were "
                 "excluded.\n  The references are drawn from --contigs, so "
                 "some of them are always present;\n  0 means the ids did not "
                 "join. The panel would NOT be held out. Check the id\n  shape "
                 "in %s against the .fna names in %s/."
                 % (a.close_genomes, a.contigs))
    print("       %d reference genome(s) excluded -- the panel is held out" % skipped_ref)
else:
    print("       NO --close-genomes given: the panel may contain the genomes the\n"
          "       references were chosen from, which is not a held-out measurement")
print("       wrote %s/ and %s" % (a.out, a.tsv))
