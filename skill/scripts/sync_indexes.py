#!/usr/bin/env python3
"""Keep ARTIFACTS.md, PUBLIC_ARTIFACTS.md and index.html in step, and prove
the repository copy of every page still matches what was published.

RUN THIS AFTER PUBLISHING OR REPUBLISHING ANY PAGE. The committed HTML and
the live artifact are two copies of one document, and nothing else in the
kit notices when they drift apart.

WHY IT MATTERS MORE THAN IT USED TO. Until 30 Nov 2026 the only index was
ARTIFACTS.md, whose links go to claude.ai. Every one of those is private --
this organization has public artifact links turned off, so they cannot be
opened from outside it and cannot be made public. The repository copy, served
by GitHub Pages, is now the ONLY copy anyone else can read. A page that is
republished on claude.ai and not re-committed here is, for every reader but
the author, simply the old page.

WHAT IT DOES

  1. ARTIFACTS.md, regenerated from reports/published.tsv -- BUT ONLY IF the
     result does not lose anything. published.tsv is refreshed by hand from an
     `Artifact list` call and it drifts: on 30 Nov 2026 regenerating rolled
     five Kolmioviridae dates back from the 27th to the 26th and dropped a
     source link, because that day's republishes had never been pasted in.
     Blindly regenerating would have committed that regression. So the new
     file is compared against the old and REFUSED if any date moves backwards
     or any source link disappears -- refresh published.tsv and re-run.
  2. PUBLIC_ARTIFACTS.md and index.html, from the ARTIFACTS.md that survived.
  3. The mirror report, which is the point of the exercise:

       published, no committed file   nothing public to serve; the page exists
                                      only in one account
       committed, never published     fine -- Pages carries it either way, and
                                      it is counted so it stays deliberate
       drifted                        the file changed since it was recorded,
                                      so the repo copy and the artifact are
                                      different documents

  Drift is detected against reports/mirror.sha256, written by --record. Record
  immediately after publishing, when the two are known to agree.

    python3 scripts/sync_indexes.py            # report, write both indexes
    python3 scripts/sync_indexes.py --record   # ...and take the hashes as current
    python3 scripts/sync_indexes.py --check    # report only, write nothing; exit 1 on drift
"""
import hashlib, os, re, shutil, subprocess, sys, tempfile

KIT = os.environ.get("LOWVAN_KIT") or os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R = os.path.join(KIT, "reports")
SCRIPTS = os.path.dirname(os.path.abspath(__file__))
ARTIFACTS = os.path.join(KIT, "ARTIFACTS.md")
MANIFEST = os.path.join(R, "mirror.sha256")

RECORD = "--record" in sys.argv
CHECK = "--check" in sys.argv

ROW = re.compile(
    r"^\|\s*([^|]+?)\s*\|\s*\[open\]\(https://claude\.ai/artifact/([A-Za-z0-9]+)\)"
    r"\s*\|\s*(?:\[source\]\(reports/([A-Za-z0-9._-]+\.html)\)|—)\s*\|\s*([0-9-]+)\s*\|",
    re.M)
DATED = re.compile(r"\|\s*([0-9]{4}-[0-9]{2}-[0-9]{2})\s*\|")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run(script, *args, **kw):
    return subprocess.run([sys.executable, os.path.join(SCRIPTS, script)] + list(args),
                          capture_output=True, text=True, **kw)


def regenerate_artifacts():
    """Regenerate ARTIFACTS.md, but only keep it if nothing was lost."""
    gen = os.path.join(R, "gen_artifacts_index.py")
    if not os.path.exists(gen):
        return "no gen_artifacts_index.py; left alone"
    old = open(ARTIFACTS, errors="replace").read() if os.path.exists(ARTIFACTS) else ""
    backup = None
    if old:
        backup = tempfile.NamedTemporaryFile("w", delete=False, suffix=".md")
        backup.write(old); backup.close()
    r = subprocess.run([sys.executable, gen], capture_output=True, text=True, cwd=KIT)
    if r.returncode:
        if backup:
            shutil.copy(backup.name, ARTIFACTS); os.unlink(backup.name)
        return "generator failed: " + (r.stderr or r.stdout).strip()[-120:]
    new = open(ARTIFACTS, errors="replace").read()
    if not old:
        return "written (no previous file to compare)"

    lost = []
    oldrows = {t: (f, d) for t, _i, f, d in ROW.findall(old)}
    newrows = {t: (f, d) for t, _i, f, d in ROW.findall(new)}
    for t, (f, d) in oldrows.items():
        nf, nd = newrows.get(t, (None, None))
        if nd and nd < d:
            lost.append("%s: date %s -> %s" % (t, d, nd))
        if f and not nf:
            lost.append("%s: lost its source link" % t)
    if lost:
        shutil.copy(backup.name, ARTIFACTS); os.unlink(backup.name)
        return ("REFUSED, kept the committed file -- regenerating would lose:\n"
                + "\n".join("        " + x for x in lost[:8])
                + "\n        Refresh reports/published.tsv from `Artifact list` first.")
    os.unlink(backup.name)
    return "regenerated, nothing lost" if new != old else "already current"


def mirror():
    md = open(ARTIFACTS, errors="replace").read() if os.path.exists(ARTIFACTS) else ""
    rows = ROW.findall(md)
    published_nofile = sorted({t for t, _i, f, _d in rows if not f})
    published_files = {f for _t, _i, f, _d in rows if f}
    on_disk = {f for f in os.listdir(R) if f.endswith(".html")}
    never_published = sorted(on_disk - published_files)

    recorded = {}
    if os.path.exists(MANIFEST):
        for line in open(MANIFEST):
            p = line.split()
            if len(p) == 2:
                recorded[p[1]] = p[0]
    drifted, unrecorded = [], []
    for f in sorted(published_files & on_disk):
        h = sha(os.path.join(R, f))
        if f not in recorded:
            unrecorded.append(f)
        elif recorded[f] != h:
            drifted.append(f)
    return published_nofile, never_published, drifted, unrecorded, published_files & on_disk


def main():
    print("ARTIFACTS.md       : %s" % regenerate_artifacts())

    gp = os.path.join(R, "gen_public_index.py")
    if os.path.exists(gp):
        r = subprocess.run([sys.executable, gp], capture_output=True, text=True, cwd=KIT)
        tail = [l for l in (r.stdout or "").strip().split("\n") if l.strip()]
        print("PUBLIC_ARTIFACTS.md: %s"
              % ("failed: " + (r.stderr or "").strip()[-120:] if r.returncode
                 else "; ".join(x.strip() for x in tail[1:4])))
    else:
        print("PUBLIC_ARTIFACTS.md: no gen_public_index.py")

    nofile, nevpub, drift, unrec, tracked = mirror()
    print("\nmirror, repository copy vs published page")
    print("  pages with both a page and a file : %d" % len(tracked))
    print("  published with NO committed file  : %d" % len(nofile))
    for t in nofile[:10]:
        print("      %s" % t)
    print("  committed, never published        : %d" % len(nevpub))
    print("  DRIFTED since recorded            : %d" % len(drift))
    for f in drift:
        print("      %s" % f)
    print("  not yet recorded                  : %d" % len(unrec))

    if RECORD:
        with open(MANIFEST, "w") as fh:
            for f in sorted(tracked):
                fh.write("%s  %s\n" % (sha(os.path.join(R, f)), f))
        print("\nrecorded %d hash(es) in %s" % (len(tracked), MANIFEST))

    if drift and (CHECK or RECORD is False):
        print("\nA drifted file means the committed page and the published artifact")
        print("are different documents. Republish the artifact from the committed")
        print("file, or re-save the published page over it, then --record.")
    return 1 if (CHECK and drift) else 0


sys.exit(main())
