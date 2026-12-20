#!/usr/bin/env python3
"""Build a PUBLIC copy of ARTIFACTS.md whose links anyone can open.

WHY. Every `claude.ai/artifact/...` link in ARTIFACTS.md is PRIVATE and
cannot be made public. Confirmed 30 Nov 2026 by reading an artifact's own
sharing state: this organization's admin has turned off public artifact
links, so the Share menu offers only named individuals and people inside the
organization. A reader outside it signs in and is still refused. Those 838
links are unusable to the audience a public repository has, and no setting on
this side changes that.

What IS public is this repository, served by GitHub Pages: every committed
`reports/*.html` renders at

    https://jimdavis1.github.io/LowVan_Skill/reports/<file>.html

verified 30 Nov 2026 across all 474 tracked HTML files -- 474 of 474 return
200 with no sign-in.

WHAT THIS DOES. It is a link rewrite, not a new document. The output keeps
ARTIFACTS.md's structure exactly -- the same matrix, the same per-taxon
tables, the same prose -- and only changes where each link points:

    [live](https://claude.ai/artifact/ID)  ->  [live](<pages>/reports/<file>)
    [source](reports/<file>)               ->  [source](<pages>/reports/<file>)
    [src only](reports/<file>)             ->  [live](<pages>/reports/<file>)

A page with no committed file has nothing to serve, so its link becomes the
plain text `private` rather than a link that 404s or, worse, one that looks
public and is not.

An earlier version of this script invented its own layout. That was the wrong
instinct: the index people already know how to read is the one to keep.

INPUT IS ARTIFACTS.md, NOT published.tsv. That TSV is refreshed by hand from
an `Artifact list` call and had drifted -- regenerating ARTIFACTS.md on
30 Nov 2026 rolled five dates back a day and dropped a source link, because
republishes were never pasted in. The committed index is the more current of
the two, so this reads it and re-derives nothing.

Writes PUBLIC_ARTIFACTS.md and index.html (the same content rendered, and the
Pages landing page -- the repo has no other index.html, so without it the
site root 404s).

    python3 reports/gen_public_index.py
"""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def pages_base():
    """Derive the Pages URL from the git remote rather than hardcoding it, so
    a fork or a rename does not publish 400-odd links to someone else's site.

    Read .git/config rather than shelling out to git. On this machine the
    system `git` is an xcrun shim, and the x86_64 anaconda Python cannot load
    the arm64-only libxcrun -- so subprocess git returns empty with no error
    the caller sees, which silently produced zero rows the first time this
    ran. Parsing the file has no such dependency.
    """
    cfg = os.path.join(ROOT, ".git", "config")
    url = ""
    if os.path.exists(cfg):
        m = re.search(r'\[remote "origin"\][^\[]*?url\s*=\s*(\S+)',
                      open(cfg, errors="replace").read(), re.S)
        if m:
            url = m.group(1).strip()
    url = os.environ.get("LOWVAN_PAGES_REMOTE", url)
    #  AND THE ORIGIN HAS TO BE ON GITHUB. The chained checkouts on this
    #  machine point kit-new12's origin at the local path
    #  /Users/jdavis/lowvan_runtime/kit-verify, which matches the pattern
    #  below and yielded "https://lowvan_runtime.github.io/kit-verify/" --
    #  so running this from the wrong checkout rewrote 1,227 public links to
    #  a site that does not exist, with no error. Measured 20 Dec 2026.
    #  Refuse a remote that is not a GitHub URL instead of inventing a host.
    if not re.search(r"(^git@github\.com[:/]|//github\.com/)", url):
        sys.exit("refusing to derive a Pages URL from a non-GitHub origin: %r\n"
                 "  (%s)\n"
                 "  Run this in the checkout whose origin IS the GitHub repo, "
                 "or set LOWVAN_PAGES_REMOTE to that repo URL." % (url, cfg))
    m = re.search(r"[:/]([^/:]+)/([^/]+?)(?:\.git)?$", url)
    if not m:
        sys.exit("cannot derive the Pages URL: no origin remote in %s (got "
                 "%r). Set LOWVAN_PAGES_REMOTE to the repo URL." % (cfg, url))
    return "https://%s.github.io/%s/" % (m.group(1).lower(), m.group(2))


ART = re.compile(r"\[(live|open)\]\(https://claude\.ai/artifact/([A-Za-z0-9]+)\)")
SRC = re.compile(r"\[(source|src only)\]\(reports/([A-Za-z0-9._-]+\.html)\)")
ANY_SRC = re.compile(r"\[([^\]]+)\]\(reports/([A-Za-z0-9._-]+\.html)\)")


def id_to_file(md):
    """artifact id -> committed filename, learned from the per-taxon tables.

    Those rows carry both -- `| title | [open](...ID) | [source](reports/F) |`
    -- so one pass over them resolves the matrix cells further up, which carry
    only the id. Built from the file itself rather than from published.tsv so
    a pairing this index does not already make cannot be invented here.
    """
    out = {}
    for line in md.split("\n"):
        a, s = ART.search(line), SRC.search(line)
        if a and s:
            out[a.group(2)] = s.group(2)
    return out


def rewrite(md, base, idmap):
    """ARTIFACTS.md -> the same document with public links."""
    stats = {"linked": 0, "private": 0, "src": 0}

    def art(m):
        f = idmap.get(m.group(2))
        if f:
            stats["linked"] += 1
            return "[%s](%sreports/%s)" % (m.group(1), base, f)
        stats["private"] += 1
        return "private"

    def src(m):
        stats["src"] += 1
        #  "src only" meant: the file is here, it was never published as its
        #  own page. On the public site that distinction is gone -- it is as
        #  readable as anything else -- so it reads as a live link.
        label = "live" if m.group(1) == "src only" else "source"
        return "[%s](%sreports/%s)" % (label, base, m.group(2))

    out = ART.sub(art, md)
    out = SRC.sub(src, out)
    #  "Built but never published, source is here: [label](reports/f)"
    out = ANY_SRC.sub(lambda m: "[%s](%sreports/%s)" % (m.group(1), base, m.group(2)), out)
    return out, stats


HEADER = """<!-- Generated by reports/gen_public_index.py -- do not edit. -->
# Public pages

This is [ARTIFACTS.md](ARTIFACTS.md) with every link pointing at the copy
**anyone can open**, served from this repository by GitHub Pages. No account,
no sign-in.

The links in `ARTIFACTS.md` itself go to claude.ai, where **every page is
private**: this organization has public artifact links turned off, so those
URLs cannot be opened from outside it and cannot be made public. The pages
below are the same documents, served from here instead.

A page shown as `private` has no committed file in this repository, so there
is nothing to serve for it.

**Citations on these pages have not been curator-checked.** They sit in a
field named `PMID_claude_generated`: found by a language model, unverified.
Treat them as leads, not references.

"""


def to_html(md, base):
    """Render the markdown subset this document uses: headings, paragraphs,
    tables, links, bold and code. A full parser is not needed -- the input is
    machine-generated and regular -- and not depending on one keeps this
    runnable anywhere the rest of the kit runs."""
    def esc(s):
        return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    def inline(s):
        s = esc(s)
        s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
        s = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", s)
        s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', s)
        s = re.sub(r"&lt;(https?://[^&]+)&gt;", r'<a href="\1">\1</a>', s)
        return s

    out, lines, i = [], md.split("\n"), 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("<!--"):
            i += 1; continue
        h = re.match(r"^(#{1,4})\s+(.*)$", ln)
        if h:
            lvl = len(h.group(1))
            out.append("<h%d id=\"%s\">%s</h%d>"
                       % (lvl, re.sub(r"[^a-z0-9]+", "-", h.group(2).lower()),
                          inline(h.group(2)), lvl))
            i += 1; continue
        if ln.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:|-]+\|$", lines[i + 1]):
            head = [c.strip() for c in ln.strip("|").split("|")]
            out.append('<div class="tw"><table><thead><tr>'
                       + "".join("<th>%s</th>" % inline(c) for c in head)
                       + "</tr></thead><tbody>")
            i += 2
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip("|").split("|")]
                out.append("<tr>" + "".join("<td>%s</td>" % inline(c) for c in cells) + "</tr>")
                i += 1
            out.append("</tbody></table></div>")
            continue
        if not ln.strip():
            i += 1; continue
        para = []
        while i < len(lines) and lines[i].strip() and not lines[i].startswith(("|", "#")):
            para.append(lines[i]); i += 1
        out.append("<p>%s</p>" % inline(" ".join(para)))
    return PAGE % {"body": "\n".join(out)}


PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>LowVan Public Pages</title>
<meta name="description" content="Every publicly readable page from the LowVan viral annotation module project.">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Newsreader:ital,opsz,wght@0,6..72,400;0,6..72,600;1,6..72,400&amp;family=IBM+Plex+Mono:wght@400;500;600&amp;display=swap">
<style>
  :root{--ink:#1b2320;--ink-2:#3f4b46;--ink-3:#6b7873;--ground:#f7f6f1;--panel:#fff;
    --rule:#ddded6;--leaf:#2f6b4f;--leaf-soft:#e6efe8;--shadow:0 1px 2px rgba(27,35,32,.05);}
  @media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
    --ink:#e7eae5;--ink-2:#b3bdb7;--ink-3:#848f89;--ground:#12100d;--panel:#1a1f1c;
    --rule:#2e3733;--leaf:#7fc09b;--leaf-soft:#1c2c23;--shadow:0 1px 2px rgba(0,0,0,.4);}}
  :root[data-theme="dark"]{--ink:#e7eae5;--ink-2:#b3bdb7;--ink-3:#848f89;--ground:#12100d;
    --panel:#1a1f1c;--rule:#2e3733;--leaf:#7fc09b;--leaf-soft:#1c2c23;
    --shadow:0 1px 2px rgba(0,0,0,.4);}
  *{box-sizing:border-box}
  body{background:var(--ground);color:var(--ink);font-family:"Newsreader",Georgia,serif;
    font-size:17px;line-height:1.6;margin:0;-webkit-font-smoothing:antialiased;}
  .wrap{max-width:70rem;margin:0 auto;padding:44px 16px 72px;}
  h1{font-size:2.1rem;font-weight:600;letter-spacing:-.015em;margin:0 0 .3rem;line-height:1.15;}
  h2{font-size:1.3rem;font-weight:600;margin:2.4rem 0 .7rem;padding-top:1.1rem;
    border-top:1px solid var(--rule);scroll-margin-top:1rem;}
  h3{font-size:1.02rem;font-weight:600;margin:1.8rem 0 .5rem;scroll-margin-top:1rem;}
  p{margin:.8rem 0;max-width:72ch;color:var(--ink-2);}
  a{color:var(--leaf);text-decoration:none;}a:hover{text-decoration:underline;}
  strong{color:var(--ink);font-weight:600;}
  code{font-family:"IBM Plex Mono",monospace;font-size:.845em;background:var(--leaf-soft);
    color:var(--ink);padding:.1em .38em;border-radius:3px;}
  .tw{overflow-x:auto;margin:1.1rem 0;}
  table{border-collapse:collapse;width:100%%;font-size:.88rem;}
  th,td{text-align:left;padding:.42rem .65rem;border-bottom:1px solid var(--rule);
    white-space:nowrap;}
  th{font-family:"IBM Plex Mono",monospace;font-size:.69rem;font-weight:600;letter-spacing:.07em;
    text-transform:uppercase;color:var(--ink-3);border-bottom:1.5px solid var(--ink-3);}
  tbody tr:hover{background:var(--panel);}
  tbody tr:last-child td{border-bottom:none;}
  td:first-child{white-space:normal;}
  footer{margin-top:3rem;padding-top:1.1rem;border-top:1px solid var(--rule);
    color:var(--ink-3);font-size:.83rem;}
</style></head><body><div class="wrap">
%(body)s
<footer>Generated by <code>reports/gen_public_index.py</code> from <code>ARTIFACTS.md</code>.
Built with the LowVan module kit &middot; <code>jimdavis1/LowVan_Skill</code></footer>
</div></body></html>
"""


def main():
    base = pages_base()
    md = open(os.path.join(ROOT, "ARTIFACTS.md"), errors="replace").read()

    #  Drop the original's own header, which explains that artifacts live on
    #  claude.ai and are private -- true of that file, the opposite of this
    #  one, and the single most misleading paragraph to carry over.
    body = md.split("## At a glance", 1)
    body = "## At a glance" + body[1] if len(body) == 2 else md

    #  Drop "Superseded". It lists OLDER claude.ai URLs of pages the tables
    #  above already carry, so there is no public equivalent of any of them --
    #  every row would read `private` under prose promising they "still
    #  resolve". A section that is entirely dead links is worse than absent.
    body = body.split("## Superseded")[0].rstrip() + "\n"

    public, stats = rewrite(body, base, id_to_file(md))
    out_md = HEADER + public
    open(os.path.join(ROOT, "PUBLIC_ARTIFACTS.md"), "w").write(out_md)
    open(os.path.join(ROOT, "index.html"), "w").write(to_html(out_md, base))

    files = set(re.findall(re.escape(base) + r"reports/([A-Za-z0-9._-]+\.html)", out_md))
    missing = sorted(f for f in files if not os.path.exists(os.path.join(HERE, f)))
    print("PUBLIC_ARTIFACTS.md and index.html")
    print("  %d artifact link(s) rewritten to the public copy" % stats["linked"])
    print("  %d source link(s) rewritten" % stats["src"])
    print("  %d page(s) have no committed file and read as `private`" % stats["private"])
    print("  %d distinct page(s) linked" % len(files))
    print("  base: %s" % base)
    if missing:
        print("  BROKEN -- %d link(s) point at a file that is not here:" % len(missing))
        for f in missing:
            print("     ", f)
        return 1
    print("  every link resolves to a file in reports/")
    return 0


sys.exit(main())
