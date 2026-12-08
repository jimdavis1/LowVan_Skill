#!/usr/bin/env python3
"""Raise ONLY the cutoffs that sit at or inside their own profile's noise floor.

    lift_noise_cutoffs.py --workdir build/<M> --module <M> \
        --noise noise_final.log [--features features_<M>.json --write]

WHY THIS IS NOT derive_cutoffs.py --noise.

`derive_cutoffs.py` sets every cutoff in the module from `margin x weakest
genuine member`. That is the right rule for a feature whose collection spans
the taxon, and it is a catastrophe for a feature holding one or two sequences:
the weakest genuine member IS the only member, so the proposed cutoff is 90% of
a profile's score against itself. Measured on Bossavirus, 5 Dec 2026, that
proposed ORF64 at 4,938 bits against a shipped 76, and ORF6 at 2,100 against
25 -- thresholds no divergent genome could ever clear. Re-deriving a whole
module to fix 18 features would have broken the other 52.

So this touches only the features named in --noise, leaves every other cutoff
exactly as it is, and still measures the weakest genuine member of each one it
touches, because lifting a cutoff past that is how a feature stops being called
at all without anything erroring.

THE THREE OUTCOMES, all reported:

  LIFT      noise < lift < guard.  The cutoff rises clear of the noise floor.
  CONFLICT  the lift would reach or pass the weakest genuine member, or half
            the feature's own real signal.  Nothing changes; a curator decides
            whether to split the collection, retire the feature, or accept the
            false calls.  Raising it anyway trades visible wrong calls for
            invisible missing ones, which is worse.
  NOCHANGE  the cutoff already clears its noise floor (it moved since the
            sweep, or --noise-margin is smaller than the gap).

--noise takes noise_floor.py's own output: whitespace-separated
`module feature cutoff noise signal [loci]`, header and other modules ignored.
"""
import argparse, glob, json, os, subprocess, sys


def weakest_genuine(workdir, module, feature, min_cov, max_profiles):
    """Lowest score any of this feature's profiles gives a member it must find.

    Same rule as derive_cutoffs.py: a hit counts only if it spans --min-cov of
    its subject, because a profile's weakest RAW self-hit is routinely a short
    spurious match inside a longer member and taking it would set the floor far
    too low.  Returns None when nothing qualifies.
    """
    pssms = sorted(glob.glob(os.path.join(workdir, "Alignments", module,
                                          feature, "pssms", "*.pssm")))
    coll = os.path.join(workdir, "collections", module, feature + ".fasta")
    if not pssms or not os.path.exists(coll):
        return None
    bysub = {}
    for p in pssms[:max_profiles]:
        r = subprocess.run(["psiblast", "-in_pssm", p, "-subject", coll,
                            "-comp_based_stats", "0", "-seg", "no",
                            "-outfmt", "6 sseqid bitscore length slen"],
                           capture_output=True, text=True)
        for line in r.stdout.splitlines():
            q = line.split("\t")
            if len(q) < 4:
                continue
            sid, b, ln, sl = q[0], float(q[1]), int(q[2]), int(q[3])
            if sl and ln >= min_cov * sl and b > bysub.get(sid, -1):
                bysub[sid] = b
    return min(bysub.values()) if bysub else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--module", required=True)
    ap.add_argument("--json", help="module JSON (default <workdir>/<M>_Viral_PSSM.json)")
    ap.add_argument("--features", help="features_<M>.json to update with --write")
    ap.add_argument("--noise", required=True)
    ap.add_argument("--noise-margin", type=float, default=0.15,
                    help="fraction of the noise floor to sit above it by, with "
                         "a floor of 3 bits (default 0.15)")
    ap.add_argument("--signal-frac", type=float, default=0.5,
                    help="refuse a lift that reaches this fraction of the "
                         "feature's own real signal (default 0.5)")
    ap.add_argument("--min-cov", type=float, default=0.6)
    ap.add_argument("--max-profiles", type=int, default=4)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--write-json", action="store_true",
                    help="ALSO patch the module JSON in place. Needed because "
                         "derive_cutoffs_separation.py --write-json rewrites "
                         "EVERY cutoff in the module JSON from the foreign-score "
                         "rule, and it knows nothing about the noise floor. Run "
                         "in that order -- generate, separate, then lift with "
                         "this flag -- or the lift is computed, written to "
                         "features_<M>.json, and silently discarded before it "
                         "ships. Measured 5 Dec 2026: 198 lifts across sixteen "
                         "Orthoherpesviridae modules were lost exactly this way, "
                         "and the post-lift sweep still reported all 203 "
                         "features flagged, which is the only reason it was "
                         "caught. A shipped cutoff must clear BOTH floors: "
                         "foreign protein (separation) and self-noise (this).")
    a = ap.parse_args()

    W, M = a.workdir, a.module
    jpath = a.json or os.path.join(W, "%s_Viral_PSSM.json" % M)
    if not os.path.exists(jpath):
        sys.exit("no module JSON at %s" % jpath)
    feats = json.load(open(jpath))[M]["features"]

    rows = []
    for line in open(a.noise):
        f = line.split()
        if len(f) < 5 or f[0] != M:
            continue
        try:
            rows.append((f[1], float(f[2]), float(f[3]), float(f[4])))
        except ValueError:
            continue
    if not rows:
        sys.exit("no rows for %s in %s" % (M, a.noise))

    print("  %-18s %6s %6s %8s %7s %7s  %s"
          % ("feature", "now", "noise", "signal", "weakest", "new", "verdict"))
    out, lifted, conflict, nochange = {}, [], [], []
    for feature, now, noise, signal in sorted(rows):
        if feature not in feats:
            print("  %-18s  not in the JSON -- skipped" % feature)
            continue
        lift = int(noise + max(3.0, a.noise_margin * noise)) + 1
        wk = weakest_genuine(W, M, feature, a.min_cov, a.max_profiles)
        guard = min(x for x in (wk, a.signal_frac * signal) if x is not None)
        if lift <= now:
            verdict, new = "NOCHANGE", now
            nochange.append(feature)
        elif lift >= guard:
            verdict = ("CONFLICT noise %.0f vs weakest member %s / %.0f%% signal"
                       % (noise, "%.0f" % wk if wk is not None else "n/a",
                          100 * a.signal_frac))
            new = now
            conflict.append(feature)
        else:
            verdict, new = "LIFT", lift
            out[feature] = lift
            lifted.append(feature)
        print("  %-18s %6.0f %6.0f %8.0f %7s %7.0f  %s"
              % (feature, now, noise, signal,
                 "%.0f" % wk if wk is not None else "n/a", new, verdict))

    print("\n  %d lifted, %d conflicted, %d already clear"
          % (len(lifted), len(conflict), len(nochange)))
    if conflict:
        print("  CONFLICT (left for a curator): %s" % ", ".join(conflict))

    if a.write:
        if not a.features:
            sys.exit("--write needs --features")
        spec = json.load(open(a.features))
        n = 0
        for k, v in out.items():
            if k in spec:
                spec[k]["bit_cutoff"] = v
                n += 1
        json.dump(spec, open(a.features, "w"), indent=1, sort_keys=True)
        print("  wrote bit_cutoff on %d feature(s) -> %s" % (n, a.features))
        if not a.write_json:
            print("  now regenerate the module JSON, reinstall, and re-run the "
                  "noise sweep -- the lift is only real once the shipped JSON "
                  "has it")
    if a.write_json:
        #  Patch the module JSON directly, and take the HIGHER of the two
        #  floors: separation's value keeps foreign proteins out, the lift
        #  keeps the profile's own noise out, and a cutoff that clears only
        #  one of them is not safe.
        doc = json.load(open(jpath))
        n = 0
        for k, v in out.items():
            cur = doc[M]["features"].get(k, {}).get("bit_cutoff")
            if cur is None or v > cur:
                doc[M]["features"][k]["bit_cutoff"] = v
                n += 1
        json.dump(doc, open(jpath, "w"), indent=3, sort_keys=True)
        print("  raised bit_cutoff on %d feature(s) in %s" % (n, jpath))
        print("  now reinstall and re-run the noise sweep")
    if not a.write and not a.write_json:
        print("  (report only -- rerun with --write --features features_<M>.json)")


if __name__ == "__main__":
    main()
