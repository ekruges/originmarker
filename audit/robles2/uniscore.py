"""Score the uniparental claim, and only that claim.

TWO CLAIMS, NEVER ONE NUMBER. "Is this material uniparental" is answerable from a single array and
is scored here. "Which parent" is not, except that a Y proves a paternal contribution, and no
recall is reported for it because there is no trio in this material to score it against. The second
claim does not borrow the first's number anywhere in this output.

THE THRESHOLD IS THE EUPLOID CONTROLS' OWN CENTILE, so the rate at which a euploid cell reads
uniparental is fixed by construction and the recall is the only free quantity.

Run: /srv/om/venv-plot/bin/python -I uniscore.py uni.jsonl
"""
import json
import sys

FALSE_RATES = (0.028, 0.05)


def rate_text(calls, total):
    if not total:
        return "no population"
    pct = 100.0 * calls / total
    if calls == 0:
        return "0%% (0 of %d)" % total
    body = "%.0f%%" % pct if pct >= 10 else "%.1f%%" % pct
    return "%s (%d of %d)" % (body, calls, total)


def quantile(xs, q):
    s = sorted(xs)
    if not s:
        return float("nan")
    i = min(len(s) - 1, max(0, int(round(q * (len(s) - 1)))))
    return s[i]


def auc(pos, neg):
    """The chance a one-copy cell reads more one-copy than a euploid cell, ties at a half."""
    if not pos or not neg:
        return float("nan")
    w = sum((1.0 if a > b else 0.5 if a == b else 0.0) for a in pos for b in neg)
    return w / (len(pos) * len(neg))


rows = []
errs = 0
for line in open(sys.argv[1]):
    d = json.loads(line)
    if d.get("kind") == "error":
        errs += 1
        continue
    rows.append(d)

eup = [r for r in rows if r["class"] == "euploid"]
one = [r for r in rows if r["class"] == "onecopy"]

print("CLAIM ONE: IS THIS MATERIAL UNIPARENTAL")
print("  %d euploid control arrays and %d whole-genome one-copy arrays, by the hand caller's own"
      % (len(eup), len(one)))
print("  free-text class. %d arrays could not be read and are outside every figure." % errs)
print()
print("  Intensity is absent from this table on purpose: every intensity reference the tool uses is")
print("  normalised inside the cell, so a uniform ploidy change moves none of them. Recall is 0 by")
print("  construction and measured elsewhere it reads AUC 0.343, below chance.")
print()

# A channel, the direction a one-copy cell moves, and whether it is read low or high.
CHANNELS = (
    ("band", "low", "the middle band's prominence"),
    ("het", "low", "the heterozygous share"),
    ("lmaxSk", "high", "the homozygous run, no-calls skipped"),
    ("lmax", "high", "the homozygous run, a no-call breaking it"),
)

print("  %-10s %9s %9s %7s   %s" % ("channel", "euploid", "one copy", "AUC", "recall at a euploid rate of"))
print("  %-10s %9s %9s %7s   %-16s %-16s" % ("", "median", "median", "", "2.8%", "5%"))
best = {}
for key, side, _label in CHANNELS:
    e = [r[key] for r in eup if isinstance(r.get(key), (int, float)) and r[key] == r[key]]
    o = [r[key] for r in one if isinstance(r.get(key), (int, float)) and r[key] == r[key]]
    if not e or not o:
        continue
    # Orient so "larger means more one-copy" for the AUC, whichever way the channel reads.
    sg = 1.0 if side == "high" else -1.0
    a = auc([sg * v for v in o], [sg * v for v in e])
    cells = []
    for fr in FALSE_RATES:
        thr = quantile(e, 1 - fr) if side == "high" else quantile(e, fr)
        hit = sum(1 for v in o if (v >= thr if side == "high" else v <= thr))
        false = sum(1 for v in e if (v >= thr if side == "high" else v <= thr))
        cells.append("%s at %s" % (rate_text(hit, len(o)),
                                   ("%.4g" % thr) if abs(thr) < 1000 else "%.0f" % thr))
        best.setdefault(key, {})[fr] = (thr, hit, len(o), false, len(e))
    print("  %-10s %9.4g %9.4g %7.3f   %-24s %-24s"
          % (key, quantile(e, 0.5), quantile(o, 0.5), a, cells[0], cells[1]))

print()
print("  The threshold on each line is the euploid controls' own centile, so the false rate is")
print("  fixed by construction and the recall is the only free quantity on the line.")
print()
print("  CAVEAT, UNRESOLVED. The labels are the hand caller's own 23X, 23Y and haploid karyotype")
print("  calls. If she read ploidy off the array's allele track then these channels are AGREEING")
print("  WITH HER METHOD rather than validating against it. The provenance is not resolvable from")
print("  the material here and every figure above carries it.")

# What the product would call, at the thresholds the product would carry.
print()
print("CLAIM TWO: WHICH PARENT")
yp = [r for r in one if r.get("yPresent") is True]
yn = [r for r in one if r.get("yPresent") is False]
yu = [r for r in one if r.get("yPresent") is None]
print("  NO RECALL IS REPORTED HERE, and that is the finding rather than a gap in the work. Naming")
print("  the parent of a genome needs the parents' own genotypes. This material holds no trio:")
print("  measured over the cohort, 20 cells have one parent array and 0 have two.")
print("  The one orientation a single array supports is the Y, which can only have come from a")
print("  father. Of the %d whole-genome one-copy arrays: %d carry a Y and are therefore paternal in"
      % (len(one), len(yp)))
print("  origin, %d carry none and are NOT thereby maternal, and %d could not be read for a Y."
      % (len(yn), len(yu)))
print("  An absent Y is not evidence of a maternal origin, and nothing here names a parent.")

named = [r for r in rows if r.get("says") and ("mother" in r["says"] or "father" in r["says"])
         and "needs the parents" not in r["says"] and "which father is not read" not in r["says"]]
print()
print("  Every orientation sentence this run produced was checked for a named parent: %d of %d name"
      % (len(named), len(rows)))
print("  one. A sentence naming a parent from a single array would be the same failure as the old")
print("  harness handing itself the answer.")

print()
print("WHAT TO PUT IN THE PROFILE, if the owner accepts the circularity caveat above:")
for key in ("band", "lmaxSk"):
    if key in best:
        thr, hit, n, false, ne = best[key][0.05]
        print("  %-8s threshold %10.4g   recall %-18s   euploid rate %s"
              % (key, thr, rate_text(hit, n), rate_text(false, ne)))
