"""Score the run: the threshold off the verified-clean cells, then recall and the control rate.

HOW THE THRESHOLD IS SET. Off the verified-clean cells only, as the quantile of the statistic at
uncut coordinates on them. Never off a normal quantile: the statistic's tail is not normal and
calibration is irrelevant to it, only the ranking is. The rate is chosen first and the number falls
out, and every figure carries the population and the counts it came from.

WHAT THE NUMBERS ARE NOT. The rate at uncut control sites is NOT a false-call rate: 41 of those
sites carry the hand caller's own loss calls and 3.1% of array-chromosomes carry a whole-chromosome
shift, so some of what fires there is real. No window-conjunction rule can certify a cell against a
small one-copy event, so a rate on small events is an UPPER BOUND, with residual contamination of
the verified-clean set of at most 0.58 events per cell and plausibly about 0.26.

Run: /srv/om/venv-plot/bin/python -I tally.py <neg.jsonl> [rows.jsonl] [seta.jsonl]
"""
import collections
import json
import math
import sys

NULL_RATES = (0.10, 0.05, 0.01, 0.005, 0.001)
HEADLINE = 0.01
SIZE_ORDER = ["0.5", "1", "2", "5", "10", "20", "40", "arm", "chrom"]


def rate_text(calls, total):
    """A rate to the precision its count supports, with the counts beside it."""
    if not total:
        return "no population"
    pct = 100.0 * calls / total
    if calls == 0:
        body = "0%"
    elif calls >= 20:
        body = "%.0f%%" % pct if pct >= 10 else "%.1f%%" % pct
    else:
        body = "%.0f%%" % pct if pct >= 10 else ("%.1f%%" % pct if pct >= 1 else "%.2g%%" % pct)
    return "%s (%d of %s)" % (body, calls, format(total, ","))


def load(path):
    cells, sites = {}, []
    try:
        fh = open(path)
    except OSError:
        return cells, sites
    for line in fh:
        d = json.loads(line)
        if d.get("kind") == "cell":
            cells[d["tag"]] = d
        elif d.get("kind") == "site":
            sites.append(d)
    return cells, sites


def quantile(xs, q):
    if not xs:
        return float("nan")
    s = sorted(xs)
    i = min(len(s) - 1, max(0, int(round((1 - q) * (len(s) - 1)))))
    return s[i]


def pearson(xy):
    n = len(xy)
    if n < 20:
        return float("nan")
    mx = sum(a for a, _ in xy) / n
    my = sum(b for _, b in xy) / n
    sxy = sum((a - mx) * (b - my) for a, b in xy)
    sxx = sum((a - mx) ** 2 for a, _ in xy)
    syy = sum((b - my) ** 2 for _, b in xy)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def stat(d, r):
    """The statistic: the extreme of the ladder, with the allele channel pooled in at the small end.

    A SUM, never a gate. The divisor sqrt(k + k(k-1)r) is what two channels of correlation r carry,
    so a channel that says nothing costs nothing and a silent channel cannot veto a call.
    """
    best = d["maxAbsZ"] if d["maxAbsZ"] == d["maxAbsZ"] else 0.0
    if r == r:
        div = math.sqrt(2 + 2 * r)
        for z, s in d.get("pairs", ()):
            best = max(best, abs((z + s) / div))
    return best


neg_path = sys.argv[1]
rows_path = sys.argv[2] if len(sys.argv) > 2 else None
seta_path = sys.argv[3] if len(sys.argv) > 3 else None
ncell, nsite = load(neg_path)

# --- the channels' null correlation, off the verified-clean cells -----------------------------
pairs = [tuple(p) for s in nsite for p in s.get("pairs", ())]
R = pearson(pairs)
print("THE CHANNELS' NULL CORRELATION")
print("  intensity against the allele shoulder, over %s null readings at the small rungs of the"
      % format(len(pairs), ","))
print("  verified-clean cells: r = %.3f. The pooled divisor is sqrt(2 + 2r) = %.3f."
      % (R, math.sqrt(2 + 2 * R)))
print("  Measured, not assumed: pooling at an assumed divisor is a different statistic from the")
print("  one the threshold is read off.")

print()
print("THE NULL POPULATION")
print("  %s uncut coordinates on %d verified-clean cells, every rung of the ladder on both sides,"
      % (format(len(nsite), ","), len(ncell)))
print("  so the multiple-scale cost is paid here exactly as it is at a cut.")
for name, r in (("intensity alone", float("nan")), ("with the allele channel pooled", R)):
    null = [stat(s, r) for s in nsite]
    print("  %s:" % name)
    for q in NULL_RATES:
        t = quantile(null, q)
        above = sum(1 for x in null if x >= t)
        print("    window rate %-6s -> %8.2f   %s above it"
              % ("%.1f%%" % (100 * q), t, rate_text(above, len(null))))

THR = {"intensity alone": quantile([stat(s, float("nan")) for s in nsite], HEADLINE),
       "pooled": quantile([stat(s, R) for s in nsite], HEADLINE)}


def recall_block(sites, title, order, keyfn, firing_label=()):
    print()
    print(title)
    by = collections.defaultdict(list)
    for s in sites:
        by[keyfn(s)].append(s)
    keys = [k for k in order if k in by] + sorted(set(by) - set(order), key=str)
    print("  %-16s %-26s %-26s" % ("", "intensity alone", "with the allele channel"))
    for k in keys:
        v = by[k]
        a = sum(1 for s in v if stat(s, float("nan")) >= THR["intensity alone"])
        b = sum(1 for s in v if stat(s, R) >= THR["pooled"])
        word = "fires" if k in firing_label else "recall"
        print("  %-16s %-26s %-26s %s" % (k, rate_text(a, len(v)), rate_text(b, len(v)), word))
    return by


if rows_path:
    rcell, rsite = load(rows_path)
    cut = [s for s in rsite if not s["label"].startswith("uncut-")]
    ctl = [s for s in rsite if s["label"].startswith("uncut-")]
    print()
    print("=" * 78)
    print("RECALL ON THE HAND CALLER'S READABLE SEGMENTAL ROWS, at the %.0f%% window rate"
          % (100 * HEADLINE))
    print("  thresholds: %.2f intensity alone, %.2f pooled."
          % (THR["intensity alone"], THR["pooled"]))
    print("  CAVEAT: 85 rows, 30% of both sheets, name no chromosome, so no coordinate exists to")
    print("  read on them and they are outside every figure here.")
    by = recall_block(cut, "  by the hand caller's class:",
                      ["loss", "gain", "copy-neutral", "nothing"], lambda s: s["label"],
                      firing_label=("nothing",))
    called = [s for s in cut if s["label"] in ("loss", "gain", "copy-neutral")]
    print("  %-16s %-26s %-26s %s"
          % ("every change", rate_text(sum(1 for s in called
                                           if stat(s, float("nan")) >= THR["intensity alone"]),
                                      len(called)),
             rate_text(sum(1 for s in called if stat(s, R) >= THR["pooled"]), len(called)),
             "recall"))
    for k in ("loss", "gain"):
        v = [s for s in by.get(k, ()) if stat(s, R) >= THR["pooled"]]
        if v:
            right = sum(1 for s in v if s["says"] == k)
            print("  direction from the absolute ruler on %s: %s" % (k, rate_text(right, len(v))))
    unc = sum(1 for s in cut if s["verdict"] == "uncallable")
    print("  verdict uncallable, no threshold yet in the chip profile: %s"
          % rate_text(unc, len(cut)))

    print()
    print("THE RATE AT UNCUT CONTROL SITES, at the same thresholds")
    print("  NOT a false-call rate: 41 of these sites carry the hand caller's own loss calls, and")
    print("  3.1% of array-chromosomes carry a whole-chromosome shift, so some of this is real.")
    recall_block(ctl, "  by the class the row carries elsewhere:", [],
                 lambda s: s["label"][6:], firing_label=tuple(
                     sorted({s["label"][6:] for s in ctl})))
    print("  on %d arrays, %s coordinates in all" % (len(rcell), format(len(ctl), ",")))

if seta_path:
    scell, ssite = load(seta_path)
    if ssite:
        print()
        print("=" * 78)
        print("RECALL ON THE CONSTRUCTED POSITIVES OF TRUTH SET-A, at the same thresholds")
        print("  Each event read at BOTH its edges, so a cut is scored the same way as a real one.")
        recall_block(ssite, "  by requested size, in megabases:", SIZE_ORDER,
                     lambda s: s["label"].rsplit("-", 1)[0].split("-", 1)[1])
        recall_block(ssite, "  by copy state (cn0 near-nullisomy, cn1 one copy):", ["cn0", "cn1"],
                     lambda s: s["label"].split("-")[0])
        print("  %d events, %d edges, %d cells" % (len(ssite) // 2, len(ssite), len(scell)))

print()
print("THE CELLS")
for name, cc in (("verified-clean", ncell),):
    vals = list(cc.values())
    if not vals:
        continue
    unref = [c["unreferenced"] for c in vals if isinstance(c["unreferenced"], (int, float))]
    print("  %-17s %3d cells, %s centred on a majority of 8 autosomes or more,"
          % (name, len(vals), rate_text(sum(1 for c in vals if c["centred"]), len(vals))))
    print("  %-17s %s Y bearing, per-probe reference unmatched on at most %d markers,"
          % ("", rate_text(sum(1 for c in vals if c["hasY"]), len(vals)), max(unref or [0])))
    print("  %-17s chrX refused as a one-copy anchor on %s, the sex-matched-chrX profile"
          % ("", rate_text(sum(1 for c in vals if c["xUsable"] is False), len(vals))))
print()
print("SMALL EVENTS. Any rate quoted on an event under about 2 Mb is an UPPER BOUND: no")
print("window-conjunction rule certifies a cell against a small one-copy event, and the residual")
print("contamination of the verified-clean set is at most 0.58 events per cell, plausibly ~0.26.")
