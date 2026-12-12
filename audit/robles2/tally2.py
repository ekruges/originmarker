"""Score the run: both detectors, three sets, and every threshold read off verified-clean cells.

HOW THE THRESHOLD IS SET, and why it is not one number. The statistic is read at every rung of the
ladder against every reference on both sides, and on this material the NULL's own extreme reaches
|z| 19 to 28 at the 1% to 0.1% rate, because the widest rungs carry long-range structure the
dispersion factor only partly absorbs. One threshold on the ladder's extreme is therefore set by the
widest rungs, and a small event can never clear it whatever its own reading says. So each band of
span gets its own threshold, read off the same verified-clean null coordinates, and one per-band
rate q is chosen so that the share of null COORDINATES firing in any band is the stated rate. One
parameter, and the overall rate is measured rather than assumed.

WHAT THE NUMBERS ARE NOT. The rate at uncut control sites is NOT a false-call rate: 41 of those
sites carry the hand caller's own loss calls and 3.1% of array-chromosomes carry a whole-chromosome
shift, so some of what fires there is real. No window-conjunction rule can certify a cell against a
small one-copy event, so a rate on small events is an UPPER BOUND, with residual contamination of
the verified-clean set of at most 0.58 events per cell and plausibly about 0.26.

Run: /srv/om/venv-plot/bin/python -I tally2.py <neg.jsonl> [rows.jsonl] [seta.jsonl]
"""
import collections
import json
import math
import sys

TARGET = 0.01
BANDS = ["0.5", "1", "2", "5", "10", "20", "40", "whole"]
SIZE_ORDER = ["0.5", "1", "2", "5", "10", "20", "40", "arm", "chrom"]
SMALL = ("0.5", "1")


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
    errs = 0
    try:
        fh = open(path)
    except OSError:
        return cells, sites, errs
    for line in fh:
        d = json.loads(line)
        k = d.get("kind")
        if k == "cell":
            cells[d["tag"]] = d
        elif k == "site":
            sites.append(d)
        elif k == "error":
            errs += 1
    return cells, sites, errs


def quantile(xs, q):
    """The value the top q of xs reaches. Read off the sample, never off a normal."""
    if not xs:
        return float("inf")
    s = sorted(xs)
    i = min(len(s) - 1, max(0, int(math.ceil((1 - q) * len(s))) - 1))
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


def key(r):
    return (r["b"], r["f"], r["s"])


def mags(site, r_channel):
    """Every reading of a site as (band, reference, side) -> |z|, with the allele channel pooled in.

    A SUM AND NEVER A GATE. The divisor sqrt(2 + 2r) is what two channels of correlation r carry, so
    a channel that says nothing costs nothing and a silent channel cannot veto a call. The allele
    channel is only read at the small bands, where it is worth something: it carries no
    long-wavelength amplification wave, and at a wide span the intensity channel already has every
    marker of the event behind it.
    """
    out = {}
    div = math.sqrt(2 + 2 * r_channel) if r_channel == r_channel else None
    for r in site.get("r", ()):
        z = r["z"]
        if div is not None and r.get("h") is not None and r["b"] in SMALL:
            z = (z + r["h"]) / div
        k = key(r)
        a = abs(z)
        if a > out.get(k, -1):
            out[k] = a
    return out


def fires(m, thr):
    """Does any (band, reference, side) reading clear its own band's threshold."""
    for k, a in m.items():
        t = thr.get(k)
        if t is not None and a >= t:
            return True
    return False


def which(m, thr):
    """The bands that cleared, so every call says which reading found it."""
    hit = [k for k, a in m.items() if thr.get(k) is not None and a >= thr[k]]
    return sorted({"%s Mb %s" % (k[0], k[1]) for k in hit})


neg_path = sys.argv[1]
rows_path = sys.argv[2] if len(sys.argv) > 2 else None
seta_path = sys.argv[3] if len(sys.argv) > 3 else None

ncell, nsite, nerr = load(neg_path)
if not nsite:
    sys.exit("no verified-clean null coordinates in %s, so no threshold can be read" % neg_path)

# --- the channels' null correlation, off the verified-clean cells -----------------------------
pairs = [(r["z"], r["h"]) for s in nsite for r in s.get("r", ())
         if r.get("h") is not None and r["b"] in SMALL]
R = pearson(pairs)
print("THE CHANNELS' NULL CORRELATION")
print("  intensity against the allele shoulder, over %s null readings at the small bands of the"
      % format(len(pairs), ","))
print("  verified-clean cells: r = %.3f, so the pooled divisor is sqrt(2 + 2r) = %.3f."
      % (R, math.sqrt(2 + 2 * R)))
print("  Measured, not assumed: pooling at an assumed divisor is a different statistic from the")
print("  one the threshold is read off.")

# --- the per-band thresholds, and the one rate that sets them ---------------------------------
nulls = collections.defaultdict(list)
nmags = [mags(s, R) for s in nsite]
for m in nmags:
    for k, a in m.items():
        nulls[k].append(a)

print()
print("THE NULL POPULATION")
print("  %s uncut coordinates on %d verified-clean cells, every rung of the ladder against every"
      % (format(len(nsite), ","), len(ncell)))
print("  reference on both sides, so the multiple-scale cost is paid here exactly as at a cut.")
if nerr:
    print("  %d of the cells could not be read at all and are outside every figure." % nerr)

best = None
q = 1.0
# One per-band rate, chosen so the share of null COORDINATES firing in any band is the target.
for _ in range(60):
    thr = {k: quantile(v, q) for k, v in nulls.items()}
    rate = sum(1 for m in nmags if fires(m, thr)) / len(nmags)
    if best is None or abs(rate - TARGET) < abs(best[1] - TARGET):
        best = (q, rate, thr)
    if rate > TARGET:
        q *= 0.7
    else:
        q *= 1.15
    if q > 1:
        q = 1.0
Q, OBS, THR = best
print("  per-band rate %.4g gives a coordinate rate of %s"
      % (Q, rate_text(sum(1 for m in nmags if fires(m, THR)), len(nmags))))
print("  the thresholds that rate reads off, by band of span, over the three references:")
for b in BANDS:
    ks = [k for k in sorted(THR) if k[0] == b]
    if not ks:
        continue
    print("    %-6s Mb  %s" % (b, "  ".join("%s %s %.1f" % (k[1][:4], k[2], THR[k]) for k in ks)))

# --- the record the product carries, emitted rather than transcribed ---------------------------
if "--emit" in sys.argv:
    import collections as _c
    byband = _c.defaultdict(dict)
    for (b, f, sd), t in THR.items():
        byband[b].setdefault(f, {})[sd] = t
    print("    // MEASURED by audit/robles2/tally2.py over %s uncut coordinates of %d verified-clean"
          % (format(len(nsite), ","), len(ncell)))
    print("    // cells, every rung against every reference on both sides. One per-band rate of")
    print("    // %.5g gives a per-coordinate rate of %s." % (Q, rate_text(sum(1 for m in nmags if fires(m, THR)), len(nmags))))
    print("    //")
    print("    // THE SPREAD ACROSS REFERENCES AT THE WIDEST RUNGS IS THE POINT. At the whole")
    print("    // chromosome the within-chromosome reference's own null tail reaches %.1f while the"
          % max(byband['whole'].get('within-chromosome', {}).values()))
    print("    // absolute ruler's reaches %.1f, because a candidate covering the chromosome leaves"
          % max(byband['whole'].get('absolute-ruler', {}).values()))
    print("    // that reference nothing to contrast against. Pooling the references into one")
    print("    // threshold would hand every rung the worst of them.")
    print("    threshold: {")
    for b in BANDS:
        if b not in byband:
            continue
        inner = ", ".join("'%s': { up: %.2f, down: %.2f }" % (f, v.get('u', float('nan')), v.get('d', float('nan')))
                          for f, v in sorted(byband[b].items()))
        print("      '%s': { %s }," % (b, inner))
    print("    } as Readonly<Record<string, Readonly<Record<string, { up: number; down: number }>>>> | null,")
    print("    windowRate: %.5f," % (sum(1 for m in nmags if fires(m, THR)) / len(nmags)))
    print("    windows: %d," % len(nsite))
    print("    cells: %d," % len(ncell))
    print("    bandRate: %.5g," % Q)
    print("    channelR: %.3f," % R)
    sys.exit(0)

# --- the shipped detector's own statistic -----------------------------------------------------
def shipped_fires(s, cut):
    """The shipped window scan found a change covering this site.

    Read off its SEGMENTS and not off its site verdict. With one parental array the verdict refuses
    every site outright, and this corpus has no parent for the hand-called rows, so its verdict
    recall here is 0 of everything by construction and would say nothing about the scan. A called
    segment covering the site is the shipped detection, and this is the kinder of the two readings.
    """
    if s.get("wholeCall"):
        return True
    sc = s.get("coveredScore")
    return s.get("covered", 0) > 0 and (cut is None or (sc is not None and sc >= cut))


nship = sum(1 for s in nsite if shipped_fires(s, None))
print()
print("THE SHIPPED WINDOW SCAN ON THE SAME NULL")
print("  a called segment or a whole-chromosome call covers the coordinate: %s"
      % rate_text(nship, len(nsite)))
print("  its site verdict refused every coordinate for want of a parental array, so the comparison")
print("  below reads its segments instead, which is the kinder of its two readings.")
vk = collections.Counter(s.get("shippedKind") for s in nsite)
print("  verdict kinds on the null: %s" % ", ".join("%s %d" % kv for kv in vk.most_common(4)))


def three_sets(sites, title, group, order=(), firing=()):
    print()
    print(title)
    print("  %-16s %-24s %-24s %-22s" % ("", "the cut ladder", "the shipped scan", "caught by"))
    print("  %-16s %-24s %-24s %-22s" % ("", "", "", "both / ladder / shipped"))
    by = collections.defaultdict(list)
    for s in sites:
        by[group(s)].append(s)
    keys = [k for k in order if k in by] + sorted(set(by) - set(order), key=str)
    rows = []
    for k in keys:
        v = by[k]
        mine = [s for s in v if fires(mags(s, R), THR)]
        ship = [s for s in v if shipped_fires(s, None)]
        both = [s for s in v if s in mine and s in ship]
        only_m = [s for s in v if s in mine and s not in ship]
        only_s = [s for s in v if s in ship and s not in mine]
        word = "fires" if k in firing else "recall"
        print("  %-16s %-24s %-24s %d / %d / %d   %s"
              % (k, rate_text(len(mine), len(v)), rate_text(len(ship), len(v)),
                 len(both), len(only_m), len(only_s), word))
        rows.append((k, v, mine, ship, both, only_m, only_s))
    return rows


if rows_path:
    rcell, rsite, rerr = load(rows_path)
    cut = [s for s in rsite if not s["label"].startswith("uncut-")]
    ctl = [s for s in rsite if s["label"].startswith("uncut-")]
    print()
    print("=" * 78)
    print("THE HAND CALLER'S READABLE SEGMENTAL ROWS, at the %.0f%% null coordinate rate" % (100 * TARGET))
    print("  CAVEAT: 85 rows, 30% of both sheets, name no chromosome, so no coordinate exists to")
    print("  read on them and they are outside every figure here.")
    if rerr:
        print("  %d arrays could not be read and are outside every figure." % rerr)
    rows = three_sets(cut, "  by the hand caller's class:", lambda s: s["label"],
                      order=["loss", "gain", "copy-neutral", "nothing"], firing=("nothing",))
    called = [s for s in cut if s["label"] in ("loss", "gain", "copy-neutral")]
    mine = [s for s in called if fires(mags(s, R), THR)]
    ship = [s for s in called if shipped_fires(s, None)]
    bo = [s for s in called if s in mine and s in ship]
    om = [s for s in called if s in mine and s not in ship]
    os_ = [s for s in called if s in ship and s not in mine]
    print("  %-16s %-24s %-24s %d / %d / %d   the 52 visible plot reads"
          % ("every change", rate_text(len(mine), len(called)), rate_text(len(ship), len(called)),
             len(bo), len(om), len(os_)))

    print()
    print("SET 3, CAUGHT BY THE SHIPPED SCAN AND NOT BY THE LADDER")
    print("  Every one named individually. A net gain does not excuse a loss.")
    if not os_:
        print("  EMPTY on the 52 visible plot reads: the ladder catches everything the shipped scan")
        print("  catches here, so there is no regression to explain on this set.")
    for s in os_:
        m = mags(s, R)
        top = max(m.items(), key=lambda kv: kv[1] / (THR.get(kv[0]) or 1e9)) if m else None
        print("  %s %s:%d %s: shipped score %s over %d segment(s) %s; the ladder's nearest reading "
              "is %s %s %s at |z| %.2f against its threshold %.2f"
              % (s["tag"], s["chrom"], s["pos"], s["label"],
                 ("%.1f" % s["coveredScore"]) if s.get("coveredScore") is not None else "n/a",
                 s.get("covered", 0), s.get("coveredKinds") or s.get("wholeCall") or "",
                 top[0][0] if top else "-", top[0][1] if top else "-", top[0][2] if top else "-",
                 top[1] if top else float("nan"), (THR.get(top[0]) if top else float("nan")) or float("nan")))

    print()
    print("THE RATE AT UNCUT CONTROL SITES, at the same thresholds")
    print("  NOT a false-call rate: 41 of these sites carry the hand caller's own loss calls, and")
    print("  3.1% of array-chromosomes carry a whole-chromosome shift, so some of this is real.")
    mine_c = sum(1 for s in ctl if fires(mags(s, R), THR))
    ship_c = sum(1 for s in ctl if shipped_fires(s, None))
    print("  the cut ladder:   %s" % rate_text(mine_c, len(ctl)))
    print("  the shipped scan: %s" % rate_text(ship_c, len(ctl)))
    print("  on %d arrays" % len(rcell))
    # HOW MUCH OF THAT RATE IS A REAL EVENT, measured rather than argued. These are uncut sites on
    # the SAME heavily manipulated cells as the cuts, and a site on a chromosome this run called
    # whole is a site inside a real dosage change. Split by that call, from the run's own output.
    onw = [s for s in ctl if s.get("wholeCall")]
    off = [s for s in ctl if not s.get("wholeCall")]
    print("  split by whether the shipped scan called that whole chromosome:")
    print("    on a called whole chromosome:  ladder %s   shipped %s"
          % (rate_text(sum(1 for s in onw if fires(mags(s, R), THR)), len(onw)),
             rate_text(sum(1 for s in onw if shipped_fires(s, None)), len(onw))))
    print("    elsewhere:                     ladder %s   shipped %s"
          % (rate_text(sum(1 for s in off if fires(mags(s, R), THR)), len(off)),
             rate_text(sum(1 for s in off if shipped_fires(s, None)), len(off))))
    print("    A site inside a called whole-chromosome change is a site inside a real event, so")
    print("    the first line is not an error rate of any kind. Neither line is a false-call rate.")

    # The separation itself, which no choice of threshold can improve on.
    def pq(xs, pr):
        t = sorted(xs)
        return t[min(len(t) - 1, int(pr * len(t)))]
    print()
    print("THE SEPARATION, WITH NO THRESHOLD ANYWHERE")
    print("  the extreme reading of the ladder, intensity alone, over each population:")
    for k in ("loss", "gain", "copy-neutral", "nothing"):
        v = [max((abs(r["z"]) for r in s["r"]), default=0.0) for s in cut if s["label"] == k]
        if v:
            print("    %-13s n=%-4d median %6.1f   10th %6.1f   lowest %6.1f"
                  % (k, len(v), pq(v, 0.5), pq(v, 0.1), min(v)))
    v = [max((abs(r["z"]) for r in s["r"]), default=0.0) for s in ctl]
    print("    %-13s n=%-4d median %6.1f   90th %6.1f   99th %6.1f   highest %6.1f"
          % ("uncut", len(v), pq(v, 0.5), pq(v, 0.9), pq(v, 0.99), max(v)))
    print("  The uncut sites' own tail is what sets the rate above, and these are uncut sites on")
    print("  the SAME cells as the cuts, several of which the hand caller called complex aneuploid.")
    print()
    print("  ON THE ROWS SHE READ AS 'NOTHING', AND WHY THIS IS NOT SETTLED HERE. The ladder fires at")
    print("  most of them. That is either a wrong call or a step she did not call, and this run does")
    print("  not decide which. The one independent measurement that bears on it says her classes")
    print("  under-call real intensity steps: a separate lane re-measured all TEN of her copy-neutral")
    print("  calls and found ten of ten carry a real step, eight of them a fraction of a copy between")
    print("  0.40 and 0.66, on code sharing nothing with this. That makes a real step at a 'nothing'")
    print("  row plausible but not established, and the honest statement is that the rate at these")
    print("  rows is an upper bound on the ladder's error and a lower bound on her under-call.")

    # Matched recall: raise the ladder's per-band rate until its recall on the 52 equals the
    # shipped scan's, then compare the control rates at that matching point.
    print()
    print("THE SAME COMPARISON AT MATCHED RECALL")
    target_recall = len(ship)
    qq = Q
    matched = None
    for _ in range(80):
        t = {k: quantile(v, qq) for k, v in nulls.items()}
        rc = sum(1 for s in called if fires(mags(s, R), t))
        if matched is None or abs(rc - target_recall) < abs(matched[1] - target_recall):
            matched = (qq, rc, t)
        if rc > target_recall:
            qq *= 0.6
        else:
            qq *= 1.1
        if qq <= 1e-9:
            break
    MQ, MREC, MTHR = matched
    print("  the shipped scan catches %s of the 52, and that is its ceiling: it has no threshold"
          % rate_text(len(ship), len(called)))
    print("  left to lower here, because what it misses it never proposed. So recall is matched by")
    print("  tuning the ladder DOWN to its level, which is the comparison that favours it.")
    # The loop above drives the per-band rate to zero, at which point each threshold is the HIGHEST
    # reading any verified-clean coordinate produced in that band. If recall is still above the
    # shipped scan's there, the recalls cannot be matched at all, and saying "at matched recall"
    # would be a figure for a point that does not exist.
    if MREC > len(ship):
        print("  THE RECALLS CANNOT BE MATCHED, and that is the result rather than a gap in it. At a")
        print("  threshold set ABOVE THE MOST EXTREME READING ANY of the %s verified-clean"
              % format(len(nsite), ","))
        print("  coordinates produced in its band, the ladder still catches %s."
              % rate_text(MREC, len(called)))
        print("  There is no threshold at which it falls to the shipped scan's %s, so the fairest"
              % rate_text(len(ship), len(called)))
        print("  comparison available is at that floor:")
        print("    the cut ladder at its strictest:  uncut control sites %s, verified-clean %s"
              % (rate_text(sum(1 for s in ctl if fires(mags(s, R), MTHR)), len(ctl)),
                 rate_text(sum(1 for m in [mags(s, R) for s in nsite] if fires(m, MTHR)), len(nsite))))
        print("    the shipped scan:                 uncut control sites %s, verified-clean %s"
              % (rate_text(ship_c, len(ctl)), rate_text(nship, len(nsite))))
        print("    and the ladder catches %s of the 52 there against the shipped scan's %s."
              % (rate_text(MREC, len(called)), rate_text(len(ship), len(called))))
    else:
        print("  the ladder tuned to the same recall (%s) fires at uncut control sites on %s,"
              % (rate_text(MREC, len(called)),
                 rate_text(sum(1 for s in ctl if fires(mags(s, R), MTHR)), len(ctl))))
        print("  against the shipped scan's %s, and on verified-clean coordinates %s against %s."
              % (rate_text(ship_c, len(ctl)),
                 rate_text(sum(1 for m in [mags(s, R) for s in nsite] if fires(m, MTHR)), len(nsite)),
                 rate_text(nship, len(nsite))))

if seta_path:
    scell, ssite, serr = load(seta_path)
    if ssite:
        print()
        print("=" * 78)
        print("THE CONSTRUCTED POSITIVES OF TRUTH SET-A, at the same thresholds")
        print("  Each event read at BOTH its edges, so a cut is scored as a real one is.")
        if serr:
            print("  %d constructions could not be read and are outside every figure." % serr)
        three_sets(ssite, "  by requested size, in megabases:",
                   lambda s: s["label"].rsplit("-", 1)[0].split("-", 1)[1], order=SIZE_ORDER)
        three_sets(ssite, "  by copy state (cn0 near-nullisomy, cn1 one copy):",
                   lambda s: s["label"].split("-")[0], order=["cn0", "cn1"])
        allm = [s for s in ssite if fires(mags(s, R), THR)]
        alls = [s for s in ssite if shipped_fires(s, None)]
        onlys = [s for s in ssite if s in alls and s not in allm]
        print("  %d events, %d edges, %d cells" % (len(ssite) // 2, len(ssite), len(scell)))
        print()
        print("SET 3 ON THE CONSTRUCTIONS, caught by the shipped scan and not by the ladder: %d"
              % len(onlys))
        for s in onlys[:40]:
            print("    %s %s:%d shipped score %s"
                  % (s["tag"], s["chrom"], s["pos"],
                     ("%.1f" % s["coveredScore"]) if s.get("coveredScore") is not None else "n/a"))

print()
print("WHAT NEITHER COLUMN DEPENDS ON. The chrY floor and the 0.58 copy-neutral threshold are not")
print("in the shipped code: noDnaFloor.ts, cutAnchored.ts and the fitted siteVerdict threshold")
print("exist only on the halted branch robles-s2 and were never merged to main. So no catch of")
print("either detector can rest on machinery this project has disproved.")
print()
print("SMALL EVENTS. Any rate quoted on an event under about 2 Mb is an UPPER BOUND: no")
print("window-conjunction rule certifies a cell against a small one-copy event, and the residual")
print("contamination of the verified-clean set is at most 0.58 events per cell, plausibly ~0.26.")
