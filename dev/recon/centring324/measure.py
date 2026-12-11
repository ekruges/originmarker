"""3.24 measurement: is the compressed loss shift the material, or the re-centring step?

Reads only arrays whose units.tsv split is exactly 'open'. Selection is from truth.tsv alone and
consults no OriginMarker output. Rows are named by np line number and chromosome; no array id,
barcode, file name or sample id is written anywhere.

Run: python3 -I measure.py <truth-dir> <np-rec-dir> <reader-feat-dir> <list-np.tsv> <out-dir>
"""
import glob, json, math, os, sys

TRUTH, RECDIR, FEATDIR, LISTNP, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
AUTO = [str(i) for i in range(1, 23)]
AUTOSET = set(AUTO)
NORM_FLOOR = 5            # pre-registered: arrays need 5 truth-stated normal autosomes for R3
NORM_FLOOR_2 = 3          # pre-registered secondary, moves no bar

# ---------------------------------------------------------------- split gate
split = {}
with open(os.path.join(TRUTH, "units.tsv")) as f:
    h = f.readline().rstrip("\n").split("\t")
    ia, isp = h.index("array"), h.index("split")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) > max(ia, isp):
            split[p[ia]] = p[isp]
OPEN = {a for a, s in split.items() if s == "open"}
assert OPEN, "no open arrays"
for a in OPEN:
    assert split[a] == "open", "non-open array leaked into the open set"

# ---------------------------------------------------------------- truth
state = {}
with open(os.path.join(TRUTH, "truth.tsv")) as f:
    h = f.readline().rstrip("\n").split("\t")
    ia, ik, ic, iv = (h.index(x) for x in ("array", "kind", "chrom", "value"))
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) <= max(ia, ik, ic, iv) or p[ik] != "chrom_state":
            continue
        state[(p[ia], p[ic])] = p[iv]

# ---------------------------------------------------------------- np line join
line_of = {}
for ln, line in enumerate(open(LISTNP), 1):
    c = line.rstrip("\n").split("\t")
    line_of[(c[0], c[3])] = ln

# ---------------------------------------------------------------- reader reading (R2)
reader = {}          # (np line, chrom) -> shift
for path in sorted(glob.glob(os.path.join(FEATDIR, "feat-*.tsv"))):
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if not c[0].startswith("np:") or len(c) < 5 or c[1] == "ERR":
            continue
        try:
            v = float(c[4])
        except ValueError:
            continue
        if math.isfinite(v):
            reader[(int(c[0][3:]), c[1])] = v

# ---------------------------------------------------------------- tool reading (R1)
tool, stage_of, refused = {}, {}, 0
for path in sorted(glob.glob(os.path.join(RECDIR, "np-*.jsonl"))):
    for line in open(path):
        line = line.strip()
        if not line.startswith("{"):
            continue
        d = json.loads(line)
        aid = d.get("id", "")
        if aid not in OPEN:
            refused += 1
            continue
        assert split.get(aid) == "open", "non-open array leaked into the read"
        ln = line_of.get((aid, d.get("tag", "")))
        if ln is None:
            continue
        stage_of[ln] = (d.get("stageFree") or {}).get("stage", "") or "unknown"
        for c in d.get("chroms", []):
            ch = str(c.get("chrom", ""))
            sh = c.get("lrrShift")
            if ch in AUTOSET and sh is not None and math.isfinite(float(sh)):
                tool[(ln, ch)] = float(sh)

# array id -> np line, so everything downstream is keyed by line only
line_arrays = {}
for (aid, tag), ln in line_of.items():
    if aid in OPEN:
        line_arrays[ln] = aid

# ---------------------------------------------------------------- the draw
losses, normals, stated = {}, {}, {}
for ln, aid in line_arrays.items():
    losses[ln] = [c for c in AUTO if state.get((aid, c)) == "loss:whole"]
    normals[ln] = [c for c in AUTO if state.get((aid, c)) == "normal"]
    stated[ln] = [c for c in AUTO if state.get((aid, c)) is not None]

drawn = sorted((ln, c) for ln in losses for c in losses[ln] if (ln, c) in tool)

# ---------------------------------------------------------------- helpers
def med(xs):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    m = len(xs) // 2
    return xs[m] if len(xs) % 2 else (xs[m - 1] + xs[m]) / 2.0

def pct(xs, q):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    i = (len(xs) - 1) * q
    lo = int(i)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (i - lo)

def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return float("nan")
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sxx = sum((a - mx) ** 2 for a in xs)
    syy = sum((b - my) ** 2 for b in ys)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")

def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r

def spearman(xs, ys):
    return pearson(ranks(xs), ranks(ys))

# ---------------------------------------------------------------- the readings
# R3 re-centres on truth-stated-normal autosomes. The array-level centre cancels, so this is the
# same chromosome medians against a centre that cannot contain a loss.
def recentre(reading, floor):
    centre, nfin = {}, {}
    for ln in line_arrays:
        if len(normals[ln]) < floor:
            continue
        v = [reading[(ln, c)] for c in normals[ln] if (ln, c) in reading]
        nfin[ln] = len(v)
        if v:
            centre[ln] = med(v)
    return centre, nfin

c1, n1 = recentre(tool, NORM_FLOOR)
c2, n2 = recentre(reader, NORM_FLOOR)
c1b, _ = recentre(tool, NORM_FLOOR_2)

rows = []
for ln, c in drawn:
    r1 = tool[(ln, c)]
    r2 = reader.get((ln, c))
    r3a = r1 - c1[ln] if ln in c1 else None
    r3b = (r2 - c2[ln]) if (r2 is not None and ln in c2) else None
    r3a_lo = r1 - c1b[ln] if ln in c1b else None
    rows.append((ln, c, stage_of.get(ln, "unknown"), r1, r2, r3a, r3b, r3a_lo))

with open(os.path.join(OUT, "rows.tsv"), "w") as f:
    f.write("npline\tchrom\tstage\tR1_tool\tR2_reader\tR3a_truthcentre\tR3b_truthcentre\tR3a_floor3\n")
    for r in rows:
        f.write("\t".join("" if x is None else (x if isinstance(x, str) else str(x)) for x in r) + "\n")

with_r3 = [r for r in rows if r[5] is not None]
no_r3 = [r for r in rows if r[5] is None]

# ---------------------------------------------------------------- report
out = []
P = out.append
P("# 3.24, the centring step: measured on losses drawn from the published karyotypes")
P("")
P("Arrays proven open: %d of %d in units.tsv. Records refused as not-open: %d."
  % (len(OPEN), len(split), refused))
P("Drawn: %d autosomal published whole losses on %d arrays. Selection consulted truth.tsv only."
  % (len(drawn), len({r[0] for r in rows})))
P("Carrying R1 (tool): %d. Carrying R2 (reader): %d. Carrying R3 (truth-anchored centre): %d."
  % (sum(1 for r in rows if r[3] is not None), sum(1 for r in rows if r[4] is not None), len(with_r3)))
P("")
P("## The full distribution, every reading")
P("")
P("| reading | n | p10 | p25 | median | p75 | p90 |")
P("|---|---|---|---|---|---|---|")

def line(name, xs):
    xs = [x for x in xs if x is not None]
    P("| %s | %d | %.3f | %.3f | %.3f | %.3f | %.3f |"
      % (name, len(xs), pct(xs, .10), pct(xs, .25), med(xs), pct(xs, .75), pct(xs, .90)))

line("R1 tool, all drawn", [r[3] for r in rows])
line("R2 reader, all drawn", [r[4] for r in rows])
line("R1 tool, the %d with R3" % len(with_r3), [r[3] for r in with_r3])
line("R2 reader, the %d with R3" % len(with_r3), [r[4] for r in with_r3])
line("R3a truth centre, tool medians", [r[5] for r in with_r3])
line("R3b truth centre, reader medians", [r[6] for r in with_r3])
line("R3a truth centre, floor 3", [r[7] for r in rows])
P("")
P("Per stage, on the %d carrying R3:" % len(with_r3))
P("")
P("| stage | n | R1 median | R3a median | R1 p25 | R3a p25 |")
P("|---|---|---|---|---|---|")
for sg in sorted({r[2] for r in with_r3}):
    v = [r for r in with_r3 if r[2] == sg]
    P("| %s | %d | %.3f | %.3f | %.3f | %.3f |"
      % (sg, len(v), med([x[3] for x in v]), med([x[5] for x in v]),
         pct([x[3] for x in v], .25), pct([x[5] for x in v], .25)))
P("")
P("Per stage, R1 on all %d drawn, for comparison with 3.23:" % len(rows))
P("")
P("| stage | n | R1 median |")
P("|---|---|---|")
for sg in sorted({r[2] for r in rows}):
    v = [r[3] for r in rows if r[2] == sg]
    P("| %s | %d | %.3f |" % (sg, len(v), med(v)))
P("")

# ---------------------------------------------------------------- Bar 1
P("## Bar 1: 3.23's Question 2, re-run on the drawn population")
P("")
both = [(r[3], r[4]) for r in rows if r[4] is not None]
r_p = pearson([a for a, _ in both], [b for _, b in both])
dif = [abs(a - b) for a, b in both]
b1r = r_p >= 0.95
b1d = med(dif) <= 0.15
P("| | measured | bar | |")
P("|---|---|---|---|")
P("| n | %d | | |" % len(both))
P("| Pearson r, R1 against R2 | %.4f | >= 0.95 | **%s** |" % (r_p, "pass" if b1r else "fail"))
P("| median absolute difference | %.4f log2 | <= 0.15 | **%s** |" % (med(dif), "pass" if b1d else "fail"))
P("| max absolute difference | %.4f log2 | | |" % max(dif))
P("")
P("3.23 measured r = 0.9036 and median |diff| = 0.0640 on its 51 tool-selected chromosomes.")
P("**Bar 1: %s.**" % ("PASS, both parts" if (b1r and b1d) else "FAIL"))
P("")

# ---------------------------------------------------------------- Bar 2
P("## Bar 2: does a truth-anchored centre restore the magnitude?")
P("")
m1 = med([r[3] for r in with_r3])
m3a = med([r[5] for r in with_r3])
rec_a = (m3a - m1) / (-1.0 - m1)
m2 = med([r[4] for r in with_r3 if r[4] is not None])
m3b = med([r[6] for r in with_r3 if r[6] is not None])
rec_b = (m3b - m2) / (-1.0 - m2)
band = lambda x: "re-centring" if x >= 0.60 else ("material" if x <= 0.25 else "partial")
P("| pair | n | own-centre median | truth-centre median | recovery | band |")
P("|---|---|---|---|---|---|")
P("| R1 -> R3a | %d | %.3f | %.3f | %.3f | **%s** |" % (len(with_r3), m1, m3a, rec_a, band(rec_a)))
P("| R2 -> R3b | %d | %.3f | %.3f | %.3f | **%s** |"
  % (sum(1 for r in with_r3 if r[6] is not None), m2, m3b, rec_b, band(rec_b)))
P("")
P("Bands: recovery >= 0.60 the re-centring step; <= 0.25 the material; between, partial.")
P("**Bar 2 verdict: %s.**" % band(rec_a))
P("")

# ---------------------------------------------------------------- Bar 3
P("## Bar 3: does the understatement track the cell's loss burden?")
P("")
per = []
for ln in sorted(c1):
    if not losses[ln]:
        continue
    err = med([tool[(ln, c)] for c in normals[ln] if (ln, c) in tool])
    burden = len(losses[ln]) / max(len(stated[ln]), 1)
    per.append((ln, burden, err, len(losses[ln]), len(stated[ln])))
rho = spearman([p[1] for p in per], [p[2] for p in per])
per_s = sorted(per, key=lambda p: p[1])
k = len(per_s) // 3
lo_t, hi_t = per_s[:k], per_s[len(per_s) - k:]
gap = med([p[2] for p in hi_t]) - med([p[2] for p in lo_t])
P("Centring error per array = median of R1 over its truth-stated-normal autosomes, which equals")
P("truthNormalCentre - toolCentre. Positive means the tool's centre sits BELOW the normal level,")
P("which is what losses dragging the centre down produces.")
P("")
P("| | measured | artefact bar | material bar |")
P("|---|---|---|---|")
P("| arrays | %d | | |" % len(per))
P("| Spearman rho, burden against error | %+.4f | >= +0.50 | abs < 0.30 |" % rho)
P("| top minus bottom burden tercile, median error | %+.4f log2 | >= 0.20 | < 0.10 |" % gap)
P("")
P("| tercile | arrays | median burden | median centring error |")
P("|---|---|---|---|")
for nm, grp in (("bottom", lo_t), ("top", hi_t)):
    P("| %s | %d | %.3f | %+.4f |" % (nm, len(grp), med([p[1] for p in grp]), med([p[2] for p in grp])))
P("")
b3a = rho >= 0.50 and gap >= 0.20
b3m = abs(rho) < 0.30 and gap < 0.10
P("**Bar 3: %s.**" % ("artefact" if b3a else ("material" if b3m else "mixed, neither band met")))
P("")
P("Per-array detail, named by np line only:")
P("")
P("| np line | stage | stated autosomes | stated losses | burden | centring error | drawn losses with R3 |")
P("|---|---|---|---|---|---|---|")
for ln, burden, err, nl, ns in sorted(per, key=lambda p: -p[1]):
    P("| %d | %s | %d | %d | %.3f | %+.4f | %d |"
      % (ln, stage_of.get(ln, "unknown"), ns, nl, burden, err,
         sum(1 for r in with_r3 if r[0] == ln)))
P("")

# ---------------------------------------------------------------- Bars 4 and 5
def share_bar(name, test):
    a = sum(1 for r in with_r3 if test(r[3])) / len(with_r3)
    b = sum(1 for r in with_r3 if test(r[5])) / len(with_r3)
    drop = (a - b) / a if a > 0 else float("nan")
    bd = "re-centring" if drop >= 2.0 / 3.0 else ("material" if drop < 0.25 else "partial")
    P("| %s | %.1f%% | %.1f%% | %.3f | **%s** |" % (name, 100 * a, 100 * b, drop, bd))
    return bd

P("## Bars 4 and 5: the wrong sign, and no usable deficit")
P("")
P("On the %d carrying R3. Share under the tool's own centre, then under the truth-anchored one." % len(with_r3))
P("")
P("| bar | under R1 | under R3a | fraction removed | band |")
P("|---|---|---|---|---|")
b4 = share_bar("Bar 4, reading positive", lambda x: x > 0)
b5 = share_bar("Bar 5, reading above -0.10", lambda x: x > -0.10)
P("")
P("Bands: at least two thirds removed, the re-centring step; under a quarter, the material.")
P("3.23 on all 200: 16.5%% positive, 35.0%% above -0.10.")
P("")
P("Same two shares on all %d drawn under R1, for comparison with 3.23: %.1f%% positive, %.1f%% above -0.10."
  % (len(rows), 100 * sum(1 for r in rows if r[3] > 0) / len(rows),
     100 * sum(1 for r in rows if r[3] > -0.10) / len(rows)))
P("")

# ---------------------------------------------------------------- the excluded 61
P("## The drawn losses with no truth-anchored centre")
P("")
P("%d of %d drawn losses sit on %d arrays with fewer than %d autosomes stated normal, so no centre"
  % (len(no_r3), len(rows), len({r[0] for r in no_r3}), NORM_FLOOR))
P("free of losses exists for them. Reported here, not dropped.")
P("")
P("| np line | stage | stated autosomes | stated normal | stated losses | drawn losses | R1 median |")
P("|---|---|---|---|---|---|---|")
for ln in sorted({r[0] for r in no_r3}):
    v = [r[3] for r in no_r3 if r[0] == ln]
    P("| %d | %s | %d | %d | %d | %d | %.3f |"
      % (ln, stage_of.get(ln, "unknown"), len(stated[ln]), len(normals[ln]), len(losses[ln]),
         len(v), med(v)))
P("")
P("Arrays clearing the floor of %d instead of %d: %d drawn losses gain an R3."
  % (NORM_FLOOR_2, NORM_FLOOR, sum(1 for r in rows if r[7] is not None)))
P("")

txt = "\n".join(out) + "\n"
open(os.path.join(OUT, "RESULT-measured.md"), "w").write(txt)
print(txt)
