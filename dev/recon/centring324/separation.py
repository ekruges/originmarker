"""3.24 addendum, measured after the bars and changing none of them.

Two things the bars turned up and did not quantify:
  1. the per-array separation between published losses and published normals, which is centre-free;
  2. truth-stated-normal autosomes whose own intensity is near absent, which contaminate R3's centre.

Run: python3 -I separation.py <truth-dir> <np-rec-dir> <list-np.tsv>
"""
import glob, json, math, sys

TRUTH, RECDIR, LISTNP = sys.argv[1], sys.argv[2], sys.argv[3]
AUTO = [str(i) for i in range(1, 23)]

split = {}
f = open(TRUTH + "/units.tsv")
h = f.readline().rstrip("\n").split("\t")
ia, isp = h.index("array"), h.index("split")
for l in f:
    p = l.rstrip("\n").split("\t")
    if len(p) > max(ia, isp):
        split[p[ia]] = p[isp]
OPEN = {a for a, s in split.items() if s == "open"}
for a in OPEN:
    assert split[a] == "open", "non-open leaked"

state = {}
f = open(TRUTH + "/truth.tsv")
h = f.readline().rstrip("\n").split("\t")
ia, ik, ic, iv = (h.index(x) for x in ("array", "kind", "chrom", "value"))
for l in f:
    p = l.rstrip("\n").split("\t")
    if len(p) <= max(ia, ik, ic, iv) or p[ik] != "chrom_state":
        continue
    state[(p[ia], p[ic])] = p[iv]

line_of = {}
for ln, l in enumerate(open(LISTNP), 1):
    c = l.rstrip("\n").split("\t")
    line_of[(c[0], c[3])] = ln

def med(xs):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    m = len(xs) // 2
    return xs[m] if len(xs) % 2 else (xs[m - 1] + xs[m]) / 2.0

rows = []
norm_tot = norm_absent = 0
for path in sorted(glob.glob(RECDIR + "/np-*.jsonl")):
    for l in open(path):
        l = l.strip()
        if not l.startswith("{"):
            continue
        d = json.loads(l)
        aid = d.get("id", "")
        if aid not in OPEN:
            continue
        assert split.get(aid) == "open", "non-open leaked"
        ln = line_of.get((aid, d.get("tag", "")))
        if ln is None:
            continue
        sh = {}
        for c in d.get("chroms", []):
            v = c.get("lrrShift")
            if v is not None and math.isfinite(float(v)):
                sh[str(c.get("chrom"))] = float(v)
        L = [sh[c] for c in AUTO if state.get((aid, c)) == "loss:whole" and c in sh]
        N = [sh[c] for c in AUTO if state.get((aid, c)) == "normal" and c in sh]
        norm_tot += len(N)
        absent = [x for x in N if x < -1.0]
        norm_absent += len(absent)
        if len(L) >= 1 and len(N) >= 5:
            rows.append((ln, (d.get("stageFree") or {}).get("stage", "") or "unknown",
                         len(L), len(N), len(absent), med(L) - med(N), med(N)))

print("Truth-stated-normal autosomes on the open no-parent arrays: %d" % norm_tot)
print("Of those, reading below -1.0 log2 under the tool's own centre, so near absent "
      "on an array the published table calls normal: %d, %.1f%%"
      % (norm_absent, 100.0 * norm_absent / max(norm_tot, 1)))
print()
print("Per-array separation, published losses minus published normals. The array centre cancels,")
print("so this number is a property of the chromosome medians and the published labels only.")
print()
print("| np line | stage | losses | normals | normals near absent | separation | normal median |")
print("|---|---|---|---|---|---|---|")
for r in sorted(rows, key=lambda r: r[5]):
    print("| %d | %s | %d | %d | %d | %+.3f | %+.3f |" % r)
clean = [r for r in rows if r[4] == 0]
dirty = [r for r in rows if r[4] > 0]
print()
print("Separation, median over arrays: all %d arrays %+.3f; the %d with no near-absent normal "
      "%+.3f; the %d with at least one %+.3f"
      % (len(rows), med([r[5] for r in rows]), len(clean), med([r[5] for r in clean]),
         len(dirty), med([r[5] for r in dirty])))
nl = sum(r[2] for r in clean)
print("Drawn losses on the %d arrays with no near-absent normal: %d" % (len(clean), nl))
