"""Build the work lists for the scored run. One line per array: tag, path, coordinates.

Rows are named by sheet and row number (S2-###) and cells by the corpus's own anonymous tag; no
sample identifier, barcode or file name is written into any output of the run.
"""
import csv, json, os, sys, collections

L = "/srv/om/robles/s1/lists"
OUT = "/srv/om/robles2"
os.makedirs(OUT, exist_ok=True)

sites = list(csv.DictReader(open(L + "/sites.tsv"), delimiter="\t"))
controls = list(csv.DictReader(open(L + "/controls.tsv"), delimiter="\t"))
rowpath = dict(l.rstrip("\n").split("\t")[:2] for l in open("/root/om-evidence/map-all.tsv"))
index = json.load(open("/srv/om/swarm/sim/index.json"))
tagpath = {v: k for k, v in index.items()}
clean = set(json.load(open("/srv/om/swarm/truth/set-a/negatives_verified_clean.json")))

# every guide coordinate, by the column name both tables use
coord = {}
for r in sites:
    c, p = r["site_hg19"].split(":")
    coord[r["column"]] = (c.replace("chr", ""), int(p))

def tag(row):
    return "S2-%03d" % int(row)

def write(name, rows):
    with open("%s/%s" % (OUT, name), "w") as f:
        for t, path, co in rows:
            f.write("%s\t%s\t%s\n" % (t, path, co))
    print("%s: %d arrays, %d coordinates" % (name, len(rows), sum(len(c.split(",")) for _, _, c in rows)))

# --- the 75: the readable rows of the segmental group, class loss, gain, copy-neutral or nothing
pos = collections.defaultdict(list)
n75 = 0
for r in sites:
    if r["group"] != "segmental" or r["readable"] != "yes":
        continue
    cp = coord.get(r["column"])
    if cp is None:
        continue
    n75 += 1
    pos[tag(r["s2_row"])].append("%s:%d:%s" % (cp[0], cp[1], r["class"].replace(" ", "-")))
missing = [t for t in pos if t not in rowpath]
write("positives.tsv", [(t, rowpath[t], ",".join(v)) for t, v in sorted(pos.items()) if t in rowpath])
print("the 75: %d readable segmental row-sites, %d rows, %d rows with no array (%s)"
      % (n75, len(pos), len(missing), ",".join(sorted(missing)) or "none"))

# --- the uncut control sites
ctl = collections.defaultdict(list)
nctl = 0
for r in controls:
    cp = coord.get(r["column"])
    if cp is None:
        continue
    nctl += 1
    ctl[tag(r["s2_row"])].append("%s:%d:%s" % (cp[0], cp[1], "uncut-" + r["class"].replace(" ", "-")))
cmiss = [t for t in ctl if t not in rowpath]
write("controls.tsv", [(t, rowpath[t], ",".join(v)) for t, v in sorted(ctl.items()) if t in rowpath])
print("uncut control sites: %d, %d rows, %d rows with no array" % (nctl, len(ctl), len(cmiss)))

# --- the 45 verified-clean negatives, read on a grid so the threshold is read off null windows
neg = [(t, tagpath[t], "grid:10") for t in sorted(clean) if t in tagpath]
write("negatives.tsv", neg)
print("verified-clean negatives: %d of %d resolved to an array" % (len(neg), len(clean)))
