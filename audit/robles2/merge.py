import collections
OUT = "/srv/om/robles2"
co = collections.OrderedDict()
path = {}
for f in ("positives.tsv", "controls.tsv"):
    for l in open("%s/%s" % (OUT, f)):
        t, p, c = l.rstrip("\n").split("\t")
        path[t] = p
        co.setdefault(t, []).extend(c.split(","))
with open(OUT + "/rows.tsv", "w") as f:
    for t, c in co.items():
        f.write("%s\t%s\t%s\n" % (t, path[t], ",".join(c)))
print("rows.tsv: %d arrays, %d coordinates" % (len(co), sum(len(v) for v in co.values())))
