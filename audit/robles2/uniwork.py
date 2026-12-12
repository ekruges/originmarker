"""Worklist for the uniparental claim: the hand caller's whole-genome one-copy rows and her
euploid rows, by her own free-text class, each with the array that was swept for it.

The classes are ploidy.py's reading of her text, unchanged, so the two instruments are scored on
the same rows. Complex-aneuploid rows are in neither group: they are neither uniparental nor a
clean control.
"""
import csv
import re
import sys

paths = {}
for line in open("/root/om-evidence/map-all.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        paths[f[0]] = f[1]


def cls(t):
    if re.match(r"^2[0-9]\s*[XY]", t) or re.search(r"haploid", t, re.I):
        return "onecopy"
    if re.search(r"complex\s+aneuploid", t, re.I):
        return None
    if re.search(r"euploid|^4[0-9]\s*,?\s*X", t, re.I):
        return "euploid"
    return None


seen = set()
out = []
for r in csv.DictReader(open("/root/om-robles/dev/robles-plots/rows.tsv"), delimiter="\t"):
    tab = r.get("table", "")
    pre = "S2-" if tab.endswith("S2") else "S7-" if tab.endswith("S7") else None
    if pre is None:
        continue
    tag = pre + "%03d" % int(r["row"])
    k = cls(r.get("changes", "") or "")
    if not k or tag in seen or tag not in paths:
        continue
    seen.add(tag)
    out.append((tag, paths[tag], k))

for tag, path, k in out:
    print("%s\t%s\t%s" % (tag, path, k))
print("euploid %d   one copy %d" % (sum(1 for _, _, k in out if k == "euploid"),
                                    sum(1 for _, _, k in out if k == "onecopy")), file=sys.stderr)
