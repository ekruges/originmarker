#!/usr/bin/env python3
"""Build the manifest audit/zygote-origin.ts reads, so the foundational-call harness can run.

It needs, in one directory: trio_manifest_full.csv with columns gsm,title,material,role,pronucleus,
and <gsm>.probes.gz for every row it uses. It filters donors by role == 'parent' and samples by a
non-empty pronucleus, and resolves which donor each pronucleus came from by linkage rather than
from this sheet, so the sheet must not assign parents.

Titles come from the TITLE map in audit/cases.ts, which records them verbatim from the GEO series
record. The maternal/paternal split is the dissection label, which is the ground truth the harness
scores against: it is read from the title, never assumed from the accession order.

Run from the repository root: python3 -I build_zo_manifest.py <data-dir> <out-dir>
"""
import os
import re
import sys

DATA, OUT = sys.argv[1], sys.argv[2]

src = open("audit/cases.ts").read()
block = re.search(r"const TITLE: Record<string, string> = \{(.*?)\n\}", src, re.S)
if not block:
    print("FAIL: no TITLE map in audit/cases.ts")
    sys.exit(1)
TITLE = dict(re.findall(r"(GSM\d+):\s*'([^']*)'", block.group(1)))
print(f"titles read from audit/cases.ts: {len(TITLE)}")

DONORS = ["GSM4472397", "GSM4472398", "GSM4472399", "GSM4472400",
          "GSM4472407", "GSM4472408", "GSM4472415", "GSM4472416",
          "GSM4472417", "GSM4472418", "GSM4472419", "GSM4472420"]
PRONUCLEI = [f"GSM{n}" for n in range(4774673, 4774688)]

missing = [g for g in DONORS + PRONUCLEI if g not in TITLE]
if missing:
    print("FAIL: no GEO title for", missing)
    sys.exit(1)


def pronucleus_side(title: str) -> str:
    """The dissection label, from the submitters' own words. Nothing is inferred."""
    t = title.lower()
    has_mat, has_pat = "maternal" in t, "paternal" in t
    if has_mat == has_pat:
        return ""
    return "maternal" if has_mat else "paternal"


rows = []
for g in DONORS:
    t = TITLE[g]
    material = "sperm" if "sperm" in t.lower() else "egg donor somatic"
    rows.append((g, t, material, "parent", ""))

bad = []
for g in PRONUCLEI:
    t = TITLE[g]
    side = pronucleus_side(t)
    if not side:
        bad.append((g, t))
        continue
    rows.append((g, t, "2PN zygote nucleus", "", side))

if bad:
    print("FAIL: these titles name neither maternal nor paternal, or name both:")
    for g, t in bad:
        print(f"  {g}  {t}")
    sys.exit(1)

absent = [g for g, *_ in rows if not os.path.exists(os.path.join(DATA, f"{g}.probes.gz"))]
if absent:
    print("FAIL: no array file for", absent)
    sys.exit(1)

os.makedirs(OUT, exist_ok=True)
for g, *_ in rows:
    link = os.path.join(OUT, f"{g}.probes.gz")
    if not os.path.exists(link):
        os.symlink(os.path.abspath(os.path.join(DATA, f"{g}.probes.gz")), link)

with open(os.path.join(OUT, "trio_manifest_full.csv"), "w") as fh:
    fh.write("gsm,title,material,role,pronucleus\n")
    for g, t, material, role, pro in rows:
        assert "," not in t, f"a title with a comma would break this CSV: {t}"
        fh.write(f"{g},{t},{material},{role},{pro}\n")

n_mat = sum(1 for r in rows if r[4] == "maternal")
n_pat = sum(1 for r in rows if r[4] == "paternal")
print(f"wrote {OUT}/trio_manifest_full.csv: {len(rows)} rows, "
      f"{sum(1 for r in rows if r[3] == 'parent')} donors, "
      f"{n_mat} maternal and {n_pat} paternal pronuclei")
