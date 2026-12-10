"""Build a founder frequency panel on a chip's OWN markers, from a cohort of unrelated adults.

WHY THIS EXISTS. The shipped panel is keyed on UK Biobank Axiom part numbers. Joining it to another
chip by GRCh37 position was measured and failed: see web/src/PANEL-BY-PLACE-2-2026-12-10-rule.md.
The deficit is not coverage of the panel, it is coverage of the ONE CLASS the scorer reads.
parentGenome.addCarry counts a marker only where the parent is homozygous for the MINOR allele,
`own` in [0.02, 0.20], which is about half a percent of panel markers. A position join placed 66,194
markers and delivered 347 such markers across 22 autosomes, against the 50 per autosome
MIN_CARRY_MARKERS asks. Every marker the chip carries has to be in the panel, and only its own
cohort can put them there.

NO ORIENTATION STEP EXISTS HERE, which is the point. A panel built from arrays of the same chip is
in that chip's own allele convention, so the flip that a cross-chip join has to infer per marker
cannot arise. The 4,108 markers a cohort read as flipped in the position join are not a hazard here.

THE PANEL MUST NOT CONTAIN THE SAMPLE IT SCORES. --exclude drops named columns, so a trio is scored
against a panel built without it. With 104 adults, dropping a couple leaves over the
MIN_FOUNDERS_CALLED floor of 100, and the script refuses rather than quietly going under it.

Run:
  python3 tools/build_native_panel.py <geo-table.txt.gz> <out.tsv.gz> \\
      --cohort-prefix Father_ --cohort-prefix Mother_ --exclude Father_P030 --exclude Mother_P030
"""
import argparse, gzip, sys

ap = argparse.ArgumentParser()
ap.add_argument('table'); ap.add_argument('out')
ap.add_argument('--cohort-prefix', action='append', required=True)
ap.add_argument('--exclude', action='append', default=[])
ap.add_argument('--min-called', type=int, default=100)
a = ap.parse_args()

fh = gzip.open(a.table, 'rt', encoding='utf-8', errors='replace')
head = fh.readline().rstrip('\n').split('\t')
assert head[:3] == ['Name', 'Chr', 'Position'], head[:3]
cohort, used = [], []
for i in range(3, len(head), 3):
    nm = head[i]
    if not any(nm.startswith(p) for p in a.cohort_prefix): continue
    if nm in a.exclude: continue
    cohort.append(i); used.append(nm)
sys.stderr.write('cohort %d arrays, %d excluded by name\n' % (len(cohort), len(a.exclude)))
if len(cohort) < a.min_called:
    sys.exit('refusing: %d cohort arrays is under the %d MIN_FOUNDERS_CALLED floor, so no marker '
             'in the panel could ever reach it' % (len(cohort), a.min_called))

w = gzip.open(a.out, 'wt', encoding='utf-8', compresslevel=6)
w.write('# founder frequency panel built by tools/build_native_panel.py on this chip\'s own markers\n')
w.write('# cohort: %d unrelated adults of the same chip; excluded: %s\n'
        % (len(cohort), ', '.join(a.exclude) or 'none'))
w.write('# freqB is the frequency of the allele THIS CHIP calls B, so no orientation step applies.\n')
w.write('probeset\tfreqB\tn\n')
rows = mono = poly = 0
for line in fh:
    f = line.rstrip('\n').split('\t')
    if len(f) < len(head): continue
    b = n = 0
    for i in cohort:
        g = f[i]
        if g == 'AA': n += 1
        elif g == 'AB': b += 1; n += 1
        elif g == 'BB': b += 2; n += 1
    if not n: continue
    q = b / (2.0 * n)
    rows += 1
    if q == 0.0 or q == 1.0: mono += 1
    else: poly += 1
    w.write('%s\t%.6g\t%d\n' % (f[0], q, n))
w.close()
print('markers written %d (monomorphic %d, polymorphic %d)' % (rows, mono, poly))
