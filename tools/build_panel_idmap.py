"""Build a second chip's two input files from a published GEO table, offline, by hand.

WHAT THIS IS FOR. `om <cmd> --marker-map F --id-map F` reads a file whose markers the map holds as
a chip that is not the proven one, with every bar the second chip has not been measured on marked
not validated. Neither file is shipped; a person builds them once per chip and commits the result.
This script is the command rather than the description, the same way tools/build_marker_map.py is.

WHY NOT build_marker_map.py. That script reads a VENDOR annotation: an Affymetrix NetAffx CSV or an
Illumina locus manifest. Those carry a licence question, which already cost this project one
shipped file (see web/src/USABLE-FORMATS-2026-12-10-rule.md on the CytoSNP map built through a UCSC
chain). A GEO processed-data table publishes its own `Name Chr Position` and carries no such
restriction, so where the data file itself places its markers, that is the source to use.

NO CHAIN FILE IS READ. The positions below are the ones the GEO table publishes itself.

THE ID MAP IS THE HARD PART, AND ORIENTATION IS WHY. The founder panel is `probeset freqB n` on
the proven chip's part numbers. A second chip names the same variant differently, so the join is by
GRCh37 place. But `freqB` is the frequency of the allele the PROVEN chip calls B, and the second
chip may call the other allele B at the same place. parentGenome.addCarry reads

    own = parent === 'BB' ? freqB : 1 - freqB

and sorts the marker into its signal class or its control class by where `own` falls. A flip does
not drop the marker; it swaps those two classes. So orientation is decided per marker, from the
observed B share across a cohort of unrelated adults of the second chip, and a marker whose
orientation cannot be decided at MARGIN is dropped rather than guessed.

A FLIPPED MARKER IS DROPPED, NOT FLIPPED. answerKeys.parseIdMap accepts a flip flag and
panelThrough would apply it, so keeping them is mechanically available. It is not taken here: an
orientation INFERRED from a cohort is not the warrant an orientation STATED in a chip's annotation
is, and spending that difference needs its own measurement. See
web/src/PANEL-BY-PLACE-2-2026-12-10-rule.md, section 3.

A POSITION CARRYING TWO PROBESETS WITH DIFFERENT FREQUENCIES IS DROPPED. Averaging them invents a
third frequency that describes no variant; taking the first makes the output depend on file order.

Run:
  python3 tools/build_panel_idmap.py \\
      <founder-panel.tsv.gz> <proven-chip-marker-map.tsv.gz> <geo-table.txt.gz> \\
      --cohort-prefix Father_ --cohort-prefix Mother_ \\
      --marker-map-out <chip>-grch37.tsv.gz --id-map-out <chip>-panel-idmap.tsv.gz \\
      --chip 'Illumina Human PsychArray-24 v1.1' --source GSE93353
"""
import argparse, collections, gzip, hashlib, sys

MARGIN = 0.10          # see PANEL-BY-PLACE-2 bar D2: the separation a decision needs
MID_LO, MID_HI = 0.20, 0.80   # platform.ts RARE_MAX: outside this is the only class either arm reads
MIN_COHORT_CALLS = 50  # below this an observed B share is not an estimate

ap = argparse.ArgumentParser()
ap.add_argument('panel'); ap.add_argument('proven_map'); ap.add_argument('table')
ap.add_argument('--cohort-prefix', action='append', required=True)
ap.add_argument('--marker-map-out', required=True)
ap.add_argument('--id-map-out', required=True)
ap.add_argument('--chip', required=True)
ap.add_argument('--source', required=True)
a = ap.parse_args()

def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()[:16]

freq = {}
for l in gzip.open(a.panel, 'rt', encoding='utf-8', errors='replace'):
    if l.startswith('#') or l.startswith('probeset\t'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 3: continue
    try: freq[f[0]] = float(f[1])
    except ValueError: pass

place, collided = {}, 0
for l in gzip.open(a.proven_map, 'rt', encoding='utf-8', errors='replace'):
    if l.startswith('#') or l.startswith('marker\t'): continue
    f = l.rstrip('\n').split('\t')
    if len(f) < 3 or not f[1] or f[1] == '-': continue
    q = freq.get(f[0])
    if q is None: continue
    k = (f[1].replace('chr', ''), f[2])
    if k in place:
        if place[k] is not None and abs(place[k][1] - q) > 1e-9:
            place[k] = None; collided += 1
        continue
    place[k] = (f[0], q)
sys.stderr.write('panel %d probesets, placed at %d positions, %d positions dropped as disagreeing\n'
                 % (len(freq), len(place), collided))

fh = gzip.open(a.table, 'rt', encoding='utf-8', errors='replace')
head = fh.readline().rstrip('\n').split('\t')
assert head[:3] == ['Name', 'Chr', 'Position'], head[:3]
cohort = [i for i in range(3, len(head), 3)
          if any(head[i].startswith(p) for p in a.cohort_prefix)]
assert len(cohort) >= 2, 'no cohort columns matched %s' % a.cohort_prefix
sys.stderr.write('cohort: %d arrays\n' % len(cohort))

AUTO = {str(i) for i in range(1, 23)}
mm = gzip.open(a.marker_map_out, 'wt', encoding='utf-8', compresslevel=6)
im = gzip.open(a.id_map_out, 'wt', encoding='utf-8', compresslevel=6)
for w, what in ((mm, 'marker map'), (im, 'founder-panel id map')):
    w.write('# %s for %s, built by tools/build_panel_idmap.py from %s.\n' % (what, a.chip, a.source))
    w.write('# NO CHAIN FILE WAS READ. Positions are the ones %s publishes itself.\n' % a.source)
    w.write('# panel %s sha256:%s, proven-chip map %s sha256:%s\n'
            % (a.panel.split('/')[-1], digest(a.panel), a.proven_map.split('/')[-1], digest(a.proven_map)))
mm.write('# A GEO table publishes its own positions, so no vendor manifest was needed.\n')
mm.write('marker\tchrom\tpos\tfileChrom\tfilePos\n')
im.write('# Orientation decided from %d unrelated adults at margin %.2f in observed B share.\n'
         % (len(cohort), MARGIN))
im.write('# Only same-orientation markers are listed, so every flip flag is 0. A marker the cohort\n')
im.write('# read as FLIPPED is dropped: see the counts at the end of this file.\n')

t = collections.Counter()
for line in fh:
    f = line.rstrip('\n').split('\t')
    if len(f) < len(head): continue
    name, c, pos = f[0], f[1].replace('chr', ''), f[2]
    if c not in AUTO: continue
    t['markers'] += 1
    mm.write('%s\t%s\t%s\t%s\t%s\n' % (name, c, pos, c, pos))
    p = place.get((c, pos))
    if p is None:
        t['not in panel'] += 1; continue
    probeset, q = p
    t['covered'] += 1
    if MID_LO <= q <= MID_HI:
        t['never read (f in the middle)'] += 1; continue
    t['usable class'] += 1
    b = n = 0
    for i in cohort:
        g = f[i]
        if g == 'AA': n += 1
        elif g == 'AB': b += 1; n += 1
        elif g == 'BB': b += 2; n += 1
    if n < MIN_COHORT_CALLS:
        t['too few cohort calls'] += 1; continue
    obs = b / (2.0 * n)
    d0, d1 = abs(obs - q), abs(obs - (1 - q))
    if abs(d0 - d1) < MARGIN:
        t['dropped undecided'] += 1
    elif d0 < d1:
        t['kept'] += 1
        im.write('%s\t%s\t0\n' % (name, probeset))
    else:
        t['dropped flipped'] += 1
mm.close()
im = im  # counts go below, after the data, so a reader of the tail sees them
for k in ['markers', 'not in panel', 'covered', 'never read (f in the middle)', 'usable class',
          'kept', 'dropped flipped', 'dropped undecided', 'too few cohort calls']:
    im.write('# %-30s %8d\n' % (k, t[k]))
im.close()
for k in ['markers', 'not in panel', 'covered', 'never read (f in the middle)', 'usable class',
          'kept', 'dropped flipped', 'dropped undecided', 'too few cohort calls']:
    print('%-32s %8d' % (k, t[k]))
