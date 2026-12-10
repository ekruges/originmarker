"""Header and role-join precheck. Args: <rolemap.tsv> <datadir> <chipmap.tsv.gz>

Establishes, before any pass over 1.5e9 values, that the ten matrices' columns are exactly the
5,062 arrays the series metadata names, that the control split lands where the rule says, and that
the chromosome join covers what it claims.
"""
import sys, gzip, glob, os, collections

rolemap, datadir, chipmap = sys.argv[1], sys.argv[2], sys.argv[3]

role = {}
for line in open(rolemap):
    bc, gsm, case, subj, stype, plat = line.rstrip('\n').split('\t')
    role[bc] = (gsm, subj, stype, plat)
print('role map arrays', len(role))

files = sorted(glob.glob(os.path.join(datadir, '*.txt.gz')))
seen = collections.Counter()
rows_by_plat = {}
for f in files:
    with gzip.open(f, 'rt') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
    bcs, bad = [], []
    for c in hdr[1:]:
        if c.endswith('.X Raw'):
            bcs.append(c[:-6])
        elif c.endswith('.Y Raw'):
            pass
        else:
            bad.append(c)
    plat = 'GPL13829' if 'GPL13829' in f else 'GPL8856'
    ctl = sum(1 for b in bcs if b in role and role[b][2] == 'blood' and role[b][1] in ('mother', 'father', 'surrogate'))
    poc = sum(1 for b in bcs if b in role and role[b][2] == 'poc')
    miss = [b for b in bcs if b not in role]
    wrongplat = [b for b in bcs if b in role and role[b][3] != plat]
    print(f'{os.path.basename(f)}  cols={len(hdr)} arrays={len(bcs)} ctl={ctl} poc={poc} '
          f'unknown_bc={len(miss)} platform_mismatch={len(wrongplat)} odd_cols={len(bad)}')
    for b in bcs:
        seen[b] += 1
    rows_by_plat.setdefault(plat, []).append(os.path.basename(f))

print('distinct arrays across the ten matrices', len(seen))
print('arrays appearing more than once', sum(1 for v in seen.values() if v > 1))
print('role-map arrays absent from every matrix', sum(1 for b in role if b not in seen))

cm = {}
dup = 0
with gzip.open(chipmap, 'rt') as fh:
    for line in fh:
        p = line.rstrip('\n').split('\t')
        if len(p) < 3 or not p[0]:
            continue
        if p[0] in cm:
            dup += 1
            continue
        cm[p[0]] = p[1]
print('chip map markers', len(cm), 'duplicate names skipped', dup)

for plat, fs in sorted(rows_by_plat.items()):
    f = os.path.join(datadir, fs[0])
    ids = []
    with gzip.open(f, 'rt') as fh:
        fh.readline()
        for i, line in enumerate(fh):
            ids.append(line.split('\t', 1)[0])
    joined = sum(1 for i in ids if i in cm)
    chroms = collections.Counter(cm[i] for i in ids if i in cm)
    print(f'{plat}: {len(ids)} markers, {joined} joined to a chromosome ({joined/len(ids):.3%}), '
          f'{len(chroms)} distinct chromosomes')
    # every file of a platform must carry the same marker list in the same order, or the
    # per-platform pooling below would be adding different markers together
    for other in fs[1:]:
        with gzip.open(os.path.join(datadir, other), 'rt') as fh:
            fh.readline()
            same = True
            n = 0
            for i, line in enumerate(fh):
                if i >= len(ids) or line.split('\t', 1)[0] != ids[i]:
                    same = False
                    break
                n += 1
            print(f'   {other}: same marker order as the first = {same and n == len(ids)} ({n} rows)')
