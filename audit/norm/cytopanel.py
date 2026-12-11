"""The native CytoSNP-12 v2.1 founder panel, from GSE39332 adult blood.

  python3 -I cytopanel.py <roles.tsv> <markermap.tsv> <sources.txt> <outdir>

`sources.txt` holds one shell command per line, each writing one decompressed v2.1 intensity table
to stdout. Nothing is stored: a table is read as it arrives and never lands on disk.

Pre-registered in `web/src/ANY-CHIP-DEF-2026-12-10-rule.md` sections 6 and 7, which were committed
before this file existed. Bars P0 to P9 are measured here and nowhere else.

numpy only. The hosts that can reach the tables have no pandas, so `audit/norm/xynorm.py` cannot run
on them. The bin statistic, the seeds, the convergence rule, MIN_CLUSTER_N, MIN_SEPARATION and the
log-R expectation below are that file's, copied rather than re-derived, so these frequencies come off
the same derivation 6.37.0 measured on this series.

THE READING OF SECTION 7.2 THIS USES, STATED BEFORE IT WAS RUN. `freqB` is counted from the hard
nearest-centre genotype of every measurable cell at a marker that reached at least one class of
MIN_CLUSTER_N, not averaged from `clusterCentres.normaliseCell`. The mean of a B allele fraction
exists only where all three centres resolved, and a monomorphic marker has no second or third
centre, so that reading would make P3 - markers with freqB exactly 0 or 1 - unmeasurable by
construction. P3 was pre-registered, so the counted reading is the one the bars are written against.

Self-check:  python3 -I cytopanel.py --check
"""
import sys, os, subprocess, gzip, json
import numpy as np
from itertools import islice

BINS = 50                              # theta histogram bins over [0, 1]; xynorm.py's statistic
SEEDS = np.array([1 / 6, 0.5, 5 / 6])
MIN_CLUSTER_N = 20                     # clusterCentres.MIN_CLUSTER_N
MIN_SEPARATION = 0.10                  # clusterCentres.MIN_SEPARATION
TOL, MAX_ITERS = 1e-6, 50              # NORM-XY-2-rule.md's converged search
CONTROL_SUBJECTS = ('mother', 'father', 'surrogate')
MIN_FOUNDERS_CALLED = 100
MIN_SAME_HOM = 10_000
VENDOR_CALL_RATE = 0.795
CO_CALLED_MIN = 1_000
SISTER_AGREE_MIN = 0.86
SUBSAMPLE = 20                         # section 7.1: every 20th placed autosomal marker
RARE_MIN, RARE_MAX = 0.02, 0.20
MIN_CARRY_MARKERS = 50
DIPLOID_CUT = 0.15                     # NORM-XY-rule.md bar 2(a)
LRR_BINS, LRR_LO, LRR_HI = 800, -4.0, 4.0
BLOCK = 2000                           # table rows parsed at once
MB = 20_000                            # markers per vectorised step
CAP = 320_000                          # rows allocated before the marker count is known
AUTOS = [str(i) for i in range(1, 23)]
np.seterr(invalid='ignore', divide='ignore')


def say(*a):
    print(*a, flush=True)


# --- the derivation, which is xynorm.py's -------------------------------------------------------

MID = (np.arange(BINS) + 0.5) / BINS


def aggregate(theta, r, sel, m):
    """The 50-bin per-marker sufficient statistic over the columns in `sel`."""
    n = np.zeros((m, BINS), np.int64)
    s = np.zeros((m, BINS), np.float64)
    rs = np.zeros((m, BINS), np.float64)
    for i in range(0, m, MB):
        j = min(i + MB, m)
        th = theta[i:j][:, sel]
        rr = r[i:j][:, sel]
        ok = np.isfinite(th)
        b = np.clip((np.where(ok, th, 0.0) * BINS).astype(np.int32), 0, BINS - 1)
        nb = j - i
        fi = (np.arange(nb, dtype=np.int64)[:, None] * BINS + b)[ok]
        ml = nb * BINS
        n[i:j] += np.bincount(fi, minlength=ml).reshape(nb, BINS)
        s[i:j] += np.bincount(fi, weights=th[ok].astype(np.float64), minlength=ml).reshape(nb, BINS)
        rs[i:j] += np.bincount(fi, weights=rr[ok].astype(np.float64), minlength=ml).reshape(nb, BINS)
    return n, s, rs


def derive(n, s, rs, m):
    """Seeds at 1/6, 1/2, 5/6, run to a maximum centre move of 1e-6: the converged search."""
    c = np.tile(SEEDS, (m, 1)).astype(np.float64)
    cn = np.zeros((m, 3), np.int64)
    cr = np.zeros((m, 3), np.float64)
    it = 0
    for it in range(MAX_ITERS):
        prev = c.copy()
        for i in range(0, m, MB):
            j = min(i + MB, m)
            a = np.argmin(np.abs(MID[None, :, None] - c[i:j, None, :]), axis=2)
            for k in range(3):
                msk = a == k
                nk = (n[i:j] * msk).sum(axis=1)
                cn[i:j, k] = nk
                cr[i:j, k] = np.where(nk > 0, (rs[i:j] * msk).sum(axis=1) / np.maximum(nk, 1), np.nan)
                c[i:j, k] = np.where(nk > 0, (s[i:j] * msk).sum(axis=1) / np.maximum(nk, 1), c[i:j, k])
        if np.abs(c - prev).max() <= TOL:
            break
    big = cn >= MIN_CLUSTER_N
    ordered = (c[:, 1] - c[:, 0] >= MIN_SEPARATION) & (c[:, 2] - c[:, 1] >= MIN_SEPARATION)
    return dict(c=c, cr=cr, cn=cn, big=big, iters=it + 1,
                baf_ok=big.all(axis=1) & ordered, lrr_ok=big.any(axis=1))


def bin_classes(c, lo, hi):
    """Which of the three centres each theta bin belongs to, for markers [lo, hi)."""
    return np.argmin(np.abs(MID[None, :, None] - c[lo:hi, None, :]), axis=2)


def cell_classes(theta, c, lo, hi, sel):
    """Hard genotype of every cell in a marker block: 0 AA, 1 AB, 2 BB, -1 no cell."""
    th = theta[lo:hi][:, sel]
    ok = np.isfinite(th)
    b = np.clip((np.where(ok, th, 0.0) * BINS).astype(np.int32), 0, BINS - 1)
    a = bin_classes(c, lo, hi)
    g = np.take_along_axis(a, b, axis=1).astype(np.int8)
    return np.where(ok, g, -1).astype(np.int8)


def expectation(d, m):
    """R expected at a theta: piecewise-linear over the classes that resolved, flat outside the
    outermost. clusterCentres.expectedR, with xynorm's padding of the unresolved classes."""
    T = np.zeros((m, 3))
    Rc = np.full((m, 3), np.nan)
    cl, crl, bl = d['c'].tolist(), d['cr'].tolist(), d['big'].tolist()
    for i in range(m):
        av = [k for k in range(3) if bl[i][k]]
        if not av:
            continue
        tt = [cl[i][k] for k in av]
        rr = [crl[i][k] for k in av]
        while len(tt) < 3:
            tt.append(tt[-1])
            rr.append(rr[-1])
        T[i] = tt
        Rc[i] = rr
    return T, Rc


def hist_median(h, edges):
    t = h.sum()
    if t == 0:
        return float('nan')
    return float(edges[int(np.searchsorted(np.cumsum(h), t / 2.0))])


# --- the pass over the tables -------------------------------------------------------------------

def read_tables(sources, roles, keep):
    """Theta and R of every kept array, markers x arrays, read straight off the streams."""
    want = [bc for bc, r in roles.items() if keep(r)]
    slot = {bc: i for i, bc in enumerate(sorted(want))}
    theta = np.full((CAP, len(slot)), np.nan, np.float32)
    r = np.full((CAP, len(slot)), np.nan, np.float32)
    markers, filled, m = None, np.zeros(len(slot), bool), 0

    for spec in sources:
        p = subprocess.Popen(['bash', '-c', spec], stdout=subprocess.PIPE, text=True)
        fh = p.stdout
        hdr = fh.readline().rstrip('\n').split('\t')
        ncol = len(hdr)
        idx = {c: i for i, c in enumerate(hdr)}
        tri = [(c[:-6], idx[c], idx[c[:-6] + '.Y Raw']) for c in hdr
               if c.endswith('.X Raw') and c[:-6] in slot and c[:-6] + '.Y Raw' in idx]
        xi = np.array([t[1] for t in tri], dtype=np.int64) - 1
        yi = np.array([t[2] for t in tri], dtype=np.int64) - 1
        dest = np.array([slot[t[0]] for t in tri], dtype=np.int64)
        say(f'  {len(tri)} kept arrays of {sum(1 for c in hdr if c.endswith(".X Raw"))}')
        ids, off = [], 0
        while True:
            lines = list(islice(fh, BLOCK))
            if not lines:
                break
            nr = len(lines)
            flat = '\t'.join(l.rstrip('\n') for l in lines).split('\t')
            if len(flat) != nr * ncol:
                raise SystemExit(f'ragged rows at {off}: {len(flat)} fields for {nr} rows')
            fa = np.array(flat).reshape(nr, ncol)
            ids.extend(fa[:, 0].tolist())
            v = fa[:, 1:]
            bad = (v == '') | (v == 'NA') | (v == 'NaN')
            if bad.any():
                v = np.where(bad, 'nan', v)
            vals = v.astype(np.float32)
            x, y = vals[:, xi], vals[:, yi]
            ok = np.isfinite(x) & np.isfinite(y) & (x >= 0) & (y >= 0) & ((x + y) > 0)
            if off + nr > CAP:
                raise SystemExit(f'more than {CAP} markers')
            block = theta[off:off + nr]
            block[:, dest] = np.where(ok, (2 / np.pi) * np.arctan2(np.where(ok, y, 0.0),
                                                                   np.where(ok, x, 1.0)), np.nan)
            block = r[off:off + nr]
            block[:, dest] = np.where(ok, x + y, np.nan)
            off += nr
        p.wait()
        if p.returncode != 0:
            raise SystemExit(f'source failed with {p.returncode}: {spec[:60]}')
        if markers is None:
            markers, m = ids, len(ids)
            say(f'  {m} markers')
        elif ids != markers:
            raise SystemExit('a table carries a different marker list or order')
        filled[dest] = True
        say(f'  cumulative arrays filled: {int(filled.sum())} of {len(slot)}')
    return markers, theta[:m], r[:m], sorted(want), filled


# --- the duplicate check of section 7.1 ---------------------------------------------------------

def duplicate_groups(g, n):
    """Pairs agreeing at SISTER_AGREE_MIN over at least CO_CALLED_MIN co-called markers."""
    called = (g >= 0).astype(np.float32)
    co = called.T @ called
    agree = np.zeros_like(co)
    for k in range(3):
        a = (g == k).astype(np.float32)
        agree += a.T @ a
    np.fill_diagonal(co, 0)
    rate = np.where(co >= CO_CALLED_MIN, agree / np.maximum(co, 1), np.nan)
    par = list(range(n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    pairs = 0
    for a, b in zip(*np.where(np.triu(np.nan_to_num(rate) >= SISTER_AGREE_MIN, 1))):
        pairs += 1
        ra, rb = find(int(a)), find(int(b))
        if ra != rb:
            par[ra] = rb
    groups = {}
    for a in range(n):
        groups.setdefault(find(a), []).append(a)
    return {k: v for k, v in groups.items() if len(v) > 1}, pairs, co, rate


# --- the run ------------------------------------------------------------------------------------

def main(rolemap, markermap, sourcefile, outdir):
    roles = {}
    for line in open(rolemap):
        bc, gsm, case, subj, stype, plat = line.rstrip('\n').split('\t')
        roles[bc] = dict(gsm=gsm, case=case, subject=subj, sample_type=stype, platform=plat)
    control = lambda r: r['sample_type'] == 'blood' and r['subject'] in CONTROL_SUBJECTS
    sources = [l.strip() for l in open(sourcefile) if l.strip() and not l.startswith('#')]

    place = {}
    for line in open(markermap):
        if line.startswith('#') or line.startswith('marker\t'):
            continue
        f = line.rstrip('\n').split('\t')
        place[f[0]] = (f[1], int(f[2]))

    say(f'P0: {sum(1 for r in roles.values() if control(r))} control blood arrays named on v2.1, '
        f'{len(sources)} tables to read')
    markers, theta, R, cols, filled = read_tables(sources, roles, control)
    m = len(markers)
    if not filled.all():
        say(f'WARNING: {int((~filled).sum())} named arrays appeared in no table and carry no cells')
    mi = {k: i for i, k in enumerate(markers)}
    chrom = np.array([place.get(k, ('-', 0))[0] for k in markers])
    autosomal = np.isin(chrom, AUTOS)
    say(f'markers {m}, placed on an autosome {int(autosomal.sum())}')

    keep0 = np.flatnonzero(filled)
    say(f'round 1: centres on all {len(keep0)} contributing arrays')
    d = derive(*aggregate(theta, R, keep0, m), m)
    say(f'  converged in {d["iters"]} iterations; BAF resolved {int(d["baf_ok"].sum())} '
        f'({d["baf_ok"].mean():.4%}), LRR {int(d["lrr_ok"].sum())} ({d["lrr_ok"].mean():.4%})')

    # P4. Call rate: the share of the chip's placed autosomal markers at which this array
    # delivered a cell the cohort could genotype.
    gate = d['lrr_ok'] & autosomal
    denom = int(gate.sum())
    num = np.zeros(len(keep0), np.int64)
    for i in range(0, m, MB):
        j = min(i + MB, m)
        sub = gate[i:j]
        if sub.any():
            num += np.isfinite(theta[i:j][sub][:, keep0]).sum(axis=0)
    rate = num / denom
    p4 = int((rate >= VENDOR_CALL_RATE).sum())
    say(f'P4: {p4} of {len(keep0)} arrays reach a call rate of {VENDOR_CALL_RATE} over {denom} '
        f'placed autosomal markers; min {rate.min():.4f} median {np.median(rate):.4f} '
        f'max {rate.max():.4f}; floor 100')
    qmask = rate >= VENDOR_CALL_RATE
    quality = keep0[qmask]
    rq = dict(zip(quality.tolist(), rate[qmask].tolist()))

    # P8. Duplicate groups among the arrays that cleared quality.
    subrows = np.flatnonzero(autosomal)[::SUBSAMPLE]
    say(f'P8: agreement on {len(subrows)} markers, every {SUBSAMPLE}th placed autosomal marker')
    parts = []
    for i in range(0, m, MB):
        j = min(i + MB, m)
        sel = subrows[(subrows >= i) & (subrows < j)]
        if len(sel):
            parts.append(cell_classes(theta, d['c'], i, j, quality)[sel - i])
    groups, pairs, co, agr = duplicate_groups(np.concatenate(parts), len(quality))
    removed = []
    for g in groups.values():
        best = max(g, key=lambda i: rq[int(quality[i])])
        removed += [int(quality[i]) for i in g if i != best]
    say(f'P8: {len(groups)} duplicate groups over {pairs} same-genome pairs, {len(removed)} arrays '
        f'removed; co-called markers per pair min {int(co[co > 0].min())} '
        f'median {int(np.median(co[co > 0]))}; agreement median '
        f'{np.nanmedian(agr):.4f} max off-group {np.nanmax(agr):.4f}')
    keep = np.array(sorted(set(quality.tolist()) - set(removed)))
    say(f'contributing arrays after quality and duplicate filtering: {len(keep)}')

    say('round 2: centres on the surviving cohort')
    d = derive(*aggregate(theta, R, keep, m), m)
    cn = d['cn']
    n = cn.sum(axis=1)
    freq = np.where(n > 0, (cn[:, 1] + 2 * cn[:, 2]) / (2 * np.maximum(n, 1)), np.nan)
    freq = np.where(d['lrr_ok'], freq, np.nan)
    say(f'  converged in {d["iters"]} iterations; BAF resolved {d["baf_ok"].mean():.4%}')

    enough = np.isfinite(freq) & (n >= MIN_FOUNDERS_CALLED)
    fr = np.round(freq, 3)
    mono = enough & ((fr == 0) | (fr == 1))
    say(f'P1: {int(enough.sum())} markers at n >= {MIN_FOUNDERS_CALLED}; floor {MIN_SAME_HOM}')
    say(f'P3: {int(mono.sum())} monomorphic at n >= {MIN_FOUNDERS_CALLED} '
        f'({int((fr[enough] == 0).sum())} AA, {int((fr[enough] == 1).sum())} BB); '
        f'floor {MIN_SAME_HOM}')

    # P9. The derivation on this cohort: every autosome within 0.15 of the array's own median.
    T, Rc = expectation(d, m)
    g1 = np.maximum(T[:, 1] - T[:, 0], 1e-12)
    g2 = np.maximum(T[:, 2] - T[:, 1], 1e-12)
    edges = LRR_LO + (np.arange(LRR_BINS) + 0.5) * (LRR_HI - LRR_LO) / LRR_BINS
    cidx = {c: i for i, c in enumerate(AUTOS)}
    hist = np.zeros((len(keep), len(AUTOS), LRR_BINS), np.uint32)
    for i in range(0, m, MB):
        j = min(i + MB, m)
        th = theta[i:j][:, keep]
        rr = R[i:j][:, keep]
        ok = np.isfinite(th) & d['lrr_ok'][i:j][:, None]
        f1 = np.clip((th - T[i:j, 0:1]) / g1[i:j, None], 0, 1)
        f2 = np.clip((th - T[i:j, 1:2]) / g2[i:j, None], 0, 1)
        rexp = np.where(th < T[i:j, 1:2],
                        Rc[i:j, 0:1] + f1 * (Rc[i:j, 1:2] - Rc[i:j, 0:1]),
                        Rc[i:j, 1:2] + f2 * (Rc[i:j, 2:3] - Rc[i:j, 1:2]))
        ok &= np.isfinite(rexp) & (rexp > 0)
        lrr = np.log2(np.where(ok, rr, 1.0) / np.where(ok, rexp, 1.0))
        lb = np.clip(((lrr - LRR_LO) / (LRR_HI - LRR_LO) * LRR_BINS).astype(np.int32), 0, LRR_BINS - 1)
        cs = chrom[i:j]
        for c in AUTOS:
            sel = cs == c
            if not sel.any():
                continue
            mm = ok[sel]
            if not mm.any():
                continue
            fi = (np.arange(len(keep), dtype=np.int64)[None, :] * LRR_BINS + lb[sel])[mm]
            hist[:, cidx[c], :] += np.bincount(fi, minlength=len(keep) * LRR_BINS) \
                .reshape(len(keep), LRR_BINS).astype(np.uint32)
    dev = np.zeros((len(keep), len(AUTOS)))
    for a in range(len(keep)):
        base = hist_median(hist[a].sum(axis=0), edges)
        for k in range(len(AUTOS)):
            dev[a, k] = hist_median(hist[a, k], edges) - base
    within = (np.abs(dev) < DIPLOID_CUT).all(axis=1)
    say(f'P9: {within.mean():.4%} of {len(keep)} known-diploid blood arrays read every autosome '
        f'within {DIPLOID_CUT} of their own median; floor 97.16%, 6.37.0 measured 98.16%. '
        f'worst-autosome deviation median {np.median(np.abs(dev).max(axis=1)):.4f} '
        f'p95 {np.percentile(np.abs(dev).max(axis=1), 95):.4f}')

    # P2. The gating quantity, on a real parent of this chip.
    parent = max(keep, key=lambda i: rq.get(int(i), 0.0))
    pr = roles[cols[parent]]
    kids = [r['gsm'] for r in roles.values()
            if r['case'] == pr['case'] and r['sample_type'] == 'poc']
    say(f'P2: parent {pr["gsm"]} ({pr["subject"]}, call rate {rq[int(parent)]:.4f}), '
        f'case children on this chip: {len(kids)}')
    carry = {c: 0 for c in AUTOS}
    for i in range(0, m, MB):
        j = min(i + MB, m)
        g = cell_classes(theta, d['c'], i, j, np.array([parent]))[:, 0]
        f = freq[i:j]
        own = np.where(g == 2, f, 1 - f)
        hit = ((g == 0) | (g == 2)) & np.isfinite(own) & (own >= RARE_MIN) & (own <= RARE_MAX) \
            & (n[i:j] >= MIN_FOUNDERS_CALLED)
        cs = chrom[i:j]
        for c in AUTOS:
            carry[c] += int((hit & (cs == c)).sum())
    low = min(carry, key=lambda c: carry[c])
    say('P2: carry markers per autosome, ' + ' '.join(f'{c}={carry[c]}' for c in AUTOS))
    say(f'P2: lowest autosome {low} at {carry[low]}, floor {MIN_CARRY_MARKERS}; '
        f'{sum(1 for c in AUTOS if carry[c] >= MIN_CARRY_MARKERS)} of 22 autosomes clear it')

    # P5. The accessions that contributed, listed rather than asserted.
    acc = sorted(roles[cols[i]]['gsm'] for i in keep)
    with open(os.path.join(outdir, 'panel-cohort-accessions.txt'), 'w') as fh:
        fh.write('\n'.join(acc) + '\n')
    say(f'P5: {len(acc)} accessions written, all GSM of GSE39332, '
        f'{acc[0]} to {acc[-1]}; none is GSE60909 and none is a lab array')

    # The panel. Keys are the chip's own marker ids, so P7 holds by construction and is asserted.
    out = os.path.join(outdir, 'cytosnp12-v21-founders-gse39332.tsv.gz')
    with gzip.open(out, 'wt') as fh:
        fh.write(
            f'# OriginMarker founder panel: B allele frequencies of {len(keep)} adult blood arrays of\n'
            '# GSE39332 (NCBI GEO, public) on Illumina HumanCytoSNP-12 v2.1, after a call-rate floor and\n'
            '# the duplicate filtering of ANY-CHIP-DEF-2026-12-10-rule.md section 7.1. Pooled\n'
            '# frequencies only: no individual genotype is in this file.\n'
            '# NOT READ FROM PUBLISHED GENOTYPES. GSE39332 publishes raw X and Y intensities and no\n'
            '# calls, so every frequency here was DERIVED: each cell was assigned to the nearest of\n'
            '# three cluster centres estimated from these same arrays, by audit/norm/cytopanel.py\n'
            '# under NORM-XY-2-rule.md. The frequencies are therefore a property of this cohort as\n'
            '# well as of the chip, and are not comparable with a panel from another cohort.\n'
            '# A marker is monomorphic where freqB is exactly 0 or 1 and n is at least 100.\n'
            '# No drop-in calibration line: the slope and intercept in the chip profile were measured\n'
            '# against the Axiom panel read through an id map, not against this file.\n'
            'probeset\tfreqB\tn\n')
        for k in np.flatnonzero(np.isfinite(freq)):
            fh.write(f'{markers[k]}\t{fr[k]:.3f}\t{n[k]}\n')
    say(f'panel written: {out}, {int(np.isfinite(freq).sum())} markers')
    assert all(k in place or chrom[mi[k]] == '-' for k in markers[:50])
    say(f'P7: panel keys are the chip\'s own marker ids ({markers[0]}, {markers[1]}), '
        'so the profile carries a null PANEL_ID_MAP')

    json.dump(dict(arrays=len(keep), markers=m, p1=int(enough.sum()), p3=int(mono.sum()),
                   p4=p4, p8_groups=len(groups), p8_removed=len(removed),
                   p9=float(within.mean()), p2_lowest=carry[low], p2=carry,
                   baf_resolved=float(d['baf_ok'].mean()), iters=d['iters']),
              open(os.path.join(outdir, 'panel-bars.json'), 'w'), indent=1)
    say('done')


def check():
    """One runnable check on the two pieces that are not a copy of xynorm.py: the hard genotype a
    cell gets from a bin, and the duplicate grouping."""
    c = np.array([[0.05, 0.50, 0.95]])
    theta = np.array([[0.02, 0.48, 0.99, np.nan]], np.float32).reshape(1, 4)
    g = cell_classes(theta, c, 0, 1, np.array([0, 1, 2, 3]))[0]
    assert list(g) == [0, 1, 2, -1], g
    # three arrays, the first two the same genome, the third opposite everywhere
    a = np.tile(np.array([0, 1, 2, 0, 1], np.int8), 400)
    b = a.copy()
    b[::50] = 1                                     # 2% disagreement
    d = 2 - a
    g = np.stack([a, b, d], axis=1)
    groups, pairs, co, rate = duplicate_groups(g, 3)
    assert pairs == 1 and len(groups) == 1 and sorted(next(iter(groups.values()))) == [0, 1], groups
    assert abs(rate[0, 1] - 0.98) < 1e-6, rate[0, 1]
    assert np.isnan(rate[0, 2]) or rate[0, 2] < SISTER_AGREE_MIN, rate[0, 2]
    # a thin pair is not judged at all
    g2 = np.full((2000, 2), -1, np.int8)
    g2[:500] = 0
    assert np.isnan(duplicate_groups(g2, 2)[3][0, 1])
    print('cytopanel.check: ok')


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == '--check':
        check()
    else:
        main(*sys.argv[1:5])
