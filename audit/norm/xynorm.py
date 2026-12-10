"""Cohort normalization of GSE39332's raw X and Y, exactly as web/src/NORM-XY-rule.md states it.

  hist     <rolemap> <datadir> <platform> <outdir>
  derive   <outdir> <platform> <method>
  apply    <rolemap> <datadir> <platform> <outdir> <chipmap> <method>

Streaming, one matrix at a time: the machine that can reach the data has under 1 GB free, and the
control cohort alone is 4.0e8 cells. What the first mode accumulates per marker is the 50-bin
sufficient statistic the rule names; the second mode applies the centres and keeps only per-sample
per-chromosome histograms, which is what the bars are read off.
"""
import sys, os, glob, gzip, hashlib, json
import numpy as np
import pandas as pd

BINS = 50                     # theta histogram bins over [0, 1]; the rule's statistic
SEEDS = np.array([1 / 6, 0.5, 5 / 6])
LLOYD_ITERS = 2
MIN_CLUSTER_N = 20
MIN_SEPARATION = 0.10
HET_BAND_LO, HET_BAND_HI = 0.35, 0.65        # the project's own constants, parentage.ts
STRIP_LO, STRIP_HI = 1 / 3 - 0.05, 2 / 3 + 0.05
LRR_BINS, LRR_LO, LRR_HI = 800, -4.0, 4.0    # 0.01 wide; bar 2's cut is 0.15
CHUNK = 4000
CONTROL_SUBJECTS = ('mother', 'father', 'surrogate')


def read_roles(path):
    r = {}
    for line in open(path):
        bc, gsm, case, subj, stype, plat = line.rstrip('\n').split('\t')
        r[bc] = dict(gsm=gsm, subject=subj, sample_type=stype, platform=plat)
    return r


def is_control(m):
    return m['sample_type'] == 'blood' and m['subject'] in CONTROL_SUBJECTS


def matrices(datadir, platform):
    return sorted(f for f in glob.glob(os.path.join(datadir, '*.txt.gz')) if platform in f)


def header(path):
    with gzip.open(path, 'rt') as fh:
        return fh.readline().rstrip('\n').split('\t')


def columns(path, roles, keep):
    """The (barcode, x column, y column) triples of a matrix whose role passes `keep`."""
    hdr = header(path)
    out = []
    for c in hdr[1:]:
        if c.endswith('.X Raw'):
            bc = c[:-6]
            if bc in roles and keep(roles[bc]):
                out.append((bc, c, bc + '.Y Raw'))
    return hdr, out


def chunks(path, hdr, usecols):
    """Chunked read of a matrix. float32 throughout: the values are bead counts under 2^16, and
    the pass has to hold a chunk, the accumulators and pandas at once."""
    dt = {c: np.float32 for c in usecols}
    dt[hdr[0]] = str
    return pd.read_csv(path, sep='\t', chunksize=CHUNK, usecols=[hdr[0]] + list(usecols),
                       dtype=dt, engine='c', compression='gzip', na_values=['', 'NA', 'NaN', 'nan'])


def polar(x, y):
    """The Illumina polar form the rule fixes. A cell is valid only with both channels finite,
    neither negative, and a positive sum: both zero is this series' own stated not-a-number."""
    ok = np.isfinite(x) & np.isfinite(y) & (x >= 0) & (y >= 0) & ((x + y) > 0)
    r = x + y
    theta = (2 / np.pi) * np.arctan2(np.where(ok, y, 0.0), np.where(ok, x, 1.0))
    return theta, r, ok


def marker_ids(path):
    ids = []
    with gzip.open(path, 'rt') as fh:
        fh.readline()
        for line in fh:
            ids.append(line.split('\t', 1)[0])
    return ids


# --- mode: centres -----------------------------------------------------------------------------

def mode_hist(rolemap, datadir, platform, outdir):
    roles = read_roles(rolemap)
    files = matrices(datadir, platform)
    ids = marker_ids(files[0])
    M = len(ids)
    print(f'{platform}: {M} markers, {len(files)} matrices', flush=True)

    n = np.zeros((M, BINS), dtype=np.uint16)     # <= 1,327 control cells per bin
    s = np.zeros((M, BINS), dtype=np.float32)    # sum of theta, each <= 1
    r = np.zeros((M, BINS), dtype=np.float64)    # sum of R, up to ~1e8 per bin
    cohort, cells, bad = [], 0, 0

    for f in files:
        hdr, cols = columns(f, roles, is_control)
        cohort += [roles[bc]['gsm'] for bc, _, _ in cols]
        xc = [c[1] for c in cols]
        yc = [c[2] for c in cols]
        print(f'  {os.path.basename(f)}: {len(cols)} control arrays', flush=True)
        off = 0
        for ch in chunks(f, hdr, xc + yc):
            nrows = len(ch)
            theta, R, ok = polar(ch[xc].to_numpy(), ch[yc].to_numpy())
            b = np.clip((theta * BINS).astype(np.int32), 0, BINS - 1)
            flat = (np.arange(nrows, dtype=np.int64)[:, None] * BINS + b)[ok]
            ml = nrows * BINS
            n[off:off + nrows] += np.bincount(flat, minlength=ml).reshape(nrows, BINS).astype(np.uint16)
            s[off:off + nrows] += np.bincount(flat, weights=theta[ok], minlength=ml).reshape(nrows, BINS).astype(np.float32)
            r[off:off + nrows] += np.bincount(flat, weights=R[ok], minlength=ml).reshape(nrows, BINS)
            cells += int(ok.sum())
            bad += int(ok.size - ok.sum())
            off += nrows
        assert off == M, (off, M)

    np.savez(os.path.join(outdir, f'{platform}.hist.npz'), n=n, s=s, r=r)
    with gzip.open(os.path.join(outdir, f'{platform}.markers.txt.gz'), 'wt') as fh:
        fh.write('\n'.join(ids) + '\n')
    digest = hashlib.sha256('\n'.join(sorted(cohort)).encode()).hexdigest()
    with open(os.path.join(outdir, f'{platform}.cohort.json'), 'w') as fh:
        json.dump(dict(platform=platform, cohort='GSE39332 control blood', arrays=len(cohort),
                       digest=digest, markers=M, cells=cells, rejected_cells=bad), fh, indent=1)
    print(f'{platform}: {cells} cells accumulated, {bad} rejected, cohort digest {digest[:16]}',
          flush=True)


def mode_derive(outdir, platform, method):
    """Read the three centres off the saved statistic.

    `lloyd2` is NORM-XY-rule.md exactly as pre-registered: seeds at 1/6, 1/2, 5/6 and a fixed two
    iterations. `lloyd-conv` is NORM-XY-2-rule.md: the same seeds run to a stated convergence.
    Both are derivations from the same statistic, so the pass over the arrays is not repeated and
    neither result can be a different read of the data.
    """
    z = np.load(os.path.join(outdir, f'{platform}.hist.npz'))
    n, s, r = z['n'], z['s'], z['r']
    M = n.shape[0]
    iters = {'lloyd2': 2, 'lloyd-conv': 50}[method]
    tol = 1e-6
    mid = (np.arange(BINS) + 0.5) / BINS
    c = np.tile(SEEDS, (M, 1)).astype(np.float64)
    cn = np.zeros((M, 3), dtype=np.int64)
    cr = np.zeros((M, 3), dtype=np.float64)
    BLK = 20000
    moved_last = None
    for it in range(iters):
        prev = c.copy()
        for i in range(0, M, BLK):
            j = min(i + BLK, M)
            a = np.argmin(np.abs(mid[None, :, None] - c[i:j, None, :]), axis=2)
            for k in range(3):
                m = (a == k)
                nk = (n[i:j] * m).sum(axis=1)
                sk = (s[i:j] * m).sum(axis=1)
                rk = (r[i:j] * m).sum(axis=1)
                cn[i:j, k] = nk
                cr[i:j, k] = np.where(nk > 0, rk / np.maximum(nk, 1), np.nan)
                c[i:j, k] = np.where(nk > 0, sk / np.maximum(nk, 1), c[i:j, k])
        moved = float(np.abs(c - prev).max())
        moved_last = moved
        if method == 'lloyd-conv' and moved <= tol:
            break
    iters_run = it + 1

    big = cn >= MIN_CLUSTER_N
    ordered = (c[:, 1] - c[:, 0] >= MIN_SEPARATION) & (c[:, 2] - c[:, 1] >= MIN_SEPARATION)
    baf_ok = big.all(axis=1) & ordered
    lrr_ok = big.any(axis=1)
    reason = np.where(baf_ok, 'resolved',
             np.where(~big.any(axis=1), 'no class reached 20 cells',
             np.where(~big.all(axis=1), 'a genotype class is missing', 'centres closer than 0.10')))
    np.savez(os.path.join(outdir, f'{platform}.{method}.centres.npz'),
             centres=c.astype(np.float32), rcentres=cr.astype(np.float32),
             counts=cn.astype(np.int32), big=big, baf_ok=baf_ok, lrr_ok=lrr_ok)
    cohort = json.load(open(os.path.join(outdir, f'{platform}.cohort.json')))
    meta = dict(cohort, method=method, iterations_run=iters_run, last_move=moved_last,
                baf_resolved=int(baf_ok.sum()), lrr_resolved=int(lrr_ok.sum()),
                baf_fraction=float(baf_ok.mean()), lrr_fraction=float(lrr_ok.mean()),
                order_broken=int(((c[:, 1] < c[:, 0]) | (c[:, 2] < c[:, 1])).sum()),
                reasons={k: int(v) for k, v in zip(*np.unique(reason, return_counts=True))},
                centre_quantiles={nm: [round(float(np.percentile(c[baf_ok, k], q)), 4)
                                       for q in (5, 25, 50, 75, 95)]
                                  for k, nm in enumerate(('AA', 'AB', 'BB'))})
    with open(os.path.join(outdir, f'{platform}.{method}.centres.json'), 'w') as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta, indent=1), flush=True)


# --- mode: apply -------------------------------------------------------------------------------

CHROM = [str(i) for i in range(1, 23)] + ['X', 'Y']
CIDX = {c: i for i, c in enumerate(CHROM)}


def mode_apply(rolemap, datadir, platform, outdir, chipmap, method):
    roles = read_roles(rolemap)
    files = matrices(datadir, platform)
    ids = marker_ids(files[0])
    M = len(ids)
    z = np.load(os.path.join(outdir, f'{platform}.{method}.centres.npz'))
    c, cr, big, baf_ok, lrr_ok = z['centres'], z['rcentres'], z['big'], z['baf_ok'], z['lrr_ok']

    cm = {}
    with gzip.open(chipmap, 'rt') as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 2 and p[0] and p[0] not in cm:
                cm[p[0]] = p[1]
    chrom = np.full(M, len(CHROM), dtype=np.int8)       # len(CHROM) == unplaced, never scored
    for i, mid_ in enumerate(ids):
        chrom[i] = CIDX.get(cm.get(mid_, ''), len(CHROM))
    autos = np.array([CIDX[str(i)] for i in range(1, 23)])

    # The flat-outside piecewise-linear R expectation, as three sorted available centres with the
    # gaps that do not exist collapsed to zero width. One formula then covers one, two and three
    # available classes: a zero-width gap clips its fraction to zero and the segment is flat.
    T = np.zeros((M, 3), dtype=np.float32)
    Rc = np.zeros((M, 3), dtype=np.float32)
    for i in range(M):
        av = np.flatnonzero(big[i])
        if av.size == 0:
            continue
        tt = list(c[i, av]) + [c[i, av[-1]]] * (3 - av.size)
        rr = list(cr[i, av]) + [cr[i, av[-1]]] * (3 - av.size)
        T[i], Rc[i] = tt, rr
    g1 = np.maximum(T[:, 1] - T[:, 0], 1e-12)
    g2 = np.maximum(T[:, 2] - T[:, 1], 1e-12)

    rows = []
    for f in files:
        hdr, cols = columns(f, roles, lambda m: True)
        ns = len(cols)
        xc = [q[1] for q in cols]
        yc = [q[2] for q in cols]
        print(f'  {os.path.basename(f)}: {ns} arrays', flush=True)
        hist = np.zeros((ns, len(CHROM), LRR_BINS), dtype=np.uint32)
        nbaf = np.zeros(ns, dtype=np.int64)
        nhet = np.zeros(ns, dtype=np.int64)
        nstrip = np.zeros(ns, dtype=np.int64)
        off = 0
        for ch in chunks(f, hdr, xc + yc):
            nr = len(ch)
            sl = slice(off, off + nr)
            theta, R, ok = polar(ch[xc].to_numpy(), ch[yc].to_numpy())
            cc, tt, rr = c[sl], T[sl], Rc[sl]

            # --- B allele fraction, only where the marker resolved all three centres
            m = baf_ok[sl][:, None] & ok & (chrom[sl] < 22)[:, None]
            if m.any():
                d1 = np.maximum(cc[:, 1:2] - cc[:, 0:1], 1e-12)
                d2 = np.maximum(cc[:, 2:3] - cc[:, 1:2], 1e-12)
                baf = np.where(theta <= cc[:, 0:1], 0.0,
                      np.where(theta < cc[:, 1:2], 0.5 * (theta - cc[:, 0:1]) / d1,
                      np.where(theta < cc[:, 2:3], 0.5 + 0.5 * (theta - cc[:, 1:2]) / d2, 1.0)))
                nbaf += m.sum(axis=0)
                nhet += (m & (baf >= HET_BAND_LO) & (baf <= HET_BAND_HI)).sum(axis=0)
                nstrip += (m & (((baf >= STRIP_LO) & (baf < HET_BAND_LO))
                                | ((baf > HET_BAND_HI) & (baf <= STRIP_HI)))).sum(axis=0)

            # --- log R ratio, only where at least one centre resolved
            f1 = np.clip((theta - tt[:, 0:1]) / g1[sl][:, None], 0, 1)
            f2 = np.clip((theta - tt[:, 1:2]) / g2[sl][:, None], 0, 1)
            rexp = np.where(theta < tt[:, 1:2], rr[:, 0:1] + f1 * (rr[:, 1:2] - rr[:, 0:1]),
                                                rr[:, 1:2] + f2 * (rr[:, 2:3] - rr[:, 1:2]))
            lm = lrr_ok[sl][:, None] & ok & (rexp > 0)
            lrr = np.log2(np.where(lm, R, 1.0) / np.where(lm, rexp, 1.0))
            lb = np.clip(((lrr - LRR_LO) / (LRR_HI - LRR_LO) * LRR_BINS).astype(np.int32),
                         0, LRR_BINS - 1)
            cs = chrom[sl]
            for ci in np.unique(cs):
                if ci >= len(CHROM):
                    continue
                sel = cs == ci
                mm = lm[sel]
                if not mm.any():
                    continue
                idx = (np.arange(ns, dtype=np.int64)[None, :] * LRR_BINS + lb[sel])[mm]
                hist[:, ci, :] += np.bincount(idx, minlength=ns * LRR_BINS).reshape(ns, LRR_BINS).astype(np.uint32)
            off += nr
        assert off == M, (off, M)

        # medians off the histogram: 0.01 resolution against a 0.15 cut
        edges = LRR_LO + (np.arange(LRR_BINS) + 0.5) * (LRR_HI - LRR_LO) / LRR_BINS
        for i, (bc, _, _) in enumerate(cols):
            meta = roles[bc]
            auto = hist[i][autos].sum(axis=0)
            amed = hist_median(auto, edges)
            rec = dict(gsm=meta['gsm'], platform=platform, subject=meta['subject'],
                       sample_type=meta['sample_type'], control=int(is_control(meta)),
                       n_auto=int(auto.sum()), auto_median_lrr=amed,
                       n_baf=int(nbaf[i]),
                       het_frac=float(nhet[i] / nbaf[i]) if nbaf[i] else float('nan'),
                       strip_frac=float(nstrip[i] / nbaf[i]) if nbaf[i] else float('nan'))
            for k, ci in enumerate(autos):
                h = hist[i][ci]
                rec[f'n{k+1}'] = int(h.sum())
                rec[f'm{k+1}'] = (hist_median(h, edges) - amed) if h.sum() else float('nan')
            for nm, ci in (('X', CIDX['X']), ('Y', CIDX['Y'])):
                h = hist[i][ci]
                rec[f'n{nm}'] = int(h.sum())
                rec[f'm{nm}'] = (hist_median(h, edges) - amed) if h.sum() else float('nan')
            rows.append(rec)
        del hist

    pd.DataFrame(rows).to_csv(os.path.join(outdir, f'{platform}.{method}.samples.tsv'), sep='\t', index=False)
    print(f'wrote {len(rows)} sample rows for {platform}', flush=True)


def hist_median(h, edges):
    t = h.sum()
    if t == 0:
        return float('nan')
    cum = np.cumsum(h)
    return float(edges[int(np.searchsorted(cum, t / 2.0))])


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'hist':
        mode_hist(*sys.argv[2:6])
    elif mode == 'derive':
        mode_derive(*sys.argv[2:5])
    elif mode == 'apply':
        mode_apply(*sys.argv[2:8])
    else:
        raise SystemExit('mode is hist, derive or apply')
