"""Read the four pass bars of NORM-XY-rule.md off the per-sample tables. Args: <outdir> <method>

Nothing here chooses a threshold. Every number it compares against was fixed in the rule file and
committed before the pass ran.
"""
import sys, os, json
import numpy as np, pandas as pd

outdir, method = sys.argv[1], sys.argv[2]
PLATS = ['GPL13829', 'GPL8856']
MIN_CHROM_MARKERS = 1000
DIPLOID_CEILING = 0.15
HET_LO, HET_HI = 0.10, 0.50
report = {'method': method}

print('=' * 78)
print(f'BAR 1  marker resolution     required: BAF >= 50% and LRR >= 90% on each platform')
bar1 = True
for p in PLATS:
    m = json.load(open(os.path.join(outdir, f'{p}.{method}.centres.json')))
    ok = m['baf_fraction'] >= 0.50 and m['lrr_fraction'] >= 0.90
    bar1 &= ok
    print(f'  {p}: {m["markers"]:>7} markers  BAF {m["baf_fraction"]:.4f} '
          f'({m["baf_resolved"]})  LRR {m["lrr_fraction"]:.4f} ({m["lrr_resolved"]})  '
          f'cohort {m["arrays"]} arrays  {"MET" if ok else "MISSED"}')
    print(f'       unresolved: {m["reasons"]}')
    print(f'       centre quantiles 5/25/50/75/95: {m["centre_quantiles"]}')
    report[f'bar1_{p}'] = {k: m[k] for k in ('markers', 'baf_fraction', 'lrr_fraction', 'reasons',
                                             'arrays', 'digest', 'centre_quantiles',
                                             'iterations_run', 'cells', 'rejected_cells')}
report['bar1'] = bar1

df = pd.concat([pd.read_csv(os.path.join(outdir, f'{p}.{method}.samples.tsv'), sep='\t')
                for p in PLATS], ignore_index=True)
ac = [f'm{i}' for i in range(1, 23)]
an = [f'n{i}' for i in range(1, 23)]
med = df[ac].to_numpy(dtype=float)
cnt = df[an].to_numpy(dtype=float)
scored = cnt >= MIN_CHROM_MARKERS
dev = np.where(scored, np.abs(med), 0.0)
df['n_scored_autosomes'] = scored.sum(axis=1)
df['worst_autosome'] = dev.max(axis=1)
ctl = df['control'] == 1
poc = df['sample_type'] == 'poc'
print(f'\narrays: {len(df)} total, {int(ctl.sum())} control blood, {int(poc.sum())} products of '
      f'conception, {len(df) - int(ctl.sum()) - int(poc.sum())} in neither group')

print('=' * 78)
print('BAR 2  the known-diploid control arrays')
usable = ctl & (df['n_scored_autosomes'] == 22)
a = float((df.loc[usable, 'worst_autosome'] <= DIPLOID_CEILING).mean())
b = float(df.loc[ctl, 'het_frac'].between(HET_LO, HET_HI).mean())
print(f'  (a) every autosome within {DIPLOID_CEILING} of zero: {a:.4f} of '
      f'{int(usable.sum())} control arrays with all 22 autosomes scored   '
      f'required >= 0.95   {"MET" if a >= 0.95 else "MISSED"}')
print(f'      control arrays with fewer than 22 scored autosomes: {int((ctl & ~usable).sum())}')
print(f'      worst-autosome deviation over controls, quantiles 50/90/95/99: '
      f'{[round(float(np.percentile(df.loc[usable, "worst_autosome"], q)), 4) for q in (50, 90, 95, 99)]}')
print(f'  (b) het band fraction in [{HET_LO}, {HET_HI}]: {b:.4f} of {int(ctl.sum())} '
      f'  required >= 0.95   {"MET" if b >= 0.95 else "MISSED"}')
print(f'      het fraction over controls, quantiles 5/50/95: '
      f'{[round(float(np.nanpercentile(df.loc[ctl, "het_frac"], q)), 4) for q in (5, 50, 95)]}')
report['bar2a'], report['bar2b'] = a, b
report['bar2'] = bool(a >= 0.95 and b >= 0.95)

print('=' * 78)
print('BAR 3  the cohort against Levy et al. 2014')
gain = (scored & (med >= DIPLOID_CEILING))
loss = (scored & (med <= -DIPLOID_CEILING))
df['aneuploid'] = (gain | loss).any(axis=1)
df['n_gain'] = gain.sum(axis=1)
df['n_loss'] = loss.sum(axis=1)
rp = float(df.loc[poc, 'aneuploid'].mean())
rc = float(df.loc[ctl, 'aneuploid'].mean())
g, l = int(df.loc[poc, 'n_gain'].sum()), int(df.loc[poc, 'n_loss'].sum())
a3 = rc == 0 or rp / rc >= 4
print(f'  (a) POC aneuploid rate {rp:.4f} ({int(df.loc[poc, "aneuploid"].sum())}/{int(poc.sum())}) '
      f'against control {rc:.4f} ({int(df.loc[ctl, "aneuploid"].sum())}/{int(ctl.sum())}), '
      f'ratio {rp / rc if rc else float("inf"):.2f}   required >= 4   {"MET" if a3 else "MISSED"}')
print(f'  (b) POC rate in [0.20, 0.60]: {rp:.4f}   '
      f'{"MET" if 0.20 <= rp <= 0.60 else "MISSED"}  (Levy: 945/2389 = 0.396 aneuploidy)')
print(f'  (c) gains outnumber losses among POC autosomal calls: {g} gains, {l} losses   '
      f'{"MET" if g > l else "MISSED"}')
print(f'      control autosomal calls: {int(df.loc[ctl, "n_gain"].sum())} gains, '
      f'{int(df.loc[ctl, "n_loss"].sum())} losses')
report.update(bar3a=a3, bar3_poc_rate=rp, bar3_ctl_rate=rc, bar3_gains=g, bar3_losses=l)
report['bar3'] = bool(a3 and 0.20 <= rp <= 0.60 and g > l)

print('=' * 78)
print('BAR 4  triploidy, which only the B allele fraction can see')
df['trip'] = df['strip_frac'] / df['het_frac']
cv = df.loc[ctl, 'trip'].to_numpy(dtype=float)
cv = cv[np.isfinite(cv)]
cut = float(np.percentile(cv, 99.9))
pv = df.loc[poc, 'trip'].to_numpy(dtype=float)
pv = pv[np.isfinite(pv)]
frac = float((pv > cut).mean())
print(f'  cut = 99.9th percentile over {len(cv)} control arrays = {cut:.4f}')
print(f'  control ratio quantiles 50/95/99/99.9: '
      f'{[round(float(np.percentile(cv, q)), 4) for q in (50, 95, 99, 99.9)]}')
print(f'  POC arrays above it: {int((pv > cut).sum())}/{len(pv)} = {frac:.4f}   '
      f'required 0.01 to 0.15   {"MET" if 0.01 <= frac <= 0.15 else "MISSED"}  '
      f'(Levy: 114/2389 = 0.048 triploidy)')
report.update(bar4_cut=cut, bar4_fraction=frac, bar4=bool(0.01 <= frac <= 0.15))

print('=' * 78)
verdict = all(report[k] for k in ('bar1', 'bar2', 'bar3', 'bar4'))
print(f'VERDICT for {method}: ' + ('ALL FOUR BARS MET' if verdict else 'MISSED at least one bar') +
      '  ' + str({k: report[k] for k in ('bar1', 'bar2', 'bar3', 'bar4')}))
with open(os.path.join(outdir, f'bars.{method}.json'), 'w') as fh:
    json.dump(report, fh, indent=1, default=float)
df.to_csv(os.path.join(outdir, f'scored.{method}.tsv'), sep='\t', index=False)
