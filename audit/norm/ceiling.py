"""Measure the size of the ceiling NORM-XY-rule.md states for its two fixed Lloyd iterations.

Args: <outdir> <platform>

The rule fixes two iterations and states, in advance, that a marker whose clusters are displaced
too far for two steps to reach gets wrong centres. This measures how many markers that is, by
deriving the same centres from the same saved statistic with the iteration run to convergence and
counting where the two disagree. It changes no result: it reports the size of a limit the rule
named before the pass ran.
"""
import sys, os, json
import numpy as np

outdir, platform = sys.argv[1], sys.argv[2]
a = np.load(os.path.join(outdir, f'{platform}.lloyd2.centres.npz'))
b = np.load(os.path.join(outdir, f'{platform}.lloyd-conv.centres.npz'))
ok2, okc = a['baf_ok'], b['baf_ok']
c2, cc = a['centres'], b['centres']
shift = np.abs(c2 - cc).max(axis=1)
both = ok2 & okc
out = {
    'platform': platform,
    'markers': int(len(ok2)),
    'baf_resolved_two_iterations': int(ok2.sum()),
    'baf_resolved_converged': int(okc.sum()),
    'resolved_by_both': int(both.sum()),
    'resolved_only_by_two': int((ok2 & ~okc).sum()),
    'resolved_only_by_converged': int((okc & ~ok2).sum()),
    # a centre moved by more than the 0.02 bin width is a centre the two iterations did not find
    'of_those_both_resolved_centre_moved_over_0.02': int((shift[both] > 0.02).sum()),
    'over_0.05': int((shift[both] > 0.05).sum()),
    'over_0.10': int((shift[both] > 0.10).sum()),
    'fraction_of_resolved_moved_over_0.02': float((shift[both] > 0.02).mean()),
    'ab_centre_quantiles_two': [round(float(np.percentile(c2[ok2, 1], q)), 4) for q in (5, 50, 95, 99)],
    'ab_centre_quantiles_converged': [round(float(np.percentile(cc[okc, 1], q)), 4) for q in (5, 50, 95, 99)],
    'converged_ab_above_0.667': int((cc[okc, 1] > 2 / 3).sum()),
    'converged_ab_above_0.667_fraction': float((cc[okc, 1] > 2 / 3).mean()),
}
print(json.dumps(out, indent=1))
with open(os.path.join(outdir, f'{platform}.ceiling.json'), 'w') as fh:
    json.dump(out, fh, indent=1)
