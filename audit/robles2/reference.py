"""Write the cohort's per-probe reference as the table probeRef.ts reads.

The object at /srv/om/swarm/hmm/probe_ref.npz is reused rather than rebuilt: it is the cohort
median log2R at every probe with each array centred on its own autosomal median first, chrX taken
over arrays carrying no Y, which have two copies of X, and chrY over Y-bearing arrays, which carry
one. The chrY lift onto the two-copy level is applied at the point of use, by probeRef.applyAll,
not here, so the table says exactly what was measured.

A cohort median over 825,656 probes needs array-at-a-time memory this harness does not have in the
container, which is why the build stays here and the product only applies the result. Nothing in it
uses truth of any kind.

Run: /srv/om/venv-plot/bin/python -I audit/robles2/reference.py > reference.tsv
"""
import sys

import numpy as np

NPZ = "/srv/om/swarm/hmm/probe_ref.npz"
# The cache the reference was built from numbers chromosomes from zero: 0 to 21 are the autosomes,
# 22 is chrX and 23 is chrY.
NAME = {i: str(i + 1) for i in range(22)}
NAME[22] = "X"
NAME[23] = "Y"

d = np.load(NPZ)
chrom, pos, med = d["chrom"], d["pos"], d["med"]
sys.stderr.write("reference from %d arrays (%d Y bearing), %d probes\n"
                 % (int(d["n_arrays"]), int(d["n_ybear"]), len(pos)))
sys.stderr.write("probe bias: sd %.3f, |bias| > 0.3 on %.1f%% of autosomal probes\n"
                 % (float(np.std(med[chrom < 22])),
                    100 * float(np.mean(np.abs(med[chrom < 22]) > 0.3))))
w = sys.stdout.write
w("chrom\tpos\tmed\n")
for c, p, m in zip(chrom.tolist(), pos.tolist(), med.tolist()):
    n = NAME.get(c)
    if n is None:
        continue
    w("%s\t%d\t%.5f\n" % (n, p, m))
