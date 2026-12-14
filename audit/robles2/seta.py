"""Work list for the constructed positives of truth set-a: 202 events with a known extent.

Each event is read at BOTH its edges, because each edge is a cut: the detector is asked the same
question there as at one of the hand caller's sites. The label carries the size band and the copy
state so recall can be cut by event class, which is what the rule's figures were measured on.
"""
import glob
import json
import os

out = []
for t in sorted(glob.glob("/srv/om/swarm/truth/set-a/*.truth.json")):
    d = json.load(open(t))
    tr = d["truth"]
    base = os.path.basename(t)[: -len(".truth.json")]
    probes = t[: -len(".truth.json")] + ".probes.gz"
    if not os.path.exists(probes):
        continue
    band = str(d["requested_size"])
    lab = "cn%d-%s" % (tr["copies"], band)
    co = ["%d:%d:%s-start" % (tr["chrom"], tr["start"], lab),
          "%d:%d:%s-end" % (tr["chrom"], tr["end"], lab)]
    out.append("%s\t%s\t%s" % (base, probes, ",".join(co)))
open("/srv/om/robles2/seta.tsv", "w").write("\n".join(out) + "\n")
print("seta.tsv: %d constructed events, %d coordinates" % (len(out), 2 * len(out)))
