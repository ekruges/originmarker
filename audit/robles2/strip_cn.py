"""Blank the oracle column of an array, reading stdin and writing stdout.

`copy_number` is an ORACLE on this material: it reads 0 on 98.4 to 99.6% of the markers inside a
real near-nullisomy against 1.4 to 2.1% of normal ones, so a detector that reads it is reading the
answer. The detector must never read it, and the way that is proved is behavioural, not by reading
the source: score an array, score it again with this column replaced by a constant, and require the
two outputs to be identical. See oracle.sh.

Named columns, not a fixed position: a chip whose table puts copy_number elsewhere must still have
it blanked, and a chip that does not carry it at all must pass through unchanged.

Run: <array> | python3 -I strip_cn.py > stripped
"""
import sys

ORACLE = ("copy_number", "copynumber", "cn", "cn_state", "copynum")
BLANK = "1.0"

head = sys.stdin.readline()
if not head:
    sys.exit("empty input")
cols = head.rstrip("\n").split("\t")
at = [i for i, c in enumerate(cols) if c.strip().lower() in ORACLE]
sys.stderr.write("oracle columns blanked: %s\n" % (", ".join(cols[i] for i in at) or "none"))
w = sys.stdout.write
w(head)
if not at:
    for line in sys.stdin:
        w(line)
    sys.exit(0)
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    for i in at:
        if i < len(f):
            f[i] = BLANK
    w("\t".join(f) + "\n")
