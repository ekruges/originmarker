"""Self-check of the scorecard table and its comparison, on a made-up scorecard.

Run: python3 -I audit/validate/scorecard_table.check.py
"""
import contextlib
import glob
import io
import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scorecard_table as t  # noqa: E402

CARD = {
    'invariance': {'cells': 10, 'flip_cells_differing': 0, 'shuffle_cells_differing': 1,
                   'half_contradictions': 0, 'half_new_claims': 2, 'half_stage_moves': 1},
    'census': {'census-two.lostParent': {'confirmed': 3, 'contradicted': 1},
               'census-two.claims_on_published_normal': 4,
               'parity.census-recon.copy_rows': '7/8'},
    'constructed': {'one.constructed': 20, 'one.named': 5, 'one.right': 4, 'one.wrong': 1,
                    'both_named': 4, 'both_named_same_parent': 3},
}

rows = {r[0]: r for r in t.rows(CARD)}
assert len(rows) == 16, len(rows)
assert rows['invariance.shuffle_cells_differing'][2:] == ['1', '10', '0.100']
assert rows['invariance.half_new_claims'][2:] == ['2', '', '']
assert rows['census.census-two.lostParent.confirmed'][2:] == ['3', '4', '0.750']
assert rows['census.parity.census-recon.copy_rows'][2:] == ['7', '8', '0.875']
assert rows['constructed.one.named'][2:] == ['5', '20', '0.250']
assert rows['constructed.one.right'][2:] == ['4', '5', '0.800']
assert rows['constructed.both_named_same_parent'][2:] == ['3', '4', '0.750']
assert all(r[1] for r in rows.values())

# A line the table does not know is refused, not printed without words.
try:
    t.rows({'invariance': {'cells': 1, 'something_new': 2}})
    raise AssertionError('an unknown line was accepted')
except ValueError as e:
    assert 'invariance.something_new' in str(e)

# Every committed scorecard can be written as a table.
here = os.path.dirname(os.path.abspath(__file__))
for f in sorted(glob.glob(os.path.join(here, 'scorecards', '*.json'))):
    t.rows(json.load(open(f)))

with tempfile.TemporaryDirectory() as d:
    a, b = os.path.join(d, 'a.json'), os.path.join(d, 'b.json')
    json.dump(CARD, open(a, 'w'))
    json.dump(CARD, open(b, 'w'))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        assert t.compare(a, b) == 0
    assert out.getvalue().startswith('IDENTICAL') and '16 of 16' in out.getvalue()
    moved = json.loads(json.dumps(CARD))
    moved['constructed']['one.wrong'] = 0
    del moved['census']['census-two.claims_on_published_normal']
    json.dump(moved, open(b, 'w'))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        assert t.compare(a, b) == 1
    v = out.getvalue()
    assert v.startswith('DIFFERS') and '2 of 16' in v, v
    assert 'constructed.one.wrong 0 committed, 1 here' in v, v
    assert 'census.census-two.claims_on_published_normal absent committed, 4 here' in v, v

    t.table(a, os.path.join(d, 's'), '9.9.9')
    tsv = open(os.path.join(d, 's.tsv')).read().splitlines()
    md = open(os.path.join(d, 's.md')).read()
    assert tsv[0] == 'line\twhat it measures\tfound\tof\tshare' and len(tsv) == 17
    assert md.startswith('# Validation scorecard 9.9.9') and md.count("\n| ") == 17

print('scorecard table: ok')
