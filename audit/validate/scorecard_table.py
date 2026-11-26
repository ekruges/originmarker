#!/usr/bin/env python3
"""The scorecard as a table a person can read, and the comparison with a committed scorecard.

A line is one leaf value of scorecard.json (audit/validate/scorecard.py), named by its path:
section, key and, where the value is a count per kind, the kind. Each row of the table gives the
line, what it measures in plain words, the count found, the count it is out of where the
scorecard holds one, and the share.

  python3 -I audit/validate/scorecard_table.py table <scorecard.json> <out base> [<version>]
      writes <out base>.md and <out base>.tsv
  python3 -I audit/validate/scorecard_table.py compare <scorecard.json> <committed.json>
      prints one verdict line; exits 0 when every line is equal, 1 when any differs
Stdlib only.
"""
import json
import re
import sys

ARM = {'census-two': 'both measured parents', 'census-meas1': 'the measured father alone',
       'census-recon': 'the father rebuilt from his pronuclei, alone',
       'one': 'the rebuilt father alone', 'two': 'both measured parents', 'meas1': 'the measured father alone',
       'one-run': 'the rebuilt father with the run', 'meas1-run': 'the measured father with the run'}
SET = {'constructed': 'built extra chromosomes (6 chromosomes)',
       'constructed_heldout': 'built extra chromosomes (16 held-out chromosomes)'}


def lines(card: dict) -> list[tuple[str, str, str, object]]:
    """(section, key, kind, value) for every leaf, in a fixed order."""
    out = []
    for s in sorted(card):
        for k in sorted(card[s]):
            v = card[s][k]
            if isinstance(v, dict):
                out += [(s, k, kind, v[kind]) for kind in sorted(v)]
            else:
                out.append((s, k, '', v))
    return out


def name(s: str, k: str, kind: str) -> str:
    return '.'.join(x for x in (s, k, kind) if x)


def describe(s: str, k: str, kind: str) -> str:
    """What the line measures, in plain words. None for a line this table does not know."""
    if s == 'invariance':
        return {'cells': 'cells of Table S3 scored',
                'shuffle_cells_differing': 'cells whose result changes when the rows are read in another order (must be 0)',
                'flip_cells_differing': 'cells whose result changes when alleles A and B are swapped (must be 0)',
                'half_contradictions': 'claims that turn into a different claim on every other marker (must be 0)',
                'half_new_claims': 'claims made on every other marker that the full array does not make',
                'half_stage_moves': 'cells whose stage changes on every other marker'}.get(k)
    if s == 'census':
        m = re.fullmatch(r'parity\.(census-\w+)\.(stage_zygosity|copy_rows)', k)
        if m:
            what = 'stage and zygosity' if m.group(2) == 'stage_zygosity' else 'whole and segment copy calls'
            return f'cells whose {what} with {ARM[m.group(1)]} equal those with both measured parents'
        arm, _, field = k.partition('.')
        if arm not in ARM:
            return None
        if field == 'lostParent':
            return f'lost chromosome, parent named, {ARM[arm]}: {kind} by Table S3'
        if field == 'claims_on_published_normal':
            return f'claims made on chromosomes Table S3 calls normal, {ARM[arm]}'
        if field == 'withheld_by_gate':
            return f'claims withheld by the {kind} gate, {ARM[arm]}'
        return None
    if s in SET:
        if k == 'both_named':
            return f'{SET[s]}: named with the rebuilt father and with both parents'
        if k == 'both_named_same_parent':
            return f'{SET[s]}: of those, the same parent named both ways'
        cfg, _, field = k.partition('.')
        if cfg not in ARM:
            return None
        what = {'constructed': 'built', 'named': 'gain found and its parent named',
                'right': 'the named parent is the one built', 'wrong': 'the named parent is not the one built (must be 0)',
                'intensity_gain_called': 'whole-chromosome gain read from intensity',
                'false_gain_unmodified': 'gains named on the unmodified cells (none was built)',
                'other_chromosome_gains': 'gains named on a chromosome other than the built one',
                'lost_parent_on_gain': 'a lost parent named on the built gain'}.get(field)
        return what and f'{SET[s]}, {ARM[cfg]}: {what}'
    return None


def total(card: dict, s: str, k: str, kind: str, v):
    """The count a line is out of, where the scorecard holds it; None where it does not."""
    sec = card[s]
    if s == 'invariance':
        return sec.get('cells') if k in ('shuffle_cells_differing', 'flip_cells_differing', 'half_stage_moves') else None
    if s == 'census':
        if kind:
            return sum(sec[k].values())
        return None
    if k == 'both_named':
        return sec.get('one.constructed')
    if k == 'both_named_same_parent':
        return sec.get('both_named')
    cfg, _, field = k.partition('.')
    if field in ('named', 'intensity_gain_called', 'lost_parent_on_gain'):
        return sec.get(f'{cfg}.constructed')
    if field in ('right', 'wrong'):
        return sec.get(f'{cfg}.named')
    return None


def rows(card: dict) -> list[list[str]]:
    out = []
    for s, k, kind, v in lines(card):
        d = describe(s, k, kind)
        if d is None:
            raise ValueError(f'no description for scorecard line {name(s, k, kind)}')
        if isinstance(v, str) and re.fullmatch(r'\d+/\d+', v):
            found, of = map(int, v.split('/'))
        else:
            found, of = v, total(card, s, k, kind, v)
        share = f'{found / of:.3f}' if of else ''
        out.append([name(s, k, kind), d, str(found), '' if of is None else str(of), share])
    return out


def table(card_path: str, base: str, version: str = '') -> None:
    card = json.load(open(card_path))
    rs = rows(card)
    head = ['line', 'what it measures', 'found', 'of', 'share']
    with open(base + '.tsv', 'w') as f:
        f.write('\t'.join(head) + '\n' + ''.join('\t'.join(r) + '\n' for r in rs))
    with open(base + '.md', 'w') as f:
        f.write(f'# Validation scorecard{" " + version if version else ""}\n\n'
                'Made by `scripts/scorecard.sh` on GSE148488. See `docs/scorecard.md`.\n'
                f'{len(rs)} lines. "of" is left empty where the scorecard holds no count to divide by.\n\n'
                '| ' + ' | '.join(head) + ' |\n|' + '---|' * len(head) + '\n'
                + ''.join('| ' + ' | '.join(c.replace('|', '/') for c in r) + ' |\n' for r in rs))


def compare(card_path: str, committed_path: str) -> int:
    a = {name(s, k, kind): v for s, k, kind, v in lines(json.load(open(card_path)))}
    b = {name(s, k, kind): v for s, k, kind, v in lines(json.load(open(committed_path)))}
    diff = sorted(n for n in set(a) | set(b) if a.get(n) != b.get(n))
    if not diff:
        print(f'IDENTICAL to {committed_path}: {len(a)} of {len(a)} lines equal')
        return 0
    print(f'DIFFERS from {committed_path}: {len(diff)} of {len(set(a) | set(b))} lines: '
          + '; '.join(f'{n} {b.get(n, "absent")} committed, {a.get(n, "absent")} here' for n in diff))
    return 1


def main(argv: list[str]) -> int:
    if len(argv) >= 4 and argv[1] == 'table':
        table(argv[2], argv[3], argv[4] if len(argv) > 4 else ''); return 0
    if len(argv) == 4 and argv[1] == 'compare':
        return compare(argv[2], argv[3])
    print(__doc__.strip()); return 2


if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
