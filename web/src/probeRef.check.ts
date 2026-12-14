// The per-probe reference. Run: node --experimental-strip-types src/probeRef.check.ts
//
// WHAT IT GUARDS. A reference built on a grid the arrays do not share does nothing at all and
// nothing says so, which is the one failure mode that would silently give back the 23 points of
// recall the reference buys. So a marker the reference does not carry is counted rather than
// assumed, and the count is reported beside the reading.
import assert from 'node:assert/strict'
import { LEVEL_ONE, LEVEL_TWO } from './copyRuler.ts'
import {
  applyAll, applyReference, chrYLift, formatReference, parseReference, sharedLoss,
} from './probeRef.ts'
import type { CnMarker } from './cutLadder.ts'

const m = (chrom: string, pos: number, log2R: number | null, baf: number | null = 0.5): CnMarker =>
  ({ chrom, pos, called: true, log2R, baf })

// ---------------------------------------------------------------- the table round trips
{
  const text = ['chrom\tpos\tmed', '1\t100\t0.25000', '1\t300\t-0.10000', 'X\t500\t0.05000'].join('\n')
  const ref = parseReference(text)
  assert.deepEqual([...ref.keys()], ['1', 'X'])
  assert.deepEqual([...ref.get('1')!.pos], [100, 300])
  assert.ok(Math.abs(ref.get('1')!.med[0] - 0.25) < 1e-6)
  assert.equal(formatReference(ref).split('\n').length, 4, 'header and three rows')
  // Out of order, duplicated, prefixed and junk lines are all handled rather than trusted.
  const messy = parseReference(['chrom\tpos\tmed', 'chr2\t300\t0.1', 'chr2\t100\t0.2',
    'chr2\t100\t0.9', '# a comment', 'rubbish', '2\tNaN\t0.1'].join('\n'))
  assert.deepEqual([...messy.get('2')!.pos], [100, 300])
  assert.ok(Math.abs(messy.get('2')!.med[0] - 0.2) < 1e-6, 'a duplicate position keeps the first')
}

// ---------------------------------------------------------------- the reference is subtracted by position
{
  const ref = parseReference(['1\t100\t0.30', '1\t200\t-0.20', '1\t300\t0.00'].join('\n'))
  const r = applyReference([m('1', 200, 0.5), m('1', 100, 0.5), m('1', 999, 0.5)], ref, '1')
  assert.deepEqual(r.markers.map((x) => x.pos), [100, 200, 999], 'position order')
  assert.ok(Math.abs(r.markers[0].log2R! - 0.20) < 1e-6, 'a positive bias is removed')
  assert.ok(Math.abs(r.markers[1].log2R! - 0.70) < 1e-6, 'a negative one too')
  assert.equal(r.markers[2].log2R, 0.5, 'a marker the reference does not carry keeps its reading')
  assert.equal(r.unreferenced, 1, 'and it is counted, so a wrong grid cannot pass as a right one')

  // A reference for another chip's grid does nothing, and says so in the count rather than quietly.
  const wrong = applyReference([m('1', 7, 0.5), m('1', 8, 0.5)], ref, '1')
  assert.equal(wrong.unreferenced, 2)
  const all = applyAll(new Map([['1', [m('1', 100, 0.1)]], ['9', [m('9', 1, 0.1)]]]), ref)
  assert.equal(all.unreferenced, 1, 'a chromosome the reference has none of is all unreferenced')
  assert.equal(all.markers, 2)
  assert.equal(all.byChrom.get('9')!.length, 1, 'and its markers are still carried through')
}

// ---------------------------------------------------------------- chrY is lifted onto two copies
{
  // No two-copy chrY material exists anywhere, so the chrY reference is the median over Y-bearing
  // arrays, which carry ONE copy. Reading against it unlifted would put a normal chrY at two.
  assert.ok(Math.abs(chrYLift() - (LEVEL_TWO - LEVEL_ONE)) < 1e-9)
  const ref = parseReference(['Y\t100\t0.00'].join('\n'))
  const y = applyReference([m('Y', 100, 0)], ref, 'Y')
  assert.ok(Math.abs(y.markers[0].log2R! - chrYLift()) < 1e-9, 'a one-copy chrY lifts by one step')
}

// ---------------------------------------------------------------- did it swallow a shared real loss
{
  // The cuts here are not random coordinates: a handful are targeted in hundreds of cells, so a
  // real loss shared by many of them would sit in the cohort median and be subtracted away. This
  // is a measurement printed whatever it says, never a gate.
  const rows = ['chrom\tpos\tmed']
  for (let i = 0; i < 400; i++) rows.push(`11\t${1000 + i * 10_000}\t${i > 180 && i < 220 ? -0.5 : 0.01}`)
  const ref = parseReference(rows.join('\n'))
  const [clean, dug] = sharedLoss(ref, [{ chrom: '11', posBp: 500_000 },
    { chrom: '11', posBp: 2_000_000 }], 150_000)
  assert.ok(Math.abs(clean.reference - 0.01) < 1e-6, 'an undisturbed cut reads the cohort level')
  assert.ok(dug.reference < -0.4, 'a shared deficit shows as a deficit in the reference itself')
  assert.ok(clean.markers > 10 && dug.markers > 10, 'with the markers each rests on')
  assert.ok(Number.isNaN(sharedLoss(ref, [{ chrom: '21', posBp: 1 }])[0].reference),
    'a chromosome the reference has none of reads as not measured, not as zero')
}

console.log('probeRef.check: ok')
