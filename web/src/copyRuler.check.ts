// The absolute three-level ruler. Run: node --experimental-strip-types src/copyRuler.check.ts
//
// WHAT IT GUARDS. Three things that have each already been got wrong once on this material: a
// no-DNA floor taken from chrY, which sits a full copy too high for autosomal work; a whole-copy
// lattice, which has nowhere to put the 69.4% of events that are under three quarters of a copy;
// and a copy number printed without its interval, where the span's own precision was quoted as the
// ruler's accuracy and the integer read as measured.
import assert from 'node:assert/strict'
import {
  ANCHOR_COPIES, DIRECTION_Z, LEVEL_ONE, LEVEL_TWO, LEVEL_ZERO, STEP_FRACTION, X_DOSAGE_DROP,
  calibrate, copiesOf, copyText, readCopies,
} from './copyRuler.ts'

/** A flat array of markers at a known level, as the two-copy anchor material. */
const at = (level: number, n = 4000) => Array.from({ length: n }, (_, i) => level + (i % 7 - 3) * 0.001)

// ---------------------------------------------------------------- the floor is autosomal, not chrY
{
  // chrY in a cell with no Y reads about -0.87; a real autosomal near-nullisomy reads -1.82. A floor
  // set at the first calls a one-copy loss a nullisomy and a nullisomy nothing at all.
  assert.ok(LEVEL_ZERO < -1.5, `the zero level is the autosomal one, got ${LEVEL_ZERO}`)
  assert.ok(LEVEL_ZERO < 2 * LEVEL_ONE, 'and it is further than twice the one-copy step')
  assert.equal(LEVEL_TWO, 0, 'two copies is the point every level is measured against')
}

// ---------------------------------------------------------------- the three levels read back
{
  const r = calibrate({ diploidLrr: at(0.02) })!
  assert.ok(Math.abs(r.two - 0.02) < 0.002, 'the anchor is the array\'s own level')
  assert.equal(r.stepSource, 'pooled measurement', 'with no chrX the step is the pooled one')
  assert.ok(Math.abs(copiesOf(r.two, r) - 2) < 1e-9, 'the anchor reads two copies')
  assert.ok(Math.abs(copiesOf(r.two + LEVEL_ONE, r) - 1) < 1e-9, 'one copy reads one')
  assert.ok(Math.abs(copiesOf(r.two + LEVEL_ZERO, r)) < 1e-9, 'the autosomal floor reads zero')
  assert.ok(copiesOf(r.two - LEVEL_ONE, r) > 2.9, 'above the anchor the step extrapolates')
}

// ---------------------------------------------------------------- one copy is not the midpoint
{
  const r = calibrate({ diploidLrr: at(0) })!
  const mid = copiesOf(LEVEL_ZERO / 2, r)
  // A LATTICE THAT PUTS ONE COPY AT THE MIDPOINT READS THIS LEVEL AS ONE COPY. The measured levels
  // put it well below one, so the midpoint rule biases upward, and here by a third of a copy rather
  // than the 14% the sex chromosomes showed, because the autosomal span is wider than theirs.
  assert.ok(mid < 0.8, `the midpoint between two copies and none reads ${mid.toFixed(2)}, not one`)
  assert.ok(1 - mid > 0.3, 'and a midpoint rule is wrong by a third of a copy there')
  // Measured, the span over the step is at least 2.28 on the sex chromosomes where it was first
  // taken; on autosomes it is 4.7, so the 2.28 is a lower bound and this is the stronger case.
  const ratio = (LEVEL_TWO - LEVEL_ZERO) / (LEVEL_TWO - LEVEL_ONE)
  assert.ok(ratio > 2.28, `the span over the step reads ${ratio.toFixed(2)}, past the lower bound`)
}

// ---------------------------------------------------------------- fractional levels, not a lattice
{
  const r = calibrate({ diploidLrr: at(0) })!
  // 69.4% of all 428 events sit below three quarters of a copy, and 8 of the hand caller's 10
  // "copy-neutral" calls are a fraction of a copy with a real intensity step. A reading has to be
  // able to land between the levels or those events stay on the reference and report nothing.
  const half = copiesOf(LEVEL_ONE / 2, r)
  assert.ok(half > 1.4 && half < 1.6, `half a copy down reads ${half.toFixed(2)}`)
  assert.ok(!Number.isInteger(half), 'the reading is a real number, not a lattice state')
}

// ---------------------------------------------------------------- copies never print without an interval
{
  const r = calibrate({ diploidLrr: at(0) })!
  // The published row: 0.88 copies on a span whose own precision is 0.11 copies carries +/-0.30 in
  // total and z -3.73, because the step term, 24% of the distance from two copies, dominates.
  const level = r.two + LEVEL_ONE + (0.88 - 1) * (LEVEL_ONE - LEVEL_ZERO)
  const c = readCopies(level, 0.11 * (LEVEL_TWO - LEVEL_ONE), r)!
  assert.ok(Math.abs(c.copies - 0.88) < 0.05, `copies read ${c.copies.toFixed(2)}`)
  assert.ok(Math.abs(c.interval - 0.30) < 0.03, `the interval reads ${c.interval.toFixed(2)}`)
  assert.ok(Math.abs(c.z + 3.73) < 0.25, `z reads ${c.z.toFixed(2)}`)
  assert.ok(c.interval > c.terms.span, 'the interval is wider than the span\'s own precision alone')
  assert.ok(c.terms.step > c.terms.span, 'and far from two copies the step term dominates')
  assert.equal(c.says, 'loss')
  assert.ok(/\+\/-/.test(copyText(c, r)) && /copies/.test(copyText(c, r)))
  assert.ok(ANCHOR_COPIES > 0 && STEP_FRACTION > 0, 'both ruler terms are in the interval')

  // Direction is safe and the integer is not: a reading past three copies says so.
  const high = readCopies(-2 * LEVEL_ONE, 0.03, r)!
  assert.equal(high.says, 'gain')
  assert.ok(high.note && /extrapolated/.test(high.note), 'above three copies the note is printed')

  // And a reading too near two copies names no direction, rather than the direction its point
  // value happens to carry: without that gate any reading under 2.000 would score as a loss.
  const flat = readCopies(-0.01, 0.3, r)!
  assert.equal(flat.says, 'no change')
  assert.ok(Math.abs(flat.z) < DIRECTION_Z)
  assert.ok(/name a direction/.test(copyText(flat, r)))
}

// ---------------------------------------------------------------- the sex-matched chrX profile
{
  // One cohort normalizes chrX against a sex-matched reference: a male cell's chrX reads -0.009
  // there against -0.39 elsewhere, with a one-copy step of -0.090, while its chrY is normal. Any
  // method reading a dosage level off chrX is wrong on that cohort and right on the other three,
  // and no array carries a label saying which it is, so it is measured from the array.
  const normal = calibrate({ diploidLrr: at(0), xLrr: at(-0.40, 500), hasY: true })!
  assert.equal(normal.stepSource, 'array chrX', 'a chrX that drops anchors one copy')
  assert.ok(normal.xUsable && !normal.notes.length)
  assert.ok(Math.abs(normal.step - 0.40) < 0.01)

  const matched = calibrate({ diploidLrr: at(0), xLrr: at(-0.009, 500), hasY: true })!
  assert.equal(matched.xUsable, false, 'a chrX that does not drop cannot carry a level')
  assert.equal(matched.stepSource, 'pooled measurement', 'and the step falls back to the pooled one')
  assert.ok(matched.notes.some((n) => /sex-matched/.test(n)), 'with the reason said in full')
  assert.ok(X_DOSAGE_DROP > 0.009 && X_DOSAGE_DROP < 0.385,
    'the bar sits between the two pipelines and clear of both')

  // A no-Y cell has no internal one-copy level at all, so it reads on the pooled step and says so.
  const female = calibrate({ diploidLrr: at(0), xLrr: at(0.0, 500), hasY: false })!
  assert.equal(female.stepSource, 'pooled measurement')
  assert.ok(female.xUsable, 'and its chrX is not condemned: it was never asked to anchor one copy')

  assert.equal(calibrate({ diploidLrr: [] }), null, 'no anchor material, no ruler')
}

console.log('copyRuler.check: ok')
