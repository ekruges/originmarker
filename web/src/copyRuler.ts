/**
 * The absolute three-level ruler: how many copies a span reads, and how wide that reading is.
 *
 * WHY A THIRD READING AT ALL. The two contrast readings of cutLadder.ts each have a structural
 * blind spot and both share one: a cell that has lost nearly all of a chromosome has no intact
 * remainder to compare the loss against, so the within-chromosome contrast cancels it, and if the
 * cell carries several such events the cell-level contrast saturates too. Measured on one row at
 * HBB: the relative shift runs +0.54 at 2 Mb down to -0.13 at the whole chromosome, which reads as
 * nothing, while the absolute reading is -0.05 to -0.44 copies on EVERY span and reaches z = -10.
 *
 * AND IT IS WHAT DECIDES DIRECTION. Of the hand calls where the relative shift and the absolute
 * reading name opposite directions, the absolute reading matched the hand caller 8 of 8 in one run
 * and 5 of 5 in a second, and the relative shift 0 of 8 and 0 of 5. A relative shift says a span
 * differs from its surroundings; only a level says which way.
 *
 * FRACTIONAL LEVELS, NOT A WHOLE-COPY LATTICE. 297 of 428 events, 69.4%, sit below three quarters
 * of a copy, and 8 of 10 of the hand caller's "copy-neutral" calls are a fraction of a copy with a
 * real intensity step. A lattice fixed at whole copies has nowhere to put a half-copy change, so it
 * stays on the reference and reports nothing. This returns a real number.
 *
 * THE THREE LEVELS ARE MEASURED AND THEY ARE NOT EVENLY SPACED. Two copies at 0.000, one copy at
 * -0.39, and a real autosomal near-nullisomy at -1.82. One copy is NOT the midpoint: the span over
 * the step is at least 2.28 on the sex chromosomes, where it was first measured against a chrY zero
 * anchor, and on autosomes it is 4.7, so the 2.28 is a lower bound and a midpoint rule biases a
 * reading by about 14% of a copy. Interpolation here is piecewise through the three levels.
 *
 * NO FLOOR IS TAKEN FROM chrY FOR AUTOSOMAL WORK. chrY in a cell with no Y reads -0.87, where a
 * real autosomal near-nullisomy reads -1.82: that is a full copy too high, and a floor set there
 * calls a one-copy loss a nullisomy and a nullisomy nothing at all. The two disagree for a reason
 * that is a probe-set question, chrY's X homology, and not an array one.
 *
 * PRINT COPIES ONLY WITH THEIR INTERVAL. The sliding null is the SPAN's precision, not the RULER's
 * accuracy: it never tests where two copies sits. So the interval adds the anchor term, about 0.08
 * copies, and the step term, about 24% of the distance from two copies, in quadrature. The step term
 * dominates far from two, which is why a reading of 3.41 carries +/-0.35 copies. Direction is safe;
 * the integer is not.
 *
 * Self-check: node --experimental-strip-types src/copyRuler.check.ts
 */
import { median } from './intensityNull.ts'
import { CHIP, onChip } from './platform.ts'

/**
 * The measured levels, in log2R against the array's own two-copy anchor.
 *
 * Each is a pooled measurement over four cohorts, reproduced in two independent harnesses, so each
 * lives in the chip's profile and this module only names it. ZERO is the AUTOSOMAL figure, from 50
 * real near-nullisomies over 31 cells; the sex-chromosome figure of about -0.88 is a different
 * quantity and is not usable here.
 */
export const LEVEL_TWO = 0
export let LEVEL_ONE = CHIP.LEVEL_ONE
export let LEVEL_ZERO = CHIP.LEVEL_ZERO

/**
 * The one-copy step a cell's own chrX gives, where the array can give one: the median of Y-bearing
 * cells' chrX less the median of no-Y cells' chrX, on the same probes, so probe affinity cancels.
 * Measured -0.467 to -0.493 across three cohorts. Used only to note how far an array's own anchor
 * sits from the pooled estimate, never in place of it.
 */
export let STEP_SAME_PROBE = CHIP.STEP_SAME_PROBE

/** The two-copy anchor's own width, in copies, over 249 arrays. */
export let ANCHOR_COPIES = CHIP.COPY_ANCHOR_WIDTH

/** The step's own width, as a share of the distance from two copies. */
export let STEP_FRACTION = CHIP.COPY_STEP_WIDTH

/** Smallest |z| at which a copy reading is allowed to name a direction. Below it the reading is
 *  reported as no change rather than as the direction its point value happens to carry: without
 *  this any reading under 2.000 copies would score as a loss. One-sided 5% under a normal, which
 *  is a property of the ranking and not of any chip. */
export const DIRECTION_Z = 1.645

/**
 * How far below the autosomal median a Y-bearing cell's chrX has to sit before the array's chrX can
 * carry a dosage level at all.
 *
 * THE PLATFORM PROFILE, READ FROM THE DATA AND NOT FROM A COHORT NAME. One of the four cohorts here
 * normalizes chrX against a sex-matched reference: a male cell's chrX reads -0.009 against -0.39
 * elsewhere, with a one-copy step of -0.090 against -0.467, while its chrY behaves normally. Any
 * method reading a dosage level off chrX is wrong on that cohort and right on the other three, and
 * no array carries a label saying which it is. So it is measured: a Y-bearing cell whose chrX does
 * not drop has a sex-matched chrX, and chrX is then excluded from every level reading on that array.
 *
 * The bar sits at half the pooled step, between what a sex-matched pipeline gives and what the
 * others do, and well outside either's spread.
 */
export let X_DOSAGE_DROP = CHIP.X_DOSAGE_DROP

/** The fewest non-PAR chrX markers an array's own one-copy anchor is taken from. */
export const X_MIN_MARKERS = 200

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  LEVEL_ONE = p.LEVEL_ONE
  LEVEL_ZERO = p.LEVEL_ZERO
  STEP_SAME_PROBE = p.STEP_SAME_PROBE
  ANCHOR_COPIES = p.COPY_ANCHOR_WIDTH
  STEP_FRACTION = p.COPY_STEP_WIDTH
  X_DOSAGE_DROP = p.X_DOSAGE_DROP
})

/** A per-array calibration of the ruler. Nothing here is fitted to a label. */
export interface Ruler {
  /** Where two copies sits on this array, in its own log2R units. */
  two: number
  /** The 2 -> 1 step on this array, positive. */
  step: number
  /** Where the step came from. */
  stepSource: 'array chrX' | 'pooled measurement'
  /** Whether this array's chrX can carry a dosage level at all. */
  xUsable: boolean
  /** Said beside any reading, verbatim, where chrX is not usable. */
  notes: readonly string[]
}

/**
 * Calibrate the ruler on one array.
 *
 * `diploidLrr` are the array's own markers on autosomes the B allele calls diploid, which is the
 * only two-copy anchor that does not assume the answer: copy state is chosen by the allele channel
 * and never by intensity, because a one-copy chromosome cannot be heterozygous. `xLrr` is non-PAR
 * chrX and `hasY` the array's own sex call.
 */
export function calibrate(input: {
  diploidLrr: readonly number[]
  xLrr?: readonly number[]
  hasY?: boolean
}): Ruler | null {
  const two = median(input.diploidLrr)
  if (!Number.isFinite(two)) return null
  const notes: string[] = []
  let step = LEVEL_TWO - LEVEL_ONE
  let stepSource: Ruler['stepSource'] = 'pooled measurement'
  let xUsable = true
  if (input.hasY && input.xLrr && input.xLrr.length >= X_MIN_MARKERS) {
    const x = median(input.xLrr)
    const drop = two - x
    if (drop >= X_DOSAGE_DROP) {
      step = drop
      stepSource = 'array chrX'
      // A cross-check, not a gate: the same-probe estimate cancels probe affinity and is the
      // cleanest estimate of pure dosage on hand, so a long way from it is worth saying.
      if (Math.abs(drop - STEP_SAME_PROBE) > STEP_FRACTION * STEP_SAME_PROBE) {
        notes.push(`This array's own one-copy step is ${drop.toFixed(3)} log2 against a pooled `
          + `same-probe estimate of ${STEP_SAME_PROBE.toFixed(3)}, further apart than the step's `
          + 'own measured width. The reading uses this array\'s own step and the gap is reported.')
      }
    } else {
      xUsable = false
      notes.push('This array carries a Y and its chrX does not drop below its autosomal level '
        + `(${drop.toFixed(3)} log2 against the ${X_DOSAGE_DROP.toFixed(3)} a single copy shows). `
        + 'Its pipeline normalizes chrX against a sex-matched reference, so no dosage level can be '
        + 'read off chrX on this array, and the one-copy step comes from the pooled measurement '
        + 'instead of from this array.')
    }
  }
  return { two, step, stepSource, xUsable, notes }
}

/**
 * Copies a log2R level reads, interpolated piecewise through the three measured levels.
 *
 * Below one copy the slope is the 1 -> 0 interval, which is about 3.7 times the 2 -> 1 step on
 * autosomes; above two copies it is the 2 -> 1 step extrapolated, which is an extrapolation and is
 * reported as one by `copyNote`.
 */
export function copiesOf(level: number, r: Ruler): number {
  const d = level - r.two
  if (!Number.isFinite(d)) return NaN
  if (d >= 0) return 2 + d / r.step
  const oneAt = -r.step
  if (d >= oneAt) return 2 + d / r.step
  // Between one copy and none the measured levels are -0.39 and -1.82, so the lower interval is
  // (LEVEL_ONE - LEVEL_ZERO) wide for one copy, scaled to this array's own step.
  const lower = (LEVEL_ONE - LEVEL_ZERO) * (r.step / (LEVEL_TWO - LEVEL_ONE))
  return 1 + (d - oneAt) / lower
}

/** Said beside a copy reading that rests on an extrapolation rather than on a measured level. */
export const copyNote = (copies: number): string | null => (
  copies > 3
    ? 'Above three copies the level is the 2 -> 1 step extrapolated: no three-copy or four-copy '
      + 'anchor was measured on this material, so the direction is read and the integer is not.'
    : null)

export interface CopyReading {
  copies: number
  /** Half-width of the interval, in copies: the span's own precision, the anchor and the step. */
  interval: number
  z: number
  says: 'loss' | 'gain' | 'no change'
  /** Each term of the interval, so a reader can see which one dominates. */
  terms: { span: number; anchor: number; step: number }
  note: string | null
}

/**
 * A span's level read in copies, with the interval the reading actually carries.
 *
 * `spanScale` is the span's own precision in log2 units, whichever standardiser cutLadder used for
 * it. It is converted to copies and added in quadrature to the anchor and step terms. Quoting the
 * span's precision alone would state the ruler's accuracy as the span's, which it is not.
 */
export function readCopies(level: number, spanScale: number, r: Ruler): CopyReading | null {
  const copies = copiesOf(level, r)
  if (!Number.isFinite(copies)) return null
  const span = Number.isFinite(spanScale) && spanScale > 0 ? spanScale / r.step : NaN
  if (!Number.isFinite(span)) return null
  const step = STEP_FRACTION * Math.abs(copies - 2)
  const interval = Math.sqrt(span * span + ANCHOR_COPIES * ANCHOR_COPIES + step * step)
  const z = interval > 0 ? (copies - 2) / interval : NaN
  return {
    copies,
    interval,
    z,
    says: Math.abs(z) < DIRECTION_Z ? 'no change' : z < 0 ? 'loss' : 'gain',
    terms: { span, anchor: ANCHOR_COPIES, step },
    note: copyNote(copies),
  }
}

/** One sentence. The interval is never dropped and the direction is never inferred from the point
 *  value alone. */
export function copyText(c: CopyReading, r: Ruler): string {
  const base = `${c.copies.toFixed(2)} +/- ${c.interval.toFixed(2)} copies `
    + `(z ${c.z.toFixed(2)}, the step from ${r.stepSource})`
  if (c.says === 'no change') {
    return `${base}: not far enough from two copies to name a direction.`
  }
  return `${base}: a ${c.says}.${c.note ? ` ${c.note}` : ''}`
}
