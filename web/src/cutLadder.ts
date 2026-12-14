/**
 * The dosage reading at a named cut: one-sided spans outward, standardised by regime, read against
 * three references that cover each other's blind spots.
 *
 * WHAT THIS REPLACES AND WHY. The shipped segment scan nominates on a no-call excursion and a
 * low-intensity window, both centred on a region it found for itself. Measured on the hand-called
 * material that is 7 of 75 readable calls. Every element below was measured separately and the
 * figure after it is what that element bought; nothing here is fitted to a label.
 *
 *  1. ONE-SIDED SPANS OUTWARD FROM THE CUT. A symmetric window averages the lost side against the
 *     intact one, which is the original defect. The ladder runs 0.5 Mb to the whole chromosome and
 *     the most extreme rung wins, with the cost of looking at nine rungs paid by every null
 *     population: the threshold is read off the same max-over-the-ladder statistic at coordinates
 *     where nothing was cut. The window needs no alignment step because it starts AT the cut:
 *     fitting a free window to the event is worth +8.5 points at 0.5 Mb and +12.5 to +14 at 1 Mb,
 *     and anchoring one end at the cut is that same alignment by construction. A free scan with no
 *     coordinate still needs the refit; it is not in this module.
 *
 *  2. THE NULL EXCLUDES THE CANDIDATE'S OWN EXTENT. Worth +6.3 to +21.8 points. Without it a
 *     median 48 to 77% of the null's windows sit inside the event being measured, so the signal
 *     divides itself by a spread it created. Only the windows that OVERLAP the candidate are
 *     withheld; padding the exclusion by a span on each side buys nothing (4.69 against 4.64).
 *
 *  3. THE NULL SLIDES OVER THE CELL, NOT ALONG THE EVENT'S OWN ARM. Measured on 40,955 event
 *     windows against 315,545 control windows: AUC 0.478 for an arm-local null against 0.960 for
 *     the cell-wide one. The arm-local null fails because these events fill their own arm; sliding
 *     along the rest of the cell does not. The REFERENCE a span is contrasted against is a separate
 *     choice, element 6, and the two are kept orthogonal here.
 *
 *  4. THE DISPERSION FACTOR IS MEASURED ON THE WITHHELD MARKERS, and AT THE SPAN IN USE. Measured
 *     over the whole arm including the event, zero-copy scores FALL from 9.82 to 7.21 as spans
 *     grow, which is backwards. The factor is never clipped: a clip at 20.0 understates the
 *     standard error by 2.3 to 3.4 times at the spans where the design measured it at 27 to 68.
 *
 *     THIS RUN MEASURED IT HIGHER THAN THAT, and the figure is recorded rather than reconciled.
 *     Over 84 spans of one cell it runs 68.5 at 76 markers to 1675 at 23,455, a growth of 24-fold
 *     over a 309-fold span. Window-mean sd falling as n^-0.40 predicts about 3-fold, so either the
 *     dependence is stronger at the widest spans than the exponent fitted at middling ones, or the
 *     widest bins straddle real structure. The estimate there rests on as few as four bins of the
 *     span in use, which is the least it can rest on at all, so it is noisy and biased upward if
 *     anything. THE DIRECTION IS THE SAFE ONE: a larger factor is a larger divisor, so it can only
 *     withdraw a call and never manufacture one, and the measured recall at the arm and
 *     whole-chromosome rungs is 92 to 98% with it in place. Resolving it needs a bin count the
 *     widest spans of one cell cannot supply, so it stays open and named.
 *
 *     See `dispersionFactor`.
 *
 *  5. ONE STANDARDISER PER REGIME, because both are right in their own and the crossover was
 *     measured. The sliding null below about 2 Mb where the event covers under a quarter of the
 *     null's windows; the marker-count error times the dispersion factor everywhere else. The
 *     reason for the split is not calibration, which a threshold read off the negatives absorbs: a
 *     per-window sqrt(n) RE-ORDERS windows by probe density rather than by evidence, and local
 *     density runs 37 to 731 markers per Mb on this material, a twentyfold range. A control-read
 *     threshold absorbs a uniform rescale and cannot absorb a re-ordering.
 *
 *  6. THREE REFERENCES, each covering a structural blind spot the other two have, and every
 *     reading is labelled with which one found it:
 *       - `within-chromosome`, the rest of the candidate's own chromosome with the candidate
 *         excluded. Sees a segmental event; blind to a change covering the whole chromosome.
 *       - `cell-level`, the cell's own undisturbed-majority median. Sees a chromosome-scale event
 *         the first cancels; saturates on a cell carrying its own other events, where its one-copy
 *         ceiling is |z| 1.1 at every span length.
 *       - `absolute-ruler`, the per-probe reference's own zero, which is two copies by construction
 *         and moves with no feature of this cell. The only one that reads a loss over most of a
 *         chromosome in a cell whose own centre has moved with it. AVAILABLE ONLY where the
 *         per-probe reference was subtracted: on a raw array there is no absolute level to read
 *         against, and the reading is then refused by name rather than taken against something
 *         else. The copy number and the direction come from the same three levels (copyRuler.ts).
 *
 *  7. BOTH DIRECTIONS SEPARATELY, never collapsed to an absolute value. Where the within-chromosome
 *     shift and the absolute ruler disagree about direction the ruler matched the hand caller 8 of
 *     8 and 5 of 5 in two independent runs and the relative shift 0 of 8 and 0 of 5.
 *
 *  8. MARKERS, NOT MEGABASES, are what the null holds fixed. A rung is named in megabases because
 *     that is what a reader points at, but the null windows carry the candidate's own MARKER COUNT,
 *     because splitting a fixed span by marker count moves recall 12 to 24 points while splitting
 *     fixed markers by span moves it 0 to 16. Letting the span vary as the null slid is defect D1
 *     of the census and it is what made the arm and chromosome rungs unreadable there.
 *
 * NO MARKER FLOOR REFUSES A CUT NEAR AN ARM BOUNDARY. `edges/ladder.py` dropped any cut within 100
 * markers of one and that cost 7 of 52 events before any statistic ran, on a geometry where arm
 * boundaries score HIGHER than the interior. A span that cannot be built is simply absent from the
 * ladder, named in `skipped`, and the ladder reports what it has.
 *
 * WHAT IS NOT HERE, DELIBERATELY. No allele-agreement gate: it keeps 0.00 of nominations at every
 * class and every allele channel is inverted on an intensity-only nomination (AUC 0.207, 0.151 and
 * 0.487 against intensity's 0.952), so a channel that is silent at a known real loss cannot show
 * that an unknown excursion is not one. The allele channels appear here only POOLED at the small
 * end, where they hold the threshold down because they do not carry the long-wavelength
 * amplification wave, and only `shldr`, the one with standalone power.
 *
 * ONE THRESHOLD ON THE EXTREME OF THE WHOLE LADDER WILL NOT DO, and that is measured here rather
 * than argued. On 11,922 uncut coordinates of the verified-clean cells the null's own extreme
 * reaches |z| 19.1 at the 1% rate and 28.3 at 0.1%, because the widest rungs carry long-range
 * structure the dispersion factor only partly absorbs. A single threshold is therefore set by the
 * widest rungs and a small event can never clear it whatever its own reading says, which also hides
 * what the pooled allele channel is worth. So a threshold is read per BAND of span, off the same
 * verified-clean coordinates, and `CUT_LADDER_SCORE` carries the band it belongs to. The readings
 * are returned per rung for that reason: the banding belongs to whoever reads them.
 *
 * Self-check: node --experimental-strip-types src/cutLadder.check.ts
 */
import { median, mad } from './intensityNull.ts'
import { CHIP, onChip } from './platform.ts'
import { copyText, readCopies, type CopyReading, type Ruler } from './copyRuler.ts'
import { kthNumber } from './sortNumbers.ts'
import { armBoundary } from './wholeArms.ts'

/** A marker as `scoreSample.Collected.cnByChrom` holds it. */
export interface CnMarker {
  chrom: string
  pos: number
  called: boolean
  log2R: number | null
  baf: number | null
}

/** The rungs, in megabases, plus the arm and the whole chromosome, which have no megabase size. */
export const LADDER_MB: readonly number[] = [0.5, 1, 2, 5, 10, 20, 40]

/**
 * Span at or above which the marker-count error replaces the sliding null, in megabases.
 *
 * The measured crossover is 2 to 5 Mb and it is not the span alone: it is the span together with
 * the share of the null's windows the event covers. Below this span AND under COVERAGE_LOCAL the
 * sliding null wins or ties; above either, the marker-count error wins by 30 to 60 points.
 */
export let SLIDING_NULL_MAX_MB = CHIP.SLIDING_NULL_MAX_MB

/** Share of the null's own windows an event may cover before the sliding null stops being the
 *  better instrument. Measured bands: under 25% the sliding null holds, 25 to 60% it collapses to
 *  13.8% recall, 60% and over it recovers only because the rest of the chromosome carries it. */
export let COVERAGE_LOCAL = CHIP.COVERAGE_LOCAL

/** The fewest markers a span is read on at all. A median and a robust spread need some; nothing
 *  else rests on it, and no cut is dropped for being near an arm boundary. */
export const SPAN_MIN_MARKERS = 10

/** The fewest null windows a sliding-null scale is quoted from. Under this the scale is not a
 *  measurement and the reading falls to the marker-count error, which needs no window population. */
export const NULL_MIN_WINDOWS = 8

/** Null windows per reference chromosome per rung. The null holds the candidate's marker count
 *  fixed, so the step is set from this rather than the reverse: a 174-marker rung would otherwise
 *  put 460 windows on one chromosome, for a spread that is already measured at 40. */
export const NULL_WINDOWS_PER_CHROM = 40

/**
 * Share of a chromosome a window has to cover before its reference is recomputed with the window
 * taken out, rather than read off the chromosome's own median.
 *
 * ponytail: removing k of N values from a median shifts it by about k/N of the distribution, so at
 * 1% the shift is a hundredth of the spread and a thousandth of the one-copy step this is hunting.
 * The candidate's OWN reference is always computed exactly, whatever its share; this applies only
 * to the null's windows, of which there are hundreds. Lower the bar if a future chip is sparse
 * enough that a 0.5 Mb window covers a tenth of a chromosome.
 */
export const REST_EXACT_SHARE = 0.01

/** The B-allele band a locus that has lost an allele lands in. See `shoulderShare`. */
export let SHOULDER_LO = CHIP.SHOULDER_LO
export let SHOULDER_HI = CHIP.SHOULDER_HI

/** The fewest B-allele readings a shoulder share is quoted from. */
export const SHOULDER_MIN = 5

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  SLIDING_NULL_MAX_MB = p.SLIDING_NULL_MAX_MB
  COVERAGE_LOCAL = p.COVERAGE_LOCAL
  SHOULDER_LO = p.SHOULDER_LO
  SHOULDER_HI = p.SHOULDER_HI
})

/**
 * The threshold the ladder calls at, with the population it was read off and both rates, as one
 * record. The only reader of the profile field, so a printed rate cannot drift from the threshold
 * that produced the call.
 *
 * A null threshold is the honest state of a build whose threshold has not yet been read off
 * verified-clean null windows. `cutCall` then returns no call and says which number is missing,
 * rather than substituting a normal quantile: on this material the sliding null and the
 * marker-count error are differently calibrated by construction, so a quantile would call at two
 * different real rates depending on which regime the rung fell in.
 */
export const cutPoint = () => CHIP.CUT_LADDER_SCORE

/**
 * Which reference a reading was taken against. Each covers a structural blind spot the others have,
 * and every call says which one found it.
 *
 *   within-chromosome  the rest of the candidate's own chromosome. Reads a segmental event, and is
 *                      blind to one that covers the chromosome, where it has no intact reference.
 *   cell-level         the cell's own undisturbed majority. Reads a chromosome-scale event that the
 *                      first cancels, and is blind where the majority itself is not two copies.
 *   absolute-ruler     the per-probe reference's own zero, which is two copies by construction and
 *                      moves with no feature of this cell. Reads what the other two miss: a loss
 *                      over most of a chromosome in a cell whose own centre has moved with it.
 *                      Available ONLY where the per-probe reference was subtracted; without it
 *                      there is no absolute level on the array and the reading is refused by name.
 */
export type ReferenceName = 'within-chromosome' | 'cell-level' | 'absolute-ruler'
export type Standardiser = 'sliding-null' | 'marker-count'

/** One rung of the ladder, read on one side of the cut against one reference. */
export interface SpanReading {
  side: 'upstream' | 'downstream'
  /** The rung as it is named. 'arm' and 'chrom' have no megabase size. */
  rung: string
  startBp: number
  endBp: number
  markers: number
  /** Median log2R inside the span, per-probe reference already subtracted by the caller. */
  value: number
  reference: ReferenceName
  centre: number
  /** value - centre. NEGATIVE IS A LOSS. Never collapsed to an absolute value. */
  shift: number
  z: number
  standardiser: Standardiser
  /** The scale the z divides by, in log2 units, whichever standardiser produced it. */
  scale: number
  nullWindows: number
  /** The overdispersion factor at this span, where the marker-count error produced the scale. */
  dispersion: number | null
  /** Share of the null's own windows this candidate covers, before they were withheld. */
  coverage: number
  /** Which channels the z pools. One name is the intensity channel alone. */
  channels: readonly string[]
  /**
   * The ALLELE channel's own z at this span, on the intensity channel's sign convention, or null
   * where the span is too wide for it to add anything or its own null has no spread.
   *
   * Carried beside `z` and not folded into it unless `readCut` was given the channels' measured
   * null correlation. Pooling without that correlation is a guess at the divisor, and the pooled
   * number would then be a different statistic from the one the threshold was read off.
   */
  shoulder: number | null
}

/** One chromosome of one cell, in position order, with the markers carrying no reading dropped. */
export interface ChromIndex {
  chrom: string
  pos: Int32Array
  lrr: Float64Array
  /** NaN where the marker carries no B-allele reading. */
  baf: Float64Array
  /** The chromosome's own median, computed once. */
  med: number
}

/** One cell, indexed once so that every cut on it is cheap. */
export interface CellIndex {
  chroms: Map<string, ChromIndex>
  /** The cell's own undisturbed-majority median: what `scoreSample` computes as `genomeLrr`. */
  centre: number
  /** The chromosomes the centre and the sliding null are taken over. */
  reference: ReadonlySet<string>
  /**
   * The level two copies read at on an absolute scale, or null where there is none.
   *
   * Zero where the per-probe reference has been subtracted, because the reference is the cohort
   * median at each probe and the cohort is two copies there. Null otherwise: on a raw array the
   * level two copies read at is a property of the array's own amplification and cannot be had
   * without the cohort.
   */
  absoluteZero: number | null
  /** Sliding nulls already built, by SNAPPED marker count. Filled as the ladder asks for them. */
  nulls: Map<number, readonly NullWindow[]>
  /** The cell's per-marker variance from adjacent differences, computed once. See `cellSigma2`. */
  sigma2: number
  /** Dispersion factors already measured, by the chromosome withheld and the snapped bin size. */
  disp: Map<string, number | null>
}

/**
 * Index one cell. `referenceChroms` are the chromosomes sharing the array's commonest copy state,
 * which is what `scoreSample` already establishes; with fewer than eight the whole cell is used and
 * the caller is the one that says so, because an uncentred reading is not a reading of the site.
 */
export function indexCell(
  byChrom: ReadonlyMap<string, readonly CnMarker[]>,
  referenceChroms?: ReadonlySet<string>,
  referenced = false,
): CellIndex {
  const chroms = new Map<string, ChromIndex>()
  for (const [chrom, ms] of byChrom) {
    const keep = ms.filter((m) => m.log2R !== null && Number.isFinite(m.log2R))
      .sort((a, b) => a.pos - b.pos)
    if (!keep.length) continue
    const pos = new Int32Array(keep.length)
    const lrr = new Float64Array(keep.length)
    const baf = new Float64Array(keep.length)
    for (let i = 0; i < keep.length; i++) {
      pos[i] = keep[i].pos
      lrr[i] = keep[i].log2R as number
      baf[i] = keep[i].baf === null ? NaN : (keep[i].baf as number)
    }
    chroms.set(chrom, { chrom, pos, lrr, baf, med: medianOf(lrr, 0, lrr.length) })
  }
  const ref = referenceChroms && referenceChroms.size >= 8
    ? new Set([...referenceChroms].filter((c) => chroms.has(c)))
    : new Set(chroms.keys())
  const all: number[] = []
  for (const c of ref) {
    const ix = chroms.get(c)
    if (ix) for (let i = 0; i < ix.lrr.length; i++) all.push(ix.lrr[i])
  }
  return {
    chroms, centre: all.length ? median(all) : NaN, reference: ref,
    nulls: new Map(), sigma2: NaN, disp: new Map(),
    absoluteZero: referenced ? 0 : null,
  }
}

/** Median of a slice of a typed array, without copying the whole of it. */
function medianOf(xs: Float64Array, from: number, to: number): number {
  const n = to - from
  if (n < 1) return NaN
  const buf = Array.prototype.slice.call(xs.subarray(from, to)) as number[]
  const m = n >> 1
  const a = kthNumber(buf, m)
  return n % 2 ? a : (a + kthNumber(buf, m - 1)) / 2
}

/** Median of a chromosome's markers OUTSIDE a contiguous run of them. */
function restMedian(xs: Float64Array, from: number, to: number): number {
  const n = xs.length - (to - from)
  if (n < 1) return NaN
  const buf: number[] = []
  for (let i = 0; i < from; i++) buf.push(xs[i])
  for (let i = to; i < xs.length; i++) buf.push(xs[i])
  const m = n >> 1
  const a = kthNumber(buf, m)
  return n % 2 ? a : (a + kthNumber(buf, m - 1)) / 2
}

/**
 * Per-marker variance from ADJACENT-MARKER differences, which cancels any trend at the scale of a
 * real event. The MAD form rather than a mean square: one dropout pair otherwise sets the variance.
 *
 * `parts` are stretches of markers that are CONTIGUOUS ON ONE CHROMOSOME. A difference is only ever
 * taken inside a part, so joining the material a candidate leaves, which is a prefix, a suffix and
 * the cell's other chromosomes, does not manufacture a jump at each join.
 */
export function perMarkerVariance(parts: readonly Float64Array[]): number {
  const d: number[] = []
  for (const xs of parts) for (let i = 1; i < xs.length; i++) d.push(Math.abs(xs[i] - xs[i - 1]))
  if (d.length < 3) return NaN
  const s = 1.4826 * median(d)
  return (s * s) / 2
}

/**
 * How much more a bin median varies than independence predicts, at the bin size in use.
 *
 * `sigma2 / n` is what independence gives. The numerator is the variance of a bin median taken from
 * ADJACENT-BIN differences, so a trend across the region cancels and only the bin-to-bin wobble
 * survives. Both halves are measured on the markers the caller passes, which are the WITHHELD ones:
 * measured over the whole arm INCLUDING the event the factor absorbs the event, and then the score
 * of a zero-copy segment FALLS as its span grows, which is backwards.
 *
 * THE WITHHELD MATERIAL IS THE CELL'S, NOT THE ARM'S, and that is not a refinement. Four bins of
 * the span in use is the least this can be measured on, and at the arm and whole-chromosome rungs
 * one chromosome does not hold four bins of its own candidate: the candidate IS most of it. Scoped
 * to the arm the factor is simply unmeasurable at the rungs that win most of the hand calls, and
 * the reading then falls back to a sliding null that at those spans rests on a dozen windows.
 *
 * Returned unclipped. The true value on this material runs 27 to 68 between 0.5 and 40 Mb, and a
 * clip at 20.0 understates the standard error by a factor of 2.3 to 3.4.
 */
export function dispersionFactor(
  parts: readonly Float64Array[], n: number, sigma2 = perMarkerVariance(parts),
): number | null {
  if (!(n >= 2)) return null
  const d: number[] = []
  let bins = 0
  for (const xs of parts) {
    const b: number[] = []
    for (let i = 0; i + n <= xs.length; i += n) b.push(medianOf(xs, i, i + n))
    for (let i = 1; i < b.length; i++) d.push(Math.abs(b[i] - b[i - 1]))
    bins += b.length
  }
  if (bins < 4 || d.length < 3) return null
  const s = 1.4826 * median(d)
  const varBin = (s * s) / 2
  if (!(sigma2 > 0) || !(varBin > 0)) return null
  return varBin / (sigma2 / n)
}

/**
 * The step the null's marker count is rounded to, as a share.
 *
 * WHY ROUND IT AT ALL. The ladder asks for a null at the exact marker count of each candidate, and
 * a scored run asks for hundreds of cuts on one array: at the exact count every ask is a fresh walk
 * of the whole cell and nothing is ever reused. Rounded to 2% steps the same null serves every
 * candidate within 2% of it, and a run of 280 coordinates on one array went from over seven minutes
 * to seconds. A window 2% off in markers is about 1% off in standard error, and the threshold is
 * read off this same null, so a shift of that size is absorbed where a RE-ORDERING would not be.
 */
export const NULL_COUNT_STEP = 0.02

/**
 * The marker count the null is built at for a candidate of `n` markers.
 *
 * ROUNDED DOWN, never to the nearer step. A null window needs twice its own markers on a
 * chromosome to slide at all, and a dispersion factor needs four bins of its own size, so rounding
 * UP can withdraw a scale that the exact count would have had, at exactly the widest rungs that
 * win most of the hand calls. Rounded down the null is never coarser than the candidate asked for.
 */
export function snapCount(n: number): number {
  const b = Math.log1p(NULL_COUNT_STEP)
  return Math.max(SPAN_MIN_MARKERS, Math.min(n, Math.floor(Math.exp(Math.floor(Math.log(n) / b) * b))))
}

/**
 * The step the DISPERSION factor's bin size is rounded to, as a share: far coarser than the null's.
 *
 * The factor is a smooth function of span, 27 to 68 over the 80-fold range from 0.5 to 40 Mb, so at
 * 15% steps a bin within 15% of the span carries a factor a few percent off and the standard error
 * a few percent off that again, which a threshold read off the same statistic absorbs. Measured at
 * the exact count instead, a cell with hundreds of cuts measures hundreds of factors, each a walk
 * of the whole cell, and that single choice was most of a seven-minute array.
 */
export const DISP_COUNT_STEP = 0.15

/** One window of the sliding null: a fixed number of consecutive markers of one chromosome. */
export interface NullWindow {
  chrom: string
  startBp: number
  endBp: number
  /** Index of its first and one past its last marker on its own chromosome. */
  from: number
  to: number
  /** Median log2R inside it. NaN until `fillNull`: see why its value waits. */
  value: number
  /** Median of the rest of its own chromosome: the same geometry the candidate is read with. */
  rest: number
}

/**
 * Every null window of `markers` consecutive markers over the cell's reference chromosomes.
 *
 * The MARKER COUNT is held fixed as the window slides, never the megabase span. A null whose span
 * length varies measures span-length variation rather than noise, which is defect D1 of the census
 * and the reason the arm and chromosome rungs read as useless there.
 */
export function slidingNull(cell: CellIndex, markers: number): readonly NullWindow[] {
  const snapped = snapCount(markers)
  const had = cell.nulls.get(snapped)
  if (had) return had
  const out: NullWindow[] = []
  if (snapped >= SPAN_MIN_MARKERS) {
    for (const chrom of cell.reference) {
      const ix = cell.chroms.get(chrom)
      if (!ix || ix.lrr.length < snapped * 2) continue
      const step = Math.max(snapped, Math.floor(ix.lrr.length / NULL_WINDOWS_PER_CHROM))
      for (let i = 0; i + snapped <= ix.lrr.length; i += step) {
        out.push({
          chrom, startBp: ix.pos[i], endBp: ix.pos[i + snapped - 1],
          from: i, to: i + snapped, value: NaN, rest: NaN,
        })
      }
    }
  }
  cell.nulls.set(snapped, out)
  return out
}

/**
 * Fill in a null window's own level, and its chromosome's level outside it.
 *
 * WHY THIS WAITS. Where the candidate's span is 2 Mb or more the scale comes from the marker count
 * and the dispersion factor, and the null's own levels are then read for nothing: only the WIDTHS of
 * its windows are wanted, to say how much of the null the candidate covers, and a width costs two
 * array reads. Most rungs of the ladder are above 2 Mb, so most of this work is never needed.
 */
export function fillNull(cell: CellIndex, w: NullWindow): NullWindow {
  if (Number.isFinite(w.value)) return w
  const ix = cell.chroms.get(w.chrom)
  if (!ix) return w
  w.value = medianOf(ix.lrr, w.from, w.to)
  w.rest = (w.to - w.from) / ix.lrr.length > REST_EXACT_SHARE
    ? restMedian(ix.lrr, w.from, w.to) : ix.med
  return w
}

/**
 * The cell's per-marker variance, over its reference chromosomes, computed once.
 *
 * CELL-WIDE AND NOT PER CANDIDATE, deliberately. Adjacent-marker differences already cancel any
 * trend at the scale of an event, so the candidate's own extent contributes its internal noise and
 * exactly two boundary differences out of hundreds of thousands, which a median absorbs. What must
 * exclude the candidate is the BIN-level variance, where the event's displaced level is the whole
 * signal, and `dispersionAt` does exclude it.
 */
export function cellSigma2(cell: CellIndex): number {
  if (!Number.isNaN(cell.sigma2)) return cell.sigma2
  const parts: Float64Array[] = []
  for (const c of cell.reference) {
    const ix = cell.chroms.get(c)
    if (ix) parts.push(ix.lrr)
  }
  cell.sigma2 = perMarkerVariance(parts)
  return cell.sigma2
}

/**
 * The dispersion factor at a candidate's span, measured with the candidate's WHOLE CHROMOSOME
 * withheld, and cached by that chromosome and the snapped bin size.
 *
 * Withholding the whole chromosome rather than the candidate's extent is the stronger form of the
 * same rule: it cannot leak the event into the factor at any rung, and it costs one chromosome of
 * about twenty-two. It is also what makes the factor cacheable, so the hundreds of cuts of a scored
 * run measure each factor once rather than once per cut.
 */
export function dispersionAt(cell: CellIndex, chrom: string, markers: number): number | null {
  const b = Math.log1p(DISP_COUNT_STEP)
  const n = Math.max(2, Math.min(markers, Math.floor(Math.exp(Math.floor(Math.log(markers) / b) * b))))
  const key = `${chrom}:${n}`
  const had = cell.disp.get(key)
  if (had !== undefined) return had
  const parts: Float64Array[] = []
  for (const c of cell.reference) {
    if (c === chrom) continue
    const ix = cell.chroms.get(c)
    if (ix) parts.push(ix.lrr)
  }
  const f = dispersionFactor(parts, n, cellSigma2(cell))
  cell.disp.set(key, f)
  return f
}

/** Whether a null window overlaps the candidate interval. Only the overlapping ones are withheld:
 *  padding the exclusion buys nothing measurable. */
const overlaps = (w: NullWindow, chrom: string, lo: number, hi: number): boolean =>
  w.chrom === chrom && w.endBp >= lo && w.startBp <= hi

/** A candidate span, as the ladder builds one. */
export interface Candidate {
  chrom: string
  startBp: number
  endBp: number
  /** Index range of the candidate in its chromosome's own marker order. */
  from: number
  to: number
  side: 'upstream' | 'downstream'
  rung: string
}

/**
 * Score one candidate against one reference, choosing the standardiser by regime.
 *
 * The coverage figure is the share of the cell's windows at this marker count that the candidate
 * covers, which is the variable the regime turns on, so it is taken BEFORE they are withheld.
 */
export function scoreSpan(
  c: Candidate, reference: ReferenceName, cell: CellIndex,
): SpanReading | null {
  const ix = cell.chroms.get(c.chrom)
  if (!ix) return null
  const n = c.to - c.from
  if (n < SPAN_MIN_MARKERS) return null
  const value = medianOf(ix.lrr, c.from, c.to)
  if (!Number.isFinite(value)) return null
  const centre = reference === 'cell-level' ? cell.centre
    : reference === 'absolute-ruler' ? (cell.absoluteZero ?? NaN)
      : restMedian(ix.lrr, c.from, c.to)
  if (!Number.isFinite(centre)) return null
  const nulls = slidingNull(cell, n)
  let covering = 0
  for (const w of nulls) if (overlaps(w, c.chrom, c.startBp, c.endBp)) covering++
  const coverage = nulls.length ? covering / nulls.length : 1
  const spanMb = (c.endBp - c.startBp) / 1_000_000
  const local = spanMb < SLIDING_NULL_MAX_MB && coverage < COVERAGE_LOCAL
  /** The null's own shifts, read against this reference. Computed only where they are used. */
  const slideShifts = (): number[] => {
    const out: number[] = []
    for (const w of nulls) {
      if (overlaps(w, c.chrom, c.startBp, c.endBp)) continue
      fillNull(cell, w)
        const v = reference === 'cell-level' ? w.value - cell.centre
        : reference === 'absolute-ruler' ? w.value - (cell.absoluteZero ?? NaN)
          : w.value - w.rest
      if (Number.isFinite(v)) out.push(v)
    }
    return out
  }

  let scale = NaN
  let standardiser: Standardiser = 'marker-count'
  let dispersion: number | null = null
  let used = nulls.length - covering
  if (local) {
    const shifts = slideShifts()
    used = shifts.length
    const slide = shifts.length >= NULL_MIN_WINDOWS ? mad(shifts) : NaN
    if (slide > 0) { scale = slide; standardiser = 'sliding-null' }
  }
  if (!(scale > 0)) {
    const sigma2 = cellSigma2(cell)
    dispersion = dispersionAt(cell, c.chrom, n)
    if (sigma2 > 0 && dispersion !== null && dispersion > 0) {
      scale = Math.sqrt((sigma2 * dispersion) / n)
    } else {
      // No dispersion factor measurable here: the withheld material is shorter than four bins of
      // this span. The sliding null is the only scale on hand and the reading says which it used.
      const shifts = slideShifts()
      used = shifts.length
      const slide = shifts.length >= NULL_MIN_WINDOWS ? mad(shifts) : NaN
      if (slide > 0) { scale = slide; standardiser = 'sliding-null' }
    }
  }
  if (!(scale > 0)) return null
  return {
    side: c.side,
    rung: c.rung,
    startBp: c.startBp,
    endBp: c.endBp,
    markers: n,
    value,
    reference,
    centre,
    shift: value - centre,
    z: (value - centre) / scale,
    standardiser,
    scale,
    nullWindows: used,
    dispersion,
    coverage,
    channels: ['lrr'],
    shoulder: null,
  }
}

/**
 * The share of a window's markers whose B-allele reading sits on the SHOULDER of a pole.
 *
 * A locus that loses an allele lands on the shoulder, not on the pole and not in the middle band:
 * between a normal chromosome and a real one-copy one the band falls 0.100 to 0.027, the poles fall
 * 0.718 to 0.648, and the shoulders GROW 0.182 to 0.325. The band channel watches the share that is
 * leaving and the shoulder channel the share that is arriving, and the arriving share is larger.
 *
 * THIS RISES ON A LOSS, so its z carries the opposite sign to the intensity channel's and is
 * negated before pooling. `shldr` is the only allele channel with standalone power here, 10 to 48%;
 * `het` and `band` were scored alone and failed, at 0 to 1% recall, and are not in the product.
 */
export function shoulderShare(baf: Float64Array, from: number, to: number): number {
  let n = 0
  let k = 0
  for (let i = from; i < to; i++) {
    const b = baf[i]
    if (!Number.isFinite(b)) continue
    n++
    if ((b >= SHOULDER_LO && b <= SHOULDER_HI) || (b >= 1 - SHOULDER_HI && b <= 1 - SHOULDER_LO)) k++
  }
  return n >= SHOULDER_MIN ? k / n : NaN
}

/**
 * Pooled z over the channels, with the divisor from their measured null correlation.
 *
 * `sum(z) / sqrt(1' R 1)`, R measured on null windows of verified-clean cells. With two channels
 * that is `sqrt(2 + 2r)`. Pooling is worth +4 to +26 points at the small end, because the allele
 * channels do not carry the long-wavelength amplification wave and so hold the threshold down.
 *
 * THIS IS NOT A GATE. A gate that required the allele channel to agree kept 0.00 of nominations at
 * every event class; a sum shares the evidence out instead of letting one silent channel veto.
 */
export function poolZ(zs: readonly number[], r: number): number {
  const ok = zs.filter((z) => Number.isFinite(z))
  if (!ok.length) return NaN
  const k = ok.length
  const divisor = Math.sqrt(k + k * (k - 1) * r)
  return divisor > 0 ? ok.reduce((a, b) => a + b, 0) / divisor : NaN
}

/**
 * The references every rung is read against, in the order a reading is reported.
 *
 * All three, always, where the material allows all three: they are not alternatives to pick
 * between, and the multiple-reference cost is paid by the null population in the same way.
 */
export const REFERENCES: readonly ReferenceName[] =
  ['within-chromosome', 'cell-level', 'absolute-ruler']

/** What the ladder returns for one cut. */
export interface CutReading {
  chrom: string
  posBp: number
  /** Every rung that could be built, every side, every reference. */
  readings: readonly SpanReading[]
  /** The most extreme rung downward and the most extreme upward, kept apart. */
  down: SpanReading | null
  up: SpanReading | null
  /** Rungs that could not be built, with the reason, so a silent ladder is never a clean one. */
  skipped: readonly string[]
}

/**
 * Read one cut on one chromosome of one cell.
 *
 * `cell` is indexed once per array by `indexCell`, with the per-probe reference already subtracted
 * (probeRef.ts). `channelR` is the measured null correlation of the intensity and shoulder
 * channels; without it the small end reads on intensity alone and says so in `channels`.
 */
export function readCut(input: {
  chrom: string
  posBp: number
  cell: CellIndex
  channelR?: number
}): CutReading {
  const { chrom, posBp, cell } = input
  const ix = cell.chroms.get(chrom)
  const skipped: string[] = []
  if (!ix || ix.lrr.length < SPAN_MIN_MARKERS * 2) {
    return { chrom, posBp, readings: [], down: null, up: null,
      skipped: [`chromosome ${chrom} carries ${ix?.lrr.length ?? 0} markers with an intensity reading`] }
  }
  // The cut's index: the first marker at or past it. A cut outside the chromosome's marker range
  // reads at the end it falls off, which is the honest answer for a terminal cut.
  let at = 0
  while (at < ix.pos.length && ix.pos[at] < posBp) at++
  const split = armBoundary(chrom)
  let armEdge = -1
  if (split !== undefined) {
    armEdge = 0
    while (armEdge < ix.pos.length && ix.pos[armEdge] < split) armEdge++
  }
  const armLo = armEdge >= 0 && posBp >= split! ? armEdge : 0
  const armHi = armEdge >= 0 && posBp < split! ? armEdge : ix.pos.length

  const candidates: Candidate[] = []
  const push = (from: number, to: number, side: 'upstream' | 'downstream', rung: string) => {
    if (to - from < SPAN_MIN_MARKERS) { skipped.push(`${rung} ${side}: ${to - from} markers`); return }
    candidates.push({ chrom, from, to, startBp: ix.pos[from], endBp: ix.pos[to - 1], side, rung })
  }
  for (const mb of LADDER_MB) {
    const bp = mb * 1_000_000
    // One-sided, outward from the cut. The upstream span runs from the cut back towards the first
    // marker, the downstream one forward: never both at once, which is the defect this replaces.
    let lo = at
    while (lo > 0 && ix.pos[lo - 1] >= posBp - bp) lo--
    push(lo, at, 'upstream', `${mb} Mb`)
    let hi = at
    while (hi < ix.pos.length && ix.pos[hi] <= posBp + bp) hi++
    push(at, hi, 'downstream', `${mb} Mb`)
  }
  push(armLo, at, 'upstream', 'arm')
  push(at, armHi, 'downstream', 'arm')
  push(0, at, 'upstream', 'chrom')
  push(at, ix.pos.length, 'downstream', 'chrom')

  const readings: SpanReading[] = []
  const seen = new Set<string>()
  for (const c of candidates) {
    // Two rungs that resolve to the same markers are one reading, not two, and the multiple-scale
    // cost is counted on what was actually looked at.
    const key = `${c.from}:${c.to}`
    if (seen.has(key)) continue
    seen.add(key)
    for (const reference of REFERENCES) {
      if (reference === 'absolute-ruler' && cell.absoluteZero === null) continue
      const r = scoreSpan(c, reference, cell)
      if (!r) { skipped.push(`${c.rung} ${c.side} ${reference}: no scale`); continue }
      const spanMb = (c.endBp - c.startBp) / 1_000_000
      // The allele channel is read at the small end only: it carries no long-wavelength
      // amplification wave, which is what it is worth there, and at a wide span the intensity
      // channel already has every marker of the event behind it.
      const zS = spanMb < SLIDING_NULL_MAX_MB ? shoulderZ(ix, c) : NaN
      const shoulder = Number.isFinite(zS) ? zS : null
      if (shoulder !== null && input.channelR !== undefined) {
        readings.push({
          ...r, shoulder, z: poolZ([r.z, shoulder], input.channelR), channels: ['lrr', 'shldr'],
        })
        continue
      }
      readings.push({ ...r, shoulder })
    }
  }
  let down: SpanReading | null = null
  let up: SpanReading | null = null
  for (const r of readings) {
    if (r.z < 0 && (!down || r.z < down.z)) down = r
    if (r.z > 0 && (!up || r.z > up.z)) up = r
  }
  return { chrom, posBp, readings, down, up, skipped }
}

/**
 * The shoulder channel's z for a candidate, on the intensity channel's sign convention: NEGATIVE
 * IS A LOSS on both, although the shoulder share itself RISES on one.
 *
 * Its null is the same geometry as the intensity channel's, slid along the markers the candidate
 * leaves: the allele channel's window-to-window scatter within one arm is 23 to 35% of its own
 * level at 1 Mb, so it has to be measured and not assumed.
 */
function shoulderZ(ix: ChromIndex, c: Candidate): number {
  const n = c.to - c.from
  const inside = shoulderShare(ix.baf, c.from, c.to)
  if (!Number.isFinite(inside)) return NaN
  const shares: number[] = []
  const step = Math.max(n, Math.floor(ix.baf.length / NULL_WINDOWS_PER_CHROM))
  for (let i = 0; i + n <= ix.baf.length; i += step) {
    if (i + n > c.from && i < c.to) continue
    const v = shoulderShare(ix.baf, i, i + n)
    if (Number.isFinite(v)) shares.push(v)
  }
  if (shares.length < NULL_MIN_WINDOWS) return NaN
  const sc = mad(shares)
  if (!(sc > 0)) return NaN
  return -((inside - median(shares)) / sc)
}

/**
 * The calls a measured share must rest on before it is printed with a second significant figure.
 *
 * 5 of 1,772 is 0.282% and prints "0.3%". A second figure on five calls claims a precision five
 * calls cannot carry, and a reader who sees 0.282% takes the last two digits as measured. As soon
 * as the record carries a measured interval that is printed instead of this rule.
 */
export const RATE_SECOND_FIGURE_COUNT = 20

/** A measured share, to the precision its own count supports, with the counts beside it. */
export function rateText(calls: number, total: number): string {
  if (!(total > 0)) return 'no population to measure a rate on'
  const pct = (100 * calls) / total
  const figures = calls >= RATE_SECOND_FIGURE_COUNT ? 2 : 1
  const shown = pct === 0 ? '0' : pct.toPrecision(figures)
  return `${shown}% (${calls} of ${total.toLocaleString('en-GB')})`
}

export type CutCall =
  /** The ladder's most extreme rung clears the threshold. */
  | { kind: 'change'; reading: SpanReading; copies: CopyReading | null; text: string }
  /** It does not, and the threshold's own population and rate say what that covers. */
  | { kind: 'nothing'; reading: SpanReading | null; text: string }
  /** No threshold, or no rung could be built. Never silently a clean result. */
  | { kind: 'uncallable'; why: string; text: string }

/**
 * What the ladder says about one cut.
 *
 * DIRECTION COMES FROM THE RULER WHERE THERE IS ONE, not from the sign of the relative shift. Where
 * the two disagree the ruler matched the hand caller 8 of 8 and 5 of 5 and the shift 0 of 8 and 0
 * of 5, and the mechanism is measured: a cell that has lost nearly all of a chromosome has no
 * intact remainder for a contrast to read against, so the contrast can report the wrong sign.
 *
 * BOTH DIRECTIONS ARE SCORED AND THE MORE EXTREME IS REPORTED, never an absolute value: the two are
 * kept apart all the way through `CutReading` and only joined here, where the reading is printed.
 */
/**
 * The band of span a rung belongs to, which is the band whose threshold it is judged against.
 *
 * The bands are the ones the null was measured in, so a rung is never judged against a threshold
 * read at a different width. `arm` and `chrom` carry no megabase size and fall in the widest band
 * by their actual extent, which is what they are.
 */
export function bandOf(r: SpanReading): string {
  const mb = (r.endBp - r.startBp) / 1e6
  return mb < 1 ? '0.5' : mb < 2 ? '1' : mb < 5 ? '2' : mb < 10 ? '5'
    : mb < 20 ? '10' : mb < 40 ? '20' : mb < 80 ? '40' : 'whole'
}

/**
 * The threshold this rung is judged against: its own band, its own reference, its own direction.
 * Null where the profile carries none for it, and the caller must then make no call.
 *
 * WHY NOT ONE NUMBER. Measured on 11,836 uncut coordinates of 44 verified-clean cells, the
 * thresholds run from 4.75 at a megabase to 40.69 at a whole chromosome against the
 * within-chromosome reference. A single threshold on the ladder's extreme is therefore set by the
 * widest rungs, and a half-megabase event can never clear it however clean its own reading is.
 * The spread BETWEEN references at one width is as large: at the whole chromosome the
 * within-chromosome reference's null tail reaches 40.69 and the absolute ruler's 17.55, because a
 * candidate covering the chromosome leaves the first nothing to contrast against.
 */
export function thresholdFor(r: SpanReading): number | null {
  const t = cutPoint().threshold
  if (t === null) return null
  const band = t[bandOf(r)]?.[r.reference]
  if (!band) return null
  const v = r.shift >= 0 ? band.up : band.down
  return Number.isFinite(v) ? v : null
}

/** How far a rung is over its own threshold. 1.0 is exactly at it. Null where none was measured. */
export function overThreshold(r: SpanReading): number | null {
  const t = thresholdFor(r)
  return t === null || !(t > 0) ? null : Math.abs(r.z) / t
}

export function cutCall(r: CutReading, ruler?: Ruler | null): CutCall {
  const point = cutPoint()
  // THE WINNER IS THE RUNG MOST OVER ITS OWN THRESHOLD, not the one with the largest z. With a
  // threshold per band those are different rungs: the widest rungs carry the largest z AND the
  // largest threshold, so ranking by z alone hands every call to them and buries a clean small
  // event under a wide rung that is further from its own bar. The two directions stay apart.
  const ranked = (side: SpanReading['side']): SpanReading | null => {
    let win: SpanReading | null = null
    let score = -Infinity
    for (const x of r.readings) {
      if (x.side !== side) continue
      const o = overThreshold(x)
      if (o !== null && o > score) { score = o; win = x }
    }
    return win
  }
  const bestDown = ranked('downstream')
  const bestUp = ranked('upstream')
  const byBar = (a: SpanReading | null, b: SpanReading | null): SpanReading | null =>
    !a ? b : !b ? a : (overThreshold(a) ?? 0) >= (overThreshold(b) ?? 0) ? a : b
  // Where no rung has a measured threshold, fall back to the most extreme so the reading can still
  // be printed with its refusal, which is what the uncallable branch below does.
  const best = byBar(bestDown, bestUp)
    ?? (!r.down ? r.up : !r.up ? r.down : Math.abs(r.down.z) >= r.up.z ? r.down : r.up)
  if (!best) {
    return { kind: 'uncallable', why: 'no rung of the ladder could be built here',
      text: 'No span outward from this site could be read: '
        + `${r.skipped.slice(0, 3).join('; ')}. This is not evidence of absence.` }
  }
  const copies = ruler ? readCopies(best.value, best.scale, ruler) : null
  const where = `the ${best.rung} span ${best.side} of the site, ${best.markers} markers, `
    + `against the ${best.reference} reference, standardised by the ${best.standardiser}`
  const bar = thresholdFor(best)
  if (point.threshold === null || bar === null) {
    return { kind: 'uncallable',
      why: 'the threshold has not been read off verified-clean null windows',
      text: `${where} reads z ${best.z.toFixed(2)}`
        + `${copies ? ` and ${copyText(copies, ruler!)}` : ''}. No call is made: this build's `
        + 'threshold has not been read off null windows of verified-clean cells, and a normal '
        + 'quantile is not a substitute, because the two standardisers here are differently '
        + 'calibrated by construction and one quantile would call at two different real rates.' }
  }
  const rate = `At the ${bar.toFixed(2)} this rung's own band and reference were measured at, the `
    + `rate over ${point.population} is `
    + `${rateText(Math.round((point.windowRate ?? 0) * point.windows), point.windows)}. `
    + point.limits
  if (Math.abs(best.z) >= bar) {
    return { kind: 'change', reading: best, copies,
      text: `A change is read at this site: ${where}, z ${best.z.toFixed(2)}`
        + `${copies ? `, ${copyText(copies, ruler!)}` : ''}. ${rate}` }
  }
  return { kind: 'nothing', reading: best,
    text: `The most extreme span outward from this site reads z ${best.z.toFixed(2)}, short of `
      + `the ${bar.toFixed(2)} measured for its band: ${where}`
      + `${copies ? `. The level reads ${copyText(copies, ruler!)}` : ''}. ${rate}` }
}
