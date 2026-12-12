/**
 * IS THIS MATERIAL UNIPARENTAL: one claim, answerable from a single array, and strictly separate
 * from the question of WHICH parent, which is not.
 *
 * WHY THIS IS TWO QUESTIONS AND NOT ONE. Whether a genome came from one parent is a question about
 * the ABSENCE of heterozygosity, and a single array answers it: two parents contribute different
 * alleles at a known share of markers, so a genome with one parent's contribution carries no middle
 * band anywhere. Which parent it was is a question about WHOSE alleles these are, and no single
 * array answers that, because there is nothing in it to compare the alleles against. This module
 * answers the first and refuses the second. `whichParent` below returns the one partial orientation
 * the data does support and nothing more.
 *
 * WHY INTENSITY CANNOT ANSWER IT AT ALL. Every intensity reference this tool uses is normalised
 * inside the cell, so a uniform ploidy change moves none of them: intensity recall on this class is
 * 0 by construction, and measured it reads AUC 0.343, below chance. That is not a defect to be
 * fixed by a better intensity statistic. It is what "uniform" means. The allele channel is the only
 * one with anything to say here, which is why this module exists beside the dosage ladder rather
 * than inside it.
 *
 * THE CHANNELS, measured by audit/robles2/uniscore.py over 83 euploid control arrays and the 32
 * whole-genome one-copy arrays of this material. The right-hand column is the share of euploid
 * controls that reach the threshold, which is fixed by construction because the threshold IS their
 * own centile, so recall is the only free quantity:
 *
 *   channel    euploid   one copy    AUC     recall at 2.8%   at 5%     this module
 *   band        0.0960     0.0000    0.916        66%          75%      threshold
 *   het         0.0532     0.0034    0.902        31%          75%
 *   lmax_sk    146        404.5      0.888        22%          81%      threshold
 *   lmax        53.5       62.0      0.652        25%          31%      not used
 *   lrr, intensity, measured elsewhere on this class  0.343, below chance
 *
 * A SEPARATE LANE MEASURED THE SAME INSTRUMENT ON A SMALLER CONTROL SET and reached band AUC 0.876,
 * het 0.881, lmax_sk 0.869 and lmax 0.609 (/srv/om/swarm/roh, 12 December 2026). The two agree
 * channel for channel on code that shares nothing, including the ordering that matters: the
 * no-call-skipping run form well above the breaking one.
 *
 * NO-CALLS MUST NOT BREAK THE RUN AT THIS SCOPE, and that is the whole difference between a run
 * instrument that works here and one that does not: 0.869 against 0.609. These cells carry more
 * dropout than euploid ones (0.1405 against 0.1090) and the dropout chops a real homozygous run
 * into pieces. The conservative form, where a no-call ends a run, is the right one for a SEGMENT
 * call inside a cell, because there a long no-call stretch is not evidence of homozygosity. At
 * genome scope it throws away most of the signal. Both forms are reported and named.
 *
 * THE DIM THIRD IS DROPPED WITHIN EVERY WINDOW, before any allele statistic. A dim probe's B
 * allele estimate regresses toward 0.5 and manufactures a middle band out of nothing, which is
 * exactly the band this module reads: dropping the dimmest fraction within a segment moves every
 * allele estimator by 8 to 17 points. The cut is taken on the RAW intensity and never on the
 * per-probe-referenced intensity, because a probe that is dim in every array is intrinsically dim
 * and the per-probe reference is precisely what removes the evidence that it is dim.
 *
 * THE BAND IS A LOCAL PROMINENCE AND NOT A SHARE. A share of readings counted over 0.2 to 0.8 adds
 * a real middle band and a flat amplification smear together and cannot tell them apart. The
 * prominence of the narrow core against the density immediately on either side cancels a broad
 * smear, which on amplified single cells is most of what is there.
 *
 * THE TRUTH THIS RESTS ON, AND ITS CIRCULARITY, WHICH IS NOT RESOLVED. The labels are the hand
 * caller's own 23X, 23Y and haploid karyotype calls. If she read ploidy off the array's allele
 * track then the band, het and run channels are AGREEING WITH HER METHOD rather than validating
 * against it. The provenance is not resolvable from the material here, so every figure this module
 * reports carries it. `UNIPARENTAL_SCORE.limits` says so and `uniparentalText` prints it.
 *
 * Self-check: node --experimental-strip-types src/uniparental.check.ts
 */
import { CHIP, onChip } from './platform.ts'
import { median } from './intensityNull.ts'
import { kthNumber } from './sortNumbers.ts'

/** Dimmest share dropped within each window before any allele statistic. */
export let DIM_SHARE = CHIP.UNI_DIM_SHARE
/** BAF window a heterozygous call must sit in to count as a real one. */
export let TRUE_HET_LO = CHIP.UNI_HET_LO
export let TRUE_HET_HI = CHIP.UNI_HET_HI
/** The narrow core of the middle band, and the flanks its prominence is taken against. */
export const CORE_LO = 0.475
export const CORE_HI = 0.525
export const FLANK_LO = 0.38
export const FLANK_IN_LO = 0.46
export const FLANK_IN_HI = 0.54
export const FLANK_HI = 0.62
/**
 * Markers per window. The cell's reading is the median over its autosomal windows, which are taken
 * END TO END here rather than overlapping at half a window as the sweep that measured the
 * thresholds did. A median over overlapping windows and a median over abutting ones of the same
 * width are the same quantity; the overlap buys resolution in WHERE a run sits, which this claim
 * does not ask, and costs a doubling of the work on every array.
 */
export let WINDOW_MARKERS = CHIP.UNI_WINDOW_MARKERS
/** Below this many kept markers a window is not read at all rather than read badly. */
export let MIN_KEPT = CHIP.UNI_MIN_KEPT

// Every field above is this chip's, so they follow the run's chip rather than the one this module
// was written against. A second chip is proven by a profile of its own, never by a patch here.
onChip((p) => {
  DIM_SHARE = p.UNI_DIM_SHARE
  TRUE_HET_LO = p.UNI_HET_LO
  TRUE_HET_HI = p.UNI_HET_HI
  WINDOW_MARKERS = p.UNI_WINDOW_MARKERS
  MIN_KEPT = p.UNI_MIN_KEPT
})

const isAutosome = (c: string): boolean => /^\d+$/.test(c)

/** One window's four channels. NaN where the window held too little to read. */
export interface WindowChannels {
  band: number
  het: number
  lmaxSk: number
  lmax: number
}

/**
 * The band's height as a local prominence: the density of the narrow core less the density
 * immediately either side of it, each per unit of BAF so the two are comparable.
 */
export function bandProminence(baf: readonly number[]): number {
  if (baf.length < MIN_KEPT) return NaN
  let core = 0
  let flank = 0
  for (const b of baf) {
    if (b >= CORE_LO && b <= CORE_HI) core++
    else if ((b >= FLANK_LO && b < FLANK_IN_LO) || (b > FLANK_IN_HI && b <= FLANK_HI)) flank++
  }
  return core / baf.length / (CORE_HI - CORE_LO)
    - flank / baf.length / ((FLANK_IN_LO - FLANK_LO) + (FLANK_HI - FLANK_IN_HI))
}

/**
 * Lengths of the maximal stretches BETWEEN the entries that break a run. A homozygous run is a
 * stretch with no heterozygous marker in it, so the breaks are the heterozygous markers.
 */
export function runsBetween(breaks: readonly boolean[]): number {
  let best = 0
  let run = 0
  for (const b of breaks) {
    if (b) { if (run > best) best = run; run = 0 } else run++
  }
  return run > best ? run : best
}

/** One window of markers in position order, before the dim cut. */
export interface WindowMarker {
  log2R: number | null
  baf: number | null
  /** The genotype as called: 'AB' is heterozygous, 'NC' a no-call. */
  genotype: string
}

/**
 * One window's channels, with the dim third dropped within this window and on the raw intensity.
 *
 * The intensity cut and the allele channels are deliberately separate: the dim cut is an
 * allele-channel correction and nothing else, so no intensity reading is ever filtered by it.
 */
export function windowChannels(ms: readonly WindowMarker[]): WindowChannels | null {
  const lrr = ms.map((m) => m.log2R).filter((v): v is number => v !== null && Number.isFinite(v))
  if (lrr.length < 10) return null
  // The dim third of THIS window, by its own raw intensity. kthNumber is a select, not a sort.
  const cut = kthNumber(lrr, Math.floor(lrr.length * DIM_SHARE))
  const kept = ms.filter((m) => m.log2R !== null && Number.isFinite(m.log2R) && m.log2R >= cut)
  if (kept.length < MIN_KEPT) return null
  const trueHet = kept.map((m) => m.genotype === 'AB' && m.baf !== null
    && m.baf >= TRUE_HET_LO && m.baf <= TRUE_HET_HI)
  const called = kept.map((m) => m.genotype !== 'NC')
  const nCalled = called.reduce((a, b) => a + (b ? 1 : 0), 0)
  const hetCalled = trueHet.reduce((a, b, i) => a + (b && called[i] ? 1 : 0), 0)
  return {
    band: bandProminence(kept.map((m) => m.baf).filter((b): b is number => b !== null && Number.isFinite(b))),
    het: nCalled >= 10 ? hetCalled / nCalled : NaN,
    // A no-call is SKIPPED: it is dropped from the sequence rather than ending the run.
    lmaxSk: runsBetween(trueHet.filter((_, i) => called[i])),
    // A no-call ENDS the run. The conservative form, right for a segment and wrong here.
    lmax: runsBetween(trueHet.map((h, i) => h || !called[i])),
  }
}

/** The windows of one cell, accumulated as the array streams past. */
export interface UniTally {
  band: number[]
  het: number[]
  lmaxSk: number[]
  lmax: number[]
  /** The current window, flushed at WINDOW_MARKERS or at a change of chromosome. */
  buf: WindowMarker[]
  chrom: string
  /** Autosomal markers seen, read or not. */
  markers: number
}

export const emptyUni = (): UniTally =>
  ({ band: [], het: [], lmaxSk: [], lmax: [], buf: [], chrom: '', markers: 0 })

function flush(t: UniTally): void {
  if (t.buf.length) {
    const c = windowChannels(t.buf)
    if (c) { t.band.push(c.band); t.het.push(c.het); t.lmaxSk.push(c.lmaxSk); t.lmax.push(c.lmax) }
    t.buf = []
  }
}

/**
 * One row into the tally. AUTOSOMES ONLY: the sex chromosomes carry their own expected
 * heterozygosity and the genotype caller is sex-aware there, reading non-PAR chrX in a Y-carrying
 * cell at exactly 0.0000 heterozygous, which is the caller's prior and not the data. A run
 * instrument fed that reads a whole chromosome of homozygosity in every male cell.
 */
export function accumulateUni(
  row: { chrom: string; pos: number; log2R: number | null; baf: number | null; genotype: string },
  t: UniTally,
): void {
  const c = row.chrom.replace(/^chr/i, '')
  if (!isAutosome(c)) return
  if (c !== t.chrom) { flush(t); t.chrom = c }
  t.markers++
  t.buf.push({ log2R: row.log2R, baf: row.baf, genotype: row.genotype })
  if (t.buf.length >= WINDOW_MARKERS) flush(t)
}

export type UniChannel = 'band' | 'het' | 'run'

export interface UniparentalReading {
  /** The cell's median over its autosomal windows, one per channel. NaN where unread. */
  band: number
  het: number
  lmaxSk: number
  lmax: number
  windows: number
  markers: number
  /** True where the evidence says one parental contribution, null where no threshold is measured. */
  uniparental: boolean | null
  /** Which channel found it, so no reading is quoted without saying what it rests on. */
  channel: UniChannel | null
  why: string
}

/**
 * The cell's reading, and the call where this chip has a measured threshold.
 *
 * EVERY THRESHOLD IS THE EUPLOID CONTROLS' OWN CENTILE and never a quantile of an assumed
 * distribution, so the rate at which a euploid cell reads uniparental is fixed by construction and
 * the recall is the only free quantity. Where the chip carries no measured threshold this returns
 * `uniparental: null` and says which field is missing, rather than defaulting to the one platform
 * that has been measured. An unmeasured profile quietly taking the single-cell values is how the
 * chrX normalization difference between cohorts went unnoticed.
 */
export function readUniparental(t: UniTally): UniparentalReading {
  const tally = { ...t, buf: [...t.buf] }
  flush(tally)
  const med = (xs: readonly number[]): number => {
    const f = xs.filter((v) => Number.isFinite(v))
    return f.length ? median(f) : NaN
  }
  const r = {
    band: med(tally.band),
    het: med(tally.het),
    lmaxSk: med(tally.lmaxSk),
    lmax: med(tally.lmax),
    windows: tally.band.length,
    markers: tally.markers,
  }
  const s = CHIP.UNIPARENTAL_SCORE
  if (s.bandMax === null || s.runMin === null) {
    return {
      ...r,
      uniparental: null,
      channel: null,
      why: `no threshold for this claim has been measured on ${CHIP.NAME}, so whether this material `
        + 'is uniparental is not read here. The channels above are reported as measurements and no '
        + 'call is made from them.',
    }
  }
  if (!r.windows) {
    return {
      ...r,
      uniparental: null,
      channel: null,
      why: 'no autosomal window of this array held enough markers after the dim third was dropped, '
        + 'so the allele channel was not read at all.',
    }
  }
  // Two channels, each with its own measured threshold and its own recall. Named, never pooled:
  // the correlation between them on this material has not been measured, and a pooled statistic
  // whose divisor is assumed is a different statistic from the one the thresholds were read off.
  const byBand = Number.isFinite(r.band) && r.band <= s.bandMax
  const byRun = Number.isFinite(r.lmaxSk) && r.lmaxSk >= s.runMin
  const channel: UniChannel | null = byBand ? 'band' : byRun ? 'run' : null
  return {
    ...r,
    uniparental: byBand || byRun,
    channel,
    why: channel === 'band'
      ? `the middle band is absent across the genome: its prominence reads ${r.band.toFixed(4)} `
        + `against the ${s.bandMax.toFixed(4)} that ${s.falseRateText} of euploid cells of this `
        + 'platform reach, which is what one parental contribution looks like.'
      : channel === 'run'
        ? `half the genome's windows carry a homozygous run of ${r.lmaxSk.toFixed(0)} markers or `
          + `more, against the ${s.runMin.toFixed(0)} that ${s.falseRateText} of euploid cells of `
          + 'this platform reach.'
        : 'the genome carries heterozygous markers throughout, so more than one parental '
          + 'contribution is present.',
  }
}

/**
 * WHICH PARENT, answered only as far as a single array can answer it.
 *
 * A Y chromosome can only have come from a father, so Y-bearing material carries a paternal
 * contribution and uniparental Y-bearing material cannot be maternal. That is the whole of what one
 * array supports. Naming the parent of material with no Y, or naming which parent contributed any
 * particular segment, needs the parents' own genotypes, and no amount of statistics on one array
 * substitutes for them. This function therefore returns a sentence and never a parent.
 */
export function whichParent(uniparental: boolean | null, yPresent: boolean | null): string {
  // A Y THAT COULD NOT BE READ IS NOT AN ABSENT Y. A panel with too few Y markers to ask, or Y
  // markers that do not settle it, is a question this array cannot answer; treated as "no Y" it
  // would silently withdraw the one orientation the data does support.
  if (yPresent === null) {
    return 'whether a Y chromosome is present could not be read from this array, so even the one '
      + 'orientation a single array supports is unavailable here. No parent is named.'
  }
  if (yPresent) {
    return uniparental === true
      ? 'a Y chromosome is present, which can only have come from a father, so this uniparental '
        + 'material is paternal in origin. Which father is not read from one array.'
      : 'a Y chromosome is present, so a paternal contribution is present. Nothing here names '
        + 'which parent contributed any particular chromosome.'
  }
  return 'no Y chromosome is present, which leaves the parent unnamed: telling a maternal genome '
    + 'from a paternal one with no Y needs the parents\' own genotypes, and this is one array. '
    + 'The absence of a Y is not evidence of a maternal origin.'
}

/** The reading in words, with the limit of the truth it rests on, which is never dropped. */
export function uniparentalText(r: UniparentalReading): string {
  const s = CHIP.UNIPARENTAL_SCORE
  const head = r.uniparental === null
    ? `This claim is not read on this array: ${r.why}`
    : r.uniparental
      ? `This material reads as uniparental, found by the ${r.channel} channel: ${r.why}`
      : `This material does not read as uniparental: ${r.why}`
  return `${head} Read over ${r.windows.toLocaleString()} autosomal windows of `
    + `${r.markers.toLocaleString()} markers. ${s.limits}`
}
