/**
 * segments - where along a chromosome is the parental genome missing, rather than whether.
 *
 * The per-chromosome verdict in `parentage` answers "is this whole chromosome absent". A real
 * event is often smaller than that, and a chromosome that is half lost reads as neither present
 * nor absent: the rate lands between the two references and the chromosome comes back unclear,
 * with nothing said about the half that IS missing.
 *
 * Three things had to be got right here, each of them a measurement rather than a preference.
 *
 * THE NULL IS EXTERNAL. Scoring a window against the sample's OWN rate misses the events that
 * matter most, because a large event inflates the rate it is being tested against. Measured on a
 * degraded sample carrying five true whole-chromosome losses: against the self null those five
 * score far below the threshold and come back negative, while against a robust median of the
 * other chromosomes they score orders of magnitude above it. So the null is the median
 * per-chromosome rate over the OTHER chromosomes, which one event cannot move.
 *
 * INDEPENDENCE IS NOT ASSUMED. A Bonferroni-corrected exact binomial produces 4 to 30 false
 * segments per known-clean genome, and an Erdos-Renyi run-length scan fails the same way, because
 * absence artefact on amplified single cells is spatially clustered: runs of two occur 6 to 10
 * times more often than independence predicts. Permuting the same indicator, which preserves the
 * rate and destroys the clustering, drops the false segments to zero. That is the diagnosis. So
 * the threshold here is EMPIRICAL, taken from genomes known to carry nothing, and never from a
 * closed-form tail.
 *
 * A FLOOR IN MARKERS IS NOT A RESOLUTION. Marker spacing on this array runs from 1 bp to 21 kb,
 * so a fixed 200-marker window spans anywhere from about 1 kb to 32 Mb. Every segment reported
 * here carries both its marker count and its physical span, because only one of those is a
 * resolution and it is not the one the statistic is computed in.
 *
 * Self-check:  node src/segments.check.ts
 */
import { CHIP, onChip } from './platform.ts'
import {
  isAutosome, OFF_POLE_LO, OFF_POLE_HI, offPoleAgainst, keepsOffPole, ONE_EXTRA_COPY_MAX,
} from './parentage.ts'

/**
 * Smallest segment that can be called, in CALLED informative markers.
 *
 * Titrated on real genomes rather than simulated ones: a block of a MATERNAL pronucleus spliced
 * into a clean paternal pronucleus of the same series, so the segment is a genuine alternative
 * genome carrying real amplification artefact, arrayed on the same platform in the same lab.
 * Twelve constructions per size, four backgrounds by three donors:
 *
 *     spliced markers   score range   detected at SEGMENT_LRT
 *          1,200          152 -  197        no
 *          2,400          431 -  556        yes
 *          4,800          968 - 1319        yes
 *          9,600         1807 - 2450        yes
 *         19,200         3489 - 4582        yes
 *
 * Against a null maximum of 139 across five genomes carrying no event. At 1,200 markers the
 * weakest construction scores 1.09x that maximum, which is not a detection; at 2,400 the weakest
 * scores 3.1x it. The floor sits where separation becomes real rather than where it becomes
 * nonzero.
 *
 * A marker count is not a resolution. At this floor the reported span was 11 Mb on chromosome 2;
 * on a denser stretch the same 2,400 markers cover far less. Both numbers travel with every
 * segment for that reason.
 */
import { refineEdges, SEARCH_RADIUS, LR_DROP } from './refine.ts'
import { kthNumber } from './sortNumbers.ts'

export let MIN_SEGMENT_MARKERS = CHIP.MIN_SEGMENT_MARKERS

/**
 * Absence rate below which a chromosome contributes nothing to the null.
 *
 * A sample with a genuinely clean genome has per-chromosome rates near zero, and a median of
 * those would make any window look catastrophic. The floor is the residual absence genotyping
 * error alone produces, measured at 0.03% and 0.05% on clean data.
 */
export let NULL_FLOOR = CHIP.NULL_FLOOR

/**
 * Log-likelihood ratio a segment must clear.
 *
 * EMPIRICAL, and FITTED rather than validated. Measured on the five paternal pronuclei of the
 * bundled series, each a meiotic product of the sperm donor and therefore present on every
 * autosome, so the truth is zero segments: across 110 chromosome scans the maximum score reached
 * was 139, and per-chromosome maxima ran 58 to 139. The weakest real event at the marker floor
 * scores 431. This sits between them, 1.8x above the null maximum and 1.7x below the weakest
 * detection.
 *
 * What that does and does not buy: it bounds the false rate at zero per genome ON THOSE FIVE
 * GENOMES, which is not the same as bounding it in general. The threshold is tuned on the same
 * null it is evaluated against, so the honest reading is that it awaits an out-of-sample clean
 * cohort. A segment scoring just over it is a weak finding and the score is reported beside every
 * one so that reads as what it is.
 */
export let SEGMENT_LRT = CHIP.SEGMENT_LRT

/**
 * Intensity shift a COPY-NUMBER segment must carry, in log2, on top of its call-rate elevation.
 *
 * A segment scanned on the no-call indicator finds regions the array stopped genotyping, and that
 * happens for two reasons: the DNA is not there, or the array is poor just there. Requiring the
 * intensity to agree separates them, and it is the same requirement whole-chromosome events meet
 * by an order of magnitude.
 *
 * Measured across 46 arrays: without it the scan returns 31 segments including a 44.9 Mb "loss"
 * on the sperm donor's own bulk gDNA, which is a diploid adult and cannot have one. With it, 17
 * segments survive and ZERO fall on any of the six bulk diploid arrays, whose truth is zero. The
 * fourteen it rejects carry shifts of -0.72 to +0.38, against -0.97 to -1.94 for those it keeps.
 *
 * The sign then gives the direction, exactly as for whole chromosomes.
 */
export let SEGMENT_LRR_SHIFT = CHIP.SEGMENT_LRR_SHIFT

/**
 * The gain gate, as a fraction of the loss gate.
 *
 * THE TWO DIRECTIONS DO NOT CARRY THE SAME MAGNITUDE. A hemizygous loss is log2(1/2) = -1.0 and a
 * third copy is log2(3/2) = +0.585. One gate for both therefore asks 1.71x as much of a gain as of
 * a loss, which puts it ABOVE the event it exists to admit, and the constructed gain controls
 * above cleared it only because the spliced donor block came from an array reading +1.60 to +1.95:
 * amplification distortion, not a third copy.
 *
 * Gating each arm at the same FRACTION of its own expected magnitude is also what makes the gate
 * independent of the per-cell scale. Whatever factor amplification imposes on a cell's deviations
 * multiplies the expected loss and the expected gain alike, so it cancels out of the ratio and no
 * per-cell estimate is required to keep the two arms consistent.
 *
 * Measured on the 93 hand-called regions: four gains carrying deviations of 0.815, 0.954, 0.994
 * and 0.998 were refused by the symmetric gate, one of them a 145 Mb region holding 34,297
 * markers. Admitting them costs nothing on the loss arm, which this does not touch.
 */
export const GAIN_SHIFT_FRACTION = Math.log2(3) - 1

export let SEGMENT_GAIN_SHIFT = SEGMENT_LRR_SHIFT * GAIN_SHIFT_FRACTION

/**
 * THE PIECE ARM KEEPS THE WHOLE MAGNITUDE OF A THIRD COPY, and here is the measurement that says so.
 *
 * WHAT IT COSTS. Real gain pieces of this corpus read 0.23 to 0.50 (17 November), so this bar sits
 * above the entire observed population and stops 9 stated gains whose region test already clears by
 * 3 to 20 times (797 to 5,056 against 250). Those nine stay missed.
 *
 * WHY IT IS NOT LOWERED ANYWAY. Run once at the whole-chromosome arm's gain floor, 0.30, on the 72
 * arrays stated free of variation: gains printed go from 9 on 2 arrays to 21 on 12, and what it
 * adds is the artefact class this scan has always had to hold off, dense-probe windows in the HLA
 * region of chromosome 6, on chromosome 19, and at 17p13. The whole-chromosome arm's own floor
 * carries no such cost (0 of 1,656 published-normal chromosomes, 0 of 1,188 on these arrays),
 * because a whole chromosome is not a window the probe density can manufacture.
 *
 * SO THE PIECE ARM NEEDS A SECOND CHANNEL RATHER THAN A SMALLER NUMBER. The one measured to work
 * on pieces is the allele side: on the published gain pieces with no parent, the B-allele spread at
 * middle markers separates at 0.92 where the intensity alone is flat, and with both parents the
 * father's share at opposite homozygotes calls the side right 8 times of 8
 * (audit/truth/gain-figure-levers-2026-11-17.txt). That is a build, not a bar, and it is not in
 * this item. A second figure tried after seeing this score would be the tuning plan rule 8 forbids.
 *
 * See audit/truth/gains-called-2026-11-18.txt, variant A and variant B.
 */

/**
 * Reciprocal overlap at which two opposite-parent absence windows are taken to describe ONE
 * region rather than two.
 *
 * The conventional value for calling two interval calls the same event. It is NOT fitted here and
 * must not be fitted on the cells this repository measures on: a bare intersection test was what
 * shipped first, and at near-chromosome window lengths any two events on one chromosome intersect,
 * so two genuinely separate events read as one contested region.
 */
/**
 * Whether a window of `markers` could clear `threshold` at all, given the null this chromosome
 * is scored against and the rate a true single-parent loss actually produces.
 *
 * THE SCAN CAN GO BLIND WITHOUT SAYING SO, and that is what this exists to catch. The null is the
 * median per-chromosome absence rate over the sample's OTHER autosomes (see `externalNull`), and a
 * median tolerates a minority of affected chromosomes and not a majority. On a genome where most
 * chromosomes carry events the median is itself an affected chromosome, the bar rises toward the
 * event rate, and the likelihood ratio a real event can reach falls below the calling threshold.
 * Nothing in the output distinguishes that from a chromosome with no event on it.
 *
 * Measured on GSE148488. A true single-parent loss reads an opposite homozygote at 0.1153 to
 * 0.1244 against the parent whose copy went, computed over 650,000 markers from the two parental
 * arrays with no spectrum assumed. At the null floor of 0.002 such an event scores 958 over 2,400
 * markers, comfortably past the threshold of 250. At a null of 0.028 it scores 226 and is not
 * called. The boundary is a null of 0.0253.
 *
 * Two of the three cells carrying a hand-called `del 16q23.1-tel (mat)` that this scan misses read
 * a chr16 maternal null of 0.0280 and 0.0282, with the event present in the data at 0.1096 and
 * 0.1145. They are not missed for want of markers, of which they have six times the minimum. They
 * are missed because the bar rose past what the event can clear.
 */
/**
 * The per-marker information an absence rate of `eventRate` carries against a null of `nullRate`,
 * in nats. Null when the pair cannot describe an event at all.
 *
 * Exported because the detection limit printed per site (siteVerdict.ts) is this same test read
 * backwards for the marker count. Two copies of this formula would be two places for the gate and
 * the limit it reports to drift apart.
 */
export const segmentKl = (nullRate: number, eventRate: number): number | null => {
  if (!(nullRate > 0) || !(eventRate > nullRate) || eventRate >= 1) return null
  return eventRate * Math.log(eventRate / nullRate)
    + (1 - eventRate) * Math.log((1 - eventRate) / (1 - nullRate))
}

export const canDetectLoss = (
  nullRate: number,
  eventRate: number,
  markers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
): boolean => {
  const kl = segmentKl(nullRate, eventRate)
  if (kl === null) return false
  return markers * kl >= threshold
}

export const RECIPROCAL_OVERLAP = 0.5

/**
 * The reciprocal overlap of two intervals: the smaller of the two fractions each covers of the
 * other, so neither a long interval swallowing a short one nor the reverse reads as agreement.
 *
 * The constant above has existed without this since the scan shipped, because the only code that
 * needed the test lived in the audit harnesses. `scanCopyGain` needs it to recognise a region the
 * no-call arm has already raised, so it belongs beside the threshold it is compared against.
 */
export const reciprocalOverlap = (
  aStart: number, aEnd: number, bStart: number, bEnd: number,
): number => {
  const inter = Math.min(aEnd, bEnd) - Math.max(aStart, bStart)
  if (inter <= 0) return 0
  return Math.min(inter / Math.max(1, aEnd - aStart), inter / Math.max(1, bEnd - bStart))
}

export type SegmentKind =
  /** The PARENT's alleles are missing across this region, though the DNA is present. A deletion
   *  of their copy, or the region inherited from the other parent alone. */
  | 'parental-absence'
  /** The DNA itself is not there: the array stopped calling and the intensity agrees. */
  | 'copy-loss'
  /** Extra copies: the array stopped calling and the intensity went the other way. */
  | 'copy-gain'

export interface Segment {
  /** Marker-resolution edges with their intervals, when refinement localised the event. Absent
   *  when it did not, and the window edges below are then all there is. */
  refined?: {
    startBp: number
    startLoBp: number
    startHiBp: number
    endBp: number
    endLoBp: number
    endHiBp: number
    spanBp: number
  }
  kind: SegmentKind
  chrom: string
  /** Called informative markers inside the segment. The statistic is computed in these. */
  markers: number
  absent: number
  rate: number
  startBp: number
  endBp: number
  /** Physical span. A marker count is not a resolution on an array with 1 bp to 21 kb spacing. */
  spanBp: number
  /** Log-likelihood ratio against the external null. Reported so a marginal call reads marginal. */
  score: number
  /** The rate this was scored against, and where it came from. */
  nullRate: number
  /** Which parent the change inside this window fell on, where the alleles reach it. Present only
   *  on a segment with both parents loaded and enough informative markers inside the window. */
  alleleGain?: import('./gainOrigin.ts').AlleleGain
  /** On a 'parental-absence' segment, whose allele is the one missing. The scan is run once per
   *  parent against that parent's own homozygous markers, so this is which run produced it, not an
   *  inference. Absent where only one parent is loaded: it is then the loaded parent by definition. */
  absentParent?: 'paternal' | 'maternal'
  /** Set where the OTHER parent's run called an overlapping window on this chromosome. Both
   *  parents' alleles cannot be the missing ones over one region: a single lost copy takes one
   *  parent's alleles with it, and a region genuinely missing both copies is a copy loss, which
   *  the intensity channel calls on its own. So this marks a region no parent may be named for,
   *  measured rather than assumed: 18 overlapping pairs over 31 public cells, involving 35 of 69
   *  parental-absence segments on 6 cells, and costing no hand-called event its parent. */
  contested?: boolean
  /** Mean log R across the segment less the median of the rest of its chromosome. Set on a segment
   *  the likelihood scans of otherParentLoss.ts find. A fall supports the loss and is not required;
   *  a rise of a copy state refuses the run. */
  lrrShift?: number
  /** That mean, from stretches of as many markers on the other chromosomes carrying both parents,
   *  in units of their spread (intensityNull.calibratedZ). Set where a run under the span floor of
   *  otherParentLoss.ts was put to it; undefined where the array offers too few such stretches. */
  lrrZ?: number
  /** On a run under the span floor of otherParentLoss.ts that is reported all the same: the second
   *  line that made it a finding. */
  shortBy?: 'intensity' | 'sister'
  /** An arm-level call: a whole-chromosome call this arm alone carries (wholeArms.ts). It spans the
   *  arm, and neither its centromere-side edge nor its extent inside the arm is placed. */
  arm?: 'p' | 'q'
}

/**
 * The words for a piece whose edge search did not settle (refine.ts: the ascent reached
 * SEARCH_RADIUS, or the sharpened score fell under the scan's bar, so `refined` is never set). Its
 * printed extent is the scan window that found the change, and measured on built events the true
 * edge lies outside that window as often as inside it, so no range is claimed for the edge.
 */
export const WINDOW_SAYS = 'not placed: the scan window that found the change; each true edge may lie inside or outside it'

/**
 * A segment's coordinates as they should be shown: refined edges with their intervals where the
 * event localised, window edges labelled as such where it did not.
 *
 * Never print a refined edge as a bare number. The point estimate is a median 9 markers from the
 * truth but the interval around it is a median 151 markers, and a bare coordinate claims 151x
 * more precision than the calibration supports.
 */
export function segmentCoords(sg: Segment): {
  start: number; end: number; spanBp: number; localised: boolean; interval: string
} {
  if (!sg.refined) {
    return {
      start: sg.startBp,
      end: sg.endBp,
      spanBp: sg.spanBp,
      localised: false,
      interval: sg.arm
        ? `not placed: an arm-level call on ${sg.chrom}${sg.arm}, its centromere-side edge and its extent inside the arm unmeasured`
        : WINDOW_SAYS,
    }
  }
  const r = sg.refined
  // Read in the unit the number actually lives in. A refined edge is a median 151 markers, which
  // is tens of kilobases, and printing that as "0.06 Mb" costs the reader the precision the
  // refinement bought. Kilobases below a megabase, megabases above it.
  const w = (lo: number, hi: number): string => {
    const bp = hi - lo
    return bp < 1e6 ? `${Math.round(bp / 1e3)} kb` : `${(bp / 1e6).toFixed(2)} Mb`
  }
  const a = w(r.startLoBp, r.startHiBp)
  const b = w(r.endLoBp, r.endHiBp)
  return {
    start: r.startBp,
    end: r.endBp,
    spanBp: r.spanBp,
    localised: true,
    // Both edges when they differ, one figure when they agree, since two identical numbers
    // separated by a slash reads as more precision than is being claimed.
    interval: a === b ? `+/-${a}` : `+/-${a} / +/-${b}`,
  }
}

export interface MarkerAbsence {
  chrom: string
  pos: number
  /** The parent's allele is not present here. Only markers where the parent is homozygous and
   *  the sample is called can say this; the caller supplies those and no others. */
  absent: boolean
}

/** log P(k absent of n) under a binomial with rate p, up to terms that cancel in the ratio. */
const logLike = (k: number, n: number, p: number): number => {
  if (p <= 0) return k > 0 ? -Infinity : 0
  if (p >= 1) return k < n ? -Infinity : 0
  return k * Math.log(p) + (n - k) * Math.log1p(-p)
}

/**
 * The robust null: the median per-chromosome absence rate over every chromosome EXCEPT the one
 * being scanned, floored.
 *
 * Excluding the chromosome under test is what stops a whole-chromosome event from raising the bar
 * it has to clear. Taking the median rather than the mean is what stops several events from doing
 * it collectively.
 */
export function externalNull(byChrom: Map<string, [number, number]>, exclude: string): number {
  const rates: number[] = []
  for (const [c, [n, a]] of byChrom) {
    if (c === exclude || !isAutosome(c) || n < 200) continue
    rates.push(a / n)
  }
  if (!rates.length) return NULL_FLOOR
  rates.sort((x, y) => x - y)
  const m = rates.length >> 1
  const med = rates.length % 2 ? rates[m] : (rates[m - 1] + rates[m]) / 2
  return Math.max(med, NULL_FLOOR)
}

/**
 * Scan one chromosome for segments where the parental genome is missing.
 *
 * Multiscale: windows are tried at several sizes because an event has no reason to match one, and
 * the best-scoring window at any size is the one that describes it. See the peak-picking below
 * for why that is not the same as merging everything that overlaps.
 */
export function scanChromosome(
  markers: readonly MarkerAbsence[],
  nullRate: number,
  minMarkers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
): Segment[] {
  const ms = [...markers].sort((a, b) => a.pos - b.pos)
  const n = ms.length
  if (n < minMarkers) return []

  // Prefix sums, so a window's absence count is O(1) and the scan stays linear per scale.
  const cum = new Int32Array(n + 1)
  for (let i = 0; i < n; i += 1) cum[i + 1] = cum[i] + (ms[i].absent ? 1 : 0)

  const hits: Segment[] = []
  for (let w = minMarkers; w <= n; w *= 2) {
    const step = Math.max(1, Math.floor(w / 4))
    for (let i = 0; i + w <= n; i += step) {
      const k = cum[i + w] - cum[i]
      const rate = k / w
      // Only a RAISED rate is an event. A window cleaner than the genome is not a finding.
      if (rate <= nullRate) continue
      const score = logLike(k, w, rate) - logLike(k, w, nullRate)
      if (score < threshold) continue
      hits.push({
        kind: 'parental-absence',
        chrom: ms[i].chrom,
        markers: w,
        absent: k,
        rate,
        startBp: ms[i].pos,
        endBp: ms[i + w - 1].pos,
        spanBp: ms[i + w - 1].pos - ms[i].pos,
        score,
        nullRate,
      })
    }
  }
  if (!hits.length) return []

  // One event clearing the threshold at several scales is one event, and the question is which
  // window DESCRIBES it. Taking the union of everything that overlaps is wrong: a whole-chromosome
  // window carrying a diluted version of the same event overlaps the tight one, and unioning them
  // reported a 12 Mb loss as spanning 231 Mb. So this is peak-picking, not merging. The
  // highest-scoring window wins, everything overlapping it is discarded as another view of the
  // same event, and the scan repeats on what is left.
  hits.sort((a, b) => b.score - a.score)
  const picked: Segment[] = []
  for (const h of hits) {
    if (picked.some((p) => h.startBp <= p.endBp && h.endBp >= p.startBp)) continue
    picked.push(h)
  }

  // Sharpen every kept window to marker resolution. The window edges above are a scanning
  // artefact quantised to a quarter of the window; this finds where the event actually starts and
  // stops. Done here rather than by each caller so no consumer can forget it, and it costs one
  // cumulative-sum pass over the chromosome regardless of how many segments were kept.
  const flags = new Uint8Array(n)
  for (let i = 0; i < n; i += 1) flags[i] = ms[i].absent ? 1 : 0
  const posOf = (i: number): number => ms[Math.max(0, Math.min(n - 1, i))].pos
  for (const seg of picked) {
    // Window edges back to marker indices. Binary search would be tidier; the arrays are sorted
    // and this runs once per segment, so a scan is not worth optimising.
    let a0 = 0
    while (a0 < n && ms[a0].pos < seg.startBp) a0 += 1
    let b0 = a0
    while (b0 < n && ms[b0].pos <= seg.endBp) b0 += 1
    const r = refineEdges(flags, a0, b0, nullRate, SEARCH_RADIUS, LR_DROP, threshold)
    if (!r.localised) continue
    seg.refined = {
      startBp: posOf(r.start.index),
      startLoBp: posOf(r.start.lo),
      startHiBp: posOf(r.start.hi),
      endBp: posOf(r.end.index - 1),
      endLoBp: posOf(r.end.lo - 1),
      endHiBp: posOf(r.end.hi - 1),
      spanBp: posOf(r.end.index - 1) - posOf(r.start.index),
    }
  }

  // Peak-picking ran on WINDOW coordinates, which are quantised to a quarter of a window, so one
  // event that straddles a window boundary survives as two adjacent non-overlapping hits.
  // Refinement then expands each to the true extent and they turn out to be the same event: on a
  // real array this reported a chr4 loss as 0.06-5.84 Mb plus 5.85-38.29 Mb, and refinement
  // resolved both to one region running to 42 Mb. Reporting it twice would double-count an event
  // in exactly the analysis this precision was built for, so the pick is re-run on the sharpened
  // coordinates. Segments that did not localise keep their window edges and are judged on those.
  const extent = (x: Segment): [number, number] =>
    (x.refined ? [x.refined.startBp, x.refined.endBp] : [x.startBp, x.endBp])
  const byScore = [...picked].sort((a, b) => b.score - a.score)
  const kept: Segment[] = []
  for (const h of byScore) {
    const [hs, he] = extent(h)
    if (kept.some((k) => { const [ks, ke] = extent(k); return hs <= ke && he >= ks })) continue
    kept.push(h)
  }
  return kept.sort((a, b) => extent(a)[0] - extent(b)[0])
}

/**
 * Copy-number segments: regions the array stopped genotyping, with the intensity agreeing.
 *
 * A different indicator from `scanChromosome`, and deliberately so. That one asks where a
 * PARENT's alleles are missing, which a region can do while its DNA is entirely present. This
 * asks where the DNA itself is not there, which is the copy-number question, and reads it from
 * the no-call rate: a region that is gone stops producing calls.
 *
 * Both channels are needed because both events are real and they are not the same event.
 *
 * Validated on 46 arrays. Requiring the intensity to agree takes the scan from 31 segments,
 * including a 44.9 Mb "loss" on a bulk diploid adult who cannot have one, to 17 with ZERO on any
 * of the six bulk diploid arrays. The largest surviving call is a contiguous 38 Mb loss at the
 * start of one chromosome, reaching 85% no-call against a 14% background at -1.94 log2.
 *
 * A GAIN is detected by the same machinery with the shift reversed. No segmental gain occurs
 * anywhere in the 46 arrays, so its positive class is CONSTRUCTED, by the method already used to
 * titrate the marker floor: a block of one real array spliced into another of the same series, on
 * the same platform from the same lab, so it carries genuine trisomic intensity and genuine
 * amplification artefact rather than a simulated shift. The block is taken from a chromosome this
 * tool calls as a whole-chromosome gain (0.34x to 0.41x call rate at +1.60 to +1.95 log2) and
 * spliced into the same chromosome of an array carrying no event:
 *
 *     spliced markers   span    no-call        score   verdict
 *          2,400        6.9 Mb  83% vs 12%     3,162   copy-gain
 *          4,800       14.0 Mb  82% vs 12%     6,256   copy-gain
 *          9,600       30.6 Mb  82% vs 12%    12,312   copy-gain
 *         19,200       62.8 Mb  82% vs 12%    25,007   copy-gain
 *
 * Four of four, the right direction every time, at 12.6x to 100x the threshold. The identical
 * construction with the block taken from a EUPLOID array returns nothing at all four sizes, so
 * what is measured is the gain and not the act of splicing, and the recipient unspliced returns
 * nothing on every autosome. Localisation was checked at three offsets on a 40 to 47 Mb block:
 * the reported interval lands within 3.5 Mb of the spliced one. Below the marker floor the scan
 * refuses rather than answering weakly, at 600 and at 1,200 markers.
 *
 * What that is and is not: it establishes that the direction, the threshold and the localisation
 * behave on a real gain, and it does NOT establish a false-positive rate for gains in the wild,
 * because a spliced boundary is sharper than most biological ones.
 */
/**
 * The quantile of a sample's OWN autosomal log R at which a marker counts as intensity-high.
 *
 * Chosen on measurement, not taste. Probed at 0.70, 0.80 and 0.90 against 26 hand-called gains:
 * nomination reaches 25, 24 and 24 of them, and 7, 6 and 6 of the eight the no-call channel never
 * offers at all. 0.70 is the cut that reaches the most, and the cost of being wrong is one gain
 * per step rather than a collapse.
 *
 * IT IS A QUANTILE OF THE SAMPLE AND NOT AN INTENSITY. An absolute log R cut cannot be shared:
 * a per-chromosome cohort offset is real inside one laboratory and does not transfer between them
 * (correlation -0.06 across labs on this platform), and amplification scales a cell's deviations
 * by a factor that varies cell to cell. Taking the cut from the sample's own distribution makes
 * the resulting rate self-calibrating, and the null is then the median rate over the sample's
 * other autosomes exactly as the no-call arm does it.
 */
export let GAIN_NOMINATION_QUANTILE = CHIP.GAIN_NOMINATION_QUANTILE

/**
 * Smallest span a SEGMENTAL call may claim, in base pairs.
 *
 * MIN_SEGMENT_MARKERS assumes probes are spread evenly and on this platform they are not. At the
 * array's mean density, 825,656 markers over about 3,000 Mb, 2,400 markers span roughly 8.7 Mb.
 * Inside a dense probe cluster the same 2,400 fit into a tenth of a megabase, which is 87 times
 * mean density, so the marker floor is satisfied by a window far too small to be a segmental
 * event. Measured on the 72 arrays with no hand call: five calls under 0.5 Mb, three of them at
 * the SAME chr19 locus on three unrelated arrays, which is a property of the probe layout rather
 * than of any genome.
 *
 * 1 Mb is set below the smallest event in the hand-call set, which is 3.0 Mb, rather than tuned
 * to the artefacts: it leaves a factor of three before it could cost a real region, and any window
 * holding the marker floor inside 1 Mb is at nine times mean density or more.
 */
export const MIN_SEGMENT_SPAN_BP = 1_000_000

/**
 * The same floor for a GAIN piece, which is the one the likelihood loss scans already use.
 *
 * MEASURED ON THE OPEN ROWS, 19 November, over 636 records of 391 arrays carrying 43 printed gain
 * pieces. Of the 6 printed under 3 Mb, none is right by the paper, and every one sits in a probe
 * cluster: 9.4x, 3.1x and 2.9x the genome's own markers per megabase. Of the pieces that ARE right,
 * none is under 10 Mb and every one sits at ordinary density, 0.7x to 1.7x. One of the six is on a
 * chromosome a paper states NORMAL and the other two are on arrays with no stated karyotype.
 *
 * So the floor costs nothing measurable on this corpus and removes the last false gain on the 72
 * arrays stated free of variation. It is the figure `otherParentLoss.OTHER_MIN_SPAN_BP` already
 * applies to a likelihood loss, not a new one, and it is a measured rule rather than a declared
 * limit: it rests on the six against the zero, not on a view about how small a claim may be.
 *
 * THE LOSS ARM KEEPS 1 MB. Nothing here touches it.
 *
 * The figure is written out rather than imported from `otherParentLoss`, which imports this
 * module: a value read across a cycle at module-init time is undefined half the time depending on
 * which side the bundler enters first. `segments.check.ts` pins the two to each other instead.
 */
export const MIN_GAIN_SPAN_BP = 3_000_000

/** A sample's intensity cut and the per-chromosome rates it produces, for the two intensity arms. */
export interface HighLrrProfile {
  /** The log R a marker counts past, taken from this sample's own autosomes: above it for the gain
   *  arm, below it for the loss arm. */
  cut: number
  /** chromosome -> [markers with a log R, markers past the cut], for `externalNull`. */
  byChrom: Map<string, [number, number]>
}

/**
 * The cut and the per-chromosome rates past it, derived once per sample.
 *
 * Both callers need the same numbers and neither should re-derive them: the cut is a property of
 * the whole autosome set, so computing it per chromosome would make each chromosome's null depend
 * on a different cut.
 *
 * `below` takes the tail at the other end, for `scanCopyLoss`: the quantile asked for is the cut
 * and markers UNDER it are the ones counted. With no intensity to read nothing is counted in
 * either direction, which is why the empty cut is the end of the range the comparison rejects.
 */
export function highLrrProfile(
  byChrom: ReadonlyMap<string, readonly { log2R: number | null }[]>,
  quantile = GAIN_NOMINATION_QUANTILE,
  below = false,
): HighLrrProfile {
  const all: number[] = []
  for (const ms of byChrom.values()) {
    for (const m of ms) if (m.log2R !== null) all.push(m.log2R)
  }
  const cut = all.length
    ? kthNumber(all, Math.min(all.length - 1, Math.floor(quantile * all.length)))
    : (below ? -Infinity : Infinity)
  const rates = new Map<string, [number, number]>()
  for (const [c, ms] of byChrom) {
    let n = 0
    let hi = 0
    for (const m of ms) {
      if (m.log2R === null) continue
      n += 1
      if (below ? m.log2R < cut : m.log2R > cut) hi += 1
    }
    rates.set(c, [n, hi])
  }
  return { cut, byChrom: rates }
}

/**
 * The windows the NO-CALL channel proposes, before any gate sees them.
 *
 * Exported, and `scanCopyNumber` below calls it, because the per-site verdict has to attribute a
 * miss to the nominator or to the gate (siteVerdict.ts) and two copies of a nominator could not
 * settle that question.
 */
export const noCallWindows = (
  markers: readonly { chrom: string; pos: number; called: boolean }[],
  nullNoCall: number,
  minMarkers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
): Segment[] => scanChromosome(
  markers.map((m) => ({ chrom: m.chrom, pos: m.pos, absent: !m.called })),
  nullNoCall, minMarkers, threshold,
)

/** The windows the LOW-INTENSITY channel proposes, before any gate. See `noCallWindows`. */
export const lowIntensityWindows = (
  markers: readonly { chrom: string; pos: number; log2R: number | null }[],
  nullLowRate: number,
  cut: number,
  minMarkers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
): Segment[] => scanChromosome(
  markers.map((m) => ({ chrom: m.chrom, pos: m.pos,
    absent: m.log2R !== null && m.log2R < cut })),
  nullLowRate, minMarkers, threshold,
)

/**
 * Segmental GAINS, nominated on intensity instead of on the no-call indicator.
 *
 * WHY THIS EXISTS SEPARATELY FROM `scanCopyNumber`. That function nominates every candidate from
 * the no-call channel, which an extra copy barely moves: measured per-marker information about a
 * real gain is 0.0003 to 0.009 there against 0.08 to 0.50 for intensity. Inside the gains the
 * no-call scan does find, the array has stopped calling 74% to 99% of markers against an array
 * baseline near 40%, which is amplification damage; inside the gains it never nominates the
 * no-call rate is 40% to 58%, barely over that baseline, which is what a third copy produces.
 * So the no-call arm is a damage detector and the gains that are real biology were never offered
 * to the gate at all. Of 26 hand-called gains it loses 8 to nomination and 0 to the gate.
 *
 * Kept as its own function so `scanCopyNumber` is untouched and the LOSS arm is identical by
 * construction rather than by measurement. The flag here counts markers whose intensity is HIGH,
 * which a lost copy cannot produce: 0 of 67 hand-called losses are nominated by it at any cut
 * tested, so the two arms cannot interfere.
 *
 * THE GATE STILL APPLIES AND IS NOT CIRCULAR. The flag fires on a heavy UPPER TAIL of log R; the
 * gate asks that the window's MEDIAN moved by `gainShift`. A region whose tail is fat because the
 * array is noisy there satisfies the first and fails the second.
 *
 * `already` are segments the no-call arm raised. A window reciprocally overlapping one of them is
 * the same event seen twice and is dropped, not reported again.
 */
export function scanCopyGain(
  markers: readonly { chrom: string; pos: number; log2R: number | null; baf?: number | null }[],
  nullHighRate: number,
  genomeLrr: number,
  profile: HighLrrProfile,
  already: readonly Segment[] = [],
  /** Median off-pole share of the cell's reference chromosomes. NaN withholds every piece here:
   *  see parentage.GAIN_OFF_POLE_MIN. */
  offPoleReference = NaN,
  minMarkers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
  gainShift = SEGMENT_LRR_SHIFT * GAIN_SHIFT_FRACTION,
): Segment[] {
  const ms = [...markers].sort((a, b) => a.pos - b.pos)
  const hits = scanChromosome(
    ms.map((m) => ({ chrom: m.chrom, pos: m.pos,
      absent: m.log2R !== null && m.log2R > profile.cut })),
    nullHighRate, minMarkers, threshold,
  )
  const out: Segment[] = []
  for (const h of hits) {
    const inside = ms.filter((m) => m.pos >= h.startBp && m.pos <= h.endBp && m.log2R !== null)
      .map((m) => m.log2R as number)
    if (!inside.length) continue
    // A segmental call has to span enough to be segmental, measured on what it reports, and a gain
    // has to span what a gain that was ever right spans. See MIN_GAIN_SPAN_BP.
    if (segmentCoords(h).spanBp < MIN_GAIN_SPAN_BP) continue
    const delta = kthNumber(inside, inside.length >> 1) - genomeLrr
    if (delta < gainShift) continue
    // TWO DIFFERENT ALLELES OVER THE SAME STRETCH, which one homologue at twice the intensity does
    // not have. The same test the whole-chromosome arm applies, on this window's own markers, and
    // with the same bound: a step no larger than one extra copy is not asked, because an isodisomic
    // third copy carries one allele too. See parentage.GAIN_OFF_POLE_MIN and ONE_EXTRA_COPY_MAX.
    if (delta >= ONE_EXTRA_COPY_MAX) {
      const bafs = ms.filter((m) => m.pos >= h.startBp && m.pos <= h.endBp
        && m.baf !== null && m.baf !== undefined && Number.isFinite(m.baf)).map((m) => m.baf as number)
      const off = bafs.filter((v) => v >= OFF_POLE_LO && v <= OFF_POLE_HI).length
      if (!keepsOffPole(offPoleAgainst({ off, n: bafs.length }, offPoleReference).ratio)) continue
    }
    const dup = already.some((s) => s.chrom === h.chrom && reciprocalOverlap(
      h.startBp, h.endBp, s.startBp, s.endBp) >= RECIPROCAL_OVERLAP)
    if (dup) continue
    out.push({ ...h, kind: 'copy-gain' })
  }
  return out
}

/**
 * Segmental LOSSES, nominated on intensity instead of on the no-call indicator.
 *
 * THE SAME DEFECT THE GAIN ARM WAS BUILT FOR, in the other direction. `scanCopyNumber` nominates
 * every candidate from the no-call channel and only then asks the intensity to agree, so a loss
 * whose DNA is gone while the array keeps genotyping is never offered to the gate at any depth. The
 * gain arm above records what that cost on gains; this is the loss side of it. Written as the
 * mirror of `scanCopyGain` in every part, so neither arm is the other's special case:
 *
 *     nomination   markers under the cut            against markers over it
 *     the cut      1 - GAIN_NOMINATION_QUANTILE     against GAIN_NOMINATION_QUANTILE
 *     the gate     median delta <= -SEGMENT_LRR_SHIFT   against >= that times log2(3/2)
 *     the span     MIN_SEGMENT_SPAN_BP              against MIN_GAIN_SPAN_BP
 *
 * THE CUT IS INHERITED AND NOT MEASURED HERE. 0.70 was probed on 26 hand-called gains; its
 * complement has had no such probe on losses, and running one to choose it would be a cut fitted to
 * the calls it recovers. So it is the complement, stated in advance, and left alone:
 * `web/src/LOSS-ARM-3.19-rule.md`. Each direction flags about 30% of a sample's reference markers
 * by construction, which is what makes the two nulls comparable.
 *
 * THE GATE STILL APPLIES AND IS NOT CIRCULAR. The flag fires on a heavy LOWER TAIL of log R; the
 * gate asks that the window's MEDIAN fell by a whole copy. A region whose tail is fat because the
 * array is noisy there satisfies the first and fails the second.
 *
 * WHAT IT DOES NOT REACH, since the gate is unchanged: a piece whose median over its reported window
 * has not fallen a whole copy, which this refuses exactly as the no-call arm does. The
 * whole-chromosome arm asks less (`parentage.COPY_SHIFT_FLOOR`, with a calibrated z), because a
 * whole chromosome is not a window probe density can manufacture. How much this arm adds is not
 * predicted here: the defect is a property of the nominator, and its size is for the constructed
 * intensity-only losses to measure.
 *
 * No allele-side test is asked. The gain arm's off-pole test separates a third copy from one
 * doubled homologue, a question the loss direction does not have; its analogue would be a
 * homozygosity statistic, which is a build and not a bar.
 *
 * `already` are the segments the other arms raised. A window reciprocally overlapping one of them on
 * the same chromosome is the same event seen twice and is dropped, not reported again.
 */
export function scanCopyLoss(
  markers: readonly { chrom: string; pos: number; log2R: number | null }[],
  nullLowRate: number,
  genomeLrr: number,
  profile: HighLrrProfile,
  already: readonly Segment[] = [],
  minMarkers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
  shift = SEGMENT_LRR_SHIFT,
): Segment[] {
  const ms = [...markers].sort((a, b) => a.pos - b.pos)
  const hits = lowIntensityWindows(ms, nullLowRate, profile.cut, minMarkers, threshold)
  const out: Segment[] = []
  for (const h of hits) {
    const inside = ms.filter((m) => m.pos >= h.startBp && m.pos <= h.endBp && m.log2R !== null)
      .map((m) => m.log2R as number)
    if (!inside.length) continue
    // THE SPAN TESTED IS THE ONE REPORTED, as on the no-call arm: refinement can narrow a window of
    // several megabases to a tenth of one, and the claim is what has to clear the floor.
    if (segmentCoords(h).spanBp < MIN_SEGMENT_SPAN_BP) continue
    const delta = kthNumber(inside, inside.length >> 1) - genomeLrr
    if (delta > -shift) continue
    const dup = already.some((s) => s.chrom === h.chrom && reciprocalOverlap(
      h.startBp, h.endBp, s.startBp, s.endBp) >= RECIPROCAL_OVERLAP)
    if (dup) continue
    out.push({ ...h, kind: 'copy-loss' })
  }
  return out
}

export function scanCopyNumber(
  markers: readonly { chrom: string; pos: number; called: boolean; log2R: number | null }[],
  nullNoCall: number,
  genomeLrr: number,
  minMarkers = MIN_SEGMENT_MARKERS,
  threshold = SEGMENT_LRT,
  shift = SEGMENT_LRR_SHIFT,
  gainShift = shift * GAIN_SHIFT_FRACTION,
): Segment[] {
  const ms = [...markers].sort((a, b) => a.pos - b.pos)
  const hits = noCallWindows(ms, nullNoCall, minMarkers, threshold)
  const out: Segment[] = []
  for (const h of hits) {
    const inside = ms.filter((m) => m.pos >= h.startBp && m.pos <= h.endBp
      && m.log2R !== null).map((m) => m.log2R as number)
    if (!inside.length) continue
    const delta = kthNumber(inside, inside.length >> 1) - genomeLrr
    // Without this the scan reports regions the array merely failed on. Measured: the rejected
    // ones carry -0.72 to +0.38, the kept ones -0.97 to -1.94.
    //
    // A segmental call has to span enough to be segmental: see MIN_SEGMENT_SPAN_BP. This arm needs
    // the floor as much as the gain arm does, and for a reason created here: the dense-probe
    // windows were always nominated and the old symmetric gate rejected them on intensity, so
    // lowering the gain side to log2(3/2) is what let them through. Three such calls, at 0.1 Mb,
    // 0.3 Mb and under 0.05 Mb, two of them at one chr19 locus.
    //
    // THE SPAN TESTED IS THE ONE REPORTED. Refinement narrows a window to marker-resolution edges
    // and `segmentCoords` is what every caller prints, so a window of several megabases can claim
    // a tenth of one. Gating the searched window instead of the claim left all three artefacts in
    // place and looked like the floor having no effect.
    if (segmentCoords(h).spanBp < MIN_SEGMENT_SPAN_BP) continue
    // THE TWO ARMS ASK DIFFERENT MAGNITUDES, because the events are different sizes: see
    // GAIN_SHIFT_FRACTION. A symmetric test here refused four real gains at 0.815 to 0.998. They
    // ask different spans too: see MIN_GAIN_SPAN_BP.
    if (delta >= gainShift) {
      if (segmentCoords(h).spanBp >= MIN_GAIN_SPAN_BP) out.push({ ...h, kind: 'copy-gain' })
    }
    else if (delta <= -shift) out.push({ ...h, kind: 'copy-loss' })
  }
  return out
}

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  MIN_SEGMENT_MARKERS = p.MIN_SEGMENT_MARKERS
  NULL_FLOOR = p.NULL_FLOOR
  SEGMENT_LRT = p.SEGMENT_LRT
  SEGMENT_LRR_SHIFT = p.SEGMENT_LRR_SHIFT
  GAIN_NOMINATION_QUANTILE = p.GAIN_NOMINATION_QUANTILE
  SEGMENT_GAIN_SHIFT = SEGMENT_LRR_SHIFT * GAIN_SHIFT_FRACTION
})
