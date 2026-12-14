/**
 * 3.21. A STATED VERDICT FOR EVERY SITE ASKED ABOUT, so a site the tool cannot see is never
 * reported as a site with nothing on it.
 *
 * The problem this exists to remove. A caller asks about a cut locus; the scan returns no segment
 * there; the output says nothing. Four different facts produce that same silence: the array was
 * unreadable, the array was readable but could not have resolved an event of that size at that
 * place, an event was found and could not be localised, or there genuinely is no event. Only the
 * last is the absence a reader takes it for. The measurement behind 3.23 is why this matters and
 * not a nicety: 27.5% of published whole losses on this material carry no intensity deficit at
 * all, so a silent nothing is, more often than not, the tool failing to see rather than the
 * genome being intact.
 *
 * The detection limit is not a new model. It is the scan's own likelihood test read backwards:
 * `canDetectLoss` asks whether `markers * kl >= threshold` for the markers on hand, and
 * `markersNeededForLoss` asks the smallest marker count that would satisfy it. Both call
 * `segmentKl`, so the limit printed here cannot drift away from the gate that produced it.
 *
 * Megabases are then only the marker count divided by this array's own local informative density,
 * which is why the limit is per array and per site rather than a constant.
 */
import {
  MIN_SEGMENT_MARKERS, MIN_SEGMENT_SPAN_BP, SEGMENT_LRT, segmentKl, segmentCoords, type Segment,
} from './segments.ts'

/**
 * A window a nominator proposed on this chromosome, before any gate saw it.
 *
 * WHY THE VERDICT NEEDS THESE AND NOT THE SEGMENTS ALONE. Item 3.20 split 1440 constructed losses
 * into 1422 lost at nomination, 16 at the gate, 0 downstream and 2 called. A verdict read from the
 * surviving segments cannot tell those apart, and they call for opposite responses: item 3.23
 * measured the loss gate's threshold as not the cause of the misses, so a reader who takes a
 * nomination failure for a gate refusal tunes the half of the scan that was never asked.
 */
export interface Nomination {
  /** The proposed window, as the nominator returned it. */
  window: Segment
  /** Which channel proposed it. */
  channel: 'no-call' | 'low-intensity'
  /** Median log2 ratio inside the window less the genome median. NaN where no marker inside it
   *  carries an intensity reading, which is itself a reason the gate could not test it. */
  deltaLrr: number
  /** The deficit the gate required of `deltaLrr`, as the positive shift the scan was given. */
  shift: number
}

/**
 * How near a called edge must sit to a cut before the cut is named as its cause.
 *
 * One megabase, and it is a reporting tolerance rather than a measured one: the refinement
 * intervals this is compared against are themselves megabase-scale on amplified single cells, so a
 * tighter number would claim a precision the edges do not carry. A caller with narrower intervals
 * can pass its own.
 */
export const CUT_EDGE_TOLERANCE_BP = 1_000_000

/** The window each side of a site that local marker density is measured over. */
export const DENSITY_WINDOW_BP = 10_000_000

export type SiteVerdict =
  /** A called edge sits within tolerance of the site. */
  | { kind: 'attributable'; segment: Segment; edgeBp: number; offBp: number }
  /** A change covers the site, but its nearest edge is further away than the tolerance. */
  | { kind: 'edge-elsewhere'; segment: Segment; edgeBp: number; offBp: number }
  /**
   * A change covers the site and no edge can be attributed to it: either a segment refinement
   * placed no edge on, or a whole-chromosome call, which has no edge inside the chromosome at all.
   */
  | { kind: 'not-localised'; segment?: Segment; whole?: 'loss' | 'gain' }
  /**
   * A window covering the site WAS proposed and the gate refused it.
   *
   * Kept apart from the two kinds below because a proposal made and refused is a different fact
   * from a proposal never made, and 3.20 measured the second as 89 times the commoner.
   */
  | { kind: 'gate-declined'; nomination: Nomination; spanBp: number; minSpanBp: number
      centred: boolean }
  /** Nothing found, and this array could not have resolved an event here. */
  | { kind: 'below-limit'; markersNeeded: number | null; limitBp: number | null
      nullRate: number; eventRate: number; centred: boolean }
  /**
   * Nothing found, and this array could have resolved one down to the stated size. This is the
   * only outcome that is evidence of absence, and it is separated from 'below-limit' for that
   * reason: collapsing the two would report an array's blindness as a clean result.
   */
  | { kind: 'none-detectable'; markersNeeded: number | null; limitBp: number | null
      centred: boolean }
  /** The array was refused, so the question cannot be put to it. */
  | { kind: 'not-readable'; reason: string }

/**
 * The smallest number of called informative markers at which a loss of the given event rate would
 * clear the scan's likelihood threshold against the given null. The inverse of `canDetectLoss`.
 */
export function markersNeededForLoss(
  nullRate: number,
  eventRate: number,
  threshold = SEGMENT_LRT,
): number | null {
  const kl = segmentKl(nullRate, eventRate)
  if (kl === null || !(kl > 0)) return null
  return Math.ceil(threshold / kl)
}

/**
 * Called informative markers per base pair within `DENSITY_WINDOW_BP` of the site, falling back to
 * the whole chromosome when the window holds too few to measure. Returns null when neither does.
 */
export function localDensity(
  posBp: number,
  informativePos: readonly number[],
  windowBp = DENSITY_WINDOW_BP,
): number | null {
  if (informativePos.length < 2) return null
  const lo = posBp - windowBp
  const hi = posBp + windowBp
  const near = informativePos.filter((p) => p >= lo && p <= hi)
  if (near.length >= 2) {
    const span = Math.max(...near) - Math.min(...near)
    if (span > 0) return near.length / span
  }
  const span = Math.max(...informativePos) - Math.min(...informativePos)
  if (span > 0) return informativePos.length / span
  return null
}

/** The nearest refined edge of a segment to a position, or null when refinement placed none. */
const nearestEdge = (sg: Segment, posBp: number): number | null => {
  const c = segmentCoords(sg)
  // Only a REFINED edge may be attributed. A window edge is where the scan stopped looking, not
  // where the genome broke, and segmentCoords returns one in that field either way.
  if (!c.localised) return null
  let best = c.start
  for (const e of [c.start, c.end]) if (Math.abs(e - posBp) < Math.abs(best - posBp)) best = e
  return best
}

/**
 * One targeted site, read by both questions the product puts to it.
 *
 * TWO READINGS AND NOT ONE, because they are different questions and a reader who sees only one
 * will take a silence for an answer. `verdict` says whether a change this run CALLED can be
 * attributed to the site, which is what the shipped window scan can say. `reading` measures the
 * site's own dosage whether or not anything was called or even proposed there.
 */
export interface SiteReading {
  chrom: string
  posBp: number
  /** The shipped window scan's verdict at this site, in words. */
  verdict: string
  /** Its kind, so a scored run can group sites without parsing the words. */
  verdictKind: SiteVerdict['kind']
  /**
   * The log-likelihood ratio of the called change covering this site, where one covers it, and
   * null where nothing was called. Null is NOT a score of zero: a scan that proposed nothing and a
   * scan that proposed and refused are different facts, and `verdictKind` keeps them apart.
   */
  verdictScore: number | null
  /** The cut ladder's reading at this site, in words, with every caveat it carries. */
  reading: string
  /** Every rung of that ladder, so a scored run can band them without re-reading the array. */
  cut: import('./cutLadder.ts').CutReading
  /** What the absolute ruler makes of the most extreme rung's level, where a ruler was had. */
  copies: import('./copyRuler.ts').CopyReading | null
}

export function siteVerdict(input: {
  chrom: string
  posBp: number
  segments: readonly Segment[]
  /** Set when the array was refused; its text is reported verbatim. */
  notReadable?: string
  /**
   * The windows this chromosome's nominators proposed, before any gate.
   *
   * Required rather than optional: a caller that had not recorded them would be answered as a
   * chromosome where nothing was proposed, which is the collapse this field exists to prevent.
   */
  nominated: readonly Nomination[]
  /** This chromosome's whole-chromosome call, which lives on the chromosome row and not in
   *  `segments`, so a verdict read from the segments alone would miss it. */
  wholeChrom?: 'loss' | 'gain'
  /**
   * Whether the copy reference the intensity was centred on is an undisturbed majority of this
   * array's chromosomes.
   *
   * A THIRD REASON A SITE CAN READ AS NOTHING, and neither nomination nor the gate. The scan
   * centres on the largest group of chromosome medians, and on a cell where most autosomes are
   * lost that group IS the losses: measured as a distortion toward zero of +0.17 to +0.43 log2 on
   * 5 of 6 arrays at a loss burden of 0.45 or more. Required rather than optional for the reason
   * `nominated` is: a caller that had not established it would be answered as though it had.
   */
  copyCentred: boolean

  /** This chromosome's absence null, as `externalNull` measures it. */
  nullRate: number
  /** The absence rate a true single-parent loss reads here. Measured 0.1153 to 0.1244 on GSE148488. */
  eventRate: number
  /** Positions of this chromosome's called informative markers, for the megabase conversion. */
  informativePos?: readonly number[]
  minMarkers?: number
  threshold?: number
  toleranceBp?: number
}): SiteVerdict {
  const {
    chrom, posBp, segments, notReadable, nominated, wholeChrom, copyCentred, nullRate, eventRate,
    informativePos,
    minMarkers = MIN_SEGMENT_MARKERS, threshold = SEGMENT_LRT,
    toleranceBp = CUT_EDGE_TOLERANCE_BP,
  } = input

  if (notReadable) return { kind: 'not-readable', reason: notReadable }

  const here = segments.filter((s) => s.chrom === chrom)

  // An edge within tolerance outranks everything: it is the only outcome that names a cause.
  let bestEdge: { sg: Segment; edgeBp: number; offBp: number } | null = null
  for (const sg of here) {
    const e = nearestEdge(sg, posBp)
    if (e === null) continue
    const off = Math.abs(e - posBp)
    if (!bestEdge || off < bestEdge.offBp) bestEdge = { sg, edgeBp: e, offBp: off }
  }
  if (bestEdge && bestEdge.offBp <= toleranceBp) {
    return { kind: 'attributable', segment: bestEdge.sg, edgeBp: bestEdge.edgeBp, offBp: bestEdge.offBp }
  }

  // A WHOLE-CHROMOSOME CALL COVERS EVERY SITE ON IT. It is recorded on the chromosome row rather
  // than in `segments`, so a verdict read from the segments alone answered a called whole loss as
  // nothing found, contradicting the chromosome table beside it.
  if (wholeChrom) return { kind: 'not-localised', whole: wholeChrom }

  const covering = here.filter((s) => {
    const c = segmentCoords(s)
    return posBp >= c.start && posBp <= c.end
  })
  const unplaced = covering.find((s) => !segmentCoords(s).localised)
  if (unplaced) return { kind: 'not-localised', segment: unplaced }
  // A CHANGE THAT WAS CALLED OVER THE SITE OUTRANKS A PROPOSAL REFUSED AT IT: the first is a
  // change this run reports, the second is one it does not.
  if (covering.length && bestEdge) {
    return { kind: 'edge-elsewhere', segment: bestEdge.sg, edgeBp: bestEdge.edgeBp, offBp: bestEdge.offBp }
  }

  const declined = nominated.find((n) => {
    if (n.window.chrom !== chrom) return false
    const c = segmentCoords(n.window)
    return posBp >= c.start && posBp <= c.end
  })
  if (declined) {
    return { kind: 'gate-declined', nomination: declined, centred: copyCentred,
      spanBp: segmentCoords(declined.window).spanBp, minSpanBp: MIN_SEGMENT_SPAN_BP }
  }

  if (bestEdge) {
    return { kind: 'edge-elsewhere', segment: bestEdge.sg, edgeBp: bestEdge.edgeBp, offBp: bestEdge.offBp }
  }

  const needed = markersNeededForLoss(nullRate, eventRate, threshold)
  const dens = informativePos ? localDensity(posBp, informativePos) : null
  const limitBp = needed !== null && dens !== null && dens > 0 ? Math.ceil(needed / dens) : null
  // The array is blind here when the markers it would need exceed the markers the scan is allowed
  // to use, or when the event cannot clear the threshold at any marker count.
  const blind = needed === null || needed > minMarkers
  return blind
    ? { kind: 'below-limit', markersNeeded: needed, limitBp, nullRate, eventRate,
      centred: copyCentred }
    : { kind: 'none-detectable', markersNeeded: needed, limitBp, centred: copyCentred }
}

const mb = (bp: number | null): string =>
  bp === null ? 'not measurable here' : `${(bp / 1_000_000).toFixed(1)} Mb`

/** Said after any verdict that reports no change at a site on an array with no centre to read
 *  against, because such a verdict is not a reading of the site in either direction. */
const UNCENTRED = ' This array has no undisturbed majority of chromosomes to centre its intensity '
  + 'on, so the level these readings were measured against includes the changed chromosomes '
  + 'themselves. A reading taken against it cannot settle this site either way.'

const centring = (v: { centred: boolean }): string => (v.centred ? '' : UNCENTRED)

/** One sentence a reader sees. Never empty, which is the point of the whole file. */
export function verdictText(v: SiteVerdict): string {
  switch (v.kind) {
    case 'attributable':
      return `a called edge lies ${mb(v.offBp)} from this site, so the change is attributable here.`
    case 'edge-elsewhere':
      return `a change was called on this chromosome, but its nearest edge is ${mb(v.offBp)} away, `
        + 'which is too far to attribute to this site.'
    case 'not-localised':
      return v.whole
        ? `this whole chromosome is called a copy ${v.whole}, so the change covers this site and `
          + 'has no edge inside the chromosome that could be attributed to it.'
        : 'a change covers this site and refinement placed no edge, so no edge can be '
          + 'attributed to it.'
    case 'gate-declined': {
      const n = v.nomination
      const chan = n.channel === 'no-call' ? 'the no-call channel' : 'the low-intensity channel'
      const why = v.spanBp < v.minSpanBp
        ? `its span of ${mb(v.spanBp)} is under the ${mb(v.minSpanBp)} a segmental call must cover`
        : !Number.isFinite(n.deltaLrr)
          ? 'no marker inside it carries an intensity reading, so the gate had nothing to test'
          : n.deltaLrr > 0
            ? `the intensity inside it reads ${n.deltaLrr.toFixed(3)} above the genome median, `
              + `where a lost copy has to read ${(-n.shift).toFixed(3)} below it`
            : n.deltaLrr > -n.shift
              ? `the intensity inside it reads ${n.deltaLrr.toFixed(3)} against the genome median, `
                + `short of the ${(-n.shift).toFixed(3)} the gate requires`
              : 'it cleared the span floor and the intensity bar, and was dropped after both as a '
                + 'region another call already covers'
      return `${chan} proposed a change covering this site and the gate refused it: ${why}. The `
        + 'proposal was made here, so the refusal is the gate\'s.' + centring(v)
    }
    case 'below-limit':
      return 'no change was called here, and this array could not have resolved one: it would need '
        + `${v.markersNeeded === null ? 'more informative markers than any window holds' : `${v.markersNeeded} informative markers`}`
        + `${v.limitBp === null ? '' : `, about ${mb(v.limitBp)} at the marker density here`}`
        + '. No window covering this site was proposed, so the gate was never asked. This is '
        + 'not evidence of absence.' + centring(v)
    case 'none-detectable':
      return (v.limitBp === null
        ? 'no change was called here, and the size this array could have resolved cannot be '
          + 'measured at this site, so what a negative covers here is unknown.'
        : `no change was called here, and this array could have resolved one down to about `
          + `${mb(v.limitBp)}. Below that size this site is untested.`)
        + ' No window covering this site was proposed, so the gate was never asked.' + centring(v)
    case 'not-readable':
      return `this array was refused, so no question can be put to this site: ${v.reason}`
  }
}
