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
  MIN_SEGMENT_MARKERS, SEGMENT_LRT, segmentKl, segmentCoords, type Segment,
} from './segments.ts'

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
  /** A change covers the site and refinement placed no edge, so no edge can be attributed. */
  | { kind: 'not-localised'; segment: Segment }
  /** Nothing found, and this array could not have resolved an event here. */
  | { kind: 'below-limit'; markersNeeded: number | null; limitBp: number | null; nullRate: number; eventRate: number }
  /**
   * Nothing found, and this array could have resolved one down to the stated size. This is the
   * only outcome that is evidence of absence, and it is separated from 'below-limit' for that
   * reason: collapsing the two would report an array's blindness as a clean result.
   */
  | { kind: 'none-detectable'; markersNeeded: number | null; limitBp: number | null }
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

export function siteVerdict(input: {
  chrom: string
  posBp: number
  segments: readonly Segment[]
  /** Set when the array was refused; its text is reported verbatim. */
  notReadable?: string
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
    chrom, posBp, segments, notReadable, nullRate, eventRate, informativePos,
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

  const covering = here.filter((s) => {
    const c = segmentCoords(s)
    return posBp >= c.start && posBp <= c.end
  })
  const unplaced = covering.find((s) => !segmentCoords(s).localised)
  if (unplaced) return { kind: 'not-localised', segment: unplaced }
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
    ? { kind: 'below-limit', markersNeeded: needed, limitBp, nullRate, eventRate }
    : { kind: 'none-detectable', markersNeeded: needed, limitBp }
}

const mb = (bp: number | null): string =>
  bp === null ? 'not measurable here' : `${(bp / 1_000_000).toFixed(1)} Mb`

/** One sentence a reader sees. Never empty, which is the point of the whole file. */
export function verdictText(v: SiteVerdict): string {
  switch (v.kind) {
    case 'attributable':
      return `a called edge lies ${mb(v.offBp)} from this site, so the change is attributable here.`
    case 'edge-elsewhere':
      return `a change was called on this chromosome, but its nearest edge is ${mb(v.offBp)} away, `
        + 'which is too far to attribute to this site.'
    case 'not-localised':
      return 'a change covers this site and refinement placed no edge, so no edge can be '
        + 'attributed to it.'
    case 'below-limit':
      return 'no change was called here, and this array could not have resolved one: it would need '
        + `${v.markersNeeded === null ? 'more informative markers than any window holds' : `${v.markersNeeded} informative markers`}`
        + `${v.limitBp === null ? '' : `, about ${mb(v.limitBp)} at the marker density here`}`
        + '. This is not evidence of absence.'
    case 'none-detectable':
      return v.limitBp === null
        ? 'no change was called here, and the size this array could have resolved cannot be '
          + 'measured at this site, so what a negative covers here is unknown.'
        : `no change was called here, and this array could have resolved one down to about `
          + `${mb(v.limitBp)}. Below that size this site is untested.`
    case 'not-readable':
      return `this array was refused, so no question can be put to this site: ${v.reason}`
  }
}
