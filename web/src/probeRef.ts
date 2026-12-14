/**
 * The per-probe reference: the cohort's own median intensity at every probe, subtracted probe by
 * probe.
 *
 * WHAT IT BUYS, MEASURED. 100% against 76.9% recall on the hand-called set at the large end, and
 * intensity nomination on the same losses doubles, 4 of 136 to 11 of 136, while the rate at uncut
 * coordinates goes 1.0% to 2.2%: the ratio improves from 2.9 to 3.7. It uses no truth of any kind.
 *
 * WHY IT CANNOT BE SKIPPED AT ANY SPAN. Probe-specific bias on this platform is a STATIC, SPATIALLY
 * CORRELATED FIELD of sd 0.37 log2, exceeding 0.3 on 36% of probes, which is as large as the
 * one-copy step the detector is hunting. A field like that does NOT average down with span: a run
 * of biased probes reads exactly like a segment to anything walking along a chromosome. Measured,
 * the scatter reduction RISES with span, 9.8% at 26 markers to 15.1% at 1,390, and removing the
 * field moves the noise exponent toward independence, -0.391 to -0.397. An earlier prediction that
 * the reference matters most at small spans is withdrawn: it matters everywhere.
 *
 * THE REFERENCE MUST STAND FOR TWO COPIES AT EVERY PROBE, or it removes the signal with the bias:
 *   autosomes  the median over every array, each centred on its own autosomal median first, so only
 *              probe-specific bias survives and an event carried by a minority of cells does not.
 *   chrX       the median over arrays carrying NO Y, which have two copies of X. Applied to every
 *              array, so a Y-bearing cell's chrX still reads one copy below it. A sex-matched chrX
 *              reference would read it as two and the one copy would vanish.
 *   chrY       no two-copy material exists anywhere, so the median is over Y-bearing arrays, which
 *              carry ONE copy, and chrY is shifted onto the two-copy level at the point of use.
 *
 * DID IT SWALLOW A SHARED REAL LOSS? The cuts in this material are not random coordinates: a
 * handful are targeted in hundreds of cells, so a real loss shared by many of them would sit in the
 * cohort median and be subtracted away. `sharedLoss` reports the reference's own value at any set of
 * coordinates. Measured at the two most heavily targeted, the reference reads about -0.014 at one
 * and -0.009 at the other, which is a thirtieth of a copy: nothing was swallowed. That check is a
 * measurement and not a gate, and it has to be re-run on any new cohort.
 *
 * Self-check: node --experimental-strip-types src/probeRef.check.ts
 */
import { LEVEL_ONE, LEVEL_TWO } from './copyRuler.ts'
import type { CnMarker } from './cutLadder.ts'

/** One chromosome's reference, in position order. Parallel arrays rather than a map from probe id:
 *  the detector reads a chromosome's markers in position order anyway, so a merge join costs one
 *  pass and no hashing, and the whole reference is 8 MB instead of 80. */
export interface ChromReference {
  pos: Int32Array
  med: Float32Array
}

export type ProbeReference = ReadonlyMap<string, ChromReference>

/** How much a chrY reading has to rise to sit on the two-copy level, the chrY reference being one
 *  copy. Not used for autosomal work and never as a floor: chrY in a no-Y cell reads -0.87 where a
 *  real autosomal near-nullisomy reads -1.82, a full copy apart. */
export const chrYLift = (): number => LEVEL_TWO - LEVEL_ONE

/**
 * Parse the reference from the three-column table the cohort pass writes: chromosome, position,
 * median. Lines out of position order within a chromosome are sorted; a duplicate position keeps
 * the first, because a second value for one probe is not a thing the table can mean.
 */
export function parseReference(text: string): ProbeReference {
  const rows = new Map<string, { pos: number; med: number }[]>()
  for (const line of text.split('\n')) {
    if (!line || line.startsWith('#') || line.startsWith('chrom')) continue
    const f = line.split('\t')
    if (f.length < 3) continue
    const pos = Number(f[1])
    const med = Number(f[2])
    if (!Number.isFinite(pos) || !Number.isFinite(med)) continue
    const c = f[0].replace(/^chr/, '')
    const a = rows.get(c) ?? []
    a.push({ pos, med })
    rows.set(c, a)
  }
  const out = new Map<string, ChromReference>()
  for (const [c, a] of rows) {
    a.sort((x, y) => x.pos - y.pos)
    const pos = new Int32Array(a.length)
    const med = new Float32Array(a.length)
    let k = 0
    for (const r of a) {
      if (k && pos[k - 1] === r.pos) continue
      pos[k] = r.pos
      med[k] = r.med
      k++
    }
    out.set(c, { pos: pos.subarray(0, k), med: med.subarray(0, k) })
  }
  return out
}

/** Write the reference back out in the form parseReference reads, for the cohort pass. */
export function formatReference(ref: ProbeReference): string {
  const out: string[] = ['chrom\tpos\tmed']
  for (const [c, r] of ref) {
    for (let i = 0; i < r.pos.length; i++) out.push(`${c}\t${r.pos[i]}\t${r.med[i].toFixed(5)}`)
  }
  return out.join('\n')
}

/**
 * Spread of the per-probe bias field over the autosomes, in log2.
 *
 * A PROPERTY OF THE COHORT AND NOT OF ANY ONE ARRAY, which is why it is read from the reference
 * rather than from a sample: a single array cannot tell its own probe bias from its own copy
 * number, because both are a shift at a probe. Measured on this platform it runs 0.37, and the
 * field is static and spatially correlated, so it does NOT average down as a span grows. That is
 * the whole reason a per-probe subtraction is worth its cost.
 */
export function biasSpread(ref: ProbeReference): number {
  let n = 0
  let sum = 0
  let sq = 0
  for (const [c, r] of ref) {
    if (!/^\d+$/.test(c)) continue
    for (const v of r.med) {
      if (!Number.isFinite(v)) continue
      n++
      sum += v
      sq += v * v
    }
  }
  return n > 1 ? Math.sqrt(Math.max(0, sq / n - (sum / n) ** 2)) : NaN
}

export interface Referenced {
  markers: CnMarker[]
  /** Markers whose probe the reference does not carry. They keep their raw reading. */
  unreferenced: number
}

/**
 * Subtract the reference from one chromosome's markers, by position.
 *
 * A marker the reference does not carry keeps its raw value and is counted: a reference built on
 * another chip's grid would otherwise silently do nothing, which is the failure mode that makes a
 * reference worth asserting rather than assuming.
 */
export function applyReference(
  ms: readonly CnMarker[], ref: ProbeReference, chrom: string,
): Referenced {
  const r = ref.get(chrom.replace(/^chr/, ''))
  const sorted = [...ms].sort((a, b) => a.pos - b.pos)
  if (!r) return { markers: sorted, unreferenced: sorted.length }
  const lift = chrom === 'Y' ? chrYLift() : 0
  const out: CnMarker[] = []
  let j = 0
  let miss = 0
  for (const m of sorted) {
    while (j < r.pos.length && r.pos[j] < m.pos) j++
    if (j < r.pos.length && r.pos[j] === m.pos && m.log2R !== null) {
      out.push({ ...m, log2R: m.log2R - r.med[j] + lift })
    } else {
      if (m.log2R !== null) miss++
      out.push(lift && m.log2R !== null ? { ...m, log2R: m.log2R + lift } : m)
    }
  }
  return { markers: out, unreferenced: miss }
}

/** Apply the reference to every chromosome of a cell. */
export function applyAll(
  byChrom: ReadonlyMap<string, readonly CnMarker[]>, ref: ProbeReference,
): { byChrom: Map<string, CnMarker[]>; unreferenced: number; markers: number } {
  const out = new Map<string, CnMarker[]>()
  let miss = 0
  let n = 0
  for (const [c, ms] of byChrom) {
    const r = applyReference(ms, ref, c)
    out.set(c, r.markers)
    miss += r.unreferenced
    n += ms.length
  }
  return { byChrom: out, unreferenced: miss, markers: n }
}

export interface SharedLoss {
  chrom: string
  posBp: number
  /** The reference's own median over the window, in log2. A real loss shared by a large share of
   *  the cohort would show here as a deficit. */
  reference: number
  markers: number
}

/**
 * The reference's own level in a window around each coordinate, which is how a shared real loss at
 * a heavily targeted cut would show itself.
 *
 * Read it as a measurement, not a pass or a fail: a value near zero says the cohort median at those
 * probes is undisturbed, and a deficit of a tenth of a copy or more would say the reference has
 * absorbed an event that many of its cells carry and must be rebuilt without them.
 */
export function sharedLoss(
  ref: ProbeReference, sites: readonly { chrom: string; posBp: number }[], windowBp = 1_000_000,
): SharedLoss[] {
  return sites.map((s) => {
    const r = ref.get(s.chrom.replace(/^chr/, ''))
    if (!r) return { chrom: s.chrom, posBp: s.posBp, reference: NaN, markers: 0 }
    const vals: number[] = []
    for (let i = 0; i < r.pos.length; i++) {
      if (r.pos[i] >= s.posBp - windowBp && r.pos[i] <= s.posBp + windowBp) vals.push(r.med[i])
    }
    vals.sort((a, b) => a - b)
    return {
      chrom: s.chrom,
      posBp: s.posBp,
      reference: vals.length ? vals[vals.length >> 1] : NaN,
      markers: vals.length,
    }
  })
}
