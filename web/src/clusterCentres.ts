/**
 * clusterCentres - the B allele fraction and the log R ratio, from raw X and Y plus a named cohort.
 *
 * A raw intensity matrix carries two bead intensities per marker and nothing else. The reader is
 * right to refuse to turn them into the two normalised channels (`FMT-UNIVERSAL-rule.md` R5): the
 * three cluster centres a B allele fraction is read off live in no file, and estimated from a
 * cohort the number a marker gets depends on which other samples sat beside it. That is not a
 * property of the file, so a lossless converter cannot produce it without lying about what it is.
 *
 * So this module is the OTHER half, deliberately separate: given a `CentreTable` that a named
 * cohort produced, it reads the two channels off one cell. The cohort travels with every value.
 * Two B allele fractions estimated from different cohorts are different measurements, and
 * `refuseMixedCohorts` is what stops them being averaged by accident.
 *
 * The rule this implements, with every constant and every ceiling stated before the code existed:
 * `NORM-XY-rule.md`. The estimation side, which needs a whole cohort and a streaming pass, is
 * `audit/norm/xynorm.py`; this is the per-cell application, which needs only the table.
 *
 * Self-check:  node src/clusterCentres.check.ts
 */

/** Which genotype class a centre belongs to. Index order is the theta order: AA below BB. */
export const CLASSES = ['AA', 'AB', 'BB'] as const
export type GenotypeClass = (typeof CLASSES)[number]

/**
 * A class whose assigned count is under this does not establish a centre.
 *
 * 20 because a count of 20 has a relative standard error of 22%, so the class is an established
 * genotype group rather than a handful of outliers, and because 20 cells of the smaller GSE39332
 * control cohort's 846 is a floor near 0.15 on the rarest genotype's allele frequency. The
 * consequence is not a defect and is stated rather than worked around: A RARE MARKER CANNOT BE
 * RESOLVED. Its minor homozygote is never seen 20 times, so its BB centre is not measured, and
 * estimating it by extrapolating from the two centres that were observed is exactly the forcing
 * this project refuses.
 */
export const MIN_CLUSTER_N = 20

/**
 * Centres closer than this in theta do not resolve a B allele fraction.
 *
 * A B allele fraction is the position of a cell BETWEEN two centres, so the gap is the
 * denominator. 0.10 is five bins of the 50-bin theta statistic the centres are estimated from, so
 * a smaller gap is not resolved by the measurement that produced it and the fraction read off it
 * would have a denominator finer than its own resolution.
 */
export const MIN_SEPARATION = 0.10

/** The three centres of one marker, as one cohort's control arrays measured them. */
export interface MarkerCentres {
  /** theta of the AA, AB and BB centres. null where that class never reached MIN_CLUSTER_N, which
   *  is a different fact from a centre at zero. */
  readonly theta: readonly (number | null)[]
  /** Mean R at each of those centres, null in exactly the same places. */
  readonly r: readonly (number | null)[]
  /** Cells the cohort contributed to each class, kept so a caller can see how thin a centre is. */
  readonly n: readonly number[]
}

/** A whole cohort's centres, carrying the identity of the cohort that produced them. */
export interface CentreTable {
  /** What the cohort is, in words, for a report to print. */
  readonly cohort: string
  /** The chip. Centres are never pooled across chips: a different bead pool is a different
   *  measurement of the same marker, not a replicate of it. */
  readonly platform: string
  /** How many control arrays went into it. */
  readonly arrays: number
  /** Digest over the sorted accessions of those arrays. Two tables with different digests are
   *  different measurements whatever their names say. */
  readonly digest: string
  readonly centres: ReadonlyMap<string, MarkerCentres>
}

/**
 * Polar form of a raw intensity pair: the Illumina convention, and the one the Peiffer 2006
 * definition of the B allele fraction is written against.
 *
 * `reader.thetaR` in the format layer computes the identical pair. It is spelled again here
 * rather than imported because this module must work on a cell from any source, including one the
 * reader never saw, and because the two layers are deliberately not coupled.
 *
 * NOTED, NOT FOLLOWED: GSE39332's own GEO `data_processing` field describes the submitters'
 * fallback as `radial = sqrt(X^2 + Y^2)` with `theta = arcsine(Y / radial)`. That is a monotone
 * reparametrisation of the same angle on a different scale, so it orders cells identically, but
 * the piecewise-linear fraction below is defined against THIS scale and mixing the two would put
 * the centres and the cells on different axes.
 */
export const thetaR = (x: number, y: number): { theta: number; r: number } =>
  ({ theta: (2 / Math.PI) * Math.atan2(y, x), r: x + y })

/** Why a cell carries no B allele fraction or no log R ratio. Named, never defaulted to a number. */
export const NO_CENTRES = 'the cohort has no centres for this marker'
export const NO_CELL = 'X and Y do not make a measurable cell'
export const CLASS_MISSING = `a genotype class never reached ${MIN_CLUSTER_N} cells in the cohort`
export const TOO_CLOSE = `the cohort's centres are closer than ${MIN_SEPARATION} in theta`
export const NO_EXPECTATION = 'no class resolved, so R has no expectation at this marker'

/** A cell contributes nothing unless both channels are finite, neither is negative and the sum is
 *  positive. Both channels zero is GSE39332's own stated not-a-number case, and a negative bead
 *  intensity is not a measurement on this scale, so it is refused rather than clamped. */
export const measurable = (x: number, y: number): boolean =>
  Number.isFinite(x) && Number.isFinite(y) && x >= 0 && y >= 0 && x + y > 0

/** All three centres present and separated: the only state a B allele fraction is read in. */
export function bafResolved(m: MarkerCentres): string | null {
  const [a, b, c] = m.theta
  if (a === null || b === null || c === null) return CLASS_MISSING
  if (b - a < MIN_SEPARATION || c - b < MIN_SEPARATION) return TOO_CLOSE
  return null
}

/**
 * At least one centre present: the only state a log R ratio is read in.
 *
 * Separate from `bafResolved` because the two channels need different things. A fraction needs all
 * three centres. A ratio needs only an R expectation at the cell's theta, and at a marker that is
 * monomorphic across 846 adults the one cluster's R is measured as well as any marker's. Refusing
 * a log R ratio there would throw away a real measurement, which is the opposite of the
 * discipline: the absence this project records is an absence of measurement, not of convenience.
 */
export function lrrResolved(m: MarkerCentres): string | null {
  return m.theta.some((t, i) => t !== null && m.r[i] !== null) ? null : NO_EXPECTATION
}

/**
 * R expected at a theta: piecewise-linear over the centres that resolved, held FLAT outside the
 * outermost one.
 *
 * THE CEILING OF THE FLAT EXTENSION, STATED. At a marker where only one class resolved, a cell far
 * from that class gets its expectation from the only centre there is, so its log R ratio carries
 * whatever the true slope of R against theta would have corrected. Illumina's own normalisation
 * holds R flat beyond its end clusters too, so this is the family's behaviour rather than an
 * invention, but at a monomorphic marker in a sample that is not homozygous there it is a real
 * bias and not a rounding.
 */
export function expectedR(m: MarkerCentres, theta: number): number | null {
  const pts: { t: number; r: number }[] = []
  for (let i = 0; i < m.theta.length; i++) {
    const t = m.theta[i], r = m.r[i]
    if (t !== null && r !== null) pts.push({ t, r })
  }
  if (pts.length === 0) return null
  if (theta <= pts[0].t) return pts[0].r
  const last = pts[pts.length - 1]
  if (theta >= last.t) return last.r
  for (let i = 1; i < pts.length; i++) {
    if (theta < pts[i].t) {
      const a = pts[i - 1], b = pts[i]
      return a.r + ((theta - a.t) / (b.t - a.t)) * (b.r - a.r)
    }
  }
  return last.r
}

/** What one cell reads as, under one cohort's centres. */
export interface NormalisedCell {
  /** null whenever `bafUnresolved` names a reason. Never a stand-in value. */
  baf: number | null
  /** null whenever `lrrUnresolved` names a reason. */
  log2R: number | null
  /** The polar pair the two channels were read off, which the source file does carry. */
  theta: number | null
  r: number | null
  /** Which cohort's centres produced them, so no value travels without its provenance. */
  cohort: string
  digest: string
  bafUnresolved: string | null
  lrrUnresolved: string | null
}

/**
 * The B allele fraction and the log R ratio of one cell.
 *
 * The fraction is the standard piecewise-linear reading off three centres: 0 at or below AA, 0.5
 * at AB, 1 at or above BB, linear in theta between. It is clamped at the ends rather than
 * extrapolated, because a cell outside the homozygous centres is a cell whose allele ratio is more
 * extreme than any the cohort showed, and 0 or 1 is the honest reading of that.
 */
export function normaliseCell(
  table: CentreTable, marker: string, x: number, y: number,
): NormalisedCell {
  const base = { baf: null, log2R: null, theta: null, r: null, cohort: table.cohort, digest: table.digest }
  const m = table.centres.get(marker)
  if (m === undefined) return { ...base, bafUnresolved: NO_CENTRES, lrrUnresolved: NO_CENTRES }
  if (!measurable(x, y)) return { ...base, bafUnresolved: NO_CELL, lrrUnresolved: NO_CELL }

  const { theta, r } = thetaR(x, y)
  const bafWhy = bafResolved(m)
  const lrrWhy = lrrResolved(m)
  let baf: number | null = null
  if (bafWhy === null) {
    const [cAA, cAB, cBB] = m.theta as [number, number, number]
    baf = theta <= cAA ? 0
      : theta < cAB ? 0.5 * ((theta - cAA) / (cAB - cAA))
      : theta < cBB ? 0.5 + 0.5 * ((theta - cAB) / (cBB - cAB))
      : 1
  }
  let log2R: number | null = null
  let lrrReason = lrrWhy
  if (lrrWhy === null) {
    const exp = expectedR(m, theta)
    if (exp === null || exp <= 0) lrrReason = NO_EXPECTATION
    else log2R = Math.log2(r / exp)
  }
  return { ...base, baf, log2R, theta, r, bafUnresolved: bafWhy, lrrUnresolved: lrrReason }
}

/**
 * Refuse a run whose samples were normalised against different cohorts.
 *
 * This is the whole point of carrying the digest. Two cohorts put the same marker's centres in
 * different places, so a B allele fraction from one and a B allele fraction from the other are not
 * on one scale, and every comparison this project makes between samples of a run, parentage and
 * origin included, assumes they are. The failure is silent without this check: both numbers are in
 * [0, 1] and both look like allele fractions.
 */
export const MIXED_COHORTS = 'Not scored: these samples were normalised against different cohorts. '

export function refuseMixedCohorts(tables: readonly CentreTable[]): string | null {
  const seen = new Map<string, string>()
  for (const t of tables) seen.set(t.digest, `${t.cohort} on ${t.platform}, ${t.arrays} arrays`)
  if (seen.size <= 1) return null
  return MIXED_COHORTS + `The run names ${seen.size}: ` + [...seen.values()].join('; ') +
    '. Normalise every sample of a run against one cohort, or score them separately.'
}

/** How much of a chip a cohort could resolve, which is what `NORM-XY-rule.md` bar 1 is read off. */
export function resolution(table: CentreTable): {
  markers: number; baf: number; lrr: number; bafFraction: number; lrrFraction: number
} {
  let baf = 0, lrr = 0
  for (const m of table.centres.values()) {
    if (bafResolved(m) === null) baf++
    if (lrrResolved(m) === null) lrr++
  }
  const markers = table.centres.size
  return { markers, baf, lrr, bafFraction: markers ? baf / markers : 0, lrrFraction: markers ? lrr / markers : 0 }
}

/**
 * The identity of the cohort a derived channel came from, small enough to travel on a sample.
 *
 * A sample normalised by this stage carries this and a sample whose file delivered its own
 * normalised channels does not, which is the distinction `ingest.gates` reports. Without it a
 * reader cannot tell a channel the file measured from a channel this tool derived, and those are
 * different claims with different failure modes.
 */
export type Provenance = Pick<CentreTable, 'cohort' | 'platform' | 'arrays' | 'digest'>

export const provenanceSays = (p: Provenance): string =>
  `derived from raw X and Y against ${p.cohort}, ${p.arrays} control arrays on ${p.platform} `
  + `(cohort ${p.digest.slice(0, 12)}). The file carried neither channel: these were estimated, so `
  + 'they are not comparable with a sample normalised against another cohort'
