/**
 * WHAT THIS ARRAY ITSELF SAYS ABOUT THE PLATFORM IT CAME FROM, field by field, each either
 * measured from the array or REFUSED BY NAME. No field ever falls back to a default.
 *
 * WHY THIS EXISTS, with the case that proved it. One cohort of this project normalizes the sex
 * chromosomes against a SEX-MATCHED reference and three do not. In that cohort a male cell's chrX
 * reads -0.009 against -0.39 in the other three, while its chrY is normal, so every chrX dosage
 * reading there is a copy out and no field anywhere declared it. IT WAS FOUND BY ACCIDENT. That is
 * the whole argument for this module: a profile that silently takes the values of the one platform
 * that has been measured will keep producing confident readings on material it has never seen, and
 * the only defence is to ask the array and to say so loudly when the array cannot answer.
 *
 * THE RULE IS ONE INPUT LAYER, NOT A BRANCH PER CASE. Nothing here tests for a named cohort, a
 * named chip or a named protocol. Every field is a measurement whose answer happens to differ
 * between platforms, so a platform nobody has seen yet gets read rather than mishandled. Where a
 * platform differs in a way no measurement here captures, the answer is another measured field,
 * never a special case for that platform.
 *
 * WHAT A REFUSAL MEANS. `refused` is not an error and not a missing value: it is the statement that
 * this array cannot answer this question, with the reason. A caller that needs the field must
 * either get it from the owner or decline the reading that depends on it. A caller that treats a
 * refusal as a default has reintroduced exactly the failure above.
 *
 * MATERIAL TYPE IS NOT MEASURABLE HERE AT ALL and is refused unconditionally. Single amplified
 * cells are the only material this project has measured; bulk DNA and tissue would differ in the
 * dispersion factor and in the artefact rate at minimum, and nothing in one array's numbers
 * separates a bulk sample from a very clean cell. It is a fact about how the sample was taken.
 *
 * Self-check: node --experimental-strip-types src/arrayProfile.check.ts
 */
import { CHIP, onChip } from './platform.ts'

/** A field this array answered, with how, or declined, with why. Never a bare number. */
export type Measured<T> = { value: T; how: string } | { refused: string }

export const measured = <T>(value: T, how: string): Measured<T> => ({ value, how })
export const refused = <T>(why: string): Measured<T> => ({ refused: why })
export const isMeasured = <T>(m: Measured<T>): m is { value: T; how: string } => 'value' in m
/** The value, or the fallback, with no pretence that a refusal was a reading. */
export const valueOr = <T>(m: Measured<T>, fallback: T): T => (isMeasured(m) ? m.value : fallback)

/** One copy in log2R, against which a sex-matched chrX reference is told from a plain one. */
export let LEVEL_ONE = CHIP.LEVEL_ONE
onChip((p) => {
  LEVEL_ONE = p.LEVEL_ONE
})

export interface ArrayProfileInput {
  /** The cell's median log2R on chrX, referenced the way the rest of the run reads it. */
  xMedian: number | null
  /** Whether a Y is present: null where the array cannot say, which is NOT the same as no Y. */
  yBearing: boolean | null
  /** Autosomal marker positions per chromosome, in order, for the density. */
  markersPerChrom: ReadonlyMap<string, number>
  /** Span in base pairs covered per chromosome, for the density. */
  spanPerChrom: ReadonlyMap<string, number>
  /** Spread of the cohort's per-probe reference, where a reference was built. */
  probeBiasSd: number | null
  /** The dispersion factor at a span, as cutLadder measured it on this cell. */
  dispersionAt: readonly { markers: number; factor: number | null }[]
}

export interface ArrayProfile {
  /** Whether the sex chromosomes were normalized against a sex-matched reference. */
  sexMatchedReference: Measured<boolean>
  /** Spread of the static per-probe bias field, in log2. */
  probeBiasSd: Measured<number>
  /** The dispersion factor and how it grows with span, as (markers, factor) pairs. */
  dispersion: Measured<readonly { markers: number; factor: number }[]>
  /** Markers per megabase: the range matters more than the middle. */
  markerDensity: Measured<{ low: number; median: number; high: number }>
  /** What the sample was. Never measurable from the array. */
  material: Measured<never>
}

/**
 * WHETHER THE SEX CHROMOSOMES WERE NORMALIZED AGAINST A SEX-MATCHED REFERENCE, which is the field
 * this module was built for.
 *
 * THE MEASUREMENT. A cell carrying a Y carries one X. Against a reference built from both sexes
 * that one X reads a copy down, at the platform's own one-copy level. Against a reference built
 * from males only it reads level, because the reference is also one X. So in a Y-bearing cell the
 * chrX median separates the two pipelines outright: measured, -0.39 against -0.009.
 *
 * WHY IT IS REFUSED ON A CELL WITH NO Y, and this is the part that matters. A cell with two X
 * chromosomes reads level against BOTH references, so it carries no information about which was
 * used. Answering 'not sex-matched' there would be a default dressed as a measurement, and it would
 * be wrong exactly half the time on the cohort that caught this. A Y that could not be read is
 * refused for the same reason.
 */
export function sexMatchedReference(xMedian: number | null, yBearing: boolean | null): Measured<boolean> {
  if (yBearing === null) {
    return refused('whether a Y is present could not be read from this array, and the reading that '
      + 'separates a sex-matched reference needs a cell known to carry one X')
  }
  if (!yBearing) {
    return refused('this cell carries no Y, so it carries two X chromosomes, which read level '
      + 'against a sex-matched reference and against a plain one alike. The array holds no '
      + 'information on which was used. A cell of this cohort that carries a Y answers it.')
  }
  if (xMedian === null || !Number.isFinite(xMedian)) {
    return refused('this cell carries a Y but its chrX markers gave no median to read')
  }
  // Halfway between the two pipelines' measured readings. The gap is a whole copy, so nothing here
  // turns on where in the middle the line sits.
  const half = LEVEL_ONE / 2
  return measured(xMedian > half,
    `this cell carries a Y, so one X, and its chrX reads ${xMedian.toFixed(3)} log2 against the `
    + `${LEVEL_ONE.toFixed(2)} a single X reads where the reference holds both sexes. `
    + `${xMedian > half ? 'Level, so the reference is sex-matched and a chrX dosage reading here '
      + 'must not be taken against the autosomal zero.' : 'A copy down, so the reference holds '
      + 'both sexes and chrX reads on the same scale as the autosomes.'}`)
}

/** Markers per megabase, as a range: a per-window sqrt(n) re-orders windows wherever this is wide. */
export function markerDensity(
  markersPerChrom: ReadonlyMap<string, number>,
  spanPerChrom: ReadonlyMap<string, number>,
): Measured<{ low: number; median: number; high: number }> {
  const d: number[] = []
  for (const [c, n] of markersPerChrom) {
    const span = spanPerChrom.get(c)
    if (span !== undefined && span > 0 && n > 0) d.push(n / (span / 1e6))
  }
  if (d.length < 2) {
    return refused('fewer than two chromosomes of this array carry both a marker count and a span, '
      + 'so no density range can be read')
  }
  d.sort((a, b) => a - b)
  const at = (q: number): number => d[Math.min(d.length - 1, Math.max(0, Math.round(q * (d.length - 1))))]
  return measured({ low: at(0), median: at(0.5), high: at(1) },
    `over ${d.length} chromosomes of this array, ${at(0).toFixed(0)} to ${at(1).toFixed(0)} markers `
    + `per megabase, a ${(at(1) / Math.max(at(0), 1e-9)).toFixed(1)}-fold range BETWEEN WHOLE `
    + 'CHROMOSOMES. Local density within a chromosome runs far wider, 37 to 731 on this platform, '
    + 'and it is that range rather than this one that makes a per-window sqrt(n) re-order windows '
    + 'by density rather than by evidence. This field is the between-chromosome figure and is not '
    + 'a substitute for the local one.')
}

/** Every field, each measured from this array or refused by name. */
export function readArrayProfile(i: ArrayProfileInput): ArrayProfile {
  const disp = i.dispersionAt.filter((d): d is { markers: number; factor: number } => d.factor !== null)
  return {
    sexMatchedReference: sexMatchedReference(i.xMedian, i.yBearing),
    probeBiasSd: i.probeBiasSd === null || !Number.isFinite(i.probeBiasSd)
      ? refused('no per-probe reference was built for this run, and the bias field is a property of '
        + 'the cohort rather than of one array: a single array cannot tell its own probe bias from '
        + 'its own copy number')
      : measured(i.probeBiasSd, `spread of the cohort's per-probe median, ${i.probeBiasSd.toFixed(3)} `
        + 'log2. A static spatially correlated field, so it does not average down with span.'),
    dispersion: disp.length
      ? measured(disp, `measured on this cell's own withheld material at ${disp.length} spans, `
        + `${Math.min(...disp.map((d) => d.factor)).toFixed(1)} to `
        + `${Math.max(...disp.map((d) => d.factor)).toFixed(1)} over `
        + `${Math.min(...disp.map((d) => d.markers))} to ${Math.max(...disp.map((d) => d.markers))} `
        + 'markers. Never clipped: a clip at 20 understates the standard error two to three times.')
      : refused('no span of this cell left four bins of its own size outside the candidate, so the '
        + 'dispersion factor is not measurable on this array at any span asked for'),
    markerDensity: markerDensity(i.markersPerChrom, i.spanPerChrom),
    material: refused('what the sample was is not measurable from an array. Single amplified cells '
      + 'are the only material this project has measured; bulk DNA or tissue would differ in the '
      + 'dispersion factor and the artefact rate at minimum, and no number here separates a bulk '
      + 'sample from a very clean cell. It is a fact about how the sample was taken.'),
  }
}

/** The profile in words, refusals included, so a reader sees what was not answered. */
export function arrayProfileText(p: ArrayProfile): string {
  const line = (name: string, m: Measured<unknown>): string =>
    isMeasured(m) ? `${name}: ${m.how}` : `${name}: NOT READ FROM THIS ARRAY. ${m.refused}`
  return [
    line('sex-chromosome reference', p.sexMatchedReference),
    line('probe bias field', p.probeBiasSd),
    line('dispersion factor', p.dispersion),
    line('marker density', p.markerDensity),
    line('material', p.material),
  ].join('\n')
}
