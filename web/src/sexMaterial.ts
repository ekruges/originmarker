/**
 * Whether this array shows two copies of its autosomes, which is what the level of chrX is read
 * against.
 *
 * chrX at the autosomes' level is two X in a diploid cell and one X in a haploid one: every
 * chromosome of one genome is at one copy. So intensity alone cannot tell a pronucleus from a
 * diploid XX cell, and a heterozygosity sex reads both as female, since on one genome every
 * heterozygous call is noise on X and the autosomes alike. What separates them is how many
 * genomes the array carries.
 *
 * With a parent loaded the stage reads that from the parent's alleles, and this keeps the stage's
 * answer. With no parent it has only heterozygosity, which drop-in inflates on one genome without
 * reaching the diploid ceiling, so a pronucleus can sit on a diploid rung. There the heterozygosity
 * must clear HAPLOID_MAX_HET with the stage's own drop-in removed: haploid pronuclei read 0.2% to
 * 1.4% so, and 10.5% is the line a diploid reaches at any stage. A diploid the stage read from its
 * BAF band, at or under that line, keeps that reading: the band is not heterozygosity.
 */
import type { Gate, Sex } from './ingest.ts'
import { HAPLOID_MAX_HET, type StageCall } from './stage.ts'
import { sexRow, type SexChromosomeCall } from './sexChromosome.ts'

export interface SexMaterial {
  /** The array shows two copies of its autosomes, so chrX can be read as one X or two. */
  diploid: boolean
  haploid: boolean
  /** The stage resolved: not failed, not unknown. */
  staged: boolean
  /** Why not, where not. */
  why: string
}

const pct = (x: number) => `${(x * 100).toFixed(1)}%`

export function sexMaterial(o: {
  stage?: StageCall
  /** Heterozygous fraction of called markers, as read. */
  hetRate: number
  /** The founder-panel drop-in the stage was given, NaN where none was measured. */
  dropIn: number
  parentLoaded: boolean
}): SexMaterial {
  const s = o.stage
  if (!s || s.stage === 'failed' || s.stage === 'unknown') {
    return {
      diploid: false, haploid: false, staged: false,
      why: `the stage did not resolve (${s?.stage ?? 'not read'}), so how many genomes this array `
        + 'carries is not known, and chrX at the level of the autosomes could be one X in one '
        + 'genome or two X in two',
    }
  }
  if (s.stage === 'haploid' || s.ploidy === 'haploid') {
    return { diploid: false, haploid: true, staged: true, why: 'the stage reads this cell as haploid, one genome' }
  }
  if (o.parentLoaded) return { diploid: true, haploid: false, staged: true, why: '' }
  const h = o.hetRate
  const d = o.dropIn
  const real = Number.isFinite(d) && d > 0 && d < 1 ? Math.max(0, (h - d) / (1 - d)) : h
  if (real > HAPLOID_MAX_HET) return { diploid: true, haploid: false, staged: true, why: '' }
  if (s.ploidy === 'diploid' && h <= HAPLOID_MAX_HET) {
    return { diploid: true, haploid: false, staged: true, why: '' }
  }
  return {
    diploid: false, haploid: false, staged: true,
    why: `${pct(h)} heterozygous as read${Number.isFinite(d) ? `, ${pct(real)} with this array's `
      + `${pct(d)} drop-in removed` : ''}, at or under the ${pct(HAPLOID_MAX_HET)} a diploid `
      + 'reaches at any stage. With no parent loaded nothing else shows a second genome, so two '
      + 'copies of the autosomes are not shown, and chrX at their level could be one X in one '
      + 'genome or two X in two',
  }
}

/**
 * A SAMPLE's sex word, the one place it is made: the X band (ingest.ts callSex) and the chrY reading
 * of the sex-chromosome line (sexChromosome.ts), read together, so the two never state different
 * sexes. "male" needs a chrY and an X in the male band, "female" no chrY and an X in the female band;
 * a chrY not read gives no sex. The ambiguous band keeps its word. With no parent the word is printed
 * only where two copies are shown; elsewhere it would read female on a pronucleus. Without a
 * sex-chromosome call, as for a loaded parent, the X band stands alone. A reading that makes a
 * sex-chromosome row, or prints XY or XX, gives the word its own statement names (sexSays).
 */
export function shownSex(
  sex: Sex, m: SexMaterial | undefined, sc?: { yBearing: boolean | null; yWhy?: string; constitution?: string },
): string {
  const said = sc?.constitution ? statedOf(sc as SexChromosomeCall, m) : undefined
  if (said) return said.word
  if (m && !m.diploid) {
    return m.haploid ? 'not read: staged haploid, one sex chromosome is its normal complement'
      : 'not read: the array does not show two copies of the autosomes'
  }
  if (!sc || sex === 'ambiguous') return sex
  if (sc.yBearing === null) return `not read: ${sc.yWhy ?? 'chrY was not read'}`
  if (sex === 'female') return sc.yBearing ? 'not read: chrY present with a heterozygous X' : 'female'
  return sc.yBearing ? 'male' : 'not read: chrX reads one copy by its calls and chrY is absent'
}

/** What a reading states of the cell where it states anything: its row's words, or XY or XX. */
function statedOf(sc: SexChromosomeCall, m: SexMaterial | undefined): { head: string; word: string; badge: string | null } | undefined {
  const row = sexRow(sc, m)
  if (row) return row
  // An XY or XX printed is the sex it names. On two copies of the autosomes not shown an XY rests
  // on chrX a copy step under them with a chrY, which one genome cannot hold.
  if (sc.constitution === 'XY') return { head: 'XY', word: 'male', badge: 'XY' }
  if (sc.constitution === 'XX') return { head: 'XX', word: 'female', badge: 'XX' }
  return undefined
}

/** The sex-chromosome line: the reading's statement and its reason. */
export const sexLineOf = (sc: SexChromosomeCall, m?: SexMaterial): string => {
  const head = statedOf(sc, m)?.head ?? (sc.constitution === 'unresolved' ? 'Not read' : sc.constitution)
  return `${head}: ${sc.why}.`
}

/** The badge: what the word names, on a reportable sample only. */
export const sexBadge = (sc: SexChromosomeCall | undefined, m: SexMaterial | undefined, reportable: boolean): string | null =>
  (sc && reportable ? statedOf(sc, m)?.badge ?? null : null)

/**
 * Every statement a sample makes of its sex chromosomes, from one reading: the line, the word and
 * the badge, which therefore cannot disagree. A sample not reportable shows no badge.
 */
export function sexSays(sex: Sex, m: SexMaterial | undefined, sc: SexChromosomeCall, reportable = true):
{ line: string; word: string; badge: string | null } {
  return {
    line: sexLineOf(sc, m),
    word: shownSex(sex, m, sc),
    badge: sexBadge(sc, m, reportable),
  }
}

/** The quality gates with the heterozygosity sex gate stated as not read, where two copies are not shown. */
export function sexGates(gates: Gate[], m: SexMaterial | undefined): Gate[] {
  if (!m || m.diploid) return gates
  return gates.map((x) => (x.name === 'sex call'
    ? { ...x, verdict: 'report_only' as const, detail: `Not read: ${m.why}.` } : x))
}
