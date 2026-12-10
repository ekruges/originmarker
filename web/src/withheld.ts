/**
 * What a sample withheld, and why, in the words every surface prints.
 *
 * One row for each refusal on the result (refusals.ts) and one for each row of a sample not
 * reportable (pageSays.changeList's notReported). The count of rows is the count the record keeps:
 * refusals plus rows not reported. The page and the report both print this list.
 */
import { CAUSE_SAYS, type Refusal } from './refusals.ts'
import { percent } from './fmt.ts'
import { NOT_REPORTED_SAYS, whereText, whoseText, type ChangeList } from './pageSays.ts'
import { OTHER_MIN_SPAN_BP } from './otherParentLoss.ts'
import { COMPLEX_CALL_RATE, COMPLEX_DEVIANT_FRACTION } from './abnormalities.ts'
import { NORMAL_MAJORITY_MIN } from './oneParentState.ts'

export const CLAIM_SAYS: Record<string, string> = {
  aneuploidy: 'whole-chromosome copy number',
  lostParent: 'whose copy a lost chromosome lacks',
  aneuploidyParent: 'the parent of a whole-chromosome change',
  mixed: 'a mixed signal on a chromosome',
  alleleGain: 'an extra copy read from the alleles',
  alleleOrigin: 'which parent an extra or a missing copy came from, read from the alleles',
  segment: 'a segment',
  findings: 'a finding',
  triploidy: 'whether the cell carries three copies of its genome',
  complex: 'a disturbed genome',
  relatedness: 'whether the loaded parent is this sample\'s parent',
  sample: 'the sample as a whole',
}

export { CAUSE_SAYS }

const GATE_SAYS: Record<string, string> = {
  'normal-majority': `fewer than ${percent(NORMAL_MAJORITY_MIN)} of autosomes are in one copy state`,
  'drop-in.no-alleles': 'drop-in on this array, and no alleles to read the segment by',
  'call-rate.part-gain': `gains of part of a chromosome are not read on this sample: its call rate on chromosomes 1 to 22 is under the ${percent(COMPLEX_CALL_RATE)} at or over which they have been checked against known answers`,
  'stage.drop-in': 'drop-in on this array',
  'stage.no-genotype-signal': 'the stage found no genotype signal',
  'stage.second-genome': 'the stage found a second genome',
  'stage.heterozygosity-ceiling': 'heterozygosity over what one genome can carry',
  'stage.declared': 'the array did not resolve to any material',
  'stage.unknown': 'the stage was not read',
  'copy-scan.chaotic-genome': 'the copy-number scan found the genome too disturbed',
  'other-parent.under-span': `under ${OTHER_MIN_SPAN_BP / 1e6} Mb, no second line`,
  'parent-genome.none': 'the file in the parental slot is not this cell\'s parent',
  'allele-channel.flat': 'the allele fractions inside the band sit as far from 0.5 as a band with '
    + 'no structure in it does',
}

const pct = percent
const num = (v: number): string => String(+v.toPrecision(3))
const int = (v: number): string => Math.round(v).toLocaleString('en-US')

/** Every number a refusal records, in plain words with its unit. A key with no entry here throws. */
export const MEASURE_SAYS: Record<string, { label: string; fmt: (v: number) => string }> = {
  // Each call rate carries the scope it was computed over (withheld.check.ts).
  callRate: { label: 'call rate over all markers', fmt: pct },
  autosomalCallRate: { label: 'call rate on chromosomes 1 to 22', fmt: pct },
  heterozygosity: { label: 'heterozygosity', fmt: pct },
  dropIn: { label: 'drop-in', fmt: pct },
  heterozygositySpread: { label: 'spread of heterozygosity between chromosomes', fmt: (v) => `${num(v)} (coefficient of variation)` },
  normalFraction: { label: 'autosomes in the commonest copy state', fmt: pct },
  // The whole-sample call counts changes of copy number, segments and findings; a whole chromosome
  // missing one parent's copy by the alleles is counted apart (integrity.ts), and the label says so.
  deviantFraction: { label: 'share of autosomes with a change of copy number, a segment or a finding', fmt: pct },
  affectedAutosomes: { label: 'autosomes with such a change (a whole chromosome missing one parent\'s copy by the alleles is counted apart)', fmt: int },
  totalAutosomes: { label: 'autosomes read', fmt: int },
  spanBp: { label: 'span', fmt: (v) => `${(v / 1e6).toFixed(2)} Mb` },
  score: { label: 'scan score', fmt: (v) => `${num(v)} (log-likelihood ratio)` },
  markers: { label: 'markers', fmt: int },
  lrrZ: { label: 'intensity', fmt: (v) => `${num(v)} spreads from the cell's own level` },
  // The parent check, per chromosome against the adult in the slot (parentGenome.ts).
  chromosomesRead: { label: 'chromosomes read against that parent', fmt: int },
  withoutThatGenome: { label: 'of them reading without that parent\'s genome', fmt: int },
  withThatGenome: { label: 'of them carrying it', fmt: int },
  parentGenomeD: { label: 'the parent check\'s difference, median over the chromosomes read', fmt: num },
  // The shape of the allele channel (alleleChannel.ts). Not a percentage: it is a distance on the
  // B-allele-frequency scale, and printing it as one would invite comparison with the band's mass.
  bandDeviation: { label: 'mean distance of the allele fractions inside the band from 0.5', fmt: num },
  bandMarkers: { label: 'allele fractions inside the band', fmt: int },
}

const known = <T>(map: Record<string, T>, key: string, what: string): T => {
  const v = map[key]
  if (v === undefined) throw new Error(`withheld: no words for the ${what} ${key}`)
  return v
}

/** The numbers a refusal fired on, each with its label and unit. A value that was not measured is
 *  not listed. */
export const measuredText = (m: Record<string, number> | undefined): string =>
  Object.entries(m ?? {}).map(([k, v]) => {
    const say = known(MEASURE_SAYS, k, 'measurement')
    return Number.isFinite(v) ? `${say.label} ${say.fmt(v)}` : ''
  }).filter(Boolean).join(', ')

export interface WithheldRow {
  what: string; why: string; measured: string
  /** How many refusals this row stands for: refusals with the same words are one row. */
  times?: number
}

export interface IntegrityFacts {
  level: string; headline: string; limits: string
  /** The cause the level rests on (integrity.ts); absent on a call made before it carried one. */
  cause?: string
  measures: { callRate: number; stage: string; affectedAutosomes: number; totalAutosomes: number }
}

/**
 * What the whole-sample call found against the sample, in one sentence that names its cause, or null
 * where it found nothing against it: a sample whose changes were measured against an undisturbed
 * remainder is the good outcome and withholds nothing. Mirrors the order integrity.ts decides in.
 * The cause is said in CAUSE_SAYS's words. A stage refusal that names no cause, and a call rate under
 * the bar (a line the tool draws: the uncalled markers carry intensity), say what was measured and
 * claim no cause.
 */
export function sampleCause(i: IntegrityFacts | undefined): string | null {
  if (!i || !i.limits) return null
  const m = i.measures
  const says = i.cause && i.cause !== 'proxy' && i.cause !== 'none'
    ? known(CAUSE_SAYS as Record<string, string>, i.cause, 'cause') : null
  if (i.level !== 'uninterpretable') {
    const lead = `Copy number is not read: ${says ?? 'no normal level is shown'}, as `
    return /^NO NORMAL MAJORITY/.test(i.headline)
      ? `${lead}fewer than ${pct(NORMAL_MAJORITY_MIN)} of the autosomes share one copy state; which parent is read from the alleles.`
      : `${lead}the array reads more heterozygous than one genome can, from drop-in; which parent is read from the alleles.`
  }
  if (m.stage === 'failed') {
    return `Nothing on this sample is reported: ${says ?? 'the array did not resolve to any material'}.`
  }
  return `Nothing on this sample is reported: ${says ? `${says}, as ` : ''}${m.affectedAutosomes} of ${m.totalAutosomes} autosomes read as changed, at or over the ${pct(COMPLEX_DEVIANT_FRACTION)} at which no undisturbed part is left.`
}

/**
 * Every refusal that withholds something and every row not reported of one sample, in that order.
 * A whole-sample call is listed only where it counts against the sample (sampleCause), and its cause
 * counts no change, so it cannot disagree with the card's count.
 */
export function withheldRows(
  r: { refusals?: readonly Refusal[]; integrity?: IntegrityFacts; noParent?: boolean },
  list: Pick<ChangeList, 'notReported'>,
): WithheldRow[] {
  const sample = sampleCause(r.integrity)
  // With no parent loaded no row speaks of one: whether "the loaded parent" is this sample's is no claim.
  const refused = (r.refusals ?? []).filter((x) => (x.claim !== 'sample' || sample) && !(r.noParent && x.claim === 'relatedness')).map((x): WithheldRow => ({
    what: `${known(CLAIM_SAYS, x.claim, 'claim')}${x.chrom ? (x.chrom === 'genome' ? ', whole genome' : `, chr${x.chrom}`) : ''}${x.soft ? ' (labelled, not removed)' : ''}`,
    // A stand-in cause names no physical cause, so the row says only what its gate measured.
    why: x.claim === 'sample' ? sample!
      : x.cause === 'proxy' ? known(GATE_SAYS, x.gate, 'gate')
        : `${known(GATE_SAYS, x.gate, 'gate')}: ${known(CAUSE_SAYS, x.cause, 'cause')}`,
    measured: measuredText(x.measured),
  }))
  const seen = (list.notReported?.rows ?? []).map((g): WithheldRow => ({
    what: `${whereText(g)}: ${whoseText(g)}`, why: NOT_REPORTED_SAYS, measured: '',
  }))
  // Rows with the same words are one row, which says how many it stands for.
  const one = new Map<string, WithheldRow>()
  for (const w of [...refused, ...seen]) {
    const k = `${w.what}|${w.why}|${w.measured}`
    const at = one.get(k)
    if (at) at.times = (at.times ?? 1) + 1
    else one.set(k, { ...w })
  }
  return [...one.values()].map((w) => (w.times ? { ...w, what: `${w.what} (${w.times}, for the same reason)` } : w))
}

/** How many refusals and rows not reported a list stands for: the count the record keeps. */
export const withheldCount = (rows: readonly WithheldRow[]): number => rows.reduce((n, w) => n + (w.times ?? 1), 0)

/** The heading over the list, with its count. */
export const withheldHeading = (n: number): string => `Withheld, and why: ${n}`
