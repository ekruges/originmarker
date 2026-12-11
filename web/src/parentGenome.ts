/**
 * Whether an array carries the genome of the adult loaded as its parent, read before any allele is
 * read against that adult.
 *
 * Read at markers where the adult is homozygous for an allele the founder panel holds at RARE_MIN to
 * RARE_MAX, from the sample's calls there:
 *
 *   D = (same homozygote - other homozygote) / called. A child reads above zero and anyone else below,
 *       at any dropout that takes either allele alike; the adult's own haploid product reads near 1.
 *   E = heterozygous share there / heterozygous share where the adult is the common homozygote. A
 *       heterozygote needs both alleles, so E holds where dropout favours one parent's allele. Drop-in
 *       pulls it toward 1, so a low E says nothing.
 *
 * Read the same against a measured parent and a reconstructed one. Does not tell a parent from a
 * child or a full sibling, and does not count the genomes of an array that carries none of the
 * adult's. Measurements: audit/truth.
 *
 * WHERE THE VERDICT REFUSES THE SLOT rather than only leaving a parent unshown, and where it cannot:
 * `parentGenomeRefusal` below, and REFUSE-LOUD-2026-12-09-rule.md for the rule and the real arrays.
 */
import { CHIP, onChip } from './platform.ts'
import type { Ploidy } from './stage.ts'

export interface CarryTally {
  /** Adult homozygous for a rare allele: the sample the same homozygote, heterozygous, the other. */
  same: number; het: number; opp: number
  /** Adult homozygous for the common allele: the sample the same homozygote, heterozygous, the other. */
  ctlSame: number; ctlHet: number; ctlOpp: number
}
export const emptyCarryTally = (): CarryTally => ({ same: 0, het: 0, opp: 0, ctlSame: 0, ctlHet: 0, ctlOpp: 0 })

/** Founder frequency at or under which the allele the adult is homozygous for is rare. */
export let RARE_MAX = CHIP.RARE_MAX
/**
 * And at or over which it is tallied. A homozygote for an allele no founder holds is more often a
 * miscall than a genotype, in a reconstructed parent above all, and amplified arrays repeat each
 * other's miscalls.
 */
export let RARE_MIN = CHIP.RARE_MIN

/** One marker into the tally. `freqB` is the founders' B allele frequency. */
export function addCarry(
  t: CarryTally, parent: string | null | undefined, sample: string | null | undefined,
  freqB: number | undefined,
): void {
  if ((parent !== 'AA' && parent !== 'BB') || freqB === undefined) return
  if (sample !== 'AA' && sample !== 'BB' && sample !== 'AB') return
  const own = parent === 'BB' ? freqB : 1 - freqB
  if (own >= RARE_MIN && own <= RARE_MAX) {
    if (sample === parent) t.same += 1
    else if (sample === 'AB') t.het += 1
    else t.opp += 1
  } else if (own >= 1 - RARE_MAX && own <= 1 - RARE_MIN) {
    if (sample === parent) t.ctlSame += 1
    else if (sample === 'AB') t.ctlHet += 1
    else t.ctlOpp += 1
  }
}

/** Calls needed in each class before a chromosome is read. Chromosome 21 offers a few hundred. */
export const MIN_CARRY_MARKERS = 50
/** Share of rare homozygotes, where the adult is the common one, over which the calls are noise. */
export let CONTROL_MAX = CHIP.CONTROL_MAX
/** Standard errors from zero before a chromosome is said to carry the adult's genome, or not to. */
export const CARRY_Z = 2.5

export type CarryState = 'present' | 'absent' | 'unclear' | 'noise' | 'thin'

export interface CarryCall { state: CarryState; d: number; z: number; n: number }

export function carryCall(t: CarryTally): CarryCall {
  const n = t.same + t.het + t.opp
  const ctl = t.ctlSame + t.ctlOpp   // homozygous calls only: the control asks which homozygote
  if (n < MIN_CARRY_MARKERS || ctl < MIN_CARRY_MARKERS) return { state: 'thin', d: NaN, z: NaN, n }
  const d = (t.same - t.opp) / n
  if (t.ctlOpp / ctl > CONTROL_MAX) return { state: 'noise', d, z: NaN, n }
  const se = Math.sqrt(Math.max(1e-12, ((t.same + t.opp) / n - d * d) / n))
  const z = d / se
  return { state: z >= CARRY_Z ? 'present' : z <= -CARRY_Z ? 'absent' : 'unclear', d, z, n }
}

/** Chromosomes that must carry the adult's genome before the array is said to. */
export const PRESENT_MIN = 3
/** Enrichment at or over which the array carries the adult's genome whatever D reads. */
export const ENRICHMENT_MIN = 5
/** Heterozygous calls at the adult's rare homozygotes before the enrichment is read. */
export let MIN_ENRICHMENT_HETS = CHIP.MIN_ENRICHMENT_HETS
/** And their share of the calls there. A near-homozygous array's heterozygous calls are noise, and
 *  a ratio of two noise rates is not a reading. */
export let MIN_ENRICHMENT_HET_SHARE = CHIP.MIN_ENRICHMENT_HET_SHARE
/** Chromosomes that must read without it, and none with it, before the array is said to hold none.
 *  Also the chromosomes that must be read before the genome is judged as a whole. */
export const ABSENT_MIN = 10

/**
 * `carries`: the adult's genome is in the array. `none`: it is on no readable chromosome, which is
 * the other parent's pronucleus or polar body, a cell that lost every chromosome of this parent, or
 * an adult who is not a parent; the alleles cannot tell those apart. `unshown`: too few chromosomes
 * read to say either. `unread`: no founder frequencies, or no parent loaded.
 */
export type ParentGenomeVerdict = 'carries' | 'none' | 'unshown' | 'unread'

export interface ParentGenome {
  verdict: ParentGenomeVerdict
  present: number
  absent: number
  /** Chromosomes read: neither thin nor noise. */
  read: number
  noise: number
  /** Median D over the chromosomes read. */
  d: number
  /** Heterozygote enrichment over the chromosomes read; NaN where too few calls carry it. */
  enrichment: number
  /** The file against the cell in stretches (`parentFile`), where its tally was kept. */
  file?: ParentFile
}

export function parentGenome(tallies: readonly CarryTally[]): ParentGenome {
  const all = tallies.map((t) => ({ t, c: carryCall(t) }))
  const read = all.filter(({ c }) => c.state === 'present' || c.state === 'absent' || c.state === 'unclear')
  const present = read.filter(({ c }) => c.state === 'present').length
  const absent = read.filter(({ c }) => c.state === 'absent').length
  const ds = read.map(({ c }) => c.d).sort((a, b) => a - b)
  const sum = (f: (t: CarryTally) => number): number => read.reduce((a, { t }) => a + f(t), 0)
  const het = sum((t) => t.het)
  const ctlHet = sum((t) => t.ctlHet)
  const hetShare = het / sum((t) => t.same + t.het + t.opp)
  const enrichment = het >= MIN_ENRICHMENT_HETS && hetShare >= MIN_ENRICHMENT_HET_SHARE && ctlHet > 0
    ? hetShare / (ctlHet / sum((t) => t.ctlSame + t.ctlHet + t.ctlOpp))
    : NaN
  // The genome as a whole: D pooled over the chromosomes read, admitted only where none is absent.
  const n = sum((t) => t.same + t.het + t.opp)
  const homs = sum((t) => t.same + t.opp)
  const pooled = n ? (sum((t) => t.same) - sum((t) => t.opp)) / n : NaN
  const pooledZ = n ? pooled / Math.sqrt(Math.max(1e-12, (homs / n - pooled * pooled) / n)) : NaN
  const asAWhole = absent === 0 && read.length >= ABSENT_MIN && pooledZ >= CARRY_Z
  const verdict: ParentGenomeVerdict = present >= PRESENT_MIN || enrichment >= ENRICHMENT_MIN || asAWhole
    ? 'carries'
    : present === 0 && absent >= Math.max(ABSENT_MIN, read.length / 2) ? 'none' : 'unshown'
  return {
    verdict, present, absent, read: read.length,
    noise: all.filter(({ c }) => c.state === 'noise').length,
    d: ds.length ? ds[Math.floor(ds.length / 2)] : NaN,
    enrichment,
  }
}

export const UNREAD: ParentGenome = {
  verdict: 'unread', present: 0, absent: 0, read: 0, noise: 0, d: NaN, enrichment: NaN,
}

/** What to tell the reader where the adult's genome is not shown. `who` is 'father' or 'mother'. */
export function parentGenomeNotice(g: ParentGenome, who: string): { headline: string; body: string } | null {
  if (g.verdict === 'none') {
    return {
      headline: `None of the loaded ${who}'s genome is in this array`,
      body: `${g.absent} of ${g.read} chromosomes read are without it and none carries it. That is what the `
        + `other parent's pronucleus or polar body reads, what a cell that lost every chromosome of this `
        + `parent reads, and what any cell reads against an adult who is not its parent. The alleles cannot `
        + `tell these apart, so how many genomes the array holds is read without this parent.`,
    }
  }
  if (g.verdict === 'unshown') {
    return {
      headline: `The loaded ${who} is not shown to be a parent of this array`,
      body: `${g.present} of ${g.read} chromosomes read carry that genome`
        + `${g.noise ? `, and ${g.noise} could not be read because their calls are noise` : ''}. `
        + `How many genomes the array holds is read without this parent.`,
    }
  }
  return null
}

/** The same in one sentence, for the run log and the limits. */
export function parentGenomeSentence(g: ParentGenome, who: string): string {
  const n = parentGenomeNotice(g, who)
  return n ? `${n.headline}: ${n.body}` : ''
}

/**
 * Whether the adult in a parental slot is REFUSED in it, rather than only not shown to be a parent,
 * and the sentence that says which file is the wrong one.
 *
 * WHY `none` ALONE WAS ONLY EVER A REMARK. `parentGenomeNotice` names three causes of a `none`
 * verdict and says truly that the alleles cannot separate them: the other parent's pronucleus or
 * polar body, a cell that lost every chromosome of this parent, and an adult who is not the parent
 * at all. A tool cannot name the third while the other two are live, so the verdict printed a
 * notice, withheld the parent-named rows, and went on.
 *
 * WHAT SEPARATES THEM IS THE SAMPLE'S OWN GENOME COUNT. A cell holding TWO parental genomes is not
 * a haploid product of anybody, which removes the first cause; and a cell that had lost every
 * chromosome of one parent would not read as holding two, which removes the second. On such a cell
 * the three collapse to the third, and the file in the slot can be named as the wrong file.
 *
 * `ploidy` is the sample array's OWN reading (stage.StageCall.ploidy), never the operator's
 * declaration: somebody who mislabelled the material must not thereby make the tool refuse a parent
 * who is the right one. Only `diploid` licenses the refusal, so `haploid`, `unknown` and
 * `not one genome` each leave the notice standing in its place.
 *
 * ON A SINGLE HAPLOID PRODUCT THIS CANNOT BE ANSWERED, and no arithmetic on the two files will put
 * the answer there. A maternal pronucleus read against the true father and a paternal pronucleus
 * read against a stranger are the same measurement: in both, none of the adult's rare homozygous
 * alleles is in the array. The symmetric opposite-homozygote test cannot rescue it either, which is
 * why `relatedness.RELATEDNESS_SEPARABLE_MATERIALS` restricts a relationship verdict to bulk: on
 * amplified material dropout manufactures opposite homozygotes out of a real relative, so a true
 * parent and a stranger read in overlapping ranges. The question is answerable one level up, over a
 * RUN of products rather than one: see findParent.ts.
 */
export function parentGenomeRefusal(
  g: ParentGenome, ploidy: Ploidy, who: string,
): { key: string; headline: string; body: string } | null {
  if (g.verdict !== 'none' || ploidy !== 'diploid') return null
  return {
    key: `${who}-not-a-parent`,
    headline: `Refused as the ${who}: none of this file's genome is in this cell, and this cell holds `
      + `two parental genomes of its own (${g.absent} of ${g.read} chromosomes read are without that `
      + `genome and none carries it), so the file in the ${who}'s slot is not this cell's ${who}.`,
    body: `A cell carrying two parental genomes is not a haploid product of anybody, and a cell that `
      + `had lost every chromosome of one parent would not read as carrying two, so this is not the `
      + `ambiguous reading a single pronucleus gives. The cell is read as with no ${who} loaded: the `
      + `stage, the sex chromosomes and copy number from the call rate and the intensity are read as `
      + `before, and no row names a parent. Load this cell's own ${who}.`,
  }
}

/** The same in one sentence, for the run log and the limits. */
export function parentGenomeRefusalSentence(
  g: ParentGenome, ploidy: Ploidy, who: string,
): string {
  const r = parentGenomeRefusal(g, ploidy, who)
  return r ? `${r.headline} ${r.body}` : ''
}

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  RARE_MAX = p.RARE_MAX
  RARE_MIN = p.RARE_MIN
  CONTROL_MAX = p.CONTROL_MAX
  MIN_ENRICHMENT_HETS = p.MIN_ENRICHMENT_HETS
  MIN_ENRICHMENT_HET_SHARE = p.MIN_ENRICHMENT_HET_SHARE
})

/**
 * WHO THE FILE IS, AND WHETHER IT FITS: the file against the cell in stretches of `STRETCH_BP`.
 * Rule and lines: PARENT-FILE-2026-12-11-rule.md.
 *
 * A parent and a child share exactly one allele by descent wherever the child holds two different
 * copies. Full siblings share none over about a quarter of the genome and both over another quarter,
 * in long stretches; two cells of one embryo share both everywhere; a file carrying the cell's own
 * calls shares both wherever those calls sit. So each stretch where the cell holds two different
 * copies is read as sharing NONE (opposite homozygotes at the rate two unrelated genomes show), or
 * BOTH (the file heterozygous wherever the cell is, as one genome is), or one. The parent check above
 * cannot see this: a sibling and a same-embryo cell carry the parent's rare alleles as a child does.
 *
 * Read at common markers (founder minor-allele frequency over RARE_MAX); drop-in at monomorphic ones.
 * Stretches where the cell holds one copy or none are left out, since a true parent shares nothing
 * where her copy is lost.
 */
export const STRETCH_BP = 10e6

export interface Stretch {
  /** The cell's calls and heterozygous calls at common markers, and the same at monomorphic ones. */
  called: number; het: number; monoCalled: number; monoHet: number
  /** Both homozygous, of them opposite, and the sum of the unrelated rate 2p²q²/(p²+q²)² over them. */
  hom: number; opp: number; e0: number
  /** The cell heterozygous with the file called, and of those the file heterozygous too. */
  hetRead: number; hetShared: number
}

export interface PairTally {
  stretches: Map<string, Stretch>
  /** The file's heterozygous calls at common markers, and the sum of 2pq where it is called. */
  fileHet: number; fileExpected: number
}
export const emptyPairTally = (): PairTally => ({ stretches: new Map(), fileHet: 0, fileExpected: 0 })

const isCall = (g: string | null | undefined): boolean => g === 'AA' || g === 'AB' || g === 'BB'

/** One autosomal marker into the tally. `freqB` is the founders' B allele frequency. */
export function addPair(
  t: PairTally, chrom: string, pos: number | undefined, file: string | null | undefined,
  cell: string | null | undefined, freqB: number | undefined,
): void {
  if (freqB === undefined || pos === undefined || !Number.isFinite(pos)) return
  const mono = freqB === 0 || freqB === 1
  if (!mono && Math.min(freqB, 1 - freqB) <= RARE_MAX) return
  const key = `${chrom}:${Math.floor(pos / STRETCH_BP)}`
  let s = t.stretches.get(key)
  if (!s) {
    t.stretches.set(key, s = { called: 0, het: 0, monoCalled: 0, monoHet: 0, hom: 0, opp: 0, e0: 0, hetRead: 0, hetShared: 0 })
  }
  if (mono) {
    if (isCall(cell)) { s.monoCalled += 1; if (cell === 'AB') s.monoHet += 1 }
    return
  }
  const p2 = freqB * freqB
  const q2 = (1 - freqB) * (1 - freqB)
  if (isCall(file)) {
    t.fileExpected += 2 * freqB * (1 - freqB)
    if (file === 'AB') t.fileHet += 1
  }
  if (!isCall(cell)) return
  s.called += 1
  if (cell === 'AB') {
    s.het += 1
    if (isCall(file)) { s.hetRead += 1; if (file === 'AB') s.hetShared += 1 }
  } else if (file === 'AA' || file === 'BB') {
    s.hom += 1
    if (file !== cell) s.opp += 1
    s.e0 += 2 * p2 * q2 / (p2 + q2) ** 2
  }
}

/** The share of a cell's stretches whose heterozygous share stands for its two-copy level. */
export const TWO_COPY_QUANTILE = 0.9

export interface ParentFile {
  /** Stretches read (two different copies in the cell, enough markers), and of them NONE and BOTH. */
  read: number; none: number; both: number
  /** (NONE + BOTH) / read, NONE / read, BOTH / read; NaN under ABSENT_MIN stretches read. */
  share: number; noneShare: number; bothShare: number
  /** Autosomes the parent check reads without this file's genome while most of their stretches
   *  hold two different copies in the cell. */
  misfit: number
  /** The cell's drop-in and two-copy level, the pair's opposite-homozygote floor, and the file's
   *  heterozygosity against Hardy-Weinberg. */
  dropIn: number; twoCopyLevel: number; floor: number; fileHet: number
  /** The cell's own ploidy, read without this file's copy states; set by scoreSample. */
  ploidy?: Ploidy
}

export function parentFile(t: PairTally, carry: ReadonlyMap<string, CarryTally>): ParentFile {
  let mc = 0
  let mh = 0
  for (const s of t.stretches.values()) { mc += s.monoCalled; mh += s.monoHet }
  const e = mc ? mh / mc : NaN
  const measured = [...t.stretches].filter(([, s]) => s.called >= MIN_CARRY_MARKERS)
  const levels = measured.map(([, s]) => s.het / s.called).sort((a, b) => a - b)
  const level = levels.length ? levels[Math.ceil(TWO_COPY_QUANTILE * levels.length) - 1] : NaN
  const twoCopies = (s: Stretch): boolean => {
    const h = s.het / s.called
    return h >= (e + level) / 2 && h - e >= CARRY_Z * Math.sqrt(e * (1 - e) / s.called)
  }
  const two = new Set(measured.filter(([, s]) => twoCopies(s)).map(([k]) => k))
  const read = measured.filter(([k, s]) => two.has(k)
    && s.hom >= MIN_CARRY_MARKERS && s.hetRead >= MIN_CARRY_MARKERS).map(([, s]) => s)
  const rates = read.map((s) => s.opp / s.hom).sort((a, b) => a - b)
  const floor = rates.length ? rates[Math.floor(rates.length / 2)] : NaN
  const f = t.fileExpected ? t.fileHet / t.fileExpected : NaN
  const bothReadable = t.fileHet >= MIN_CARRY_MARKERS && f > 0
  let none = 0
  let both = 0
  for (const s of read) {
    const o = s.opp / s.hom
    if (o >= (floor + s.e0 / s.hom) / 2 && o - floor >= CARRY_Z * Math.sqrt(floor * (1 - floor) / s.hom)) {
      none += 1
      continue
    }
    const h = s.hetShared / s.hetRead
    if (bothReadable && h >= 0.75 * f
      && h - f / 2 >= CARRY_Z * Math.sqrt(Math.max(0, (f / 2) * (1 - f / 2)) / s.hetRead)) both += 1
  }
  // Per autosome: stretches measured, and of them holding two different copies.
  const byChrom = new Map<string, { n: number; two: number }>()
  for (const [k] of measured) {
    const c = k.slice(0, k.indexOf(':'))
    const b = byChrom.get(c) ?? { n: 0, two: 0 }
    b.n += 1
    if (two.has(k)) b.two += 1
    byChrom.set(c, b)
  }
  let misfit = 0
  for (const [c, ct] of carry) {
    const b = byChrom.get(c)
    if (b && b.two * 2 > b.n && carryCall(ct).state === 'absent') misfit += 1
  }
  const n = read.length
  const of = (k: number): number => (n >= ABSENT_MIN ? k / n : NaN)
  return {
    read: n, none, both, share: of(none + both), noneShare: of(none), bothShare: of(both), misfit,
    dropIn: e, twoCopyLevel: level, floor, fileHet: f,
  }
}
