/**
 * How many X chromosomes, and whether one of them is a male karyotype or a monosomy.
 *
 * Heterozygosity cannot separate those two. A 46,XY male and a 45,X female both carry one X and
 * neither is heterozygous outside the pseudoautosomal region, so a sex call taken from the
 * heterozygosity ratio alone reads every 45,X as male. Two further measurements do separate them,
 * and neither is optional:
 *
 *   X copy number   chrX's own median intensity against the sample's autosomes. Measured on the
 *                   CytoScan miscarriage series, which states a karyotype per sample: one X sits
 *                   at -0.49 to -0.63 log2 (20 stated 45,X and 27 normal males, 10th to 90th
 *                   centile), two X at -0.05 to +0.01 (33 normal females). Nothing measured in
 *                   between, which is why the autosomal magnitude floor separates them.
 *   chrY            present or absent. THIS is what tells the two one-X constitutions apart, and
 *                   a panel that cannot measure chrY at all cannot tell them apart at all.
 *
 * A panel may carry chrY as intensity with no genotypes: the CytoScan 750K calls no chrY marker on
 * a male or a female alike, so the call-rate half of sexing.ts reads absence on every array. Where
 * that is so, and only on bulk DNA, chrY is read against the array's OWN single-copy level rather
 * than an absolute cut. A male's Y sits beside his X (median +0.09 log2 over 26 normal males); an
 * absent Y sits 1.8 to 2.3 below it (20 stated 45,X and 33 normal females). An absolute threshold
 * taken from another platform lands inside the male cluster here, which called four normal males a
 * monosomy; the array's own X does not move between platforms.
 *
 * ON DIPLOID MATERIAL ONLY. A haploid product carries one of everything, so one X is what it is
 * supposed to have; asking this question of a pronucleus or a sperm would report normal
 * segregation as a monosomy. The copy count is relative to the sample's own autosomes, so a
 * triploid 69,XXX reads as two X here. Triploidy is a whole-genome state and is reported by its
 * own channel.
 */
import { CHIP, onChip } from './platform.ts'
import { intensityDetects, median } from './intensityNull.ts'
import { CALL_COLLAPSE, COPY_SHIFT_FLOOR, isAutosome } from './parentage.ts'
import { REST_MIN_MARKERS } from './partLost.ts'
import type { Sex } from './ingest.ts'
import type { SexMaterial } from './sexMaterial.ts'
import { sexCall, yAlleles, type SexCall, type SexTally } from './sexing.ts'

/**
 * Fewest chrY markers for intensity to answer on its own, on a panel that genotypes none of them.
 *
 * A file carrying a handful of chrY probes is a panel too thin to ask. The platforms this path
 * exists for carry thousands: the CytoScan 750K writes 4,135.
 */
export let Y_CN_MIN_PROBES = CHIP.Y_CN_MIN_PROBES

/**
 * How far below the array's own chrX level a chrY may sit and still be a chrY.
 *
 * Measured on the CytoScan miscarriage series, chrY minus chrX: +0.09 median on 26 normal males,
 * -1.78 on 20 stated 45,X, -2.25 on 33 normal females. The cut sits in the middle of that gap with
 * about a log2 of margin on each side.
 */
export let Y_BESIDE_X = CHIP.Y_BESIDE_X

/** What the sex chromosomes were found to be. */
export type Constitution = 'XX' | 'XY' | '45,X' | '47,XXY' | '47,XXX' | 'one X' | 'XX or one X'
  | '47,XXY or a mix of cells' | 'unresolved'

export interface SexChromosomeCall {
  /** X copies relative to the sample's own autosomes. Null where nothing could be measured. */
  xCopies: 1 | 2 | 3 | null
  yBearing: boolean | null
  constitution: Constitution
  /** True only where the constitution named is itself an abnormality. */
  aneuploid: boolean
  why: string
  /** Where chrY was not read by its markers, why (sexing.ts sexCall). */
  yWhy?: string
  /** chrX calls under CALL_COLLAPSE of the genome's rate: no X template, whatever else is read. */
  xNone?: true
  /** The one arm of chrX past the copy step where the other is not: a piece, and the whole X is
   *  read as not moved. `other` is the other arm's shift. */
  xPiece?: { arm: 'p' | 'q'; dir: 'gain' | 'loss'; shift: number; other: number }
}

export interface SexChromosomeInput {
  /** chrX median log2 ratio against the sample's autosomal centre. */
  xShift: number
  /** That shift over the array's own autosomal spread, where one could be built. */
  xZ?: number
  /** The sample's own chrY tally, read by sexing.ts. */
  y: SexTally
  /** Whether this array's intensity can be read at face value: bulk DNA at a bulk call rate. */
  bulk?: boolean
  /** Whether this material is expected to carry two of each chromosome. */
  diploid: boolean
  /** Why it is not, from sexMaterial.ts; a haploid cell gets its own reading. */
  material?: SexMaterial
  /** Why chrX has no level, where it has none: what the file lacks. */
  xMissing?: string
  /** Two X only where chrX is inside the array's own noise; set with no parent loaded. */
  twoInsideNoise?: boolean
  /** The heterozygosity sex (ingest.ts callSex) and its ratio, from the sample's own calls. */
  hetSex?: Sex
  hetRatio?: number | null
  /** chrX call rate over the genome's median: under CALL_COLLAPSE it has no template. */
  xCallFraction?: number
  /** The chip genotypes chrY (platform.ts). Where it does, the reading is sexing.ts sexCall's, from the
   *  Y markers' allele fractions and intensity. Unset: whether the panel genotypes chrY is read from
   *  the file. */
  chipGenotypesY?: boolean
  /** chrX's p and q arm medians from the same centre as xShift, null where an arm carries fewer
   *  than REST_MIN_MARKERS; unset where the arms are not known (off GRCh37). */
  xArms?: { p: number | null; q: number | null }
  /** The centre of the autosomes the card leaves unchanged, from the centre chrY's tally is read
   *  against: chrY is read against it as chrX is. */
  centreOffset?: number
  /** False where the whole-X shift rests on one arm (xPieceOf): the whole X is read as not moved. */
  xWhole?: false
}

type ChromLevel = {
  chrom: string; lrrShift: number; lrrZ?: number
  aneuploidy?: string; lostParent?: string; alleleGain?: { verdict: string }
}

/**
 * chrX's level and its arms', read against the centre of the autosomes the card leaves unchanged:
 * not called lost or gained as a whole. A centre that changed chromosomes help set moves with them
 * (twelve lost chromosomes read an untouched XX as three X). In a cell staged haploid a
 * chromosome missing one parent is that genome's normal state, not a change, so it stays in.
 */
export function xAgainstUnchanged(o: {
  chroms: readonly ChromLevel[]
  copyNull?: { centre: number; scale: number }
  haploid: boolean
  x?: ChromLevel
  xArm?: { p: number[]; q: number[] }
}): Pick<SexChromosomeInput, 'xShift' | 'xZ' | 'xArms' | 'centreOffset'> {
  const kept = o.chroms.filter((c) => isAutosome(c.chrom) && !c.aneuploidy
    && c.alleleGain?.verdict !== 'gain' && c.alleleGain?.verdict !== 'imbalance' && (o.haploid || !c.lostParent))
    .map((c) => c.lrrShift).filter(Number.isFinite)
  const n = o.copyNull
  const off = n && kept.length ? median(kept) : 0
  const z = o.x?.lrrZ
  const arm = (xs: number[]): number | null =>
    (xs.length >= REST_MIN_MARKERS ? median(xs) - n!.centre - off : null)
  return {
    xShift: (o.x?.lrrShift ?? NaN) - off,
    xZ: z !== undefined && Number.isFinite(z) ? z - (n && n.scale > 0 ? off / n.scale : 0) : undefined,
    centreOffset: off,
    xArms: o.xArm && n ? { p: arm(o.xArm.p), q: arm(o.xArm.q) } : undefined,
  }
}

/** The shift chrX's level is called a copy change at: past this array's noise and the copy step. */
const xDetects = (o: SexChromosomeInput): boolean =>
  (o.xZ === undefined || intensityDetects(o.xZ, true)) && Math.abs(o.xShift) >= COPY_SHIFT_FLOOR

/**
 * A whole X change is a claim about each arm, as the autosomes' whole call is (wholeArms.ts). With
 * a parent loaded, on two genomes, where chrX's level is called a change, each arm is read at the
 * bar the whole X is called at: an untouched XX (GSM4472410) reads +0.30 and +0.36 over its
 * autosomes on its two arms, so half that bar is met by an arm that has not moved. Undefined where the whole call stands or is not
 * asked; else the arm that alone carries it, if one does.
 */
function xPieceOf(o: SexChromosomeInput): { arm?: 'p' | 'q'; dir: 'gain' | 'loss'; shift: number; other: number } | undefined {
  const a = o.xArms
  if (o.twoInsideNoise || !o.diploid || a?.p == null || a.q == null || !xDetects(o)) return undefined
  const s = Math.sign(o.xShift)
  const cp = s * a.p >= COPY_SHIFT_FLOOR; const cq = s * a.q >= COPY_SHIFT_FLOOR
  if (cp && cq) return undefined
  const dir = s > 0 ? 'gain' : 'loss'
  if (cp) return { arm: 'p', dir, shift: a.p, other: a.q }
  if (cq) return { arm: 'q', dir, shift: a.q, other: a.p }
  return { dir, shift: NaN, other: NaN }
}

/**
 * Whether this sample carries a chrY, including on a panel that genotypes none of it.
 *
 * Thousands of chrY markers and not one call is a property of the PLATFORM, not of the sample, on a
 * chip that never genotypes chrY. Where that is what the file shows, the call rate says nothing and
 * only intensity is left, which is readable on bulk DNA and not on an amplified single cell. Null is
 * returned rather than a guess in the case that remains. On a chip that genotypes chrY the reading
 * is sexCall's, which takes the Y from its own markers.
 */
export function yPresent(o: SexChromosomeInput): boolean | null {
  return yRead(o).y
}

/** The Y reading, with the SexCall behind it where it came from one. */
function yRead(o: SexChromosomeInput): { y: boolean | null; call?: SexCall } {
  const off = o.centreOffset
  const call = sexCall(off ? { ...o.y, yLrr: o.y.yLrr.map((v) => v - off) } : o.y)
  const panelGenotypesY = o.chipGenotypesY === true || o.y.yCalled > 0 || o.y.yTotal < Y_CN_MIN_PROBES
  if (panelGenotypesY) return { y: call.yBearing, call }
  if (o.bulk === true && Number.isFinite(call.lrrShift) && Number.isFinite(o.xShift)) {
    return { y: call.lrrShift - o.xShift >= Y_BESIDE_X }
  }
  return { y: null }
}

/** The Y as a clause. A reading with a reason of its own (an uncalled Y, a Y not read) says it. */
const yClause = (y: boolean | null, call?: SexCall): string => call?.why
  ?? (y === true ? 'chrY is present by its calls and intensity'
    : y === false ? 'chrY is genotyped on this panel and not present'
      : 'this file cannot say whether chrY is present')

/** A Y the Y markers did not settle: it blocks every X-only constitution. A thin panel is not this. */
const notRead = (y: boolean | null, call?: SexCall): boolean => y === null && call?.why !== undefined

/** Why no X-only constitution is printed where the Y was not read. */
const NO_X_ONLY = 'with chrY not read, no constitution of X alone is printed'

/** A Y beside a heterozygous X: 47,XXY or a mix of cells, which one array does not separate. */
function yWithTwoX(call: SexCall | undefined): SexChromosomeCall {
  const y = call?.byAlleles ? `chrY is present: ${yAlleles(call)}` : 'chrY is present by its calls and intensity'
  return {
    xCopies: null, yBearing: true, constitution: '47,XXY or a mix of cells', aneuploid: false,
    why: `${y}; chrX reads two different X by its heterozygous calls. A Y with two different X is `
      + '47,XXY or a mix of cells, which one array does not separate',
  }
}

/**
 * On material shown to hold two copies, with a parent loaded or not, heterozygous calls on chrX are
 * a second reading of the X count: real on two genomes, which is the only material this is asked
 * of. The bands are callSex's: the female band is two X or more, the male band one X. A reading is
 * printed only where nothing measured contradicts it, so one X by its calls is never printed as two
 * by a level short of the copy step. With no parent the calls also stand where intensity does not.
 */
export function callSexChromosomes(input: SexChromosomeInput): SexChromosomeCall {
  const piece = xPieceOf(input)
  const c = readSexChromosomes(piece ? { ...input, xWhole: false } : input)
  const yWhy = yRead(input).call?.why
  const out = c.yBearing === null && yWhy ? { ...c, yWhy } : c
  return piece?.arm ? { ...out, xPiece: { ...piece, arm: piece.arm } } : out
}

function readSexChromosomes(input: SexChromosomeInput): SexChromosomeCall {
  const c = byIntensity(input)
  const call = yRead(input).call
  if (!input.hetSex || !input.diploid) return c
  const het = input.hetSex === 'female' ? 2 : input.hetSex === 'male' ? 1 : null
  if (het === null) return c
  const ratio = input.hetRatio == null ? '' : ` ${input.hetRatio.toFixed(2)}`
  const hetWhy = `heterozygous calls on chrX read ${het === 2 ? 'two X' : 'one X'} (chrX to autosome `
    + `heterozygosity ratio${ratio}, in the ${input.hetSex} band)`
  const y = c.yBearing
  const no = (why: string): SexChromosomeCall => ({
    xCopies: null, yBearing: y, constitution: 'unresolved', aneuploid: false, why,
  })
  if (c.xCopies !== null && (het === 1 ? c.xCopies !== 1 : c.xCopies === 1)) {
    return no(`the readings disagree: ${hetWhy}; by intensity, ${c.why}`)
  }
  if (!input.twoInsideNoise) return c
  if (het === 2 && y === true) return yWithTwoX(call)
  if (c.constitution !== 'unresolved') return { ...c, why: `by intensity, ${c.why}; and ${hetWhy}` }
  if (het === 2) {
    if (notRead(y, call)) return no(`${hetWhy}, and ${call!.why}: ${NO_X_ONLY}`)
    return { xCopies: 2, yBearing: y, constitution: 'XX', aneuploid: false,
      why: `${hetWhy}; intensity alone did not separate one X from two (${c.why})` }
  }
  // Two copy steps under is not one X, however few heterozygous calls X carries.
  if (y === true && !(input.xShift <= -2 * COPY_SHIFT_FLOOR)) {
    return { xCopies: 1, yBearing: y, constitution: 'XY', aneuploid: false,
      why: `${hetWhy}, and chrY is present by its calls and intensity` }
  }
  return no(`${hetWhy}, and ${y === false ? 'chrY is genotyped on this panel and not present'
    : notRead(y, call) ? call!.why : 'this file cannot say whether chrY is present'}: a male karyotype and a monosomy X are not `
    + 'separable from heterozygosity')
}

function byIntensity(input: SexChromosomeInput): SexChromosomeCall {
  const yr = yRead(input)
  const o = { ...input, yBearing: yr.y, yCall: yr.call }
  const none = (why: string): SexChromosomeCall => ({
    xCopies: null, yBearing: o.yBearing, constitution: 'unresolved', aneuploid: false, why,
  })
  const xWhy = o.xMissing ?? 'chromosome X carries no intensity on this file'
  // The same two gates the autosomes are held to: the shift is bigger than this array's own
  // noise, and it is big enough to be a chromosome.
  const detects = xDetects(o)
  const level = `chrX sits ${o.xShift.toFixed(2)} log2 from this sample's autosomes`
  if (o.twoInsideNoise && o.material?.staged) return whatXAndYShow(o, level, detects)
  if (!o.diploid && o.material?.haploid) {
    // One genome: one X at the autosomes' level, or none and a Y. Neither is a sex.
    const x = !Number.isFinite(o.xShift) ? `${xWhy}, so where chrX sits was not measured`
      : o.xShift >= COPY_SHIFT_FLOOR ? `${level}, a copy step or more over them, which in one genome is two X`
        : !detects ? `${level}, which in one genome is one X`
          : `${level}, under them by more than a copy step, which in one genome is no X`
    const y = yClause(o.yBearing, o.yCall)
    return none(`${o.material.why}, and in one genome one sex chromosome is the normal complement and `
      + `says nothing of a sex. ${x}; ${y}`)
  }
  if (!o.diploid) {
    return none(o.material?.why ?? 'this material is not expected to carry two of each chromosome, '
      + 'so one X is ordinary rather than evidence of anything')
  }
  if (!Number.isFinite(o.xShift)) {
    return none(`${xWhy}, so its copy number was not measured`)
  }
  // Beyond the noise and short of the copy step is neither level: on amplified single cells one X
  // reads -0.3 and the copy step is 0.40, so "not a copy step" is not "two copies".
  if (o.twoInsideNoise && !detects) {
    const zOut = o.xZ !== undefined && intensityDetects(o.xZ, true)
    if (zOut || Math.abs(o.xShift) >= COPY_SHIFT_FLOOR) {
      return none(`${level}, ${zOut ? "beyond this array's own noise but short of the "
        + `${COPY_SHIFT_FLOOR.toFixed(2)} log2 copy step` : `past the ${COPY_SHIFT_FLOOR.toFixed(2)} log2 `
        + "copy step but inside this array's own noise"}, so one X or two is not separable here`)
    }
    if (o.yBearing === true) {
      return none(`${level}, not a one-copy step, and chrY is present. A one-X level compressed by `
        + 'amplification and 47,XXY are not separable without a parent')
    }
  }
  const xCopies = !detects || o.xWhole === false ? 2 : o.xShift < 0 ? 1 : 3

  if (xCopies === 1) {
    if (o.yBearing === true) {
      return {
        xCopies,
        yBearing: o.yBearing,
        constitution: 'XY',
        aneuploid: false,
        why: `${level}, which is one copy, and chrY is present. One X and a Y is an ordinary male `
          + 'karyotype',
      }
    }
    if (o.yBearing === false) {
      return {
        xCopies,
        yBearing: o.yBearing,
        constitution: '45,X',
        aneuploid: true,
        why: `${level}, which is one copy, and chrY is measurable on this panel and absent. One X `
          + 'and no Y is a monosomy, not a male karyotype',
      }
    }
    return {
      xCopies,
      yBearing: null,
      constitution: 'unresolved',
      aneuploid: false,
      why: `${level}, which is one copy. Whether that is a male karyotype or a monosomy X turns `
        + `entirely on chrY, and ${notRead(o.yBearing, o.yCall) ? o.yCall!.why
          : 'this file carries too few chrY markers to say'}. The two are not separable here`,
    }
  }
  if (xCopies === 3 && notRead(o.yBearing, o.yCall)) {
    return none(`${level}, which is more than two copies, and ${o.yCall!.why}: ${NO_X_ONLY}`)
  }
  if (xCopies === 3) {
    return {
      xCopies,
      yBearing: o.yBearing,
      constitution: o.yBearing === true ? '47,XXY' : '47,XXX',
      aneuploid: true,
      why: `${level}, which is more than two copies${o.yBearing === true
        ? ', with chrY present' : ''}`,
    }
  }
  // TWO X WITH A Y IS A CLAIM, NOT A DEFAULT. Two X here only means chrX was not shown a copy step
  // under the autosomes, which on amplified material an XY cell often is not. 47,XXY stands where
  // bulk DNA holds chrX at its autosomes' level and heterozygous calls on X do not read one X.
  if (!o.twoInsideNoise && o.yBearing === true) {
    const twoSteps = o.xShift <= -2 * COPY_SHIFT_FLOOR
    if (o.hetSex === 'male' && !twoSteps) {
      const ratio = o.hetRatio == null ? '' : ` ${o.hetRatio.toFixed(2)}`
      return {
        xCopies: 1, yBearing: true, constitution: 'XY', aneuploid: false,
        why: `heterozygous calls on chrX read one X (chrX to autosome heterozygosity ratio${ratio}, `
          + `in the male band), and chrY is present by its calls and intensity; ${level}, not a `
          + 'copy step, which on this material does not separate one X from two',
      }
    }
    const atLevel = Math.abs(o.xShift) < COPY_SHIFT_FLOOR
      && !(o.xZ !== undefined && intensityDetects(o.xZ, true))
    if (!(o.bulk === true && atLevel)) {
      const called = !(o.xCallFraction !== undefined && o.xCallFraction < CALL_COLLAPSE)
      if (o.hetSex === 'female' && !(twoSteps && called)) return yWithTwoX(o.yCall)
      return {
        xCopies: null, yBearing: true, constitution: 'unresolved', aneuploid: false,
        why: twoSteps && called
          ? `${level}: chromosome X sits further below the autosomes than one copy, and its calls `
            + 'do not show it absent either, so this file does not settle what the cell holds'
          : `${level}, not a copy step, and chrY is present. On ${o.bulk === true
            ? 'bulk DNA with chrX away from the level of the autosomes' : 'amplified material'} this `
            + 'X level cannot separate one X from two, so XY and 47,XXY are not separable here',
      }
    }
  }
  if (notRead(o.yBearing, o.yCall)) return none(`${level}, not a copy step, and ${o.yCall!.why}: ${NO_X_ONLY}`)
  return {
    xCopies,
    yBearing: o.yBearing,
    constitution: o.yBearing === true ? '47,XXY' : 'XX',
    aneuploid: o.yBearing === true,
    why: o.yBearing === true
      ? `${level}, which is two copies, and chrY is present as well`
      : `${level}, ${o.xWhole === false ? 'moved by one arm only, so the whole X is' : 'which is'} two copies`,
  }
}

/**
 * With no parent, what chrX and chrY themselves show, with the ploidy added only where it is read.
 * One genome holds chrX at its autosomes' level or holds none, so chrX present a copy step under
 * the autosomes with a chrY is two genomes, XY, whatever the heterozygosity says. chrX at the
 * autosomes' level with no chrY is XX in two genomes and one X in one, which intensity cannot
 * separate. No aneuploid constitution is printed with no parent.
 */
function whatXAndYShow(
  o: SexChromosomeInput & { yBearing: boolean | null; yCall?: SexCall }, level: string, detects: boolean,
): SexChromosomeCall {
  const m = o.material!
  const none = (why: string): SexChromosomeCall => ({
    xCopies: null, yBearing: o.yBearing, constitution: 'unresolved', aneuploid: false, why,
  })
  const say = (constitution: Constitution, xCopies: 1 | 2 | null, why: string): SexChromosomeCall => ({
    xCopies, yBearing: o.yBearing, constitution, aneuploid: false, why,
  })
  if (!Number.isFinite(o.xShift)) {
    return none(`${o.xMissing ?? 'chromosome X carries no intensity on this file'}, so its level was `
      + 'not measured')
  }
  const zOut = o.xZ !== undefined && intensityDetects(o.xZ, true)
  const step = COPY_SHIFT_FLOOR.toFixed(2)
  const yText = yClause(o.yBearing, o.yCall)
  if (!detects && (zOut || Math.abs(o.xShift) >= COPY_SHIFT_FLOOR)) {
    return none(`${level}, ${zOut ? `beyond this array's own noise but short of the ${step} log2 copy step`
      : `past the ${step} log2 copy step but inside this array's own noise`}, so one X or two is not `
      + 'separable here')
  }
  if (detects && o.xShift > 0) {
    return none(`${level}, over the autosomes by more than a copy step. An extra X is not printed with `
      + 'no parent loaded')
  }
  if (detects) {
    const cf = o.xCallFraction
    if (cf !== undefined && Number.isFinite(cf) && cf < CALL_COLLAPSE) {
      return {
        ...none(`${level}, and chrX calls at ${(cf * 100).toFixed(0)}% of the genome's median rate, `
          + `under the ${(CALL_COLLAPSE * 100).toFixed(0)}% a chromosome that is there reaches: no X `
          + `template. ${yText}`),
        xNone: true,
      }
    }
    if (o.xShift <= -2 * COPY_SHIFT_FLOOR) {
      return none(`${level}: chromosome X sits further below the autosomes than one copy, and its calls `
        + 'do not show it absent either, so this file does not settle what the cell holds')
    }
    if (o.yBearing === true) {
      return say('XY', 1, `${level}, a copy step under the autosomes, and ${yText}. One genome cannot `
        + 'hold chrX a step under its autosomes, so this is two genomes: XY')
    }
    return none(`${level}, a copy step under the autosomes, and ${yText}. With no parent loaded a `
      + 'missing X is not printed: a male karyotype and a monosomy X are not separated here')
  }
  if (o.yBearing === true) {
    return none(`${level}, not a one-copy step, and chrY is present. A one-X level compressed by `
      + 'amplification and 47,XXY are not separable without a parent')
  }
  if (notRead(o.yBearing, o.yCall)) return none(`${level}, not a one-copy step, and ${yText}: ${NO_X_ONLY}`)
  if (m.haploid) {
    return say('one X', 1, `the normal complement of one genome: this cell is staged haploid and `
      + `${level}, the level of its autosomes`)
  }
  if (m.diploid) {
    return say('XX', 2, `${level}, which is two copies, and two copies of the autosomes are shown`)
  }
  return say('XX or one X', null, 'X at the level of the autosomes, no Y read: XX if this cell holds '
    + `two genomes, one X if it holds one, and this file does not settle which (${level}; ${m.why})`)
}

/** A row of the change list on the sex chromosomes: its direction and its words. */
/**
 * A row of the change list on the sex chromosomes, with every other statement made of the same
 * reading: the head of the sex line, the sex word and the badge (sexMaterial.sexSays).
 */
export interface SexRow {
  dir: 'loss' | 'gain' | 'none'
  says: string
  /** The sex line's head, before its reason. */
  head: string
  word: string
  /** Null where the reading names two possibilities and no one constitution. */
  badge: string | null
}

/**
 * The change-list row a sex-chromosome reading makes, or none. A constitution with a sex
 * chromosome missing or extra is a change; one that names two possibilities, one of them a change,
 * is a finding; a normal complement, or both possibilities normal, or no reading, is no row.
 *
 * NO X TEMPLATE IS A FACT THE PLOIDY DECIDES THE MEANING OF. With no chrY no sex chromosome is
 * left, a loss in one genome or two. With a chrY it is a loss in two genomes and the normal state of
 * one; where the stage does not show which, the row is a finding.
 */
export function sexRow(c: SexChromosomeCall, m?: SexMaterial): SexRow | null {
  const stated = (says: string, dir: 'loss' | 'gain'): SexRow =>
    ({ dir, says, head: c.constitution, word: says, badge: c.constitution })
  switch (c.constitution) {
    case '45,X': return stated('45,X: one X and no Y', 'loss')
    case '47,XXX': return stated('47,XXX: an extra X', 'gain')
    case '47,XXY': return stated('47,XXY: an extra X', 'gain')
    case '47,XXY or a mix of cells': return { dir: 'none', says: c.constitution, head: c.constitution,
      word: `not read: ${c.constitution}`, badge: c.constitution }
    case 'unresolved': break
    default: return null
  }
  if (!c.xNone) return null
  if (c.yBearing === false) {
    return { dir: 'loss', says: 'no X and no Y', head: 'No X and no Y found',
      word: 'no sex named: no sex chromosome was found', badge: 'no X, no Y' }
  }
  if (m?.diploid) return { dir: 'loss', says: 'no X', head: 'No X found', word: 'no sex named: no X was found', badge: 'no X' }
  if (m?.haploid && c.yBearing === true) return null
  return c.yBearing === true
    ? { dir: 'none', says: 'no X; one genome with a Y or two genomes with no X, which this file does not separate',
      head: 'No X found; one genome with a Y or two genomes with no X, which this file does not separate',
      word: 'not read: no X was found, and one genome with a Y is not ruled out', badge: null }
    : { dir: 'none', says: 'no X, and chrY not read: a loss unless this cell is one genome with a Y',
      head: 'No X found, and chrY not read', word: 'not read: no X was found and chrY was not read', badge: null }
}

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  Y_CN_MIN_PROBES = p.Y_CN_MIN_PROBES
  Y_BESIDE_X = p.Y_BESIDE_X
})
