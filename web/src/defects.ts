/**
 * What the defect display is told, separate from how it is drawn.
 *
 * Kept out of the .tsx for two reasons: node cannot strip JSX, so a component file cannot carry a
 * self-check, and this is the layer where getting it wrong matters. Showing a confident parent for
 * a region that never had one is the most damaging thing this UI could do, so the mapping that
 * decides it is testable on its own.
 */
import type { Segment } from './segments.ts'
import type { DosageVerdict } from './dosageOrigin.ts'
import type { OneParentVerdict } from './oneParentOrigin.ts'
import type { BothParentsVerdict } from './bothParentsOrigin.ts'
import type { GainAnnotation } from './parentage.ts'
import { segmentCoords } from './segments.ts'
import { locus } from './stage.ts'
import type { StageCall } from './stage.ts'
import { ORIGIN_UNREACHABLE, taxonomyFor, type Finding } from './abnormalities.ts'
import { directionOf, ORIGIN_WORD, split, type Mechanism, type Stretch } from './timing.ts'

/** What is known about one defect, gathered from whichever channels produced it. */
export interface Defect {
  chrom: string
  startBp: number
  endBp: number
  /**
   * What the change IS.
   *
   * The first four are the original three plus the whole-chromosome case; everything after them
   * comes from the taxonomy, and they are the same field on purpose. A reader compares rows, so a
   * copy-neutral event and a deletion must arrive in one list with one shape rather than in two
   * displays that cannot be read against each other.
   */
  kind: 'copy-loss' | 'copy-gain' | 'parental-absence' | 'whole-chromosome'
    | 'cnn-loh' | 'isodisomy' | 'segmental-upd' | 'triploidy' | 'haploidy' | 'complex'
    | 'monosomy' | 'trisomy' | 'segmental-deletion' | 'segmental-duplication' | 'gamete-de-novo'
    | 'sex-chromosomes'
  /** The region in genome-browser form, chr6:39,302-294,904. */
  locus: string
  /** Refined interval text where the breakpoint was localised, e.g. '+/- 61 kb'; on an arm-level
   *  call or a piece printed on its scan window, that its edges are not placed. */
  interval?: string
  /** An arm-level call: see Segment.arm. */
  arm?: 'p' | 'q'
  /** Whether the piece's edges were placed (segments.segmentCoords `localised`). False on a piece
   *  printed on its scan window or as an arm; absent on a row that is not a piece. */
  placed?: boolean
  /** Origin as the tool determined it, with the reason. */
  origin: 'paternal' | 'maternal' | 'unclear'
  why: string
  /** How the origin was reached, which decides how much weight it carries. */
  basis?: 'two-parent' | 'one-parent' | 'sibling' | 'homologue' | 'dosage'
  /** Which channel produced it. Genotypes where they exist, dosage where they have collapsed. */
  channel?: 'genotype' | 'dosage'
  /** Self-referenced centroid shift and its z, the dosage channel's own evidence. */
  shift?: number
  z?: number
  /** Mosaic fraction the shift implies, under the class the posterior found most probable. */
  impliedF?: number
  informative?: number
  posterior?: number
  /**
   * Calibrated probability that the named parent is the right one, and the band it lands in.
   *
   * A probability rather than a likelihood ratio or a bare label, because a reader compares rows:
   * an LR of 12 means different things at 100 markers and at 800, a confidence of 0.92 does not.
   * Every band carries its number including the weakest, since each is calibrated within itself.
   * What changes across bands is the words beside the number.
   */
  confidence?: number
  /** 'A' very confident, 'B' confident, 'C' weak direction only, 'D' weak not for reporting. */
  band?: string
  /**
   * Why the confidence is what it is, because the causes have different remedies: a low fraction
   * wants more cells of the same embryo, poor amplification wants a re-amplification, few markers
   * cannot be helped at a fixed platform, and an unresolved class wants the second parent.
   */
  limitedBy?: string
  /**
   * Whether this change came from the gamete or arose after fertilisation.
   *
   * Present only when two or more units of the same embryo were arrayed (timing.ts, rule B1).
   * `mechanismWhy` states how many units carry the change and how many read the chromosome
   * normal. `none` prints no origin word.
   */
  mechanism?: Mechanism
  mechanismWhy?: string
  /**
   * Set instead of `mechanism` where the change covers stretches the embryo reads differently: each
   * stretch with its own word (timing.stretchesOf). No one word stands for the whole change.
   */
  mechanismStretches?: Stretch[]
  /** Markers carrying an allele the loaded parent does not have. This is the Mendelian evidence
   *  itself rather than a summary of it: a parent who is AA has no B to give, and dropout removes
   *  alleles without inventing one, so a non-zero count cannot come from amplification loss. */
  exclusive?: number
  /** The material this was read from, carried so a chip can state it without a second lookup. */
  stage?: string
  /**
   * Margin behind an INHERITED call, in its own units, since that channel emits no confidence.
   *
   * How far the genome-level evidence sits past the level that would not support the class: an
   * absence above the explainable ceiling, or a heterozygous band below what a second parental
   * contribution produces.
   */
  inheritedMargin?: number
  /** Dropout the call was parameterised with, and how that figure was arrived at. */
  dropout?: number
  dropoutBasis?: string
  /**
   * Set where the CLASS itself precludes a parental origin, rather than the evidence being weak.
   *
   * These two must never look alike. A row graded F was measured and came out worthless; a row
   * carrying this was never measurable at any quality, and grading it F would imply an attempt
   * that was not made. Carried onto the defect so a display can tell them apart without
   * re-deriving it.
   */
  originBlocked?: string
  /**
   * Which step printed the row. The measured accuracy of a call follows the step, not the band,
   * so the chip word is chosen from this (pageSays.kindOf).
   */
  step?: 'whole-alleles' | 'whole-intensity' | 'imbalance' | 'run' | 'allele-scan' | 'window'
    | 'intensity' | 'finding' | 'sex'
  /** The run withholds every parent (ParentageResult.parentWithheld): the row names none, and a whole
   *  call from the alleles is still the call it is. */
  parentWithheld?: boolean
  /** A sex-chromosome row's own words (sexChromosome.sexRow): what the reading says the cell holds. */
  sexSays?: string
  /** A whole loss whose calls are at noise (parentage.ChromResult.noSignal): its words are NO_SIGNAL_SAYS. */
  noSignal?: boolean
  /** The class's words where they differ from KIND_WORD: with no parent loaded a homozygous stretch
   *  is named by what was measured (kindWordOf). */
  kindWord?: string
  /** The one-parent Mendelian test over the same interval, where it ran. */
  second?: { verdict: string; parent?: 'paternal' | 'maternal' | null }
  /** The scan's own pair: the missing-copy signal inside the call and with both copies present. */
  rate?: number
  nullRate?: number
  /** Intensity shift across the call in log2, as the scan measured it. */
  lrr?: number
}

/** Build the display list from a run's segments and whatever origin annotations exist for them. */
export function defectsFrom(
  segments: readonly Segment[],
  gains: readonly GainAnnotation[],
  losses: readonly GainAnnotation[],
  /** Single-parent calls, keyed by the same `where` string. The loaded parent's role decides
   *  whether 'known-parent-lost' reads paternal or maternal. */
  oneParent: readonly {
    where: string, verdict: string, posterior: number, markers: number, exclusive: number,
    why: string,
    /** Set when both parental arrays were loaded, in which case the parent is on the row. */
    twoParents?: boolean, parent?: 'paternal' | 'maternal' | null, corroborated?: boolean,
    /** Capped at B: this channel's failure mode is dropout, which is the same event as the
     *  observation, so no amount of evidence earns the top band. */
    band?: string,
  }[] = [],
  loadedParent: 'paternal' | 'maternal' = 'paternal',
  stage?: StageCall,
  /** Whole-chromosome calls from allele dosage, keyed `chrN`. Fill a gap the genotype channel
   *  cannot fill rather than competing with it: they never cover the same event. */
  dosageCalls: readonly {
    where: string, verdict: string, shift: number, z: number, impliedF: number,
    window: number, why: string,
    /** Calibrated confidence in the named parent, and the band it lands in. */
    confidence?: number, band?: string, limitedBy?: string,
  }[] = [],
): Defect[] {
  const byOne = new Map(oneParent.map((o) => [o.where, o]))
  const byDosage = new Map(dosageCalls.map((d) => [d.where, d]))
  const byWhere = new Map<string, GainAnnotation>()
  for (const a of [...gains, ...losses]) byWhere.set(a.where, a)
  return segments.map((sg) => {
    const co = segmentCoords(sg)
    const where = `chr${sg.chrom} ${(co.start / 1e6).toFixed(1)}-${(co.end / 1e6).toFixed(1)}Mb`
    const ann = byWhere.get(where)
    let origin: Defect['origin'] = ann?.origin?.startsWith('paternal') ? 'paternal'
      : ann?.origin?.startsWith('maternal') ? 'maternal' : 'unclear'
    // WHOSE ALLELES ARE MISSING IS WHAT THE CALL ITSELF SAYS. The absence scan runs once per
    // parent, over the markers where THAT parent is homozygous, so the run that produced a
    // parental-absence segment names the parent by construction and not by inference. Set only
    // where both parents are loaded, which is the only case the second run exists in.
    //
    // THE SECOND READING IS ON THE SEGMENT, NOT IN THE ANNOTATION MAP. The window allele share
    // is `sg.alleleGain`, attached to the segment by the scan. The first version of this block
    // compared the run against `ann` instead, which is keyed by a coordinate string rounded to
    // 0.1 Mb, and that key matched a parental-absence segment 0 times in 69 over the 31 public
    // cells: the two are built from different coordinates and never meet. So the conflict test
    // was unreachable and the claim that the share corroborated the run was empty.
    //
    // The share reads a loss the same way round as the run, by the sign of the shift: the
    // under-represented parent is the one whose copy went. That convention is scored against the
    // hand karyotype on 11 events, right on 11. Where it names the OTHER parent the two readings
    // of one region are in conflict and the row names no parent.
    //
    // NEITHER CHANNEL CARRIES A CALIBRATED PROBABILITY, so no confidence is attached to a parent
    // named this way. The run has no error model: if the segment is real the marker set makes the
    // parent follow. The share's own posterior is over the TILT, which is a different question
    // from which parent is depleted, and borrowing it here would put a number on a claim it was
    // not calibrated for.
    const byRun = sg.kind === 'parental-absence' && !sg.contested ? sg.absentParent : undefined
    const share = sg.kind === 'parental-absence' && Number.isFinite(sg.alleleGain?.shift ?? NaN)
      ? ((sg.alleleGain!.shift < 0) ? 'paternal' : 'maternal') : undefined
    const conflict = !!byRun && !!share && share !== byRun
    if (conflict || (sg.kind === 'parental-absence' && sg.contested)) origin = 'unclear'
    else if (byRun) origin = byRun
    // A parent named by the run takes no number from any other channel. A single-parent verdict's
    // posterior belongs to the parent IT named, and attaching it to a parent named elsewhere would
    // put a calibrated figure beside a claim it did not make.
    const namedByRun = !conflict && !!byRun && origin === byRun
    // A single-parent call names a parent where two-parent dosage could not, so it fills the gap
    // rather than overriding: two parents remain the stronger evidence where both were loaded.
    const one = byOne.get(where)
    if (origin === 'unclear' && one) {
      origin = mendelParent(one, loadedParent, sg.kind === 'copy-gain') ?? origin
    }
    // Dosage fills what genotypes could not reach. A whole chromosome is detected by its genotype
    // call rate collapsing, so on those events the genotype channel has no evidence left and this
    // is the only channel that can speak. It never overrides a genotype answer.
    const dose = byDosage.get(`chr${sg.chrom}`)
    // 'loaded-parent' and 'other-parent' replace the old 'known-parent-lost' / 'other-parent-lost'
    // on THIS channel. The old names presumed a loss, and a loss is exactly what the dosage channel
    // cannot presume: a gain inverts the sign, so the same shift names the opposite parent. The
    // verdict now comes from a posterior that marginalises the class rather than assuming it.
    const usedDosage = origin === 'unclear' && !!dose && namedAParent(dose.verdict)
    if (usedDosage && dose) {
      origin = parentNamed(dose.verdict as DosageVerdict, loadedParent) ?? origin
    }
    return {
      chrom: sg.chrom,
      startBp: co.start,
      endBp: co.end,
      locus: locus(sg.chrom, co.start, co.end),
      kind: sg.kind === 'copy-gain' ? 'copy-gain'
        : sg.kind === 'copy-loss' ? 'copy-loss' : 'parental-absence',
      interval: co.interval,
      placed: co.localised,
      arm: sg.arm,
      origin,
      why: (sg.arm
        ? `Arm-level call. The whole-chromosome test read chr${sg.chrom} as `
          + `${sg.kind === 'copy-gain' ? 'gained' : 'lost'}; read arm by arm, only the ${sg.arm} arm carries `
          + 'the change, and the piece scans place nothing of that kind on it, so it is reported on that '
          + 'arm. The change may cover part of the arm: where it starts and how far it runs are not '
          + 'placed. '
        : '') + (conflict
        ? `The run that found this segment reads ${byRun} alleles as the missing ones, and the `
          + `allele share inside the same window reads ${share}'s. Two readings of one region `
          + 'disagree, so no parent is named here. The region and its interval stand: what is in '
          + 'doubt is whose copy it was.'
        : sg.contested
        ? 'The absence scan called an overlapping region on this chromosome against BOTH parents. '
          + 'A single lost copy takes one parent\'s alleles with it, so both cannot be the missing '
          + 'ones here: either both copies are gone, which the intensity channel calls as a copy '
          + 'loss on its own evidence, or dropout over this window is wide enough to clear the '
          + 'scan\'s minimum. The region stands and no parent is named for it.'
        : byRun
          ? `The absence scan is run once per parent, over the markers where that parent is `
            + `homozygous. This segment came from the ${byRun} run, so the alleles missing here `
            + `are ${byRun} by construction rather than by inference. Whether that parent is `
            + `right is the same question as whether the segment is real.`
            + (share ? ' The allele share inside the window agrees.' : '')
          : ann?.why ?? (usedDosage ? dose?.why : undefined) ?? one?.why
            ?? 'No parental genotype was loaded for this run, so allele dosage cannot be oriented '
              + 'and the parent is not determined. The position and its interval are unaffected.'),
      basis: (ann || byRun) ? 'two-parent'
        : usedDosage ? 'dosage'
          : (one && origin !== 'unclear') ? 'one-parent' : undefined,
      channel: usedDosage ? 'dosage' : (one || byRun) ? 'genotype' : undefined,
      // EVERY CHANNEL SUPPLIES ITS OWN CONFIDENCE, taken from whichever one actually produced the
      // origin above. Before this, only dosage did, so a two-parent genotype call, the strongest
      // evidence here, printed a bare parent name while a weak dosage call printed 0.62 beside it.
      // The formatting told a reader the opposite of the truth.
      confidence: namedByRun ? undefined
        : usedDosage ? dose?.confidence
          : (ann && origin !== 'unclear') ? ann.confidence
            : (one && origin !== 'unclear') ? one.posterior : undefined,
      band: namedByRun ? undefined
        : usedDosage ? dose?.band
          : (ann && origin !== 'unclear') ? ann.band
            : (one && origin !== 'unclear') ? one.band : undefined,
      limitedBy: usedDosage ? dose?.limitedBy : undefined,
      shift: dose && Number.isFinite(dose.shift) ? dose.shift : undefined,
      z: dose && Number.isFinite(dose.z) ? dose.z : undefined,
      impliedF: dose && Number.isFinite(dose.impliedF) ? dose.impliedF : undefined,
      informative: one?.markers,
      posterior: one && Number.isFinite(one.posterior) ? one.posterior : undefined,
      exclusive: one?.exclusive,
      stage: stage?.stage,
      dropout: stage && Number.isFinite(stage.dropout) ? stage.dropout : undefined,
      dropoutBasis: stage?.basis === 'none' ? undefined : stage?.basis,
      step: sg.kind !== 'parental-absence' ? 'intensity'
        : sg.lrrShift !== undefined ? 'allele-scan' : byRun ? 'run' : 'window',
      second: one ? { verdict: one.verdict, parent: one.parent } : undefined,
      rate: Number.isFinite(sg.rate) ? sg.rate : undefined,
      nullRate: Number.isFinite(sg.nullRate) ? sg.nullRate : undefined,
      lrr: sg.lrrShift !== undefined && sg.lrrShift !== null && Number.isFinite(sg.lrrShift) ? sg.lrrShift : undefined,
    } as Defect
  })
}

// ---------------------------------------------------------------------------------------------
// Display helpers. Here rather than in the .tsx because node cannot strip JSX, and this is the
// layer where getting it wrong matters: a parent shown without its confidence reads as certain.

/**
 * The headline: whose copy, how sure, or that it could not be said.
 *
 * THE CONFIDENCE TRAVELS WITH THE PARENT AND IS NOT A SEPARATE CHIP. A parent named without a
 * number reads as certain, and on amplified material most of them are not: the measured accuracy
 * of a top-band call is 0.995 while the weakest band is 0.62. Those two must not look alike at a
 * glance, so the band label sits in the headline where the parent is, and the chips below carry
 * the evidence rather than the verdict.
 */
export const BAND_WORD: Record<string, string> = {
  A: 'very confident', B: 'confident', C: 'weak, direction only', D: 'weak, not for reporting',
  F: 'no usable evidence, direction only',
  // Not a band on the measured scale at all. The parent follows deductively from the genome-level
  // call, so there is no per-event accuracy to state and no number is emitted.
  // 12 of 12 correct against dissection truth, zero errors, floor 0.688 clustered on the
  // zygote. See INHERITED_VALIDATION.
  inherited: 'inherited from the genome-level call, 12 of 12 correct against dissection',
}
/**
 * What each class is called in a headline, in words rather than in the code's vocabulary.
 *
 * A reader of a clinical report should not have to know that 'cnn-loh' means the chromosome is
 * still there in two copies but both came from one parent. Every class gets a phrase.
 */
export const KIND_WORD: Record<string, string> = {
  aneuploidy: 'a whole chromosome gained or lost',
  'copy-gain': 'extra copy',
  'copy-loss': 'copy lost',
  'parental-absence': "parent's alleles absent",
  // The allele channel reads the two parents' shares as uneven on this chromosome while the
  // intensity stays at the cell's own level: an extra copy would read above it, so an extra copy
  // and a partial loss of the other parent's copy cannot be told apart, and no parent is named.
  'whole-chromosome': "the parents' shares are uneven, neither an extra copy nor a loss",
  monosomy: 'one copy only',
  trisomy: 'three copies',
  'segmental-deletion': 'segment deleted',
  'segmental-duplication': 'segment duplicated',
  'cnn-loh': 'both copies from one parent, copy number normal',
  isodisomy: 'both copies are the same parental homologue',
  'segmental-upd': 'segment from one parent only',
  triploidy: 'a third chromosome set',
  haploidy: 'one chromosome set only',
  complex: 'genome too disturbed to reference against',
  'gamete-de-novo': 'segment changed, gamete or post-fertilisation',
  'sex-chromosomes': 'the sex chromosomes read two ways',
}

/**
 * With no parental array loaded, the classes a homozygous stretch is read as, named by what was
 * measured: such a stretch also arises where the two parents share it by descent, and only a
 * parent's array tells that from both copies coming from one parent.
 */
export const NO_PARENT_KIND_WORD: Record<string, string> = {
  'cnn-loh': 'stretch with heterozygosity lost, copy number at the cell\'s level',
  isodisomy: 'whole chromosome with no heterozygous calls',
  'segmental-upd': 'stretch with no heterozygous calls',
}

/** A class's words, with no parent loaded or with one. */
export const kindWordOf = (kind: string, noParent?: boolean): string | undefined =>
  (noParent ? NO_PARENT_KIND_WORD[kind] : undefined) ?? KIND_WORD[kind]

/** Which way the copies went. A class that is neither a plain loss nor a plain gain has no
 *  direction, and the figure must not colour it as though it had one. */
export type Direction = 'gain' | 'loss' | 'none'
const PLAIN = new Set(['copy-loss', 'copy-gain', 'parental-absence', 'monosomy', 'trisomy',
  'segmental-deletion', 'segmental-duplication'])
export const direction = (gain: boolean, kind?: string): Direction =>
  (!kind || PLAIN.has(kind) ? (gain ? 'gain' : 'loss') : 'none')

/** The words of a whole loss whose calls are at noise (parentage.NO_TEMPLATE_HET). The array reads no
 *  DNA signal from the chromosome; the chromosome gone from the cell and a chromosome that did not
 *  amplify read the same, so the words name the first and say the second cannot be excluded. True at
 *  any ploidy: a cell with one genome has one copy to lose. */
export const NO_SIGNAL_SAYS = 'no DNA signal from this chromosome: consistent with the chromosome gone from the cell; '
  + 'a chromosome that did not amplify cannot be told from it on one array'
/** The same in two words, for a label: a figure's legend, a zoom's title, a table's state cell. */
export const NO_SIGNAL_WORD = 'no DNA signal'

export const headline = (d: Defect): string => {
  const where = d.chrom === 'genome' ? 'genome' : `chr${d.chrom}`
  // No copy is named lost and no parent is sought where the array reads no signal at all.
  if (d.noSignal) return `${where} ${NO_SIGNAL_WORD}`
  const what = d.kindWord ?? KIND_WORD[d.kind] ?? (d.kind === 'copy-gain' ? 'extra copy' : 'copy lost')
  // When a change arose is a different finding from whose it was, so it sits in the headline
  // whether or not a parent is named.
  const word = d.mechanismStretches ? 'origin read by stretch' : d.mechanism ? ORIGIN_WORD[d.mechanism] : ''
  const when = word ? ` · ${word}` : ''
  if (d.origin === 'unclear') {
    // A class that can never carry a parent must not read like one that merely failed to.
    return `${where} ${what}, ${originBlockedByClass(d.kind)
      ? 'no parental origin exists for this class'
      : 'origin not determined'}${when}`
  }
  return `${d.origin.toUpperCase()} ${what} · ${where}${when}`
}

/** Bands C and D are dimmed, so a weak number cannot be mistaken for a strong one at a glance. */
export const bandColour = (d: Defect): string => {
  if (d.origin === 'unclear') return 'var(--om-text-dim)'
  // An inherited call is deductive given the class, so it is not dimmed like a weak measurement.
  if (d.band === 'inherited') return 'var(--om-defect)'
  // F is not dim like C and D, which are weak but measured. It is the warning colour, because the
  // failure mode this whole grade exists to prevent is an unusable row being read as a quiet one.
  if (d.band === 'F') return 'var(--om-higher)'
  return d.band === 'C' || d.band === 'D' ? 'var(--om-text-dim)' : 'var(--om-defect)'
}

// ---------------------------------------------------------------------------------------------
// The taxonomy's findings, entering the same list as everything else.

/**
 * Turn a taxonomy finding into a defect, so it reaches every display the older events already do.
 *
 * THE POINT IS THAT THERE IS NO SECOND LIST. A copy-neutral event, an isodisomy and a deletion are
 * different measurements of the same kind of thing, and a reader compares them against each other.
 * Giving the new classes their own panel would have been easier and would have reproduced the
 * defect this release exists to fix, where the strongest evidence carried the least visible
 * confidence because it happened to be displayed somewhere else.
 *
 * ORIGIN IS BLOCKED FOR SOME CLASSES BY THE CLASS ITSELF, not by weak evidence, and the two must
 * not look alike. A triploidy has no parental origin available at any quality because band
 * structure cannot say whose the extra set is; a complex genome has none because self-reference has
 * failed. Both arrive here with the reason attached rather than as an empty field.
 */
export function findingToDefect(
  f: Finding,
  stage?: StageCall,
  /** The dosage call scored over this finding's own interval, where the class allows one. */
  scored?: {
    verdict: string, shift: number, z: number, impliedF: number, why: string,
    confidence?: number, band?: string, limitedBy?: string,
  },
  loadedParent: 'paternal' | 'maternal' = 'paternal',
): Defect {
  const blocked = f.originBlocked ?? (ORIGIN_UNREACHABLE.has(f.cls)
    ? taxonomyFor(f.cls)?.origin : undefined)
  // A blocked class is never scored, so a scored call on one would be a caller error rather than
  // evidence, and is ignored here rather than trusted.
  const use = blocked ? undefined : scored
  // Carried through, so the chip can say "not applicable" rather than the "no call" it shares with
  // a measurement that failed.
  const named = use && namedAParent(use.verdict)
  return {
    chrom: f.chrom,
    startBp: f.startBp,
    endBp: f.endBp,
    locus: f.chrom === 'genome' ? 'whole genome' : locus(f.chrom, f.startBp, f.endBp),
    kind: f.cls as Defect['kind'],
    origin: (named && parentNamed(use.verdict as DosageVerdict, loadedParent)) || 'unclear',
    originBlocked: blocked,
    // Each part is a sentence: it starts with a capital where it is joined to the one before.
    why: [f.evidence, blocked, use?.why, f.flag].filter(Boolean).map((x, i) => (i ? `${x![0].toUpperCase()}${x!.slice(1)}` : x)).join('. '),
    // Absent where nothing scored an origin, so a missing basis never implies a channel spoke and
    // declined. Where one did, this is the SAME dosage channel the older events use.
    basis: named ? 'dosage' : undefined,
    channel: use ? 'dosage' : undefined,
    confidence: named ? use.confidence : undefined,
    band: named ? use.band : undefined,
    limitedBy: named ? use.limitedBy : undefined,
    shift: use && Number.isFinite(use.shift) ? use.shift : undefined,
    z: use && Number.isFinite(use.z) ? use.z : undefined,
    impliedF: use && Number.isFinite(use.impliedF) ? use.impliedF : undefined,
    stage: stage?.stage,
    step: 'finding',
  }
}

/** True where the class itself, rather than the evidence, is what stops a parent being named. */
export const originBlockedByClass = (kind: string): boolean =>
  ORIGIN_UNREACHABLE.has(kind as never)

/**
 * Attach per-event timing to defects, matched by overlap rather than by identical edges.
 *
 * MATCHED BY OVERLAP FOR THE SAME REASON THE UNIFORMITY TEST USES IT. Two biopsies of one embryo do
 * not place a breakpoint identically, and the defect list and the uniformity list are built from
 * different passes over the same events, so requiring identical coordinates would drop the match on
 * exactly the events that have one.
 *
 * Absent uniformity leaves every defect untouched, which is the single-unit case: the report then
 * says what a second array would supply rather than showing a blank field.
 */
/**
 * Which parent a verdict names, if any.
 *
 * TWO CHANNELS, TWO VOCABULARIES, ONE PLACE THEY ARE READ. The Mendelian channel says whose copy
 * was LOST. The dosage channel cannot know the copy-number class, so it says whose copy the shift
 * points at and never says "lost". Both answer the one question a reader asks, and both were
 * spelled out inline at every call site until one of them drifted.
 *
 * The switch is exhaustive. The `never` at the end makes a new or renamed verdict a compile error
 * HERE, instead of a silent "no parent" at whichever call sites were not updated.
 */
export function parentNamed(
  verdict: DosageVerdict | OneParentVerdict | BothParentsVerdict,
  loaded: 'paternal' | 'maternal',
): 'paternal' | 'maternal' | null {
  const other = loaded === 'paternal' ? 'maternal' : 'paternal'
  switch (verdict) {
    case 'loaded-parent':
    case 'known-parent-lost':
      return loaded
    case 'other-parent':
    case 'other-parent-lost':
      return other
    // THE TWO-PARENT VERDICTS NAME NOBODY HERE, and that is not an oversight. With both arrays
    // loaded the parent is on the row itself, in `parent`, because it comes from which SIDE
    // answered and no verdict string carries that. Read those rows with `mendelParent` below,
    // never with this function alone. They are listed so the switch stays exhaustive: a new
    // verdict anywhere becomes a compile error here rather than a silent "no parent".
    case 'parent-lost':
    case 'contradiction':
    // Every remaining verdict named nobody, whatever its reason for refusing.
    case 'both-present':
    case 'refused':
    case 'not-evaluable':
    case 'imbalance-unassigned':
    case 'array-excluded':
    case 'class-inverted-risk':
    case 'no-imbalance':
      return null
    default: {
      const unhandled: never = verdict
      return unhandled
    }
  }
}


/**
 * Everything about a run that should stop the person reading it, in one list.
 *
 * ONE IMPLEMENTATION, FOR THE SAME REASON THE SCORER HAS ONE. These three checks were each computed
 * by `scoreSample` and displayed by NOTHING: not the page, not the report, not the command line. An
 * audit of the three surfaces found zero of the three anywhere. The run decided a sample was too
 * damaged to interpret, or that the material was not what the operator declared, or that the
 * parental array was not the sex its slot requires, and then every surface printed the findings as
 * though none of that had happened.
 *
 * ORDERED BY WHAT IT COSTS THE READER. A wrong parental slot invalidates every name in the report,
 * so it goes first. An uninterpretable sample invalidates the findings but not the positions. A
 * declaration the array disagrees with changes how the numbers should be read without invalidating
 * them.
 */
export function runAlerts(r: {
  relationship?: {
    verdict: string; oppositeHomRate: number; oppositeHomMarkers: number
    windowSpread: number; windows: number
  }
  parentSanity?: { conflict?: string; headline: string; why: string }
  parentSanityOther?: { conflict?: string; headline: string; why: string }
  parentGenomeNotices?: { headline: string; body: string }[]
  integrity?: { level: string; headline: string; why: string; limits: string }
  stageAgreement?: {
    agrees: boolean; ploidyConflict: boolean; notice: string
    declared?: string; inferred: { stage: string }
  }
  fileNotices?: { key: string; headline: string; body: string }[]
}): { key: string; headline: string; body: string }[] {
  // The file itself first: what it does not hold bounds everything read from it. See fileScope.ts.
  const out: { key: string; headline: string; body: string }[] = [...r.fileNotices ?? []]
  // NO RELATIONSHIP ALERT, AND THE MEASUREMENT IS WHY. An earlier version raised one whenever the
  // loaded array read `unrelated` against the sample. On amplified material that fires on CORRECT
  // runs: a real blastomere against its genetically confirmed father reads 0.0276 opposite
  // homozygotes over 524,821 markers, against a 0.020 gate measured on bulk adult DNA.
  //
  // A per-material threshold was then measured and does not rescue it. Over the 40 usable trios of
  // GSE148488, a true parent reaches 0.0831 on trophectoderm where an unrelated donor starts at
  // 0.0567: no threshold separates them on the commonest PGT material. See
  // audit/relatedness-by-material.ts for the full table.
  //
  // `relationship` is still on the result and still reported, because it is real information about
  // what was loaded and it is what let this defect be found. It raises nothing. An alarm that fires
  // on the correct run trains an operator to ignore alarms, which costs more than having none.
  for (const p of [r.parentSanity, r.parentSanityOther]) {
    if (p?.conflict) out.push({ key: p.conflict, headline: p.headline, body: p.why })
  }
  // Whose genome this is comes before anything read against the parent. See parentGenome.ts.
  for (const n of r.parentGenomeNotices ?? []) out.push({ key: n.headline, ...n })
  // A disturbed genome is usable: its alert only counts changes, and the change list already does,
  // by the counting rule. Only an uninterpretable one stops a reader.
  if (r.integrity && r.integrity.level !== 'intact' && r.integrity.level !== 'disturbed') {
    out.push({
      key: `integrity-${r.integrity.level}`,
      headline: r.integrity.headline,
      body: [r.integrity.why, r.integrity.limits].filter(Boolean).join(' '),
    })
  }
  if (r.stageAgreement && !r.stageAgreement.agrees) {
    out.push({
      key: `stage-${r.stageAgreement.declared ?? 'none'}-${r.stageAgreement.inferred.stage}`,
      headline: r.stageAgreement.ploidyConflict
        ? 'THE DECLARED MATERIAL AND THE ARRAY DISAGREE ABOUT PLOIDY.'
        : 'The declared material is not what this array reads.',
      body: r.stageAgreement.notice,
    })
  }
  return out
}

/**
 * The parent a Mendelian origin row names as the ORIGIN OF THE EVENT.
 *
 * ONE PLACE, because there are now two ways a row can carry a parent and a caller that knows about
 * only one of them silently drops the other. With a single parental array the parent is derived
 * from the verdict and the role of the array that was loaded. With BOTH arrays the parent is on the
 * row, because it comes from which side reported its own copy absent, and that is not recoverable
 * from a verdict string. See bothParentsOrigin.ts for why only that direction is believed.
 *
 * AND ON A GAIN IT NAMES NOBODY, WHICH IS WHY `isGain` IS REQUIRED RATHER THAN OPTIONAL.
 *
 * Every channel underneath answers ONE question: whose copy is ABSENT here. On a loss that is the
 * origin of the loss and the two coincide. On a gain they are opposites, and the arithmetic is not
 * subtle. An isodisomic trisomy carries three copies from one parent and none from the other, so
 * the Mendelian channel correctly reports the other parent's copy missing; but with three copies
 * present and none of them hers, the EXTRA copy is his. Passing that answer through as the origin
 * of a copy-gain prints the wrong parent at the confidence of a right one.
 *
 * This is the same inversion that runs through this tool's history: a gain flips the sign map that
 * loss and copy-neutral share, so any quantity read as "whose copy is affected" reverses meaning
 * when the class changes. The row itself stays true and is still shown, under a heading that says
 * whose copy is absent. What is withheld is the leap from that to the origin of the gain, which
 * would need the allelic ratio splitting one-third against two-thirds and is not measured here.
 */
export function mendelParent(
  row: {
    verdict: string
    parent?: 'paternal' | 'maternal' | null
    twoParents?: boolean
  },
  loaded: 'paternal' | 'maternal',
  /** Whether the event at this locus is a copy GAIN. Required: see above. */
  isGain: boolean,
): 'paternal' | 'maternal' | null {
  if (isGain) return null
  if (row.twoParents) return row.parent ?? null
  return parentNamed(row.verdict as OneParentVerdict, loaded)
}


/**
 * Did the dosage channel NAME a parent?
 *
 * Two verdicts name one; every other verdict named nobody, whatever its reason for refusing. Any
 * caller that instead tests for one specific refusal drops all the others, so a verdict added or
 * renamed later opts silently out of whatever that caller does for unnamed rows.
 */
export const namedAParent = (verdict: string | undefined): boolean =>
  verdict === 'loaded-parent' || verdict === 'other-parent'

/**
 * The origin of each change, from the timing of its own row. An entry is the row it was timed
 * from (timing.timeGroup over this sample's own card rows), so it matches by chromosome, edges and
 * kind, and a row never borrows the timing of another change on its chromosome.
 */
export function withMechanism(
  defects: Defect[],
  uniformity?: readonly {
    chrom: string, startBp: number, endBp: number, kind: string,
    mechanism: Mechanism, why: string, stretches?: Stretch[],
  }[],
): Defect[] {
  if (!uniformity?.length) return defects
  return defects.map((d) => {
    const hit = uniformity.find((u) => u.chrom === d.chrom && u.startBp === d.startBp
      && u.endBp === d.endBp && u.kind === d.kind)
    if (hit?.stretches && split(hit.stretches)) return { ...d, mechanismStretches: hit.stretches }
    // A gain or loss of a grouped cell with no origin keeps its reason, so the opened row says why,
    // as the report's timing table does. A row with no direction is not timed.
    if (hit?.mechanism === 'none') return directionOf(d.kind) ? { ...d, mechanism: 'none', mechanismWhy: hit.why } : d
    return hit ? { ...d, mechanism: hit.mechanism, mechanismWhy: hit.why } : d
  })
}

/**
 * Sentences, kept with their terminator so rejoining them reads normally.
 *
 * Splits only at a period FOLLOWED BY WHITESPACE. A decimal point never is, so "0.78x" stays one
 * token. Splitting on every period breaks numbers apart and leaves the shared/unique grouping
 * comparing half-sentences instead of sentences.
 */
export const sentences = (s: string): string[] =>
  s.split(/(?<=\.)\s+/).map((x) => x.trim()).filter(Boolean)
