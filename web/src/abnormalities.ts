/**
 * The full taxonomy of chromosomal abnormality this platform can and cannot see, and the detectors
 * for the classes that were previously missing.
 *
 * WHY A TAXONOMY AND NOT JUST MORE DETECTORS. Until now this tool found three things: a parental
 * absence, a copy loss and a copy gain. Everything else an embryologist might be looking at was
 * simply not looked for, and silence read as absence. A reader had no way to tell "this array has
 * no uniparental disomy" from "this tool has never checked for uniparental disomy". So every class
 * is enumerated here, including the ones that cannot be answered, and each carries what it rests on
 * and what would be needed to reach it. A class that is impossible on this material says so rather
 * than not appearing.
 *
 * THE ORIGIN MACHINERY IS SHARED, NOT DUPLICATED. Every finding produced here is scored for
 * parental origin through the same posterior, the same four bands and the same class-inversion veto
 * as the events that came before it, because a taxonomy whose new classes carried a different kind
 * of confidence would be worse than no taxonomy: a reader compares rows.
 *
 * WHAT IS INHERITED. The detectability of each class, the floors, and the three limits that cannot
 * be lifted come from a methods review of this platform and its literature
 * (audit/CONSULT-calibrated-origin.txt, section 3). The thresholds carry their sources inline. The
 * arithmetic and the guards are computed here and checked in abnormalities.check.ts.
 */
import { CHIP, onChip } from './platform.ts'
import type { Material } from './dosageOrigin.ts'

export type AbnormalityClass =
  | 'monosomy'
  | 'trisomy'
  | 'segmental-deletion'
  | 'segmental-duplication'
  | 'cnn-loh'
  | 'isodisomy'
  | 'heterodisomy'
  | 'segmental-upd'
  | 'triploidy'
  | 'haploidy'
  | 'complex'
  | 'gamete-de-novo'
  | 'reverse-segregation'
  | 'tandem-vs-inserted'

export interface TaxonomyEntry {
  cls: AbnormalityClass
  label: string
  /** Whether this tool attempts it at all, and if not, why not. */
  detectable: 'yes' | 'partly' | 'no'
  /** The measurement it rests on. */
  by: string
  /** What a parental origin for it rests on, or why none is available. */
  origin: string
  /** Stated where the answer is a hard limit rather than a floor that better data would clear. */
  limit?: string
}

/**
 * Ask 3, closed as measured and declared a stated limit by the owner, 22 November 2026: the parent's
 * heterozygous markers were measured three ways (18 November, R2, and rule J on 22 November) and found
 * no gain the intensity reading misses (1 of 21 at real size with or without them). What they do is name
 * the parent of a gain once found.
 */
export const HET_MARKERS_FIND_NO_GAIN = 'A STATED LIMIT: markers where a parent is heterozygous do not '
  + 'find a gain. Measured three ways, they found no gain the intensity reading misses. They name the '
  + 'parent of a gain once it is found: right on 77 of 77 calls with one parent and 13 of 14 with two.'

/**
 * Every class, including the four that cannot be answered.
 *
 * The impossible entries are the point of the table rather than an appendix to it. Three of them
 * are hard limits that no array of this platform clears at any quality, and naming them stops both
 * a reader and a future contributor from chasing them.
 */
export const TAXONOMY: readonly TaxonomyEntry[] = [
  {
    cls: 'monosomy', label: 'Whole-chromosome monosomy', detectable: 'yes',
    by: 'call-rate collapse with the direction of the log2R shift',
    origin: 'allele dosage, self-referenced against the array\'s own genome',
  },
  {
    cls: 'trisomy', label: 'Whole-chromosome trisomy', detectable: 'yes',
    by: 'call-rate collapse with the direction of the log2R shift',
    origin: 'allele dosage, plus band occupancy at parent-heterozygous markers for the mechanism: '
      + 'both parental homologues reported positively, the alternative only by exclusion',
    limit: HET_MARKERS_FIND_NO_GAIN,
  },
  {
    cls: 'segmental-deletion', label: 'Segmental deletion', detectable: 'yes',
    by: 'per-chromosome scan against an external null, at 12 Mb and above',
    origin: 'allele dosage over the interval',
  },
  {
    cls: 'segmental-duplication', label: 'Segmental duplication', detectable: 'yes',
    by: 'per-chromosome scan against an external null, at 12 Mb and above',
    origin: 'allele dosage over the interval, with the class-inversion veto where a small gain and '
      + 'a small loss are both consistent',
    limit: HET_MARKERS_FIND_NO_GAIN,
  },
  {
    cls: 'cnn-loh', label: 'Copy-neutral loss of heterozygosity', detectable: 'yes',
    by: 'heterozygosity depletion against the array\'s own background, with copy number unchanged',
    origin: 'allele dosage. This is the LARGEST-signal class, deviation f/2 against f/(4-2f) for a '
      + 'loss, because copy number never changes and the caller never degrades',
  },
  {
    cls: 'isodisomy', label: 'Uniparental isodisomy, whole chromosome', detectable: 'yes',
    by: 'a long run of homozygosity spanning the chromosome, with copy number two',
    origin: 'allele dosage, and the untransmitted-haplotype channel identifies WHICH homologue',
  },
  {
    cls: 'heterodisomy', label: 'Uniparental heterodisomy, whole chromosome', detectable: 'no',
    by: 'nothing available from the embryo alone: copy number is two and heterozygosity is normal',
    origin: 'not reachable',
    limit: 'A HARD LIMIT, not a floor. Both parents plus the embryo are required, and 32% of '
      + 'confirmed uniparental disomy shows no significant homozygous stretch at all, so absence '
      + 'of a stretch is not evidence of absence of disomy.',
  },
  {
    cls: 'segmental-upd', label: 'Segmental uniparental disomy', detectable: 'partly',
    by: 'a run of homozygosity above the reporting length, with copy number unchanged',
    origin: 'allele dosage over the run',
    limit: 'Threshold-bound and overlapping the normal population: runs of this length occur '
      + 'without disomy, and consanguinity produces them across many chromosomes at once. A '
      + 'consanguinity flag accompanies the call rather than being folded into it.',
  },
  {
    cls: 'triploidy', label: 'Triploidy', detectable: 'yes',
    by: 'genome-wide allele-fraction band structure: mass at one third and two thirds with the '
      + 'half band vacated, which a diploid genome cannot produce',
    origin: 'the PLOIDY is called with no parent at all. WHOSE the extra set is comes from allele '
      + 'fraction at the loaded parent\'s homozygous markers: their allele sits at one third if '
      + 'the extra set is the other parent\'s and at two thirds if it is theirs, which is a third '
      + 'of the scale apart. Needs a genotyped parent, which every run this tool is built for has',
  },
  {
    cls: 'haploidy', label: 'Haploidy', detectable: 'yes',
    by: 'genome-wide heterozygosity at or below the haploid ceiling',
    origin: 'which parent contributed the single set, at 0.9911 measured over 112 chromosomes',
  },
  {
    cls: 'complex', label: 'Complex or chaotic genome', detectable: 'yes',
    by: 'the share of autosomes deviating from the array\'s own centre',
    origin: 'the DOSAGE channel refuses: it is self-referenced against the array\'s own genome and '
      + 'this genome has no undisturbed part left to reference against. The obligate-het channel '
      + 'does not refuse, because it is Mendelian rather than self-referenced: a parent who is AA '
      + 'has no B to give, and that holds however disturbed the rest of the genome is',
  },
  {
    cls: 'gamete-de-novo', label: 'Segmental change introduced by the gamete', detectable: 'partly',
    by: 'a segmental event whose origin resolves to one parent',
    origin: 'the same as any segmental event',
    limit: 'Separating a gamete-borne change from one after fertilisation needs a SECOND UNIT of '
      + 'the same embryo: a change carried by the gamete is in every cell, one after fertilisation '
      + 'is in a lineage or reciprocal between daughter cells. One cell cannot do it.',
  },
  {
    cls: 'reverse-segregation', label: 'Reverse segregation', detectable: 'no',
    by: 'nothing: in 20 of 26 observed cases the copy number was NORMAL',
    origin: 'not reachable',
    limit: 'A NAMED BLIND SPOT. Both homologues separate sister chromatids at the first division '
      + 'and non-sisters at the second, leaving pericentromeric heterozygosity that the classical '
      + 'rule reads as a first-division error when the physical event was equational. It was the '
      + 'most frequent non-canonical pattern across 23 complete meioses. No marker density fixes '
      + 'this: the rule is wrong rather than underpowered.',
  },
  {
    cls: 'tandem-vs-inserted', label: 'Tandem versus inserted duplication', detectable: 'no',
    by: 'nothing: neither the allelic nor the intensity channel carries positional information '
      + 'about where a duplicated segment landed',
    origin: 'not applicable',
    limit: 'A HARD LIMIT of the platform rather than of this tool.',
  },
]

export const taxonomyFor = (cls: AbnormalityClass): TaxonomyEntry | undefined =>
  TAXONOMY.find((t) => t.cls === cls)

// ---------------------------------------------------------------------------------------------
// Thresholds, each with the measurement behind it.

/**
 * Length at which a homozygous run is worth reporting, in megabases.
 *
 * From the clinical cytogenetics literature rather than chosen here. Below it, runs are common in
 * the normal population and reporting them would generate far more false uniparental disomy than
 * real.
 */
export const LCSH_REPORT_MB = 13.5

/**
 * Share of confirmed uniparental disomy that shows NO significant homozygous stretch.
 *
 * Carried so it can be stated wherever a negative result is shown. A run-based detector cannot see
 * heterodisomy at all, so "no run found" must never be presented as "no disomy".
 */
export const UPD_NO_STRETCH_RATE = 0.32

/**
 * The false-positive generator for anything built on heterozygosity depletion.
 *
 * Measured: 1% of windows with no event present already read 40% het-depleted, from dropout that
 * clusters rather than scattering. So a depletion threshold set at or below 0.40 would call
 * copy-neutral LOH on one window in a hundred of a clean array. The shipped threshold sits above
 * it, and the gap between them is the whole margin this detector has.
 */
export let CLUSTERED_DROPOUT_DEPLETION = CHIP.CLUSTERED_DROPOUT_DEPLETION
export let CLUSTERED_DROPOUT_RATE = CHIP.CLUSTERED_DROPOUT_RATE

/** Depletion a window must reach before copy-neutral LOH is called, set clear of the above. */
/**
 * Least background heterozygosity at which a RELATIVE depletion still measures something.
 *
 * Below this the array has so little heterozygosity that losing it is not an observable event, and
 * the ratio the test is built on is dominated by counting noise. Set where the relative error of
 * the rate, about 1/sqrt(called x background), stays under 10% for the window sizes this scans at.
 */
export let LOH_MIN_BACKGROUND_HET = CHIP.LOH_MIN_BACKGROUND_HET

/**
 * Least expected heterozygotes in a window before its rate is used at all.
 *
 * MEASURED, on arrays where any firing at all is an artefact. Two of this project's arrays are
 * bulk diploid and biparental by construction, call rate 0.98 with heterozygosity 0.170 and 0.172,
 * so a copy-neutral call anywhere in them is a false positive by definition. Sliding this
 * detector's own test across them at a range of window sizes:
 *
 *   window (markers)   600     900    1200    1500    1800    2100
 *   false-positive     0.0097  0.0029 0.0023  0.0020  0.0012  0.0000
 *   rate               0.0077  0.0047 0.0039  0.0010  0.0000  0.0000
 *
 * At the 600 the scan uses, about one window in 110 fires on a genome carrying no event at all,
 * reaching a depletion of 0.90 against a threshold of 0.65. The rate reaches zero at 1,800 to
 * 2,100 markers, where the worst depletion seen is 0.54 to 0.64.
 *
 * Expressed as EXPECTED HETEROZYGOTES, which is the quantity a window can test without knowing the
 * array's tier, the zero-crossing sits at 146 to 362 across seven arrays spanning heterozygosity
 * 0.040 to 0.172. Four hundred clears the worst of them. On amplified material this is what makes
 * the guard bite: at heterozygosity 0.04 it demands 10,000 markers, and the same sweep measured
 * false-positive rates of 0.066 to 0.290 at 600 markers on that material.
 *
 * The earlier value of 100 was reasoned from the relative error of a ratio and was too low by a
 * factor of 3.6. This one is measured.
 */
export const LOH_MIN_EXPECTED_HET = 400

export let LOH_DEPLETION = CHIP.LOH_DEPLETION

/**
 * Share of deviant autosomes above which NO origin is called, at any confidence.
 *
 * Every origin statistic in this project is self-referenced: a chromosome is measured against the
 * rest of the array's own genome. Past this point there is no undisturbed remainder to reference
 * against, and the statistic measures the reference as much as the target. All 70 whole-chromosome
 * losses in the series this was measured on sit here, which is why they were never assignable.
 */
export const COMPLEX_DEVIANT_FRACTION = 0.30
/**
 * Call rate below which self-reference is refused, for the same reason. A property of the array
 * rather than the genome: `integrity.ts` reports it as a damaged sample, and it is not a `complex`
 * finding.
 */
export let COMPLEX_CALL_RATE = CHIP.COMPLEX_CALL_RATE

/** Allele-fraction bands a triploid genome occupies, and the one it vacates. */
export const TRIPLOID_BANDS = [1 / 3, 2 / 3] as const
export const DIPLOID_BAND = 0.5
export let PLOIDY_BAND_HALF_WIDTH = CHIP.PLOIDY_BAND_HALF_WIDTH
/** Occupancy at the two triploid bands, above which a third set is present. */
export let TRIPLOID_OCCUPANCY = CHIP.TRIPLOID_OCCUPANCY
/** Occupancy at the half band, below which a diploid genome is excluded. */
export let DIPLOID_VACATED = CHIP.DIPLOID_VACATED
/** Markers below which the occupancy statistic is not attempted. */
export const MIN_MARKERS_PLOIDY = 400

/**
 * Runs of homozygosity across this many chromosomes at once, which reads as consanguinity.
 *
 * Uniparental disomy affects one chromosome. Shared parental ancestry produces long homozygous
 * runs on many, and the two are indistinguishable one chromosome at a time. So the count is what
 * separates them, and where it is reached the disomy calls are flagged rather than withdrawn: the
 * finding is still real, its interpretation is what changes.
 */
export const CONSANGUINITY_CHROMOSOMES = 4

// ---------------------------------------------------------------------------------------------
// Detectors.

export interface Finding {
  cls: AbnormalityClass
  chrom: string
  startBp: number
  endBp: number
  /** True where the finding spans the whole chromosome rather than an interval within it. */
  wholeChromosome: boolean
  /** What was measured, in the units it was measured in. */
  evidence: string
  /** Set where the class itself blocks an origin call, independently of the evidence. */
  originBlocked?: string
  /** Set where the finding is real but its interpretation is contested by something else. */
  flag?: string
}

export interface WindowStat {
  chrom: string
  startBp: number
  endBp: number
  /**
   * Whether this window spans the whole chromosome, which decides which detection floor applies.
   *
   * NOT COSMETIC. A 12 Mb-scale interval on amplified material has NO floor at any mosaic fraction
   * with one parent, while a whole chromosome on the same material has 0.399. Reporting a
   * whole-chromosome copy-neutral event as a segment sent every one of them to the segment floor
   * and came back not-evaluable, so the class was detected and then refused an origin for a reason
   * that did not apply to it.
   */
  wholeChromosome?: boolean
  /** Markers called in the window, and how many of those are heterozygous. */
  called: number
  het: number
  /** Mean window log2R, self-referenced. Used only to keep copy number out of the LOH call. */
  logR?: number
}

/**
 * Copy-neutral loss of heterozygosity: heterozygosity gone while the DNA stayed.
 *
 * BOTH HALVES ARE REQUIRED AND THE SECOND IS WHAT MAKES IT COPY-NEUTRAL. Depleted heterozygosity
 * on its own is equally the signature of a deletion, which removes one copy and every heterozygote
 * with it. The intensity channel is what separates them, so a window whose log2R has moved is not
 * called here: it belongs to the deletion detector. Where no intensity is supplied the class is
 * reported as loss-or-copy-neutral rather than guessed at.
 */
export function detectLoh(
  windows: readonly WindowStat[],
  opts: {
    backgroundHet?: number; depletion?: number; logRTolerance?: number
    /** The sample's zygosity. A genome with one parental contribution is excluded outright. */
    zygosity?: string
  } = {},
): Finding[] {
  const need = opts.depletion ?? LOH_DEPLETION
  const tol = opts.logRTolerance ?? CHIP.LOH_LOGR_TOLERANCE
  // A GENOME THAT IS HOMOZYGOUS BY CONSTRUCTION HAS NO HETEROZYGOSITY TO LOSE, so "copy-neutral
  // loss of heterozygosity" is not a well-defined event in it and every window is a candidate.
  // This is the first of two guards and the decisive one where the caller knows the zygosity.
  if (opts.zygosity?.startsWith('uniparental')) return []
  const usable = windows.filter((w) => w.called > 0)
  if (usable.length < 3) return []
  // The array's own background, so a globally low-heterozygosity sample is not called end to end.
  const background = opts.backgroundHet
    ?? (usable.reduce((a, w) => a + w.het, 0) / usable.reduce((a, w) => a + w.called, 0))
  if (!(background > 0)) return []
  // AND THE MEASUREMENT MUST BE STABLE, which is a property of the expected COUNT rather than of
  // the rate. Depletion is 1 - rate/background, a ratio whose relative error is about
  // 1/sqrt(called x background): as the background approaches zero the denominator vanishes and
  // counting noise alone clears any threshold. Simulated on an event-free genome, 800 windows of
  // 2,000 called markers with no event anywhere, this detector returns 39 false windows at a true
  // heterozygosity of 0.001. An external review's own simulation of the same code returns more.
  // Requiring a minimum expected heterozygote count per window bounds that error directly and
  // adapts to the window size, where a fixed rate floor would not.
  if (!(background >= LOH_MIN_BACKGROUND_HET)) return []
  const out: Finding[] = []
  for (const w of usable) {
    // A window too small to expect enough heterozygotes cannot distinguish depletion from noise
    // however clean the array is.
    if (w.called * background < LOH_MIN_EXPECTED_HET) continue
    const rate = w.het / w.called
    const depletion = 1 - rate / background
    if (!(depletion >= need)) continue
    const copyMoved = w.logR !== undefined && Number.isFinite(w.logR) && Math.abs(w.logR) > tol
    if (copyMoved) continue     // a deletion, and the deletion detector owns it
    out.push({
      cls: 'cnn-loh', chrom: w.chrom, startBp: w.startBp, endBp: w.endBp,
      wholeChromosome: w.wholeChromosome ?? false,
      evidence: `heterozygosity ${(100 * rate).toFixed(1)}% against this array's own `
        + `${(100 * background).toFixed(1)}%, a depletion of ${(100 * depletion).toFixed(0)}% over `
        + `${w.called} called markers`
        + (w.logR !== undefined
          ? `, with window log2R at ${w.logR.toFixed(3)} inside the ${tol} band that keeps copy `
            + 'number unchanged'
          : '. NO INTENSITY was supplied, so this is loss-or-copy-neutral rather than established '
            + 'as copy-neutral'),
      flag: `dropout that clusters rather than scattering already puts `
        + `${(100 * CLUSTERED_DROPOUT_RATE).toFixed(0)}% of event-free windows at `
        + `${(100 * CLUSTERED_DROPOUT_DEPLETION).toFixed(0)}% depletion, which is the false-positive `
        + 'floor this threshold sits above',
    })
  }
  return out
}

export interface RunOfHomozygosity {
  chrom: string
  startBp: number
  endBp: number
  markers: number
  /** Heterozygous calls inside the run, which the run-finder's tolerance admits. */
  hets: number
  /** True where the run covers essentially the whole chromosome. */
  wholeChromosome: boolean
}

/**
 * Uniparental disomy from runs of homozygosity, whole-chromosome and segmental.
 *
 * WHAT THIS CANNOT DO IS THE MORE IMPORTANT HALF. It sees ISOdisomy, where the two copies are the
 * same homologue and therefore identical. HETEROdisomy leaves copy number at two and heterozygosity
 * normal, so nothing here touches it, and 32% of confirmed uniparental disomy shows no significant
 * run at all. A negative result from this function therefore means "no run was found", never "no
 * disomy is present", and it is returned in those words.
 *
 * MEASURED AGAINST THE ARRAY'S OWN BACKGROUND, ON THE SAME THREE BOUNDS AS `detectLoh`. The
 * run-finder admits heterozygotes up to a fixed rate, so on an array whose own heterozygosity is
 * near that rate a chromosome reads as one long run whatever it carries. A run is reported only
 * where the array's background heterozygosity is at least LOH_MIN_BACKGROUND_HET, the run is long
 * enough to expect LOH_MIN_EXPECTED_HET heterozygotes at that background, and its own rate is
 * depleted by at least LOH_DEPLETION against it. With no background supplied nothing is reported.
 * These bounds, not the ploidy call, are what hold on a genome whose ploidy was refused: see
 * audit/upd-premise.ts.
 *
 * WITHOUT INTENSITY A RUN IS NOT ESTABLISHED AS DISOMY. One copy of a chromosome or a segment is
 * homozygous end to end as well, and only intensity separates one copy from two identical ones, so
 * each finding then says it is either.
 *
 * Consanguinity produces the same runs on many chromosomes at once. Rather than fold that into the
 * threshold, runs are counted across chromosomes and the calls are flagged when the count is
 * reached: the runs are real either way, it is what they imply that changes.
 */
export function detectUpd(
  runs: readonly RunOfHomozygosity[],
  opts: {
    reportMb?: number; consanguinityChromosomes?: number
    /** The sample's zygosity. A genome with one parental contribution is excluded outright. */
    zygosity?: string
    /** Heterozygous fraction of the sample's called autosomal markers. No finding without it. */
    backgroundHet?: number
    /** Whether the file carries intensity. `false` reports each run as loss-or-isodisomy. */
    intensity?: boolean
    /** No parental array loaded: the run is named by what was measured, since a stretch the two
     *  parents share by descent reads the same and only a parent's array tells the two apart. */
    noParent?: boolean
    /** The array does not show two copies of its autosomes (staged haploid, or its genome count not
     *  read): no sentence says two copies or the same homologue. */
    copiesNotShown?: boolean
  } = {},
): Finding[] {
  // A UNIPARENTAL GENOME IS HOMOZYGOUS END TO END BY CONSTRUCTION, so every long run in it is the
  // genome-level call restated rather than a separate event. Measured on this project's arrays:
  // uniparental samples return 23 to 24 of these, one real run produced 32, and each was reported
  // as its own uniparental disomy with its own parental origin inherited from the one call that
  // already said the entire genome is uniparental. That is circular. The two bulk diploid controls,
  // where any call at all is a false positive, return 2 each.
  if (opts.zygosity?.startsWith('uniparental')) return []
  const bg = opts.backgroundHet
  if (!(bg !== undefined && bg >= LOH_MIN_BACKGROUND_HET)) return []
  const minMb = opts.reportMb ?? LCSH_REPORT_MB
  const many = opts.consanguinityChromosomes ?? CONSANGUINITY_CHROMOSOMES
  const long = runs.filter((r) => (r.endBp - r.startBp) / 1e6 >= minMb
    && r.markers * bg >= LOH_MIN_EXPECTED_HET
    && 1 - r.hets / r.markers / bg >= LOH_DEPLETION)
  const chroms = new Set(long.map((r) => r.chrom))
  const consanguineous = chroms.size >= many
  const blind = opts.intensity === false
  return long.map((r) => {
    const mb = ((r.endBp - r.startBp) / 1e6).toFixed(1)
    const flags = [
      blind
        ? 'NO INTENSITY was supplied, and one copy is homozygous end to end as well, so this is '
          + 'loss-or-isodisomy rather than established as disomy'
        : undefined,
      consanguineous
        ? `runs of this length are present on ${chroms.size} chromosomes at once, which is the `
          + 'pattern of shared parental ancestry rather than of disomy. The runs are real; whether '
          + 'they mean disomy is what this puts in doubt'
        : undefined,
    ].filter(Boolean)
    return {
      cls: r.wholeChromosome ? 'isodisomy' : 'segmental-upd',
      chrom: r.chrom, startBp: r.startBp, endBp: r.endBp, wholeChromosome: r.wholeChromosome,
      evidence: `a homozygous run of ${mb} Mb over ${r.markers} markers, heterozygosity `
        + `${(100 * r.hets / r.markers).toFixed(1)}% against this array's own ${(100 * bg).toFixed(1)}%, `
        + `past the ${minMb} Mb at which such runs are worth reporting. `
        + (opts.copiesNotShown
          ? 'This array does not show two copies of its autosomes, and one copy reads homozygous end '
            + 'to end as well, so how many copies this stretch holds is not read here'
          : opts.noParent
          ? 'A stretch with no heterozygous calls at the level of two copies is consistent with both '
            + 'copies from one parent; it also arises where the two parents share the stretch by '
            + 'descent, and only a parent\'s array tells the two apart. Heterodisomy leaves '
            + `heterozygosity normal and is invisible here, and ${(100 * UPD_NO_STRETCH_RATE).toFixed(0)}% `
            + 'of confirmed uniparental disomy carries no significant run at all, so the absence of '
            + 'one is not the absence of disomy'
          : `${blind ? 'Where two copies are present this' : 'This'} is ISOdisomy: the two copies are `
            + `the same homologue. Heterodisomy leaves heterozygosity normal and is invisible here, and `
            + `${(100 * UPD_NO_STRETCH_RATE).toFixed(0)}% of confirmed uniparental disomy carries no `
            + 'significant run at all, so the absence of one is not the absence of disomy'),
      flag: flags.length ? flags.join('. ') : undefined,
    }
  })
}

/**
 * Find runs of consecutive homozygous markers, which is what a disomy detector needs as input.
 *
 * TOLERATES A FEW HETEROZYGOTES INSIDE A RUN, and that tolerance is not slack. On amplified
 * material a genuine homozygous stretch still throws occasional heterozygous calls from allele
 * drop-in, measured at 4.35% of truly homozygous markers over 113 same-genome pairs. A run-finder
 * that broke on the first heterozygote would find nothing on exactly the material this tool is for.
 * The tolerance is a rate rather than a count, so a long run is not held to the same absolute
 * budget as a short one.
 */
export function runsOfHomozygosity(
  markers: readonly { chrom: string; pos: number; het: boolean }[],
  opts: { tolerance?: number; minMarkers?: number; chromEndBp?: Map<string, number> } = {},
): RunOfHomozygosity[] {
  const tol = opts.tolerance ?? CHIP.ROH_TOLERANCE
  const minMarkers = opts.minMarkers ?? 100
  const byChrom = new Map<string, { pos: number; het: boolean }[]>()
  for (const m of markers) {
    if (!byChrom.has(m.chrom)) byChrom.set(m.chrom, [])
    byChrom.get(m.chrom)!.push({ pos: m.pos, het: m.het })
  }
  const out: RunOfHomozygosity[] = []
  for (const [chrom, ms] of byChrom) {
    ms.sort((a, b) => a.pos - b.pos)
    let start = 0
    let hets = 0
    for (let i = 0; i <= ms.length; i += 1) {
      const over = i === ms.length || (hets + (ms[i].het ? 1 : 0)) / (i - start + 1) > tol
      if (over) {
        const n = i - start
        if (n >= minMarkers) {
          const span = ms[i - 1].pos - ms[start].pos
          const chromEnd = opts.chromEndBp?.get(chrom)
          out.push({
            chrom, startBp: ms[start].pos, endBp: ms[i - 1].pos, markers: n, hets,
            // Whole-chromosome only when the run covers essentially all of what was assayed, which
            // is what separates an isodisomy from a long segmental run.
            wholeChromosome: chromEnd !== undefined
              ? span >= 0.9 * chromEnd
              : n >= 0.9 * ms.length,
          })
        }
        if (i === ms.length) break
        start = i
        hets = ms[i].het ? 1 : 0
      } else if (ms[i].het) hets += 1
    }
  }
  return out
}

/**
 * Ploidy from allele-fraction band occupancy, which needs no parent at all.
 *
 * A diploid genome puts its heterozygotes at one half. A triploid puts them at one third and two
 * thirds and VACATES the half band, and that vacancy is the discriminating half: occupancy at a
 * third alone is reachable by a noisy diploid, while a genuinely empty half band is not.
 *
 * The PARENT of the extra set is a different question and this does not answer it. Digynic and
 * diandric triploidy are indistinguishable from band structure, and separating them needs parental
 * DNA. Reported as a ploidy finding with the origin explicitly blocked rather than left blank.
 */
export function detectTriploidy(
  bafs: readonly number[],
  opts: { minMarkers?: number; halfWidth?: number; occupancy?: number; vacated?: number } = {},
): Finding | null {
  const need = opts.minMarkers ?? MIN_MARKERS_PLOIDY
  const w = opts.halfWidth ?? PLOIDY_BAND_HALF_WIDTH
  const usable = bafs.filter((b) => Number.isFinite(b) && b > 0.1 && b < 0.9)
  if (usable.length < need) return null
  let tri = 0
  let di = 0
  for (const b of usable) {
    if (TRIPLOID_BANDS.some((c) => Math.abs(b - c) <= w)) tri += 1
    if (Math.abs(b - DIPLOID_BAND) <= w) di += 1
  }
  const atTri = tri / usable.length
  const atDi = di / usable.length
  if (!(atTri >= (opts.occupancy ?? TRIPLOID_OCCUPANCY))) return null
  if (!(atDi <= (opts.vacated ?? DIPLOID_VACATED))) return null
  return {
    cls: 'triploidy', chrom: 'genome', startBp: 0, endBp: 0, wholeChromosome: true,
    evidence: `${(100 * atTri).toFixed(1)}% of intermediate readings sit at the one-third and `
      + `two-thirds bands and only ${(100 * atDi).toFixed(1)}% at the half band, over `
      + `${usable.length} markers. A diploid genome populates the half band and cannot vacate it`,
    originBlocked: 'the ploidy is established without any parent, but whether the extra set is '
      + 'maternal or paternal cannot be read from band structure. Digynic and diandric triploidy '
      + 'are indistinguishable here and separating them needs parental DNA',
  }
}

/**
 * A genome too disturbed to reference anything against, which blocks every origin call on it.
 *
 * NOT A QUALITY GATE AND THE DIFFERENCE MATTERS TO A READER. A quality failure says this array was
 * poor. This says the array may be perfect and the GENOME is the thing that is disturbed, so the
 * self-referenced statistics every origin call here depends on have no undisturbed remainder to
 * measure against. It is reported as a finding in its own right rather than as a refusal.
 *
 * DEVIANCE ONLY, for the same distinction. A low call rate says the array is poor, not that the
 * genome is disturbed: `integrity.ts` reports it as a damaged sample and the dosage channel refuses
 * self-reference on it, without this finding asserting anything about the genome.
 */
export function detectComplex(
  deviantAutosomes: number, totalAutosomes: number,
  opts: { deviantFraction?: number } = {},
): Finding | null {
  const maxDev = opts.deviantFraction ?? COMPLEX_DEVIANT_FRACTION
  const frac = totalAutosomes > 0 ? deviantAutosomes / totalAutosomes : NaN
  if (!(Number.isFinite(frac) && frac > maxDev)) return null
  return {
    cls: 'complex', chrom: 'genome', startBp: 0, endBp: 0, wholeChromosome: true,
    evidence: `${deviantAutosomes} of ${totalAutosomes} autosomes deviate from this array's own `
      + `centre, a share of ${frac.toFixed(2)} over the ${maxDev} at which self-reference fails`,
    originBlocked: 'every origin statistic here is measured against the rest of this array\'s own '
      + 'genome, and this genome has no undisturbed part left to measure against. No parent is '
      + 'named on any event of this array, at any confidence. This is a property of the genome '
      + 'rather than a fault of the array',
  }
}

/**
 * The classes this tool looked for and cannot answer, so silence is never read as absence.
 *
 * Returned alongside the findings rather than buried in documentation. A report that lists what was
 * found tells a reader nothing about what was never checked, and on this platform the difference
 * between "no uniparental heterodisomy present" and "uniparental heterodisomy is unreachable from
 * an embryo alone" is the difference between a result and a misunderstanding.
 */
export const unanswerable = (twoParents: boolean, units: number): TaxonomyEntry[] =>
  TAXONOMY.filter((t) => {
    // THE CONDITIONAL WALLS ARE TESTED FIRST, and the order is the whole point. Heterodisomy is
    // marked undetectable because it is undetectable FROM THE EMBRYO ALONE; a second parental array
    // lifts it. Testing the blanket flag before the condition would report it as a permanent limit
    // to a user who had already supplied what it takes to clear it, which is the opposite of
    // actionable.
    if (t.cls === 'heterodisomy') return !twoParents
    if (t.cls === 'gamete-de-novo') return units < 2
    return t.detectable === 'no'
  })

/** Classes whose origin cannot be named even where the class itself is detected. */
export const ORIGIN_UNREACHABLE: ReadonlySet<AbnormalityClass> = new Set<AbnormalityClass>([
  // Triploidy and complex genomes were here and should not have been. A triploid's extra set is
  // named from allele fraction at the loaded parent's homozygous markers, and a complex genome
  // keeps the obligate-het channel, which is Mendelian rather than self-referenced. Both were
  // declared unreachable on reasoning that was true of ONE channel and applied to all of them.
  'heterodisomy', 'reverse-segregation', 'tandem-vs-inserted',
])

/**
 * Material classes on which a copy-neutral event is the EASIEST rather than the hardest to assign.
 *
 * Kept here because it inverts the intuition the rest of this file might otherwise leave. A
 * copy-neutral event displaces the parent-allele share by f/2 against f/(4-2f) for a loss, the
 * largest of the three classes at every fraction, precisely because copy number never changes and
 * so the genotype caller never degrades.
 */
export const CNN_LOH_IS_EASIEST = true

export type { Material }

// ---------------------------------------------------------------------------------------------
// Units of one embryo, and what having more than one settles.

/**
 * Genotype concordance above which two arrays are the SAME individual rather than two.
 *
 * Not chosen here. It is the figure this project already measured for catching a parent labelling
 * accident: replicate arrays of one person concord at 95.8% of shared called markers, and a
 * parent-offspring pair at 54.9%. Two biopsies of one embryo are the same genome, so they sit with
 * the replicates. Siblings from the same two parents sit far below, which is what makes this
 * separable without asking the user to label anything.
 */
export let SAME_EMBRYO_AGREEMENT = CHIP.SAME_EMBRYO_AGREEMENT

/**
 * Group arrays into embryos by genotype concordance, so nobody has to declare the grouping.
 *
 * ASKING THE USER WOULD HAVE BEEN EASIER AND WORSE. A mislabelled group produces a uniformity call
 * that is confidently wrong about mechanism, and this is measurable rather than declarable: the
 * separation between the same genome and a sibling is 41 points wide. `agree` is passed in so this
 * module does not have to own a genotype representation.
 */
export function groupUnits<T>(
  units: readonly T[],
  agree: (a: T, b: T) => number,
  threshold = SAME_EMBRYO_AGREEMENT,
): T[][] {
  const groups: T[][] = []
  for (const u of units) {
    // Join the first group whose members all read as the same genome. Requiring ALL rather than
    // ANY keeps a chain of near-misses from merging two embryos through an intermediate.
    const hit = groups.find((g) => g.every((m) => {
      const a = agree(m, u)
      return Number.isFinite(a) && a > threshold
    }))
    if (hit) hit.push(u)
    else groups.push([u])
  }
  return groups
}

export interface EventLocation { chrom: string; startBp: number; endBp: number }

/** Whether two intervals on the same chromosome overlap at all. */
export const overlaps = (a: EventLocation, b: EventLocation): boolean =>
  a.chrom === b.chrom && a.startBp <= b.endBp && b.startBp <= a.endBp

/** Markers per sliding window when copy-neutral LOH is scanned below chromosome scale. */
export let LOH_SEGMENT_MARKERS = CHIP.LOH_SEGMENT_MARKERS

/**
 * Collapse the redundancy that overlapping windows and a whole-chromosome pass produce.
 *
 * BOTH SCALES ARE SCANNED ON PURPOSE and that leaves duplicates to resolve. The whole-chromosome
 * pass is the one with a detection floor on amplified material, since a 12 Mb-scale interval has
 * none at any mosaic fraction with one parent; the sliding windows are what give a partial event
 * its own extent instead of reporting the entire chromosome. So the rule is: keep the widest
 * interval covering a position, and drop a segment that is only its chromosome restated.
 *
 * The wider interval is kept rather than the narrower because it is the one that can be scored: a
 * precise extent that comes back not-evaluable is worth less to a reader than a coarse one that
 * carries a parent and a confidence.
 */
export function mergeLoh(findings: readonly Finding[]): Finding[] {
  const byChrom = new Map<string, Finding[]>()
  for (const f of findings) {
    if (!byChrom.has(f.chrom)) byChrom.set(f.chrom, [])
    byChrom.get(f.chrom)!.push(f)
  }
  const out: Finding[] = []
  for (const [, fs] of byChrom) {
    // Widest first, so a narrower one is only kept where it reaches somewhere none of the wider
    // ones did.
    const sorted = fs.slice().sort((a, b) => (b.endBp - b.startBp) - (a.endBp - a.startBp))
    const kept: Finding[] = []
    for (const f of sorted) {
      const covered = kept.some((k) => k.startBp <= f.startBp && f.endBp <= k.endBp)
      if (!covered) kept.push(f)
    }
    // Adjacent survivors from half-overlapping windows are one event seen twice; join them.
    kept.sort((a, b) => a.startBp - b.startBp)
    for (const f of kept) {
      const prev = out[out.length - 1]
      if (prev && prev.chrom === f.chrom && !prev.wholeChromosome && !f.wholeChromosome
        && f.startBp <= prev.endBp) {
        out[out.length - 1] = { ...prev, endBp: Math.max(prev.endBp, f.endBp) }
      } else out.push(f)
    }
  }
  return out
}

// ---------------------------------------------------------------------------------------------
// The two classes whose origin was declared unreachable, and was not.

/**
 * Which parent contributed the extra set of a triploid, from allele fraction at the loaded parent's
 * HOMOZYGOUS markers.
 *
 * DECLARED UNREACHABLE AND IT IS NOT. The taxonomy said band structure cannot say whose the extra
 * set is, and that is true of band structure ALONE: the thirds are there whichever parent
 * contributed. But with a parent genotyped the ambiguity disappears, and this tool has a parent
 * genotyped in every run it is built for.
 *
 * The algebra is one line. At a marker where the loaded parent is homozygous, a triploid carries
 * three alleles: one from the loaded parent plus two from the other if the extra set is the other
 * parent's, or two from the loaded parent plus one from the other if it is theirs. So the loaded
 * parent's allele sits at one third in the first case and two thirds in the second, and the two are
 * a third of the scale apart.
 *
 * SAME STATISTIC AS THE TRISOMY MECHANISM, deliberately: occupancy over many markers rather than a
 * per-marker assignment, because per-marker band calling needs a BAF spread below 0.053 and fails on
 * every amplified class. Occupancy asks where mass sits, which is insensitive to per-marker scatter.
 */
export type TriploidyOrigin = 'extra-set-loaded-parent' | 'extra-set-other-parent' | 'unresolved'

/** Where the loaded parent's allele sits under each hypothesis. */
export const TRIPLOID_LOADED_TWO_THIRDS = 2 / 3
export const TRIPLOID_LOADED_ONE_THIRD = 1 / 3
/** Markers below which the occupancy is not attempted, matching the trisomy mechanism's floor. */
export const MIN_MARKERS_TRIPLOID_ORIGIN = 400

export function callTriploidyOrigin(
  /** [loaded parent genotype, sample B-allele frequency] at markers the parent is homozygous at. */
  pairs: readonly (readonly [string, number])[],
  opts: { minMarkers?: number; halfWidth?: number } = {},
): { origin: TriploidyOrigin; atTwoThirds: number; atOneThird: number; markers: number; why: string } {
  const need = opts.minMarkers ?? MIN_MARKERS_TRIPLOID_ORIGIN
  const w = opts.halfWidth ?? PLOIDY_BAND_HALF_WIDTH
  let two = 0
  let one = 0
  let n = 0
  for (const [g, baf] of pairs) {
    if (g !== 'AA' && g !== 'BB') continue
    if (!Number.isFinite(baf)) continue
    // Oriented so the LOADED parent's own allele reads high, whichever homozygote it is.
    const share = g === 'AA' ? 1 - baf : baf
    n += 1
    if (Math.abs(share - TRIPLOID_LOADED_TWO_THIRDS) <= w) two += 1
    else if (Math.abs(share - TRIPLOID_LOADED_ONE_THIRD) <= w) one += 1
  }
  const atTwoThirds = n ? two / n : NaN
  const atOneThird = n ? one / n : NaN
  const base = { atTwoThirds, atOneThird, markers: n }
  if (n < need) {
    return {
      ...base,
      origin: 'unresolved',
      why: `${n} markers where the loaded parent is homozygous, under the ${need} this needs. The `
        + 'statistic is an occupancy over many markers rather than a per-marker call, so it needs '
        + 'the count rather than the precision',
    }
  }
  if (atTwoThirds > atOneThird) {
    return {
      ...base,
      origin: 'extra-set-loaded-parent',
      why: `${(100 * atTwoThirds).toFixed(1)}% of markers put the loaded parent's allele at two `
        + `thirds against ${(100 * atOneThird).toFixed(1)}% at one third. Two of the three copies `
        + 'are that parent\'s, so the extra set is theirs',
    }
  }
  return {
    ...base,
    origin: 'extra-set-other-parent',
    why: `${(100 * atOneThird).toFixed(1)}% of markers put the loaded parent's allele at one third `
      + `against ${(100 * atTwoThirds).toFixed(1)}% at two thirds. Only one of the three copies is `
      + 'that parent\'s, so the extra set is the other parent\'s',
  }
}

/**
 * The channel that still works on a genome with nothing left to self-reference against.
 *
 * ALSO DECLARED UNREACHABLE, AND ALSO NOT. The reasoning was sound for the channel it was about:
 * every DOSAGE statistic here is measured against the rest of the array's own genome, and a genome
 * this disturbed has no undisturbed remainder to measure against. But the obligate-het channel is
 * not self-referenced at all. It is Mendelian: a parent who is AA has no B to give, so a B in the
 * sample came from the other parent, and that holds however disturbed the rest of the genome is.
 *
 * So a complex genome refuses the dosage channel and keeps the genotype one, which is a narrower
 * and truer statement than refusing everything.
 */
export const COMPLEX_KEEPS_GENOTYPE_CHANNEL = true

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  CLUSTERED_DROPOUT_DEPLETION = p.CLUSTERED_DROPOUT_DEPLETION
  CLUSTERED_DROPOUT_RATE = p.CLUSTERED_DROPOUT_RATE
  LOH_MIN_BACKGROUND_HET = p.LOH_MIN_BACKGROUND_HET
  LOH_DEPLETION = p.LOH_DEPLETION
  COMPLEX_CALL_RATE = p.COMPLEX_CALL_RATE
  PLOIDY_BAND_HALF_WIDTH = p.PLOIDY_BAND_HALF_WIDTH
  TRIPLOID_OCCUPANCY = p.TRIPLOID_OCCUPANCY
  DIPLOID_VACATED = p.DIPLOID_VACATED
  SAME_EMBRYO_AGREEMENT = p.SAME_EMBRYO_AGREEMENT
  LOH_SEGMENT_MARKERS = p.LOH_SEGMENT_MARKERS
})
