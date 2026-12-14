/**
 * Which chip a file comes from, and whether the tool is proven on it.
 *
 * The tool is built and measured on one chip, the UK Biobank Axiom array. Every threshold in the
 * scoring code, the founder panel and the answer keys are that chip's. On a file from another chip
 * those numbers read the wrong scale and print confident output (a "haploid" stage, a damaged-sample
 * banner) that says nothing true about the sample. So a file is scored only when its markers are
 * the proven chip's, and otherwise refused with every cause that can be named.
 *
 * RECOGNITION IS BY MARKERS, NOT BY NAME. The share of the file's autosomal markers whose id the
 * shipped founder panel holds. The panel carries every autosomal marker of the Axiom chip, so an
 * Axiom file reads all of them known and another chip reads none: see
 * audit/truth/unknown-chip-2026-11-16.txt for the measured shares and why the bar sits where it
 * does. A ratio of the rows present, so an export missing rows reads the same share as a whole one.
 *
 * THE SHARE THEREFORE CANNOT SAY WHETHER THERE IS ENOUGH FILE, and for a long time nothing did: any
 * subset of a real export was proven and scored, down to a single row. `notEnoughFile` is the second
 * question, asked only of a file this chip would otherwise read. See REFUSE-LOUD-2026-12-09-rule.md.
 *
 * The proven chip's profile (AXIOM below) holds every number of the scoring code that is a fact
 * about the chip; a second chip is proven by a profile of its own.
 */
import type { BuildCall, ColumnMap } from './ingest.ts'
import type { Material } from './dosageOrigin.ts'
import type { MeasuredBand } from './originPosterior.ts'
import type { PanelIdMap } from './answerKeys.ts'

/** The chip the tool is proven on. */
export const PROVEN_CHIP = 'UK Biobank Axiom'

/** A floor pair of dosageOrigin's tables: smallest fraction readable on a whole chromosome and on a
 *  segment. */
const F = (chromosome: number, segment: number) => ({ chromosome, segment })
/** Where a band-F accuracy figure was measured, as originPosterior's table quotes it. */
/** Shared by two fields below. */
const HAPLOID_MAX_HET = 0.105
const DEFAULT_DROPOUT = 0.308
const F_SERIES = 'the band measurement on real arrays of this platform'

/**
 * The proven chip's profile: every number of the scoring code that is a fact about the chip.
 *
 * A value here was measured on Axiom arrays or holds only on Axiom's scale of heterozygosity, call
 * rate, drop-out, intensity, allele fraction, marker set or density. The scoring modules read these
 * through their own named constants, so each constant's documentation stays beside the code that
 * uses it; a scoring module holds no such number itself (bars.check.ts). Numbers that hold on any
 * chip stay where they are used, and numbers measurable on the loaded arrays are marked there.
 * The tables of measured accuracy are this chip's validation and are not another chip's.
 */
const AXIOM_FIELDS = {
  // read by sisterGain.ts
  SISTER_SHIFT: 0.25,
  SISTER_AGREE_MIN: 0.86,
  // read by ingest.ts
  CALL_RATE_USABLE: 0.75,
  DEGREE_CALL_FLOOR: 10_000,
  DROPOUT_MISMATCH_CEILING: 0.05,
  SIBLING_DISPERSION: 0.045,
  // read by parentage.ts
  ABSENCE_ERROR_FLOOR: 0.005,
  HET_BAND_DIPLOID: 0.08,
  HET_BAND_EXCESS: 0.05,
  BAF_CLAMPED_FLOOR: 0.20,
  CALL_RATE_FLOOR: 0.60,
  PANEL_HET_FLOOR: 0.10,
  HET_BAND_IMPLAUSIBLE: 0.30,
  UNIFORM_CV: 0.35,
  BAF_EXTREME_FLOOR: 0.40,
  CALL_COLLAPSE: 0.60,
  LRR_SHIFT: 1.0,
  COPY_SHIFT_FLOOR: 0.40,
  COPY_SHIFT_GAIN_FLOOR: 0.30,
  GAIN_OFF_POLE_MIN: 0.5,
  COPY_SHIFT_FLOOR_BULK: 0.14,
  BULK_SPREAD_MAX: 0.0265,
  NO_TEMPLATE_HET: 0.5,
  GAIN_HET_RATIO_MAX: 0.9,
  // read by intensityNull.ts
  Z_CHROMOSOME: 5.49,
  Z_WINDOW: 4.5,
  STATE_GAP: 0.20,
  // read by stage.ts
  HET_SPREAD_LOCALISED: 0.50,
  MAX_DIPLOID_HET: 0.25,
  HET_BAF_SD_MAX: 0.11,
  HAPLOID_MAX_HET,
  BAND_DIPLOID_CERTAIN: 0.15,
  PANEL_ANCHOR_CALL_RATE: 0.80,
  PANEL_SCALE_MAX: 2.0,
  // read by oneParentState.ts
  NO_TEMPLATE_BASE: 0.30,
  OTHER_LOST_MAX: 0.20,
  PARENT_LOST_MIN: 0.75,
  PARENT_LOST_LOW: 0.675,
  DISOMIC_LOW: 0.343,
  // read by oneParentOrigin.ts
  DEFAULT_Q: 0.1217,
  GENOTYPE_ERROR: 0.02,
  DROP_IN: 0.0435,
  DROPIN_CEILING: 0.0525,
  VALIDATION_UNITS: 13,
  SYSTEMATIC_ERROR_BOUND: 0.206,
  BULK_HETEROZYGOSITY: 0.168,
  // read by originPosterior.ts
  DELIVERED: {
    bulk: { A: [0.9972, null], B: [0.9599, null], C: [0.8375, null], D: [0.6038, null] },
    'esc-single': { A: [0.9980, null], B: [0.9481, null], C: [0.8219, null], D: [0.5824, F_SERIES] },
    trophectoderm: { A: [0.9952, null], B: [0.9491, null], C: [0.8138, null], D: [0.6510, F_SERIES] },
    blastomere: { A: [0.9971, null], B: [0.9448, null], C: [0.8128, null], D: [0.6775, F_SERIES] },
  } as Record<Material, Record<MeasuredBand, readonly [number, string | null]>>,
  BAND_F_AT_CHANCE: {
    'esc-single': 0.5257,
    trophectoderm: 0.5088,
    blastomere: 0.5557,
  },
  // read by dosageOrigin.ts
  F80_CHROMOSOME: {
    bulk: 0.040, 'esc-single': 0.443, trophectoderm: NaN, blastomere: NaN,
  },
  F80_SEGMENT: {
    bulk: 0.056, 'esc-single': NaN, trophectoderm: NaN, blastomere: NaN,
  },
  FLOOR_ONE_PARENT: {
    loss: {
      bulk: F(0.050, 0.056),
      'esc-single': F(0.348, NaN),
      trophectoderm: F(0.625, NaN),
      blastomere: F(NaN, NaN),
    },
    'cnn-loh': {
      bulk: F(0.040, 0.040),
      'esc-single': F(0.399, NaN),
      trophectoderm: F(0.186, 0.186),
      blastomere: F(0.399, NaN),
    },
    gain: {
      bulk: F(0.044, 0.044),
      'esc-single': F(NaN, NaN),
      trophectoderm: F(0.511, NaN),
      blastomere: F(0.620, NaN),
    },
  },
  FLOOR_TWO_PARENTS: {
    loss: {
      bulk: F(0.040, 0.044),
      'esc-single': F(0.232, NaN),
      trophectoderm: F(0.186, 0.327),
      blastomere: F(0.628, NaN),
    },
    'cnn-loh': {
      bulk: F(0.040, 0.040),
      'esc-single': F(0.232, NaN),
      trophectoderm: F(0.135, 0.186),
      blastomere: F(0.399, NaN),
    },
    gain: {
      bulk: F(0.044, 0.044),
      'esc-single': F(0.443, NaN),
      trophectoderm: F(0.511, NaN),
      blastomere: F(0.620, NaN),
    },
  },
  ORIGIN_WITHOUT_CLASS: {
    bulk: 0.296, 'esc-single': 0.759, trophectoderm: 1.000, blastomere: 1.000,
  },
  RESIDUAL_R: {
    bulk: -0.058, 'esc-single': 0.508, trophectoderm: 0.633, blastomere: 0.486,
  },
  // read by informationRatio.ts
  INFORMATIVE_MAX: 0.30,
  MIN_SHARED_HOMOZYGOTES: 500,
  // read by obligateHet.ts
  HAPLOID_MAX: 0.20,
  DIPLOID_MIN: 0.45,
  ONE_PARENT_HAPLOID_MAX: 0.065,
  ONE_PARENT_DIPLOID_MIN: 0.085,
  SURVIVOR_MIN: 0.70,
  MIXED_SHARE: 0.55,
  ABSENT_PARENT_OPP_MIN: 0.03,
  // read by segments.ts
  SEGMENT_LRT: 250,
  SEGMENT_LRR_SHIFT: 1.0,
  // read by cutLadder.ts
  /**
   * Megabases under which the sliding null is the better standardiser, where the event also covers
   * under COVERAGE_LOCAL of the null's own windows. The measured crossover is 2 to 5 Mb and it is
   * the span together with the coverage, never the span alone.
   */
  SLIDING_NULL_MAX_MB: 2,
  /** Share of the null's own windows an event may cover before the sliding null stops being the
   *  better instrument. Under 25% it holds; 25 to 60% it collapses to 13.8% recall. */
  COVERAGE_LOCAL: 0.25,
  /** The B-allele band a locus that has lost an allele lands in: the SHOULDER of its pole, not the
   *  pole and not the middle band. Measured, the shoulders grow 0.182 to 0.325 between a normal
   *  chromosome and a real one-copy one while the band falls 0.100 to 0.027. */
  SHOULDER_LO: 0.05,
  SHOULDER_HI: 0.25,
  /**
   * THE CUT-LADDER THRESHOLD, THE POPULATION IT WAS READ OFF AND BOTH RATES, AS ONE RECORD, so no
   * surface can take one without the others and a printed rate cannot drift from the threshold that
   * produced the call. cutLadder.cutPoint() is the only reader.
   *
   * The threshold is read off NULL WINDOWS OF VERIFIED-CLEAN CELLS and never off a normal quantile:
   * the two standardisers here are differently calibrated by construction, calibration is
   * irrelevant to a ranking, and a threshold read off the negatives absorbs a uniform rescale.
   */
  CUT_LADDER_SCORE: {
    /**
     * |z| a rung must reach, PER BAND OF SPAN and per reference and per direction.
     *
     * ONE NUMBER WILL NOT DO, and that is measured rather than argued: the thresholds below run
     * from 4.75 at a megabase to 40.69 at a whole chromosome, so a single threshold on the
     * ladder's extreme is set by the widest rungs and nothing small can clear it whatever its own
     * reading says. A single threshold also hides what the pooled allele channel is worth,
     * because the extreme is always taken at a wide rung.
     */
    // MEASURED by audit/robles2/tally2.py over 11,836 uncut coordinates of 44 verified-clean
    // cells, every rung against every reference on both sides. One per-band rate of
    // 0.00069694 gives a per-coordinate rate of 1.0% (120 of 11,836).
    //
    // THE SPREAD ACROSS REFERENCES AT THE WIDEST RUNGS IS THE POINT. At the whole
    // chromosome the within-chromosome reference's own null tail reaches 40.7 while the
    // absolute ruler's reaches 17.5, because a candidate covering the chromosome leaves
    // that reference nothing to contrast against. Pooling the references into one
    // threshold would hand every rung the worst of them.
    threshold: {
      '0.5': { 'absolute-ruler': { up: 5.12, down: 5.75 }, 'cell-level': { up: 5.14, down: 5.66 }, 'within-chromosome': { up: 5.03, down: 5.97 } },
      '1': { 'absolute-ruler': { up: 4.85, down: 6.49 }, 'cell-level': { up: 4.75, down: 6.41 }, 'within-chromosome': { up: 5.00, down: 6.21 } },
      '2': { 'absolute-ruler': { up: 8.45, down: 8.58 }, 'cell-level': { up: 8.48, down: 8.70 }, 'within-chromosome': { up: 8.12, down: 9.17 } },
      '5': { 'absolute-ruler': { up: 8.92, down: 8.92 }, 'cell-level': { up: 8.92, down: 8.77 }, 'within-chromosome': { up: 9.03, down: 9.63 } },
      '10': { 'absolute-ruler': { up: 6.73, down: 7.49 }, 'cell-level': { up: 6.84, down: 7.81 }, 'within-chromosome': { up: 7.58, down: 7.96 } },
      '20': { 'absolute-ruler': { up: 6.96, down: 7.62 }, 'cell-level': { up: 6.91, down: 7.56 }, 'within-chromosome': { up: 8.38, down: 8.26 } },
      '40': { 'absolute-ruler': { up: 8.65, down: 7.37 }, 'cell-level': { up: 8.94, down: 7.45 }, 'within-chromosome': { up: 26.38, down: 12.23 } },
      'whole': { 'absolute-ruler': { up: 17.55, down: 10.61 }, 'cell-level': { up: 14.57, down: 13.50 }, 'within-chromosome': { up: 40.69, down: 20.86 } },
    } as Readonly<Record<string, Readonly<Record<string, { up: number; down: number }>>>> | null,
    /** Lowest and highest the evidence supports. Empty until a cluster bootstrap lands: the 44
     *  cells are not independent of each other at every band, so a plain binomial interval here
     *  would be narrower than the evidence. */
    interval: null as readonly [number, number] | null,
    /** The share of those coordinates at or past their own band's threshold: the rate the whole
     *  record was read at, on the only population here with a verified answer. */
    windowRate: 0.01014,
    windows: 11836,
    cells: 44,
    bandRate: 0.00069694,
    /** Measured null correlation of the intensity and the shoulder channel over 204,747 readings
     *  at the small bands of those cells. The divisor of the small-end pool is sqrt(2 + 2r), so
     *  pooling at an assumed r is a different statistic from the one these thresholds were read
     *  off, and the pool runs on intensity alone and says so where this is null. */
    channelR: 0.220 as number | null,
    population: '11,836 uncut coordinates of 44 verified-clean cells, at every rung of the ladder '
      + 'against every reference on both sides',
    /** Said wherever a rate from this record appears. */
    limits: 'The verified-clean set is verified against nullisomy of 10 Mb and larger and partly '
      + 'against one-copy segments of 20 Mb and larger, and NOT AT ALL against one-copy segments '
      + 'below 10 Mb, so a rate quoted from it is an upper bound at the small end with residual '
      + 'contamination of at most 0.58 events per cell and plausibly about 0.26.',
  },
  // read by uniparental.ts
  /** Dimmest share dropped within each window before any allele statistic. A dim probe's B allele
   *  estimate regresses toward 0.5 and manufactures the very band this reads; in these cells the
   *  dim third reads 0.0099 against 0.0017 for the rest. Taken on the RAW intensity. */
  UNI_DIM_SHARE: 1 / 3,
  /** BAF window a heterozygous call must sit in to count as a real one. */
  UNI_HET_LO: 0.2,
  UNI_HET_HI: 0.8,
  /** Markers per window of the genome-wide allele sweep that measured the thresholds below. */
  UNI_WINDOW_MARKERS: 1000,
  /** Survivors below which a window makes no allele claim at all. */
  UNI_MIN_KEPT: 150,
  /**
   * WHETHER THIS MATERIAL IS UNIPARENTAL, read off the euploid controls' own centile.
   *
   * Null until measured on this chip. A chip with no measured threshold here reports the channels
   * and makes NO call, rather than borrowing the one platform that has been measured.
   */
  UNIPARENTAL_SCORE: {
    /** Band prominence at or below which one parental contribution is read. Recall 75% (24 of 32). */
    bandMax: 0.02086 as number | null,
    /** Median homozygous run in KEPT markers, no-calls skipped, at or above which the same is read.
     *  Recall 81% (26 of 32). The skipping form: with a no-call ending the run instead, this class
     *  reads AUC 0.652 against 0.888, because these cells carry more dropout and it chops the runs. */
    runMin: 241.5 as number | null,
    /** The share of euploid controls that reach either threshold, fixed by construction. */
    falseRate: 5 / 83 as number | null,
    falseRateText: '6.0%, 5 of 83',
    euploid: 83,
    oneCopy: 32,
    population: "the hand caller's 23X, 23Y and haploid rows with a usable array, against her "
      + 'euploid rows of the same cohorts',
    /** Said wherever a figure from this record appears, because it is not resolved. */
    limits: "The labels are the hand caller's own 23X, 23Y and haploid karyotype calls. If she "
      + "read ploidy off the array's allele track then these channels are AGREEING WITH HER "
      + 'METHOD rather than validating against it, and the provenance is not resolvable from the '
      + 'material here. Intensity cannot answer this class at all: every reference the tool uses '
      + 'is normalised inside the cell, so a uniform ploidy change moves none of them, and '
      + 'measured the intensity channel reads AUC 0.343, below chance.',
  },
  // read by copyRuler.ts
  /** One copy, in log2R against the array's own two-copy anchor. Pooled over four cohorts. */
  LEVEL_ONE: -0.39,
  /** A real AUTOSOMAL near-nullisomy, from 50 events over 31 cells. chrY in a cell with no Y reads
   *  -0.87, a full copy higher, and is not usable as an autosomal floor. */
  LEVEL_ZERO: -1.82,
  /** The one-copy step with the probe set held fixed: Y-bearing cells' chrX less no-Y cells' chrX,
   *  so probe affinity cancels. -0.467 to -0.493 across three cohorts. */
  STEP_SAME_PROBE: 0.48,
  /** The two-copy anchor's own width, in copies. */
  COPY_ANCHOR_WIDTH: 0.08,
  /** The step's own width, as a share of the distance from two copies. */
  COPY_STEP_WIDTH: 0.24,
  /** How far a Y-bearing cell's chrX must sit below its autosomal median before chrX can carry a
   *  dosage level: one cohort normalizes chrX against a sex-matched reference and reads -0.009. */
  X_DOSAGE_DROP: 0.195,
  // read by refine.ts
  REFINE_CALL_FLOOR: 0.70,
  LR_DROP: 12,
  // read by abnormalities.ts
  CLUSTERED_DROPOUT_DEPLETION: 0.40,
  CLUSTERED_DROPOUT_RATE: 0.01,
  LOH_MIN_BACKGROUND_HET: 0.05,
  LOH_DEPLETION: 0.65,
  COMPLEX_CALL_RATE: 0.70,
  PLOIDY_BAND_HALF_WIDTH: 0.08,
  TRIPLOID_OCCUPANCY: 0.30,
  DIPLOID_VACATED: 0.12,
  SAME_EMBRYO_AGREEMENT: 0.90,
  // read by gainOrigin.ts
  HETERO_ABSOLUTE_MIN: 0.10,
  HET_BACKGROUND_FLOOR: 0.02,
  ALLELE_GAIN_SHIFT: 0.08,
  ALLELE_GAIN_SCALE_FLOOR: 0.02,
  ALLELE_GAIN_LRR_SCALE_FLOOR: 0.04,
  COMPRESSION_GRID: [0.55, 0.7, 0.85, 1.0],
  // read by parentGenome.ts
  RARE_MAX: 0.2,
  RARE_MIN: 0.02,
  CONTROL_MAX: 0.15,
  MIN_ENRICHMENT_HETS: 200,
  MIN_ENRICHMENT_HET_SHARE: 0.2,
  UNRELATED_SHARE_MAX: 0.430,
  // read by motherFromRun.ts
  SHOWS_OTHER_MIN: 0.19,
  SAME_MOTHER_MEASURED: 0.272,
  SAME_MOTHER_REBUILT: 0.100,
  // read by otherParentLoss.ts
  OTHER_LRT: 15,
  // read by answerKeys.ts
  MIN_SAME_HOM: 10_000,
  PANEL_DROPIN_SLOPE: 0.932,
  PANEL_DROPIN_INTERCEPT: 0.0424,
  MIN_FOUNDERS_CALLED: 100,
  FOUNDER_PANEL_PATH: 'panel/founders-gse186441.tsv.gz',
  /** The chip's marker map, which is the only thing that can place a row of a format carrying
   *  marker identifiers and no position. Fetched when such a file is dropped, never bundled: a
   *  map of this chip is 30 MB of text. Null for a chip no map ships for. See dropped.ts. */
  MARKER_MAP_PATH: 'chip/axiom-ukb-wcsg-na35-grch37.tsv.gz' as string | null,
  // read by untransmitted.ts
  TRISOMY_BAND_HALF_WIDTH: 0.12,
  F80_UNTRANSMITTED: {
    onePparent: { bulk: 0.040, 'esc-single': 0.313, trophectoderm: 0.442, blastomere: NaN },
    twoParents: { bulk: 0.036, 'esc-single': 0.232, trophectoderm: 0.186, blastomere: 0.628 },
  } as const,
  // read by relatedness.ts
  OPPOSITE_HOM_MAX: 0.020,
  IBD0_SPREAD_MIN: 0.028,
  IBD0_FLOOR_MAX: 0.012,
  IBD0_MIN_WINDOWS: 100,
  // read by sexing.ts
  Y_CALL_MIN: 0.5,
  Y_LRR_MIN: -0.5,
  Y_MIN_PROBES: 20,
  Y_BAF_READABLE: 0.90,
  Y_BAF_PRESENT: 0.75,
  Y_BAF_ABSENT: 0.60,
  POLE: 0.15,
  // read by sexChromosome.ts
  Y_CN_MIN_PROBES: 200,
  Y_BESIDE_X: -0.9,
  // read by calibrationMaps.ts
  SHIPPED_MAPS: {
    'bulk': {
      marginal: {
        raw: [0.506438, 0.518758, 0.569007, 0.619316, 0.693809, 0.719100, 0.730764, 0.743810, 0.755312, 0.819222, 0.843446, 0.856239, 0.893210, 0.931765, 0.943414, 0.981618, 0.999224],
        calibrated: [0.507858, 0.521298, 0.550688, 0.576874, 0.596591, 0.600000, 0.666667, 0.758065, 0.769509, 0.772519, 0.785714, 0.796610, 0.914298, 0.929577, 0.947679, 0.984000, 1.000000],
      },
    },
    'trophectoderm': {
      marginal: {
        raw: [0.506382, 0.518681, 0.568838, 0.589259, 0.606206, 0.618561, 0.643525, 0.668896, 0.693541, 0.768572, 0.831833, 0.844032, 0.919167, 0.956425, 0.969363, 0.981424, 0.999320],
        calibrated: [0.516811, 0.524834, 0.555586, 0.575758, 0.639175, 0.642801, 0.732707, 0.753127, 0.813960, 0.826741, 0.876712, 0.891209, 0.897684, 0.975610, 1.000000, 1.000000, 1.000000],
      },
    },
    'esc-single': {
      marginal: {
        raw: [0.506271, 0.518638, 0.567543, 0.593712, 0.618735, 0.655568, 0.681167, 0.693960, 0.744044, 0.794128, 0.818489, 0.906023, 0.968750, 0.982128, 0.999198],
        calibrated: [0.513652, 0.527032, 0.555050, 0.647054, 0.675940, 0.783644, 0.791045, 0.803880, 0.816125, 0.885980, 0.918584, 0.961106, 0.978142, 0.987578, 0.997509],
      },
    },
    'blastomere': {
      marginal: {
        raw: [0.506244, 0.518893, 0.543468, 0.555764, 0.568584, 0.578486, 0.593651, 0.631099, 0.644326, 0.681215, 0.706378, 0.718793, 0.755937, 0.794093, 0.806063, 0.844407, 0.906711, 0.919178, 0.931329, 0.943813, 0.955693, 0.969078, 0.999234],
        calibrated: [0.505114, 0.520270, 0.524226, 0.541044, 0.547303, 0.602317, 0.636685, 0.645833, 0.694216, 0.714964, 0.735849, 0.748887, 0.750693, 0.812500, 0.834202, 0.860654, 0.870229, 0.870504, 0.891304, 0.948276, 0.980861, 0.991940, 0.998886],
      },
    },
  } as const,
  // read by inferredReference.ts
  AGREEMENT_EXCESS: { 2: 1.24, 3: 1.41, 4: 1.42, 5: 1.28 },
  MIN_ASCERTAINMENT: 0.90,
  SAME_PARENT_MAX: 0.105,
  DIFFERENT_PARENT_MIN: 0.125,
  // read by productTriage.ts
  HET_RATE_DIPLOID: 0.14,
  // read by runlength.ts
  MAX_CLUSTERING: 2,
  // bare numbers of the scoring code, named here
  DEFAULT_DROPOUT,
  HAPLOID_DROPOUT: 0.02,
  PB1_HET_MIN: 0.055,
  DROPOUT_SHRINK: 0.6,
  HET_SPREAD_MIN_CALL_RATE: 0.60,
  STAGE_BOUNDS: [
    { stage: 'bulk', minHet: 0.158, dropout: 0.013, templates: '~10^6', floor: 100 },
    { stage: 'trophectoderm', minHet: 0.145, dropout: 0.050, templates: '10-20', floor: 100 },
    { stage: 'single-cell', minHet: 0.126, dropout: 0.199, templates: '2', floor: 200 },
    { stage: 'blastomere', minHet: HAPLOID_MAX_HET, dropout: DEFAULT_DROPOUT, templates: '2', floor: 200 },
  ] as const,
  FATHER_NOCALL_MAX: 0.05,
  SEX_RATIO_MALE_MAX: 0.15,
  SEX_RATIO_FEMALE_MIN: 0.55,
  ID_PREFIX: 'AX-',
  MARKERS_MIN: 820_000,
  MARKERS_MAX: 826_500,
  /** Markers the chip carries on each chromosome, counted on the public Axiom exports (GSE148488
   *  and GSE186407 give the same counts, 825,656 in all). A file holding under fileScope's share
   *  of a chromosome's count does not hold that chromosome. Null where a chip's are not counted. */
  CHROM_MARKERS: {
    1: 65_268, 2: 63_023, 3: 53_343, 4: 48_456, 5: 46_379, 6: 55_854, 7: 43_893, 8: 39_317,
    9: 35_070, 10: 38_991, 11: 41_929, 12: 38_239, 13: 26_855, 14: 26_553, 15: 25_118, 16: 29_821,
    17: 30_006, 18: 22_314, 19: 28_299, 20: 20_229, 21: 11_655, 22: 13_294, X: 20_938, Y: 812,
  } as Readonly<Record<string, number>> | null,
  VENDOR_CALL_RATE: 0.97,
  HET_RATE_MIN: 0.02,
  HET_RATE_MAX: 0.50,
  HET_RATE_MARGINAL: 0.40,
  CHROM_HET_RATE_MAX: 0.50,
  CO_CALLED_MIN: 1_000,
  CONCORDANCE_MIN: 0.90,
  DISCORDANCE_MAX: 0.02,
  SHARED_MARKERS_MIN: 1000,
  PARENT_AGREEMENT_MAX: 0.90,
  LOH_LOGR_TOLERANCE: 0.15,
  ROH_TOLERANCE: 0.05,
  TRIAGE_BAND_DIPLOID: 0.15,
  TRIAGE_HET_DIPLOID: 0.17,
  CLASS_GAP: 0.29,
  OPPOSITE_HOM_MARKERS_MIN: 10_000,
  // cuts fitted on this chip's arrays: none is a measure one array can take of itself
  // read by parentage.ts
  MOSAIC_Z: 8,
  // read by gainOrigin.ts
  ALLELE_GAIN_Z: 6,
  ONE_PARENT_ORIENT_Z: 3,
  ALLELE_GAIN_LRR_Z: 2,
  // read by segments.ts
  GAIN_NOMINATION_QUANTILE: 0.70,
  NULL_FLOOR: 0.002,
  // read by otherParentLoss.ts
  NOISE_FLOOR: 0.005,
  // lengths written as a count of markers: a measure of the file's own density (autosomal rows per
  // Mb covered) does not give these counts on every Axiom array of the gate (ANY-CHIP step d), so
  // they are this chip's counts
  // read by segments.ts
  MIN_SEGMENT_MARKERS: 2_400,
  // read by otherParentLoss.ts
  BLOCK_MARKERS: 500,
  // read by abnormalities.ts
  LOH_SEGMENT_MARKERS: 600,
  // read by refine.ts
  SEARCH_RADIUS: 3_000,
  MIN_INTERVAL_MARKERS: 100,
  // read by dosageOrigin.ts
  VIF_CHROMOSOME: {
    bulk: 0.94, 'esc-single': 3.83, trophectoderm: 3.34, blastomere: 3.63,
  },
  VIF_SEGMENT: {
    bulk: 1.04, 'esc-single': 2.14, trophectoderm: 1.74, blastomere: 2.31,
  },
  DRIFT_TAU: {
    bulk: 0.0011, 'esc-single': 0.0153, trophectoderm: 0.0123, blastomere: 0.0193,
  },
  // The panel is this chip's own: its markers read it by their own ids, through no map.
  PANEL_ID_MAP: null as PanelIdMap | null,
  /** The chip's name, as the run log and the report print it. */
  NAME: PROVEN_CHIP as string,
  /** Fields whose value was not measured on this chip: each surface printing one says so. */
  NOT_VALIDATED: [] as readonly string[],
}
export const AXIOM = Object.freeze(AXIOM_FIELDS)
export type ChipProfile = typeof AXIOM

/** What a surface prints in place of, or beside, a number not measured on the run's chip. */
export const NOT_VALIDATED_TEXT = 'not validated on this chip'
/** Whether the run's chip measured this field. */
export const validated = (field: keyof ChipProfile): boolean => !CHIP.NOT_VALIDATED.includes(field)

export const CYTOSNP12_NAME = 'Illumina HumanCytoSNP-12 v2.1'

/**
 * Illumina HumanCytoSNP-12 v2.1, measured once on the open GSE60909 material (the 8 parents of
 * PGD004, 006, 008 and 014 and their 21 day-4 blastomeres) on marker map v2 by the measures written
 * in joy-tables/dev/ANY-CHIP-plan-item.md before they were run. Every field not set here is Axiom's
 * value, named in NOT_VALIDATED, and printed as not validated on this chip; the accuracy tables are
 * among them, since no validated set exists on this chip.
 *
 * The chip has no shipped marker map: its files are on NCBI36 and the map that places them on
 * GRCh37 is an input file given to the harness or the command line, as is the id map to the panel.
 */
const CYTOSNP12_MEASURED = {
  // V1, bulk heterozygosity of the 8 parents
  BULK_HETEROZYGOSITY: 0.310,
  // V4, the highest parent heterozygosity
  MAX_DIPLOID_HET: 0.316,
  // V5 (i), of the cells' called genotypes where the parents are opposite homozygotes, the share homozygous
  DEFAULT_DROPOUT: 0.706,
  // drop-in and genotype error at the parents' shared homozygotes
  DROP_IN: 0.0147,
  GENOTYPE_ERROR: 0,
  // the panel drop-in against the parents' drop-in
  PANEL_DROPIN_SLOPE: 0.269,
  PANEL_DROPIN_INTERCEPT: 0.0052,
  // the intensity null on the two cells the paper reads euploid
  Z_CHROMOSOME: 2.52,
  Z_WINDOW: 2.99,
  // the sex cuts on the 4 men and 4 women
  SEX_RATIO_MALE_MAX: 0.320,
  SEX_RATIO_FEMALE_MIN: 0.564,
  Y_CALL_MIN: 0.063,
  Y_LRR_MIN: -1.576,
  Y_BAF_ABSENT: 0.598,
  Y_BAF_PRESENT: 0.664,
  // the lengths in markers at 100.300 placed autosomal markers per Mb
  MIN_SEGMENT_MARKERS: 836,
  BLOCK_MARKERS: 174,
  LOH_SEGMENT_MARKERS: 209,
  SEARCH_RADIUS: 1_045,
  MIN_INTERVAL_MARKERS: 35,
  // the lowest call rate of the 8 parents
  VENDOR_CALL_RATE: 0.795,
}
/** V2, on the stage module's own statistic (profile.hetRate, every placed row): the lowest parent
 *  (bulk; trophectoderm set to it, unreachable), the median cell, the lowest cell (the diploid
 *  floor, the blastomere rung). The floors are rounded down so the array setting each sits on it. */
const STAGE_RUNGS = [0.2892, 0.2892, 0.0844, 0.0339]
const DIPLOID_FLOOR = 0.0339
const CYTOSNP12_FIELDS: ChipProfile = {
  ...AXIOM_FIELDS,
  ...CYTOSNP12_MEASURED,
  // The haploid line needs haploid material, which this chip has none of: it is set to the diploid
  // floor and stays not validated, so a cell under it is read as under every diploid cell measured.
  HAPLOID_MAX_HET: DIPLOID_FLOOR,
  STAGE_BOUNDS: AXIOM_FIELDS.STAGE_BOUNDS.map((b, i) => ({
    ...b, minHet: STAGE_RUNGS[i], ...(b.stage === 'blastomere' ? { dropout: CYTOSNP12_MEASURED.DEFAULT_DROPOUT } : {}),
  })) as unknown as ChipProfile['STAGE_BOUNDS'],
  NAME: CYTOSNP12_NAME,
  MARKER_MAP_PATH: 'chip/cytosnp12-v2-1-grch37.tsv.gz',
  // This chip's OWN founder panel, keyed by its own marker ids, so it needs no id map: 846 adult
  // blood arrays of GSE39332, built by audit/norm/cytopanel.py. NOT READ FROM PUBLISHED GENOTYPES.
  // That series publishes raw X and Y only, so every frequency in it was derived through cluster
  // centres estimated on those same arrays, which makes the panel a property of that cohort as well
  // as of the chip. The file's own header says so. A run that gives an id map instead reads the
  // proven chip's panel re-keyed: see cytoSnp12 below.
  FOUNDER_PANEL_PATH: 'panel/cytosnp12-v21-founders-gse39332.tsv.gz',
  // Not counted on this chip: its counts need its marker map, which the tool does not ship, so every
  // file of it says completeness is not checked (fileScope.UNCHECKED).
  CHROM_MARKERS: null,
  NOT_VALIDATED: [
    ...Object.keys(AXIOM_FIELDS).filter((k) => !(k in CYTOSNP12_MEASURED)
      && !['PANEL_ID_MAP', 'NAME', 'NOT_VALIDATED', 'FOUNDER_PANEL_PATH', 'MARKER_MAP_PATH', 'CHROM_MARKERS'].includes(k)),
    // measured as the highest bulk adult, with no two-genome material to set a ceiling above it
    'MAX_DIPLOID_HET',
  ],
}

/**
 * The CytoSNP-12 v2.1 profile. With no argument it reads this chip's own founder panel, by this
 * chip's own marker ids.
 *
 * `idMap` is the older route and still works: with one, the panel is the PROVEN chip's file
 * re-keyed, so FOUNDER_PANEL_PATH goes back to that file. The two panels are different
 * measurements and a map joins to only one of them, so a run reads one or the other and never a
 * mixture. Whether a given map's orientation was ever established is the caller's to say.
 */
export const cytoSnp12 = (idMap: PanelIdMap | null = null): ChipProfile =>
  Object.freeze({
    ...CYTOSNP12_FIELDS,
    PANEL_ID_MAP: idMap,
    ...(idMap ? { FOUNDER_PANEL_PATH: AXIOM_FIELDS.FOUNDER_PANEL_PATH } : {}),
  })

/**
 * AN UNDECLARED CHIP, WHICH IS NOT THE SECOND CHIP. A marker map and an id map place a foreign
 * chip's markers and join them to the founder panel. They say nothing about its BIOLOGY, and a
 * chip's biology is not a detail: the measured bulk heterozygosity of CytoSNP-12 is 0.310 and of
 * the UK Biobank Axiom 0.168, because the two chips carry different variants. An Illumina
 * PsychArray-24, whose content is a GWAS backbone plus exome and psychiatric markers, reads 0.179
 * in a healthy adult.
 *
 * Reading such a file with CytoSNP-12's measured constants called a healthy adult man's bulk blood
 * DNA `single-cell, dropout 0.436` and `gynogenetic`, because stage.ts computes
 * `1 - h / BULK_HETEROZYGOSITY` and 1 - 0.179/0.310 is 0.42. Nothing in the output named the
 * constant that produced it, because a field CYTOSNP12_MEASURED holds is not in NOT_VALIDATED.
 *
 * So an undeclared chip claims NOTHING measured. Every chip-dependent field is named in
 * NOT_VALIDATED, and the claims that need one are withheld rather than labelled: see stage.ts,
 * where an unvalidated BULK_HETEROZYGOSITY infers no stage at all. Positions and panel membership
 * are the two things the input files do establish, so those still work.
 */
const FOREIGN_FIELDS: ChipProfile = {
  ...CYTOSNP12_FIELDS,
  NAME: 'a chip this tool has measured nothing on',
  MARKER_MAP_PATH: null as unknown as ChipProfile['MARKER_MAP_PATH'],
  // THE PROVEN CHIP'S PANEL, NOT CYTOSNP-12'S, AND IT HAS TO BE SAID NOW THAT THE TWO DIFFER. An
  // id map joins a foreign chip's markers to the panel it was built against, which is the proven
  // chip's, and CYTOSNP12_FIELDS above now names a native CytoSNP-12 panel keyed by CytoSNP-12's
  // own marker ids. Inherited, that would join a foreign chip's markers to another chip's ids and
  // print frequencies off whatever collided.
  FOUNDER_PANEL_PATH: AXIOM_FIELDS.FOUNDER_PANEL_PATH,
  NOT_VALIDATED: Object.keys(CYTOSNP12_FIELDS).filter((k) => !['PANEL_ID_MAP', 'NAME',
    'NOT_VALIDATED', 'FOUNDER_PANEL_PATH', 'MARKER_MAP_PATH', 'CHROM_MARKERS'].includes(k)
  ) as ChipProfile['NOT_VALIDATED'],
}

/**
 * A chip given as a marker map and an id map, with nothing measured on it.
 *
 * WITH A BULK HETEROZYGOSITY MEASURED ON IT (`om --bulk-heterozygosity`), that figure is the run's
 * BULK_HETEROZYGOSITY, so every module reading the chip's figure reads it, and the two stage cuts
 * with a measured relation to it follow it at the proven chip's own ratio: the one-genome ceiling
 * (0.25 to 0.168) and the bulk rung (0.158 to 0.168; CytoSNP-12, measured apart, sits at 0.2892 to
 * 0.310, the same within 0.01). All stay not validated. The rungs under bulk and the haploid line
 * have no such relation and stay CytoSNP-12's, which stage.ts does not read on this route
 * (CHIP-ROUTE-2026-12-11-rule.md R1). Inheriting all of them read a PsychArray-24 adult at 17.6%
 * against its chip's 17.9% on CytoSNP-12's single-cell rung.
 */
export const foreignChip = (idMap: PanelIdMap | null, bulkHeterozygosity?: number): ChipProfile => {
  if (bulkHeterozygosity === undefined) return Object.freeze({ ...FOREIGN_FIELDS, PANEL_ID_MAP: idMap })
  const r = bulkHeterozygosity / AXIOM_FIELDS.BULK_HETEROZYGOSITY
  return Object.freeze({
    ...FOREIGN_FIELDS, PANEL_ID_MAP: idMap,
    BULK_HETEROZYGOSITY: bulkHeterozygosity,
    MAX_DIPLOID_HET: AXIOM_FIELDS.MAX_DIPLOID_HET * r,
    STAGE_BOUNDS: FOREIGN_FIELDS.STAGE_BOUNDS.map((b) => (b.stage === 'bulk'
      ? { ...b, minHet: AXIOM_FIELDS.STAGE_BOUNDS[0].minHet * r } : b)) as unknown as ChipProfile['STAGE_BOUNDS'],
  })
}

/**
 * A chip's marker map: each of its markers, its GRCh37 place (null where none is known), and the
 * place its own files give (GPL13829's NCBI36 one), against which a file's own position is checked.
 */
export type MarkerMap = ReadonlyMap<string, { chrom: string; pos: number; fileChrom: string; filePos: number } | null>

/** `marker  chrom  pos  fileChrom  filePos` lines, `-` where not placed; `#` lines and the header are notes. */
export function parseMarkerMap(text: string): MarkerMap {
  const out = new Map<string, { chrom: string; pos: number; fileChrom: string; filePos: number } | null>()
  for (const l of text.split('\n')) {
    if (!l || l.startsWith('#') || l.startsWith('marker\t')) continue
    const [m, c, p, fc, fp] = l.split('\t')
    if (!m) continue
    out.set(m, c === '-' || !c ? null : { chrom: c, pos: Number(p), fileChrom: fc ?? '', filePos: Number(fp) })
  }
  return out
}

/**
 * The profile of the run being read: the chip its arrays were recognised as. Every scoring module
 * reads its chip numbers from here (CHIP.FIELD, or a named constant onChip keeps in step), so a
 * run on another chip is scored with that chip's numbers and never with the proven chip's.
 *
 * One chip per run: the parents and cells of a run are matched marker by marker, so they are read
 * as one chip, and the page, the command line and the gate set the profile once, before scoring.
 * A profile is changed only between runs, never while a sample is being scored.
 */
export let CHIP: ChipProfile = AXIOM
const followers: ((p: ChipProfile) => void)[] = []
/** A module's chip-dependent constants, set now and again whenever the run's chip changes. */
export function onChip(set: (p: ChipProfile) => void): void { followers.push(set); set(CHIP) }
/** Score the next run with this chip's profile. */
export function useChip(p: ChipProfile): void {
  if (p === CHIP) return
  CHIP = p
  for (const set of followers) set(p)
}

/**
 * Whether the proven chip genotypes its chromosome Y markers. It does: a man's array calls nearly
 * all of its 812 and a woman's none. Its calls follow the X, not the Y: a cell with two X and a Y
 * calls none either, so the Y is read from its markers' allele fractions (sexing.ts sexCall). A chip
 * that never genotypes chrY (the CytoScan 750K calls none on a man or a woman) would be read by
 * intensity instead; see sexChromosome.ts yPresent.
 */
export const PROVEN_CHIP_GENOTYPES_Y = true

/**
 * Least share of a file's autosomal markers the founder panel must hold for the file to be the
 * proven chip. Measured: 1.0000 on every Axiom file read (362 arrays and three rebuilt fathers),
 * 0.0000 on both outside chips (68 arrays). Half way between, so that neither a few
 * markers renamed on Axiom nor a few shared ids on another chip moves a file across.
 */
export const KNOWN_SHARE_MIN = 0.5

/** The names each column is looked for under. ingest.ts resolves headers from these lists, so a
 *  refusal names exactly what was tried. The intensity and allele-fraction names also match after
 *  an export's per-sample prefix (`GSM123.Log R Ratio`). */
export const COLUMN_NAMES: Record<string, readonly string[]> = {
  probeset_id: ['probeset_id', 'snp name', 'name', 'probe set id', 'probeset id', 'probe_set_id',
    'probeset', 'id_ref', 'id', 'snpid'],
  chr: ['chr', 'chromosome'],
  position: ['position', 'physical position', 'mapinfo', 'pos'],
  genotype: ['genotype', 'genotype call', 'call codes', 'gtype', 'call'],
  log2r: ['log2r', 'normalized_intensity', 'lrr', 'log_r_ratio', 'logrratio', 'log r ratio',
    'log2ratio', 'log2 ratio', 'weightedlog2ratio', 'weighted log2 ratio'],
  baf: ['baf', 'b_allele_freq', 'b allele freq', 'ballelefreq', 'b_allele_frequency', 'b allele frequency'],
}

/**
 * EVERY NAME IS A SPELLING OF THE SAME COLUMN, NOT A NEW CHANNEL. The names added beyond the Axiom
 * export's own are the spellings the other vendors write for a column already in this list, so the
 * one reader reaches a per-sample Affymetrix summary export with no reader of its own. A name
 * naming a DIFFERENT quantity is not an alias and is not here: an Affymetrix allele difference is
 * not a B allele fraction, and a raw allele signal is not a log ratio, so neither is listed.
 */

/** Plain names for the reader, in refusals and log lines. */
export const COLUMN_LABEL: Record<string, string> = {
  probeset_id: 'marker id', chr: 'chromosome', position: 'position', genotype: 'genotype call',
  log2r: 'intensity (log2 ratio)', baf: 'B allele fraction', copy_number: 'copy number',
}

export const REQUIRED_COLUMNS = ['probeset_id', 'chr', 'position', 'genotype'] as const
export const SIGNAL_COLUMNS = ['log2r', 'baf'] as const

/** A column the reader looked for and did not find, with the names it tried. */
export const missingColumn = (key: string): string =>
  `no ${COLUMN_LABEL[key] ?? key} column (looked for ${COLUMN_NAMES[key].join(', ')})`

/** A signal column the header names and that holds no number on any row: read as absent. */
export const emptyColumn = (key: string): string =>
  `no ${COLUMN_LABEL[key] ?? key} values (the column is in the header and holds no number on any row)`

/** The required columns a header line lacks, for a file whose header the reader could not resolve. */
export function missingRequired(headerLine: string): string[] {
  const best = ['\t', ',']
    .map((d) => cellsOf(headerLine.trim(), d).map(norm))
    .sort((a, b) => b.length - a.length)[0]
  return REQUIRED_COLUMNS.filter((k) => !COLUMN_NAMES[k].some((n) => best.includes(n))).map(missingColumn)
}

/** The intensity and allele-fraction columns a resolved header lacks. Named, never dropped. */
export const missingSignals = (map: ColumnMap): string[] =>
  SIGNAL_COLUMNS.filter((k) => typeof map[k] !== 'number').map(missingColumn)

// --- rule I1, R1 and R3 (READER-I1-2026-12-11-rule.md); every reader reaches them through ingest.ts

/** R1. One line's cells, with double quotes removed (RFC 4180: a delimiter inside quotes is part
 *  of the cell, `""` is one quote mark). A line with no quote mark splits as it always has. */
export function cellsOf(line: string, delim: string): string[] {
  if (!line.includes('"')) return line.split(delim)
  const out: string[] = []
  let cell = ''
  let quoted = false
  for (let i = 0; i < line.length; i += 1) {
    const c = line[i]
    if (quoted) {
      if (c !== '"') cell += c
      else if (line[i + 1] === '"') { cell += '"'; i += 1 } else quoted = false
    } else if (c === '"' && !cell.trim()) { quoted = true; cell = '' } else if (c === delim) {
      out.push(cell); cell = ''
    } else cell += c
  }
  out.push(cell)
  return out
}

/** R3. A known id family written in another letter case, followed by digits only, in its own case. */
const ID_FAMILY = /^(ax-|affx-|rs|exm|kgp)(\d+)$/i
const ID_CASE: Record<string, string> = { 'ax-': 'AX-', 'affx-': 'Affx-', rs: 'rs', exm: 'exm', kgp: 'kgp' }
export function markerId(raw: string): string {
  const id = raw.trim()
  const m = ID_FAMILY.exec(id)
  return m ? ID_CASE[m[1].toLowerCase()] + m[2] : id
}

/** Lower-cased and trimmed, as headers are compared. */
export const norm = (c: string): string => c.trim().toLowerCase()

/** A header cell matches a name exactly, or as the suffix after an export's `Sample.` prefix. */
export const matches = (cell: string, name: string): boolean =>
  cell === name || cell.endsWith(`.${name}`)

export interface ChipTally {
  markers: number; known: number; mapped?: number
  /** Autosomal markers per chromosome. The panel share says WHICH chip a file is from and cannot
   *  say whether there is enough of it: the share is taken over the rows present, so one row of a
   *  real export reads the same share as the whole file. See `notEnoughFile`. */
  byChrom: Map<string, number>
}
export const emptyChipTally = (): ChipTally => ({ markers: 0, known: 0, byChrom: new Map() })
type Known = ReadonlySet<string> | ReadonlyMap<string, unknown>

const AUTOSOME = /^([1-9]|1\d|2[0-2])$/

/** Autosomes only: the panel holds the founders' autosomal markers, and none on X, Y or MT. */
export function tallyChip(
  t: ChipTally, id: string, chrom: string, known: Known,
): void {
  if (!AUTOSOME.test(chrom)) return
  t.markers += 1
  if (known.has(id)) t.known += 1
  t.byChrom.set(chrom, (t.byChrom.get(chrom) ?? 0) + 1)
}

/**
 * The share of a chromosome's own markers a file must hold before that chromosome is read.
 *
 * One share for every chromosome, and the midpoint, as `KNOWN_SHARE_MIN` is: an export holds every
 * marker of a chromosome it holds and a cut one holds part. It lives here beside `CHROM_MARKERS`,
 * the counts it is taken against, and `fileScope.ts` reads it from here under its own name.
 */
export const IN_FILE_SHARE = 0.5

/**
 * Why a file read as this chip holds too little of it to be read at all, or null.
 *
 * THE HOLE THIS CLOSES. The panel share a file is proven on is taken over the rows PRESENT, and
 * every autosomal marker of the proven chip is in the panel, so any subset of a real export reads
 * 1.0000 and is proven, down to a single row. Only a file with NO autosomal row was refused, and
 * `audit/truth/unknown-chip-2026-11-16.txt` recorded that in advance under "A TRUNCATED AXIOM
 * EXPORT". Measured afterwards on a real export cut to its first 5,000 rows: proven, then staged
 * trophectoderm at 24.37% heterozygosity where the same file whole reads 17.73%. The file was read,
 * and read wrong, with nothing said.
 *
 * WHAT IS NOT REFUSED, and it is the larger half. A file cut short is scored on what it holds:
 * `fileScope.notInFile` names the chromosomes it does not hold and the run leaves them out. That is
 * the project's standing decision and nothing here touches it. Refused is only the file that holds
 * enough of NO chromosome, where the scope sentence has nothing left to name and every reading
 * would rest on no chromosome at all.
 *
 * Null where a chip's per-chromosome counts are not carried. `fileScope.UNCHECKED` already says of
 * such a chip that completeness is not checked on it, and a question that cannot be put is not a
 * refusal.
 */
export function notEnoughFile(
  t: ChipTally, chrom: Readonly<Record<string, number>> | null,
): string | null {
  if (!chrom || t.markers === 0) return null
  const autosomes = Object.keys(chrom).filter((c) => AUTOSOME.test(c))
  if (!autosomes.length) return null
  const share = (c: string) => (t.byChrom.get(c) ?? 0) / chrom[c]
  if (autosomes.some((c) => share(c) >= IN_FILE_SHARE)) return null
  const best = autosomes.reduce((a, c) => (share(c) > share(a) ? c : a), autosomes[0])
  return `it holds ${int(t.markers)} markers on chromosomes 1 to 22, where this chip carries `
    + `${int(autosomes.reduce((n, c) => n + chrom[c], 0))}, and on no chromosome does it hold the `
    + `half of that chromosome's own markers a reading needs: its fullest is chromosome ${best}, `
    + `with ${int(t.byChrom.get(best) ?? 0)} of ${int(chrom[best])}`
}

/** The sentence for a file that IS from the chip and has too little of it to read. */
export const notEnoughText = (chip: string, cause: string): string =>
  `Not scored: this file is from the ${chip} chip, but there is not enough of it to read. `
  + `${cause[0].toUpperCase()}${cause.slice(1)}. A chromosome is read where the file holds at least `
  + `half the markers the chip carries on it; a file cut short is otherwise scored on the `
  + `chromosomes it does hold.`

/** A second chip the run may be read as: its marker map and its profile. */
export interface OtherChip { markers: MarkerMap; profile: ChipProfile }

export type ChipCall =
  | { proven: true; chip: string; knownShare: number; profile: ChipProfile }
  | { proven: false; knownShare: number; causes: string[]; text: string }

const pct = (x: number) => `${(100 * x).toFixed(1)}%`
const int = (x: number) => x.toLocaleString('en-US')

/**
 * The verdict for one file. `build` and `signals` only add causes to a refusal: on the proven chip
 * an unrecognised build or a missing column is named by the reader and the gates, not refused here.
 */
export function recogniseChip(t: ChipTally, build: BuildCall, missing: string[] = [], other?: OtherChip): ChipCall {
  const knownShare = t.markers ? t.known / t.markers : 0
  // WHICH CHIP FIRST, THEN WHETHER THERE IS ENOUGH OF IT. The two questions are asked in that order
  // because a file from another chip is told that, which is the more useful fact, and only a file
  // this tool would otherwise read is asked the second question at all.
  const chip = t.markers > 0 && knownShare >= KNOWN_SHARE_MIN
    ? { chip: PROVEN_CHIP, profile: AXIOM }
    // A chip given with its marker map is read when its map holds the file's markers and they are placed.
    : other && t.markers > 0 && (t.mapped ?? 0) / t.markers >= KNOWN_SHARE_MIN && build.build === 'GRCh37'
      ? { chip: other.profile.NAME, profile: other.profile }
      : null
  if (chip) {
    const short = notEnoughFile(t, chip.profile.CHROM_MARKERS)
    return short
      ? { proven: false, knownShare, causes: [short], text: notEnoughText(chip.chip, short) }
      : { proven: true, ...chip, knownShare }
  }
  const causes = [
    t.markers
      ? `the founder panel holds ${int(t.known)} of its ${int(t.markers)} autosomal markers (${pct(knownShare)}); `
        + `a ${PROVEN_CHIP} file has all of its autosomal markers in the panel`
      : 'it has no markers on chromosomes 1 to 22',
  ]
  if (!build.build) {
    causes.push(build.tested > 0 && build.illegal.GRCh37 > 0 && build.illegal.GRCh38 > 0
      ? `genome build not recognised: ${int(build.illegal.GRCh37)} of ${int(build.tested)} markers fall `
        + `outside GRCh37 and ${int(build.illegal.GRCh38)} outside GRCh38`
      : `genome build not recognised: ${build.note}`)
  }
  causes.push(...missing)
  return { proven: false, knownShare, causes, text: refusalText(causes) }
}

/** The sentence a reader sees, for a chip refusal or an unreadable header. */
export const refusalText = (causes: string[]): string =>
  `Not scored: this file is not from the ${PROVEN_CHIP} chip, the only chip this tool is proven on, `
  + `so none of its numbers apply. ${causes.map((c) => c[0].toUpperCase() + c.slice(1)).join('. ')}.`

/**
 * The sentence for a run whose shipped founder panel could not be read.
 *
 * WHY THE FILE IS REFUSED RATHER THAN SCORED WITHOUT IT. The panel is what says this file is the
 * proven chip at all, so without it the refusal above cannot be made and every number below it is
 * applied to a file that was never shown to be the chip they were measured on. The readings that
 * rest on the panel directly are named here because a reader is owed the list: measured against
 * the panel and the same arrays without it, a run with one parent loaded printed a different
 * material, a different sex, a different genome-level class and a different set of calls with
 * different coordinates, and said nothing.
 */
export const PANEL_UNREADABLE = 'Not scored: the shipped founder panel could not be read, so this '
  + `file cannot be shown to be from the ${PROVEN_CHIP} chip and nothing that rests on the panel `
  + 'can be read from it: whose genome is in the cell, the material and its drop-in, the sex '
  + 'chromosomes, and every call read against one parent. Nothing is reported from this file until '
  + 'the panel loads.'

/** The sentence for a file whose header the reader could not resolve at all. */
export const unreadableText = (missing: string[]): string =>
  `Not scored: the reader could not find the columns it needs, so the chip cannot be checked. `
  + `${missing.map((c) => c[0].toUpperCase() + c.slice(1)).join('. ')}.`

/** The proven-chip verdict for rows already parsed, as every reader that holds a whole file uses it. */
export function recogniseRows(
  rows: Iterable<{ probesetId: string; chrom: string }>, build: BuildCall, missing: readonly string[], known: Known,
  other?: OtherChip,
): ChipCall {
  const t = emptyChipTally()
  t.mapped = 0
  for (const r of rows) {
    tallyChip(t, r.probesetId, r.chrom, known)
    if (other && /^([1-9]|1\d|2[0-2])$/.test(r.chrom) && other.markers.has(r.probesetId)) t.mapped += 1
  }
  return recogniseChip(t, build, [...missing], other)
}

/** The refusal for a run whose arrays are not all one chip, or null. */
export function mixedChips(chips: readonly { role: string; chip: string }[]): string | null {
  const names = [...new Set(chips.map((c) => c.chip))]
  if (names.length < 2) return null
  return `Not scored: the run mixes two chips (${chips.map((c) => `${c.role} ${c.chip}`).join(', ')}). `
    + 'Parents and cells are matched marker by marker, so every array of a run must be one chip.'
}

/**
 * The refusal for a run whose arrays are not all one build, or null.
 *
 * The same shape as the chip refusal above and for the same reason: positions are compared between
 * the arrays of a run, so an array on another assembly puts every comparison a few hundred kilobases
 * out without failing anything. NOTHING IS LIFTED FROM ONE BUILD TO ANOTHER ANYWHERE IN THIS
 * PROJECT; see the licence note in buildref.ts for why no chain file is read. A file on an older
 * assembly is placed by the marker map given with the run, or it is refused here.
 */
export function mixedBuilds(arrays: readonly { role: string; build: string }[]): string | null {
  const names = [...new Set(arrays.map((a) => a.build))]
  if (names.length < 2) return null
  return `Not scored: the run mixes two genome builds (${arrays.map((a) => `${a.role} ${a.build}`).join(', ')}). `
    + 'Positions are compared between the arrays of a run, so every array of a run must be on one '
    + 'build. Nothing is lifted from one build to another here.'
}

/**
 * Where a header the reader could not resolve still names the marker id (an Illumina Final
 * Report has `SNP Name` but no chromosome, position or single genotype column), so the chip can
 * be read from the ids alone.
 */
export function idColumn(headerLine: string): { index: number; delim: string } | null {
  for (const delim of ['\t', ',']) {
    const cols = cellsOf(headerLine.trim(), delim).map(norm)
    const index = cols.findIndex((c) => COLUMN_NAMES.probeset_id.includes(c))
    if (index >= 0 && cols.length > 1) return { index, delim }
  }
  return null
}
export const idAt = (line: string, col: { index: number; delim: string }): string =>
  markerId(cellsOf(line, col.delim)[col.index] ?? '')

/** Share of every row's id the panel holds, with no chromosome to restrict to. Measured on Axiom
 *  exports: 0.9737, the X and Y rows being the rest. */
export const AXIOM_ALL_ROWS_SHARE = '97%'

/**
 * The refusal for a file whose header lacks a required column. Read as another chip when the ids
 * under a marker column show it, with the panel share and the missing columns as causes; otherwise
 * the columns are named and the chip is said to be unchecked.
 */
export function unreadableRefusal(missing: string[], ids: ChipTally | null): string {
  if (ids && ids.markers > 0 && ids.known / ids.markers < KNOWN_SHARE_MIN) {
    return refusalText([
      `the founder panel holds ${int(ids.known)} of its ${int(ids.markers)} markers `
        + `(${pct(ids.known / ids.markers)}); a ${PROVEN_CHIP} file has ${AXIOM_ALL_ROWS_SHARE} of its `
        + 'markers in the panel',
      ...missing,
    ])
  }
  return unreadableText(missing)
}

// --- rule C, C6 (FALSECAUSE-2026-12-11-rule.md): files the reader knows and does not read --------


const NO_CALLS = 'It holds no genotype calls, B allele fraction or log R ratio, which every reading here rests on.'
const NO_ALLELES = 'It has no allele channel: no genotype call, which the tool requires, and no B allele fraction.'
const AFFY_BINARY = (what: string): string => `Not scored: this is ${what}, written in a binary format. `
  + 'This tool reads text: export its genotype calls, with B allele fraction and log R ratio where the '
  + 'analysis made them, as text from the Affymetrix software that wrote it, and load that.'
const CEL = 'Not scored: this is an Affymetrix CEL file, the raw probe intensities of one array as the scanner '
  + `writes them. ${NO_CALLS} Those are made from the CEL files with the chip's library files in the `
  + "Affymetrix analysis software for the chip, and exported as text, which this tool reads."

/**
 * What a file the reader does not read is, from its own bytes, as the refusal that says so; null for
 * a file none of these name, which is refused as before. `head` is the file's first lines as text,
 * `header` the line that names its columns where one does.
 *
 * Measured on the real files of plan entry 4an: an IDAT opens with `IDAT`; an Axiom CEL with the
 * bytes 59 and 1 of the Affymetrix Command Console format and, in its header, the data type
 * `affymetrix-calvin-multi-intensity`; a GCOS CHP with the little-endian integer 65; a GenePix file
 * with `ATF` and its version, then `Type=GenePix Results`; a CN5 export with `CNState` and
 * `Log2Ratio` columns and no genotype.
 */
export function fileKind(head: readonly string[], header = ''): string | null {
  const first = head[0] ?? ''
  if (first.startsWith('IDAT')) {
    return 'Not scored: this is an Illumina IDAT file, the raw intensities of one of the two colours of one '
      + `array as the scanner writes them. ${NO_CALLS} Those are made from the array's two IDAT files with `
      + "the chip's manifest and cluster files, in Illumina's GenomeStudio or software like it, and exported "
      + 'as a Final Report or a per-sample table, which this tool reads.'
  }
  if (first.charCodeAt(0) === 59 && first.charCodeAt(1) === 1) {
    const type = /affymetrix-[a-z0-9-]+/.exec(first)?.[0]
    if (type?.endsWith('intensity')) return CEL
    return AFFY_BINARY(type
      ? `an Affymetrix Command Console file whose header names it "${type}", an analysis result `
        + '(the format of CHP, CNCHP and CYCHP files)'
      : 'an Affymetrix Command Console file (the format of CEL, CHP and CYCHP files)')
  }
  if (first.startsWith('@\0\0\0') || first.trim() === '[CEL]') return CEL
  if (first.startsWith('A\0\0\0')) return AFFY_BINARY('an Affymetrix CHP file, an analysis result')
  if (/^ATF\t\d/.test(first) && head.some((l) => /Type=GenePix Results/i.test(l))) {
    return 'Not scored: this is a GenePix Results file from a two-colour array scan: per spot, the '
      + `intensity of each of two dyes and their ratio. ${NO_ALLELES} No reading this tool makes can be made from it.`
  }
  const cells = (['\t', ','] as const).map((d) => cellsOf(header.trim(), d).map(norm)).sort((a, b) => b.length - a.length)[0]
  const has = (names: readonly string[]) => cells.some((c) => names.includes(c))
  if (has(['cnstate', 'cn state', 'cn_state']) && has(COLUMN_NAMES.log2r) && !has(COLUMN_NAMES.genotype)) {
    return 'Not scored: this is a copy-number result export (a copy-number state and a log2 ratio per marker, '
      + `as the Affymetrix copy-number analyses export them). ${NO_ALLELES} Export the genotype calls of the same `
      + 'array, with B allele fraction where the software gives it, and load those.'
  }
  if (cells.includes('snp name') && (cells.includes('sample id') || cells.includes('sample name'))
    && !cells.some((c) => c.startsWith('allele1'))) {
    return 'Not scored: this is an Illumina Final Report exported without its genotype columns (Allele1 and '
      + 'Allele2), so it has no genotype call, which the tool requires. Export it again with the Allele1 - AB '
      + 'and Allele2 - AB columns.'
  }
  return null
}

/** How many of a file's first lines are kept to name it: a GenePix file names its type in its header
 *  block, which ends well inside these. */
const HEAD_LINES = 500

/**
 * The refusal for a file the reader cannot read, fed a line at a time so a reader streaming a file need
 * not hold it. The header is looked for in the first 200 lines that are not comment lines (rule C, C4):
 * a CN5 export opens with 259 of them. A file the reader knows and does not read is named first (C6).
 */
export function unreadableTally(known: Known | null | undefined): {
  push(line: string): void; kind(): string | null; text(): string
} {
  const head: string[] = []
  let seen = 0
  let header = ''
  let col: { index: number; delim: string } | null = null
  const t = emptyChipTally()
  return {
    /** What `fileKind` names from the lines pushed so far. The header counts only once no later line
     *  can change it (an id column found, or 200 lines looked at), so a file's head names only what
     *  the whole file would (STREAM-FIX-2026-12-11-rule.md R3). */
    kind: () => fileKind(head, col || seen >= 200 ? header : ''),
    push(l) {
      if (head.length < HEAD_LINES) head.push(l)
      if (col) {
        const id = l ? idAt(l, col) : ''
        if (id && known) { t.markers += 1; if (known.has(id)) t.known += 1 }
        return
      }
      if (l.startsWith('#') || seen >= 200) return
      seen += 1
      if (!l.trim()) return
      if (!header) header = l
      col = idColumn(l)
      if (col) header = l
    },
    text: () => fileKind(head, header)
      ?? unreadableRefusal(header ? missingRequired(header) : REQUIRED_COLUMNS.map(missingColumn), col && known ? t : null),
  }
}

/** The same, for a reader holding the whole file as lines. */
export function unreadableLines(lines: readonly string[], known: Known | null | undefined): string {
  const u = unreadableTally(known)
  for (const l of lines) u.push(l)
  return u.text()
}
