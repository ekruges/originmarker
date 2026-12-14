// Every field of a chip profile is placed in one of three classes, and the class decides whether it
// can become a run-time measure. Run: node --experimental-strip-types src/chipMeasurable.check.ts
//
// WHY THIS EXISTS. Item 3.11 step d moves the "measurable" chip numbers to run-time measures, each
// defined so it gives Axiom's value on Axiom. Which numbers those are was settled by argument twice
// and both times the argument picked the wrong set, so it is settled here field by field instead,
// under one stated test, and the partition is checked rather than described.
//
// THE TEST, stated before it was applied. A field is RUN_MEASURABLE where the field's own
// documented provenance is a quantity THE ARRAYS OF ONE RUN can produce. A cohort of many arrays is
// not one run: drop-in is measured across 113 same-genome pairs, bulk heterozygosity across
// unrelated bulk adults, the sex cuts across 4 men and 4 women, and the accuracy tables across a
// scored validation set. None of those is a measure one run can take, so none is step-d work.
//
// WHAT THE CLASSES MEAN FOR A SECOND CHIP. CUT_OR_RESULT and CHIP_CONTENT must be shipped per chip
// or declared, and a chip that has neither says so (platform.NOT_VALIDATED). Only RUN_MEASURABLE
// could be taken from the arrays themselves, which is why that list is the short one.
//
// A RUN-TIME MEASURE IS NOT THE SAFE CHOICE, which is why the test above is narrow rather than
// generous. `intensityNull.majorityScale` takes the copy reference from the largest group of the
// array's own chromosome medians; where most autosomes are lost that group IS the losses, measured
// at +0.17 to +0.43 log2 of distortion toward zero on 5 of 6 heavily aneuploid arrays. That is the
// failure a reference taken from the sample it judges has, and it is the reason a cut stays
// shipped.
import assert from 'node:assert/strict'
import { AXIOM, cytoSnp12, validated, useChip } from './platform.ts'

/**
 * A cut, floor, ceiling, band, z or quantile fitted on arrays of the chip, or a validation result
 * measured across a scored cohort (an accuracy, a smallest detectable fraction, a calibration map,
 * a variance inflation or drift figure).
 *
 * NONE IS A MEASURE ONE ARRAY CAN TAKE OF ITSELF. A cut taken from the sample it judges decides
 * nothing: the sample sits on it by construction. A validation result is a property of the set it
 * was scored against and of the answer key, neither of which a run holds.
 */
const CUT_OR_RESULT: readonly string[] = [
  'SISTER_SHIFT', 'SISTER_AGREE_MIN', 'CALL_RATE_USABLE', 'DEGREE_CALL_FLOOR',
  'DROPOUT_MISMATCH_CEILING', 'SIBLING_DISPERSION', 'ABSENCE_ERROR_FLOOR', 'HET_BAND_DIPLOID',
  'HET_BAND_EXCESS', 'BAF_CLAMPED_FLOOR', 'CALL_RATE_FLOOR', 'PANEL_HET_FLOOR',
  'HET_BAND_IMPLAUSIBLE', 'UNIFORM_CV', 'BAF_EXTREME_FLOOR', 'CALL_COLLAPSE', 'LRR_SHIFT',
  'COPY_SHIFT_FLOOR', 'COPY_SHIFT_GAIN_FLOOR', 'GAIN_OFF_POLE_MIN', 'COPY_SHIFT_FLOOR_BULK',
  'BULK_SPREAD_MAX', 'NO_TEMPLATE_HET', 'GAIN_HET_RATIO_MAX', 'Z_CHROMOSOME', 'Z_WINDOW',
  'STATE_GAP', 'HET_SPREAD_LOCALISED', 'MAX_DIPLOID_HET', 'HET_BAF_SD_MAX', 'HAPLOID_MAX_HET',
  'BAND_DIPLOID_CERTAIN', 'PANEL_ANCHOR_CALL_RATE', 'PANEL_SCALE_MAX', 'NO_TEMPLATE_BASE',
  'OTHER_LOST_MAX', 'PARENT_LOST_MIN', 'PARENT_LOST_LOW', 'DISOMIC_LOW', 'GENOTYPE_ERROR',
  'DROP_IN', 'DROPIN_CEILING', 'VALIDATION_UNITS', 'SYSTEMATIC_ERROR_BOUND', 'DELIVERED',
  'BAND_F_AT_CHANCE', 'F80_CHROMOSOME', 'F80_SEGMENT', 'FLOOR_ONE_PARENT', 'FLOOR_TWO_PARENTS',
  'ORIGIN_WITHOUT_CLASS', 'RESIDUAL_R', 'INFORMATIVE_MAX', 'MIN_SHARED_HOMOZYGOTES',
  'HAPLOID_MAX', 'DIPLOID_MIN', 'ONE_PARENT_HAPLOID_MAX', 'ONE_PARENT_DIPLOID_MIN',
  'SURVIVOR_MIN', 'MIXED_SHARE', 'ABSENT_PARENT_OPP_MIN', 'SEGMENT_LRT', 'SEGMENT_LRR_SHIFT',
  'REFINE_CALL_FLOOR', 'LR_DROP', 'CLUSTERED_DROPOUT_DEPLETION', 'CLUSTERED_DROPOUT_RATE',
  'LOH_MIN_BACKGROUND_HET', 'LOH_DEPLETION', 'COMPLEX_CALL_RATE', 'PLOIDY_BAND_HALF_WIDTH',
  'TRIPLOID_OCCUPANCY', 'DIPLOID_VACATED', 'SAME_EMBRYO_AGREEMENT', 'HETERO_ABSOLUTE_MIN',
  'HET_BACKGROUND_FLOOR', 'ALLELE_GAIN_SHIFT', 'ALLELE_GAIN_SCALE_FLOOR',
  'ALLELE_GAIN_LRR_SCALE_FLOOR', 'COMPRESSION_GRID', 'RARE_MAX', 'RARE_MIN', 'CONTROL_MAX',
  'MIN_ENRICHMENT_HETS', 'MIN_ENRICHMENT_HET_SHARE', 'UNRELATED_SHARE_MAX', 'SHOWS_OTHER_MIN', 'SAME_MOTHER_MEASURED',
  'SAME_MOTHER_REBUILT', 'OTHER_LRT', 'MIN_SAME_HOM', 'PANEL_DROPIN_SLOPE',
  'PANEL_DROPIN_INTERCEPT', 'MIN_FOUNDERS_CALLED', 'TRISOMY_BAND_HALF_WIDTH', 'F80_UNTRANSMITTED',
  'OPPOSITE_HOM_MAX', 'IBD0_SPREAD_MIN', 'IBD0_FLOOR_MAX', 'IBD0_MIN_WINDOWS', 'Y_CALL_MIN',
  'Y_LRR_MIN', 'Y_MIN_PROBES', 'Y_BAF_READABLE', 'Y_BAF_PRESENT', 'Y_BAF_ABSENT', 'POLE',
  'Y_CN_MIN_PROBES', 'Y_BESIDE_X', 'SHIPPED_MAPS', 'AGREEMENT_EXCESS', 'MIN_ASCERTAINMENT',
  'SAME_PARENT_MAX', 'DIFFERENT_PARENT_MIN', 'HET_RATE_DIPLOID', 'MAX_CLUSTERING',
  'HAPLOID_DROPOUT', 'PB1_HET_MIN', 'DROPOUT_SHRINK', 'HET_SPREAD_MIN_CALL_RATE', 'STAGE_BOUNDS',
  'FATHER_NOCALL_MAX', 'SEX_RATIO_MALE_MAX', 'SEX_RATIO_FEMALE_MIN', 'HET_RATE_MIN',
  'HET_RATE_MAX', 'HET_RATE_MARGINAL', 'CHROM_HET_RATE_MAX', 'CO_CALLED_MIN', 'CONCORDANCE_MIN',
  'DISCORDANCE_MAX', 'SHARED_MARKERS_MIN', 'PARENT_AGREEMENT_MAX', 'LOH_LOGR_TOLERANCE',
  'ROH_TOLERANCE', 'TRIAGE_BAND_DIPLOID', 'TRIAGE_HET_DIPLOID', 'CLASS_GAP',
  'OPPOSITE_HOM_MARKERS_MIN', 'MOSAIC_Z', 'ALLELE_GAIN_Z', 'ONE_PARENT_ORIENT_Z',
  'ALLELE_GAIN_LRR_Z', 'GAIN_NOMINATION_QUANTILE', 'NULL_FLOOR', 'NOISE_FLOOR',
  'MIN_SEGMENT_MARKERS', 'BLOCK_MARKERS', 'LOH_SEGMENT_MARKERS', 'SEARCH_RADIUS',
  'MIN_INTERVAL_MARKERS', 'VIF_CHROMOSOME', 'VIF_SEGMENT', 'DRIFT_TAU',
  // The cut ladder's regime boundary and its coverage band, both measured as a crossover on arrays
  // of this chip against a known answer; the allele shoulder, measured between real one-copy
  // chromosomes and normal ones; the three dosage levels and the two widths of the ruler, each
  // pooled over cohorts of this platform; the chrX dosage drop, which separates two normalization
  // pipelines; and the ladder's own threshold with the rate it was read at, which is a validation
  // result and needs a cohort with a known answer. NONE IS A MEASURE ONE RUN CAN TAKE.
  'SLIDING_NULL_MAX_MB', 'COVERAGE_LOCAL', 'SHOULDER_LO', 'SHOULDER_HI', 'CUT_LADDER_SCORE',
  'LEVEL_ONE', 'LEVEL_ZERO', 'STEP_SAME_PROBE', 'COPY_ANCHOR_WIDTH', 'COPY_STEP_WIDTH',
  'X_DOSAGE_DROP',
  // The uniparental claim. The dim share is the fraction whose band is manufactured rather than
  // real, measured at 0.0099 against 0.0017 for the rest on arrays of this chip; the heterozygous
  // BAF window and the window width are the sweep's, and the kept-marker floor is the count below
  // which a span makes no allele claim. UNIPARENTAL_SCORE is a validation result: a threshold read
  // off a cohort of euploid controls, which one array does not hold, against a set of labels whose
  // provenance is unresolved.
  'UNI_DIM_SHARE', 'UNI_HET_LO', 'UNI_HET_HI', 'UNI_WINDOW_MARKERS', 'UNI_MIN_KEPT',
  'UNIPARENTAL_SCORE',
]

/**
 * A fact about which markers the chip carries, how its annotation names them, or which files ship
 * for it. NO ARRAY OF A RUN REPORTS ONE. A file says what it holds, which is not what the chip
 * carries, and that difference is the whole of `platform.notEnoughFile`.
 *
 * BULK_HETEROZYGOSITY IS HERE AND NOT IN RUN_MEASURABLE, which is the field this classification
 * exists to settle. It is the share of a bulk diploid's calls that are heterozygous on this chip, a
 * property of which variants the chip carries: 16.8% on Axiom, 31.0% on the CytoSNP-12 v2.1. It
 * cannot be taken from the array being judged, because that array's heterozygosity is the NUMERATOR
 * of the drop-out it feeds, so measured from the same file the drop-out is identically zero. It
 * needs a cohort of bulk adults of the chip, which one run does not hold.
 */
const CHIP_CONTENT: readonly string[] = [
  'ID_PREFIX', 'MARKERS_MIN', 'MARKERS_MAX', 'CHROM_MARKERS', 'VENDOR_CALL_RATE',
  'BULK_HETEROZYGOSITY',
  // The files that ship for a chip, the chip's printed name, and what it has not measured.
  'FOUNDER_PANEL_PATH', 'MARKER_MAP_PATH', 'PANEL_ID_MAP', 'NAME', 'NOT_VALIDATED',
]

/**
 * A quantity the arrays of one run can produce. Both members are documented that way in the module
 * that reads them, and both are already reached as a measure first and a profile field second:
 *
 * - DEFAULT_DROPOUT. `stage.ts` takes drop-out from the sample's own heterozygosity against the
 *   chip's bulk level, and `stage.dropoutFromReplicates` from replicate pairs of the run. The field
 *   is what is read where neither is available (`oneParentOrigin.ts`, where the sample's
 *   heterozygosity is unreadable). Already a run-time measure; nothing to move.
 * - DEFAULT_Q. `oneParentOrigin.ts` documents it as measured model-free from the two parents: at a
 *   marker where the loaded parent is homozygous, the OTHER parent's genotype gives the
 *   transmission probability of the lacked allele exactly. A run with both parents holds that.
 *
 * DEFAULT_Q IS THE ONE FIELD STEP D COULD STILL MOVE, AND IT DOES NOT MOVE. Its own measurement is
 * why: over 28 cross-person donor orientations on GSE148488 it runs 0.1080 to 0.1303 with a median
 * of 0.1217, which is the committed value, and technical replicates of one donor agree to 0.0033,
 * so the spread is between PEOPLE and not measurement error. A per-run measure therefore returns
 * the committed value only for the median couple, and Axiom does not come out identical. The item's
 * governing constraint is that Axiom must come out identical after every step or the step is not
 * taken, so it is not taken. See ANY-CHIP-DEF-2026-12-10-rule.md.
 */
const RUN_MEASURABLE: readonly string[] = ['DEFAULT_DROPOUT', 'DEFAULT_Q']

// ---------------------------------------------------------------- the three classes partition the profile
{
  const all = Object.keys(AXIOM)
  const placed = [...CUT_OR_RESULT, ...CHIP_CONTENT, ...RUN_MEASURABLE]
  const unplaced = all.filter((k) => !placed.includes(k))
  assert.deepEqual(unplaced, [], `profile fields in no class: ${unplaced.join(', ')}. `
    + 'Place each under the test at the head of this file before it ships.')
  const stale = placed.filter((k) => !all.includes(k))
  assert.deepEqual(stale, [], `classified names that are not profile fields: ${stale.join(', ')}`)
  const twice = placed.filter((k, i) => placed.indexOf(k) !== i)
  assert.deepEqual(twice, [], `in two classes: ${twice.join(', ')}`)
  assert.equal(placed.length, all.length)
  console.log(`${all.length} profile fields: ${CUT_OR_RESULT.length} cuts and results, `
    + `${CHIP_CONTENT.length} chip content, ${RUN_MEASURABLE.length} measurable on one run`)
}

// ---------------------------------------------------------------- a second chip measures the run-measurable fields or says it has not
// A field one run can measure is the one kind a second chip has no excuse for carrying blind, so
// each is either measured on that chip or named not validated there. Neither is silent.
{
  const cyto = cytoSnp12(new Map())
  useChip(cyto)
  try {
    for (const k of RUN_MEASURABLE) {
      const own = (cyto as Record<string, unknown>)[k] !== (AXIOM as Record<string, unknown>)[k]
      assert.ok(own || !validated(k as keyof typeof AXIOM),
        `${k} holds Axiom's value on the second chip and is not named not validated`)
    }
  } finally { useChip(AXIOM) }
}
console.log('chipMeasurable.check: ok')
