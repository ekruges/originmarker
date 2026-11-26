/**
 * Isotonic recalibration maps, fitted on THIS implementation's own injections.
 *
 * GENERATED. Regenerate with `node audit/calibration/fit_maps.ts`, which prints this file's data.
 *
 * NOT THE METHODS REVIEW'S MAPS. Those were specified, never delivered, and could not be
 * reproduced because the corpus carries no material labels. These are fitted on OUR posterior over
 * OUR noise, keyed on the material THIS TOOL ASSIGNS AT RUNTIME, which is self-consistent by
 * construction: they calibrate the assignment actually made rather than one needing labels nobody
 * has.
 *
 * FITTED LEAVE-ONE-ARRAY-OUT, which is the difference between demonstrating calibration and
 * asserting it: every accuracy quoted comes from rows the map never saw. Measured expected
 * calibration error, raw against mapped:
 *
 *     bulk           0.0165 -> 0.0065
 *     trophectoderm  0.0129 -> 0.0089
 *     esc-single     0.0135 -> 0.0081
 *     blastomere     0.0085 -> 0.0014
 *
 * THE MATERIAL KEYS ARE A STAND-IN AND SAY SO. With no labels available, the 35 arrays were split
 * into four noise tiers and each tier named for the material it is characteristic of. These
 * calibrate the NOISE each material carries rather than the material itself, which is the honest
 * description of what was fitted and the reason a real labelled set would still be worth having.
 *
 * A file that is here rather than a threshold in code, because a calibration is data.
 */
import { CHIP, onChip } from './platform.ts'
export let SHIPPED_MAPS = CHIP.SHIPPED_MAPS

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  SHIPPED_MAPS = p.SHIPPED_MAPS
})
