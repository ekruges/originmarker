/**
 * parentage - did this sample inherit a paternal genome, and which parts of one.
 *
 * The browser half of `origin.parental_origin`. It runs here rather than on the server for the
 * same reason the carrier's genotypes do: these are a family's arrays, and the terms promise
 * nothing about a family is submitted or retained. There is no endpoint to send them to.
 *
 * Three measurements, and each one's reference is derived from the data in front of it rather
 * than being a constant fitted elsewhere:
 *
 *   absence     how often the parent's obligate allele is missing, against the rate THIS
 *               sample's own noise can manufacture. Dropout only produces paternal absence by
 *               turning a heterozygous call homozygous and discarding the parent's allele, so
 *               that bound is no-call rate times heterozygous fraction, and neither alone: a
 *               homozygous genome is immune however much drops out.
 *   other parent  how often the sample carries an allele the parent cannot supply, against half
 *               the parent's own heterozygosity, which is what a second parent contributes.
 *   zygosity    how far the heterozygous B-allele band sits ABOVE the same array's own homozygous
 *               clusters, which says whether the genome carries one parental contribution or two.
 *               The LEVEL of that band is amplification quality rather than ploidy, so the
 *               baseline is read off the array in hand; see HET_BAND_EXCESS.
 *
 * The arithmetic is duplicated from the Python deliberately. NOTE, from an independent audit:
 * this docstring used to claim both sides are pinned by a shared fixture so a divergence fails a
 * test. That is not implemented. `parentage.check.ts` pins this side against measured values, and
 * `origin.py` has its own suite, but nothing compares the two, and the audit found them differing
 * on all 16 pairs it tried, including a 15-chromosome disagreement on one sample. The per-locus
 * layer IS pinned that way (`runlength.check.ts` loads the shared fixture); the parentage layer
 * is not. Do not restate the guarantee until there is a test behind it.
 */
import { CHIP, onChip } from './platform.ts'
import { MID_BAND_HI, MID_BAND_LO } from './alleleChannel.ts'
import type { Refusal } from './refusals.ts'
import type { ShareCall } from './oneParentState.ts'
import { type ProbeRow } from './ingest.ts'
import type { AlleleGain } from './gainOrigin.ts'
import type { Finding } from './abnormalities.ts'
import type { ComparisonResult } from './comparison.ts'
import { type AB } from './informativity.ts'
import type { Segment } from './segments.ts'
import type { HetCall } from './obligateHet.ts'
import type { Enrichment } from './features.ts'
import type { StageCall } from './stage.ts'
import { calibratedZ, intensityDetects, nullScale, majorityScale, median as medianExact } from './intensityNull.ts'
import { kthNumber } from './sortNumbers.ts'

/** Residual absence on clean data, from genotyping error alone. Measured at 0.03% and 0.05%. */
export let ABSENCE_ERROR_FLOOR = CHIP.ABSENCE_ERROR_FLOOR

/** How far above the explainable level an absence must sit before it is called. */
export const ABSENCE_MARGIN = 3.0

/**
 * Diploid genomes run 15-16% in the heterozygous BAF band, uniparental ones 1.3-3.4%.
 *
 * ON UNAMPLIFIED DNA ONLY, AND NOT THE ZYGOSITY BOUNDARY. Kept because other callers still read
 * it, and because it is the level a clean array shows. Zygosity is decided by HET_BAND_EXCESS,
 * which is the same band measured against the same array's own homozygous clusters; see there for
 * what a flat threshold does to amplified material.
 */
export let HET_BAND_DIPLOID = CHIP.HET_BAND_DIPLOID

/** The heterozygous allele-fraction band: a B allele frequency from HET_BAND_LO to HET_BAND_HI. */
export const HET_BAND_LO = 0.35
export const HET_BAND_HI = 0.65

/** Fewest markers a chromosome needs before its own rate, call rate or intensity median is used. */
export const CHROM_MIN_MARKERS = 200

/**
 * How far the heterozygous BAF band must sit ABOVE the same array's homozygous clusters before the
 * genome carries two parental contributions.
 *
 * THE LEVEL OF THE BAND IS NOT PLOIDY. Write H = E[2p(1-p)], the panel's expected heterozygosity,
 * about 0.169 here; r for retention, one minus dropout; B_ret for the chance a retained
 * heterozygote reads inside the band and B_hom for the chance a HOMOZYGOUS cluster does. Then
 *
 *     two parental contributions   band = H*r*B_ret + (1 - H*r)*B_hom
 *     one parental contribution    band = B_hom
 *     what separates them          H*r*(B_ret - B_hom)
 *
 * So B_hom sets the level of BOTH classes, and B_hom is amplification quality rather than ploidy.
 * A flat threshold on the band therefore fails in both directions at once, which is what the
 * corpus shows: amplified diploid material reads a median band of 0.0730, below the old 0.08 flat
 * boundary, and 316 of 726 unique arrays read as carrying one contribution, including 74 of 81
 * blastomeres, while three genuinely haploid pronuclei read 0.1806, 0.2128 and 0.2678, far above
 * it. The flat figure was measured on unamplified DNA, where B_hom is near zero and the two
 * quantities coincide.
 *
 * B_hom IS THE ONLY LEGITIMATE ADJUSTER. On a genome with one parental contribution every AB call
 * is an error, so any statistic conditioned on AB calls carries ploidy and adjusting by it is
 * circular. Mann-Whitney between the two classes: band mass at AB calls p = 1.3e-05, heterozygous
 * BAF spread p = 1.7e-05, call rate p = 0.0013, all contaminated. Band mass at HOMOZYGOUS calls
 * p = 0.63, which is the one that is clean, and it stays clean here: it runs 0.0019 to 0.1313 on
 * the two-contribution arrays against 0.0017 to 0.0289 on the one-contribution ones.
 *
 * MEASURED ON GSE148488, ploidy known from the pedigree rather than from this tool: 25 amplified
 * children of complete trios, which have both a maternal and a paternal complement by
 * construction, against the 15 pronuclei, each at one copy on every autosome. With the call-rate
 * gate the shipped code already applies,
 *
 *     flat band > 0.08      sensitivity 0.680 (17/25)   specificity 1.000 (15/15)
 *     band - B_hom > 0.05   sensitivity 0.920 (23/25)   specificity 0.933 (14/15)
 *
 * and over all 60 amplified children of complete trios, 0.767 against 0.900 against those same
 * 15 pronuclei. Six of nineteen blastomeres move from one contribution to two and none is left
 * reading one, which is the number that decides whether a single-cell workflow runs at all.
 *
 * WHERE THE FIGURE SITS. The one-contribution arrays reach 0.0440 and every two-contribution array
 * measured is at or above 0.0527, so 0.05 sits inside that gap. TWO EXCEPTIONS, both named rather
 * than excluded. GSM4774681 reads 0.0729 and is called two-contribution here: it is the array
 * whose chr1 mis-clusters at 0.130 extreme BAF under BAF_EXTREME_FLOOR, and a band read over
 * broken calls is inflated. The three pronuclei below CALL_RATE_FLOOR read 0.166 to 0.239 and are
 * not rescued by this statistic either; they are withheld by that gate, which is why it stays.
 *
 * See audit/zygosity-boundary.ts, which prints the table and runs the wrong-parent arm.
 */
export let HET_BAND_EXCESS = CHIP.HET_BAND_EXCESS

/**
 * Share of homozygous calls pinned to an exact 0 or 1 above which the file's BAF is CLAMPED and
 * its noise floor cannot be measured.
 *
 * WHY A ZERO FLOOR IS NOT THE SAME FACT AS A CLEAN ARRAY. `HET_BAND_EXCESS` subtracts the mid-band
 * mass at homozygous calls, which is this array's own smear. Reading that as zero has two causes
 * and they call for opposite handling: an array with genuinely no smear, or a BAF that cannot place
 * a homozygote mid-band at all because it saturates at the ends of its scale. The second is what a
 * cluster-file BAF does by construction, and it is not rare: it is how the format is defined.
 *
 * MEASURED, on the two platforms in hand. Publisher-normalised Affymetrix pins 0.0% of homozygous
 * calls to an endpoint and reports a floor of 0.0020 to 0.0034, so the correction has something to
 * work with. Cluster-derived Illumina pins 70.5% on single lymphoblasts, 79.5% on single sperm and
 * 85.2% on bulk blood, and reports a floor of exactly 0.0000 on all three. Treating that as a
 * clean array applied the unamplified boundary to the most heavily amplified material in the
 * series and read 23 of 23 known-haploid sperm cells as diploid.
 *
 * A continuous BAF essentially never lands on an exact endpoint, so anything above a few percent
 * already means clamping. The floor sits well clear of both measurements rather than beside either.
 */
export let BAF_CLAMPED_FLOOR = CHIP.BAF_CLAMPED_FLOOR

/**
 * How far from a parent's own heterozygosity the GENOTYPE fallback needs to be before it calls.
 *
 * WHY THIS EXISTS RATHER THAN A SINGLE SPLIT. The fallback compares the sample's heterozygosity
 * against half the loaded parent's, on the reasoning that one parental complement contributes
 * almost none and two contribute about as much as the parent has. Split at the midpoint with no
 * gap, it answers every array it is handed, including the ones where dropout has pushed a diploid
 * genome down to where a haploid one sits.
 *
 * MEASURED, as a share of the parent's heterozygosity, on material whose ploidy is known by
 * biology rather than by this tool:
 *
 *     bulk blood, diploid                 0.971
 *     single sperm cells, HAPLOID         0.322
 *     single lymphoblasts, DIPLOID        0.414
 *
 * The two amplified classes sit together at 0.32 and 0.41 with opposite true answers, so no
 * threshold placed between them means anything: a boundary at 0.45 would read the sperm right and
 * the lymphoblasts wrong for the same reason, which is dropout rather than ploidy. Bulk material
 * sits an order of magnitude clear at 0.971. Refusing the whole middle keeps the case the
 * statistic can answer and declines the case it cannot, which is the shape every other boundary
 * in this codebase already has: see HAPLOID_MAX against DIPLOID_MIN, and ONE_PARENT_HAPLOID_MAX
 * against ONE_PARENT_DIPLOID_MIN, both of which leave the gap uncalled.
 *
 * WHAT IT COSTS. Without a usable B-allele frequency, amplified material gets no zygosity call at
 * all. That is the honest reading: on the converted second platform neither channel separates
 * haploid from diploid single cells, in either direction.
 */
export const GT_FALLBACK_HAPLOID_MAX = 0.25
export const GT_FALLBACK_DIPLOID_MIN = 0.75

/**
 * Call rate below which heterozygous calls stop being trustworthy, so nothing derived from them
 * may be asserted. Natesan 2014, the only published threshold measured on amplified material,
 * and the same figure `ingest.gates` already excludes on.
 *
 * Absence is unaffected and still called: it is Mendelian, and a homozygous father must transmit
 * his allele whatever the call rate. What is withheld is ZYGOSITY, which is read from the
 * heterozygous band, and with it the androgenetic/biparental split that depends on it. Measured
 * on three isolated paternal pronuclei at 53.8%, 55.6% and 59.1% call rate: each is haploid and
 * therefore homozygous by construction, each showed an 18-27% heterozygous band that a haploid
 * genome cannot produce, and each was called biparental on the strength of it.
 *
 * READING THE BAND AGAINST THE ARRAY'S OWN HOMOZYGOUS CLUSTERS DOES NOT RESCUE THEM. The three sit
 * at 0.166, 0.192 and 0.239 above their own clusters, against a 0.05 boundary, so they would be
 * called biparental by that route too. This gate is what withholds them; see HET_BAND_EXCESS.
 */
export let CALL_RATE_FLOOR = CHIP.CALL_RATE_FLOOR

/**
 * Parent heterozygosity below which the marker set is not a polymorphic panel.
 *
 * Every rate here is calibrated on common-SNP arrays, where a parent runs 15 to 19 per cent
 * heterozygous. A whole-genome variant callset runs far lower because most of its sites are rare:
 * measured at 3.2% on a 1000 Genomes chr22 VCF, where the parent is homozygous reference at 95%
 * of markers against 75% on an array of the same chromosome. Those sites cannot show absence in
 * anyone, so they dilute the denominator and pull an unrelated pair toward a related one: the
 * same pair that reads 4.1% absence on the array reads 0.69% in the callset.
 *
 * The gap between the two populations is wide and empty, which is why a single figure can sit in
 * it. Nothing is adjusted on the strength of it; the run is annotated so the number is read
 * against the right calibration.
 */
export let PANEL_HET_FLOOR = CHIP.PANEL_HET_FLOOR

/**
 * Above this the heterozygous band is not measuring zygosity, and the noise ceiling built from
 * it bounds nothing.
 *
 * A diploid genome reads 15 to 16%. Dropout inflates that: Zuccaro A8 sits at 22.2% on a 53.0%
 * call rate and is still read correctly, present against its own father and refused against two
 * unrelated egg donors. Arrays measured at 36.9 to 43.0% are failures, and their ceilings near
 * 19% swallowed the absence of genomes they were unrelated to and reported them as present.
 *
 * The bound is on the band rather than the call rate, because the call rate does not separate
 * those two cases: A8 and the failed arrays sit within three points of each other on it.
 */
export let HET_BAND_IMPLAUSIBLE = CHIP.HET_BAND_IMPLAUSIBLE

/**
 * Coefficient of variation of the per-chromosome absence rate below which the difference is
 * UNIFORM across the genome rather than confined to part of it.
 *
 * Measured on the shipped arrays: an unrelated adult 0.112, a 50:50 blend of two unrelated
 * genomes 0.104, a degraded but true parent-offspring pair 0.762, two arrays of one person 1.106.
 * The gap between 0.11 and 0.76 is empty, which is why a single figure can sit in it.
 *
 * Uniformity alone identifies nothing: an unrelated adult and a blend are indistinguishable by it
 * (0.112 against 0.104). It becomes informative only together with WHERE the rate sits. A blend
 * lands between the present and absent expectations and stays there on every chromosome; a real
 * genome with a lost segment is patchy, with some chromosomes clean.
 *
 * TWO LIMITS ON WHAT THIS MAY BE USED FOR, both measured rather than assumed.
 *
 * It does NOT detect MOSAICISM, and must never be extended to. A blend of two whole genomes and a
 * mosaic are different objects: the blend contributes on every chromosome at a full fraction,
 * while a mosaic shifts one chromosome by the mosaic fraction. Measured against uniform artefact,
 * the separation ratio of this statistic is 0.58 at f=0.10, 0.69 at 0.20, 0.83 at 0.30, 0.99 at
 * 0.50 and 1.00 at 0.80. A ratio at or below 1 is no separation at any fraction. The 8.36 that
 * appears at f=1.00 is a whole extra genome, which is the blend case above and not a mosaic.
 *
 * The 1.106 figure is a same-individual REPLICATE, which shares the whole genome and is the
 * easiest control in the set. It is reported for completeness and carries no weight: the lower
 * edge of the gap this threshold sits in is the 0.762 degraded true pair, which does not.
 */
export let UNIFORM_CV = CHIP.UNIFORM_CV

/**
 * Fraction of a chromosome's B-allele frequencies that must sit at an extreme, outside 0.15 to
 * 0.85, before any verdict is reported for that chromosome.
 *
 * This catches array MIS-CLUSTERING, which no allelic statistic can see. When a chromosome's
 * probes cluster badly the genotype calls come back systematically wrong, absence rises to
 * something that looks exactly like a real chromosome-scale loss, and every measure built on
 * genotypes agrees with it because they are all reading the same broken calls. Only the
 * intensity-derived allelic ratio shows the cause.
 *
 * Measured across the five paternal pronuclei of GSE148488, every one a meiotic product of the
 * sperm donor and therefore present on every autosome:
 *
 *     real autosomes, all five samples, 110 chromosomes   0.752 to 0.976
 *     GSM4774681 chr1, reported ABSENT at 18.36%          0.130
 *
 * That sample's genome-wide verdict is "parent genome present" and chr1 is his son's. The gap
 * between 0.130 and 0.752 is empty by a factor of 5.8, which is why a single figure sits in it.
 *
 * A genuinely trisomic chromosome also fails this gate, since its allelic ratios cluster at a
 * third and two thirds rather than at the extremes. That is the correct outcome and not a cost:
 * gains are refused on this platform in both channels, so the alternative to withholding is a
 * wrong answer rather than a right one.
 */
export let BAF_EXTREME_FLOOR = CHIP.BAF_EXTREME_FLOOR

/**
 * How far a chromosome's allelic ratio has to sit from the rest of the genome, in standard
 * deviations, before a mosaic is reported.
 *
 * The GENOTYPE cannot see a mosaic at all below a fraction of about 0.91. A genotype call is a
 * threshold on the allelic ratio, the AB-against-BB boundary sits near 0.917, and a chromosome
 * present at fraction f has a true ratio of 1/(2-f), which does not cross that boundary until
 * f = 0.909. Below it the call does not change and the marker carries nothing, so adding markers
 * buys nothing against a structural floor. The ratio ITSELF is not thresholded and moves from the
 * first percent, which is why this reads the ratio instead.
 *
 * The contrast is INTERNAL, against the sample's own other chromosomes, and that is load-bearing
 * rather than tidy. A degraded array has a globally shifted ratio, so any absolute deviation
 * measure calls the entire genome mosaic; a contrast cannot, because the shift sits in both terms.
 *
 * Measured on four bulk diploid arrays with no mosaic anywhere, 88 chromosome observations: z runs
 * -1.65 to 5.18. Titrating a mosaic loss onto one chromosome of those same arrays, shifting the
 * observed ratio and keeping each array's own noise:
 *
 *     fraction   z across the four arrays        detected at this threshold
 *       0.15      3.4   1.1   7.9   4.0            0 of 4
 *       0.20      5.2   2.1  12.2   6.3            1 of 4
 *       0.30      9.7   4.6  22.7  12.5            3 of 4
 *       0.50     21.3  11.7  48.5  28.6            4 of 4
 *
 * So the honest floor is 0.50 for a reliable call and 0.30 for a partial one, not the 0.20 an
 * earlier estimate suggested. Array quality dominates: the same fraction reads 33.8 on one array
 * and 128.4 on another. NO FRACTION IS REPORTED. Inverting the statistic to a fraction is biased
 * low by roughly half, because the truncation that hides the mosaic from the genotype also removes
 * the most-shifted markers from the mean.
 */
export let MOSAIC_Z = CHIP.MOSAIC_Z

/**
 * Fraction of the genome's median call rate below which a chromosome is not merely noisy: it is
 * not there to be genotyped.
 *
 * A chromosome that has been lost yields no DNA, so the array reads nothing at its probes and the
 * call rate collapses. That is a GENOTYPE-level signal and needs no intensity, which matters
 * because intensity on amplified material cannot be trusted for fine copy-number work.
 *
 * Measured over 1,012 chromosome observations from 46 arrays across three experiments:
 *
 *     eleven chromosomes      0.20x to 0.41x the genome median
 *     the other 1,001         0.78x to 1.16x
 *
 * The gap is empty by a factor of 1.9. Every one of the eleven also carries a large intensity
 * shift, |log2R| of 1.59 to 2.04 against a spread of -0.79 to +0.42 on the rest, from two
 * channels that fail in unrelated ways.
 *
 * THIS CORRECTS AN EARLIER ERROR. Three of those chromosomes were previously diagnosed as array
 * mis-clustering and withheld, on the reasoning that a paternal pronucleus is its father's on
 * every autosome by construction. That reasoning was wrong: the series exists because chromosomes
 * ARE lost in these embryos, so a pronucleus can genuinely lack one. Mis-clustering and loss both
 * depress the allelic ratio, and the call rate is what separates them, because a mis-clustered
 * chromosome still calls.
 *
 * IT IS ONE OF TWO ENTRY CHANNELS, NOT THE ONLY ONE, and it was the only one for long enough to
 * cost every event that does not collapse. A chromosome at one copy still genotypes and on bulk
 * DNA it genotypes perfectly; three copies genotype better than two. Measured with this gate
 * alone: 0 of 271 constructed whole-chromosome events entered at all. The eleven above are the
 * cases where the chromosome is absent from the array, which is a subset of the cases where a copy
 * is absent from the cell. Intensity is what sees the rest, against the array's own null; see
 * intensityNull.ts.
 */
export let CALL_COLLAPSE = CHIP.CALL_COLLAPSE

/**
 * The direction of a COLLAPSED chromosome where the array has no usable null of its own.
 *
 * A fallback and nothing else. Where `intensityNull.nullScale` can be formed, which is every real
 * array measured here, direction comes from the calibrated z against that array's own chromosomes
 * and this number is never consulted. It exists for the degenerate case the calibrated route
 * refuses outright: fewer than eight measurable autosomes, or a spread of exactly zero.
 *
 * Measured on the eleven collapsed chromosomes: six sit at log2R -1.59 to -2.04 against the
 * genome and five at +1.60 to +1.95, while nothing else in 1,012 observations leaves -0.79 to
 * +0.42. So on that population it separates with a factor of two to spare.
 *
 * IT IS NOT A DETECTION THRESHOLD AND MUST NOT BECOME ONE AGAIN. Used as one it filed every gain
 * as a loss, 0 of 235 constructed, because a trisomy is log2(3/2) = 0.585 and only a four-copy
 * state clears 1.0.
 */
export let LRR_SHIFT = CHIP.LRR_SHIFT

/**
 * The smallest intensity shift that can BE a whole-chromosome copy change, in log2 ratio.
 *
 * THE CALIBRATED z IS RELATIVE AND CARRIES NO PHYSICAL SCALE. It asks whether a chromosome sits
 * further from the array's own centre than that array's other chromosomes do. On a clean array the
 * spread between chromosomes is around 0.005 log2, so a shift of 0.15 clears any z threshold
 * comfortably, and no copy state lives at 0.15. Detection needs both questions answered: is the
 * shift bigger than this array's noise, and is it big enough to be a chromosome.
 *
 * WHAT THE RELATIVE TEST ALONE DID, measured over all 137 arrays of GSE148488: 39 whole-chromosome
 * events became 43, and all four additions sat at |log2R| 0.20 to 0.33. Technical replicates say
 * what those are. GSM4472424, 25, 26 and 27 are four arrays of ONE trophectoderm biopsy and read
 * +0.174, +0.201, +0.163 and +0.168 on chr19; exactly one of the four was called a gain. In the
 * blastomere pair GSM4552427/28 the array with the SMALLER shift is the one flagged. Same DNA,
 * opposite answers, so what is being thresholded down there is the assay and not the genome.
 *
 * WHERE 0.40 COMES FROM. Three copies against two is log2(3/2) = 0.585 and one against two is
 * -1.0, so 0.585 is the smallest whole-chromosome change that exists. Amplification attenuates it
 * slightly: constructed on real arrays of this corpus a trisomy reads 0.585 on bulk, 0.559 on
 * trophectoderm and 0.615 on blastomere, and the 39 real events run |1.06| to |2.44|. The floor
 * therefore has to sit below 0.559 and above 0.33, and 0.40 is inside that with room either side.
 *
 * WHAT IT COSTS, stated rather than hidden. A trisomy present in fewer than about 64 percent of
 * cells reads under 0.40 and is not detected here, since log2(2.64/2) = 0.40. That band, 0.20 to
 * 0.40, is exactly where replicates of one biopsy disagree with each other, so a call made inside
 * it would be a coin flip wearing a parent's name. A miss gets investigated; that would not.
 *
 * IT GATES THE INTENSITY CHANNEL ONLY. A chromosome whose calls have collapsed is detected by the
 * call rate and is not asked to clear this, because a chromosome absent from the array is not
 * being measured by intensity in the first place.
 */
export let COPY_SHIFT_FLOOR = CHIP.COPY_SHIFT_FLOOR

/**
 * The same floor for a GAIN, which is a smaller event than a loss and must not be held to a loss's
 * magnitude.
 *
 * ONE ABSOLUTE FLOOR IS NOT SYMMETRIC. A lost copy is log2(1/2) = -1.0 and a third copy is
 * log2(3/2) = +0.585, so COPY_SHIFT_FLOOR at 0.40 asks 40% of a loss and 68% of a gain. The same
 * argument `segments.GAIN_SHIFT_FRACTION` already makes for a piece applies to a whole chromosome.
 *
 * WHAT THE OLD FLOOR COST, measured on the stated gains of the open corpus (17 November,
 * audit/local/gains-breaks-2026-11-17/report.txt): the real-looking third copies read 0.23 to 0.34
 * on a whole chromosome and 0.23 to 0.50 on a piece, so half the observed population sat under
 * 0.40 and all of it under the 0.585 a piece was held to.
 *
 * WHERE 0.30 COMES FROM. Measured on the whole-chromosome arm with the relative test unchanged
 * (z >= Z_CHROMOSOME): a floor of 0.30 recovers 2 stated gains and adds 0 calls on the 1,656
 * chromosomes published normal and 0 on the 1,188 chromosomes of the 72 arrays stated free of
 * variation; 0.25 recovers 3 and adds 1 on a published-normal chromosome; 0.20 recovers 3 and adds
 * 3. The requirement it answers is that nothing published normal moves, so the floor sits at the
 * lowest level measured to cost nothing rather than at the 0.234 the fraction alone would give.
 *
 * IT DOES NOT SCALE THE BULK FLOOR. COPY_SHIFT_FLOOR_BULK is 0.14 and a stated trisomy on bulk
 * material shifts 0.299 to 0.357, so the bulk arm already sits far below the event; nothing here
 * is measured on bulk and nothing here moves it.
 *
 * See audit/truth/gains-called-2026-11-18.txt, rule 2.
 */
export let COPY_SHIFT_GAIN_FLOOR = CHIP.COPY_SHIFT_GAIN_FLOOR

/**
 * The window a B-allele frequency sits in when it is OFF the two homozygous poles, so the marker
 * is showing two different alleles rather than one.
 *
 * The cut is the one the measurement used (audit/local/lab-2026-11-16/report.txt, 16 November),
 * which is wider than BAF_EXTREME_FLOOR's 0.15/0.85 because it is answering a different question:
 * that one asks whether the genotype calls can be trusted at all, this one how much of the
 * chromosome carries a second allele.
 */
export const OFF_POLE_LO = 0.2
export const OFF_POLE_HI = 0.8

/**
 * Share of the reference chromosomes' off-pole markers that a raised stretch must keep before it is
 * reported as an extra copy.
 *
 * WHY A SECOND CHANNEL AT ALL. Intensity reads one step up for two different things: a third copy
 * of a chromosome, and one homologue of it at twice the intensity. The first keeps both parents'
 * alleles, so it keeps every marker that sat off the poles; the second keeps none. Measured on the
 * array that carries eight of the nine false gains on the 72 quiet arrays: its 14 reference
 * chromosomes read 0.083 off the poles and its 8 raised chromosomes 0.013, which is one homologue,
 * and all eight read a ratio of 0.09 to 0.26 here.
 *
 * WHERE THE BAR COMES FROM. A third copy's expected ratio is about 1 and one homologue's about 0,
 * so 0.5 is the midpoint. It was fixed before any score (same report, section 1). A bar of 0.3 was
 * also looked at there and is deliberately not used: its score was seen first.
 *
 * WHAT IT COSTS, measured on the 78 gains printed on 365 open arrays: 32 go, of which 26 carry no
 * stated answer, 5 are stated gains (4 of them one blastomere whose raised chromosomes are its only
 * two-homologue ones, not third copies) and 1 is a chromosome published normal. The quiet arrays'
 * false gains go from 9 to 1.
 *
 * WHAT IT IS NOT. A copy number. Above a drop-in of about 0.17 nothing measured says what one
 * homologue reads, and on one pair of arrays of a single genome the measure points opposite ways.
 * It is therefore used only to WITHHOLD a gain, never to assert one, and refusing a claim needs
 * less than making one.
 *
 * WHERE IT CANNOT BE READ IT DOES NOT ACT, and the limits say so. A veto is not the evidence the
 * call rests on: the intensity gates are, and they are unchanged. An array whose B-allele
 * frequencies are all at the poles, which is how a cluster-file BAF is defined (BAF_CLAMPED_FLOOR),
 * gives this test no reference, and refusing its gains would be refusing them for a file format.
 *
 * IT CANNOT SEE AN ISODISOMIC THIRD COPY, and that is why it is bounded by ONE_EXTRA_COPY_MAX.
 * Three copies of the SAME homologue carry one allele and sit at the poles exactly as a doubled
 * homologue does. Nothing in the alleles separates those two; the step does, because an isodisomic
 * third copy is still one extra copy and a doubled homologue is not.
 *
 * See GAIN_HET_RATIO_MAX, which is the same guard at the other end and on a group rather than a
 * chromosome, and audit/truth/gains-called-2026-11-18.txt, rule 1.
 */
export let GAIN_OFF_POLE_MIN = CHIP.GAIN_OFF_POLE_MIN

/**
 * The intensity step up to which a raised stretch is read as ONE extra copy, so the off-pole test
 * above does not apply to it.
 *
 * WHY A BOUND AT ALL. The off-pole test asks whether a raised stretch carries two different
 * alleles. A third copy of a chromosome usually does, and an isodisomic third copy does not: three
 * copies of one homologue sit at the poles like a single homologue doubled. Vetoing every raised
 * stretch with no second allele would therefore refuse a real class of gain, isodisomic trisomy,
 * which is the mechanism behind trisomy rescue and the imprinting disorders.
 *
 * WHERE THE FIGURE COMES FROM. A third copy is log2(3/2) = 0.585 and a fourth is log2(4/2) = 1.0,
 * so the midpoint is where a step stops being closer to one extra copy than to two. It is derived
 * from the two copy states, like the 0.5 off-pole bar, and is not fitted to any score.
 *
 * WHAT IT LEAVES THE OFF-POLE TEST TO DO. The eight whole-chromosome false gains of the quiet
 * arrays sit at +0.90 to +1.12 log2 above their array's reference chromosomes, which is 3.7 to 4.3
 * copies and no single extra copy, and they carry 0.09 to 0.26 of the reference's off-pole markers.
 * Every real third copy measured in this corpus reads 0.23 to 0.50, and a trisomy constructed on
 * real arrays of it reads 0.559 to 0.615, so both populations sit clear of this bound on opposite
 * sides.
 */
export const ONE_EXTRA_COPY_MAX = (Math.log2(3) - 1 + 1) / 2

/** B-allele frequencies a stretch needs before its off-pole share is read at all. */
export const OFF_POLE_MIN_MARKERS = 200
/** Reference chromosomes needed before an off-pole share has something to be read against. */
export const OFF_POLE_MIN_REFERENCE = 4

/**
 * The off-pole share of one stretch against the reference chromosomes', and whether it keeps
 * enough of theirs to be an extra copy. NaN ratio where either side cannot be read, which
 * withholds the gain: see GAIN_OFF_POLE_MIN.
 */
export function offPoleRatio(
  stretch: { off: number; n: number }, reference: readonly number[],
): { ratio: number; centre: number; share: number } {
  const refs = reference.filter((x) => Number.isFinite(x))
  return offPoleAgainst(stretch, refs.length >= OFF_POLE_MIN_REFERENCE ? medianExact(refs) : NaN)
}

/** The same against a reference share already taken over the reference chromosomes. */
export function offPoleAgainst(
  stretch: { off: number; n: number }, centre: number,
): { ratio: number; centre: number; share: number } {
  const share = stretch.n >= OFF_POLE_MIN_MARKERS ? stretch.off / stretch.n : NaN
  return { ratio: centre > 0 ? share / centre : NaN, centre, share }
}

/**
 * Whether a raised stretch keeps the markers off the poles that an extra copy has to keep. An
 * unreadable ratio (NaN) does NOT withhold: see GAIN_OFF_POLE_MIN.
 */
export const keepsOffPole = (ratio: number): boolean => !(ratio < GAIN_OFF_POLE_MIN)

/**
 * The same floor on UNAMPLIFIED material, where the drift it guards against does not happen.
 *
 * COPY_SHIFT_FLOOR is 0.40 because four arrays of one biopsy disagree with each other by 0.33, and
 * that disagreement is an amplification artefact. Bulk DNA does not carry it. Measured on 60
 * arrays of a series stating each sample free of clinical variation, on Affymetrix CytoScan 750K:
 * the largest shift on any autosome of any of them is 0.070, the typical spread between a single
 * array's chromosomes is 0.0155, and a stated trisomy on the same chemistry shifts by 0.299 to
 * 0.357. A floor of 0.40 sits above every one of those positives, so on bulk material it refuses
 * the whole class. This is twice the largest drift measured on a normal bulk array, and less than
 * half the weakest positive.
 */
export let COPY_SHIFT_FLOOR_BULK = CHIP.COPY_SHIFT_FLOOR_BULK

/**
 * The array's own spread between chromosomes above which it is not treated as unamplified.
 *
 * COPY_SHIFT_FLOOR_BULK is for bulk DNA, and the stage inference alone cannot say which arrays
 * those are: single cells amplified by MDA read bulk heterozygosity through drop-in, land on the
 * bulk rung, and on that floor produced chromosome-scale artefacts at 0.25. Their own spread gives
 * them away. Measured as nullScale reports it, the scaled median absolute deviation of an array's
 * chromosome medians:
 *
 *     arrays                                         spread
 *     60 bulk arrays stated free of variation         0.0067 median, 0.0171 largest
 *     86 bulk arrays with a stated trisomy            0.0090 median, 0.0249 largest
 *     11 euploid single cells amplified by MDA        0.0302 smallest, 0.0842 median
 *
 * Spread alone is not the test either: an amplified blastomere of GSE186407 reads 0.0185, and an
 * MDA blood cell of GSE19247 reads 0.0194, both inside the bulk range. So the bulk floor needs
 * three things: the stage reading bulk, a bulk-level call rate, which is what separated that blood
 * cell at 0.686 from bulk arrays at 0.81 to 0.99, and this spread. The boundary sits nearer
 * the amplified side's smallest value than the bulk side's largest, but clear of both: a bulk
 * array just above it loses the smaller floor, which misses a gain, while an amplified array just
 * below it would gain one, which invents a gain.
 */
export let BULK_SPREAD_MAX = CHIP.BULK_SPREAD_MAX

/**
 * Heterozygous share of a chromosome's calls at or over which it holds no template: noise calls
 * read about two thirds heterozygous. Such a chromosome is not a copy state.
 */
export let NO_TEMPLATE_HET = CHIP.NO_TEMPLATE_HET
/** Chromosomes above the majority's group, at or over which the heterozygosity test is asked. */
export const GAIN_GROUP_MIN = 4
/**
 * Heterozygosity of the chromosomes above the majority, as a fraction of the majority's, over which
 * they are not reported as gained. A third copy lowers the share of heterozygous calls; two copies
 * over a majority at one raise it. Intensity reads both as one step up.
 */
export let GAIN_HET_RATIO_MAX = CHIP.GAIN_HET_RATIO_MAX

export type OriginClass = 'androgenetic' | 'gynogenetic' | 'biparental' | 'unclear'

/** One line per class, so the card, the table and the PDF cannot describe a call differently. */
export const GLOSS: Record<OriginClass, string> = {
  androgenetic: 'Paternal genome only. No maternal complement.',
  gynogenetic: 'No paternal contribution. Maternal in origin.',
  biparental: 'Both parents contributed.',
  unclear: 'Not separated by the available evidence.',
}
export type Verdict = 'parent_genome_present' | 'no_parental_contribution' | 'unclear'
export type Zygosity = 'diploid' | 'uniparental_homozygous' | 'unknown'

/**
 * Whether the genome is known to carry two parental contributions. True only for `diploid`.
 *
 * Gate every channel that is valid only on a two-parent genome on this, not on
 * `!zygosity.startsWith('uniparental')`, which is also true for `unknown`. `unknown` is a refusal
 * to count parental contributions, and a refused genome may be uniparental.
 */
export const knownBiparental = (z: Zygosity | string | undefined | null): boolean => z === 'diploid'
export type SpermType = 'X_bearing' | 'Y_bearing' | 'unknown'

/**
 * Pseudoautosomal boundaries, from the GRC assembly region reports.
 *
 * PAR1 and PAR2 sit on both the X and the Y and recombine between them, so a Y-bearing sperm
 * still delivers paternal PAR alleles. That makes the PAR a positive control on the very sample
 * where the rest of chrX is legitimately absent: pooled into one chrX bucket it was invisible.
 */
const PAR: Record<string, [number, number][]> = {
  GRCh37: [[60001, 2699520], [154931044, 155260560]],
  GRCh38: [[10001, 2781479], [155701383, 156030895]],
}

/** False when the assembly is undetermined: PAR1 is nearly the same address in both builds but
 *  PAR2 is not, so guessing would put ordinary chrX markers into a positive control. */
export const inPar = (pos: number, build: string | null): boolean =>
  (PAR[build ?? ''] ?? []).some(([a, b]) => pos >= a && pos <= b)

const AUTOSOME = /^(?:[1-9]|1[0-9]|2[0-2])$/
/** The strings AUTOSOME matches, so the test per marker is a lookup; anything else takes the regex. */
const AUTOSOME_NAMES = new Set(Array.from({ length: 22 }, (_, i) => String(i + 1)))
export const isAutosome = (c: string): boolean => (typeof c === 'string' ? AUTOSOME_NAMES.has(c) : AUTOSOME.test(c))

/**
 * The highest absence rate a TRUE parent-offspring pair can produce by noise alone.
 *
 * Bounds every related pair measured, and tightly: 0.13% predicted against 0.05% observed,
 * 0.18% against 0.16%, 10.4% against 9.69%. It replaces comparing against an "unrelated" rate,
 * which cannot be a constant because it depends on the ancestry the two people share and ranged
 * from 6.8% to 50% across the pairs measured.
 */
export function absenceExplainable(noCallRate: number, hetFraction: number): number {
  if (!Number.isFinite(noCallRate) || !Number.isFinite(hetFraction)) return NaN
  return Math.max(0, noCallRate) * Math.max(0, hetFraction)
}

/**
 * What a second parent contributes on the allele-the-parent-lacks axis.
 *
 * Derived, not fitted. A second parent supplies such an allele only where the first is
 * homozygous, at the sum over markers of p^2q + q^2p = pq, and the parent's own heterozygosity
 * is the sum of 2pq over those same markers. So it is exactly half of it.
 */
export const secondParentSignal = (parentHeterozygosity: number): number =>
  Number.isFinite(parentHeterozygosity) ? parentHeterozygosity / 2 : NaN

/** Running totals for one sample against one parent. Counters only: memory stays flat. */
export interface Tally {
  /** Per chromosome: [informative markers, markers missing the parent's allele]. */
  byChrom: Map<string, [number, number]>
  nonParental: number
  nonParentalDen: number
  called: number
  het: number
  markers: number
  bafInBand: number
  bafTotal: number
  /** The same band, restricted to markers called HOMOZYGOUS. This is B_hom: the rate at which
   *  this array's amplification alone puts a reading mid-band, measured where no heterozygote
   *  can contribute. See HET_BAND_EXCESS. */
  homInBand: number
  homTotal: number
  /** Homozygous calls whose B-allele frequency is EXACTLY 0 or 1. A continuous BAF essentially
   *  never lands on an endpoint, so a large share here means the file's BAF is clamped and
   *  `homInBand` cannot measure anything. See BAF_CLAMPED_FLOOR. */
  homPinned: number
  /** Per chromosome: [B-allele frequencies at an extreme, frequencies OFF the homozygous poles,
   *  frequencies read]. The first is the mis-clustering check, BAF_EXTREME_FLOOR, counted over
   *  alleleChannel.MID_BAND_LO/HI because that module derives its own expectation from the window's
   *  width and the two must not part company; the second is
   *  what says a raised chromosome carries two different alleles, GAIN_OFF_POLE_MIN. The two cuts
   *  differ (0.15/0.85 and 0.2/0.8) because they were measured apart and neither is re-derived
   *  from the other. */
  bafByChrom: Map<string, [number, number, number]>
  /** Per chromosome: [sum of |BAF - 0.5| over heterozygous calls, count]. The mosaic contrast;
   *  see MOSAIC_Z. Heterozygous calls only, because a homozygous site sits at an extreme
   *  already and its deviation says nothing about a mixture. */
  hetDevByChrom: Map<string, [number, number]>
  /** Per chromosome: [markers called, markers on the array]. A chromosome that is not there
   *  cannot be genotyped, so this is what an aneuploidy shows up in; see CALL_COLLAPSE. */
  callByChrom: Map<string, [number, number]>
  /** Per chromosome, every log2 intensity ratio read. Only the SIGN of the median is used, to
   *  tell a loss from a gain once the call rate has already said something is wrong. */
  lrrByChrom: Map<string, number[]>
  /** chrY markers the sample called, and chrY markers the parent's file carries. A Y-bearing
   *  sperm is measured from these, never inferred from an absent X. */
  yCalled: number
  yTotal: number
  /** Assembly, so the pseudoautosomal boundaries used are the right ones. GRCh37 if unknown. */
  build: string | null
  /** No parental array is loaded: the chrX row comes from call rate and intensity alone. */
  noParent?: boolean
}

export const emptyTally = (): Tally => ({
  byChrom: new Map(), nonParental: 0, nonParentalDen: 0,
  called: 0, het: 0, markers: 0, bafInBand: 0, bafTotal: 0, homInBand: 0, homTotal: 0, homPinned: 0,
  bafByChrom: new Map(),
  hetDevByChrom: new Map(), callByChrom: new Map(), lrrByChrom: new Map(),
  yCalled: 0, yTotal: 0, build: null,
})

/** One marker of the sample, against the parent's call at the same marker. */
export function tallyRow(parent: AB, row: ProbeRow, t: Tally): void {
  t.markers += 1
  // chrX is measured here alongside the autosomes so that its COPY NUMBER can be read: one X and
  // two X are what separate a male from a female and a 45,X from either, and neither is visible in
  // the genotypes. The pseudoautosomal region is left out because it is two copies in both sexes
  // and would lift a male's X median toward a female's. What the level means is decided in
  // sexChromosome.ts, against chrY; the whole-chromosome test below stays autosomal.
  // With no parent loaded no assembly is known, so both assemblies' regions are left out.
  const sexX = (row.chrom === 'X' || row.chrom === '23') && !(t.noParent && !t.build
    ? inPar(row.pos, 'GRCh37') || inPar(row.pos, 'GRCh38') : inPar(row.pos, t.build))
  if (isAutosome(row.chrom) || sexX) {
    const cc = t.callByChrom.get(row.chrom) ?? [0, 0]
    cc[1] += 1
    if (row.genotype !== 'NC') cc[0] += 1
    t.callByChrom.set(row.chrom, cc)
    if (row.log2R !== null) {
      (t.lrrByChrom.get(row.chrom) ?? t.lrrByChrom.set(row.chrom, []).get(row.chrom)!)
        .push(row.log2R)
    }
  }
  if (row.chrom === 'Y' || row.chrom === '24') {
    // Whether the SAMPLE carries a Y is a property of the sample alone, so the denominator is
    // chrY probes on its array. Gating this on the parent's own call collapsed it to zero
    // whenever the parent was female, since she calls no chrY, and a Y-bearing sample then read
    // as not Y-bearing against an oocyte donor.
    t.yTotal += 1
    if (row.genotype !== 'NC') t.yCalled += 1
  }
  // Counted BEFORE the no-call check, to match the Python: a failed genotype still has an
  // intensity reading, and a dropped heterozygote sits mid-band, which is what separates a
  // homozygous genome from a diploid one that lost calls. Excluding them moved the band from
  // 1.27% to 0.92% on a real sample, and the noise ceiling with it.
  if (row.baf !== null && isAutosome(row.chrom)) {
    const inBand = row.baf >= HET_BAND_LO && row.baf <= HET_BAND_HI
    t.bafTotal += 1
    if (inBand) t.bafInBand += 1
    // The same reading at a homozygous CALL, which is where the band's own baseline is measured.
    // Conditioning on AB instead would carry ploidy, since on a one-parent genome every AB call
    // is an error, and adjusting the band by it would be circular.
    if (row.genotype === 'AA' || row.genotype === 'BB') {
      t.homTotal += 1
      if (inBand) t.homInBand += 1
      if (row.baf === 0 || row.baf === 1) t.homPinned += 1
    }
    const b = t.bafByChrom.get(row.chrom) ?? [0, 0, 0]
    b[2] += 1
    if (row.baf < MID_BAND_LO || row.baf > MID_BAND_HI) b[0] += 1
    if (row.baf >= OFF_POLE_LO && row.baf <= OFF_POLE_HI) b[1] += 1
    t.bafByChrom.set(row.chrom, b)
    if (row.genotype === 'AB') {
      const d = t.hetDevByChrom.get(row.chrom) ?? [0, 0]
      d[0] += Math.abs(row.baf - 0.5)
      d[1] += 1
      t.hetDevByChrom.set(row.chrom, d)
    }
  }
  if (row.genotype === 'NC') return
  t.called += 1
  if (row.genotype === 'AB') t.het += 1
  if (parent === 'NC') return

  if (isAutosome(row.chrom)) {
    t.nonParentalDen += 1
    // An allele the parent does not carry at all had to come from somewhere else. This is the
    // only measure separating a parent-only genome from a biparental one: the parent's alleles
    // are present in both, so absence cannot tell them apart.
    for (const allele of row.genotype) if (!parent.includes(allele)) { t.nonParental += 1; break }
  }
  if (parent !== 'AA' && parent !== 'BB') return
  // chrX is split, because its two halves answer different questions: the pseudoautosomal region
  // is delivered by a sperm of either type, the rest only by an X-bearing one.
  const key = (row.chrom === 'X' || row.chrom === '23') && inPar(row.pos, t.build)
    ? 'X:PAR' : row.chrom
  const d = t.byChrom.get(key) ?? [0, 0]
  d[0] += 1
  if (!row.genotype.includes(parent[0])) d[1] += 1
  t.byChrom.set(key, d)
}

export interface ChromResult {
  chrom: string
  informative: number
  absent: number
  rate: number
  verdict: 'present' | 'absent' | 'expected_absent' | 'unclear'
    /** The chromosome's genotype calls are not measuring it. See BAF_EXTREME_FLOOR. */
    | 'not_measured'
  /** Fraction of this chromosome's B-allele frequencies at an extreme. The mis-clustering check. */
  bafExtreme: number
  /** Fraction of them sitting OFF the two homozygous poles: what an extra copy keeps and a doubled
   *  single homologue does not. NaN under OFF_POLE_MIN_MARKERS. See GAIN_OFF_POLE_MIN. */
  offPole: number
  /** How far this chromosome's heterozygous allelic ratio sits from the sample's own others, in
   *  standard deviations. NaN unless the sample is diploid; see MOSAIC_Z. */
  mosaicZ: number
  /** Whole-chromosome copy change, from the call rate collapsing; see CALL_COLLAPSE. */
  aneuploidy?: 'loss' | 'gain'
  /**
   * A loss whose calls are at noise: its heterozygous share of calls is at or over NO_TEMPLATE_HET.
   * The array reads no DNA signal from the chromosome, which is what both copies gone gives and
   * what a chromosome that did not amplify gives; one array cannot tell them apart. Wording only:
   * the loss is counted, scored and gated as any other.
   */
  noSignal?: boolean
  /**
   * Whether this chromosome carries one parental contribution or two, from heterozygosity at
   * markers where a parent is homozygous. See obligateHet.ts.
   *
   * PER CHROMOSOME rather than per array, because a cell can be biparental overall and
   * uniparental on part of its genome, which is the event a whole-array verdict would hide.
   * Absent when no parent made enough markers informative here.
   */
  contribution?: HetCall
  /**
   * Why `contribution` is absent, when it is. Set whenever the markers or the call rate were too
   * thin to support a call, so a reader is never left with a silent gap. See whyNotInformative.
   */
  contributionWithheld?: string
  /**
   * The parent whose copy is gone, read from the alleles alone: at markers where the parents are
   * homozygous for opposite alleles this chromosome shows one parent's allele and nothing else.
   * Set only with two bulk parental arrays on a biparental genome, and it is what sets
   * `aneuploidy` to 'loss' on a chromosome the call rate and intensity did not reach. See
   * obligateHet.SURVIVOR_MIN.
   */
  lostParent?: 'paternal' | 'maternal'
  /** The one-parent copy state, from the loaded parent and the founder panel's frequencies. See
   *  oneParentState.ts. Present where the panel carries frequencies. */
  copyState?: ShareCall
  /**
   * The alleles sit between the one-parent and two-parent boundaries with one parent's share at or
   * over obligateHet.MIXED_SHARE: a mosaic, a partial loss or noise, not separable here. Reported
   * with its counts and no parent named. Two bulk parents only.
   */
  mixed?: true
  /**
   * An extra whole chromosome, and whose, from the paternal share against the cell's own
   * biparental chromosomes with intensity as a gate. See gainOrigin.scanAlleleGains. Two bulk
   * parents only. Set on every autosome the scan judged, so a reader can see 'none' as well as
   * 'gain'; only 'gain' and 'imbalance' are events.
   */
  alleleGain?: AlleleGain
  /** Whose copy changed, where determinable. 'this' is the parent this result is scored against;
   *  'other' means their alleles survive on what is left, so the copy that went was the other
   *  parent's. Undefined where the sample carries none of this parent's genome anywhere. */
  aneuploidyParent?: 'this' | 'other'
  /** This chromosome's call rate as a fraction of the genome's median. */
  callFraction: number
  /** Median log2 intensity ratio against the genome's. Its SIGN tells a loss from a gain. */
  lrrShift: number
  /** That shift in units of the array's own autosomal spread. NaN where no null could be built. */
  lrrZ: number
  note?: string
}

/** A gain, annotated with where the extra copy came from or why that cannot be said. */
export interface GainAnnotation {
  where: string
  kind: 'whole chromosome' | 'segment'
  /** Which parent, when the cell carries both and the region has the markers for it. */
  origin: string
  /** The evidence, or the reason there is none. */
  why: string
  /** True when a direction was established. */
  called: boolean
  /**
   * Calibrated probability the named parent is right, and its band.
   *
   * Present on the two-parent channel, which is the strongest evidence this tool has and which
   * until now printed no number at all while weaker dosage calls printed one.
   */
  confidence?: number
  band?: string
}

export interface ParentageResult {
  /** Which parent this result is ABOUT. Carried rather than assumed: a run with one parent
   *  loaded can be either, and a display that assumes paternal names the wrong parent. */
  role: 'paternal' | 'maternal'
  verdict: Verdict
  originClass: OriginClass
  zygosity: Zygosity
  /** One parent loaded and the run's other arrays given: how the other parent was read off them, by
   *  draws of her (motherFromRun.ts). Indices are into the arrays given. */
  motherFromRun?: { status: string; draws: number; drawArrays: number[] }
  /**
   * Whether the operator's declared material and the array's own reading agree.
   *
   * Present on every run. When nothing was declared it records the inference agreeing with itself,
   * so a reader never has to distinguish "no declaration" from "not computed".
   */
  stageAgreement?: import('./declaredStage.ts').StageAgreement
  /**
   * Whether this sample is intact enough for the rest of the row to mean anything.
   *
   * A sample-level flag rather than a refusal: an array that failed produces an EMPTY result, which
   * looks exactly like a clean one until something says otherwise.
   */
  integrity?: import('./integrity.ts').IntegrityCall
  /**
   * One record per withheld claim: the gate that fired, its physical cause or `proxy`, the numbers
   * it fired on, and the value withheld. See refusals.ts. Present on every scored sample.
   */
  refusals?: Refusal[]
  /**
   * The cell's answer keys: drop-in, and whether its calls carry information, each read against the
   * measured parents where both are loaded and against the founder panel where one is supplied. NaN
   * where that reference is absent. See answerKeys.ts.
   */
  answerKeys?: {
    dropIn: { parents: number; panel: number }
    information: { parents: number; panel: number }
    /** How unevenly heterozygosity sits across the chromosomes: a localised excess is a genome with
     *  wrong copy numbers, a uniform one is drop-in, a mixture or a failed array. See hetSpread. */
    heterozygositySpread: number
    /** The share of decided autosomes in the one-parent copy state's commonest state: the
     *  normal-majority test copy number is gated on. NaN without a frequency panel. */
    normalFraction?: number
  }
  spermType: SpermType
  genomeRate: number
  explainable: number
  informative: number
  nonParentalRate: number
  secondParentExpected: number
  hetBand: number
  /** The same band at HOMOZYGOUS calls, which is this array's own baseline for it. Zygosity is
   *  the EXCESS of hetBand over this; see HET_BAND_EXCESS. */
  homBand: number
  /** Share of homozygous calls whose BAF is exactly 0 or 1. At or over BAF_CLAMPED_FLOOR the
   *  band is clamped and `homBand` measures nothing. */
  homPinnedRate: number
  noCallRate: number
  /** Second factor of the ceiling, beside noCallRate: a dropped call only fakes absence where
   *  the genotype was heterozygous, so the ceiling is their product plus the error floor. */
  hetFraction: number
  /** Spread of the per-chromosome rate: low is uniform, high is confined to part of the genome. */
  dispersion: number
  /** The cleanest chromosome. Near zero means some of the genome is untouched. */
  minChromRate: number
  chroms: ChromResult[]
  /**
   * AUTOSOMES THAT NEVER REACHED `chroms` AT ALL, with the reason in words.
   *
   * `chroms` is the measurement list, and a chromosome carrying under 200 informative markers is
   * excluded from it because its rate is not a measurement and would corrupt every null derived
   * from the spread of the others. Excluding it from the measurement is right; excluding it from
   * the REPORT is not, and it was being dropped with nothing recorded anywhere. A chromosome the
   * array failed to genotype is the result most worth stating plainly, and it was the one result
   * that disappeared. Populated by `scoreSample`, which holds the counts the reason quotes.
   */
  unmeasured: { chrom: string; why: string }[]
  /** The chromosomes 1 to 22 the file holds, as the count sentences name them, where it does not
   *  hold them all; unset on a whole file. Set by the page's reader: see fileScope.ts. */
  fileScope?: string
  /** What the reader says of the file itself: incomplete, lines not read, assembly undetermined. */
  fileNotices?: { key: string; headline: string; body: string }[]
  /** Chromosomes a loaded parent's file does not hold: on them the sample is read as with no parent
   *  loaded, and no row says that parent's copy is missing, present or not measured (pageSays.dropParentGaps). */
  parentNotIn?: string[]
  /** The chromosomes 1 to 22 both the sample's and the parents' files hold, where a parent's file
   *  is cut short: what a sentence on the parents' copies is scoped to. */
  parentScope?: string
  /** Where along a chromosome the parental genome is missing, rather than whether. Populated by
   *  the caller, which is the only place marker positions are in hand; see `segments.ts`. */
  /**
   * What the run can say about one named site, as `siteVerdict` reads it. Set only when the
   * operator names a site: a verdict about no particular place is not a finding.
   */
  siteVerdict?: string
  /**
   * The dosage reading at that same site, as `cutLadder` takes it: one-sided spans outward from the
   * cut, the most extreme rung either way, labelled with which of the three references found it and
   * which standardiser scaled it. Separate from `siteVerdict` because the two answer different
   * questions: that one says whether a CALLED segment can be attributed to the site, this one
   * measures the site itself whether or not anything was nominated there.
   */
  cutReading?: string
  /** Whether this material is uniparental, in words, with the limit of the truth behind it. */
  uniparental?: string
  /** How far a single array can orient that: a Y, and nothing else. Never a parent's name. */
  uniparentalOrigin?: string
  /** What this array says about the platform it came from, refusals included. */
  arrayProfile?: string
  /**
   * Every targeted site this run was asked about, with BOTH readings each.
   *
   * `siteVerdict` and `cutReading` above are the first entry's words, kept for a caller that asks
   * about one site. A caller that asks about several gets them all here, in the order it asked.
   */
  sites?: readonly import('./siteVerdict.ts').SiteReading[]
  segments: Segment[]
  /** One entry per gain found, whole-chromosome or segmental. Empty when there are no gains,
   *  which is not the same as gains with no origin: those appear here saying so. */
  gains: GainAnnotation[]
  /**
   * Which parent's copy is MISSING, for every loss called. Separate from `gains` because the two
   * read the same measurement in opposite directions: an under-represented parent is the one lost,
   * and the one that GAINED when the event is a gain. See callLossOrigin.
   */
  losses: GainAnnotation[]
  /**
   * Where the called regions sit against fragile sites, long genes and centromeres. Positional
   * only: it needs no parental genotype, and says nothing about parent of origin.
   */
  placement?: Enrichment[]
  /**
   * Per-segment call from the embryo's own event-free cells, where the run holds siblings.
   * Says whether a copy is genuinely missing rather than which parent's: naming a side needs
   * phase, and naming the parent needs an anchor. See siblingOrigin.ts.
   */
  /**
   * Per-segment origin from a SINGLE loaded parent. 'known-parent-lost' means the loaded parent's
   * copy is missing; with the sperm donor loaded that is paternal. See oneParentOrigin.ts.
   */
  /** Developmental stage inferred from this array, and the dropout its template count implies. */
  stage?: StageCall
  /**
   * Informative marker positions per chromosome, kept for the optional feature comparison.
   *
   * Held rather than recomputed because the addon runs after the array has been streamed and
   * discarded, and re-deriving these would mean reading the file a second time. They ARE the null
   * the comparison depends on: a region can only be called where markers are, so a comparison that
   * did not know where they were would report an enrichment for almost any feature.
   */
  markerPositions?: Map<string, number[]>
  /** The optional feature comparison, present only once someone has chosen to run it. */
  comparison?: ComparisonResult
  /**
   * Everything the taxonomy found, from the classes that need no parent at all.
   *
   * Kept as its own field rather than folded into `segments` because these are not segments: a
   * triploidy and a chaotic genome have no interval, and a run of homozygosity is a property of the
   * sample rather than a deviation from a null. They enter the same DISPLAY as everything else,
   * through findingToDefect, which is where a reader compares them.
   */
  findings?: Finding[]
  /**
   * Whether BOTH parents were loaded, and how many units of this embryo.
   *
   * Carried because they decide which classes are answerable at all, not merely how well. A second
   * parental array lifts uniparental heterodisomy from impossible to reachable, and a second unit
   * of the same embryo lifts the timing of a segmental change. A report that did not know these
   * would tell a user who had already supplied what it takes that the wall was still there.
   */
  twoParents?: boolean
  units?: number
  /** The page's embryo group of this sample, set with `units`. */
  embryo?: number
  /**
   * Per-change timing, present only when two or more units of THIS embryo were arrayed: one entry
   * per card row, with the rule B1 call and its reason (timing.ts). Absent on a single-unit run.
   */
  uniformity?: {
    chrom: string
    startBp: number
    endBp: number
    kind: string
    /** A whole-chromosome row: it carries no coordinates of its own. */
    whole: boolean
    mechanism: import('./timing.ts').Mechanism
    why: string
    /** The change's stretches, each read once for the embryo; more than one word where they differ. */
    stretches: import('./timing.ts').Stretch[]
    /** False on a piece printed on its scan window. */
    placed?: boolean
  }[]
  /**
   * Whether the parental array matched the role it was declared under. See parentSanity.ts: a
   * conflict withholds every named parent while leaving the events and their positions standing.
   */
  parentSanity?: import('./parentSanity.ts').ParentSanity
  /** The same, for the second parental array when one was loaded. */
  parentSanityOther?: import('./parentSanity.ts').ParentSanity
  /** Whether the array carries the loaded parent's genome at all, read before any allele call
   *  against that parent. See parentGenome.ts. */
  parentGenome?: import('./parentGenome.ts').ParentGenome
  parentGenomeOther?: import('./parentGenome.ts').ParentGenome
  /** What to tell the reader where a loaded parent's genome is not shown to be in the array. */
  parentGenomeNotices?: { headline: string; body: string }[]
  /** No parental array was loaded: no chromosome is given a parent on this result. */
  noParent?: boolean
  /**
   * Set where the run withholds every parent (a parental slot holding the wrong sex, or neither
   * loaded array carrying its genome here): the sentence each row says instead of a parent. Every
   * row, download and report line reads this one decision, made once in scoreSample.
   */
  parentWithheld?: string
  /** The autosomes that share this array's commonest copy state, which copy number is read against. */
  copyReference?: string[]
  /**
   * Gains read because another array of this run, reading as the same genome, shows the loss over the
   * same interval (sisterGain.ts). Plan item 3.1.
   *
   * Set by the page's post-pass, which is the only place holding every cell's finished calls: this
   * reading needs a sister's losses and reference chromosomes, which are results rather than inputs.
   * Absent on a run of one array, and empty where no sister shows a loss this cell reads as raised.
   */
  sisterGains?: {
    chrom: string; startBp: number; endBp: number; whole: boolean
    /** log2 above this cell's own level on its reference chromosomes, and that in units of the
     *  spread of equally long runs there. */
    shift: number; lrrZ: number
    /** How many of the cell's 5 Mb windows the interval covered. */
    windows: number
  }[]
  /** Autosomes above that state by intensity and not reported as gained. See GAIN_HET_RATIO_MAX
   *  and GAIN_OFF_POLE_MIN. */
  copyUnresolved?: string[]
  /** Median share of B-allele frequencies off the two homozygous poles over the reference
   *  chromosomes: what a raised piece's own share is read against. See GAIN_OFF_POLE_MIN. */
  copyOffPole?: number
  /** The whole-chromosome test's own null, floor and call-rate median, so a part of a chromosome can
   *  be put to the same test (scoreSample, a part-lost chromosome). */
  copyNull?: { centre: number; scale: number; units: number; floor: number; callMedian: number }
  /**
   * What the loaded parental array actually IS to this sample, measured rather than assumed. An
   * unrelated adult or a sibling in the parental slot withholds every named parent: see
   * relatedness.ts, and scoreSample for why only a decisive verdict withholds.
   */
  relationship?: {
    verdict: string
    oppositeHomRate: number
    oppositeHomMarkers: number
    windowSpread: number
    windows: number
  }
  oneParent?: {
    where: string
    verdict: string
    posterior: number
    /** Capped at B: the channel's failure mode is dropout, which is the same event as the
     *  observation, so no quantity of markers earns the top band. */
    band?: string
    markers: number
    exclusive: number
    why: string
    /**
     * Set when BOTH parental arrays were loaded, in which case `verdict` is a BothParentsVerdict
     * and the parent is on the row rather than derivable from the verdict and a role. Resolve
     * either shape with `mendelParent`, never with `parentNamed` alone.
     */
    twoParents?: boolean
    /** The parent whose copy is missing. Two-parent rows only. */
    parent?: 'paternal' | 'maternal' | null
    /** Whether the other array independently pointed at the same parent, by the weak direction. */
    corroborated?: boolean
  }[]
  /**
   * Whole-chromosome origin, read from ALLELE DOSAGE rather than genotypes.
   *
   * Separate from `oneParent` because the two answer the same question from different channels and
   * are not interchangeable. A whole chromosome is detected by the collapse of its genotype call
   * rate, so the genotype channel has no evidence left on exactly those events; dosage is read
   * whether or not a genotype is emitted. Keyed by `chrN` rather than by an interval, since the
   * unit here is the whole chromosome.
   */
  dosageCalls?: {
    where: string
    verdict: string
    /**
     * Calibrated confidence in the named parent, and its band.
     *
     * Carried through to the report and the PDF because a parent printed WITHOUT a number reads as
     * certain, and on amplified material most are not: band A measures 0.995 and band D 0.62.
     */
    confidence?: number
    band?: string
    limitedBy?: string
    uncalibrated?: boolean
    /** The copy-number class, resolved separately from the origin and usually not resolved. */
    classVerdict?: string
    classWhy?: string
    /** The untransmitted-haplotype channel: a DISJOINT marker set, every member informative by
     *  construction, and the only channel giving a single blastomere a defined floor. */
    untransmittedMarkers?: number
    untransmittedAmbiguous?: number
    untransmittedShare?: number
    /** Readings contradicting their own genotype call, a per-array error rate needing no truth. */
    untransmittedImpossible?: number
    /** Trisomy mechanism from band occupancy. BPH positively, SPH only by exclusion. */
    mechanism?: string
    mechanismWhy?: string
    /** Self-referenced centroid shift. Positive means the loaded parent's copy is short. */
    shift: number
    z: number
    /** Mosaic fraction the shift implies, via f = 4d/(1+2d). */
    impliedF: number
    /** Markers in the central window, the only denominator that carries the signal. */
    window: number
    markers: number
    material: string
    /** Smallest fraction this material and width could detect. NaN where none could. */
    floor: number
    why: string
  }[]
  siblingCalls?: {
    where: string
    hypothesis: string
    posterior: number
    markers: number
    phi: number
    why: string
  }[]
  notes: string[]
  limits: string[]
  /** One X or two, and what that is, from sexChromosome.ts. */
  sexChromosome?: import('./sexChromosome.ts').SexChromosomeCall
  /** With no parent: whether two copies are shown, which the printed sex follows. */
  sexMaterial?: import('./sexMaterial.ts').SexMaterial
}

/** Turn the tallies into the three axes and the class they imply. */
/**
 * THE CLASS A SAMPLE WITH ONE PARENTAL GENOME HAS, from the loaded role and whether that parent is
 * the one present. One allele per locus: if those alleles are the parent's there is no room for a
 * second complement, so this settles the class without consulting the narrower axis.
 *
 * Exported because zygosity is not final when `classify` returns. `scoreSample` reads it again from
 * the alleles, which drop-in does not fill and allele dropout does not empty, and the class has to
 * come from the same read the operator is shown. A class decided from a value that no longer exists
 * is the defect CLASS-FOLLOWS-ZYGOSITY-2026-12-10-rule.md measures: on a pronucleus with heavy
 * drop-in the band read is withheld, every branch below misses, and the class fell through to
 * `unclear` while the report printed a confident zygosity beside it.
 *
 * An absent role reads as maternal, which is what the two inline expressions this replaces did.
 */
export function uniparentalClass(
  role: 'paternal' | 'maternal' | undefined, present: boolean, verdict: Verdict,
): OriginClass {
  const onlyLoaded: OriginClass = role === 'paternal' ? 'androgenetic' : 'gynogenetic'
  const onlyOther: OriginClass = role === 'paternal' ? 'gynogenetic' : 'androgenetic'
  return present ? onlyLoaded : verdict === 'no_parental_contribution' ? onlyOther : 'unclear'
}

export function classify(
  t: Tally,
  parentHeterozygosity: number,
  opts: {
    role?: 'paternal' | 'maternal'; spuriousAbsence?: number
    /**
     * Whether the parental file is a reconstruction rather than a measurement. Changes only which
     * diagnosis is printed when its heterozygosity reads zero, never a threshold: see the
     * reconstruction branch below.
     */
    inferredParent?: boolean
    /**
     * Whether the stage inference reads this material as bulk. Necessary for the bulk magnitude
     * floor, not sufficient: see BULK_SPREAD_MAX. Unset is treated as amplified.
     */
    bulk?: boolean
    /**
     * This array's drop-in, on the parents' scale, read against the founder panel (answerKeys.ts).
     * Drop-in puts heterozygous calls at intermediate BAF, so it fills the band on its own: where it
     * reaches HET_BAND_EXCESS the band cannot say one contribution or two. Supplied, it replaces the
     * call-rate floor, which stood in for it.
     */
    dropIn?: number
    /** The sample's chrY reading (sexing.ts sexCall). Unset: chrY calls alone, for tallies built
     *  without a sex tally. */
    yBearing?: boolean | null
  } = {},
): ParentageResult {
  const role = opts.role ?? 'paternal'
  const notes: string[] = []
  const limits: string[] = []

  let nTot = 0
  let aTot = 0
  for (const [c, [n, a]] of t.byChrom) if (isAutosome(c) && n >= CHROM_MIN_MARKERS) { nTot += n; aTot += a }
  const genomeRate = nTot ? aTot / nTot : NaN
  const noCallRate = t.markers ? 1 - t.called / t.markers : NaN
  const hetBand = t.bafTotal ? t.bafInBand / t.bafTotal : NaN
  const homBand = t.homTotal ? t.homInBand / t.homTotal : NaN
  // Whether homBand measured a floor or merely failed to. See BAF_CLAMPED_FLOOR.
  const homPinnedRate = t.homTotal ? t.homPinned / t.homTotal : NaN
  const bafClamped = homPinnedRate >= BAF_CLAMPED_FLOOR
  const gtHet = t.called ? t.het / t.called : NaN
  const hetFraction = Number.isFinite(hetBand) ? hetBand : gtHet
  // A measured parental array contributes no absence of its own, so the ceiling is the sample's
  // noise alone. A RECONSTRUCTED reference does: at a contaminated marker the parent is really
  // heterozygous and a haploid product carries the other allele half the time, which reads as an
  // opposite homozygote through no fault of the sample. That floor is known rather than guessed
  // (`Reference.spuriousAbsence`), and leaving it out judges every true product against a ceiling
  // roughly its own size, so true products read unclear. Diploid samples need no such term and
  // pass nothing: their added absence carries a second factor of the maternal allele frequency,
  // and the diploid path is calibrated to 3.37x against 3.35x on the real array without it.
  const explainable = absenceExplainable(noCallRate, hetFraction) + ABSENCE_ERROR_FLOOR
    + (Number.isFinite(opts.spuriousAbsence ?? 0) ? opts.spuriousAbsence ?? 0 : 0)
  const nonParentalRate = t.nonParentalDen ? t.nonParental / t.nonParentalDen : NaN
  // The axis is DERIVED from the parent's own heterozygosity, so a parent showing none cannot
  // supply it. A genotype reconstructed from haploid meiotic products is homozygous everywhere
  // by construction, which drives the expectation to zero and makes any nonzero rate read as
  // biparental on no evidence. Withholding it routes to the existing unclear branch.
  const secondParentExpected =
    Number.isFinite(parentHeterozygosity) && parentHeterozygosity >= PANEL_HET_FLOOR
      ? secondParentSignal(parentHeterozygosity) : NaN

  // A RECONSTRUCTION AT EXACTLY ZERO IS A DIFFERENT DIAGNOSIS FROM A MONOMORPHIC PANEL, and the
  // message below sent the reader after the wrong one. A genotype rebuilt from haploid products
  // is homozygous at every marker by construction, so it reads 0.0% however good it is; a
  // variant callset reads a few per cent because its sites are rare. Telling the operator to
  // restrict their file to common variants is sound advice for the second and useless for the
  // first, where the figure exists and is simply not in the file. The guard itself is unchanged:
  // the axis genuinely cannot be supplied from these genotypes.
  const reconstructionAtZero = Number.isFinite(parentHeterozygosity)
    && parentHeterozygosity === 0 && opts.inferredParent === true
  if (reconstructionAtZero) {
    limits.push(
      'The parental file is a reconstructed reference and reads 0.0% heterozygous, which is what '
      + 'a genotype rebuilt from haploid products reads by construction rather than a property of '
      + 'the panel. The axis separating one parental contribution from two is derived from the '
      + "parent's own heterozygosity, so it is withheld here and the genome is not split into "
      + 'uniparental or biparental. THE FIGURE EXISTS: the reconstruction estimated it from '
      + 'disagreement among the products and wrote it to the file banner. A reader of that '
      + 'banner recovers this axis; absence is unaffected either way.',
    )
  } else if (Number.isFinite(parentHeterozygosity) && parentHeterozygosity < PANEL_HET_FLOOR) {
    limits.push(
      `The parent is heterozygous at ${pct(parentHeterozygosity, 1)} of called autosomal markers. `
      + 'Every rate here is calibrated on common-SNP arrays, where that figure runs 15 to 19%. A '
      + 'marker set this monomorphic is a whole-genome variant callset rather than a polymorphic '
      + 'panel: most of its sites are rare, they cannot show absence in anyone, and they dilute '
      + 'the denominator. Related and unrelated pairs move closer together, so a call here is '
      + 'weaker than the same call on an array and an unrelated pair may read as unclear. '
      + 'Restrict such a file to common variants before relying on it.',
    )
  }

  // The gate `ingest.gates` already applies, applied to the two axes that depend on it: below
  // this call rate the heterozygous band is artefact, so zygosity is withheld, and the noise
  // ceiling grows large enough that "under the ceiling" stops meaning "related".
  const callRate = t.markers ? t.called / t.markers : NaN
  // DROP-IN, WHERE IT IS MEASURED, IS WHAT FILLS THE BAND. The three pronuclei the call-rate floor
  // was set on are the three of GSE148488 with the heaviest drop-in, 0.18 to 0.26, and their band
  // excess, 0.166 to 0.239, is that drop-in. The call rate stands in only where nothing measured it.
  const dropInMeasured = opts.dropIn !== undefined && Number.isFinite(opts.dropIn)
  const hetUsable = dropInMeasured ? (opts.dropIn as number) < HET_BAND_EXCESS
    : !Number.isFinite(callRate) || callRate >= CALL_RATE_FLOOR

  let verdict: Verdict
  if (Number.isFinite(hetBand) && hetBand > HET_BAND_IMPLAUSIBLE) {
    verdict = 'unclear'
    limits.push(
      `The heterozygous band is ${pct(hetBand, 1)}. A diploid genome reads 15 to 16% and dropout `
      + `inflates that into the high twenties, so ${pct(HET_BAND_IMPLAUSIBLE, 0)} is above `
      + 'anything a real genome produces: this array has failed rather than merely degraded. The '
      + 'band is one of the two factors in the noise ceiling, so the ceiling here bounds nothing '
      + 'and neither presence nor absence is reported. Repeat the array.',
    )
  } else if (!nTot) {
    verdict = 'unclear'
    limits.push('No markers where the parent is homozygous and the sample is called.')
  } else if (!Number.isFinite(explainable)) {
    verdict = 'unclear'
    limits.push('Sample quality could not be measured, so there is no bound on noise-driven '
      + 'absence and no call is made.')
  } else if (genomeRate <= explainable) {
    verdict = 'parent_genome_present'
  } else if (genomeRate >= explainable * ABSENCE_MARGIN) {
    verdict = 'no_parental_contribution'
  } else {
    verdict = 'unclear'
    limits.push(
      `Absence of ${pct(genomeRate)} sits between what this sample's own noise can explain `
      + `(${pct(explainable)}) and ${ABSENCE_MARGIN}x that. A noisy diploid sample can reach the `
      + 'unrelated range against its own parent, so this is left uncalled rather than guessed. '
      + 'The other parent\'s array would measure dropout directly and settle it.',
    )
  }

  let zygosity: Zygosity = 'unknown'
  if (!hetUsable && dropInMeasured) {
    limits.push(
      `Drop-in of ${pct(opts.dropIn as number, 1)}, at markers where this array cannot be `
      + 'heterozygous, puts heterozygous calls in the band by itself, at or over the '
      + `${pct(HET_BAND_EXCESS, 0)} excess that separates one parental contribution from two. `
      + 'Zygosity is not read from the band here.'
      + (t.noParent ? '' : ' The presence or absence of this parent\'s contribution is unaffected: that is '
        + 'Mendelian and does not rest on heterozygous calls.'),
    )
  } else if (!hetUsable) {
    limits.push(
      `Call rate ${pct(callRate, 1)} is below ${pct(CALL_RATE_FLOOR, 0)}, where erroneous `
      + 'heterozygous calls become common. Zygosity is read from the heterozygous band, so it is '
      + 'not reported here and the genome cannot be separated into uniparental or biparental.'
      + (t.noParent ? '' : ' The presence or absence of this parent\'s contribution is unaffected: that is '
        + 'Mendelian and does not rest on heterozygous calls.'),
    )
  } else if (Number.isFinite(hetBand) && homBand > 0) {
    // Against this array's own homozygous clusters, never against a flat level: B_hom sets where
    // BOTH classes sit, so the level of the band is amplification quality and only the EXCESS
    // over it is a second parental contribution. See HET_BAND_EXCESS.
    zygosity = hetBand - homBand > HET_BAND_EXCESS ? 'diploid' : 'uniparental_homozygous'
  } else if (Number.isFinite(hetBand) && !bafClamped) {
    // No homozygous call anywhere reads mid-band AND the BAF could have put one there, so this
    // array has no amplification smear to correct for and the unamplified boundary is the one
    // calibrated on exactly that material. Every amplified array measured here sits at 0.0017 to
    // 0.1313 instead.
    zygosity = hetBand > HET_BAND_DIPLOID ? 'diploid' : 'uniparental_homozygous'
  } else if (Number.isFinite(gtHet) && Number.isFinite(parentHeterozygosity)
    && parentHeterozygosity > 0) {
    // A RATIO AGAINST THE PARENT'S OWN HETEROZYGOSITY, with the middle refused. See
    // GT_FALLBACK_HAPLOID_MAX: dropout moves a diploid genome down into the range a haploid one
    // occupies, so an answer from the middle of this range is about amplification, not ploidy.
    const share = gtHet / parentHeterozygosity
    if (share <= GT_FALLBACK_HAPLOID_MAX) zygosity = 'uniparental_homozygous'
    else if (share >= GT_FALLBACK_DIPLOID_MIN) zygosity = 'diploid'
    else {
      limits.push(
        `Genotype heterozygosity is ${pct(share, 0)} of the loaded parent's, between the `
        + `${pct(GT_FALLBACK_HAPLOID_MAX, 0)} and ${pct(GT_FALLBACK_DIPLOID_MIN, 0)} this measure `
        + 'separates on. Dropout moves a two-parent genome down into the range a one-parent '
        + 'genome occupies, so a call from here would be about amplification rather than ploidy. '
        + 'Zygosity is left unreported.',
      )
    }
    limits.push(bafClamped
      // A CLAMPED BAF IS THE SAME SITUATION AS NO BAF, and saying so is the whole point: the
      // band is present, unusable, and indistinguishable from a clean array by its level alone.
      ? `${pct(homPinnedRate, 1)} of homozygous calls carry a B-allele frequency of exactly 0 `
        + `or 1, at or over the ${pct(BAF_CLAMPED_FLOOR, 0)} where the values are clamped rather `
        + 'than measured. The heterozygous band cannot be corrected against a baseline that '
        + 'cannot be observed, so zygosity comes from genotype heterozygosity instead, which is '
        + 'the weaker of the two measures. A file exported with continuous B-allele frequencies '
        + 'would be read on the stronger one.'
      : 'No B-allele frequencies in this file, so zygosity comes from genotype '
        + 'heterozygosity rather than the BAF band. That is the weaker of the two measures.')
  }

  const present = verdict === 'parent_genome_present'
  /**
   * WHICH CLASS "THE LOADED PARENT'S GENOME AND NOTHING ELSE" IS DEPENDS ON WHO WAS LOADED.
   *
   * These three lines used to hardcode `androgenetic` for a genome that carried the loaded
   * parent's alleles and `gynogenetic` for one that did not, which is only correct when the loaded
   * parent is the father. Every surface of this tool supports loading the mother alone, and says
   * so: "either parent alone is enough, nothing below this line is paternal except the label it is
   * given". The label was the part that never followed.
   *
   * Measured on the seven maternal pronuclei of GSE148488, each resolved to egg donor B by linkage
   * and loaded under its true maternal role: all seven were reported ANDROGENETIC. They are
   * gynogenetic, and the word an operator reads is the whole answer for a zygote-stage genome. The
   * eight paternal pronuclei were right for the wrong reason, since the hardcoded class happened to
   * match.
   */
  const onlyLoaded: OriginClass = role === 'paternal' ? 'androgenetic' : 'gynogenetic'
  const onlyOther: OriginClass = role === 'paternal' ? 'gynogenetic' : 'androgenetic'
  const otherRole = role === 'paternal' ? 'maternal' : 'paternal'
  let originClass: OriginClass
  if (zygosity === 'uniparental_homozygous') {
    // One allele per locus. If those alleles are the parent's there is no room for a second
    // complement, so this settles it without consulting the narrower axis.
    originClass = uniparentalClass(role, present, verdict)
  } else if (zygosity === 'diploid' && present) {
    /**
     * A BOUNDARY BETWEEN TWO HYPOTHESES BELONGS BETWEEN THEM, NOT ON ONE OF THEM.
     *
     * This test used to read `nonParentalRate > secondParentExpected`, which calls a sample
     * biparental only where it comes in ABOVE ITS OWN EXPECTATION under that very hypothesis. A
     * true biparental conceptus therefore failed about half the time, on nothing but which side of
     * its mean it landed. secondParentSignal is not the problem and is untouched: h/2 is derived
     * from allele frequencies with nothing fitted, and it is exactly what a biparental conceptus
     * produces.
     *
     * Measured on GSE93353 P030, a normal pregnancy: the father's autosomal heterozygosity is
     * 0.178890, so the expectation is 0.089445, and the placenta's observed rate is 0.088965. The
     * class printed was ANDROGENETIC, decided by 0.54%. At the 18,948 markers where the parents are
     * opposite homozygotes, where a biparental child must be heterozygous and nothing else, that
     * placenta is heterozygous at 18,927 of them. The cord reads 18,928 of 18,949.
     *
     * No accuracy figure could have caught it. The uniparental material in the validation set is
     * dissected pronuclei and single cells, whose non-parental rate sits near the genotyping error
     * rate, nowhere near h/2. A normal biparental BULK conceptus sits exactly on the old boundary,
     * because that boundary was its mean, and the validation set holds no such material.
     *
     * So both hypotheses are stated and the count says which it favours, by binomial
     * log-likelihood, which has no free constant:
     *   biparental            a second parent contributes wherever this one is homozygous, h/2
     *   one parent's genome   no second parent, so only a miscall can do it, CHIP.GENOTYPE_ERROR
     * The 10:1 factor is the one convention here and it is stated in
     * web/src/BIPARENTAL-BOUNDARY-2026-12-10-rule.md before any of this was measured.
     *
     * WHERE THE GENOTYPE ERROR RATE IS ZERO THE COMPARISON CANNOT BE MADE. A rate of zero assigns
     * probability zero to any non-parental allele at all, so the ratio is infinite on one
     * observation and says nothing. That is withheld rather than resolved.
     */
    const pOne = CHIP.GENOTYPE_ERROR
    const n = t.nonParentalDen
    const k = t.nonParental
    const logLik = (q: number): number => k * Math.log(q) + (n - k) * Math.log(1 - q)
    const comparable = Number.isFinite(secondParentExpected) && secondParentExpected > 0
      && secondParentExpected < 1 && pOne > 0 && pOne < secondParentExpected && n > 0
    const favoursBiparental = comparable ? logLik(secondParentExpected) - logLik(pOne) : NaN
    if (!Number.isFinite(secondParentExpected)) originClass = 'unclear'
    else if (!comparable) {
      originClass = 'unclear'
      limits.push(
        `Carrying ${pct(nonParentalRate)} alleles the parent lacks, against the `
        + `${pct(secondParentExpected)} a second parent would contribute. Separating a two-parent `
        + 'genome from a one-parent one needs a rate for the one-parent case too, which is this '
        + `chip's genotype error rate, and that is ${pOne === 0 ? 'measured as zero on this chip'
          : 'not usable here'}. A rate of zero makes any single allele the parent lacks infinitely `
        + 'unlikely under one parent, which decides the class on one marker, so the class is not '
        + 'reported. Whether this parent contributed at all is unaffected: that is Mendelian.',
      )
    } else if (favoursBiparental >= Math.LN10) originClass = 'biparental'
    else if (favoursBiparental <= -Math.LN10) {
      originClass = onlyLoaded
      notes.push(
        `Diploid but carrying ${pct(nonParentalRate)} alleles the parent lacks, below the `
        + `${pct(secondParentExpected)} a second parent would contribute. Consistent with a `
        + 'parent-only genome that is heterozygous rather than duplicated, meaning '
        + `${role === 'paternal' ? 'two sperm' : 'two eggs'}.`,
      )
    } else {
      originClass = 'unclear'
      limits.push(
        `Carrying ${pct(nonParentalRate)} alleles the parent lacks. A second parent would `
        + `contribute ${pct(secondParentExpected)} and a ${role === 'paternal' ? 'two-sperm'
          : 'two-egg'} genome ${pct(pOne)}, and this count does not favour either by the ten to one `
        + 'this measure reports on, so the genome is not separated into two parents or one. '
        + 'Whether this parent contributed at all is unaffected: that is Mendelian and does not '
        + 'rest on this rate.',
      )
    }
    // THE MARGIN IS PRINTED WHATEVER THE CLASS. The old hedge went to `notes`, which the CLI's
    // origin output does not print, so an operator reading `androgenetic` could not learn it was
    // decided by half a per cent. Bar E4 of the rule file.
    if (comparable) {
      limits.push(
        `How the genome was separated: ${k.toLocaleString("en-US")} of ${n.toLocaleString("en-US")} called autosomal markers carry an `
        + `allele this parent lacks, a rate of ${pct(nonParentalRate)}. Two parents predict `
        + `${pct(secondParentExpected)}, half this parent's own ${pct(2 * secondParentExpected)} `
        + `heterozygosity; one parent predicts this chip's ${pct(pOne)} genotype error rate. The `
        + `count favours ${favoursBiparental >= 0 ? 'two parents' : 'one'} by `
        + `${Math.abs(favoursBiparental / Math.LN10).toFixed(1)} orders of magnitude, and ten to `
        + 'one either way is what this measure reports on.',
      )
    }
  } else if (verdict === 'no_parental_contribution') {
    originClass = onlyOther
  } else {
    originClass = 'unclear'
  }

  // The mosaic contrast, per chromosome against the sample's own others. Only meaningful on a
  // DIPLOID sample: a uniparental genome is homozygous by construction, so it has no heterozygous
  // sites for a mixture to shift and any deviation there is artefact.
  const hetDev = new Map<string, number>()
  for (const [c, [sum, n]] of t.hetDevByChrom) {
    if (isAutosome(c) && n >= 500) hetDev.set(c, sum / n)
  }
  const mosaicZ = new Map<string, number>()
  if (zygosity === 'diploid' && hetDev.size >= 4) {
    for (const [c, v] of hetDev) {
      const others = [...hetDev].filter(([x]) => x !== c).map(([, y]) => y)
      const mu = others.reduce((a, b) => a + b, 0) / others.length
      const sd = Math.sqrt(others.reduce((a, b) => a + (b - mu) ** 2, 0) / (others.length - 1))
      if (sd > 0) mosaicZ.set(c, (v - mu) / sd)
    }
  }

  // Aneuploidy, on TWO channels, because neither one sees the whole class.
  //
  // The call rate sees a chromosome that is GONE: it yields no DNA, so it cannot be genotyped and
  // it collapses here while its allelic statistics only look noisy. It sees nothing else. A
  // chromosome at one copy still genotypes, and on bulk DNA it genotypes perfectly, so a call-rate
  // gate alone found 0 of 271 constructed whole-chromosome events. Three copies genotype better
  // still. The easiest material was the most affected.
  //
  // Intensity sees both, and it is the array's own null that makes it usable: a region is compared
  // against the spread of that array's own 22 chromosome units, at the measured threshold for a
  // whole chromosome. See intensityNull.ts, and audit/intensity-null-truenegatives.ts for the
  // 0.0152 false-positive rate this carries on chromosomes that are event-free by construction.
  // Computed before the per-chromosome verdicts because it changes what they may say.
  const callPerChrom = new Map<string, number>()
  for (const [c, [k, n]] of t.callByChrom) if (n >= CHROM_MIN_MARKERS) callPerChrom.set(c, k / n)
  // The reference is AUTOSOMAL. chrX is measured with the rest so that its own copy number can be
  // read, but a sample carrying one of it would drag the median every other chromosome's call
  // fraction and intensity are measured against.
  const callSorted = [...callPerChrom].filter(([c]) => isAutosome(c))
    .map(([, v]) => v).sort((x, y) => x - y)
  const callMedian = callSorted.length ? callSorted[callSorted.length >> 1] : NaN
  const medianOf = (xs: number[]): number => {
    if (!xs.length) return NaN
    return kthNumber(xs, xs.length >> 1)
  }
  // One unit per autosome, which is the null a WHOLE-chromosome test must be read against. A
  // window-level null is finer but a whole-chromosome event contaminates every window on that
  // chromosome at once, so it would be measuring the event against itself.
  const chromLrr = new Map<string, number>()
  for (const [c, xs] of t.lrrByChrom) {
    if (xs.length >= CHROM_MIN_MARKERS) chromLrr.set(c, medianOf(xs))
  }
  // THE NULL IS AUTOSOMAL. A sex chromosome sits at its own copy level in a normal sample, so
  // including chrX would widen the spread this measures events against by a whole copy on half
  // of all samples. chrX is still measured above, and read by sexChromosome.ts, which knows what
  // level to expect it at; it is kept out of the whole-chromosome test below for the same reason.
  // The null is taken among the chromosomes sharing the commonest copy state, chromosomes with no
  // template left out; with fewer than eight left, over every autosome.
  const hetShare = (c: string): number => {
    const called = t.callByChrom.get(c)?.[0] ?? 0
    return called ? (t.hetDevByChrom.get(c)?.[1] ?? 0) / called : NaN
  }
  // The share of a chromosome's B-allele frequencies sitting OFF the two homozygous poles, which is
  // what an extra copy keeps and a doubled single homologue does not. See GAIN_OFF_POLE_MIN.
  const offPoleOf = (c: string): { off: number; n: number } => {
    const b = t.bafByChrom.get(c) ?? t.bafByChrom.get(c.replace(':PAR', '')) ?? [0, 0, 0]
    return { off: b[1], n: b[2] }
  }
  const offPoleShare = (c: string): number => {
    const { off, n } = offPoleOf(c)
    return n >= OFF_POLE_MIN_MARKERS ? off / n : NaN
  }
  const autosomeLrr = [...chromLrr].filter(([c]) => isAutosome(c))
  const withTemplate = autosomeLrr.filter(([c]) => !(hetShare(c) >= NO_TEMPLATE_HET))
  const lrrNull = withTemplate.length >= 8
    ? majorityScale(withTemplate.map(([, v]) => v))
    : { ...nullScale(autosomeLrr.map(([, v]) => v)), lo: -Infinity, hi: Infinity }
  const aneuploidy = new Map<string, 'loss' | 'gain'>()
  const callFrac = new Map<string, number>()
  const lrrShift = new Map<string, number>()
  const lrrZ = new Map<string, number>()
  for (const [c, r] of callPerChrom) {
    const frac = callMedian > 0 ? r / callMedian : NaN
    callFrac.set(c, frac)
    const med = chromLrr.get(c)
    // From lrrNull.centre, the origin calibratedZ uses, so both gates measure one distance. A
    // marker-pooled median would weight large chromosomes, and an aneuploid one would pull the
    // centre toward itself.
    lrrShift.set(c, (med ?? NaN) - lrrNull.centre)
    const z = med === undefined ? undefined : calibratedZ(med, lrrNull)
    if (z !== undefined) lrrZ.set(c, z)
    // BOTH questions, not one. The z says the shift is bigger than this array's own noise; the
    // floor says it is big enough to be a chromosome. The z alone added four events to the corpus
    // at |log2R| 0.20 to 0.33, where no copy state exists and where four arrays of one biopsy
    // disagree with each other. See COPY_SHIFT_FLOOR.
    const shift = lrrShift.get(c) as number
    // The magnitude gate this array earns: the bulk floor only on material the stage reads as bulk
    // AND whose own spread says it was not amplified. See BULK_SPREAD_MAX.
    const floor = opts.bulk === true && lrrNull.scale < BULK_SPREAD_MAX
      ? COPY_SHIFT_FLOOR_BULK : COPY_SHIFT_FLOOR
    // AND THE SMALLER ONE UPWARD. A third copy is 0.585 of a lost copy's magnitude, so one floor
    // for both directions asks 1.71x as much of a gain. The gain floor never raises a bar: on bulk
    // material, where the floor is already 0.14, it leaves it alone. See COPY_SHIFT_GAIN_FLOOR.
    const need = shift > 0 ? Math.min(floor, COPY_SHIFT_GAIN_FLOOR) : floor
    // AUTOSOMES ONLY, AND THAT IS BOTH GATES. One X is the normal state of half of all samples and
    // no X at all is the normal state of a Y-bearing sperm, so on chrX the same shift and the same
    // collapsed call rate that are events on an autosome are ordinary sex determination. The
    // measurements above are still taken and still reported; what they MEAN is decided against
    // chrY in sexChromosome.ts. Reporting a lost chrX from here named a loss on every Y-bearing
    // product.
    if (!isAutosome(c)) continue
    const byIntensity = intensityDetects(z, true)
      && Number.isFinite(shift) && Math.abs(shift) >= need
    if (!(frac < CALL_COLLAPSE) && !byIntensity) continue
    // Which way it went. A GAIN is asserted where the intensity cleared BOTH gates and points
    // upward. The magnitude gate is COPY_SHIFT_FLOOR at 0.40 and not LRR_SHIFT at 1.0: a trisomy
    // is log2(3/2) = 0.585 rather than a doubling, and a gate at 1.0 filed all 235 constructed
    // gains as losses. Where the call rate collapsed and the intensity says nothing the report is
    // a loss, which is what a chromosome absent from the array looks like from the genotypes
    // alone; where there is no calibrated null at all, LRR_SHIFT is the fallback.
    const gain = z !== undefined
      ? byIntensity && z > 0
      : Number.isFinite(lrrShift.get(c)) && (lrrShift.get(c) as number) >= LRR_SHIFT
    aneuploidy.set(c, gain ? 'gain' : 'loss')
  }
  // A group above the majority is a gain only if it carries fewer heterozygous calls: see
  // GAIN_HET_RATIO_MAX.
  const gained = [...aneuploidy].filter(([, v]) => v === 'gain').map(([c]) => c)
  // The chromosomes the null was taken among: the segment scans read against the same ones.
  const reference = withTemplate.filter(([, v]) => v >= lrrNull.lo && v <= lrrNull.hi).map(([c]) => c)
  let copyUnresolved: string[] = []
  // The group is every chromosome above the majority's, not only those that cleared the gates.
  const above = withTemplate.filter(([, v]) => v > lrrNull.hi).map(([c]) => c)
  if (gained.length && above.length >= GAIN_GROUP_MIN) {
    const ratio = medianExact(above.map(hetShare)) / medianExact(reference.map(hetShare))
    if (!(ratio <= GAIN_HET_RATIO_MAX)) {
      for (const c of gained) aneuploidy.delete(c)
      copyUnresolved = above
      limits.push(`${above.length} chromosomes (${above.join(', ')}) sit above the other chromosomes of `
        + `this array by intensity and are not reported as gained: they carry ${ratio.toFixed(2)} of the `
        + `others' heterozygous calls, where a third copy carries fewer. Most chromosomes of this array may `
        + 'be at one copy and these at two.')
    }
  }
  // AND THE OTHER END OF THE SAME GUARD, per chromosome. The group test above refuses a raised group
  // carrying MORE heterozygous calls than the majority, which is two copies over a majority at one.
  // A chromosome carrying FAR FEWER is the other thing intensity reads as one step up: one homologue
  // at twice the level, which keeps no marker off the homozygous poles, where a third copy keeps
  // them all. Measured on the array holding eight of the nine false gains of the 72 quiet arrays:
  // reference chromosomes 0.083 off the poles, the eight raised ones 0.013. See GAIN_OFF_POLE_MIN.
  const referenceOffPole = reference.map(offPoleShare)
  for (const c of [...aneuploidy].filter(([, v]) => v === 'gain').map(([x]) => x)) {
    // ONE EXTRA COPY IS NOT ASKED THIS QUESTION: an isodisomic third copy carries one allele and
    // sits at the poles, like a doubled homologue, and only the step tells them apart. See
    // ONE_EXTRA_COPY_MAX.
    if ((lrrShift.get(c) as number) < ONE_EXTRA_COPY_MAX) continue
    const { ratio, centre, share } = offPoleRatio(offPoleOf(c), referenceOffPole)
    if (!Number.isFinite(ratio)) {
      limits.push(`chr${c} reads as gained on its intensity alone: whether it carries two `
        + 'different alleles, which is what separates a third copy from one homologue at twice the '
        + "intensity, cannot be read on this file. Its B-allele frequencies, or those of the "
        + 'chromosomes it would be measured against, sit at the homozygous poles throughout.')
      continue
    }
    if (keepsOffPole(ratio)) continue
    aneuploidy.delete(c)
    if (!copyUnresolved.includes(c)) copyUnresolved = [...copyUnresolved, c]
    limits.push(`chr${c} sits above the other chromosomes of this array by intensity and is not `
      + `reported as gained: ${pct(share, 1)} of its B-allele frequencies sit off the two homozygous `
      + `poles against ${pct(centre, 1)} on the chromosomes this array is measured against, a ratio of `
      + `${ratio.toFixed(2)} where a third copy keeps about all of them and `
      + `${GAIN_OFF_POLE_MIN.toFixed(2)} is the bar. One homologue at twice the intensity reads the `
      + 'same step up and carries no second allele, so what the copy number is here cannot be said '
      + 'from these numbers.')
  }

  const chroms: ChromResult[] = []
  let spermType: SpermType = 'unknown'
  // ponytail: the calls-only fallback serves the unit tallies, which carry no sex tally.
  const yBearing = opts.yBearing !== undefined ? opts.yBearing === true
    : t.yTotal > 0 && t.yCalled / t.yTotal > 0.5
  for (const [c, [n, a]] of [...t.byChrom].sort(byChromName)) {
    if (n < CHROM_MIN_MARKERS) continue
    const rate = a / n
    const sex = c === 'X' || c === '23'  // 'X:PAR' is deliberately not sex here
    // A male offspring has no paternal X at all: his father sent a Y instead. Flagging that as a
    // loss would report ordinary sex determination as an anomaly on half of all samples. A
    // MOTHER transmits an X either way, so the same exemption must not apply to her.
    // Gated on a chrY MEASUREMENT, not on the absent X itself. Inferring "he sent a Y" from a
    // missing paternal X is circular, and on a sample with no chrY at all it exempts a real
    // paternal X loss as ordinary sex determination while asserting a Y the file does not show.
    const xLost = rate > explainable * ABSENCE_MARGIN
    const expected = sex && role === 'paternal' && present && xLost && yBearing
    if (sex && present) {
      spermType = xLost ? (yBearing ? 'Y_bearing' : 'unknown') : 'X_bearing'
    }
    // Mis-clustering first, because every genotype-derived measure below reads the same broken
    // calls and would agree with each other about a chromosome that was never measured.
    const [ext, , nBaf] = t.bafByChrom.get(c) ?? t.bafByChrom.get(c.replace(':PAR', '')) ?? [0, 0, 0]
    const extreme = nBaf ? ext / nBaf : NaN
    // A collapsed call rate says the chromosome is not there, which ALSO depresses the allelic
    // ratio. Both look identical to the ratio alone, so the ratio may only diagnose mis-clustering
    // where the chromosome is still being genotyped. Withholding a real loss was the earlier bug.
    const aneu = aneuploidy.get(c)
    // The exemption is the COLLAPSE, not the event. A chromosome detected on intensity alone is
    // still being genotyped at a normal rate, so its allelic ratio is measuring it and the
    // mis-clustering test applies to it exactly as to any other chromosome.
    const collapsed = (callFrac.get(c) ?? NaN) < CALL_COLLAPSE
    const clustered = !Number.isFinite(extreme) || extreme >= BAF_EXTREME_FLOOR || collapsed

    chroms.push({
      chrom: c,
      informative: n,
      absent: a,
      bafExtreme: extreme,
      offPole: offPoleShare(c),
      mosaicZ: mosaicZ.get(c) ?? NaN,
      aneuploidy: aneu,
      noSignal: aneu === 'loss' && hetShare(c) >= NO_TEMPLATE_HET ? true : undefined,
      // Whose copy went. LOSSES ONLY, and this is the direction of the whole tool. The statistic
      // underneath is absence: how often the sample lacks an allele this parent had to transmit.
      // On a loss that reads whose copy survived. ON A GAIN IT READS NOTHING. A third copy makes
      // the sample miss FEWER alleles, not more, whichever parent supplied it, so a maternal and a
      // paternal trisomy land in the same low-absence branch and the tool named the other parent
      // for both. Whose extra copy it is comes from the allelic ratio splitting one-third against
      // two-thirds, which is not measured here.
      //
      // Determinable only where the parent is measurable on this chromosome at all: a sample
      // carrying none of this parent's genome anywhere cannot say anything per chromosome.
      aneuploidyParent: aneu !== 'loss' || !present ? undefined
        : rate <= explainable ? 'other'
          : rate >= explainable * ABSENCE_MARGIN ? 'this' : undefined,
      callFraction: callFrac.get(c) ?? NaN,
      lrrShift: lrrShift.get(c) ?? NaN,
      lrrZ: lrrZ.get(c) ?? NaN,
      verdict: !clustered ? 'not_measured'
        // Only where the chromosome is not being genotyped at all. A chromosome at one copy that
        // still calls has a measurable allelic ratio, and that ratio is what says whether THIS
        // parent's alleles are the ones that survived; asserting 'absent' from the copy number
        // alone would name the wrong parent on every loss whose surviving copy is this one's.
        : aneu === 'loss' && collapsed ? 'absent'
          : expected ? 'expected_absent'
            : rate >= explainable * ABSENCE_MARGIN ? 'absent'
              : rate <= explainable ? 'present' : 'unclear',
      rate,
      note: aneu
        ? `${aneu === 'loss' ? 'LOST' : 'GAINED'}: this chromosome calls at `
          + `${pct(callFrac.get(c) ?? NaN, 0)} of the genome's median rate and its intensity sits `
          + `${(lrrShift.get(c) ?? NaN).toFixed(2)} log2 from the rest`
          // The array's own spread is quotable only where the array HAS one. Under eight
          // measurable autosomes calibratedZ refuses, and printing that refusal as a number gave
          // the reader "NaN times this array's own spread" on exactly the arrays least able to
          // support a claim.
          + `${lrrZ.has(c)
            ? `, ${Math.abs(lrrZ.get(c) as number).toFixed(1)} times this array's own spread `
              + 'between its chromosomes'
            : ', and this array has too few measurable chromosomes to form a spread of its own, so '
              + 'the call rate is the only channel behind this'}. ${collapsed
            ? 'A chromosome that is not there cannot be genotyped, which is what the call rate is '
              + 'reading. Measured over 1,012 chromosomes, an intact one calls at 0.78x to 1.16x.'
            : 'The genotypes are intact, which is what a chromosome at one or three copies looks '
              + 'like: it is still there to be read. Intensity is the channel that sees it, at the '
              + 'threshold measured on chromosomes carrying nothing.'} `
          + `The direction is the sign of a shift that cleared both gates: wider than this `
          + `array's own spread between its chromosomes, and at least `
          + (aneu === 'gain'
            ? `${COPY_SHIFT_GAIN_FLOOR.toFixed(2)} log2, which is what a third copy is worth on `
              + 'this material. A third copy is log2(3/2) = 0.585 where a lost copy is 1.0, so one '
              + 'floor for both directions asks far more of a gain, and the third copies measured '
              + 'on this corpus read 0.23 to 0.34.'
            : `${COPY_SHIFT_FLOOR.toFixed(2)} log2, which sits under the 0.585 a third copy `
              + 'produces and over the 0.33 that four arrays of one biopsy disagree by.')
          + (aneu === 'gain'
            ? ' WHICH PARENT SUPPLIED THE EXTRA COPY IS NOT RESOLVED. What names a parent on a '
              + 'loss is absence: how often this sample lacks an allele the parent had to '
              + 'transmit. A gain removes nothing, so a sample with three copies is missing fewer '
              + 'alleles whichever parent contributed the third, and both answers land in the same '
              + 'place. Naming one from that measurement would be naming one at random.'
            : !present
              ? ` No parent is attached: this sample carries none of the ${role} genome anywhere, `
                + 'so there is nothing to attribute per chromosome.'
              : rate <= explainable
                ? ` The ${role} alleles ARE present on what remains, so the copy that went was the `
                  + "other parent's."
                : rate >= explainable * ABSENCE_MARGIN
                  ? ` The ${role} alleles are absent from what remains, so the copy that went was `
                    + `the ${role} one.`
                  : ' Which parent lost the copy is not resolved: absence here sits between what '
                    + "this sample's own noise explains and the margin needed to call it.")
        : !clustered
        ? `${pct(extreme, 1)} of this chromosome's B-allele frequencies sit at an extreme, `
          + `against a ${pct(BAF_EXTREME_FLOOR, 0)} floor and ${pct(0.752, 0)} to `
          + `${pct(0.976, 0)} on chromosomes that clustered correctly. The genotype calls here `
          + 'are not measuring this chromosome, so no verdict is reported for it. Absence would '
          + 'read as a chromosome-scale loss and every genotype-derived measure would agree, '
          + 'because they all read the same broken calls.'
        : c === 'X:PAR' ? 'pseudoautosomal: on both the X and the Y, so a sperm of either type '
        + 'delivers it. Present here is the positive control on the rest of chrX being absent'
        : expected ? "no paternal X: this sample carries the parent's Y"
        : sex && role === 'paternal' && present && xLost
          ? 'the paternal X is absent and no chrY was called, so this is not ordinary sex '
            + 'determination. Reported as a loss.'
          : undefined,
    })
  }

  // A chromosome with no parental marker has no absence to read and still has a copy number: the
  // call rate and the intensity need no parent. chrX gets the same row wherever the parental
  // markers gave it none, so sexChromosome.ts can read its level; it carries no copy call, since
  // `aneuploidy` is autosomal.
  const hasRow = new Set(chroms.map((r) => r.chrom))
  for (const [c] of [...callPerChrom].sort(byChromName)) {
    const sexX = c === 'X' || c === '23'
    if (sexX ? !t.noParent || hasRow.has(c) : !isAutosome(c) || t.byChrom.has(c)) continue
    const aneu = aneuploidy.get(c)
    chroms.push({
      chrom: c,
      informative: 0,
      absent: 0,
      bafExtreme: NaN,
      offPole: offPoleShare(c),
      mosaicZ: mosaicZ.get(c) ?? NaN,
      aneuploidy: aneu,
      noSignal: aneu === 'loss' && hetShare(c) >= NO_TEMPLATE_HET ? true : undefined,
      callFraction: callFrac.get(c) ?? NaN,
      lrrShift: lrrShift.get(c) ?? NaN,
      lrrZ: lrrZ.get(c) ?? NaN,
      verdict: 'not_measured',
      rate: NaN,
      note: aneu
        ? `${aneu === 'loss' ? 'LOST' : 'GAINED'}: this chromosome calls at `
          + `${pct(callFrac.get(c) ?? NaN, 0)} of the genome's median rate and its intensity sits `
          + `${(lrrShift.get(c) ?? NaN).toFixed(2)} log2 from the chromosomes that share this array's `
          + 'commonest copy state. No parental marker is read here, so no parent is attached.'
        : undefined,
    })
  }

  // Dispersion across chromosomes: uniform, or confined to part of the genome. Reported always,
  // consulted only where the genome-wide rate is already ambiguous.
  const rates = chroms.filter((c) => isAutosome(c.chrom)).map((c) => c.rate)
  const mean = rates.length ? rates.reduce((a, b) => a + b, 0) / rates.length : NaN
  const sd = rates.length > 1
    ? Math.sqrt(rates.reduce((a, b) => a + (b - mean) ** 2, 0) / (rates.length - 1)) : NaN
  const dispersion = Number.isFinite(sd) && mean > 0 ? sd / mean : NaN
  const minChrom = rates.length ? Math.min(...rates) : NaN

  // Neither present nor absent, and differing by the same amount on EVERY chromosome, is two
  // genomes blended rather than one genome missing pieces. A lost segment is patchy and leaves
  // the rest clean; a blend cannot be, since every chromosome carries both contributions.
  const mosaicHits = chroms.filter((c) => c.mosaicZ >= MOSAIC_Z)
  if (mosaicHits.length) {
    limits.push(
      `The allelic ratio on ${mosaicHits.map((c) => `chr${c.chrom}`).join(', ')} sits `
      + `${mosaicHits.map((c) => c.mosaicZ.toFixed(1)).join(', ')} standard deviations from the `
      + "rest of this genome, measured over heterozygous sites against the sample's own other "
      + 'chromosomes. That is the signature of a MIXTURE OF CELL LINEAGES carrying different copy '
      + 'numbers there, and the genotype calls cannot show it: a call is a threshold on that '
      + 'ratio, and the threshold is not crossed until roughly 90% of cells are affected. No '
      + 'fraction is reported, because inverting this statistic to one is biased low by about '
      + 'half. Reliable detection begins near 50% of cells and is partial from 30%, so this is a '
      + 'floor on what was seen rather than a measure of how much.',
    )
  }

  if (verdict === 'unclear' && Number.isFinite(dispersion) && dispersion < UNIFORM_CV
      && minChrom > explainable) {
    limits.push(
      `Absence is uniform across the genome: coefficient of variation ${dispersion.toFixed(2)} `
      + `between chromosomes, and the cleanest chromosome still sits at ${pct(minChrom)}, above `
      + `this sample's own ceiling of ${pct(explainable)}. A lost segment would leave the rest of `
      + 'the genome clean and does not look like this; two genomes blended in one tube do, '
      + 'because every chromosome then carries both contributions. Read this genome-wide level as a '
      + 'mixed sample rather than a partial loss; no reanalysis separates the two. A stretch listed '
      + 'as missing a copy is read above this level, against the sample\'s other chromosomes, and '
      + 'stands on that reading.',
    )
  }

  // KEYED ON THE LOADED PARENT, NOT ON THE CLASS NAME. Both of these say something about the
  // array that was loaded, so on a maternal run they belong to the opposite class name. Testing
  // the name directly is what inverted them.
  if (originClass === onlyLoaded) {
    notes.push('Every allele traces to this parent and the genome is homozygous: a parent-only '
      + 'complement, duplicated. Nothing here required chrY.')
  }
  if (originClass === onlyOther && spermType === 'unknown') {
    // The reading is the genotype calls. A Y read from intensity is the father's, so with the father
    // loaded the note says a Y would disagree with it.
    notes.push(`No contribution from this parent is seen in the genotype calls, so by those calls the `
      + `genome is ${otherRole} in origin. `
      + (role === 'paternal'
        ? 'A Y read on this sample from intensity or allele fractions would be the father\'s and would '
          + 'disagree with that. '
        : '')
      + 'chrY alone would not have separated this from an X-bearing sperm carrying a full paternal genome.')
  }
  if (spermType === 'X_bearing') {
    notes.push("No chrY, yet the parent's alleles are present on chrX as well as the autosomes: "
      + 'an X-bearing sperm. This is the case a chrY test cannot call.')
  }

  return {
    role,
    verdict, originClass, zygosity, spermType, genomeRate, explainable, informative: nTot,
    segments: [],
    gains: [],
    losses: [],
    nonParentalRate, secondParentExpected, hetBand, homBand, homPinnedRate,
    noCallRate, hetFraction,
    dispersion, minChromRate: minChrom, chroms, unmeasured: [], notes, limits,
    copyReference: reference, copyUnresolved, copyOffPole: offPoleRatio({ off: 0, n: 0 }, referenceOffPole).centre,
    copyNull: { centre: lrrNull.centre, scale: lrrNull.scale, units: lrrNull.units,
      floor: opts.bulk === true && lrrNull.scale < BULK_SPREAD_MAX ? COPY_SHIFT_FLOOR_BULK : COPY_SHIFT_FLOOR,
      callMedian },
  }
}

const byChromName = (a: [string, unknown], b: [string, unknown]): number =>
  a[0].length - b[0].length || a[0].localeCompare(b[0])

/* --- both parents ---------------------------------------------------------------------------- */

export type PairClass = OriginClass | 'neither_parent'

export interface PairResult {
  originClass: PairClass
  /** Fraction of shared called markers where the two declared parents agree. NaN if too few. */
  agreement: number
  notes: string[]
}

/**
 * How often the two declared parents carry the same genotype, over markers both called.
 *
 * Only ever used to catch a labelling accident. Two arrays of one person agree at nearly every
 * marker, and that produces a confident "biparental" because both tests pass against the same
 * genome. The 1,000-marker floor is there because a handful of shared markers says nothing.
 */
export function agreement(
  a: Map<string, AB>, b: Map<string, AB>, skip?: (probe: string) => boolean,
): number {
  let shared = 0
  let same = 0
  // Walk the smaller map: the intersection is the same either way and this is the cheaper scan.
  const [small, large] = a.size <= b.size ? [a, b] : [b, a]
  for (const [k, v] of small) {
    const w = large.get(k)
    if (w === undefined || v === 'NC' || w === 'NC') continue
    if (skip && skip(k)) continue
    shared += 1
    if (v === w) same += 1
  }
  return shared > CHIP.SHARED_MARKERS_MIN ? same / shared : NaN
}

/**
 * The class of a sample tested against both parents, mirroring `origin.both_parents`.
 *
 * With only the father, a maternal origin is inferred from his absence. With her array it is
 * measured, which is what separates "no paternal contribution" from "belongs to neither of these
 * two people" - a distinction a single-parent run cannot make, and one that a mislabelled file
 * or the wrong donor pair produces just as readily as biology does.
 */
export function pair(
  paternal: ParentageResult, maternal: ParentageResult, parentAgreement: number,
): PairResult {
  const P = paternal.verdict === 'parent_genome_present'
  const M = maternal.verdict === 'parent_genome_present'
  const unresolved = paternal.verdict === 'unclear' || maternal.verdict === 'unclear'
  const notes: string[] = []

  const originClass: PairClass = unresolved ? 'unclear'
    : P && M ? 'biparental'
      : P ? 'androgenetic'
        : M ? 'gynogenetic' : 'neither_parent'

  // 0.90, not 0.99, matching `ingest.relatedness`: real replicate arrays of one person concord
  // at 95.8% and a parent-offspring pair at 54.9%, so 0.99 sat above the thing it was meant to
  // catch and missed every genuine duplicate.
  if (parentAgreement > CHIP.PARENT_AGREEMENT_MAX) {
    notes.push(`The two declared parents agree at ${pct(parentAgreement, 1)} of shared markers, `
      + 'which is a duplicate or a relabelled file rather than two people. Every conclusion here '
      + 'rests on them being different, so resolve this before reading it.')
  }
  if (originClass === 'neither_parent') {
    notes.push('Neither declared parent accounts for this genome. Before reading that as '
      + 'biology, check the pairing: a mislabelled sample or the wrong donor pair produces '
      + 'exactly this, and so does contamination.')
  }
  if (originClass === 'androgenetic') {
    notes.push('The maternal complement is absent and the oocyte donor\'s own array confirms it '
      + 'directly, rather than it being inferred from allele sharing.')
  }
  if (originClass === 'gynogenetic') {
    notes.push('The oocyte donor accounts for this genome and the sperm donor does not. Measured '
      + 'against both arrays, so this is not an absence standing in for a presence.')
  }
  if (originClass === 'unclear') {
    // Name the half that IS settled. The class has to stay unclear, but saying only "at least one
    // parent is unresolved" throws away a contribution that was measured with margin.
    const resolved = (r: ParentageResult, who: string): string =>
      `the ${who}'s contribution is confirmed ${r.verdict === 'parent_genome_present'
        ? 'present' : 'absent'}`
    const both = paternal.verdict === 'unclear' && maternal.verdict === 'unclear'
    notes.push(both
      ? 'Neither parent is resolved, so the pair cannot be classified. The per-parent rates say '
        + 'how far each sits from its own ceiling.'
      : `${paternal.verdict === 'unclear'
        ? `${resolved(maternal, 'oocyte donor')}, but the sperm donor's is unresolved`
        : `${resolved(paternal, 'sperm donor')}, but the oocyte donor's is unresolved`}`
        + ', so the pair cannot be classified. What is open is only whether the other parent '
        + 'contributed; the settled half stands.')
  }
  return { originClass, agreement: parentAgreement, notes }
}

/** Percentages are formatted here so the figure, the table and the prose cannot disagree. */
export const pct = (x: number, dp = 2): string =>
  Number.isFinite(x) ? `${(x * 100).toFixed(dp)}%` : 'n/a'

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  ABSENCE_ERROR_FLOOR = p.ABSENCE_ERROR_FLOOR
  HET_BAND_DIPLOID = p.HET_BAND_DIPLOID
  HET_BAND_EXCESS = p.HET_BAND_EXCESS
  BAF_CLAMPED_FLOOR = p.BAF_CLAMPED_FLOOR
  CALL_RATE_FLOOR = p.CALL_RATE_FLOOR
  PANEL_HET_FLOOR = p.PANEL_HET_FLOOR
  HET_BAND_IMPLAUSIBLE = p.HET_BAND_IMPLAUSIBLE
  UNIFORM_CV = p.UNIFORM_CV
  BAF_EXTREME_FLOOR = p.BAF_EXTREME_FLOOR
  MOSAIC_Z = p.MOSAIC_Z
  CALL_COLLAPSE = p.CALL_COLLAPSE
  LRR_SHIFT = p.LRR_SHIFT
  COPY_SHIFT_FLOOR = p.COPY_SHIFT_FLOOR
  COPY_SHIFT_GAIN_FLOOR = p.COPY_SHIFT_GAIN_FLOOR
  GAIN_OFF_POLE_MIN = p.GAIN_OFF_POLE_MIN
  COPY_SHIFT_FLOOR_BULK = p.COPY_SHIFT_FLOOR_BULK
  BULK_SPREAD_MAX = p.BULK_SPREAD_MAX
  NO_TEMPLATE_HET = p.NO_TEMPLATE_HET
  GAIN_HET_RATIO_MAX = p.GAIN_HET_RATIO_MAX
})
