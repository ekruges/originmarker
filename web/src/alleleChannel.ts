/**
 * 3.22. WHETHER THIS ARRAY'S ALLELE CHANNEL CARRIES ANY STRUCTURE, so a channel that holds none is
 * declined with its measurement rather than read.
 *
 * The tool reads two channels. Intensity says how much DNA is there, so it says gain or loss.
 * The B allele frequencies say which copies are there, so they say whose. Every claim of the second
 * kind rests on WHERE a reading sits between the three clusters at 0, 0.5 and 1. In a single cell
 * that has been whole-genome amplified those clusters can be smeared until the readings are spread
 * across the scale and nothing is left to sit between.
 *
 * WHAT WENT WRONG WITHOUT THIS. `gainOrigin.callGainOrigin` takes the median paternal allele share
 * inside a region against the sample's own genome-wide median and names a parent where the two
 * differ by `SHARE_MARGIN`. Both terms are read off the same flattened channel, so the difference is
 * noise, and the two things a reader could be told are a named parent or "the share sits +0.012 from
 * this sample's own centre, inside the 0.056 band that is not called either way". The second reads as
 * "nothing here". It is not. It is "this channel cannot answer", and the two are the difference
 * between an absence that was measured and an absence that was never measurable.
 *
 * THE EXPECTATION IS DEFINITIONAL, which is what lets this judge a channel without consulting
 * anything the channel feeds. A reading uniform over the band is uniform in its distance from 0.5
 * over half the band's width, so its mean distance is a quarter of that width: 0.175 for the band
 * 0.15 to 0.85. That number follows from the window and from nothing else. It is not a series, not a
 * score, not an output of this tool, and there is no version of it that could be moved to recover a
 * result: moving it means moving the window, and the window is the cut
 * `parentage.BAF_EXTREME_FLOOR` already counts outside of.
 *
 * MEASURED, and recorded before this module was written (joy-tables/dev/recon/segmental/
 * baf-RESULT.md, 9 December 2026):
 *
 *     material                                  mean |BAF - 0.5| inside the band
 *     bulk genomic DNA                          0.04 to 0.06
 *     amplified single cells of the manuscript   0.176, median over its arrays
 *     no structure at all                       0.175, by the arithmetic above
 *
 * The amplified population sits ON the no-structure value. That is the finding this module exists
 * for: those arrays' allele channels are not degraded, they are absent, and the tool was reading
 * them.
 *
 * THREE GATES ALREADY GUARD THE ALLELE CHANNEL AND NONE OF THEM ASKS THIS. `HET_BAND_EXCESS`
 * subtracts the mid-band mass at homozygous calls before deciding one parental contribution from
 * two, which is a mass and not a shape. `BAF_CLAMPED_FLOOR` catches the opposite failure, a BAF
 * pinned to exact 0 and 1 by a cluster file. `CALL_RATE_FLOOR` withholds zygosity where heterozygous
 * calls are not trustworthy. Each guards one reading against one failure; a flat band passes all
 * three, because a flat band has plenty of mid-band mass, lands on no endpoint, and says nothing
 * about the call rate.
 *
 * WHAT IS DECLINED IS ONLY WHAT READS A POSITION. Absence is Mendelian and is read from the genotype
 * CALLS: a homozygous parent must transmit his allele whatever the band looks like, and on the
 * GSE148488 cells whose heterozygosity is unreadable the allele calls still agree with the published
 * karyotype at 133 of 138. Copy number is intensity and call rate. The mosaic reading is a CONTRAST
 * between one chromosome's band and the sample's others, and `parentage.MOSAIC_Z` says in its own
 * docstring that the contrast is internal precisely so a globally shifted array cannot read as
 * mosaic genome-wide. None of those touches this gate. See
 * `web/src/HONEST-CHANNELS-2026-12-10-rule.md` for the list and the reason held against each.
 *
 * Self-check: node src/alleleChannel.check.ts
 */

/**
 * The band a B allele frequency is read inside. The same cut `parentage.tallyRow` counts extremes
 * outside of, exported here so the two cannot drift apart: this module's expectation is derived from
 * the width, so a changed window silently changes the expectation.
 */
export const MID_BAND_LO = 0.15
export const MID_BAND_HI = 0.85

/**
 * Mean |BAF - 0.5| inside the band when the band holds no structure.
 *
 * A quarter of the band's width, which is what a uniform reading gives: |x - 0.5| is then uniform
 * over half the width and its mean is half of that again. Derived, so it carries no decision. Kept
 * as the arithmetic rather than as 0.175 so that the window and the expectation cannot part company;
 * it is printed to three places, because the division leaves a float a digit wide of the value.
 */
export const NO_STRUCTURE_DEVIATION = (MID_BAND_HI - MID_BAND_LO) / 4

/** What the same statistic reads on unamplified genomic DNA, for the sentence to quote. */
export const BULK_DEVIATION_LO = 0.04
export const BULK_DEVIATION_HI = 0.06

/**
 * Whether the allele channel holds no structure, so nothing may be read from where a BAF sits.
 *
 * NaN is NOT flat and is not declined. A file carrying no B allele frequencies has no allele channel
 * to decline: `gainOrigin.paternalShare` returns null at every marker of it, so the channel asserts
 * nothing to withhold, and the missing column is already reported where it is read (`reader.ts`).
 * Declining here as well would report a refusal of a claim nothing ever made.
 */
export const alleleChannelFlat = (deviation: number): boolean =>
  Number.isFinite(deviation) && deviation >= NO_STRUCTURE_DEVIATION

/**
 * The sentence a reader sees, with every number the gate fired on inside it rather than beside it.
 *
 * It names what the file handed over, what a working channel looks like, which test failed, and
 * which claims leave with the channel and which do not. The last part is load-bearing: a reader told
 * only that a channel was declined cannot tell whether the copy-number rows above it still stand.
 */
export const alleleChannelText = (deviation: number, markers: number): string =>
  'The allele channel is not used on this array. Its B allele frequencies between '
  + `${MID_BAND_LO} and ${MID_BAND_HI} sit a mean ${deviation.toFixed(4)} from 0.5, over `
  + `${markers.toLocaleString('en-US')} markers, where a band holding no structure at all sits at `
  + `${NO_STRUCTURE_DEVIATION.toFixed(3)} and bulk genomic DNA sits at ${BULK_DEVIATION_LO} to `
  + `${BULK_DEVIATION_HI}. The heterozygous cluster at 0.5 that this channel is read against is `
  + 'gone, which is what whole-genome amplification does to it. So which parent supplied an extra '
  + 'copy is not read from the alleles here, and no extra copy is reported from them. Copy number '
  + 'from the intensity, and whose allele is absent from the genotype calls, do not use this channel '
  + 'and are reported as before.'
