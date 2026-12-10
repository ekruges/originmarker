# Two channels the tool must decline instead of read: the rules, written before they were measured

Pre-registration, 10 December 2026, branch `honest-channels`, cut from `integrate-637`. This file is
written and committed on its own, before either change exists and before any measurement in this
lane is run. NO BAR BELOW IS MOVED AFTER A RESULT. A rule that fails is recorded as dropped and its
code is not shipped.

Two items, independent of each other:

- **A**, closing plan item 3.22: where the allele channel is flat, the tool prints that as the reason
  it did not use it, instead of using it.
- **B**, closing plan item 4j's open end: a reconstructed parent's reliability is reported as a
  RANKING over chromosomes, never as a contamination figure.

Everything is judged on real public arrays. Constructed cases appear only in the two self-checks.

---

# A. The flat allele channel

## What the tool reads today, and what it does with a flat channel

The tool reads two channels. INTENSITY (log2 ratio) says how much DNA is there, so it says gain or
loss. ALLELES (B allele frequency) say which copies are there, so they say whose. In a single cell
that has been whole-genome amplified the allele channel can be flattened until its three clusters,
at 0, 0.5 and 1, are gone and the readings are spread across the scale with no structure in them.

Nothing in the shipped code asks whether that has happened. Three gates already guard particular
readings against particular failures of the allele channel, and none of them asks this question:

- `parentage.HET_BAND_EXCESS` subtracts the mid-band mass at homozygous calls before deciding one
  parental contribution from two. It guards ZYGOSITY, and it is a mass, not a shape.
- `parentage.BAF_CLAMPED_FLOOR` catches the opposite failure, a BAF pinned to exact 0 and 1 by a
  cluster file, where the correction above cannot be measured.
- `parentage.CALL_RATE_FLOOR` withholds zygosity where heterozygous calls are not trustworthy.

So a flattened channel is read as if it worked. `gainOrigin.callGainOrigin` takes the median paternal
allele share inside a region against the sample's own genome-wide median, and names a parent where
the two differ by `SHARE_MARGIN`. On a channel with no structure that difference is noise, and the
output a reader sees is either a named parent or "the share sits +0.012 from this sample's own
centre, inside the 0.056 band that is not called either way". The second reads as "no event here".
It is not: it is "this channel cannot answer". An absence that was never measurable is being
reported as an absence that was measured, which is the one thing this project does not do.

## The statistic

`bandDeviation`: the mean of |BAF - 0.5| over autosomal markers whose BAF lies in [0.15, 0.85].

Counted over every marker carrying a BAF rather than only the called ones, which is what
`ingest.accumulateBaf` and `parentage.tallyRow` already do for the heterozygous band and for the
same stated reason: a dropped heterozygote still has a reading, and excluding it moves the figure.

## The cut is definitional and cannot be tuned

A BAF uniform over [0.15, 0.85] makes |BAF - 0.5| uniform over [0, 0.35], whose mean is 0.175
exactly. So 0.175 is the value this statistic takes when the band holds no structure at all. It
follows from the width of the window and from nothing else: not from a series, not from a score, not
from any output of this tool.

THE RULE. The allele channel is DECLINED when `bandDeviation >= 0.175`. At or past the value no
structure gives, there is no structure to read.

The window [0.15, 0.85] is not chosen here either. It is the cut `parentage.BAF_EXTREME_FLOOR`
already counts on, shipped, and its own docstring says what it is for: whether the genotype calls can
be trusted at all. Moving the cut would mean moving the window, and the window is inherited. NO NEW
CONSTANT IS INTRODUCED BY THIS ITEM.

## What was already known before this file, so no bar below is credited with it

The closing plan records, from `joy-tables/dev/recon/segmental/baf-RESULT.md` (9 December): a median
`bandDeviation` of 0.176 on the manuscript's amplified single-cell arrays, 0.175 where there is no
structure at all, and 0.04 to 0.06 on bulk DNA. Those three figures were read before this rule was
written. So the cut was known in advance to sit between the bulk population and the manuscript
population, and SEPARATING THOSE TWO IS NOT A RESULT THIS LANE MAY CLAIM. The bars below are about
what that record does not say.

## What the refusal withholds, and what it must not

DECLINED: every claim whose evidence is where a B allele frequency sits inside the band.

- `alleleGain`, the extra copy read from the alleles (`gainOrigin.scanAlleleGains`, both the
  two-parent and the one-parent form). Its value is a median allele share.
- The parent named on a gain or a loss by the allele share (`gainOrigin.callGainOrigin` and
  `callLossOrigin`, reached through `scoreSample.annotate`). This is the "whose copy" reading.

NOT DECLINED, each for a stated reason:

- `lostParent`, whose copy a chromosome lacks. That is Mendelian absence read from the GENOTYPE
  calls, not from where a BAF sits. The closing plan's own measurement is why: on the GSE148488
  cells the stage refuses for heterozygosity, the allele CALLS agree with the published karyotype at
  133 of 138. Withholding it would be over-refusal of a channel that works.
- `aneuploidy` and the copy-number scan. Intensity and call rate, not BAF position.
- `mixed`, the mosaic reading. Its statistic is a CONTRAST of one chromosome's mean |BAF - 0.5| at
  heterozygous calls against the sample's other chromosomes, and `parentage.MOSAIC_Z`'s docstring
  states that the contrast is internal precisely so that a globally shifted array cannot make the
  whole genome read mosaic. A flattening that is global sits in both terms and cancels. Declining it
  would contradict a measured design decision.
- Zygosity and the stage. They have their own three gates, named above, each measured.
- `parentage.GAIN_OFF_POLE_MIN`, the off-pole veto on gains. NAMED AND DELIBERATELY NOT TOUCHED. On a
  flat channel a raised stretch's off-pole share and the reference chromosomes' are both noise, so
  the ratio sits near 1 and the veto never fires. That is a veto failing open, which withholds
  nothing and asserts nothing. Its own docstring forbids the alternative: "An array whose B-allele
  frequencies are all at the poles [...] gives this test no reference, and refusing its gains would
  be refusing them for a file format." Refusing intensity-called gains because the allele channel is
  flat would be the same error. Out of scope, stated here rather than discovered later.

## The record

One `Refusal` for the whole channel, with no `chrom`, which is what `refusals.Refusal`'s own comment
reserves the absent field for. `claim: 'alleleGain'`, `gate: 'allele-channel.flat'`, and the numbers
the gate fired on: the deviation and how many markers it was taken over. `withheld` carries the
per-chromosome allele-gain values that were cleared, so the census can score what this threw away.

Its `cause` is a new entry in the closed physical list of `refusals.ts`: `allele-channel-flat`,
saying "the allele fractions carry no structure". Physical rather than `proxy` because it is measured
on the data and is final: no later channel recovers a band that is not there. Adding a cause is a
decision, and `refusals.check.ts` pins the list so that it shows up as one.

## A1 to A5, the bars, written before anything was run

- **A1.** ZERO of the GSE148488 measured bulk adult donor arrays declines its allele channel. A
  single bulk array of a consenting adult reading flat WITHDRAWS THE ITEM rather than moving the cut.
  That material is where every allele threshold in this tool was measured; a rule that refuses it is
  refusing the reference material.
- **A2.** At least one REAL amplified single-cell array declines, and the sentence it prints names
  the deviation measured, the 0.175 no-structure value and the bulk range. An item that fires on
  nothing real is not shipped, and an item whose sentence does not carry its own numbers is the
  paraphrase `withheld.ts` exists to prevent.
- **A3.** A DECLINED CHANNEL REMOVES NO CLAIM THAT DOES NOT READ WHERE A BAF SITS. On a real array
  that declines, the stage, the sex-chromosome reading, the per-chromosome copy-number calls and
  `lostParent` are identical to the same array scored on `integrate-637`. Checked by running the
  shipped scorer on the same array on both heads and diffing. One moved genotype-channel row or one
  moved copy-number row FAILS, and the item is withdrawn rather than narrowed to fit.
- **A4.** `npx tsc -b` clean, `scripts/checks.sh` passes whole, `scripts/release-check.sh` passes.
- **A5.** REPORTED, NO BAR. `bandDeviation` over every real array reachable, by material, with the
  count that declines. Reported whatever it shows, a distribution continuous across the cut
  included. The cut introduces no constant, so a continuous distribution is a finding about the
  corpus and not a reason to move anything.

## What would withdraw item A

1. Any real bulk adult array declining its own channel (A1).
2. Any genotype-channel or copy-number row moving on any real array (A3).
3. Needing any shipped threshold to move before the item works.

---

# B. A reconstructed parent's reliability, as a ranking

## What is already measured, and is therefore not remeasured

Standing on `audit/rebuild-best-preregistration-2026-12-10.md`, committed, and on
`audit/rebuild-s2-contamination.ts`, the harness that produced it. Against the GSE148488 father's own
measured array, over the 367,642 markers his eight-product reconstruction shares with it:

    contamination over every shared marker        0.01997     the banner declares 0.01067
    contamination over S2, the set r is read on   0.06592     3.30x the whole set, 6.2x the banner
    contamination outside S2                      0.01678

S2 is the markers where the allele the parent LACKS has founder frequency `COMMON_ALLELE_MIN` or
more, which is 6.49% of the retained set. A common minor allele is exactly the condition under which
the parent is genuinely heterozygous, so the one subset the copy-state share must read is the subset
the reconstruction is most often wrong about. The understatement is structural, not a bug.

That lane's rule R8 had the reference predict its own S2 contamination as an ABSOLUTE figure, from
the products and the founder panel alone, and FAILED its own bar: 0.15374 predicted against 0.06592
measured, 2.33x against a bar of 1.5. Two of its three criteria passed: the chromosome its model
ranked worst was among the three worst measured, and Spearman over the 22 autosomes was 0.6962. It
left a ranking rule to a later lane rather than restating its bar after seeing the result.

## The statement, and why it is a ranking

An absolute figure is not supportable at 2.33x. An ORDER over chromosomes is a weaker claim and the
measurement that failed the absolute bar passed both rank criteria. So the reference states which
chromosomes it is least reliable on, and states no number.

THE RULE. A reconstructed reference declares, from the products and the founder panel alone with no
parental array, the k = 3 autosomes on which its own model ranks its S2 contamination highest. k is
inherited from R8's second criterion, which was already written on "the three worst", so it is not a
choice made here. The per-chromosome statistic is the mean over that chromosome's retained S2 markers
of

    1 - oneParentGain.rebuiltHomWeight(q, m) = 2q(1-q) 2^-m / [ (1-q)^2 + 2q(1-q) 2^-m ]

where q is the founder frequency of the allele the call lacks and m is how many products called that
marker homozygously. Both functions already exist and both already ship. NO NEW CONSTANT. NO CALL
CHANGES: the ranking is printed, never gated on, so it cannot move a census row in either direction.

## Why the bar is not stated on the eight-product rebuild

R8's table for the eight-product rebuild is committed and was read before this file was written: the
model's worst three are chr19, chr1, chr22, the measured worst three are chr1, chr19, chr11, and
Spearman is 0.6962. Writing a bar on those quantities, on that rebuild, would be fitting a bar to a
result already in hand, whatever number the bar carried. So the bar is placed on rebuilds whose
per-chromosome ranking has never been measured.

The eight real haploid paternal pronuclei of GSE148488 are split into the two DISJOINT four-product
sets in GSM order: {GSM4774680, GSM4774681, GSM4774682, GSM4774683} and {GSM4774684, GSM4774685,
GSM4774686, GSM4774687}. Each half is built by the shipped `ProductSet.build` with the depth the
shipped `chooseM` picks for it and the shipped founder panel, and each is scored against the father's
own measured array. Two real reconstructions of a real parent from real arrays, neither of which has
had its ranking measured. Every chromosome carrying at least 50 retained S2 markers is included;
`rebuild-s2-contamination.ts` already uses that floor and it is inherited.

## B1 to B5, the bars, written before anything was run

For EACH of the two half-rebuilds INDEPENDENTLY, all three of:

- **B1.** At least 2 of the 3 chromosomes the model names are among the measured worst 6. Under a
  ranking carrying no information the chance of that is 260/1540 = 0.169 over 22 autosomes, so this
  is a real bar on each half and about 0.029 on both together.
- **B2.** The median measured S2 contamination over the 3 chromosomes named is at least 1.5x the
  median over the chromosomes not named. A MAGNITUDE condition, not a rank one: a ranking whose top
  is no worse than the rest is a ranking nobody should be shown, however well it correlates.
- **B3.** Spearman rank correlation of the model against the measured figure, over those
  chromosomes, at or above 0.5. The same figure R8's third criterion used, measured on a rebuild it
  was not measured on.

And for the eight-product rebuild that ships:

- **B4.** B2 holds on it. This is the one of the three criteria R8 did not measure, so it is a bar.
  B1 and B3 on the eight-product rebuild are REPORTED AS ALREADY KNOWN and are not counted as passed
  bars, for the reason given above.
- **B5.** `npx tsc -b` clean, `scripts/checks.sh` passes whole, `scripts/release-check.sh` passes.

IF ANY OF B1 TO B4 FAILS, NOTHING IS WRITTEN. No banner line, no limit, no ranking anywhere. The
measured understatement is then reported in this file as a finding only, exactly as R8 reported its
own failure, and the code is not shipped.

## What this does not do, stated before it was tried

- It does not narrow the remaining gap of one confirmed row. R6 and R7 of the prior lane establish
  that the error cannot be corrected from the products alone, and this item corrects nothing: it
  reports.
- It cannot have caught either of the two false maternal rows the rebuild adds. That lane measured
  it: one of them sits on chr13 of its cell, where the rebuild's own S2 contamination is 0.0361,
  BELOW the corpus median of 0.0590. No per-chromosome reliability figure, however well calibrated,
  reaches a chromosome the reconstruction is cleaner than average about. Saying so is part of the
  statement's honesty, not a caveat added later.
- It states no figure. The declared contamination in the banner is left exactly as it is, because
  changing it to the S2 figure would make the one number a reader compares across runs mean
  something different from run to run, and because the model that would compute it without a
  parental array overstates it by 2.33x.

## What would withdraw item B

1. Either half-rebuild failing any of B1, B2, B3.
2. The eight-product rebuild failing B2.
3. Any census row moving. The ranking is printed and never read by a call, so a moved row means it
   is wired somewhere it must not be.
4. Needing any shipped threshold or any new constant before it works.

---

# Both items

- One self-check per new module, `<module>.check.ts` in `web/src`, `node:assert`, comments that state
  the constraint rather than the story.
- No patient identifier in any tracked file. Rows of the manuscript's tables are "Table S2 row N".
- An absence is recorded as an absence and never defaulted. That is the whole of both items: A stops
  the allele channel from reporting a measurement it did not make, and B stops the reconstruction
  from declaring one genome-wide number as though it applied to every chromosome equally.
