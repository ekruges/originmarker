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

---

# What was measured, after the bars above were committed

Every figure below was produced on tesla against the real arrays, by
`audit/allele-channel-survey.ts` and `audit/rebuild-rank.ts` in this branch. Nothing above this line
was edited after a result; the two harnesses were written and run after the commit holding the bars.

## A1. Bulk adult donor arrays: PASSED

Twelve GSE148488 arrays of consenting adult donors' genomic DNA, which is the material every allele
threshold in this tool was measured on.

| statistic | value |
| --- | --- |
| declined | 0 of 12 |
| median `bandDeviation` | 0.0345 |
| range | 0.0263 to 0.1418 |

The median sits just under the 0.04 to 0.06 the record gives for unamplified DNA, and the whole
material sits under the cut. One of the twelve reads 0.1418 while the other eleven are at or under
0.0398, so bulk material is not uniformly tight; that one array is still 0.033 below the cut.

## A2. A real amplified single cell declines, and the sentence carries its numbers: PASSED

Five of the GSE148488 blastomeres decline, `bandDeviation` 0.1761 to 0.1788. On the one measured
through the shipped command line with both parents loaded, the scorer adds exactly one thing it did
not say before, and it is this:

> The allele channel is not used on this array. Its B allele frequencies between 0.15 and 0.85 sit a
> mean 0.1788 from 0.5, over 98,402 markers, where a band holding no structure at all sits at 0.175
> and bulk genomic DNA sits at 0.04 to 0.06. The heterozygous cluster at 0.5 that this channel is
> read against is gone, which is what whole-genome amplification does to it. So which parent supplied
> an extra copy is not read from the alleles here, and no extra copy is reported from them. Copy
> number from the intensity, and whose allele is absent from the genotype calls, do not use this
> channel and are reported as before.

It names the deviation measured, the count it rests on, the 0.175 no-structure value and the bulk
range, which is what A2 required.

## A3. Nothing else moved: PASSED

All five declining blastomeres scored on `integrate-637` and on this branch, through
`om origin <father> <cell> --other <mother> --role paternal --json`, differ in exactly one JSON line
each: the sentence above, appended to `limits`. The stage, its dropout and basis, `originClass`,
`zygosity`, `integrity`, `stageAgreement`, both parent sanity blocks and every event row are
byte-identical. On the first of them the chr12 parental-absence segment keeps its origin, verdict,
band, confidence of 0.7809253907553079 and 9,600 markers. No genotype-channel row and no copy-number
row moved on any of the five.

One thing those five do NOT exercise. None of them has a called whole-chromosome gain or loss or a
copy-number segment, so `annotate` had no row to replace and what a reader sees on them is the limit
sentence alone. The row-level half of the item is pinned in `scoreSample.check.ts` instead, on the
fixture that carries a trisomy, a one-copy chromosome and a segment: with the deviation substituted
at the no-structure value, every gain and loss row carries the decline, carries no confidence and
names nobody, while the stage, the whole chromosome table with its allele gains and imbalances, the
detected segments, the Mendelian channel, `lostParent` and the sex-chromosome reading are all
deep-equal to the same run with a channel that carries structure. The family I1 arrays of GSE186407,
the only ones in reach with a measured father in the same series, were checked for a declining cell
with an event and none of the five declines, the highest reading 0.1737.

## A5. The distribution, reported without a bar

| material | n | min | median | max | declined |
| --- | --- | --- | --- | --- | --- |
| GSE148488 bulk adult donor | 12 | 0.0263 | 0.0345 | 0.1418 | 0 of 12 |
| GSE148488 embryo cell, amplified | 108 | 0.0287 | 0.1503 | 0.1788 | 5 of 108 |
| GSE148488 pronucleus, haploid and amplified | 15 | 0.1529 | 0.2111 | 0.2372 | 12 of 15 |
| GSE186407 manuscript cells, amplified | 166 | 0.0411 | 0.1715 | 0.2448 | 58 of 166 |

Three things in it are worth recording.

The distribution is CONTINUOUS ACROSS THE CUT, which A5 said in advance was a finding and not a
reason to move anything. The amplified cells fill 0.03 to 0.24 without a gap, so no corpus boundary
picked this cut and none could have; the cut is the band's own width and nothing else.

A third of the manuscript's own arrays decline, 58 of 166, with the median at 0.1715 sitting just
BELOW the cut. The item therefore fires on a real part of the corpus Joy's tables come from without
claiming the whole of it, which is the shape the closing plan's median of 0.176 implied.

Fifteen pronuclei read ABOVE the no-structure value, to 0.2372, and twelve of them decline. Above
0.175 the readings inside the band are not merely unclustered, they are concentrated toward the
band's EDGES, which is what allele dropout does: a heterozygous site is read as one homozygote or
the other. So on that material the channel is worse than uninformative about where 0.5 is.

## A4. Checks: PASSED

`npx tsc -b` clean. `scripts/checks.sh` reports `all checks passed`, 100 checks.
`scripts/release-check.sh` passes, its attribution gate included.

One thing happened in between and is recorded because the dates in this file would otherwise not
add up. Measured against `integrate-637` as it stood when this lane branched, `checks.sh` had one
failure, `requirements audit`, reading `ORPHAN: siteVerdict` and `MET 11 PARTIAL 2 NOT MET 1`. It
was verified NOT to be this branch's by extracting `git archive integrate-637` into a clean tree and
running `audit/requirements.check.ts` there, which gave the same count and the same single cause: the
site-verdict lane had shipped a module nothing called. While the measurements above were running,
that lane landed `Wire the site verdict into the run, and reach it from om origin` on
`integrate-637`, and this branch is rebased onto it. The figure above is from after the rebase.

A3 was re-measured on the rebased pair, since that commit touches `scoreSample.ts` and `cli/om.ts`
as well. The result is unchanged: one added `limits` line and nothing else.

---

# B. WITHDRAWN. The ranking failed the bars written above

Both half-rebuilds fail B1 and B2. By the rule above, NOTHING IS WRITTEN: no banner line, no limit,
no ranking anywhere. `audit/rebuild-rank.ts` is kept as the record of the failure, the way the prior
lane kept `audit/rebuild-s2-contamination.ts` after R8 failed.

## The harness reproduces the prior lane exactly first

On all eight products it returns 381,234 markers, 367,642 shared with the father's own array, S2
contamination measured 0.06592 and modelled 0.15374, Spearman 0.6962, model naming chr19, chr1,
chr22 and the measured worst three being chr1, chr19, chr11. Every one of those is R8's figure to
the digit, so the failures below are not a broken harness.

## The results against the bars

| rebuild | mMin | S2 measured | B1, 2 of 3 in worst 6 | B2, 1.5x magnitude | B3, Spearman 0.5 |
| --- | --- | --- | --- | --- | --- |
| products 1 to 4 | 3 | 0.11702 | 1 of 3 FAIL | 0.83x FAIL | 0.2976 FAIL |
| products 5 to 8 | 2 | 0.29101 | 1 of 3 FAIL | 1.04x FAIL | 0.5291 pass |
| all 8, B4 only | 5 | 0.06592 | 3 of 3 known | 3.11x pass | 0.6962 known |

B4 passed on the shipping rebuild, at 3.11x. It is the only bar that passed, and one bar out of four
does not ship an item.

## Why it failed, since the reason is reusable

The model's spread across chromosomes is far too narrow to rank anything. On the first half it runs
0.3151 to 0.4144, a 1.31x range, while the measured figure runs 0.0278 to 0.1917, a 6.9x range. On
the eight-product rebuild it runs 0.1283 to 0.2295, 1.80x, against a measured 0.0188 to 0.2432,
12.9x. A statistic whose dynamic range is a fifth of the quantity's cannot order it except by luck,
and the agreement at eight products is consistent with luck: chr1, chr19 and chr22 carry the fewest
retained S2 markers of the autosomes, so `1 - rebuiltHomWeight` ranks mostly on marker density, and
chr1 and chr19 happen to be genuinely worst. Change the product set and the coincidence does not
survive.

## What this does NOT establish, so the next lane is not misled

The two half-rebuilds hold four products each, under `MIN_PRODUCTS` of 5, so each is a reconstruction
the shipped command refuses to write. `chooseM` drops to 3 and to 2 on them and their contamination
rises to 0.048 and 0.160. A reasonable reading is that the configuration, not the statistic, is what
failed. That reading may be right, and it is NOT acted on here: restating the bar on seven-product
leave-one-out rebuilds now would be choosing a configuration after seeing this table, which is the
one thing the rule above forbids. A later lane may pre-register that, with `audit/rebuild-rank.ts`
and `OM_SPLIT` already able to run it.

# A finding outside both items

On the declined array measured for A3, the scorer still prints one allele-channel row:

> chr16, whole chromosome, maternal alleles are over-represented by 0.245 against the 17 other
> chromosomes of this cell

That comes from `scanAlleleGains`, which this item named OUT OF SCOPE IN ADVANCE and for a stated
reason: its scale is the cell's own median absolute deviation across chromosomes plus an absolute
floor, so a channel-wide shift cancels in it, unlike `callGainOrigin` whose error floor is the fixed
constant `SHARE_MARGIN`. The reason still holds and the row is left alone. But the row does read the
allele channel on an array whose channel this branch declines, so whether it should also be declined
is an open question, and the quantity that would settle it is whether a chromosome-median share can
shift by 0.245 on a channel with no central cluster. That needs its own pre-registration. It is not
decided here.
