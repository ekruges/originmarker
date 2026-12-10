# Cohort normalization of raw X and Y: what the 5,062 arrays gave

The measurement for `NORM-XY-rule.md` and `NORM-XY-2-rule.md`. Both rule files were committed on
their own, each before the pass it governs was run, and neither has been edited since. Nothing
below moved a bar. Run 2026-12-10 on the whole of GSE39332.

VERDICT, STATED FIRST. Bars 1, 2 and 3 are MET by both centre searches. BAR 4 IS MISSED BY BOTH,
and the measurement that establishes why is below: the triploidy statistic that rule 1 fixed does
not separate known-diploid adult blood from miscarriage tissue at all, so it was never going to
find the 4.8% of triploidies the paper reports. That is a recorded failure of a pre-registered
statistic, not a tuning opportunity, and the statistic is dropped rather than adjusted.

## What was read

| | GPL8856, v1.0 | GPL13829, v2.1 |
| --- | --- | --- |
| arrays | 3,033 | 2,029 |
| markers in the matrix | 299,671 | 297,481 |
| control blood arrays | 1,327 | 846 |
| products of conception | 1,652 | 1,181 |
| control cells accumulated | 397,280,361 | 251,608,887 |
| cells rejected as unmeasurable | 383,056 (0.096%) | 60,039 (0.024%) |
| cohort digest | `1e03c19531dc887a...` | `a978ab4200e3e506...` |

5,062 arrays in all, with 56 in neither group: 51 buccal, 2 stem cell, 1 semen and 2 whose subject
the series does not state, each excluded by name in the rule. Every one of the ten matrices' columns
resolved to a series sample, no array appeared twice, and the marker order is identical across the
matrices of a platform, which is what lets a platform's control arrays be pooled at all.

Chromosome joined for 294,602 of 297,481 markers on v2.1 (99.03%) and 291,744 of 299,671 on v1.0
(97.36%). Unjoined markers still carry both channels and are excluded from every per-chromosome
statistic, as the rule says.

## Bar 1, marker resolution. MET by both searches

Required: BAF on at least 50% of markers and LRR on at least 90%, on each platform.

| | two iterations | converged |
| --- | --- | --- |
| GPL8856 BAF | 237,482 of 299,671 = 79.25% | 237,053 = 79.10% |
| GPL8856 LRR | 299,664 = 99.998% | 299,664 = 99.998% |
| GPL13829 BAF | 218,331 of 297,481 = 73.39% | 214,852 = 72.22% |
| GPL13829 LRR | 297,479 = 99.999% | 297,479 = 99.999% |

Why the markers that did not resolve did not, on the converged search: 61,873 on v1.0 and 81,439 on
v2.1 are MISSING A GENOTYPE CLASS, which is the predicted and stated consequence of MIN_CLUSTER_N.
A marker whose rarer homozygote never appears 20 times in 846 or 1,327 adults has no third centre,
and the rule refuses to extrapolate one. 738 and 1,188 have centres closer than 0.10. Seven and two
markers reached no class at all. Every one of them is reported unresolved with its reason, and none
carries a forced value.

## Bar 2, the known-diploid control arrays. MET by both

The control arrays are adult blood. Diploid is the independently known answer for all 2,173.

| | two iterations | converged | required |
| --- | --- | --- | --- |
| (a) every autosome within 0.15 of zero | 98.25% of 2,173 | 98.16% | >= 95% |
| (b) het band fraction inside 0.10 to 0.50 | 96.87% | 97.33% | >= 95% |

All 2,173 control arrays had all 22 autosomes scored, so none was excluded from (a) for thinness.
The worst-autosome deviation over controls runs 0.04 at the median and 0.11 at the 95th percentile,
against a 0.15 ceiling that is itself under a third of the smallest real whole-chromosome event.

The heterozygote band fraction over control arrays sits at 0.356 at the median on the converged
search, which is where a diploid array on a common-SNP panel belongs, and its 5th percentile rose
from 0.144 to 0.171 when the centre search was allowed to converge. That is the clearest single
sign that the converged centres are the better ones: the same arrays, the same markers, a tighter
diploid read.

## Bar 3, the cohort against Levy et al. 2014. MET by both

| | two iterations | converged | required |
| --- | --- | --- | --- |
| (a) POC aneuploid rate against control rate | 28.66% against 1.75%, 16.4x | 28.66% against 1.84%, 15.6x | >= 4x |
| (b) POC rate inside 20% to 60% | 28.66% | 28.66% | in range |
| (c) gains outnumber losses, POC autosomal calls | 785 against 265 | 789 against 256 | gains more |

812 of 2,833 products-of-conception arrays carry at least one whole autosome off its own array's
median by 0.15 or more, against 38 of 2,173 control bloods. The control rate of 1.75% is the false
positive rate of this crude caller on arrays whose answer is known, measured rather than assumed,
and it is a third of the 5% that bar 2 bounds it at.

Against the paper: Levy reports 945 aneuploidies among 2,389 specimens, 39.6%. This caller finds
28.66% among 2,833 arrays. It is BELOW the published figure and that is the expected direction: the
caller has no segmental arm at all, so every structural abnormality and every sub-chromosomal event
in the published 1,106 is invisible to it, and 22.0% of the published specimens are maternal cell
contamination, which is diploid maternal DNA and reads as diploid here because it is. The rate moves
decisively toward the published count and away from the control rate, which is what the bar asked.

The gain-to-loss ratio is the sharpest result on this page. 789 gains against 256 losses among the
products of conception, against 26 gains and 49 losses among the controls. The POC calls are 3.1
times more often gains than losses; the control calls, which are noise by construction, are
slightly LOSS biased. Autosomal trisomy dominating the first-trimester loss spectrum while
autosomal monosomy is almost absent from it is exactly the published biology, and a log R ratio with
an inverted sign or a wrong reference could not produce it.

## Bar 4, triploidy. MISSED by both, and the statistic is dropped

Required: products-of-conception arrays above the 99.9th percentile of the control distribution of
the triploid-strip ratio, between 1% and 15% of them. Levy reports 114 triploidies, 4.8%.

| | two iterations | converged |
| --- | --- | --- |
| cut, the control 99.9th percentile | 6.7623 | 7.2134 |
| POC arrays above it | 4 of 2,833 = 0.14% | 5 of 2,833 = 0.18% |

MISSED, by a factor of seven, on both searches. The measurement that establishes WHY, rather than
leaving it as a near miss, is that the two distributions are the same distribution. On the converged
search, the ratio's percentiles over the 2,173 known-diploid controls are 0.0135 at the median and
0.759 at the 95th; over the 2,833 products of conception they are 0.0254 and 0.738. The 95th
percentile of the group that contains roughly 136 triploidies is LOWER than the 95th percentile of
the group that contains none.

What the statistic was measuring instead: per-array allele-fraction noise. Over control arrays the
correlation between the log of the ratio and the array's heterozygote band fraction is -0.86. The
twenty control arrays with the highest ratio have a median het band fraction of 0.0385 against 0.356
for controls as a whole, on the same marker count. They are failed arrays, not triploid adults, and
a cut set at the 99.9th percentile of 2,173 arrays is the second highest value in that tail, so the
bar's cut was set by the two worst control arrays in the corpus.

The strips the rule fixed are 0.0667 wide and sit immediately outside the project's own heterozygote
band. At the allele-fraction precision this stage reaches, the spill from band to strip on a noisy
array is larger than the whole signal a triploid puts there. That is a measured limit on the
statistic and it says nothing about whether the channel is right: bar 2(b) shows the same allele
fractions reading 2,173 known diploids correctly on the same arrays.

A triploidy test that works has to separate a displaced band from a widened one, which this ratio
cannot do because it counts occupancy and not shape. That is a separate measurement with its own
pre-registration, and no version of it was run here. The statistic above is dropped, not retuned.

## The first rule's stated ceiling, measured

`NORM-XY-rule.md` fixed two Lloyd iterations and stated that a marker whose clusters are displaced
too far for two steps gets wrong centres. That ceiling is large.

| | GPL8856 | GPL13829 |
| --- | --- | --- |
| markers both searches resolve | 235,309 | 212,918 |
| of those, a centre moved over 0.02 | 79,769 = 33.9% | 76,948 = 36.1% |
| moved over 0.05 | 47,403 | 49,651 |
| moved over 0.10 | 17,989 | 25,032 |
| converged AB centre above 2/3 | 21,837 = 9.2% | 37,097 = 17.3% |

The cause is a fact about the chip rather than about any sample. A heterozygote on HumanCytoSNP-12
does not sit at theta = 1/2: its centre is 0.598 at the median on v1.0 and 0.617 on v2.1, so the B
channel reads about 40% brighter than the A channel at an equal-allele cell. Seeds at 1/6, 1/2, 5/6
put the first assignment boundary at 2/3, which splits every AB cluster above it, and the second
iteration inherits the split. The two-iteration AB distribution is visibly truncated against that
boundary, with its 95th percentile at 0.656 and 0.673; converged it is 0.686 and 0.707.

The converged search took 18 iterations on v1.0 and 19 on v2.1, each reaching an exact fixed point
with no centre moving at all on the last step.

## Which result stands

Both are recorded. THE CONVERGED SEARCH IS THE ONE TO USE: its centres are at a fixed point, its AB
distribution is not truncated by its own initial boundary, and it reads the 2,173 known diploids
with a tighter heterozygote band. It resolves marginally FEWER markers for a B allele fraction,
79.10% against 79.25% and 72.22% against 73.39%, and that is the right direction: correcting the
centres reveals markers whose apparent three classes were an artefact of the split, and they are
then reported unresolved rather than carried.

Neither search met all four bars. The stage turns GSE39332's raw X and Y into both channels, on
roughly three quarters of the markers for the allele fraction and all but a handful for the
intensity, with every unresolved marker reported as unresolved and every value tagged with the
cohort that produced it. What it has not shown is that its allele fraction can see triploidy, and
the reason is a statistic that was fixed before it could be known to be the wrong one.

## Which chromosomes the calls landed on. Not a bar, and the strongest corroboration here

No bar asked this and no threshold is attached to it. It is reported because it is the one result on
this page that could not have come out right by accident. Ranking the 22 autosomes by how many
products-of-conception arrays were called a gain on them, on the converged search:

| chromosome | POC gains | POC losses | control gains | control losses |
| --- | --- | --- | --- | --- |
| 16 | 139 | 6 | 2 | 1 |
| 22 | 132 | 75 | 10 | 21 |
| 15 | 107 | 1 | 0 | 0 |
| 21 | 65 | 13 | 0 | 0 |
| 13 | 39 | 4 | 0 | 0 |
| 14 | 29 | 1 | 0 | 0 |
| 18 | 28 | 1 | 0 | 0 |
| 20 | 28 | 9 | 2 | 0 |
| 19 | 27 | 115 | 10 | 20 |
| 7 | 25 | 0 | 0 | 0 |

Trisomy 16 first, then 22, 15, 21, 13, 14 and 18, is the published spectrum of first-trimester
pregnancy loss. Nothing in this stage knows that ordering: the caller takes a per-chromosome median
against the array's own autosomal median and compares it to one number, and the centres were
estimated on adult blood that carries none of these trisomies. A log R ratio that was noise, or
whose reference was wrong, would spread its calls across the autosomes by chromosome size and
marker density rather than reproduce a biological rank order.

Two rows are the artefact showing, and they are left in rather than filtered. Chromosome 19 has 115
POC losses against 27 gains, and chromosome 22 has 75 losses, and both are the only rows where the
CONTROL arrays also carry double-figure calls. Those two are the GC-extreme chromosomes of this
chip, where intensity behaves worst, and the control counts beside them are what says so. They
inflate the loss column and the gain-to-loss ratio of bar 3(c) is 3.1 to 1 despite them.

Chromosome X was excluded from the caller, which reads autosomes 1 to 22 only, and the reason is
visible in the same table's margin: 935 products-of-conception arrays read as a loss on X and 2 as a
gain, which is a male fetus carrying one X against a diploid autosomal reference. That is the sexing
signal, not an abnormality, and a caller that counted it would have reported a third of the series
as aneuploid on X alone.

## Reproducing it

    audit/norm/precheck.py   the array census and the control split, from the series metadata
    audit/norm/xynorm.py     hist, then derive, then apply
    audit/norm/bars.py       the four bars, with no threshold of its own
    audit/norm/ceiling.py    the first rule's ceiling, from the two centre tables
    audit/norm/fixture.py    the parity fixture web/src/clusterCentres.check.ts asserts against

The per-marker 50-bin statistic is 208 MB a platform and is the only intermediate worth keeping: it
is a property of the cohort and of the arrays, not of the search that reads centres off it, so both
searches above were derived from one pass over the 6.5 GB rather than two.

