# Rebuilding the missing parent: where the remaining gap is, and what may be changed

Written 2026-12-10T04:53Z, before any run in this lane that could move a threshold. Nothing below
is adjusted after a result is seen. A rule that fails its bar is recorded as dropped.

## What is already measured, and is therefore not remeasured

Standing on these, each already committed:

- `audit/validate/scorecards/6.36.0.json`, census block: with the measured father the published table
  confirms the parent on 91 lost chromosomes, with the rebuilt father on 90, with both measured
  parents on 89. Contradicted 7 / 8 / 5. Wrong-parent 2 / 2 / 2.
- `audit/opposite-hom-rebuild-preregistration.txt`: twelve configurations of the diploid-sibling
  rebuild, best precision 0.7107 against a pre-registered 0.95. Closed with two exact requirements.
- `audit/CONSULT-rebuilding-the-missing-parent-from-diploid-siblings.md`: the haploid rebuild
  verified against a measured parent, 0.0024 opposite-homozygote rate, hold-out 0.0071, negative
  control 0.1117.
- `web/src/inferredReference.ts`: the m sweep (ascertainment against contamination) and the
  agreement excess, both measured against a real parental array.

## The gap, located before any change is proposed

From the committed census TSVs of the 6.36.0 run, lostParent rows, 102 in each arm:

  rows only the measured father makes:  chr7 paternal (published normal, contradicted)
                                        chr1 maternal (published monosomy 1 (mat), CONFIRMED)
  rows only the rebuilt father makes:   chr13 maternal and chr15 maternal, one cell,
                                        both published normal, both contradicted

Underneath, over 638 chromosomes carrying a copy-state call in both arms, the state agrees on
633, which is 0.9922. The five that differ are the whole gap.

## The rules, each with its bar, written before it is measured

### R1 The gap is near-bar noise, not bias (descriptive, sets no threshold)

CLAIM. The rebuild's error on the copy-state share r is small and centred, and the state flips are
chromosomes that already sat close to a hard bar.

MEASURED. Over the 599 chromosomes with a finite r in both arms: delta r = r(rebuilt) -
r(measured). Reported as mean, median, sd, and the per-state breakdown. No bar: this is a
description of committed output and no constant moves on it.

### R2 The rebuild compresses r toward disomic

CLAIM. Error in the parental genotype dilutes the allele contrast, so r regresses toward the
disomic middle: chromosomes measured other-lost (r near 0) move up, chromosomes measured
parent-lost (r near 1) move down, disomic chromosomes barely move.

NO BAR, AND THE HONEST REASON. The per-state means were read off the committed TSVs BEFORE this
rule was written, so R2 is a description of an existing measurement and not a prediction that
survived a test. It is recorded as descriptive. It is not used to justify any change, and no
constant moves on it. Stating it as pre-registered would have been false.

### R3 Per-marker depth in the rebuilt file (CANDIDATE CHANGE)

RULE. `build()` knows, per retained marker, how many products agreed there (m, between mMin and
n). That number is discarded: the file writes a genotype column only, and `rebuiltHomWeight(q, m)`
is then applied downstream with the genome-wide `mMin` for every marker. The change writes the
per-marker m and uses it where the genome-wide figure is used now.

BAR. The change ships only if, on the census, confirmed >= 91 and contradicted <= 7 and
wrong-parent <= 2. A change that moves no row is a change that is not worth its diff and is
dropped.

PREDICTED TO FAIL, recorded now so the prediction is on the record before the run:
`rebuiltHomWeight(q, m) = (1-q)/((1-q) + 2q*2^-m)` moves from 0.9739 at m=5 to 0.9967 at m=8 for
q=0.3, and from 0.9412 to 0.9922 at q=0.5. `weightedShareR` is a ratio of weighted means, so a
relative reweighting of at most a few percent cannot move r by the 0.01 to 0.09 that separates
these calls from their bars. If the arithmetic is right this is dropped without a run.

### R4 A rebuilt parent's copy state refuses where its own noise reaches the bar (CANDIDATE CHANGE)

RULE. With a rebuilt parent, a copy-state call whose r lies within its own standard error of
OTHER_LOST_MAX or PARENT_LOST_MIN is `undecided` rather than called. The standard error is computed
from the chromosome's own markers, se(r) = sd(y over S2) / sqrt(n2) / ((1 - 2 base) x mean q), and
the multiple is the project's existing CARRY_Z of 2.5. NO NEW CONSTANT IS INTRODUCED, and the width
is therefore not available for tuning.

BAR. Confirmed must not fall below 91 and contradicted must not exceed 7, both against the measured
father's own 91 and 7. Withholding a row is not a confirmed row: a rule that reaches 91 only by
moving true rows into `undecided` fails, because `undecided` is scored as neither.

WHY IT MAY FAIL, recorded now: the chr1 failure is systematic within the chromosome rather than
sampling noise, so its standard error may be small while its error is large. If se(r) does not
reach 0.184 on that chromosome the rule cannot recover the lost confirmed row, and if it reaches
0.038 and 0.012 on the two false ones it removes them. Recovering 1 and removing 2 would give
confirmed 90 and contradicted 6, which FAILS the bar as written because confirmed stays at 90.

### R5 Honest reporting of what cannot be closed

No bar. Whatever survives, the report states the number of chromosomes whose state the rebuild
cannot reproduce and the mechanism for each, and names the material a laboratory would need.

## Standing constraints

- Judged on real public arrays only: the GSE148488 corpus on tesla, the measured father's own
  array, and the eight-pronucleus rebuild at /root/recon-father-final.probes (banner: 8 products,
  mMin 5, 381,234 markers, contamination 1.067%, parent heterozygosity 19.295%).
- No bar below is moved after a result. A failed rule is reported as dropped with its number.

### R6 The copy state reads a rebuilt parent's markers at the weight they deserve (CANDIDATE CHANGE)

Written 2026-12-10T05:3xZ, after R1/R2 and the contamination measurement below, before any run of
this rule.

WHAT THE MEASUREMENT FOUND, and it is the reason this rule exists. Against the father's own array,
over the 367,642 markers the rebuild and the measured array share:

  contamination over ALL shared markers          0.01997   (the banner declares 0.01067)
  contamination over S2, the set r is read on     0.06592   <-- 3.3x higher
  contamination outside S2                        0.01678

S2 is markers where the allele the parent LACKS has founder frequency 0.5 or more, which is
6.49% of the retained set. A common minor allele is exactly the condition under which the parent
is likely to be genuinely heterozygous, so the marker subset the copy-state share must use is the
subset where the rebuild is most often wrong. Per chromosome the S2 figure runs from 0.0188 to
0.24317, median 0.05483, and chr1 is 4.4x the median on the very chromosome whose published
monosomy the rebuilt father loses.

THE RULE. `oneParentGain.rebuiltHomWeight(q, m)` is the probability that a rebuilt homozygote is
really homozygous, and it is already computed, already applied to the gain share, and explicitly
NOT applied to the copy state: scoreSample.ts says "the copy state keeps the unweighted r". With a
rebuilt parent the copy state is changed to read the weighted share, which is the quantity
`weightedShareR` already returns and which `shareWByChrom` is already accumulating for the gain
test. A measured parent is untouched, because every weight there is 1.

NO NEW CONSTANT. The weight, its formula and its inputs all exist; only the consumer changes.

BAR, fixed before the run. On the census, against the rebuilt father:

  confirmed      must be >= 91      (the measured father's own figure; 90 today)
  contradicted   must be <= 7       (the measured father's own figure; 8 today)
  wrong-parent   must be <= 2       (unchanged today)

and the measured-father and both-parents arms must not move at all, since the weight cannot reach
them. All three conditions must hold together. If confirmed reaches 91 but contradicted exceeds 7,
the rule FAILS and is dropped: trading a false row for a true one at parity is not an improvement.

WHY IT MAY FAIL, recorded before the run. `weightedShareR` divides the weighted mean of y by the
weighted mean of q, so down-weighting high-q markers lowers the numerator and the denominator
together and the two effects partly cancel. The weight may therefore move r far less than the
contamination it is correcting for, and it may move the 480 chromosomes that currently agree.

### R7 A count-aware uniform-window test (CANDIDATE CHANGE, DROPPED BEFORE IMPLEMENTATION)

RULE, written before it was measured. `uniformWindows` masks a window whose disagreement ratio is
under UNIFORM_RELATIVE_MAX of the genome's median. That bar ignores how many markers a window
holds, so a window of 51 markers and one of 1,061 are judged alike. The rule replaces it with the
deficit in standard errors of the window's disagreement count against a binomial whose rate is the
window's own founder heterozygosity times the genome's median ratio, at the project's existing
CARRY_Z. No new constant.

BAR. The replacement must separate contaminated windows from clean ones BETTER than the relative
bar does, measured against the father's own array: the mean contamination of the windows it masks
must exceed that of the windows the relative bar masks, at an equal or smaller number of windows
masked. Only then is it implemented, and only then does it go to the census.

RESULT: FAILS, and it is dropped without being written. Mean contamination of the retained markers,
by decile of each statistic, over the 558 windows holding 30 or more retained markers:

  decile          0       1       2       3       4       5       6       7       8       9
  relative ratio  0.0920  0.0265  0.0207  0.0203  0.0170  0.0169  0.0161  0.0177  0.0158  0.0214
  deficit z       0.0905  0.0282  0.0202  0.0207  0.0168  0.0174  0.0164  0.0174  0.0183  0.0184

The two statistics are the same statistic. Both isolate one decile at roughly 0.09 and leave the
other nine flat at about 0.018, so neither carries information past the first decile, and the
count-aware form is marginally WORSE in the decile that matters (0.0905 against 0.0920). There is
no reformulation of this window test that closes the gap, and moving the VALUE of
UNIFORM_RELATIVE_MAX to catch more is tuning, which this lane does not do.

### R8 The reference reports the contamination of the marker set its consumer reads (CANDIDATE CHANGE)

RULE. A reconstructed reference declares one contamination figure, averaged over every retained
marker, and the copy-state share is read on S2 alone. Measured, those are 0.01997 and 0.06592: the
declared figure understates the error on the channel that consumes it by 3.3 times against the
retained set and by 6.2 times against the 0.01067 the banner states. The reference will additionally
declare the figure for S2, computed from the products and the founder panel with no parental array,
as the mean over its retained S2 markers of

  1 - rebuiltHomWeight(q, m) = 2q(1-q) pAgree(m) / [ (1-q)^2 + 2q(1-q) pAgree(m) ]

which is a function that already exists in web/src/oneParentGain.ts. NO NEW CONSTANT, and NO CALL
CHANGES: the figure is reported, never gated on, so it cannot move a census row in either direction.

BAR, fixed before the validation runs. The figure ships only if it is a usable self-assessment,
all three together:

  1. genome-wide, model within a factor of 1.5 of the measured S2 contamination
  2. the chromosome the model ranks worst is among the three worst measured
  3. Spearman rank correlation of model against measured over the autosomes at or above 0.5

If any fails, no figure is written: a self-assessment that does not track the truth is worse than
none, and the measured understatement is then reported as a finding only.

================================================================================
RESULT
================================================================================

Every figure below is from the real public corpus: the GSE148488 father's own array, his eight
haploid pronuclei, the eight-pronucleus reconstruction built from them, the shipped founder panel
of 182 unrelated adults, and the 31 published cells of the refusal census. No generated data.

## R1 The gap, located

Over the 638 chromosomes carrying a copy-state call with both the measured and the rebuilt father,
the state agrees on 633, which is 0.9922. The five that differ are the entire gap:

  measured       rebuilt        r measured -> rebuilt   distance of r from its nearest bar
  disomic     -> other-lost     0.211 -> 0.162          0.011
  disomic     -> other-lost     0.282 -> 0.188          0.082
  parent-lost -> disomic        0.777 -> 0.707          0.027
  parent-lost -> disomic        0.752 -> 0.744          0.002
  other-lost  -> disomic        0.016 -> 0.294          0.184

At the level of scored rows, 102 in each arm:

  rows only the measured father makes   chr7 paternal, published normal, contradicted
                                        chr1 maternal, published monosomy 1 (mat), CONFIRMED
  rows only the rebuilt father makes    chr13 maternal and chr15 maternal, one cell,
                                        both published normal, both contradicted

So 91/7 becomes 90/8 by losing one true row, adding two false ones and dropping one false one.
Four of the five flips sit within 0.082 of a hard bar and three within 0.03, against a rebuild
error on r whose 90th percentile over the corpus is 0.056. Those four are inside the method's own
noise. The fifth is not: +0.278 is the largest r error in the corpus, p100 of 599.

## R2 The rebuild compresses r toward disomic (descriptive, read before the rule was written)

  delta r = r(rebuilt) - r(measured), over the 599 chromosomes with a finite r in both arms
    mean -0.0079   median -0.0110   sd 0.0371   |delta| median 0.0210, p90 0.0560, max 0.2780

  by the state the measured father called
    disomic      n=482   mean -0.0071   median -0.0100   sd 0.0324
    other-lost   n= 55   mean +0.0256   median +0.0190   sd 0.0478
    parent-lost  n= 62   mean -0.0433   median -0.0425   sd 0.0307

Chromosomes read near 0 move up, chromosomes read near 1 move down, and disomic chromosomes barely
move. Error in the parental genotype dilutes the allele contrast, so every reading regresses toward
the disomic middle. That is why a loss is the reading the rebuild costs: both loss states sit at the
ends of the range and both are pushed inward.

## Q1 How recovery scales with the number of pronuclei stacked

Averaged over 20 random subsets of the eight products at each n (every subset where there are 20 or
fewer), with mMin chosen per subset by the shipped rule, scored against the father's own array:

   n   mMin   coverage   contamination   marginal on n-1
   2   2.00    0.3534       0.09206
   3   2.25    0.4925       0.07689         -0.01518
   4   2.95    0.4824       0.05489         -0.02200
   5   3.00    0.5718       0.05227         -0.00262
   6   3.90    0.5066       0.03665         -0.01561
   7   4.00    0.5957       0.03482         -0.00184
   8   5.00    0.5137       0.02594         -0.00888

CONTAMINATION FALLS MONOTONICALLY, by a factor of 3.5 from two products to eight. COVERAGE DOES
NOT: it saws between 0.35 and 0.60, because contamination only falls when `chooseM` raises mMin and
each such step discards markers. A product that triggers an mMin step buys 0.009 to 0.022 of
contamination; one that does not buys 0.002.

WHERE IT SATURATES. mMin rises about once per 1.6 products, and contamination tracks the
per-allele agreement chance 2^-mMin, so contamination roughly halves per 1.6 products added. The
marginal gain has already fallen from 0.022 at the fourth product to 0.009 at the eighth. The knee
is at six products, and eight is past it.

THE NINTH, TENTH AND TWELFTH CANNOT BE MEASURED HERE, because eight products exist. Extrapolating
the fitted step pattern, and labelled as extrapolation rather than measurement: the ninth and tenth
would carry mMin to 6 and contamination to about 0.017, a marginal gain near 0.004 each, and the
twelfth would reach mMin 7 and about 0.011, a marginal gain near 0.003. The honest summary is that
this method is already in diminishing returns at eight and more pronuclei of the same quality buy
little.

## Q2 Which positions stay unrecoverable, and why

Every autosomal call of the father's own array, classified by what the eight products did there at
mMin 5 and no uniform mask:

     383298   0.4995   recovered correctly
     145303   0.1894   fewer than 5 products called it (m=4)
      87904   0.1146   products disagreed: he is heterozygous and the rebuild correctly says nothing
      81866   0.1067   fewer than 5 products called it (m=3)
      36991   0.0482   fewer than 5 products called it (m=2)
      15234   0.0199   fewer than 5 products called it (m=1)
      10226   0.0133   RETAINED BUT WRONG: he is heterozygous, the products agreed by chance
       5719   0.0075   no product gave a homozygous call (products spoke, only heterozygously)
        697   0.0009   RETAINED BUT WRONG: opposite homozygote
        131   0.0002   no product spoke at all

THE BINDING CAUSE IS DROPOUT, NOT MARKER DENSITY, and the decomposition settles it rather than
assuming it. Of the 279,394 positions fewer than five products called, only 131 are positions where
no product spoke and 1,494 where one did. The rest are positions the chip carries and the products
do reach:

  products that spoke at a position fewer than 5 of them called homozygously
    0 of 8:    131      4 of 8:  88675      8 of 8:  16441
    1 of 8:   1494      5 of 8:  56584
    2 of 8:   8400      6 of 8:  46378
    3 of 8:  33188      7 of 8:  33953

16,441 positions had all eight products speak and still failed the depth bar, because what they
said was a no-call or a heterozygous call, which a haploid genome cannot produce and which the
reader discards. That is amplification dropout, measured, not inferred.

GENUINE ABSENCE OF INFORMATION is the 0.1146 where the products disagreed. There the father IS
heterozygous and a reference of homozygous calls cannot represent him at all. Against his
heterozygosity of 0.1666 that is the majority of his heterozygous sites correctly identified and
withheld, and it is irreducible by construction rather than by dropout. This is the arithmetic
behind the eight-photographs description: the parts of the face that are missing are mostly the
parts where he has two different alleles, and no number of half-pictures makes a reference of
single alleles able to hold two.

## Q3 Whether the rebuild is biased, and whether the bias reaches the call

IT IS BIASED, AND THE BIAS IS NOT TOWARD AN ALLELE. It is toward the disomic middle, measured in
R2: other-lost +0.0256, parent-lost -0.0433, disomic -0.0071. An allelic bias would show as a
preference for asserting the common or the rare allele at missed heterozygous sites; the material
bias here is a compression of the statistic, and it propagates into origin calls in exactly the way
R1 shows, by pushing both loss states toward the state that names no parent.

AND THE BIAS IS CONCENTRATED, WHICH IS THE PART THAT COSTS A ROW. Contamination on the marker set
the copy-state share actually reads, against the father's own array, over the 367,642 markers the
reconstruction shares with it:

  every shared marker       0.01997     the reconstruction's banner declares 0.01067
  S2, the set r is read on  0.06592     3.30x the whole set, 6.2x the declared figure
  outside S2                0.01678

S2 is markers where the allele the parent LACKS has founder frequency 0.5 or more, 6.49% of the
retained set. A common minor allele is exactly the condition under which the parent is likely to be
genuinely heterozygous, so the one subset the copy state must use is the subset the reconstruction
is most often wrong about. Per chromosome the S2 figure runs 0.0188 to 0.2432, median 0.0590, and
the worst is 4.1x the median: chr1, which is the chromosome whose published monosomy the rebuilt
father loses. The chain from cause to lost row is closed.

WHY chr1. Its retained coverage is 0.2472 against about 0.52 elsewhere, and the uniform-window mask
has correctly removed 105 to 205 Mb of it, where S2 contamination runs 0.22 to 0.63. What is left
to read r from is the proximal half, which the mask keeps and which carries S2 contamination 0.07
to 0.43. On a chromosome bearing only the father's copy a missed heterozygous site reads the full
opposite allele rather than half of it, so 0.24 of S2 in error moves r by about +0.21 against the
+0.278 measured. The arithmetic and the measurement agree.

## Q4 Whether diploid siblings can contribute: ALREADY SETTLED, NOT REMEASURED

audit/opposite-hom-rebuild-preregistration.txt closes this over twelve configurations against a
pre-registered precision of 0.95. Best reached 0.7107 on GSE148488 and 0.7006 on GSE60909, and the
two requirements are exact: about thirty embryos CALLING at each marker from one couple, which is
fifty to seventy-five embryos arrayed, and a per-probe drop-in estimate from arrays confirmed
biparental. The largest single-couple set in GEO is fourteen. Nothing in this lane contradicts it
and nothing here reopens it.

## Q5 Whether reconstruction confidence reaches the final call

IT REACHES IT, AND THE NUMBER THAT ARRIVES IS THE WRONG ONE. The channel exists and is wired:
scoreSample.ts substitutes the banner's `hRetained` for a measured heterozygosity that would read
exactly 0 on an all-homozygous file, passes `spuriousAbsence` to `classify` as a floor, suppresses
the information tally for a rebuilt parent, and carries `mMin` into `rebuiltHomWeight` for the gain
share. A reconstructed genotype is NOT silently treated as observed.

What is wrong is the calibration of what propagates. All three quantities are genome-wide scalars,
and the one the copy state would need is understated by 6.2 times on the marker set it reads
(0.01067 declared against 0.06592 measured on S2) and by 4.1 times again on its worst chromosome
against its median. Nothing downstream can tell that chr1 of this reconstruction is far less
trustworthy than chr18 of it.

THREE WAYS TO CLOSE THAT WERE TRIED AGAINST BARS WRITTEN FIRST, AND ALL THREE FAILED. R6, R7 and R8
below. The gap of one confirmed row is not closed, and the reason is in R6: the estimator is
mathematically invariant to the only per-marker handle the products can supply.

## R6 RESULT: FAILS ITS BAR, DROPPED AND REVERTED

Implemented, typechecked, and run on the full census against the rebuilt father.

  measured father, the target     confirmed 91   contradicted 7   wrong-parent 2   adjudicate 2
  rebuilt father, 6.36.0          confirmed 90   contradicted 8   wrong-parent 2   adjudicate 2
  rebuilt father, with R6         confirmed 90   contradicted 8   wrong-parent 2   adjudicate 2

ZERO scored rows moved. One copy state of 638 changed, a parent-lost to disomic that produced no
scored row. The bar required confirmed at or above 91 and also said that a change moving no row is
not worth its diff. It fails both halves and the patch was reverted.

WHY, AND THIS IS THE USEFUL PART. `weightedShareR` computes (weighted mean y - base) / (k x weighted
mean q). On a chromosome carrying both parents the expected y at a marker is approximately linear in
q, so r is already a ratio constructed to be invariant to how the retained markers are distributed
over q. `rebuiltHomWeight` is a function of q and m alone, and m varies only from 5 to 8 here, which
moves the weight by 2 to 5 percent. A weight that depends only on q therefore cannot move a
statistic that is invariant to the q distribution, and the numerator and the denominator shift
together and cancel.

THE CONSEQUENCE IS GENERAL. The products can supply exactly two per-marker handles, q and m. The
copy-state share is invariant to the first and nearly insensitive to the second. So the
reconstruction's error on r CANNOT be corrected from the products alone, whatever weighting is
chosen. Correcting it needs per-marker knowledge of WHICH markers are contaminated, and the only
source of that is the parent's own array, which in the configuration that matters does not exist.

## R8 RESULT: FAILS ITS BAR, DROPPED, NOT SHIPPED

Measured with the shipped `oneParentGain.rebuiltHomWeight` and `inferredReference.pAgree`, by
audit/rebuild-s2-contamination.ts:

  S2 contamination, measured against his own array    0.06592
  S2 contamination, the model's prediction            0.15374   overstates by 2.33x
  the model's worst three chromosomes                 chr19, chr1, chr22
  the measured worst three                            chr1, chr19, chr11
  Spearman rank correlation over 22 autosomes         0.6962

  criterion 1, within a factor of 1.5 genome-wide     FAILS at 2.33
  criterion 2, worst-ranked among the measured worst three   PASSES
  criterion 3, Spearman at or above 0.5               PASSES at 0.6962

The bar said all three together, and that if any fails no figure is written. One fails, so nothing
is written and R8 is dropped. The RANKING is clearly informative, and a rule stated on the ranking
rather than on the absolute figure might well pass; stating that rule now, having seen this table,
would be moving the bar after the result, so it is left to a later lane with its own
pre-registration.

NOTE ON A DISCREPANCY, recorded because it changed a number. An exploratory pass of this
measurement used `pAgree(m)`, which is the chance all m products agree, where the shipped
`rebuiltHomWeight` uses `2^-m`, the per-allele chance. The exploratory pass therefore predicted
0.2183 and a Spearman of 0.3190. The shipped function's figures, 0.1537 and 0.6962, are the ones of
record, and they are what the committed harness produces.

## What cannot be closed, stated plainly

The remaining gap is ONE confirmed row of 102. It is a published maternal monosomy of chromosome 1,
lost because that chromosome's retained marker set is 0.2432 contaminated on the subset the copy
state reads, against a corpus median of 0.0590, after the uniform mask has already removed the
worse half of the chromosome.

It cannot be closed by reweighting, because the estimator is invariant to the only weight the
products can justify (R6, measured).

It cannot be closed by a better uniform-window test, because the window statistic carries no
information past its first decile, and the count-aware reformulation separates marginally worse in
the decile that matters, 0.0905 against 0.0920 (R7, measured).

It cannot be closed by having the reconstruction warn about itself, because the model that would do
so overstates its own contamination by 2.33 times (R8, measured), although it does rank chromosomes
usefully.

It CAN be narrowed by more pronuclei, which is the one lever the measurements support, and the
return is now small: 0.009 of contamination for the eighth product, extrapolating to near 0.004 for
the ninth and tenth (Q1, measured).

AND THE REBUILT FATHER IS ALREADY BETTER THAN THE OBVIOUS ALTERNATIVE, which belongs in the honest
summary. With both measured parents loaded the same census confirms 89, against 91 for the measured
father alone and 90 for the rebuilt one. The reconstruction is one row behind the best configuration
and one row ahead of the two-parent reading, and it makes fewer claims on chromosomes the
publication calls normal, 35 against 44.

## One hypothesis tested and abandoned, recorded so it is not retried

The two false maternal rows the rebuild adds are both on ONE cell, which suggested the cell was
noisy and that a rule keyed on the noise floor could withhold them. MEASURED, THE CELL IS NOT AN
OUTLIER: ranked by median base over the 29 cells with a readable copy state, it is not in the top
six, whose medians run 0.1075 to 0.1845 against a corpus chromosome median of 0.0650.

What is true, and is all that is true: those two chromosomes carry a base of 0.156 and 0.159, near
the 90th percentile of 0.173, and r is read as (mean y - base) / ((1 - 2 base) x mean q), so any
error in the numerator is amplified by 1 / (1 - 2 base). That is 1.46 there against 1.15 at the
corpus median, a 1.27-fold extra sensitivity. It is a real propagation of error and it is NOT
enough to separate those two chromosomes from the corpus, and no rule keyed on it was written.

Also measured, and it removes the other obvious hypothesis: the rebuild's own S2 contamination on
chr13 of that cell is 0.0361, BELOW the corpus median of 0.0590. One of the two false rows is on a
chromosome the reconstruction is cleaner than average about, so no per-chromosome reliability
figure, however well calibrated, could have caught it.

## What is left for a later lane, with no claim that it passes anything

Withholding rather than calling is the only remaining route, and it changes the trade the tool
makes: a rule that put those two chromosomes undecided would read confirmed 90 and contradicted 6,
against the measured father's 91 and 7. That is better precision and worse recall. Which side a
clinical call should err on is not a question this lane decides, and no bar for it is written here,
because writing one after seeing the table above would be fitting the bar to the result. It needs
Ezra's word on the trade first, then its own pre-registration.
