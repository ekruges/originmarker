# 3.24 measurement: the compression is the material, and 3.23 reopens anyway

Run 11 December 2026 against the pre-registration in `RULE-3.24.md`, committed before `measure.py`
existed. No bar moved after a result was seen. No source file changed.

Scripts: `measure.py` (bars 1 to 5) and `separation.py` (the addendum), both in this directory, both
run as `python3 -I`. Full per-chromosome output in `rows.tsv`, named by np line and chromosome.

Arrays proven open: 479 of 604 in `units.tsv`. Records refused as not-open: 0. No sealed or exposed
array was read and `units-before-exposed.tsv` was never opened.

## The selection, and why it is independent of the tool

200 autosomal chromosomes on 36 arrays, every one stated `loss:whole` by the published karyotype
tables in `truth.tsv`, on arrays whose `units.tsv` split is exactly `open`. Nothing the tool printed
entered the draw: not `aneuploidy`, not `notReported`, not the card, not whether the sample was
refused.

3.23's Question 2 ran on 51 chromosomes selected **because the tool printed nothing on them**. This
is the whole published-loss population on the same material, 200 against 51.

The draw reproduces 3.23's LOSS set exactly, which is the check that the join is right: same 200,
same stage split (87 blastomere, 55 trophectoderm, 29 single-cell, 22 failed-stage, 7 haploid), and
R1 on all 200 returns 3.23's distribution to three decimals, median -0.261, 16.5% positive, 35.0%
above -0.10.

## The full distribution, every reading

| reading | n | p10 | p25 | median | p75 | p90 |
|---|---|---|---|---|---|---|
| R1 tool, all drawn | 200 | -1.804 | -0.578 | -0.261 | -0.026 | 0.049 |
| R2 reader, all drawn | 200 | -1.661 | -0.589 | -0.243 | -0.017 | 0.132 |
| R1 tool, the 139 with R3 | 139 | -0.980 | -0.476 | -0.288 | -0.075 | 0.008 |
| R2 reader, the 139 with R3 | 139 | -0.948 | -0.476 | -0.248 | -0.044 | 0.089 |
| R3a truth centre, tool medians | 139 | -0.972 | -0.552 | -0.417 | -0.288 | 0.684 |
| R3b truth centre, reader medians | 139 | -1.000 | -0.567 | -0.434 | -0.307 | 0.687 |

Per stage, on the 139 carrying a truth-anchored centre:

| stage | n | R1 median | R3a median | R1 p25 | R3a p25 |
|---|---|---|---|---|---|
| blastomere | 47 | -0.109 | -0.415 | -0.321 | -0.491 |
| failed | 1 | 0.000 | 1.873 | 0.000 | 1.873 |
| haploid | 7 | -0.445 | -0.465 | -0.565 | -0.585 |
| single-cell | 29 | -0.422 | -0.475 | -0.540 | -0.550 |
| trophectoderm | 55 | -0.314 | -0.394 | -0.553 | -0.613 |

The pre-registered secondary at a normals floor of 3 adds nothing: no array on this material has 3
or 4 stated normal autosomes, so floor 3 and floor 5 are the same 139 chromosomes.

## Bar 1: 3.23's Question 2, re-run on the drawn population. PASS.

| | measured | bar | |
|---|---|---|---|
| n | 200 | 51 in 3.23 | |
| Pearson r, R1 against R2 | **0.9668** | >= 0.95 | **pass** |
| median absolute difference | **0.0614** log2 | <= 0.15 | **pass** |
| max absolute difference | 1.7744 log2 | | |

3.23 measured r = 0.9036 on its 51 and failed. On the population drawn without regard to the tool's
output, the same test passes with r = 0.9668. 3.23's own recorded caveat was right: those 51 were
range-restricted by selection, and the restriction, not the centring, depressed the correlation.

**Under the rule stated in advance, Bar 1 passing reopens 3.23.**

## Bar 2: does a truth-anchored centre restore the magnitude? MATERIAL.

| pair | n | own-centre median | truth-centre median | recovery | band |
|---|---|---|---|---|---|
| R1 to R3a | 139 | -0.288 | -0.417 | **0.181** | **material** |
| R2 to R3b | 139 | -0.248 | -0.434 | **0.248** | **material** |

Bands pre-registered: recovery >= 0.60 the re-centring step, <= 0.25 the material, between partial.
Both pairs land in the material band. R2 to R3b at 0.248 sits 0.002 inside the boundary, which is
recorded rather than smoothed over: on the reader's medians the result is one thousandth of a
recovery fraction away from partial.

Replacing the tool's centre with one the published karyotype says cannot contain a loss moves the
median from -0.29 to -0.42. Textbook is -1.0. About four fifths of the gap survives a centre that is
correct by construction.

## The addendum: the separation, which needs no centre at all

Measured after the bars and moving none of them. Per array, `median(R1 over its published losses)`
minus `median(R1 over its published normals)`. The array's centre appears in both terms and cancels
exactly, so this number is a property of the chromosome medians and the published labels only. It is
the cleanest statement in the measurement.

| set | arrays | median separation |
|---|---|---|
| all arrays with >= 1 drawn loss and >= 5 stated normals | 32 | **-0.471** |
| those with no near-absent stated normal | 26 | **-0.502** |
| those with at least one near-absent stated normal | 6 | +0.108 |

**A published one-copy whole loss separates from the published-normal chromosomes on its own array
by about 0.50 log2, against the 1.0 a hemizygous loss should read.** No centre is involved in that
number. The compression is in the chromosome medians themselves.

The 26 clean arrays carry 84 of the drawn losses. Their separations run -1.43 to -0.06, with 21 of
the 26 between -0.64 and -0.29.

## Bar 3: does the understatement track the loss burden? MIXED, and the detail matters.

| | measured | artefact bar | material bar |
|---|---|---|---|
| arrays | 32 | | |
| Spearman rho, burden against centring error | **+0.4081** | >= +0.50 | abs < 0.30 |
| top minus bottom burden tercile, median error | **+0.0949** log2 | >= 0.20 | < 0.10 |

Neither band met, so Bar 3 is mixed. What the per-array table shows is sharper than the summary.
Centring error is `median(R1 over the array's stated normals)`, which equals
`truthNormalCentre - toolCentre`; positive means the tool's centre sits below the level of the
chromosomes that are actually present.

| np line | stage | stated losses | burden | centring error |
|---|---|---|---|---|
| 320 | trophectoderm | 13 | 0.591 | **+0.279** |
| 319 | trophectoderm | 12 | 0.545 | **+0.255** |
| 323 | blastomere | 12 | 0.545 | **+0.333** |
| 324 | blastomere | 12 | 0.545 | **+0.425** |
| 329 | trophectoderm | 12 | 0.545 | -0.685 |
| 321 | single-cell | 10 | 0.455 | **+0.167** |
| 302 | blastomere | 8 | 0.364 | -1.874 |
| 311 | haploid | 7 | 0.318 | +0.020 |
| 313 | blastomere | 7 | 0.318 | +0.003 |
| 322 | single-cell | 6 | 0.273 | +0.022 |

Below burden 0.27 every error is within 0.06 of zero except two degraded arrays. So the mechanism
the code's own comment warns about is real and is happening: on five of the six most burdened cells
the tool's centre has landed on the loss group, by +0.17 to +0.43 log2. `majorityScale` takes the
largest group of chromosome medians as the array's copy reference, and on a cell where most
autosomes are lost the largest group IS the losses. np 324 reads it plainly: its 12 stated losses sit
between -0.015 and +0.139 while its stated normals sit between +0.37 and +0.54.

What holds rho under its bar is three arrays with large negative errors, which the next section
explains.

## Bars 4 and 5

| bar | under R1 | under R3a | fraction removed | band |
|---|---|---|---|---|
| Bar 4, reading positive | 12.2% | **15.8%** | **-0.294** | material |
| Bar 5, reading above -0.10 | 29.5% | **20.9%** | **0.293** | partial |

Bar 4 went the wrong way: a truth-anchored centre leaves MORE published losses reading positive, not
fewer. Every one of the added positives comes from the arrays named below, where the truth-anchored
centre is the broken one.

Bar 5 removes 29.3% of the no-deficit readings, inside neither band, so partial. 3.23's figures are
unchanged and remain the ones 3.21 has to print: 35.0% of all 200 published whole losses read above
-0.10, 27.5% excluding failed-stage arrays.

## A limitation of R3 found during the run, used to move nothing

Not pre-registered, so it changes no bar. It has to be recorded because it is the reason two bars
read oddly.

**31 of the 1,677 truth-stated-normal autosomes on these arrays, 1.8%, read below -1.0 log2 under the
tool's own centre.** A chromosome the published table calls normal whose own intensity is near
absent. They are not spread out: they sit on 6 arrays, three of them heavily.

| np line | stage | stated normals | of those, near absent | median of its stated normals |
|---|---|---|---|---|
| 288 | failed | 21 | 13 | -1.873 |
| 302 | blastomere | 13 | 8 | -1.874 |
| 329 | trophectoderm | 10 | 5 | -0.685 |
| 323 | blastomere | 9 | 2 | +0.333 |
| 324 | blastomere | 9 | 2 | +0.425 |
| 321 | single-cell | 10 | 1 | +0.167 |

On np 288, 302 and 329 the truth-anchored centre is built mostly on chromosomes with no signal, so it
lands near -1.9 and R3 reads every loss on those arrays as strongly positive. That is where Bar 4's
reversal comes from, where the R3a p90 of +0.684 comes from, where the single failed-stage R3a of
+1.873 comes from, and what drags Bar 3's rho from artefact territory to mixed. The tool's own centre
is the better one on exactly those three arrays.

So R3 is cleaner than R1 only where the published normal labels match the array's intensity. Whether
those 31 are truth errors, degraded arrays, or chromosomes present but unreadable is not settled
here and is not this item's question.

## The 61 drawn losses with no truth-anchored centre

Reported, not dropped. They sit on 4 arrays whose published karyotype states **no** autosome normal,
so no loss-free centre exists for them at any floor.

| np line | stage | stated normal | stated losses | drawn losses | R1 median |
|---|---|---|---|---|---|
| 226 | blastomere | 0 | 9 | 9 | -1.722 |
| 227 | blastomere | 0 | 9 | 9 | -1.733 |
| 303 | blastomere | 0 | 22 | 22 | -0.261 |
| 328 | failed | 0 | 21 | 21 | -0.005 |

As `RULE-3.24.md` said in advance, these are the most burdened cells on the material and their
exclusion makes Bars 2, 4 and 5 conservative against an artefact. np 303 and np 328, 43 of the 61,
are cells where every autosome is stated lost and the tool's readings sit near zero throughout,
which is what a centre with nothing unaffected to rest on produces. Their losses cannot be measured
against a clean baseline by any method available here.

## The verdict

**The compression is the material.** A published one-copy whole loss on this material reads about
0.50 log2 below the published-normal chromosomes of its own array, measured with no array centre in
the arithmetic. Half of textbook is missing before any centring step runs. Bar 2 says the same from
the other direction: a centre that cannot contain a loss recovers 0.18 of the gap to -1.0.

**And the re-centring step has a separate, real defect, which is not the same question.** On cells
where most autosomes are lost, `majorityScale` centres on the loss group and the already-compressed
signal is pushed a further +0.17 to +0.43 log2 toward zero, which is enough to hide it from the gate
entirely. That is a defect worth its own item. It is not what makes a loss read -0.26 instead of
-1.0, and it affects 5 of 32 measurable arrays here.

**3.23 reopens.** Its Question 2 was the stated reason the gate was frozen, and on losses drawn
without reference to the tool's output that test passes, r = 0.9668 against a bar of 0.95. The rule
said in advance that Bar 1 passing reopens 3.23, and it passed.

What reopening does NOT do, stated so the next phase does not misread it:

1. **It does not move `SEGMENT_LRR_SHIFT`.** 3.23's Question 3 failed its own bar independently, by a
   minimum margin of +0.040 against +0.05 required, and no measurement here touches that.
2. **It does not recover recall.** 3.23's finding that the best gate in either channel tops out at
   0.285 recall at a 2% false-call rate is untouched, and this measurement explains why: the signal
   is half the size the gate assumes, in the material.
3. **It corrects the recorded reason.** 3.23 settled as "the centring step is implicated, so no gate
   moves". The centring step is now exonerated as the cause of the compression, and the right reason
   for not moving the gate is 3.23's own Question 1 and Question 3: a quarter of published whole
   losses carry no deficit at all, and intensity alone cannot find more than about three in ten
   whatever threshold is chosen.

So 3.21's stated verdicts remain the deliverable, for a better-supported reason than the one on
record. The gate question that reopens is answerable with a platform-calibrated number from the
separation measured here, 0.50 log2 rather than 1.0, and that is a decision with a false-call cost
attached, not a measurement, so it is not taken in this item.

## What 3.24 opens

- **The re-centring step on heavily aneuploid cells**, as its own item. `majorityScale` at
  `web/src/intensityNull.ts` 126 has no notion of which group is the present state; on a cell where
  the losses are the majority it centres on them. The code comment at `web/src/parentage.ts` 1509
  anticipates the gain direction and not this one. Measured size: +0.17 to +0.43 log2 on 5 of 32
  arrays, those with a published loss burden at or above 0.45.
- **31 published-normal autosomes reading below -1.0**, 1.8% of 1,677, concentrated on 6 arrays.
  Either the published labels or the arrays are wrong on those chromosomes, and anything that builds
  a reference from published normals inherits it.
