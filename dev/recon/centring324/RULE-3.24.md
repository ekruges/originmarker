# 3.24, the centring step: the rule, written before the measurement

Pre-registration, 10 December 2026. Written and committed before `measure.py` exists and before any
shift value on this population has been computed. The only numbers consulted in writing this file
are row counts and join coverage, reported in "What is drawable" below. No bar below is chosen on
anything this measurement goes on to find.

## The question

3.23 found published whole losses on this material reading a median of -0.261 log2 against the -1.0
a hemizygous loss should read, with 16.5% reading positive. It then asked whether that compression
is a property of the material or an artefact of the tool's re-centring step, and answered on 51
chromosomes that had been selected **because the tool printed nothing on them**. A sample picked by
the tool's own output cannot settle a question about the tool's own arithmetic.

3.24 asks the same question on losses drawn from the published karyotypes alone.

## The re-centring step, as the code performs it

`web/src/parentage.ts` 1472 to 1512, with `majorityScale` at `web/src/intensityNull.ts` 126.

1. `chromLrr[c]` is the median log2R over chromosome `c`'s markers, for every chromosome carrying
   at least `CHROM_MIN_MARKERS`.
2. `withTemplate` is the autosomes among those whose heterozygous share is below `NO_TEMPLATE_HET`.
3. If `withTemplate` has 8 or more members, `lrrNull = majorityScale(withTemplate)`: the sorted
   chromosome medians are cut into groups wherever two neighbours sit more than `STATE_GAP` apart,
   the **largest** group is taken, and `lrrNull.centre` is that group's median. Where the largest
   group has under 8 members, or two groups tie for largest, the centre falls back to the median of
   every autosome. With fewer than 8 template autosomes it is `nullScale` of every autosome, which
   is also the median of all of them.
4. `lrrShift[c] = chromLrr[c] - lrrNull.centre`. That subtraction is the re-centring step, and
   `lrrShift` is the number the loss gate reads.

The step is built to avoid exactly the fault in question: `majorityScale` seeks the commonest copy
state rather than the plain genome median, so a few losses cannot drag the centre. **The failure
mode it does not cover** is a cell where the losses are the commonest state. There the largest
group IS the loss group, the centre lands on the losses, every loss reads near zero and the
chromosomes that are actually present read positive. The fallback has the same exposure from the
other side: on a heavily aneuploid cell the all-autosome median sits between the states.

## What an artefact looks like, against what the material looks like

Stated before measuring, because the two must be separable or the measurement answers nothing.

**If the compression is the re-centring step**, the raw chromosome medians already carry the full
textbook deficit and only the subtracted centre is wrong. Then:
- re-centring the same medians on chromosomes the published karyotype states normal restores the
  magnitude, because that centre cannot contain a loss;
- the amount of the understatement grows with how much of the cell is lost, since that is what
  moves the centre;
- losses reading positive mostly stop reading positive, because a positive loss is what a centre
  sitting below the loss level produces.

**If the compression is the material**, the raw chromosome medians themselves do not carry the
deficit: the array's intensity channel does not register the missing copy. Then:
- a truth-anchored centre changes little, because the medians it is subtracted from are already
  flat;
- the understatement does not track the cell's loss burden;
- the positive readings persist, because they are noise on a signal that is absent, not a shifted
  baseline.

## The readings being compared

Three readings of the same chromosomes. None of them is new code in the shipped tool; 3.24 changes
no source file.

- **R1, the tool's centring.** `lrrShift` as the no-parent record carries it, so
  `chromLrr[c] - lrrNull.centre` exactly as above.
- **R2, the reader's independent centring.** `/srv/om/t2/reader.py`, the second reading T2b made on
  30 November, computed from the array files with no OriginMarker code in the path: per-chromosome
  median of its 250 kb bin medians, minus the median of every autosomal bin median on that array.
- **R3, a truth-anchored centre.** The same chromosome medians as R1 and R2, re-centred on the
  autosomes the **published karyotype states normal** on that array. Derived exactly from R1 and R2
  with no new array read, because the array-level centre cancels:
  `R3[c] = R[c] - median(R over that array's truth-stated-normal autosomes)`, and since
  `R[c] = med[c] - centre`, this equals `med[c] - median(med over truth-normals)` whatever the
  centre was. **R3a** is R3 from R1's medians, **R3b** from R2's medians.

R3 is the reading that answers the question. R1 and R2 both subtract a centre derived from the
array's own chromosomes, so they share the exposure, and **a high correlation between R1 and R2
cannot exonerate re-centring**. That is a defect in 3.23's Question 2 as written, not only in its
sample. Bar 1 below still runs it, because the item as set says to, and because its result decides
whether 3.23's own stated test clears. Bar 2 is the one that separates artefact from material.

## How the losses are drawn

Selection consults no OriginMarker output of any kind.

Every chromosome such that:
- its array's `split` in `/root/truth-local/units.tsv` is exactly `open`. The script asserts this
  per array and exits non-zero on any other value. `sealed` and `exposed` arrays are never read and
  `units-before-exposed.tsv` is never opened.
- `truth.tsv` states `chrom_state` = `loss:whole` for it, from the published karyotype tables.
- it is an autosome, 1 to 22. X and Y are read by a different arm.

Nothing about what the tool printed enters the selection: not `aneuploidy`, not `notReported`, not
the card, not whether the sample was refused. The comparison set is the whole published-loss
population, not the part the tool was silent on.

**Normals, for R3's centre**, are that array's autosomes with `chrom_state` = `normal`, again from
the published tables alone.

**The floor on R3, stated in advance.** R3 needs a centre, so an array must have at least 5
autosomes stated normal. Arrays below the floor get no R3 and their losses are reported separately
with the reason and their burden, never dropped silently. R3 at a floor of 3 is also reported, as a
stated secondary that moves no bar.

## What is drawable

Counts only, measured before this file was written, to establish the population exists:

- 330 no-parent records in `/srv/om/gate/wave-h/out/rec`, all 330 on arrays proven `open`.
- **200** autosomal `loss:whole` chromosomes drawn, on **36** arrays. Identical in size and stage
  split to 3.23's LOSS set, which is the check that the join is right: 87 blastomere, 55
  trophectoderm, 29 single-cell, 22 failed-stage, 7 haploid.
- All 200 carry R1. All 200 join to a reader row, so all 200 carry R2.
- **139** of the 200 sit on the 32 arrays clearing the 5-normal floor and can carry R3. The other
  **61** sit on 4 arrays whose published karyotype states **no** autosome normal: cells where
  almost every autosome is lost. R3 is undefined there and cannot be rescued by lowering the floor.

**A weakness in the bars, named in advance.** Those 4 excluded arrays are the most burdened cells on
the material, and burden is exactly where a contaminated centre would bite hardest. So Bars 2, 4 and
5 are measured on the less burdened 139 and can only **understate** an artefact. A pass into the
artefact band is therefore strong; a landing in the material band is weaker than it looks, and Bar 3
exists to test the mechanism across the burden range that remains.

Rows are named by np line number and chromosome. No array id, barcode, file name, patient name or
sample id appears in any output, in the record, or in anything reported. Ids are masked with
`sed -E 's/[0-9]{5}-[0-9]{1,2}/<id>/g'` on every command whose output is read.

## The bars

Numbered, each with its predicted direction under both answers. None moves after a result is seen.

### Bar 1, the item as set: 3.23's Question 2 re-run on the drawn population

R1 against R2 over all 200 drawn losses, the test 3.23 pre-registered, same two parts:

> Pearson r >= 0.95 **AND** median |R1 - R2| <= 0.15 log2.

3.23 measured r = 0.9036 and median absolute difference 0.0640 on its 51 tool-selected
chromosomes, so the r part failed and the difference part passed.

- **Pass (both parts)**: the tool's centring and an independent centring agree on the drawn
  population. 3.23's stated test clears, and under 3.23's own rule its gate question reopens.
- **Fail (either part)**: the two centrings disagree by more than the pre-registered tolerance.
  3.23's Q2 stays failed and nothing in 3.23 changes on this bar's account.

### Bar 2, the decisive one: does a clean centre restore the magnitude?

On the 139 losses carrying R3, the recovery fraction

> recovery = (median R3a - median R1) / (-1.0 - median R1)

with both medians taken over those same 139 chromosomes, so the bar needs no number from outside
this measurement.

- **recovery >= 0.60**: the compression is the **re-centring step**.
- **recovery <= 0.25**: the compression is the **material**.
- **between**: **partial**, recorded as partial. A material part of the compression is the centre.

Both raw medians are reported beside the fraction. The same fraction is reported for R3b against R2,
as a check that the verdict does not depend on which reading supplied the medians.

### Bar 3, the mechanism: does the understatement track the loss burden?

Per array, the centring error with its sign, measured directly:

> error = median of R1 over that array's truth-stated-normal autosomes

which equals `truthNormalCentre - toolCentre`, so a tool centre dragged down by losses makes it
**positive**. Burden is the share of that array's stated autosomes that are `loss:whole`. Over the
32 arrays with a measurable error, Spearman rho between burden and error, and the gap between the
top and bottom burden terciles' median error.

- **Artefact**: rho >= +0.5 **AND** tercile gap >= 0.20 log2.
- **Material**: |rho| < 0.3 **AND** tercile gap < 0.10 log2.
- Anything else is reported as mixed and interpreted in the result, not reinterpreted into a band.

### Bar 4, the wrong sign

Share of the 139 reading positive, under R1 and again under R3a.

- **Artefact**: the share falls by at least two thirds of its R1 value.
- **Material**: it falls by under a quarter.
- Between: partial.

### Bar 5, no usable deficit

Share of the 139 reading above -0.10 log2, under R1 and again under R3a. 3.23's figure on all 200
was 35.0%, and 27.5% excluding failed-stage arrays, and that share is a release requirement under
3.21 whatever happens here.

- **Artefact**: the share falls by at least two thirds of its R1 value.
- **Material**: it falls by under a quarter.
- Between: partial.

## What reopens 3.23 and what closes it

Decided by Bars 1 and 2 only, stated now:

- **3.23 reopens** if Bar 1 passes both parts, **or** if Bar 2 lands in the artefact band, **or** if
  Bar 2 lands in the partial band. Any of those means the number the gate reads is not simply what
  the material offers, so the gate question is live again.
- **3.23 stays closed** only if Bar 1 fails **and** Bar 2 lands in the material band.

Bars 3, 4 and 5 are mechanism evidence. They are reported with their verdicts whatever they say,
including where they contradict the Bar 1 and Bar 2 outcome, and that contradiction is written into
the result rather than resolved by preference.

Either outcome closes item 3.24. A result that reopens 3.23 is as good a result as one that closes
it.

## What this measurement may not do

- No source file changes. No threshold is proposed, moved or tuned here. 3.24 is a measurement.
- No threshold or bar is chosen by what it recovers from the 43, the 94, the 51, or any manual call
  list.
- The full distribution is reported for every reading, per stage, including the parts that
  embarrass whichever answer the bars land on.
- The 61 losses with no R3 are reported with their count and their reason, in the result, next to
  the bars they could not enter.
- The 123 sealed arrays are not run. That is Phase 8 and happens once.
