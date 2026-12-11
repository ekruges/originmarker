# A founder panel keyed by place: the question put again, against the shipped floors

Written 2026-12-10, after `PANEL-BY-PLACE-2026-12-10-rule.md` failed its C1, and before the
remaining measurements were read. That file stands with its failure recorded; this one does not
edit it.

## 0. What changed, and what did not

Nothing about the approach changed. What changed is the bar.

The first file asked whether a position-keyed panel covers **a share** of a foreign chip's markers,
and set that share at 50%. It measured 20.61% and failed. But a share is not what the tool needs.
Every requirement the scorer actually imposes is an absolute count, and each is a constant
committed long before today:

| constant | value | where |
|---|---|---|
| `MIN_FOUNDERS_CALLED` | 100 | `web/src/platform.ts:219` |
| `MIN_SAME_HOM` | 10,000 | `web/src/platform.ts:216` |
| `MIN_CARRY_MARKERS` | 50 per chromosome | `web/src/parentGenome.ts:61` |

**The bar below is those three constants.** It is not a number chosen to clear 101,516, and the
distinction matters enough to state plainly: if the shipped floors had been higher than what the
join delivers, this file would be recording a second failure.

Because the bar is read off committed code, D1 is confirmatory rather than discriminating, and the
lane's real risk sits in D2, D3 and D5, which are carried over from the first file unchanged.

## 1. The rule, unchanged from the first file

- A new input table `chrom  pos  freqB  n`, built by `audit/` from the two files already in the
  repository. No download, no vendor annotation, no chain file.
- A chip whose files carry positions resolves the panel by place. Orientation per marker is decided
  from the cohort read in the same run, by the margin in D2.
- A marker whose orientation cannot be decided at that margin is dropped from the panel for that
  run and counted, not guessed and not silently kept.
- The run states in its provenance that the panel was resolved by place against a named cohort,
  how many markers it covered, and how many were dropped undecided. A panel resolved this way is a
  property of the sample AND the cohort, exactly as the cluster centres in `NORM-XY-rule.md` are.
- The Axiom path is untouched: an Axiom file resolves the panel by probeset id exactly as now.
- Every bar not measured on the new chip goes in that chip's `NOT_VALIDATED`.

**One addition the first file's measurement forced.** The shipped Axiom map places all 803,906
panel probesets at 796,564 distinct positions, so about 7,300 positions carry more than one
probeset. A position holding two probesets with different frequencies is **dropped**, not averaged
and not resolved by taking the first. Averaging two frequencies that disagree invents a third that
describes no variant, and taking the first makes the panel depend on file order.

## 2. The bars

- **D1. The floors are cleared.** The position-keyed panel must place, among a foreign chip's
  autosomal markers, at least **10,000** whose panel frequency lies outside [0.20, 0.80], and at
  least **50 per autosome**. Those are `MIN_SAME_HOM` and `MIN_CARRY_MARKERS`, quoted above.
- **D2. Orientation decidable where it matters.** Of covered markers whose panel `f` is outside
  [0.20, 0.80], the share where the cohort separates `f` from `1 - f` by at least 0.10 in observed
  B share must be at least **95%**. Unchanged from the first file. Below that the rule is narrowed
  to the markers that do decide, and the narrowing is stated before it is applied.
- **D3. The proven chip does not move.** `scripts/scorecard.sh` on GSE148488 must reproduce the
  6.37.0 scorecard's 88 lines exactly. Unchanged.
- **D4. Nothing is silently adopted.** A run on the new chip lists in `NOT_VALIDATED` every number
  taken from the Axiom profile, and the page and CLI both say so, checked by the existing audits.
  Unchanged.
- **D5. It produces a capability, not a table.** At least one GSE93353 quad scores end to end and
  returns per-chromosome origin calls. Unchanged, and this is requirement 12.

All five must pass.

## 3. What is still not decided here

- Whether the new chip's own bars should be measured. They should, and until then they sit in
  `NOT_VALIDATED`. This lane admits a chip; it does not validate one.
- The placenta-and-cord agreement test over 109 conceptuses. It gets its own pre-registration, so
  a tool change and the measurement that judges it are never settled in one file.
- Whether a flipped marker should be flipped and kept rather than dropped. Flipping is what
  `answerKeys.panelThrough` already does for an id map given with the run, so the machinery exists;
  but an orientation **inferred** from a cohort is not the same warrant as one **stated** in a
  chip's annotation, and spending that difference needs its own measurement. Here a flip decided
  from the cohort is recorded and the marker is dropped.

## 4. Results

### D1 PASSES as written, and the bar was the wrong quantity AGAIN

66,194 markers kept (bar 10,000), smallest autosome chr21 with 805 (bar 50). All 22 clear it.

| chrom | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| kept | 6,661 | 4,786 | 4,080 | 2,904 | 3,223 | 4,999 | 3,262 | 2,452 | 2,868 | 2,769 | 4,153 |

| chrom | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| kept | 3,390 | 1,492 | 2,094 | 2,263 | 2,804 | 3,316 | 1,196 | 3,675 | 1,653 | 805 | 1,349 |

**It passes and it means nothing, because `MIN_CARRY_MARKERS` does not count markers in the panel.**
`parentGenome.addCarry` admits a marker only where the parent is homozygous AND `own` falls in the
signal band [0.02, 0.20] or the control band [0.80, 0.98]. The signal band needs the parent
homozygous for an allele carried by 2 to 20 per cent of people, which is rare BY DEFINITION. On the
quad P030, with the father as the parent:

| | |
|---|---|
| parent homozygous, sample called, at a panel marker | 62,109 |
| of those, in the SIGNAL band | **347** |
| of those, in the control band | 16,859 |
| autosomes reaching MIN_CARRY_MARKERS = 50 | **0 of 22**, highest chr1 with 27 |

1,100 signal markers are needed and 347 arrive, so every chromosome's tally is thin and
`parentGenome` reports `read: 0`. The two classes differ by a factor of 49 because one asks for a
rare homozygote and the other for a common one. Nothing in the module is wrong; my bars simply
never counted the quantity it consumes.

### So I chose the wrong bar twice, in opposite directions

C1 asked for a share of the chip's markers and failed at 20.61%. D1 asked for an absolute count of
panel markers and passed at 66,194. **The quantity that gates the scorer is neither**: it is the
count of markers where the parent is homozygous for the MINOR allele, about half a per cent of panel
markers. C1's verdict was right by luck and D1's was wrong, and both files argued their bar from
the constants rather than from reading what consumes them.

What found it was D5, the end-to-end bar, on the first run. That is the whole case for keeping one.

### D2 PASSES at 99.99%, and the hazard it was written for is real

Of 70,308 usable-class markers over 104 unrelated adults: 66,194 same orientation, **4,108 FLIPPED**,
5 undecided, 1 with too few calls. (The position-collision rule drops 2,688 positions, which is why
these differ by ~30 from the run before it.)

So 5.9% of markers call the other allele B than Axiom does. Those would not have been dropped by a
naive position join; `own = parent === 'BB' ? freqB : 1 - freqB` would have moved each from the
signal class into the control class, and every number would still have printed. 5 undecided of
70,308 confirms what section 1 claimed in advance: where the two hypotheses cannot be separated the
marker's frequency sits near 0.5, and the scorer never reads it.

### D5 FAILS, and it is what made the lane worth running

The quad scored end to end and returned no per-chromosome origin calls. What it returned instead
was wrong in three ways, each a defect in the shipped tool rather than in the input files:

**One. A healthy adult's blood read as a single cell.** `--marker-map`/`--id-map` hardcoded
`platform.cytoSnp12`, so ANY foreign chip inherited CytoSNP-12's measured biology, including
`BULK_HETEROZYGOSITY: 0.310`. An Illumina PsychArray-24 reads 0.179 (median of 102 unrelated
adults, range 0.1754 to 0.1824), because its content is a GWAS backbone plus exome and psychiatric
markers rather than UK Biobank GWAS content. `1 - 0.177/0.310` is 0.43, so stage.ts called
Father_P030 `single-cell, dropout 0.436` and from there `gynogenetic`. A field in
`CYTOSNP12_MEASURED` is excluded from `NOT_VALIDATED`, so **nothing in the output named the constant
that produced it**.

**Two. The position-keyed panel cannot feed the carry tally**, measured above. The route is
abandoned, and the replacement needs no cross-chip join at all: `tools/build_native_panel.py`
builds the panel from 102 unrelated adults OF THIS CHIP, in its own allele convention, so the
orientation problem D2 solved cannot arise and all 504,518 markers carry a frequency. With it the
parentage alerts disappear and the stage reads `bulk, dropout 0.012`, which is what a placenta is.
`MIN_FOUNDERS_CALLED` is 100 and the cohort is 104, so leave-one-out leaves 102 and the builder
refuses rather than quietly going under the floor.

**Three. STILL OPEN: a normal placenta read as androgenetic.** Tool-independent, on the parents'
opposite-homozygote markers where a biparental child must be heterozygous and nothing else:

| Placenta_P030 | | |
|---|---|---|
| opposite-homozygote parent markers | 18,948 | |
| child heterozygous, the only Mendelian outcome | **18,927** | **99.89%** |
| father's allele only | 8 | 0.04% |
| mother's allele only | 13 | 0.07% |

Umbilicalcord_P030 reads 18,928 of 18,949. The conceptus is biparental and the trio is genuine.
The tool says `genome androgenetic`.

The branch is `zygosity === 'diploid' && present` with `nonParentalRate <= secondParentExpected`.
`secondParentSignal(h) = h / 2` is derived rather than fitted and is chip-independent: a second
parent supplies an allele the first lacks only where the first is homozygous, summing to pq against
the parent's own 2pq. With the father at 0.1747 the expectation is 0.0874, and the sample's
non-parental rate measured by hand at the father's homozygous markers is 0.1106, which is ABOVE it
and should read biparental. So the margin is being lost inside the tally, not in the derivation.
**Next step: print the tool's own `nonParentalRate` and `nonParentalDen` beside the hand count.**
The suspects, in order: the denominator counting all called markers rather than the parent's
homozygous ones, and the 50.7% BAF clamping removing non-parental evidence. The test has almost no
margin by construction, since the two quantities are the same sum when both arrays read the same
markers, so a second-order loss decides it.

### What changed in the tool, and what the bars say

D3 holds by construction and is re-run before the commit: the only behaviour change on a chip whose
`BULK_HETEROZYGOSITY` is validated is none, because the CLI still passes the constant there.
D4 is visible in the output: `Read as a chip this tool has measured nothing on ... 160 of its
numbers and every accuracy figure are not validated`, up from 140.

A chip with no measured bulk heterozygosity is now REFUSED rather than scored with a caveat, and
the refusal names `--bulk-heterozygosity`. Gating the three readings one at a time was tried first
and leaked: the stage was withheld and the zygosity axis reached the same constant by another route
and printed the same wrong class. There is no useful subset of this tool's output that survives not
knowing that number.

**D1 passed on the wrong quantity, D2 passed, D3 holds, D4 holds, D5 failed. The lane does not
pass.** The position-keyed panel is abandoned on the measurement in D1's correction. What the lane
produced is three defects in the shipped tool, two fixed and one open with its next measurement
named.
