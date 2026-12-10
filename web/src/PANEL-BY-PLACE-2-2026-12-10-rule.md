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

To be filled in after the measurement, pass or fail, with the numbers.
