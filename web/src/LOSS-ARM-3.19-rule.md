# 3.19, the loss arm nominated on intensity: the rule, written before the code

Pre-registration. This file is committed on its own, before the arm exists. Every number below is
either a constant already in the repository or the stated complement of one. None of them is chosen
on anything this arm goes on to find, and none will be moved to recover a particular set of calls.

## The defect this answers

`scanCopyNumber` nominates every candidate window from the no-call channel (`absent: !m.called`)
and only then asks the intensity to agree. A loss whose DNA is gone but whose array keeps calling
markers is therefore never offered to the gate, at any depth. The identical fault was found on the
gain side and fixed by `scanCopyGain`, which nominates on an intensity tail instead; its docstring
records that the no-call scan is a damage detector and that the real gains "were never offered to
the gate at all". The loss side never got its arm.

## How a candidate is nominated

The mirror of `scanCopyGain`, in each part:

- The flag is `log2R < cut`, where `cut` is the `1 - GAIN_NOMINATION_QUANTILE` quantile, 0.30, of
  the sample's OWN log2R over its reference chromosomes, taken from `highLrrProfile` with its
  direction reversed. The gain arm flags `log2R > cut` at the 0.70 quantile of that same
  distribution. Each therefore flags about 30% of reference markers by construction, so the two
  arms are one test run in opposite directions, and neither cut is an absolute intensity: a
  per-chromosome cohort offset does not transfer between laboratories and amplification scales each
  cell's deviations by its own factor, so the cut has to come from the sample.
- 0.30 is not a new number and is not fitted here. It is the complement of the only nomination
  constant this repository has measured (0.70, probed at 0.70, 0.80 and 0.90 against 26 hand-called
  gains). No loss-side probe of the quantiles 0.20, 0.30 and 0.40 was run, and none will be run to
  choose it: picking a cut by what it recovers on a manual call list is the tuning rule 8 forbids. The complement
  is inherited, stated here in advance, and left alone. It is honest to say that it is therefore
  inherited rather than measured on losses; the constructed-loss suite of 3.20 is what can measure
  it, and a cut changed on that suite's evidence would be a separate, pre-registered item.
- The window scan is `scanChromosome` over that flag, unchanged: the same multiscale windows, the
  same external null (the median per-chromosome below-cut rate over the sample's OTHER autosomes,
  floored at `NULL_FLOOR`), the same empirical likelihood-ratio threshold `SEGMENT_LRT` of 250, the
  same peak-picking and the same edge refinement.

## The exact statistic and threshold the candidate must then clear

- The statistic is the MEDIAN log2R of the markers carrying intensity inside the reported window,
  less the sample's genome median over its reference chromosomes (`genomeLrr`). It is the identical
  statistic `scanCopyNumber` and `scanCopyGain` compute, in the identical units.
- The threshold is `delta <= -SEGMENT_LRR_SHIFT`, which is -1.0 log2 on the proven chip. That is
  the existing loss gate, unchanged. Nothing here loosens it, and if the arm shows a benefit only
  at a looser gate then the arm is not what works.
- The two channels are not the same question, which is what keeps the arm from being circular. The
  flag fires on a heavy LOWER TAIL of log2R; the gate asks that the window's MEDIAN moved by a whole
  copy. A region whose tail is fat because the array is noisy there satisfies the first and fails
  the second.
- No allele-side test is added. The gain arm's off-pole test exists because a third copy must carry
  two different alleles where one doubled homologue carries one; the loss direction's analogue is a
  homozygosity statistic, which is a build and not a bar, and it is not in this item.

## Span floor and marker minimum

- Marker minimum: `MIN_SEGMENT_MARKERS`, 2,400 called informative markers, enforced inside
  `scanChromosome`. Unchanged.
- Span floor: `MIN_SEGMENT_SPAN_BP`, 1,000,000 bp, the floor the loss arm already keeps, applied to
  the REPORTED span (`segmentCoords(h).spanBp`) and not to the searched window, because refinement
  can narrow a window of several megabases to a tenth of one and the claim is what must clear the
  floor. The gain arm's 3 Mb floor belongs to the gain arm and is not borrowed.
- No new floor and no new minimum.

## How the two arms are kept from interfering or double-reporting

Four separate reasons, in the order they act:

1. By flag. The loss flag counts markers whose intensity is LOW, which an extra copy does not
   produce, exactly as the gain flag counts high markers a lost copy cannot produce.
2. By sign. A window's median delta cannot be at or below -1.0 and at or above +0.585 at once, so a
   candidate this arm admits is one no gain arm can admit, whatever nominated it.
3. By reciprocal overlap, for the one real collision. A region that stopped calling AND fell in
   intensity is seen both by the no-call arm and by this one. A candidate reciprocally overlapping a
   segment already raised on that chromosome, at `RECIPROCAL_OVERLAP` of 0.5 or more, is dropped and
   not reported a second time. It is the same test, the same constant and the same direction of
   preference `scanCopyGain` uses: the arm that was already there keeps the call.
4. By scope. The caller hands every arm the same autosome-only marker map and runs all of them only
   on chromosomes intensity has not already called whole. Everything downstream that already applies
   to a copy-loss segment applies to these unchanged: the restated-loss filter against an
   allele-named loss, the withholding gates, and the refusal records.

`scanCopyNumber` is not edited, and neither is its gain arm. The new arm is its own function, so the
no-call arm's behaviour stays identical by construction rather than by measurement.

## What this arm cannot do, stated before it is run

The gate is the full magnitude of a lost copy, -1.0 log2, and the piece arms keep the whole
magnitude of their event by the project's own standing decision: the gain piece arm keeps +0.585
knowing it costs 9 stated gains, and refuses to be lowered because the dense-probe artefact class is
what a lower bar admits.

So this arm fixes nomination and nothing else. A piece whose median over its REPORTED window has not
fallen a whole copy is refused here exactly as the no-call arm refuses it, and the whole-chromosome
arm asks less than this (`parentage.COPY_SHIFT_FLOOR`, 0.40, paired with a calibrated z against the
array's own noise) because a whole chromosome is not a window probe density can manufacture.
Reaching a shallower piece means moving the gate or giving the piece arm a second channel, and
neither is in this item.

HOW BIG THE DEFECT IS, IS NOT KNOWN AND IS NOT PREDICTED HERE. The defect itself is read off the
code: the no-call channel is the only nominator, so a loss that keeps the array genotyping is never
offered to the gate at any depth, whatever that depth turns out to be. Its SIZE is a separate
question and no number in this file answers it. The instrument that can answer it is the constructed
intensity-only losses of 3.20, built at known span and depth. A count taken from a reconciliation
against a manual call list cannot: the gate is applied to the median over the refined window, so a
median taken over a whole chromosome arm dilutes a focal event by the normal stretch beside it and
settles the question in neither direction.

## What this arm cannot be judged by: the built events of the gate

READ THIS BEFORE READING A CLEAN GATE AS A VERDICT ON THE ARM. The built-event stage can measure
what this arm costs. It is structurally incapable of showing what it gains, and a reader who takes
an unchanged built stage for an inert arm has drawn the wrong conclusion.

The reason is in how the events are built. In `audit/validate/known-answer.ts` a loss moves the
markers of a window to a new log2R level AND moves the no-call rate with them, to the rate measured
on real arrays at that level, which `noCallRatio` can raise further. A built loss therefore carries
the no-call signature a real loss of that depth carries. That signature is exactly what
`scanCopyNumber` nominates from, so the no-call arm reaches every built loss this arm would reach,
gets there first, and this arm's reciprocal-overlap check against `already` then suppresses the
duplicate.

So the expected result on the built events is: no segment added, no segment removed, no answer
moved. That outcome is evidence the dedup fires on real windows rather than evidence of an inert
arm, and the double-report hazard it rules out is a real one, since a window this arm refines wider
or narrower than the no-call arm's could fall under the 0.5 overlap and print the same event twice.

The stage that can show a gain is the constructed intensity-only losses of 3.20, where the level
moves and the calls stay. Nothing in this file predicts how much it will show.

## What would make me withdraw the arm

Any one of these, and the arm comes out rather than being adjusted:

1. A false call where the truth is zero: a printed loss on one of the six bulk diploid arrays, or a
   new printed loss on a chromosome stated free of variation among the 72 quiet arrays, that the
   no-call arm did not already print. This is the test that condemned the unguarded no-call scan,
   which put a 44.9 Mb loss on a diploid adult, and it condemns this arm on the same terms.
2. A rise in the false-call rate on the 853 real rows, measured on the cells and chromosomes where
   nothing is expected.
3. A moved answer on the 4,332 built events, or any moved suite file, that is not an added loss call
   this arm explains.
4. Recall on the constructed-loss suite of 3.20 no better than the no-call arm's at every span and
   depth. An arm that nominates more and finds nothing is cost with no benefit.
5. Needing any existing threshold to move before it shows a benefit.

## What it did, graded after the fact

Everything above was fixed before the arm was built or measured, and is not edited to match what
follows. This section is the result.

Graded with `audit/truth/score.py` against the answer key's truth, `--tag noparent`, without
`--sealed`, on the arrays the tool was not developed on. The baseline is the build without this arm.

NO ADDITIONAL SEGMENTAL LOSS WAS RECOVERED. Stated segmental losses found: 15 of 40 before, 15 of 40
after. This arm is not a sensitivity fix, and anybody reading it as one is reading it wrong.

What it did buy is where the edges sit:

- an edge within 1 Mb of the stated one, 9 to 11
- an edge within 5 Mb, 25 to 29
- median distance from the stated edge, 3.00 Mb to 2.35 Mb, on the jerabek2026 intervals
- three fewer chromosomes carrying no segment at all, on turocy2026

Unchanged: stated whole losses 31 of 49, euploid cells left alone 32 of 32. Aneuploid cells called
went 45 of 64 to 46 of 64.

THE COST, AND IT IS NOT NOTHING. Stated-normal chromosomes left alone went 1172 of 1179 to 1171 of
1179, so one new false call. One stated-gain chromosome is now called the other way, 0 to 1.

Withdrawal criterion 2 therefore fired, on one chromosome. The arm was not withdrawn: Ezra Kruger,
the owner of this project, weighed that one false call against four more breakpoints inside 5 Mb,
with the grading in front of him, and ruled that the arm lands. The cost is accepted rather than
absent, and this is the paragraph that says so.

WHY ZERO RECOVERY DOES NOT MEAN THE DEFECT WAS IMAGINARY. The defect is still what the code says it
is. A parallel lane measuring published full monosomies on this material reads four chromosomes at
chr9 -0.412, chr17 -0.276, chr19 -0.193 and chr5 +0.060, against a shipped gate of -1.0. TREAT THOSE
FOUR AS PRELIMINARY: they are that lane's figures, not reproduced here, they cover four chromosomes
rather than a distribution, and that lane was still measuring the distribution when this paragraph
was written. If they hold, the gate is set deeper than this platform's own whole-copy losses reach,
no nomination arm can get a candidate past it, and 15 of 40 is what that would look like. The gate
is a separate item and nothing in this release touches it.

WHAT THE GATE'S OWN RECORD LOOKS LIKE, so a later reader is not alarmed by it. On the 853 real rows,
106 pieces were added across 38 records and 6 baseline pieces vanished. Those 6 are arm-level
stand-ins: where a withdrawn whole-chromosome call had left an arm-wide placeholder, which
`scoreSample.ts` pushes under "A WITHDRAWN WHOLE CALL IS NOT SILENCE", the scans now place a refined
window on that arm, so the placeholder no longer fires. No call was lost and no sample verdict moved.
The built stage moved 25 of 4,332 records by that same mechanism, with no segment added or removed
anywhere. On the published corpus every added census line is a withheld claim, and no printed claim
changed in any suite file.
