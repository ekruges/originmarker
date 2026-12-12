# 3.20, segmental-loss recall: the rule, written before the run

Pre-registration. This file is committed on its own, before the harness is extended and before
anything is built. It states what will be constructed, what will count as a detection, what will
count as a false call and what will be reported. Nothing under `web/src/` is read differently,
overridden or edited by this item. The numbers this produces are reported as measured.

## 1. The defect, and why the existing harness cannot see it

`scanCopyNumber` in `web/src/segments.ts` nominates every loss candidate from the no-call channel:
its per-marker flag is `absent: !m.called`. A loss that does not make the array stop calling markers
is therefore never offered to the intensity gate, at any depth. The identical fault was found on the
gain side and fixed by `scanCopyGain`, whose docstring states it: the no-call arm is a damage
detector, and the gains that were real biology "were never offered to the gate at all".

`audit/validate/constructed-losses.ts` could not measure this. Its `splice()` replaces the
recipient's `genotype`, `baf` and `log2R` with a real monosomic donor's over the stretch, so the
donor's no-call pattern travels with the transplant. Every construction the harness has built
arrived with an elevated no-call rate inside the stretch, nomination always succeeded, and the loss
that moves intensity without stopping the calls has never been constructed once. The harness was
blind in the same way as the tool.

## 2. The two thresholds, which are not the same threshold

The segmental loss gate is `delta <= -SEGMENT_LRR_SHIFT`, and that constant is **1.0** on the proven
chip (`web/src/platform.ts:178`, pinned at 1.0 by `web/src/segments.check.ts:319`). **The gate is a
median shift of -1.00 log2.**

**On this platform the shipped loss gate admits only near-complete losses.** A one-copy loss present
in all the DNA is log2(1/2) = -1.0, so the gate sits essentially at full depth: a piece has to be
missing a whole copy throughout to clear it. Anything mosaic, and anything the array reads with the
compression amplified material carries, is refused by magnitude whatever nominates it. That is a
property of the shipped constant and is stated here as the backdrop to every row below.

The figure 0.40 is not this gate and does not appear in `segments.ts`. It was the reporting level of
a separate reconciliation analysis, taken as a median across a whole chromosome arm, and the
coordinator has withdrawn the "18 of 43" count that rested on it: re-measured against the real gate
it is 3 of 43, and only 6 of the 27 calls the array already places at the cut clear -1.00 on that
statistic either, which shows the statistic cannot answer the question in either direction. An
arm-wide median dilutes a focal event with the normal stretch beside it, where the gate is applied
to the refined window. **No number in this document is derived from the withdrawn count.**

The defect this run measures does not depend on it. It is read from the code: `splice()` carries the
donor's `genotype` and `baf`, so every constructed loss has arrived with an elevated no-call rate
inside the stretch and nomination has always succeeded in the test; and `scanCopyNumber` nominates
from `absent: !m.called` alone, which `scanCopyGain`'s own docstring already names as the reason the
real gains "were never offered to the gate at all".

A separate constant happens to share the value and is easy to confuse with the gate, so it is named
here to be set aside: `parentage.COPY_SHIFT_FLOOR` is 0.40 log2 and is the WHOLE-chromosome
magnitude floor, paired with a calibrated z (`web/src/platform.ts`, bounded in
`parentage.check.ts:698`). It gates a different claim and is not the source of the withdrawn figure.

This has a consequence stated here rather than discovered later: for any construction whose measured
shift is shallower than -1.00, a miss in the copy channel is the GATE and carries no information
about nomination. Only a construction that clears -1.00 can separate the two by outcome alone. The
depth grid below is built to straddle -1.00 for that reason, and section 6a records the split per
construction directly rather than inferring it.

Other figures fixed by the code and not by this run:

| constant | value | where |
| --- | --- | --- |
| shortest loss window reported | 1.0 Mb | `MIN_SEGMENT_SPAN_BP`, segments.ts |
| shortest allele run reported | 3.0 Mb | `OTHER_MIN_SPAN_BP`, otherParentLoss.ts |
| window threshold | 250 | `SEGMENT_LRT`, platform.ts |
| markers per window | 2,400 | `MIN_SEGMENT_MARKERS`, platform.ts |

## 3. Construction modes

Three, the first two being the comparison and the third the null for both.

1. **`transplant`** — the existing mode, unchanged. Over the stretch the recipient takes the donor's
   `genotype`, `baf` and `log2R`. The donor is a real cell Table S3 publishes with a monosomy of a
   named parent, so its no-call pattern travels with it.
2. **`intensity`** — new, behind `OM_INTENSITY_ONLY=1`. Over the stretch the recipient takes only
   the donor's `log2R` and keeps its own `genotype` and `baf`. This is a loss that moved the
   intensity and did not stop the calls: the loss `scanCopyNumber` cannot nominate.
3. **`control`** — the existing mode, run inside both of the above. The donor is a recipient-grade
   cell whose chromosome Table S3 publishes normal and which prints no run as read. Nothing was
   lost and nothing should be found.

The two modes differ in exactly one thing: whether the donor's calls travel with its intensity.
Recipients, donors, chromosomes, stretch positions, spans and depths are identical between them.

To evidence the mechanism rather than infer it, every construction records the share of no-calls
inside the stretch and the recipient's own autosomal no-call share. The transplant mode is expected
to raise the first well above the second and the intensity mode to leave them equal. If that is not
what the two modes do, the modes are not what this document says they are and the comparison is
void.

## 4. Spans

**3 Mb and 10 Mb.**

3 Mb is the shortest span at which the allele channel reports at all (`OTHER_MIN_SPAN_BP`), so a
shorter stretch silences that channel for a reason unconnected to this measurement and confounds the
comparison between modes. 10 Mb is clear of both floors, so a miss there is not a span failure.

Spans of 1, 1.5 and 2 Mb, which the harness builds today, are left out: they measure the span floor,
which 3.20 is not about, and each costs as much as the two kept.

## 5. Depth

The shift today is `x.log2R - d.centre + cellCentre`: the donor's deviation from its own genome
centre, re-centred on the recipient's, which is whatever the donor had, i.e. full depth. Depth
becomes a factor on that deviation:

    log2R = cellCentre + (x.log2R - d.centre) * depth

At `depth = 1` the multiplication is by one and IEEE 754 addition is commutative, so the line is
bit-identical to today's. Smaller depths give shallower losses.

**Grid: 1.50, 1.00, 0.60, 0.40, 0.25.**

A one-copy loss present in all the DNA sits at log2(1/2) = -1.0, and the donors are such losses, so
the built shift at depth *f* is expected near -1.0*f*. The grid therefore:

- covers the shallow end, where a mosaic or compressed loss sits — 0.60, 0.40 and 0.25 give about
  -0.60, -0.40 and -0.25, so the curve has points where the array actually reads real events, even
  though none of them can clear the gate;
- brackets the real segmental gate of -1.00 on both sides. **1.50 is above the gate and is the only
  depth that can attribute a miss to nomination.** Depth 1.00 lands on the gate, where noise decides,
  and every depth under it is refused by the gate whatever nominates it. Without a depth that clears
  the gate with room, this run could only report that nothing is found and could not say why. 1.50 is
  a loss deeper than one copy, which is what a homozygous deletion is, so it is a real event and not
  an artificial one.

This fifth depth is a deliberate addition to the grid as the item was handed over, which asked for
depths at or below 1.00. It is added for attribution and not to improve a number: it makes the
transplant mode's advantage, if there is one, measurable instead of hidden behind the gate.

The nominal multiplier is not trusted. The median `log2R` inside the stretch less the recipient's own
genome centre is measured on the spliced rows, recorded per construction as `builtShift`, and
reported beside the nominal depth. `builtShift` is the same statistic in the same units as the
`delta` the gate tests.

**Stated in advance as a weakness of this construction:** the factor scales the donor's whole
deviation, its within-stretch scatter included. A construction at depth 0.25 carries about a quarter
of the donor's noise as well as a quarter of its shift, where a real mosaic loss at that depth would
carry the array's full noise. The bias makes a shallow loss *easier* to find than the real thing, not
harder, so a recall that collapses anyway is not explained by it.

Controls are built at depth 1.00 only. A control donor has no loss, so scaling its deviation only
shrinks its noise, and depth 1.00 is the noisiest and therefore the most permissive null.

## 6. What counts as a detection

The built stretch is `[start, end)` on the built chromosome. `first` and `last` are the first and
last marker positions actually replaced, and the edges are scored against those.

Two channels, counted separately, because they are different arms of the tool:

- **allele channel** — a `parental-absence` run on the built chromosome whose `absentParent` is the
  parent the donor lost, overlapping the stretch. The only channel the harness counts today.
- **copy channel** — a `copy-loss` segment on the built chromosome overlapping the stretch. The
  channel `scanCopyNumber` feeds and the one the defect lives in. The harness has never counted it.

A run counts as found whether printed or withheld: a withheld run was raised and reached the gate,
and the difference between raised-then-refused and never-raised is the whole question. Printed and
withheld are reported separately and never pooled.

Where more than one run of a channel overlaps the stretch, the one covering the most of it is the
detection.

**Stated in advance:** the `intensity` mode leaves the recipient's genotypes and BAF untouched, so
the allele channel cannot fire on it at all, and in the `transplant` mode the allele channel is
unaffected by depth, because depth scales only `log2R`. The intensity mode's allele recall is zero
*by construction* and is evidence of nothing. **The comparison between modes is therefore reported
on the copy channel**, with the union given beside it for completeness. A headline resting on the
union would be an artefact of the construction rather than a measurement of the defect.

**How a miss is attributed.** A candidate that is nominated and then fails the gate leaves no
segment and no refusal, so the output cannot distinguish it from one never nominated. `builtShift`
is what separates them:

- `builtShift` past -1.00 and the copy channel misses → the miss is **nomination**, because a
  nominated window at that shift clears the gate;
- `builtShift` short of -1.00 and the copy channel misses → the miss is the **gate**, in either
  mode, and says nothing about nomination;
- transplant finding at a depth and span what intensity misses at the same depth and span, with the
  no-call shares showing the intended difference, is the defect. Nothing else differs between them.

## 6a. Nomination and the gate, recorded apart, per construction

Section 6 attributes a miss by argument. That is not enough, because the two causes have different
fixes: a loss never nominated wants a nomination channel, a loss nominated and refused wants the
gate moved, and nothing else in this repository can tell them apart. So each construction records
both directly:

- `nominated` — whether `scanChromosome`, over the same `absent: !called` flag and the same
  `externalNull` median over the sample's other autosomes, raises a window overlapping the stretch.
  This is the nomination step of `scanCopyNumber`, run on its own.
- `nomScore`, `nomNull`, `nomSpan` — that window's likelihood ratio against `SEGMENT_LRT` of 250,
  the null it was scored against, and its reported span.
- `nomDelta` and `gate` — the window's median log R against the genome median over the reference
  chromosomes the result names in `copyReference`, and whether it clears -1.00. The same statistic,
  the same units and the same bound `scanCopyNumber` applies.
- `spanOk` — whether the reported span clears `MIN_SEGMENT_SPAN_BP`.

Read together with `foundCopy`, every miss falls into exactly one of four classes, and the table
reports the counts of each:

| `nominated` | `gate` | `foundCopy` | what the miss is |
| --- | --- | --- | --- |
| false | — | missed | **nomination**: no window was ever raised |
| true | false | missed | **the gate**: the window was raised and refused on magnitude |
| true | true | missed | **downstream**: raised, cleared, and dropped after the scan |
| true | true | printed or withheld | not a miss |

These functions are imported from `web/src/segments.ts` and called. Nothing there is changed. Where
the reconstruction and the tool disagree — `nominated` and `gate` and `spanOk` all true while
`foundCopy` is missed, or the reverse — the disagreement is reported as a count rather than
smoothed over, because it bounds how far this reconstruction can be trusted.

## 7. What counts as a false call

- **Primary:** the share of `control` constructions yielding a detection in either channel
  overlapping the control stretch. Nothing was lost there.
- **Off-stretch:** any run, either channel, that the recipient as read does not have and that is not
  the built one. Recorded per construction and reported as a rate.

## 8. What will be reported

One row per (mode, span, depth):

- constructions attempted;
- median measured `builtShift`, and the median no-call share inside the stretch against the
  recipient's own;
- copy-channel detections, printed and withheld separately, and the rate;
- allele-channel detections, printed and withheld separately, and the rate;
- union rate;
- edge error: median and maximum of `|runStart - first|` and `|runEnd - last|` in kb, over the
  detections of the channel reported.

Beside the table: the control false-call rate per mode, the off-stretch false-call rate, and the
headline comparison of the copy channel between the two modes at the same span and the same depth,
with the miss attribution of §6 applied.

Every cell is reported, the empty ones included. A row with no detections is a result. Constructions
that error, recipients that build nothing and anything the run could not build are reported in the
table rather than dropped from the denominator.

## 9. Fixed before the run, and not adjustable by it

- Recipients, donors and built chromosomes keep the harness's existing rules unchanged: a recipient
  has at least `MIN_NORMAL` = 19 autosomes published normal in Table S3, has an array, states the
  built chromosome normal and prints no run on it as read; a donor is the cell with that monosomy
  having the most chromosomes published normal, among cells read as two genomes with no drop-in; the
  chromosomes are the two most-published monosomies per direction, chromosome 6 excluded.
- One stretch position, the middle of the chromosome's markers (0.45), instead of the harness's
  three. This is a cost cut, stated in advance: replication comes from up to 64 recipient-chromosome
  pairs, and a second and third position on the same chromosome of the same cell add far less than
  they cost.
- Both father arms, the measured and the rebuilt, are scored. **Named fallback if the box cannot
  finish:** the rebuilt father alone, which is the configuration the laboratory runs
  (`audit/validate/run.sh`). The copy channel reads no parent at all, so the mode comparison does
  not rest on this choice.
- No constant in `web/src/` is changed, overridden or read through an environment variable. Not
  `SEGMENT_LRR_SHIFT`, not `COPY_SHIFT_FLOOR`, not `SEGMENT_LRT`, not `MIN_SEGMENT_SPAN_BP`, not
  `OTHER_MIN_SPAN_BP`, not `MIN_SEGMENT_MARKERS`.
- The depth grid, the spans, the detection rule and the attribution rule above are not revised after
  seeing a number. If the grid has to be cut to fit the machine, the cut is recorded here with its
  reason, and the dropped rows are named in the report as not run, never as not detected.
- No threshold is tuned. A disappointing number is reported as measured.

## 10. What this run cannot settle

The baseline it measures is `main`: the no-call nomination arm alone. The intensity-nominated loss
arm of 3.19 does not exist on this branch, so this run measures what that arm has to beat and not
the arm itself.

It cannot say how many of Joy's 43 a nomination fix would recover. The statistic those were screened
with, an arm-wide median, has been withdrawn as unfit for the question, and no replacement screen of
them exists yet. What this run can give is the thing that screen could not: at a known span and a
known measured shift, whether the tool's silence is nomination or the gate. Carrying that to the 43
needs each of them re-measured on the refined window, which is not this item.

It also does not say whether the gate should be where it is. It reports what the gate at -1.00 does
to constructions of known depth. Moving it is a separate decision and not this item's to take.

## 11. Amendment, written after measuring the construction and before any recall run

Section 3 requires the construction to be checked before it is trusted, and section 5 says the
nominal depth is not trusted. Both checks were run first, on the spliced rows alone, with no
scoring and so with no recall information. They falsify an assumption section 5 rested on, so the
grid is restated here rather than left standing on a figure now known to be wrong.

**Measured.** Depth 1 in the transplant mode is bit-identical to the line this harness used before
depth existed: 825,656 rows, every `genotype`, `baf` and `log2R` equal, `Object.is` so NaN matches
NaN. The intensity mode leaves every genotype and BAF as the recipient's and every log R equal to
the transplant's. The modes are what section 3 says they are.

**Falsified.** Section 5 expected a full-depth built shift near -1.0, because the donors are
one-copy losses. They are not built that deep. One recipient against both donors, at 10 Mb:

| built chromosome | full-depth shift | no-calls in stretch | recipient's own |
| --- | --- | --- | --- |
| chr9, maternal donor | -0.412 | 18.9% | 9.6% |
| chr17, maternal donor | -0.276 | 5.8% | 9.6% |
| chr5, paternal donor | +0.060 | 12.5% | 9.6% |
| chr19, paternal donor | -0.193 | 11.8% | 9.6% |

A published monosomy on this material, re-centred on the recipient's own genome, carries -0.41 to
+0.06 and not -1.0. That is the amplification compression the repository already records elsewhere:
`COPY_SHIFT_FLOOR` sits at 0.40 because four arrays of one biopsy disagree by 0.33, and 0.40 is
stated there as "40% of a loss". The arrays read a lost copy at about four tenths of its textbook
magnitude.

Three consequences, stated before the run:

1. **The depth factor cannot deliver a controlled depth.** It multiplies the donor's own deviation,
   and that deviation is different on every chromosome and positive on one. No single factor puts
   every construction at a stated shift, and on chr5 no positive factor produces a loss at all.
   The factor is kept exactly as specified, because depth 1 must stay bit-identical to today; what
   changes is that the table is read on the measured `builtShift`, binned, with the nominal factor
   beside it rather than in place of it.
2. **The grid is extended upward, to 0.25, 0.60, 1.00, 1.50, 2.50, 4.00.** The design goal in
   section 5 was to straddle the -1.00 gate. Against a full-depth shift of -0.41 rather than -1.0,
   the published grid reaches only -0.62 and so sits entirely on one side of it. 2.50 puts the chr9 construction at about -1.03 and 4.00 puts chr9 and
   chr17 past the gate with room, which is what section 6 needs to attribute a miss to nomination.
   The depth of 0.40 is dropped as redundant: at a full-depth shift of -0.41, depth 1.00 already
   lands at -0.41. This is an extension to meet the stated design goal against a measured anchor, not
   a revision toward a number: no recall has been computed at the time of writing.
3. **chr5 is expected to clear nothing at any depth**, and chr19 and chr17 to need factors of about
   5 and 4. Those rows are reported as built and not detected, with their measured shift beside
   them, and are not quietly dropped.

**The fallback of section 9 is invoked.** The rebuilt father alone is scored, not both arms. The box
is a 4 GB container, one scoring costs about 13 seconds, and the grid above is 1,664 constructions;
both arms would not finish. The copy channel, which carries the headline, reads no parent at all.

**What this makes likely, and is not permitted to change the reporting.** If a full-depth
construction reads -0.41 and the segmental gate is -1.00, the copy channel should find nothing in
either mode at or below depth 1, and the modes should separate only at the depths that clear the
gate. That prediction is recorded here so that the result can contradict it. The gate is not moved
to meet it.
