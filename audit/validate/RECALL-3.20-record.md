# The 3.20 measurement record

What the constructed-loss run measured, in the form a reviewer can check without the corpus.
`RECALL-3.20-rule.md` is the rule, fixed before any of this was run; this file is the result.

Three of these sections answer questions the recall table itself raised and does not settle:
whether the no-call nomination channel is weak on this data or structurally incapable, how deep a
real one-copy loss actually reads on this material, and how far the edges of a found loss sit from
the truth. Nothing here is a threshold anyone tuned. Each section names the run it came from and
the statistic it used, so it can be re-derived.

Cells are numbered within each measurement. No accession or sample identifier appears here.

## Completeness of the sweep, checked rather than assumed

Every number below rests on the sweep having run to the end. The container was capped at 4 GB while
it ran, with two processes each holding a whole array, so a process lost to the OOM killer is a real
way for a cell of the recall table to read zero for the wrong reason. Checked four ways:

- Both output files end with the harness's own `DONE` marker, so both processes reached the end of
  their recipient list.
- The grid is rectangular: all 12 (span, depth) cells hold exactly 60 built constructions, in both
  modes. A process killed part way leaves the later cells short.
- The two modes cover an identical key set: 720 constructions each on (cell, chromosome, span,
  depth, direction), with 0 present in one mode and absent from the other. They were separate
  processes, so a kill would hit one and not the other.
- Neither process log contains `kill`, `oom`, `heap`, `abort` or `fatal`. Both contain only the
  type-stripping warning.
- The container host's own kernel log records no OOM kill in this container during the sweep's
  window. That is the check the four above cannot replace, because an OOM kill is a SIGKILL and
  leaves nothing in the victim's own log. Three OOM kills do fall in or near that window, one of
  them inside it, and all three name a different container's cgroup and a different uid.

One OOM kill did hit this container later the same day, and it is worth recording because it shows
the check is not ceremonial. It killed a node process holding 1.37 GB while a first attempt at the
loss-arm comparison was running two such processes against a 4 GB cap alongside another lane's
checks. That attempt had written no output and was discarded; the comparison was rerun from the
start after the cap was raised. No reported number comes from it.

Per-recipient counts are 36 or 48 rather than uniform. That is by construction, not loss: a
recipient is built on only those chromosomes that have an eligible donor and read clean, which is
three for some cells and four for others, times the 12 grid cells.

So **no construction in the sweep was lost to a kill, and no cell of the recall table reads zero
because a process died.** Re-check with `/root/audit_complete.py`.

---

## A. The no-call nomination channel, as arithmetic

`scanCopyNumber` nominates every loss candidate from the no-call indicator and only then asks the
intensity to agree. This section is the nomination step's own arithmetic, so the claim that the
channel cannot nominate a segmental loss on this platform can be checked rather than taken.

The scan is a likelihood ratio over the indicator. `canDetectLoss` in `web/src/segments.ts` states
the closed form, and `scanChromosome` is what applies it:

    kl(e, n) = e * ln(e/n) + (1 - e) * ln((1 - e)/(1 - n))
    score    = markers * kl(inside, null)
    nominated when score >= SEGMENT_LRT

On the proven chip `SEGMENT_LRT` is 250 and `MIN_SEGMENT_MARKERS` is 2,400. `null` is
`externalNull`, the median per-chromosome no-call rate over the sample's other autosomes.

**The scan's narrowest window is 2,400 markers, which is what the score must be computed over.**
`scanChromosome` runs `for (let w = minMarkers; w <= n; w *= 2)`, so the smallest window it ever
tests is 2,400 markers wide, roughly 8 Mb on this array. A stretch narrower than that is never
scored as itself: it is diluted with however much normal genome the window needs to reach 2,400
before the likelihood is taken. The first pass took the 3 Mb score over the 865 markers the stretch
holds, which overstates what the scan sees. Corrected:

| span | mode | stretch markers | inside rate | what the scan sees over 2,400 | null | score | short of 250 |
|---|---|---|---|---|---|---|---|
| 10 Mb | transplant | 3,134 | 0.1214 | 0.1214, undiluted | 0.1160 | **0.34** | 742x |
| 3 Mb | transplant | 865 | 0.1563 | 0.1305, diluted by 1,535 normal markers | 0.1160 | **2.38** | 105x |
| 10 Mb | intensity-only | 3,134 | 0.1139 | below the null | 0.1160 | **0** | never |
| 3 Mb | intensity-only | 865 | 0.1077 | below the null | 0.1160 | **0** | never |

At 10 Mb the 2,400-marker window fits inside the stretch, so there is no dilution and the rate the
scan sees is the rate measured. At 3 Mb the stretch is a third of the narrowest window.

What it would take to clear the threshold:

- over a 2,400-marker window, a no-call rate of **0.2847**, which is 2.45 times the null
- which, for a 3 Mb stretch diluted into that window, means an inside rate of **0.5841**: 58% of the
  markers inside the loss would have to fail to genotype

Three things follow, and the first is the one that matters.

1. **A real transplanted monosomy delivers 0.1214 inside against a null of 0.1160, and nomination
   needs 0.2847.** The material is not short of the bar by a little. A complete one-copy loss,
   carried on the donor's own array with its own amplification artefact, raises the no-call rate by
   half a point where the channel needs seventeen points. That is the sense in which the channel is
   structurally incapable rather than weak on this data: the signal it reads is not small, it is
   almost absent, and no span or depth in the grid changes it.

2. **At 3 Mb a loss is never scored as itself.** It would need 58% of its markers to go uncalled to
   survive the dilution, against the 12% a real monosomy delivers.

3. **In the intensity-only mode the inside rate is BELOW the null** at both spans, 0.1139 against
   0.1160 and 0.1077 against 0.1160. `scanChromosome` discards a window whose rate does not exceed
   the null before computing any score, so these score nothing at all. A loss that moves the
   intensity without making the array stop calling markers leaves the no-call indicator very
   slightly cleaner than the genome's own median, not dirtier. The channel is not merely blind to
   it; it points the wrong way, and the scan's own guard then drops it.

And one check on the harness rather than on the tool:

4. **The score does not move with depth, and should not.** Depth scales `log2R`. The no-call
   indicator reads `genotype`. Every depth row is identical by construction, which is the check
   that the depth sweep moves the gate statistic and nothing else.

What the run observed, against that arithmetic: of 720 transplant constructions 18 were nominated
and 2 of those cleared the gate; of 720 intensity-only constructions 0 were nominated. The 18 are
the upper tail of donors whose no-call rate inside the stretch is far above the 0.1214 median, not
a disagreement with the table.

From `/root/recall/T.out` and `/root/recall/I.out`, fields `rows`, `noCallIn`, `nomNull`.

---

## B. How deep a real one-copy loss reads on this material

The recall run re-centred published monosomic donors onto recipients and measured built shifts of
-0.41, -0.28, -0.19 and +0.06 on four chromosomes. Those four numbers imply the shipped loss gate
of -1.0 can never fire here, which would be a second defect independent of nomination. Four numbers
from four donors cannot carry that, so the depth was measured directly on every published full
monosomy in the corpus, with no transplant and no recipient.

**What was measured.** Every cell for which Table S3 states at least one whole-chromosome monosomy
of a named parent, stated alone. 108 monosomies, 15 distinct cells, 22 distinct chromosomes, 49
maternal and 59 paternal. For each, the chromosome's median `log2R` against a genome centre, taken
two ways:

- **all-marker centre**, the cell's median over all autosomal markers, which is what `scoreSample`
  uses as `genomeLrr` when a cell has no usable copy reference
- **normal-chromosome centre**, the median over the markers of the autosomes Table S3 publishes
  normal *in that same cell*, which a cell's own monosomies cannot pull down

| statistic | n | min | q25 | median | q75 | max | positive | at or below -1.0 |
|---|---|---|---|---|---|---|---|---|
| monosomy, all-marker centre | 108 | -0.794 | -0.213 | **-0.027** | +0.164 | +0.724 | 46 | **0** |
| monosomy, normal-chrom centre | 96 | -0.838 | -0.462 | **-0.309** | -0.053 | +1.330 | 22 | **0** |
| monosomy, same over the 10 Mb window only | 96 | -0.858 | -0.443 | -0.248 | +0.031 | +1.407 | 28 | **0** |

The normal-chromosome centre is undefined for 12 of the 108, in three cells that have no autosome
published normal.

**No published full monosomy in this corpus reaches the gate, on any of the three statistics.** The
deepest single observation in 108 is -0.858. The gate is -1.0.

### The control population: every chromosome published NORMAL, on every array

The first pass took the control from the 15 aneuploid cells alone, 184 normal chromosomes. That is
a thin and badly selected basis for a noise floor, so it was rerun over every cell in the corpus
with an array: 31 cells, 477 chromosomes published normal on 28 of them, 17 cells with a median
autosomal no-call rate at or under 0.15. The monosomy count is unchanged at 108 on 15 cells, which
confirms the narrower run had already found all of them.

Both candidate statistics, since the gate reads a refined window and not a whole arm:

| statistic | population | n | q05 | q25 | median | q75 | q95 | min |
|---|---|---|---|---|---|---|---|---|
| whole chromosome, all-marker centre | monosomy, all cells | 108 | -0.517 | -0.213 | -0.027 | +0.164 | +0.644 | -0.794 |
| whole chromosome, all-marker centre | normal, all cells | 477 | -0.415 | -0.056 | +0.030 | +0.128 | +0.416 | -2.015 |
| whole chromosome, all-marker centre | monosomy, good arrays | 41 | -0.520 | -0.328 | **-0.201** | -0.024 | +0.066 | -0.623 |
| whole chromosome, all-marker centre | normal, good arrays | 304 | -0.262 | -0.047 | +0.020 | +0.087 | +0.251 | -2.015 |
| 10 Mb window, normal-chrom centre | monosomy, all cells | 96 | -0.668 | -0.443 | -0.248 | +0.031 | +1.041 | -0.858 |
| 10 Mb window, normal-chrom centre | normal, all cells | 477 | -0.493 | -0.138 | +0.016 | +0.154 | +0.349 | -2.246 |
| 10 Mb window, normal-chrom centre | monosomy, good arrays | 41 | -0.720 | -0.551 | **-0.382** | -0.198 | +0.040 | -0.858 |
| 10 Mb window, normal-chrom centre | normal, good arrays | 304 | -0.350 | -0.103 | +0.015 | +0.113 | +0.249 | -2.246 |

**At -1.0, zero of 108 monosomies cross on any statistic, while 18 of 477 normal chromosomes do.**
The present gate's discrimination is not merely weak at that level, it is the wrong way round.

### Where the two populations do separate

A gate is worth discussing only where monosomies cross and normal chromosomes do not. Crossing
rates at each candidate level, monosomy against normal, the second being the false-call rate the
level costs:

| level | whole chrom, all cells | whole chrom, good arrays | 10 Mb window, all cells | **10 Mb window, good arrays** |
|---|---|---|---|---|
| -0.20 | 0.287 vs 0.111 (2.6x) | 0.512 vs 0.086 (6.0x) | 0.552 vs 0.184 (3.0x) | 0.732 vs 0.135 (5.4x) |
| -0.34 | 0.111 vs 0.059 (1.9x) | 0.171 vs 0.020 (8.7x) | 0.438 vs 0.096 (4.5x) | **0.634 vs 0.056 (11.3x)** |
| -0.50 | 0.056 vs 0.048 (1.2x) | 0.073 vs 0.013 (5.6x) | 0.219 vs 0.050 (4.3x) | **0.341 vs 0.013 (26.0x)** |
| -0.70 | 0.009 vs 0.040 (0.2x) | 0.000 vs 0.007 | 0.052 vs 0.025 (2.1x) | 0.073 vs 0.003 (22.2x) |
| -1.00 | 0.000 vs 0.038 | 0.000 vs 0.003 | 0.000 vs 0.019 | 0.000 vs 0.003 |

Two things decide this table, and the threshold is the smaller of them.

- **The window statistic beats the whole-chromosome statistic by a wide margin**, which is the same
  point the coordinator made about their own -0.40: an arm-wide median dilutes a focal event with
  the normal stretch beside it. At -0.50 the window separates 26-fold where the whole chromosome
  separates 5.6-fold.
- **Array quality decides more than the level does.** At -0.50 on the window, good arrays separate
  26-fold and the full set 4.3-fold. On the poorer arrays there is no copy signal at this statistic
  to gate at any level.

### Is it the material or the re-centring step? Both, and neither rescues the gate

The re-centring step accounts for a measurable part of it, in the direction that makes the gate
harder to reach. A donor carrying 7 to 12 monosomies out of 22 autosomes has its own all-marker
median already pulled toward one copy, so the depth measured against that centre is shallower than
the truth. Per cell, the normal-chromosome centre sits **+0.15 to +0.44 above** the all-marker
centre in the cells carrying many monosomies, and the effect is visible directly:

| monosomies the cell carries | cells | n | median depth, all-marker centre | median depth, normal-chrom centre |
|---|---|---|---|---|
| 1 to 2 | 3 | 4 | -0.518 | -0.518 |
| 3 to 6 | 2 | 10 | -0.042 | -0.059 |
| 7 to 9 | 6 | 46 | -0.168 | -0.412 |
| 10 to 22 | 4 | 48 | +0.035 | -0.160 |

Correcting for it moves the median from -0.027 to -0.309 and the deepest single observation from
-0.794 to -0.838. So: roughly 0.28 of the apparent shallowness is the centring choice, and the rest
is the material. Fully corrected, the compression is still a factor of about three, and no
monosomy in the corpus reaches -1.0. **The gate is unreachable on this platform for reasons the
centring choice does not explain and cannot fix.**

### chr5's positive sign is one bad donor, but chr5 is genuinely shallow

Nine cells publish a chr5 monosomy. Seven of the nine read negative. The median is -0.069 and the
deepest is -0.517. The two that read positive, +0.028 and +0.367, are the two worst arrays in the
whole set, with median autosomal no-call rates of 0.243 and 0.374. The +0.060 the recall run
reported is the donor the harness happened to pick, and is not a feature of chr5.

chr5 is on the shallow side of the chromosomes all the same: its median of -0.069 sits against
-0.213 for chr19 and -0.430 for chr22. chr19 reads negative in 7 of 7 cells and never positive, as
deep as -0.623 against the all-marker centre and -0.782 against the normal-chromosome centre.

Per chromosome, monosomies only, all-marker centre: 22 chromosomes, medians from -0.430 (chr22) to
+0.588 (chr14, n=1). Nine of 22 have a positive median. None of the 22 has any observation at or
below -1.0.

### The verdict this leaves for the gate

**The compression is real, it is mostly the material, and the gate at -1.0 cannot fire on a
complete one-copy loss anywhere in this corpus.** A monosomy reads between a quarter and two fifths
of textbook magnitude here: -0.309 as the corrected median over all 108, -0.201 on good arrays at
the whole-chromosome scale, and -0.382 on good arrays through the 10 Mb window, against normal
chromosomes sitting at +0.015 to +0.030 on the same statistics. The re-centring step is a genuine
confound and was worth
about 0.28 of the median, so the first four numbers overstated the compression, but correcting it
in full still leaves every one of the 108 short of the gate, the deepest at -0.858.

**A usable operating point does exist, which the narrower first pass had missed.** On the window
statistic, restricted to arrays whose own no-call rate is at or under 0.15:

- **-0.50 detects 34% of full monosomies (14 of 41) at a 1.3% false-call rate (4 of 304).**
- -0.34 detects 63% (26 of 41) at 5.6% (17 of 304).

Those are whole-chromosome monosomies read through a 10 Mb window, so they are the easiest case,
and a segmental loss will do worse. They are not a recall forecast. They are evidence that the
statistic has real discriminating power on this material once the window and the array quality are
right, which the first pass, taken on whole chromosomes across all arrays, did not show.

**This changed my verdict, and the reason it changed is worth recording.** On the first pass I
concluded the remedy did not follow from the data, because at the whole-chromosome scale across all
31 arrays no level separates the two populations by more than 2.6-fold. Widening the control
population from 184 chromosomes to 477 and reading the window statistic instead of the arm made a
26-fold separation visible at -0.50. The first conclusion was not wrong about what it measured; it
was measuring the wrong statistic on too small a control set.

So 3.23's question is not what number to lower the gate to. It is whether the gate can be made
conditional on array quality, and whether it should read the refined window rather than the arm. A
single loosened gate applied to every array buys recall at a false-call rate the poorer half of the
corpus cannot support.

**What this measurement cannot settle.** The monosomies come from the 15 cells that have one
published, so they are selected for aneuploidy; the clean estimate rests on 6 of those cells and 41
monosomies, against a control of 304 chromosomes on 17 cells. A larger set of good arrays would
tighten the operating point. It would not move the finding that nothing reaches -1.0, which holds
on all 108 at once. And none of this is a segmental measurement: every number here is a whole
chromosome, measured through a 10 Mb window in the window rows.

Reproduce with `/root/compression.ts` on the dev box, once plain for the 15 cells carrying a
monosomy and once with `OM_ALL_CELLS=1` for all 31 with an array, then `/root/compression_table.py`
for the distributions and `/root/noise_floor.py` for the crossing-rate tables. None is in
the repository: the first reads the corpus and the second reads its output, which carries per-cell
rows.

---

## C. The allele channel's edge error, which nobody else is holding

Not part of 3.20's question, and recorded here because the Robles paper uses this tool for
breakpoint claims and a found loss with a badly placed edge is a wrong breakpoint, not a miss.

Each reported edge against the built edge, in kb, over every construction the allele channel found,
both modes pooled:

| chrom | edges | median | q75 | max | start edge median | end edge median |
|---|---|---|---|---|---|---|
| 5 | 36 | 638 | 4,800 | 4,800 | **4,800** | 361 |
| 9 | 162 | 265 | 401 | 847 | 401 | 64 |
| 17 | 236 | 53 | 124 | 427 | 54 | 43 |
| 19 | 326 | 99 | 130 | **14,836** | 99 | 99 |
| all | 760 | 99 | | 14,836 | | |

Two separate problems, and they are not the same shape.

- **chr5 is a fixed start-edge offset, and this run cannot say whose fault it is.** The start edge
  sits 4,800 kb inside the built stretch on every one of the 18 constructions found, with no
  scatter at all: median, q75 and maximum are the same number. The end edge is off by 361 kb. A
  4.8 Mb offset on one side of a 10 Mb claim is half the segment, so it matters either way, but
  there are two explanations and they call for opposite responses:
  - the tool is placing the left edge wrongly, which is a defect, or
  - the construction cannot be seen over its first 4.8 Mb, because the donor and the recipient
    happen to share a paternal haplotype there, so there is no parental absence to detect and the
    tool is right to start the run where it does.

  The second is a blind spot of the construction, not of the tool, and the harness's own header
  warns about exactly this: the donor's haplotype over the stretch may match the recipient's. All
  18 constructions use the same donor for chr5, because `donorFor` picks one donor per chromosome,
  so this run has no variation to separate the two. **The check that would separate them:** rebuild
  chr5 from a second donor, or compare against the copy channel's edges, which do not depend on
  haplotype. Until one of those is run this should not be reported as a tool defect.
- **chr19 is a tail.** The typical error is 99 kb, which is fine, and the worst is 14,836 kb, which
  is larger than many of the segments being claimed. 326 edges with a median of 99 kb and a maximum
  150 times that is a rare failure mode, not a bias.
- chr17 and chr9 are fine at 53 kb and 265 kb.

**A correction to my own earlier reporting.** I described 4,800 kb as chr5's median edge error. It
is the median of the START edge alone. Pooled over both edges chr5's median is 638 kb. The 4,800 kb
figure is real and is the more alarming of the two, but it is one edge, not both.

From `/root/recall/T.out` and `/root/recall/I.out`, fields `runStart`, `runEnd`, `first`, `last`,
via `/root/arith.py`.
---

## D. The intensity-nominated loss arm against this baseline

Measured on the loss arm's tree, checked out as `d02fa45` and reported as **`6b47132`**. That commit
was reworded after this run began; the two are identical in content, verified here rather than taken
on trust: both name tree `c06240067ec7dd673934e1d43c1fc9c4cf2841be` and `git diff d02fa45 6b47132`
is empty. The arm has since shipped as 6.36.0.

Same construction modes, spans, depths, place and father arm as the baseline, one process per mode
in both runs, 720 built constructions and 56 controls per mode in each. Recipient coverage is
identical: every (cell, chromosome, span, depth, direction) key the loss-arm run built is one the
baseline also built and none is new, so the arm did not change which cells qualify as recipients and
the tables line up cell by cell. Both loss-arm processes end with `DONE` and both grids are
rectangular at 60 constructions in all 12 span-and-depth cells. The run took 1h40m.

### The headline: copy-channel recall, cell by cell

| mode | span | depth | n | baseline | loss arm | delta |
|---|---|---|---|---|---|---|
| transplant | 10 Mb | 4 | 60 | 0.03 (2/60) | **0.23 (14/60)** | +0.20 |
| transplant | 10 Mb | 2.5, 1.5, 1, 0.6, 0.25 | 60 each | 0.00 | 0.00 | 0.00 |
| transplant | 3 Mb | every depth | 60 each | 0.00 | 0.00 | 0.00 |
| intensity-only | 10 Mb | 4 | 60 | 0.00 (0/60) | **0.23 (14/60)** | +0.23 |
| intensity-only | 10 Mb | 2.5, 1.5, 1, 0.6, 0.25 | 60 each | 0.00 | 0.00 | 0.00 |
| intensity-only | 3 Mb | every depth | 60 each | 0.00 | 0.00 | 0.00 |

Two cells of 24 moved. Both are at depth 4 and 10 Mb. Everything else is still 0.00.

The allele channel is unchanged to two decimals, 0.71 and 0.35 at 10 and 3 Mb in the transplant
mode and 0.00 in the intensity-only mode in both runs, which is what it should be: the arm changes
copy-number nomination and reads no parent.

### The split: where each construction died

| run | mode | n | nomination | gate | downstream | called |
|---|---|---|---|---|---|---|
| baseline | transplant | 720 | **702** | 16 | 0 | 2 |
| baseline | intensity-only | 720 | **720** | 0 | 0 | 0 |
| loss arm | transplant | 720 | 468 | **238** | 0 | 14 |
| loss arm | intensity-only | 720 | 475 | **231** | 0 | 14 |

**The split moved from nomination to the gate, which is what was predicted.** Nomination failures
fell from 702 to 468 and from 720 to 475; gate failures rose from 16 to 238 and from 0 to 231.
Downstream stays 0 in all four rows, so nothing is being nominated, passed and then dropped. The
intensity-only row is the clean case: on the baseline the no-call channel nominated 0 of 720 and so
never put a candidate in front of the gate at all, and on the loss arm 245 of 720 are nominated and
231 of them are refused by the gate.

### Which channel raised the window

At 10 Mb, loss-arm counts of 60 per cell:

| depth | neither | no-call only | low only | both | low cleared the gate |
|---|---|---|---|---|---|
| 4 | 13 | 0 | **44** | 3 | 14 |
| 2.5 | 14 | 0 | 43 | 3 | 0 |
| 1.5 | 21 | 0 | 36 | 3 | 0 |
| 1 | 38 | 1 | 19 | 2 | 0 |
| 0.6 | 54 | 3 | 3 | 0 | 0 |
| 0.25 | 56 | 3 | 1 | 0 | 0 |

**`scanCopyLoss` nominates where the no-call channel cannot.** The no-call channel raised a window
in at most 3 of 60 in any cell; the intensity lower tail raised 44 of 60 at depth 4 and still 19 of
60 at depth 1, which is the loss the donor actually carries. The answer to the narrow question is
yes, and then the gate refuses them.

### Why: the low channel's own numbers

Medians over the 60 constructions in each cell. `score` is the nomination statistic against
`SEGMENT_LRT` of 250; `delta` is the gate statistic, the nominated window's median `log2R` against
the genome median, against a bound of -1.0; `builtShift` is what was actually built into the
stretch.

| span | depth | cut | null | score vs 250 | delta vs -1.0 | builtShift |
|---|---|---|---|---|---|---|
| 10 Mb | 4 | -0.310 | 0.292 | **780.6** | -0.868 | -1.103 |
| 10 Mb | 2.5 | -0.310 | 0.292 | 665.8 | -0.558 | -0.690 |
| 10 Mb | 1.5 | -0.309 | 0.293 | 483.4 | -0.361 | -0.414 |
| 10 Mb | 1 | -0.308 | 0.293 | 469.6 | **-0.237** | **-0.276** |
| 10 Mb | 0.6 | -0.307 | 0.293 | 660.9 | -0.168 | -0.165 |
| 10 Mb | 0.25 | -0.305 | 0.294 | 575.8 | -0.152 | -0.069 |
| 3 Mb | 4 | -0.308 | 0.292 | 566.9 | **-0.361** | **-1.320** |
| 3 Mb | 2.5 | -0.308 | 0.292 | 560.2 | -0.290 | -0.825 |
| 3 Mb | 1.5 | -0.308 | 0.292 | 570.9 | -0.257 | -0.495 |
| 3 Mb | 1 | -0.307 | 0.293 | 869.3 | -0.205 | -0.330 |
| 3 Mb | 0.6 | -0.306 | 0.293 | 716.5 | -0.196 | -0.198 |
| 3 Mb | 0.25 | -0.306 | 0.293 | 863.5 | -0.188 | -0.082 |

Three things in this table, and the third is new.

1. **Nomination is no longer the constraint anywhere.** The score is 470 to 870 against a threshold
   of 250, at every span and depth, including the shallowest. Compare section A's no-call channel
   at 0.34 and 2.38. The intensity lower tail carries roughly three orders of magnitude more
   information about a copy change than the no-call indicator does, which is what the gain arm's
   docstring already said per marker and what this measures end to end.

2. **The gate is the constraint, and at the real depth it is not close.** At depth 1, the loss the
   donor carries, the gate statistic reads -0.237 against a bound of -1.0. Section B's direct
   measurement of 108 published monosomies agrees: nothing in the material reaches -1.0 and the
   deepest single observation is -0.858. Only depth 4, where the shift is multiplied fourfold to
   -1.103, puts any construction near the bound, and even there the median at -0.868 still fails
   and only the deeper tail, 14 of 60, clears it.

3. **At 3 Mb the gate never sees the event's own depth.** `MIN_SEGMENT_MARKERS` is 2,400 and
   `scanChromosome`'s narrowest window is exactly that, roughly 8 Mb on this array, so a 3 Mb
   stretch is measured inside a window nearly three times its length. A built shift of **-1.320**
   presents to the gate as **-0.361**. The same dilution that stops the no-call channel nominating
   a 3 Mb loss (section A) also stops the gate from ever seeing one at its true depth, and it is
   why no 3 Mb cell moved at any depth even though depth 4 built a shift deeper than a real
   monosomy. This is a third constraint, separate from nomination and from the gate's level, and
   neither arm addresses it.

### False calls and off-stretch calls

| run | mode | controls | copy-channel false calls | low nominated | low cleared gate | off-stretch copy |
|---|---|---|---|---|---|---|
| baseline | transplant | 56 | 0 | 0 | 0 | 0 |
| baseline | intensity-only | 56 | 0 | 0 | 0 | 0 |
| loss arm | transplant | 56 | **0** | 5 | 0 | 0 |
| loss arm | intensity-only | 56 | **0** | 5 | 0 | 0 |

The arm adds no false call on these controls. It does nominate 5 of 56 control constructions, where
the baseline nominated none, and the gate refuses all 5. On this suite the gate is doing real work
as a specificity filter, which is the thing to keep in view before lowering it: the release's own
truth-set grading found the arm cost one new false call in 1,179 stated-normal chromosomes, and 56
controls here cannot resolve a rate that small. Off-stretch calls are unchanged.

### Copy-channel edge error

Where the loss arm printed a copy-loss segment, 28 edges over the 14 detections in each mode, all
of them on one chromosome:

| chrom | edges | start edge median | end edge median | max |
|---|---|---|---|---|
| 9 | 28 | 1,453 kb | 288 kb | 1,453 kb |

The copy channel found nothing on chr5, so this run still cannot separate the two explanations for
chr5's fixed 4,800 kb allele-channel start offset recorded in section C. That check remains open.

### What this says

**The arm is a real fix to a real defect, and it cannot show up as recall until the gate moves.**
The three constraints are in series, and the order matters:

1. The no-call channel cannot nominate a segmental loss on this platform: a score of 0.34 at 10 Mb
   and 2.38 at 3 Mb against a threshold of 250.
2. The intensity lower tail can, and does, at 470 to 870 against the same threshold, at every depth
   in the grid.
3. The gate at -1.0 then refuses it, because the material tops out at -0.858 and reads -0.237 at
   the depth a real donor carries. Below 8 Mb the gate does not even see the event's own depth.

The only cells that moved are at depth 4, where the built stretch reads -1.103, deeper than any
published monosomy measured in section B. **The recall the arm gained in this suite exists only on
constructions deeper than anything real.** That is not a criticism of the arm; it is the measurement
saying the remaining limit is not nomination.

This is consistent with the release's own grading on the truth set, which recovered no additional
segmental losses, 15 of 40 before and after, while breakpoints improved. Nomination and refinement
now work, and the gate is still what decides whether anything is reported. Nothing in this grid
contradicts that grading, and this grid explains it.
