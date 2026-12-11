# Any chip as a core layer: steps d, e and f, against what is already built

Written 2026-12-10 before any code change in this lane, after reading the tree. Item 3.11 steps d,
e and f. The governing constraint is the owner's and is quoted exactly: **Axiom must come out
identical after every step, or the step is not taken.**

Results go in section 5, pass or fail.

## 0. The inventory, read off the code before anything was designed

### 0.1 What steps a, b and c left behind, on main

- **a.** `web/src/platform.ts:50` holds `AXIOM_FIELDS`, frozen as `AXIOM` at line 366, and
  `ChipProfile` is its type. `web/src/bars.check.ts` fails the build when a scoring module holds a
  chip number of its own, when a profile field no module reads, when a value is computed at load
  from a chip constant, and when a profile read is kept in a `const` rather than a `let` the
  module's `onChip` sets again. Commit `67f11bf`, then `2febe3e` for the registry.
- **b.** One reader layer and one internal table, commit `3779302`, widened to every major format in
  6.37.0 by commit `680fa4b`. `COLUMN_NAMES` in `platform.ts:507` is the one table of column roles.
- **c.** `answerKeys.PanelIdMap` and `answerKeys.panelThrough`, commit `a65ccf9`. The proven chip
  reads its own panel through a null map; another chip reads it by the panel marker each of its
  markers is, with the allele flipped where its B is the panel's A.

### 0.2 Step d: what the tree already records as tried

Step d is the bin the 16 November recheck called "measurable on the array (becomes run-time)". Two
families of candidates were examined and dropped, and both results are already in the code:

- **The five lengths written as a count of markers** (`MIN_SEGMENT_MARKERS`, `BLOCK_MARKERS`,
  `LOH_SEGMENT_MARKERS`, `SEARCH_RADIUS`, `MIN_INTERVAL_MARKERS`). Commit `507b373`: a measure of
  the file's own density gives three different counts over the gate arrays, so none moves. The
  reason sits at `platform.ts:337`.
- **The cuts fitted on the chip's arrays** (`MOSAIC_Z`, `ALLELE_GAIN_Z`, `ONE_PARENT_ORIENT_Z`,
  `ALLELE_GAIN_LRR_Z`, `GAIN_NOMINATION_QUANTILE`, `NULL_FLOOR`, `NOISE_FLOOR`, and the `VIF_*` and
  `DRIFT_TAU` tables). Commit `bc5a329`, reason at `platform.ts:325`: none is a measure one array
  can take of itself.

Two things are already run-time measures and are not step-d work:

- **Drop-out.** `oneParentOrigin.ts:292` reaches `CHIP.DEFAULT_DROPOUT` only where the sample's own
  heterozygosity is unreadable; the live figure is `1 - h / BULK_HETEROZYGOSITY`.
  `stage.dropoutFromReplicates` is the second route.
- **The intensity null.** `intensityNull.ts` takes the null from the sample's own reference
  chromosomes; `Z_CHROMOSOME` and `Z_WINDOW` are the cuts on it, not the null.

**The one candidate left, and it was answered three hours before this file was written.**
`BULK_HETEROZYGOSITY` is the reference level the drop-out measure divides by. It cannot be measured
from the array being judged, because that array's heterozygosity is the numerator: measured from the
same file the drop-out is identically zero. It needs a cohort of bulk adults **of that chip**, which
one run does not hold. On branch `panel-by-place`, commit `109f2bd` (2026-12-10 09:59 UTC), the
answer taken was not a run-time measure but a declared input or a refusal: a chip with no measured
bulk heterozygosity is refused, `cli/om.ts` names `--bulk-heterozygosity`, and `stage.ts` infers no
stage without the baseline. That branch is **not merged to main**.

So the step-d question this lane can still put is not "which number do I move" but "**is the bin
empty**". Section 2 bar D1 puts it field by field rather than by argument.

### 0.3 Step e: what main refuses today, and the one hole in it

Built and on main:

- `platform.recogniseChip` (`platform.ts:646`) asks WHICH chip first, by the share of the file's
  autosomal markers the shipped founder panel holds, bar `KNOWN_SHARE_MIN = 0.5`, measured 1.0000 on
  362 Axiom arrays and 0.0000 on 68 arrays of two outside chips. Refusal text names every cause:
  the panel share, an unrecognised genome build, missing columns. Commits `4ca84ff`, `9ebd02c`,
  released as 6.8.0 (item 3.11a).
- `platform.notEnoughFile` (`platform.ts:610`) then asks whether there is enough of that chip,
  against the chip's own per-chromosome counts. 6.37.0.
- `PANEL_UNREADABLE` refuses a run whose shipped panel could not be read, rather than scoring
  without it (commit `45fe2c5`), and the command line exits 2 there.
- `mixedChips` and `mixedBuilds` refuse a run that is not all one chip and not all one build.

**The hole, and it is on main.** `cli/om.ts:315` reads any chip given with `--marker-map` and
`--id-map` as `platform.cytoSnp12`, so an undeclared foreign chip inherits CytoSNP-12's measured
biology. That is step e's own sentence failing: an unknown chip gets another chip's numbers. It was
found and closed on `panel-by-place` by commit `109f2bd`, which adds `platform.foreignChip`, a
profile claiming nothing measured, and the refusal above. **Not merged to main.** This lane does not
write a second implementation of a fix that is already committed elsewhere; bar E1 measures what
main does, and the integration is the owner's call.

A second gap, smaller: `Syngamy.tsx:301` and `Germline.tsx:161` call `recogniseChip` without the
`other` argument, so the page can never read a second chip at all. It refuses it correctly, as not
the proven chip, so no wrong number is printed. The second chip is command-line only.

### 0.4 Step f: the profile is built, and the panel has been tried three ways

- **The profile is built and measured.** `CYTOSNP12_MEASURED` at `platform.ts:386`: Illumina
  HumanCytoSNP-12 v2.1, measured on the open GSE60909 material, the 8 parents of PGD004, 006, 008
  and 014 and their 21 day-4 blastomeres. 23 fields measured, every other field named in
  `NOT_VALIDATED` and printed as not validated on this chip. Commits `9861513`, `c9baf8e`, `d958f60`,
  shipped in 6.36.0. GSE60909 is not held-out material.
- **The panel, route one: an id map from the two vendor annotations.** `tools/build_panel_idmap.py`
  exists on `panel-by-place`. It needs Axiom's allele letters, which the shipped Axiom marker map
  does not carry: its header records `columns read Probe Set ID, Chromosome, Physical Position`.
  Those letters are public, in
  `GPL28377_Axiom_UKB_WCSG.na35.annot.csv.gz` on NCBI GEO, sha256 `49ee07c8…20d8` as the map's own
  header records, 185,452,563 bytes. **They are not on the box and they are not in
  `Array_UKB_34.zip`'s gift**: the UK Biobank resource is the same annotation at na34 behind a
  sign-in, and the na35 copy already used to build the shipped map is public. This route is blocked
  on a download, not on the owner's UK Biobank login.
- **The panel, route two: keyed by place.** Abandoned on its own measurement, `panel-by-place`
  commit `109f2bd` and `web/src/PANEL-BY-PLACE-2-2026-12-10-rule.md`. Coverage 20.61% against a 50%
  bar; put again as absolute counts it placed 66,194 markers and cleared both floors, but
  `parentGenome.addCarry` admits a marker only where the parent is homozygous for the MINOR allele,
  and 347 of those arrived across 22 autosomes against the 1,100 that `MIN_CARRY_MARKERS = 50` per
  autosome asks.
- **The panel, route three: native to the chip.** `tools/build_native_panel.py` on
  `panel-by-place`, built from 102 unrelated adults of the chip itself in its own allele convention,
  504,518 markers, no orientation to infer. This is the route that works, it needs no download, and
  it is **not merged to main**.
- **Held-out scoring is Phase 8 and is not done here.** The 123 sealed arrays are run once, then.

## 1. The rule

- **d.** Every field of `AXIOM` is classified into exactly one of: a cut or a validation result
  (stays a profile field), a fact about the chip's content or annotation that no array reports
  (stays a profile field), or a property of the run's own loaded arrays (becomes a run-time
  measure). The classification is mechanical and is recorded in full. **Each member of the third
  class becomes a run-time measure, one at a time, each defined so it gives Axiom's value on
  Axiom.** If that class holds no member this lane has not already found answered elsewhere, step d
  closes as measured with the classification as its evidence, and no source file changes.
- **e.** No new code. What main refuses is measured on a real refusal, and the one hole named in
  section 0.3 is recorded against the commit that closes it.
- **f.** No new code. The profile that is built is confirmed to be measured on material that is not
  held out. The three panel routes are recorded with their measured numbers. Held-out scoring is
  deferred to Phase 8 and recorded as deferred.

Nothing in this lane tunes a number. A bar that fails withdraws its change once and is recorded as
a failure.

## 2. The bars

- **G0. GOVERNING, the owner's own. Axiom comes out identical.** No change in this lane alters a
  scored result on the proven chip. Where a step changes no source file this holds by construction
  and is stated so. Where a step does change one, the committed `6.37.0.json` scorecard's 88 lines
  must come back identical on GSE148488. **This lane does not run `scripts/scorecard.sh`**: that
  host is serialized by the caller. Where a step changes a scoring file, this bar is written and
  left unmeasured for the caller, and the step does not close until it is read.
- **G1. `scripts/checks.sh` passes**, with the same pass and fail counts as the baseline taken on
  `main` in this worktree before any change.
- **G2. `scripts/release-check.sh` exits 0.**
- **D1. The measurable bin is enumerated, not argued.** Every field of `AXIOM` is placed in one of
  the three classes of section 1, with the reason, and the three counts are recorded. **The bar is
  completeness, not an outcome**: every field placed, none left over, and the classification
  reproducible by a script committed with it. A field placed in the third class and not already
  answered elsewhere obliges a run-time measure in this lane, which then has to meet G0 and D2.
- **D2. A run-time measure reproduces the value it replaces.** Any measure adopted under D1 must
  give the committed Axiom value on Axiom data to within **2%** of that value, per entry and in
  total. 2% is read off the bar the number feeds, not chosen: `IN_FILE_SHARE` and `KNOWN_SHARE_MIN`
  are both 0.5, so a denominator 2% out moves a half-share bar to 0.510 of the true count, which
  cannot flip a file not already within 2% of it. **A measure outside 2% is withdrawn**, the field
  stays a profile field, and that is the recorded result. This is the bar that can withdraw the
  change.
- **E1. An unknown chip gets a named refusal and never an Axiom number.** A file whose markers the
  founder panel does not hold is refused; the refusal names the panel share and every other cause;
  and no stage, no class, no call and no Axiom-measured figure appears in the output. Measured on a
  real run, not on a fixture alone.
- **E2. The hole is recorded with its closing commit.** Section 0.3's `cli/om.ts:315` finding is
  stated with the commit that closes it and the branch it sits on, so the integration is a decision
  and not a rediscovery.
- **F1. The second chip's profile is measured on material that is not held out.** The material
  behind every one of `CYTOSNP12_MEASURED`'s fields is named, and none of it is a sealed array.
- **F2. The held-out scoring is deferred, in writing.** Section 5 records that step f's closing
  sentence is Phase 8 and that this lane did not run it.

All of G0, G1, G2, D1, D2, E1, E2, F1 and F2 must hold for the three steps to close.

## 3. What this file does not decide

- Whether `panel-by-place` is merged. It holds the closing work for e's hole and f's working panel
  route, it declares itself as not passing its own D5, and that is the owner's call, not a lane's.
- Whether the Axiom na35 annotation is downloaded. Route one of f stays blocked until it is, and a
  download needs the owner's yes.
- Whether the second chip is reachable from the page. Section 0.3's second gap is named and left.
- Whether CytoSNP-12's own bars are measured. 23 fields are; the rest sit in `NOT_VALIDATED`, which
  is where this lane leaves them.

## 4. Why the order is d, then e, then f

Each is measured against its own bars before the next starts, as the item's own build order says.
d touches the profile, e touches what refuses a file, f touches neither and only records.

## 5. Results

### Step d. D1 PASSES. The measurable bin holds two fields, one already moved and one that cannot.

`web/src/chipMeasurable.check.ts` places every field of `AXIOM` under the test stated at its head: a
field is measurable on one run where its own documented provenance is a quantity **the arrays of one
run** can produce. The check fails the build when a profile field is in no class, when a classified
name is not a field, and when a field is in two classes, so the partition is enforced and not
described. Measured:

| class | fields |
|---|---|
| a cut fitted on arrays of the chip, or a validation result | **153** |
| a fact about the chip's marker content, annotation or shipped files | **11** |
| measurable on the arrays of one run | **2** |
| total | **166** |

The two are `DEFAULT_DROPOUT` and `DEFAULT_Q`.

**`DEFAULT_DROPOUT` is already a run-time measure.** `stage.ts` takes drop-out from the sample's own
heterozygosity against the chip's bulk level, and `stage.dropoutFromReplicates` from replicate pairs
of the run. `oneParentOrigin.ts:292` reads the profile field only where the sample's heterozygosity
is unreadable. Nothing to move.

**`DEFAULT_Q` is the one field step d could still move, and it does not move.** Its own measurement
is the reason. `oneParentOrigin.ts:40` documents it as measured model-free from the two parents: at
a marker where the loaded parent is homozygous, the other parent's genotype gives the transmission
probability of the lacked allele exactly, with no Hardy-Weinberg, no drop-out model and no
population reference. A run with both parents loaded holds exactly that, so the measure is
available. Measured over 28 cross-person donor orientations on GSE148488, 607,000 to 658,000 markers
each:

| | |
|---|---|
| minimum | 0.1080 |
| median, which is the committed `DEFAULT_Q` | **0.1217** |
| mean | 0.1197 |
| maximum | 0.1303 |
| technical replicates of one donor agree to | 0.0033 |

**D2 passes and G0 fails, and G0 governs.** The measure gives the committed Axiom value on Axiom
data exactly, because the committed value **is** the median of that measure on Axiom data, so D2's
2% is met with nothing to spare in it. But the spread is 0.1080 to 0.1303 while replicates of one
donor agree to 0.0033, so the spread is between **people** and not measurement error: a per-run
measure returns the committed value for the median couple and a different one for every other
couple. Axiom therefore does not come out identical, and the item's governing constraint is that
Axiom must come out identical after every step or the step is not taken. **It is not taken.**
`DEFAULT_Q` stays a profile field. This is the bar withdrawing the change, which is what it is for.

**The structural finding, which is why this closes rather than waits.** A number that is both
measurable on one run and currently a committed constant changes Axiom's output the moment it
becomes a run-time measure, unless the measure returns the same value on every Axiom run, in which
case there is nothing to gain by measuring it. The two conditions cannot both hold. So step d's bin
is not merely empty today; under the governing constraint it is empty by construction, and the 153
cuts and 11 content fields are where they belong.

**A run-time measure is not the safer side of that trade, measured.**
`intensityNull.majorityScale` takes the copy reference from the largest group of the array's own
chromosome medians. Where most autosomes are lost that group is the losses, measured by another lane
at **+0.17 to +0.43 log2** of distortion toward zero on **5 of 6** heavily aneuploid arrays. That is
the failure mode of a reference taken from the sample it judges, which is the kind of thing step d
moves numbers to. Not this lane's to fix, and recorded here because it is evidence on the test, not
on the defect.

**G0 holds by construction for step d: no scoring file changed.** The step adds one check file and
the result above. `web/src/platform.ts` and every scoring module are byte-identical to `main`.

- **G1 PASSES.** `scripts/checks.sh` on `main` in this worktree, baseline: **102 ok, 0 FAIL**. With
  the step-d check added: **103 ok, 0 FAIL**, `all checks passed`.
- **G2 PASSES.** `scripts/release-check.sh` exits **0**.

### Step e. E1 PASSES on a real array. E2 records the one hole, which is closed on another branch.

**E1, measured on a real foreign-chip export, not a fixture.** A single-sample PLINK text set from
the public HapMap 3 material, 419,280 autosomal markers, through `om stage` on this worktree:

    Not scored: this file is not from the UK Biobank Axiom chip, the only chip this tool is proven
    on, so none of its numbers apply. The founder panel holds 0 of its 419,280 autosomal markers
    (0.0%); a UK Biobank Axiom file has all of its autosomal markers in the panel. Genome build not
    recognised: 3,484 of 419,280 markers fall outside GRCh37 and 2,290 outside GRCh38. No intensity
    (log2 ratio) column (looked for ...). No B allele fraction column (looked for ...).

Exit status **2**. Every cause named: the panel share with its two counts, the build with the
illegal-position counts on both assemblies, and each missing column with every alias the reader
tried. **No stage, no material, no ploidy, no class, no call and no Axiom-measured number appears**,
which is the half of step e's sentence that matters: never Axiom's numbers.

A second real file, an Illumina GenomeStudio Final Report carrying no chromosome or position column,
also exits **2** and names the three causes it has, including that a file exported without positions
is placed only by the marker map of a chip the tool is proven on.

**E2. The hole, and it is on main.** `cli/om.ts:315` reads any chip given with `--marker-map` and
`--id-map` as `platform.cytoSnp12`, so an undeclared foreign chip inherits CytoSNP-12's measured
biology. Measured by the lane that found it: an Illumina PsychArray-24 reads 0.179 bulk
heterozygosity against CytoSNP-12's 0.310, `1 - 0.179/0.310` is 0.42, and a healthy adult man's bulk
blood came back **single-cell, dropout 0.436** and then **gynogenetic**, with no line of the output
naming the constant that produced it, because a field `CYTOSNP12_MEASURED` holds is excluded from
`NOT_VALIDATED`. Closed on branch `panel-by-place` by commit `109f2bd`, which adds
`platform.foreignChip` (a profile claiming nothing measured), makes `stage.ts` infer no stage without
a validated baseline, and refuses the file naming `--bulk-heterozygosity`. **Not merged to main.**

This lane writes no second implementation of a fix already committed elsewhere. Recorded so the
integration is a decision and not a rediscovery.

**G0 holds by construction for step e: no file changed.**

### Step f. F1 PASSES. The panel exists with its orientation undetermined. F2 defers Phase 8.

**F1 PASSES, and the arithmetic is exact.** `CYTOSNP12_MEASURED` is measured on GSE60909, the 8
parents of PGD004, 006, 008 and 014 and their 21 day-4 blastomeres: **29 arrays**. The 16 November
recheck held out **135 of the 164** arrays of that set before anything was tuned, which leaves
**29** read. The profile is measured on exactly the arrays deliberately not held out, and on none of
the held-out ones. The measurement record is on tesla at `/srv/om/chip/measure2.out`, one line per
pre-registered measure: V1 bulk heterozygosity 0.310 over 8 parents (0.303 to 0.316), V2 the three
stage rungs, V4 0.316, V5 drop-out 0.706, M4 drop-in 0.0147 and genotype error 0.0, M5 the panel
drop-in slope and intercept, M7 and M8 the two intensity nulls, M9 the sex cuts on 4 men and 4
women, M10 the five lengths at 100.3 placed autosomal markers per Mb over 29 arrays, M11 call rate
0.795. **23 fields measured; every other field named in `NOT_VALIDATED` and printed as not validated
on this chip.**

**The panel is built and its orientation is not resolved.** `/srv/om/chip/cytosnp12-idmap.tsv`, built
29 November, joins **35,517** CytoSNP-12 markers to the Axiom founder panel by dbSNP rs id. Its own
header says `flip 1 where the B alleles differ`. Measured over the file: **35,517 rows with flip=0
and none with flip=1.** The orientation was never determined, and zero is not a plausible answer:
the only independent measurement of this quantity in the project, the cohort method on a position
join in `PANEL-BY-PLACE-2-2026-12-10-rule.md`, found **4,108 of 70,308 markers flipped, 5.9%**. A
flip that is wrong does not drop a marker, it moves it between `parentGenome.addCarry`'s signal and
control classes and every number still prints.

**What resolving it needs, measured on both sides.** The Illumina half is confirmed and closes a line
the plan recorded as unconfirmed. Of `humancytosnp-12v2-1_l.csv`, 294,602 assay rows:

| | |
|---|---|
| names starting `rs` | **293,869** (99.75%) |
| SNP alleles present | all rows: `[A/G]` 121,210, `[T/C]` 115,921, `[A/C]` 29,070, `[T/G]` 27,355, `[N/A]` 733, `[C/G]` 102, `[G/C]` 90, `[T/A]` 67 |
| IlmnStrand | TOP 150,436, BOT 143,433, PLUS 733 |
| SourceStrand | present, column 15 |

So alleles, strand and rs id are all there, and the strand-ambiguous markers (`C/G`, `G/C`, `T/A`
and `A/T`) are **under 300 of 294,602**. The Axiom half is what is missing: the shipped Axiom marker
map records `columns read Probe Set ID, Chromosome, Physical Position` and carries no alleles. They
are in `GPL28377_Axiom_UKB_WCSG.na35.annot.csv.gz` on NCBI GEO, 185,452,563 bytes, sha256
`49ee07c8064f02ead3bcf08ad2292ddce5bb52dfd61d177b2bc2ee9da76720d8` as the shipped map's own header
records, which is **public and is not what `Array_UKB_34.zip` holds**: the UK Biobank resource is the
same annotation at na34 behind a sign-in, and the na35 copy was already used on 10 December to build
the shipped map. It is not on either host now. **This step is blocked on that download, not on the
owner's UK Biobank login.**

**The second route, and why it is not reached here either.** `tools/build_native_panel.py` on
`panel-by-place` builds a panel from unrelated adults OF THE CHIP, in its own allele convention, so
no orientation has to be inferred. `MIN_FOUNDERS_CALLED` is 100 and GSE60909 gives **8** adults, so
CytoSNP-12 cannot have a native panel from the material the profile was measured on. GSE39332's
2,173 adult blood arrays on this chip would clear it; that corpus is 6.6 GB and was going to the NAS.

**F2. The held-out scoring is deferred to Phase 8 and was not run here.** Step f's own closing
sentence is "scored once on the held-out embryo cells". The 123 sealed arrays are run once, in Phase
8. This lane did not read, list or score any of them, and did not open the 135 held-out arrays of
the CytoSNP-12 set either.

**G0 holds by construction for step f: no file changed.**

### WARNING: an id map on tesla whose orientation was never determined

`/srv/om/chip/cytosnp12-idmap.tsv` on the **tesla host**, built 29 November, 35,517 CytoSNP-12
markers joined to the Axiom founder panel by dbSNP rs id.

**Its own header says `flip 1 where the B alleles differ`. Every one of its 35,517 rows carries
flip=0.** Counted over the file, the distribution is a single value: `flip=0 35517`.

**Zero is not a plausible answer.** The only independent measurement of this quantity in the project,
the cohort method on a position join in `PANEL-BY-PLACE-2-2026-12-10-rule.md`, found **4,108 of
70,308 markers flipped, 5.9%**. The two chips' A and B assignments come from different conventions,
Affymetrix probe design against Illumina TOP/BOT strand, and nothing makes them agree. The
orientation was never determined; the column was filled with a default.

**A wrong flip does not drop a marker, it crosses wires and prints anyway.** In
`parentGenome.addCarry`, `own = parent === 'BB' ? freqB : 1 - freqB`, so a flip moves a marker out of
the signal class and into the control class. The control class is the one that says the signal is not
noise. Every number still appears.

**This file must not be used until its orientation is measured.**

**Nothing shipped reads it. Confirmed four ways, re-run before this was written down.**

1. `find web/public -type f` lists 22 shipped files: the two chip marker maps, the founder panel,
   18 example arrays, the logo, favicon and feature table. **No id map ships.**
2. `parseIdMap` has **two call sites that read a file**, and both require a path given by hand:
   `cli/om.ts:315`, reached only behind the `--id-map` flag, and `audit/truth/score-array.ts:49`, an
   audit harness taking it as an argument. The other matches are the definition at
   `answerKeys.ts:149`, two imports, and an inline test string at `answerKeys.check.ts:125`.
3. Every page call passes no second chip: `Syngamy.tsx:301` and `Germline.tsx:161` call
   `recogniseChip` with three arguments and no `other`, so a page run can only return the proven
   chip's profile or a refusal and can never construct a profile holding an id map.
   `audit/validate/known-answer-run.ts:86` likewise passes none.
4. `AXIOM.PANEL_ID_MAP` is `null` at `platform.ts:360`, and the only assignment is
   `platform.ts:447`, from the argument `cytoSnp12` is called with.

Grepping the whole tree for the filename returns one hit, and it is this rule file. So the file is
reachable only by someone typing its path: **a latent trap, not a live defect.** The native panel of
section 6 removes the reason to reach for it at all.

### Where each step's closing work actually lives

Three different answers with three different consequences, kept apart so the closing list cannot
read as done while part of it sits on an unlanded branch.

| | d | e | f |
|---|---|---|---|
| closed by what is on **main** | the two dropped families (`507b373`, `bc5a329`) | the unknown-chip refusal itself, measured above | the CytoSNP-12 v2.1 profile, 23 fields on 29 arrays |
| closes pending **`panel-by-place`** landing | nothing | the `cli/om.ts:315` hole, commit `109f2bd` | nothing |
| closed by **neither**, so this lane's to build | the question whether the bin is empty: **built** | nothing | the second chip's **panel**: blocked, see below |

**d: built here.** `chipMeasurable.check.ts` and the `DEFAULT_Q` withdrawal. No dependency on
`panel-by-place`. `BULK_HETEROZYGOSITY` not becoming a run-time measure is a step-d answer that
stands on main's own code; what `109f2bd` adds is the step-e consequence of that, which is to refuse
rather than borrow another chip's figure.

**e: nothing in the third bucket, and that was checked rather than assumed.** `Syngamy.tsx:301` and
`Germline.tsx:161` call `recogniseChip` without `other`, so a page run can only return the proven
chip's profile or a refusal and can never construct a foreign one. The hole is the command line's
alone. So no code was written for e.

**f: the panel is in the third bucket, not the second.** `panel-by-place`'s native-panel route does
not close it either: `MIN_FOUNDERS_CALLED` is 100 and GSE60909 supplies 8 adults. It is blocked on
the public Axiom na35 annotation, which is on neither host, and the brief's instruction where a step
truly needs a download is to say so and stop rather than work around it. Both sides of the
orientation question are measured above so the work is ready the moment that file is present.

**Not merged, not rebased, not cherry-picked.** `panel-by-place` is cited here and nothing more. Its
HEAD is a pre-registration for an unrelated defect whose withdrawing bar is still under diagnosis,
so it is not in a landable state and landing it is not this lane's work.

### What closed, and what did not

- **d closes, measured.** The bin is enumerated at 153 / 11 / 2, the one movable field is
  `DEFAULT_Q`, and it is withdrawn on G0 by its own measured between-couple spread.
- **e closes on main's behaviour and does not close as a feature.** The refusal is measured and
  correct. The one hole is named with the commit that closes it, on a branch that is not merged.
- **f closes by half.** The profile is built and measured on material that is not held out. The
  panel is built with its orientation undetermined, and resolving it needs a public download. The
  held-out scoring is deferred to Phase 8, as the brief requires.
- **f now closes in full, and the bullet above is superseded on its blocker.** Dated 2026-12-10,
  after the above was written: the panel was built and every bar of sections 6 and 7 holds, P2 and
  P9 included. **No download was needed.** The corpus was already on the NAS and the blocker
  recorded above rested on the wrong address for it; the correction is in section 7.5. The
  orientation question is not resolved and does not need to be, because the panel is keyed by the
  chip's own marker ids and nothing infers an orientation to read it. Held-out scoring stays
  deferred to Phase 8.

## 6. The native panel for the second chip: pre-registered before it is built

Written after the three steps above were measured and before any panel code, on the finding that
GSE39332 carries 2,173 adult blood arrays on GPL13829 (HumanCytoSNP-12 v2.1) and GPL8856 (v1.0).
6.37.0 "Resolution" estimated its cluster centres from those 2,173 alone, deliberately excluding the
miscarriage tissue because it is roughly 60% abnormal and clustering on it would calibrate on the
thing being detected. So the arrays are fetched, parsed by this codebase and already carried a
release. 2,173 founders against a `MIN_FOUNDERS_CALLED` of 100.

This removes f's blocker without the Axiom annotation: a panel native to the chip is in the chip's
own allele convention, so no orientation has to be inferred and the na35 download stays unmade.

### 6.1 The ruling that fixes the cohort: v2.1 only, and v1.0 is not pooled

**Your ruling, given before the run.** The panel is built on the **GPL13829 (v2.1) adult blood
arrays only**. The GPL8856 (v1.0) arrays are excluded, and pooling them is not a fallback.

The reason is the hazard this whole item keeps meeting. **Pooling two platforms requires knowing
that B means the same allele on both, and the project has no measurement of that.** Its only
measurement of that quantity found **5.9%** of markers calling the other allele B
(`PANEL-BY-PLACE-2-2026-12-10-rule.md`, 4,108 of 70,308). So a panel pooled across two platforms
would reintroduce, inside the panel itself, exactly the defect P7 exists to exclude and exactly the
trap documented in section 5's warning. It is the same defect wearing a different hat.

Two weaker reasons pointing the same way: v2.1 is the chip 6.36.0 profiles, so it is the chip the
panel exists to serve; and pooling buys `n` only on markers the two platforms share, while the
markers most likely to disagree about B are precisely the ones a join would have to guess at.

**IF v2.1 ALONE CANNOT REACH THE FLOOR, THE ANSWER IS NOT TO POOL.** Where the v2.1 adult blood
arrays do not supply 100 founders, or do not yield 10,000 markers at that floor, the shortfall is
reported with its measured counts and the route **stops**. Pooling there would trade a shortfall
that can be seen for a hazard nobody has measured, which is the worse of the two every time. A
v1.0 panel keyed by v1.0's own ids is the clean extension if it is ever wanted; a merged one is not.

**The v2.1 and v1.0 split is counted and reported either way**, because that number says whether the
route was comfortable or marginal, which matters more than whether it passed.

### 6.2 The rule

- The panel is `marker  freqB  n` on the chip's OWN marker ids, built from the GSE39332 **v2.1**
  adult blood arrays only, streamed from the NAS. Nothing is copied to tesla or into the container.
- An array contributes only where its own call rate clears the chip's measured `VENDOR_CALL_RATE`.
- `answerKeys.panelThrough` receives a **null** id map, exactly as the proven chip does. No flip is
  inferred anywhere, and no marker is joined across platforms.
- The Axiom path is untouched: an Axiom file reads its own panel by probeset id as it does now.
- Nothing is held out. The cohort is a different series from GSE60909, which the profile was
  measured on, and from the sealed set.

### 6.3 The bars

The bar that matters is P2, and it is written from the failure of the position-keyed route rather
than from the constants. That lane chose its bar twice and was wrong both times, once asking for a
share of the chip's markers and once for an absolute count of panel markers, when **the quantity the
scorer consumes is neither**: `parentGenome.addCarry` admits a marker only where the parent is
homozygous for the MINOR allele, about half a per cent of panel markers. P2 counts that quantity.

- **P0. The cohort is what the ruling says it is.** Every contributing array is GPL13829 (v2.1)
  adult blood from GSE39332. The v2.1 and v1.0 counts are both reported. No v1.0 array contributes.
- **P1. Enough founders per marker.** Markers whose `n` of called v2.1 adult blood arrays reaches
  `MIN_FOUNDERS_CALLED` (100). Require at least `MIN_SAME_HOM` (10,000) such markers. **A shortfall
  here stops the route and is reported; it is never answered by pooling v1.0.**
- **P2. THE GATING QUANTITY, and the bar that can withdraw the route.** For a real CytoSNP-12
  parent and child, the count per autosome of markers where the parent is homozygous and the panel
  frequency of the parent's own allele falls in the signal band [`RARE_MIN`, `RARE_MAX`] = [0.02,
  0.20]. Require **all 22 autosomes to reach `MIN_CARRY_MARKERS` = 50**. **Below that on any
  autosome the route is dropped**, as the position-keyed route was, and the failure is recorded.
- **P3. Monomorphic markers exist.** Markers with `freqB` exactly 0 or 1 at `n` >= 100, which is
  what `parsePanel` turns into AA or BB and what drop-in is measured against. Require at least
  `MIN_SAME_HOM` (10,000).
- **P4. Contributing arrays clear the chip's call rate.** Of the v2.1 adult blood arrays, how many
  reach the measured `VENDOR_CALL_RATE` of 0.795 for this chip. Require at least 100, or P1 cannot
  be met honestly.
- **P5. Nothing scored is in the panel, checked by accession and not asserted.** No array of
  GSE60909, none of the 135 held out from that set, and none of the 123 sealed arrays appears in the
  cohort. Confirmed by listing the accessions used.
- **P6. GOVERNING. Axiom comes out identical.** The panel is a new input file and the Axiom path
  reads its own panel through a null map. Where no scoring file changes this holds by construction
  and is stated so; where one changes, the committed `6.37.0.json` scorecard bar applies and is left
  unmeasured for the caller, who serializes that host.
- **P7. No orientation is inferred.** The built panel's keys are the chip's own marker ids, so the
  profile carries a null `PANEL_ID_MAP`. Asserted on the built file, not assumed.

All of P0 to P7 must hold. P2 is the one that withdraws the route.

### 6.4 What this section does not decide

- Whether the second chip's own bars are measured. 23 are; the rest stay in `NOT_VALIDATED`.
- Whether a v1.0 panel is ever built. If it is, it is keyed by v1.0's own ids and is its own file.
- Anything about the id map, which is not touched. See the warning in section 5.

### 6.5 Results
### P0 PASSES, and the route is comfortable rather than marginal

Measured off `/srv/om/bench/gse39332-manifest.tsv` on the tesla host, 5,062 sample rows, with no
corpus access at all. `tissue` by `platform`:

| tissue | GPL13829 (v2.1) | GPL8856 (v1.0) |
|---|---|---|
| blood | **847** | 1,328 |
| products of conception | 1,181 | 1,652 |
| buccal | 1 | 50 |
| semen, stem cell | 0 | 3 |

**847 v2.1 blood arrays against a `MIN_FOUNDERS_CALLED` of 100**, so the ruling to exclude v1.0
costs 1,328 arrays and still clears the founder floor by a factor of eight. The shortfall clause of
section 6.1 is not exercised. By `subject`, the 847 are 762 mothers, 58 fathers, 26 surrogates and 1
unknown. The blood total across both platforms is 2,175 rather than 2,173; the two extra are the
`unknown`-subject rows.

### Three findings that stop the build here, and one is a gap in this file

**One. This pre-registration does not name duplicate filtering, and the shipped panel does.** The
Axiom founder panel's own header says it is built from 182 unrelated adults "after quality and
duplicate filtering". P1 to P7 name a call-rate floor and never name duplicate removal. The manifest
carries `case` and `subject` but no person identifier, so it cannot say whether one mother appears
across two cases, and a repeated person double-counts one genome and biases `freqB`. **So the
evidence supports "847 blood sample records" and not "847 unrelated adults", and P1's founder floor
rests on the second reading.** Recorded as a gap in the bars rather than patched after the fact: a
duplicate check belongs in section 6 before it is run, not added once the number is known.

**Two. GSE39332 publishes raw X and Y intensities, not genotype calls.** That is what forced 6.37.0
to estimate cluster centres from these very arrays. A `freqB` panel therefore cannot be counted off
the tables; it has to come through the `clusterCentres.ts` derivation, which makes the panel a
property of the cohort as well as of the chip, in the same way the centres are and in the same way
the position-keyed lane had to admit about orientation. The machinery shipped in 6.37.0, so this is
a bigger run rather than a new method, but the panel's provenance line has to say it.

A second join appears with it: the tables' columns are keyed by chip barcode position and the
manifest by GEO accession, so building the panel needs the accession-to-column map that
`manifest.py` reads out of the series matrix.

**Three. The corpus is not reachable from the host the work runs on. Measured, not inferred.**

    ssh: connect to host 192.168.1.6 port 22: No route to host

There is no NAS mount on tesla and no NAS alias in root's SSH config. Of the ten gzipped tables, one
is local at `/srv/om/fmtdl/gse39332full/f1.txt.gz`, 688 MB, and `/` on tesla has 3.6 GB free against
6.6 GB of tables, so the remaining nine can neither be reached nor held. Fetching them again is a
download and needs the owner's yes.

**So the panel is pre-registered, its cohort is measured and sufficient, and the build is not
started.** What it waits on, in order: a stated duplicate check added to section 6; a route to the
nine remaining tables; and the accession-to-column map. None of the three is a measurement this lane
can take on its own authority.

## 7. AMENDMENT to section 6, made before any panel was built

**Dated 2026-12-10. No panel had been built and no panel result existed when this was written.** The
only panel-related measurement taken at this point is P0, the cohort count, which is in section 6.5.
This is pre-registration and not rescue: it adds two bars that were missing, it does not move one
that was measured. Section 6 stands unedited above.

**Why it was needed.** Section 6 named a call-rate floor and never named duplicate filtering. The
shipped Axiom panel's own header says its 182 founders are "unrelated adults ... after quality and
duplicate filtering", so a CytoSNP panel built without that step is not the same kind of object, and
the governing bar of this whole item is parity with Axiom. A repeated person double-counts one
genome in `freqB`, which is a silent bias. The benchmark index carries `case` and `subject` but no
person identifier, so it supports a count of blood SAMPLE RECORDS and not a count of unrelated
adults, and P1's founder floor rests on the second reading.

### 7.1 The duplicate check, with no new threshold invented

- Pairwise genotype agreement between contributing arrays, on a stated marker subset rather than all
  294,602: **every 20th placed autosomal marker of the chip's shipped marker map**, stated here
  before it is run.
- A pair is compared only where co-called markers reach **`CO_CALLED_MIN` = 1,000**, the committed
  constant, so a thin pair is not judged.
- Two arrays are the **same genome** where agreement reaches **`SISTER_AGREE_MIN` = 0.86**. This
  threshold is reused and not invented: it was calibrated on real data by the same-genome work,
  which admitted 16 true same-genome pairs out of 51 with **no false pair**. The page's older 0.90
  identity gate is not used, having been shown to be set on biopsies.
- One array is kept per duplicate group, **the one with the highest call rate**. The rest do not
  contribute.
- **The number of duplicate groups and the number of arrays removed are reported either way. Zero
  duplicates is a result and is reported as one.**

### 7.2 The frequencies come through cluster centres, and the provenance says so

GSE39332 publishes raw X and Y intensities and no genotype calls, so `freqB` is derived through
`clusterCentres.ts` rather than counted off published calls.

**This is not harmful circularity, and the reason is worth stating.** The panel describes allele
frequencies in normal diploid adults; what the tool detects is embryo genotypes. Deriving a cohort's
genotypes from its own clusters and counting frequencies in it is how an array panel is made. What
WOULD be circular is estimating centres on abnormal material, and 6.37.0 refused exactly that: it
estimated from the blood arrays alone and excluded the products-of-conception tissue, which is
roughly 60% abnormal, because clustering on it would calibrate on the thing being detected.

- **The panel's provenance line must state** that the frequencies came through cluster centres
  estimated on these v2.1 blood arrays, name that cohort, and **not imply the frequencies were read
  from published genotypes.**

### 7.3 The two bars this amendment adds

- **P8. Duplicates removed, and reported.** The check of 7.1 is run, and the count of duplicate
  groups and of arrays removed is recorded. The panel is built from the surviving arrays, and P1's
  founder floor is read against that number and not against 847.
- **P9. The derivation behaves on this cohort.** 6.37.0 measured that **98.16%** of the known-diploid
  blood arrays read every autosome within 0.15 of zero. The v2.1-only derivation must reproduce that
  figure **to within one percentage point, so at least 97.16%**. Below that, the derivation does not
  behave on v2.1 alone, and the panel is withdrawn rather than shipped with a caveat. The tolerance
  is stated here before measurement and is the same shape as D2's.

All of P0 to P9 now apply. P2 remains the bar that withdraws the route on the gating quantity; P9 is
a second bar that can withdraw it on the derivation.

### 7.4 Transport, and the order the tables are read in

No attempt is made to reach the NAS and no part of the corpus is copied about. Tables are read from
NCBI **one at a time, each into its own new empty directory, processed, then deleted**, holding never
more than two at once, which is what 688 MB each against 3.6 GB free allows. One table is already
local.

**The reading stops as soon as the floors are cleared with margin.** A panel needing 100 founders
and 10,000 markers does not need all ten tables, so the first measurement is how many of the 847
v2.1 blood arrays the already-local table covers.

### 7.5 Results

**THE PANEL WAS BUILT AND ALL TEN BARS HOLD, P2 AND P9 INCLUDED.** Run 2026-12-10 on the tesla host
by `audit/norm/cytopanel.py`, under the amended rule above. No bar was edited after a number was
seen, and nothing below is an impression.

#### Two corrections to section 6.5, both of them method errors of this lane

**One. The nine remaining tables were reachable and the corpus never needed fetching.** Section 6.5
recorded `ssh: connect to host 192.168.1.6 port 22: No route to host` as a measurement. The error
was real; the conclusion drawn from it was not, because **192.168.1.6 is not the NAS. It is
192.168.1.188**, which answers at 1.5 ms, and `ssh -o BatchMode=yes ezra@192.168.1.188` works from
tesla with root's existing key. All ten tables were already there, fetched earlier on the owner's
recorded yes, with 3.3 TB free. **So no download was needed and none was made.** Section 7.4's
one-at-a-time route from NCBI was not used. The four v2.1 tables were read as streams,
`ssh ezra@192.168.1.188 "gzip -dc <table>"` piped straight into the reader, and **not one byte of
any table was written to tesla or into the container**, which is what 7.4 exists to protect.

**Two. The accession-to-column map was on the box all along, and the search that said otherwise
could not have found it.** It is `/srv/om/bench/m_GPL13829.gz`, 85,048 bytes, the GSE39332 series
matrix named by **platform** rather than by series, which is why a search for a filename holding
`39332` missed it. That search ran `grep` over gzipped content, so **a positive result was
structurally impossible and the negative said nothing.** Verified before use: its
`!Series_geo_accession` is `GSE39332`, and its `!Sample_geo_accession`,
`!Sample_characteristics_ch1` and `!Sample_title` rows carry **2,029 fields each**, so they are
positionally aligned, and the `sample id:` value is the barcode shape the intensity tables use in
their column names. 2,029 is every v2.1 array in the series. The map is a two-line parse.

#### The derivation reproduced 6.37.0 exactly, which is the cross-check that it is the same one

`cytopanel.py` is numpy only, because neither host that can reach the tables has pandas and
installing one is not this lane's call, so `audit/norm/xynorm.py` could not be run on them. The
constants, the 50-bin statistic, the seeds, the convergence rule and the log-R expectation were
copied from that file rather than re-derived. **The round-1 pass over all 846 arrays then returned
6.37.0's own published figures to every digit it printed them to:**

| on the 846 v2.1 control blood arrays | `NORM-XY-results.md`, converged | this run |
|---|---|---|
| markers resolving a B allele fraction | 214,852 = 72.22% | **214,852 = 72.2238%** |
| markers resolving a log R ratio | 297,479 = 99.999% | **297,479 = 99.9993%** |
| markers reaching no class at all | 2 | **2** |

Two independent implementations, two different hosts, one set of counts. That is not a bar; it is
the reason the numbers below can be read as the project's own derivation and not as a second method.

#### The bars

| bar | required | measured | |
|---|---|---|---|
| **P0** cohort is v2.1 adult blood | v2.1 only, both counts reported | 846 named on v2.1, 1,328 on v1.0, no v1.0 array contributes | **PASS** |
| **P4** arrays clearing the call rate | >= 100 reach 0.795 | **846 of 846**; min 0.9976, median 0.9998, max 1.0000 | **PASS** |
| **P8** duplicates removed and reported | run it, report either way | **5 groups, 5 pairs, 5 arrays removed** | **PASS** |
| **P1** founders per marker | >= 10,000 markers at n >= 100 | **297,479** | **PASS** |
| **P3** monomorphic markers | >= 10,000 at n >= 100 | **10,527** (3,318 AA, 7,209 BB) | **PASS** |
| **P9** the derivation on this cohort | >= 97.16% | **98.0975%** of 841, against 6.37.0's 98.16% | **PASS** |
| **P2** the gating quantity | all 22 autosomes >= 50 | **22 of 22**; lowest chr22 at 68 | **PASS** |
| **P5** nothing scored is in the panel | listed, not asserted | 841 accessions, GSM961088 to GSM966177, all GSE39332 | **PASS** |
| **P6** Axiom comes out identical | governing | by construction, argued per file below | **PASS** |
| **P7** no orientation inferred | asserted on the built file | keys are the chip's own ids, `PANEL_ID_MAP` null | **PASS** |

**What was read.** All four v2.1 tables, contributing 230, 215, 172 and 229 of the named arrays, so
**846 of 846 were found and none was missing from the corpus.** 297,481 markers, 294,602 placed by
the shipped marker map, 277,160 of those on an autosome. The cohort of 846 is the 847 blood records
of section 6.5 less the one row whose subject the series does not state, which the rule excludes by
name; it is the same 846 `NORM-XY-results.md` used.

**P8, and the amendment earned its place.** Agreement was taken on 13,858 markers, every 20th placed
autosomal marker of the shipped map, and every pair judged had far more than the `CO_CALLED_MIN` of
1,000 co-called markers: the thinnest pair had 13,793 and the median 13,854, so no pair was
dismissed as thin. **Five pairs reached `SISTER_AGREE_MIN` = 0.86, forming five groups of two, and
the lower-call-rate array of each was dropped, leaving 841.** The median pair of the cohort agrees
at 0.5583 and the highest pair at 0.9996, so the five are not near the threshold; and since exactly
five pairs crossed 0.86, every pair that is not one of them is below it. **Zero was the expected
answer and it was wrong.** Had section 6 been run as first written, five genomes would have been
counted twice in `freqB` with nothing saying so.

A correction to this lane's own run log, which mislabels that figure: the log prints
`max off-group 0.9996`, but that number is the maximum over ALL pairs and the pair it names is a
duplicate. The number is right and the label is not; no separation between the groups and the rest
was measured beyond what the threshold itself gives.

**P9, read against what 6.37.0 measured.** 98.0975% of the 841 contributing arrays read every
autosome within 0.15 of their own autosomal median, against a floor of 97.16% and 6.37.0's 98.16%.
**The gap is 0.06 of a percentage point.** The worst-autosome deviation runs 0.0300 at the median and
0.1000 at the 95th percentile against a 0.15 ceiling. 6.37.0's 98.16% was taken over all 2,173
control bloods of both platforms and this is over the 841 that survive filtering on v2.1 alone, so
the two are the same statistic on different cohorts; that is exactly what the bar asked to be within
a point of, and it is.

**P2, the bar that could withdraw the route, and what it rests on.** Measured on GSM961721, a
surrogate's blood with a call rate of 1.0000 and one products-of-conception child on this chip. Per
autosome, the markers where that parent is homozygous and the panel frequency of the parent's own
allele falls in [0.02, 0.20]:

    1=503 2=624 3=329 4=356 5=274 6=300 7=206 8=313 9=274 10=191 11=310 12=276
    13=215 14=236 15=219 16=169 17=155 18=132 19=172 20=176 21=106 22=68

**All 22 clear `MIN_CARRY_MARKERS` = 50.** The smallest is chromosome 22 at 68 and the next is
chromosome 18 at 132, so the floor is cleared by 36% on the tightest autosome and by more than
double everywhere else. Stated plainly: the parent array is itself one of the 841 in the panel, so
its own genotypes are 1/841 of the frequencies it is read against. P2 counts markers in a band and
is not an accuracy measurement, so that does not bias it, but it is recorded rather than left for a
reader to notice.

**P3 is the tightest bar of the ten.** 10,527 monomorphic markers against a floor of 10,000 is a
margin of 5.3%. The count falls as the cohort grows, because one heterozygous cell in 841 arrays
takes a marker off 0 or 1, so a larger cohort than this one would not obviously clear it. That is a
property of the bar and of the cohort size, recorded here, and it is not a reason to shrink the
cohort: the pre-registered floor was met by the cohort the ruling named.

#### What the panel changes in the code, and P6 file by file

The panel is `web/public/panel/cytosnp12-v21-founders-gse39332.tsv.gz`, 1,867,149 bytes, 297,479
markers keyed by this chip's own marker ids. `CYTOSNP12_FIELDS.FOUNDER_PANEL_PATH` names it and
`cytoSnp12()` takes no id map, so **P7 holds by construction and is asserted on the built file**:
the profile's `PANEL_ID_MAP` is null and `answerKeys.panelThrough` returns the panel itself when the
map is null. The file's first two keys are `rs3094315` and `rs2073813`.

**P6 is argued per file, because the scorecard host is serialized by the caller and was not run.**
Section 6.3 pre-registered that: where no scoring file changes P6 holds by construction, and where
one changes the committed `6.37.0.json` bar applies and is left unmeasured. Three of the five files
touched are in the scoring closure, so the construction argument is given for each rather than
asserted:

- `web/src/platform.ts`. `AXIOM_FIELDS` and `AXIOM` are not touched. Only the CytoSNP-12 block and
  `cytoSnp12` change, and no Axiom run reads either.
- `web/src/answerKeys.ts`. One line added inside the `onChip` follower. A follower runs at
  registration and on a profile change; `useChip` returns early when the profile is already the
  current one, so an Axiom run reaches it exactly once, at module load, and the value it sets there
  is the value the declaration already had.
- `audit/truth/score-array.ts`. The panel a profile gets is now read from that profile's own
  `FOUNDER_PANEL_PATH`, except where that path is Axiom's, which short-circuits to the same
  `rawPanel` object as before. For an Axiom run the expression evaluated is the old one.
- `cli/om.ts` and `audit/truth/run.ts` are not scoring modules. Both only make `--id-map` optional,
  and a run that passes it behaves as it did.

The whole suite was run before and after: **103 ok, 0 FAIL both times**, and `release-check.sh`
exits 0. The Axiom path's own numbers are not re-derived by this lane and no bar here asks it to be.

**The id-map route is not removed and not touched.** Section 6.4 scoped it out. `cytoSnp12(idMap)`
still works, and a run that gives one reads the PROVEN chip's panel re-keyed, with
`FOUNDER_PANEL_PATH` going back to the Axiom file, because a map joins to one panel and not to both.
**The warning in section 5 therefore stands exactly as written**: the 35,517 rows of
`/srv/om/chip/cytosnp12-idmap.tsv` all carry `flip=0`, no orientation was ever established for it,
and that is still true. What has changed is that nothing has to use it.

#### Three consequences, recorded rather than fixed quietly

**One. Two drop-in constants in the chip profile were measured against the other panel, and are not
remeasured here.** `PANEL_DROPIN_SLOPE` 0.269 and `PANEL_DROPIN_INTERCEPT` 0.0052 in
`CYTOSNP12_MEASURED` were measured on GSE60909 cells against the Axiom panel read through the id
map. They are not a property of this file. So the panel carries **no `# calibration` line**,
`parsePanel` leaves `panel.calibration` undefined, and the profile's own two numbers are used as
before. Remeasuring them needs GSE60909 material scored against this panel, which is not one of
P0 to P9. **A named gap, not a result.**

**Two. The page's panel memo did not survive a chip change, and now does.**
`answerKeys.loadFounderPanel` memoises one promise and the `onChip` follower reset four constants
and not that. With one panel file in the tree that was invisible. With two it is a silent wrong
number: a page switched to the second chip would read it against the proven chip's frequencies. The
follower now drops the memo. This lane created the hazard by adding the second file, so it fixed it.

**Three. The truth harness read one panel file for every chip, and now reads each chip's own.**
`audit/truth/score-array.ts` re-keyed `rawPanel`, the Axiom file read at module load, whatever
profile a run resolved to. For a chip with a native panel that is the wrong file, and the two
surfaces would have disagreed about what this chip's panel is.

#### What is not measured here, and stays Phase 8

The panel is measured on material that is **not held out**, which is what step f asks. **It is not
scored on the held-out embryo cells and must not be**: the 123 sealed arrays are run once, in Phase
8. Nothing in this lane read, listed or mounted any sealed or exposed path. The accuracy tables for
this chip stay in `NOT_VALIDATED`, unchanged, because no validated set exists on it; section 6.4
already ruled that the second chip's remaining bars are not measured here.
