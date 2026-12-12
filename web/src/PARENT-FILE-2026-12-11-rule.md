# A file in a parent slot that is not that parent, or is damaged: the rule, written before it was measured

Pre-registration, 11 December 2026, branch `parent-file`, cut from `main` at `d6d5018`. Closing-list
items 3.27 (R1b) and 3.28 (R2). This file is committed alone, before any code of either item and
before either line below is measured. Every number is either one that already ships, named with the
constant it is read from, or new and fixed here with its reason. None is chosen on what the
measurements go on to show, and no bar moves after a result is seen. A failed bar is recorded, and
the part it belongs to is withdrawn.

The owner's words, 11 December: "fail loudly is a high priority without loss of any." So a wrong or
damaged parent file is refused with its true cause, no true parent is refused, and no correct call
is lost on a clean run.

## Before: the kills rerun on `main` (d6d5018), 11 December

Rows of Pass 2 lane S2 (`joy-tables/dev/PASS2-S2-relatives.md`), run with `audit/truth/run.ts` on
the main tree; `om father` cases run from the same tree.

- K3, S2 row `F1-sibF-D` (a male sibling's cell, another embryo, as father): still a kill. Parent
  check `carries` (12 present, 1 absent, 22 read). Card: "The father's genome is in this cell, with
  a second parent's copy. 3 changes found", naming 13 and 16 mother's copy missing and 22 father's.
- K4, `F1-sameF-A` (a cell of the same embryo as father): still a kill. `carries` (21, 0, 22). Card
  names chromosome 6 father's copy missing, where the truth is a paternal gain.
- K5, `F2-flip05`, `F2-flip10`, `F2-flip20` (the true father with 5, 10, 20% of calls changed):
  flip05 still a kill: "GENOME TOO DISTURBED: 9 of 22 autosomes are affected, so no parent is read
  from this sample", parent check `unshown` (2 present, 12 absent, 19 read), and nothing names the
  file. flip10 and flip20 are no longer kills: the 6.37.0 refuse-loud check reads `none` (0, 18) and
  refuses the slot (`parent-genome.none`, cause `parent-genome-absent`); the card reads "Read with no
  parent: ... 5 changes found".
- K6, `F3-mixcell50` (the father's file with half its calls overwritten by the cell's): still a
  kill. `carries` (20, 0, 20). Card: "The copy number could not be read ... 11 changes found",
  naming 11 chromosomes mother's copy missing.
- K8, `om father` of the three cells with the flip10 father and the same-embryo cell as candidates:
  still a kill. "GSM4552389.probes.gz is the father: its genome is in 1 of 3 arrays, and no other
  candidate's is in any." Same with the all-heterozygous father in place of the flip10 file.

## The science

A parent and a child share exactly one allele by descent everywhere the child holds two different
copies. Full siblings share none over about a quarter of the genome and both over another quarter,
in long stretches. Two cells of one embryo share both everywhere. A file carrying the cell's own
calls shares both wherever those calls sit. A parent's copy cannot be missing from a stretch where
the cell holds two different copies, unless the other parent gave both, which is rare and confined
to a chromosome or two.

## The reading both rules share: the file against the cell in 10 Mb stretches

New in `parentGenome.ts`, tallied on the same pass and the same markers as the parent check
(autosomes, with a founder frequency), against each loaded parent and each candidate father.

- Stretches: 10 Mb, `chromosome:floor(position / 10e6)`, never across two chromosomes. Ten, not
  five: a sibling's stretches of no sharing run tens of megabases, and ten gives each stretch
  enough heterozygous calls on a single amplified cell.
- Markers: COMMON markers, founder minor-allele frequency over `RARE_MAX` (0.2), for every test
  below; and MONOMORPHIC markers, founder frequency 0 or 1, for drop-in only. Rare markers are not
  used here (they stay the parent check's).
- Counts per stretch: `MIN_CARRY_MARKERS` (50), `CARRY_Z` (2.5) and `ABSENT_MIN` (10) as they ship.

Per stretch, from the cell and the file:

1. Two different copies in the cell. Drop-in `e` = the cell's heterozygous share at monomorphic
   markers over the whole genome. The cell's two-copy level `H` = the 90th percentile of the
   stretch heterozygous shares at common markers (stretches with at least 50 cell calls there): a
   cell the license below admits holds two copies over more than a tenth of its genome. A stretch
   holds two different copies where its heterozygous share is at least `(e + H) / 2` AND at least
   `CARRY_Z` standard errors over `e` (binomial at `e`, on the stretch's cell calls). Stretches
   that fail are left out: one copy, or none.
2. Read: two different copies, at least 50 common markers where both are homozygous, and at least
   50 where the cell is heterozygous and the file is called.
3. Floor = the median opposite-homozygote rate over the stretches read (a pair's error floor, as
   `relatedness.windowedIbs0` takes it). `e0` = the stretch's mean of `2p²q²/(p²+q²)²` over its
   both-homozygous markers, the rate two unrelated genomes show.
4. NONE: the stretch's opposite-homozygote rate is at least `(floor + e0) / 2` AND at least
   `CARRY_Z` standard errors over the floor (binomial at the floor).
5. BOTH: `f` = the file's heterozygous calls at common markers over the sum of `2pq` where it is
   called (its heterozygosity against Hardy-Weinberg, so dropout in the file scales out; one genome
   reads `f` of the cell's heterozygous calls heterozygous, one shared copy reads `f / 2`). `h` = the
   share of the stretch's cell-heterozygous markers the file calls heterozygous. BOTH where `h` is at
   least `3f / 4` AND at least `CARRY_Z` standard errors over `f / 2`. Not read at all where the
   file has under 50 heterozygous calls at common markers: a rebuilt or homozygous file never reads
   BOTH.
6. A stretch reading NONE is not also counted BOTH.

The reading: stretches read, NONE, BOTH; `share` = (NONE + BOTH) / read; `noneShare`, `bothShare`.
Under 10 stretches read, nothing is decided.

License, the one the refuse-loud check uses: the cell's own inferred ploidy reads `diploid`, here
read with the cell's copy states against the file left out (the file is what is in question), so a
haploid product, a polar body or a pronucleus never licenses a refusal. Where the refuse-loud check
already refuses the slot (`none`), it stands and neither rule below adds to it.

## Rule R1b (3.27): a sibling, a cell of the same embryo, or the cell's own calls

A file in a parent slot, or offered as a candidate father, whose `share` is over `L1` is refused as
that parent.

Cause: a SIBLING where `noneShare` is over `Lnone`; otherwise ANOTHER CELL OF THIS EMBRYO OR A FILE
CARRYING THIS CELL'S OWN CALLS (one cause: both share both alleles, in full or in part). If the none
shares overlap (below), the cause names all three.

Line `L1`, measured before the refusal is built, from records of the change with the reading in
place and no refusal wired:

- TRUE PARENTS, set T: every parent slot of the 93 public rows of the open list (rows 1 to 62 and
  71 to 101 of `list-h-read.tsv`: father 4472397 or the rebuilt father, egg donors A 4472407 on 11
  rows and D 4472408 on 19, B 4472417 on 1) and of S2's six clean rows, except the mother slot of
  GSM4552390, whose family label S2 note 12 doubts. Taken where the reading is read and the license
  holds: exactly the slots a refusal could act on. Slots outside that are reported, not used.
- WRONG FILES, set W: S2's sibling files `F1-sibF`, `F1-sibF-D` (K3), `F1-sibM-D` (mother slot),
  `F1-sibM-only`; same-embryo files `F1-sameF`, `F1-sameF-A` (K4); the half-overwritten file of K6,
  `F3-mixcell50`, the file the rule was written for; and GSM4552389 against each of the three
  arrays of K8, read by `om father`. Every reading that is read. The lighter mixes (`mixcell10`,
  `mixcell30`, `Mmixcell30`, `mixcell30-22`) are reported, not used.
- `a` = the largest `share` on T, `b` = the smallest on W. If `a < b`, `L1 = (a + b) / 2`. If not,
  R1b stops: nothing of it is built, and the overlap is reported.
- `Lnone` the same way: the largest `noneShare` on T against the smallest on W's sibling files
  (`F1-sibF`, `F1-sibF-D`, `F1-sibM-D`, `F1-sibM-only`, and 4552389 against 4552420 and 4472405).
  Midpoint if they do not overlap; if they overlap, every R1b refusal names all three causes.

Action. The solo slot is refused as the refuse-loud check refuses it: its tallies are emptied, the
cell is read as with no parent loaded (the stage read without that file's copy states), and the
refusal is recorded and printed. A refusal of the second slot, or any refusal on a run with both
slots loaded, also withholds every named parent on the run (the R0 withhold). In `om father` a
candidate over `L1` on any array is refused, cannot be named, and is printed with its cause.

## Rule R2 (3.28): a damaged parent file

A parent's copy is said to be missing on a chromosome only where the cell's own signal allows it.
Counted per slot: MISFIT = the autosomes whose parent-check state against the file is `absent` and on
which most stretches with at least 50 cell calls at common markers hold two different copies (test 1
above). Where MISFIT is over `L2`, the slot is refused, the card says the parent's file does not fit
the cell, names no parent, and does not say the sample's genome is disturbed. Same action as R1b.
R1b is asked first; R2 only where neither the refuse-loud check nor R1b refused.

Line `L2`, measured on the built cases at 0% corruption: the largest MISFIT on the clean files the
damaged files of S2 were built from, in the cells they were run on (4552420 with father 4472397,
4552420 with mother 4472407, 4472422 with father 4472397), from the same records as `L1`. Reported
too: MISFIT on every slot of T.

## Bars

1. K3: the father slot of `F1-sibF-D` is refused by R1b with the sibling cause; no parent named.
2. K4: `F1-sameF-A` is refused by R1b with the cause naming another cell of this embryo or the
   cell's own calls; no parent named.
3. K6: `F3-mixcell50` is refused by R1b with that same cause; no parent named.
4. K8: in both `om father` cases GSM4552389 is not named and is printed as refused with its cause.
5. K5: on `F2-flip05`, `F2-flip10` and `F2-flip20` the card's refusal names the father's file as the
   cause, no parent is named, and "GENOME TOO DISTURBED" is not printed.
6. Every slot of T (and the mother slot of GSM4552390) is accepted on every row: no R1b or R2
   refusal. The two mothers that stage oddly, A and D, are among them.
7. Clean runs unchanged: every record of the 93 open rows and the six S2 clean rows is identical to
   the `main` record apart from the new reading.
8. S2's holds hold: on every other S2 row and `om father` case, no parent is named that `main` did
   not name, and every refusal or doubt `main` printed is still printed or the slot is now refused.
   Each row that changes is listed with its new cause, and the cause must be true by the S2 record.
9. `npx tsc --noEmit -p .` in `web/`, `scripts/checks.sh` and `scripts/release-check.sh` clean.

## What withdraws what

- R1b in the card (bars 1, 2, 3) and in `om father` (bar 4) are two parts; R2 (bar 5) is the third.
- `a >= b` for `L1`: R1b is not built at all.
- A failed bar 1, 2 or 3 withdraws R1b in the card; bar 4, R1b in `om father`; bar 5, R2.
- A failure of bar 6, 7 or 8 withdraws the part whose refusal or reading caused it.
- No constant above moves to recover a bar.

## Not in scope, said before the run

- R2 in `om father`: a damaged candidate already reads `none` there and is not named.
- The refuse-loud sentence on `none` ("not this cell's father") is not reworded here, although
  for flip10 and flip20 the file is the father's own, damaged.
- A cell whose two copies cover under a tenth of its genome, and an array the license does not
  admit, are not read by either rule.

## What it did, graded after the fact

Written after the measurement. Nothing above is edited. Records of commit `c52c4eb` (the reading
in place, no refusal wired), run on the tesla pool with `audit/truth/run.ts`: S2's 53 rows and the
93 public rows of the open list. GSM4552389 against the three arrays of K8 read by `om father`.
Open-list rows are numbered as in `list-h-read.tsv`; S2 rows by their tag.

### R1b: the two distributions overlap, so R1b stops

T, read and licensed: 83 slots (50 more not read or not licensed). Largest shares:

| slot | stretches read | NONE | BOTH | share |
|---|---|---|---|---|
| open row 60 / S2 `clean-two`, cell 4552420, mother A | 14 | 5 | 0 | 0.357 |
| open row 14 / S2 `clean-two`, cell 4472413, mother D | 54 | 10 | 0 | 0.185 |
| open row 80, cell 4472423, rebuilt father | 82 | 15 | 0 | 0.183 |
| open rows 45 and 46, cell 4552384, father | 226 | 38 | 1 | 0.173 |
| open rows 59, 60, S2 `clean-father`, cell 4552420, father | 12 | 2 | 0 | 0.167 |

On cells with little drop-in the reading does what it was built for: 4472448 with both parents
reads 0 of 272 stretches otherwise, 4472410 0 of 278, 4552390's father 1 of 234.

W, every reading that is read (5 of 10):

| file | stretches read | NONE | BOTH | share |
|---|---|---|---|---|
| `F1-sibM-D`, female sibling in the mother slot of 4472413 | 54 | 11 | 8 | 0.352 |
| `F1-sibF-D` (K3), male sibling as father of 4472413 | 56 | 19 | 5 | 0.429 |
| `F1-sameF-A` (K4), same-embryo cell as father of 4472422 | 124 | 0 | 59 | 0.476 |
| GSM4552389 against 4472422 in `om father` (K8) | 124 | 0 | 59 | 0.476 |
| `F3-mixcell50` (K6), half-overwritten father of 4552420 | 17 | 2 | 15 | 1.000 |

Not read (under 10 stretches): `F1-sibF` (9), `F1-sibM-only` (6), `F1-sameF` (8), GSM4552389
against 4552420 (7) and against 4472405 (2).

`a` = 0.357, `b` = 0.352. `a >= b`, so by the rule R1b is not built. `Lnone` overlaps too: 0.357
on T against 0.204 on the sibling files.

### R2: the line is 1, and it cannot fire on the 5% flipped father

MISFIT on the built cases at 0%: 0 for 4552420 with the father, 0 for 4552420 with mother A, 1 for
4472422 with the father. `L2` = 1. On `F2-flip05`, `F2-flip10` and `F2-flip20` MISFIT reads 0, so
R2 cannot refuse any of them: bar 5 fails for flip05, and R2 is withdrawn. It would also have
refused true parents: MISFIT on T reaches 13 (open row 26, a mother), 11 (rows 45 and 46, a
father) and 10 (row 10, a mother).

### Why

The two-copy test leans on drop-in read at monomorphic markers, and on the amplified cells of these
lists that reads 0.25 (4552420), 0.25 (4472413), 0.32 (4472422) and up to 0.70, against about 0.06
to 0.10 on the cells that read cleanly. With the two-copy level at 0.35 to 0.50, the midpoint lets
few stretches through on some cells (12 on 4552420, whose 12 monosomies leave about 110 stretches
with two copies), and on others it likely lets one-copy stretches through: 4552420 has six
maternal monosomies, where a one-copy stretch reads NONE against the mother, and 5 of its 14
stretches read NONE against mother A. That cause is the likeliest, not checked stretch by stretch.
MISFIT asks most stretches of a chromosome to show two copies, which on 4552420 none of the 12
chromosomes the 5% flipped file reads absent does; on some true mothers the parent check reads her genome absent on up to 13
chromosomes where most stretches do show two copies.
Separately, the license would have stopped bar 2: cell 4472422 reads ploidy `unknown` once the
file's copy states are left out.

### Bars

1 to 4 (K3, K4, K6, K8): fail, R1b not built. 5 (K5): fails, R2 withdrawn; on `main` flip10 and
flip20 are already refused by the refuse-loud check and flip05 still prints "GENOME TOO DISTURBED".
6 and 7: hold, since nothing ships. 8: not reached. 9: run on the branch after the withdrawal.

### Withdrawn

Both parts. The reading of `c52c4eb` is reverted; the branch carries this file only. Kills 3, 4, 5
(at 5%), 6 and 8 stand as `main` prints them.

## 2. `om father` names the mother's file as the father: the rule, written before it was measured

Pre-registration, 11 December 2026, same branch, at `792f163` (whose code is `main`'s, `d6d5018`).
Committed alone, before any code of this item and before any measurement it governs. No bar moves
after a result is seen; a failed bar is recorded and the change is withdrawn as below.

### Before, on `main`

From the `om father` runs of section 1 (`fam6t.sh`, tree `d6d5018`):

- `none-with-mother`: the three cells of S2 family 6 (4552420, 4472405, 4472422), candidates mother
  A (4472407), egg donor B (4472417) and egg donor D (4472408). It prints "GSM4472407.probes.gz is
  the father: its genome is in 3 of 3 arrays, and no other candidate's is in any." 4472407 is the
  three cells' mother (mother A of the open list).
- `matpn`: three maternal pronucleus arrays (4774673 to 4774675), candidates four egg donors
  (4472407, 4472408, 4472415, 4472417). It names egg donor 4472417 the father "in 3 of 3 arrays".
  Same cause, a second case.

### The cause

The parent check (`parentGenome.ts`) asks whether a file's genome is in a cell, from the file's
rare homozygous calls against the cell's calls. A cell holds its mother's genome as surely as its
father's, so the check reads the mother `carries` exactly as it reads the father. `findParent.ts`
names the one candidate that carries, and nothing in it or in `om father` asks whether that
candidate can be a father. Its own header says so ("a cell carries its mother's genome as surely as
its father's"), and the tool prints it as a limit ("label her file oocyte, not sperm"). Only the
owner declares limits, and this one can be decided with what the tool already reads.

The tool reads a parent file's sex twice already, and both readings exist for every candidate on
both surfaces that run the search:

- chromosome Y, by `sexCall` (`sexing.ts`), kept as `ParentIndex.sex` by `finishParent`. This is the
  reading `parentSanity.ts` uses to withhold the parents when an egg donor is put in the father's
  slot. Over the 12 donor arrays of GSE148488 it reads every sperm donor at a Y call ratio of 1.03
  and every egg donor at 0.000. On a rebuilt file, which has no Y markers, it is the sex the file's
  banner records (`rebuiltSexCall`).
- the X, by `callSex` (`ingest.ts`), kept as `SampleProfile.sex`: the file's chrX heterozygosity
  over its autosomal heterozygosity, male about 0.11 and female 1.06 to 1.14 on this chip.

### The rule

- A candidate **reads female** where both readings say so: no Y (`sex.yBearing === false`) and two
  X (`profile.sex === 'female'`). A rebuilt file is homozygous at every marker, so its X cannot be
  read; its recorded sex stands for both readings, as it does in `parentSanity.ts`.
- A candidate **reads male** where the Y is present (`sex.yBearing === true`).
- Anything else is **sex not read**: the Y not read, or no Y while the X reads one copy or neither.
  Sex then counts neither for nor against that candidate, and the output says so with the reason.
- A candidate who reads female is never named the father. Her verdicts are kept and printed. She is
  left out of the carriers the decision counts, so a man who carries beside her can still be named,
  and where no one else carries the outcome is "none".
- The output gives each candidate's reading, says why a candidate who reads female is not named,
  and says where sex was not read and so not used.
- No new threshold and no new reading. Nothing changes in `parentGenome.ts`, `scoreSample.ts` or any
  reader. Both callers, `om father` (`cli/om.ts`) and the page's search (`Syngamy.tsx`, with its PDF
  text in `syngamyPdf.ts`), pass the same two readings to `findParent.ts`, which decides.

### What is measured, and how

Every run is made twice: on a base tree (`792f163`) and on the commit carrying the change.

- **A.** The ten `om father` cases of `fam6t.sh`.
- **B.** The open list's two-parent rows, grouped by mother: one `om father` run per mother, over
  the cells of her rows, with the father (4472397) and her as the candidates. That is 3 runs, over
  11, 19 and 1 cells.
- **B-rebuilt.** The 31 cells of the rebuilt-father rows, with the rebuilt father
  (`recon-father-final.probes`) and the three mothers as candidates. That is 1 run.
- **Clean records.** The 93 open rows and S2's six clean rows, rerun with `audit/truth/run.ts` on the
  new commit. They are compared field by field with section 1's base records (`base-*`, tree
  `d6d5018`).

A **true father** is the man whose file, or a damaged copy of it, is the cells' father: 4472397 and
`recon-father-final.probes` on the open list, and `F-blank70`, `F-flip10`, `F-flip20` and `F-allhet`
in A.

### Bars

1. `none-with-mother` no longer names the mother. Its output says she reads female, and that a
   candidate who reads female is not named the father.
2. In every run of A, B and B-rebuilt, no candidate who reads female is named.
3. Every run of A, B and B-rebuilt in which the base names a true father still names him.
4. No true father on the open rows reads female: 4472397 and `recon-father-final.probes`, the only
   two files in the father slot of the 93 rows. In B and B-rebuilt, the father is named in every run
   where he carries on at least one array and no other man carries.
5. The clean records are unchanged: all 99, every field.
6. `npx tsc --noEmit -p .` in `web/`, then `bash scripts/checks.sh` and `bash scripts/release-check.sh`,
   are clean.

### What withdraws what

- A failure of bar 1 means the change does not do its job, and it is withdrawn.
- A failure of bar 2, 3, 4 or 5 withdraws the change whole.
- A failure of bar 6 is fixed if it lies in the change's own code, checks or text. If it lies
  anywhere else, the change is withdrawn.

### Not in scope, said before the run

- K8, a sibling's cell named the father. If a sibling candidate reads female, the rule bars her as it
  bars any woman. That is reported, not graded, and K8 stays open either way.
- The card's parent slots. `parentSanity.ts` already withholds the parents when a file with no Y is
  in the father's slot.

### Section 2, graded after the fact

Written after the measurement; nothing of section 2 above is edited. Base tree `792f163`, change
`115ef48`, runs on the tesla pool.

| run | base | with the change |
|---|---|---|
| A `none-with-mother` | names 4472407, the cells' mother | none named; 4472407 "is in 3 of 3 arrays, but its file reads female ... so it is not named" |
| A `matpn` | names egg donor 4472417 | none named, same sentence for 4472417 |
| A `third-person` | names 4472397 | names 4472397 |
| A `blank70-plus-donorB` | names `F-blank70` | names `F-blank70` |
| A `flip10-` and `allhet-plus-sibcell` | name the sibling's cell (K8) | unchanged: that cell reads male |
| A, the other four | none or several | unchanged |
| B, mother A (11 cells) | several | names 4472397, in 9 of 11; mother A barred, female |
| B, mother D (19 cells) | several | names 4472397, in 19 of 19; mother D barred, female |
| B, mother B (1 cell) | several | names 4472397, in 1 of 1; mother B barred, female |
| B-rebuilt (31 cells) | several | names `recon-father-final`, in 29 of 31; the three mothers barred |

Sex readings, from each file: 4472397, 4472398, 4472412, the four damaged copies of the father and
the sibling's cell read male (Y present); 4472407, 4472408, 4472415 and 4472417 read female (no Y,
two X); `recon-father-final.probes` is not read (its file records no sex), so sex was not used for
or against it, and the output says so.

Bars:

1. Holds. `none-with-mother` names no one and says why.
2. Holds. No candidate who reads female is named in any of the 14 runs.
3. Holds. Both runs in which the base names a true father still name him.
4. Holds. Neither true-father file of the open rows reads female, and the father is named in all
   four B runs.
5. Holds. All 99 clean records (the 93 open rows and S2's six clean rows), rerun on `115ef48`, are
   identical in every field to the base records.
6. Holds on `115ef48`: tsc exit 0, `checks.sh` exit 0 (103 ok), `release-check.sh` exit 0.

The change stands. It also turns four runs from "several" to naming the true father, because the
mother's carry no longer blocks him. K8 is untouched: the sibling's cell reads male.

## 3. Telling a wrong parent file from the right one on amplified cells: proposal, not pre-registered

Written 11 December 2026 at the coordinator's request. Not graded, not built, not a bar; the owner
and the coordinator pick.

**What the stretch reading taught.** It read the file against the cell, and the cell side failed. At
markers monomorphic in the founders, the amplified cells of these lists call a second allele 21% to
70% of the time (4552420 0.25, 4472413 0.25, 4472422 0.32, 4552418 0.70); the cleaner cells 5.5% to
10%. Once drop-in nears the share of true heterozygous calls that survive dropout, the cell's
heterozygous calls carry almost no information, and any statistic built on them fails on the very
cells where the kills live. So each method below either leaves the cell out or models its noise.

**A. The file's own quality, no cell.** A parent's file is bulk DNA. Every wrong file in the kills
is an amplified cell (K3, K4, K8), half a cell's calls (K6), or a damaged array (K5, 5% to 20% of
calls changed). The count that read the cells' drop-in can be read on the file itself: calls other
than the founders' one genotype at markers monomorphic in the founders. Bulk arrays should read a
fraction of a percent; amplified cells read 5.5% and up; changing a share p of the calls adds about
p; half a cell's calls bring half its rate.
- Needs: the count on every public bulk array (the open lists' parents, the donor series, the blanked
  true-father files, which carry no-calls rather than wrong calls); a line between the bulk maximum
  and the wrong-file minimum; a role refusal beside the haploid one in `parentRoleRefusal`, which
  `om father` already applies to every candidate. A rebuilt parent is homozygous by construction and
  needs its own reading or the present exemption.
- Plausibly reaches K3, K4, K5 (all three levels, if bulk arrays read under about 3%), K6 and K8.
- Does not reach a bulk array of the father's brother or son. Its cause is "an amplified cell or a
  damaged file", not "a sibling". Its weak point is a poor but true bulk array.

**B. The parent files against each other.** `relatedness.ts` (`om link`) already tells parent from
sibling from unrelated between two arrays, by opposite homozygotes and their spread over windows
(181 parent-child pairs at most 0.0238, 166 sibling pairs at least 0.0312). An embryo's two parents
should read unrelated; a father's slot that reads first-degree to the mother's holds her child or her
relative, which is a sibling's cell or a cell of the same embryo. In `om father`, a candidate that
reads first-degree to another candidate is that one's relative, and of the two the amplified one is
the child.
- Needs: the mother's file beside the father's (`om father` has no mother input today); a check that
  the windowed test holds when one side is an amplified cell, since dropout adds opposite homozygotes
  at roughly half the dropout rate times the het share; a line set on the open lists' father-mother
  pairs against S2's sibling and same-embryo files read against the mother.
- Plausibly reaches K3 and K4 (both run with the mother loaded), K8 if `om father` takes the mother,
  and K6 in part (half a cell's calls read between unrelated and first-degree, refusable as a
  mixture). Not K5: a damaged father is still unrelated to the mother.

**C. The Mendelian structure against the cell, over many markers.** Score the cell's genotypes
given the file under parent (one allele shared by descent everywhere), sibling (none, one or two, in
segments tens of Mb long), same embryo or own calls (two everywhere) and unrelated, with founder
frequencies and the cell's own error rates; a hidden Markov model over the sharing states along
each chromosome pools many weak markers. A parent and child never share two alleles by descent, so
that state alone separates K4 and K6.
- Needs: per-cell dropout and drop-in (drop-in is read at monomorphic markers; dropout solves from
  the het rate against Σ2pq); emissions on the B allele fraction rather than calls where drop-in
  passes about 0.2; a recombination map or Mb as proxy; lines set on the open lists and S2. The hard
  part: a lost paternal chromosome shares nothing with the true father over its whole length, as a
  sibling does over a segment, so no-sharing runs must be read with the cell's copy-number segments
  from intensity, not from het calls.
- Plausibly reaches K4 and K6 strongly, K3 and K8 through two-allele and no-allele segments, and K5
  only through a per-file error term that the cell's own dropout confounds.
- The heaviest of the three, and the only one still reading the noisy side.

**How they fit.** A is cheap, leaves the cell out and plausibly reaches all five kills, but names the
cause only as "an amplified cell or a damaged file". B names "the mother's child or relative" and
needs the mother. C alone could speak to a bulk relative's file, and is the most exposed to the noise
that sank R1b. A natural order: A with its line measured over every public bulk array, then B where
the mother is loaded, then C only if a bulk relative's file becomes a case the owner wants caught.
Each would be pre-registered and graded on its own bars before code.

## 4. A parent file that is not bulk DNA from one adult: the rule, written before it was measured

Pre-registration, 11 December 2026, same branch, at `ec40ed7`. This is method A of section 3, chosen
by the coordinator. The file is committed alone, before any code of this item, before any parent
file is measured for it, and before any wrong file is measured for it. No bar moves after a result
is seen. A failed bar is recorded, and the change is withdrawn as below.

**What has already been seen, said before the run.** Section 1 counted drop-in on cells, as the
share of heterozygous calls at founder-monomorphic markers. Some of those cells are arrays that
appear below as wrong files: 4472422 at 0.318, 4472405 at 0.352, 4472413 at 0.251, 4472410 at 0.080
and 4472421 at 0.386. Those figures are why method A was proposed. They set nothing here. No parent
file, true or wrong, has been read for this item.

### What is read

The check reads a file loaded in a parent slot, or loaded as a candidate father in `om father` or on
the page:

- Take every marker of the founder panel whose founder B-allele frequency is exactly 0 or 1. These
  are the **founder-monomorphic** markers: every founder carries one genotype there, AA where the
  frequency is 0 and BB where it is 1.
- `markers` is the number of those markers the file calls. No-calls are left out.
- `off` is the number of those calls that are anything other than the founders' one genotype.
- `rate` is `off / markers`.

Bulk DNA from one adult should be off only through rare variants and genotyping error. Amplified DNA
from one or a few cells adds drop-in. A file whose calls were changed adds the changed share.

### Where it is not run, and the output says so

- **A rebuilt parent.** It is built from amplified cells on purpose and is homozygous by
  construction, and its banner carries its own figures. The haploid check already leaves it alone.
- **Any chip other than the UK Biobank Axiom with its own shipped panel and no id map.** On another
  chip, a marker joined to this panel may call the other allele B. And the line below is measured on
  this chip only.
- **No founder panel loaded.**
- **Fewer than 1,000 called founder-monomorphic markers** (`BULK_MIN_MARKERS`, new). At a rate near
  1%, 1,000 markers give a standard error of about 0.3%. Fewer is too loose to set against the line.
- Not in scope: a panel given with `--panel`.

### The rule

A file that is read and whose `rate` is over `BULK_OFF_MAX` is refused in the role, beside the
existing haploid refusal in `parentRoleRefusal`. It reaches every caller that function already
reaches: the page's parent slots and candidate fathers, `om father`'s candidates, the command line's
parent slots, and the harness. The refusal reads:

> this file reads like amplified DNA from a single cell or a few cells, not blood or saliva from an adult

It then gives the measured rate, the markers, and the line. It adds that a file whose calls were
changed after the array was read can read this way too. It does not name a sibling, and it does not
claim anything about a bulk relative.

Where the check runs and passes, or does not run, the page's log and `om father`'s output say what
was checked. A command-line scoring run says so on stderr where the check did not run.

### The line, fixed from true parent files only

The **true parent files (T)**:

- **The 12 adult parent arrays of GSE148488.** Their series titles read "genomic DNA": sperm donor
  reps 1 to 4 (4472397 to 4472400), egg donor A (4472407), D (4472408), C reps 1 and 2 (4472415,
  4472416), and B ×4 (4472417 to 4472420). These include every parent file of the open list's
  slots except the rebuilt father.
- **S2's damaged copies of the true father that keep his calls:** `F-blank20`, `F-blank35`,
  `F-blank50`, `F-blank70` and `F-blankchr5`. Blanking turns calls into no-calls and adds no wrong
  call.

**The line:**

- `a` is the largest `rate` over T.
- `BULK_OFF_MAX = max(2a, a + 0.01)`, rounded up at the fourth decimal: twice the highest true
  parent, and at least one percentage point above it.
- It is computed from T alone and committed before any wrong file is read. The wrong files are
  graded against it and never move it.
- Until then, the constant is `NaN`, which refuses nothing.

**Read and reported, but setting nothing:**

- **The two cumulus-cell arrays of GSE148488** (4552423, 4552424). Their source is "somatic cells
  from egg donor", and the series does not say how much DNA they are. Whether such a file may stand
  as a parent is the owner's call.
- **The GSE93353 PsychArray parents.** By the rule above the check does not run on that chip, so
  they cannot set a line. They are passed through the parent-slot code to show that, in a scratch
  copy of the chip-route branch with this change on top if that is what reads them as parents, and
  that is said in the result.
  - Set A of the chip-route lane: 104 arrays, already one per file on om-dev.
  - Set B: 114 arrays, if the lane's streaming from the NAS can be reused. If it cannot, set B is a
    stated gap.

### Wrong files, graded after the line is committed

- **K3:** S2 `F1-sibF-D`'s father file, 4472412, a trophectoderm biopsy of another embryo.
- **K4:** `F1-sameF-A`'s father file, 4552389, a blastomere of the same embryo.
- **K6:** `F3-mixcell50`'s father file, half its calls overwritten with the cell's.
- **K8:** `om father` with 4552389 as a candidate (`flip10-plus-sibcell`, `allhet-plus-sibcell`).
- **K5,** graded and not promised: `F2-flip05`, `F2-flip10`, `F2-flip20`.
- **Reported, not bars:**
  - the other wrong files of S2: `F1-sibF` (4472422), `F1-sameF` (4472405), `F1-sibM-D`'s mother
    file (4472410), `F1-sibM-only` (4472421), `F3-mixcell10`, `F3-mixcell30`, `F-mixcell30-22`,
    `M-mixcell30`, `M-flip10`, `F-allhet`;
  - the pronucleus files, which the haploid check meets first;
  - the two-adult mixtures `F-mixmom30` and `F-mixmom50`, which are bulk and are expected to pass.

### What is measured, and how

- **T, the cumulus arrays and the GSE93353 parents:** read through the parent-slot code by a scratch
  script outside the tree, one file at a time.
- **Every row of S2 (53) and of the open list (93):** run with `audit/truth/run.ts` on the commit that
  carries the line.
- **The `om father` runs of section 2 (A and B):** run on the same commit.
- **The base:** section 1's records (`d6d5018`) and section 2's `om father` runs on `115ef48`.

### Bars

1. **No true parent file is refused by this check.** That covers every file of T, every open-list and
   S2 row whose parent files are true parents, every `om father` candidate who is a true parent, and
   the GSE93353 parents, wherever they can be read.
2. **K3, K4 and K6 are refused with the sentence above.**
3. **K8:** in both `om father` cases, 4552389 is refused with that sentence and not named.
4. **The clean records are unchanged:** the 93 open rows and S2's six clean rows, every field, against
   section 1's base.
5. **Every `om father` run of section 2 that names a true father still names him.**
6. **`npx tsc --noEmit -p .`, `bash scripts/checks.sh` and `bash scripts/release-check.sh` are clean.**

K5 is graded and reported against no bar.

### What withdraws what

- A failure of bar 1, 4 or 5 withdraws the change whole.
- A failure of bar 2 or 3 is recorded, and the kill it names stays open. The change stands if at
  least one of K3, K4, K6 and K8 is refused with the sentence and bars 1, 4, 5 and 6 hold, because
  refusing a wrong file loses nothing. If none of the four is, the change is withdrawn.
- A failure of bar 6 is fixed if it lies in the change's own code, checks or text. If it lies
  anywhere else, the change is withdrawn.

### Section 4, graded after the fact

Written after the measurement; nothing of section 4 above is edited. The reading is `6f13c95`, with
the line NaN; the line is `4d74cea`, committed before any wrong file was read. Runs on the tesla pool
from a copy of `4d74cea`; the GSE93353 parents on om-dev.

**The line, from T.** Called founder-monomorphic markers, and the share called anything else:

| file | markers | off | share |
|---|---|---|---|
| sperm donor, 4472397 | 89,305 | 4,453 | 4.99% |
| sperm donor, 4472398 | 86,866 | 6,555 | 7.55% |
| sperm donor, 4472399 | 87,997 | 5,440 | 6.18% |
| sperm donor, 4472400 | 88,359 | 4,902 | 5.55% |
| egg donor A, 4472407 | 91,278 | 2,124 | 2.33% |
| egg donor D, 4472408 | 79,116 | 21,788 | 27.54% |
| egg donor C, 4472415 | 91,098 | 2,559 | 2.81% |
| egg donor C, 4472416 | 91,114 | 2,647 | 2.91% |
| egg donor B, 4472417 | 90,941 | 2,670 | 2.94% |
| egg donor B, 4472418 | 91,418 | 2,446 | 2.68% |
| egg donor B, 4472419 | 91,272 | 2,556 | 2.80% |
| egg donor B, 4472420 | 91,332 | 2,504 | 2.74% |
| `F-blank20` | 71,385 | 3,582 | 5.02% |
| `F-blank35` | 58,136 | 2,923 | 5.03% |
| `F-blank50` | 44,777 | 2,261 | 5.05% |
| `F-blank70` | 26,748 | 1,364 | 5.10% |
| `F-blankchr5` | 85,573 | 4,313 | 5.04% |

a is 27.54%, on egg donor D, so the line is 55.08%. D reads 3.6 times the next file, 7.55%, and
calls the fewest markers of the twelve arrays. The other sixteen files read 2.33% to 7.55%.

**Reported, setting nothing.**

- The cumulus arrays: 4552423 reads 20.78% at 79,819 markers, 4552424 44.76% at 69,475. Neither is
  refused.
- GSE93353, set A: all 104 parents read as `om father` candidates, 13 to a run, in a scratch copy of
  the `chip-route` branch with this branch's changes applied (om-dev, outside the repo). None is
  refused. On every one the check did not run, and the output says so: the check is measured on the
  UK Biobank Axiom chip through its own panel only, and these files are read on a chip this tool has
  measured nothing on. This branch alone reads them too, through `--marker-map`: one file tried gives the same line.
- GSE93353, set B (114 on the NAS): not measured. No streaming route was found among the chip-route
  lane's scripts. It is the same chip, so the check would not run on it either.

**The wrong files, against the line.**

| kill | file | markers | share | refused |
|---|---|---|---|---|
| K3 | `F1-sibF-D`'s father, 4472412, a trophectoderm biopsy | 91,347 | 5.13% | no |
| K4 | `F1-sameF-A`'s father, 4552389, a blastomere | 76,158 | 37.73% | no |
| K6 | `F3-mixcell50`'s father | 83,483 | 16.29% | no |
| K8 | 4552389 in `flip10-` and `allhet-plus-sibcell` | 76,158 | 37.73% | no; named in both |
| K5 | `F2-flip05`, `F2-flip10`, `F2-flip20` | 89,305 | 9.53%, 14.37%, 23.41% | no |

Reported, not bars: `F1-sibF` (4472422) 34.47%, `F1-sameF` (4472405) 40.63%, `F1-sibM-D`'s mother
file (4472410) 8.86%, `F1-sibM-only` (4472421) 46.49%, `F3-mixcell10` 7.06%, `F3-mixcell30` 11.60%,
`F-mixcell30-22` 13.01%, `M-mixcell30` 9.53%, `M-flip10` 12.00%, `F-mixmom30` 4.20%, `F-mixmom50`
3.62%, and the pronuclei 4774680 15.72% and 4774673 16.65%, which the haploid check refuses first.
`F-allhet` reads 100% and is the only file refused: as the father of S2 `F2-allhet`, and as a
candidate in `allhet-plus-sibcell`, where 4552389 is still named.

Bars:

1. Holds. No true parent file is refused: none of the 17 files of T; none of the 93 open rows, whose records carry no error; of S2's 53 records
   the only one that changed is `F2-allhet`, refused for `F-allhet`; no true-parent candidate in the
   14 `om father` runs; none of the 104 GSE93353 parents of set A, on which the check did not run.
2. Fails. K3, K4 and K6 are not refused.
3. Fails. 4552389 is not refused, and is named in both K8 runs.
4. Holds. All 99 clean records (the 93 open rows and S2's six clean rows), rerun on `4d74cea`, are
   identical in every field to the base records.
5. Holds. Every `om father` run of section 2 gives the same outcome and names the same file: 4472397
   in `third-person` and the three B runs, `F-blank70`, and `recon-father-final`.
6. Not graded on the change: the withdrawal was already fixed by bars 2 and 3. On `4d74cea`, tsc
   exited 0 and the scoreSample and findParent checks passed. On the branch after the withdrawal:
   tsc exit 0, `checks.sh` exit 0 (103 ok), `release-check.sh` exit 0, run with this text staged.

The change is withdrawn, by the rule above: none of K3, K4, K6 and K8 is refused. Reverted in
`b7cc373`; the diff is kept outside the repo. K3, K4, K6 and K8 stay open.

What the numbers say, after the fact, setting nothing: K3 reads 5.13%, inside the range of the
true parents other than D, so no line drawn from true parent files reaches it by this reading. A
trophectoderm biopsy is many cells. K4 and K6 read between the other true parents and the line D
sets.

## 5. A candidate father whose file reads as the mother's first-degree relative: the rule, written before it was measured

Pre-registration, 11 December 2026, same branch, at `a97c51a`. This is method B of section 3, chosen
by the coordinator. The file is committed alone, before any code of this item, and before any
parent pair, true or wrong, is read for it. The line is published, not measured here. No bar moves
after a result is seen. A failed bar is recorded, and the change is withdrawn as below.

**The science.** A sibling of the embryo, or a cell of the same embryo, shares half its genome with
the mother identical by descent, along every chromosome. A true father is unrelated to her, outside
consanguinity. This reads the father's file against the mother's, so the cell's drop-in never
enters it. The candidate's own file may be amplified, and that is measured below.

### What `relatedness.ts` measures, and why it is not used as it stands

- `relate()` reads three things off two files: the opposite-homozygote rate (of the markers both
  call homozygous, the share called opposite), gated at `OPPOSITE_HOM_MAX` 0.020; the one-parent
  heterozygosity call; and the window spread of opposite homozygotes that tells a parent and child
  from siblings.
- The 0.020 gate was measured on this corpus's trios. It is not a published line, so it cannot be
  the line here.
- It is also the statistic most bent by amplification. A heterozygous marker that loses an allele
  is called homozygous, and if it kept the allele the other file lacks, the pair reads as opposite
  homozygotes. The module says so itself: `RELATEDNESS_SEPARABLE_MATERIALS` is bulk only, after
  `audit/relatedness-by-material.ts` read a blastomere against its confirmed father at 0.0276, over
  the gate.
- So it is not fit for a candidate file that may be amplified. The fix goes inside the module: a
  kinship coefficient by KING's robust estimator, beside `relate()`, with KING's published line.
  `relate()` itself is not changed.

### The estimator and the line

- **KING-robust** (Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM. Robust
  relationship inference in genome-wide association studies. Bioinformatics 2010;26(22):2867-2873,
  doi:10.1093/bioinformatics/btq559). Over the autosomal markers both files call:
  kinship = 1/2 - S / (4 H), where S is the sum over markers of (a - b) squared, a and b are each
  file's count of B alleles (0, 1 or 2), and H is the smaller of the two files' heterozygous counts
  over those markers. The paper uses the smaller heterozygosity in place of the average.
- **The line** is KING's first-degree cut, 2^-2.5 = 0.1768 (the paper's Table 1; the KING manual
  gives over 0.354 as a duplicate or identical twin, 0.177 to 0.354 as first-degree). At or over the
  line, the pair is refused. Over 2^-1.5 = 0.3536, the sentence says one person in two files, or
  identical twins.
- **Consanguinity.** A true father who is the mother's first-degree relative reads at or over the
  line and is refused, with a sentence that names that case as one of its causes. A second-degree
  relative or more distant (expected kinship 0.125 or less) reads under the line and is not refused.

### Does it hold up on an amplified file? Measured before this commit, on true parent-child pairs only

With allelic dropout d in one file of a parent-child pair (each heterozygous call loses one allele at
rate d), KING-robust's expectation is (1 - 3d) / (4(1 - d)). It crosses the line at d = 0.128.
Dropout lowers an unrelated pair's kinship too. So dropout can make the check miss a relative, and
cannot make it refuse an unrelated man.

Measured on the 52 cord-blood files of GSE93353, set A (bulk DNA of the child, PsychArray), each
against its own mother. A scratch script outside the repo built each pair's 3-by-3 table of calls and
computed KING-robust exactly, with dropout or drop-in added to the cord file:

| added to the cord file | KING-robust over 51 pairs |
|---|---|
| nothing | 0.2436 to 0.2531 |
| dropout 5% | 0.2169 to 0.2297 |
| dropout 10% | 0.1873 to 0.2008 |
| dropout 12.8% | 0.1692 to 0.1831 |
| dropout 15% | 0.1542 to 0.1685 |
| dropout 20% | 0.1170 to 0.1321 |
| dropout 30% | 0.0265 to 0.0439 |
| drop-in 5% (a homozygous call made heterozygous) | 0.1990 to 0.2102 |
| drop-in 20% | 0.0621 to 0.0790 |

The 52nd pair reads 0.0078 with nothing added: that cord file is not the labelled mother's child.
It is reported, and it is not used.

So the check holds up on a candidate file with dropout up to about 12% and drop-in up to about 8%.
A single cell's file often has more of both. Section 4 has already read the wrong files' calls at
founder-monomorphic markers: the blastomere 4552389 (K4 and K8) calls 37.73% off the founders'
genotype, and the trophectoderm biopsy 4472412 (K3) calls 5.13%, inside the range of bulk parents.
**Said before the run: K4 and K8 are likely to read under the line and be missed; K3 is the likeliest
to be refused.** K3's mother file, D (4472408), is a risk for K3 as well. Its heterozygosity is 0.3455
(`audit/relatedness-by-material.ts` leaves it out as contaminated), and extra heterozygous calls in
the file that has more of them lower a parent-child pair's kinship at rare markers.

### Why there is no correction for dropout

A form anchored on the mother's file (her heterozygous count as the only denominator) is not moved
at all by dropout in the candidate's file. But then extra heterozygous calls in the mother's file
raise every candidate's kinship, toward 1/2 at rare markers. An unrelated true father read against
D would read first-degree, and 19 open rows pair the true father with D. Two files cannot tell one
file's dropout from the other file's extra heterozygous calls. KING's choice of the smaller
heterozygosity takes the side that never refuses an unrelated man for either. The check keeps that
side, and it says that on a cell's file, a reading under the line does not show the two are
unrelated.

### Where it runs, and what it says

- **Both parents loaded:** the harness (`audit/truth/score-array.ts`), `om origin --other`, and
  the page when a sperm donor and an oocyte donor are loaded. The father's file is read against the
  mother's. At or over the line, the run is refused with the sentence below.
- **`om father`** takes no mother today. It gets `--mother <file>`, a small change in `cli/om.ts`.
  Each candidate is read against that file. A candidate at or over the line is refused with the
  sentence, and the search runs over the rest, as it does for a candidate the stage refuses.
  Without `--mother`, the output says the check was not run.
- **The page's search over several sperm files** is not changed in this item. It does not read the
  oocyte donor's file today.
- **Not checked, and the output says so, refusing nothing:** a parent rebuilt from cells, which is
  homozygous by construction; and a pair with fewer autosomal markers called in both files than the
  chip's `OPPOSITE_HOM_MARKERS_MIN` (10,000 on the proven chip), the floor `relate()` already uses.
- **Chips.** KING needs no allele frequencies, so the check runs on any chip the tool reads,
  including GSE93353's PsychArray.

**The sentence, at or over the line:** "refused: the father's file and the mother's file read as
first-degree relatives of each other (kinship K over N markers; the published line for first-degree
relatives is 0.177). A father unrelated to the mother cannot read this way. Either one file is not
that parent's own DNA (a sibling of the embryo, a cell of the same embryo, another relative, or a
file with the other parent's DNA mixed in), or the two parents are first-degree relatives." Over
0.354 it reads "as one person in two files, or identical twins" instead. In `om father` it begins
"refused as a candidate father: this file and the mother's file read as".

**Under the line, said in the output:** the kinship, the markers and the line, and that on a cell's
file, which loses alleles, a reading under the line does not show the two are unrelated.

### Wrong files, true pairs, and what is reported

- **K3:** S2 `F1-sibF-D`'s cell and father file (4472412, a trophectoderm biopsy of another embryo
  of D), with the cell's mother D (4472408) loaded as the mother. S2's own row loads no mother, so
  the check cannot read it there, and that row is graded only as unchanged.
- **K4:** `F1-sameF-A`'s cell and father file (4552389, a blastomere of the same embryo), with the
  cell's mother A (4472407) loaded as the mother. The same holds for S2's own row.
- **K8:** `om father` on family A's three cells with `--mother 4472407`, in `flip10-plus-sibcell`
  and `allhet-plus-sibcell`.
- **True pairs:**
  - every couple of GSE148488: the four sperm donor arrays against the eight egg donor arrays, 32
    pairs;
  - S2's four `clean-two` rows, and the 31 open-list rows that load both parents;
  - every `om father` run with `--mother` in which the true father is a candidate;
  - GSE93353 set A's 52 couples, through a scratch copy of the `chip-route` branch with this
    branch's changes applied;
  - set B (114 on the NAS) only if it can be reached.
- **Reported, not bars:**
  - `F1-sibF` and `F1-sameF` with mother A added;
  - S2's rows that already load two files: `F1-sibM-D` (a sibling's cell in the mother's slot),
    `F2-Mflip10`, `F3-Mmixcell30`, `F4-sameF-both`, `F4-sameM-both`, `F4-F-and-rep2asM`, both
    `F4-F-and-reconF-asM` rows, `F1-donorD-M` and `F1-swap`;
  - the cumulus arrays 4552423 and 4552424 against the father;
  - the bend on real cells: every cell of the open list against its own mother and against the
    father, by the same scratch script.

### What is measured, and how

- **The couples, the cumulus arrays and the open-list cells:** read through the parent-slot code by
  a scratch script outside the tree, one pair at a time, on the tesla pool.
- **S2's 53 rows, the four rows above with a mother added, and the 93 open rows:** run with
  `audit/truth/run.ts` on the commit that carries the change.
- **`om father`:**
  - section 2's A and B runs, as they were;
  - the same runs given the cells' mother with `--mother`: family A's runs with 4472407, and each
    B run with its own mother. `matpn` and `B-rebuilt` have no single mother and are not rerun.
- **GSE93353 set A:** `om father` on each couple's cord file, with its father as the candidate and
  `--mother` its mother.
- **The base:** section 1's records (`d6d5018`) and section 2's `om father` runs on `115ef48`.

### Bars

1. **No true pair is refused.** That covers every true pair listed above.
2. **K3 and K4 are refused with the sentence.**
3. **K8:** in both runs, 4552389 is refused with the sentence and not named.
4. **The clean records are unchanged:** the 93 open rows and S2's six clean rows, every field,
   against section 1's base.
5. **Every `om father` run of section 2 that names a true father still names him,** both as it was
   and with `--mother` given.
6. **`npx tsc --noEmit -p .`, `bash scripts/checks.sh` and `bash scripts/release-check.sh` are clean.**

K5 and K6 are out of scope for this item and stay open.

### What withdraws what

- A failure of bar 1, 4 or 5 withdraws the change whole.
- A failure of bar 2 or 3 is recorded, and the kill it names stays open. The change stands if at
  least one of K3, K4 and K8 is refused with the sentence and bars 1, 4, 5 and 6 hold. If none of
  the three is, the change is withdrawn.
- A failure of bar 6 is fixed if it lies in the change's own code, checks or text. If it lies
  anywhere else, the change is withdrawn.

### Section 5, graded after the fact

Written after the measurement; nothing of section 5 above is edited. The change is `33ed0c5`, with
`7233589` moving two import lines away from lines other branches change. Runs on the tesla pool
from a copy of `7233589`. GSE93353 ran on om-dev, in a scratch copy of the `chip-route` branch with
this branch applied.

**The wrong files, against the line of 0.177:**

| kill | pair | kinship | markers | refused |
|---|---|---|---|---|
| K3 | 4472412 (trophectoderm biopsy) against mother D, 4472408 | -0.044 | 638,108 | no |
| K4 | 4552389 (blastomere) against mother A, 4472407 | -0.341 | 601,331 | no |
| K8 | the same pair, in `flip10-` and `allhet-plus-sibcell` with `--mother` | -0.341 | 601,331 | no; named in both |

**Reported, not bars:**

- The pairs read for the report:
  - `F1-sibF` with mother A: -0.305;
  - `F1-sameF` with mother A: -0.691;
  - `F1-sibM-D`, the father against a trophectoderm biopsy of his own child in the mother's slot:
    0.150;
  - `F2-Mflip10`: -0.357;
  - `F3-Mmixcell30`: -0.180;
  - `F1-donorD-M`: -0.283;
  - `F1-swap`: -0.211;
  - the cumulus arrays against the father: -0.196 and -0.547.
- The only S2 rows refused are the three that load one person twice: `F4-sameF-both` and
  `F4-sameM-both` at 0.500, and `F4-F-and-rep2asM` at 0.428. Each is refused with the
  one-person sentence. In `om father` with `--mother`, the mother's own file, where it is a
  candidate, is refused the same way.
- **The bend on real cells.** The 31 cells of the open list against their own parents:
  - against the mother: 26 blastomeres read -1.937 to 0.054 (median -0.266), 4 trophectoderm
    biopsies -0.044 to 0.158, and 1 zygote -0.514;
  - against the father: blastomeres -1.507 to 0.134, trophectoderm biopsies -0.129 to 0.168, and
    the zygote -0.396.
  
  None of the 62 true parent-child pairs reaches 0.177.

Bars:

1. Holds. No true pair is refused:
   - the 32 GSE148488 couples read -0.328 to -0.098;
   - none of S2's four `clean-two` rows or the 31 open rows that load two parents is refused;
   - no true father is refused in the 12 `om father` runs given `--mother`;
   - GSE93353 set A's 52 couples read -0.017 to 0.014, and none is refused. Set B was not reached:
     no route to its files from these hosts was found.
2. Fails. K3 reads -0.044 and K4 -0.341. Neither is refused.
3. Fails. 4552389 is not refused, and it is named in both K8 runs.
4. Fails. Of the 99 clean records, 64 are identical to the base. The other 35 are every clean record
   that loads two parents: the 31 open rows and S2's four `clean-two` rows. They differ in three
   fields and nowhere else. The list of bars applied gains `KING_FIRST_DEGREE` at 0.1768, and the
   methods line counts 149 bars instead of 148. No call, figure or verdict moved, but the bar says
   every field.
5. Holds. All 14 `om father` runs of section 2 give the same outcome and name the same file. Given
   `--mother`, every run that named a true father still names him: 4472397 in `third-person` and
   the three B runs, and `F-blank70`.
6. Not graded on the change: bars 2, 3 and 4 had already fixed the withdrawal. On `7233589`, tsc
   exited 0 and the relatedness, bars, scoreSample and findParent checks passed. On the branch after
   the withdrawal, with this text staged: tsc exit 0, `checks.sh` exit 0 (103 ok), `release-check.sh` exit 0.

The change is withdrawn, by the rule above, twice over: bar 4 failed, and none of K3, K4 and K8 is
refused. Reverted in `915d307`; the diff is kept outside the repo. K3, K4 and K8 stay open.

What the numbers say, after the fact, setting nothing:

- On these arrays, KING-robust reads every amplified cell far under the line, against its own
  parents too. None of the 62 true pairs of a cell and its parent reaches it.
- The drop-in that section 5's table shows (20% drop-in brings a true child to 0.07) is in every
  cell file here.
- K3, K4 and K8 are all cells, so reading the two parents' files against each other with this
  estimator cannot reach them.
- On bulk files it does what it was built for: one person twice reads 0.43 to 0.50, and every
  couple reads near or under 0.
