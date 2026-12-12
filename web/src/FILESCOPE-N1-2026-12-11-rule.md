# Rule N1: a file's scope said and kept on every path (item 3.30)

Written and committed before any code of this change and before any measurement it governs. A bar
that fails withdraws the change, or the part of it the bar names. No bar is moved after a result is
seen.

## 1. What this answers

The page withholds a chromosome a file does not carry readably and says so: `fileScope.notInFile`
names the chromosomes a file holds fewer than half of the chip's markers on, the page does not read
their rows at all, and the card says "THIS FILE IS INCOMPLETE" there (`fileScope.fileReadOf`,
`parentNotice`, `scopeOf`, and `pageSays.dropParentGaps` for a parent's file). That is done only in
`Syngamy.tsx` today. The row runner (`audit/truth/run.ts` through `audit/truth/score-array.ts`) and
the command line read every row and say nothing, so a file cut short reads as a whole one there
(note N1 of `joy-tables/dev/PASS3-S3-files.md`), and after item 3.25 the row runner reads the
1,626 rows left on chromosome 5 of `A-dupconf.none` as a loss of 5 (plan entry 4ao).

## 2. The rule as built

**F1. One function, every path.** The page's steps after a sample is scored move, unchanged, into
one function of `web/src/fileScope.ts`, `sayFileScope`. The page, the row runner and the command line
call it, and none keeps a copy. The statements move in their order, except that the sample's own
notice is set after the mother's reading and the pairing instead of before; neither of those reads a
field the notice sets (`fileScope`, `fileNotices`, `parentScope`, `parentNotIn`), and the self-check
shows the move changes no result.

**F2. The same rows withheld.** Every path leaves out the rows of the chromosomes
`fileScope.notInFile` names for that file, for the sample and for each parent, from every read that
scores, indexes a parent or reads a sibling's calls, as the page does from its first read on. The
chip check reads every row, as on the page. The chromosomes are judged against the counts of the
chip the run was recognised as, after it is recognised.

**F3. The same count of lines not read.** The count the page says ("N lines could not be read as a
marker and were left out") is the reader's own (`LineReader.unread`): lines after the header that
are not a row, less the lines of a repeated id (rule I1 R4). The page uses it in place of its own
count, which is the same definition.

**F4. Said on every surface.** On the page as today. On the row runner, each record carries the
card's notices as a `notices` field, written only when there is one, so a whole file's record is
unchanged; its card line and counted rows are the card's, so they carry the scope. On the command
line, `om origin` prints them with its other alerts. The command line's rows are read in
`cli/om.ts` `readRows`, which another lane owns; F2 for the command line is one call there. If that
region is not granted, the command line is named as not covered, with that reason, and nothing
else of it changes.

## 3. Pass bars

Measured with `audit/truth/run.ts` on the 121 rows of the item 3.25 lists (the saboteur's files,
rebuilt with `mk.py`, and the four column-removed files), against the records of `reader-i1`
(`5999ef6`) in `om-dev:/root/i1/out-final`. Page bars are measured with the browser rig in container
258 on tesla, the same files loaded the same way into a tree at `5999ef6` and a tree at this branch.

**S1. WITHDRAWS THE WHOLE CHANGE.** The eight clean records (A, B, C and D, both setups) are
byte-identical to `reader-i1`'s. And on the page, the cards of `C-clean.both` and `D-clean.none` are
identical between the two trees.

**S2. `A-dupconf.none`.** Its record names chromosome 5 as not read ("THIS FILE IS INCOMPLETE", on
chromosome 5), and nothing is called on 5: no counted or seen-once row, finding, change, segment,
origin or chromosome reading of a gain, a loss or a disturbed state on 5. Otherwise it reads as
`A-clean.none`: the same stage, ploidy, sex, counted rows, seen-once count and both parent verdicts,
and the same card line once the place where it names its scope reads as the clean one's.

**S3. The scope cases.** `A-drop13.both`, `C-drop17.both` and `C-thin10.both` each say the file is
incomplete and name the chromosomes it does not carry (13; 17; for the thinned file every
chromosome it holds under half of), and nothing is called on a chromosome named.
`C-mix-pthin.both`, whose father's file is the thinned one, names the father's file as incomplete
("THE FATHER'S FILE IS INCOMPLETE") and not the sample's, and reads the cell as with no father on
the chromosomes named.

**S4. The page unchanged, and one function.** On the page, the cards of `A-dupconf.none`,
`A-drop13.both`, `C-drop17.both`, `C-thin10.both` and `C-mix-pthin.both` are identical between the
two trees. And each of those records' `notices` field carries the same notice text the page's card
prints for the same file.

**S5. Nothing else moves.** Every other row of the 121 reads the same stage, ploidy, sex, both
parent verdicts, counted rows and seen-once count on this branch as on `reader-i1`, except where its
record now names a chromosome as not read, and then only on that chromosome. A record may gain a
`notices` field and a card line that names its scope; nothing else of it may change.

**S6. The tree.** `npx tsc --noEmit -p .` in `web/`, `bash scripts/checks.sh` and
`bash scripts/release-check.sh` clean, and a self-check in `web/src/fileScope.check.ts` that runs
`sayFileScope` and the page's former inline steps on the same results and finds them equal.
