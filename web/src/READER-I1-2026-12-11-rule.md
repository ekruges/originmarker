# The reader never reads a value it cannot parse as something else: rule I1, written before it is built

Pre-registration, 11 December 2026, branch `reader-i1`, cut from main `d6d5018`. This file is
committed alone, before a line of the reader changes and before any measurement it governs. Every
rule, every share and every pass bar is fixed here. The two shares the rule needs are not chosen:
each is measured on the clean public files by the method in section 4, and written down before the
code that reads it exists. Nothing below is moved to make a case pass. A bar that fails is recorded,
and the change is withdrawn or that part dropped, never adjusted.

## 1. What this answers

Item 3.25 of the closing list, the owner's words on 11 December: "take any file must be true, and
fail loudly is a high priority without loss of any." The bar that follows: **no file that can be read
correctly is refused, and no correct call is lost.** A value in a form that can be read without
ambiguity is read. Only what truly cannot be read is refused, and the refusal names the true cause.

The six faults it closes were found on 2 December (`joy-tables/dev/PASS3-S3-files.md`) and all six
still happen on `d6d5018` (closing plan, entry 4al): K1 X and Y written `23` and `24`, K2 rows written
twice with equal values, K3 marker ids repeated with conflicting values, K4 genotypes in lower case or
as `A/B` or `0/1`, K5 an empty BAF column or decimal commas, K6 quoted fields, quoted text cells and
lower-case marker ids in the father's file. With them, lower-case `x` and `y`.

## 2. Rule I1 as written on 2 December

"The reader never reads a value it cannot parse as something else. (a) Chromosome names are mapped as
one set (1 to 22, 23 and X, 24 and Y, 25 and XY, 26 and MT, any letter case, with or without `chr`);
a name outside it is counted and said. (b) A marker id that repeats: equal rows count once;
conflicting rows are left out; both are counted on the card; a file where they pass a share of its
markers is refused with that cause, the share measured on the public files first (their own repeat
rate), not chosen. (c) A genotype, intensity or BAF value in a form the reader does not know is never
taken as a no-call or a zero in silence: known forms are normalised (letter case, a separator between
the two alleles), and where a required column cannot be read on more than the share of rows the clean
public files leave unread, the file is refused and the column is named. (d) A refusal names the true
cause: quoting is removed before columns are looked for."

Added on 11 December, from the owner's bar: decimal commas, `0/1` and `A/B` genotype forms, lower-case
genotypes, lower-case `x` and `y`, quoted fields, quoted text cells and lower-case marker ids can all
be read without ambiguity, so they are READ, not refused. An empty BAF column cannot be read: the file
is read on what it does carry, says loudly which channel is missing and what that withholds, and the
column is never treated as values.

## 3. The rule as built

Every part is applied in ONE place, the cell and row helpers of `web/src/ingest.ts`, which every
format of `web/src/reader.ts` calls, so no read path can apply it differently from another.

**R1. Quoting first.** A cell in double quotes is unquoted before any column is looked for and
before any value is read, in the header and in every row: inside the quotes a delimiter is part of
the cell and `""` is one quote mark (RFC 4180). A line with no quote mark is split exactly as today.

**R2. Chromosome names, one set.** After the cell is trimmed and a leading `chr` of any case is
removed: `1` to `22` stay; `X`, `x` and `23` read `X`; `Y`, `y` and `24` read `Y`; `XY`, `xy` and
`25` read `XY`; `MT`, `mt`, `M`, `m` and `26` read `MT`. A name outside the set is kept as the file
wrote it, as today (no reading counts a chromosome it does not know), and it is counted by name and
said on the card. It is not a cause of refusal: a row on an unplaced contig or on chromosome `0` is a
real row of a real export, and rule I1 (a) counts and says it. Where a file is refused by the chip
check, the count of names outside the set is among the causes the refusal names. `XY` is not folded
into `X`: the rule maps 25 and XY as one name, and nothing more.

**R3. Marker ids.** An id that is one of the known id families written in another letter case, `AX-`,
`Affx-`, `rs`, `exm` or `kgp` followed by digits only, is read in that family's own case (`ax-123`
reads `AX-123`). Any other id is read exactly as written. Only the prefix's case is restored, and only
where the rest is digits, because there no two markers can differ by case alone.

**R4. Repeated marker ids.** Each row's values after R1 to R5 (chromosome, position, genotype, BAF,
log R, copy number, the best-probeset flag, and the raw intensities where a format carries them) are
its signature. A marker id seen a second time with an EQUAL signature is read once and counted. A
marker id seen again with a DIFFERENT signature is CONFLICTING: every row of that id is left out, on
every read path, and counted. Both counts are said on the card. A file whose conflicting ids pass the
share `L_rep` of its distinct marker ids is refused, and the refusal names repeated ids with
different values as the cause and gives their count. Equal repeats are never a cause of refusal: a
row written twice with the same values is read without ambiguity, so refusing it would refuse a file
that can be read correctly.

**R5. Values.** Every genotype, BAF, log R and copy-number cell is one of three things, and only
three. (The `normalized_intensity` column of some exports is the log R column under another name.
Raw allele intensities, `X Raw` or `Signal A`, are not touched: a comma there can be a digit-group
separator, so it is not read as a decimal comma.)
- READ, in a known form, normalised. Genotypes: `AA`, `AB`, `BA`, `BB` in any letter case, with or
  without one `/` or `|` between the two letters; `0`, `1`, `2` (Axiom's numeric call codes);
  `0/0`, `0/1`, `1/0`, `1/1` with `/` or `|` (the count of the second allele, as the numeric codes
  are, and as the VCF reader already reads them). Numbers: a decimal number with an optional sign
  and exponent, with a decimal point, or with a decimal comma where the cell holds one comma, digits
  after it and no point (the cells these columns hold are under 1,000, so a comma there cannot be a
  digit-group separator).
- NO VALUE, in a known spelling of absence, which is what it is read as: for genotypes an empty cell
  and the no-call tokens `NC`, `--`, `---`, `NoCall`, `?`, `.`, `-1`, `./.`, `.|.` in any letter case;
  for numbers an empty cell, `NaN`, `NA`, `N/A`, `null`, `None`, `-`, `.`, and an infinity (`inf`,
  `Infinity`, signed), any letter case.
- UNKNOWN, anything else. An unknown cell is never a no-call or a zero in silence: it is left out
  (no call, no number), counted by column with the first three forms quoted, and said on the card.
  A genotype that is a nucleotide pair stays unknown, as today, because which nucleotide is allele A
  is a per-marker convention a single file cannot settle.

Of the four required columns, the genotype is the one whose values (c) is about. Where the genotype
cells in an unknown form pass the share `L_gt` of the file's rows, the file is refused, and the
refusal names the genotype column, the share and the forms (a nucleotide-pair file keeps today's
sentence, which says why nucleotides cannot be assigned per file). The chromosome is governed by R2.
The marker id and the position keep the rule they have today: a row with no readable id or position
is a line not read, counted and said by `fileScope.incompleteNotice`.

**R6. An empty signal column.** A BAF or log R column that the header names and that yields a
readable number on NO row is read as ABSENT: it is named among the missing columns as a column the
header lacks would be, none of its cells is read as a value, and the card says which channel is
absent and what readings it withholds. The file is not refused for it: it is read on what it carries.

**R7. Said, on every surface the path has.** On the page, the reader's counts become notices on the
sample's result (`fileNotices`), which the card, the report and the changes table already print,
and a parent's file's notices join the sample's card. On the row runner, each record carries a
`reader` field naming what the reader said of the sample and of each parent file, written ONLY when
there is something to say, so a clean file's record is unchanged. On the command line, each file's
notices are written to standard error as the file is read.

**R8. Every read path.** The page (sample and parents, Germline, the drop box), the command line and
the row runner read through `reader.lineReader` or `reader.readLines`, so R1 to R6 hold on all of them
from one change. Plink chromosome codes are read through the same R2 function. The Python package
`originmarker/origin.py` has its own sample reader (`read_samples`); it is brought to the same rule or
it is named in the report as not covered, with the reason.

## 4. The two shares, measured before they are used

The corpus is every clean public array this project holds, fixed now: the 135 public arrays in
`/root/om-data/arrays` on om-dev (GSE148488), and the 17 public example files shipped in
`web/public/examples`. No
path containing `sealed` or `exposed` is read. The measurement file lists each file with its sha256.

Each file is read through the reader built under R1 to R6, with no refusal wired, and five counts are
taken: conflicting ids over distinct ids; equal repeated rows over rows; genotype cells in an unknown
form over rows; rows naming a chromosome outside the set over rows; and BAF and log R cells in an
unknown form over rows. `L_rep` and `L_gt` are the LARGEST value of the first and the third over the
corpus; the others are recorded and govern nothing. Where that largest value is zero, the line is
zero: one conflicting id, or one genotype in an unknown form, past what any clean public file carries
refuses the file. That is the rule as written, not a choice made here, and
it is what the clean files say they carry. The measurement is committed with the shares in
`web/src/READER-I1-2026-12-11-shares.txt` before the refusal code reads them.

## 5. Pass bars

Measured with `audit/truth/run.ts` on the saboteur's own files (rebuilt on om-dev from the public
bases with `mk.py`, which is deterministic), against the clean file of the same cell and setup. "Reads
as clean" means the same stage and ploidy, sex, counted rows, seen-once count, card line, and both
parent verdicts.

**B1. WITHDRAWS THE WHOLE CHANGE.** Every clean base (A, B, C and D, both setups, eight records) reads
the same whole record on `reader-i1` as on `d6d5018`, byte for byte. And `node src/reader.check.ts`
still finds every shipped example's rows equal to `parseRow`'s. One differing clean record and nothing
of this change lands.

**B2. WITHDRAWS THE PART THAT CAUSED IT.** Every abused row of `list-r1.tsv` and `list-r2.tsv` that
reads as clean on `d6d5018` still reads as clean on `reader-i1`. The set is taken from the `d6d5018`
records before any code changes, and listed with its count.

**B3. K1 and its controls.** `A-num2324`, `B-num2324` and `D-num2324` in both setups, `C-num2324`,
`B-x23` and `B-y24` in both setups: each reads as clean.

**B4. Lower-case `x` and `y`.** `B-lowerxy` reads as clean, and its card line again ends "and the sex
chromosomes".

**B5. K2.** `D-dupeq17` reads as clean, and its record says how many ids repeat with equal values.

**B6. K3.** `D-dupconf17`, `D-dupconf5`, `C-dupconf17`, and `A-dupconf` in both setups: where the
conflicting share passes `L_rep`, refused with repeated ids with different values named as the cause
and counted; otherwise read with those ids left out and counted, and every counted row on a
chromosome with no left-out id as clean.

**B7. K4.** `A-gtlower` in both setups, `A-gtslash`, `A-gtvcf`, `C-gtlower`, `C-gtslash`, `C-gtvcf` and
`D-gtlower`: each reads as clean.

**B8. K5, decimal commas.** `A-deccomma`, `C-deccomma` and `D-deccomma`, both setups: each reads as
clean.

**B9. K5, an empty column.** `C-bafempty` and `D-bafempty`, both setups, read as the same file with
the BAF column removed from it (`C-nobaf`, `D-nobaf`, built for this bar), and the record names the
BAF channel as absent. The same for `C-lrrempty` and `D-lrrempty` against `C-nolrr` and `D-nolrr`.
What the file with the column removed itself prints is the tool's reading of a file without that
channel; this bar does not judge it, and where it is wrong that is reported as its own finding.

**B10. K6.** `C-quoteall` and `C-quotestr` read as `C-clean`, and `C-mix-pidlow` (the father's ids in
lower case) as `C-clean.both`.

**B11. True causes.** Self-checks, each a constructed file: a quoted header lacking a column is
refused naming that column and no other; genotypes in an unknown form past `L_gt` are refused naming
the genotype column and quoting the forms; conflicting ids past `L_rep` are refused naming repeated
ids; an empty BAF column is named as absent and read on the rest. And the same file read through
`readLines` and streamed through `lineReader` gives the same rows.

**B12. Every path.** The page, the command line and the row runner reach R1 to R6 through the one
reader, shown by the code: each calls `lineReader` or `readLines`. The Python reader is covered or
named as not covered.

**B13. The tree.** `npx tsc --noEmit -p .` in `web/`, `bash scripts/checks.sh` and
`bash scripts/release-check.sh` clean. The scorecard on the merged tree of all lanes, run by the
owner, is identical; a scorecard difference this change caused withdraws it, as B1 does.
