# Rule C: the reader names a file's true cause (item 3.26b)

Written and committed before any code of this change and before any measurement it governs. A bar
that fails withdraws the change, or the part of it the bar names. No bar is moved after a result is
seen.

## 1. What this answers

Plan entry 4an measured, on main `d6d5018`, refusals that give a cause the file does not have: a
binary file or a GenePix file told it has no marker id column; `SNPID` not read as the marker id; a
genotype column named after its sample read as no genotype column; dotted role names
(`X.B.Allele.Freq`) read as no B allele fraction and no log R ratio; a CN5 file whose comment block
outruns the 200-line header scan told three columns are missing; a Final Report with no allele
columns read as a calls matrix of six samples; and a raw-intensity file with no genotype calls
printing "call rate 0.00%" and exiting 0.

## 2. The rule as built

**C1. `SNPID` is a spelling of the marker id** (`platform.COLUMN_NAMES`), as a birdseed export
writes it.

**C2. A genotype column named after its sample.** In a header the reader does not otherwise
resolve, a column that names no known column and is followed directly by a B allele fraction column
and a log R ratio column (either order, each in a known spelling) is that sample's genotype column,
and the three are one sample of a wide table: GSE93353's `Placenta_P030 | B_Allele_Freq | Log_R_Ratio`.

**C3. Dotted role names.** In a wide table's sample groups, a role written with dots for its spaces
(`B.Allele.Freq`, `Log.R.Ratio`, `X.Raw`, as R writes column names) is that role.

**C4. The header scan** (`platform.unreadableLines`) reads up to 200 lines that are not comment
lines (`#`), rather than the first 200 lines.

**C5. Channels are not samples.** A calls matrix is a marker column and sample columns only. A header
whose other columns include a column of another kind (sample id or name, GC score, theta, R, X, Y, a
B allele fraction, log R ratio, genotype, chromosome or position column, in any known spelling) is
not a calls matrix.

**C6. Files the reader knows and does not read, named from their own bytes** (`platform.fileKind`,
given the file's first line and its header line):
- first bytes `IDAT`: an Illumina IDAT file;
- first bytes 59 then 1, the Affymetrix Command Console format, named with the data type its own
  header states: an intensity type is a CEL file, any other an analysis result (the CHP family:
  CHP, CNCHP, CYCHP);
- the first four bytes the little-endian integer 64: a binary CEL file (GCOS); 65: a binary CHP file
  (GCOS); a first line `[CEL]`: a text CEL file;
- a first line `ATF` and a version (Axon Text Format) whose header states `GenePix Results`: a
  GenePix Results file of a two-colour scan;
- a header with a copy-number state column and a log2 ratio column and no genotype column: a
  copy-number result export (CN5, CNCHP);
- a Final Report header (`SNP Name` with `Sample ID` or `Sample Name`) with no `Allele1` column: a
  Final Report exported without its genotype columns.

Each is refused with what the file is, the channel it lacks (for the copy-number export and the
GenePix file, the allele channel: no genotype call and no B allele fraction) and what reading it
needs. A file none of these name is refused as before.

**C7. A raw-intensity table with no genotype column** (the reader's `intensity-matrix`) is refused
naming the absent genotype channel (`LineReader.refusal`), wherever it is read.

**C8. One text on every surface.** The page (`Syngamy.tsx` and `Germline.tsx` through
`LineReader.unreadable`, the dropped-file pre-read through `LineReader.refusal`), the row runner and
the command line (through `platform.unreadableLines` and `LineReader.refusal`) give the same text;
none composes its own. The command line's call sites, in a region another lane owns, are unchanged.

## 3. Pass bars

On this branch against the base, `reader-2` at the item 3.30 commit (`f28a10e`). The real files are
the bytes entry 4an measured, in container 258 at `/work/anyfile/data`. Command line: `om stage`.
Page: the measurement lane's page driver against a build of each tree.

**T1. WITHDRAWS THE WHOLE CHANGE. Nothing read today changes.** (a) Each of the 152 files of the item
3.25 share measurement (the 135 public arrays of GSE148488 and the 17 shipped examples) reads through
`readLines` to the same rows, format, samples, missing columns, dropped lines, refusal and reader
notes on both trees. (b) The 121 rows of the item 3.25 lists give byte-identical `run.ts` records on
both trees. (c) On the command line, the measurement lane's files that read today (the Axiom cell
`GSM4552364`, the GSE186407 export `GSM5651087_01...CEL.probes.txt.gz`) print the same output on
both trees.

**Per item, on its real file, on the command line and the page.** Each refusal below must also not
contain any cause it gave before that the file does not have.

**T2. `SNPID`** (`GSM463197...birdseed-v2.chp.txt.gz`): no "no marker id column"; the refusal names
the missing chromosome and position columns and the founder panel's share of its ids.

**T3. The sample-named genotype column.** `c93353b1_s1.txt.gz`: refused as not the proven chip,
naming no missing genotype, B allele fraction or log R ratio column; read directly, its rows carry a
genotype read in AB space, a B allele fraction and a log R ratio. `h93353b1_head3000.txt.gz`: refused
as holding more than one sample.

**T4. Dotted roles** (`c93353v11_s1.txt.gz`): refused as not the proven chip, naming no missing B
allele fraction or log R ratio column; read directly, its rows carry both.

**T5. GenePix** (`GSM1941754_F1_02a.gpr.gz`, quoted header): refused as a GenePix Results file,
naming the missing allele channel; no "no marker id column".

**T6. CN5** (`GSM463197...CN5.CNCHP.txt.gz`, 259 comment lines): refused as a copy-number result
export, naming the missing allele channel; the command line no longer names three missing columns.

**T7. Final Report without allele columns** (`c33522fr_s1.txt.gz`, `c33522fr_A01E.txt.gz`): refused
naming the missing genotype columns; not "the file holds 6 samples".

**T8. Binaries.** `GSM2451742...idat.gz`, `GSM5651087...CEL.gz` and `GSM233256.CHP.gz`: each refused
naming what it is (IDAT, CEL, CHP) and what reading it needs; no "no marker id column". No CYCHP file
is on disk, and none is fetched: the Command Console branch that would name one is checked on the
real CEL file's header and on a constructed header, and the report says so.

**T9. Raw intensity with no calls.** `c39332v21_s1.txt.gz` with the shipped CytoSNP-12 map
(`--marker-map`, `--chip cytosnp12`): exits non-zero naming the absent genotype channel, not "call
rate 0.00%". `c25925_s1.txt.gz`: refused naming the absent genotype channel.

**T10. The tree.** `npx tsc --noEmit -p .` in `web/`, `bash scripts/checks.sh` and
`bash scripts/release-check.sh` clean, with a self-check in `web/src/reader.check.ts` for C1 to C7.
