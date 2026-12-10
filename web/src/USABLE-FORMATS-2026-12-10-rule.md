# Making the new formats usable from the page: the rule, written before the code

Pre-registration, written 2026-12-10 and committed on its own, before a map is built and before a
line of the drop box changes. Every rule, every message shape and every pass bar below is fixed
here. None was chosen on anything a measurement went on to show, and none will be moved to make a
real file pass.

This item completes `web/src/FMT-UNIVERSAL-rule.md`, which left two things undone and said so. Its
own closing section names both: no marker map ships, so the three position-less formats drop every
row; and the page's model is one dropped file to one sample, so a plink set is a command-line input.

## Part A. The marker maps

### A1. What a map is, and what it is not

`platform.MarkerMap` is a table of `marker -> GRCh37 place`, with the place the chip's own files
give alongside it. It is the ONLY route by which a row of a position-less file gets a place, and a
marker the map does not hold is DROPPED BY NAME. That is already how `reader.ts` behaves and this
item does not change it. Nothing here places a marker at zero, at a neighbour's place, at the
file's own place, or at a guess.

A map is PREPARED OFFLINE BY A PERSON from a published annotation, and shipped as a file. It is not
computed by the tool at run time and it is not derived from anything the tool reads.

### A2. NO CHAIN FILE, AND THAT RULES OUT THE MAP IN USE TODAY

`web/src/buildref.ts` records the licence position: the UCSC assembly gap and chromosome length
tables are free for any use, and the UCSC chain files are free for NON-COMMERCIAL USE ONLY, which
cannot be sublicensed under this repository's Apache 2.0 licence. No chain file is read by the tool
and none is read to BUILD a shipped map either. A map lifted through a chain file carries the chain
file's restriction into the map, and shipping it in this repository would relicense what is not
ours to relicense.

The CytoSNP-12 map this project has been running with does exactly that. Its own first line says
so: `the open GSE60909 files' NCBI36 places lifted through the UCSC hg18ToHg19 chain`. So that file
is NOT the one shipped. The shipped CytoSNP-12 map is built from the vendor's own v2.1 locus
manifest, whose GRCh37 chromosome and position columns the manifest publishes directly, and from
nothing else.

This contradicts the instruction that set this item going, which said the existing map was made
from a published annotation. It was not. The instruction's RULE is right and its example is wrong,
and the rule is what is followed.

### A3. Where each map comes from, recorded in the map

Each shipped map opens with comment lines that let a reader rebuild it without asking anyone:

- the chip, spelled as `platform.ChipProfile.NAME` spells it;
- the exact source: its publisher, its URL, its byte length and its sha256;
- the source's own declaration of its genome build, quoted from the source;
- the source columns read, by their own column names;
- the count of markers written, and the count of source rows dropped, with the cause of each drop;
- the date it was built, and the command that built it.

The command is committed beside the map, so "rebuild it" is a command rather than a description.

### A4. How a map is loaded, and the bundle

A map of 800,000 markers is tens of megabytes of text. It is NOT imported by a module: it is a
gzipped file under `web/public`, fetched when a file needs one, which is exactly how the 5.4 MB
founder panel at `panel/founders-gse186441.tsv.gz` is already loaded and parsed into a map of the
same order. The path is a field of the chip profile beside `FOUNDER_PANEL_PATH`, because which map
places a chip's markers is a fact about the chip.

Fetched WHEN A FILE NEEDS ONE, not on every drop, and the test of need is structural: the format the
file's own header resolves to carries no position column. The three position-less formats are the
only ones given a map.

A FORMAT THAT CARRIES ITS OWN POSITION IS NOT GIVEN A MAP ON THE PAGE. Bar 1 of
`FMT-UNIVERSAL-rule.md` is that every format the layer already read reads identically afterwards,
and a map handed to such a format can only change rows the tool already places correctly: a
disagreement between the map's annotation release and the file's becomes a dropped row. The map
earns nothing there and risks the proven path, so it is withheld there.

### A5. The pass bars for the maps

Written before either map was built. Each is structural, or comes from a published count, or from a
number already in the repository before this item.

**M1. PROVENANCE.** Each shipped map's header carries every field of A3, and a reader following it
reproduces the same file. A map whose header does not let a reader re-derive it is not shipped.

**M2. NO CHAIN FILE.** No shipped map's positions passed through a chain file at any point, and the
header states the source they did pass through. Failing this, the map is not shipped at all.

**M3. THE BUILD IS CONFIRMED BY ILLEGAL PLACEMENT, NOT BY THE SOURCE'S HEADER.** For each map, count
the markers that fall in an assembly gap or past a chromosome end, under GRCh37 and under GRCh38
(`ingest.detectBuild`, `buildref.ts`). PASS requires the GRCh37 illegal count to be at most 0.1% of
the markers tested, AND the GRCh38 illegal count to be at least ten times the GRCh37 count, or at
least 1,000 where the GRCh37 count is zero. A map that places markers legally under both builds has
not established its build and is not shipped.

**M4. THE PLACES AGREE WITH AN INDEPENDENT SOURCE.** A map built from a vendor annotation is checked
against a real per-sample export of the same chip, from a GEO series the annotation had no part in,
which carries its own positions. Streamed through `reader.lineReader(map)`, PASS requires ZERO rows
dropped under `reader.PLACE_DIFFERS`, and the digest over every field of every row IDENTICAL to the
digest of the same file read with no map at all. One differing row fails this bar, and a failure is
reported as a failure: it is the one check that can tell a map built on one annotation release from
the release a real file was exported on.

**M5. A REAL POSITION-LESS EXPORT IS PLACED.** The real 185-sample Axiom genotype call matrix of
GSE186441, read through the shipped Axiom map: PASS requires the placed row count to fall inside
the chip's delivered band, `CHIP.MARKERS_MIN` to `CHIP.MARKERS_MAX`, which is 820,000 to 826,500 and
was in the repository before this item; every placed row on one of chromosomes 1 to 22, X, Y, XY or
MT; and placed plus named-drop equal to the file's data line count, so no line is lost in silence.

For the CytoSNP-12 map, the real published 506-sample intensity matrix: PASS requires at least
250,000 of the manifest's 294,602 loci placed, which is the bar `FMT-UNIVERSAL-rule.md` already set
for this file and this is not free to change, and at least 20 distinct chromosomes covered.

**M6. THE BUNDLE DOES NOT GROW.** `npx vite build` before and after this item. PASS requires the sum
of the emitted JavaScript chunk bytes to grow by less than 5 kB, and no chunk to exceed the 500 kB
Vite already warns at. A map reached by a module import fails this bar by three orders of magnitude,
which is the measurement that decides it is fetched instead.

**M7. AN ABSENCE STAYS AN ABSENCE.** A marker the map does not hold is dropped by name
(`reader.NO_PLACE`). A marker the map holds with no GRCh37 place is dropped by name
(`reader.NOT_PLACED`). Neither is placed. Held by reader.ts as it already stands, and this item adds
no path around it.

## Part B. A dropped fileset is one sample

### B1. What changes, and where

Nothing downstream of the drop box changes. The page's model stays one readable per-sample table
per sample, and the two pages keep reading it line by line through `fileLines.eachLine`. One new
module normalises WHAT WAS DROPPED into that model before the pages see it, and it is the only place
that knows a sample can arrive as more than one file.

For a plink set the conversion itself is `reader.readFileset`, called as the command line calls it.
The page does not re-implement it and does not read a `.bed` byte of its own.

### B2. NAMES GROUP, BYTES DECIDE

`FMT-UNIVERSAL-rule.md` fixes that a format is recognised from the bytes and that a file name
decides nothing. That stands. Grouping is a different question from recognition, and a drop box has
nothing but names to answer it with: two samples' `.bed` files dropped together are the same bytes
in every respect that matters and are told apart only by what they are called. So:

1. A dropped file is a CANDIDATE part of a set when its name ends in one of `.bed`, `.bim`, `.fam`,
   `.ped`, `.map`, after a trailing `.gz` is removed, AND `reader.filesetPart` recognises its bytes
   as a part of a plink set. Either test failing, it is an ordinary single file and reads as one.
2. Candidates sharing a stem, the name with that extension and any `.gz` removed, are one group.
3. The set a group is expected to complete is read from the NAMES: the binary trio `.bed .bim .fam`
   where any of those three extensions is present, and the text pair `.ped .map` otherwise. Files of
   the group outside the expected set read as single files, as they did before.
4. A group holding the whole expected set is handed to `reader.readFileset` as one sample. A group
   missing any member is refused, naming what is missing.

The names are read for grouping and for naming the missing file. WHAT EACH PART IS, and whether the
set is a set at all, is still `plink.ts` reading the bytes, which is also what settles the one
ambiguous pair a name cannot settle.

A GZIPPED PART IS INFLATED FROM ITS MAGIC NUMBER, not from its name, the same test
`fileLines.isGzip` already makes, because `fileLines.ts` exists precisely because a gzipped drop
used to fail in silence.

### B3. The message for an incomplete set names the file

A refusal says which file is missing, by the name it would have:

    Not scored: sample.fam is missing. A plink binary set is sample.bed, sample.bim and sample.fam,
    and a set is read whole or not at all.

Built from the stem and the absent extensions, so the person reads back the name they would give the
file. Two missing files are both named. A generic refusal that does not name a file FAILS this item,
which is the whole of what Gap 2 asked for beyond the grouping.

### B4. What the conversion keeps, and the two fields it does not

A converted set is written out as the wide per-sample table `reader.wide` already reads: a marker
column, a chromosome column, a position column, and one column per channel the rows carry, named
`<sample>.<role>` from the role table in `reader.ts`. Read back, every channel is the channel the
source carried and every absence is still an absence, so `log2R` and `baf` stay null on every row of
a plink set and both columns are still named in `missing`.

TWO FIELDS DO NOT SURVIVE THE ROUND TRIP, AND THEY ARE NAMED NOW RATHER THAN DISCOVERED LATER:

1. `TableRow.alleles`, the nucleotide pair, which the wide table has no column for. Read by no
   module of the page: `grep` finds it in `plink.check.ts` and `reader.check.ts` and nowhere else.
   The A and B labels themselves survive, which is what every scoring module reads, and R3 of
   `FMT-UNIVERSAL-rule.md` fixes which nucleotide is which from the pair, not from this field.
2. `rawGenotype` becomes the A/B-space token rather than the nucleotide pair the `.ped` wrote. Read
   once, by `ingest.accumulate`, and only for a row whose genotype was UNREADABLE, to name the
   dialect in a refusal. A plink row is never unreadable, so the counter it feeds is zero either
   way.

Everything else is carried field for field, and bar F4 measures that rather than asserting it.

### B5. Provenance of a converted sample

A converted sample is not a file the person has on disk, and the report must not present it as one.
The converted table's header comment lines name every part the person dropped, each with its own
byte length and sha256, and name the conversion that produced the table. The report's own
`sha256` of the converted table therefore covers a document that names the three source digests, so
a reader holding the original files can still verify the chain end to end.

### B6. The pass bars for the drop box

**F1. ONE SET IS ONE SAMPLE.** Dropping a complete set adds exactly ONE sample to the page. Bar:
samples added equals complete sets plus ungrouped files. Two or three samples from one set fails.

**F2. THE MISSING FILE IS NAMED.** For each of these drops the refusal names exactly the file or
files absent, by stem and extension: `.bed` + `.bim` names `.fam`; `.bed` + `.fam` names `.bim`;
`.bim` + `.fam` names `.bed`; `.bed` alone names `.bim` and `.fam`; `.ped` alone names `.map`;
`.map` alone names `.ped`. A refusal naming no file fails.

**F3. BYTES STILL DECIDE.** A file whose NAME carries a plink extension but whose BYTES are not a
plink part is not grouped and reads as the single file it is. Bar: a file named `x.bim` holding an
Axiom export header reads as an Axiom export, with its own rows, and no refusal is raised about a
missing `x.bed`.

**F4. THE SET'S ROWS ARE `readFileset`'S ROWS.** Bar: the rows the page profiles from a set equal,
field for field, the rows `readFileset` gives for the same bytes, excepting only the two fields B4
names. Measured as a digest over every other field, taken on both sides, and the two digests must
be equal.

**F5. A SET HOLDING MORE THAN ONE SAMPLE IS REFUSED BY NAME.** Exactly as a single file holding
several is (`reader.manySamples`), and with the same message. The page does not read the first
sample of a set and does not choose for the person.

**F6. SEEN IN THE BROWSER.** A complete set and an incomplete set are both dropped on the real page
in the headless rig, and what the page says is read off the screen rather than off the code. The
incomplete set's refusal naming the missing file by name is read there, not only in a self-check.

## What would make me withdraw a piece of this

1. Any row of any format the layer read before this item reading differently after it. The maps are
   withheld from the formats that place themselves for this reason, and a measurement showing a
   moved row anywhere is a withdrawal, not a note.
2. A shipped map whose positions passed through a chain file, or whose header does not say where
   they did pass through.
3. A marker placed anywhere other than where its map puts it: at a default, at zero, at the file's
   own place after the map disagreed, or at a neighbour's.
4. A fileset recognised as a set from names alone, with no byte of it read.
5. An incomplete set refused without naming the file that is missing.
6. A converted sample presented in a report as a file the person has, with a digest belonging to
   nothing they dropped.

## What it did, graded after the fact

Written after the bars above were committed. This section records results and does not edit a bar.

(to be filled in by the measurement)
