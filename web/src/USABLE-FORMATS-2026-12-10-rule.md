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

Written after the bars above were committed, which is commit 8943fa5. Not one bar above is edited
here. TWO BARS FAILED, M5 in part and M6 outright, and both failures are recorded as failures.

### The two maps, as built

Both by `tools/build_marker_map.py`, which is committed beside them, from the sources their own
headers name.

    UK Biobank Axiom          Illumina HumanCytoSNP-12 v2.1
    source   GPL28377's published annotation,  the vendor's v2.1 locus manifest,
             Axiom_UKB_WCSG.na35               HumanCytoSNP-12v2-1_L
    bytes    185,452,563                       125,420,079
    sha256   49ee07c8...76720d8                1783cacc...5d0c5f6b
    markers  845,487                           294,602
    placed   845,485                           294,602
    unplaced 2                                 0
    text     29,839,614 bytes                  9,853,327 bytes
    gzipped  7,540,955 bytes                   2,863,462 bytes

The CytoSNP manifest states its own `Loci Count` as 294,602 and the map holds 294,602, which is the
source agreeing with the count written from it.

### M1 provenance. MET

Each map's header carries the source and its URL, the source's byte length and sha256, the columns
read, the source's own build declarations quoted, the counts written, placed, unplaced and
disagreeing, the date, and the command that rebuilds it.

### M2 no chain file. MET, and it replaced the map that did read one

Neither source is a chain file and neither map's positions were lifted. The CytoSNP-12 map the
project had been running with is not shipped: its own header says its places were lifted through
the UCSC hg18ToHg19 chain, which is the licence problem A2 describes. The shipped one is built from
the vendor manifest's own GRCh37 columns.

### M3 the build, from illegal placements. MET for both

                     markers tested   illegal GRCh37   illegal GRCh38
    Axiom            845,131          0 (0.0000%)      6,395 (0.7567%)
    CytoSNP-12       293,874          0 (0.0000%)      1,690 (0.5751%)

The bar was GRCh37 illegal at most 0.1%, and GRCh38 illegal at least ten times that or at least
1,000 where it is zero. Both maps are GRCh37 by a margin of thousands of markers.

### M4 the places agree with an independent source. MET

A real per-sample Axiom export of 825,656 markers, GSM5651087 of GSE186407, streamed through
`reader.lineReader(map)`:

    digest with no map     fe1cc63cd6e99bd1a0d08a64131b00ba5e319bc684556eb680e68626ed604b25
    digest with the map    fe1cc63cd6e99bd1a0d08a64131b00ba5e319bc684556eb680e68626ed604b25
    rows dropped under PLACE_DIFFERS   0 of 825,656

Every marker the export carries, the map places exactly where the export itself places it, on a
file the annotation had no part in producing. The same test on the 17 shipped example arrays, which
come from four GEO series: every one of the 17 digests identical with the map and without it. That
is also bar 1 of FMT-UNIVERSAL-rule.md, which this item had to leave standing.

### M5 a real position-less export is placed. The intensity matrix MET. The calls matrix MET on every clause but one, which FAILED

The Affymetrix calls matrix, GSE186441's real 185-sample genotype call matrix, through the shipped
Axiom map:

    format            matrix of genotype calls, one column per sample
    refusal           185 samples, so the file is refused until one is chosen
    rows placed       836,725
    dropped by name   2, no GRCh37 position in the chip's marker map
    accounted for     836,725 + 2 = 836,727, which is the file's 836,728 lines less its header
    chromosomes       25, all of 1 to 22, X, Y and MT
    unreadable        0
    log ratio         absent on every row, and the column named missing
    allele fraction   absent on every row, and the column named missing
    build             GRCh37, 0 illegal placements of 836,371 against 6,341 under GRCh38

FAILED: the bar required the placed row count to fall in the chip's delivered band of 820,000 to
826,500, and 836,725 is above it. THE BAR IS NOT MOVED. What it caught is worth stating, because it
is a fault in the bar rather than in the map: that band was measured on PER-SAMPLE Axiom exports,
which deliver 825,656 markers, and this is a call matrix, which carries 836,727. A map built from
one per-sample export, which is what the conversion layer's own measurement used, places 825,656 of
them and drops the other 11,071 by name; a map built from the chip's whole published annotation
places them. So the bar rejects the more complete of the two answers, because it applied an export's
band to a matrix. It is recorded as failed and the band is left where it was.

The Illumina raw intensity matrix, GSE39332's real 506-sample intensity file, through the shipped
CytoSNP-12 map:

    format            per-sample raw intensity table
    refusal           506 samples, so the file is refused until one is chosen
    rows placed       294,602, which is all 294,602 of the manifest's loci
    dropped by name   2,879 of the file's 297,481 markers are not in the manifest
    chromosomes       25
    raw A, raw B      finite on every one of the 294,602 rows
    genotype          no-call on every row, and not unreadable
    log ratio         absent on every row, and the column named missing
    allele fraction   absent on every row, and the column named missing
    build             GRCh37, 0 illegal placements of 293,874 against 1,690 under GRCh38

Bars were at least 250,000 loci placed and at least 20 chromosomes. MET. The 2,879 dropped is the
same count the conversion layer's own measurement reported from a map built separately, which is
two routes to the manifest agreeing on which of the file's markers it does not hold.

### M6 the bundle. FAILED on both clauses

    JavaScript emitted at integrate-637      1,518,410 bytes   (gzip 495.62 kB)
    JavaScript emitted after this item       1,528,728 bytes   (gzip 499.53 kB)
    growth                                   +10,318 bytes, +0.68%   (gzip +3.91 kB)

The bar was growth under 5 kB. It is 10,318 bytes, so the bar is NOT MET. Measured with the two call
sites added and `dropped.ts` left unimported, which tree-shakes it out whole, the build emits
1,518,773 bytes: 363 bytes are the call sites and the other 9,955 are that module, nearly all of it
the refusal and run-log strings. Nothing was cut to get under the bar, because shortening a refusal
to pass a size bar is exactly the tuning this project does not do.

The second clause, no chunk over 500 kB, was already failed before this item: the build emits ONE
chunk of 1,518 kB and Vite already warns on it at integrate-637. The clause should not have been
written as a bar for an item that neither causes nor fixes it.

WHAT THE BAR WAS WRITTEN TO TEST IS ESTABLISHED ANYWAY, and it is the part that mattered: the two
maps are 1,140,089 markers, 39.7 MB of text and 10,404,417 bytes gzipped, and they contribute ZERO
bytes to any JavaScript chunk. A search of the built JavaScript for a marker identifier of either
map finds none. Both are served from `dist/chip/` as static files, fetched only when a dropped file's own
format carries no position, which is the same way the 5.4 MB founder panel has always been loaded.

### M7 an absence stays an absence. MET

The two markers the Axiom annotation leaves unplaced are in the map as unplaced, and the real calls
matrix drops them under `reader.NOT_PLACED`, by name, in the run log. Nothing was placed at a guess.

### F1 to F5, the drop box. MET

Held by `web/src/dropped.check.ts`, which runs in `scripts/checks.sh`:

- F1: a complete binary trio becomes ONE sample, named `cohort.bed+bim+fam`.
- F2: every one of the six incomplete shapes names the absent file by stem and extension, and the
  refusal also says what a whole set is.
- F3: a file named `x.bim` holding an Axiom export header is not grouped, is not converted, and is
  passed through as the same `File` object with its format read as `axiom`.
- F4: the rows the page reads back equal `readFileset`'s rows, field for field, on a digest over
  every field but the two part B4 names. ONE THING B4 DID NOT SAY AND SHOULD HAVE: an absent field
  and a null field are one absence, and the digest treats them as one. A plink row spells "no raw
  intensity" as `x: null` and a converted table spells it as no column at all, which reads back as
  `x` undefined. Both say the source carried no raw intensity, which is what downstream reads. A
  null is never treated as equal to a number.
- F5: a set holding three samples is refused with `reader.manySamples`'s own words, and nothing is
  read from it.

### F6 seen in the browser. MET

Run in the headless rig in container 258, against the BUILT page served over HTTP, not against a
development server and not against the code. Three drops, each in its own browser context.

An incomplete set, `cohort.bed` and `cohort.bim`, is one line and no chip:

    [WARN] Not scored: cohort.fam is missing. A plink binary set is cohort.bed, cohort.bim and
           cohort.fam, and a set is read whole or not at all.

The whole set, built from the real GSM5651087 export so the calls are a real array's, is one chip:

    [READ]  cohort.bed+bim+fam: plink binary genotypes, 3 files read as one sample, 825,656 markers
    [PARSE] 825,656 markers, 24 chromosomes
    [CALL]  call rate over all markers 80.6%, het 15.3%, BAF spread at het calls n/a, GRCh37

One card, named `cohort.bed+bim+fam`, reading 825,656 markers, 81%, female. The export those files
were made from has 160,185 no-calls of 825,656, which is a call rate of 80.60%, and 101,838
heterozygotes among 665,471 called, which is 15.30%. So the set read on the page to the same calls
as the export it was built from, at full scale, through the round trip.

A real position-less file, one sample cut out of GSE186441's call matrix, is placed by the map the
page fetched itself:

    [READ]  one-sample-calls.txt: matrix of genotype calls, one column per sample, placed through
            the UK Biobank Axiom marker map: 836,725 markers placed; 2 dropped by name: no GRCh37
            position in the chip's marker map
    [PARSE] 836,725 markers, 25 chromosomes
    [CALL]  call rate over all markers 99.6%, het 16.4%, BAF spread at het calls n/a, GRCh37

Before this item the same file dropped on the same page produced no rows at all.

### What is still not covered, and why

1. THE PAGE GIVES A MAP ONLY TO THE THREE POSITION-LESS FORMATS. Part A4: a format that places
   itself can only lose rows to a map, never gain them, and bar 1 of FMT-UNIVERSAL-rule.md forbids
   that. M4 shows this particular map would not have moved a row on the files measured, which is
   evidence and not a licence: a user's export on another annotation release is the case M4 cannot
   see, and withholding the map there costs nothing.
2. THE CYTOSNP-12 MAP SHIPS BUT THE PAGE CANNOT REACH IT. The page never selects that chip's
   profile, which needs a panel identifier map given per run, so the map is reachable from the
   command line only. Shipping it still removes the chain file from the route and completes the
   pair; putting that chip on the page is a separate item.
3. NO MAP FOR ANY OTHER CHIP, and in particular none for the whole-genome array the summary matrix
   comes from. That file was placed in the conversion layer's own measurement by the platform's
   published table, which is a third source and a third map, and nothing here builds it.
4. NO GRCh38 MAP. R4 of FMT-UNIVERSAL-rule.md stands: a file on another assembly is placed by a map
   of that assembly or refused, never lifted.
5. A PLINK SET IS HELD WHOLE IN MEMORY. `reader.readFileset` reads the binary genotype file by
   offset and cannot take a stream, so the page holds every byte of the set and then every row of
   it. 825,656 markers is comfortable in the rig; a set of several million would need the
   conversion to stream, which is a change to `plink.ts` and not to this module.
6. A CONVERTED SAMPLE READS BACK AS THE WIDE TABLE. The `[PARSE] header resolved` line therefore
   names that shape rather than the format the person dropped, and the `[READ]` line above it names
   what was really dropped. The record is complete across the two lines and confusing in one.
