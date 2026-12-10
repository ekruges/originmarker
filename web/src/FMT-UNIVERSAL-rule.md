# The universal conversion layer: the rule, written before the code

Pre-registration, written 2026-12-09 and committed on its own, before the readers exist. Every
discrimination rule, every channel declaration and every pass bar below is fixed here. None was
chosen on anything a reader went on to find on real data, and none will be moved to make a real
file pass.

## What this layer is for

One internal table, `ingest.ProbeRow` with the extras `reader.TableRow` already adds, reached from
every major public SNP-array format. A format is recognised FROM THE BYTES: a header line, a
comment line the file itself writes, or a magic number. A file name, a suffix and a claim made by
whoever loaded it decide nothing.

The invariant that makes it a conversion rather than an estimate: a channel the source carries is
carried over unchanged, and a channel the source does not carry is recorded as an ABSENCE. No
channel is defaulted, zeroed, interpolated or derived from another channel. A format that carries
genotypes and no intensity declares it, and the copy-number code then refuses on the absence
rather than reading a number nothing measured.

## The formats, and which channels each one carries

`present` means the source writes that channel itself. `absent` means it does not, and the rows say
so with null.

| format | genotype | b allele fraction | log ratio | raw allele intensity | position |
| --- | --- | --- | --- | --- | --- |
| Axiom per-sample export (`axiom`) | present | where the export has it | where the export has it | absent | present |
| Illumina final report (`final-report`) | present | where the export has it | where the export has it | absent | where the export has it |
| Illumina wide genotype table (`table`) | present | where the export has it | where the export has it | absent | present |
| Illumina raw intensity matrix (`intensity-matrix`) | absent | ABSENT | ABSENT | present | absent |
| Affymetrix calls matrix (`calls-matrix`) | present | ABSENT | ABSENT | absent | absent |
| Affymetrix summary matrix (`summary-matrix`) | present | ABSENT | ABSENT | present | absent |
| variant call format (`vcf`) | present | where the format fields carry it | where the format fields carry it | absent | present |
| plink binary trio (`plink-bed`) | present | ABSENT | ABSENT | absent | present |
| plink text pair (`plink-ped`) | present | ABSENT | ABSENT | absent | present |

A capitalised ABSENT is a channel the format STRUCTURALLY cannot carry, so a file of that format
never carries it whatever its header says. The lower-case cases depend on the columns the export
was written with, and the reader names each one it did not find.

Where `position` is absent the file carries marker identifiers only, and a row is placed by the
marker map of a chip the tool is proven on (`platform.MarkerMap`) or it is dropped by name. Nothing
is placed by guessing.

## R1. Calls against confidences, the one discrimination that is not structural

An Affymetrix calls matrix and its confidences matrix have IDENTICAL headers: a marker column and
one column per sample. Read as genotypes a confidences matrix calls every marker a no-call, which
looks like a failed array rather than the wrong file.

The rule, fixed here. Over the first 20 data rows, take every non-empty cell outside the marker
column:

1. If every one of them parses as a finite number and at least one is not one of -1, 0, 1 and 2,
   the file is a confidences matrix.
2. Otherwise, if every one of them is a token the genotype table reads, the file is a calls matrix.
3. Otherwise the header is not recognised as either, and the reader says so.

20 rows, not the whole file, because the reader is streaming and must choose a parser before it has
seen the file.

THE CEILING THIS RULE HAS, STATED NOW. A confidences matrix whose every value in the first 20 rows
is printed as an integer in that set is read as calls. Nothing in the bytes separates those two
files and no amount of reading further separates them either.

A confidences matrix is REFUSED by name rather than read. Nothing downstream of the reader reads a
per-call confidence: `TableRow.quality` is written by two readers and read by no module in the
repository. Carrying it would be decoration, and refusing the file by name is what tells a reader
they loaded the wrong one of the pair.

## R2. How a wide per-sample table is split into samples

Three real published shapes are one shape: a marker column, then one group of columns per sample,
each column named `<sample><separator><role>`. The separator is a dot or a space. The role is an
exact match, after lower-casing, against the fixed table in the code. A column matching no role is
not a sample column and is ignored.

- Samples are the distinct prefixes, in order of first appearance.
- The rows are the FIRST sample's. Every other sample is named, never read as the first, so
  `reader.manySamples` refuses the file and the caller chooses which sample is the cell. Which
  sample is which is not the reader's to decide.
- A role present for the first sample and absent for another changes nothing: the rows are the
  first sample's and only its own columns are read.

## R3. Which nucleotide is allele A, for the formats that name nucleotides

Allele A is the alphabetically earlier of the marker's two named alleles and allele B the other.
A < C < G < T, and any other token sorts after those by plain string order.

Three reasons this is the rule and not a lookup:

1. The informativity logic is invariant under a consistent A and B relabel, which `ingest.ts`
   records. What breaks a run is two files of the one run disagreeing, not the labels themselves.
2. Alphabetical order does not depend on the order the file lists the alleles in, so two files that
   see the same two alleles at a marker agree without having to be read together.
3. It needs no manifest, no strand file and no pooling across the run, so it works on one file.

A marker the file names only one allele for is DROPPED BY NAME. A single named allele cannot be
assigned consistently with another file that names two, so carrying it is exactly the silent
disagreement this rule exists to prevent.

THE CEILING, STATED NOW. At a marker where two files of one run name different allele pairs, which
is a site with three alleles across the run, the two files can disagree about which nucleotide is
allele A. This layer does not repair that and does not detect it from one file.

## R4. Genome build

Three sources of the build, in this order, and they are recorded rather than reconciled:

1. What the file says about itself. An Affymetrix export writes `#%genome-version-ucsc` and
   `#%genome-version-ncbi` comment lines; a variant call file writes a reference line. These are
   read and recorded.
2. What the positions say, from `ingest.detectBuild`, which counts positions that fall in an
   assembly gap or past a chromosome end. That is unchanged and stays the decisive test, because a
   file can say anything and a position cannot sit in a gap.
3. Nothing. A file carrying no positions has no build until a marker map places it, and the map's
   build is then the row's build.

A run whose files are not all one build is REFUSED, with both builds named, by the same shape
`platform.mixedChips` already refuses a run mixing two chips. A declared build that contradicts the
detected one is reported as a contradiction and the DETECTED one is the row's build.

NO LIFTOVER IS PERFORMED AND NO CHAIN FILE IS READ. `web/src/buildref.ts` records why: the assembly
gap and chromosome length tables are free for any use, and the chain files are free for
non-commercial use only, which cannot be sublicensed under this repository's licence. That rule is
older than this item and this item does not break it. The route for a file on an older assembly is
the one the proven second chip already takes: a marker map given with the run places its markers on
the current build.

## R5. The one conversion that is NOT in this layer, and why

Raw X and Y intensities are NOT converted to a b allele fraction and a log ratio here.

The transform itself is standard. The cluster centres it needs are not in the file. They come from
a vendor cluster file this project does not have, or they are estimated from a cohort. Estimated
from a cohort, the b allele fraction a marker gets depends on WHICH OTHER SAMPLES SIT IN THE FILE,
so the same array converted beside different company gives different numbers. That is not a
property of the file being converted, and a conversion layer that produced it would break the one
invariant this whole item rests on.

So a raw intensity matrix declares no b allele fraction and no log ratio, and the copy-number code
refuses on that absence. The X and Y the file wrote are carried through unchanged, together with
the one reparametrisation that adds nothing and loses nothing:

    theta = (2 / pi) * atan2(Y, X)        R = X + Y

Both are invertible given either one and a scale, both are per-row, and an Illumina final report
publishes them beside the b allele fraction and the log ratio already, which is why they are part
of this table rather than an invention of it. Estimating per-marker cluster centres from a cohort
is a MEASUREMENT with its own pre-registration and its own pass bar, and it is a separate item.

## The pass bars for the real files

Written before any real file was run through any reader built for this item. Each bar is structural
or comes from a published count, never from a number read off the file first.

1. REGRESSION, AND IT IS THE FIRST BAR. Every format the layer already read before this item reads
   identically after it: the shipped Axiom examples row for row against `ingest.parseRow`, and the
   final report, wide table and variant call format tables of `reader.check.ts` row for row. A
   single changed row fails the item.

2. Affymetrix calls matrix, on the real Axiom genotype call matrix of the published series the
   shipped founder panel is built from. Bars: the format reads as `calls-matrix`, not as something
   else; more than one sample is named, so the file is refused for ambiguity; the first sample's row
   count falls in the chip's delivered band, `CHIP.MARKERS_MIN` to `CHIP.MARKERS_MAX`, which is
   820,000 to 826,500 and was in the repository before this item; no row carries an unreadable
   genotype; every row carries a null log ratio and a null b allele fraction; the reader names both
   of those columns missing.

3. Illumina raw intensity matrix, on the real published 506-sample intensity file of a chip this
   tool profiles. Bars: the format reads as `intensity-matrix`; the number of samples named equals
   half the number of columns after the marker column; every row carries a finite X and a finite Y;
   every row carries a null log ratio, a null b allele fraction and a no-call genotype, because the
   file carries no calls; with the published locus manifest as a marker map, the placed rows cover
   at least 20 distinct chromosomes and number at least 250,000 of the manifest's 294,602 loci.

4. Affymetrix summary matrix, on the real published whole-genome array summary export. Bars: the
   format reads as `summary-matrix`; the build the file declares in its own comment lines is
   recorded; the number of samples named equals the number of column groups; no row carries an
   unreadable genotype; every row carries a finite raw A and raw B signal; every row carries a null
   log ratio and a null b allele fraction.

5. Plink. Bars: a binary trio and a text pair holding the same genotypes convert to the same rows;
   a marker naming one allele is dropped by name and counted; every row carries a null log ratio
   and a null b allele fraction; the reader names both of those columns missing. A sample-major
   binary file is refused by name rather than read transposed.

6. A real final report of a non-Axiom chip, as the control on the formats this item does not
   change: the rows it gives are identical before and after the item.

## What would make me withdraw a reader

1. Any row of any format the layer read before this item reading differently after it.
2. A channel appearing on a row whose source does not carry it, from any default, zero or
   derivation.
3. A format recognised from a file name, a suffix or a caller's claim rather than from the bytes.
4. Two files of one run silently disagreeing about which nucleotide is allele A, or about the
   build.
