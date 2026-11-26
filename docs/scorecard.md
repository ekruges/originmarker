# Reproducing the scorecard

The scorecard is the table of numbers each release is checked against. You can make it yourself
from public data with one command, and check that you get the same numbers we committed.

> **Research use only.** Not a clinical diagnostic.

## The command

From a checkout of the repository:

```sh
scripts/scorecard.sh <data folder> <out folder>
```

It needs node 22 or later and python 3.8 or later, and nothing else to install. It does four
things:

1. **Fetches the data** into the data folder. Files already there are checked and kept, so a
   second run downloads nothing.
2. **Rebuilds the father** of the series from his eight pronuclei with `om reconstruct`, the way a
   laboratory with only the embryos would.
3. **Runs the suite**: 30 jobs, each the shipped scoring code (`web/src/scoreSample.ts`) on real
   arrays.
4. **Writes the scorecard** to the out folder and compares it with the committed one.

Set `OM_JOBS` to choose how many jobs run at once (default 2). The outputs are the same whatever
`OM_JOBS` is.

**Time and memory, measured** on a 6-core desktop processor (Intel i7-8700T) shared with other work:

- The rebuild of the father runs alone: about 2 minutes 15 seconds, at most 3.5 GB.
- The 30 jobs take about 3.1 hours of processor time together. The longest single job takes about
  10 to 20 minutes. Each job holds at most 3.0 GB.
- So with the default of 2 at once, plan on about 1 hour 40 minutes and 8 GB of memory. With
  `OM_JOBS=1`, about 3 hours 15 minutes and 4 GB. Each extra job at once needs 3 GB more.
- Disk: the data takes 2.6 GB; the out folder takes about 15 MB.

The steps can also be run one at a time: `scripts/scorecard.sh prepare|jobs|run|score <data
folder> <out folder>`. `jobs` writes the 30 jobs to `<out folder>/jobs.txt`, one shell command a
line, for anyone who wants to run them on their own scheduler.

## The data

All of it is public: GEO series GSE148488 (Zuccaro et al., Cell 2020), 135 SNP array files of
human embryos, pronuclei and the egg and sperm donors, plus the series matrix that says which
donors are the parents of each embryo. 136 files, 2,636,587,491 bytes (2.6 GB).

`audit/validate/public-arrays.tsv` lists every file with its address on GEO, its size and its
sha256 checksum. The fetch (`audit/validate/fetch_public.py`) takes one file at a time, resumes a
partial download, and stops if a checksum does not match. If GEO refuses a request, the fetch
prints the address: download that file in a browser into the data folder and run the command
again.

The repository already holds the other two inputs: Table S3 of the same paper, which gives each
cell's karyotype chromosome by chromosome (`audit/zuccaro-table-s3.tsv`), and the founder panel
the tool ships (`web/public/panel/founders-gse186441.tsv.gz`).

## What the table means

The command writes `scorecard.json` (the format earlier releases used), and the same numbers as a
table in `scorecard.md` and `scorecard.tsv`. Each row is one line of the scorecard: what it
measures, the count found, the count it is out of, and the share. "of" is empty where the
scorecard holds no count to divide by.

The lines come in four groups:

- **invariance**: each of the 31 cells of Table S3 is scored as read, with its rows in another
  order, with the two alleles swapped, and on every other marker. The first two must change
  nothing. Every other marker may lose a claim but must never turn it into a different one.
- **census**: every claim the tool makes or withholds on the same cells, scored against Table
  S3, in three set-ups: both parents measured, the father measured alone, and the rebuilt father
  alone. The parity lines count the cells where a one-parent set-up gives the same stage,
  zygosity and copy calls as both parents.
- **constructed**: an extra copy of one chromosome is built into five cells that Table S3 calls
  normal, from a parent we choose, on 6 chromosomes (60 built). The lines count how often the tool
  finds the gain, names a parent, and names the right one, in each set-up.
- **constructed_heldout**: the same on the 16 chromosomes no threshold was ever set on (158
  built), reported apart.

The last line the command prints is the verdict: `IDENTICAL` when every line equals the committed
scorecard for the version you checked out (`audit/validate/scorecards/<version>.json`), or
`DIFFERS` with each line that moved.

## What it leaves out

Three optional parts of the full suite (`audit/validate/run.sh`) need a laboratory's own arrays,
which are patient data and are not published: the rebuild of a laboratory series with each cell
withheld, a survey of every array read with no parent, and the gains scored with the rest of a
run's arrays. No scorecard line comes from them, in this release or any earlier one, so the
scorecard you make here is the whole scorecard.

## Earlier scorecards

`audit/validate/scorecards/` holds the scorecards of 5.54.0 to 6.4.0 (65 to 67 lines) and 6.29.0
(87 lines). The data is the same. The extra lines are the gains also scored with the measured
father alone (16 lines) and a count of built gains where a lost parent was named too (4 lines). A
count of claims withheld by one gate has a line only when that gate withheld something, so the
count of lines can move by one or two between versions. No scorecard was saved between 6.4.0 and
6.29.0: those releases compared the suite's output files byte for byte instead.
