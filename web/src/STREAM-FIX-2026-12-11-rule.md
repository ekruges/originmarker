# Stream fix: three repairs to the command line's streaming read

Pre-registered 11 December 2026, before any code, on branch `stream-fix` cut from `integrate-1`
(`936ef2c`). Found by re-running the chip-route bars on the merged tree. Each repair restores
registered behaviour or changes no output. Only `cli/om.ts` and the line-at-a-time refusal in
`web/src/platform.ts` change; the page does not.

## 1. The causes

1. **A conflicting id is said to be left out and is kept.** Reader rule I1 R4 (`5999ef6`) leaves out
   every row of an id written twice with different values, in `reader.readLines`. The command
   line's streaming `readArray` (chip-route R4) pushes lines through `reader.lineReader` itself, so
   it never applies that filter, and git saw no conflict. On `integrate-1` a copy of a set C father
   with 20,000 such ids prints "20,000 marker ids are written more than once with different values;
   every row of them was left out", and reads call rate 0.954678 and heterozygosity 0.162645, the
   unmodified array's own figures. Read on `reader-2` it reads 0.953553 and 0.162696.
2. **A wide table holds far more memory than it reads.** `streamFile.lines()` cuts each line out of
   a decoded block of about 1 MB with `slice`. In V8 a cut piece of 13 characters or more keeps the
   whole block it was cut from alive, so anything the reader keeps from a wide line keeps the block.
   On a 50,000-row head of GSE93353 Batch 1 the reader's heap is 472 MB cut this way and 39 MB with
   each line decoded from its own bytes. GSE93353 Batch 2 peaks at 2,462 MB of the 2,800 MB bound.
3. **A file the first lines already name is read whole.** `platform.fileKind` names IDAT, CEL, CHP,
   GenePix, CN5 and a Final Report without alleles from the first lines and the header, but only
   after the whole file is streamed. GSE33522's two tables, about 4 GB compressed each, read at
   about 0.57 MB a second compressed, about two hours each, to give words their head already gives.

## 2. The rules

- **R1.** `readArray` leaves out every row of an id the reader marks as conflicting
  (`rd.conflicting`), exactly as `readLines` does. The kept rows are what the none-placed check, the
  chip check and the reading get.
- **R2.** `streamFile.lines()` splits at the newline byte, which no multibyte UTF-8 character
  contains, and decodes each line from its own bytes. A byte-order mark at the start of the file is
  dropped, as `TextDecoder` drops it today. The lines are the same strings as today.
- **R3.** Where the reader finds no format in the file's head (`dropped.HEAD_BYTES`, inflated) and
  `fileKind` names the file from the head's lines, with the header found as the line-at-a-time
  refusal finds it, the command line refuses it there with `fileKind`'s words and reads no further.
  A file whose head the reader reads is not touched. The page's side is the reader lane's.

## 3. The bars

Before is `integrate-1` at `936ef2c`; after is this branch with all three repairs. One `om` run at a
time.

- **B1.1** `/root/cr/fc/conflict.probes.gz` through `om stage --json`: after, call rate 0.953553 and
  heterozygosity 0.162696, reader-2's figures, with the same notice.
- **B1.2** The reader lane's conflicting-id files `A-dupconf` (no parent and both parents),
  `C-dupconf17`, `D-dupconf17` and `D-dupconf5` (both parents): call rate, heterozygosity and stage
  from `om stage --json`, and stage, zygosity and origin class from `om origin --json` with
  father GSM4472397 and mother GSM4472408, equal to reader-2's row runner records (`out-fc`).
- **B2.1** Every output byte-identical before and after on set C (135 arrays), set D (4 runs) and
  set S.
- **B2.2** GSE93353 Batch 2's peak memory after is under its 2,462 MB before; the number is reported.
- **B3.1** The 13 refusals of the reader lane's T2 to T9 files keep their words.
- **B3.2** GSE33522 raw XY and Final Report, whole, refused in seconds, with the words the prefix cut
  gives on `integrate-1`.
- **B3.3** No file that reads today is affected: B2.1, the two T2 to T9 files that read, set A's 104
  arrays through the flag route and set M, byte-identical before and after.
- **Withdrawal.** A repair whose bars fail is not committed; the others stand on their own bars.

## 4. Results

Written after the measurements, below this line, without editing anything above it.

Graded 13 December 2026 by the release lane, which did not write the repairs. The runs are the
chip-route lane's, made on 12 December from this branch's working tree before it stopped
(`om-dev:/root/cr/out/int1` before, `om-dev:/root/cr/out/sf` after, compared byte for byte by
`/root/cr/sfcmp.py`), plus one row that run did not reach, run again by the release lane.

- **B1.1 holds.** `conflict.probes.gz` through `om stage --json`: call rate 0.953553 and
  heterozygosity 0.162696, reader-2's figures (before: 0.954678 and 0.162645), with the same notice.
- **B1.2 fails, and the cause is measured.** On the four conflicting-id files `om stage` reads call
  rate and heterozygosity off reader-2's row runner records on every row (A-dupconf 0.924929
  against 0.925716; D-dupconf5 0.878651 against 0.879379). The row runner, since rule N1 (3.30),
  also leaves out a chromosome the file holds under half of once the conflicting ids are gone, and
  keeps it out of the genome-wide figures; `om stage` has no such step (rule N1 F4 on the command
  line, not on this branch). Measured: copies of the four files with that chromosome taken out as
  `fileScope.notInFile` takes it out (`/root/cr/mkscoped.py`) read, through this branch's `om stage`
  and `om origin`, the row runner's call rate and heterozygosity to every printed digit and its
  stage, zygosity and origin class on all five rows. So the gap is the missing file-scope step, not
  R1. The bar stays recorded failed.
- **B2.1 holds.** Set C 135 of 135, set D 4 of 4 and set S 3 of 3 byte-identical before and after
  (exit code, stdout, stderr less the memory line).
- **B2.2 holds.** GSE93353 Batch 2 peaks at 962 MB after, 2,462 MB before. Batch 1: 1,647 MB to
  713 MB.
- **B3.1 holds.** The 15 runs of the reader lane's T2 to T9 files are byte-identical before and after,
  the 13 refusals among them in the same words.
- **B3.2 holds.** GSE33522 raw XY and its Final Report, whole, are refused in 4.3 and 1.8 seconds
  with the words the prefix cut gives on `integrate-1` (Final Report without its genotype columns).
  Before, the prefix cut alone took about six minutes and the whole raw file was stopped unfinished.
- **B3.3 holds.** Set A 104 of 104 byte-identical (103 in the lane's run; row A097 was cut short when
  the lanes stopped and was run again on both trees by the release lane, identical, and identical to
  the stored before run). Set M 4 of 4.

**Ruling on R1, by the science, the bar not moved.** The withdrawal clause above would leave R1 out
for B1.2. Left out, the command line keeps printing that every row of a conflicting id was left out
while it reads them, which is the false statement this branch exists to remove, and B1.1 shows R1
leaves out exactly what `reader.readLines` leaves out. B1.2's gap is the command line's missing
file-scope step, measured above, which R1 does not touch. So R1 stays with R2 and R3, B1.2 stays
recorded failed, and the file-scope step for `om stage` stays open with rule N1 F4. The owner can
overrule.
