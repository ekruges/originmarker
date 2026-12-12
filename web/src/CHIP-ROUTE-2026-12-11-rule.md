# Chip route: six read-wrong and crash items of 3.26, written before any code

Written 2026-12-11 on branch `chip-route` from main `d6d5018`, before any code change and before
any measurement these bars govern. Item 3.26, from the measurement in entry 4an of the closing plan.
The owner's words: "take any file must be true, and fail loudly is a high priority without loss of
any". The bar: **no file that can be read correctly is refused, no correct call is lost, and nothing
is ever read wrong in silence.**

A failed bar is recorded in section 4 and the part it governs is withdrawn. No bar moves after a
result. Arrays are named here by set and number only; the key from number to file is untracked,
beside the runs, under `om-dev:/root/cr/`.

## 0. The sets measured

- **A.** The 104 adult parent arrays of GSE93353 Batch 1 already split one per file on om-dev
  (52 fathers, 52 mothers, Illumina PsychArray-24).
- **B.** The 114 adult parent arrays of GSE93353 Batch 2 (57 fathers, 57 mothers), cut one per file
  from the published table on the NAS by an untracked script, in the shape of set A. Streamed to the
  command line through a named pipe, so om-dev's disk holds none of them.
- **C.** The 135 GSE148488 UK Biobank Axiom arrays on om-dev, the proven chip.
- **D.** Four `om origin` runs on set C trios: two with the father alone, one with the father and
  `--other` mother, one with the mother alone.
- **M.** The GSE117672 mole: one Illumina Final Report, CytoSNP-12 v2.1, bulk tissue.
- **S.** The first sample of the GSE186441 Axiom calls matrix, cut to a one-sample calls matrix.
- **L.** The large public tables: GSE93353 Batch 1 and Batch 2, GSE25925 raw data, GSE33522 raw XY,
  GSE33522 Final Report, each streamed from the NAS; and a prefix of the GSE33522 Final Report cut
  past 536,870,888 characters unpacked, the longest string the command line's runtime makes.

The flag route for sets A and B is
`om stage <file> --marker-map psycharray24-v1-1-grch37.tsv.gz --bulk-heterozygosity 0.179`.

## 1. The causes, read off the code

1. **Flag route.** `platform.foreignChip` is `CYTOSNP12_FIELDS` with every field marked not
   validated. `--bulk-heterozygosity` passes the one gate in `stage.inferStage` (an unvalidated
   `BULK_HETEROZYGOSITY` infers no stage unless one is supplied), and from there the stage reads
   CytoSNP-12's measured cuts: the rungs `[0.2892, 0.2892, 0.0844]`, the ceiling 0.316 the command
   line passes explicitly, and the haploid line 0.0339. The supplied figure reaches only the dropout
   `1 - h / bulk`. So an adult at 17.6% against 17.9% implies 1.9% dropout and lands on the
   single-cell rung, whose floor 0.119 then replaces it. `oneParentOrigin.BULK_HETEROZYGOSITY` stays
   CytoSNP-12's 0.310 on the same run, and the run prints "0.31 -> 0.179" as if 0.31 were shipped
   for that chip.
2. **`--panel`.** `cli/om.ts` `shippedKnown()` takes the marker ids the proven chip is recognised by
   from `--panel` when given, and `platform.recogniseChip` reads a share over 0.5 as the proven chip
   and hands it `AXIOM`. A panel is a frequency table: one built from PsychArray arrays holds
   PsychArray ids, so a PsychArray file reads as the UK Biobank Axiom with Axiom's profile. Nothing
   names the profile used.
3. **The mole.** Not yet known: section 3.
4. **Large tables.** `cli/om.ts` `readArray` holds the unpacked file as one string.
5. **Gzipped maps.** `cli/om.ts` `otherChip` reads `--marker-map` with `readFileSync(m, 'utf8')`.
6. **The shipped Axiom map.** The page (`dropped.asSamples`) places a format that carries no position
   (`dropped.POSITIONLESS`) through the run chip's shipped marker map; the command line gives the
   reader no map unless `--marker-map` is given.

## 2. The rules

**R1, the flag route.** A bulk heterozygosity given by `--bulk-heterozygosity` for a chip with none
measured becomes that run's `BULK_HETEROZYGOSITY`, so every module reading the chip's figure reads
it. The two stage cuts with a measured relation to it follow it, each at the proven chip's own
ratio: the one-genome ceiling at 0.25/0.168 of it and the bulk rung at 0.158/0.168 of it (CytoSNP-12,
measured separately, has its bulk rung at 0.2892/0.310, the same ratio within 0.01). The rungs under
bulk and the haploid line are measured on no array of such a chip, so an array under the bulk rung,
or demoted from it by an amplified allele-fraction spread, is given no material: stage `unknown`,
with the cause. A ceiling refusal names the supplied figure. Chips with their own measured figure
(the proven chip, CytoSNP-12 with `--chip cytosnp12`) are untouched.

**R2, the panel.** Which chip a file is from is read against the proven chip's own marker list, the
shipped founder panel, always. `--panel` names the frequency table scoring reads and nothing else.
Every run that reads an array states the profile it read with: a `Chip profile:` line at the end of
text output and a `chip` field in JSON, giving the profile's name, how many of its constants are not
validated on it, and its bulk heterozygosity.

**R3, the mole.** Find the cause first, among: the Final Report reading, the marker map, allele
orientation, the stage arithmetic, the biology. Change code only where one of these is a defect.
Section 3 records the diagnosis and the rule for any change.

**R4, streaming.** The command line reads every file line by line, inflating gzip as it streams, in
one pass, never holding the unpacked file whole. The head is read as the page reads it
(`dropped.HEAD_BYTES` of the file, inflated), so a file whose head names more than one sample is
refused from the head with the page's words.

**R5, gzipped maps.** `--marker-map` and `--id-map` are inflated when their bytes are gzip, the test
the page makes (`fileLines.isGzip`), whatever the name.

**R6, the shipped map.** With no `--marker-map`, a file whose format carries no position is read
through the run chip's shipped marker map, exactly where the page does; a file placed by none of it
is refused with the page's `nonePlacedText`, and a chip with no shipped map with `noMapText`.

## 3. The mole: diagnosis, and the rule for any change

**Diagnosis, run before this file was written** (an independent Python read of the Final Report's
own `Allele1 - AB`/`Allele2 - AB` columns against the shipped CytoSNP-12 map, untracked):

- Reading: 298,563 rows; heterozygosity over all called rows 13.45%, the tool's 13.46%. Over placed
  autosomes, 272,069 called of 277,160 (98.2%), 14.24% heterozygous. The reading is right.
- Map: 277,160 of 298,563 rows placed on autosomes; heterozygosity is 13.45% placed or not. Not the
  map.
- Orientation: a heterozygote is two different allele letters whichever is A; allele fraction at the
  38,740 heterozygous calls has mean 0.499. Not orientation.
- Biology: in 551 windows of 5 Mb, 270 read under 2% heterozygous and 3 more under 5% (49.5% of
  windows), and the windows over 15% sit at a median of 29.9%, the chip's bulk 31.0%. Chromosomes
  4, 16 and 17 read 0.000; 13 and 14 read 0.306 and 0.300. Allele fraction at heterozygous calls
  spreads 0.033, a third of the 0.11 bar for amplified material. This is two paternal genomes that
  share one haplotype over about half their length, a dispermic androgenetic genome, read on
  unamplified tissue. Dropout falls at random and cannot empty some chromosomes and leave others at
  the bulk rate.
- The stage then does what its code says: heterozygosity is its only material axis under bulk, and
  `stage.ts` records that uniparental disomy and long homozygosity are "absorbed into the estimate",
  "enough to classify bulk DNA as a single cell with nothing in the output indicating a problem".
  That is reading wrong in silence, which the owner's bar does not allow, so it is a defect.

**R3a, the change.** An array the ladder would put under bulk, whose own measurements say the
shortfall is not dropout, is given no material and no dropout figure: stage `unknown`, with the
cause. "Not dropout" is both of: the array calls and scatters as bulk DNA does by the measured
rule `stageDoubt` already applies (call rate 0.94 or more, allele-fraction spread 0.115 or less),
and its heterozygosity is localised across autosomes (`hetSpread` at or over
`HET_SPREAD_LOCALISED`, 0.50). Nothing else moves.

## 4. The bars

Each is measured as stated, first on main (the "before"), then on the branch.

**Global**
- **G1. The proven chip unchanged.** Every array of set C through `om stage --json`, and every run of
  set D through `om origin --json`: identical output before and after, field for field, apart from
  the added `chip` field. Measured by a script that deletes `chip` and compares the parsed JSON.
- **G2. The two surfaces agree.** On every file both read: rows (id, chromosome, position, genotype,
  allele fraction, log R), profile (call rate, heterozygosity, band, spread) and `inferStage` from that
  profile are identical between the page's read path (`dropped.asSamples`, then `fileLines.eachLine`
  through `reader.lineReader`, run in node with the shipped map served from `web/public`) and
  `om stage --json`. Measured on set S and on ten arrays of set C; and `cli/crossSurface.check.ts`
  passes, including section 3 on one real set C trio.
- **G3.** `npx tsc --noEmit -p .` in `web/`, `scripts/checks.sh` and `scripts/release-check.sh` clean.

**Item 1**
- **B1.1** Every array of sets A and B through the flag route reads `bulk`, or reads `unknown` or
  `failed` with a cause its own printed numbers make true. Required: zero arrays read
  `trophectoderm`, `single-cell`, `blastomere` or `haploid`.
- **B1.2** No printed reason pairs a material with an implied dropout outside that material: every
  `bulk` reason states an implied dropout under 1 - 0.158/0.168 = 5.95%.
- **B1.3** The route without `--bulk-heterozygosity` refuses as before, same words.
- **B1.4 (withdraws item 1)** Any array of A or B on an amplified rung or haploid after the change, or
  G1 failing, withdraws the change.

**Item 2**
- **B2.1** Set A's first father with `--panel <the PsychArray panel>` alone: before, read as the UK
  Biobank Axiom; after, refused as not the proven chip. With `--panel` and the flag route: read as the
  undeclared chip, and the run says so.
- **B2.2** Every run of every bar here states its chip profile in text and JSON.
- **B2.3 (withdraws item 2)** Any array of set C refused after the change, or G1 failing.

**Item 3**
- **B3.1** Set M through `--marker-map <shipped CytoSNP map> --chip cytosnp12` reads stage `unknown`
  with the cause; before, `single-cell`, 56.6%.
- **B3.2 (withdraws item 3)** On set C, any array whose `om stage` output changes, or the condition of
  R3a holding on any array of set C. On sets A and B, the condition holding on any array that read
  `bulk` before.

**Item 4**
- **B4.1** Every table of set L: no crash; refused with a true cause or read. The prefix cut past the
  string limit: before, the crash; after, it streams to the end.
- **B4.2** Peak resident memory on the prefix cut, after: under 2,800 MB.
- **B4.3** Rows unchanged on every file the old path read: covered by G1, B1 (call rate and
  heterozygosity identical to four decimals before and after on every array of sets A and B that
  reads), and set M (the same numbers on both runs).
- **B4.4 (withdraws item 4)** Any file read before whose rows or profile differ after.

**Item 5**
- **B5.1** Set M with the shipped `cytosnp12-v2-1-grch37.tsv.gz` gives byte-identical output to the
  same run with that map hand-gunzipped. Before: refused, "no markers on chromosomes 1 to 22".
- **B5.2** Set A's first father with the gzipped and the plain PsychArray map: byte-identical output.
- **B5.3 (withdraws item 5)** Any difference.

**Item 6**
- **B6.1** Set S reads on the command line with no `--marker-map`; before, refused with the false
  cause "no markers on chromosomes 1 to 22". G2 holds on it.
- **B6.2** The whole GSE186441 calls matrix is refused from its head, naming its sample count, with no
  crash and no kill.
- **B6.3 (withdraws item 6)** G1 failing, or set S differing between the two surfaces.

### Amendment 1, before any item 4 code or measurement

R4 and B4.1 as first written contradict each other. Re-reading the measurement lane's raw output
before measuring: the reader takes the GSE33522 Final Report, which has no allele columns, for a
calls matrix whose six channel columns are six samples (a 3.26b false cause, the reader lane's). Its
head therefore names six samples, so R4 would refuse the prefix cut from its head and B4.1's "it
streams to the end" could not hold. The page refuses from the head only a format carrying no
position (`dropped.asSamples`); a format that carries one it streams whole and refuses after
(`Syngamy.tsx`, `Germline.tsx`). Page parity is the rule, so:

- **R4, amended.** A file is refused from its head where the page refuses it from its head: a
  format carrying no position whose head names more than one sample. Every other file is streamed
  to its end, as the page streams it.
- **B4.1, amended.** Every table of set L: no crash, and refused with the reader's cause or read.
  The prefix cut: before, the crash; after, no crash. GSE93353 Batch 1 and Batch 2, wide tables that
  carry positions: after, streamed to the end of the file (row count printed by the run) and refused
  for their sample count, at the peak memory B4.2 bounds. Before, on these two: the crash recorded
  in entry 4an; main is not run on them, because main reads the compressed file whole and inflates
  it in memory, which at this size would take memory two other lanes are using.

### Amendment 2: item 7, a ploidy read from a channel the file does not carry

Added on the coordinator's word, before any code or measurement for it. Found by the reader lane: a
file carrying no B allele fraction reads `haploid` while both parents' genomes are read in it.

**Sets.** Cell D (GSM4552364; clean, with both parents: blastomere, diploid) and cell C (GSM4472409),
each as its clean array and as two copies built by the reader lane's `mk.py` (untracked): the BAF
column removed (`nobaf`, added to a copy of the script as one op) and every BAF cell emptied
(`bafempty`). Each read alone (`om stage`) and with both parents (`om origin <father> <cell>
--role paternal --other <mother>`, father GSM4472397, mother GSM4472408), and each copy loaded as
the father of the clean cell.

**Cause, read off the code and the reader lane's run records** (release 6.35.0, untracked):

- D reads 9.49% heterozygous, under the proven chip's haploid line, 10.5%. Two readings veto the
  line: the BAF band (`bandSaysDiploid`) and the alleles against a loaded parent (`allelePloidy`,
  from the one-parent copy states). Both read the B allele fraction: the copy states are tallied
  from it (`oneParentState.addShare`). Clean, with both parents, the alleles read two genomes and D
  stays diploid; with no BAF every copy state is `undecided`, neither veto can run, and the line
  alone reads one genome. Meanwhile the parent-genome reading (`parentGenome.ts`), from genotypes,
  finds both parents' genomes. Clean D with no parent already reads haploid: there the band is
  read and does not reach the diploid line. That reading is the clean file's and stays.
- C's six stretches seen once are not the stage: C is staged the same with and without BAF. Clean,
  its no-template chromosomes are read as such from the BAF share (`oneParentState.shareCall`,
  state `no-template`); without BAF they read `undecided`, and their parental-absence stretches are
  listed. That reading lives in `oneParentState.ts` and the scoring around it, not in the files of
  this lane, so it is reported to the coordinator and not changed here.

**R7.** The haploid reading on a measured line rests on heterozygosity AND on no veto reaching the
diploid line, and both vetoes read the B allele fraction. Where the array carries none (its BAF band
and its allele-fraction spread both unmeasured), the second half is unread, so an array under the
line is given no ploidy: stage `unknown`, ploidy `unknown`, with the cause naming the absent
channel. Every rung above the line reads heterozygosity alone and is untouched; an array that
carries allele fractions is untouched.

**Bars.**
- **B7.1** D's two copies, alone and with both parents: before, haploid; after, no haploid reading,
  stage `unknown` with a cause naming the absent allele fractions.
- **B7.2** Every clean file's stage unchanged: G1 (sets C and D), and clean C and D alone and with
  both parents, every stage field identical.
- **B7.3** The parent-role refusal (`scoreSample.parentRoleRefusal`, the parent lane's file) refuses
  a file reading haploid. Each copy loaded as the father: refused before, and after. If the stage
  change alone loses a refusal, the change is not committed, and the one change it needs in the
  parent lane's file is reported instead.
- **B7.4 (withdraws item 7)** B7.2 failing.

## 5. Results

Written after the measurements, below this line, without editing anything above it.

Measured on om-dev, 11 December 2026. Before is `main` at `d6d5018`; after is this branch's code at
`8385ce9`. Item 7 was measured on that tree with the R7 branch added to `stage.ts`, which is not
committed (item 7, below). Runs went one at a time; peak memory is each process's own maximum
resident set.

**Not met**

- **B4.1, on GSE93353 Batch 1 and Batch 2.** Both stream to the end with no crash (504,518 of
  504,518 and 559,552 of 559,552 data rows, at 780 MB and 770 MB), but neither is refused for its
  sample count (236 and 228). The reader knows no header in `Name, Chr, Position, <sample>,
  B_Allele_Freq, Log_R_Ratio, <sample>, ...`, where each sample's calls sit under a column named by
  the sample, so the file goes down the unreadable-header path: not the proven chip (its ids tallied
  against the panel, 0 of 504,518 and 0 of 559,552) and "No genotype call column". Recognising that
  layout and counting its samples is the reader's (`reader.ts`, the reader lane's file), not this
  lane's. The page words it the same way: on a 5,000-row head of Batch 1 its reader finds no header
  either, and both surfaces word the refusal through `platform.unreadableRefusal`.
- **B7.3.** Each no-BAF copy of cell D loaded as the father of the clean cell: refused before and on
  this branch's HEAD ("refused as the father: this file reads as haploid"); with R7, not refused
  (exit 0, the run goes on with that copy as the father). The parent-role refusal refuses only
  `haploid`, and R7 turns that reading into `unknown`. As registered, item 7 is not committed. What
  it needs, in the parent lane's `scoreSample.parentRoleRefusal`: refuse R7's reading too, for
  example `if (s.stage !== 'haploid' && s.caveat !== NO_ALLELE_FRACTION) return ''` with the caveat
  exported from `stage.ts`, and words that do not call that file haploid.

**Global**

- **G1.** Set C: 135 of 135 identical apart from `chip`. Set D: 4 of 4. All 139 state the UK Biobank
  Axiom profile, 0 constants not validated, 16.8%.
- **G2.** Set S and the first ten arrays of set C: rows identical between the page's read path and
  the command line (836,725 rows on S, 825,656 on each C array), and call rate, heterozygosity,
  band, spread and every stage field identical; the command line with the row dump added gives the
  same JSON as without it. `cli/crossSurface.check.ts` passes, with real arrays set to a set C
  father and cell: 2 events, identical on both surfaces.
- **G3.** `npx tsc --noEmit -p .` in `web/`, `scripts/checks.sh` and `scripts/release-check.sh` all
  exit 0 on `8385ce9` with a clean tree.

**Item 1, the flag route.** Held.

- **B1.1.** Set A, 104 arrays: before, 104 `single-cell`; after, 104 `bulk`. Set B, 114 arrays:
  before, 114 `single-cell`; after, 114 `bulk`. Heterozygosity after: set A 17.26% to 18.28%,
  against the bulk rung 16.83% and the ceiling 26.64% the given 17.9% sets; set B 17.28% to 18.28%.
- **B1.2.** Highest implied dropout a `bulk` reason states: 3.6% on set A, 3.4% on set B; none at or
  over 5.95%.
- **B1.3.** Without `--bulk-heterozygosity`: refused, the same words before and after.
- **B1.4.** No array of A or B on an amplified rung or haploid after; G1 holds. Not withdrawn.

**Item 2, the panel.** Held.

- **B2.1.** Set A's first father with the PsychArray panel alone: before, `bulk`, dropout 0.008,
  read as the UK Biobank Axiom; after, refused: "not from the UK Biobank Axiom chip ... The founder
  panel holds 0 of its 492,625 autosomal markers (0.0%)". With the panel and the flag route: `bulk`,
  dropout 0.026, ending "Chip profile: a chip this tool has measured nothing on; 160 of its
  constants not validated on it; bulk heterozygosity 17.9%, given with the run."
- **B2.2.** Every after run that read an array states its profile: 374 in JSON and 6 in text, none
  missing; the 12 refused runs give their refusal. The 16 item 7 runs state it too.
- **B2.3.** No array of set C refused; G1 holds. Not withdrawn.

**Item 3, the mole.** Held. The cause is the biology, section 3: a dispermic androgenetic genome on
unamplified tissue, about half its length one haplotype twice. The reading, the map and the
orientation are right.

- **B3.1.** Before, `single-cell`, dropout 0.566. After, `unknown`, no dropout: "heterozygosity
  spreads 0.72 across the autosomes (0.50 or over is localised), while the array calls 97.7% of its
  markers and its allele fraction spreads 0.033 at heterozygous calls, as bulk DNA does", and "no
  material and no dropout are read from it". The run states the CytoSNP-12 v2.1 profile, 140
  constants not validated, 31.0%.
- **B3.2.** Set C unchanged (G1), so R3a held on none of it. On sets A and B every array reads
  `bulk` after, so it held on none that read `bulk` before. Not withdrawn.

**Item 4, streaming.** Held, apart from B4.1's sample-count clause on Batch 1 and 2 above.

- **B4.1.** Set L, after:

  | file | before | after | peak |
  |---|---|---|---|
  | GSE33522 Final Report, prefix past the string limit | crash, `ERR_STRING_TOO_LONG`, 2,406 MB | refused from the head, "6 samples" | 124 MB |
  | GSE93353 Batch 1 | not run (Amendment 1) | streamed whole, refused as not the proven chip | 780 MB |
  | GSE93353 Batch 2 | not run | streamed whole, refused as not the proven chip | 770 MB |
  | GSE25925 raw data | not run | refused from the head, "324 samples" | 117 MB |
  | GSE33522 raw XY | not run | refused from the head, "5 samples" | 116 MB |
  | GSE33522 Final Report | not run | refused from the head, "6 samples" | 117 MB |

  No crash on any. GSE25925's 324 is its true count (1,296 sample columns, four per sample). The two
  GSE33522 counts are not: both files state 267 samples in their own `[Header]` and are in long
  form, one row per sample and marker. Those are the reader's causes (the 3.26b false cause
  Amendment 1 names), and the page gives the same words.
- **B4.2.** Peak on the prefix after: 124 MB, under 2,800 MB. Highest on set L: 780 MB.
- **B4.3.** Call rate and heterozygosity identical to four decimals on all 104 arrays of set A and
  all 114 of set B; set M gives the same numbers through both maps.
- **B4.4.** No file read before reads different rows or profile after. Not withdrawn.

**Item 5, gzipped maps.** Held.

- **B5.1.** Set M through the shipped gzipped CytoSNP-12 map and the same map unpacked:
  byte-identical text and JSON. Before, the gzipped map: refused, "It has no markers on chromosomes
  1 to 22".
- **B5.2.** Set A's first father through the gzipped and the plain PsychArray map: byte-identical.
  Before, the gzipped map: refused as not the proven chip.
- **B5.3.** No difference. Not withdrawn.

**Item 6, the shipped Axiom map.** Held.

- **B6.1.** Set S with no `--marker-map`: before, refused, "It has no markers on chromosomes 1 to
  22"; after, `bulk`, dropout 0.021, the UK Biobank Axiom profile. G2 holds on it: 836,725 rows,
  identical on both surfaces.
- **B6.2.** The whole GSE186441 matrix: refused from its head, "the file holds 185 samples", at 122
  MB; before, the same words at 2,018 MB.
- **B6.3.** G1 holds and set S agrees between the surfaces. Not withdrawn.

**Item 7, a ploidy read from a channel the file does not carry.** Not committed: B7.3 failed.

- **B7.1.** Cell D's two copies (BAF column removed, BAF cells emptied), alone and with both
  parents: before, `haploid` on all four; with R7, `unknown` on all four, caveat "this file carries
  no B allele fraction, which the haploid reading needs". Met.
- **B7.2.** Clean C and D, alone and with both parents: every stage field identical with R7. C's
  copies, which read `failed` alone and `blastomere` with both parents, identical too. G1 with R7:
  set C 135 of 135 and set D 4 of 4 identical to this branch's HEAD. Met.
- **B7.3.** Failed; see the top of this section.
- **B7.4.** Not reached: item 7 is held by B7.3, not withdrawn. It lands once the parent-role
  refusal covers R7's reading, with B7.3 run again.
