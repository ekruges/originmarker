# Parent lane on `parent-2`: rules written before they were measured

This file continues `PARENT-FILE-2026-12-11-rule.md` (sections 1 to 6, branch `parent-file`). It is a
file of its own so the two branches merge without touching the same lines. The discipline is that
file's: each rule is committed alone, before its code and before its measurement; no bar moves after
a result is seen; a failed bar is recorded, and the change is withdrawn as the rule says.

## 7. Item 7 lands: a parent file with no B allele fraction keeps today's refusal

Pre-registration, 11 December 2026, at `936ef2c` (`integrate-1`), on the coordinator's word. It
corrects the coordinator's earlier ruling, written into section 6 as rule 2: read against the bulk
rung, a file with no allele fraction from egg donor A (14.1% heterozygous) would be refused. The rule
here keeps today's refusal exactly.

**What has already been seen, said before the run.**

- The chip-route lane's results for item 7 (`CHIP-ROUTE-2026-12-11-rule.md`): B7.1 and B7.2 met
  with R7, B7.3 failed. With R7, cell D's copies without allele fractions read `unknown`, and the
  parent-role refusal, which refuses on `haploid` alone, lets them stand as a father.
- Section 6, measured on `parent-file`: cell D's two copies read 9.5% heterozygous; the sperm donor's
  (4472397), 16.3%; egg donor A's own array, 14.1%.

### The change

- **`stage.ts`:** the chip-route lane's R7, as its patch stands (`om-dev:/root/cr/item7-r7.patch`,
  pre-registered as that rule's amendment 2, `c0a23e3`). Its caveat is exported as
  `NO_ALLELE_FRACTION`. Nothing else in `stage.ts` changes.
- **`scoreSample.parentRoleRefusal`, in the parent role only.** "No allele fraction" means the BAF
  band and the allele-fraction spread are both unmeasured: the condition R7 reads.
  - **Refused:** a file with no allele fraction that the ladder reads `haploid`, or, with R7,
    `unknown` with the caveat `NO_ALLELE_FRACTION`. Both happen exactly where its heterozygosity is at
    or under the haploid line measured on the chip (10.5% on the UK Biobank Axiom): R7 sits just
    before the haploid rung and asks what it asks. So the files refused are the files refused today.
    The words never say haploid:
    > refused as the father: this file has too few heterozygous calls for DNA from an adult (9.5%,
    > at or under the 10.5% line), and it carries no B allele fraction to read further. Load the
    > parent's own array, or a parent rebuilt from the embryo's cells

    with "mother" in the mother's slot and the file's own figures.
  - **Accepted, and said:** every other file with no allele fraction. The run says:
    > The father's file carries no B allele fraction, so its material was read from heterozygosity
    > alone: 16.3% heterozygous, read as bulk

    with the stage word as read.
  - A file with allele fractions, and a rebuilt parent: unchanged. Refused on `haploid` alone, in
    today's words.
- **Where it is said.** The function returns the refusal and that sentence. The page fails a refused
  entry, as today, and logs the sentence as a warning. On the command line a scoring run's parent slot
  stops on a refusal, as today, and writes the sentence to stderr; `om father` lists refused candidates
  as today, and the sentences under `parentFile` (in `--json`) and above its table, only where one is
  said. The harness throws on a refusal, as today, and records no sentence.

### What is measured, and how

On the tesla pool, from shipped copies of `936ef2c` (the base) and of the commit carrying the change.

- **Set G, the chip-route lane's item 7 set:** cell D (GSM4552364) and cell C (GSM4472409), each
  clean and as `nobaf` and `bafempty` copies, built with the chip-route lane's `mk7.py`. Each alone
  (`om stage --json`); each with both parents (`om origin GSM4472397 <cell> --role paternal --other
  GSM4472408 --json`); each copy as the father of its clean cell (`om origin <copy> <clean cell>
  --role paternal --json`). Those are also run through the harness, alone and with the mother.
- **G1:** set C, the 135 GSE148488 arrays, each through `om stage --json`, and set D, the four
  `om origin --json` runs: 4472397 for 4472401 and for 4472409 (paternal); 4472407 for 4472401
  (maternal, `--other` 4472397); 4472415 for 4472424 (maternal). Read from tesla's copies of the same
  files.
- **Copies with no allele fraction as parents**, through `om origin` and the harness:
  - D's as the father of clean D, alone and with mother 4472408;
  - the sperm donor's (`P-`) as the father of 4552420, alone and with mother 4472407;
  - egg donor A's (`A-nobaf`, `A-bafempty`, built from 4472407) as the mother of 4552420, alone
    (`--role maternal`) and with father 4472397.
- **Every row of S2 (53) and of the open list (93)** with `audit/truth/run.ts`, and the 14 `om father`
  runs of section 2 (runs A and B).

### Bars

- **B7.1** D's two copies, alone and with both parents: stage `unknown`, with a caveat naming the
  absent allele fraction (before: `haploid`).
- **B7.2** Clean C and D, alone and with both parents, and C's copies: every stage field identical to
  the base. G1: set C 135 of 135 and set D 4 of 4 identical to the base, whole JSON.
- **B7.3** Each of D's copies loaded as the father of the clean cell is refused, before and after.
- **P1** `D-nobaf` and `D-bafempty` are refused as the father, alone and with the mother, through
  `om origin` and the harness. No refusal says "haploid".
- **P2** `P-nobaf` and `P-bafempty` are not refused as the father, alone and with the mother, and
  `om origin` says the material was read from heterozygosity alone.
- **P3** `A-nobaf` and `A-bafempty` are not refused as the mother, alone and with the father, and
  `om origin` says the material was read from heterozygosity alone.
- **P4** Every file refused today is refused, and none newly: across the 53 S2 records, the 93
  open-list records and the 14 `om father` runs, the refused files are the base's, run by run.
- **P5** The 99 clean records (the 93 open rows and S2's six clean rows) are identical to the base in
  every field. A difference only in `surfaces.outputs.barsApplied`, `barValues` or `methods` is
  reported apart and does not fail the bar; none is expected, since no bar is added.
- **P6** `npx tsc --noEmit -p .`, `bash scripts/checks.sh` and `bash scripts/release-check.sh` are
  clean.

### What withdraws what

- A failure of B7.1, B7.2, B7.3 or P1 to P5 withdraws the change whole: R7 and the refusal land
  together or not at all.
- A failure of P6 is fixed if it lies in the change's own code, checks or text. If it lies anywhere
  else, the change is withdrawn.

### Section 7, graded after the fact

Measured on the tesla pool, base `936ef2c` against `ad83d61`, both trees shipped whole. Every bar
holds; the change stands.

- **B7.1 holds.** `D-nobaf` and `D-bafempty`, alone and with both parents: base `haploid`, new
  `unknown`. The caveat in all four runs (`stageAgreement.used.caveat` in the two-parent runs) reads
  "this file carries no B allele fraction, which the haploid reading needs".
- **B7.2 holds.** Clean C and D, alone and with both parents, and C's four runs from its copies:
  whole JSON identical to the base. G1: set C 135 of 135 and set D 4 of 4 identical, whole JSON and
  exit code.
- **B7.3 holds.** Each D copy as the father, alone and with the mother: exit 2 in base and new.
- **P1 holds.** The same four `om origin` runs and the four harness rows (`D-*.father`,
  `D-*.both`) are refused in both trees. The new words: "too few heterozygous calls for DNA from an
  adult (9.5%, at or under the 10.5% line), and it carries no B allele fraction to read further".
  "haploid" appears in none of the eight new refusals; it appeared in all eight base ones.
- **P2 holds.** `P-nobaf` and `P-bafempty`, as the father alone and with the mother: exit 0, JSON
  identical to the base, and stderr says "The father's file carries no B allele fraction, so its
  material was read from heterozygosity alone: 16.3% heterozygous, read as bulk". The four harness
  rows stand in both trees.
- **P3 holds.** `A-nobaf` and `A-bafempty`, as the mother alone and with the father: exit 0, JSON
  identical, stderr says "... read from heterozygosity alone: 14.1% heterozygous, read as
  single-cell". The four harness rows stand in both trees.
- **P4 holds.** S2: 53 records in each tree, the same 2 refused, same files. Open list: 93 records,
  none refused in either. The 14 `om father` runs: the refused list and the named father are the
  base's in every run, and each run's JSON is identical; `parentFile` is empty in all 14.
- **P5 holds.** The 99 clean records: 99 identical, 0 differing in the bar list or methods line, 0
  elsewhere.
- **P6 failed first, and was fixed in the change's own checks.** checks.sh failed two checks on
  `ad83d61`: `stage.check.ts` and `cli/om.check.ts` asserted the haploid reading on inputs carrying
  no B allele fraction (heterozygosity and call rate alone), the reading R7 replaces. Under the
  withdrawal rule above that is the change's own checks, so they are fixed with this grade: each
  haploid-branch assertion now carries a measured low band (0.03, the value the file already uses for
  a band that says nothing), and the two assertions that a file with no band reads haploid
  (`stage.check.ts` section 4e) now assert stage `unknown` with the caveat `NO_ALLELE_FRACTION`. No
  assertion was dropped. With them, tsc, checks.sh and release-check.sh were run on the tree with
  this text in it; their result is in the commit message.

One reading outside the bars: C's no-BAF copy (a cell file at 31.2% heterozygous) loaded as the
father is accepted, in base and new alike, and the new line says it was "read as failed". The run
now names that reading where the base said nothing; refusing a parent file that reads as failed is
not part of this change.
