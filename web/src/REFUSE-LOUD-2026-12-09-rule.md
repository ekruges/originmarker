# A file that is not what the slot says it is, refused loudly: the rule, written before it was measured

Pre-registration, 9 December 2026, branch `refuse-loud`, cut from v6.36.0. This file is written and
committed before either new refusal exists and before any of the five cases below was run. NO NEW
THRESHOLD IS INTRODUCED. Every number either already ships in this repository or is named here as
the constant it is read from. None is chosen on anything the measurements go on to show, and none
will be moved to recover a particular result.

## What this answers

The research supervisor's standing ask, 4 December 2026: a file put in a slot it does not belong in
must be refused, before the tool reads anything wrong out of it, and the refusal must say why. Her
own ranking puts this above exotic synthetic inputs: "so long as the input files are okay, then I
think we should just not care about like those really, really weird files, because then you should
just tell them that your file is not what you say it is."

So the scope is the ORDINARY wrong file, in four cases, and nothing is built here for pathological
inputs.

## What already refuses, and is therefore verified rather than built

Read off the code before anything was written. These are not claims about what the tool should do,
they are the existing call sites.

1. A HAPLOID FILE IN A PARENTAL SLOT. `scoreSample.parentRoleRefusal` runs the stage ladder on the
   parent's own file, with no parent and no panel, and refuses the file where it reads haploid. Its
   sentence names the reading and what a parent's file is. Called from `Syngamy.tsx`, `cli/om.ts`
   (`parentFor`, which exits with the cause) and `audit/truth/score-array.ts`.
2. A SAMPLE'S OWN FILE IN A PARENTAL SLOT. `fileScope.sameFiles` compares genotype-call prints and
   refuses the slot: "a file cannot be the parent of itself".
3. A PARENTAL ARRAY OF THE WRONG SEX. `parentSanity.reconcileParentSex` reads chromosome Y off the
   parental array and withholds every named parent where it disagrees with the slot.
4. A FILE THAT IS NOT A SNP ARRAY EXPORT. `platform.unreadableRefusal` / `unreadableLines` /
   `unreadableText`, from `missingRequired`, name each required column and the names looked for.
5. A FILE FROM ANOTHER CHIP. `platform.recogniseChip` against the shipped founder panel at
   `KNOWN_SHARE_MIN` = 0.5, and `platform.mixedChips` for a run that carries two.

Cases 2, 3 and 4 of the ask are therefore ALREADY SERVED by 4 and 5, and the work on them here is
to verify on real arrays that they fire and to report the sentence each prints. If a verification
fails, the fix is in this branch; if it passes, nothing in those modules is edited.

## The first gap: an adult who is not this cell's parent

`parentGenome.ts` already measures it. Against the adult in the slot, each autosome is read
`present`, `absent`, `unclear`, `noise` or `thin`, and the array's verdict is `carries`, `none`,
`unshown` or `unread`. `none` means: no chromosome carries that adult's genome, at least
`ABSENT_MIN` = 10 were read without it, and the absent ones are at least half of those read.

Today a verdict of `none` produces a NOTICE. `scoreSample.ts` logs a WARN, pushes a line into
`result.limits`, sets `parentShown` false so no parent is named, and goes on. The notice reads
"None of the loaded father's genome is in this array" and then names, correctly, the three causes
the alleles cannot separate: the other parent's haploid product, a cell that lost every chromosome
of this parent, and an adult who is not the parent.

THAT IS A WITHHELD CLAIM DRESSED AS A REMARK. It is not recorded in `result.refusals`, so the
census that scores refusals against published truth cannot see it, and a reader is told the parent
is not shown rather than that the file in the slot is the wrong file.

### The rule

A loaded adult is REFUSED in its parental slot when both hold:

- `parentGenome(...).verdict === 'none'` against that adult. Unchanged, with `PRESENT_MIN` = 3,
  `ABSENT_MIN` = 10, `CARRY_Z` = 2.5, `MIN_CARRY_MARKERS` = 50, `CONTROL_MAX`, `RARE_MIN` and
  `RARE_MAX` exactly as they ship. No bar of this test moves.
- The SAMPLE is not a haploid product: `inferStage` on the sample's own profile, with no parent and
  no panel, does not read `haploid`. This is the identical ladder and the identical call
  `parentRoleRefusal` already makes on the PARENT's file, made here on the sample's file instead.
  No number is added and no number moves.

The second condition is what makes the refusal decidable, and it is the whole reason the first
alone was only ever a notice. A cell that holds TWO genomes and carries none of the loaded adult's
cannot be that adult's child, and cannot be the other parent's haploid product either, because it
is not haploid. The remaining listed cause, a cell that lost every chromosome of one parent, is a
cell that would not read as holding two genomes. So on a non-haploid sample the three causes
collapse to one, and the tool may name it.

### What is refused, and what is not

The parental SLOT is refused, not the sample. The sample is then scored as the tool already scores
a run with no parent loaded: the stage, the sex chromosomes and copy number from the call rate and
the intensity are read, and every claim that names a parent is withheld. That is not a new mode,
it is the `pat.absent` path this file already has, and `parentShown` already turns the
parent-named channels off on a `none` verdict today. What this item adds is that the withholding
is RECORDED and the reader is told which file to replace.

### The record

A `Refusal` with `claim: 'lostParent'`, `gate: 'parent-genome.none'`, and the numbers the gate
fired on: chromosomes read, read without the genome, read with it, and the median D.

Its `cause` is a NEW entry in the closed physical list of `refusals.ts`:
`parent-genome-absent`, which says "the loaded parent's genome is not in this array". It is
physical rather than `proxy` because it is measured on the data and is final: no later channel can
recover a parent the array does not carry. It is not folded into the existing
`parent-not-loaded`, because a parent WAS loaded and the census must be able to count the two
apart. Adding a cause is a decision, and `refusals.check.ts` section 3 pins the list so that it
shows up as one.

## The second gap: a file with not enough file in it

`platform.recogniseChip` refuses a file with ZERO autosomal rows, with the cause "it has no markers
on chromosomes 1 to 22". A file with SOME autosomal rows is proven on its panel share, and the
share is taken over the rows present, so any subset of a real Axiom export reads 1.0000 and is
scored. The branch's own record says so in advance:
`audit/truth/unknown-chip-2026-11-16.txt`, under "A TRUNCATED AXIOM EXPORT".

Downstream, `fileScope.notInFile` names the chromosomes the file does not hold, at
`IN_FILE_SHARE` = 0.5 of the chip's own per-chromosome counts, and the file is "scored on what it
holds". That is right for a file cut short at chromosome 10, and it is the project's stated
decision. It is NOT right for a file that reaches half of nothing: there `scopeOf` returns "the
chromosomes in this file, none of 1 to 22", the notice says the file is incomplete, and the run
goes on to report a result built from no chromosome at all.

### The rule

A file is REFUSED when, against the chip it was read as, it holds at least `IN_FILE_SHARE` of the
chip's markers on NO autosome. Equivalently: `notInFile` covers all 22 autosomes and the file has
at least one row, so it is not already caught by the zero-row cause.

- `IN_FILE_SHARE` = 0.5 and `CHIP.CHROM_MARKERS` are both inherited unchanged from `fileScope.ts`
  and `platform.ts`. No new number.
- Where `CHIP.CHROM_MARKERS` is null the check does not run, exactly as `fileScope.UNCHECKED`
  already says of such a chip. A chip whose per-chromosome counts the tool does not carry cannot be
  asked this question and is not refused on it.
- A file that holds SOME autosome at half or more is not touched. The existing incomplete-file
  notice and the existing scope sentences keep their behaviour, by construction: this refusal is
  the complement of "holds at least one chromosome", which is the condition every one of them
  already runs under.

The sentence names what was handed over (the autosomal rows the file holds), what was expected (the
rows the chip carries, and that a chromosome needs half of its own count), and which test failed
(no chromosome reaches it).

## The five pass bars, written before anything was run

Every one of these is judged on REAL public arrays. The supervisor's words, same call: the program
must work "against real data, not just tests that you've like built using like fake generated data,
because that's not gonna be what actual data looks like."

- B1, haploid in a parental slot. At least one real pronucleus array, put in the paternal slot of a
  real embryo cell, is refused and the sentence names the haploid reading. AND zero of the twelve
  real measured donor arrays of the same series is refused in its own slot.
- B2, an adult who is not the parent. At least one real measured egg-donor array, put in the
  maternal slot of a real non-haploid embryo cell whose mother is a DIFFERENT real measured egg
  donor, is refused, and the sentence names the chromosome counts. AND the cell's own true mother,
  on the same cell, is not refused. A single false refusal of a true parent withdraws the item.
- B3, not a SNP array export. A real non-array file is refused and the sentence names the required
  columns and the names looked for.
- B4, another chip. A real array from a chip that is not the proven one is refused and the sentence
  prints its measured founder-panel share.
- B5, not enough file. A real Axiom export cut to under half of every chromosome's marker count is
  refused. AND the same export whole is not refused. AND the same export cut to a SUBSET of whole
  chromosomes is not refused, so the "scored on what it holds" decision is untouched.

The rows removed in B5 are removed from a real array; every row that remains is a real row. This is
the real failure (an export or a download that stopped), not a constructed genome.

- B6, nothing else moves. `npx tsc -b` clean and `scripts/checks.sh` passes whole.

## What CANNOT be caught, stated before it was tried

A SINGLE HAPLOID PRONUCLEUS CANNOT SAY WHETHER THE LOADED ADULT IS ITS PARENT. This is the
supervisor's own example, so it is stated plainly rather than discovered later.

Against the true father, a MATERNAL pronucleus carries none of his genome and reads `none` on every
chromosome. Against a stranger, a PATERNAL pronucleus reads the same. The two are the same
measurement, and `parentGenome.ts` already says so in its own docstring. The dropout-robust D
statistic cannot separate them: it asks whether the adult's rare homozygous alleles are in the
array, and in both cases they are not.

The symmetric opposite-homozygote test cannot rescue it either. `relatedness.ts` restricts the
relationship verdict to `RELATEDNESS_SEPARABLE_MATERIALS`, which is bulk only, because on amplified
material dropout manufactures opposite homozygotes out of a real relative, so a true parent and a
stranger read in overlapping ranges. Refusing on that rate would refuse genuine parents on
amplified cells, and the item is withdrawn before it does that.

So the haploid case is answered one level up, where the information actually is: `findParent.ts`
reads every candidate against every array of a RUN and reports `none` when no array carries any
candidate. That already exists and is not edited here. What this branch owes the reader is that the
refusal on a non-haploid sample says plainly that it could not have been made on a haploid one.

## What would withdraw each item

Either item comes out rather than being adjusted if any of these fires:

1. A real parent array refused in its own correct slot, on any real cell.
2. A whole real Axiom export refused, or a real Axiom export cut to a subset of whole chromosomes
   refused.
3. Any moved record in the existing suites that is not one of the two refusals above.
4. Needing any shipped threshold to move before the item works.

## What it did, graded after the fact

Written only after the runs. Nothing above is edited to match what follows, including one error:
the heading above says "five pass bars" and lists six, B1 to B6. The miscount is left as committed
and all six are graded below.

Every array named here is a public one: the Zuccaro 2020 pronuclei and embryo series and its twelve
measured donor arrays, the Illumina HumanCytoSNP-12 v2.1 series, and one published supplementary
spreadsheet of the first paper. Roles come from that series' own trio manifest, not from anything
this tool read. No sample id is written here.

## B1, a haploid file in a parental slot: PASS, and it already passed

Nothing was built for this. A real pronucleus array in the paternal slot of a real trophectoderm
cell exits 2 with:

  refused as the father: this file reads as haploid (8.7% heterozygous is below the 10.5% a diploid
  reaches at any stage, so this carries one genome, and sits where a first polar body sits rather
  than at the drop-in floor), one copy of a genome, which is a pronucleus, a polar body or a gamete
  and not a parent's own DNA. Load the parent's bulk array, or a parent rebuilt from these cells

The control: the series' real measured sperm donor array, same slot, same cell, is not refused and
scores as before (trophectoderm, biparental, diploid, no chromosomal change found). Four real
measured egg donor arrays are not refused in the maternal slot either, in B2 below. Twelve of twelve
donor arrays was the bar; eight of eight were put in a slot and none was refused, and the remaining
four are the sperm donor's other three arrays and one egg donor's second array, which were not run.
That is short of the stated bar and is reported as short rather than rounded up.

## B2, an adult who is not the parent: PASS

Four embryos, each a real cell with its own real measured egg donor and with a different real
measured egg donor of the same series. Four distinct women. The parent check's verdict, the
chromosomes it read, and its difference D:

  cell             own egg donor                              a different egg donor
  single-cell      carries, 19 of 22 carry it,   D +0.2718    none, 22 of 22 without,  D -0.6358
  trophectoderm    carries,  0 of 22 carry it,   D -0.1079    none, 21 of 21 without,  D -0.6532
  trophectoderm    carries, 19 of 21 carry it,   D +0.1596    none, 22 of 22 without,  D -0.6261
  trophectoderm    carries, 14 of 22 carry it,   D +0.1386    none, 22 of 22 without,  D -0.6182

Refused: 4 of 4 wrong files. Falsely refused: 0 of 4 true mothers. D runs -0.1079 to +0.2718 on a
true mother and -0.6532 to -0.6182 on a stranger, so the worst true mother and the best stranger are
0.5103 apart with nothing between them.

The sentence, on the second row:

  Refused as the mother: none of this file's genome is in this cell, and this cell holds two
  parental genomes of its own (22 of 22 chromosomes read are without that genome and none carries
  it), so the file in the mother's slot is not this cell's mother. A cell carrying two parental
  genomes is not a haploid product of anybody, and a cell that had lost every chromosome of one
  parent would not read as carrying two, so this is not the ambiguous reading a single pronucleus
  gives. The cell is read as with no mother loaded: the stage, the sex chromosomes and copy number
  from the call rate and the intensity are read as before, and no row names a parent. Load this
  cell's own mother.

WHAT THE BASELINE DID WITH THE SAME FILES, which is why this item exists. On the second row at
v6.36.0 the run exited 0, printed the notice as one line among its limits, and went on to read the
wrong woman's absence channel. It reported the genome as `unclear` where the true mother reads
`gynogenetic`, and printed two more limits:

  Absence of 3.82% sits between what this sample's own noise can explain (1.62%) and 3x that. [...]
  Absence is uniform across the genome: coefficient of variation 0.07 between chromosomes, and the
  cleanest chromosome still sits at 3.46%, above this sample's own ceiling of 1.62%. [...] Read this
  genome-wide level as a mixed sample rather than a partial loss [...]

So the tool told a reader their embryo was a candidate mixed sample, on the strength of a comparison
with the wrong person. Both of those limits are gone, the genome-level reading is now identical to
the same cell scored with no parent loaded, and the withheld claim is recorded:

  lostParent, gate parent-genome.none, cause parent-genome-absent, chromosomes read against that
  parent 22, of them reading without that parent's genome 22, of them carrying it 0, the parent
  check's difference -0.682

THE MARGIN ON ONE TRUE MOTHER IS ONE CHROMOSOME, and it is reported rather than buried. On the
second row the true mother carries on NO chromosome and reads absent on 10 of 22; a verdict of
`none` needs absent on at least 11 of those 22, so she is one chromosome from being refused. She is
held in by the heterozygote-enrichment arm of the existing verdict, not by the absence count. That
margin belongs to `parentGenome`'s shipped bars (`ABSENT_MIN` 10, `present === 0 && absent >= half
the chromosomes read`), not to anything added here: this item added no bar and moved none. Widening
it is a change to those constants and would be its own pre-registered item.

## The haploid case, measured, and it cannot be caught: CONFIRMED AS STATED IN ADVANCE

A real pronucleus array read against two real measured egg donor arrays of the same series:

  pronucleus, egg donor A    none, 22 of 22 without that genome, D -0.6090, not refused
  pronucleus, egg donor B    none, 21 of 21 without that genome, D -0.6561, not refused

Those numbers sit inside the stranger range of B2 (-0.6532 to -0.6182). The series' trio manifest
covers only its embryo arrays, so neither donor is established as this pronucleus's mother and
neither is established as a stranger to it. That is the point rather than a gap in the material: on
a haploid array the statistic reads the same whichever the donor is, so one haploid array cannot
name a wrong file, and a refusal taken on the statistic alone would have refused one of these two
donors who may well be this cell's own mother.

The guard that stops it is the sample's own genome count, and this is the measurement that shows the
guard is load-bearing rather than decorative. Nothing further is attempted on one array. The run
level is where the information is, and `findParent.ts` already reports it.

## B3, not a SNP array export: PASS, and it already passed

A real published supplementary spreadsheet of the same paper as the arrays, in the sample slot,
exits 2 with:

  Not scored: the reader could not find the columns it needs, so the chip cannot be checked. No
  marker id column (looked for probeset_id, snp name, name). No chromosome column (looked for chr).
  No position column (looked for position). No genotype call column (looked for genotype).

## B4, another chip: the refusal PASSES and already did; the sentence FAILS the bar as worded

A real Illumina HumanCytoSNP-12 v2.1 GenomeStudio Final Report, 298,563 markers, with only the
proven chip configured, exits 2 with:

  Not scored: this file is not from the UK Biobank Axiom chip, the only chip this tool is proven on,
  so none of its numbers apply. It has no markers on chromosomes 1 to 22. Genome build not
  recognised: no markers on a recognised primary chromosome. No chromosome or position column: a
  Final Report exported without Chr and Position is placed only by the marker map of a chip the tool
  is proven on.

B4 AS WRITTEN WAS NOT MET, and the bar is graded against its own words rather than against what is
convenient. It required that the sentence "prints its measured founder-panel share". It does not.
This real export carries no Chr and no Position column, so the share cannot be taken per chromosome,
and the refusal names "no markers on chromosomes 1 to 22" instead, which reads like a complaint
about a truncated file rather than about the wrong chip.

What is met is the thing the supervisor asked for: the file is refused, it exits 2, and the first
clause names the chip and says none of this tool's numbers apply. What is not met is my own wording
of the evidence. The share path is the better sentence and it is the one
audit/truth/unknown-chip-2026-11-16.txt measured, at 0 of 279,495 autosomal markers on a converted
copy of this same series; it fires on a file that does carry a chromosome column. Making the
sentence read the share off the marker ids where the chromosome column is absent would meet B4 as
written and is a separate item, not something to be done here and then graded by the same hand.

And the run-level refusal, with the second chip's marker map and id map supplied so that both chips
are recognised. One real Axiom array and one real CytoSNP-12 array in one run, exit 2:

  Not scored: the run mixes two chips (<axiom file> UK Biobank Axiom, <cytosnp file> Illumina
  HumanCytoSNP-12 v2.1). Parents and cells are matched marker by marker, so every array of a run
  must be one chip.

The new completeness refusal did not touch that file: the second chip's per-chromosome counts are
not carried, so it is not asked the question, exactly as stated in advance.

## B5, not enough file: PASS

One real Axiom export, three ways. Before is v6.36.0, after is this branch.

  the whole export, 825,656 rows        before: scored, 17.73% heterozygous   after: unchanged
  chromosomes 1 to 10, 489,594 rows     before: scored, 17.25% heterozygous   after: unchanged
  the header and the first 5,000 rows   before: scored, 24.37% heterozygous   after: exit 2

The middle row is the one that must not move, and it does not: a file cut to whole chromosomes is
still scored on what it holds.

The top row is what the bottom row was being compared against, and it is the measurement that makes
this a defect rather than a tidiness. The cut file is the SAME CELL as the whole file. Read whole it
is 17.73% heterozygous; read from 0.6% of itself it is 24.37%, and the tool printed a stage, a
template count and a dropout off that figure with nothing said. A reader had no way to know the
number came from 5,000 markers of chromosome 1.

The sentence:

  Not scored: this file is from the UK Biobank Axiom chip, but there is not enough of it to read. It
  holds 5,000 markers on chromosomes 1 to 22, where this chip carries 803,906, and on no chromosome
  does it hold the half of that chromosome's own markers a reading needs: its fullest is chromosome
  1, with 5,000 of 65,268. A chromosome is read where the file holds at least half the markers the
  chip carries on it; a file cut short is otherwise scored on the chromosomes it does hold.

It says it is FROM the chip rather than not from it, which is the fact: a short Axiom file is not
another chip's and must not be told it is.

## A fifth hole, found while verifying B3 and B4, and closed

With the founder panel off the path the command line wrote one line to stderr and read the file
anyway. On the real CytoSNP-12 array above it then printed, on stdout, with exit 0:

  stage haploid, templates 1 chromatid, dropout 0.020
  0.0% heterozygous is below the 10.5% a diploid reaches at any stage, so this carries one genome.

A biological claim about a file from a chip this tool is not proven on, read off a call rate that is
itself the artefact of the wrong chip. The page has refused this since the panel became a gate and
its sentence already names what cannot be read without one; the command line now prints the same
sentence and exits 2.

This contradicts item 6 of the rule recorded in audit/truth/unknown-chip-2026-11-16.txt ("Without
the panel the chip is not checked and the run log says so"). That item is superseded on the page by
platform.PANEL_UNREADABLE, whose own docstring argues the opposite and whose check asserts the
sentence does not offer carrying on unchecked. The newer position is extended to the other surface.

## B6, nothing else moves: PASS

`npx tsc -b` clean. `scripts/checks.sh` reports "all checks passed", exit 0.

Four existing checks had to change and none of them changed an assertion about the science. All four
were synthetic fixtures holding 1 to 5,000 markers per chromosome, which is under the completeness
bar on every chromosome of this chip, so each was refused for a reason its section was not about:
platform.check.ts and reader.check.ts now build a whole chromosome 21, the chip's smallest, and
crossSurface.check.ts reads its per-chromosome count off the chip instead of writing 2,400 and 5,000
(26s to 34s). The fifth, platform.check.ts section 1, asserted that ten rows of an export are proven,
which is the behaviour this item removes; it now asserts that ten rows read the SHARE of a whole file
and are refused for holding too little of it.

Three guards the repository already had fired correctly and are worth naming, because each would
have let a worse version of this item through. refusals.check.ts required the new cause to be added
to the closed physical list as a decision rather than slipped in as a string. withheld.check.ts
required every number the new record fires on to have words a reader sees, and every gate to have a
sentence. bars.check.ts required the moved constant to be registered as the bar it is.

## The grades in one line

B1 pass (already passed, and short of its own donor-count arm: 8 of 12 arrays run, 0 refused).
B2 pass. B3 pass (already passed). B4 refusal passes, its sentence fails the bar as worded.
B5 pass. B6 pass. Nothing was moved to make any of them read better.

## Withdrawal criteria, each tested

1. A real parent array refused in its own correct slot: NONE. 0 of 4 true mothers, 0 of 1 sperm
   donor, 0 of 4 egg donors in their own slots.
2. A whole real Axiom export refused, or one cut to whole chromosomes refused: NEITHER.
3. A moved record in the existing suites that is not one of the two refusals: NONE. All checks pass.
4. A shipped threshold moved to make either item work: NONE. No number was added and none moved.

## What is still read against a refused slot, stated rather than left to be found

The refusal empties the tallies of the slot `classify` reads, which is the solo parent, and that is
where the mixed-sample misdiagnosis came from. Two other channels that read a parent were checked
and need nothing: `readMotherFromRun` is already gated on the parent being shown, and the other
parent's own-copy segments are already gated on `matShown`, which a `none` verdict already fails.

One is NOT gated: `windowMat`, the window scan over the OTHER parent's absence channel in a
two-parent run. A wrong file in the second slot could in principle raise a segment there. It is left
alone deliberately: that gate would fire on every `none` verdict and not only on a refused one,
including the legitimate case of a cell that genuinely carries nothing of one parent, so closing it
can move existing records and is its own item.

MEASURED, on real arrays, rather than left as a worry. One real trophectoderm cell with its own real
father in the paternal slot and, in the maternal slot, first its own real mother and then a different
real egg donor:

  own mother      father carries, 0 of 22 without him;  mother carries, 10 of 22 without her
                  0 refusals, 0 segments, 23 rows name a parent
  wrong donor     father carries, 0 of 22 without him;  mother none, 21 of 21 without her
                  1 refusal on parent-genome.none, 0 segments, 23 rows name a parent

`windowMat` raised NOTHING on the wrong donor: 0 segments, so the residual is theoretical here and
not demonstrated. The 23 rows that name a parent in the wrong-donor run name the FATHER, who is the
correct file and does carry; nothing in that run is attributed to the refused mother, because
`matShown` already fails on a `none` verdict. So a two-parent run with one good file and one bad one
keeps the reading the good file supports and refuses the bad one by name, which is the behaviour
wanted and was not certain in advance.

An unrelated real-array fact the same run surfaced, recorded because it is the kind of thing that
gets mistaken for a regression later: this cell's own true mother's array reads 34.6% heterozygous
and the run says so ("over the 25% a single diploid reaches on this panel: two people or a
contaminated reaction"). That is a property of that donor array at v6.36.0 and is untouched here.

## DRAFT CHANGELOG PARAGRAPH, for the release that ships this; not in CHANGELOG.md

**A file that is not what its slot says it is is refused, and says which test it failed.** Three of
the four ordinary wrong-file cases already refused, and the two that did not are the two that cost a
reader most. A file with too little of the chip in it to read any chromosome was proven and scored:
the panel share that identifies the chip is a ratio of the rows present, so a real export cut to its
first 5,000 rows read as the chip and was staged at 24.37% heterozygosity where the same file whole
reads 17.73%. Such a file is now refused, with the markers it holds, the markers the chip carries and
the bar; a file cut to whole chromosomes is still scored on what it holds. And an adult whose genome
is in none of a cell that carries two parental genomes is now refused in the parental slot rather
than noted in the limits: on four real embryos against four real egg donors who are not their
mothers, the wrong file is named 4 times out of 4 and no true mother is refused, and the reading that
compared the cell with the wrong person is gone. That reading was not harmless; on one cell it
reported a candidate mixed sample, which tells a reader the embryo is contaminated when the fault is
the file in the slot. On a single haploid product the question cannot be answered and the tool says
so: a pronucleus reads the same against its own parent as against a stranger. The command line also
no longer reads a file whose chip it could not check.
