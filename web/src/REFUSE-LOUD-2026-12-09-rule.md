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

Written only after the runs, and nothing above is edited to match it.
