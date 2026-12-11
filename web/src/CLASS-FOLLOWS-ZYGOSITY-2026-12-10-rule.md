# The class follows the zygosity it was decided from

Written 2026-12-10, before the change, and before anything was run. Ledger entry 4ab holds the
measurement this rests on.

## The defect

`scoreSample` reads zygosity from the alleles when they decide, because that read is better than the
one `classify` makes from the heterozygous band: drop-in fills the band and allele dropout empties
it, while the other parent's alleles in the calls are touched by neither. That is deliberate and it
is right. `scoreSample.ts:848` says so.

What does not happen is the class following. `classify` settles `originClass` at `parentage.ts:1410`
from the band-derived zygosity. When that read is withheld, zygosity is `unknown` there, every
branch misses, and the final `else` sets `unclear`. Then the allele read replaces zygosity with a
confident value and the class is left as it was. **The class was decided from a value that no longer
exists by the time the reader sees it.**

Measured on GSM4774680 against its own sperm donor, the panel being the only difference:

```
WITH the panel:    originClass=unclear      zygosity=unknown                verdict=parent_genome_present
without the panel: originClass=androgenetic zygosity=uniparental_homozygous  verdict=parent_genome_present
```

Every measured quantity is identical across those two runs. Only the label differs. The right answer
is in hand at the moment of printing: one parental genome, the loaded parent present, therefore that
parent's genome alone.

Worse, the final `else` at `parentage.ts:1432` is the only route to `unclear` in the function that
pushes no limit, and the explanation the withheld band does push, beginning "Zygosity is not read
from the band here", is deleted by three separate
`result.limits.filter((l) => !l.includes('Zygosity is '))` lines. So the refusal reaches the
operator with no reason at all.

## The change

One rule, in one place, used twice. `parentage.ts` exports the class a sample with one parental
genome has, given the loaded role and whether that parent is present, and `classify` calls it where
it decided inline before. `scoreSample` calls the same function after it revises zygosity from the
alleles, and only when the class is still `unclear`, so a class already decided is never overwritten.
Where it re-derives, it says so in a note, because a changed answer with no stated reason is the
defect this rule is about.

**Scope, stated so it cannot be widened afterwards.** Only the uniparental direction. If the alleles
say two genomes, zygosity becomes `diploid` and the class for that case needs the second-parent
comparison, which lives on numbers `classify` has already finished with. That direction is left
alone and recorded as open.

## What must hold, with the bars set now

**F1, the bar that withdraws the change.** The GSE148488 scorecard must come out IDENTICAL to
`audit/validate/scorecards/6.37.0.json`, all 88 lines. This change is meant to name a parent where
the tool refused; it is not meant to move a single answer on the validation set. One line different
and the change is withdrawn, not adjusted.

**F2.** `audit/zygote-origin.ts`, with the panel the product loads, must read the correct parent at
genome level on at least 11 of 14 pronuclei, which is what the no-panel path already achieves on the
same arrays, and must name a WRONG parent on none. A single wrong parent withdraws the change.

**F3.** The 102 known-biparental arrays of entry 4y's E2 must still read `biparental diploid`, 102 of
102. This change does not touch the diploid direction, so any movement here is a defect in it.

**F4.** Every sample whose class is re-derived carries a note saying the class follows the allele
read. Checked by reading one report, not by trusting the code.

**F5.** `scripts/checks.sh` passes and `scripts/release-check.sh` exits 0.

**Stated in advance so it cannot be read as a result of this change.** GSM4774681 is androgenetic by
dissection and read `biparental` through the no-panel harness, which ledger 4z and 4aa record as
open and unexplained. If its alleles say two genomes it will go down the diploid route and may read
`biparental` again. That is the open item, not a product of this fix, and it does not count against
F2, which is why F2 is set at 11 of 14 and not 14 of 14.

## If a bar fails

The change is withdrawn and the failure recorded. No bar moves after a result is seen. A recorded
failure here is a real result: it would mean the band-derived class is load-bearing somewhere this
rule did not look.
