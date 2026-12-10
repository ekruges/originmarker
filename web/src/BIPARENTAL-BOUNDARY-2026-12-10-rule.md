# The biparental boundary sits on one hypothesis instead of between two

Pre-registered 2026-12-10, after `PANEL-BY-PLACE-2-2026-12-10-rule.md` recorded the failure and
before anything was changed. The numbers in section 1 are the diagnosis that prompted this file;
the bars in section 3 are set from the two hypotheses, not from them.

## 0. The code as it stands, quoted

`web/src/parentage.ts`, the diploid branch of the origin class:

    } else if (zygosity === 'diploid' && present) {
      if (!Number.isFinite(secondParentExpected)) originClass = 'unclear'
      else if (nonParentalRate > secondParentExpected) originClass = 'biparental'
      else {
        originClass = onlyLoaded
        notes.push(... 'This axis separates by about 1.6x against thirty-fold for absence, so
          treat a near-boundary call as provisional.')
      }

and the expectation it compares against, `secondParentSignal`:

    /** Derived, not fitted. A second parent supplies such an allele only where the first is
     *  homozygous, at the sum over markers of p^2q + q^2p = pq, and the parent's own
     *  heterozygosity is the sum of 2pq over those same markers. So it is exactly half of it. */
    export const secondParentSignal = (parentHeterozygosity: number): number =>
      Number.isFinite(parentHeterozygosity) ? parentHeterozygosity / 2 : NaN

**The derivation is right and I am not touching it.** `h / 2` is what a biparental conceptus
produces, derived from allele frequencies with nothing fitted. The defect is what the number is
used FOR.

## 1. The diagnosis, measured on GSE93353 P030

`h / 2` is the expected value **under the biparental hypothesis**. The test calls a sample
biparental only when it comes in ABOVE its own expectation, so a true biparental conceptus fails
roughly half the time, for no reason but which side of its mean it landed on.

| | |
|---|---|
| father's autosomal heterozygosity | 0.178890 |
| `secondParentExpected`, h/2 | **0.089445** |
| the placenta's observed non-parental rate | **0.088965** |
| margin | **-0.000480, or -0.54%** |

So the tool printed `genome androgenetic`. Independently of the tool, at the 18,948 markers where
the parents are opposite homozygotes, where a biparental child must be heterozygous and nothing
else, the placenta is heterozygous at **18,927 (99.89%)**. The cord reads 18,928 of 18,949. The
answer is biparental and the margin that decided otherwise is half a per cent.

**Why the proven chip never showed this.** The uniparental material in the validation set is
dissected pronuclei and single cells, whose non-parental rate sits near the genotyping error rate,
nowhere near `h / 2`. Normal biparental BULK conceptuses sit exactly at the boundary, because the
boundary IS their mean. The shipped validation set contains no such material, so no accuracy figure
in it could have caught this. The benchmark found it on its first quad.

## 2. The rule

**A boundary between two hypotheses belongs between them, not on one of them.**

State both hypotheses for the non-parental count, and let the count say which it favours.

- **Biparental.** A second parent supplies an allele the loaded parent lacks wherever that parent
  is homozygous: rate `p_bi = h / 2`, exactly as `secondParentSignal` derives it.
- **One parent's genome only** (two sperm, two eggs, or a duplicated complement). No second parent
  contributes, so a non-parental allele can arise only from a miscalled genotype: rate
  `p_one = CHIP.GENOTYPE_ERROR`, the chip's own measured figure, already read elsewhere in the tool.

Given `k` non-parental alleles over `n` markers, the two hypotheses are compared by their binomial
log-likelihoods, which has no free constant:

    L(p) = k * ln(p) + (n - k) * ln(1 - p)

- `L(p_bi) - L(p_one) >= ln(10)` → **biparental**
- `L(p_one) - L(p_bi) >= ln(10)` → **the loaded parent's genome only**
- otherwise → **unclear**, and the limit says which way it leans and by how much

The 10:1 factor is the only choice in this file, it is stated before any measurement, and it is a
convention rather than a fit. Nothing else is tunable: `p_bi` comes from the parent's own
heterozygosity and `p_one` from the chip's measured genotype error.

**Second, unconditionally and whatever the above decides: the hedge must be printed.** The sentence
"treat a near-boundary call as provisional" is pushed to `notes`, and the CLI's origin output does
not print `notes`. An operator reading `genome androgenetic` had no way to learn it was decided by
0.54%. Every origin class now prints the two rates and the margin beside it.

## 3. The bars

A known-answer set exists on both sides of this boundary, which is why this is measurable at all.

- **E1. The proven chip does not move.** `scripts/scorecard.sh` on GSE148488 reproduces the 6.37.0
  scorecard's 88 lines with identical values. The uniparental material there sits near the error
  rate, so the likelihood ratio should be enormous and the call unchanged. **If the scorecard moves,
  this rule is wrong and is withdrawn.**
- **E2. Known biparental conceptuses read biparental.** The GSE93353 quads are normal
  pregnancies, so every placenta and cord is a known-biparental array. At least **95%** must read
  biparental and **none** may read uniparental; the rest may read unclear. Under the shipped code
  the expected share is about half, so this bar separates the two rules by a wide margin.

  **Correction, same day, before the measurement ran: I had written "the 109 quads, 218 arrays".**
  109 is the whole series. Batch 1, the one split into per-sample files, holds 52 fathers, 52
  mothers, 50 placentas and 52 cords, so **50 complete quads and 102 known-biparental arrays**.
  Batch 2 holds the rest and is not split yet. The bar is a share, so it is unchanged; only my
  count of the set was wrong, and the figure in section 1 of the file it came from stands.
- **E3. Known uniparental material still reads uniparental.** Every GSE148488 pronucleus that reads
  uniparental today still does. A rule that rescues the biparental cases by admitting everything is
  no better than the one it replaces, and this is the bar that says so.
- **E4. The margin is visible.** The origin output prints the observed rate, the biparental
  expectation and the margin, checked by the existing prose audits.

All four must pass. E1 and E3 are the ones that can kill it.

## 4. What this file does not decide

- The 50.7% BAF clamping in GSE93353's export. It pushes zygosity onto genotype heterozygosity,
  which is the weaker measure, and it is a property of the deposit rather than of the tool.
- Whether `nonParentalDen` should count markers where the parent is heterozygous. It currently
  does, and that is consistent with the `h / 2` derivation, which sums over all markers. Changing
  one without the other would break the derivation.
- The effective number of independent markers under linkage. The likelihood above treats markers as
  independent, which overstates the evidence on both sides equally. It is the right next question
  and it gets its own file.

## 5. Results

To be filled in after the measurement, pass or fail, with the numbers.
