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

Measured 2026-12-10, on om-dev. E1 first, because it is the bar that can withdraw the rule.

### E1. PASS. The proven chip did not move.

`scripts/scorecard.sh` re-run end to end on the 136 GSE148488 arrays with the likelihood boundary
in place, 30 jobs one at a time:

```
IDENTICAL to audit/validate/scorecards/6.37.0.json: 88 of 88 lines equal
```

No job was killed (`grep -ciE "Killed|out of memory"` on the run log returns 0) and all 30 job
outputs are present. `gains-5.out` holds only the `DONE` sentinel: that shard draws no array where
its siblings are 15 to 44 KB, which is the division the 6.37.0 run used too, and the 88 identical
lines are what settles it either way.

This is the result the rule predicted and the one that could have ended it. The uniparental material
on this chip sits near the genotype error rate, far from h/2, so the likelihood ratio there is
enormous and there is no call near the boundary to move. **The rule stands.**

An earlier attempt at this run was invalid and is recorded as such rather than quietly redone: with
`OM_JOBS=2` the box OOM-killed two `constructed-gains.ts` jobs, which corrupts an output instead of
truncating it. It was discarded, not interpreted, and the job list was rebuilt before the serial
re-run.

### E2. PASS. 102 of 102 known-biparental arrays read biparental.

GSE93353 batch 1, every placenta and cord of a normal pregnancy, scored against its own father with
the mother loaded, on the native PsychArray panel built from all 104 cohort adults:

| | |
|---|---|
| arrays scored | **102** |
| read `biparental`, `diploid`, `bulk` | **102** |
| read uniparental | **0** |
| read unclear | **0** |

The bar was at least 95% biparental and none uniparental. **100%, nothing refused, nothing
uniparental.**

Under the old boundary the expectation was about half of these, since the test asked a biparental
sample to come in above its own mean. P030's placenta, the array that exposed the defect, sat
0.54% below that mean and was called androgenetic.

Two of the 102 were run separately and are included above. `e2.sh` loops over placentas, so the
cords of P106 and P172, whose families have no placenta in batch 1, were never reached by it; they
were scored afterwards by `e2-extra.sh` with the same command, the same panel and the same stated
heterozygosity, and both read biparental and diploid. The gap was in the loop, not in the material,
and is recorded here rather than left as a silent 100.

### E3. PASS. Nothing on known uniparental material changed.

`audit/cases.ts` run twice on the same raw files and the same machine: once at `988cf1a`, the last
commit carrying the old `nonParentalRate > secondParentExpected` test, in a separate worktree, and
once at `9b83681` with the likelihood comparison.

| | before `988cf1a` | after `9b83681` |
|---|---|---|
| gynogenetic | 14 | 14 |
| androgenetic | 7 | 7 |
| biparental | 1 | 1 |
| unclear | 4 | 4 |
| correct | 21 | 21 |
| rows changed | — | **0 of 26** |
| uniparental calls lost | — | **0** |

The material is 7 maternal pronuclei, 8 paternal pronuclei, 3 sperm donor replicates and 8 egg
donor arrays, each labelled by the dissection rather than by this tool. **Not one call moved.**

That is what the code predicted: 12 of the 15 pronuclei read `hetBand` between 0.016 and 0.078,
below the 0.08 zygosity boundary, so they are `uniparental_homozygous` and never enter the branch
this rule changed. The three that do enter it, at 0.18 to 0.27, read `unclear` before and `unclear`
after. A rule that rescued the biparental cases by admitting everything would have turned those
three biparental, and this is the bar that would have caught it.

### E4. PASS. The margin is printed.

Every diploid origin call now carries its own evidence line, measured here on P106's cord:

```
How the genome was separated: 43,208 of 492,548 called autosomal markers carry an allele this
parent lacks, a rate of 8.77%. Two parents predict 8.86%, half this parent's own 17.71%
heterozygosity; one parent predicts this chip's 2.00% genotype error rate. The count favours two
parents by 13768.0 orders of magnitude, and ten to one either way is what this measure reports on.
```

Both hypotheses, both predictions, the observed rate and the margin, in the operator's output
rather than in `notes` the command line never prints. The old call printed `androgenetic` and said
nothing about having decided it by half a per cent.

### What this measurement found beside the rule

None of it is caused by this rule, and the boundary bars above stand on their own. It is recorded
here because it was found while measuring them.

**`audit/zygote-origin.ts` reported success on nothing.** It found 0 pronuclei, because the manifest
it reads needs `gsm,title,material,role,pronucleus` columns and the only `trio_manifest_full.csv`
on this box has none of them. It then printed `resolved and scored: 0`, `CORRECT parent at genome
level 0/0`, and `the foundational call names no wrong parent through the whole pipeline`. It guarded
a missing directory with `NOT RUN` but not an empty result, so the harness protecting the
foundational call was loudest when it had read no array at all. Both routes to that claim are
guarded now, the empty set and the set linkage leaves entirely unresolved, and
`tools/build_zygote_manifest.py` builds the manifest it wants from the GEO titles already recorded
in `audit/cases.ts`.

**It was also scoring without the founder panel.** It called `score.emptyCollected(pat, null)`, two
arguments, where `cli/om.ts:461` calls `score.emptyCollected(parent.pat, mat, founderPanel())` and
the browser fetches the same file. That is the mode the command line calls `--no-panel`: real, kept
for what the tool did before panels existed, and not the one the product runs. Its header claims it
puts every pronucleus through the pipeline "exactly as the browser and the command line do", so
every figure it printed was measured in a configuration the product does not use. It loads the
shipped panel now, and refuses to run if that file is absent, because a number from a configuration
the product never runs is worse than no number.

**What the panel does to the foundational call.** Same arrays, same roles, same machine; the panel
is the only difference:

| | no panel | with the shipped panel |
|---|---|---|
| CORRECT parent at genome level | 11 of 14, 79% | **1 of 14, 7%** |
| WRONG parent | 0 | 0 |
| WRONG CLASS, read biparental | 1 | **0** |
| silent, no uniparental call | 2 | **13** |
| the two arms disagreed on | 1 | **10** |
| zygosity read uniparental | 14 of 14 | 14 of 14 |

In its own configuration the tool gets the zygosity right on all fourteen, one parental genome in
each, and then declines to say which parent on thirteen. Two readings fit that and these numbers do
not separate them: either the panel makes the absence route properly cautious on amplified
single-cell material, in which case 79% was overconfident, or the panel breaks the absence route, in
which case calls that could be made are being refused. One is a tool being truthful and the other is
a defect. **That separation needs its own pre-registration and it is not attempted here.**

**A correction, because the first draft of this section got it wrong twice.** An earlier draft said
the product refuses GSM4774681 while the harness asserts `biparental`; a later one said the whole
pipeline asserts `biparental` on it. Neither is right. The harness asserted `biparental` only
because it was running without the panel. With the panel it reads `uniparental_homozygous` and
`unclear`, which is what the command line reads, so the shipped tool refuses that array rather than
asserting a class. Both drafts reasoned from one configuration and wrote the conclusion as if it
were the tool.

Separately, `audit/cases.ts` also reconstructs the pipeline by hand, calling `classify` with its own
tally, so its accuracy figures carry the same question. That is not investigated here.
