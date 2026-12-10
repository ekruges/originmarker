# The flat allele channel is a property of the array, not of the configuration

Written 2026-12-10, before the measurement, in the shape every other rule file in this directory
takes: the claim, the rule, the bars, and what a failure means. Nothing below was written after
seeing a result. The results go in a separate section at the end, whatever they are.

## 0. The defect this is about, and how it was found

6.37.0 ships `alleleChannelFlat(profile.bandDeviation)`, which declines the allele channel where
the readings inside the band sit as far from 0.5 as a band holding no central cluster would put
them. The cut is `(0.85 - 0.15) / 4 = 0.175`, the band's own arithmetic.

The decline is wired at `scoreSample.ts` under

    if (alleleChannelDeclined && mat && allDosage.length)

and the `annotate` row that would name a parent carries the same three-part condition. **`mat` is
the maternal array.** So the decline cannot fire unless two parents are loaded.

The 6.37.0 scorecard shows this directly. `allele-channel.flat: 3` appears under `census-two` and
under neither `census-meas1` nor `census-recon`. The same corpus, the same arrays, the same flat
channels, and in the one-parent configurations nothing is declined and nothing is recorded.

The one-parent configuration is the one the laboratory sends. So the gate as shipped protects the
configuration that needs it least.

The lane that built the gate gave a reason for stopping at `mat`, and for the origin row the reason
holds: with one parent the origin falls through to `callHomologue`, which reads a heterozygous CALL
rate against the cell's own other chromosomes. That is a genotype reading. It does not ask where a
B allele frequency sits, so a flat band does not touch it.

The reason does not cover `scanAlleleGains`. In the one-parent branch the shares it is handed are

    own = 1 - r / (2 * level)

where `r` is the share, at markers where the loaded parent is homozygous, of the allele that parent
lacks, and `level` is the median `r` over the cell's disomic chromosomes. `r` is a B allele
frequency reading. The existing guard, `if (!Number.isFinite(level) || level <= 0) return null`,
catches an array whose readings vanish. It does not catch an array whose readings are pushed to the
edges of the band, which is what a high `bandDeviation` measures: those readings are extreme, not
absent, so `level` is finite and positive and the scan proceeds.

## 1. The rule

A channel the tool has measured as carrying no structure carries no structure for every claim that
reads it, however many parents are loaded. Where `alleleChannelFlat(profile.bandDeviation)` holds:

- `scanAlleleGains` is not run and `alleleGain` is not set, in **every** parental configuration.
- The decline is recorded as a refusal with `gate: 'allele-channel.flat'` in every configuration,
  not only where two parents are loaded, so the census that scores refusals can see it.
- `callHomologue` and the one-parent copy state are not touched. They read genotype calls and a
  self-referenced level, not a position inside the band, and the argument above covers them.

## 2. The measurement that decides whether this ships at all

Run on om-dev against `/root/scdata` (GSE148488, 136 arrays, already fetched and sha256-checked),
in the one-parent configuration, on the build as shipped.

**The first question is whether the defect does anything.** Requirement 12 of the requirements
audit refuses a module the application does not call, and the same principle refuses a guard that
guards nothing.

- **B1. Reach.** The number of arrays where the channel is flat AND the one-parent
  `scanAlleleGains` currently sets at least one `alleleGain`. **If this is 0 the change does not
  ship**, the finding is recorded as theoretical, and this file says so. No code is written to
  cover a case that does not occur.
- **B2. Direction.** For every `alleleGain` set on a flat-channel array, its verdict against
  Table S3. A call the published truth contradicts is a wrong call the gate would have prevented.
  A call the published truth confirms is a right call the gate would destroy, and if the confirmed
  ones outnumber the contradicted ones the rule in section 1 is wrong and is withdrawn.
- **B3. No collateral.** On the corpus's bulk adult arrays, which are known-diploid blood and must
  have a good channel, the number of arrays newly declined must be **0**. A gate that declines
  material with a sound channel is a worse defect than the one it fixes.
- **B4. Census does not get worse.** In `census-meas1` and `census-recon`, the lost-parent
  confirmed SHARE must not fall and the contradicted SHARE must not rise, against 6.37.0's
  91/102 = 0.892 and 7/102 = 0.069 for `census-meas1`, and 90/102 = 0.882 and 8/102 = 0.078 for
  `census-recon`. Shares, not counts: a gate that withholds claims lowers both numerators, and a
  count read as accuracy is the error recorded in ledger entry 4p.
- **B5. Consistency.** No array declined in the one-parent configuration may have a
  `bandDeviation` below 0.175, and every array declined in the two-parent configuration must also
  be declined in the one-parent configuration. This is arithmetic, so a failure here is a wiring
  bug, not a result.

All five bars must pass. B1 at 0 stops the change on its own.

## 3. What is not being decided here

The cut itself. 0.175 is the band's own arithmetic and there is nothing in it to tune, which is why
no bar below asks whether a different cut would score better. If a bar fails, the rule in section 1
is withdrawn or narrowed. The cut is not moved.

## 4. Results

To be filled in after the measurement, pass or fail, with the numbers.
