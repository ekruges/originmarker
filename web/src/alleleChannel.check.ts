// Self-check for the allele-channel flatness gate. Run: node src/alleleChannel.check.ts
//
// The constraint this file holds: the cut is the band's own arithmetic, not a figure anyone chose,
// and it may only be reached by changing the window. Everything constructed below exists to pin
// that arithmetic and the shape of the sentence. The judgement of the gate is on real arrays, in
// web/src/HONEST-CHANNELS-2026-12-10-rule.md.
import assert from 'node:assert'
import {
  MID_BAND_LO, MID_BAND_HI, NO_STRUCTURE_DEVIATION, BULK_DEVIATION_LO, BULK_DEVIATION_HI,
  alleleChannelFlat, alleleChannelText,
} from './alleleChannel.ts'
import { accumulateBaf, emptyBafSums, bandDeviation, type ProbeRow } from './ingest.ts'

// --- the cut is a quarter of the band's width, and nothing else ------------------------------
// A derived constant that drifted from its derivation would be a tunable wearing a derivation's
// clothes, so the derivation is asserted rather than described.
{
  assert.equal(NO_STRUCTURE_DEVIATION.toFixed(3), '0.175')
  assert.ok(Math.abs(NO_STRUCTURE_DEVIATION - (MID_BAND_HI - MID_BAND_LO) / 4) < 1e-12)
  // The window is the one parentage.tallyRow counts extremes outside of. If that cut moves, this
  // expectation moves with it, which is the whole reason the two live in one place.
  assert.equal(MID_BAND_LO, 0.15)
  assert.equal(MID_BAND_HI, 0.85)
  // Bulk DNA is an order of magnitude under the no-structure value: the two populations the gate
  // has to tell apart are not adjacent.
  assert.ok(BULK_DEVIATION_HI < NO_STRUCTURE_DEVIATION / 2)
  assert.ok(BULK_DEVIATION_LO < BULK_DEVIATION_HI)
}

// --- a uniform band measures the no-structure value, to the sampling error of the draw ---------
// This is the arithmetic the cut rests on, checked against a band actually filled uniformly rather
// than against the formula a second time.
{
  const s = emptyBafSums()
  const n = 70_001
  for (let i = 0; i < n; i += 1) {
    const baf = MID_BAND_LO + ((MID_BAND_HI - MID_BAND_LO) * i) / (n - 1)
    accumulateBaf({ chrom: '1', genotype: 'NC', baf } as ProbeRow, s)
  }
  const d = bandDeviation(s)
  assert.ok(Math.abs(d - NO_STRUCTURE_DEVIATION) < 1e-4, `a uniform band must read 0.175, read ${d}`)
  assert.ok(alleleChannelFlat(d), 'a uniform band is the case this gate exists for')
}

// --- a clustered band is not flat, and markers outside the band do not enter the mean ----------
{
  const s = emptyBafSums()
  // A heterozygous cluster at 0.5 with the spread unamplified DNA carries, plus homozygous calls at
  // the poles. The poles sit outside the band and must not dilute the statistic toward 0.175, which
  // is exactly what counting them would do: |0 - 0.5| is 0.5.
  for (let i = 0; i < 20_000; i += 1) {
    accumulateBaf({ chrom: '1', genotype: 'AB', baf: 0.5 + (i % 2 ? 0.05 : -0.05) } as ProbeRow, s)
    accumulateBaf({ chrom: '1', genotype: 'AA', baf: 0.01 } as ProbeRow, s)
    accumulateBaf({ chrom: '1', genotype: 'BB', baf: 0.99 } as ProbeRow, s)
  }
  const d = bandDeviation(s)
  assert.ok(Math.abs(d - 0.05) < 1e-9, `the band's own readings decide the mean, read ${d}`)
  assert.ok(!alleleChannelFlat(d), 'a channel with its cluster intact is used')
  assert.equal(s.nBandDev, 20_000, 'only readings inside the band are counted')
}

// --- the sex chromosomes are not counted, matching every other band statistic -----------------
{
  const s = emptyBafSums()
  accumulateBaf({ chrom: 'X', genotype: 'NC', baf: 0.2 } as ProbeRow, s)
  accumulateBaf({ chrom: 'Y', genotype: 'NC', baf: 0.8 } as ProbeRow, s)
  assert.equal(s.nBandDev, 0)
  assert.ok(Number.isNaN(bandDeviation(s)))
}

// --- an array with no B allele frequencies is not declined ------------------------------------
// There is no channel to decline: every allele share reads null, so nothing was asserted that a
// refusal could withhold. Declining here would print a refusal of a claim nobody made.
{
  const s = emptyBafSums()
  accumulateBaf({ chrom: '1', genotype: 'AA', baf: null } as ProbeRow, s)
  assert.ok(Number.isNaN(bandDeviation(s)))
  assert.ok(!alleleChannelFlat(bandDeviation(s)))
  assert.ok(!alleleChannelFlat(Number.POSITIVE_INFINITY))
}

// --- the boundary is the no-structure value itself, inclusive ----------------------------------
// At the value no structure gives there is no structure, so the equality case is declined.
{
  assert.ok(alleleChannelFlat(NO_STRUCTURE_DEVIATION))
  assert.ok(alleleChannelFlat(NO_STRUCTURE_DEVIATION + 0.01))
  assert.ok(!alleleChannelFlat(NO_STRUCTURE_DEVIATION - 0.01))
}

// --- the sentence carries the numbers the gate fired on ---------------------------------------
// A refusal whose reason is a paraphrase of its measurement is the thing withheld.ts exists to
// prevent, so the measurement has to be inside the sentence and not alongside it.
{
  const t = alleleChannelText(0.1763, 184_221)
  assert.ok(t.includes('0.1763'), 'the measured deviation')
  assert.ok(t.includes('184,221'), 'how many markers it was taken over')
  assert.ok(t.includes('0.175'), 'the no-structure value it is judged against')
  assert.ok(t.includes('0.04') && t.includes('0.06'), 'what a working channel reads')
  assert.ok(t.includes('0.15') && t.includes('0.85'), 'the band it was measured in')
  // And it has to say what survives, or a reader cannot tell whether the rows above it still stand.
  assert.ok(/intensity/.test(t) && /genotype calls/.test(t),
    'the sentence must say which channels are unaffected')
  assert.ok(!t.includes('NaN') && !t.includes('undefined'))
  assert.equal(t.trim(), t)
}

console.log('alleleChannel.check.ts ok')
