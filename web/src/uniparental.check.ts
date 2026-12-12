/**
 * Self-check for uniparental.ts. Run: node --experimental-strip-types src/uniparental.check.ts
 *
 * What each block defends, and why it is the thing that would break silently:
 *  - the DIRECTION of both channels, because a sign flip here reads every euploid cell as
 *    uniparental and every uniparental one as euploid, and both outputs look like answers;
 *  - that the no-call rule is the SKIPPING one at this scope, which is the whole difference
 *    between AUC 0.869 and 0.609;
 *  - that the dim cut removes a band that dim probes manufactured, which is the failure mode that
 *    would make amplified single cells read euploid when they are not;
 *  - that the sex chromosomes never enter, because the genotype caller is sex-aware there and
 *    reads non-PAR chrX in a Y-carrying cell at exactly 0.0000 heterozygous, which is its prior;
 *  - that an unmeasured threshold makes NO call;
 *  - that no parent is ever named from one array.
 */
import assert from 'node:assert/strict'
import {
  accumulateUni, bandProminence, emptyUni, readUniparental, runsBetween, uniparentalText,
  whichParent, windowChannels, DIM_SHARE, MIN_KEPT, WINDOW_MARKERS, TRUE_HET_LO, TRUE_HET_HI,
  type WindowMarker,
} from './uniparental.ts'
import { CHIP } from './platform.ts'

/** A deterministic spread, so a failure is a failure and never a seed. */
const rnd = (() => { let x = 12345; return () => ((x = (x * 1103515245 + 12345) & 0x7fffffff) / 0x7fffffff) })()

/**
 * A window of markers. `hetShare` of them are heterozygous with a BAF in the middle band; the rest
 * are homozygous at a pole. `dimBand` pins the dimmest `DIM_SHARE` at 0.5 without calling them
 * heterozygous, which is what a dim probe's regressed B-allele estimate does.
 */
function window(o: {
  n?: number; hetShare: number; dimBand?: boolean; nocallAt?: readonly number[]
}): WindowMarker[] {
  const n = o.n ?? WINDOW_MARKERS
  const ms: WindowMarker[] = []
  for (let i = 0; i < n; i++) {
    const dim = o.dimBand === true && i < Math.floor(n * DIM_SHARE)
    const het = !dim && rnd() < o.hetShare
    ms.push({
      // The dim ones are dim BY INTENSITY, which is what the cut selects on.
      log2R: dim ? -1.4 + rnd() * 0.1 : rnd() * 0.2 - 0.1,
      baf: dim ? 0.5 + (rnd() - 0.5) * 0.02 : het ? 0.5 + (rnd() - 0.5) * 0.1 : (rnd() < 0.5 ? 0.02 : 0.98),
      genotype: o.nocallAt?.includes(i) === true ? 'NC' : het ? 'AB' : (rnd() < 0.5 ? 'AA' : 'BB'),
    })
  }
  return ms
}

// 1. The band's direction. A diploid window carries a middle band; a uniparental one carries none.
{
  const dip = windowChannels(window({ hetShare: 0.10 }))
  const uni = windowChannels(window({ hetShare: 0 }))
  assert.ok(dip && uni, 'both windows are readable')
  assert.ok(dip.band > uni.band,
    `a window with heterozygous markers reads a HIGHER band than one without, got ${dip.band} against ${uni.band}`)
  assert.ok(uni.band <= 0.02,
    `a window with no heterozygous marker reads essentially no band, got ${uni.band}`)
  assert.ok(dip.het > uni.het, 'and a higher heterozygous share')
}

// 2. The run's direction, and that it is the LONGER one that means uniparental.
{
  const dip = windowChannels(window({ hetShare: 0.10 }))
  const uni = windowChannels(window({ hetShare: 0 }))
  assert.ok(dip && uni)
  assert.ok(uni.lmaxSk > dip.lmaxSk,
    `the homozygous run is LONGER without heterozygous markers, got ${uni.lmaxSk} against ${dip.lmaxSk}`)
  // IN KEPT MARKERS, not raw ones: the run is counted after the dim third is dropped, exactly as
  // the sweep that measured the thresholds counted it. A threshold of 413.8 is 413.8 survivors.
  const kept = WINDOW_MARKERS - Math.floor(WINDOW_MARKERS * DIM_SHARE)
  assert.equal(uni.lmaxSk, kept,
    `with no heterozygous marker at all the run is every surviving marker, ${kept} of ${WINDOW_MARKERS}`)
}

// 3. A no-call is SKIPPED by lmaxSk and BREAKS the run for lmax. This is the 0.869 against 0.609.
// A stretch of no-calls in the middle, so the dim cut cannot drop all of them by chance.
{
  const mid = Math.floor(WINDOW_MARKERS / 2)
  const nocallAt = Array.from({ length: 30 }, (_, k) => mid + k)
  const c = windowChannels(window({ hetShare: 0, nocallAt }))
  const clean = windowChannels(window({ hetShare: 0 }))
  assert.ok(c && clean)
  assert.ok(c.lmaxSk > c.lmax * 1.5,
    `the skipping form reads a much longer run than the breaking one: got ${c.lmaxSk} against ${c.lmax}. `
    + 'This gap is the whole difference between AUC 0.869 and 0.609 on this class.')
  assert.ok(c.lmaxSk >= clean.lmaxSk - nocallAt.length,
    'the no-calls leave the sequence rather than ending the run, so the run loses at most their count')
  assert.ok(c.lmax < clean.lmaxSk * 0.75,
    `the breaking form is cut by the no-call stretch, got ${c.lmax} against ${clean.lmaxSk}`)
}

// 4. The dim cut removes a band that dim probes manufactured out of nothing.
{
  const ms = window({ hetShare: 0, dimBand: true })
  const withCut = windowChannels(ms)
  // The same markers with the cut defeated: every intensity equal, so the quantile keeps them all.
  const flat = ms.map((m) => ({ ...m, log2R: 0 }))
  const noCut = windowChannels(flat)
  assert.ok(withCut && noCut)
  assert.ok(noCut.band > withCut.band + 0.5,
    `dim probes pinned at 0.5 manufacture a band, ${noCut.band} against ${withCut.band} once the `
    + 'dim third is dropped. Without the cut this cell reads as having two parents.')
}

// 5. The sex chromosomes never enter the tally.
{
  const t = emptyUni()
  for (const m of window({ hetShare: 0, n: 400 })) {
    accumulateUni({ chrom: 'X', pos: 1, log2R: m.log2R, baf: m.baf, genotype: m.genotype }, t)
    accumulateUni({ chrom: 'Y', pos: 1, log2R: m.log2R, baf: m.baf, genotype: m.genotype }, t)
  }
  assert.equal(t.markers, 0, 'no sex-chromosome marker is counted')
  assert.equal(readUniparental(t).windows, 0, 'and no window is built from them')
}

// 6. A window too thin after the dim cut is not read at all rather than read badly.
{
  assert.equal(windowChannels(window({ hetShare: 0, n: MIN_KEPT })), null,
    'a window whose survivors fall below the floor returns null')
  assert.ok(Number.isNaN(bandProminence(Array.from({ length: MIN_KEPT - 1 }, () => 0.5))),
    'and the band itself is NaN below the floor rather than a number')
}

// 7. An unmeasured threshold makes NO call, and says which claim is not read.
{
  const t = emptyUni()
  for (let w = 0; w < 3; w++) {
    for (const m of window({ hetShare: 0 })) {
      accumulateUni({ chrom: '1', pos: w * 1e6, log2R: m.log2R, baf: m.baf, genotype: m.genotype }, t)
    }
  }
  const r = readUniparental(t)
  assert.ok(r.windows >= 3, `the windows are built, got ${r.windows}`)
  assert.ok(Number.isFinite(r.lmaxSk) && Number.isFinite(r.band), 'and both channels are measured')
  if (CHIP.UNIPARENTAL_SCORE.bandMax === null || CHIP.UNIPARENTAL_SCORE.runMin === null) {
    assert.equal(r.uniparental, null,
      'with no measured threshold on this chip the call is withheld, not guessed')
    assert.equal(r.channel, null)
    assert.match(r.why, /no threshold for this claim has been measured/)
    assert.match(uniparentalText(r), /not read on this array/)
  } else {
    assert.equal(r.uniparental, true,
      'a genome with no heterozygous marker anywhere reads uniparental once a threshold exists')
  }
  // The limit of the truth travels with every reading, measured or not.
  assert.match(uniparentalText(r), /AGREEING WITH HER METHOD/,
    'the circularity of the labels is printed with the reading and never dropped')
  assert.match(uniparentalText(r), /below chance/,
    'and so is the fact that intensity cannot answer this class')
}

// 8. No parent is ever named from one array, and the Y says only what it can.
{
  const noY = whichParent(true, false)
  assert.doesNotMatch(noY, /\bis maternal\b/,
    'uniparental material with no Y is NOT called maternal: the absence of a Y is not evidence')
  assert.match(noY, /needs the parents' own genotypes/)
  const withY = whichParent(true, true)
  assert.match(withY, /paternal in origin/,
    'a Y can only have come from a father, so Y-bearing uniparental material is paternal')
  assert.doesNotMatch(whichParent(false, true), /uniparental/,
    'and with two contributions present the Y names a contribution, not an origin for the genome')
  // A Y that could not be read is not an absent Y.
  const unread = whichParent(true, null)
  assert.match(unread, /could not be read/)
  assert.doesNotMatch(unread, /paternal in origin/,
    'an unreadable Y does not orient the claim either way')
  assert.doesNotMatch(unread, /no Y chromosome is present/,
    'and is never reported as an absent Y, which would withdraw an orientation the data may support')
}

// 9. runsBetween, the primitive both run channels rest on.
{
  assert.equal(runsBetween([]), 0)
  assert.equal(runsBetween([false, false, false]), 3, 'no break is one run of everything')
  assert.equal(runsBetween([true, true]), 0, 'all breaks is no run')
  assert.equal(runsBetween([false, true, false, false]), 2, 'the longest stretch between breaks')
  assert.equal(runsBetween([false, false, true, false]), 2, 'and it may be the first one')
}

// 10. The band window is the one the thresholds were measured with.
{
  assert.equal(TRUE_HET_LO, 0.2)
  assert.equal(TRUE_HET_HI, 0.8)
  assert.equal(WINDOW_MARKERS, 1000)
  assert.equal(MIN_KEPT, 150)
  assert.ok(Math.abs(DIM_SHARE - 1 / 3) < 1e-12)
}

console.log('uniparental.check ok')
