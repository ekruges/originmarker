/**
 * clusterCentres self-check.
 *
 * The constraints, each stated as what breaks if it does not hold:
 *
 *  - A cell AT a centre reads exactly 0, 0.5 or 1. If the piecewise reading is off by a centre,
 *    every heterozygote on the array drifts out of the project's own het band and a diploid sample
 *    reads as homozygous.
 *  - The fraction is monotone in theta and clamped at the ends. An extrapolating fraction puts a
 *    value outside [0, 1], and every band test downstream is written against [0, 1].
 *  - An unresolved marker returns NULL WITH A NAMED REASON, in both channels independently. This
 *    is the discipline the whole stage exists for: a wrong B allele fraction carried silently is
 *    far worse than no B allele fraction, because the absence is visible and the wrong number is
 *    not.
 *  - The two channels resolve independently. A monomorphic marker has a measured R and no second
 *    centre, so it must give a log R ratio and no fraction. Tying them together would throw away
 *    a real measurement at every monomorphic marker on the chip.
 *  - R expectation is flat outside the outermost resolved centre, not extrapolated down a slope.
 *  - A run naming two cohorts is refused. Both cohorts' fractions are in [0, 1] and both look
 *    like allele fractions, so nothing else downstream can see the difference.
 *  - The real centres a real cohort measured, applied to real cells, give what the estimation pass
 *    gives. The two sides are written in different languages off one rule, and parity is the only
 *    thing that establishes they read the same cell the same way.
 */
import assert from 'node:assert'
import {
  type CentreTable, type MarkerCentres, CLASS_MISSING, MIN_CLUSTER_N, MIN_SEPARATION,
  MIXED_COHORTS, NO_CELL, NO_CENTRES, NO_EXPECTATION, TOO_CLOSE, bafResolved, expectedR,
  lrrResolved, normaliseCell, provenanceSays, refuseMixedCohorts, resolution, thetaR,
} from './clusterCentres.ts'
import { gates } from './ingest.ts'

const table = (centres: Record<string, MarkerCentres>, over: Partial<CentreTable> = {}): CentreTable => ({
  cohort: 'GSE39332 control blood', platform: 'HumanCytoSNP-12 v2.1', arrays: 846,
  digest: 'd0'.repeat(32), centres: new Map(Object.entries(centres)), ...over,
})

/** A marker with all three classes, at the cluster positions this chip really shows: the AB
 *  centre sits well above 1/2 because the B channel reads brighter at a heterozygote. */
const three: MarkerCentres = { theta: [0.07, 0.60, 0.94], r: [14000, 19000, 18000], n: [220, 300, 260] }
/** Monomorphic in the cohort: one class, so R has an expectation and a fraction does not. */
const one: MarkerCentres = { theta: [0.05, null, null], r: [15000, null, null], n: [846, 0, 0] }
/** Two classes: a fraction is still refused, because the third centre was never measured and
 *  extrapolating it is the forcing the rule rejects. */
const two: MarkerCentres = { theta: [0.06, 0.58, null], r: [14000, 19000, null], n: [800, 40, 3] }
/** Three classes but the upper pair is closer than MIN_SEPARATION. */
const close: MarkerCentres = { theta: [0.07, 0.60, 0.66], r: [14000, 19000, 18000], n: [220, 300, 260] }

const t = table({ three, one, two, close })

// --- the polar form ----------------------------------------------------------------------------
// theta is 0 with no B signal, 1 with no A signal, and 1/2 on an equal pair. Any other scaling
// puts the cells and the centres on different axes.
assert.strictEqual(thetaR(1000, 0).theta, 0)
assert.strictEqual(thetaR(0, 1000).theta, 1)
assert.ok(Math.abs(thetaR(1000, 1000).theta - 0.5) < 1e-12)
assert.strictEqual(thetaR(1200, 800).r, 2000)

// --- a cell at each centre ---------------------------------------------------------------------
const at = (theta: number) => {
  // a cell with the given theta and an R equal to its own expectation, so the ratio is exactly 1
  const ang = (theta * Math.PI) / 2
  const r = expectedR(three, theta)!
  const x = (r * Math.cos(ang)) / (Math.cos(ang) + Math.sin(ang))
  const y = r - x
  return normaliseCell(t, 'three', x, y)
}
assert.ok(Math.abs(at(0.07).baf! - 0) < 1e-9, 'AA centre reads 0')
assert.ok(Math.abs(at(0.60).baf! - 0.5) < 1e-9, 'AB centre reads 0.5')
assert.ok(Math.abs(at(0.94).baf! - 1) < 1e-9, 'BB centre reads 1')
for (const th of [0.07, 0.3, 0.6, 0.8, 0.94]) {
  assert.ok(Math.abs(at(th).log2R!) < 1e-9, `R on the expectation curve gives log2R 0 at ${th}`)
}

// --- monotone and clamped ----------------------------------------------------------------------
let prev = -1
for (let i = 0; i <= 100; i++) {
  const b = at(i / 100).baf!
  assert.ok(b >= 0 && b <= 1, 'a fraction never leaves [0, 1]')
  assert.ok(b >= prev, 'a fraction never falls as theta rises')
  prev = b
}
assert.strictEqual(at(0.01).baf, 0, 'below the AA centre is clamped, not extrapolated negative')
assert.strictEqual(at(0.99).baf, 1, 'above the BB centre is clamped, not extrapolated past one')

// --- an unresolved marker names its reason and returns null ------------------------------------
const mono = normaliseCell(t, 'one', 9000, 300)
assert.strictEqual(mono.baf, null, 'a monomorphic marker carries NO fraction')
assert.strictEqual(mono.bafUnresolved, CLASS_MISSING)
assert.ok(mono.log2R !== null, 'but it does carry a log R ratio: its one R centre is measured')
assert.strictEqual(mono.lrrUnresolved, null)

const pair = normaliseCell(t, 'two', 9000, 7000)
assert.strictEqual(pair.baf, null, 'two classes is not three: no fraction')
assert.strictEqual(pair.bafUnresolved, CLASS_MISSING)
assert.ok(pair.log2R !== null)

const tight = normaliseCell(t, 'close', 9000, 7000)
assert.strictEqual(tight.baf, null)
assert.strictEqual(tight.bafUnresolved, TOO_CLOSE)
assert.strictEqual(bafResolved(close), TOO_CLOSE)
assert.strictEqual(lrrResolved(close), null)

const absent = normaliseCell(t, 'not-on-this-chip', 9000, 7000)
assert.strictEqual(absent.baf, null)
assert.strictEqual(absent.log2R, null)
assert.strictEqual(absent.bafUnresolved, NO_CENTRES)
assert.strictEqual(absent.lrrUnresolved, NO_CENTRES)

// A cell nothing measured. Both channels zero is this series' own not-a-number case, and a
// negative bead intensity is refused rather than clamped: zero is a reading and -1 is not.
for (const [x, y] of [[0, 0], [-1, 5000], [5000, -1], [NaN, 5000], [5000, Infinity]]) {
  const c = normaliseCell(t, 'three', x, y)
  assert.strictEqual(c.baf, null)
  assert.strictEqual(c.log2R, null)
  assert.strictEqual(c.bafUnresolved, NO_CELL)
}
// A marker with no class at all resolves neither channel.
const empty: MarkerCentres = { theta: [null, null, null], r: [null, null, null], n: [3, 2, 1] }
assert.strictEqual(lrrResolved(empty), NO_EXPECTATION)
assert.strictEqual(expectedR(empty, 0.5), null)

// --- the flat extension, and the interpolation between centres ---------------------------------
assert.strictEqual(expectedR(one, 0.0), 15000, 'flat below the only centre')
assert.strictEqual(expectedR(one, 1.0), 15000, 'flat above the only centre')
assert.strictEqual(expectedR(three, 0.0), 14000)
assert.strictEqual(expectedR(three, 1.0), 18000)
assert.ok(Math.abs(expectedR(three, 0.335)! - 16500) < 1, 'halfway between AA and AB')
assert.ok(Math.abs(expectedR(two, 0.32)! - 16500) < 1, 'two centres interpolate between themselves')
assert.strictEqual(expectedR(two, 0.9), 19000, 'and hold flat above the upper one')

// --- every value carries its cohort ------------------------------------------------------------
for (const c of [at(0.5), mono, pair, absent]) {
  assert.strictEqual(c.cohort, 'GSE39332 control blood')
  assert.strictEqual(c.digest, 'd0'.repeat(32))
}

// --- a run naming two cohorts is refused -------------------------------------------------------
const other = table({ three }, { digest: 'ab'.repeat(32), cohort: 'some other cohort', arrays: 12 })
assert.strictEqual(refuseMixedCohorts([t, t]), null, 'one cohort, named twice, is one cohort')
const refusal = refuseMixedCohorts([t, other])!
assert.ok(refusal.startsWith(MIXED_COHORTS))
assert.ok(refusal.includes('846 arrays') && refusal.includes('12 arrays'),
  'the refusal names both cohorts, so a reader can see which two were mixed')

// --- the provenance a derived channel carries into the application --------------------------
// `ingest.gates` raises this and `Syngamy.tsx` renders it, so a reader of a sample whose channels
// were DERIVED sees which cohort derived them. Absent on a file that carried its own channels: a
// gate raised on every sample would be noise, and the distinction being reported is exactly the
// one between a measured channel and an estimated one.
const says = provenanceSays(t)
assert.ok(says.includes('GSE39332 control blood') && says.includes('846 control arrays'))
assert.ok(says.includes(t.digest.slice(0, 12)), 'the digest is named, not just the cohort label')
const profile = {
  id: 's', markers: 1e5, called: 9e4, callRate: 0.9, hetRate: 0.3, nocallRate: 0.1,
  byChrom: new Map(), chrXHetRatio: 1, sex: 'female' as const, product: 'bulk', idPrefix: '',
  coding: { verdict: 'consistent' as const, detail: '', tested: 0, agreed: 0 },
  build: { build: 'GRCh37' as const, detail: '', sums: { GRCh37: 0, GRCh38: 0, tested: 0 } },
  hetBafSd: 0.09, hetBand: 0.16,
}
assert.ok(!gates(profile).some((g) => g.name === 'normalised channels'),
  'a file that delivered its own channels raises no provenance gate')
const raised = gates({ ...profile, normalisedBy: t }).find((g) => g.name === 'normalised channels')!
assert.strictEqual(raised.verdict, 'report_only', 'provenance is reported, not passed or failed')
assert.strictEqual(raised.value, 846)
assert.ok(raised.detail.includes('GSE39332 control blood'))

// --- the resolution counts bar 1 is read off ---------------------------------------------------
const res = resolution(t)
assert.deepStrictEqual([res.markers, res.baf, res.lrr], [4, 1, 4])
assert.ok(Math.abs(res.bafFraction - 0.25) < 1e-12)
assert.ok(Math.abs(res.lrrFraction - 1) < 1e-12)

// The two constants are the rule's, not this file's: a change here without a change there is how
// the Python side and this side come to disagree about which markers resolved.
assert.strictEqual(MIN_CLUSTER_N, 20)
assert.strictEqual(MIN_SEPARATION, 0.10)


// --- parity with the estimation side, on real centres and real cells --------------------------
//
// These are three real markers of the HumanCytoSNP-12 v2.1 matrix, with the centres the 846
// control blood arrays of GSE39332 actually put them at, and six real cells of each. The expected
// values were computed by `audit/norm/xynorm.py`, which is the other half of the stage and is
// written in another language off the same rule file.
//
// WHY PARITY IS THE TEST THAT MATTERS HERE. Both sides implement a piecewise reading off three
// centres, and the ways they can silently disagree are exactly the ways that do not throw: a
// different polar convention, a different clamp at the ends, a different choice of which centres
// are available at a two-class marker, a strict-versus-inclusive boundary at a centre. Every one
// of those produces a number in [0, 1] that looks like an allele fraction. Nothing but comparing
// them on real cells finds it.
//
// Note what the second marker establishes: it resolved AB and BB and NOT AA, so its R expectation
// is held flat below the AB centre, and the available centres are not the first ones in the array.
// A reading that assumed the resolved classes were contiguous from AA would get it wrong.
//
// Generated by audit/norm/fixture.py. No array is named: a cell is identified by its column
// position in the matrix and the key from position to accession lives untracked beside the run.
const REAL: Record<string, MarkerCentres> = {
  three: { theta: [0.09701573848724365, 0.5525870323181152, 0.9647333025932312], r: [18699.310546875, 20561.775390625, 19115.642578125], n: [270, 411, 165] },
  one: { theta: [0.04697497934103012, null, null], r: [23357.375, null, null], n: [822, 14, 10] },
  two: { theta: [null, 0.4944620430469513, 0.9759689569473267], r: [null, 44750.890625, 34168.34375], n: [5, 100, 741] },
}
const CELLS: [string, number, number, number | null, number | null][] = [
  ['three', 13220, 10209, 0.35297932203095306, 0.2272762071375971],
  ['three', 21224, 1849, 0.0, 0.30322052027024327],
  ['three', 1710, 21322, 0.9809770954615615, 0.26473954680767176],
  ['three', 12726, 13598, 0.4654211228718009, 0.3654797009170111],
  ['three', 9030, 10337, 0.4893658794115054, -0.08358237560304461],
  ['three', 17778, 1272, 0.0, 0.026805919527671574],
  ['one', 27132, 1868, null, 0.3121747530461681],
  ['one', 29687, 2159, null, 0.44723402771873405],
  ['one', 30000, 1627, null, 0.4372785673590879],
  ['one', 28746, 1965, null, 0.3948773423764176],
  ['one', 23063, 1455, null, 0.0699631520726977],
  ['one', 21978, 1459, null, 0.004909765479335735],
  ['two', 32082, 19532, null, 0.20584604649799096],
  ['two', 2159, 32338, null, -0.003172211582222208],
  ['two', 1901, 34898, null, 0.09719076147487064],
  ['two', 1997, 30657, null, -0.08143931664144179],
  ['two', 26619, 22068, null, 0.12162021228492861],
  ['two', 1390, 38661, null, 0.22917794715947648],
]

const real = table(REAL, { digest: 'a978ab4200e3e506f86725fee9e30469a2c73dacba0081fc87e2fdc9451ff566' })
for (const [marker, x, y, baf, log2R] of CELLS) {
  const got = normaliseCell(real, marker, x, y)
  if (baf === null) assert.strictEqual(got.baf, null, `${marker} carries no fraction`)
  else assert.ok(Math.abs(got.baf! - baf) < 1e-7, `${marker} ${x}/${y} fraction ${got.baf} vs ${baf}`)
  assert.ok(Math.abs(got.log2R! - log2R!) < 1e-7, `${marker} ${x}/${y} log2R ${got.log2R} vs ${log2R}`)
}
// The two-class marker's own shape, stated rather than left to the cells above: no fraction
// because the third centre was never measured, a log R ratio because two of them were.
assert.strictEqual(bafResolved(REAL.two), CLASS_MISSING)
assert.strictEqual(lrrResolved(REAL.two), null)
assert.strictEqual(expectedR(REAL.two, 0.0), 44750.890625, 'flat below the lowest centre that resolved')
assert.strictEqual(expectedR(REAL.two, 1.0), 34168.34375, 'flat above the highest')

console.log(`clusterCentres: ok, including ${CELLS.length} real cells against the estimation side`)
