/**
 * Self-check for arrayProfile.ts. Run: node --experimental-strip-types src/arrayProfile.check.ts
 *
 * The one thing this file exists to defend: THAT A REFUSAL IS NEVER A DEFAULT. Every assertion
 * below is a case where the array cannot answer and the module must say so rather than return the
 * value of the one platform this project has measured. That substitution is what let a whole cohort
 * read its chrX a copy out with nothing noticing.
 */
import assert from 'node:assert/strict'
import {
  arrayProfileText, isMeasured, markerDensity, readArrayProfile, sexMatchedReference, valueOr,
  LEVEL_ONE,
} from './arrayProfile.ts'

// The two pipelines, as measured: a male cell's chrX reads -0.009 in the sex-matched cohort and
// -0.39 in the other three.
{
  const matched = sexMatchedReference(-0.009, true)
  const plain = sexMatchedReference(-0.39, true)
  assert.ok(isMeasured(matched) && isMeasured(plain), 'a Y-bearing cell answers the question')
  assert.equal(matched.value, true, 'chrX level in a one-X cell means the reference is sex-matched')
  assert.equal(plain.value, false, 'chrX a copy down means the reference holds both sexes')
  assert.match(matched.how, /must not be taken against the autosomal zero/,
    'and the sex-matched case says what the caller must not then do')
}

// A cell with no Y cannot answer, and must not be answered anyway.
{
  const noY = sexMatchedReference(0.0, false)
  assert.ok(!isMeasured(noY), 'a cell with two X chromosomes does NOT answer this question')
  assert.match(noY.refused, /read level against a sex-matched reference and against a plain one/)
  // The failure this guards: a default would read 'not sex-matched' and be wrong half the time.
  assert.equal(valueOr(noY, false), false, 'valueOr makes the caller name its own fallback')
}

// A Y that could not be read is not an absent Y.
{
  const unread = sexMatchedReference(-0.009, null)
  assert.ok(!isMeasured(unread))
  assert.match(unread.refused, /could not be read/)
  assert.doesNotMatch(unread.refused, /carries no Y/,
    'an unreadable Y is refused as unreadable, never reported as absent')
}

// A Y-bearing cell whose chrX gave no median is refused too, rather than read as level.
{
  const noX = sexMatchedReference(null, true)
  assert.ok(!isMeasured(noX))
  assert.match(noX.refused, /gave no median/)
  const nan = sexMatchedReference(Number.NaN, true)
  assert.ok(!isMeasured(nan), 'and NaN is not a reading either')
}

// The boundary sits a half copy out, so neither measured value is near it.
{
  assert.ok(LEVEL_ONE < 0, 'one copy is BELOW two copies: a sign flip here inverts every answer')
  const half = LEVEL_ONE / 2
  assert.ok(-0.009 > half && -0.39 < half,
    `both measured pipelines sit clear of the boundary ${half.toFixed(3)}, so nothing turns on it`)
}

// Marker density, and its refusal.
{
  const m = markerDensity(new Map([['1', 7310], ['2', 370]]), new Map([['1', 10e6], ['2', 10e6]]))
  assert.ok(isMeasured(m))
  assert.ok(Math.abs(m.value.high - 731) < 1 && Math.abs(m.value.low - 37) < 1,
    'the range is the measured 37 to 731 markers per megabase')
  assert.match(m.how, /range BETWEEN WHOLE CHROMOSOMES/,
    'the field says which range it is, because the local range is far wider and decides a '
    + 'different question')
  assert.match(m.how, /37 to 731/,
    'and it names the local range rather than letting this one stand in for it')
  assert.ok(!isMeasured(markerDensity(new Map([['1', 10]]), new Map([['1', 1e6]]))),
    'one chromosome is not a range and is refused')
  assert.ok(!isMeasured(markerDensity(new Map([['1', 10]]), new Map())),
    'and a span nobody measured is not a density')
}

// The whole profile: every field either measured or refused, and material ALWAYS refused.
{
  const p = readArrayProfile({
    xMedian: -0.009,
    yBearing: true,
    markersPerChrom: new Map([['1', 7310], ['2', 370]]),
    spanPerChrom: new Map([['1', 10e6], ['2', 10e6]]),
    probeBiasSd: 0.368,
    dispersionAt: [{ markers: 500, factor: 27.4 }, { markers: 4000, factor: 68.1 }],
  })
  assert.ok(isMeasured(p.sexMatchedReference) && isMeasured(p.probeBiasSd)
    && isMeasured(p.dispersion) && isMeasured(p.markerDensity))
  assert.ok(!isMeasured(p.material),
    'material type is NEVER measured from an array, however complete the array is')
  assert.match(p.material.refused, /fact about how the sample was taken/)
  assert.match(p.dispersion.how, /Never clipped/,
    'the dispersion field says it is unclipped, because a clip is the error it replaced')

  // A run with no per-probe reference and no measurable dispersion refuses both, and says why.
  const bare = readArrayProfile({
    xMedian: null, yBearing: false,
    markersPerChrom: new Map(), spanPerChrom: new Map(),
    probeBiasSd: null, dispersionAt: [{ markers: 500, factor: null }],
  })
  for (const [k, m] of Object.entries(bare)) {
    assert.ok(!isMeasured(m as never), `${k} is refused on an array that holds nothing`)
  }
  assert.match(bare.probeBiasSd.refused, /cannot tell its own probe bias from its own copy number/)
  assert.match(bare.dispersion.refused, /four bins of its own size/)

  // The text shows a reader what was NOT answered, in capitals, rather than omitting it.
  const t = arrayProfileText(bare)
  assert.equal((t.match(/NOT READ FROM THIS ARRAY/g) ?? []).length, 5,
    'all five fields are listed as unread rather than quietly dropped')
}

console.log('arrayProfile.check ok')
