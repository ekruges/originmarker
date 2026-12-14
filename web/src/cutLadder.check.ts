// The cut ladder, against synthetic cells whose answer is known by construction.
// Run: node --experimental-strip-types src/cutLadder.check.ts
//
// THIS CHECK EXISTS TO FAIL THE BUILD ON TWO KINDS OF BREAK, not to exercise every branch.
//
// A SIGN CONVENTION. Every channel here is on one convention, NEGATIVE IS A LOSS, and one of them
// reaches it by being negated: the shoulder share RISES when an allele is lost. A flipped sign does
// not crash, it does not change a recall figure much, and it names the direction backwards at full
// confidence, which on this material routes a reading into the wrong parental sign map. The
// measured consequence of exactly that defect elsewhere in this codebase was 138 of 234 false
// positives reading positive and the parent named backwards.
//
// A CALIBRATION. The two standardisers are differently calibrated by construction and a threshold
// read off the negatives absorbs a uniform rescale, so calibration is not what the detector rests
// on. It is still what tells a working scale from a broken one: a null median |z| of 0.05 or of 50
// is a scale that is wrong by a factor, and the ladder would then rank by probe density. The bounds
// below are wide on purpose. They are a smoke alarm, not a thermometer.
//
// THE ORACLE. `copy_number` is the vendor pipeline's own answer, reading 0 on 98.4 to 99.6% of
// markers inside a real near-nullisomy against 1.4 to 2.1% normal. The structural half of the proof
// is here, that no module of the reading names the column at all; the behavioural half, that the
// detector's output is byte-identical with the column blanked, is audit/robles2/oracle.sh.
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import {
  COVERAGE_LOCAL, LADDER_MB, NULL_MIN_WINDOWS, RATE_SECOND_FIGURE_COUNT, SHOULDER_HI, SHOULDER_LO,
  SLIDING_NULL_MAX_MB, cutCall, cutPoint, dispersionFactor, indexCell, perMarkerVariance, poolZ,
  rateText, readCut, scoreSpan, shoulderShare, slidingNull, snapCount, type CnMarker, cellSigma2, fillNull,
  bandOf, thresholdFor, overThreshold, type SpanReading
} from './cutLadder.ts'
import { calibrate, readCopies } from './copyRuler.ts'
import { CHIP } from './platform.ts'
import { mad, median } from './intensityNull.ts'

/** A plain 32-bit generator, so a failure is the same failure on the next run. */
function rng(seed: number): () => number {
  let s = seed >>> 0
  return () => {
    s = (s * 1664525 + 1013904223) >>> 0
    return s / 4294967296
  }
}
/** The estimators read the typed arrays the cell index holds, with no copy. */
const f64 = (xs: readonly number[]) => new Float64Array(xs)

/** Standard normal, Box-Muller, from that generator. */
const normal = (r: () => number) => Math.sqrt(-2 * Math.log(r() + 1e-12)) * Math.cos(2 * Math.PI * r())

/**
 * A synthetic cell: 22 chromosomes, markers on a jittered grid so that density varies as it does on
 * the real chip (37 to 731 markers per Mb), intensity carrying a long-wavelength amplification wave
 * and white noise on top, which is the structure the standardisers exist to separate.
 */
function cell(opts: {
  seed?: number
  chroms?: number
  markers?: number
  /** Interval to displace, on chromosome `onChrom`, in marker indexes. */
  event?: { onChrom: string; from: number; to: number; shift: number; shoulder?: number }
  /**
   * Subtract the shared field, as `probeRef.applyAll` does on a real array.
   *
   * The amplification wave here is a function of the marker and the chromosome and of nothing else,
   * so it is exactly what a cohort median at each probe holds, and subtracting it is what a
   * referenced array looks like. The absolute reference is worth only as much as that subtraction
   * leaves flat, which is why it is read on a referenced cell and not on a raw one.
   */
  referenced?: boolean
} = {}): Map<string, CnMarker[]> {
  const r = rng(opts.seed ?? 7)
  const out = new Map<string, CnMarker[]>()
  const nChrom = opts.chroms ?? 22
  const n = opts.markers ?? 4000
  for (let c = 1; c <= nChrom; c++) {
    const chrom = String(c)
    const ms: CnMarker[] = []
    let pos = 100_000
    for (let i = 0; i < n; i++) {
      // Density swings by a factor of ten along the chromosome, as the real chip's does.
      pos += Math.round(2_000 + 18_000 * r() * (0.2 + 0.8 * Math.abs(Math.sin((2 * Math.PI * i) / n))))
      const wave = 0.25 * Math.sin((2 * Math.PI * i) / 1800 + c)
      let lrr = (opts.referenced ? 0 : wave) + 0.09 * normal(r)
      // The measured B-allele shape of a normal chromosome on this material: the poles hold 0.718,
      // the shoulders 0.182 and the middle band 0.100. A synthetic cell with empty shoulders would
      // give the shoulder channel a null spread of zero and the pool would silently never run.
      const u = r()
      let baf = u < 0.10 ? 0.5 + 0.08 * normal(r)
        : u < 0.28 ? (r() < 0.5 ? SHOULDER_LO + (SHOULDER_HI - SHOULDER_LO) * r()
          : 1 - SHOULDER_HI + (SHOULDER_HI - SHOULDER_LO) * r())
          : (r() < 0.5 ? 0.03 * r() : 1 - 0.03 * r())
      const e = opts.event
      if (e && e.onChrom === chrom && i >= e.from && i < e.to) {
        lrr += e.shift
        // A locus that loses an allele arrives on the shoulder: measured, the share goes from
        // 0.182 to 0.325 between a normal chromosome and a real one-copy one.
        if (e.shoulder !== undefined && r() < e.shoulder) {
          baf = r() < 0.5 ? 0.10 : 0.90
        }
      }
      ms.push({ chrom, pos, called: true, log2R: lrr, baf })
    }
    out.set(chrom, ms)
  }
  return out
}

// ---------------------------------------------------------------- the sign convention
{
  // The event is half the chromosome, so the planted displacement is the dominant feature and the
  // most extreme rung is the one that covers it. On a shorter event the amplification wave in this
  // synthetic cell is the larger signal, which is true of the real material too and is the reason
  // the dispersion factor exists; that is measured below, not here.
  const loss = cell({ event: { onChrom: '5', from: 0, to: 2000, shift: -0.39 } })
  const ix = indexCell(loss)
  const cut = ix.chroms.get('5')!.pos[2000]
  const read = readCut({ chrom: '5', posBp: cut, cell: ix })
  assert.ok(read.down, 'a planted loss produces a downward reading')
  assert.ok(read.down!.z < 0, `a loss reads NEGATIVE, got ${read.down!.z}`)
  assert.ok(read.down!.shift < 0, 'and its shift is negative on the same convention')
  assert.equal(read.down!.side, 'upstream', 'the lost side is the one the span runs into')
  // Snapping the null's marker count must never withdraw a rung: rounded down, a null available at
  // the exact count is available at the snapped one, and the widest rungs keep their scale.
  assert.ok(snapCount(2000) <= 2000 && snapCount(2000) > 1960, 'the snapped count rounds down')
  assert.ok(read.readings.some((r) => r.markers >= 1900), 'the widest rung keeps a scale')
  if (process.env.DBG) {
    for (const r of read.readings) console.log(r.side, r.rung, r.reference, r.standardiser,
      'n=' + r.markers, 'z=' + r.z.toFixed(2), 'shift=' + r.shift.toFixed(3),
      'scale=' + r.scale.toFixed(4), 'disp=' + r.dispersion, 'nw=' + r.nullWindows,
      'cov=' + r.coverage.toFixed(2))
    console.log('sigma2', cellSigma2(ix))
  }
  assert.ok(Math.abs(read.down!.z) > 4, `a full copy over 500 markers is read, got ${read.down!.z}`)

  const gain = cell({ event: { onChrom: '5', from: 2000, to: 4000, shift: +0.32 } })
  const gix = indexCell(gain)
  const gr = readCut({ chrom: '5', posBp: gix.chroms.get('5')!.pos[2000], cell: gix })
  assert.ok(gr.up && gr.up.z > 0, 'a planted gain reads POSITIVE')
  assert.equal(gr.up!.side, 'downstream')
  // Both directions are kept apart all the way through and never collapsed to an absolute value,
  // and here is why that matters. A cut that splits a chromosome in two gives the within-chromosome
  // contrast a reference that IS the event, so the intact side reads equal and opposite: the two
  // readings are a mirror pair and the contrast CANNOT name the direction between them, whichever
  // happens to be the more extreme. That is the measured defect behind the relative shift naming
  // the wrong direction 8 of 8 and 5 of 5 where the ruler named it right.
  assert.ok(gr.down && gr.down.z < 0, 'the intact side of the same cut reads as a loss')
  const pair = Math.abs(gr.down!.z) / gr.up!.z
  assert.ok(pair > 0.25 && pair < 4, `the mirror pair is comparable in size, ratio ${pair.toFixed(2)}`)
}

// ---------------------------------------------------------------- and the ruler names the direction
{
  // Same cell, same cut. The absolute level is read against this cell's own two-copy anchor, taken
  // from chromosomes the event is not on, so it says which side moved and the contrast does not.
  const gain = cell({ seed: 7, event: { onChrom: '5', from: 2000, to: 4000, shift: +0.32 } })
  const gix = indexCell(gain)
  const anchor = ['1', '2', '3'].flatMap((c) => [...gix.chroms.get(c)!.lrr])
  const ruler = calibrate({ diploidLrr: anchor })!
  const gr = readCut({ chrom: '5', posBp: gix.chroms.get('5')!.pos[2000], cell: gix })
  const call = cutCall(gr, ruler)
  // The widest rung on each side. Two rungs that resolve to the same markers are one reading, so
  // the rung is picked by its markers and not by its name.
  const side = (s: 'upstream' | 'downstream') => gr.readings
    .filter((r) => r.side === s && r.reference === 'within-chromosome')
    .reduce((a, b) => (b.markers > a.markers ? b : a))
  const raised = readCopies(side('downstream').value, side('downstream').scale, ruler)!
  const intact = readCopies(side('upstream').value, side('upstream').scale, ruler)!
  assert.ok(raised.copies > intact.copies + 0.5, 'the ruler puts the gained side above the intact one')
  assert.equal(raised.says, 'gain', `the gained side reads ${raised.copies.toFixed(2)} copies`)
  assert.ok(Math.abs(intact.copies - 2) < 0.4, `the intact side reads ${intact.copies.toFixed(2)}`)
  assert.ok(/copies/.test(call.text))
}

// ---------------------------------------------------------------- the shoulder channel's sign
{
  // A locus that loses an allele lands on the shoulder of its pole, so the share RISES on a loss
  // and its z is negated onto the intensity channel's convention before pooling.
  const inside = new Float64Array([0.1, 0.9, 0.12, 0.88, 0.15])
  const outside = new Float64Array([0.01, 0.99, 0.02, 0.98, 0.5])
  assert.equal(shoulderShare(inside, 0, 5), 1, 'every marker on a shoulder reads 1')
  assert.equal(shoulderShare(outside, 0, 5), 0, 'poles and the middle band are not shoulders')
  assert.ok(SHOULDER_LO < SHOULDER_HI && SHOULDER_HI < 0.5, 'the band sits between pole and middle')

  const e = { onChrom: '9', from: 1200, to: 1700, shift: -0.2, shoulder: 0.25 }
  const ix = indexCell(cell({ seed: 11, event: e }))
  const cut = ix.chroms.get('9')!.pos[1700]
  const bare = readCut({ chrom: '9', posBp: cut, cell: ix })
  const pooled = readCut({ chrom: '9', posBp: cut, cell: ix, channelR: 0 })
  const small = (z: typeof bare) => z.readings
    .filter((x) => (x.endBp - x.startBp) / 1e6 < SLIDING_NULL_MAX_MB && x.side === 'upstream')
  const b = small(bare).map((x) => x.z)
  const p = small(pooled)
  assert.ok(p.some((x) => x.channels.includes('shldr')), 'the allele channel joins at the small end')
  assert.ok(Math.min(...p.map((x) => x.z)) < Math.min(...b),
    'an allele channel that agrees strengthens a loss rather than weakening it')
  // And it is a sum, never a gate: a silent channel cannot veto.
  assert.equal(poolZ([-5, NaN], 0), -5, 'a silent channel drops out of the pool')
  assert.ok(poolZ([-3, -3], 0) < -3, 'two agreeing channels read further than one')
  assert.ok(poolZ([-3, -3], 1) === -3, 'two perfectly correlated channels add nothing')
}

// ---------------------------------------------------------------- the calibration
{
  // A clean cell, read at coordinates where nothing was planted. The bounds are wide: a scale wrong
  // by a factor of three in either direction fails, a scale wrong by a tenth does not, which is the
  // right sensitivity for a build gate on a quantity a threshold is read off anyway.
  const ix = indexCell(cell({ seed: 23 }))
  const zs: number[] = []
  for (const c of ['2', '7', '13', '19']) {
    const ch = ix.chroms.get(c)!
    for (const i of [800, 1600, 2400, 3200]) {
      for (const r of readCut({ chrom: c, posBp: ch.pos[i], cell: ix }).readings) zs.push(Math.abs(r.z))
    }
  }
  const m = median(zs)
  assert.ok(zs.length > 200, `the clean cell was read at ${zs.length} spans`)
  assert.ok(m > 0.3 && m < 3, `null median |z| is ${m.toFixed(3)}, outside the calibrated band`)
}

// ---------------------------------------------------------------- the dispersion factor
{
  const r = rng(3)
  const white: number[] = []
  for (let i = 0; i < 8000; i++) white.push(0.1 * normal(r))
  const f = dispersionFactor([f64(white)], 200)
  assert.ok(f !== null && f > 0.3 && f < 3,
    `independent markers give a factor near one, got ${f}`)

  // The amplification wave is what makes the factor large, and it is NEVER CLIPPED: the true value
  // on this material runs 27 to 68 between 0.5 and 40 Mb, and a clip at 20.0 understates the
  // standard error by 2.3 to 3.4 times.
  const waved: number[] = []
  for (let i = 0; i < 8000; i++) waved.push(0.3 * Math.sin((2 * Math.PI * i) / 5000) + 0.1 * normal(r))
  const g = dispersionFactor([f64(waved)], 200)
  assert.ok(g !== null && g > 20, `a correlated field is not clipped at 20, got ${g}`)
  const h = dispersionFactor([f64(waved)], 800)
  assert.ok(h !== null && h > g!, 'and the factor rises with the span it is measured at')

  // It is measured on ADJACENT differences at both levels, so a step in the middle of the material
  // barely moves it: that is what lets it be measured on the withheld markers without the event
  // leaking back in.
  const stepped = waved.map((x, i) => (i > 4000 ? x - 0.39 : x))
  const s = dispersionFactor([f64(stepped)], 200)
  assert.ok(s !== null && Math.abs(s - g!) / g! < 0.25, 'a single step does not set the factor')
  assert.ok(perMarkerVariance([f64(white)]) > 0, 'the per-marker variance is measured from differences')
  // A difference is only taken inside a part, so joining the stretches a candidate leaves, which
  // are a prefix, a suffix and the cell's other chromosomes, does not manufacture a jump at each
  // join. The median form makes this robust at the marker level anyway; at the BIN level a bin
  // straddling two chromosomes is not a bin of anything, which is the reason the parts exist.
  const half = white.slice(0, 4000)
  const offset = white.slice(4000).map((x) => x - 1.82)
  const whole = perMarkerVariance([f64(white)])
  assert.ok(Math.abs(perMarkerVariance([f64(half), f64(offset)]) - whole) / whole < 0.01,
    'parting the material carries the same per-marker variance')
  assert.ok(Number.isNaN(perMarkerVariance([f64([1]), f64([5]), f64([9])])), 'a part of one marker has no difference')
  const bins = dispersionFactor([f64(half), f64(offset)], 200)
  assert.ok(bins !== null && bins > 0, 'and the factor is measurable across the parts')
  assert.equal(dispersionFactor([f64(half.slice(0, 400))], 200), null,
    'under four bins of the span in use the factor is not measured, it is reported absent')
}

// ---------------------------------------------------------------- the null excludes the candidate
{
  const ix = indexCell(cell({ seed: 31, event: { onChrom: '3', from: 0, to: 3000, shift: -0.39 } }))
  const ch = ix.chroms.get('3')!
  const n = 300
  const nulls = slidingNull(ix, n)
  const cand = { chrom: '3', from: 500, to: 800, startBp: ch.pos[500], endBp: ch.pos[799],
    side: 'upstream' as const, rung: 'test' }
  const r = scoreSpan(cand, 'within-chromosome', ix)!
  assert.ok(r.coverage > 0, 'a candidate on the chromosome the null slides along covers some of it')
  assert.ok(r.nullWindows < nulls.length, 'and the covering windows are withheld')
  assert.ok(r.nullWindows >= NULL_MIN_WINDOWS, 'enough windows are left to measure a spread')
  // ONLY the overlapping windows go. Padding the exclusion by a span on each side buys nothing
  // measurable (4.69 against 4.64), so a window merely beside the candidate is kept, and the count
  // withheld is exactly the count that overlaps.
  const over = nulls.filter((w) => w.chrom === '3' && w.endBp >= cand.startBp
    && w.startBp <= cand.endBp)
  assert.ok(over.length > 0, 'the candidate does overlap some of the null')
  assert.equal(r.nullWindows, nulls.length - over.length, 'and nothing else is withheld')

  // The exclusion is what it is worth: without it the event's own spread is in the denominator, and
  // a median 48 to 77% of the null's windows sit inside the event on this material.
  // A window's own level waits until something reads it, so the test asks for it.
  const level = (w: typeof nulls[number]) => { fillNull(ix, w); return w.value - w.rest }
  const all = nulls.map(level)
  const kept = nulls.filter((w) => !over.includes(w)).map(level)
  assert.ok(mad(kept) < mad(all), 'the event inflates the spread it would be divided by')
}

// ------------------------------------- three references, and the third needs the reference table
{
  const base = cell({ seed: 11, referenced: true,
    event: { onChrom: '7', from: 0, to: 3800, shift: -0.39 } })
  const raw = indexCell(base)
  const refd = indexCell(base, undefined, true)
  assert.equal(raw.absoluteZero, null, 'a raw array carries no absolute two-copy level')
  assert.equal(refd.absoluteZero, 0, 'a referenced one reads two copies at zero by construction')
  const at = raw.chroms.get('7')!.pos[3800]
  const names = (ix: typeof raw) => new Set(readCut({ chrom: '7', posBp: at, cell: ix })
    .readings.map((r) => r.reference))
  assert.ok(!names(raw).has('absolute-ruler'), 'without the table the third reference is not read')
  assert.ok(names(refd).has('absolute-ruler'), 'with it, every rung is read against all three')
  assert.equal(names(refd).size, 3, 'and the three are read, not picked between')
  // A loss over almost the whole chromosome: the within-chromosome contrast has no intact
  // reference left and the cell's own centre has moved with it, which is the blind spot the
  // absolute reference exists for.
  const abs = readCut({ chrom: '7', posBp: at, cell: refd }).readings
    .filter((r) => r.reference === 'absolute-ruler' && r.side === 'upstream')
  assert.ok(abs.length > 0 && Math.min(...abs.map((r) => r.z)) < -3,
    `the absolute reference reads the near-whole-chromosome loss, got ${abs.map((r) => r.z.toFixed(1))}`)
}

// ---------------------------------------------------------------- the regime, and marker counts
{
  const ix = indexCell(cell({ seed: 41 }))
  const ch = ix.chroms.get('6')!
  const read = readCut({ chrom: '6', posBp: ch.pos[2000], cell: ix })
  for (const r of read.readings) {
    const mb = (r.endBp - r.startBp) / 1e6
    const local = mb < SLIDING_NULL_MAX_MB && r.coverage < COVERAGE_LOCAL
    // The fallback, when no dispersion factor is measurable, is the only way a non-local span ends
    // on the sliding null, and it says so by carrying no factor.
    if (!local && r.standardiser === 'sliding-null') {
      assert.equal(r.dispersion, null, `${r.rung} fell back to the sliding null with a factor`)
    }
    if (local) assert.equal(r.standardiser, 'sliding-null', `${r.rung} at ${mb.toFixed(2)} Mb`)
  }
  // The null holds the MARKER COUNT fixed, not the megabase span: letting the span vary as the null
  // slid is the defect that made the arm and chromosome rungs unreadable in the first measurement.
  const spans = slidingNull(ix, 500).filter((w) => w.chrom === '6')
    .map((w) => w.endBp - w.startBp)
  assert.ok(new Set(spans).size > 1, 'the windows differ in span because the count is what is held')
  assert.ok(Math.max(...spans) / Math.min(...spans) > 1.5, 'and they differ by a lot, as density does')

  // One-sided, outward. A symmetric window averages the lost side against the intact one, and that
  // is the defect the whole ladder replaces.
  const at = ch.pos[2000]
  for (const r of read.readings) {
    if (r.side === 'upstream') assert.ok(r.endBp <= at, `${r.rung} upstream ends at the cut`)
    else assert.ok(r.startBp >= at, `${r.rung} downstream starts at the cut`)
  }
  // The ladder reaches the chromosome's own ends. The widest rung is named 'arm' where the arm IS
  // the whole of what the chip reads there, because two rungs resolving to the same markers are one
  // reading; what matters is that the span reaches the last marker, not what it is called.
  const last = ch.pos[ch.pos.length - 1]
  assert.ok(LADDER_MB.length >= 7 && LADDER_MB[0] <= 0.5, 'the shortest rung is half a megabase')
  assert.ok(read.readings.some((r) => r.side === 'downstream' && r.endBp === last),
    'and the widest reaches the chromosome\'s last marker')
  assert.ok(read.readings.some((r) => r.side === 'upstream' && r.startBp === ch.pos[0]),
    'and its first')
  assert.ok(read.readings.some((r) => r.reference === 'within-chromosome')
    && read.readings.some((r) => r.reference === 'cell-level'),
  'and every rung is read against both contrast references, each labelled')
}

// ---------------------------------------------------------------- no cut is refused near an arm edge
{
  // A both-sides marker floor of 100 dropped 7 of 52 events before any statistic ran, on a geometry
  // where arm boundaries score HIGHER than the interior. A span that cannot be built is absent and
  // named; the cut is still read.
  const ix = indexCell(cell({ seed: 53, event: { onChrom: '8', from: 0, to: 60, shift: -1.82 } }))
  const ch = ix.chroms.get('8')!
  const read = readCut({ chrom: '8', posBp: ch.pos[20], cell: ix })
  assert.ok(read.readings.length > 0, 'a cut 20 markers from the first marker is still read')
  assert.ok(read.readings.some((x) => x.side === 'upstream'),
    'the 20-marker side is read rather than refused for being short of a both-sides floor')
  assert.ok(read.down && read.down.z < 0, 'and the event beside it is found')
  // A span shorter than a median can be taken over is absent and named, never silently nothing.
  const tiny = readCut({ chrom: '8', posBp: ch.pos[3], cell: ix })
  assert.ok(tiny.skipped.some((x) => /upstream/.test(x)), 'the spans that cannot be built are named')
}

// ---------------------------------------------------------------- a rate prints to its own precision
{
  assert.equal(rateText(5, 1772), '0.3% (5 of 1,772)')
  assert.equal(rateText(6, 1892), '0.3% (6 of 1,892)')
  assert.equal(rateText(0, 439), '0% (0 of 439)')
  assert.ok(/^\d\.\d%/.test(rateText(40, 1772)), 'past the count bar a second figure is printed')
  assert.ok(RATE_SECOND_FIGURE_COUNT >= 10, 'one figure under a count that cannot carry two')
}

// ---------------------------------------------------------------- an unmeasured threshold does not call
{
  const point = cutPoint()
  const ix = indexCell(cell({ seed: 67, event: { onChrom: '4', from: 1000, to: 1500, shift: -1.82 } }))
  const read = readCut({ chrom: '4', posBp: ix.chroms.get('4')!.pos[1500], cell: ix })
  const ruler = calibrate({ diploidLrr: [...ix.chroms.get('2')!.lrr] })
  const call = cutCall(read, ruler)
  if (point.threshold === null) {
    assert.equal(call.kind, 'uncallable', 'no threshold, no call')
    assert.ok(/threshold has not been read off/.test(call.text), 'and the reason is named')
    assert.ok(/verified-clean/.test(call.text), 'with the population it has to come from')
  } else {
    assert.equal(call.kind, 'change', 'a nullisomy over 500 markers clears any sane threshold')
    assert.ok(new RegExp(String(point.windows)).test(call.text.replace(/,/g, '')),
      'and the call carries the population the threshold was read off')
  }
  assert.ok(/copies/.test(call.text), 'the level is printed in copies')
  assert.ok(/\+\/-/.test(call.text), 'and never without its interval')
}

// ---------------------------------------------------------------- the oracle column is not named
{
  for (const f of ['cutLadder.ts', 'copyRuler.ts', 'probeRef.ts']) {
    const code = readFileSync(new URL(f, import.meta.url).pathname, 'utf8')
      .replace(/\/\*[\s\S]*?\*\//g, '').split('\n').filter((l) => !/^\s*\/\//.test(l)).join('\n')
    for (const bad of ['copyNumber', 'copy_number', 'copynumber']) {
      assert.ok(!code.includes(bad), `${f} names the oracle column ${bad}`)
    }
    assert.ok(!/\bcn\b/.test(code.replace(/cnByChrom|CnMarker/g, '')), `${f} names cn`)
  }
}

// ---------------------------------------------------------------- the threshold is per band
//
// The failure this defends against is silent and favours the wrong answer: with one threshold the
// widest rungs win every call, because they carry the largest z AND the largest threshold, so a
// clean small event is buried under a wide rung that is further from its own bar.
{
  const t = CHIP.CUT_LADDER_SCORE.threshold
  if (t !== null) {
    // The measured spread is the reason the record is a table and not a number.
    const all: number[] = []
    for (const byRef of Object.values(t)) {
      for (const d of Object.values(byRef)) all.push(d.up, d.down)
    }
    const lo = Math.min(...all)
    const hi = Math.max(...all)
    assert.ok(hi / lo > 4, `the bands' thresholds differ by more than fourfold (${lo} to ${hi}), `
      + 'which is why one threshold on the ladder\'s extreme cannot serve: it would be set by the '
      + 'widest rungs and no small event could clear it')
    // The widest band is the one that would have set a single threshold.
    const widest = Math.max(...Object.values(t['whole'] ?? {}).map((d) => Math.max(d.up, d.down)))
    const narrow = Math.max(...Object.values(t['1'] ?? {}).map((d) => Math.max(d.up, d.down)))
    assert.ok(widest > narrow * 3,
      `the whole-chromosome band's threshold (${widest}) is far above the one-megabase band's `
      + `(${narrow}), so a single threshold would be the former`)
  }

  // A rung is placed in the band its own extent puts it in, and nowhere else.
  const span = (startBp: number, endBp: number): SpanReading =>
    ({ side: 'downstream', rung: 'x', startBp, endBp, markers: 100, value: 0,
      reference: 'cell-level', centre: 0, shift: -1, z: -1, standardiser: 'sliding null',
      scale: 1, nullWindows: 0, dispersion: null, coverage: 0, shoulder: null } as SpanReading)
  assert.equal(bandOf(span(0, 500_000)), '0.5')
  assert.equal(bandOf(span(0, 1_500_000)), '1')
  assert.equal(bandOf(span(0, 4_000_000)), '2')
  assert.equal(bandOf(span(0, 9_000_000)), '5')
  assert.equal(bandOf(span(0, 150_000_000)), 'whole', 'a whole chromosome lands in the widest band')

  // The direction decides which side of the threshold pair applies, and they are not equal.
  const down = thresholdFor(span(0, 150_000_000))
  const up = thresholdFor({ ...span(0, 150_000_000), shift: 1, z: 1 })
  if (down !== null && up !== null) {
    assert.notEqual(down, up,
      'a loss and a gain are judged against separately measured thresholds, because the null is '
      + 'not symmetric at this width')
  }

  // And the ranking is by distance over the bar, so a small rung can win against a larger z.
  const smallClean = { ...span(0, 1_000_000), z: -12, shift: -1 }
  const wideWeak = { ...span(0, 150_000_000), z: -22, shift: -1 }
  const os = overThreshold(smallClean)
  const ow = overThreshold(wideWeak)
  if (os !== null && ow !== null) {
    assert.ok(Math.abs(wideWeak.z) > Math.abs(smallClean.z),
      'the wide rung carries the larger z, which is what a single threshold would rank on')
    assert.ok(os > ow,
      `and yet the small rung is further over its own bar (${os.toFixed(2)} against `
      + `${ow.toFixed(2)}), so ranking by the bar and ranking by z pick different rungs`)
  }
}

console.log('cutLadder.check: ok')
