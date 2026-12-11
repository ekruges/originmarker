// Self-check for the per-site verdict. Run: node src/siteVerdict.check.ts
//
// The numbers here are the ones segments.check.ts already establishes on GSE148488: a true
// single-parent loss reads an opposite homozygote at 0.1153 to 0.1244 against the parent whose
// copy went, the null floor is 0.002, and the boundary where such an event stops clearing the
// threshold of 250 over 2,400 markers is a null of 0.0253. This file does not re-derive them; it
// checks that the verdict a reader sees agrees with them.
import assert from 'node:assert'
import {
  siteVerdict, markersNeededForLoss, localDensity, verdictText,
  CUT_EDGE_TOLERANCE_BP, type Nomination,
} from './siteVerdict.ts'
import { canDetectLoss, segmentKl, MIN_SEGMENT_MARKERS, SEGMENT_LRT, type Segment } from './segments.ts'

const EVENT = 0.1153
// `nominated` is required on the input, so every case here states what the nominators proposed.
// An empty list is "nothing was proposed here", which is a nomination failure and not a gate one.
const base = { chrom: '7', posBp: 50_000_000, nullRate: 0.002, eventRate: EVENT,
  nominated: [] as Nomination[], copyCentred: true }

const seg = (o: Partial<Segment> & { chrom: string; startBp: number; endBp: number }): Segment => ({
  spanBp: o.endBp - o.startBp, markers: 3_000, absent: 300, rate: 0.1, lrt: 900,
  kind: 'parental-absence', ...o,
} as Segment)

const refined = (chrom: string, startBp: number, endBp: number): Segment =>
  seg({ chrom, startBp, endBp, refined: {
    startBp, startLoBp: startBp - 50_000, startHiBp: startBp + 50_000,
    endBp, endLoBp: endBp - 50_000, endHiBp: endBp + 50_000, spanBp: endBp - startBp,
  } } as Partial<Segment> & { chrom: string; startBp: number; endBp: number })

// --- the inverse agrees with the forward test -------------------------------------------------
// The marker count the limit reports must be exactly the count at which the gate starts to pass.
{
  const n = markersNeededForLoss(0.002, EVENT)!
  assert.ok(canDetectLoss(0.002, EVENT, n), 'the reported limit must itself clear the gate')
  assert.ok(!canDetectLoss(0.002, EVENT, n - 1), 'one marker below the limit must not clear it')
  // And the published boundary: at a null of 0.028 the event does not clear 2,400 markers, at the
  // floor of 0.002 it does. These are the two cells segments.ts documents as missed.
  assert.ok(!canDetectLoss(0.028, 0.1096, MIN_SEGMENT_MARKERS))
  assert.ok(canDetectLoss(0.002, EVENT, MIN_SEGMENT_MARKERS))
  assert.equal(segmentKl(0.5, 0.2), null, 'an event rate below the null describes nothing')
}

// --- an edge at the cut is attributed, an edge far from it is not ----------------------------
{
  const v = siteVerdict({ ...base, segments: [refined('7', 49_800_000, 60_000_000)] })
  assert.equal(v.kind, 'attributable')
  assert.ok(verdictText(v).includes('attributable'))

  const far = siteVerdict({ ...base, segments: [refined('7', 10_000_000, 20_000_000)] })
  assert.equal(far.kind, 'edge-elsewhere')
  assert.ok(verdictText(far).includes('too far'))

  // Exactly on the tolerance counts as attributable; one base past it does not.
  const on = siteVerdict({ ...base,
    segments: [refined('7', base.posBp + CUT_EDGE_TOLERANCE_BP, 90_000_000)] })
  assert.equal(on.kind, 'attributable')
  const off = siteVerdict({ ...base,
    segments: [refined('7', base.posBp + CUT_EDGE_TOLERANCE_BP + 1, 90_000_000)] })
  assert.equal(off.kind, 'edge-elsewhere')
}

// --- a window-only change covering the site is never attributed ------------------------------
// This is the case the old silence hid worst: a real change is present, the scan found it, and
// nothing about where it broke can be claimed.
{
  const v = siteVerdict({ ...base, segments: [seg({ chrom: '7', startBp: 40_000_000, endBp: 60_000_000 })] })
  assert.equal(v.kind, 'not-localised')
  assert.ok(!verdictText(v).includes('attributable'))
}

// --- a segment on another chromosome is not this site's business -----------------------------
{
  const v = siteVerdict({ ...base, segments: [refined('8', 49_900_000, 60_000_000)] })
  assert.ok(v.kind === 'below-limit' || v.kind === 'none-detectable')
}

// --- blindness and absence are different answers ---------------------------------------------
{
  // A chromosome whose null has risen past what the event can clear: the array cannot see here.
  const blind = siteVerdict({ ...base, nullRate: 0.028, eventRate: 0.1096, segments: [] })
  assert.equal(blind.kind, 'below-limit')
  assert.ok(verdictText(blind).includes('not evidence of absence'),
    'a blind site must say so in the sentence a reader reads')

  // A clean chromosome with nothing on it: this is the only reportable absence.
  const clean = siteVerdict({ ...base, segments: [] })
  assert.equal(clean.kind, 'none-detectable')
  assert.ok(verdictText(clean).includes('could have resolved'))
}

// --- a refused array answers nothing ----------------------------------------------------------
{
  const v = siteVerdict({ ...base, segments: [refined('7', 49_900_000, 60_000_000)],
    notReadable: 'the calls carry no pattern consistent with a genome' })
  assert.equal(v.kind, 'not-readable')
  assert.ok(verdictText(v).includes('no pattern'),
    'the refusal reason is reported verbatim, not replaced by a category')
}

// --- megabases come from this array's own density, not a constant ------------------------------
{
  // 2,000 markers evenly over 20 Mb is one per 10 kb, so 250 markers is 2.5 Mb.
  const pos = Array.from({ length: 2_000 }, (_, i) => 40_000_000 + i * 10_000)
  const d = localDensity(50_000_000, pos)!
  assert.ok(Math.abs(d - 1 / 10_000) < 1e-7, `density was ${d}`)

  const v = siteVerdict({ ...base, segments: [], informativePos: pos })
  assert.ok(v.kind === 'none-detectable' && v.limitBp !== null)
  const needed = markersNeededForLoss(base.nullRate, EVENT)!
  assert.equal((v as { limitBp: number }).limitBp, Math.ceil(needed / d))
  // Same site, half the markers over the same span: the limit must double, not stay put.
  const sparse = pos.filter((_, i) => i % 2 === 0)
  const v2 = siteVerdict({ ...base, segments: [], informativePos: sparse })
  const a = (v as { limitBp: number }).limitBp
  const b = (v2 as { limitBp: number | null }).limitBp!
  assert.ok(b > a * 1.8 && b < a * 2.2, `halving density must roughly double the limit: ${a} -> ${b}`)

  // NO POSITIONS MEANS NO MEGABASE CLAIM. This assertion previously required the sentence to
  // contain 'not measurable here', which was the null limit formatted as though it were a
  // measurement and then printed inside a claim about megabases: on a real array the sentence came
  // out as "about not measurable here at the marker density here". The property to hold is that a
  // limit which could not be computed is never dressed as a size, so the test is the absence of a
  // size, not the presence of a particular phrase.
  const nod = siteVerdict({ ...base, segments: [] })
  assert.equal((nod as { limitBp: number | null }).limitBp, null)
  const nodText = verdictText(nod)
  assert.ok(!nodText.includes('Mb'), `a null limit must claim no size: ${nodText}`)
  assert.ok(nodText.includes('unknown'), `a null limit must say what is unknown: ${nodText}`)
  // And the sentence for a below-limit site with no density still reports the marker count it
  // could not convert, rather than dropping the only number it does have.
  const blindNoPos = siteVerdict({ ...base, nullRate: 0.028, eventRate: 0.1096, segments: [] })
  const blindText = verdictText(blindNoPos)
  assert.ok(!blindText.includes('Mb'), `no density, no size: ${blindText}`)
  assert.ok(blindText.includes('not evidence of absence'), blindText)
}

// --- a proposal the gate refused is not a proposal never made ---------------------------------
// Item 3.20 split 1440 constructed losses into 1422 lost at nomination, 16 at the gate, 0
// downstream and 2 called. The two sentences have to be unmistakable for each other, because
// 3.23 measured the gate's threshold as not the cause: a reader who confuses them tunes the half
// of the scan that was never asked.
const nomAt = (startBp: number, endBp: number, deltaLrr: number, chrom = '7'): Nomination =>
  ({ window: seg({ chrom, startBp, endBp }), channel: 'no-call', deltaLrr, shift: 1.0 })
{
  const v = siteVerdict({ ...base, segments: [], nominated: [nomAt(45e6, 55e6, -0.31)] })
  assert.equal(v.kind, 'gate-declined')
  const t = verdictText(v)
  assert.ok(t.includes('the gate refused it'), t)
  assert.ok(t.includes('-0.310') && t.includes('-1.000'),
    `the numbers the gate fired on must be in the sentence: ${t}`)
  assert.ok(!t.includes('the gate was never asked'), t)

  // The same site with nothing proposed: a nomination failure, and the sentence says so.
  const none = siteVerdict({ ...base, segments: [] })
  const nt = verdictText(none)
  assert.ok(nt.includes('the gate was never asked'), nt)
  assert.ok(!nt.includes('the gate refused it'), nt)
  assert.notEqual(t, nt)

  // Refused by the span floor rather than the intensity bar: the sentence names the span.
  const short = siteVerdict({ ...base, segments: [], nominated: [nomAt(49.9e6, 50.1e6, -1.5)] })
  assert.equal(short.kind, 'gate-declined')
  assert.ok(verdictText(short).includes('span of 0.2 Mb'), verdictText(short))

  // A window reading ABOVE the median is not a loss, and the sentence says which way it read.
  const up = siteVerdict({ ...base, segments: [], nominated: [nomAt(45e6, 55e6, 0.42)] })
  assert.ok(verdictText(up).includes('0.420 above'), verdictText(up))

  // A proposal that does not cover the site, or sits on another chromosome, is not this site's.
  for (const n of [nomAt(10e6, 20e6, -0.31), nomAt(45e6, 55e6, -0.31, '8')]) {
    const away = siteVerdict({ ...base, segments: [], nominated: [n] })
    assert.ok(away.kind === 'none-detectable' || away.kind === 'below-limit', away.kind)
  }

  // A CHANGE THAT WAS CALLED OVER THE SITE OUTRANKS A PROPOSAL REFUSED AT IT.
  const called = siteVerdict({ ...base, segments: [refined('7', 10_000_000, 60_000_000)],
    nominated: [nomAt(45e6, 55e6, -0.31)] })
  assert.equal(called.kind, 'edge-elsewhere')
}

// --- a whole-chromosome call is not silence at a site on it -----------------------------------
// It is recorded on the chromosome row and not in `segments`, so a verdict read from the segments
// alone answered a called whole loss as nothing found.
{
  const v = siteVerdict({ ...base, segments: [], wholeChrom: 'loss' })
  assert.equal(v.kind, 'not-localised')
  const t = verdictText(v)
  assert.ok(t.includes('whole chromosome') && t.includes('copy loss'), t)
  assert.ok(!t.includes('no change was called here'), t)
}

// --- an array with no centre to read against says so -----------------------------------------
// A third reason a site reads as nothing, and neither nomination nor the gate: `majorityScale`
// takes the largest group of chromosome medians as the copy reference, and where most autosomes
// are lost that group is the losses. Measured elsewhere as +0.17 to +0.43 log2 toward zero on 5 of
// 6 arrays at a loss burden of 0.45 or more. This file only requires that the sentence says it.
{
  const off = { ...base, copyCentred: false }
  for (const v of [
    siteVerdict({ ...off, segments: [] }),
    siteVerdict({ ...off, nullRate: 0.028, eventRate: 0.1096, segments: [] }),
    siteVerdict({ ...off, segments: [], nominated: [nomAt(45e6, 55e6, -0.31)] }),
  ]) {
    const t = verdictText(v)
    assert.ok(t.includes('no undisturbed majority'), `${v.kind} must say it has no centre: ${t}`)
    // AND IT IS STILL ONE OF THE THREE STAGES: the centring caveat does not replace the stage.
    assert.ok(t.includes('the gate was never asked') || t.includes('the gate refused it'), t)
  }
  // Centred arrays never carry the clause, so it cannot become boilerplate on every verdict.
  for (const v of [
    siteVerdict({ ...base, segments: [] }),
    siteVerdict({ ...base, segments: [], nominated: [nomAt(45e6, 55e6, -0.31)] }),
    siteVerdict({ ...base, segments: [refined('7', 49_900_000, 60_000_000)] }),
  ]) assert.ok(!verdictText(v).includes('no undisturbed majority'), verdictText(v))
}

// --- the sweep: every site gets exactly one verdict, and no size claim lacks a number ---------
// 252 sites, 36 positions x the 7 kinds, so no kind rests on a single constructed case.
{
  const pos = Array.from({ length: 2_000 }, (_, i) => 1_000_000 + i * 10_000)
  const kinds = new Set<string>()
  let n = 0
  for (let i = 0; i < 36; i += 1) {
    const at = 2_000_000 + i * 500_000
    const b = { chrom: '7', posBp: at, nullRate: 0.002, eventRate: EVENT,
      informativePos: pos, nominated: [] as Nomination[], copyCentred: true }
    const cases = [
      siteVerdict({ ...b, segments: [refined('7', at, at + 10_000_000)] }),
      siteVerdict({ ...b, segments: [refined('7', 0, 500_000)] }),
      siteVerdict({ ...b, segments: [seg({ chrom: '7', startBp: at - 1e6, endBp: at + 1e6 })] }),
      siteVerdict({ ...b, segments: [], nominated: [nomAt(at - 5e6, at + 5e6, -0.2)] }),
      siteVerdict({ ...b, segments: [] }),
      siteVerdict({ ...b, nullRate: 0.028, eventRate: 0.1096, segments: [] }),
      siteVerdict({ ...b, segments: [], notReadable: 'the calls carry no pattern of a genome' }),
    ]
    for (const c of cases) {
      n += 1
      kinds.add(c.kind)
      const t = verdictText(c)
      assert.ok(t.length > 20 && t.trim() === t, `no verdict at ${at} for ${c.kind}: ${t}`)
      // A SIZE IS NEVER CLAIMED WITHOUT A NUMBER: every 'Mb' carries a figure before it.
      assert.equal((t.match(/Mb/g) ?? []).length, (t.match(/[0-9](?:\.[0-9]+)? Mb/g) ?? []).length,
        `a size claim with no number: ${t}`)
      // AND THE TWO STAGES NEVER COLLAPSE.
      if (c.kind === 'below-limit' || c.kind === 'none-detectable') {
        assert.ok(t.includes('the gate was never asked'), t)
        assert.ok(!t.includes('the gate refused it'), t)
        assert.ok(/[0-9]/.test(t), `a detection-limit verdict must carry a number: ${t}`)
      }
      if (c.kind === 'gate-declined') {
        assert.ok(t.includes('the gate refused it') && /[0-9]/.test(t), t)
        assert.ok(!t.includes('the gate was never asked'), t)
      }
    }
  }
  assert.equal(n, 252, `the sweep must cover 252 sites, covered ${n}`)
  assert.equal(kinds.size, 7, `every kind must be reached: ${[...kinds].sort().join(', ')}`)
}

// --- every verdict says something -------------------------------------------------------------
{
  const cases = [
    siteVerdict({ ...base, segments: [refined('7', 49_900_000, 60_000_000)] }),
    siteVerdict({ ...base, segments: [refined('7', 10_000_000, 20_000_000)] }),
    siteVerdict({ ...base, segments: [seg({ chrom: '7', startBp: 40_000_000, endBp: 60_000_000 })] }),
    siteVerdict({ ...base, segments: [] }),
    siteVerdict({ ...base, nullRate: 0.028, eventRate: 0.1096, segments: [] }),
    siteVerdict({ ...base, segments: [], notReadable: 'refused' }),
    siteVerdict({ ...base, segments: [], nominated: [nomAt(45e6, 55e6, -0.31)] }),
  ]
  assert.equal(new Set(cases.map((c) => c.kind)).size, 7, 'all seven outcomes must be reachable')
  for (const c of cases) {
    const t = verdictText(c)
    assert.ok(t.length > 20 && t.trim() === t, `empty or ragged verdict for ${c.kind}: ${t}`)
  }
  assert.ok(SEGMENT_LRT > 0)
}

console.log('siteVerdict.check.ts ok')
