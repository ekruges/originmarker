// The wording list of 25 November, each line pinned where it is made. Run: node --experimental-strip-types
// src/plainWords.check.ts (from web/). Keep this file plain .ts: vite loads the figure module.
import assert from 'node:assert/strict'
import { createServer } from 'vite'
import { withheldCount, withheldRows } from './withheld.ts'
import { callDosageOrigin } from './dosageOrigin.ts'
import { exclusionText } from './parentalBalance.ts'
import { shownSex } from './sexMaterial.ts'
import { assemblyText, unmeasuredText } from './pageSays.ts'
import { stageDoubt } from './stage.ts'

const vite = await createServer({ server: { middlewareMode: true }, appType: 'custom', logLevel: 'error' })
const { cellCaption, zoomCaption } = await vite.ssrLoadModule('/src/CallPlot.tsx')
await vite.close()

// WITH NO PARENT LOADED NOTHING SPEAKS OF ONE: no withheld row about "the loaded parent", no dosage
// sentence about a genotyped parent, and a legend that names no parent's copies.
{
  const refusals = [{ claim: 'relatedness', gate: 'stage.drop-in', cause: 'baf-displaced', measured: {} }] as never
  assert.equal(withheldRows({ refusals, noParent: true }, {}).length, 0)
  assert.equal(withheldRows({ refusals }, {}).length, 1, 'with a parent loaded the row stands')
  const region: never[] = []
  const c = callDosageOrigin(region as never, region as never, 'blastomere', { wholeChromosome: true, noParent: true })
  assert.equal(c.verdict, 'not-evaluable')
  assert.ok(!/one genotyped parent\. |second parent/.test(c.why) && c.why.includes('no parental array was loaded'), c.why)
  const legend = cellCaption(false, false)
  assert.ok(!/came from that parent/.test(legend), legend)
  // A zoom whose title names the row's parent does not end "No parent is named."
  assert.ok(!zoomCaption({ split: false }, { gain: false, parent: 'paternal' }).includes('No parent is named'))
  assert.ok(zoomCaption({ split: false }, { gain: false, parent: null }).includes('No parent is named'))
}

// SENTENCES, NOT FRAGMENTS, and each says what is true.
assert.equal(exclusionText({ maternal: 0, paternal: 1, balanced: true }),
  'Samples left out as unclear: 0 declared maternal and 1 declared paternal, within one of each other, which this comparison allows.')
assert.ok(exclusionText({ maternal: 0, paternal: 3, balanced: false }).includes('not balanced'))
assert.equal(shownSex('female', { diploid: false, haploid: false, staged: true, why: '' }), 'not read: the array does not show two copies of the autosomes')
assert.equal(assemblyText({ build: 'GRCh37', illegal: { GRCh37: 0, GRCh38: 1234 }, tested: 800000, note: '' }),
  'GRCh37: no marker of 800,000 tested falls outside it; 1,234 fall outside GRCh38')

// A TABLE THAT SAYS ONLY "NOT MEASURED" ON EVERY ROW IS ONE SENTENCE; one with a row that says more is a table.
{
  const c = (chrom: string, over: object = {}) => ({ chrom, verdict: 'not_measured', note: '', callFraction: 1, lrrShift: 0, ...over })
  assert.equal(unmeasuredText(Array.from({ length: 24 }, (_, i) => c(String(i + 1))), true), 'Not measured on any of these 24 chromosomes.')
  assert.equal(unmeasuredText([c('1'), c('2', { verdict: 'absent' })], false), null)
}

// A ROW IS LISTED ONCE: refusals with the same words are one row that says how many it stands for,
// and the count the heading prints is unchanged.
{
  const seg = { claim: 'segment', chrom: '1', gate: 'normal-majority', cause: 'no-intensity-reference', measured: {} }
  const rows = withheldRows({ refusals: [seg, seg, seg] as never }, {})
  assert.equal(rows.length, 1)
  assert.ok(rows[0].what.endsWith('(3, for the same reason)'), rows[0].what)
  assert.equal(withheldCount(rows), 3)
}
// THE STAGE WORD SAYS WHERE IT MAY NOT NAME THE SAMPLE: a drop-in corrected cell's genome count, and a
// bulk-like array staged as cells. A clean cell, a haploid and a bulk array say nothing more.
{
  const call = (o: object) => ({ stage: 'blastomere', ploidy: 'diploid', dropout: 0.4, basis: 'stage-default', templates: '', markerFloor: 200, caveat: '', why: '', ...o }) as never
  assert.ok(stageDoubt(call({ dropInCorrected: 0.3 }), {})!.startsWith('How many genomes this cell carries is not read'))
  assert.ok(stageDoubt(call({ stage: 'single-cell' }), { callRate: 0.96, hetBafSd: 0.10 })!.includes('it may be bulk DNA'))
  assert.equal(stageDoubt(call({}), { callRate: 0.80, hetBafSd: 0.25 }), undefined)
  assert.equal(stageDoubt(call({ stage: 'bulk' }), { callRate: 0.99, hetBafSd: 0.08 }), undefined)
  assert.equal(stageDoubt(call({ stage: 'haploid', dropInCorrected: 0.3 }), {}), undefined)
}
console.log('plainWords.check: no parent named with none loaded, sentences, one row once, one line for an unmeasured table')
