// The wording list of 25 November, each line pinned where it is made. Run: node --experimental-strip-types
// src/plainWords.check.ts (from web/). Keep this file plain .ts: vite loads the figure module.
import assert from 'node:assert/strict'
import { createServer } from 'vite'
import { withheldCount, withheldRows } from './withheld.ts'
import { callDosageOrigin } from './dosageOrigin.ts'
import { exclusionText, powerText } from './parentalBalance.ts'
import { shownSex } from './sexMaterial.ts'
import { assemblyText, foldUnmeasured, stageDoubtText } from './pageSays.ts'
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
  'Samples left out as unclear: 0 read against the father and 1 read against the mother, within one of each other, so leaving them out does not unbalance the groups.')
// With no parent declared nothing is said of declared parents, and an empty group is not "past" anything.
assert.equal(exclusionText({ maternal: 0, paternal: 0, balanced: true }), '')
assert.equal(powerText({ skew: NaN, withinTolerance: false }), "The groups' artefact propensity is not compared: a group holds no sample to measure it on.")
assert.ok(powerText({ skew: 1.6, withinTolerance: false }).includes('1.60x, past the 1.4x'))
assert.ok(exclusionText({ maternal: 0, paternal: 3, balanced: false }).includes('not balanced'))
assert.equal(shownSex('female', { diploid: false, haploid: false, staged: true, why: '' }), 'not read: the array does not show two copies of the autosomes')
assert.equal(assemblyText({ build: 'GRCh37', illegal: { GRCh37: 0, GRCh38: 1234 }, tested: 800000, note: '' }),
  'GRCh37: no marker of 800,000 tested falls outside it; 1,234 fall outside GRCh38')

// A TABLE THAT SAYS ONLY "NOT MEASURED" ON EVERY ROW IS ONE SENTENCE; one with a row that says more is a table.
{
  const c = (chrom: string, over: object = {}) => ({ chrom, verdict: 'not_measured', note: '', callFraction: 1, lrrShift: 0, ...over })
  // Bare rows fold into one line with their count; a row that carries a note stays.
  const all = foldUnmeasured(Array.from({ length: 3 }, (_, i) => c(String(i + 1))), true)
  assert.deepEqual([all.shown.length, all.line], [0, "Whether a parent's alleles are absent is not measured on 3 chromosomes: chr1, chr2, chr3."])
  const some = foldUnmeasured([c('1'), c('2', { verdict: 'absent' }), c('3', { note: 'LOST: calls at 0.5x' })], false)
  assert.deepEqual([some.shown.map((x) => x.chrom), some.line], [['2', '3'], "Whether a parent's alleles are absent is not measured on chr1."])
  assert.equal(foldUnmeasured([c('2', { verdict: 'absent' })], false).line, null)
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
// A RUN OF THREE OR MORE CELLS OF ONE EMBRYO: a stage note that does not count genomes says how many
// of them carry the same doubt. Fewer cells, no doubt, or no grouping: nothing is added.
{
  const call = (o: object) => ({ stage: 'blastomere', ploidy: 'diploid', dropout: 0.4, basis: 'stage-default', templates: '', markerFloor: 200, caveat: '', why: '', ...o }) as never
  const doubted = { embryo: 0, stage: call({ dropInCorrected: 0.3 }) }
  const clean = { embryo: 0, stage: call({}) }
  const said = (r: typeof doubted, run: readonly object[]) => stageDoubtText(stageDoubt(r.stage, {}), r, run as never)
  const three = [doubted, clean, { ...doubted }, { embryo: 1, stage: call({ dropInCorrected: 0.3 }) }, undefined]
  assert.ok(said(doubted, three)!.endsWith(' Of this embryo\'s 3 cells in this run, 2 carry this doubt.'), said(doubted, three))
  assert.equal(said(clean, three), undefined)
  const one = [doubted, clean, { ...clean }]
  assert.ok(said(doubted, one)!.endsWith(' Of this embryo\'s 3 cells in this run, 1 carries this doubt.'), said(doubted, one))
  assert.equal(said(doubted, [doubted, clean]), stageDoubt(doubted.stage, {}))
  assert.equal(said({ ...doubted, embryo: undefined } as never, three), stageDoubt(doubted.stage, {}))
  // A doubt of another kind (bulk-like) gets no count.
  const bulky = stageDoubt(call({}), { callRate: 0.96, hetBafSd: 0.10 })
  assert.equal(stageDoubtText(bulky, clean as never, three as never), bulky)
}
// ROUND 3: what the page check of 7de9ddd found, each held here.
{
  const P = await import('./pageSays.ts')
  const { detectUpd } = await import('./abnormalities.ts')
  const { overviewSampleOf, overviewTable } = await import('./overview.ts')
  const call = (o: object) => ({ stage: 'trophectoderm', ploidy: 'diploid', dropout: 0.3, basis: 'b', templates: '2', markerFloor: 200, caveat: '', why: '', ...o }) as never
  // The stage word carries its doubt wherever two copies are not shown, however it was staged.
  const notShown = { diploid: false, haploid: false, staged: true, why: '15.2% heterozygous as read, 3.3% with this array\'s 12.3% drop-in removed, at or under the 10.5% a diploid reaches at any stage. With no parent' }
  assert.ok(stageDoubt(call({}), {}, notShown)!.startsWith('How many genomes this cell carries is not read: 15.2% heterozygous'))
  assert.equal(stageDoubt(call({}), {}, { ...notShown, diploid: true }), undefined)
  // A homozygous run on a cell whose two copies are not shown says nothing of two copies; with no
  // parent it is named by what was measured.
  const run = [{ chrom: '7', startBp: 0, endBp: 60e6, markers: 20000, hets: 10, wholeChromosome: false }]
  const [hap] = detectUpd(run as never, { backgroundHet: 0.1, intensity: true, copiesNotShown: true, noParent: true })
  assert.ok(!/two copies|same homologue|ISOdisomy/.test(hap.evidence.replace('does not show two copies', '')), hap.evidence)
  const [np] = detectUpd(run as never, { backgroundHet: 0.1, intensity: true, noParent: true })
  assert.ok(!/ISOdisomy/.test(np.evidence) && np.evidence.includes('share the stretch by descent'), np.evidence)
  assert.ok(detectUpd(run as never, { backgroundHet: 0.1, intensity: true })[0].evidence.includes('ISOdisomy'), 'with a parent the word stays')
  // A copy-loss piece is a copy lost, not "DNA absent".
  assert.equal(P.segmentKindText(false, { kind: 'copy-loss' }), 'copy lost')
  // A no-signal chromosome's table cell reads as the card does, status included.
  const quiet = { chrom: '3', verdict: 'absent', note: 'LOST: calls at 0.5x', noSignal: true, callFraction: 0.5, lrrShift: -1.4 }
  const cells = P.chromCells(false, quiet, [{ chrom: '3', kind: 'parental-absence', startBp: 1e5, endBp: 197.8e6, noSignal: true, word: 'one reading' }])
  assert.equal(cells.verdict, 'no DNA signal')
  assert.ok(cells.note.endsWith('read in pieces, no DNA signal 0.1 to 197.8 Mb, seen once, not counted as a change'), cells.note)
  // The run's counts say how many losses have no DNA signal.
  const loss = { chrom: '3', gain: false, whole: true, origin: 'unclear', call: 'no-parent', word: 'position only', startBp: 0, endBp: 1,
    pieces: [{ chrom: '3', kind: 'copy-loss', startBp: 0, endBp: 1, locus: 'chr3', noSignal: true }] }
  const t = new Map(overviewTable([overviewSampleOf({ counted: [loss], once: [], seen: [] } as never, { refusals: [] })], new Map()))
  assert.deepEqual([t.get('losses'), t.get('loss, no DNA signal')], [1, 1])
  // A zoom title's length is tagged without a bracket inside a bracket.
  const g = { ...loss, whole: false, startBp: 1e6, endBp: 9e6, pieces: [{ ...loss.pieces[0], startBp: 1e6, endBp: 9e6, placed: false, noSignal: false }] }
  assert.equal(P.callTitle(g as never).match(/\(8\.0 Mb[^)]*\)/)?.[0], '(8.0 Mb, edges not placed)')
  // Not measured names what was not measured; with no parent one sentence says the reading was not made.
  assert.ok(P.foldUnmeasured([{ chrom: '1', verdict: 'not_measured', callFraction: 1, lrrShift: 0 }], false).line!.startsWith("Whether a parent's alleles are absent"))
  assert.ok(P.NO_PARENT_TABLE_SAYS.includes('no parental array was loaded'))
  // The under-70% sentence prints on a sample not reported too.
  assert.ok(P.changesText({ counted: [], once: [], seen: [], notReported: { rows: [] }, partGainsUnread: 0.58 }).includes('Gains of part of a chromosome are not read'))
}
console.log('plainWords.check: no parent named with none loaded, sentences, one row once, one line for an unmeasured table, the page check of round 3')
