// A piece whose edge search did not settle prints its edges as not placed on every surface, and an
// unplaced edge takes no part in a statement about a break. Run: node --experimental-strip-types
// src/edgesPlaced.check.ts (from web/). Keep this file plain .ts: vite loads the figure module.
//
// The rule read here: every place a surface prints a coordinate of a piece on its scan window, the
// words "not placed" (or the download's "neither end placed") follow within the same stretch of
// text, so the coordinate never stands bare; and no fragile-site line names such an edge.
import assert from 'node:assert/strict'
import { createServer } from 'vite'
import { callTitle, changeList, changeLogLines, defectsForResult, locusText, pdfCells, pieceText, rowLine, seenLocus, seenMarkText, segmentSpanText, spanText, summaryParts, whereText } from './pageSays.ts'
import { headline } from './defects.ts'
import { syngamyTable, tableSampleOf } from './syngamyTable.ts'
import { fragileLines } from './fragileSites.ts'
import { segmentCoords, WINDOW_SAYS, type Segment } from './segments.ts'
import { buildReportPdf, timingWhere } from './syngamyPdf.ts'
import { stretchWhere } from './timing.ts'

const vite = await createServer({ server: { middlewareMode: true }, appType: 'custom', logLevel: 'error' })
const { defectMark } = await vite.ssrLoadModule('/src/CallPlot.tsx')
await vite.close()

// A piece on its scan window whose end falls inside FRA6E (chr6 160,275,245 to 166,079,958), and a
// placed piece whose start falls inside FRA3B (chr3 59,623,632 to 63,846,635).
const win: Segment = { kind: 'copy-loss', chrom: '6', markers: 9600, absent: 3000, rate: 0.31, startBp: 120_000_000,
  endBp: 162_400_000, spanBp: 42_400_000, score: 800, nullRate: 0.09 }
const placed: Segment = { kind: 'copy-loss', chrom: '3', markers: 9600, absent: 3000, rate: 0.31, startBp: 61_000_000,
  endBp: 90_000_000, spanBp: 29_000_000, score: 800, nullRate: 0.09,
  refined: { startBp: 61_200_000, startLoBp: 61_150_000, startHiBp: 61_250_000, endBp: 90_000_000,
    endLoBp: 89_950_000, endHiBp: 90_050_000, spanBp: 28_800_000 } }
const chrom = (c: string) => ({ chrom: c, verdict: 'present', callFraction: 1, lrrShift: 0, note: '', informative: 5000, absent: 50, rate: 0.01 })
const r = {
  role: 'paternal', noParent: true, segments: [win, placed], chroms: ['3', '6'].map(chrom),
  gains: [], losses: [{ where: 'chr6 120.0-162.4Mb', kind: 'segment', origin: 'not determinable', why: 'w', called: false },
    { where: 'chr3 61.2-90.0Mb', kind: 'segment', origin: 'not determinable', why: 'w', called: false }],
  oneParent: [], dosageCalls: [{ where: 'chr6 120.0-162.4Mb', verdict: 'not-evaluable', shift: NaN, z: NaN, impliedF: NaN, window: 0, why: 'w', material: 'blastomere' }],
  findings: [], refusals: [], stage: { stage: 'blastomere', why: 'w', dropout: 0.3 }, originClass: 'unclear',
  zygosity: 'biparental', genomeRate: 0.1, explainable: 0.2, informative: 1000, limits: [], notes: [],
  spermType: 'unknown', verdict: 'unclear', markerPositions: new Map(), siblingCalls: [],
} as never
assert.equal(segmentCoords(win).interval, WINDOW_SAYS)

const defects = defectsForResult(r)
const list = changeList(defects, 'none')
const rows = [...list.counted, ...list.once, ...list.seen]
const w = defects.find((d) => d.chrom === '6')!
assert.equal(w.placed, false)
assert.equal(defects.find((d) => d.chrom === '3')!.placed, true)
const nr = changeList(defects, 'none', false).notReported!.rows

const texts: [string, string][] = [
  // The row's length, on the card's row, in the report's summary, and in the zoom's title.
  ...rows.flatMap((g) => [['spanText', spanText(g)], ['callTitle', callTitle(g)]] as [string, string][]),
  ['summary', summaryParts(list).changes],
  ['segment table span', segmentSpanText(win)],
  ...rows.flatMap((g) => [['whereText', whereText(g)], ['rowLine', rowLine(g)], ['pdfCells', pdfCells(g, 'none').join(' | ')],
    ...g.pieces.map((p) => ['pieceText', pieceText(p, g)] as [string, string])] as [string, string][]),
  ...nr.flatMap((g) => [['seen piece', g.pieces.map((p) => pieceText(p, g)).join(' | ')],
    ['seen mark', seenMarkText({ ...g, dir: 'loss' }).sentence]] as [string, string][]),
  ['locusText', locusText(w)], ['headline', headline(w)], ['seenLocus', seenLocus(w)],
  ['timingWhere', timingWhere({ ...w, placed: false })], ['stretchWhere', stretchWhere(w, { fromBp: 130_000_000, toBp: 140_000_000 })],
  ...changeLogLines(r, 'sample').map((x) => ['run log', x[1]] as [string, string]),
  ...syngamyTable([tableSampleOf('s', r, { head: { word: 'W' }, setup: 'none', list, defects } as never)]).trim().split('\n')
    .map((l) => ['download row', l] as [string, string]),
]
// The download's marker count is the row's own: the piece's segment, not the whole array's.
{
  const { COLUMNS } = await import('./syngamyTable.ts')
  const rowsOut = syngamyTable([tableSampleOf('s', r, { head: { word: 'W' }, setup: 'none', list, defects } as never)]).trim().split('\n').slice(1).map((l) => l.split('\t'))
  const at = (row: string[], c: string) => row[COLUMNS.indexOf(c as never)]
  assert.deepEqual(rowsOut.map((x) => [at(x, 'chrom'), at(x, 'informative_markers')]), [['6', '9600'], ['3', '9600']])
}
const mark = defectMark(w, (r as { segments: Segment[] }).segments, null, undefined)
texts.push(['figure sentence', mark.sentence], ['figure lines', mark.lines.join(' | ')])
assert.equal(mark.unplaced, true, 'the zoom labels its drawn edges as not placed')

const pdf = Buffer.from(await (await buildReportPdf({
  files: [{ name: 'sample', size: 1, sha256: 'x', role: 'sample', markers: 1000, result: r }],
  donorHeterozygosity: 0.17, startedAt: null, generatedAt: '2026-01-01 00:00:00Z', tool: 'OriginMarker', reportId: 'CHECK', fromExamples: true,
} as never)).arrayBuffer()).toString('latin1')
const strings = [...pdf.matchAll(/\(((?:\\.|[^\\)])*)\) Tj/g)].map((m) => m[1].replace(/\\([0-7]{3})|\\(.)/g, (_, o, c) => (o ? String.fromCharCode(parseInt(o, 8)) : c)))
texts.push(['report', strings.join(' ').replace(/\s+/g, ' ')])

/** Every printed form of the window piece's two edges. */
const FORMS = [120_000_000, 162_400_000].flatMap((x) => [x.toLocaleString('en-US'), String(x), (x / 1e6).toFixed(1), (x / 1e6).toFixed(2)])
  // And its length: a length printed for a piece whose edges are not placed carries the tag too.
  .concat(['42.4'])
const bare: string[] = []
for (const [where, t] of texts) {
  for (const f of FORMS) {
    for (let i = t.indexOf(f); i >= 0; i = t.indexOf(f, i + 1)) {
      // A digit beside the match is another number, not this coordinate.
      if (/\d/.test(t[i - 1] ?? '') || /\d/.test(t[i + f.length] ?? '')) continue
      if (!/not placed|neither end placed/.test(t.slice(i, i + 260))) bare.push(`${where}: ...${t.slice(Math.max(0, i - 40), i + 80)}...`)
    }
  }
}
assert.deepEqual(bare, [], `an unplaced edge printed as a bare coordinate:\n${bare.join('\n')}`)
assert.ok(texts.some(([k]) => k === 'report') && strings.some((s) => s.includes('120,000,000') || s.includes('120.0')),
  'the report prints the window piece, so the rule above was read on it')

// No fragile-site line for an unplaced edge, on the card, in the download or in the report; the placed
// piece's break in FRA3B keeps its line.
assert.deepEqual(fragileLines(list), ['chr3: Break at 61.2 Mb in fragile site FRA3B (Georgakilas et al. 2014, Table 3)'])
assert.ok(!texts.some(([, t]) => t.includes('FRA6E')), 'no surface names FRA6E for the window edge at 162.4 Mb')
assert.ok(texts.find(([k]) => k === 'report')![1].includes('FRA3B'), 'the placed break still prints its line in the report')
console.log('edgesPlaced.check: an unplaced edge is never a bare coordinate and never a break, on every surface')
