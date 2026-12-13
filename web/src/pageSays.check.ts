// The headline, the words on the changes, and one count, one set of coordinates and one pair of
// numbers per change on every surface. Plan item 3.14, P1 to P4.
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import {
  callTitle, changeList, changesText, COUNTED, defectsForResult, disturbedText, figureTitle, headlineOf, kindOf, MEASURED, pairText, pdfCells, readAgainst, rowLine,
  saidOf, spanMb, whereText, whoseText, WORD, type HeadInput,
  NO_SIGNAL_SAYS, partGainsUnreadSays, reportOf, chromCells, aneuploidyCells, PARTLY_LOST_SAYS, dosageVerdictText,
} from './pageSays.ts'
import { readdirSync } from 'node:fs'
import { literals } from './prose.check.ts'
import { callDosageOrigin, type Material } from './dosageOrigin.ts'
import { originPosterior } from './originPosterior.ts'
import { callSiblingOrigin } from './siblingOrigin.ts'
import { sexMaterial } from './sexMaterial.ts'
import { headline as defectHeadline } from './defects.ts'
import { syngamyTable, tableSampleOf } from './syngamyTable.ts'
import { KIND_WORD, withMechanism, type Defect } from './defects.ts'

const root = new URL('../../audit/truth/', import.meta.url)

// ---------------------------------------------------------------- P1, the 31 published cells
{
  const cells = JSON.parse(readFileSync(new URL('page-says-cells.json', root), 'utf8')) as
    (HeadInput & { cell: string; setup: string; expected: string })[]
  assert.equal(cells.length, 93, '31 cells in three setups')
  const words: Record<string, Record<string, number>> = {}
  for (const c of cells) {
    const h = headlineOf(c, '')
    assert.equal(h.word, c.expected, `${c.cell} ${c.setup}: ${h.word}, expected ${c.expected}`)
    if (h.word === 'UNCLEAR') assert.ok(h.reason && h.line.length > 20, `an unclear card says why: ${c.cell}`)
    ;(words[c.setup] ??= {})[h.word] = (words[c.setup][h.word] ?? 0) + 1
  }
  // One fewer in each setup than the 6.10.0 measurement: cell 1 is the one published cell the run
  // itself calls uninterpretable, at a 0.675 call rate against the 0.70 bound, and a sample that
  // reads "do not read parental calls from this sample" no longer gets a parental word. Its
  // `damaged` input is taken from the same records the rest of this fixture is, where it carries an
  // integrity.uninterpretable refusal in all three setups.
  assert.equal(words.two['BOTH PARENTS'], 23)
  assert.equal(words.father['FATHER + SECOND PARENT'], 25)
  assert.equal(words.recon['FATHER + SECOND PARENT'], 27)
  assert.equal(cells.filter((c) => c.damaged && headlineOf(c, '').reason === 'damaged').length, 3)
  // No cell gets a headline the paper contradicts: all 31 are children of both donors.
  for (const c of cells) assert.ok(!['GYNOGENETIC', 'ANDROGENETIC', 'NEITHER PARENT'].includes(headlineOf(c, '').word), c.cell)
  console.log('  P1: 23 both parents, 25 father + second parent, 27 with the rebuilt father; the rest unclear with a reason')
}

// ---------------------------------------------------------------- the headline rule on its own
{
  const base: HeadInput = { failed: false, zygosity: 'diploid', cls: 'unclear', loaded: [
    { who: 'father', check: 'carries', present: 17, read: 22, absent: false, ratio: 2.3 },
    { who: 'mother', check: 'carries', present: 19, read: 22, absent: false }] }
  assert.equal(headlineOf(base, '').word, 'BOTH PARENTS')
  assert.equal(headlineOf({ ...base, loaded: [base.loaded[0]] }, '').word, 'FATHER + SECOND PARENT')
  assert.equal(headlineOf({ ...base, failed: true }, '').reason, 'failed')
  assert.equal(headlineOf({ ...base, zygosity: 'unknown' }, '').reason, 'copy-number')
  assert.equal(headlineOf({ ...base, loaded: [base.loaded[0], { ...base.loaded[1], check: 'unshown', present: 1 }] }, '').reason, 'not-shown')
  const dis = headlineOf({ ...base, loaded: [{ ...base.loaded[0], absent: true, ratio: 3.4 }] }, '')
  assert.equal(dis.reason, 'disagree')
  assert.ok(dis.line.includes('17 of 22') && dis.line.includes('3.4x'), dis.line)
  // A genome read as one copy keeps the class the ratio gives: a pronucleus is still a pronucleus.
  assert.equal(headlineOf({ ...base, zygosity: 'uniparental_homozygous', cls: 'androgenetic' }, '').word, 'ANDROGENETIC')
  // Except biparental, which a one-genome cell cannot be: the card said BIPARENTAL beside its own
  // badge reading uniparental homozygous. Both readings stand; the headline says they disagree.
  const one = headlineOf({ ...base, zygosity: 'uniparental_homozygous', cls: 'biparental' }, '')
  assert.equal(one.word, 'UNCLEAR')
  assert.equal(one.reason, 'disagree')
  assert.ok(one.line.includes('one genome') && one.line.includes('both parents'), one.line)
  // A sample the run calls uninterpretable gets no parental word at all, whatever the class says.
  for (const cls of ['biparental', 'androgenetic', 'gynogenetic', 'neither_parent']) {
    const d = headlineOf({ ...base, cls, damaged: 'DAMAGED SAMPLE: call rate 55.7% is below the 70% this tool can reference against' }, '')
    assert.equal(d.word, 'UNCLEAR', cls)
    assert.equal(d.reason, 'damaged', cls)
    assert.ok(d.line.startsWith('DAMAGED SAMPLE: call rate 55.7%') && d.line.includes('no parent is read'), d.line)
    assert.equal(d.decided, false)
  }
  assert.ok(!/—/.test(JSON.stringify([headlineOf(base, ''), dis, one])), 'no em dashes')
}

// ---------------------------------------------------------------- the line above the headline
// It names the arrays that were LOADED. With the mother alone it used to print the sperm donor's
// slot, which is empty, so the line ended in "vs " and named nobody.
{
  const father = { noParent: false, role: 'paternal' } as const
  const mother = { noParent: false, role: 'maternal' } as const
  assert.equal(readAgainst(father, true, 'dad.probes', 'mum.probes'), 'vs dad.probes and mum.probes')
  assert.equal(readAgainst(father, false, 'dad.probes', ''), 'vs dad.probes')
  assert.equal(readAgainst(mother, false, '', 'mum.probes'), 'vs mum.probes')
  assert.equal(readAgainst({ noParent: true, role: 'paternal' }, false, '', ''), 'no parent loaded')
  for (const line of [readAgainst(mother, false, '', 'mum.probes'), readAgainst(father, false, 'dad.probes', '')]) {
    assert.ok(!line.endsWith('vs '), `the line never ends in a bare "vs": ${line}`)
  }
}

// ---------------------------------------------------------------- P2 to P4 on one cell
// The published three-event cell with both parents: 6q in two adjacent pieces found two ways, 16q
// and 18p found two ways, a 3q stretch seen by the newer scan alone, a chr18 imbalance.
const piece = (chrom: string, s: number, e: number, origin: 'paternal' | 'maternal', over: Partial<Defect> = {}): Defect => ({
  chrom, startBp: s, endBp: e, kind: 'parental-absence', locus: `chr${chrom}:${s.toLocaleString('en-US')}-${e.toLocaleString('en-US')}`,
  interval: '+/-100 kb / +/-200 kb', origin, why: 'x', step: 'run',
  second: { verdict: 'parent-lost', parent: origin }, rate: 0.105, nullRate: 0.023, ...over,
})
const cellA: Defect[] = [
  { chrom: '18', startBp: 0, endBp: 78_009_148, kind: 'whole-chromosome', locus: 'chr18', origin: 'unclear', why: 'x', step: 'imbalance' },
  piece('6', 107_034_701, 163_755_870, 'paternal'),
  piece('16', 73_603_649, 90_146_288, 'maternal', { rate: 0.114, nullRate: 0.017 }),
  piece('18', 65_863, 14_717_921, 'maternal', { rate: 0.158, nullRate: 0.017 }),
  piece('6', 71_075_343, 107_033_570, 'paternal', { rate: 0.106 }),
  piece('3', 146_367_804, 154_890_206, 'maternal', { step: 'allele-scan', second: undefined, rate: 0.063, nullRate: 0.019, lrr: -0.181 }),
]
{
  const l = changeList(cellA, 'two')
  assert.equal(l.counted.length, 3, 'one loss printed as two pieces is one change')
  assert.deepEqual(l.counted.map((g) => g.word), ['found two ways', 'found two ways', 'found two ways'])
  assert.deepEqual(l.once.map((g) => g.chrom), ['3'])
  assert.deepEqual(l.seen.map((g) => g.chrom), ['18'])
  assert.equal(changesText(l), '3 changes found on chromosomes 1 to 22; 1 more stretch seen once, not confirmed.')
  const head = headlineOf({ failed: false, zygosity: 'diploid', cls: 'unclear', loaded: [
    { who: 'father', check: 'carries', present: 17, read: 22, absent: false },
    { who: 'mother', check: 'carries', present: 19, read: 22, absent: false }] }, changesText(l))
  assert.equal(head.line, "Both parents' genomes are in this cell. 3 changes found on chromosomes 1 to 22; 1 more stretch seen once, not confirmed.")
  assert.equal(figureTitle(head, l, { failed: false, zygosity: 'diploid', cls: 'x', loaded: [] }),
    "Both parents' copies are present on every chromosome, except three stretches and one stretch seen once.")
  // One set of coordinates: the card line, the PDF cells and the figure all print the pieces' own.
  const six = l.counted.find((g) => g.chrom === '6')!
  assert.equal(whereText(six), 'chr6 71.1-107.0, 107.0-163.8 Mb')
  assert.ok(rowLine(six).startsWith(whereText(six)))
  const [where, , word, detail] = pdfCells(six, 'two')
  assert.equal(where, whereText(six))
  assert.equal(word, six.word)
  for (const p of six.pieces) {
    assert.ok(detail.includes(p.locus), `the PDF prints the refined locus: ${p.locus}`)
    // One pair of numbers: the card's pair, the PDF's and the figure line's are the same digits.
    const pair = pairText(p).match(/[\d.]+%/g)!
    assert.ok(pair.every((x) => detail.includes(x)), `the PDF quotes the card's pair ${pair}`)
    assert.ok(pair.every((x) => saidOf(p)!.includes(x)), `the figure quotes the card's pair ${pair}`)
  }
  assert.ok(detail.includes('19 of 26'), 'the measured count is in the PDF')
  // P3: no named, printed call carries a band word.
  for (const g of [...l.counted, ...l.once]) assert.ok(!/no call|weak|no parent|\b[A-F]\b/.test(g.word), g.word)
}

// ---------------------------------------------------------------- a disturbed genome is a sentence
// The complex finding (abnormalities.detectComplex) is a property of the whole genome: no row, not
// counted, said once.
{
  const complex: Defect = {
    chrom: 'genome', startBp: 0, endBp: 0, kind: 'complex', locus: 'whole genome', origin: 'unclear', step: 'finding',
    why: '9 of 22 autosomes deviate from this array\'s own centre, a share of 0.41 over the 0.3 at which self-reference fails',
  }
  for (const setup of ['two', 'measured', 'none'] as const) {
    const l = changeList([...cellA, complex], setup)
    assert.ok(![...l.counted, ...l.once, ...l.seen].some((g) => g.chrom === 'genome'), `no genome row (${setup})`)
    assert.equal(l.counted.length + l.once.length, changeList(cellA, setup).counted.length + changeList(cellA, setup).once.length)
    assert.equal(disturbedText(l), '9 of 22 chromosomes carry a change: this cell\'s genome is widely disturbed.')
    assert.ok(!/letter|\u2014/.test(disturbedText(l)))
  }
  assert.equal(disturbedText(changeList(cellA, 'two')), '')
}

// ---------------------------------------------------------------- a second copy lost on a lost chromosome
// partLost.ts prints a copy-loss piece beside a whole-chromosome loss only a further copy down, so
// the piece reads as a second copy lost, with or without a parent; an allele-scan stretch does not.
{
  const wholeLoss = (origin: 'paternal' | 'unclear'): Defect => ({
    chrom: '6', startBp: 0, endBp: 170_000_000, kind: 'copy-loss', locus: 'chr6', origin, why: 'x',
    step: origin === 'unclear' ? 'whole-intensity' : 'whole-alleles',
  })
  const copyPiece: Defect = {
    chrom: '6', startBp: 120_000_000, endBp: 170_400_000, kind: 'copy-loss', locus: 'chr6:120,000,000-170,400,000',
    origin: 'unclear', why: 'x', step: 'intensity', rate: 0.4, nullRate: 0.1,
  }
  for (const [setup, origin] of [['none', 'unclear'], ['measured', 'paternal']] as const) {
    const l = changeList([wholeLoss(origin), copyPiece], setup)
    const all = [...l.counted, ...l.once]
    assert.equal(whoseText(all.find((g) => !g.whole)!), 'second copy lost too', setup)
    assert.notEqual(whoseText(all.find((g) => g.whole)!), 'second copy lost too')
  }
  const alleleStretch: Defect = { ...copyPiece, kind: 'parental-absence', step: 'allele-scan', origin: 'maternal' }
  const l = changeList([wholeLoss('paternal'), alleleStretch], 'measured')
  assert.equal(whoseText([...l.counted, ...l.once].find((g) => !g.whole)!), "mother's copy missing")
  // Without a whole-chromosome loss the piece keeps its own wording.
  assert.equal(whoseText(changeList([copyPiece], 'none').counted[0]), 'copy lost, parent not named')
}

// ---------------------------------------------------------------- one stretch, two scans
// A loss from the copy scan and from an absence scan over the same stretch is one row with both
// readings; a different stretch on the same chromosome stays its own row.
{
  const at = (s: number, e: number, over: Partial<Defect>): Defect => ({
    chrom: '15', startBp: s, endBp: e, kind: 'copy-loss', locus: `chr15:${s}-${e}`, origin: 'unclear', why: 'x', ...over,
  })
  const copy15 = at(71_500_000, 100_000_000, { step: 'intensity', rate: 0.3, nullRate: 0.1 })
  const abs15 = at(76_600_000, 98_900_000, { kind: 'parental-absence', step: 'window', rate: 0.2, nullRate: 0.02 })
  const copy11 = { ...at(18_600_000, 26_300_000, { step: 'intensity' }), chrom: '11' }
  const abs11 = { ...at(17_400_000, 130_300_000, { kind: 'parental-absence', step: 'window' }), chrom: '11' }
  const l = changeList([copy15, abs15, copy11, abs11], 'measured')
  const fifteen = l.once.filter((g) => g.chrom === '15')
  assert.equal(fifteen.length, 1, 'one stretch read by two scans is one row')
  assert.equal(fifteen[0].pieces.length, 2, 'both readings kept')
  assert.equal(fifteen[0].word, 'one reading')
  assert.equal(whoseText(fifteen[0]), 'copy lost, parent not named')
  assert.equal(spanMb(fifteen[0]), '28.5', 'overlapping readings counted once')
  assert.equal(whereText(fifteen[0]), 'chr15 71.5-100.0, 76.6-98.9 Mb')
  assert.equal(l.once.filter((g) => g.chrom === '11').length, 2, 'different stretches stay two rows')
  assert.ok(changesText(l).includes('3 more stretches'), changesText(l))
  const named = changeList([copy15, { ...abs15, origin: 'paternal', step: 'allele-scan' }], 'measured')
  assert.equal(named.once.length, 1)
  assert.equal(whoseText(named.once[0]), "father's copy missing", 'the row names the parent the call names')
  assert.ok(!named.counted.length, 'never found two ways')
}

// ------------------------------------------------- a change's figure says what its row says
// The figure under an opened row used to compose its own sentence and fell back to whichever
// parent was loaded where the call named none, so a row reading "a parent's copy missing, parent
// not named" drew a figure headed "the father's copy is missing". One function now writes both.
{
  const stretch = (origin: 'paternal' | 'maternal' | 'unclear'): Defect => ({
    chrom: '6', startBp: 31_326_410, endBp: 168_848_043, kind: 'parental-absence',
    locus: 'chr6:31,326,410-168,848,043', origin, why: 'x', step: 'window',
    rate: 0.068, nullRate: 0.017,
  })
  const row = changeList([stretch('unclear')], 'measured').once[0]
  assert.equal(whoseText(row), "a parent's copy missing, parent not named")
  assert.equal(callTitle(row),
    "Chromosome 6, 31.3 to 168.8 Mb (137.5 Mb): a parent's copy missing, parent not named.")
  // Whatever the row says about a parent, the title says the same, on every kind of row.
  const rows = [stretch('unclear'), stretch('paternal'), stretch('maternal'),
    { ...stretch('paternal'), kind: 'copy-loss' as const, step: 'intensity' as const },
    { ...stretch('unclear'), kind: 'copy-gain' as const, step: 'intensity' as const },
    { ...stretch('maternal'), locus: 'chr6', startBp: 0, step: 'whole-alleles' as const }]
    .flatMap((d) => { const l = changeList([d], 'measured'); return [...l.counted, ...l.once, ...l.seen] })
  for (const g of rows) {
    const named = /father|mother/.test(whoseText(g))
    assert.equal(/father|mother/.test(callTitle(g)), named,
      `row "${whoseText(g)}" and title "${callTitle(g)}" disagree about naming a parent`)
    assert.ok(callTitle(g).includes(whoseText(g)), callTitle(g))
  }
  // A whole chromosome prints no span: with no parent its row's end is 0, and "(0 Mb)" is not a size.
  assert.ok(callTitle(rows[rows.length - 1]).startsWith('Whole chromosome 6: '), callTitle(rows[rows.length - 1]))
}

// ---------------------------------------------------------------- a call read by stretch, as the page builds it
// The page times the card rows of each unit (defectsForResult, readingOf, timeGroup), stores them as
// result.uniformity, and titles each row's figure with callTitle over the card's change list. This
// takes that path on a whole loss of 17 beside a sister that loses 0 to 52.6 Mb and gains the rest,
// both with no parent loaded.
{
  const { readingOf, timeGroup } = await import('./timing.ts')
  const chrom = (c: string, over: object = {}) => ({
    chrom: c, aneuploidy: undefined, lostParent: undefined, callFraction: 1, lrrShift: 0, ...over,
  })
  const cell = (over: object) => ({
    role: 'paternal', noParent: true, gains: [], losses: [], oneParent: [], dosageCalls: [], findings: [],
    stage: { stage: 'single-cell' }, segments: [], chroms: [chrom('17'), chrom('1')], ...over,
  }) as never
  const seg = (kind: string, start: number, end: number) => ({
    chrom: '17', kind, startBp: start, endBp: end, spanBp: end - start, markers: 4000, score: 900,
  })
  const whole = cell({ chroms: [chrom('17', { aneuploidy: 'loss' }), chrom('1')] }) as any
  const parts = cell({ segments: [seg('copy-loss', 6157, 52_598_275), seg('copy-gain', 52_618_539, 78_359_420)] }) as any
  const timed = timeGroup([whole, parts].map((r) => readingOf(defectsForResult(r), r)))
  ;[whole, parts].forEach((r, i) => { r.uniformity = timed[i] })
  const titles = (r: never) => changeList(defectsForResult(r), 'none').counted.concat(changeList(defectsForResult(r), 'none').once)
    .map((g) => callTitle(g))
  const w = titles(whole).find((t) => t.startsWith('Whole chromosome 17'))
  assert.ok(w, `no whole-17 title among ${titles(whole)}`)
  assert.equal(w, 'Whole chromosome 17: copy lost, parent not named, origin read by stretch.')
  assert.equal(titles(parts).length, 2, String(titles(parts)))
  for (const t of titles(parts)) assert.ok(!t.includes('read by stretch'), `a call of one stretch is not split: ${t}`)

  // Rule R on the same path: the whole-loss cell not reportable. It prints no origin word on any
  // row, and its sister, left as one reportable cell, prints none either.
  const { notReportable } = await import('./pageSays.ts')
  const off = cell({ chroms: [chrom('17', { aneuploidy: 'loss' }), chrom('1')],
    refusals: [{ claim: 'sample', chrom: '', gate: 'integrity.uninterpretable' }] }) as any
  const sis = cell({ segments: [seg('copy-loss', 6157, 52_598_275), seg('copy-gain', 52_618_539, 78_359_420)] }) as any
  const t2 = timeGroup([off, sis].map((r) => readingOf(defectsForResult(r), r, !notReportable(r))))
  ;[off, sis].forEach((r, i) => { r.uniformity = t2[i] })
  for (const r of [off, sis]) {
    for (const d of defectsForResult(r)) {
      assert.ok(!d.mechanism || d.mechanism === 'none', `chr${d.chrom} prints an origin word`)
      assert.equal(d.mechanismStretches, undefined)
    }
  }
}

// ---------------------------------------------------------------- the opened row says why no origin is given
// The same sentence the report's timing table prints for the row, from the same uniformity entry.
{
  const { whenLines } = await import('./pageSays.ts')
  const { timingRows } = await import('./syngamyPdf.ts')
  const why = 'one unit of this embryo was read; one cell cannot say when a change arose'
  const u = { chrom: '17', kind: 'copy-loss', startBp: 6157, endBp: 52_598_275, whole: false, mechanism: 'none' as const, why }
  const row = withMechanism([{ chrom: '17', kind: 'copy-loss', startBp: 6157, endBp: 52_598_275, locus: 'chr17:6,157-52,598,275',
    origin: 'unclear', why: '' } as never], [u])
  assert.deepEqual(whenLines({ pieces: row } as never), ['When it arose: not called. One unit of this embryo was read; one cell cannot say when a change arose.'])
  assert.equal(timingRows([u])[0].why, why)
}

// ---------------------------------------------------------------- the run log of a sample not reportable
{
  const { changeLogLines } = await import('./pageSays.ts')
  const r = (refusals: unknown[]) => ({
    refusals, segments: [],
    gains: [{ where: 'chr7', called: true, origin: 'maternal', why: 'w' }],
    losses: [{ where: 'chr16 0.1-36.6Mb', called: false, origin: 'not determinable', why: 'w' }],
  }) as never
  const seen = changeLogLines(r([{ claim: 'sample', gate: 'integrity.uninterpretable' }]), 'S').map((x) => x[1])
  assert.deepEqual(seen, ['chr7: higher than the rest of this array. Not reported: this sample is not reportable.',
    'chr16 0.1-36.6Mb: lower than the rest of this array. Not reported: this sample is not reportable.'])
  for (const l of seen) assert.ok(!/copy missing|extra copy|maternal|paternal|not determinable/.test(l), l)
  const shown = changeLogLines(r([]), 'S').map((x) => x[1])
  assert.equal(shown[1], 'loss chr16 0.1-36.6Mb: parent not named. W')
  // A chromosome with no DNA signal says so in the log, as on the card, and names no copy missing.
  const nosig = changeLogLines({ ...(r([]) as object), losses: [{ where: 'chr5', called: false, origin: 'not determinable', why: 'w' }],
    chroms: [{ chrom: '5', aneuploidy: 'loss', noSignal: true }] } as never, 'S', 'paternal').map((x) => x[1])
  assert.equal(nosig[1], `chr5: ${NO_SIGNAL_SAYS}.`)
  // The origin channel's lines, one interval and several for one reason, go the same way.
  const calls = (refusals: unknown[]) => ({ ...(r(refusals) as object), gains: [], losses: [], dosageCalls: [
    { where: 'chr1 0.1-20.0Mb', cls: 'copy-loss', verdict: 'not-evaluable', why: 'too few markers' },
    { where: 'chr1 30.0-60.0Mb', cls: 'copy-loss', verdict: 'not-evaluable', why: 'too few markers' },
    { where: 'chr1 70.0-90.0Mb', cls: 'copy-loss', verdict: 'not-evaluable', why: 'too few markers' },
    { where: 'chr2 1.0-9.0Mb', cls: 'copy-gain', verdict: 'loaded-parent', why: 'the father' }] }) as never
  const off = changeLogLines(calls([{ claim: 'sample', gate: 'integrity.uninterpretable' }]), 'S').map((x) => x[1])
  assert.deepEqual(off, ['4 intervals, on chr1, chr2: origin not read: the sample is not reportable'])
  const on = changeLogLines(calls([]), 'S').map((x) => x[1])
  assert.deepEqual(on, ['origin (extra copy) chr2 1.0-9.0Mb: the father',
    '3 intervals (copy lost) not evaluable for the same reason, on chr1: too few markers'])
  for (const l of on) assert.ok(!/\b[a-z]+-[a-z]+(-[a-z]+)* (origin|intervals)\b/.test(l), `a code name in the run log: ${l}`)
}

// ---------------------------------------------------------------- a whole call withdrawn after its note was written
{
  const { chromCells } = await import('./pageSays.ts')
  const c = { chrom: '17', verdict: 'present', callFraction: 0.5, lrrShift: -0.9,
    note: "LOST: this chromosome calls at 50% of the genome's median rate" }
  const rows = [{ chrom: '17', kind: 'copy-loss', startBp: 6157, endBp: 52_598_275 },
    { chrom: '17', kind: 'copy-gain', startBp: 52_618_539, endBp: 78_359_420 }, { chrom: '3', kind: 'copy-loss', startBp: 0, endBp: 0 }]
  assert.equal(chromCells(false, c, rows).note, 'not called whole: read in pieces, loss 0.0 to 52.6 Mb; gain 52.6 to 78.4 Mb')
  assert.equal(chromCells(false, c).note, 'not called whole: no change stands on it')
  assert.ok(chromCells(false, { ...c, aneuploidy: 'loss' }, rows).note.startsWith('LOST: '), 'a whole call that stands keeps its note')
  assert.ok(!chromCells(true, c, rows).note.includes('LOST'))
}

// ---------------------------------------------------------------- the taxonomy's rows, in words
// A row from the taxonomy printed the class as the code spells it: "segmental upd" in a column
// whose other rows read "the father's copy missing". Every class has a phrase in defects.KIND_WORD.
{
  const finding = (cls: Defect['kind']): Defect => ({
    chrom: '6', startBp: 66_421_442, endBp: 170_907_734, kind: cls,
    locus: 'chr6:66,421,442-170,907,734', origin: 'unclear', why: 'x', step: 'finding',
  })
  assert.equal(whoseText(changeList([finding('segmental-upd')], 'two').once[0]), 'segment from one parent only')
  // And the parent where the row has one, which its own figure heading prints.
  assert.equal(whoseText(changeList([{ ...finding('segmental-upd'), origin: 'maternal' }], 'two').once[0]),
    "segment from one parent only, the mother's")
  assert.equal(whoseText(changeList([finding('cnn-loh')], 'two').once[0]), 'both copies from one parent, copy number normal')
  assert.equal(whoseText(changeList([finding('isodisomy')], 'two').once[0]), 'both copies are the same parental homologue')
  for (const cls of Object.keys(KIND_WORD) as Defect['kind'][]) {
    if (cls === 'complex') continue // genome-scoped: a sentence under the list, never a row
    const row = changeList([finding(cls)], 'two')
    const text = whoseText([...row.counted, ...row.once, ...row.seen][0])
    assert.ok(!/\b(upd|loh|cnn|de novo)\b/.test(text), `${cls} prints a code word: ${text}`)
  }
}

// ---------------------------------------------------------------- one parent, no two-parent count
// The opposite-homozygote count needs both parents' arrays; a one-parent row quotes the copy-state
// score instead, with the father measured, the father rebuilt or the mother alone.
{
  const chrom = (c: string, over: object = {}) => ({
    chrom: c, aneuploidy: undefined, lostParent: undefined, callFraction: 1, lrrShift: 0,
    copyState: { state: 'disomic', base: 0.2, r: 0.45, n1: 500, n2: 500 }, ...over,
  })
  const result = (role: 'paternal' | 'maternal', twoParents: boolean) => ({
    role, twoParents, segments: [], gains: [], losses: [], oneParent: [], dosageCalls: [], findings: [],
    chroms: [chrom('6', {
      aneuploidy: 'loss', lostParent: role, callFraction: 0.75, lrrShift: -0.87,
      contribution: { informative: 26930, fraction: 0.314, onlyA: 0, onlyB: 0 },
      copyState: { state: 'parent-lost', base: 0.26, r: 0.97, n1: 4376, n2: 3238 },
    }), ...['1', '2', '3'].map((c) => chrom(c))],
  }) as never
  for (const role of ['paternal', 'maternal'] as const) {
    const one = defectsForResult(result(role, false)).find((d) => d.chrom === '6')!
    assert.ok(!one.why.includes('opposite homozygotes'), `a one-parent row carries a two-parent count: ${one.why}`)
    const who = role === 'paternal' ? 'father' : 'mother'
    assert.ok(one.why.includes(`Read with the ${who} alone`) && one.why.includes('0.97') && one.why.includes('0.45'), one.why)
    const two = defectsForResult(result(role, true)).find((d) => d.chrom === '6')!
    assert.ok(two.why.includes('Of 26,930 markers where the parents are opposite homozygotes'), two.why)
  }
}

// ---------------------------------------------------------------- R0: a withheld run names no parent
// Where the run withholds its parents (scoreSample sets parentWithheld), the whole-chromosome rows
// read from the alleles name nobody either, in the row, its reason and the report's table.
{
  const result = (withheld?: string) => ({
    role: 'paternal', twoParents: true, segments: [], gains: [], losses: [], oneParent: [], dosageCalls: [], findings: [],
    ...(withheld ? { parentWithheld: withheld } : {}),
    chroms: [{ chrom: '1', aneuploidy: undefined, lostParent: 'paternal', callFraction: 1.02, lrrShift: 0,
      contribution: { informative: 2164, fraction: 0.109, onlyA: 0.012, onlyB: 0.878 } }],
  }) as never
  const named = defectsForResult(result()).find((d) => d.chrom === '1')!
  assert.equal(named.origin, 'paternal', 'with no withhold the alleles name the parent')
  const said = 'no parent is named on this run: the array loaded as the paternal parent is not the sex that slot requires. See the notice on this sample for what to do.'
  const row = defectsForResult(result(said)).find((d) => d.chrom === '1')!
  assert.equal(row.origin, 'unclear', 'a withheld run names no parent on a whole-chromosome row')
  assert.ok(!/father|mother|paternal copy|maternal copy/i.test(row.why), row.why)
  assert.ok(row.why.includes('No parent is named on this run'), row.why)
  assert.equal(kindOf(row, 'two'), 'whole', 'the event is still counted as the whole call it is')
  const c = (result(said) as { chroms: never[] }).chroms[0]
  assert.ok(!/paternal|maternal/.test(aneuploidyCells(false, c, said)[1]), aneuploidyCells(false, c, said)[1])
}

// ---------------------------------------------------------------- P3: the table is the results file
{
  const text = readFileSync(new URL('page-says-2026-11-17.txt', root), 'utf8')
  const lines = [...text.matchAll(/^ {2}MEASURED (\S+) (\S+) (\d+) (\d+)$/gm)]
  assert.ok(lines.length >= 15, 'the results file carries the measured table')
  for (const [, kind, setup, right, scored] of lines) {
    const got = (MEASURED as Record<string, Record<string, readonly [number, number]>>)[kind]?.[setup]
    assert.deepEqual(got, [Number(right), Number(scored)], `${kind} ${setup}`)
  }
  for (const k of Object.keys(WORD) as (keyof typeof WORD)[]) {
    assert.ok(['found two ways', 'consistent', 'one reading', 'also seen', 'position only'].includes(WORD[k]))
  }
  assert.ok(COUNTED.has('found two ways') && COUNTED.has('consistent') && !COUNTED.has('one reading'))
  assert.equal(kindOf({ ...cellA[1], second: { verdict: 'refused', parent: null } }, 'two'), 'run-only')
  console.log(`  P2 to P4: one change per chromosome and parent, one coordinate set, one pair; ${lines.length} measured counts match the results file`)
}

// ---------------------------------------------------------------- one sample, one count (D4, D7)
// A change is a gain or a loss. The card and the overview split counted rows by one function, so
// the card's changes and findings are the overview's for the same sample.
{
  const { cardCounts, countText, reportOf, rowDirection, sexLine } = await import('./pageSays.ts')
  const { overviewSampleOf, overviewTable } = await import('./overview.ts')
  const row = (chrom: string, kind: Defect['kind'], startBp: number, endBp: number, step = 'intensity'): Defect => ({
    chrom, startBp, endBp, kind, locus: `chr${chrom}:${startBp}-${endBp}`, origin: 'unclear', why: 'x', step,
  })
  const defects = [row('15', 'copy-gain', 22_383_052, 94_375_026), row('17', 'copy-loss', 6_157, 52_598_275),
    row('15', 'segmental-upd', 22_444_773, 102_397_317, 'finding')]
  const l = changeList(defects, 'none')
  // With no parent the loss and the finding are counted, and the gain, read from intensity alone, is
  // listed as seen once, as the same reading is with a parent (G1, decided 6 December 2026).
  assert.deepEqual(l.counted.map(rowDirection), ['none', 'loss'])
  assert.deepEqual(l.once.map(rowDirection), ['gain'])
  assert.equal(l.once[0].word, 'one reading')
  assert.deepEqual(cardCounts(l), { changes: 1, findings: 1 })
  assert.equal(countText(l), ' · 1 change · 1 finding')
  assert.equal(changesText(l), '1 change found on chromosomes 1 to 22, 1 finding; 1 more stretch seen once, not confirmed.')
  // The same gain with a parent loaded reads the same way, and a sex-chromosome row stays counted.
  assert.equal(changeList([defects[0]], 'measured').once.length, 1)
  assert.equal(changeList([{ ...defects[0], chrom: 'X', step: 'sex' }], 'none').counted.length, 1)
  const ov = (list: typeof l, refusals: { claim: string; gate: string }[] = []) =>
    new Map(overviewTable([overviewSampleOf(list, { refusals })], new Map()))
  const t = ov(l)
  assert.equal(t.get('changes with a gain or a loss'), 1)
  assert.equal(t.get('findings (copy-neutral, uneven shares, complex genome)'), 1)
  // A disturbed genome is one finding on both.
  const d = { ...l, disturbed: { on: 15, of: 22 } }
  assert.deepEqual(cardCounts(d), { changes: 1, findings: 2 })
  assert.equal(ov(d).get('findings (copy-neutral, uneven shares, complex genome)'), 2)
  assert.equal(countText(changeList([defects[2]], 'none')), ' · 1 finding')
  assert.equal(changesText(changeList([defects[2]], 'none')), 'No gain or loss found on chromosomes 1 to 22, 1 finding.')

  // A sample not reportable prints no change: every row is listed apart as not reported.
  const refusals = [{ claim: 'sample', gate: 'integrity.uninterpretable' }]
  assert.equal(reportOf({ refusals }), 'not reportable')
  const nr = changeList(defects, 'none', reportOf({ refusals }) !== 'not reportable')
  assert.deepEqual([nr.counted.length, nr.once.length, nr.seen.length], [0, 0, 0])
  assert.equal(nr.notReported?.rows.length, 3)
  assert.ok(nr.notReported!.rows.every((g) => g.word === 'not reported'))
  assert.deepEqual(cardCounts(nr), { changes: 0, findings: 0 })
  assert.equal(countText(nr), '')
  assert.equal(changesText(nr), 'Not reportable, so no change is reported.')
  const tn = ov(nr, refusals)
  assert.equal(tn.get('changes with a gain or a loss'), 0)
  assert.equal(tn.get('findings (copy-neutral, uneven shares, complex genome)'), 0)
  assert.equal(tn.get('not reportable (integrity uninterpretable)'), 1)
  assert.equal(figureTitle(headlineOf({ noParent: true, failed: false, zygosity: 'diploid', cls: '', loaded: [] }, changesText(nr)),
    nr, { noParent: true, failed: false, zygosity: 'diploid', cls: '', loaded: [] }),
  'Copy number along every chromosome. This sample is not reportable, so nothing marked is reported.')
  // Under the not-reported heading the disturbed-genome sentence names no change.
  assert.ok(!/change/.test(disturbedText({ disturbed: { on: 15, of: 22 } }, false)))
  assert.ok(/carry a change/.test(disturbedText({ disturbed: { on: 15, of: 22 } })))
  // A reportable sample has no not-reported list.
  assert.equal(changeList(defects, 'none', true).notReported, undefined)

  // The sex-chromosome line, as the page and the PDF print it.
  assert.equal(sexLine({ constitution: '47,XXY or a mix of cells', why: 'a Y with two different X' }),
    '47,XXY or a mix of cells: a Y with two different X.')
  assert.equal(sexLine({ constitution: 'unresolved', why: 'chrY was not read' }), 'Not read: chrY was not read.')
  console.log('  D4, D7: the card counts gains and losses as changes and the rest as findings, as the overview does; a sample not reportable counts none')
}

// ---------------------------------------------------------------- one sample, one statement, part two
{
  const { cardCounts, figureNote, pieceText, rowSays, SEEN, seenMarkText, NOT_REPORTED_SAYS } = await import('./pageSays.ts')
  const row = (chrom: string, kind: Defect['kind'], startBp: number, endBp: number, step = 'intensity'): Defect => ({
    chrom, startBp, endBp, kind, locus: `chr${chrom}:${startBp}-${endBp}`, origin: 'unclear', why: 'Copy lost here.', step,
    lrr: -0.4, rate: 0.2, nullRate: 0.02,
  })
  const upd = row('15', 'segmental-upd', 22_444_773, 102_397_317, 'finding')
  const loss = row('17', 'copy-loss', 6_157, 52_598_275)
  const gain = row('12', 'copy-gain', 190_980, 122_685_163)

  // A finding is named by its class, with no word for a copy lost and no claim it was read from copy number.
  const f = changeList([upd], 'none').counted[0]
  assert.equal(whoseText(f), 'segment from one parent only')
  assert.ok(!/missing|lost|copy number/.test(`${whoseText(f)} ${rowSays(f, 'none')} ${callTitle(f)}`), rowSays(f, 'none'))
  assert.equal(rowSays(changeList([loss], 'none').counted[0], 'none'), 'Read from copy number, with no parent loaded.')

  // A row not reported states only what was seen, on the card, the figure, the PDF and the download.
  const nr = changeList([loss, gain, upd], 'none', false).notReported!.rows
  assert.deepEqual(nr.map(whoseText), [SEEN.gain, SEEN.none, SEEN.loss])
  for (const g of nr) {
    const said = [whoseText(g), rowSays(g, 'none'), callTitle(g), ...g.pieces.map((p) => pieceText(p, g)), ...pdfCells(g, 'none')].join(' ')
    assert.ok(!/\b(lost|missing|extra|gained|gone|deleted|duplicated)\b/.test(said), said)
    assert.ok(pdfCells(g, 'none')[3].includes(NOT_REPORTED_SAYS))
  }
  assert.deepEqual(seenMarkText({ chrom: '17', startBp: 6_157, endBp: 52_598_275, whole: false, gain: false, dir: 'loss' }),
    { word: SEEN.loss, sentence: `Chromosome 17, 0.0 to 52.6 Mb: ${SEEN.loss}. ${NOT_REPORTED_SAYS}` })

  // The figure's note takes the card's counts, names what is drawn beyond the list, and on a sample
  // not reportable says none is reported.
  const l = changeList([loss, { ...loss, startBp: 60_000_000, endBp: 70_000_000 }, upd], 'none')
  assert.deepEqual(cardCounts(l), { changes: 1, findings: 1 })
  const note = figureNote(l, { listed: 3, withheld: 1 })!
  assert.equal(note, '4 readings are drawn and numbered below: 2 rows of the list, 1 more piece of those rows, since a row '
    + 'joins the pieces of one stretch, and 1 found and withheld, not in the list. The card counts 1 change and 1 finding, '
    + 'drawn as 3 readings; the other 1 is drawn as an outline and says on its own line why it is not counted.')
  const nn = figureNote(changeList([loss, upd], 'none', false), { listed: 2, withheld: 2 })!
  assert.ok(nn.endsWith('This sample is not reportable, so none of them is reported.') && !/counts/.test(nn), nn)
  assert.equal(figureNote(changeList([loss], 'none'), { listed: 1, withheld: 0 }), undefined)
  const callPlot = readFileSync(new URL('./CallPlot.tsx', import.meta.url), 'utf8')
  assert.ok(!/filter\(isCounted\)\.length/.test(callPlot) && /note\?: string/.test(callPlot),
    'the figure takes its note from pageSays.figureNote, never its own count')

  // The no-change sentence names what the list reads.
  assert.ok(figureTitle(headlineOf({ noParent: true, failed: false, zygosity: 'diploid', cls: '', loaded: [] }, ''),
    changeList([], 'none'), { noParent: true, failed: false, zygosity: 'diploid', cls: '', loaded: [] })
    .endsWith('No gain or loss was found on chromosomes 1 to 22.'))
  assert.equal(changesText(changeList([], 'none')), 'No gain or loss found on chromosomes 1 to 22.')
  console.log('  a finding reads as one, a row not reported states only what was seen, the figure counts as the card does')
}

// ---------------------------------------------------------------- one sample, one statement, part three
{
  const { pdfCells: cells, pieceText, seenLocus, summaryParts } = await import('./pageSays.ts')
  const row = (chrom: string, kind: Defect['kind'], startBp: number, endBp: number, step = 'intensity', over: Partial<Defect> = {}): Defect => ({
    chrom, startBp, endBp, kind, locus: `chr${chrom}:${startBp}-${endBp}`, origin: 'unclear', why: 'x', step, lrr: -0.4, ...over,
  })
  // The count sentence always names what it counts.
  const l = changeList([row('17', 'copy-loss', 1, 5e7), row('15', 'segmental-upd', 2e7, 9e7, 'finding'),
    row('3', 'cnn-loh', 1, 1e8, 'finding')], 'none')
  assert.equal(changesText(l), '1 change found on chromosomes 1 to 22, 2 findings.')
  // The report's summary names findings apart from changes, by the card's split.
  assert.deepEqual(summaryParts(l), {
    changes: 'chr17 50.0Mb copy lost, parent not named',
    findings: 'chr3 100.0Mb both copies from one parent, copy number normal, chr15 70.0Mb segment from one parent only',
  })
  // An arm piece on a row not reported names its arm, never a call, on every surface.
  const arm = row('16', 'copy-loss', 85_629, 36_600_000, 'intensity',
    { arm: 'p', interval: 'not placed: an arm-level call on 16p, its centromere-side edge and its extent inside the arm unmeasured' })
  const g = changeList([arm], 'none', false).notReported!.rows[0]
  const said = [pieceText(arm, g), ...cells(g, 'none'), seenLocus(arm)].join(' ')
  assert.ok(!/\bcall/.test(said), said)
  assert.ok(said.includes('the 16p arm: its edge and its extent inside the arm are not placed'), said)
  console.log('  the count sentence names chromosomes 1 to 22, findings are summarised apart, an arm seen is no call')
}

// ---------------------------------------------------------------- one guard for every state word
// On a sample not reportable a chromosome, a stretch, an extra copy or a bar prints only how it sat
// against the rest of the array; the numbers stay. Every surface takes its word from stateWord.
{
  const P = await import('./pageSays.ts')
  const lost = { chrom: '1', verdict: 'absent', aneuploidy: 'loss' as const, callFraction: 0.91, lrrShift: -0.67,
    note: "LOST: this chromosome calls at 91% of the genome's median rate" }
  assert.deepEqual(P.chromCells(true, lost), { verdict: 'read unlike the rest of this array',
    note: 'lower than the rest of this array: calls at 0.91x of the genome median, intensity -0.67 log2' })
  assert.equal(P.chromCells(false, lost).note, lost.note, 'a reportable sample keeps its note')
  assert.deepEqual(P.aneuploidyCells(true, lost), ['lower than the rest of this array', 'not named: the sample is not reportable'])
  assert.equal(P.aneuploidyCells(false, lost)[0], 'LOSS')
  assert.equal(P.segmentKindText(true, { kind: 'copy-loss' }), 'lower than the rest of this array')
  assert.equal(P.segmentKindText(false, { kind: 'copy-loss' }), 'copy lost')
  assert.deepEqual(P.gainCells(true, { kind: 'whole chromosome', origin: 'paternal', why: 'an extra copy' }),
    { kind: 'higher than the rest of this array', origin: 'not named', why: P.NOT_REPORTED_SAYS })
  assert.equal(P.levelWord(true, 'none', 0.2, 0.68, 1.65), 'lower than the rest of this array')
  assert.equal(P.levelWord(true, 'one copy', 1, 0.68, 1.65), 'at the level of the rest of this array')
  assert.equal(P.seenHeading(true, 'Aneuploidy'), 'Aneuploidy: readings seen on this array, not reported')
  const words = /\b(LOST|LOSS|GAIN|GAINED|lost|extra|missing|absent|trisomy|monosomy|none|one copy)\b/
  for (const t of [...Object.values(P.chromCells(true, lost)), ...P.aneuploidyCells(true, lost),
    P.levelWord(true, 'none', 0.2, 0.68, 1.65), P.segmentKindText(true, { kind: 'parental-absence', absentParent: 'paternal' })]) {
    assert.ok(!words.test(t), t)
  }
  // No surface keeps its own copy of the rule: each prints a state word only through the guard.
  const src = (f: string) => readFileSync(new URL(f, import.meta.url), 'utf8')
  const pdf = src('./syngamyPdf.ts'); const page = src('./Syngamy.tsx'); const plot = src('./CallPlot.tsx')
  assert.ok(!/c\.aneuploidy\?\.toUpperCase\(\)/.test(pdf) && !/c\.note \?\? ''/.test(pdf) && !/'DNA absent'/.test(pdf), 'PDF state words come from pageSays')
  assert.ok(!/kindLabel/.test(page) && !/\{c\.note\}/.test(page) && !/\{g\.origin\}/.test(page) && !/\{g\.why\}/.test(page), 'page state words come from pageSays')
  assert.ok(/levelWord\(seen, copyWord/.test(plot), 'the figure bar level comes from pageSays')
  console.log('  one guard: a sample not reportable prints only what was seen, in every table, note and bar')
}

// ---------------------------------------------------------------- the sex chromosomes in the change list
{
  const { cardSays, cardCounts, drawnOf, figureNote, SEX_COUNTED_NOT_DRAWN } = await import('./pageSays.ts')
  const loss: Defect = { chrom: '17', startBp: 0, endBp: 5e7, kind: 'copy-loss', locus: 'chr17:0-50000000',
    origin: 'unclear', why: 'x', step: 'intensity' }
  const result = (constitution: string, yBearing: boolean | null, xNone: boolean, diploid: boolean) => ({
    noParent: true, role: 'paternal', zygosity: 'diploid', originClass: 'unclear', refusals: [],
    chroms: [], segments: [], gains: [], losses: [], findings: [], oneParent: [], dosageCalls: [],
    stage: { stage: 'single-cell' }, genomeRate: NaN, explainable: NaN,
    sexChromosome: { xCopies: null, yBearing, constitution, aneuploid: false, why: 'chrX calls at 38%', ...(xNone ? { xNone: true } : {}) },
    sexMaterial: { diploid, haploid: false, staged: true, why: '' },
  }) as never
  // No X template on two genomes: an X loss, counted, on every surface the card feeds.
  const s = cardSays(result('unresolved', true, true, true), undefined, 'unclear', false)
  const [x] = s.list.counted
  assert.equal(x.chrom, 'X')
  assert.equal(rowLine(x), 'chrX, whole chromosome · no X · position only')
  assert.deepEqual(cardCounts(s.list), { changes: 1, findings: 0 })
  // The list now covers the sex chromosomes too, and the sentence names both, so two cells of one run
  // read in the same words whether or not a sex row entered the list.
  assert.equal(changesText(s.list), '1 change found on chromosomes 1 to 22 and the sex chromosomes.')
  // The figure has no X track: it draws none of it, counts none of it and says so.
  assert.deepEqual(drawnOf({ refusals: [] }, s.defects), { listed: 0, withheld: 0 })
  assert.equal(figureNote(s.list, { listed: 0, withheld: 0 }), SEX_COUNTED_NOT_DRAWN)
  // Said once per caption: the note carries it, the title does not.
  assert.ok(s.title.endsWith('No gain or loss was found on chromosomes 1 to 22.') && !s.title.includes(SEX_COUNTED_NOT_DRAWN), s.title)
  const caption = `${s.title} ${figureNote(s.list, { listed: 0, withheld: 0 })}`
  assert.equal(caption.split(SEX_COUNTED_NOT_DRAWN).length - 1, 1, 'the sentence appears once in title and note')
  const both = { ...s.list, counted: [...changeList([loss], 'none').counted, x] }
  // The caption counts what is drawn and names the undrawn sex row, so its numbers add up.
  const note = figureNote(both, { listed: 1, withheld: 0 })!
  assert.ok(note.includes('The card counts 2 changes and 0 findings; drawn are 1 change and 0 findings, as 1 reading'), note)
  assert.ok(note.endsWith(SEX_COUNTED_NOT_DRAWN), note)
  // The same reading where two copies are not shown is a finding, not a change.
  const f = cardSays(result('unresolved', true, true, false), undefined, 'unclear', false)
  assert.deepEqual(cardCounts(f.list), { changes: 0, findings: 1 })
  assert.equal(changesText(f.list), 'No gain or loss found on chromosomes 1 to 22 and the sex chromosomes, 1 finding.')
  assert.ok(whoseText(f.list.counted[0]).startsWith('no X; one genome with a Y'))
  // A normal reading makes no row and the list covers the sex chromosomes; no reading keeps the scope.
  assert.equal(changesText(cardSays(result('XY', true, false, true), undefined, 'unclear', false).list), 'No gain or loss found on chromosomes 1 to 22 and the sex chromosomes.')
  assert.equal(changesText(cardSays(result('unresolved', null, false, true), undefined, 'unclear', false).list),
    'No gain or loss found on chromosomes 1 to 22.')
  // With a parent the row is its own kind and is counted.
  assert.equal(kindOf({ ...x.pieces[0] }, 'measured'), 'sex')
  assert.ok(COUNTED.has(WORD.sex))
  // A sample not reportable lists it as not reported, like any other row.
  const nr = changeList(s.defects, 'none', false)
  assert.equal(nr.notReported!.rows[0].word, 'not reported')
  assert.equal(whoseText(nr.notReported!.rows[0]), 'lower than the rest of this array')
  assert.ok(!figureNote(nr, { listed: 0, withheld: 0 })!.includes('counted on the card'), 'a row not reported is not counted')
  // No origin word on it, and the report's timing cell reads not read.
  const { timeGroup, readingOf } = await import('./timing.ts')
  const { timingRows } = await import('./syngamyPdf.ts')
  const { verdictText } = await import('./pageSays.ts')
  const xr = s.defects.filter((d) => d.chrom === 'X')
  const [seenRows] = timeGroup([readingOf(xr, {}, false), readingOf(xr, {})])
  assert.equal(seenRows[0].mechanism, 'none')
  assert.deepEqual(timingRows(seenRows).map((u) => verdictText(true, u.mechanism)), ['not read: the sample is not reportable'])
  console.log('  a sex-chromosome row is a loss, a gain or a finding, counted on the card, not drawn on the figure')
}

// ---------------------------------------------------------------- a chromosome range runs in chromosome order
{
  const { listChroms } = await import('./pageSays.ts')
  const at = ['chr3:1', 'chr10:2', 'chr2:3', 'chr22:1', 'chrX:1', 'chr1:5', 'chr7:1', 'chr12:1']
  assert.equal(listChroms(at), '8 chromosomes, chr1 to chrX', 'first to last in chromosome order, X after 22')
  assert.equal(listChroms(['chr9:1', 'chr2:1']), 'chr2, chr9')
}

// A SAMPLE UNDER THE PART-GAIN LINE SAYS SO, whether or not a gain was proposed on it: on the card's
// line, so the headline never reads "No gain or loss found" without it, and in the download.
{
  const l = { ...changeList([], 'none'), partGainsUnread: 0.5836 }
  const said = partGainsUnreadSays(0.5836)
  assert.equal(said, 'Gains of part of a chromosome are not read on this sample: its call rate on chromosomes 1 to 22 '
    + 'is 58.4%, under the 70.0% at or over which they have been checked against known answers.')
  assert.ok(changesText(l).startsWith('No gain or loss found') && changesText(l).endsWith(said), changesText(l))
  assert.ok(!changesText(changeList([], 'none')).includes('Gains of part'), 'a sample at 70% and over says nothing')
  const t = syngamyTable([tableSampleOf('s', { originClass: 'x', noParent: true } as never,
    { head: { word: 'W' }, setup: 'none', list: l, defects: [] } as never)]).trim().split('\n')
  assert.equal(t.length, 2, 'a sample with no change and a note still has its row')
  assert.ok(t[1].includes(said), t[1])
}
// A SAMPLE WHOSE CHANGES WERE READ AGAINST AN UNDISTURBED REMAINDER IS REPORTABLE: only a disturbed
// call that withholds something (a cause other than none) makes it limited.
assert.equal(reportOf({ refusals: [{ claim: 'sample', gate: 'integrity.disturbed', cause: 'none' }] }), 'reportable')
assert.equal(reportOf({ refusals: [{ claim: 'sample', gate: 'integrity.disturbed', cause: 'no-intensity-reference' }] }), 'limited')
// A CHROMOSOME WITH NO DNA SIGNAL is said so by its headline, its chromosome-table note and the
// download, never as a copy lost.
{
  const c = { chrom: '5', verdict: 'not_measured', note: 'LOST: this chromosome calls at 55%.', aneuploidy: 'loss' as const,
    noSignal: true, callFraction: 0.55, lrrShift: -1.44 }
  assert.ok(chromCells(false, c).note.startsWith(`NO DNA SIGNAL: ${NO_SIGNAL_SAYS}.`), chromCells(false, c).note)
  const [d] = defectsForResult({ role: 'paternal', noParent: true, chroms: [c], segments: [], gains: [], losses: [],
    oneParent: [], dosageCalls: [], findings: [], refusals: [] } as never)
  assert.equal(defectHeadline(d), 'chr5 no DNA signal')
  assert.ok(d.why.startsWith('No DNA signal from this chromosome'), d.why)
  const row = syngamyTable([tableSampleOf('s', { originClass: 'x', noParent: true } as never,
    { head: { word: 'W' }, setup: 'none', list: changeList([d], 'none'), defects: [d] } as never)]).trim().split('\n')[1]
  assert.ok(row.includes('\tno-dna-signal\t') && !row.includes('copy-loss'), row)
}
// A piece read on a chromosome with no DNA signal, its whole call withdrawn, says so first.
{
  const c = { chrom: '3', verdict: 'absent', note: 'LOST: x', noSignal: true, callFraction: 0.5, lrrShift: -1.2 }
  const ds = defectsForResult({ role: 'paternal', chroms: [c], gains: [], losses: [], oneParent: [], dosageCalls: [], findings: [], refusals: [],
    segments: [{ kind: 'parental-absence', chrom: '3', markers: 9000, absent: 900, rate: 0.1, startBp: 1e5, endBp: 197.8e6, spanBp: 197.7e6,
      score: 400, nullRate: 0.05, refined: { startBp: 1e5, startLoBp: 9e4, startHiBp: 1.1e5, endBp: 197.8e6, endLoBp: 197.7e6, endHiBp: 197.8e6, spanBp: 197.7e6 } }] } as never)
  const g = changeList(ds, 'measured')
  const row = [...g.counted, ...g.once, ...g.seen][0]
  assert.ok(whoseText(row).startsWith(`${NO_SIGNAL_SAYS}; read here as `), whoseText(row))
  assert.ok(chromCells(false, c, ds).note.startsWith('NO DNA SIGNAL: '), chromCells(false, c, ds).note)
}
// ---------------------------------------------------------------- two printed statements, one true
// Sentences the pass-2 liar hunt found contradicting another surface. Each false one was corrected
// where it is made; these fail on the old wording.
{
  // A chromosome read absent over its whole length says where the change list places the loss.
  const c12 = { chrom: '12', verdict: 'absent', callFraction: 1, lrrShift: 0 }
  const rows = [{ chrom: '12', kind: 'parental-absence', startBp: 192_843, endBp: 34_428_857, word: 'consistent' as const }]
  const cells = chromCells(false, c12, rows)
  assert.equal(cells.verdict, 'absent', 'the measured verdict stays')
  assert.ok(cells.note.startsWith('the rate over the whole chromosome; read in pieces') && cells.note.includes('0.2 to 34.4 Mb'), cells.note)
  assert.ok(!PARTLY_LOST_SAYS.includes('neither present nor absent'), 'a part lost can read absent as a whole')
  // A whole gain withdrawn later keeps its note; on a sample not reportable it reads higher, not level.
  const c6 = { chrom: '6', verdict: 'present', note: 'GAINED: x', callFraction: 0.53, lrrShift: 1.86 }
  assert.ok(chromCells(true, c6).note.startsWith('higher than the rest of this array'), chromCells(true, c6).note)
  // With both parents loaded the dosage table names them, never "loaded" or "other".
  assert.equal(dosageVerdictText('loaded-parent', true), "father's copy")
  assert.equal(dosageVerdictText('other-parent', true), "mother's copy")
  assert.equal(dosageVerdictText('loaded-parent', false), 'loaded parent')
  const named = originPosterior({ shift: 0.05, shiftSd: 0.01, material: 'bulk', markers: 1000 },
    { names: { loaded: 'the father', other: 'the mother' } }).why
  assert.ok(/for the (father|mother),/.test(named) && !named.includes('loaded parent') && !named.includes('un-genotyped'), named)
  // Where no array of the kind could answer with both parents genotyped, it does not say one was.
  let two = 0
  for (const m of ['bulk', 'esc-single', 'trophectoderm', 'blastomere'] as Material[]) {
    for (const wholeChromosome of [true, false]) {
      const why = callDosageOrigin([] as never, [] as never, m, { parents: 2, wholeChromosome }).why
      if (!why.includes('no array of this kind at this width')) continue
      two += 1
      assert.ok(why.includes('both parents genotyped') && !why.includes('Genotyping the second parent'), why)
    }
  }
  assert.ok(two > 0, 'some material and width has no floor with both parents')
  const self = callDosageOrigin([] as never, [] as never, 'bulk', { wholeChromosome: true, noSelfReference: true }).why
  assert.ok(self.includes('Allele dosage names no parent on any interval'), self)
  // The sibling model says how the calls fit, not that the region is a dropout cluster.
  const sib = callSiblingOrigin(Array(400).fill('AB'), 3, 0.1)
  assert.equal(sib.hypothesis, 'no-deletion')
  assert.ok(!sib.why.includes('dropout cluster'), sib.why)
  // The stage word is attributed, not stated as the genome count.
  assert.equal(sexMaterial({ stage: { stage: 'haploid', ploidy: 'haploid' } as never, hetRate: 0.01, parentLoaded: true } as never).why, 'the stage reads this cell as haploid, one genome')

  // The old false sentences, read over every printed string of the page and report sources, joined
  // per file so a sentence split over several literals is read whole.
  const dir = new URL('./', import.meta.url)
  const text = readdirSync(dir).filter((f) => /\.tsx?$/.test(f) && !f.includes('.check.'))
    .map((f) => literals(readFileSync(new URL(f, dir), 'utf8')).map((l) => l.text).join('')).join('\n')
  for (const old of [
    'markers where it is homozygous carry the opposite',
    'reads as neither present nor absent',
    'Read this as a mixed sample rather than a partial loss',
    'no window of the minimum size could clear',
    'smallest callable region is 2,400',
    'whose DNA is absent or present in extra copies',
    'No contribution from this parent anywhere',
    'is reported as gained on its intensity alone',
    'No parent is named on any interval',
    'which is chance. No parent is named here',
    'read as the same embryo',
    'reads as the same embryo',
    'most autosomes are not in one copy state',
    'No lost parent is reported on it',
    'staged haploid: one genome',
    'so one sex chromosome is its normal complement',
  ]) assert.ok(!text.includes(old), `still printed: ${old}`)
  for (const now of ['divided score reached', "That test asks whether an extra copy is the parent's other homologue",
    'This table is the dosage channel alone']) assert.ok(text.includes(now), `not printed: ${now}`)
  // The figure reads the imbalance step and a contested piece as the list does.
  const plot = readFileSync(new URL('CallPlot.tsx', dir), 'utf8')
  assert.ok(plot.includes("d.step === 'imbalance' ? 'whole-chromosome'"), 'an imbalance row is not drawn as a copy gone')
  assert.ok(plot.includes(`sg.contested ? "a parent's copy missing, parent not named"`), 'a contested piece is not drawn as both copies gone')
}
console.log('pageSays.check: part-gain line, reportable, no-signal ok')
