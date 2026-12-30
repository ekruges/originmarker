// Self-check for a file cut short. Run: node src/fileScope.check.ts
// A file that stopped in chr11 printed "No gain or loss found on chromosomes 1 to 22" and "Both
// parents' copies are present on every chromosome", and its half last line was read as a marker.
import assert from 'node:assert/strict'
import { buildVerdict, headerMap, parseRow } from './ingest.ts'
import { addCall, assemblyNotice, parentNotice, readerNotice, UNCHECKED, emptyPrint, fileReadOf, incompleteNotice, printKey, sameFiles, sayFileScope, IN_FILE_SHARE, notInFile, scopeOf, type FileGaps } from './fileScope.ts'
import { changeList, changesText, dropParentGaps, figureTitle } from './pageSays.ts'
import { runAlerts } from './defects.ts'
import { AXIOM, cytoSnp12 } from './platform.ts'

// A line cut before its genotype column is not a marker; a whole line, and one whose genotype is
// written empty, are.
const m = headerMap('probeset_id,copy_number,chr,position,probe_classification,baf,genotype,normalized_intensity')!
assert.equal(parseRow('AX-16477530,2.0,11,0.8', m), null, 'a half line is not a marker')
assert.ok(parseRow('AX-1,2.0,11,1000,Other,0.5,1,0.1', m), 'a whole line is')
assert.equal(parseRow('AX-1,2.0,11,1000,Other,0.5,,0.1', m)?.genotype, 'NC', 'an empty genotype is a no-call')

// Which chromosomes a file holds, against a made-up chip of 100 markers a chromosome.
const chip = Object.fromEntries([...Array.from({ length: 22 }, (_, i) => String(i + 1)), 'X', 'Y'].map((c) => [c, 100]))
const held = (n: number, part: number) => new Map(Object.keys(chip).map((c, i) => [c, { markers: i < n ? 100 : i === n ? part : 0 }]))
const cut = held(10, 8) // stops early in chromosome 11
assert.deepEqual(notInFile(cut, chip), ['11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', 'X', 'Y'])
assert.deepEqual(notInFile(held(10, 100 * IN_FILE_SHARE), chip).slice(0, 1), ['12'], 'half the chip\'s markers is held')
assert.deepEqual(notInFile(held(24, 0), chip), [], 'a whole file holds every chromosome')
assert.deepEqual(notInFile(cut, null), [], 'a chip with no counts names none')

// A rebuilt parent is thin on every chromosome and holds all of them: marker counts of one built
// from eight haploid products, chromosomes 1 to 22 in order.
const thin = [15_958, 32_534, 27_363, 25_943, 25_194, 29_365, 21_905, 21_009, 17_279, 20_936, 13_077,
  19_864, 13_120, 14_139, 9_369, 13_308, 14_217, 12_410, 12_726, 9_671, 6_291, 5_556]
const rebuilt = new Map(thin.map((markers, i) => [String(i + 1), { markers }]))
assert.equal(notInFile(rebuilt, AXIOM.CHROM_MARKERS).filter((c) => +c).length, 11, 'under half the chip on 11 of 22')
assert.deepEqual(notInFile(rebuilt, AXIOM.CHROM_MARKERS, true), ['X', 'Y'], 'against its own share it holds all 22')
const stopped = new Map([...rebuilt].slice(0, 10))
assert.deepEqual(notInFile(stopped, AXIOM.CHROM_MARKERS, true).slice(0, 2), ['11', '12'], 'a rebuilt file cut short is still named')
assert.deepEqual(notInFile(cut, chip, true), notInFile(cut, chip), 'the made-up cut file reads the same either way')
assert.equal(Object.values(AXIOM.CHROM_MARKERS!).reduce((a, b) => a + b, 0), 825_656, 'the Axiom counts are the whole chip')

assert.equal(scopeOf(notInFile(cut, chip)), 'chromosomes 1 to 10')
assert.equal(scopeOf(['5', 'X']), 'chromosomes 1 to 4 and 6 to 22')
assert.equal(scopeOf(['X', 'Y']), undefined, 'all 22 held: the sentence is unchanged')

// The count sentence names only what the file holds.
const l = { ...changeList([], 'none'), scope: scopeOf(notInFile(cut, chip)) }
assert.equal(changesText(l), 'No gain or loss found on chromosomes 1 to 10.')
assert.equal(changesText(changeList([], 'none')), 'No gain or loss found on chromosomes 1 to 22.', 'a whole file reads as before')

// The file says it is incomplete and names what is missing, and the lines it could not read.
const n = incompleteNotice(notInFile(cut, chip), 1)!
assert.equal(n.headline, 'THIS FILE IS INCOMPLETE.')
assert.equal(n.body, 'It holds no markers, or fewer than half of those the chip carries, on chromosomes 11 to 22, X and Y, '
  + 'so nothing here is said about them. 1 line could not be read as a marker and was left out.')
assert.equal(incompleteNotice([], 2)!.body, '2 lines could not be read as a marker and were left out.')
assert.equal(incompleteNotice([], 0), null)

// A whole file adds nothing to its result; a cut one carries both, and the card's alerts lead with it.
assert.deepEqual(fileReadOf(held(24, 0), 0, undefined, chip), {})
const read = fileReadOf(cut, 1, undefined, chip)
assert.equal(read.fileScope, 'chromosomes 1 to 10')
assert.deepEqual(runAlerts(read).map((a) => a.headline), ['THIS FILE IS INCOMPLETE.'])

// An assembly the reader cannot determine is said on the card, among its alerts, in one sentence.
const neither = buildVerdict({ GRCh37: 40, GRCh38: 20, tested: 5000 })
assert.equal(neither.build, null)
assert.deepEqual(assemblyNotice(neither), { key: 'assembly', headline: 'Assembly undetermined.',
  body: 'The positions in this file fit neither GRCh37 nor GRCh38, so they are read as the file gives them and placed against GRCh37.' })
assert.equal(assemblyNotice(buildVerdict({ GRCh37: 0, GRCh38: 70, tested: 5000 })), null, 'a determined assembly says nothing')
assert.deepEqual(runAlerts(fileReadOf(held(24, 0), 0, neither, chip)).map((a) => a.headline), ['Assembly undetermined.'])
assert.deepEqual(fileReadOf(held(24, 0), 0, buildVerdict({ GRCh37: 0, GRCh38: 70, tested: 5000 }), chip), {}, 'a clean file adds nothing')

// One file twice is one array, found by its calls, never by its name or size.
const key = (rows: [string, string][]) => { const p = emptyPrint(); for (const [id, gt] of rows) addCall(p, id, gt); return printKey(p) }
const cell = key([['AX-1', 'AA'], ['AX-2', 'AB'], ['AX-3', 'BB']])
assert.equal(key([['AX-3', 'BB'], ['AX-1', 'AA'], ['AX-2', 'AB']]), cell, 'the same calls in another order are the same file')
assert.notEqual(key([['AX-1', 'AA'], ['AX-2', 'AB'], ['AX-3', 'AB']]), cell, 'one call different is another file')
assert.notEqual(key([['AX-1', 'AA'], ['AX-2', 'AB']]), cell, 'a marker fewer is another file')
const father = key([['AX-1', 'AB'], ['AX-2', 'AA'], ['AX-3', 'BB']])
// 10a and 10b: the same file twice as samples, under one name or two.
for (const second of ['cell.probes.gz', 'cell-copy.probes.gz']) {
  const same = sameFiles([{ id: 'a', name: 'cell.probes.gz', role: 'sample', calls: cell },
    { id: 'b', name: second, role: 'sample', calls: cell }, { id: 'c', name: 'dad.probes.gz', role: 'donor', calls: father }])
  assert.deepEqual([...same.keys()], ['b'], 'the later one is the copy, the parent is untouched')
  assert.equal(same.get('b'), 'Not scored: this file is a copy of cell.probes.gz, loaded before it: its genotype calls are identical, so it is one array and is scored once.')
}
// 10c: the sample given as its own father is refused in that role, whichever was loaded first.
for (const order of [[0, 1], [1, 0]]) {
  const files = [{ id: 'a', name: 'cell.probes.gz', role: 'sample', calls: cell }, { id: 'b', name: 'cell.probes.gz', role: 'donor', calls: cell }]
  const same = sameFiles(order.map((i) => files[i]))
  assert.deepEqual([...same.keys()], ['b'])
  assert.equal(same.get('b'), 'Refused as the father: its genotype calls are identical to those of the sample cell.probes.gz, and a file cannot be the parent of itself.')
}
assert.equal(sameFiles([{ id: 'a', name: 'x', role: 'sample', calls: cell }, { id: 'b', name: 'y', role: 'sample', calls: father },
  { id: 'c', name: 'z', role: 'sample' }]).size, 0, 'different files, and a file never read, are left alone')

// A parent's file cut short: said once, and on the chromosomes it does not hold the parent's reading
// goes, while a reading that needs no parent stays.
assert.deepEqual(parentNotice('father', notInFile(cut, chip), 0), { key: 'father-file-incomplete', headline: "THE FATHER'S FILE IS INCOMPLETE.",
  body: 'It holds no markers, or fewer than half of those the chip carries, on chromosomes 11 to 22, X and Y, so on these the cell is read as with no parent loaded.' })
assert.equal(parentNotice('mother', [], 2)!.body, '2 lines of it could not be read as a marker and were left out.')
assert.equal(parentNotice('mother', [], 0), null)
{
  const c = (chrom: string, o: object = {}) => ({ chrom, verdict: 'not_measured', ...o }) as never
  const r = { chroms: [c('1', { verdict: 'present' }), c('12', { alleleGain: { verdict: 'unscored' } }), c('13', { aneuploidy: 'loss' }), c('14', { verdict: 'present' })],
    unmeasured: [{ chrom: '12', why: 'x' }, { chrom: '2', why: 'y' }] } as { chroms: { chrom: string }[]; unmeasured: { chrom: string }[]; parentNotIn?: string[] }
  dropParentGaps(r as never, ['12', '13'])
  assert.deepEqual(r.chroms.map((x) => x.chrom), ['1', '13', '14'], 'only a parent-only row on a chromosome the parent lacks goes')
  assert.deepEqual(r.unmeasured.map((x) => x.chrom), ['2'])
  assert.deepEqual(r.parentNotIn, ['12', '13'])
  const whole = { chroms: [c('12')], unmeasured: [] }
  dropParentGaps(whole as never, [])
  assert.deepEqual(whole, { chroms: [c('12')], unmeasured: [] }, 'a whole parent file changes nothing')
}
// The sentence on the parents' copies names only what the parent's file holds.
{
  const l = { ...changeList([], 'none'), parentScope: 'chromosomes 1 to 10' }
  const t = figureTitle({ word: 'FATHER + SECOND PARENT', line: 'x', decided: true } as never, l, { noParent: false } as never)
  assert.equal(t, "The father's copy and a second parent's copy are present on chromosomes 1 to 10. No gain or loss was found on chromosomes 1 to 22.")
}

// A chip with no counts says on every file that completeness is not checked.
assert.deepEqual(fileReadOf(cut, 0, undefined, null), { fileNotices: [UNCHECKED] })
assert.equal(cytoSnp12(new Map()).CHROM_MARKERS, null)

// One function says a file's scope on every surface (rule N1, F1): it does what the page did inline,
// and on a whole file with whole parents it changes nothing.
{
  const whole = new Map(Object.entries(AXIOM.CHROM_MARKERS!).map(([c, k]) => [c, { markers: k }]))
  const short = new Map(whole); short.delete('5')
  const c = (chrom: string, o: object = {}) => ({ chrom, verdict: 'not_measured', ...o })
  const res = (): any => ({ chroms: [c('1', { verdict: 'present' }), c('7'), c('12', { aneuploidy: 'loss' }), c('12')],
    unmeasured: [{ chrom: '7', why: 'x' }, { chrom: '2', why: 'y' }] })
  // The page's steps as they stood before rule N1.
  const inline = (result: any, byChrom: typeof whole, s: FileGaps, gp?: FileGaps, gm?: FileGaps, maternal?: any) => {
    Object.assign(result, fileReadOf(byChrom, s.unread, undefined))
    const rn = readerNotice(s.said)
    if (rn) result.fileNotices = [...result.fileNotices ?? [], rn]
    for (const [g, who, on] of [[gp, 'father', result], [gm, 'mother', maternal]] as const) {
      if (!g) continue
      for (const n of [parentNotice(who, g.notIn, g.unread), readerNotice(g.said, who)]) if (n) result.fileNotices = [...result.fileNotices ?? [], n]
      if (on) dropParentGaps(on, g.notIn)
    }
    const pn = [...gp?.notIn ?? [], ...gm?.notIn ?? []]
    if (pn.length) result.parentScope = scopeOf([...s.notIn, ...pn]) ?? 'chromosomes 1 to 22'
  }
  const none: FileGaps = { notIn: [], unread: 0, said: [] }
  const cases: [typeof whole, FileGaps, FileGaps | undefined, FileGaps | undefined][] = [
    [whole, none, undefined, undefined],
    [short, { notIn: ['5'], unread: 3, said: ['x'] }, { notIn: ['7'], unread: 1, said: ['y'] }, { notIn: ['12'], unread: 0, said: [] }],
    [whole, none, { notIn: ['2', '7'], unread: 0, said: [] }, undefined],
  ]
  for (const [byChrom, s, gp, gm] of cases) {
    const a = res(), am = res(), b = res(), bm = res()
    inline(a, byChrom, s, gp, gm, am)
    sayFileScope(b, { byChrom }, s, [[gp, 'father', b], [gm, 'mother', bm]])
    assert.deepEqual([b, bm], [a, am], 'sayFileScope is the page\'s former steps')
  }
  const a = res(); sayFileScope(a, { byChrom: whole }, none, [[undefined, 'father', a]])
  assert.deepEqual(a, res(), 'a whole file and no parent gaps: the result is unchanged')
  const b = res(); sayFileScope(b, { byChrom: short }, { ...none, notIn: ['5'] }, [])
  assert.equal(b.fileScope, 'chromosomes 1 to 4 and 6 to 22')
  assert.equal(b.fileNotices[0].headline, 'THIS FILE IS INCOMPLETE.')
}

console.log('fileScope.check.ts: one function says the scope on every surface; a half line is no marker; a cut file names what it holds and what is missing; an undetermined assembly is said; one file twice is one array; a cut parent file is said and not read')
