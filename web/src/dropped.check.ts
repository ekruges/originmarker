// The drop box's normaliser. Run: node --experimental-strip-types src/dropped.check.ts
//
// WHAT THIS HOLDS, and why each part is here rather than taken on trust.
//
// THE ROUND TRIP IS THE WHOLE RISK. A fileset and a position-less matrix both reach the page as a
// converted table, so every channel of every row passes through a writer and a reader. A writer that
// omits a column the rows carry destroys a measurement, and one that writes a column the rows do NOT
// carry invents one: the second is worse, because a column of empty cells claims the source measured
// something it never did, and the copy-number code refuses on absences rather than on columns. So the
// test is a digest over every field on both sides, not a spot check of a few rows.
//
// AN ABSENT FIELD AND A NULL FIELD ARE ONE ABSENCE. A plink row spells "no raw intensity" as
// `x: null` and a converted table spells it as no X Raw column at all, which reads back as `x`
// undefined. Both say the source carried no raw intensity, which is the thing downstream reads, so
// the digest below normalises the two spellings to one. It does NOT normalise a null to a number.
//
// THE TWO FIELDS THE ROUND TRIP LOSES are named in part B4 of USABLE-FORMATS-2026-12-10-rule.md and
// excluded here by name, so a third one going missing fails this check instead of passing it.
import assert from 'node:assert/strict'
import {
  POSITIONLESS, PLINK_SETS, UNREADABLE_TOKEN, asSamples, missingText, noMapText, plinkName,
  tableText,
} from './dropped.ts'
import { readFileset, readLines, type TableRow } from './reader.ts'
import { parseMarkerMap, missingColumn, CHIP } from './platform.ts'

const file = (name: string, text: string) => new File([text], name, { type: 'text/plain' })
const bin = (name: string, b: Uint8Array) => new File([b], name)

/** Every field of a row except the two the round trip is allowed to lose, with an absent field and
 *  a null field written the same way. See the header. */
const fields = (r: TableRow) => [
  r.probesetId, r.chrom, r.pos, r.log2R ?? '', r.baf ?? '', r.copyNumber ?? '', r.genotype,
  r.bestProbeset, r.unreadableGenotype, r.x ?? '', r.y ?? '', r.quality ?? '',
].join('|')
const digest = (rows: readonly TableRow[]) => rows.map(fields).join('\n')

// The same five variants over three samples that plink.check.ts uses, so the two checks cannot
// drift apart on what the fileset means. The fifth names one allele and is dropped by name.
const BIM = ['1 rs1 0 1000 A G', '1 rs2 0 2000 G A', '2 rs3 0 3000 C T',
  '23 rs4 0 4000 T C', '3 rs5 0 5000 0 A'].join('\n')
const FAM = 'F1 S1 0 0 1 -9'
const MAP = ['1 rs1 0 1000', '1 rs2 0 2000', '2 rs3 0 3000', '23 rs4 0 4000', '3 rs5 0 5000'].join('\n')
const BED = new Uint8Array([0x6c, 0x1b, 0x01, 0, 0, 2, 3, 0])
const PED = 'F1 S1 0 0 1 -9  A A  G G  C T  C C  A A'

const AXIOM_TABLE = ['probeset_id\tchr\tposition\tlog2R\tbaf\tcopy_number\tgenotype\tBestProbeset',
  'AX-1\t1\t1000\t0.1\t0.5\t2.0\t1\t1', 'AX-2\t2\t2000\t-0.2\t0.02\t2.0\t0\t1'].join('\n')

// ---------------------------------------------------------------- a name proposes a group
{
  assert.deepEqual(plinkName('cohort.bed'), { stem: 'cohort', ext: 'bed' })
  // A part may be dropped compressed; the stem is the same either way, so the set still groups.
  assert.deepEqual(plinkName('cohort.fam.gz'), { stem: 'cohort', ext: 'fam' })
  assert.deepEqual(plinkName('A.B.ped'), { stem: 'A.B', ext: 'ped' })
  assert.equal(plinkName('export.probes.txt'), null)
  assert.equal(plinkName('bed'), null, 'a bare extension with no stem names no group')
  assert.equal(plinkName('.bed'), null)
  console.log('dropped: a plink extension and a stem read off the name')
}

// ---------------------------------------------------------------- the missing file is named
{
  // Part B3 and bar F2: every one of these shapes names the absent file by the name it would have.
  const trio = PLINK_SETS[0]
  const pair = PLINK_SETS[1]
  assert.match(missingText('s', trio, ['fam']), /^Not scored: s\.fam is missing\./)
  assert.match(missingText('s', trio, ['bim']), /^Not scored: s\.bim is missing\./)
  assert.match(missingText('s', trio, ['bed']), /^Not scored: s\.bed is missing\./)
  assert.match(missingText('s', trio, ['bim', 'fam']), /^Not scored: s\.bim and s\.fam are missing\./)
  assert.match(missingText('s', pair, ['map']), /^Not scored: s\.map is missing\./)
  assert.match(missingText('s', pair, ['ped']), /^Not scored: s\.ped is missing\./)
  // And it says what a whole set is, so the person knows what to go and find.
  assert.ok(missingText('s', trio, ['fam']).includes('s.bed, s.bim and s.fam'))
  assert.ok(missingText('s', pair, ['map']).includes('s.ped and s.map'))
  console.log('dropped: an incomplete set names every file it lacks')
}

// ---------------------------------------------------------------- the round trip keeps every channel
{
  const read = readFileset([BED, new TextEncoder().encode(BIM), new TextEncoder().encode(FAM)])
  assert.equal(read.format, 'plink-bed')
  assert.equal(read.rows.length, 4)
  const back = readLines(tableText(read.rows, 'S1', ['provenance line']).split('\n'))
  assert.equal(digest(back.rows), digest(read.rows), 'bar F4: every field survives the round trip')
  // The absences the source declared are still declared after the round trip, by name. A plink
  // fileset carries no intensity in any form, and this is where that keeps being true.
  assert.deepEqual([...back.reader.missing], [missingColumn('log2r'), missingColumn('baf')])
  for (const r of back.rows) { assert.equal(r.log2R, null); assert.equal(r.baf, null) }
  assert.deepEqual([...back.reader.samples], ['S1'], 'the converted table holds one sample')
  console.log(`dropped: ${read.rows.length} rows round trip field for field, both channels still named missing`)
}

// ---------------------------------------------------------------- an unreadable call stays unreadable
{
  // A no-call is the array failing to call a marker; an unreadable call is the READER failing to
  // read one. Writing the first in place of the second turns a reader's problem into the array's.
  const rows: TableRow[] = [
    { probesetId: 'm1', chrom: '1', pos: 10, log2R: null, baf: null, copyNumber: null,
      genotype: 'NC', bestProbeset: true, unreadableGenotype: true, rawGenotype: 'ACGT' },
    { probesetId: 'm2', chrom: '1', pos: 20, log2R: null, baf: null, copyNumber: null,
      genotype: 'NC', bestProbeset: true, unreadableGenotype: false, rawGenotype: '--' },
    { probesetId: 'm3', chrom: '1', pos: 30, log2R: null, baf: null, copyNumber: null,
      genotype: 'NC', bestProbeset: true, unreadableGenotype: true, rawGenotype: 'two words' },
  ]
  const back = readLines(tableText(rows, 'S', []).split('\n')).rows
  assert.equal(digest(back), digest(rows), 'an unreadable call and a no-call stay apart')
  assert.ok(tableText(rows, 'S', []).includes(UNREADABLE_TOKEN),
    'a token that cannot be written through is replaced by one no table reads')
  console.log('dropped: unreadable genotypes survive as unreadable, no-calls as no-calls')
}

// ---------------------------------------------------------------- raw intensities are kept, not invented
{
  const rows: TableRow[] = [
    { probesetId: 'm1', chrom: '1', pos: 10, log2R: null, baf: null, copyNumber: null,
      genotype: 'AA', bestProbeset: true, unreadableGenotype: false, rawGenotype: '0', x: 1234, y: 56 },
  ]
  const text = tableText(rows, 'S', [])
  assert.ok(text.includes('S.X Raw') && text.includes('S.Y Raw'))
  const back = readLines(text.split('\n'))
  assert.equal(digest(back.rows), digest(rows))
  assert.equal(back.reader.format, 'summary-matrix', 'calls beside raw intensities, as the source had')
  // And the other way: rows with no raw intensity get no column, so nothing claims one was measured.
  const bare = tableText([{ ...rows[0], x: null, y: null }], 'S', [])
  assert.ok(!bare.includes('X Raw'), 'no column is written for a channel the rows do not carry')
  console.log('dropped: a raw channel is carried when present and not invented when absent')
}

// ---------------------------------------------------------------- one set is one sample
{
  const out = await asSamples([bin('cohort.bed', BED), file('cohort.bim', BIM), file('cohort.fam', FAM)])
  assert.deepEqual(out.refusals, [])
  assert.equal(out.files.length, 1, 'bar F1: three files that are one sample become one sample')
  assert.equal(out.files[0].name, 'cohort.bed+bim+fam')
  const text = await out.files[0].text()
  assert.equal(readLines(text.split('\n')).rows.length, 4)
  // Part B5: the converted table names every file the person dropped, with its own digest, so the
  // report's digest of the table covers a document naming theirs.
  for (const n of ['cohort.bed', 'cohort.bim', 'cohort.fam']) assert.ok(text.includes(n), n)
  assert.equal([...text.matchAll(/sha256 [0-9a-f]{64}/g)].length, 3, 'one digest per file dropped')
  assert.ok(out.notes[0].includes('3 files read as one sample') && out.notes[0].includes('dropped by name'),
    `the run log carries what was grouped and what was dropped by name: ${out.notes[0]}`)
  console.log(`dropped: ${out.notes[0]}`)
}

// ---------------------------------------------------------------- the text pair, on the same path
{
  // ONE ROW, AND THAT IS R3 OF FMT-UNIVERSAL-rule.md WORKING. A `.ped` carries nucleotides, so with
  // one individual loaded four of these five variants name a single allele and are dropped by name:
  // a single named allele cannot be labelled consistently with another file that sees two.
  const out = await asSamples([file('pair.ped', PED), file('pair.map', MAP)])
  assert.deepEqual(out.refusals, [])
  assert.equal(out.files[0].name, 'pair.ped+map')
  assert.equal(readLines((await out.files[0].text()).split('\n')).rows.length, 1)
  console.log(`dropped: ${out.notes[0]}`)
}

// ---------------------------------------------------------------- a set of several samples is refused
{
  // Bar F5: exactly as a single file holding several samples is refused, and with the same words.
  const fam3 = ['F1 S1 0 0 1 -9', 'F1 S2 0 0 2 -9', 'F2 S3 0 0 1 -9'].join('\n')
  const bed3 = new Uint8Array([0x6c, 0x1b, 0x01, 40, 40, 42, 43, 0])
  const out = await asSamples([bin('many.bed', bed3), file('many.bim', BIM), file('many.fam', fam3)])
  assert.equal(out.files.length, 0, 'a set of three samples is not read as its first')
  assert.match(out.refusals[0], /holds 3 samples/)
  console.log('dropped: a set holding several samples is refused by name')
}

// ---------------------------------------------------------------- gzip is read from the magic number
{
  const gz = async (s: string) => new Uint8Array(await new Response(
    new Blob([s]).stream().pipeThrough(new CompressionStream('gzip')),
  ).arrayBuffer())
  // Named without a .gz, so only the bytes say it is compressed: see fileLines.ts.
  const out = await asSamples([bin('z.ped', await gz(PED)), bin('z.map', await gz(MAP))])
  assert.deepEqual(out.refusals, [])
  assert.equal(out.files.length, 1, 'a gzipped set is grouped and read')
  console.log('dropped: a gzipped set is inflated from its magic number, not from its name')
}

// ---------------------------------------------------------------- an incomplete set, on the real path
{
  const out = await asSamples([bin('cohort.bed', BED), file('cohort.bim', BIM)])
  assert.equal(out.files.length, 0, 'nothing is read from a set that is not whole')
  assert.equal(out.refusals.length, 1)
  assert.match(out.refusals[0], /cohort\.fam is missing/)
  console.log(`dropped: ${out.refusals[0].slice(0, 72)}...`)
}

// ---------------------------------------------------------------- bytes still decide
{
  // Bar F3: the name says `.bim`, the bytes say Axiom export. The bytes win, the file is not
  // grouped, and no refusal is raised about a `.bed` that was never part of anything.
  const out = await asSamples([file('x.bim', AXIOM_TABLE)])
  assert.deepEqual(out.refusals, [])
  assert.equal(out.files.length, 1)
  assert.equal(out.files[0].name, 'x.bim', 'passed through untouched, not converted')
  assert.equal(readLines((await out.files[0].text()).split('\n')).reader.format, 'axiom')
  console.log('dropped: a plink extension over non-plink bytes groups nothing')
}

// ---------------------------------------------------------------- a sample that already fits is untouched
{
  const one = file('export.probes.txt', AXIOM_TABLE)
  const out = await asSamples([one])
  assert.equal(out.files[0], one, 'the file object itself, not a copy: no conversion, no new digest')
  console.log('dropped: a file that is already one readable sample is passed through')
}

// ---------------------------------------------------------------- a position-less matrix is placed
{
  const CALLS = ['probeset_id\tS1', 'AX-1\t1', 'AX-2\t0', 'AX-9\t2'].join('\n')
  const MARKERS = ['# a map', 'marker\tchrom\tpos\tfileChrom\tfilePos',
    'AX-1\t1\t1000\t1\t1000', 'AX-2\t7\t2000\t7\t2000', 'AX-3\t-\t-\t-\t-'].join('\n')
  assert.ok(POSITIONLESS.has('calls-matrix'))
  const real = globalThis.fetch
  globalThis.fetch = (async () => new Response(MARKERS)) as typeof fetch
  try {
    const out = await asSamples([file('calls.txt', CALLS)])
    assert.deepEqual(out.refusals, [])
    const back = readLines((await out.files[0].text()).split('\n'))
    assert.deepEqual(back.rows.map((r) => [r.probesetId, r.chrom, r.pos, r.genotype]),
      [['AX-1', '1', 1000, 'AB'], ['AX-2', '7', 2000, 'AA']])
    // AX-9 is not in the map, so it is dropped BY NAME and counted. Nothing is placed at a guess.
    assert.ok(out.notes[0].includes('1 dropped by name'), out.notes[0])
    console.log(`dropped: ${out.notes[0]}`)

    // A file of ANOTHER chip looks like this from here: every marker read, none of them in the
    // map. Said with its cause, not handed on as a table of no rows for something else to refuse
    // for having no markers on chromosomes 1 to 22.
    const other = ['probeset_id\tS1', 'rs1\t1', 'rs2\t0'].join('\n')
    const none = await asSamples([file('other-chip.txt', other)])
    assert.equal(none.files.length, 0)
    assert.match(none.refusals[0], /holds none of them/)
    assert.ok(none.refusals[0].includes('2 markers'), none.refusals[0])
    console.log(`dropped: ${none.refusals[0].slice(0, 96)}...`)
  } finally {
    globalThis.fetch = real
  }
}

// ---------------------------------------------------------------- a matrix of many samples is refused from its head
{
  const CALLS = ['probeset_id\tS1\tS2\tS3', 'AX-1\t1\t1\t1'].join('\n')
  const out = await asSamples([file('calls.txt', CALLS)])
  assert.equal(out.files.length, 0, 'which sample is the cell is not this module to choose')
  assert.match(out.refusals[0], /holds 3 samples/)
  console.log('dropped: a matrix of several samples is refused by name, not read as its first')
}

// ---------------------------------------------------------------- no map, no placing
{
  // The refusal names the cause and the map it wanted, rather than leaving a file that read as zero
  // markers for no stated reason.
  const t = noMapText('calls.txt', 'calls-matrix')
  assert.ok(t.includes('calls.txt') && t.includes('marker map'))
  // The CHIP is named, not the asset path. A person reading the run log can act on the chip's
  // name; a path inside the shipped page tells them nothing they can do anything about, and
  // `prose.check.ts` holds that printed prose names no file of this repository.
  assert.ok(t.includes(CHIP.NAME) && !t.includes(CHIP.MARKER_MAP_PATH!), t)
  assert.ok(t.includes('Nothing is placed at a guess'))
  console.log('dropped: a position-less file with no map is refused by name')
}

console.log('dropped.check.ts: all assertions hold')
