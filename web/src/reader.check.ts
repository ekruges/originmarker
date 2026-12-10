// The reader layer drops and changes nothing. Run: node --experimental-strip-types src/reader.check.ts
//
// Axiom: every row the reader gives for a shipped example equals ingest.parseRow's, field for field.
// The other formats: one table is written in each by this check's own writer (not shipped), read
// back, and must equal the table row for row; every line after the header is a row or a named drop.
import assert from 'node:assert/strict'
import { readFileSync, readdirSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { headerMap, parseRow, type ProbeRow } from './ingest.ts'
import { lineReader, manySamples, readLines, NOT_PLACED, PLACE_DIFFERS, type TableRow } from './reader.ts'
import { AXIOM, CYTOSNP12_NAME, cytoSnp12, mixedChips, parseMarkerMap, recogniseRows } from './platform.ts'

const dir = new URL('../public/examples/', import.meta.url).pathname

// ---------------------------------------------------------------- Axiom, unchanged
{
  let files = 0
  for (const f of readdirSync(dir).filter((x) => /\.csv\.gz$|\.probes(\.txt)?(\.gz)?$/.test(x))) {
    const lines = gunzipSync(readFileSync(dir + f)).toString('utf8').split('\n')
    let h = 0; while (!lines[h] || lines[h].startsWith('#')) h++
    const map = headerMap(lines[h])
    if (!map) continue
    const old: ProbeRow[] = []
    for (let i = h + 1; i < lines.length; i++) { const r = parseRow(lines[i], map); if (r) old.push(r) }
    const { reader, rows } = readLines(lines)
    assert.equal(reader.format, 'axiom', f)
    assert.deepEqual(reader.map, map, `${f}: the same column map`)
    assert.deepEqual(rows, old, `${f}: every row equal`)
    files += 1
  }
  assert.ok(files >= 3, 'the shipped Axiom examples are read')
  console.log(`axiom: ${files} example files, every row equal to parseRow`)
}

// ---------------------------------------------------------------- one table, four formats
type Src = { id: string; chrom: string; pos: number; gt: 'AA' | 'AB' | 'BB' | 'NC'; baf: number | null; lrr: number | null; ref: string; alt: string }
const SRC: Src[] = []
const nts = ['A', 'C', 'G', 'T']
for (let i = 0; i < 400; i += 1) {
  const chrom = i < 360 ? String(1 + (i % 22)) : i < 390 ? 'X' : 'Y'
  const gt = (['AA', 'AB', 'BB', 'NC'] as const)[i % 4]
  const ref = nts[i % 4], alt = nts[(i + 1) % 4]
  SRC.push({
    id: `rs${100000 + i}`, chrom, pos: 1_000_000 + 7919 * i, gt,
    baf: i % 37 === 0 ? null : Number(((i * 0.6180339) % 1).toFixed(4)),
    lrr: i % 41 === 0 ? null : Number((((i * 0.414) % 1) - 0.5).toFixed(4)), ref, alt,
  })
}
const cell = (v: number | null) => (v === null ? '' : String(v))
const ab = (g: Src['gt']) => (g === 'NC' ? ['-', '-'] : [g[0], g[1]])
const vcfGt = (g: Src['gt']) => ({ AA: '0/0', AB: '0/1', BB: '1/1', NC: './.' })[g]

const WRITE: Record<string, (samples: string[]) => string[]> = {
  'final-report': (samples) => [
    '[Header]', 'GSGT Version\t2.0.4', 'Processing Date\t1/1/2020', '[Data]',
    'SNP Name\tSample ID\tAllele1 - AB\tAllele2 - AB\tGC Score\tChr\tPosition\tB Allele Freq\tLog R Ratio',
    ...samples.flatMap((s) => SRC.map((r) => [r.id, s, ...ab(r.gt), '0.8', r.chrom, r.pos, cell(r.baf), cell(r.lrr)].join('\t'))),
  ],
  table: (samples) => [
    ['Name', 'Chr', 'Position', ...samples.flatMap((s) => [`${s}.GType`, `${s}.B Allele Freq`, `${s}.Log R Ratio`])].join('\t'),
    ...SRC.map((r) => [r.id, r.chrom, r.pos, ...samples.flatMap(() => [r.gt, cell(r.baf), cell(r.lrr)])].join('\t')),
  ],
  vcf: (samples) => [
    '##fileformat=VCFv4.2', '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', ...samples].join('\t'),
    ...SRC.map((r) => [r.chrom, r.pos, r.id, r.ref, r.alt, '.', 'PASS', '.', 'GT:BAF:LRR',
      ...samples.map(() => `${vcfGt(r.gt)}:${r.baf === null ? '.' : r.baf}:${r.lrr === null ? '.' : r.lrr}`)].join('\t')),
  ],
}

for (const [format, write] of Object.entries(WRITE)) {
  const lines = write(['S1'])
  const { reader, rows } = readLines(lines)
  assert.equal(reader.format, format)
  assert.deepEqual(reader.samples, ['S1'])
  assert.equal(manySamples(reader), null)
  assert.deepEqual(reader.dropped, {}, `${format}: nothing dropped`)
  assert.equal(rows.length, SRC.length, `${format}: one row per marker`)
  rows.forEach((r: TableRow, i) => {
    const s = SRC[i]
    assert.equal(r.probesetId, s.id); assert.equal(r.chrom, s.chrom); assert.equal(r.pos, s.pos)
    assert.equal(r.genotype, s.gt, `${format} ${s.id} genotype`)
    assert.equal(r.unreadableGenotype, false)
    assert.equal(r.baf, s.baf, `${format} ${s.id} baf`); assert.equal(r.log2R, s.lrr, `${format} ${s.id} lrr`)
    if (format === 'vcf') assert.deepEqual(r.alleles, [s.ref, s.alt])
  })
  // A second sample is named, never read as the first.
  const two = readLines(write(['S1', 'S2']))
  assert.deepEqual(two.reader.samples, ['S1', 'S2'])
  assert.match(manySamples(two.reader) ?? '', /2 samples/)
  assert.deepEqual(two.rows, rows, `${format}: with a second sample the first reads the same`)
  console.log(`${format}: ${rows.length} rows equal to the table, a second sample named`)
}

// ---------------------------------------------------------------- drops are named
{
  const r = lineReader()
  r.push('Name\tChr\tPosition\tS.GType\tS.B Allele Freq\tS.Log R Ratio')
  assert.equal(r.push('rs1\t1\t\tAB\t0.5\t0'), null)
  assert.equal(r.push('rs2\t\t100\tAB\t0.5\t0'), null)
  assert.ok(r.push('rs3\t1\t100\tAB\t0.5\t0'))
  assert.deepEqual(r.dropped, { 'no chromosome or position': 2 })
  const v = lineReader()
  v.push('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS')
  assert.equal(v.push('1\t100\trs1\tA\tAT\t.\t.\t.\tGT:BAF:LRR\t0/1:0.5:0'), null)
  assert.deepEqual(v.dropped, { 'not a two-allele SNV': 1 })
  console.log('drops: counted by cause')
}
// ---------------------------------------------------------------- a Final Report with no positions
{
  const { reader: r, rows } = readLines(['[Header]', 'Num SNPs\t2', '[Data]',
    'SNP Name\tGC Score\tAllele1 - AB\tAllele2 - AB\tB Allele Freq\tLog R Ratio', 'rs1\t0.9\tA\tB\t0.5\t0.1'])
  assert.equal(r.format, 'final-report')
  assert.equal(rows.length, 0)
  assert.deepEqual(r.dropped, { 'no chromosome or position': 1 })
  assert.match(r.missing.join(' '), /no chromosome or position column/)
  console.log('final report with no positions: every row dropped by name, the column named missing')
}
// ---------------------------------------------------------------- a chip's marker map places its rows
{
  const markers = parseMarkerMap(['# a map', 'marker\tchrom\tpos\tgplChrom\tgplPos',
    'rs1\t1\t1500\t1\t1000', 'rs2\t2\t2500\t2\t2000', 'cnv1\t-\t-\t3\t3000', 'rs4\tX\t4500\tXY\t4000'].join('\n'))
  const head = 'probeset_id\tchr\tposition\tlog2R\tbaf\tcopy_number\tgenotype'
  const lines = [head, 'rs1\t1\t1000\t0.1\t0.5\t2\tAB', 'rs2\t2\t9999\t0.1\t0.5\t2\tAB',
    'cnv1\t3\t3000\t0.1\t0.5\t2\tNC', 'rs4\tXY\t4000\t0\t1\t2\tBB', 'AX-1\t5\t700\t0\t0\t2\tAA']
  const plain = readLines(lines).rows
  const { reader: r, rows } = readLines(lines, markers)
  assert.deepEqual(rows.map((x) => [x.probesetId, x.chrom, x.pos]), [['rs1', '1', 1500], ['rs4', 'X', 4500], ['AX-1', '5', 700]],
    'a mapped row takes its GRCh37 place; a row the map does not hold reads as the file gives it')
  assert.deepEqual({ ...rows[0], chrom: '1', pos: 1000 }, plain[0], 'nothing else of the row changes')
  assert.deepEqual(r.dropped, { [PLACE_DIFFERS]: 1, [NOT_PLACED]: 1 })
  // A Final Report with no Chr or Position is placed by the map.
  const fr = readLines(['[Data]', 'SNP Name\tGC Score\tAllele1 - AB\tAllele2 - AB\tB Allele Freq\tLog R Ratio',
    'rs1\t0.9\tA\tB\t0.5\t0.1', 'rs9\t0.9\tA\tA\t0\t0'], markers)
  assert.deepEqual(fr.rows.map((x) => [x.probesetId, x.chrom, x.pos]), [['rs1', '1', 1500]])
  assert.deepEqual(fr.reader.dropped, { 'no chromosome or position': 1 })
  assert.deepEqual(fr.reader.missing.filter((m) => /chromosome or position/.test(m)), [], 'a map places the file, so no column is missing')
  // With no map the file reads as before; with one, its chip is read from the map.
  const build = { build: 'GRCh37', tested: 1, illegal: { GRCh37: 0, GRCh38: 0 }, note: '' } as never
  const other = { markers, profile: cytoSnp12(new Map()) }
  const cyto = recogniseRows(rows.filter((x) => x.probesetId.startsWith('rs')), build, [], new Set(), other)
  assert.ok(cyto.proven && cyto.chip === CYTOSNP12_NAME && cyto.profile === other.profile)
  // A WHOLE CHROMOSOME, not one row. `recogniseChip` asks whether there is enough file as well as
  // which chip it is from (platform.notEnoughFile), and one row is not enough of any chip.
  const axiomRows = Array.from({ length: AXIOM.CHROM_MARKERS!['21'] },
    (_, i) => ({ probesetId: `AX-${i}`, chrom: '21' }))
  const axiom = recogniseRows(axiomRows, build, [],
    new Set(axiomRows.map((r) => r.probesetId)), other)
  assert.ok(axiom.proven && axiom.profile === AXIOM)
  assert.ok(!recogniseRows(rows.filter((x) => x.probesetId.startsWith('rs')), build, [], new Set()).proven, 'with no map the chip is refused')
  // A run mixing two chips is refused with the cause.
  assert.match(mixedChips([{ role: 'cell', chip: CYTOSNP12_NAME }, { role: 'father', chip: AXIOM.NAME }]) ?? '', /mixes two chips/)
  assert.equal(mixedChips([{ role: 'cell', chip: AXIOM.NAME }, { role: 'father', chip: AXIOM.NAME }]), null)
  console.log('marker map: placed rows, named drops, the chip read from the map, a mixed run refused')
}
console.log('reader.check: ok')
