// The reader layer drops and changes nothing. Run: node --experimental-strip-types src/reader.check.ts
//
// Axiom: every row the reader gives for a shipped example equals ingest.parseRow's, field for field.
// The other formats: one table is written in each by this check's own writer (not shipped), read
// back, and must equal the table row for row; every line after the header is a row or a named drop.
import assert from 'node:assert/strict'
import { readFileSync, readdirSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { headerMap, parseRow, type ProbeRow } from './ingest.ts'
import { L_GT, NO_PLACE, NOT_PLACED, PLACE_DIFFERS, buildLine, lineReader, manySamples, readLines, thetaR, type TableRow } from './reader.ts'
import { AXIOM, CYTOSNP12_NAME, cytoSnp12, emptyColumn, missingColumn, missingRequired, mixedBuilds, mixedChips, parseMarkerMap, recogniseRows, unreadableLines } from './platform.ts'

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
type Src = { id: string; chrom: string; pos: number; gt: 'AA' | 'AB' | 'BB' | 'NC'; baf: number | null; lrr: number | null; ref: string; alt: string; x: number; y: number }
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
    // Raw intensities, which three of the formats below carry INSTEAD of the two normalised
    // channels rather than as well as them.
    x: 1000 + i, y: 4000 - 3 * i,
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
// --------------------------------- the formats carrying no normalised channel and no position
//
// Three published shapes, one reader: a whole-genome array summary export (calls, a confidence and
// the two RAW allele signals), an intensity export (the two raw signals alone) and a matrix of
// calls alone. None of them carries a B allele fraction or a log R ratio, and none of them carries
// a position, so this section holds two things: the absences stay absences, and a row is placed by
// a marker map or dropped by name rather than placed by guessing.
const MAP_TEXT = ['# the chip map a run supplies', 'marker\tchrom\tpos\tgplChrom\tgplPos',
  ...SRC.map((r) => `${r.id}\t${r.chrom}\t${r.pos}\t${r.chrom}\t${r.pos}`)].join('\n')
const MARKERS = parseMarkerMap(MAP_TEXT)

const WIDE: Record<string, (samples: string[]) => string[]> = {
  // The ignored columns are written too: a forced call and a nucleotide call are columns these
  // files really carry, and reading either would turn a failed measurement into a call or need a
  // strand convention resolved. They must also not split one sample into two.
  'summary-matrix': (samples) => [
    '#GenomeWideSNP_6 annotation',
    '#%genome-version-ucsc=hg19',
    ['ID_REF', ...samples.flatMap((x) => [`${x} Call Codes`, `${x} Confidence`,
      `${x} Forced Call Codes`, `${x} Signal A`, `${x} Signal B`,
      `${x} Forward Strand Base Calls`])].join('\t'),
    ...SRC.map((r) => [r.id, ...samples.flatMap(() => [r.gt, '0.004', r.gt === 'NC' ? 'AA' : r.gt,
      String(r.x), String(r.y), 'TT'])].join('\t')),
  ],
  'intensity-matrix': (samples) => [
    ['ID', ...samples.flatMap((x) => [`${x}.X Raw`, `${x}.Y Raw`])].join('\t'),
    ...SRC.map((r) => [r.id, ...samples.flatMap(() => [String(r.x), String(r.y)])].join('\t')),
  ],
  'calls-matrix': (samples) => [
    ['probeset_id', ...samples].join('\t'),
    ...SRC.map((r) => [r.id, ...samples.map(() => r.gt)].join('\t')),
  ],
}

for (const [format, write] of Object.entries(WIDE)) {
  // With no map there is nowhere to put a row, and every one is dropped under that name.
  const bare = readLines(write(['S1']))
  assert.equal(bare.reader.format, format, `${format}: recognised from the header alone`)
  assert.equal(bare.rows.length, 0, `${format}: nothing placed without a map`)
  assert.equal(bare.reader.dropped[NO_PLACE], SRC.length, `${format}: every row dropped by name`)
  assert.match(bare.reader.missing.join(' '), /placed only by the marker map/)

  const { reader, rows } = readLines(write(['S1']), MARKERS)
  assert.equal(reader.format, format)
  assert.deepEqual(reader.samples, ['S1'], `${format}: one sample, not one per column of a group`)
  assert.deepEqual(reader.dropped, {}, `${format}: nothing dropped once the map places it`)
  assert.equal(rows.length, SRC.length, `${format}: one row per marker`)
  rows.forEach((r: TableRow, i) => {
    const src = SRC[i]
    assert.equal(r.probesetId, src.id); assert.equal(r.chrom, src.chrom); assert.equal(r.pos, src.pos)
    // THE ABSENCES. Neither normalised channel is carried by any of these formats, and neither is
    // defaulted, zeroed or derived from the raw channel that is carried.
    assert.equal(r.log2R, null, `${format} ${src.id}: no log ratio claimed`)
    assert.equal(r.baf, null, `${format} ${src.id}: no allele fraction claimed`)
    if (format === 'intensity-matrix') {
      // No calls in the file, so every marker is a no-call and not an unreadable one, and the file is
      // refused naming the absent genotype channel (rule C, C7).
      assert.equal(r.genotype, 'NC'); assert.equal(r.unreadableGenotype, false)
      assert.match(reader.refusal ?? '', /raw intensity table .* no genotype calls/)
    } else {
      assert.equal(r.genotype, src.gt, `${format} ${src.id}: genotype`)
      assert.equal(r.unreadableGenotype, false)
    }
    if (format === 'calls-matrix') assert.equal(r.x, undefined, 'a calls matrix measures no intensity')
    else { assert.equal(r.x, src.x, `${format} ${src.id}: raw A`); assert.equal(r.y, src.y) }
  })
  assert.deepEqual([...reader.missing], [missingColumn('log2r'), missingColumn('baf')],
    `${format}: both normalised channels named as missing`)
  // A second sample is named, never read as the first.
  const two = readLines(write(['S1', 'S2']), MARKERS)
  assert.deepEqual(two.reader.samples, ['S1', 'S2'])
  assert.match(manySamples(two.reader) ?? '', /2 samples/)
  assert.deepEqual(two.rows, rows, `${format}: with a second sample the first reads the same`)
  console.log(`${format}: ${rows.length} rows, no channel invented, a second sample named`)
}

// --------------------------------- R1: a calls matrix and its confidences file are one header
{
  const code = { AA: '0', AB: '1', BB: '2', NC: '-1' }
  const numeric = ['probeset_id\tS1', ...SRC.map((r) => `${r.id}\t${code[r.gt]}`)]
  const n = readLines(numeric, MARKERS)
  assert.equal(n.reader.format, 'calls-matrix')
  assert.equal(n.reader.refusal, null)
  assert.deepEqual(n.rows.map((r: TableRow) => r.genotype), SRC.map((r) => r.gt),
    'the numeric call codes read as the same genotypes the letters do')

  // The confidences file of the pair: the identical header, and read as calls it would report every
  // marker a no-call, which reads as a failed array rather than as the wrong file.
  const conf = ['probeset_id\tS1', ...SRC.map((r, i) => `${r.id}\t${(0.001 + (i % 900) / 1000).toFixed(3)}`)]
  const c = readLines(conf, MARKERS)
  assert.equal(c.reader.format, 'confidences-matrix')
  assert.match(c.reader.refusal ?? '', /confidences, not of calls/)
  assert.equal(c.rows.length, 0, 'a refused file yields no rows')
  console.log('calls matrix: numeric codes read, the confidences file of the pair refused by name')
}

// --------------------------------- the build a file states for itself, and a run that mixes two
{
  assert.deepEqual(buildLine('#%genome-version-ucsc=hg19'), { text: 'hg19', build: 'GRCh37' })
  assert.deepEqual(buildLine('#%genome-version-ncbi=GRCh37.1'), { text: 'GRCh37.1', build: 'GRCh37' })
  assert.deepEqual(buildLine('##reference=GRCh38_full_analysis_set.fa'),
    { text: 'GRCh38_full_analysis_set.fa', build: 'GRCh38' })
  // An older assembly is RECORDED and not mapped onto either of the two this tool holds tables for.
  assert.deepEqual(buildLine('#%genome-version-ucsc=hg18'), { text: 'hg18', build: null })
  assert.equal(buildLine('#%sample name\tW2-1-1'), null, 'not every comment line states a build')
  const stated = readLines(WIDE['summary-matrix'](['S1']), MARKERS).reader
  assert.equal(stated.declared?.build, 'GRCh37', "the file's own statement is read off its comments")
  // A run whose arrays are not all one build is refused, on the same terms as a run mixing chips.
  assert.match(mixedBuilds([{ role: 'cell', build: 'GRCh37' }, { role: 'father', build: 'GRCh38' }]) ?? '',
    /mixes two genome builds/)
  assert.equal(mixedBuilds([{ role: 'cell', build: 'GRCh37' }, { role: 'father', build: 'GRCh37' }]), null)
  console.log('build: stated by the file, decided by the positions, a mixed run refused')
}

// --------------------------------- the raw channel is reparametrised and never normalised
{
  const { theta, r } = thetaR(3, 4)
  assert.equal(r, 7, 'the sum of the two raw channels')
  assert.ok(Math.abs(theta - (2 / Math.PI) * Math.atan2(4, 3)) < 1e-12)
  // Both poles and the middle, so it is clear this is an angle and not an allele fraction: a
  // fraction would need the marker's three cluster centres, which no file carries.
  assert.equal(thetaR(1, 0).theta, 0)
  assert.equal(thetaR(0, 1).theta, 1)
  assert.equal(thetaR(1, 1).theta, 0.5)
  console.log('raw intensity: carried as the file wrote it, with no normalised channel derived')
}


// ---------------------------------------------------------------- rule I1: repeats, empty columns, true causes
{
  const H = 'probeset_id,chr,position,genotype,baf,log2r'
  // An equal repeat is read once; an empty BAF column is absent and the file is read on the rest.
  const E = [H, 'AX-1,1,100,0,,0.1', 'AX-2,1,200,1,,0.2', 'AX-1,1,100,0,,0.1', '"AX-3","x","300","2","","0.3"']
  const e = readLines(E)
  assert.deepEqual(e.rows.map((r) => [r.probesetId, r.chrom]), [['AX-1', '1'], ['AX-2', '1'], ['AX-3', 'X']])
  assert.equal(e.reader.counts.equal, 1)
  assert.equal(e.reader.repeated, 1)
  assert.deepEqual(e.reader.counts.empty, ['baf'])
  assert.ok(e.reader.missing.includes(emptyColumn('baf')), 'the empty column is named as missing')
  assert.ok(e.reader.said.some((s) => s.startsWith('The B allele fraction column holds no number')))
  assert.equal(e.reader.refusal, null, 'an equal repeat and an empty column never refuse')
  // Streamed through lineReader, the same rows as readLines.
  const s = lineReader()
  assert.deepEqual(E.map((l) => s.push(l)).filter((r) => r), e.rows, 'streaming and readLines agree')
  // A clean file: nothing said.
  assert.deepEqual(readLines([H, 'AX-1,1,100,0,0.5,0.1']).reader.said, [])
  // Conflicting values: every row of the id is left out, said, and never a refusal. A streaming read
  // given the ids in advance gives the same rows as readLines.
  const C = [H, 'AX-1,1,100,0,0.1,0.1', 'AX-2,1,200,1,0.5,0.2', 'AX-1,1,100,2,0.9,0.1']
  const c = readLines(C)
  assert.deepEqual(c.rows.map((r) => r.probesetId), ['AX-2'])
  assert.equal(c.reader.counts.conflicting, 1)
  assert.equal(c.reader.refusal, null)
  assert.ok(c.reader.said.some((x) => x.includes('written more than once with different values')))
  const again = lineReader(undefined, c.reader.conflicting)
  assert.deepEqual(C.map((l) => again.push(l)).filter((r) => r), c.rows)
  assert.equal(again.repeated, 2, 'both lines of the id are repeats, not lines unread')
  assert.deepEqual([c.reader.unread, again.unread, e.reader.unread], [0, 0, 0])
  // A line cut short is unread; a blank line is no line (rule N1, F3).
  assert.equal(readLines([...E, 'AX-4,1', '', '  ']).reader.unread, 1)
  // Genotypes in an unknown form: counted with the forms quoted, and past L_GT refused naming them.
  const g = readLines([H, 'AX-1,1,100,0,0.1,0.1', 'AX-2,1,200,QQ,0.5,0.2'])
  assert.deepEqual([g.reader.counts.unknown, g.reader.counts.forms], [{ genotype: 1 }, { genotype: ['QQ'] }])
  assert.equal(!!g.reader.refusal, 1 / 2 > L_GT)
  if (g.reader.refusal) assert.match(g.reader.refusal, /genotypes are in a spelling.*"QQ"/s)
  // A quoted header lacking a column names that column and no other.
  assert.deepEqual(missingRequired('"probeset_id","chr","genotype"'), [missingColumn('position')])
  console.log('rule I1: repeats, empty columns and refusals name their true cause')
}

// ---------------------------------------------------------------- rule C: the true cause of a refusal
{
  // C1. `SNPID` is the marker id.
  assert.deepEqual(missingRequired('SNPID\tCall\tConfidence'), [missingColumn('chr'), missingColumn('position')])
  // C2. A genotype column named after its sample, with its B allele fraction and log R ratio.
  const named = readLines(['Name\tChr\tPosition\tPlacenta_P030\tB_Allele_Freq\tLog_R_Ratio', 'rs1\t1\t100\tAB\t0.5\t0.1',
    'rs2\t2\t200\tBB\t1\t-0.2'])
  assert.deepEqual([named.reader.format, named.reader.samples, named.reader.missing], ['table', ['Placenta_P030'], []])
  assert.deepEqual(named.rows.map((r) => [r.genotype, r.baf, r.log2R]), [['AB', 0.5, 0.1], ['BB', 1, -0.2]])
  const two = readLines(['Name\tChr\tPosition\tP1\tB_Allele_Freq\tLog_R_Ratio\tP2\tLog_R_Ratio\tB_Allele_Freq',
    'rs1\t1\t100\tAB\t0.5\t0.1\tAA\t0\t0'])
  assert.match(manySamples(two.reader) ?? '', /2 samples/)
  // C3. Roles written with dots for their spaces.
  const dotted = readLines(['Name\tChr\tPosition\tS1.GType\tS1.B.Allele.Freq\tS1.Log.R.Ratio', 'rs1\t1\t100\tAB\t0.5\t0.1'])
  assert.deepEqual([dotted.reader.missing, dotted.rows.map((r) => [r.genotype, r.baf, r.log2R])], [[], [['AB', 0.5, 0.1]]])
  // Each refusal below is the same text through the streaming reader and the whole-file scan.
  const kind = (lines: string[]) => {
    const r = readLines(lines).reader
    assert.equal(r.format, null)
    assert.equal(unreadableLines(lines, new Set()), r.unreadable, 'one text on every surface')
    return r.unreadable ?? ''
  }
  // C4. A copy-number export whose comment block outruns 200 lines.
  const cn = [...Array.from({ length: 259 }, (_, i) => `#%c${i}=1`), 'ProbeSet\tChromosome\tPosition\tCNState\tLog2Ratio',
    'CN_473963\t1\t51586\t2\t-0.92']
  assert.match(kind(cn), /copy-number result export.*no allele channel/s)
  // C5. A Final Report without its allele columns is not a calls matrix of its channels.
  assert.match(kind(['[Header]', 'Num SNPs\t1', '[Data]', 'Sample ID\tSNP Name\tGC Score\tTheta\tR\tB Allele Freq\tLog R Ratio',
    'A01-E\t200006\t0.8273\t0.410\t2.254\t0.4592\t-0.0911']), /Final Report exported without its genotype columns/)
  // C6. Files named from their own bytes, as the real files of plan entry 4an begin.
  assert.match(kind(['IDAT\u0003\u0000\u0000\u0000']), /Illumina IDAT file/)
  assert.match(kind([';\u0001\u0000\u0000\u0000\u0002\u0000\u0000K\ufffd\u0000\u0000\u0000!affymetrix-calvin-multi-intensity']),
    /Affymetrix CEL file/)
  // Constructed: no CYCHP file is on disk. The Command Console header of an analysis result.
  assert.match(kind([';\u0001\u0000\u0000\u0000\u0001\u0000\u0000\u0001\u0000\u0000\u0000\u0000#affymetrix-multi-data-type-analysis']),
    /"affymetrix-multi-data-type-analysis", an analysis result \(the format of CHP, CNCHP and CYCHP files\)/)
  assert.match(kind(['A\u0000\u0000\u0000\u0001\u0000\u0000\u0000']), /Affymetrix CHP file/)
  assert.match(kind(['@\u0000\u0000\u0000\u0004\u0000\u0000\u0000']), /Affymetrix CEL file/)
  assert.match(kind(['ATF\t1.0', '32\t43', '"Type=GenePix Results 1.4"', '"Block"\t"Column"\t"Row"\t"Name"\t"ID"\t"X"\t"Y"\t"Dia."\t"F635 Median"',
    '1\t1\t1\t"1011658093"\t"RP11-94P9"\t1700\t6550\t110\t4689']),
    /GenePix Results file.*no allele channel/s)
  assert.equal(readLines(['ATF\t1.0', '"Type=Other"', '"a"\t"b"']).reader.unreadable, null, 'an ATF file of another kind: as before')
  console.log('rule C: SNPID, a sample-named genotype, dotted roles, a long comment block, channels not samples, files named by their bytes')
}

console.log('reader.check: ok')
