/**
 * The conversion layer, run against real published files.
 *
 * Run: node --experimental-strip-types audit/formats-real.ts <file>... [--marker-map F]
 *      node --experimental-strip-types audit/formats-real.ts --plink <file> <file> [<file>]
 *
 * The self-checks beside each reader prove the conversion on tables this repository writes itself,
 * which is the only way to hold a reader to a table row for row. They cannot show that the shapes
 * written here are the shapes the world publishes. This does: it streams a real file through the
 * shipped reader and reports what came out, so the numbers in a report are measured rather than
 * asserted. The bars these numbers are read against were written first, in
 * web/src/FMT-UNIVERSAL-rule.md.
 *
 * Streaming, one line at a time, because the published intensity files run to hundreds of megabytes
 * compressed and no row is kept after it is counted.
 */
import { createHash } from 'node:crypto'
import { createReadStream, readFileSync } from 'node:fs'
import { basename } from 'node:path'
import { createInterface } from 'node:readline'
import { createGunzip } from 'node:zlib'
import { accumulateBuild, buildVerdict, emptyBuildSums, idPrefixOf } from '../web/src/ingest.ts'
import { FORMAT_NAME, lineReader, manySamples } from '../web/src/reader.ts'
import { plinkRows } from '../web/src/plink.ts'
import { parseMarkerMap, type MarkerMap } from '../web/src/platform.ts'

const argv = process.argv.slice(2)
const mapAt = argv.indexOf('--marker-map')
const markers: MarkerMap | undefined = mapAt >= 0 ? parseMarkerMap(readFileSync(argv[mapAt + 1], 'utf8')) : undefined
const plink = argv.includes('--plink')
// A digest over the fields of every row, for the first bar of the rule file: a format the layer
// already read must read identically after a change, and on a real file of hundreds of thousands of
// markers one number is the only practical way to say so.
const digest = argv.includes('--digest')
const files = argv.filter((a, i) => !a.startsWith('--') && i !== mapAt + 1)

const int = (n: number) => n.toLocaleString('en-US')
const pct = (a: number, b: number) => (b ? `${((100 * a) / b).toFixed(2)}%` : 'n/a')

if (markers) console.log(`marker map: ${int(markers.size)} markers`)

if (plink) {
  const r = plinkRows(files.map((f) => new Uint8Array(readFileSync(f))))
  if (!r) { console.log('not a plink fileset'); process.exit(1) }
  const chroms = new Set(r.rows.map((x) => x.chrom))
  const gt = { AA: 0, AB: 0, BB: 0, NC: 0 } as Record<string, number>
  for (const x of r.rows) gt[x.genotype] += 1
  const builds = emptyBuildSums()
  for (const x of r.rows) accumulateBuild(x, builds)
  console.log(`\n${files.map((f) => basename(f)).join(' + ')}`)
  console.log(`  format          ${FORMAT_NAME[r.format]}`)
  console.log(`  samples         ${int(r.samples.length)}`)
  console.log(`  rows            ${int(r.rows.length)}`)
  console.log(`  chromosomes     ${chroms.size} (${[...chroms].slice(0, 26).join(' ')})`)
  console.log(`  genotypes       AA ${int(gt.AA)}  AB ${int(gt.AB)}  BB ${int(gt.BB)}  NC ${int(gt.NC)}`)
  console.log(`  intensity       log ratio ${r.rows.some((x) => x.log2R !== null) ? 'PRESENT' : 'absent'}, `
    + `allele fraction ${r.rows.some((x) => x.baf !== null) ? 'PRESENT' : 'absent'}`)
  console.log(`  named missing   ${r.missing.join(' | ')}`)
  console.log(`  build           ${buildVerdict(builds).note}`)
  for (const [k, v] of Object.entries(r.dropped)) console.log(`  dropped         ${int(v)}  ${k}`)
  process.exit(0)
}

for (const path of files) {
  const reader = lineReader(markers)
  const builds = emptyBuildSums()
  const byChrom = new Map<string, number>()
  let rows = 0, lrr = 0, baf = 0, x = 0, y = 0, unreadable = 0, firstId = ''
  const h = createHash('sha256')
  const gt: Record<string, number> = { AA: 0, AB: 0, BB: 0, NC: 0 }
  const stream = path.endsWith('.gz')
    ? createReadStream(path).pipe(createGunzip())
    : createReadStream(path)
  // A truncated download ends mid-member; the rows read before that point are still rows.
  stream.on('error', (e: Error) => console.log(`  (stream ended: ${e.message})`))
  for await (const line of createInterface({ input: stream, crlfDelay: Infinity })) {
    const r = reader.push(line)
    if (!r) continue
    rows += 1
    if (!firstId) firstId = r.probesetId
    byChrom.set(r.chrom, (byChrom.get(r.chrom) ?? 0) + 1)
    if (r.log2R !== null) lrr += 1
    if (r.baf !== null) baf += 1
    if (r.x !== null && r.x !== undefined) x += 1
    if (r.y !== null && r.y !== undefined) y += 1
    if (r.unreadableGenotype) unreadable += 1
    gt[r.genotype] += 1
    accumulateBuild(r, builds)
    if (digest) {
      h.update(`${[r.probesetId, r.chrom, r.pos, r.log2R, r.baf, r.copyNumber, r.genotype,
        r.bestProbeset, r.unreadableGenotype, r.rawGenotype,
        r.alleles?.join('') ?? '', r.quality ?? ''].join('|')}\n`)
    }
  }
  const chroms = [...byChrom.keys()].sort()
  console.log(`\n${basename(path)}`)
  console.log(`  format          ${reader.format ? FORMAT_NAME[reader.format] : 'NOT RECOGNISED'} (${reader.format})`)
  console.log(`  refusal         ${reader.refusal ?? manySamples(reader) ?? 'none'}`)
  console.log(`  samples         ${int(reader.samples.length)}`)
  console.log(`  rows            ${int(rows)}`)
  console.log(`  marker ids      like "${firstId}" (prefix ${idPrefixOf(firstId)})`)
  console.log(`  chromosomes     ${chroms.length}  ${chroms.join(' ')}`)
  console.log(`  genotypes       AA ${int(gt.AA)}  AB ${int(gt.AB)}  BB ${int(gt.BB)}  NC ${int(gt.NC)}  unreadable ${int(unreadable)}`)
  console.log(`  log ratio       ${lrr ? `${int(lrr)} rows (${pct(lrr, rows)})` : 'ABSENT on every row'}`)
  console.log(`  allele fraction ${baf ? `${int(baf)} rows (${pct(baf, rows)})` : 'ABSENT on every row'}`)
  console.log(`  raw A, raw B    ${x ? `${int(x)}, ${int(y)} rows` : 'absent'}`)
  console.log(`  named missing   ${[...reader.missing].join(' | ') || 'nothing'}`)
  console.log(`  build declared  ${reader.declared ? `${reader.declared.text} -> ${reader.declared.build}` : 'the file states none'}`)
  console.log(`  build detected  ${buildVerdict(builds).note}`)
  if (digest) console.log(`  row digest      ${h.digest('hex')}`)
  for (const [k, v] of Object.entries(reader.dropped)) console.log(`  dropped         ${int(v)}  ${k}`)
}
