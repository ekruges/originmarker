/**
 * The reader layer on real arrays: every Axiom array of the gate's lists is read the old way
 * (ingest.headerMap on the first line that is not blank or a comment, then parseRow on each line
 * after it) and through web/src/reader.ts, and the two row lists must be equal, every field of
 * every row, with the same column map and no named drop. Other formats given with --other are
 * read whole and reported: format, samples, rows, drops by cause, missing columns, call rate.
 * Prints counts only, never a file or sample name.
 *
 * Run: node --experimental-strip-types audit/gate/reader-axiom.ts <list or jobs file>... [--other <file>...]
 */
import { readFileSync } from 'node:fs'
import { isDeepStrictEqual } from 'node:util'
import { gunzipSync } from 'node:zlib'
import { headerMap, parseRow, type ProbeRow } from '../../web/src/ingest.ts'
import { readLines } from '../../web/src/reader.ts'

const args = process.argv.slice(2)
const cut = args.indexOf('--other')
const lists = cut < 0 ? args : args.slice(0, cut)
const others = cut < 0 ? [] : args.slice(cut + 1)
const text = (p: string) => { const raw = readFileSync(p); return (p.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8') }

const paths = new Set<string>()
const ARRAY = /^\/\S+\.(probes|txt|csv)(\.gz)?$/
for (const l of lists) {
  for (const line of text(l).split('\n')) {
    // A field may name several arrays joined by ';'.
    const fields = line.startsWith('{')
      ? ['path', 'parent'].map((k) => JSON.parse(line)[k]).filter((v): v is string => typeof v === 'string')
      : line.split('\t')
    for (const f of fields) for (const x of f.split(';')) if (ARRAY.test(x.trim())) paths.add(x.trim())
  }
}

let same = 0, differ = 0, rows = 0
// The file's density, for the lengths written as a count of markers: autosomal rows, and rows per
// Mb of the autosomes the file covers, each tallied by value.
const autoRows = new Map<number, number>(), perMb = new Map<string, number>()
const AUTO = /^([1-9]|1\d|2[0-2])$/
for (const p of paths) {
  const lines = text(p).split('\n')
  let h = 0; while (!lines[h] || lines[h].startsWith('#')) h++
  const map = headerMap(lines[h])
  const old: ProbeRow[] = []
  if (map) for (let i = h + 1; i < lines.length; i++) { const r = parseRow(lines[i], map); if (r) old.push(r) }
  const { reader, rows: now } = readLines(lines)
  const ok = map !== null && reader.format === 'axiom' && isDeepStrictEqual(reader.map, map)
    && Object.keys(reader.dropped).length === 0 && isDeepStrictEqual(now, old)
  if (ok) same += 1; else differ += 1
  let n = 0
  const lo = new Map<string, number>(), hi = new Map<string, number>()
  for (const r of now) {
    if (!AUTO.test(r.chrom)) continue
    n += 1
    lo.set(r.chrom, Math.min(lo.get(r.chrom) ?? r.pos, r.pos)); hi.set(r.chrom, Math.max(hi.get(r.chrom) ?? r.pos, r.pos))
  }
  let span = 0
  for (const [c, a] of lo) span += (hi.get(c)! - a) / 1e6
  autoRows.set(n, (autoRows.get(n) ?? 0) + 1)
  const d = span ? (n / span).toFixed(3) : '0'
  perMb.set(d, (perMb.get(d) ?? 0) + 1)
  rows += old.length
}
console.log(`axiom arrays: ${paths.size}, rows ${rows}, equal ${same}, differ ${differ}`)
const top = (m: Map<unknown, number>) => [...m].sort((a, b) => b[1] - a[1]).slice(0, 15).map(([v, k]) => `${v}x${k}`).join(' ')
console.log(`autosomal rows: ${autoRows.size} distinct values: ${top(autoRows)}`)
console.log(`autosomal rows per Mb covered: ${perMb.size} distinct values: ${top(perMb)}`)

for (const p of others) {
  const { reader, rows: rs } = readLines(text(p).split('\n'))
  const called = rs.filter((r) => r.genotype !== 'NC').length
  console.log(JSON.stringify({
    format: reader.format, samples: reader.samples.length, rows: rs.length, dropped: reader.dropped,
    missing: reader.missing, callRate: rs.length ? +(called / rs.length).toFixed(4) : null,
    baf: rs.filter((r) => r.baf !== null).length, lrr: rs.filter((r) => r.log2R !== null).length,
  }))
}
if (differ) process.exit(1)
