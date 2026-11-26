/**
 * Which card pieces of a set of row records sit on the copy scans' window lattice, read from each
 * array's own rows: a piece whose start is the position of a marker whose index is a multiple of 600
 * and whose end that of a marker whose index is one less than a multiple of 600, on the chromosome's
 * autosomal rows in position order (segments.scanChromosome's windows). That is a piece printed on
 * the scan window that found it, its edges not placed, for records written before the card piece
 * carried `placed`. Output, one line per array: { path, r: [[chrom, start, end, onLattice]] }.
 *
 * Run: node --experimental-strip-types audit/truth/window_pieces.ts <records dir> <np list> <lab list>
 *      <h list> <out.jsonl>
 */
import { readFileSync, readdirSync, writeFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'

const ingest = await import(new URL('../../web/src/ingest.ts', import.meta.url).pathname)
const [dir, npList, labList, hList, out] = process.argv.slice(2)
const KINDS = new Set(['copy-loss', 'copy-gain', 'parental-absence'])
const AUTO = new Set(Array.from({ length: 22 }, (_, i) => String(i + 1)))
const pathOf = new Map<string, string>()
for (const [setup, f] of [['np', npList], ['lab', labList], ['h', hList]]) {
  for (const l of readFileSync(f, 'utf8').split('\n')) {
    const p = l.split('\t'); if (p.length >= 4) pathOf.set(`${setup}|${p[0]}|${p[3]}`, p[1])
  }
}
const want = new Map<string, Set<string>>()
for (const f of readdirSync(dir).filter((x) => x.endsWith('.jsonl') && !x.includes('crashed'))) {
  const setup = f.split('-')[0]
  for (const l of readFileSync(`${dir}/${f}`, 'utf8').split('\n')) {
    if (!l.startsWith('{')) continue
    const r = JSON.parse(l)
    const path = pathOf.get(`${setup}|${r.id}|${r.tag}`)
    if (!path || !r.card) continue
    for (const g of r.card.counted) {
      if (g.whole) continue
      for (const p of g.pieces) {
        if (!KINDS.has(p.kind)) continue
        if (!want.has(path)) want.set(path, new Set())
        want.get(path)!.add(JSON.stringify([String(g.chrom), p.start, p.end]))
      }
    }
  }
}
const text = (p: string) => { const raw = readFileSync(p); return (p.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8') }
const lines: string[] = []
for (const [path, qs] of want) {
  const rows = text(path).split('\n')
  let h = 0; while (!rows[h] || rows[h].startsWith('#')) h += 1
  const map = ingest.headerMap(rows[h])
  const by = new Map<string, number[]>()
  for (let i = h + 1; i < rows.length; i += 1) {
    const r = ingest.parseRow(rows[i], map); if (!r || !AUTO.has(r.chrom)) continue
    let a = by.get(r.chrom); if (!a) by.set(r.chrom, a = []); a.push(r.pos)
  }
  for (const a of by.values()) a.sort((x, y) => x - y)
  const at = (a: number[], bp: number) => a.flatMap((x, i) => (x === bp ? [i] : []))
  const r = [...qs].map((q) => {
    const [c, s, e] = JSON.parse(q)
    const a = by.get(c) ?? []
    return [c, s, e, at(a, s).some((i) => i % 600 === 0) && at(a, e).some((i) => i % 600 === 599)]
  })
  lines.push(JSON.stringify({ path, r }))
}
writeFileSync(out, `${lines.join('\n')}\n`)
