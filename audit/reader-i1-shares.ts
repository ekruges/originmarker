// The two shares of rule I1 (web/src/READER-I1-2026-12-11-rule.md, section 4), measured over the
// clean public arrays with the reader as built and no refusal wired. One line per file, then the
// largest share of each count over all of them.
// Run: node --experimental-strip-types audit/reader-i1-shares.ts <file>...
import { createHash } from 'node:crypto'
import { readFileSync } from 'node:fs'
import { basename } from 'node:path'
import { gunzipSync } from 'node:zlib'
import { lineReader } from '../web/src/reader.ts'

const cols = ['conflicting/ids', 'equal/rows', 'unknownGenotype/rows', 'outsideChrom/rows', 'unknownSignal/rows']
const max = cols.map(() => 0)
console.log(['file', 'sha256', 'format', 'rows', 'ids', ...cols].join('\t'))
for (const path of process.argv.slice(2)) {
  const raw = readFileSync(path)
  const sha = createHash('sha256').update(raw).digest('hex')
  const r = lineReader()
  for (const l of (path.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8').split('\n')) r.push(l)
  const c = r.counts
  const sum = (o: Record<string, number>, keys?: string[]) =>
    Object.entries(o).filter(([k]) => !keys || keys.includes(k)).reduce((a, [, v]) => a + v, 0)
  const shares = [c.conflicting / c.ids, c.equal / c.rows, (c.unknown.genotype ?? 0) / c.rows,
    sum(c.outside) / c.rows, sum(c.unknown, ['baf', 'log2r', 'copy_number']) / c.rows]
  shares.forEach((s, i) => { max[i] = Math.max(max[i], s) })
  console.log([basename(path), sha, r.format, c.rows, c.ids, ...shares].join('\t'))
}
console.log(['MAX', '', '', '', '', ...max].join('\t'))
