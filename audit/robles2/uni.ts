/**
 * The uniparental claim on one array, streamed from stdin. Run:
 *   zcat array.probes.gz | node --experimental-strip-types audit/robles2/uni.ts <tag>
 *
 * One claim per array and nothing else: the two allele channels of uniparental.ts over the
 * autosomes, plus whether a Y is present, which is the only thing that orients the claim. No parent
 * is named and none can be, so none is printed.
 */
import { createGunzip } from 'node:zlib'
import { Readable } from 'node:stream'
import { parseRow, headerMap } from '../../web/src/ingest.ts'
import { accumulateUni, emptyUni, readUniparental, whichParent } from '../../web/src/uniparental.ts'
import { accumulateSex, emptySex, sexCall } from '../../web/src/sexing.ts'

async function* lines(src: AsyncIterable<Buffer | string>): AsyncGenerator<string> {
  let tail = ''
  for await (const chunk of src) {
    const s = tail + chunk.toString('latin1')
    const parts = s.split('\n')
    tail = parts.pop() ?? ''
    for (const p of parts) yield p
  }
  if (tail) yield tail
}

const tag = process.argv[2] ?? 'cell'

/** Gzip by its magic bytes and never by the file name: arrays of this corpus lie about both. */
async function source(): Promise<AsyncIterable<Buffer | string>> {
  const first: Buffer = await new Promise((res) => {
    process.stdin.once('readable', () => res(process.stdin.read(2) ?? Buffer.alloc(0)))
    process.stdin.once('end', () => res(Buffer.alloc(0)))
  })
  const joined = Readable.from((async function* () {
    if (first.length) yield first
    for await (const c of process.stdin) yield c as Buffer
  })())
  return first.length >= 2 && first[0] === 0x1f && first[1] === 0x8b ? joined.pipe(createGunzip()) : joined
}

const uni = emptyUni()
const sex = emptySex()
let map: ReturnType<typeof headerMap> | null = null
let rows = 0

for await (const line of await lines(await source())) {
  if (!line) continue
  if (!map) { map = headerMap(line); continue }
  const r = parseRow(line, map)
  if (!r) continue
  rows++
  accumulateUni(r, uni)
  accumulateSex(r, sex)
}

const r = readUniparental(uni)
const s = sexCall(sex)
const yPresent = s.yBearing
console.log(JSON.stringify({
  tag,
  rows,
  band: r.band,
  het: r.het,
  lmaxSk: r.lmaxSk,
  lmax: r.lmax,
  windows: r.windows,
  markers: r.markers,
  uniparental: r.uniparental,
  channel: r.channel,
  yPresent,
  yWhy: s.why ?? null,
  // The orientation sentence, so the scorer can assert no parent is ever named in it.
  says: whichParent(r.uniparental, yPresent),
}))
