/**
 * BOTH DETECTORS, ON THE SAME ARRAY, AT THE SAME COORDINATES, IN ONE PASS.
 *
 * WHY ONE HARNESS AND NOT TWO. A regression between two detectors is only a regression if nothing
 * else differs. Run from two harnesses they would differ in the reader, the parent, the centring
 * and the null, and every disagreement would have to be argued about rather than read. Here the
 * shipped window scan and the cut ladder are both reached through one `scoreSample` call on one
 * collection of one array, so the only difference between the two columns is the detector.
 *
 * WHY STDIN. The corpus is on the host and node is in the container. The array is streamed in and
 * never lands on a second disk, and no output of this harness names a file: the caller passes a
 * tag, and a tag is a sheet row or the corpus's own anonymous index.
 *
 * STREAMED, NOT BUFFERED, and that is not a tidying. Read whole, one array is about 200 MB of text
 * and four of these at once took the host to no free memory and killed 21 of 45 cells mid-run. The
 * line reader below holds one line and one chunk.
 *
 * THE ORACLE COLUMN IS NEVER READ by either detector. Proved behaviourally by oracle.sh, which runs
 * this on an array and on the same array with the column blanked and differs the two outputs.
 *
 * Run:  <array text or gzip> | node --max-old-space-size=2800 --experimental-strip-types \
 *         audit/robles2/both.ts <tag> <reference.tsv|-> <coords>
 *
 * coords is `grid:<Mb>`, which reads a coordinate every <Mb> megabases of every autosome, or
 * `chrom:pos:label[,...]`. One JSON object per coordinate on stdout, plus one `kind: "cell"` line.
 */
import { createGunzip } from 'node:zlib'
import { readFileSync } from 'node:fs'

const W = new URL('../../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const { isGzip } = await import(`${W}fileLines.ts`)
const { AXIOM, useChip } = await import(`${W}platform.ts`)
const { parsePanel, panelThrough, FOUNDER_PANEL_PATH } = await import(`${W}answerKeys.ts`)
const { noParent, emptyCollected, collectRow, scoreSample } = await import(`${W}scoreSample.ts`)
const { parseReference } = await import(`${W}probeRef.ts`)
const { median } = await import(`${W}intensityNull.ts`)

const [tag, refPath, coordArg] = [process.argv[2], process.argv[3], process.argv[4]]
if (!tag || !refPath || !coordArg) throw new Error('usage: both.ts <tag> <reference.tsv|-> <coords>')

useChip(AXIOM)
const panel = panelThrough(
  parsePanel(readFileSync(new URL(`../../web/public/${FOUNDER_PANEL_PATH}`, import.meta.url).pathname, 'utf8')),
  AXIOM.PANEL_ID_MAP,
)

// --- the array, streamed off stdin ------------------------------------------------------------
/** One line at a time off a stream, holding one chunk and one partial line and nothing else. */
async function* lines(src: AsyncIterable<Buffer | string>): AsyncGenerator<string> {
  let tail = ''
  for await (const chunk of src) {
    const text = tail + chunk.toString('utf8')
    let at = 0
    for (;;) {
      const nl = text.indexOf('\n', at)
      if (nl < 0) break
      yield text.slice(at, nl)
      at = nl + 1
    }
    tail = text.slice(at)
  }
  if (tail) yield tail
}

// The magic bytes decide, never the name: 26 arrays of this corpus are plain text behind a .gz.
const head = Buffer.alloc(2)
let gz = false
{
  // One peek at the first chunk, pushed back by piping the whole of stdin through the same path.
  const it = process.stdin[Symbol.asyncIterator]()
  const first = await it.next()
  const buf = first.done ? Buffer.alloc(0) : Buffer.from(first.value as Buffer)
  buf.copy(head, 0, 0, Math.min(2, buf.length))
  gz = isGzip(head)
  var source: AsyncIterable<Buffer | string> = (async function* () {
    if (buf.length) yield buf
    for (;;) {
      const n = await it.next()
      if (n.done) return
      yield n.value as Buffer
    }
  })()
}
if (gz) {
  const un = createGunzip()
  const src = source
  void (async () => { for await (const c of src) un.write(c); un.end() })()
  source = un as unknown as AsyncIterable<Buffer>
}

type M = { chrom: string; pos: number; called: boolean; log2R: number | null; baf: number | null }
const pat = noParent()
const acc = emptyCollected(pat, null, panel as never)
const byChrom = new Map<string, unknown[]>()
const bafSums = ingest.emptyBafSums()
const builds = ingest.emptyBuildSums()
const xByChrom = new Map<string, M[]>()
const xNonPar: number[] = []
/** First and last marker position of each autosome, which is all a coordinate grid needs. */
const span = new Map<string, { lo: number; hi: number }>()
/** hg19 pseudoautosomal boundaries on chrX. Outside them chrX is one copy in a Y-bearing cell. */
const PAR1_END = 2_699_520
const PAR2_START = 154_931_044
let first = ''
let header: unknown = null
let rows = 0
for await (const line of lines(source)) {
  if (!header) { if (line && !line.startsWith('#')) header = ingest.headerMap(line); continue }
  const r = ingest.parseRow(line, header)
  if (!r) continue
  rows++
  if (!first) first = r.probesetId
  ingest.accumulate(r, byChrom)
  if (/^\d+$/.test(String(r.chrom))) {
    const e = span.get(String(r.chrom))
    if (!e) span.set(String(r.chrom), { lo: r.pos, hi: r.pos })
    else { if (r.pos < e.lo) e.lo = r.pos; if (r.pos > e.hi) e.hi = r.pos }
  }
  ingest.accumulateBaf(r, bafSums)
  ingest.accumulateBuild(r as never, builds)
  collectRow(r as never, pat as never, null, acc as never)
  if (String(r.chrom) === 'X') {
    // chrX is collected HERE and not through `collectRow`, which is autosomal by design. Nine of
    // the 75 readable hand calls and 149 of the 1,892 uncut control sites are on chrX, so dropping
    // it would drop an eighth of the population for a reason about this harness. It is handed to
    // the ladder as a chromosome to read and never as part of the reference.
    const a = xByChrom.get('X') ?? []
    a.push({ chrom: 'X', pos: r.pos, called: r.genotype !== 'NC', log2R: r.log2R, baf: r.baf })
    xByChrom.set('X', a)
    if (r.log2R !== null && r.pos > PAR1_END && r.pos < PAR2_START) xNonPar.push(r.log2R)
  }
}
if (!rows) throw new Error(`${tag}: no rows read`)
const profile = ingest.finishProfile(tag, byChrom, bafSums, first, builds)

// --- the coordinates --------------------------------------------------------------------------
type Coord = { chrom: string; pos: number; label: string }
const coords: Coord[] = []
if (coordArg.startsWith('grid:')) {
  const stepBp = Number(coordArg.slice(5)) * 1_000_000
  for (const [c, e] of [...span].sort((a, b) => Number(a[0]) - Number(b[0]))) {
    for (let p = e.lo + stepBp; p < e.hi; p += stepBp) coords.push({ chrom: c, pos: p, label: 'grid' })
  }
} else {
  for (const s of coordArg.split(',')) {
    const [c, p, label] = s.split(':')
    coords.push({ chrom: c.replace(/^chr/, ''), pos: Number(p), label: label ?? '' })
  }
}

const ref = refPath === '-' ? null : parseReference(readFileSync(refPath, 'utf8'))
const res = await scoreSample({
  acc, profile, pat, mat: null, soloRole: 'paternal', sibs: [], sampleName: tag, log: () => {},
  sites: coords.map((c) => ({ chrom: c.chrom, posBp: c.pos })),
  probeReference: ref ?? undefined,
  extraChroms: xByChrom.size ? xByChrom : undefined,
} as never) as never as {
  sites?: readonly Record<string, unknown>[]
  segments: readonly Record<string, unknown>[]
  chroms: readonly (Record<string, unknown> & { chrom?: string; aneuploidy?: string })[]
  zygosity?: string
}

const out: string[] = []
out.push(JSON.stringify({
  kind: 'cell', tag, rows, zygosity: res.zygosity ?? null,
  // The two claims scoreSample makes beside every dosage reading, so this harness shows whether
  // the product's own wiring produced them rather than only whether the modules can.
  uniparental: res.uniparental ?? null,
  uniparentalOrigin: res.uniparentalOrigin ?? null,
  arrayProfile: res.arrayProfile ?? null,
  segments: res.segments.length,
  wholeCalls: res.chroms.filter((c) => c.aneuploidy).length,
  referenced: ref !== null,
  xMedian: xNonPar.length ? median(xNonPar) : null,
}))

const band = (mb: number): string => (mb < 1 ? '0.5' : mb < 2 ? '1' : mb < 5 ? '2'
  : mb < 10 ? '5' : mb < 20 ? '10' : mb < 40 ? '20' : mb < 80 ? '40' : 'whole')

for (const [i, co] of coords.entries()) {
  const sr = res.sites?.[i] as {
    verdict: string; verdictKind: string; verdictScore: number | null
    cut: { readings: readonly Record<string, number | string | null>[] }
    copies: { copies: number; interval: number; z: number; says: string } | null
  } | undefined
  if (!sr) continue
  // EVERY RUNG, not the extreme alone. A single threshold on the extreme of the whole ladder is set
  // by the widest rungs, where the null's own tail reaches |z| 19 to 28 on this material, and a
  // small event can then never clear it whatever its own reading. Banding is done by the tally, so
  // the band rule can be changed without re-reading 41 GB of arrays.
  const r = sr.cut.readings.map((x) => ({
    b: band((((x.endBp as number) - (x.startBp as number)) / 1e6)),
    f: x.reference as string,
    s: (x.side as string) === 'upstream' ? 'u' : 'd',
    z: Number((x.z as number).toFixed(4)),
    h: x.shoulder === null ? null : Number((x.shoulder as number).toFixed(4)),
    m: x.markers as number,
    t: (x.standardiser as string) === 'sliding-null' ? 'n' : 'm',
  }))
  // THE SHIPPED SCAN'S OWN DETECTION, read off its segments rather than off its site verdict.
  //
  // WHY NOT THE VERDICT. With one parental array the site verdict refuses every site outright:
  // `rate === null` and it answers "the rate a lost copy reads cannot be measured from one parental
  // array". This corpus has no parent for the hand-called rows at all, so the verdict's recall here
  // is 0 of everything by construction and would say nothing about the scan. The scan still ran and
  // still called segments, and a called segment covering the site IS the shipped detection. This is
  // the kinder reading of the two and it is the one used for every comparison below.
  const covering = res.segments.filter((g) => g.chrom === co.chrom
    && (g.startBp as number) <= co.pos && (g.endBp as number) >= co.pos)
  const whole = res.chroms.find((c) => c.chrom === co.chrom)?.aneuploidy ?? null
  const coveredScore = covering.length
    ? Math.max(...covering.map((g) => g.score as number)) : null
  out.push(JSON.stringify({
    kind: 'site', tag, chrom: co.chrom, pos: co.pos, label: co.label,
    shippedKind: sr.verdictKind, shippedScore: sr.verdictScore,
    // Three ways the shipped scan can have found something here, kept apart rather than pooled.
    covered: covering.length, coveredScore,
    coveredKinds: covering.map((g) => g.kind as string).join('+') || null,
    wholeCall: whole,
    copies: sr.copies?.copies ?? null, interval: sr.copies?.interval ?? null,
    says: sr.copies?.says ?? null,
    r,
  }))
}
process.stdout.write(`${out.join('\n')}\n`)
