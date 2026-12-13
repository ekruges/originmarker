#!/usr/bin/env -S node --experimental-strip-types
/**
 * OriginMarker on the command line.
 *
 * The browser tool is deliberately a mindless drag and drop: it infers what it can and refuses
 * what it cannot, and it does not offer you a knob whose correct setting you would have to know.
 * This is the other end of that. Every constant the modules use is exposed here as a flag, the
 * intermediate quantities are printable, and the batch commands take a directory rather than a
 * gesture. It is for the person who already knows what they are changing and why.
 *
 * IT IS THE SAME CODE. Every command imports the module the web tool runs, so nothing here can
 * drift from what the app does or skip a guard the app applies. The one thing this adds is the
 * ability to move a threshold, and every command that has been moved off its shipped default
 * says so in its own output, because a number produced under a changed constant is not
 * comparable with one produced under the shipped configuration.
 *
 *   om stage      <array>                  what material an array is, and the dropout it implies
 *   om origin     <parent> <sample>        which parent's copy is missing, per region
 *                 [--other <array>]       the other parent, which puts every event on the
 *                                         reliable direction rather than half of them
 *   om link       <parent> <sample>...     first-degree, sibling, duplicate, or unrelated
 *   om father     <sample>... --candidates <a,b,...>
 *                                         which candidate is the father of these samples
 *   om cohort     <dir> --ref <array>      origin for every confirmed child in a directory
 *   om census     <dir>                    haploid products per group, for reconstruction
 *   om reconstruct <product>...            a parent's genotypes from that parent's haploid cells
 *   om enrich     <regions.tsv> --track    positional enrichment, marker-matched null
 *   om constants                           every tunable, its shipped value and its provenance
 *
 * Run any command with --help for its own flags, or --json for machine-readable output.
 */
import { readFileSync, writeFileSync, readdirSync, statSync, existsSync, openSync, readSync, closeSync } from 'node:fs'
import { join, basename, dirname } from 'node:path'
import { constants as zlibConst, createGunzip, gunzipSync } from 'node:zlib'

const W = new URL('../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const reader = await import(`${W}reader.ts`)
const parentage = await import(`${W}parentage.ts`)
const stageMod = await import(`${W}stage.ts`)
const oneParent = await import(`${W}oneParentOrigin.ts`)
const uniparental = await import(`${W}uniparentalOrigin.ts`)
const obligate = await import(`${W}obligateHet.ts`)
const segments = await import(`${W}segments.ts`)
const inferredRef = await import(`${W}inferredReference.ts`)
const inferredArray = await import(`${W}inferredArray.ts`)
const answerKeys = await import(`${W}answerKeys.ts`)
const features = await import(`${W}features.ts`)
const dosage = await import(`${W}dosageOrigin.ts`)
const post = await import(`${W}originPosterior.ts`)
const tax = await import(`${W}abnormalities.ts`)
const score = await import(`${W}scoreSample.ts`)
const defects = await import(`${W}defects.ts`)
// ONE IMPLEMENTATION. These lived in this file and nowhere else, so the browser could not tell
// a parent from a sibling. Moved to web/src so both surfaces run the same measurement.
const rel = await import(`${W}relatedness.ts`)
const parentSanity = await import(`${W}parentSanity.ts`)
const findParent = await import(`${W}findParent.ts`) as typeof import('../web/src/findParent.ts')
const platform = await import(`${W}platform.ts`) as typeof import('../web/src/platform.ts')
// The page's own file reading: the head it reads, the formats it places through a marker map, and the
// words it refuses with, so the two surfaces read and refuse a file alike.
const dropped = await import(`${W}dropped.ts`) as typeof import('../web/src/dropped.ts')
const fileLines = await import(`${W}fileLines.ts`) as typeof import('../web/src/fileLines.ts')
const { oppositeHom, windowedIbs0, secondParent, relate, REL,
  IBD0_SPREAD_MIN, IBD0_FLOOR_MAX } = rel as never as typeof import('../web/src/relatedness.ts')

type AB = 'AA' | 'AB' | 'BB' | 'NC'

// ------------------------------------------------------------------ argument parsing

interface Args {
  cmd: string
  positional: string[]
  flags: Map<string, string>
  bools: Set<string>
}

function parseArgs(argv: string[]): Args {
  const flags = new Map<string, string>()
  const bools = new Set<string>()
  const positional: string[] = []
  const cmd = argv[0] && !argv[0].startsWith('-') ? argv[0] : 'help'
  for (let i = cmd === 'help' ? 0 : 1; i < argv.length; i += 1) {
    const a = argv[i]
    if (!a.startsWith('--')) { positional.push(a); continue }
    const eq = a.indexOf('=')
    if (eq > 0) { flags.set(a.slice(2, eq), a.slice(eq + 1)); continue }
    const next = argv[i + 1]
    if (next && !next.startsWith('--')) { flags.set(a.slice(2), next); i += 1 } else bools.add(a.slice(2))
  }
  return { cmd, positional, flags, bools }
}

const args = parseArgs(process.argv.slice(2))
const JSON_OUT = args.bools.has('json')

/** A numeric flag, with the shipped default. Every override is recorded so output can say so. */
const overrides: { name: string, from: number, to: number }[] = []
function num(name: string, shipped: number): number {
  const raw = args.flags.get(name)
  if (raw === undefined) return shipped
  const v = Number(raw)
  if (!Number.isFinite(v)) die(`--${name} needs a number, got ${raw}`)
  if (v !== shipped) overrides.push({ name, from: shipped, to: v })
  return v
}

function die(msg: string): never {
  process.stderr.write(`om: ${msg}\n`)
  process.exit(2)
}

/**
 * The chip profile a run that read an array read it with: its name, how many of its constants are
 * not validated on it, and its bulk heterozygosity (CHIP-ROUTE-2026-12-11-rule.md R2). A run used to
 * be able to read a file with another chip's profile and say nothing of which.
 */
const chipStated = () => (chipOf.length ? {
  name: platform.CHIP.NAME,
  notValidated: platform.CHIP.NOT_VALIDATED.length,
  bulkHeterozygosity: platform.CHIP.BULK_HETEROZYGOSITY,
} : null)

function out(obj: unknown, text: () => void): void {
  const chip = chipStated()
  if (JSON_OUT) {
    process.stdout.write(`${JSON.stringify({
      ...(obj as object), ...(chip ? { chip } : {}), ...(overrides.length ? { tuning: overrides } : {}),
    }, null, 1)}\n`)
  } else {
    text()
    if (overrides.length) {
      process.stdout.write('\nNOT THE SHIPPED CONFIGURATION. '
        + `${overrides.map((o) => `${o.name} ${o.from} -> ${o.to}`).join(', ')}. `
        + 'Numbers produced under a changed constant are not comparable with numbers produced '
        + 'under the defaults, and the validation figures in the audit do not apply to them.\n')
    }
    if (chip) {
      process.stdout.write(`\nChip profile: ${chip.name}; ${chip.notValidated
        ? `${chip.notValidated} of its constants not validated on it` : 'every constant measured on it'}; `
        + `bulk heterozygosity ${pct(chip.bulkHeterozygosity)}`
        + `${platform.validated('BULK_HETEROZYGOSITY') ? '' : ', given with the run'}.\n`)
    }
  }
}

// ------------------------------------------------------------------ loading

interface Loaded {
  id: string
  gt: Map<string, AB>
  pos: Map<string, { chrom: string, pos: number }>
  /** B-allele frequency per marker. Read whether or not a genotype was emitted, which is the
   *  whole reason the dosage channel survives a collapsed call rate. */
  baf: Map<string, number>
  cnByChrom: Map<string, { chrom: string, pos: number, called: boolean, log2R: number | null }[]>
  probeAt: Map<string, string>
  /** Called chromosome X genotypes, kept apart so nothing autosomal reads them. */
  xGt: Map<string, string>
  rows: number
  profile: ReturnType<typeof ingest.finishProfile>
}

/**
 * Read one array through the shipped ingest.
 *
 * `stride` subsamples for screening only. It is exposed because a linkage rate over 100,000
 * markers has a standard error under 0.001 against boundaries of 0.02 and 0.105, so a full read
 * buys nothing there and costs eight times as much. Anything reported, rather than screened, is
 * read at stride 1.
 */
function load(path: string, stride = 1, full = true): Loaded {
  const all = readArray(path)

  const gt = new Map<string, AB>()
  const pos = new Map<string, { chrom: string, pos: number }>()
  const baf = new Map<string, number>()
  const cnByChrom = new Map<string, Loaded['cnByChrom'] extends Map<string, infer V> ? V : never>()
  const probeAt = new Map<string, string>()
  const xGt = new Map<string, string>()
  const byChrom = new Map()
  const bafSums = ingest.emptyBafSums()
  let first = ''
  let rows = 0

  for (let i = 0; i < all.length; i += stride) {
    const r = all[i]
    rows += 1
    if (!first) first = r.probesetId
    ingest.accumulate(r as never, byChrom as never)
    ingest.accumulateBaf(r as never, bafSums as never)
    if (r.chrom === 'X' && r.genotype !== 'NC') xGt.set(r.probesetId, r.genotype)
    if (!parentage.isAutosome(r.chrom)) continue
    if (r.genotype !== 'NC') gt.set(r.probesetId, r.genotype as AB)
    if (!full) continue
    // Position and dosage are kept for EVERY marker, called or not. A no-call still has an
    // intensity reading, and on a collapsed chromosome those are the only readings left.
    pos.set(r.probesetId, { chrom: r.chrom, pos: r.pos })
    if (r.baf !== null && Number.isFinite(r.baf)) baf.set(r.probesetId, r.baf)
    const cn = cnByChrom.get(r.chrom) ?? []
    cn.push({ chrom: r.chrom, pos: r.pos, called: r.genotype !== 'NC', log2R: r.log2R })
    cnByChrom.set(r.chrom, cn as never)
    probeAt.set(`${r.chrom}:${r.pos}`, r.probesetId)
  }
  const id = basename(path).replace(/_\d+\.CEL\.probes$/, '')
    .replace(/\.(probes|CEL\.txt\.gz|CEL\.txt|csv\.gz|txt\.gz)$/, '')
    .replace(/^(GSM\d+)_.*$/, '$1')
  return {
    id, gt, pos, baf, cnByChrom, probeAt, xGt, rows,
    profile: ingest.finishProfile(id, byChrom as never, bafSums as never, first),
  }
}

function arraysUnder(dir: string, rel = ''): string[] {
  const outp: string[] = []
  for (const e of readdirSync(join(dir, rel)).sort()) {
    const r = rel ? join(rel, e) : e
    if (statSync(join(dir, r)).isDirectory()) outp.push(...arraysUnder(dir, r))
    else if (/\.(probes|probes\.gz|CEL\.txt\.gz|txt\.gz)$/.test(e)) outp.push(r)
  }
  return outp
}

const pct = (x: number, d = 1): string => (Number.isFinite(x) ? `${(100 * x).toFixed(d)}%` : 'n/a')

// ------------------------------------------------------------------ shared pieces

/** Which parent a verdict names. The module's exhaustive mapping, never a local re-spelling. */
const parentNamed = (verdict: string, loaded: 'paternal' | 'maternal'): string | null =>
  (defects.parentNamed as (v: string, l: string) => string | null)(verdict, loaded)

/**
 * Stage thresholds as flags.
 *
 * Every constant the modules use is a flag here, and a number produced under a changed constant is
 * not comparable with one produced under the shipped configuration, so every command that has been
 * moved off a default says so in its own output.
 */
const stageOpts = () => ({
  maxDiploidHet: num('max-diploid-het', stageMod.MAX_DIPLOID_HET),
  haploidMaxHet: num('haploid-max-het', stageMod.HAPLOID_MAX_HET),
  // THE SHIPPED VALUE IS NOT AN ANSWER ON A CHIP IT WAS NOT MEASURED ON. Every other constant here
  // is a threshold, so the shipped figure is a defensible default on any chip. This one is a
  // measured property of which variants the chip carries, and passing it where it was not measured
  // does not widen an interval, it moves the answer: see web/src/platform.ts on foreignChip. So
  // where the chip does not have it, nothing is passed and stage.ts infers no stage, unless the
  // flag supplies a figure measured on this chip. A chip that has it is unaffected, which keeps
  // every score on the proven chip identical.
  bulkHeterozygosity: !args.flags.has('bulk-heterozygosity')
      && !platform.validated('BULK_HETEROZYGOSITY')
    ? undefined
    : num('bulk-heterozygosity', stageMod.BULK_HETEROZYGOSITY),
  bandDiploidCertain: num('band-diploid-certain', stageMod.BAND_DIPLOID_CERTAIN),
  bulkMaxBafSd: num('bulk-max-baf-sd', stageMod.BULK_MAX_BAF_SD),
})


/** One array's marker rows, as the shipped ingest parses them. */
function readRows(path: string) {
  const all = readArray(path)
  return function* () { yield* all }
}

/**
 * A gzip stream inflated synchronously, a chunk at a time; `end` says whether the stream was whole.
 *
 * ponytail: Node has no public synchronous streaming inflate, and `_processChunk` closes its handle
 * after one chunk. This drives the native handle as zlib.js's own processChunkSync does
 * (`_handle.writeSync`, `_writeState`), without the close. Ceiling: Node internals, which
 * cli/om.check.ts reads a gzipped array through on every run; the upgrade is an async reader.
 */
function inflater() {
  const z = createGunzip() as unknown as {
    _handle: { writeSync(flush: number, i: Uint8Array, io: number, il: number, o: Buffer, oo: number, ol: number): void } | null
    _writeState: Uint32Array
    on(e: 'error', f: () => void): void
  }
  z.on('error', () => {})
  const out = Buffer.allocUnsafe(1 << 16)
  const run = (chunk: Uint8Array, flush: number): Buffer[] => {
    const parts: Buffer[] = []
    let inOff = 0, inLen = chunk.byteLength
    for (;;) {
      // A damaged stream destroys the engine, which takes the handle with it.
      if (!z._handle) throw new Error('damaged')
      z._handle.writeSync(flush, chunk, inOff, inLen, out, 0, out.length)
      if (!z._handle) throw new Error('damaged')
      const [outLeft, inLeft] = z._writeState
      if (outLeft < out.length) parts.push(Buffer.from(out.subarray(0, out.length - outLeft)))
      inOff += inLen - inLeft; inLen = inLeft
      if (outLeft > 0) return parts
    }
  }
  return {
    push: (chunk: Uint8Array) => run(chunk, zlibConst.Z_NO_FLUSH),
    /** What the stream still holds; throws where it ends before its gzip trailer. */
    end: () => run(new Uint8Array(0), zlibConst.Z_FINISH),
  }
}

/**
 * A file read the way the page reads one (fileLines.eachLine, dropped.headRead): its head, the first
 * dropped.HEAD_BYTES of it inflated where its BYTES are gzip, then every line in one pass, inflated
 * as it streams and never held whole (CHIP-ROUTE-2026-12-11-rule.md R4). One pass, so a pipe reads.
 * Holding the file as one string crashed on a table over 536,870,888 characters unpacked.
 */
function streamFile(path: string) {
  const fd = openSync(path, 'r')
  const head0 = Buffer.alloc(dropped.HEAD_BYTES)
  let got = 0
  for (let n = -1; n !== 0 && got < head0.length;) got += (n = readSync(fd, head0, got, head0.length - got, null))
  const raw0 = head0.subarray(0, got)
  const gz = fileLines.isGzip(raw0)
  const head = gz ? gunzipSync(raw0, { finishFlush: zlibConst.Z_SYNC_FLUSH }) : raw0
  return {
    head: new Uint8Array(head),
    /** The head's lines, without the half line a head cut out of a longer file ends on. */
    headLines() {
      const l = new TextDecoder().decode(head).split('\n')
      return got === dropped.HEAD_BYTES ? l.slice(0, -1) : l
    },
    * lines(): Generator<string> {
      const z = gz ? inflater() : null
      const inflate = (f: () => Buffer[]): Buffer[] => {
        try { return f() } catch {
          return die(`${path}: Not scored: its gzip stream is damaged or cut short, so the file cannot be read whole.`)
        }
      }
      // EACH LINE DECODED FROM ITS OWN BYTES (STREAM-FIX-2026-12-11-rule.md R2). A line sliced out of
      // a decoded block keeps the whole block alive while any piece of it is kept: on a wide table the
      // reader then held 472 MB where it read 39 MB. No multibyte UTF-8 character holds the newline
      // byte, so the bytes split where the text does. A leading byte-order mark is dropped, as
      // TextDecoder drops it.
      const buf = Buffer.alloc(1 << 20)
      let carry = Buffer.alloc(0)
      let first = true
      const text = (b: Buffer, s: number, e: number): string => {
        const t = b.toString('utf8', s, e)
        if (!first) return t
        first = false
        return t.charCodeAt(0) === 0xfeff ? t.slice(1) : t
      }
      function* cut(b: Buffer): Generator<string> {
        const all = carry.length ? Buffer.concat([carry, b]) : b
        let s = 0
        for (let i = all.indexOf(10); i >= 0; s = i + 1, i = all.indexOf(10, s)) yield text(all, s, i)
        carry = Buffer.from(all.subarray(s))
      }
      try {
        for (let chunk: Buffer | null = raw0; chunk;) {
          for (const b of z ? inflate(() => z.push(chunk!)) : [chunk]) yield* cut(b)
          const n = readSync(fd, buf, 0, buf.length, null)
          chunk = n ? buf.subarray(0, n) : null
        }
      } finally { closeSync(fd) }
      if (z) for (const b of inflate(z.end)) yield* cut(b)
      // The last line, where the file does not end on a newline.
      const last = carry.length ? text(carry, 0, carry.length) : ''
      if (last) yield last
    },
  }
}

/** A file's text, inflated where its bytes are gzip (fileLines.isGzip), whatever its name (R5). */
function textOf(path: string): string {
  const raw = readFileSync(path)
  return (fileLines.isGzip(raw) ? gunzipSync(raw) : raw).toString('utf8')
}

/** The run chip's shipped marker map, read off disk from the file the page fetches; null if none. */
const shippedMaps = new Map<string, platform.MarkerMap | null>()
function shippedMap(): platform.MarkerMap | null {
  const rel = platform.CHIP.MARKER_MAP_PATH
  if (!rel) return null
  if (!shippedMaps.has(rel)) {
    const path = join(dirname(W.replace(/\/$/, '')), 'public', rel)
    shippedMaps.set(rel, existsSync(path) ? platform.parseMarkerMap(textOf(path)) : null)
  }
  return shippedMaps.get(rel)!
}

/**
 * Every row of one array through the reader layer (web/src/reader.ts), refused unless it is one
 * sample from the proven chip.
 *
 * AS THE PAGE READS IT (dropped.asSamples). A format carrying no position whose head names more than
 * one sample is refused from the head; with no `--marker-map`, such a format is placed through the
 * run chip's shipped map, the one the page fetches (R6). A file its head names (platform.fileKind) is
 * refused from the head with the words its whole read gives (STREAM-FIX R3). Every other file
 * streams to its end and is refused after, as the page refuses it.
 */
function readArray(path: string) {
  const file = streamFile(path)
  // A format that is more than one file is read as a set, from the files beside the one named.
  if (reader.filesetPart(file.head)) return readFileset(path)
  const head = reader.lineReader()
  const headLines = file.headLines()
  for (const l of headLines) head.push(l)
  // A file its first lines already name (IDAT, CEL, CHP, GenePix, CN5, a Final Report without
  // alleles) is refused here with the words the whole read gives, not after a read of hours
  // (STREAM-FIX-2026-12-11-rule.md R3). A head the reader reads is not looked at.
  if (!head.format) {
    const sniff = platform.unreadableTally(null)
    for (const l of headLines) sniff.push(l)
    const kind = sniff.kind()
    if (kind) die(`${path}: ${kind}`)
  }
  const positionless = head.format !== null && dropped.POSITIONLESS.has(head.format)
  const headMany = positionless ? reader.manySamples(head) : null
  if (headMany) die(`${path}: ${headMany}`)
  const given = otherChip()?.markers
  const markers = given ?? (positionless ? shippedMap() : undefined)
  if (positionless && !markers) die(dropped.noMapText(path, head.format!))
  const rd = reader.lineReader(markers ?? undefined)
  const rows: ReturnType<typeof reader.readLines>['rows'] = []
  const unreadable = platform.unreadableTally(shippedKnown())
  for (const l of file.lines()) {
    if (!rd.format) unreadable.push(l)
    const r = rd.push(l)
    if (r) rows.push(r)
  }
  if (!rd.format) die(`${path}: ${unreadable.text()}`)
  if (rd.refusal) die(`${path}: ${rd.refusal}`)
  const many = reader.manySamples(rd)
  if (many) die(`${path}: ${many}`)
  // What the reader did to the file (rule I1), said as it is read; nothing for a clean file.
  for (const s of rd.said) process.stderr.write(`om: ${path}: ${s}\n`)
  // An id written again with different values is left out whole, its first row too, as
  // reader.readLines leaves it (reader rule I1 R4; STREAM-FIX-2026-12-11-rule.md R1).
  const kept = rd.conflicting.size ? rows.filter((r) => !rd.conflicting.has(r.probesetId)) : rows
  if (positionless && !given && !kept.length) {
    die(dropped.nonePlacedText(path, rd.format, Object.values(rd.dropped as Record<string, number>).reduce((a, b) => a + b, 0)))
  }
  provenChip(path, kept, rd.missing)
  return kept
}

/**
 * A fileset, which is three files or two rather than one.
 *
 * The set is the files BESIDE the one named, and which of them belongs to it is read from each
 * one's own bytes rather than from its name: only the head of each is sniffed, so a directory of
 * whole arrays is not loaded to find out which files are a set.
 */
function readFileset(path: string) {
  const parts: Uint8Array[] = []
  for (const e of readdirSync(dirname(path)).sort()) {
    const f = join(dirname(path), e)
    if (!statSync(f).isFile()) continue
    const fd = openSync(f, 'r')
    const head = Buffer.alloc(8192)
    const n = readSync(fd, head, 0, 8192, 0)
    closeSync(fd)
    if (reader.filesetPart(new Uint8Array(head.subarray(0, n)))) parts.push(new Uint8Array(readFileSync(f)))
  }
  const set = reader.readFileset(parts)
  if (set.refusal) die(`${path}: ${set.refusal}`)
  provenChip(path, set.rows, set.missing)
  return set.rows
}

const idOf = (path: string) => basename(path).replace(/_\d+\.CEL\.probes$/, '')
  .replace(/\.(probes|CEL\.txt\.gz|CEL\.txt|csv\.gz|txt\.gz)$/, '')
  .replace(/^(GSM\d+)_.*$/, '$1')

/** The head of a file, which is where a reconstructed reference states what it is. Matches the
 *  browser's `MARK_BYTES` window, after decompression so a gzipped reference reads the same. */
function headOf(path: string): string {
  return Buffer.from(streamFile(path).head).toString('utf8', 0, inferredArray.MARK_BYTES)
}

/**
 * The founder panel the browser fetches, read off disk from the same file. `--panel F` points at
 * another, such as one a laboratory builds from its own bulk arrays and keeps private, and
 * `--no-panel` scores without one, exactly as before panels existed.
 */
let panelCache: Map<string, 'AA' | 'BB'> | null | undefined
function founderPanel(): Map<string, 'AA' | 'BB'> | null {
  if (panelCache !== undefined) return panelCache
  if (args.bools.has('no-panel')) return (panelCache = null)
  const path = args.flags.get('panel') ?? join(dirname(W.replace(/\/$/, '')), 'public', answerKeys.FOUNDER_PANEL_PATH)
  if (!existsSync(path)) return (panelCache = null)
  const raw = readFileSync(path)
  return (panelCache = answerKeys.panelThrough(answerKeys.parsePanel((path.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8')),
    platform.CHIP.PANEL_ID_MAP))
}

/** `--bulk-heterozygosity` as given: a share, or the run is refused. */
function bulkGiven(): number {
  const raw = args.flags.get('bulk-heterozygosity') ?? ''
  const v = Number(raw)
  if (!(v > 0 && v < 1)) die(`--bulk-heterozygosity needs a share between 0 and 1, got ${raw}`)
  return v
}

/**
 * A second chip, given as `--marker-map F`: its markers placed on GRCh37. The map is not shipped.
 * A file whose markers the map holds is read as that chip; with no map, nothing changes.
 *
 * `--id-map F` is the older route to a panel and still works: with one, the chip reads the PROVEN
 * chip's panel re-keyed by the map. Without one, `--chip cytosnp12` reads that chip's own founder
 * panel, which does ship, by that chip's own marker ids; any other chip has no panel of its own
 * and a laboratory supplies one with `--panel`.
 *
 * WHICH chip has to be said, because the two input files place markers and say nothing about a
 * chip's biology. `--chip cytosnp12` reads the file with the constants measured on the 8 parents
 * and 4 cells of GSE148488; without it the file is read as a chip nothing is measured on
 * (platform.foreignChip), where every chip-dependent constant is not validated and the calls that
 * need one are withheld. Defaulting the other way read a healthy adult's blood as a single cell.
 */
let otherCache: platform.OtherChip | null | undefined
function otherChip(): platform.OtherChip | null {
  if (otherCache !== undefined) return otherCache
  const m = args.flags.get('marker-map'), i = args.flags.get('id-map')
  if (!m && !i) return (otherCache = null)
  if (!m) die('--id-map needs --marker-map: a panel id does not place a marker on the genome')
  // AN ID MAP IS A TRANSLATION, SO A PANEL ALREADY IN THIS CHIP'S IDS NEEDS NONE. It exists to read
  // a panel keyed on another chip's part numbers. Given `--panel` built from arrays of THIS chip,
  // the ids already match and answerKeys.panelThrough passes a null map straight through. That is
  // also the only route measured to deliver the markers parentGenome.addCarry reads: joining the
  // shipped panel by position placed 66,194 markers and only 347 where a parent is homozygous for
  // the minor allele, against the 50 per autosome MIN_CARRY_MARKERS asks.
  // CytoSNP-12 v2.1 now ships such a panel, on its own ids, from 841 GSE39332 adult blood arrays,
  // so `--chip cytosnp12` needs neither an id map nor `--panel`: all 22 autosomes reach
  // MIN_CARRY_MARKERS on it, the lowest at 68, where the position-joined route reached it on none.
  // A CHIP WITH NO MEASURED BULK HETEROZYGOSITY IS REFUSED, not scored with a caveat.
  //
  // Three separate readings compare an array's heterozygosity against what a bulk diploid reaches
  // ON THAT CHIP: the stage rungs and the dropout in stage.ts, and the zygosity axis in
  // parentage.ts that decides uniparental against biparental. The figure is a property of which
  // variants the chip carries, not of the sample: 16.8% on the UK Biobank Axiom, 31.0% on the
  // Illumina CytoSNP-12 v2.1, 17.9% on an Illumina PsychArray-24.
  //
  // Measured, not argued: an Illumina PsychArray-24 trio read against CytoSNP-12's 31.0% called a
  // healthy adult man's bulk blood `single-cell, dropout 0.436` and `gynogenetic`, and called a
  // normal placenta `androgenetic` where 18,927 of its 18,948 opposite-homozygote parent markers
  // are heterozygous in it, which is biparental and nothing else. Gating the three readings one at
  // a time was tried and leaked: the stage was withheld and the zygosity axis reached the same
  // constant by another route and printed the same wrong class. There is no useful subset of this
  // tool's output that survives not knowing this number, so the file is refused where it is not
  // known, and the refusal names the flag that supplies it.
  if (args.flags.get('chip') !== 'cytosnp12' && !args.flags.has('bulk-heterozygosity')) {
    die('--marker-map reads this file as a chip this tool has measured nothing on, and every '
      + 'reading of how many genomes an array holds is read against what share of a bulk '
      + 'diploid\'s calls are heterozygous ON THAT CHIP. That share is a property of which '
      + 'variants the chip carries: 16.8% on the UK Biobank Axiom, 31.0% on the Illumina '
      + 'CytoSNP-12 v2.1. Read against another chip\'s figure a healthy adult reads as a single '
      + 'cell and a normal conceptus reads as uniparental, so nothing is reported.\n\n'
      + 'Pass --bulk-heterozygosity <share> measured on bulk arrays OF THIS CHIP (unrelated '
      + 'adults, the share of their called genotypes that are heterozygous), or --chip cytosnp12 '
      + 'if the file is an Illumina CytoSNP-12 v2.1.')
  }
  const idMap = i ? answerKeys.parseIdMap(textOf(i)) : null
  return (otherCache = {
    markers: platform.parseMarkerMap(textOf(m)),
    // The figure given is the run's own bulk heterozygosity, read by every module (R1); a chip that
    // has its own measured figure keeps it, and the flag then moves it as a tuning, said as one.
    profile: args.flags.get('chip') === 'cytosnp12' ? platform.cytoSnp12(idMap)
      : platform.foreignChip(idMap, bulkGiven()),
  })
}
const chipOf: { role: string; chip: string }[] = []
const buildOf: { role: string; build: string }[] = []

/**
 * The marker ids the proven chip is recognised by: the shipped founder panel's, always
 * (CHIP-ROUTE-2026-12-11-rule.md R2). `--panel` names the frequency table a score is read against
 * and nothing else. Taken from `--panel`, a panel built from another chip's arrays made that chip's
 * files the proven chip, read with its profile and nothing said: an Illumina PsychArray-24 father
 * read as the UK Biobank Axiom. `--no-panel` does not turn the check off either. See
 * web/src/platform.ts.
 */
let knownCache: Map<string, number> | null | undefined
function shippedKnown(): Map<string, number> | null {
  if (knownCache !== undefined) return knownCache
  const path = join(dirname(W.replace(/\/$/, '')), 'public', platform.AXIOM.FOUNDER_PANEL_PATH)
  if (!existsSync(path)) return (knownCache = null)
  return (knownCache = (answerKeys.parsePanel(textOf(path)) as { freqB?: Map<string, number> }).freqB ?? null)
}

/** Every array read here is refused, with the page's words, unless it is from the proven chip. */
function provenChip(path: string, rows: { probesetId: string; chrom: string; pos: number }[], missing: readonly string[]): void {
  const known = shippedKnown()
  // NO PANEL, NO READING, as on the page: see platform.PANEL_UNREADABLE for why the file is refused
  // rather than scored with the chip unchecked. This surface used to write one line to stderr and
  // read the file anyway. On a real Illumina HumanCytoSNP-12 array with the panel off the path it
  // printed "stage haploid, 1 chromatid" and "0.0% heterozygous is below the 10.5% a diploid
  // reaches at any stage, so this carries one genome", and exited 0: a biological claim about a
  // file from a chip this tool is not proven on, read off a call rate that is itself the artefact
  // of the wrong chip. The warning went to stderr and the claim went to stdout.
  if (!known) die(`${path}: ${platform.PANEL_UNREADABLE}`)
  const builds = ingest.emptyBuildSums()
  for (const r of rows) ingest.accumulateBuild(r as never, builds as never)
  const call = platform.recogniseRows(rows, ingest.buildVerdict(builds as never), missing, known, otherChip() ?? undefined)
  if (!call.proven) die(`${path}: ${call.text}`)
  chipOf.push({ role: basename(path), chip: call.chip })
  const mixed = platform.mixedChips(chipOf)
  if (mixed) die(mixed)
  // The build of each array of the run, refused as a mixture on the same terms as the chip.
  const b = ingest.buildVerdict(builds as never).build
  if (b) {
    buildOf.push({ role: basename(path), build: b })
    const twoBuilds = platform.mixedBuilds(buildOf)
    if (twoBuilds) die(twoBuilds)
  }
  if (call.profile !== platform.CHIP) { platform.useChip(call.profile); panelCache = undefined }
}

/** The parent, through the accumulator the browser fills. Read once and reused across a cohort. */
function loadParent(path: string, role: 'paternal' | 'maternal' = 'paternal') {
  const acc = score.emptyParent()
  const byChrom = new Map(); const bafSums = ingest.emptyBafSums(); let first = ''
  for (const r of readRows(path)()) {
    if (!first) first = r.probesetId
    ingest.accumulate(r as never, byChrom as never)
    ingest.accumulateBaf(r as never, bafSums as never)
    score.collectParentRow(r as never, acc as never)
  }
  const profile = ingest.finishProfile(idOf(path), byChrom as never, bafSums as never, first)
  // A reconstructed reference states its own heterozygosity and absence floor in its banner,
  // because neither is recoverable from genotypes that are homozygous at every marker. Read from
  // the head of the file, the same bytes `isInferredFile` checks in the browser.
  const banner = inferredArray.parseInferredBanner(headOf(path)) ?? undefined
  // Why this file may not stand in a parental role, or '', and what the run is told of it: see
  // parentRoleRefusal.
  const { refused, says } = score.parentRoleRefusal(profile as never, !!banner, role) as { refused: string; says: string }
  return {
    id: idOf(path),
    profile,
    pat: score.finishParent(acc as never, profile.build.build, banner),
    refused,
    says,
  }
}

/** A parent for a scoring run: a file refused in the role stops the run with its cause. */
function parentFor(path: string, role: 'paternal' | 'maternal') {
  const p = loadParent(path, role)
  if (p.refused) die(`${p.id} is ${p.refused}`)
  if (p.says) process.stderr.write(`${p.id}: ${p.says}\n`)
  return p
}

/**
 * One sample scored, through the module the browser runs.
 *
 * THERE IS NO SECOND IMPLEMENTATION HERE, and there must not be one. Every channel, guard and
 * refusal comes from scoreSample, so this surface cannot answer differently from the app on the
 * same file. Flags reach the science through scoreSample's own inputs, never through a fork of it.
 */
async function scoreWithParent(
  parent: ReturnType<typeof loadParent>, samplePath: string, role: 'paternal' | 'maternal',
  onLog: (tag: string, text: string) => void = () => {},
  /** The OTHER parent's array, when the caller has it. See `--other` on `om origin`. */
  other?: ReturnType<typeof loadParent>,
  /** A site to report on. See `--site` on `om origin`. */
  site?: { chrom: string; posBp: number },
) {
  const mat = other ? other.pat : null
  const acc = score.emptyCollected(parent.pat as never, mat as never, founderPanel() as never)
  const byChrom = new Map(); const bafSums = ingest.emptyBafSums(); let first = ''
  for (const r of readRows(samplePath)()) {
    if (!first) first = r.probesetId
    ingest.accumulate(r as never, byChrom as never)
    ingest.accumulateBaf(r as never, bafSums as never)
    score.collectRow(r as never, parent.pat as never, mat as never, acc as never)
  }
  const profile = ingest.finishProfile(idOf(samplePath), byChrom as never, bafSums as never, first)
  const result = await score.scoreSample({
    acc, profile, pat: parent.pat, mat: mat as never, soloRole: role, sibs: [],
    sampleName: idOf(samplePath), log: onLog, stageOpts: stageOpts(), site,
  })
  return { id: idOf(samplePath), refId: parent.id, otherId: other?.id, profile, result }
}

interface OriginRow {
  locus: string; kind: string; channel: string; origin: string | null
  verdict: string; band?: string; confidence?: number; markers?: number; why: string
}

/**
 * One row per event, from the channels scoreSample already ran.
 *
 * Reads rather than re-derives. The Mendelian channel needs no detection floor, so where it named
 * a parent it outranks the dosage channel on the same interval; where it refused, the dosage
 * channel's answer for that interval stands.
 */
function originRows(
  result: { dosageCalls?: unknown[], oneParent?: unknown[], chroms?: unknown[], parentWithheld?: string },
  role: 'paternal' | 'maternal',
): OriginRow[] {
  const byWhere = new Map<string, OriginRow>()
  // The run's one decision to withhold every parent: see ParentageResult.parentWithheld.
  const withheld = result.parentWithheld
  for (const c of (result.dosageCalls ?? [])) {
    const d = c as {
      where: string, verdict: string, band?: string, confidence?: number, markers?: number,
      why: string, cls?: string, parent?: string, fromZygosity?: boolean,
    }
    byWhere.set(d.where, {
      locus: d.where,
      kind: d.cls ?? 'dosage',
      channel: d.fromZygosity ? 'zygosity' : 'dosage',
      origin: d.parent ?? parentNamed(d.verdict, role),
      verdict: d.verdict, band: d.band, confidence: d.confidence, markers: d.markers, why: d.why,
    })
  }
  for (const c of (result.oneParent ?? [])) {
    const g = c as {
      where: string, verdict: string, band?: string, posterior?: number, markers?: number,
      why: string, twoParents?: boolean, parent?: 'paternal' | 'maternal' | null,
    }
    // With both arrays loaded the parent is on the row, because it comes from which side reported
    // its own copy absent and no verdict string carries that.
    const named = g.twoParents ? (g.parent ?? null) : parentNamed(g.verdict, role)
    const prior = byWhere.get(g.where)
    if (!named && prior) continue
    byWhere.set(g.where, {
      locus: g.where, kind: prior?.kind ?? 'genotype', channel: 'genotype',
      origin: named ?? prior?.origin ?? null,
      verdict: g.verdict, band: g.band, confidence: g.posterior, markers: g.markers, why: g.why,
    })
  }
  // THE ALLELES, on whole chromosomes with both parents loaded: the parent whose copy is absent,
  // or a mixed signal, with the counts the verdict rests on. The page and the PDF carry these; the
  // command line printed only the channels that ran on top of them.
  for (const c of (result.chroms ?? []) as {
    chrom: string, lostParent?: string, mixed?: boolean,
    contribution?: { fraction: number, onlyA: number, onlyB: number, informative: number },
    alleleGain?: { verdict: string, parent?: string, why: string, informative: number },
  }[]) {
    const ag = c.alleleGain
    if (ag && (ag.verdict === 'gain' || ag.verdict === 'imbalance') && !c.lostParent) {
      byWhere.set(`chr${c.chrom} gain`, {
        locus: `chr${c.chrom}`, kind: 'whole chromosome', channel: 'alleles',
        origin: ag.verdict === 'gain' && !withheld ? ag.parent ?? null : null,
        verdict: ag.verdict === 'gain' ? 'extra-copy' : 'imbalance',
        markers: ag.informative, why: withheld ?? ag.why,
      })
    }
    if (!c.contribution || (!c.lostParent && !c.mixed)) continue
    const k = c.contribution
    const [father, mother] = role === 'paternal' ? [k.onlyA, k.onlyB] : [k.onlyB, k.onlyA]
    const counts = `of ${k.informative} markers where the parents are opposite homozygotes, `
      + `${(k.fraction * 100).toFixed(1)}% read both alleles, ${(father * 100).toFixed(1)}% the `
      + `father's alone and ${(mother * 100).toFixed(1)}% the mother's alone`
    byWhere.set(`chr${c.chrom} alleles`, {
      locus: `chr${c.chrom}`, kind: 'whole chromosome', channel: 'alleles',
      origin: withheld ? null : c.lostParent ?? null, verdict: c.lostParent ? 'parent-absent' : 'mixed',
      markers: k.informative,
      why: withheld ? withheld : c.lostParent
        ? `the ${c.lostParent} copy is absent: ${counts}. Whether one copy remains or two is for `
          + 'the intensity.'
        : `mixed signal, not called: ${counts}. Between the boundaries with one parent dominant.`,
    })
  }
  return [...byWhere.values()]
}

const scoreArray = async (
  refPath: string, samplePath: string, role: 'paternal' | 'maternal',
  onLog?: (tag: string, text: string) => void,
  otherPath?: string,
  site?: { chrom: string; posBp: number },
) => scoreWithParent(parentFor(refPath, role), samplePath, role, onLog,
  otherPath ? parentFor(otherPath, role === 'paternal' ? 'maternal' : 'paternal') : undefined, site)


// ------------------------------------------------------------------ commands

const COMMANDS: Record<string, () => void | Promise<void>> = {
  stage() {
    const p = args.positional[0]
    if (!p) die('usage: om stage <array> [--json]')
    const a = load(p, num('stride', 1), false)
    const s = stageMod.inferStage({
      hetRate: a.profile.hetRate,
      callRate: a.profile.callRate,
      hetBand: args.bools.has('no-band') ? undefined : a.profile.hetBand,
      // The amplification axis. Omitting it here would have left this one command on the old
      // one-axis ladder while every other path used both, which is the kind of divergence a
      // literal built field by field invites.
      hetBafSd: args.bools.has('no-baf-sd') ? undefined : a.profile.hetBafSd,
      // Where heterozygosity is missing: localised says the genome, not dropout (stage.ts R3a).
      byChrom: a.profile.byChrom,
    } as never, stageOpts())
    out({ id: a.id, callRate: a.profile.callRate, hetRate: a.profile.hetRate,
      hetBand: a.profile.hetBand, hetBafSd: a.profile.hetBafSd, ...s }, () => {
      process.stdout.write(`${a.id}\n`)
      process.stdout.write(`  call rate        ${pct(a.profile.callRate, 2)}\n`)
      process.stdout.write(`  heterozygous     ${pct(a.profile.hetRate, 2)}\n`)
      process.stdout.write(`  BAF band         ${pct(a.profile.hetBand, 2)}\n`)
      process.stdout.write(`  stage            ${s.stage}\n`)
      process.stdout.write(`  templates        ${s.templates}\n`)
      process.stdout.write(`  dropout          ${Number.isFinite(s.dropout) ? s.dropout.toFixed(3) : 'not assigned'} (${s.basis})\n`)
      process.stdout.write(`  marker floor     ${s.markerFloor}\n`)
      process.stdout.write(`\n  ${s.why}.\n`)
      if (s.caveat) process.stdout.write(`\n  Limits: ${s.caveat}.\n`)
    })
  },

  link() {
    const [refPath, ...rest] = args.positional
    if (!refPath || !rest.length) die('usage: om link <parent> <sample>... [--json]')
    const stride = num('stride', 1)
    // The reference is read in full, because the segmental test needs each marker's position.
    const ref = load(refPath, stride)
    const oppMax = num('opposite-hom-max', 0.020)
    const rows = rest.map((p) => {
      const s = load(p, stride, false)
      const st = stageMod.inferStage(s.profile, stageOpts())
      const { opp, link, win, relationship } = relate(ref, s, oppMax)
      return {
        id: s.id,
        stage: st.stage,
        oppositeHom: opp.rate,
        oppositeHomMarkers: opp.n,
        secondParentFraction: link.fraction,
        informative: link.informative,
        windows: win.windows,
        windowFloor: win.floor,
        windowSpread: win.spread,
        relationship,
        why: link.why,
      }
    })
    out({ reference: ref.id, oppositeHomMax: oppMax, ibd0SpreadMin: IBD0_SPREAD_MIN, samples: rows },
      () => {
        process.stdout.write(`reference ${ref.id}\n\n`)
        for (const r of rows) {
          process.stdout.write(`${r.id}  ${r.relationship}\n`)
          process.stdout.write(`   opposite-hom ${r.oppositeHom.toFixed(4)} over `
            + `${r.oppositeHomMarkers}`
            + `, second contribution ${pct(r.secondParentFraction)} of ${r.informative}`
            + `, ${r.stage}\n`)
          const f4 = (x: number) => (Number.isFinite(x) ? x.toFixed(4) : 'n/a')
          process.stdout.write(`   window spread ${f4(r.windowSpread)} over ${r.windows} `
            + `windows on an error floor of ${f4(r.windowFloor)}\n`)
        }
        process.stdout.write(`\nA stretch where the two genomes share no allele, which a parent `
          + `and a child cannot have, puts the window spread at ${IBD0_SPREAD_MIN} or over; under `
          + `an error floor of ${IBD0_FLOOR_MAX} the test cannot see one and the pair is left at `
          + 'first-degree. WHICH of a parent-child pair is the parent is not in the genotypes at '
          + 'all: the likelihood is the same read either way, so this command reports the '
          + 'relationship and leaves the direction to whoever knows which sample is the embryo.\n')
      })
  },

  // THE PAGE'S SEARCH, through the module it calls: each candidate read against each sample by the
  // parent check, then one decision for the run. See findParent.ts.
  father() {
    const samples = args.positional
    const paths = (args.flags.get('candidates') ?? '').split(',').filter(Boolean)
    if (!samples.length || !paths.length) die('usage: om father <sample>... --candidates <a,b,...> [--json]')
    const freqB = (founderPanel() as { freqB?: Map<string, number> } | null)?.freqB
    if (!freqB) die('the parent check needs the founder panel\'s frequencies, and none is loaded')
    // A candidate the stage reads as not a parent's own DNA is refused, with its cause, and the
    // search runs over the rest: see parentRoleRefusal.
    const read = paths.map((p) => loadParent(p))
    const refused = read.filter((c) => c.refused).map((c) => `${c.id} is ${c.refused}`)
    const parentFile = read.filter((c) => c.says).map((c) => `${c.id}: ${c.says}`)
    const cands = read.filter((c) => !c.refused)
    if (!cands.length) die('no candidate father is left to search')
    const gts = cands.map((c) => c.pat.gt as Map<string, string>)
    const cells = samples.map((p) => {
      const t = findParent.emptyCandidateTallies(cands.length)
      for (const r of readRows(p)()) findParent.addCandidateRow(t, gts, r as never, freqB)
      return { id: idOf(p), genomes: findParent.candidateGenomes(t) }
    })
    // A candidate whose own file reads female is never named: see findParent.candidateSex.
    const sexes = cands.map((c) => findParent.candidateSex(c.pat.sex, c.profile.sex))
    const found = findParent.findParent(cells.map((c) => c.genomes), cands.length, sexes)
    const text = findParent.fatherSearchText(found, cands.map((c) => c.id))
    out({
      candidates: cands.map((c) => c.id), ...(refused.length ? { refused } : {}),
      ...(parentFile.length ? { parentFile } : {}), outcome: found.outcome,
      named: found.named === null ? null : cands[found.named].id,
      ...text,
      samples: cells.map((c) => ({
        id: c.id, carries: findParent.carriers(c.genomes).map((i) => cands[i].id),
        verdicts: c.genomes.map((g) => g.verdict),
      })),
    }, () => {
      for (const r of refused) process.stdout.write(`${r}\n\n`)
      for (const r of parentFile) process.stdout.write(`${r}\n\n`)
      const w = Math.max(9, ...text.rows.map((r) => r.name.length))
      process.stdout.write(`${'candidate'.padEnd(w)}  carries  none  not shown\n`)
      for (const r of text.rows) {
        process.stdout.write(`${r.name.padEnd(w)}  ${String(r.carries).padStart(7)}  `
          + `${String(r.none).padStart(4)}  ${String(r.unshown).padStart(9)}\n`)
      }
      process.stdout.write(`\n${text.line}\n`)
      if (text.sex) process.stdout.write(`${text.sex}\n`)
      if (text.abstain) process.stdout.write(`${text.abstain}\n`)
      process.stdout.write(`Limit: ${text.limit}\n\n`)
      for (const c of cells) {
        const k = findParent.carriers(c.genomes)
        process.stdout.write(`  ${c.id}  ${k.length ? `carries ${k.map((i) => cands[i].id).join(', ')}` : 'carries none'}\n`)
      }
    })
  },

  async origin() {
    const [refPath, samplePath] = args.positional
    if (!refPath || !samplePath) {
      die('usage: om origin <parent> <sample> [--other <array>] '
        + '[--site chr:pos] '
        + '[--role paternal|maternal] [--json]')
    }
    const role = (args.flags.get('role') ?? 'paternal') as 'paternal' | 'maternal'
    if (role !== 'paternal' && role !== 'maternal') die('--role must be paternal or maternal')
    // THE OTHER PARENT'S ARRAY, and supplying it changes the answer rather than decorating it.
    // The Mendelian channel is right 0.8539 about a loaded parent's OWN copy being absent and
    // 0.2890 about the other parent's, so with one array roughly half of all losses are answered
    // by the unreliable direction. With both, each array is asked only the question it can answer.
    // A SITE TO REPORT ON, for the question an edited embryo actually poses: is this loss the
    // one we made here, or somewhere else, or is the array blind at this position. The verdict
    // comes from scoreSample, so it cannot disagree with the run that produced the segments.
    const siteArg = args.flags.get('site')
    const siteParts = siteArg ? siteArg.split(':') : []
    if (siteArg && (siteParts.length !== 2 || !Number.isFinite(Number(siteParts[1])))) {
      die('--site must be chr:pos, for example 7:55000000')
    }
    const site = siteArg
      ? { chrom: siteParts[0].replace(/^chr/i, ''), posBp: Number(siteParts[1]) }
      : undefined
    const otherPath = args.flags.get('other')
    if (otherPath && otherPath === refPath) die('--other must be the OTHER parent, not the same array')

    // THE SAME RUN THE BROWSER PERFORMS. Every channel, every guard and every refusal comes from
    // scoreSample, so this cannot answer differently from the app on the same file.
    const verbose = args.bools.has('verbose')
    const { id, refId, otherId, result } = await scoreArray(refPath, samplePath, role, (tag, text) => {
      if (verbose && !JSON_OUT) process.stderr.write(`  [${tag}] ${text}\n`)
    }, otherPath, site)

    const st = result.stage as { stage: string, dropout: number, basis: string } | undefined
    const rows = originRows(result as never, role)

    // WHAT WOULD STOP AN OPERATOR, ABOVE THE ANSWER RATHER THAN BURIED UNDER IT. Every one of
    // these was computed and reached no surface at all: the run decided the sample was damaged,
    // or that the material is not what it was declared to be, or that the parental array is not
    // the sex its slot requires, and then printed its findings as though none of that had
    // happened. A warning nobody sees is not a warning.
    const alerts = (defects.runAlerts as (x: unknown) => { headline: string, body: string }[])(result)
    const r = result as {
      integrity?: unknown, stageAgreement?: unknown
      parentSanity?: unknown, parentSanityOther?: unknown
    }

    out({
      reference: refId, otherParent: otherId, sample: id, role,
      stage: st?.stage, dropout: st?.dropout, dropoutSource: st?.basis,
      originClass: (result as { originClass?: string }).originClass,
      zygosity: (result as { zygosity?: string }).zygosity,
      integrity: r.integrity,
      stageAgreement: r.stageAgreement,
      parentSanity: r.parentSanity,
      parentSanityOther: r.parentSanityOther,
      // WHY A CALL CAME OUT WEAKER THAN IT LOOKS. `limits` is where the scorer records that it
      // used a fallback: a call rate under the floor, no B-allele frequencies, or a BAF whose
      // values are clamped so the band cannot be corrected against its own baseline. The answer
      // prints the same either way, so a reader with only the answer cannot tell which measure
      // produced it. Same reason the alerts above are printed rather than computed and dropped.
      limits: (result as { limits?: string[] }).limits ?? [],
      // THIS SURFACE PRINTED `limits` AND NEVER `notes`, and three lines of scoreSample.ts drop a
      // limit and push what replaces it to `notes`, so here both the limit and its replacement
      // were invisible. A verdict nobody can read is not a verdict.
      notes: (result as { notes?: string[] }).notes ?? [],
      siteVerdict: result.siteVerdict,
      events: rows,
    }, () => {
      for (const a of alerts) {
        process.stdout.write(`\n!! ${a.headline}\n   ${a.body}\n`)
      }
      if (alerts.length) process.stdout.write('\n')
      if (result.siteVerdict) {
        process.stdout.write(`\n  site ${site!.chrom}:${site!.posBp}\n`)
        process.stdout.write(`  ${result.siteVerdict}\n`)
      }
      process.stdout.write(`${id} against ${refId} as the ${role} parent`
        + (otherId
          ? ` and ${otherId} as the ${role === 'paternal' ? 'maternal' : 'paternal'} one\n`
          : '\n'))
      process.stdout.write(`  material ${st?.stage ?? 'unknown'}`
        + `, dropout ${Number.isFinite(st?.dropout) ? st!.dropout.toFixed(3) : 'not assigned'}`
        + ` (${st?.basis ?? 'none'})\n`)
      process.stdout.write(`  genome ${(result as { originClass?: string }).originClass}`
        + `, ${(result as { zygosity?: string }).zygosity}\n`)
      for (const l of (result as { limits?: string[] }).limits ?? []) {
        process.stdout.write(`  limit: ${l}\n`)
      }
      for (const n of (result as { notes?: string[] }).notes ?? []) {
        process.stdout.write(`  note: ${n}\n`)
      }
      process.stdout.write('\n')
      if (!rows.length) { process.stdout.write('  no chromosomal change found\n'); return }
      for (const r of rows) {
        process.stdout.write(`${r.locus}  ${r.kind}\n`)
        process.stdout.write(`   ${r.origin
          ? (r.verdict === 'extra-copy' ? `${r.origin.toUpperCase()} supplied the extra copy`
            : `${r.origin.toUpperCase()} copy lost`)
          : r.verdict}`
          + `  [${r.channel}${r.band ? `, band ${r.band}` : ''}`
          + `${Number.isFinite(r.confidence) ? `, ${r.confidence!.toFixed(3)}` : ''}]\n`)
        process.stdout.write(`   ${r.why}\n\n`)
      }
    })
  },

  async cohort() {
    const dir = args.positional[0]
    const refPath = args.flags.get('ref')
    if (!dir || !refPath) die('usage: om cohort <dir> --ref <array> [--role R] [--json]')
    const role = (args.flags.get('role') ?? 'paternal') as 'paternal' | 'maternal'
    const other = role === 'paternal' ? 'maternal' : 'paternal'
    const screenStride = num('screen-stride', 8)
    const oppMax = num('opposite-hom-max', 0.020)
    const ref = load(refPath)
    const parent = parentFor(refPath, role)
    const rs = stageMod.inferStage(ref.profile, stageOpts())
    // The reference gate is CALL RATE, not the stage label. The label is derived from
    // heterozygosity against a population anchor, which measures the individual as much as the
    // material, and it refused two genuine parental arrays: an egg donor's bulk gDNA at a 0.9837
    // call rate, and a cumulus sample at 0.951, both labelled single-cell.
    const minCall = num('ref-min-call', 0.90)
    if (rs.stage === 'failed' || ref.profile.callRate < minCall) {
      die(`reference ${ref.id} is not usable: call ${ref.profile.callRate.toFixed(4)}, `
        + `het ${ref.profile.hetRate.toFixed(4)}, stage ${rs.stage}`)
    }
    // DOES THE REFERENCE MATCH THE ROLE IT WAS GIVEN? Checked ONCE, here, rather than per sample.
    // One reference is scored against a whole folder, so a swapped array does not produce one wrong
    // answer, it produces a directory of them. Each sample would come back with every parent
    // withheld and no reason attached to the run as a whole, which reads as "this cohort has no
    // events" rather than "you loaded the wrong file".
    const refSanity = (parentSanity.reconcileParentSex as (
      d: string, x: unknown,
    ) => { conflict?: string, headline: string, why: string })(role, parent.pat.sex)
    if (refSanity.conflict) {
      die(`${refSanity.headline} ${refSanity.why}. Nothing in ${dir} was scored.`)
    }

    const files = arraysUnder(dir)
    const results: Record<string, unknown>[] = []
    const excluded: Record<string, unknown>[] = []
    let children = 0
    for (const f of files) {
      const scr = load(join(dir, f), screenStride, false)
      const sst = stageMod.inferStage(scr.profile, stageOpts())
      if (sst.stage === 'failed') {
        excluded.push({ id: scr.id, callRate: scr.profile.callRate, hetRate: scr.profile.hetRate })
        if (!JSON_OUT) process.stderr.write(`  excluded ${scr.id}: ${sst.why}\n`)
        continue
      }
      const opp = oppositeHom(ref.gt, scr.gt)
      if (!(opp.rate <= oppMax) || opp.n < 10_000) continue
      const c = load(join(dir, f))
      // A CONFIRMED CHILD, not merely a relative. Within one IVF series every embryo pair is a
      // sibling pair, and siblings clear the opposite-homozygote gate as easily as children do, so
      // scoring on that gate alone would report parental origin for arrays whose parent this is
      // not. Anything the segmental test cannot place is set aside rather than scored.
      const rel = relate(ref, c, oppMax)
      if (rel.relationship !== REL.parentChild) {
        if (!JSON_OUT) {
          process.stderr.write(`  set aside ${c.id}: ${rel.relationship}. ${rel.link.why}\n`)
        }
        continue
      }
      children += 1
      // THE SAME RUN THE BROWSER PERFORMS, per sample. A cohort summary assembled from a second
      // implementation is a summary of a different tool.
      const scored = await scoreWithParent(parent, join(dir, f), role)
      const st = scored.result.stage as { stage: string, dropout: number } | undefined
      const rows = originRows(scored.result as never, role)
      if (!JSON_OUT) {
        process.stderr.write(`  ${c.id}: child, ${st?.stage}, ${rows.length} event(s)\n`)
      }
      for (const r of rows) {
        results.push({
          reference: ref.id, sample: c.id, stage: st?.stage, dropout: st?.dropout, kind: r.kind,
          locus: r.locus, origin: r.origin, verdict: r.verdict,
          posterior: r.confidence, markers: r.markers, exclusive: undefined,
          heterozygous: undefined, why: r.why,
        })
      }
    }
    const tally: Record<string, number> = {}
    for (const r of results) tally[r.verdict as string] = (tally[r.verdict as string] ?? 0) + 1
    const payload = {
      dir, reference: ref.id, role, arrays: files.length, children,
      excluded: excluded.length, events: results.length, tally, results,
    }
    const o = args.flags.get('out')
    if (o) writeFileSync(o, JSON.stringify(payload, null, 1))
    out(payload, () => {
      process.stdout.write(`\n${files.length} arrays, ${excluded.length} excluded as not-a-genome, `
        + `${children} confirmed children, ${results.length} event(s)\n`)
      for (const [k, v] of Object.entries(tally)) process.stdout.write(`  ${k}: ${v}\n`)
      for (const r of results) {
        process.stdout.write(`  ${r.sample} ${r.locus} ${r.kind} -> `
          + `${r.origin ?? r.verdict} (${r.markers} informative, ${r.exclusive} exclusive)\n`)
      }
      if (o) process.stdout.write(`\nwritten to ${o}\n`)
    })
  },

  census() {
    const dir = args.positional[0]
    if (!dir) die('usage: om census <dir> [--json]')
    const stride = num('stride', 8)
    const minProducts = num('min-products', inferredRef.MIN_PRODUCTS)
    const rows = arraysUnder(dir).map((f) => {
      const a = load(join(dir, f), stride, false)
      const s = stageMod.inferStage(a.profile, stageOpts())
      return {
        id: a.id, group: a.id.replace(/[-_].*$/, ''), stage: s.stage,
        callRate: a.profile.callRate, hetRate: a.profile.hetRate,
      }
    })
    const groups = new Map<string, typeof rows>()
    for (const r of rows) groups.set(r.group, [...(groups.get(r.group) ?? []), r])
    const summary = [...groups].map(([g, rs]) => ({
      group: g, arrays: rs.length,
      haploid: rs.filter((r) => r.stage === 'haploid').length,
      failed: rs.filter((r) => r.stage === 'failed').length,
    })).sort((a, b) => b.haploid - a.haploid)
    const usable = summary.filter((s) => s.haploid >= minProducts).map((s) => s.group)
    out({ dir, minProducts, usable, summary, rows }, () => {
      process.stdout.write('group        arrays  haploid  failed\n')
      for (const s of summary) {
        process.stdout.write(`${s.group.padEnd(12)} ${String(s.arrays).padStart(6)} `
          + `${String(s.haploid).padStart(8)} ${String(s.failed).padStart(7)}`
          + `${s.haploid >= minProducts ? '   enough to reconstruct' : ''}\n`)
      }
      process.stdout.write(`\n${usable.length} group(s) with ${minProducts}+ haploid products.\n`)
      process.stdout.write('A group holds products of BOTH parents and a reconstruction needs '
        + `${minProducts} from ONE. Sort them first with: om reconstruct <products...> --group-only\n`)
    })
  },

  reconstruct() {
    const paths = args.positional
    if (paths.length < 2) die('usage: om reconstruct <product>... [--group-only] [--out F] [--json]')
    const panel = founderPanel() as (Map<string, 'AA' | 'BB'> & { freqB?: Map<string, number> }) | null
    const freqB = panel?.freqB
    if (!freqB && !args.bools.has('group-only')) {
      die('a reconstruction judges each product by its alleles against founder frequencies, and '
        + 'no frequency panel is loaded. Pass --panel with a panel of `probeset freqB n` rows')
    }
    const monomorphic = (id: string, g: 'AA' | 'BB'): boolean => panel?.get(id) === g
    // full, not screened: the sort needs marker POSITIONS, and a screening load does not
    // populate them. Loading them without it silently fed zero markers to every product,
    // which put four products of one father into four separate groups.
    const loaded = paths.map((p) => load(p, num('stride', 1), true))
    // The stage sorts, it does not refuse. Only arrays staging haploid go into the pair table,
    // because a diploid compared with a haploid has a different expected rate entirely and bridges
    // unrelated groups. Every other array is judged afterwards on its alleles against the group,
    // which is how a haploid product that drop-in made heterozygous comes back in.
    const stages = loaded.map((l) => stageMod.inferStage(l.profile, stageOpts()))
    const seed = loaded.map((_, i) => i).filter((i) => stages[i].stage === 'haploid')
    const ps = new inferredRef.ProductSet()
    for (const l of loaded) {
      const slot = ps.begin(l.id)
      const band = { inBand: 0, total: 0 }
      for (const [probe, p] of l.pos) {
        ps.add(slot, {
          probesetId: probe, chrom: p.chrom, pos: p.pos, genotype: l.gt.get(probe) ?? 'NC',
          baf: null, log2R: null, copyNumber: null,
        } as never, band)
      }
      ps.end(slot, band)
    }
    const rates = new Map<string, { shared: number, opposite: number, rate: number }>()
    const rateOf = (a: number, b: number) => {
      const k = a < b ? `${a}:${b}` : `${b}:${a}`
      const hit = rates.get(k)
      if (hit) return hit
      const v = ps.opposite(seed[a], seed[b]) as { shared: number, opposite: number, rate: number }
      rates.set(k, v)
      return v
    }
    for (let a = 0; a < seed.length; a += 1) {
      for (let b = a + 1; b < seed.length; b += 1) {
        const v = rateOf(a, b)
        if (!Number.isFinite(v.rate) || v.shared < 1_000) {
          die(`${loaded[seed[a]].id} and ${loaded[seed[b]].id} share only ${v.shared} called markers, `
            + 'which is too few to say whether they came from the same parent')
        }
      }
    }
    const groups = inferredRef.groupByParent(seed.length, (a: number, b: number) => rateOf(a, b).rate)
    const named = groups.map((g: number[]) => g.map((i) => loaded[seed[i]].id))
    const minProducts = num('min-products', inferredRef.MIN_PRODUCTS)
    const setAside = loaded.filter((_, i) => !seed.includes(i))
      .map((l) => ({ id: l.id, stage: stages[loaded.indexOf(l)].stage }))

    if (args.bools.has('group-only')) {
      const detail = []
      for (let a = 0; a < seed.length; a += 1) {
        for (let b = a + 1; b < seed.length; b += 1) {
          const v = rateOf(a, b)
          detail.push({ a: loaded[seed[a]].id, b: loaded[seed[b]].id, rate: v.rate, shared: v.shared,
            kinship: inferredRef.kinship(v.rate) })
        }
      }
      out({ groups: named, minProducts, pairs: detail, setAside }, () => {
        named.forEach((g, i) => process.stdout.write(
          `group ${i + 1} (${g.length} product${g.length === 1 ? '' : 's'})`
          + `${g.length >= minProducts ? '' : `, under the ${minProducts} a reconstruction needs`}`
          + `: ${g.join(', ')}\n`,
        ))
        for (const x of setAside) {
          process.stdout.write(`not grouped, stages ${x.stage}: ${x.id} (judged on its alleles at build)\n`)
        }
        if (args.bools.has('pairs')) {
          process.stdout.write('\npairwise opposite-homozygote rate, the evidence for the split\n')
          for (const d of detail) {
            process.stdout.write(`  ${d.a} vs ${d.b}  ${d.rate.toFixed(4)} over ${d.shared}`
              + `  ${d.kinship}\n`)
          }
        }
      })
      return
    }
    const biggest = named.reduce((a, b) => (b.length > a.length ? b : a), [] as string[])
    if (biggest.length < inferredRef.MIN_SEED) {
      die(`the largest single-parent group of haploid-staged arrays has ${biggest.length} product(s); `
        + `judging the others needs ${inferredRef.MIN_SEED}. Groups found: `
        + `${named.map((g) => g.length).join(', ') || 'none'}`)
    }
    const others = ps.ids.filter((id) => !biggest.includes(id))
    const seedM = (ps.chooseM(others) as { mMin: number }).mMin
    const judged = inferredRef.judgeProducts(ps, biggest, others, seedM, freqB!, monomorphic)
    const accepted = judged.filter((j) => j.verdict === 'product').map((j) => j.id)
    const verdictLines = () => judged.map((j) => `  ${j.id.padEnd(28)} ${j.verdict.padEnd(16)} `
      + `r ${Number.isFinite(j.call.r) ? j.call.r.toFixed(3) : 'n/a'}  base ${Number.isFinite(j.call.base)
        ? j.call.base.toFixed(3) : 'n/a'}  chromosomes reading this parent missing ${j.parentAbsent}`
      + `  against ${j.against}\n`).join('')
    if (accepted.length < minProducts) {
      process.stderr.write(verdictLines())
      die(`${accepted.length} array(s) read as products of this parent, under the ${minProducts} this `
        + 'needs. Below that the method inverts and true offspring read as decisively absent')
    }
    const exclude = ps.ids.filter((id) => !accepted.includes(id))
    const pick = ps.chooseM(exclude) as { mMin: number }
    const mMin = num('m-min', pick.mMin)
    const ref = ps.build(mMin, exclude, undefined, freqB) as {
      genotype: Map<string, AB>, markers: number, hRetained: number, contamination: number,
      spuriousAbsence: number, nProducts: number, meanM: number, masked: number
    }
    // The parent's sex as the products read it, recorded in the file so the slot check can hold it.
    const sex = inferredArray.rebuiltSex(loaded.filter((l) => accepted.includes(l.id))
      .map((l) => ({ auto: l.gt, x: l.xGt }))) as string
    const o = args.flags.get('out')
    if (o) {
      // THROUGH inferredArrayText AND NOT A LOCAL WRITER. A reconstructed parent is a file of
      // homozygous calls belonging to an identifiable person, and the banner and INFERRED_MARK it
      // carries are what stop it being re-imported as a measured array. A second writer here meant
      // the command line wrote the file without them.
      const posOf = new Map<string, { chrom: string, pos: number }>()
      for (const l of loaded) for (const [p, v] of l.pos) if (!posOf.has(p)) posOf.set(p, v)
      writeFileSync(o, inferredArray.inferredArrayText({
        genotype: ref.genotype,
        locus: (id: string) => posOf.get(id) ?? null,
        products: accepted,
        mMin,
        contamination: ref.contamination,
        spuriousAbsence: ref.spuriousAbsence,
        hRetained: ref.hRetained,
        side: args.flags.get('side') ?? '',
        sex,
        reportId: `om reconstruct ${accepted.length} products`,
        generatedAt: new Date().toISOString(),
        build: loaded[0]?.build ?? null,
      }))
    }
    out({
      groups: named, seed: biggest, used: accepted, judged, mMin, markers: ref.markers,
      masked: ref.masked, hRetained: ref.hRetained, contamination: ref.contamination,
      spuriousAbsence: ref.spuriousAbsence, sex, written: o ?? null,
    }, () => {
      process.stdout.write(`${named.length} parental group(s) among haploid-staged arrays: `
        + `${named.map((g) => g.length).join(', ')} product(s)\n`)
      process.stdout.write(`every array judged on its alleles against the group of ${biggest.length}:\n`)
      process.stdout.write(verdictLines())
      process.stdout.write(`\nreconstructed from ${accepted.length}: ${accepted.join(', ')}\n\n`)
      process.stdout.write(`  m minimum        ${mMin}\n`)
      process.stdout.write(`  markers          ${ref.markers}\n`)
      process.stdout.write(`  masked           ${ref.masked} in windows where every product carries one haplotype\n`)
      process.stdout.write(`  parent het       ${pct(ref.hRetained, 2)}\n`)
      process.stdout.write(`  sex              ${sex}\n`)
      process.stdout.write(`  contamination    ${pct(ref.contamination, 3)} of the reference is a `
        + 'heterozygous site mistaken for homozygous\n')
      process.stdout.write(`  spurious absence ${pct(ref.spuriousAbsence, 3)} a haploid true `
        + 'offspring reads at these markers\n')
      if (o) process.stdout.write(`\nwritten to ${o}, usable as the parent in om origin or om cohort\n`)
    })
  },

  enrich() {
    const regionsPath = args.positional[0]
    const trackPath = args.flags.get('track')
    if (!regionsPath || !trackPath) {
      die('usage: om enrich <regions.tsv> --track <features.json> [--permutations N] [--json]')
    }
    const track = JSON.parse(readFileSync(trackPath, 'utf8'))
    const lines = readFileSync(regionsPath, 'utf8').trim().split('\n')
    const head = lines[0].split('\t')
    const col = (n: string) => head.indexOf(n)
    const regions = lines.slice(1).map((l) => {
      const f = l.split('\t')
      return { chrom: f[col('chr')], startBp: Number(f[col('start_bp')]), endBp: Number(f[col('end_bp')]) }
    })
    const markers = new Map<string, number[]>()
    const md = args.flags.get('markers')
    if (md) {
      const a = load(md)
      for (const p of a.pos.values()) markers.set(p.chrom, [...(markers.get(p.chrom) ?? []), p.pos])
      for (const v of markers.values()) v.sort((x, y) => x - y)
    } else {
      die('--markers <array> is required: the null is matched on THIS platform\'s informative '
        + 'markers per chromosome, and a uniform null reports an enrichment for anything that '
        + 'tracks marker density, which gene density does and fragile sites therefore do')
    }
    const perms = num('permutations', features.DEFAULT_PERMUTATIONS)
    const scored = features.scoreAll(track, regions as never, markers, perms)
    out({ regions: regions.length, permutations: perms, results: scored }, () => {
      process.stdout.write(`${regions.length} regions, ${perms} permutations\n\n`)
      // The field is nullMean, not expected. It was read as `expected` here, which is undefined,
      // so this printer threw on every run and only --json ever worked.
      for (const e of scored as { feature: string, observed: number, nullMean: number, ratio: number, p: number }[]) {
        const n = (v: number) => (Number.isFinite(v) ? v.toFixed(3) : '   n/a')
        process.stdout.write(`${e.feature.padEnd(38)} obs ${n(e.observed)} `
          + `null ${n(e.nullMean)}  ratio ${Number.isFinite(e.ratio) ? e.ratio.toFixed(2) : ' n/a'}`
          + `  p ${Number.isFinite(e.p) ? e.p.toFixed(4) : '   n/a'}\n`)
      }
      process.stdout.write('\nRead the effect sizes rather than the p values. At large region '
        + 'counts the permutation null is narrow enough that a four percent difference reaches '
        + 'p 0.0005.\n')
    })
  },

  // Every class this platform can and cannot see, so the limits are as inspectable as the dials.
  // A user deciding whether this tool answers their question should not have to run it to find out
  // that their question is unanswerable on this material.
  taxonomy() {
    const rows = tax.TAXONOMY.map((t: Record<string, string>) => ({
      class: t.cls, label: t.label, detectable: t.detectable, by: t.by, origin: t.origin,
      limit: t.limit ?? null,
      originReachable: !tax.ORIGIN_UNREACHABLE.has(t.cls),
    }))
    out({ classes: rows }, () => {
      for (const r of rows) {
        const mark = r.detectable === 'yes' ? ' ' : r.detectable === 'partly' ? '~' : 'X'
        process.stdout.write(`${mark} ${r.label}\n`)
        process.stdout.write(`    by      ${r.by}\n`)
        process.stdout.write(`    origin  ${r.origin}\n`)
        if (r.limit) process.stdout.write(`    LIMIT   ${r.limit}\n`)
        process.stdout.write('\n')
      }
      const hard = rows.filter((r) => r.detectable === 'no').length
      process.stdout.write(`${rows.length} classes, ${hard} of them not answerable on this `
        + 'platform at any quality. Those are listed rather than omitted so that silence is never '
        + 'read as absence.\n')
    })
  },

  constants() {
    const rows = [
      ['stage', 'BULK_HETEROZYGOSITY', stageMod.BULK_HETEROZYGOSITY, 'diploid rate measured on bulk gDNA on this platform. A PANEL and ANCESTRY property, not a constant of nature'],
      ['stage', 'ALLELE_PLOIDY_MIN_STATED', stageMod.ALLELE_PLOIDY_MIN_STATED, 'autosomes stating a copy state against the loaded parent before the alleles say one genome or two'],
      ['stage', 'MAX_DIPLOID_HET', stageMod.MAX_DIPLOID_HET, 'above this the array is not one genome. 0.168 plus drop-in at the top of the measured range gives 0.212'],
      ['stage', 'HAPLOID_MAX_HET', stageMod.HAPLOID_MAX_HET, 'below this the sample carries one genome. NOT safe in both directions'],
      ['stage', 'BAND_DIPLOID_CERTAIN', stageMod.BAND_DIPLOID_CERTAIN, 'BAF band at or above which the sample is diploid whatever its calls say. Vetoes haploid, cannot confirm it'],
      ['origin', 'DEFAULT_Q', oneParent.DEFAULT_Q, 'frequency of the allele the loaded parent lacks'],
      ['origin', 'GENOTYPE_ERROR', oneParent.GENOTYPE_ERROR, 'a homozygote read as the other homozygote'],
      ['origin', 'DROP_IN', oneParent.DROP_IN, 'false heterozygote at a truly homozygous marker, measured over 113 same-genome pairs'],
      ['origin', 'REGION_MIN_MARKERS', oneParent.REGION_MIN_MARKERS, 'informative markers a region needs before any verdict'],
      ['origin', 'MAX_REGION_HET', oneParent.MAX_REGION_HET, 'above this the region\'s genotypes are not measuring it and no origin is called'],
      ['origin', 'CALL_POSTERIOR', oneParent.CALL_POSTERIOR, 'posterior a hypothesis must reach to be named'],
      ['dosage', 'ORIGIN_WITHOUT_CLASS.trophectoderm', dosage.ORIGIN_WITHOUT_CLASS.trophectoderm, 'fraction of detected TE events that resolve an ORIGIN but not a CLASS: emitting one verdict would refuse all of them'],
      ['posterior', 'BAND_A_MIN', post.BAND_A_MIN, 'calibrated confidence for the top band, measured accuracy 0.9952-0.9980 across the four material classes'],
      ['posterior', 'BAND_B_MIN', post.BAND_B_MIN, 'confident band floor, measured 0.9448-0.9599'],
      ['posterior', 'BAND_C_MIN', post.BAND_C_MIN, 'weak band floor, measured 0.8128-0.8375; below it band D at 0.604-0.636, which still excludes chance'],
      ['posterior', 'VETO_MAX_F', post.VETO_MAX_F, 'implied GAIN fraction under which an amplified event is class-inverted: a small gain and a small loss name OPPOSITE parents, measured 0 of 34 correct on TE and 0 of 18 on blastomere'],
      ['posterior', 'BAND_ACCURACY.blastomere.A', post.BAND_ACCURACY.blastomere.A, 'why the old 0.30 fraction withhold was retired: 24.1% of blastomere events it refused sit in this band'],
      ['dosage', 'Z_DETECT', dosage.Z_DETECT, 'self-referenced |z| an imbalance must reach, two-sided at 1%'],
      ['stage', 'BULK_MAX_BAF_SD', stageMod.BULK_MAX_BAF_SD, 'BAF spread at het calls above which the BULK rung is refused: heterozygosity says how many heterozygotes survived, this says how far they scattered, and 176 of 877 arrays were called bulk on the first while scattering like amplified material'],
      ['dosage', 'MAX_HET_BAF_SD', dosage.MAX_HET_BAF_SD, 'not read by the scoring: the BAF spread at het sites over which MoChA excludes an array; here a noisy array is banded, not refused'],
      ['dosage', 'WINDOW_LO', dosage.WINDOW_LO, 'central window, deliberately wider than the old middle band'],
      ['dosage', 'DRIFT_TAU.blastomere', dosage.DRIFT_TAU.blastomere, 'within-array drift, the FLOOR on the standard error; it does not average down with markers'],
      ['dosage', 'VIF_CHROMOSOME.blastomere', dosage.VIF_CHROMOSOME.blastomere, 'variance inflation from spatial correlation; bulk is 0.94, amplified material is not white'],
      ['dosage', 'RESIDUAL_R.trophectoderm', dosage.RESIDUAL_R.trophectoderm, 'measured correlation between the dosage and intensity channels on THIS statistic, over 81 arrays; bulk is -0.058 and quadrature would overstate the joint z by a quarter on TE'],
      ['linkage', 'IBD0_SPREAD_MIN', IBD0_SPREAD_MIN, 'window opposite-homozygote spread over which a pair shares no allele somewhere, so it is not a parent and a child: verified parent-child pairs reach 0.0238, constructed full siblings start at 0.0312'],
      ['linkage', 'IBD0_FLOOR_MAX', IBD0_FLOOR_MAX, 'error floor over which the segmental test has no power and the verdict stays at first-degree'],
      ['linkage', 'ONE_PARENT_HAPLOID_MAX', obligate.ONE_PARENT_HAPLOID_MAX, 'under this, one parent\'s genome and nothing else'],
      ['linkage', 'ONE_PARENT_DIPLOID_MIN', obligate.ONE_PARENT_DIPLOID_MIN, 'over this, a second parental contribution is present'],
      ['reconstruct', 'MIN_PRODUCTS', inferredRef.MIN_PRODUCTS, 'below this the method INVERTS and true offspring read as decisively absent'],
      ['reconstruct', 'MIN_ASCERTAINMENT', inferredRef.MIN_ASCERTAINMENT, 'recovery plateaus at m=4 while contamination keeps falling, so 0.90 sits at the knee'],
      ['reconstruct', 'SAME_PARENT_MAX', inferredRef.SAME_PARENT_MAX, 'opposite-hom rate under which two haploid products share a parent'],
      ['reconstruct', 'DIFFERENT_PARENT_MIN', inferredRef.DIFFERENT_PARENT_MIN, 'over this they do not. Between the two is ambiguous, deliberately'],
      ['enrich', 'DEFAULT_PERMUTATIONS', features.DEFAULT_PERMUTATIONS, 'null intervals drawn per feature, matched on informative markers'],
      ['enrich', 'MIN_REGIONS', features.MIN_REGIONS, 'below this an enrichment is not computed'],
    ] as [string, string, number, string][]
    /** The constants above that a flag sets, each read through num() by the command that uses it. */
    const FLAG: Record<string, string> = {
      MAX_DIPLOID_HET: 'max-diploid-het', HAPLOID_MAX_HET: 'haploid-max-het',
      BULK_HETEROZYGOSITY: 'bulk-heterozygosity', BAND_DIPLOID_CERTAIN: 'band-diploid-certain',
      BULK_MAX_BAF_SD: 'bulk-max-baf-sd', MIN_PRODUCTS: 'min-products', DEFAULT_PERMUTATIONS: 'permutations',
    }
    out(Object.fromEntries(rows.map(([g, n, v, w]) => [n, { group: g, value: v, why: w, ...(FLAG[n] ? { flag: `--${FLAG[n]}` } : {}) }])), () => {
      let last = ''
      for (const [g, n, v, w] of rows) {
        if (g !== last) { process.stdout.write(`\n${g}\n`); last = g }
        process.stdout.write(`  ${n.padEnd(24)} ${String(v).padEnd(8)} ${FLAG[n] ? `[--${FLAG[n]}] ` : ''}${w}\n`)
      }
      process.stdout.write(`\nThese are the tool's named constants with their values. ${Object.keys(FLAG).length} of the `
        + `${rows.length} can be set by a flag, shown in brackets; the rest are fixed. Moving one is recorded in the `
        + 'output, because a number produced under a changed constant is not comparable with the '
        + 'validation figures.\n')
    })
  },

  help() {
    process.stdout.write(`om, OriginMarker on the command line

  om stage       <array>                  material, dropout, marker floor
  om link        <parent> <sample>...     first-degree, sibling, duplicate, or unrelated
  om father      <sample>... --candidates a,b,...
                                         which candidate is the father of these samples
  om origin      <parent> <sample> [--other <array>]
                                         which parent's copy is missing, per region
  om cohort      <dir> --ref <array>      origin for every confirmed child in a directory
  om census      <dir>                    haploid products per group
  om reconstruct <product>...             a parent's genotypes from that parent's haploid cells
  om enrich      <regions.tsv> --track T --markers A
  om taxonomy                             every abnormality class, what it rests on and its limits
  om constants                            the named constants, their values, and which a flag sets

Common flags
  --json                machine-readable output
  --stride N            subsample every Nth marker. Screening only
  --ado N               force the dropout instead of inferring it from the stage
  --role paternal|maternal     which parent the loaded array is
  --region chr6:39302-294904   score one interval instead of the detected ones
  --out FILE            write the result, or the reconstructed array, to a file
  --marker-map F        read a second chip: its markers placed on GRCh37
  --chip cytosnp12      read it as an Illumina HumanCytoSNP-12 v2.1, the chip whose constants
                        are measured and whose own founder panel ships
  --bulk-heterozygosity S   for any other chip: the share of a bulk diploid's called genotypes
                        that are heterozygous ON THAT CHIP. One of these two is required,
                        because every reading of how many genomes an array holds needs it.
                        The one-genome ceiling and the bulk rung follow the figure; an
                        array under bulk on such a chip is given no material
  --id-map F            read the proven chip's panel re-keyed to that chip, instead of a
                        panel of the chip's own

\`om constants\` lists the tool's named constants with their values and marks the few a flag can
set. The browser tool at originmarker.app offers no knobs, on purpose. Those flags are the knobs.
`)
  },
}

const run = COMMANDS[args.cmd] ?? COMMANDS.help
if (args.bools.has('help') && args.cmd !== 'help') { COMMANDS.help(); process.exit(0) }
await run()
