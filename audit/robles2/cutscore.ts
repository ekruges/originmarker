/**
 * The scored run of the cut ladder, one array at a time, over a list of coordinates.
 *
 * WHY IT READS STDIN. The corpus lives on the host and node lives in the container, so the array is
 * streamed in and never lands on a second disk. That is also why no output of this harness names a
 * file: the caller passes a tag, and a tag is a cohort plus an index.
 *
 * Run:  <array text or gzip> | node --max-old-space-size=2800 --experimental-strip-types \
 *         audit/robles2/cutscore.ts <tag> <reference.tsv|-> <coords>
 *
 * coords is either `grid:<Mb>`, which reads a coordinate every <Mb> megabases of every autosome,
 * or `chrom:pos:label[,...]`. One JSON object per coordinate on stdout, plus one `kind: "cell"`
 * line carrying what the cell itself reads, so a recall figure can be cut by cell quality.
 *
 * THE ORACLE COLUMN IS NEVER READ. The reader this uses takes the chromosome, the position, the
 * intensity, the B-allele fraction and the genotype, and `copy_number` is not among them. Proved
 * behaviourally by audit/robles2/oracle.sh, which runs this on an array and on the same array with
 * the column blanked and diffs the two outputs.
 */
import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'

const W = new URL('../../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const { isGzip } = await import(`${W}fileLines.ts`)
const { indexCell, readCut, cutCall, scoreSpan, slidingNull } = await import(`${W}cutLadder.ts`)
const { calibrate, readCopies } = await import(`${W}copyRuler.ts`)
const { parseReference, applyAll } = await import(`${W}probeRef.ts`)
const { median, majorityScale } = await import(`${W}intensityNull.ts`)
const { lineReader } = await import(`${new URL('../joy-common.ts', import.meta.url).pathname}`)

const [tag, refPath, coordArg] = [process.argv[2], process.argv[3], process.argv[4]]
if (!tag || !refPath || !coordArg) throw new Error('usage: cutscore.ts <tag> <reference.tsv|-> <coords>')

/** hg19 pseudoautosomal boundaries on chrX. Outside them chrX is one copy in a Y-bearing cell. */
const PAR1_END = 2_699_520
const PAR2_START = 154_931_044

// --- the array, off stdin ---------------------------------------------------------------------
const stdin = readFileSync(0)
const buf = isGzip(stdin.subarray(0, 2)) ? gunzipSync(stdin) : stdin
const next = lineReader(buf)
type M = { chrom: string; pos: number; called: boolean; log2R: number | null; baf: number | null }
const byChrom = new Map<string, M[]>()
const xNonPar: number[] = []
let yCalled = 0
let yMarkers = 0
let autoCalled = 0
let autoMarkers = 0
let header: unknown = null
for (let line = next(); line !== null; line = next()) {
  if (!header) { if (line && !line.startsWith('#')) header = ingest.headerMap(line); continue }
  const r = ingest.parseRow(line, header)
  if (!r) continue
  const c = String(r.chrom)
  if (/^(\d+)$/.test(c)) {
    const a = byChrom.get(c) ?? []
    a.push({ chrom: c, pos: r.pos, called: r.genotype !== 'NC', log2R: r.log2R, baf: r.baf })
    byChrom.set(c, a)
    autoMarkers++
    if (r.genotype !== 'NC') autoCalled++
  } else if (c === 'X') {
    // chrX IS INDEXED, and is never in the reference set. Nine of the hand caller's 75 readable
    // sites and 149 of the 1,892 uncut control sites are on chrX, so dropping it would drop an
    // eighth of the population for a reason about this harness and not about the rule. It stays out
    // of the centre, the sliding null and the dispersion factor because in a Y-bearing cell it is a
    // one-copy chromosome, and a one-copy chromosome in the null moves every reading on the cell.
    const a = byChrom.get('X') ?? []
    a.push({ chrom: 'X', pos: r.pos, called: r.genotype !== 'NC', log2R: r.log2R, baf: r.baf })
    byChrom.set('X', a)
    if (r.log2R !== null && r.pos > PAR1_END && r.pos < PAR2_START) xNonPar.push(r.log2R)
  } else if (c === 'Y' && r.pos > PAR1_END) {
    yMarkers++
    if (r.genotype !== 'NC') yCalled++
  }
}
if (!byChrom.size) throw new Error(`${tag}: no autosomal markers read`)

// --- what the cell itself reads ---------------------------------------------------------------
// The reference chromosomes are the array's own commonest copy state, which is what the shipped
// scan centres on. Where that group is thin the whole cell is the reference and the line says so,
// because a reading taken against a contaminated centre is not a reading of the site either way.
const medians: { chrom: string; med: number }[] = []
for (const [c, ms] of byChrom) {
  if (c === 'X') continue
  const l = ms.map((m) => m.log2R).filter((x): x is number => x !== null)
  if (l.length) medians.push({ chrom: c, med: median(l) })
}
const maj = majorityScale(medians.map((m) => m.med))
const referenceChroms = new Set(medians
  .filter((m) => m.med >= maj.lo && m.med <= maj.hi).map((m) => m.chrom))
const centred = referenceChroms.size >= 8
if (!centred) {
  // Fewer than eight autosomes at one state. indexCell would fall back to the whole cell, which
  // here would put chrX in the null; the autosomes are used whatever their spread, and the cell
  // line says the centre is not a majority so no reading on it is quoted as one.
  for (const m of medians) referenceChroms.add(m.chrom)
}
/** The robust spread of the cell's own chromosome medians: its quality, as the census cuts it. */
const spread = maj.scale
const callRate = autoMarkers ? autoCalled / autoMarkers : NaN
const yRate = yMarkers ? yCalled / yMarkers : 0
const hasY = callRate > 0 && yRate > 0.5 * callRate

// --- the per-probe reference ------------------------------------------------------------------
const ref = refPath === '-' ? null : parseReference(readFileSync(refPath, 'utf8'))
const applied = ref ? applyAll(byChrom, ref) : { byChrom, unreferenced: NaN, markers: autoMarkers }
const cell = indexCell(applied.byChrom, referenceChroms, ref !== null)

// The ruler's two-copy anchor: the markers of the chromosomes at the cell's own commonest state.
// chrX anchors the one-copy step where the array's own chrX drops, which is where the sex-matched
// chrX platform profile is tested and refused.
const anchorLrr: number[] = []
for (const c of cell.reference) {
  const ix = cell.chroms.get(c)
  if (ix) for (let i = 0; i < ix.lrr.length; i++) anchorLrr.push(ix.lrr[i])
}
const ruler = calibrate({ diploidLrr: anchorLrr, xLrr: xNonPar, hasY })

const out: string[] = []
out.push(JSON.stringify({
  kind: 'cell', tag, markers: autoMarkers, callRate, hasY, yRate,
  referenceChroms: referenceChroms.size, centred, spread, cellCentre: cell.centre,
  referenced: ref !== null, unreferenced: applied.unreferenced,
  rulerStep: ruler?.step ?? null, rulerSource: ruler?.stepSource ?? null,
  xUsable: ruler?.xUsable ?? null, xMedian: xNonPar.length ? median(xNonPar) : null,
  notes: ruler?.notes ?? [],
}))

// --- the coordinates --------------------------------------------------------------------------
type Coord = { chrom: string; pos: number; label: string }
const coords: Coord[] = []
if (coordArg.startsWith('grid:')) {
  const stepBp = Number(coordArg.slice(5)) * 1_000_000
  for (const [c, ix] of cell.chroms) {
    const first = ix.pos[0]
    const last = ix.pos[ix.pos.length - 1]
    for (let p = first + stepBp; p < last; p += stepBp) coords.push({ chrom: c, pos: p, label: 'grid' })
  }
} else {
  for (const s of coordArg.split(',')) {
    const [c, p, label] = s.split(':')
    coords.push({ chrom: c.replace(/^chr/, ''), pos: Number(p), label: label ?? '' })
  }
}

for (const co of coords) {
  const read = readCut({ chrom: co.chrom, posBp: co.pos, cell })
  const call = cutCall(read, ruler)
  const pick = (r: typeof read.down) => (r === null ? null : {
    z: r.z, rung: r.rung, side: r.side, reference: r.reference, standardiser: r.standardiser,
    markers: r.markers, spanMb: (r.endBp - r.startBp) / 1e6, shift: r.shift, scale: r.scale,
    coverage: r.coverage, dispersion: r.dispersion, nullWindows: r.nullWindows,
    channels: r.channels.join('+'), shoulder: r.shoulder,
  })
  const best = call.kind === 'uncallable' ? null
    : (call as { reading: typeof read.down }).reading
  const copies = best && ruler ? readCopies(best.value, best.scale, ruler) : null
  out.push(JSON.stringify({
    kind: 'site', tag, chrom: co.chrom, pos: co.pos, label: co.label,
    down: pick(read.down), up: pick(read.up),
    best: pick(best ?? null),
    maxAbsZ: Math.max(read.down ? -read.down.z : 0, read.up ? read.up.z : 0),
    copies: copies?.copies ?? null, interval: copies?.interval ?? null,
    copiesZ: copies?.z ?? null, says: copies?.says ?? null,
    // Every reading that has an allele channel, so the channels' null correlation can be measured
    // off the verified-clean cells and the pooled statistic rebuilt at that correlation.
    pairs: read.readings.filter((r) => r.shoulder !== null)
      .map((r) => [Number(r.z.toFixed(4)), Number((r.shoulder as number).toFixed(4))]),
    rungs: read.readings.length, skipped: read.skipped.length,
    verdict: call.kind,
  }))
}
process.stdout.write(`${out.join('\n')}\n`)
