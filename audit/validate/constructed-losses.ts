/**
 * Losses of one parent's copy on a segment, built at a known place and size on real arrays, to
 * measure how small a loss the tool finds and how far its edges sit from the truth.
 *
 * A cell Table S3 publishes with a monosomy of a named parent holds one copy of that chromosome,
 * with its own amplification artefact. Its rows over [start, end) replace the same rows of a cell of
 * the same father whose chromosome is published normal; log R is moved by the difference of the two
 * cells' autosomal medians, so the stretch keeps its shift against its own genome. The paternal
 * haplotype of the stretch may differ from the recipient's, which a reading against the father's
 * genotype does not see.
 *
 *   direction `other`   the donor lost the MOTHER's copy: with the father loaded, the other parent's
 *   direction `own`     the donor lost the FATHER's copy: the loaded parent's own
 *   direction `control` the donor's chromosome is published normal: nothing was lost
 *
 * Recipients are the cells with at least MIN_NORMAL autosomes published normal, on the chromosomes
 * where the cell as read prints no run in either arm. The donor for a chromosome is the cell with that
 * monosomy that has the most chromosomes published normal among cells read as two genomes with no
 * drop-in; a control donor is a recipient read the same way that prints no run.
 * With OM_PLAN=1 nothing is built: the donors and the constructions each recipient would get are listed. A stretch starts at a fixed share of the chromosome's markers, so it does not
 * open in a stretch the array does not cover. Each construction, and each recipient as read, is
 * scored by the shipped scoreSample against the measured father and against the father reconstructed
 * from his pronuclei (OM_FATHER).
 *
 * With OM_SISTERS=1 the recipients are those with another biopsy of their embryo on an array, and
 * each is scored with one array per other biopsy as the other arrays of its run: the question is
 * what a sister cell adds under 3 Mb, so only the mother's copy is built, at 3 Mb and under.
 *
 * With OM_INTENSITY_ONLY=1 the stretch takes the donor's log R alone and keeps the recipient's own
 * genotypes and BAF: a loss that moved the intensity without making the array stop calling markers,
 * which `scanCopyNumber` cannot nominate, since it nominates from the no-call channel alone. The
 * transplant above cannot build that mode, because a real monosomic donor's no-call pattern travels
 * with it. OM_DEPTHS scales the donor's own shift, 1 being the loss the donor carries. Each built
 * stretch records the shift and the no-call share it actually got, so neither is taken on trust.
 *
 * Each construction also records whether a candidate window was NOMINATED and, separately, whether
 * it cleared the gate. A window that fails the gate leaves neither a segment nor a refusal, so
 * never nominated and nominated-then-refused are the same silence in a result, and they have
 * different fixes. See `nomination`.
 *
 * The rule all three answer to, written before any was built: audit/validate/RECALL-3.20-rule.md.
 *
 * Run: OM_TRIOS=<dir> OM_FATHER=<reconstruction> [OM_SISTERS=1] [OM_INTENSITY_ONLY=1] \
 *        [OM_DEPTHS=4,2.5,1.5,1,0.6,0.25] [OM_PLACES=0.45] [OM_ARMS=rebuilt] \
 *        node --experimental-strip-types \
 *        audit/validate/constructed-losses.ts <shard> <shards> <out>
 */
import { readFileSync, appendFileSync, readdirSync, writeFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { join } from 'node:path'

const W = new URL('../../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const score = await import(`${W}scoreSample.ts`)
const keys = await import(`${W}answerKeys.ts`)
const inferredArray = await import(`${W}inferredArray.ts`)
const segs = await import(`${W}segments.ts`)

const TRIOS = process.env.OM_TRIOS!
const [shard, shards, out] = [Number(process.argv[2]), Number(process.argv[3]), process.argv[4]]
// A shard owns its output file and every write below appends. Truncate it once, here: a second run
// over the same path otherwise leaves two complete sets of records in one file, which still ends in
// DONE, so every recall count doubles. Appending does not change the directory's mtime, so nothing
// about the directory shows that it happened.
writeFileSync(out, '')
const FATHER = 'GSM4472397'
/** Autosomes published normal before a cell is a recipient. */
const MIN_NORMAL = 19
const SISTERS = process.env.OM_SISTERS === '1'
/** The stretch takes the donor's log R alone: see the header and RECALL-3.20-rule.md. */
const INTENSITY_ONLY = process.env.OM_INTENSITY_ONLY === '1'
/** Factor on the donor's own shift. 1 is the loss the donor carries, and reproduces the shift this
 *  harness built before depth existed: the multiplication is by one and addition commutes. */
const DEPTHS = (process.env.OM_DEPTHS ?? '1').split(',').filter(Boolean).map(Number)
const SIZES_MB = (process.env.OM_SIZES ?? (SISTERS ? '1,1.5,2,3' : '1,1.5,2,3,5,10')).split(',').filter(Boolean).map(Number)
/** Where a stretch starts, as a share of the chromosome's markers. */
const PLACES = (process.env.OM_PLACES ?? '0.15,0.45,0.75').split(',').filter(Boolean).map(Number)
const CONTROL_MB = 10

const file = (gsm: string) => join(TRIOS, readdirSync(TRIOS).find((f) => f.startsWith(gsm) && /probes/.test(f))!)
const text = (p: string) => { const raw = readFileSync(p); return (p.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8') }
function rows(path: string): any[] {
  const lines = text(path).split('\n')
  let h = 0; while (!lines[h] || lines[h].startsWith('#')) h++
  const map = ingest.headerMap(lines[h])
  const o: any[] = []
  for (let i = h + 1; i < lines.length; i++) { const r = ingest.parseRow(lines[i], map); if (r) o.push(r) }
  return o
}
/** gsm -> chromosome -> what Table S3 states. */
const stated = new Map<string, Map<string, string>>()
for (const l of readFileSync(new URL('../zuccaro-table-s3.tsv', import.meta.url), 'utf8').split('\n')) {
  const p = l.split('\t'); if (!p[0]?.startsWith('GSM')) continue
  if (!stated.has(p[0])) stated.set(p[0], new Map()); stated.get(p[0])!.set(p[3], (p[4] ?? '').trim().toLowerCase())
}
const normals = (gsm: string) => [...(stated.get(gsm)?.values() ?? [])].filter((v) => v === 'normal').length
const hasFile = (gsm: string) => readdirSync(TRIOS).some((f) => f.startsWith(gsm) && /probes/.test(f))
/** gsm -> [embryo, biopsy] from the array titles, where a title names both. */
const biopsyOf = new Map<string, [string, string]>()
{
  const lines = text(join(TRIOS, 'trio_manifest_full.csv')).split('\n')
  const head = lines[0].split(',')
  for (const l of lines.slice(1)) {
    const c = l.split(',')
    const title = c[head.indexOf('title')] ?? ''
    const e = /embryo ?([A-Za-z0-9]+)/.exec(title); const b = /biopsy ?(\d+)/.exec(title)
    if (e && b) biopsyOf.set(c[head.indexOf('gsm')], [`${c[head.indexOf('egg_donor')]}:${e[1].toUpperCase()}`, b[1]])
  }
}
/** One array for each other biopsy of the same embryo. */
function sistersOf(gsm: string): string[] {
  const me = biopsyOf.get(gsm)
  if (!me) return []
  const one = new Map<string, string>()
  for (const [g, [embryo, biopsy]] of [...biopsyOf].sort((a, b) => a[0].localeCompare(b[0]))) {
    if (embryo === me[0] && biopsy !== me[1] && hasFile(g) && !one.has(biopsy)) one.set(biopsy, g)
  }
  return [...one.values()]
}
const CELLS = [...stated.keys()].filter((g) => normals(g) >= MIN_NORMAL && hasFile(g)
  && (!SISTERS || sistersOf(g).length > 0)).sort()
/**
 * The cell stating `what` on `chrom` with the most chromosomes published normal, among cells read as
 * two genomes with no drop-in against both fathers: the rule a control donor already meets. An
 * array read with drop-in can read heterozygous across a stated monosomy at two copies' rate, so
 * its stretch is not one copy. Filled in before any construction (`readDonors`).
 */
const donorFor = new Map<string, string | undefined>()
const donorOf = (chrom: string, what: string, not: string): string | undefined => {
  const d = donorFor.get(`${chrom}|${what}`)
  return d === not ? undefined : d
}
/** Chromosomes with a donor of each kind, the two with the most cells stating that monosomy. */
function chromsOf(parent: 'mat' | 'pat'): string[] {
  const n = new Map<string, number>()
  for (const m of stated.values()) for (const [c, v] of m) if (v === `monosomy ${c} (${parent})`) n.set(c, (n.get(c) ?? 0) + 1)
  // Chromosome 6 carries the cut site of the experiment and is left out of both.
  return [...n].filter(([c]) => c !== '6').sort((a, b) => b[1] - a[1] || Number(a[0]) - Number(b[0])).slice(0, 2).map(([c]) => c)
}

const panel = keys.parsePanel(text(new URL(`../../web/public/${keys.FOUNDER_PANEL_PATH}`, import.meta.url).pathname))
function parentIndex(path: string) {
  const banner = inferredArray.parseInferredBanner(text(path).slice(0, inferredArray.MARK_BYTES)) ?? undefined
  const acc = score.emptyParent()
  const byChrom = new Map(); const bafSums = ingest.emptyBafSums(); let first = ''
  for (const r of rows(path)) {
    if (!first) first = r.probesetId
    ingest.accumulate(r, byChrom); ingest.accumulateBaf(r, bafSums); score.collectParentRow(r, acc)
  }
  return score.finishParent(acc, ingest.finishProfile(path, byChrom, bafSums, first).build.build, banner)
}
/** Which father indexes are scored. One arm is the fallback RECALL-3.20-rule.md names for a box
 *  that cannot finish both; an index costs an array read, so the unscored one is not built. */
const ARMS = (process.env.OM_ARMS ?? 'measured,rebuilt').split(',')
const fathers: Record<string, any> = {}
if (ARMS.includes('measured')) fathers.measured = parentIndex(file(FATHER))
if (ARMS.includes('rebuilt')) fathers.rebuilt = parentIndex(process.env.OM_FATHER!)

const median = (xs: number[]) => { const q = [...xs].sort((a, b) => a - b); return q.length ? q[q.length >> 1] : NaN }
const centre = (rs: any[]) => median(rs.filter((r) => /^\d+$/.test(r.chrom) && r.log2R !== null && Number.isFinite(r.log2R)).map((r) => r.log2R))
const donorCache = new Map<string, { byId: Map<string, any>; centre: number }>()
function donor(gsm: string) {
  let d = donorCache.get(gsm)
  if (!d) {
    const rs = rows(file(gsm))
    d = { byId: new Map(rs.map((r) => [r.probesetId, r])), centre: centre(rs) }
    donorCache.clear()   // one donor's rows in memory at a time
    donorCache.set(gsm, d)
  }
  return d
}

/**
 * `cell` with its rows on `chrom` in [start, end) replaced by the donor's, at `depth` of the
 * donor's own shift. With INTENSITY_ONLY only the log R is taken and the recipient keeps its calls.
 *
 * `shift` and `noCall` are what the stretch GOT rather than what it was asked for: the depth factor
 * and the mode are both claims about the construction, and a measurement that rests on them has to
 * check them. `shift` is the statistic the gate tests, in the gate's units.
 */
function splice(cell: any[], cellCentre: number, d: { byId: Map<string, any>; centre: number }, chrom: string, start: number, end: number, depth = 1) {
  let n = 0; let first = Infinity; let last = -Infinity; let nc = 0
  const inside: number[] = []
  const rs = cell.map((r) => {
    if (r.chrom !== chrom || r.pos < start || r.pos >= end) return r
    const x = d.byId.get(r.probesetId)
    if (!x) return r
    n += 1
    if (r.pos < first) first = r.pos
    if (r.pos > last) last = r.pos
    const log2R = x.log2R === null || !Number.isFinite(x.log2R) ? x.log2R : cellCentre + (x.log2R - d.centre) * depth
    if (log2R !== null && Number.isFinite(log2R)) inside.push(log2R)
    const out = INTENSITY_ONLY ? { ...r, log2R } : { ...r, genotype: x.genotype, baf: x.baf, log2R }
    if (out.genotype === 'NC') nc += 1
    return out
  })
  return { rs, n, first, last, shift: median(inside) - cellCentre, noCall: n ? nc / n : NaN }
}

/** The called autosomal genotypes of an array, as the page keeps them for the other arrays of a run. */
const calls = (gsm: string) => new Map<string, string>(rows(file(gsm))
  .filter((r) => /^\d+$/.test(r.chrom) && r.genotype !== 'NC').map((r) => [r.probesetId, r.genotype]))

async function scoreRows(rs: any[], pat: any, name: string, sibs: Map<string, string>[] = []) {
  const acc = score.emptyCollected(pat, null, panel as never)
  const byChrom = new Map(); const bafSums = ingest.emptyBafSums(); const builds = ingest.emptyBuildSums(); let first = ''
  for (const r of rs) {
    if (!first) first = r.probesetId
    ingest.accumulate(r, byChrom); ingest.accumulateBaf(r, bafSums); score.collectRow(r, pat, null, acc as never)
    ingest.accumulateBuild(r as never, builds)
  }
  const profile = ingest.finishProfile(name, byChrom, bafSums, first, builds)
  return await score.scoreSample({ acc, profile, pat, mat: null, soloRole: 'paternal', sibs, sampleName: name,
    log: () => {} } as never) as any
}

/** Every parental-absence run of a result, printed or withheld, with the parent it names. */
function absences(res: any): { chrom: string; start: number; end: number; parent: string; score: number; printed: boolean; lrrShift: number | null; lrrZ: number | null; shortBy: string | null; edges: number[] | null }[] {
  const of = (s: any, printed: boolean) => ({ chrom: s.chrom, start: s.startBp, end: s.endBp, parent: s.absentParent ?? 'paternal',
    score: s.score, printed, lrrShift: Number.isFinite(s.lrrShift) ? s.lrrShift : null, lrrZ: Number.isFinite(s.lrrZ) ? s.lrrZ : null,
    shortBy: s.shortBy ?? null,
    // The interval around each edge, where the run carries one: start low, start high, end low, end high.
    edges: s.refined ? [s.refined.startLoBp, s.refined.startHiBp, s.refined.endLoBp, s.refined.endHiBp] : null })
  return [
    ...(res.segments ?? []).filter((s: any) => s.kind === 'parental-absence').map((s: any) => of(s, true)),
    ...(res.refusals ?? []).filter((x: any) => x.claim === 'segment' && x.withheld?.kind === 'parental-absence')
      .map((x: any) => of(x.withheld, false)),
  ]
}
const key = (a: { chrom: string; start: number; end: number; parent: string }) => `${a.chrom}:${a.start}-${a.end}:${a.parent}`

/**
 * Every copy-loss segment of a result, printed or withheld.
 *
 * THE CHANNEL `scanCopyNumber` FEEDS, which this harness has never counted: `absences` above reads
 * the allele scan alone, and the allele scan cannot see a loss built out of intensity. A candidate
 * that was nominated and then failed the intensity gate leaves neither a segment nor a refusal, so
 * a miss here is read against the shift the stretch got: see RECALL-3.20-rule.md, section 6.
 */
function copyLosses(res: any): { chrom: string; start: number; end: number; printed: boolean; score: number; edges: number[] | null }[] {
  const of = (s: any, printed: boolean) => ({ chrom: s.chrom, start: s.startBp, end: s.endBp, printed, score: s.score,
    edges: s.refined ? [s.refined.startBp, s.refined.endBp] : null })
  return [
    ...(res.segments ?? []).filter((s: any) => s.kind === 'copy-loss').map((s: any) => of(s, true)),
    ...(res.refusals ?? []).filter((x: any) => x.claim === 'segment' && x.withheld?.kind === 'copy-loss')
      .map((x: any) => of(x.withheld, false)),
  ]
}
const copyKey = (a: { chrom: string; start: number; end: number }) => `${a.chrom}:${a.start}-${a.end}:copy-loss`

/**
 * Was a candidate window NOMINATED at all, and did it then clear the gate? Two different defects.
 *
 * WHY IT CANNOT BE READ OFF THE RESULT. `scanCopyNumber` nominates a window and only then tests
 * the intensity. A window that fails that test leaves neither a segment nor a refusal, so a loss
 * never nominated and a loss nominated and refused are the same silence in the output. They have
 * different fixes: the first is the nomination channel, the second is the shipped gate.
 *
 * The nomination step is run here on its own, with the caller's own inputs rather than with
 * approximations of them: `scanChromosome` over the same `absent: !called` flag, the same
 * `externalNull` over the sample's other autosomes, and the genome median over the same reference
 * chromosomes the result names in `copyReference`. Nothing in web/src is changed; its functions are
 * called. `scoreSample.ts` builds `cnByChrom` from every autosomal marker with
 * `called = genotype !== 'NC'`, which is what is rebuilt below.
 *
 * `gate` is this window's median log R against the genome median, tested at SEGMENT_LRR_SHIFT: the
 * same statistic, units and bound `scanCopyNumber` applies. Where `nominated` and `gate` and
 * `spanOk` all hold and the tool still reported nothing, something downstream dropped it, and that
 * is a third thing worth seeing.
 *
 * TWO CHANNELS, NAMED APART. `nom*` is the no-call channel `scanCopyNumber` nominates from. `low*`
 * is the intensity lower tail `scanCopyLoss` nominates from where the branch under test has that
 * arm, built with the same cut and the same null that arm is given: the quantile complement of
 * GAIN_NOMINATION_QUANTILE over the sample's own reference markers, and `externalNull` over the
 * profile's per-chromosome low rates. Where the branch has no such arm the `low*` fields are null,
 * so the same harness reads both branches and the two runs stay comparable cell by cell. Whether a
 * window the low channel raises would be REPORTED is not asked here: that is the gate, recorded
 * next to it, and the segment list is what settles it.
 */
function nomination(rs: any[], chrom: string, start: number, end: number, reference: string[] | null) {
  const none = { nominated: false, nomScore: null, nomDelta: null, nomSpan: null, nomNull: null, gate: null, spanOk: null,
    lowNominated: null, lowScore: null, lowDelta: null, lowSpan: null, lowNull: null, lowGate: null, lowSpanOk: null, lowCut: null }
  const cn = new Map<string, { chrom: string; pos: number; called: boolean; log2R: number | null }[]>()
  for (const r of rs) {
    if (!/^\d+$/.test(r.chrom)) continue
    const a = cn.get(r.chrom) ?? []
    a.push({ chrom: r.chrom, pos: r.pos, called: r.genotype !== 'NC', log2R: r.log2R })
    cn.set(r.chrom, a)
  }
  const noCall = new Map<string, [number, number]>()
  for (const [c, ms] of cn) noCall.set(c, [ms.length, ms.filter((m) => !m.called).length])
  const ref = reference && reference.length >= 8 ? new Map([...cn].filter(([c]) => reference.includes(c))) : cn
  const lrr = [...ref.values()].flat().map((m) => m.log2R)
    .filter((x): x is number => x !== null && Number.isFinite(x)).sort((a, b) => a - b)
  const genomeLrr = lrr.length ? lrr[lrr.length >> 1] : 0
  const ms = (cn.get(chrom) ?? []).slice().sort((a, b) => a.pos - b.pos)
  /** One channel: its window over the stretch, if any, with the gate and the span floor on it. */
  const read = (absent: (m: (typeof ms)[number]) => boolean, nullRate: number) => {
    const windows = segs.scanChromosome(
      ms.map((m) => ({ chrom: m.chrom, pos: m.pos, absent: absent(m) })), nullRate,
    )
    // The nominated window covering most of the stretch, by the same preference the hits use.
    const h = windows.filter((w: any) => w.startBp < end && w.endBp > start)
      .sort((a: any, b: any) => (Math.min(b.endBp, end) - Math.max(b.startBp, start))
        - (Math.min(a.endBp, end) - Math.max(a.startBp, start)))[0]
    if (!h) return null
    const inside = ms.filter((m) => m.pos >= h.startBp && m.pos <= h.endBp && m.log2R !== null)
      .map((m) => m.log2R as number).sort((a, b) => a - b)
    const delta = inside.length ? inside[inside.length >> 1] - genomeLrr : NaN
    const spanBp = segs.segmentCoords(h).spanBp
    return { score: h.score, span: spanBp, delta: Number.isFinite(delta) ? delta : null,
      gate: Number.isFinite(delta) ? delta <= -segs.SEGMENT_LRR_SHIFT : null,
      spanOk: spanBp >= segs.MIN_SEGMENT_SPAN_BP }
  }
  const nullNoCall = segs.externalNull(noCall, chrom)
  const a = read((m) => !m.called, nullNoCall)
  // The intensity lower tail, and only where the branch under test ships that arm: on a branch
  // without it these stay null rather than being approximated, so a run of each is comparable.
  let lowPart = {}
  if (typeof segs.scanCopyLoss === 'function') {
    // `ref` is the per-chromosome map of the reference chromosomes, which is what `scoreSample`
    // passes as `referenceCn`: the cut is a property of the whole set and must not be re-derived
    // per chromosome.
    const p = segs.highLrrProfile(ref, 1 - segs.GAIN_NOMINATION_QUANTILE, true)
    const nullLow = segs.externalNull(p.byChrom, chrom)
    const b = read((m) => m.log2R !== null && m.log2R < p.cut, nullLow)
    lowPart = { lowNominated: !!b, lowCut: p.cut, lowNull: nullLow, lowScore: b?.score ?? null,
      lowSpan: b?.span ?? null, lowDelta: b?.delta ?? null, lowGate: b?.gate ?? null,
      lowSpanOk: b?.spanOk ?? null }
  }
  const nom = a ? { nominated: true, nomScore: a.score, nomSpan: a.span, nomDelta: a.delta,
    gate: a.gate, spanOk: a.spanOk } : {}
  return { ...none, nomNull: nullNoCall, ...nom, ...lowPart }
}
/** Share of the cell's called autosomal rows that are no-calls: what a built stretch is read against. */
function noCallShare(rs: any[]): number {
  let n = 0; let nc = 0
  for (const r of rs) { if (!/^\d+$/.test(r.chrom)) continue; n += 1; if (r.genotype === 'NC') nc += 1 }
  return n ? nc / n : NaN
}

/**
 * Where a control stretch comes from: recipients read as two genomes with no drop-in that print no
 * run against either father. An array the tool withholds everything on prints no run either, and
 * is not a normal stretch to splice.
 */
const cleanCells: string[] = []
for (const gsm of CELLS) {
  if (cleanCells.length >= 2) break
  const rs = rows(file(gsm))
  let clean = true
  for (const pat of Object.values(fathers)) {
    const res = await scoreRows(rs, pat, gsm)
    clean &&= res.zygosity === 'diploid' && res.stage?.dropInCorrected === undefined
      && !absences(res).some((a) => a.printed)
  }
  if (clean) cleanCells.push(gsm)
}

const readAs = new Map<string, boolean>()
async function readsClean(gsm: string): Promise<boolean> {
  if (!readAs.has(gsm)) {
    const rs = rows(file(gsm))
    let clean = true
    for (const pat of Object.values(fathers)) {
      const res = await scoreRows(rs, pat, gsm)
      clean &&= res.zygosity === 'diploid' && res.stage?.dropInCorrected === undefined
    }
    readAs.set(gsm, clean)
  }
  return readAs.get(gsm)!
}
for (const parent of ['mat', 'pat'] as const) {
  for (const c of chromsOf(parent)) {
    const what = `monosomy ${c} (${parent})`
    let pick: string | undefined
    for (const g of [...stated.keys()].filter((x) => hasFile(x) && stated.get(x)!.get(c) === what)
      .sort((a, b) => normals(b) - normals(a) || a.localeCompare(b))) {
      if (await readsClean(g)) { pick = g; break }
    }
    donorFor.set(`${c}|${what}`, pick)
  }
}
if (process.env.OM_PLAN === '1') {
  // The constructions this run would make, counted without scoring any: recipient, chromosome, direction.
  for (const [k, d] of donorFor) appendFileSync(out, JSON.stringify({ plan: 'donor', chrom: k.split('|')[0], what: k.split('|')[1], donor: d ?? null }) + '\n')
}

const jobs: { direction: 'other' | 'own' | 'control'; chrom: string; lost: string }[] = [
  ...chromsOf('mat').map((c) => ({ direction: 'other' as const, chrom: c, lost: 'maternal' })),
  ...(SISTERS ? [] : chromsOf('pat').map((c) => ({ direction: 'own' as const, chrom: c, lost: 'paternal' }))),
]
for (const gsm of CELLS.filter((_, i) => i % shards === shard)) {
  const cell = rows(file(gsm))
  const cellCentre = centre(cell)
  const sibs = SISTERS ? sistersOf(gsm).map(calls) : []
  const base: Record<string, Set<string>> = {}
  const baseCopy: Record<string, Set<string>> = {}
  const cellNoCall = noCallShare(cell)
  const busy = new Set<string>()
  for (const [arm, pat] of Object.entries(fathers)) {
    const res = await scoreRows(cell, pat, gsm, sibs)
    base[arm] = new Set(absences(res).map(key))
    baseCopy[arm] = new Set(copyLosses(res).map(copyKey))
    for (const a of absences(res)) busy.add(a.chrom)
    appendFileSync(out, JSON.stringify({ gsm, arm, direction: 'as read', stage: res.stage?.stage, zygosity: res.zygosity,
      dropIn: res.stage?.dropInCorrected ?? null, absences: absences(res).length, sisters: sibs.length,
      // Runs under the span floor on the cell as read: printed on a second line, or withheld.
      short: absences(res).filter((a) => a.end - a.start < 3e6 && a.parent === 'maternal')
        .map((a) => `${a.chrom}:${(a.start / 1e6).toFixed(1)}-${(a.end / 1e6).toFixed(1)}:${a.printed ? a.shortBy : 'withheld'}`) }) + '\n')
  }
  for (const job of jobs) {
    if (stated.get(gsm)?.get(job.chrom) !== 'normal' || busy.has(job.chrom)) continue
    if (process.env.OM_PLAN === '1') {
      const d = donorOf(job.chrom, `monosomy ${job.chrom} (${job.lost === 'maternal' ? 'mat' : 'pat'})`, gsm)
      appendFileSync(out, JSON.stringify({ plan: 'job', gsm, direction: job.direction, chrom: job.chrom, donor: d ?? null }) + '\n')
      continue
    }
    const places = cell.filter((r) => r.chrom === job.chrom).map((r) => r.pos).sort((a, b) => a - b)
    const kinds: { direction: string; from: string | undefined; sizes: number[] }[] = [
      { direction: job.direction, from: donorOf(job.chrom, `monosomy ${job.chrom} (${job.lost === 'maternal' ? 'mat' : 'pat'})`, gsm), sizes: SIZES_MB },
      { direction: 'control', from: cleanCells.find((g) => g !== gsm), sizes: [CONTROL_MB] },
    ]
    for (const kind of kinds) {
      if (!kind.from) continue
      const d = donor(kind.from)
      // A control has no loss to be shallow, so scaling it only shrinks its noise: it is built at
      // full depth, which is the noisiest and so the most permissive null.
      const depths = kind.direction === 'control' ? [1] : DEPTHS
      for (const place of PLACES) {
        for (const mb of kind.sizes) for (const depth of depths) {
          const start = places[Math.floor(place * places.length)]; const end = start + mb * 1e6
          const { rs, n, first, last, shift, noCall } = splice(cell, cellCentre, d, job.chrom, start, end, depth)
          for (const [arm, pat] of Object.entries(fathers)) {
            const res = await scoreRows(rs, pat, gsm, sibs)
            const all = absences(res)
            // The run of the lost parent that covers most of the stretch, if any.
            const hits = all.filter((a) => a.chrom === job.chrom && a.parent === job.lost && a.start < end && a.end > start)
              .sort((a, b) => (Math.min(b.end, end) - Math.max(b.start, start)) - (Math.min(a.end, end) - Math.max(a.start, start)))
            const hit = hits[0]
            // The copy-loss segment covering most of the stretch, if any: the other channel.
            const allCopy = copyLosses(res)
            const copies = allCopy.filter((a) => a.chrom === job.chrom && a.start < end && a.end > start)
              .sort((a, b) => (Math.min(b.end, end) - Math.max(b.start, start)) - (Math.min(a.end, end) - Math.max(a.start, start)))
            const cp = copies[0]
            const nom = nomination(rs, job.chrom, start, end, res.copyReference ?? null)
            appendFileSync(out, JSON.stringify({
              gsm, arm, mode: INTENSITY_ONLY ? 'intensity' : 'transplant',
              direction: kind.direction, lost: job.lost, chrom: job.chrom, donor: kind.from, mb, depth, start, end, rows: n,
              first, last,
              // What the stretch got, against what the gate asks and what the recipient's own rate is.
              builtShift: Number.isFinite(shift) ? shift : null, noCallIn: Number.isFinite(noCall) ? noCall : null,
              noCallBase: Number.isFinite(cellNoCall) ? cellNoCall : null,
              found: hit ? (hit.printed ? 'printed' : 'withheld') : 'missed',
              runStart: hit?.start ?? null, runEnd: hit?.end ?? null, score: hit?.score ?? null, lrrShift: hit?.lrrShift ?? null,
              lrrZ: hit?.lrrZ ?? null, shortBy: hit?.shortBy ?? null, edges: hit?.edges ?? null,
              foundCopy: cp ? (cp.printed ? 'printed' : 'withheld') : 'missed',
              copyStart: cp?.start ?? null, copyEnd: cp?.end ?? null, copyScore: cp?.score ?? null, copyEdges: cp?.edges ?? null,
              // Nomination and the gate, apart: see `nomination` above.
              ...nom,
              // Runs that the recipient as read does not have and that are not the one built.
              extra: all.filter((a) => a !== hit && !base[arm].has(key(a))).map((a) => `${a.chrom}:${(a.start / 1e6).toFixed(1)}-${(a.end / 1e6).toFixed(1)}:${a.parent}:${a.printed ? 'printed' : 'withheld'}`),
              extraCopy: allCopy.filter((a) => a !== cp && !baseCopy[arm].has(copyKey(a)))
                .map((a) => `${a.chrom}:${(a.start / 1e6).toFixed(1)}-${(a.end / 1e6).toFixed(1)}:${a.printed ? 'printed' : 'withheld'}`),
            }) + '\n')
          }
        }
      }
    }
  }
}
appendFileSync(out, 'DONE\n')
