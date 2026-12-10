/**
 * What a reconstructed parent is wrong about ON THE MARKER SET ITS CONSUMER READS, measured against
 * that parent's own array.
 *
 * WHY THIS IS NOT THE NUMBER ALREADY MEASURED. A reconstruction declares one contamination figure,
 * the share of its calls that are a heterozygous site asserted homozygous, averaged over every
 * marker it retained. The one-parent copy state does not read every marker it retained. It reads S2
 * (oneParentState.addShare): markers where the allele the parent LACKS has founder frequency
 * COMMON_ALLELE_MIN or more. A common minor allele is exactly the condition under which the parent
 * is likely to be genuinely heterozygous, so S2 is the subset a reconstruction is most often wrong
 * about, and the declared figure understates the error on the channel that consumes it.
 *
 * It also asks whether the reconstruction could KNOW this without the parent's array, by scoring
 * oneParentGain.rebuiltHomWeight as a predictor of its own contamination. It cannot: see the
 * RESULT section of audit/rebuild-best-preregistration-2026-12-10.md, where this is rule R8 and it
 * fails its pre-registered bar.
 *
 * The parent's own array is used ONLY to score. Nothing here feeds a call.
 *
 * Run: OM_FATHER=<the parent's measured array> OM_REBUILD=<the reconstruction> \
 *      OM_PANEL_FILE=web/public/panel/founders-gse186441.tsv.gz \
 *      OM_PRODUCTS=<comma-separated product arrays, for the model's per-marker depth> \
 *      node --experimental-strip-types audit/rebuild-s2-contamination.ts
 */
import { readFileSync, existsSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'

const W = new URL('../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const keys = await import(`${W}answerKeys.ts`)
const state = await import(`${W}oneParentState.ts`)
const gain = await import(`${W}oneParentGain.ts`)
const ref = await import(`${W}inferredReference.ts`)

const FATHER = process.env.OM_FATHER
const REBUILD = process.env.OM_REBUILD
const PANEL = process.env.OM_PANEL_FILE
const PRODUCTS = (process.env.OM_PRODUCTS ?? '').split(',').filter(Boolean)
if (!FATHER || !REBUILD || !PANEL || ![FATHER, REBUILD, PANEL].every((p) => existsSync(p))) {
  console.log('rebuild-s2-contamination: OM_FATHER, OM_REBUILD and OM_PANEL_FILE must all be readable. NOT RUN.')
  process.exit(0)
}

const text = (p: string): string => {
  const raw = readFileSync(p)
  return (p.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8')
}

/** Autosomal calls of an array, through the shipped reader, so every dialect this tool reads works. */
function callsOf(path: string): { gt: Map<string, string>; chrom: Map<string, string> } {
  const ls = text(path).split('\n')
  let h = -1
  for (let i = 0; i < 60; i += 1) if (ls[i] && !ls[i].startsWith('#')) { h = i; break }
  const map = ingest.headerMap(ls[h])
  if (!map) throw new Error(`${path}: header carries none of the columns this reader needs`)
  const gt = new Map<string, string>()
  const chrom = new Map<string, string>()
  for (let i = h + 1; i < ls.length; i += 1) {
    const r = ingest.parseRow(ls[i], map)
    if (!r || !/^\d+$/.test(r.chrom)) continue
    if (r.genotype !== 'AA' && r.genotype !== 'BB' && r.genotype !== 'AB') continue
    gt.set(r.probesetId, r.genotype)
    chrom.set(r.probesetId, r.chrom)
  }
  return { gt, chrom }
}

const panel = keys.parsePanel(text(PANEL))
const freqB: ReadonlyMap<string, number> = panel.freqB ?? new Map()
const father = callsOf(FATHER)
const rebuild = callsOf(REBUILD)
console.log(`parent ${father.gt.size} autosomal calls, reconstruction ${rebuild.gt.size}, panel ${freqB.size}`)
const hets = [...father.gt.values()].filter((g) => g === 'AB').length
console.log(`parent heterozygosity ${(hets / father.gt.size).toFixed(4)}`)

/** How many products called a marker homozygous: the model's m. Absent without OM_PRODUCTS. */
const depth = new Map<string, number>()
for (const p of PRODUCTS) {
  if (!existsSync(p)) { console.log(`  product not readable, skipped: ${p}`); continue }
  for (const [id, g] of callsOf(p).gt) {
    if (g === 'AA' || g === 'BB') depth.set(id, (depth.get(id) ?? 0) + 1)
  }
}
if (PRODUCTS.length) console.log(`${PRODUCTS.length} products give a depth for ${depth.size} markers`)

/** The frequency of the allele a call LACKS, which is what addShare splits S1 from S2 on. */
const lacking = (id: string, g: string): number | undefined => {
  const q = freqB.get(id)
  return q === undefined ? undefined : (g === 'AA' ? q : 1 - q)
}

interface Tally { n: number; contam: number; opposite: number; pred: number }
const empty = (): Tally => ({ n: 0, contam: 0, opposite: 0, pred: 0 })
const all = empty()
const inS2 = empty()
const outS2 = empty()
const byChrom = new Map<string, Tally>()

for (const [id, g] of rebuild.gt) {
  if (g !== 'AA' && g !== 'BB') continue        // a reconstruction is homozygous by construction
  const truth = father.gt.get(id)
  if (truth === undefined) continue
  const q = lacking(id, g)
  const m = depth.get(id)
  const s2 = q !== undefined && q >= state.COMMON_ALLELE_MIN
  const add = (t: Tally): void => {
    t.n += 1
    if (truth === 'AB') t.contam += 1
    else if (truth !== g) t.opposite += 1
    // The model the reconstruction could use instead of the truth: the chance this asserted
    // homozygote is really a heterozygous site, from the founder frequency and the depth alone.
    if (q !== undefined && m !== undefined) t.pred += 1 - gain.rebuiltHomWeight(q, m)
  }
  add(all)
  add(s2 ? inS2 : outS2)
  if (s2) {
    const c = rebuild.chrom.get(id)!
    let t = byChrom.get(c)
    if (!t) byChrom.set(c, t = empty())
    add(t)
  }
}

const show = (label: string, t: Tally): void => {
  console.log(`  ${label.padEnd(26)} n=${String(t.n).padStart(7)}  contamination ${(t.contam / t.n).toFixed(5)}`
    + `  opposite ${(t.opposite / t.n).toFixed(5)}`
    + (t.pred > 0 ? `  model predicts ${(t.pred / t.n).toFixed(5)}` : ''))
}
console.log(`\nshared markers ${all.n}, which is ${(all.n / father.gt.size).toFixed(4)} of the parent's array`)
show('every shared marker', all)
show('S2, what r is read on', inS2)
show('outside S2', outS2)
console.log(`\n  S2 is ${(inS2.n / all.n).toFixed(4)} of the shared markers and carries `
  + `${(inS2.contam / inS2.n / (all.contam / all.n)).toFixed(2)}x the contamination of the whole set.`)
console.log(`  pAgree at the depths this reconstruction required: `
  + [5, 6, 7, 8].map((m) => `m=${m} ${ref.pAgree(m).toFixed(4)}`).join(', '))

console.log('\nchrom    S2 n   measured   model      ratio')
const rows = [...byChrom].filter(([, t]) => t.n >= 50).sort((a, b) => Number(a[0]) - Number(b[0]))
for (const [c, t] of rows) {
  const o = t.contam / t.n
  const p = t.pred / t.n
  console.log(`${c.padStart(5)}  ${String(t.n).padStart(6)}   ${o.toFixed(5)}    ${p.toFixed(5)}`
    + `    ${p > 0 ? (o / p).toFixed(2) : 'n/a'}`)
}
const med = (xs: number[]): number => xs.slice().sort((a, b) => a - b)[xs.length >> 1]
const obs = rows.map(([, t]) => t.contam / t.n)
console.log(`\nmeasured S2 contamination per chromosome: median ${med(obs).toFixed(5)}, `
  + `worst ${Math.max(...obs).toFixed(5)}, which is ${(Math.max(...obs) / med(obs)).toFixed(1)}x the median`)
const worstBy = (f: (t: Tally) => number): string[] =>
  rows.slice().sort((a, b) => f(b[1]) - f(a[1])).slice(0, 3).map(([c]) => `chr${c}`)
if (rows.some(([, t]) => t.pred > 0)) {
  console.log(`  the model's worst three:   ${worstBy((t) => t.pred / t.n).join(', ')}`)
  console.log(`  the measured worst three: ${worstBy((t) => t.contam / t.n).join(', ')}`)
  // Spearman, which is what rule R8's third criterion is stated on.
  const rank = (f: (t: Tally) => number): Map<string, number> => {
    const order = rows.slice().sort((a, b) => f(a[1]) - f(b[1]))
    return new Map(order.map(([c], i) => [c, i]))
  }
  const a = rank((t) => t.pred / t.n)
  const b = rank((t) => t.contam / t.n)
  const n = rows.length
  let d2 = 0
  for (const [c, i] of a) d2 += (i - b.get(c)!) ** 2
  console.log(`  Spearman rank correlation model against measured over ${n} autosomes: `
    + `${(1 - (6 * d2) / (n * (n * n - 1))).toFixed(4)}`)
}
