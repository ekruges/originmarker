/**
 * WHERE A RECONSTRUCTED PARENT IS LEAST RELIABLE, as a ranking over chromosomes, scored against
 * that parent's own array.
 *
 * WHY A RANKING AND NOT A FIGURE. `audit/rebuild-best-preregistration-2026-12-10.md` rule R8 had the
 * reference predict its own S2 contamination as an absolute number and failed its own bar: 0.15374
 * predicted against 0.06592 measured, 2.33x against a bar of 1.5. Two of its three criteria passed,
 * both about ORDER. An order is a weaker claim than a number and it is the claim the measurement
 * supports, so it is the claim the reference makes. See
 * `web/src/HONEST-CHANNELS-2026-12-10-rule.md`, item B, for the bars, written before this ran.
 *
 * S2 is markers where the allele the parent LACKS has founder frequency `COMMON_ALLELE_MIN` or
 * more, which is the subset `oneParentState.addShare` reads the copy state from. A common minor
 * allele is exactly the condition under which the parent is genuinely heterozygous, so S2 is the
 * subset a reconstruction of homozygous calls is most often wrong about.
 *
 * The model is `1 - oneParentGain.rebuiltHomWeight(q, m)`, both shipped, needing no parental array.
 * The parent's own array is used ONLY to score. Nothing here feeds a call.
 *
 * THE PRE-REGISTERED CONFIGURATION. The eight products are split into disjoint subsets in the order
 * they are given, and each subset is built by the shipped `ProductSet.build` at the depth the
 * shipped `chooseM` picks for it. A subset holding fewer than `MIN_PRODUCTS` products is a
 * reconstruction the shipped command refuses to write, and is reported as such: it is a stress test
 * of the ranking, not a configuration that ships.
 *
 * Run: OM_FATHER=<the parent's measured array> OM_PANEL_FILE=web/public/panel/founders-gse186441.tsv.gz \
 *      OM_PRODUCTS=<comma-separated product arrays> OM_SPLIT=<products per subset, 0 for whole> \
 *      node --experimental-strip-types --max-old-space-size=6144 audit/rebuild-rank.ts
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
const PANEL = process.env.OM_PANEL_FILE
const PRODUCTS = (process.env.OM_PRODUCTS ?? '').split(',').filter(Boolean)
const SPLIT = Number(process.env.OM_SPLIT ?? '0')
/** Chromosomes under this many retained S2 markers are not ranked. Inherited from
 *  audit/rebuild-s2-contamination.ts, which already uses it. */
const MIN_S2 = 50
/** How many chromosomes the statement names. Inherited from R8's second criterion. */
const NAMED = 3
/** Bar B1: how many of the named must be among the measured worst this many. */
const WORST_WINDOW = 6
const B1_MIN_HITS = 2
/** Bar B2: the named chromosomes' median contamination against the rest's. */
const B2_FOLD = 1.5
/** Bar B3. */
const B3_SPEARMAN = 0.5

if (!FATHER || !PANEL || !PRODUCTS.length || ![FATHER, PANEL, ...PRODUCTS].every((p) => existsSync(p))) {
  console.log('rebuild-rank: OM_FATHER, OM_PANEL_FILE and OM_PRODUCTS must all be readable. NOT RUN.')
  process.exit(0)
}

const text = (p: string): string => {
  const raw = readFileSync(p)
  return (p.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8')
}

interface Row { id: string; chrom: string; pos: number; genotype: string }

/** Autosomal calls of an array, through the shipped reader, so every dialect this tool reads works. */
function rowsOf(path: string): Row[] {
  const ls = text(path).split('\n')
  let h = -1
  for (let i = 0; i < 60; i += 1) if (ls[i] && !ls[i].startsWith('#')) { h = i; break }
  const map = ingest.headerMap(ls[h])
  if (!map) throw new Error(`${path}: header carries none of the columns this reader needs`)
  const out: Row[] = []
  for (let i = h + 1; i < ls.length; i += 1) {
    const r = ingest.parseRow(ls[i], map)
    if (!r || !/^\d+$/.test(r.chrom)) continue
    if (r.genotype !== 'AA' && r.genotype !== 'BB' && r.genotype !== 'AB') continue
    out.push({ id: r.probesetId, chrom: r.chrom, pos: r.pos, genotype: r.genotype })
  }
  return out
}

const panel = keys.parsePanel(text(PANEL))
const freqB: ReadonlyMap<string, number> = panel.freqB ?? new Map()
const father = new Map<string, string>()
for (const r of rowsOf(FATHER)) father.set(r.id, r.genotype)
console.log(`parent ${father.size} autosomal calls, panel ${freqB.size}, products ${PRODUCTS.length}`)

const product = PRODUCTS.map((p) => rowsOf(p))

/** The frequency of the allele a call LACKS, which is what addShare splits S1 from S2 on. */
const lacking = (id: string, g: string): number | undefined => {
  const q = freqB.get(id)
  return q === undefined ? undefined : (g === 'AA' ? q : 1 - q)
}

const median = (xs: readonly number[]): number => {
  const s = [...xs].sort((a, b) => a - b)
  if (!s.length) return NaN
  const h = s.length >> 1
  return s.length % 2 ? s[h] : (s[h - 1] + s[h]) / 2
}

interface Tally { n: number; contam: number; pred: number }

function run(label: string, idx: readonly number[]): void {
  const ps = new ref.ProductSet()
  for (const i of idx) {
    const slot = ps.begin(PRODUCTS[i])
    const band = { inBand: 0, total: 0 }
    for (const r of product[i]) {
      ps.add(slot, {
        probesetId: r.id, chrom: r.chrom, pos: r.pos, genotype: r.genotype,
        baf: null, log2R: null, copyNumber: null,
      } as never, band)
    }
    ps.end(slot, band)
  }
  const mMin = ps.chooseM().mMin
  const built = ps.build(mMin, [], undefined, freqB)
  // The model's per-marker depth: how many of THESE products called the marker homozygously, which
  // is the same m `build` counted.
  const depth = new Map<string, number>()
  for (const i of idx) {
    for (const r of product[i]) if (r.genotype !== 'AB') depth.set(r.id, (depth.get(r.id) ?? 0) + 1)
  }

  const byChrom = new Map<string, Tally>()
  const all: Tally = { n: 0, contam: 0, pred: 0 }
  let scored = 0
  for (const [id, g] of built.genotype) {
    const truth = father.get(id)
    if (truth === undefined) continue
    scored += 1
    const q = lacking(id, g)
    const m = depth.get(id)
    if (q === undefined || m === undefined || q < state.COMMON_ALLELE_MIN) continue
    const chrom = ps.locus(id)?.chrom
    if (!chrom) continue
    let t = byChrom.get(chrom)
    if (!t) byChrom.set(chrom, t = { n: 0, contam: 0, pred: 0 })
    for (const x of [t, all]) {
      x.n += 1
      if (truth === 'AB') x.contam += 1
      x.pred += 1 - gain.rebuiltHomWeight(q, m)
    }
  }

  const rows = [...byChrom].filter(([, t]) => t.n >= MIN_S2)
    .map(([c, t]) => ({ chrom: c, measured: t.contam / t.n, model: t.pred / t.n, n: t.n }))
    .sort((a, b) => Number(a.chrom) - Number(b.chrom))

  console.log('')
  console.log(`=== ${label}: ${idx.length} products, mMin ${mMin}, ${built.markers} markers, `
    + `${scored} of them shared with the parent's array`)
  console.log(`    banner contamination ${built.contamination.toFixed(5)}, `
    + `S2 measured ${(all.contam / all.n).toFixed(5)} over ${all.n} markers, `
    + `S2 model ${(all.pred / all.n).toFixed(5)}`
    + (idx.length < ref.MIN_PRODUCTS
      ? `\n    BELOW MIN_PRODUCTS (${ref.MIN_PRODUCTS}): a reconstruction the shipped command refuses `
        + 'to write, so this is a stress test of the ranking and not a shipping configuration' : ''))
  if (rows.length < NAMED + 1) {
    console.log(`    only ${rows.length} chromosomes reach ${MIN_S2} S2 markers: not ranked`)
    return
  }

  console.log('    chrom    S2 n   measured   model')
  for (const r of rows) {
    console.log(`    ${r.chrom.padStart(5)}  ${String(r.n).padStart(6)}   ${r.measured.toFixed(5)}`
      + `    ${r.model.toFixed(5)}`)
  }

  const byModel = [...rows].sort((a, b) => b.model - a.model)
  const byMeasured = [...rows].sort((a, b) => b.measured - a.measured)
  const named = byModel.slice(0, NAMED).map((r) => r.chrom)
  const worst = new Set(byMeasured.slice(0, WORST_WINDOW).map((r) => r.chrom))
  const hits = named.filter((c) => worst.has(c)).length

  const namedMed = median(rows.filter((r) => named.includes(r.chrom)).map((r) => r.measured))
  const restMed = median(rows.filter((r) => !named.includes(r.chrom)).map((r) => r.measured))
  const fold = namedMed / restMed

  // Spearman over the ranked chromosomes, computed as audit/rebuild-s2-contamination.ts does.
  const rank = (f: (r: typeof rows[0]) => number): Map<string, number> =>
    new Map([...rows].sort((a, b) => f(a) - f(b)).map((r, i) => [r.chrom, i]))
  const a = rank((r) => r.model)
  const b = rank((r) => r.measured)
  let d2 = 0
  for (const [c, i] of a) d2 += (i - b.get(c)!) ** 2
  const n = rows.length
  const rho = 1 - (6 * d2) / (n * (n * n - 1))

  console.log(`    named least reliable (model):  ${named.map((c) => `chr${c}`).join(', ')}`)
  console.log(`    measured worst ${WORST_WINDOW}:            `
    + `${byMeasured.slice(0, WORST_WINDOW).map((r) => `chr${r.chrom}`).join(', ')}`)
  console.log(`    B1 named among the measured worst ${WORST_WINDOW}: ${hits} of ${NAMED}`
    + `   ${hits >= B1_MIN_HITS ? 'PASS' : 'FAIL'} (bar ${B1_MIN_HITS})`)
  console.log(`    B2 named median ${namedMed.toFixed(5)} against the rest's ${restMed.toFixed(5)}: `
    + `${fold.toFixed(2)}x   ${fold >= B2_FOLD ? 'PASS' : 'FAIL'} (bar ${B2_FOLD}x)`)
  console.log(`    B3 Spearman over ${n} chromosomes: ${rho.toFixed(4)}   `
    + `${rho >= B3_SPEARMAN ? 'PASS' : 'FAIL'} (bar ${B3_SPEARMAN})`)
}

const whole = PRODUCTS.map((_, i) => i)
if (SPLIT > 0) {
  for (let at = 0; at + SPLIT <= whole.length; at += SPLIT) {
    run(`products ${at + 1} to ${at + SPLIT}`, whole.slice(at, at + SPLIT))
  }
} else {
  run(`all ${whole.length} products`, whole)
}
