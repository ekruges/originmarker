/**
 * How much structure each real array's allele channel carries, measured with the shipped statistic.
 *
 * Bar A5 of `web/src/HONEST-CHANNELS-2026-12-10-rule.md`: the distribution of `bandDeviation` over
 * every real array reachable, by material, with the count that the shipped gate declines. Reported
 * whatever it shows, a distribution continuous across the cut included, because the cut is the
 * band's own arithmetic and so is not available to move.
 *
 * It reads the shipped accumulator rather than recomputing the mean, so the number printed here is
 * the number `scoreSample` acts on. A harness that re-derives a statistic can agree with the rule
 * and disagree with the code.
 *
 * Run: OM_TRIOS=/root/trios OM_DIR=<label>=<dir>,<label>=<dir> \
 *        node --experimental-strip-types --max-old-space-size=6144 audit/allele-channel-survey.ts
 */
import { readFileSync, existsSync, readdirSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import { join } from 'node:path'

const W = new URL('../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const channel = await import(`${W}alleleChannel.ts`)

const TRIOS = process.env.OM_TRIOS
const DIRS = (process.env.OM_DIR ?? '').split(',').filter(Boolean)

/** One array's band deviation and how many readings it rests on, through the shipped accumulator. */
function measure(path: string): { dev: number; n: number; markers: number } {
  const raw = path.endsWith('.gz')
    ? gunzipSync(readFileSync(path)).toString('utf8') : readFileSync(path, 'utf8')
  const ls = raw.split('\n')
  let h = -1
  for (let i = 0; i < 60; i += 1) if (ls[i] && !ls[i].startsWith('#')) { h = i; break }
  const map = ingest.headerMap(ls[h])
  if (!map) throw new Error(`${path}: header carries none of the columns this reader needs`)
  const s = ingest.emptyBafSums()
  let markers = 0
  for (let i = h + 1; i < ls.length; i += 1) {
    const r = ingest.parseRow(ls[i], map)
    if (!r) continue
    markers += 1
    ingest.accumulateBaf(r, s)
  }
  return { dev: ingest.bandDeviation(s), n: s.nBandDev, markers }
}

const q = (xs: number[], p: number): number => {
  const s = xs.filter(Number.isFinite).sort((a, b) => a - b)
  return s.length ? s[Math.min(s.length - 1, Math.floor(p * s.length))] : NaN
}

interface Row { label: string; id: string; dev: number; n: number; markers: number }
const rows: Row[] = []

const add = (label: string, id: string, path: string): void => {
  try {
    const m = measure(path)
    rows.push({ label, id, dev: m.dev, n: m.n, markers: m.markers })
  } catch (e) {
    console.log(`  unreadable, skipped: ${id} (${(e as Error).message})`)
  }
}

console.log('THE CUT IS THE BAND\'S OWN ARITHMETIC: a reading uniform over the band sits a mean')
console.log(`${channel.NO_STRUCTURE_DEVIATION.toFixed(3)} from 0.5, which is a quarter of the band's `
  + `width (${channel.MID_BAND_LO} to ${channel.MID_BAND_HI}).`)
console.log(`The gate declines the channel at or over that. Unamplified DNA reads `
  + `${channel.BULK_DEVIATION_LO} to ${channel.BULK_DEVIATION_HI}.`)
console.log('')

if (TRIOS && existsSync(join(TRIOS, 'trio_manifest_full.csv'))) {
  const lines = readFileSync(join(TRIOS, 'trio_manifest_full.csv'), 'utf8').trim().split('\n')
  const head = lines[0].split(',')
  const col = (n: string): number => head.indexOf(n)
  for (const l of lines.slice(1)) {
    const f = l.split(',')
    const gsm = f[col('gsm')]
    const path = join(TRIOS, `${gsm}.probes.gz`)
    if (!gsm || !existsSync(path)) continue
    const role = f[col('role')]
    const pron = f[col('pronucleus')]
    const label = role === 'parent' ? 'GSE148488 bulk adult donor'
      : pron ? 'GSE148488 pronucleus (haploid, amplified)'
        : 'GSE148488 embryo cell (amplified)'
    add(label, gsm, path)
  }
} else {
  console.log('GSE148488 NOT INCLUDED: OM_TRIOS unreadable.')
}

for (const spec of DIRS) {
  const at = spec.indexOf('=')
  const label = spec.slice(0, at)
  const dir = spec.slice(at + 1)
  if (!existsSync(dir)) { console.log(`${label} NOT INCLUDED: ${dir} unreadable.`); continue }
  for (const f of readdirSync(dir).sort()) {
    if (!/\.(probes|txt|tsv|probes\.txt)(\.gz)?$/.test(f)) continue
    add(label, f.replace(/\..*$/, ''), join(dir, f))
  }
}

// Per-array values, for a rule that has to JOIN this statistic to a claim the census scored.
// The aggregates below cannot answer "did this array's channel decline AND did it call a gain".
if (process.env.OM_ROWS) {
  const { writeFileSync } = await import('node:fs')
  writeFileSync(process.env.OM_ROWS,
    'label\tgsm\tdeviation\treadings\tmarkers\tdeclined\n'
    + rows.map((r) => [r.label, r.id, r.dev.toFixed(6), r.n, r.markers,
      channel.alleleChannelFlat(r.dev) ? 'yes' : 'no'].join('\t')).join('\n') + '\n')
  console.log(`per-array values written to ${process.env.OM_ROWS}`)
}

const groups = [...new Set(rows.map((r) => r.label))]
console.log('')
console.log('material                                     n    min      p25      median   p75      max      declined')
for (const g of groups) {
  const xs = rows.filter((r) => r.label === g).map((r) => r.dev)
  const declined = rows.filter((r) => r.label === g && channel.alleleChannelFlat(r.dev)).length
  console.log(`${g.padEnd(44)} ${String(xs.length).padStart(3)}  `
    + [0, 0.25, 0.5, 0.75, 1].map((p) => q(xs, p === 1 ? 0.999 : p).toFixed(4).padEnd(8)).join(' ')
    + ` ${declined} of ${xs.length}`)
}

console.log('')
console.log('Every array, sorted by how much structure its channel carries:')
for (const r of rows.slice().sort((a, b) => a.dev - b.dev)) {
  console.log(`  ${r.dev.toFixed(4)}  ${channel.alleleChannelFlat(r.dev) ? 'DECLINED' : 'used    '}  `
    + `${String(r.n).padStart(7)} readings in band   ${r.label}`)
}
