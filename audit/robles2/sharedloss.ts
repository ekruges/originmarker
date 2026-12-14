/**
 * Did the per-probe reference swallow a real loss shared by many cells at the heavily targeted cuts?
 *
 * THE CUTS HERE ARE NOT RANDOM COORDINATES. A handful are targeted in hundreds of cells, so a real
 * loss shared by many of them would sit in the cohort median and be subtracted away, and the
 * detector would then read those very sites as clean.
 *
 * THE BASELINE IS NOT ZERO, AND THAT IS THE WHOLE DIFFICULTY. Probe bias is a static SPATIALLY
 * CORRELATED field, so the reference's own median over a megabase is not expected to be zero: it
 * has local structure by construction. So each site's level is reported against the spread of the
 * reference's own level over windows of the same width everywhere else, which is the only baseline
 * that says whether a site is unusual.
 *
 * A measurement, printed whatever it says, never a gate. Run from the repo root:
 *   node --experimental-strip-types audit/robles2/sharedloss.ts <reference.tsv> <sites.tsv> [kb]
 * sites.tsv: label<TAB>chrom<TAB>pos.
 */
import { readFileSync } from 'node:fs'
const W = new URL('../../web/src/', import.meta.url).pathname
const { parseReference, sharedLoss } = await import(`${W}probeRef.ts`)
const { median, mad } = await import(`${W}intensityNull.ts`)
const windowBp = (Number(process.argv[4]) || 1000) * 1_000
const ref = parseReference(readFileSync(process.argv[2], 'utf8'))
const sites = readFileSync(process.argv[3], 'utf8').split('\n').filter(Boolean)
  .map((l) => l.split('\t')).map(([label, chrom, pos]) => ({ label, chrom, posBp: Number(pos) }))

// The reference's own level over windows of the same width, stepped across every chromosome it
// holds: the population a site's level is unusual or ordinary against.
const walk: number[] = []
for (const [, r] of ref) {
  for (let lo = 0; lo < r.pos.length;) {
    let hi = lo
    while (hi < r.pos.length && r.pos[hi] - r.pos[lo] < 2 * windowBp) hi++
    if (hi - lo >= 20) {
      const vals: number[] = []
      for (let i = lo; i < hi; i++) vals.push(r.med[i])
      walk.push(median(vals))
    }
    lo = hi
  }
}
const centre = median(walk)
const scale = mad(walk)
console.log(`# the reference's own level over ${(2 * windowBp / 1e6).toFixed(1)} Mb windows: `
  + `centre ${centre.toFixed(5)}, robust spread ${scale.toFixed(5)}, over ${walk.length} windows`)
console.log('label\tchrom\tpos\treference_log2\tz_against_the_reference\tcopies\tprobes')
for (const [i, s] of sharedLoss(ref, sites, windowBp).entries()) {
  const z = (s.reference - centre) / scale
  console.log(`${sites[i].label}\t${s.chrom}\t${s.posBp}\t${s.reference.toFixed(5)}`
    + `\t${z.toFixed(2)}\t${(s.reference / 0.39).toFixed(3)}\t${s.markers}`)
}
