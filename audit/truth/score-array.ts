/**
 * The scoring half of the audit runner (run.ts): an array read, its parents read, and the shipped
 * scoreSample run over it, as the page scores it. Nothing here builds a record.
 *
 * Every statement of this file is the root of the scoring closure (audit/gate/closure.ts), so its
 * imports are named: a name used from a module brings in that declaration, not the module.
 */
import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'
import {
  emptyBuildSums, accumulateBuild, buildVerdict, accumulate, accumulateBaf, emptyBafSums,
  finishProfile,
} from '../../web/src/ingest.ts'
import { noParent, emptyParent, collectParentRow, finishParent, emptyCollected, collectRow, parentRoleRefusal, scoreSample } from '../../web/src/scoreSample.ts'
import { parsePanel, panelThrough, parseIdMap, FOUNDER_PANEL_PATH, emptySameHom, addSameHom } from '../../web/src/answerKeys.ts'
import { inferredMark, parseInferredBanner, MARK_BYTES } from '../../web/src/inferredArray.ts'
import { emptyHomTally, addHomozygous } from '../../web/src/informationRatio.ts'
import {
  AXIOM, unreadableLines, missingRequired, recogniseRows, parseMarkerMap, cytoSnp12, mixedChips, useChip,
  type ChipProfile, type OtherChip,
} from '../../web/src/platform.ts'
import { readLines, manySamples } from '../../web/src/reader.ts'
import { notInFile, sayFileScope, type FileGaps } from '../../web/src/fileScope.ts'
import { sexCall } from '../../web/src/sexing.ts'
import { classify } from '../../web/src/parentage.ts'

export const text = (p: string) => { const raw = readFileSync(p); return (p.endsWith('.gz') ? gunzipSync(raw) : raw).toString('utf8') }
export function rows(path: string): any[] {
  const lines = text(path).split('\n')
  const { reader, rows: o } = readLines(lines, other?.markers)
  if (!reader.format) throw new ChipRefused(path, { text: unreadableLines(lines, axiomPanel.freqB),
    causes: missingRequired(reader.firstHeader) })
  if (reader.refusal) throw new ChipRefused(path, { text: reader.refusal, causes: [reader.refusal] })
  const many = manySamples(reader)
  if (many) throw new ChipRefused(path, { text: many, causes: [many] })
  if (reader.said.length) readerSaid.set(path, reader.said)
  unreadOf.set(path, reader.unread)
  checkChip(path, o, reader.missing)
  return o
}
const unreadOf = new Map<string, number>()
/** A file's rows on the chromosomes it holds, against the run's chip: the rows of those
 *  `fileScope.notInFile` names are not read, as on the page; with what the file holds short of the whole. */
function scoped(path: string): { rows: any[]; gaps: FileGaps } {
  const all = rows(path)
  const byChrom = new Map()
  for (const r of all) accumulate(r, byChrom)
  const notIn = notInFile(byChrom, undefined, inferredMark(text(path).slice(0, MARK_BYTES)))
  const out = new Set(notIn)
  return { rows: notIn.length ? all.filter((r) => !out.has(r.chrom)) : all,
    gaps: { notIn, unread: unreadOf.get(path) ?? 0, said: readerSaid.get(path) ?? [] } }
}
/** What the file reader said of each file read (rule I1), by path; a clean file has no entry. */
export const readerSaid = new Map<string, readonly string[]>()
const rawPanel = parsePanel(text(new URL(`../../web/public/${FOUNDER_PANEL_PATH}`, import.meta.url).pathname))
const axiomPanel = panelThrough(rawPanel, AXIOM.PANEL_ID_MAP)
/** The panel as the run's chip reads it. */
export let panel = axiomPanel
const panels = new Map<ChipProfile, typeof panel>([[AXIOM, axiomPanel]])

/**
 * A second chip for this run, from the marker map that places its markers on GRCh37. With none,
 * every array reads as before. An id map is optional and is the older route: with one the chip
 * reads the proven chip's panel re-keyed, without one it reads its own.
 */
let other: OtherChip | undefined
export function useMaps(markerMap: string, idMap?: string): void {
  other = { markers: parseMarkerMap(text(markerMap)),
            profile: cytoSnp12(idMap ? parseIdMap(text(idMap)) : null) }
}
const chipOfPath = new Map<string, ChipProfile>()
/** Every array of a run read as one chip, or the run refused with the cause; the run's chip set. */
export function runChip(paths: readonly (string | undefined)[]): void {
  if (!other) return
  const ps = paths.filter((p): p is string => !!p && p !== '-')
  for (const p of ps) if (!chipOfPath.has(p)) rows(p)
  const mixed = mixedChips(ps.map((p) => ({ role: p.split('/').pop()!, chip: chipOfPath.get(p)!.NAME })))
  if (mixed) throw new ChipRefused(ps[0], { text: mixed, causes: [mixed] })
  const profile = chipOfPath.get(ps[0])!
  useChip(profile)
  // EACH CHIP READS ITS OWN PANEL FILE. A chip with a native panel has its own frequencies on its
  // own ids; only a chip given with an id map reads the proven chip's file re-keyed. Reading
  // rawPanel for both would score the second chip against the proven chip's frequencies.
  if (!panels.has(profile)) {
    panels.set(profile, panelThrough(
      profile.FOUNDER_PANEL_PATH === AXIOM.FOUNDER_PANEL_PATH ? rawPanel
        : parsePanel(text(new URL(`../../web/public/${profile.FOUNDER_PANEL_PATH}`, import.meta.url).pathname)),
      profile.PANEL_ID_MAP))
  }
  panel = panels.get(profile)!
}
export class ChipRefused extends Error {
  file: string; call: any
  constructor(file: string, call: any) { super(call.text); this.file = file; this.call = call }
}
/** The same recognition the page runs, from the rows already read. Throws on another chip. */
function checkChip(path: string, rs: any[], missing: readonly string[]) {
  const b = emptyBuildSums()
  for (const r of rs) accumulateBuild(r, b)
  const call = recogniseRows(rs, buildVerdict(b), missing, axiomPanel.freqB, other)
  if (!call.proven) throw new ChipRefused(path, call)
  chipOfPath.set(path, call.profile)
}
const parents = new Map<string, any>()
/** A parent's file short of the whole, by its index, as the page keeps it. */
const parentGaps = new Map<object, FileGaps>()
export function parentIndex(path: string, role: 'paternal' | 'maternal' = 'paternal') {
  if (path === '-') return noParent()
  if (parents.has(path)) return parents.get(path)
  const banner = parseInferredBanner(text(path).slice(0, MARK_BYTES)) ?? undefined
  const acc = emptyParent()
  const byChrom = new Map(); const bafSums = emptyBafSums(); let first = ''
  const { rows: rs, gaps } = scoped(path)
  for (const r of rs) {
    if (!first) first = r.probesetId
    accumulate(r, byChrom); accumulateBaf(r, bafSums); collectParentRow(r, acc)
  }
  const profile = finishProfile(path, byChrom, bafSums, first)
  const idx = finishParent(acc, profile.build.build, banner)
  // The page refuses this file in a parental role; so does the harness. See parentRoleRefusal.
  const { refused } = parentRoleRefusal(profile, !!banner, role)
  if (refused) throw new Error(`${path} is ${refused}`)
  parents.set(path, idx)
  if (gaps.notIn.length || gaps.unread || gaps.said.length) parentGaps.set(idx, gaps)
  return idx
}

// The called autosomal genotypes of an array of the same run, as the page keeps them (acc.myGt): read
// by probe id, held as one byte per probe so a whole run's arrays fit in memory together. Iterable
// with a size, so parentage.agreement walks it as it walks the page's map.
const probeIndex = new Map<string, number>()
const probeChrom: string[] = []
const CODES = ['', 'AA', 'AB', 'BB']
interface Calls { size: number; get(id: string): string | undefined; [Symbol.iterator](): Iterator<[string, string]> }
const callsOf = new Map<string, Calls>()
export function calls(path: string): Calls {
  let m = callsOf.get(path)
  if (!m) {
    const rs = scoped(path).rows.filter((r) => /^\d+$/.test(r.chrom))
    for (const r of rs) {
      if (!probeIndex.has(r.probesetId)) { probeIndex.set(r.probesetId, probeIndex.size); probeChrom.push(r.chrom) }
    }
    const code = new Uint8Array(probeIndex.size)
    for (const r of rs) if (r.genotype !== 'NC') code[probeIndex.get(r.probesetId)!] = CODES.indexOf(r.genotype)
    const at = (i: number | undefined) => (i === undefined || i >= code.length ? undefined : CODES[code[i]] || undefined)
    let size = 0
    for (let i = 0; i < code.length; i++) if (at(i)) size++
    m = {
      size,
      get: (id: string) => at(probeIndex.get(id)),
      *[Symbol.iterator]() { for (const [id, i] of probeIndex) { const g = at(i); if (g) yield [id, g] as [string, string] } },
    }
    callsOf.set(path, m)
  }
  return m
}
// Where each probe sits, as the page's acc.markerPos answers it for the same-genome comparison.
export const chromOf = { get: (id: string) => { const i = probeIndex.get(id); return i === undefined ? undefined : { chrom: probeChrom[i] } } }

/** One array read and collected as the page collects it, short of scoring. */
export function collectArray(id: string, path: string, parentPath: string, otherPath: string | undefined,
  role?: string) {
  runChip([path, parentPath, otherPath])
  const pat = parentIndex(parentPath, role === 'maternal' ? 'maternal' : 'paternal')
  const mat = otherPath ? parentIndex(otherPath, role === 'maternal' ? 'paternal' : 'maternal') : null
  const acc = emptyCollected(pat, mat, panel as never)
  const byChrom = new Map(); const bafSums = emptyBafSums(); const builds = emptyBuildSums(); let first = ''
  const sameHom = emptySameHom(); const homTally = emptyHomTally()
  const { rows: rs, gaps } = scoped(path)
  for (const r of rs) {
    if (!first) first = r.probesetId
    accumulate(r, byChrom); accumulateBaf(r, bafSums); collectRow(r, pat, mat, acc as never)
    accumulateBuild(r as never, builds)
    if (!/^\d+$/.test(r.chrom)) continue
    const p = panel.get(r.probesetId)
    if (p) { addSameHom(sameHom, r.genotype, p, p); addHomozygous(homTally, r.genotype, p) }
  }
  const profile = finishProfile(id, byChrom, bafSums, first, builds)
  return { pat, mat, acc, profile, sameHom, homTally, gaps }
}

/** One array scored as the page scores it, with the mother's genome-wide reading where both parents
 * are loaded, read as the page reads it, so a record can be built without the mother's tally. */
export async function scoreArray(id: string, path: string, parentPath: string, otherPath: string | undefined,
  role: string | undefined, sibPaths: string[]) {
  const { pat, mat, acc, profile, sameHom, homTally, gaps } = collectArray(id, path, parentPath, otherPath, role)
  const res = await scoreSample({ acc, profile, pat, mat, soloRole: role === 'maternal' ? 'maternal' : 'paternal',
    sibs: sibPaths.map(calls),
    sampleName: id, log: () => {} } as never) as any
  const maternal = (acc as any).tm && mat
    ? classify((acc as any).tm, mat.heterozygosity, { role: 'maternal', yBearing: sexCall((acc as any).sex).yBearing }) : null
  // What the result says of the files' scope, as the page says it: fileScope.sayFileScope.
  sayFileScope(res, profile, gaps, [[parentGaps.get(pat), role === 'maternal' ? 'mother' : 'father', res],
    [mat ? parentGaps.get(mat) : undefined, 'mother', maternal ?? undefined]])
  return { pat, mat, acc, profile, sameHom, homTally, res, maternal }
}
