/**
 * Answer keys: markers whose right answer is known before the sample is read, measured per cell.
 *
 * WHY. Every quality gate this tool had compared a number to a line chosen once, on other material:
 * a heterozygosity ceiling derived from bulk drop-in, a heterozygous fraction under which a chromosome
 * counts as one copy. On a cell whose error rates differ from the material the line was drawn on, the
 * line refuses real calls or admits false ones, and nothing in the output says which. An answer key
 * measures the error on THIS cell, at markers where the parents have already said what the right
 * answer is, so a claim can be judged against what this array actually does.
 *
 * SAME-HOMOZYGOTE MARKERS. Where both measured parents carry the same homozygote, the sample can only
 * be that homozygote: no parent, no relative and no recombination can put another allele there. So a
 * heterozygous call is DROP-IN, and the opposite homozygote is an outright ERROR, the rate at which an
 * allele absent from the template appears as a homozygous call. That second rate is what a lost
 * parent's allele should read on a chromosome that has lost that parent's copy.
 *
 * Measured by the over-refusal consult on GSE148488: drop-in 0.220 to 0.307 on the seven cells refused
 * by the heterozygosity ceiling against a 0.020 median on admitted cells, wrong homozygote 0.007 to
 * 0.039 on the same seven. Both need two MEASURED bulk parents; a reconstructed parent is homozygous at
 * markers where the real one is not, and those markers would read as errors that are not.
 */
import { CHIP, onChip } from './platform.ts'
import type { AB } from './informativity.ts'
import { isGzip } from './fileLines.ts'

export interface SameHomTally {
  /** Called sample genotypes at markers where both parents are the same homozygote. */
  n: number
  /** Of those, heterozygous: drop-in. */
  het: number
  /** Of those, the opposite homozygote: an allele absent from the template, called homozygous. */
  wrong: number
}

export const emptySameHom = (): SameHomTally => ({ n: 0, het: 0, wrong: 0 })

export const addSameHom = (t: SameHomTally, sample: AB | null, fa: AB | null, mo: AB | null): void => {
  if (fa !== mo || (fa !== 'AA' && fa !== 'BB')) return
  if (sample !== 'AA' && sample !== 'AB' && sample !== 'BB') return
  t.n += 1
  if (sample === 'AB') t.het += 1
  else if (sample !== fa) t.wrong += 1
}

/** Heterozygous calls where there can be none. */
export const dropIn = (t: SameHomTally): number => (t.n ? t.het / t.n : NaN)

/** Same-homozygote markers needed before drop-in is a measurement. A cell carries hundreds of
 *  thousands; under this the parents barely overlap and the rate is not used. */
export let MIN_SAME_HOM = CHIP.MIN_SAME_HOM

/**
 * Put a panel drop-in on the scale of the drop-in read between measured parents.
 *
 * The panel reads slightly HIGH: a founder panel's shared homozygote is occasionally a variant every
 * founder lacks and the sample carries, so a real heterozygote is counted as drop-in. Measured over
 * the 31 GSE148488 cells with a published karyotype, each against a panel of four or five unrelated
 * founders built without its own parents: panel = 0.932 x parents + 0.0424, r = 0.9983. Inverted
 * here, so a reading made with no parent at all is the reading two parents would have given.
 */
export let PANEL_DROPIN_SLOPE = CHIP.PANEL_DROPIN_SLOPE
export let PANEL_DROPIN_INTERCEPT = CHIP.PANEL_DROPIN_INTERCEPT

/** How a panel's drop-in reading maps onto the parent-based one: panel = slope x parents + intercept. */
export interface PanelCalibration { slope: number; intercept: number }

/**
 * THE CALIBRATION BELONGS TO THE PANEL, not to the code. The intercept is real heterozygosity at
 * variants that panel's founders happen to share, so it depends on who the founders are and on the
 * population being read. The shipped panel states its own in its header; the line above, measured
 * on the validation panels, is the fallback for a panel that states none.
 */
export const DEFAULT_CALIBRATION: PanelCalibration = {
  slope: PANEL_DROPIN_SLOPE, intercept: PANEL_DROPIN_INTERCEPT,
}

export const onParentScale = (panelDropIn: number, cal: PanelCalibration = DEFAULT_CALIBRATION): number =>
  Number.isFinite(panelDropIn)
    ? Math.min(1, Math.max(0, (panelDropIn - cal.intercept) / cal.slope))
    : NaN

/**
 * A founder panel as shipped: a header, then one line per marker, its probeset and the allele every
 * founder carries on both chromosomes. Any columns between are ignored, so the builder may carry the
 * chromosome for its own checks. One parser for the browser and the command line, so the two cannot
 * read the same file differently.
 */
/**
 * The panel as the stage reads it: markers where every founder is the same homozygote. A FREQUENCY
 * panel also carries each marker's founder B-allele frequency, which the one-parent allele state needs
 * (alleleState.ts); a panel of shared homozygotes alone has none.
 */
export type FounderPanel = Map<string, 'AA' | 'BB'> & {
  calibration?: PanelCalibration
  freqB?: Map<string, number>
}

/** Founders that must be called at a marker before a frequency of exactly 0 or 1 counts as
 *  monomorphic. Under this a shared homozygote is a few people agreeing, not a population. */
export let MIN_FOUNDERS_CALLED = CHIP.MIN_FOUNDERS_CALLED

export function parsePanel(text: string): FounderPanel {
  const out: FounderPanel = new Map<string, 'AA' | 'BB'>()
  const lines = text.split('\n')
  let frequencies = false
  for (let i = 0; i < lines.length; i += 1) {
    const l = lines[i]
    if (!l) continue
    // `# calibration slope=0.932 intercept=0.0645`: the panel's own line, measured on it.
    if (l.startsWith('#')) {
      const m = /slope=([0-9.]+)\s+intercept=([0-9.]+)/.exec(l)
      if (m) out.calibration = { slope: Number(m[1]), intercept: Number(m[2]) }
      continue
    }
    if (l.startsWith('probeset')) {
      // `probeset  freqB  n` is a frequency panel; `probeset  allele` a panel of shared homozygotes.
      frequencies = /\tfreqB\b/.test(l)
      if (frequencies) out.freqB = new Map()
      continue
    }
    const tab = l.indexOf('\t')
    if (tab < 0) continue
    if (frequencies) {
      const [id, f, n] = l.split('\t')
      const q = Number(f)
      if (!Number.isFinite(q)) continue
      out.freqB!.set(id, q)
      if (Number(n) >= MIN_FOUNDERS_CALLED) {
        if (q === 0) out.set(id, 'AA')
        else if (q === 1) out.set(id, 'BB')
      }
      continue
    }
    const allele = l.slice(l.lastIndexOf('\t') + 1).trim()
    if (allele === 'A') out.set(l.slice(0, tab), 'AA')
    else if (allele === 'B') out.set(l.slice(0, tab), 'BB')
  }
  return out
}

/**
 * One chip's marker ids joined to the panel's: for each of its markers, the panel marker it is and
 * whether its B allele is the panel's A. Built offline from public references (the panel chip's
 * annotation by dbSNP id, and the alleles' nucleotides), one file per chip, never per sample.
 */
export type PanelIdMap = ReadonlyMap<string, { id: string; flip: boolean }>

/** `marker  panelId  flip(0|1)` lines; `#` lines are notes. */
export function parseIdMap(text: string): PanelIdMap {
  const out = new Map<string, { id: string; flip: boolean }>()
  for (const l of text.split('\n')) {
    if (!l || l.startsWith('#')) continue
    const [m, id, f] = l.split('\t')
    if (m && id && (f === '0' || f === '1')) out.set(m, { id, flip: f === '1' })
  }
  return out
}

/**
 * The panel as one chip's markers read it. With no map (the panel's own chip) it is the panel
 * itself, the same object. With one, a panel keyed by that chip's ids: a flipped marker's
 * frequency is one less the panel's, and its shared homozygote is the other one. A marker the map
 * does not join is not in it.
 */
export function panelThrough(panel: FounderPanel, map: PanelIdMap | null): FounderPanel {
  if (!map) return panel
  const out: FounderPanel = new Map<string, 'AA' | 'BB'>()
  if (panel.calibration) out.calibration = panel.calibration
  if (panel.freqB) out.freqB = new Map()
  for (const [m, { id, flip }] of map) {
    const q = panel.freqB?.get(id)
    if (q !== undefined) out.freqB!.set(m, flip ? 1 - q : q)
    const h = panel.get(id)
    if (h) out.set(m, flip ? (h === 'AA' ? 'BB' : 'AA') : h)
  }
  return out
}

/**
 * Where the shipped panel lives, relative to the site root and to the repository's web/public.
 *
 * RENAME THE FILE WHEN ITS CONTENTS CHANGE. The CDN in front of both hosts caches it under this name,
 * a 404 included: on the release that first shipped it, the URL answered 404 from cache for minutes
 * after the file was live, and the app would have fallen back to no panel. A new name is a new entry.
 */
export let FOUNDER_PANEL_PATH = CHIP.FOUNDER_PANEL_PATH

/**
 * The panel's text from a fetched body, whether the host sent the gzip bytes or inflated them in
 * transit. Read from the magic number rather than the filename, because both are correct and only
 * the bytes say which arrived: a host that serves this file with Content-Encoding: gzip delivers it
 * already inflated, and the development server does.
 *
 * READ AS AN ARRAY BUFFER, NOT AS A BLOB. `Response.blob()` stages a body of this size through the
 * browser's blob store, which needs room on the volume holding the browser profile, and on a nearly
 * full volume that call fails outright: with 6.9 MB free it fails where `arrayBuffer()` on the same
 * file in the same page succeeds. A buffer stays in the page and needs no such room. The failure is
 * silent in the sense that matters, because the result is kept for the page: see loadFounderPanel.
 */
export async function panelText(body: ArrayBuffer): Promise<string> {
  if (isGzip(new Uint8Array(body, 0, Math.min(2, body.byteLength)))) {
    return new Response(new Blob([body]).stream().pipeThrough(new DecompressionStream('gzip'))).text()
  }
  return new TextDecoder().decode(body)
}

/**
 * The shipped panel, fetched once.
 *
 * NULL MEANS THE PANEL COULD NOT BE READ, AND THAT IS NOT A STATE TO CARRY ON IN. It used to be:
 * without a panel the stage behaved as it did before panels existed. Since then the chip check
 * (platform.ts), the per-chromosome parent check, the one-parent copy states and the drop-in that
 * the material is read with all rest on it, so a run without it reports different calls, a
 * different material and a different sex without saying so. Every caller in the page refuses the
 * file instead: see platform.PANEL_UNREADABLE.
 */
let panelPromise: Promise<FounderPanel | null> | null = null
export function loadFounderPanel(base = ''): Promise<FounderPanel | null> {
  panelPromise ??= (async () => {
    try {
      const res = await fetch(base + FOUNDER_PANEL_PATH)
      if (!res.ok) return null
      return panelThrough(parsePanel(await panelText(await res.arrayBuffer())), CHIP.PANEL_ID_MAP)
    } catch {
      return null
    }
  })()
  return panelPromise
}

/** These constants follow the chip of the run: see platform.useChip. */
onChip((p) => {
  MIN_SAME_HOM = p.MIN_SAME_HOM
  PANEL_DROPIN_SLOPE = p.PANEL_DROPIN_SLOPE
  PANEL_DROPIN_INTERCEPT = p.PANEL_DROPIN_INTERCEPT
  MIN_FOUNDERS_CALLED = p.MIN_FOUNDERS_CALLED
  FOUNDER_PANEL_PATH = p.FOUNDER_PANEL_PATH
  // The memo above holds ONE chip's panel. Two chips share neither the file nor the id map, so a
  // chip change has to drop it: without this the second chip is read against the first chip's
  // frequencies and nothing says so.
  panelPromise = null
})
