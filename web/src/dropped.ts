/**
 * What the drop box hands the page: one readable per-sample table for every sample dropped.
 *
 * THE RULE THIS IS BUILT TO, written before it: web/src/USABLE-FORMATS-2026-12-10-rule.md, part B.
 * It completes the two items web/src/FMT-UNIVERSAL-rule.md left open and named.
 *
 * The page's model is one file of lines to one sample, and both pages read a sample by streaming it
 * through `fileLines.eachLine`. Two of the things the conversion layer reads do not fit that
 * model, and before this module neither reached the page at all:
 *
 *   A PLINK SET IS SEVERAL FILES THAT ARE ONE SAMPLE. `.bed/.bim/.fam` or `.ped/.map`. The
 *   conversion exists already, in `reader.readFileset`, and the command line calls it. What was
 *   missing was grouping: nothing told the page that three dropped files were one sample.
 *
 *   THREE FORMATS CARRY NO POSITION. An Affymetrix calls matrix, an Illumina raw intensity matrix
 *   and a whole-genome summary matrix carry marker identifiers only, so without a chip's marker map
 *   every row of them is dropped by name. The command line takes a map as an argument; the page had
 *   no map to take.
 *
 * Both are answered in the same place and in the same way: what was dropped is normalised HERE into
 * the one shape the page already reads, and nothing downstream changes. A converted sample is a
 * `File` of the wide per-sample table `reader.wide` reads, so it profiles, gates, scores and
 * re-reads exactly as a dropped export does.
 *
 * NAMES GROUP, BYTES DECIDE. `FMT-UNIVERSAL-rule.md` fixes that a format is recognised from the
 * bytes and that a file name decides nothing, and that stands. Grouping is a different question: a
 * drop box has nothing but names to tell two samples' `.bed` files apart, and naming the file a set
 * is missing needs a name too. So a name proposes a group and `reader.filesetPart` reading the bytes
 * decides whether the file is a part of a set at all.
 *
 * NOTHING IS PLACED AT A GUESS. A marker the map does not hold is dropped by name, and so is one the
 * map holds with no GRCh37 place. That is `reader.ts` as it already stands and this module adds no
 * path around it.
 *
 * WHAT THE ROUND TRIP LOSES, named in part B4 of the rule file rather than discovered later:
 * `TableRow.alleles`, the nucleotide pair, which the wide table has no column for and which no
 * module of the page reads; and `rawGenotype`, which becomes the A/B-space token except on a row
 * whose genotype was unreadable, where the file's own token is written through so the row stays
 * unreadable rather than becoming a clean no-call.
 *
 * Self-check:  node src/dropped.check.ts
 */
import { panelText } from './answerKeys.ts'
import { eachLine, isGzip } from './fileLines.ts'
import { CHIP, parseMarkerMap, type MarkerMap } from './platform.ts'
import {
  FORMAT_NAME, filesetPart, lineReader, manySamples, readFileset,
  type Format, type LineReader, type TableRow,
} from './reader.ts'
import { sha256 } from './syngamyPdf.ts'

/** The formats that carry marker identifiers and no position, so a marker map is the only thing
 *  that can place their rows. From the channel table of FMT-UNIVERSAL-rule.md, not from a guess. */
export const POSITIONLESS: ReadonlySet<Format> = new Set<Format>([
  'calls-matrix', 'intensity-matrix', 'summary-matrix',
])

/** The two shapes a plink set comes in, each in the order a refusal names them. */
export const PLINK_SETS = [['bed', 'bim', 'fam'], ['ped', 'map']] as const
const PLINK_EXT = new Set<string>([...PLINK_SETS[0], ...PLINK_SETS[1]])

/**
 * How much of a file is read to resolve its header and, for a plink part, to recognise its shape.
 *
 * Generous by two orders of magnitude over both: a header is the first line of the file, and
 * `plink.plinkRole` reads 8 KB. It is this large because a gzipped file is inflated from a PREFIX
 * of its bytes, and a prefix shorter than one deflate block inflates to nothing at all.
 */
export const HEAD_BYTES = 1 << 18

/** The head of a file, inflated where it is gzipped. The magic number decides, never the name: see
 *  fileLines.ts, which exists because a gzipped drop used to fail in silence.
 *
 *  A gzip PREFIX inflates as far as its last complete block and then fails. What it gave before
 *  failing is the head, which is what this returns, so the failure is the expected ending here and
 *  not an error. */
export async function headBytes(file: File, max = HEAD_BYTES): Promise<Uint8Array> {
  const raw = new Uint8Array(await file.slice(0, max).arrayBuffer())
  if (!isGzip(raw)) return raw
  const reader = new Blob([raw]).stream().pipeThrough(new DecompressionStream('gzip')).getReader()
  const parts: Uint8Array[] = []
  let n = 0
  try {
    for (;;) {
      const { done, value } = await reader.read()
      if (done) break
      parts.push(value as Uint8Array)
      n += (value as Uint8Array).byteLength
    }
  } catch { /* the prefix ended mid-member: the blocks that did inflate are the head */ }
  const out = new Uint8Array(n)
  let at = 0
  for (const p of parts) { out.set(p, at); at += p.byteLength }
  return out
}

/**
 * A reader fed the head of the file and nothing more.
 *
 * Every line of the head is pushed, not just enough to name a format, because two of the verdicts
 * this module acts on are not reachable from the header line: R1 of FMT-UNIVERSAL-rule.md separates
 * a calls matrix from a confidences matrix on the first 20 DATA rows, and the sample count of a
 * matrix is the header but the sample count of a long table is not.
 */
export async function headRead(file: File): Promise<LineReader> {
  const reader = lineReader()
  const lines = new TextDecoder().decode(await headBytes(file)).split('\n')
  // A head cut out of a longer file ends mid-row. This reader is thrown away, but a half row must
  // not be read as a row; a file shorter than the head is whole and its last line is a real one.
  const end = file.size > HEAD_BYTES ? Math.max(0, lines.length - 1) : lines.length
  for (const l of lines.slice(0, end)) reader.push(l)
  return reader
}

/**
 * The marker map of the chip the run is being read on, fetched once per path.
 *
 * FETCHED, NOT BUNDLED. A map of 800,000 markers is tens of megabytes of text, and a module import
 * would put every byte of it in the browser bundle. It is a gzipped file under web/public, which is
 * exactly how the founder panel of the same order is already loaded (`answerKeys.loadFounderPanel`),
 * and it is fetched only when a file's own format carries no position.
 *
 * Keyed by path, so a run switched to another chip's profile gets that chip's map rather than the
 * one already in hand. Null means the map could not be fetched, and the caller then refuses the file
 * instead of reading it unplaced.
 */
const fetched = new Map<string, Promise<MarkerMap | null>>()
export function loadMarkerMap(base = ''): Promise<MarkerMap | null> {
  const path = CHIP.MARKER_MAP_PATH
  if (!path) return Promise.resolve(null)
  let p = fetched.get(path)
  if (!p) {
    p = (async () => {
      try {
        const res = await fetch(base + path)
        if (!res.ok) return null
        return parseMarkerMap(await panelText(await res.arrayBuffer()))
      } catch {
        return null
      }
    })()
    fetched.set(path, p)
  }
  return p
}

/** A token no genotype table reads, written where a row's own token cannot be written through. It
 *  keeps an unreadable genotype unreadable: a clean no-call would say the array failed to call the
 *  marker, which is a different measurement from the reader failing to read the call. */
export const UNREADABLE_TOKEN = 'unreadable'

const cell = (v: number | null | undefined): string => (v === null || v === undefined ? '' : String(v))

/** What a row's genotype column holds. An unreadable call is written as the file's own token where
 *  that is a single word, so the round trip reads it unreadable again for the same reason. */
const genotypeCell = (r: TableRow): string => (r.unreadableGenotype
  ? (/^\S+$/.test(r.rawGenotype) ? r.rawGenotype : UNREADABLE_TOKEN)
  : r.genotype)

/**
 * Rows written out as the wide per-sample table `reader.wide` reads back.
 *
 * A column is written for a channel the rows CARRY and omitted for one they do not, so an absence
 * stays an absence through the round trip and `reader.missing` still names the columns the source
 * lacked. Nothing is defaulted or zeroed to fill a column.
 */
export function tableText(rows: readonly TableRow[], sample: string, notes: readonly string[]): string {
  const id = sample.trim() || 'sample'
  const has = {
    baf: rows.some((r) => r.baf !== null),
    log2r: rows.some((r) => r.log2R !== null),
    x: rows.some((r) => r.x !== null && r.x !== undefined),
    y: rows.some((r) => r.y !== null && r.y !== undefined),
    quality: rows.some((r) => r.quality !== null && r.quality !== undefined),
  }
  const out = [
    ...notes.map((n) => `# ${n}`.trimEnd()),
    ['Name', 'Chr', 'Position', `${id}.GType`,
      ...(has.baf ? [`${id}.B Allele Freq`] : []), ...(has.log2r ? [`${id}.Log R Ratio`] : []),
      ...(has.x ? [`${id}.X Raw`] : []), ...(has.y ? [`${id}.Y Raw`] : []),
      ...(has.quality ? [`${id}.GC Score`] : [])].join('\t'),
  ]
  for (const r of rows) {
    out.push([r.probesetId, r.chrom, Number.isFinite(r.pos) ? String(r.pos) : '', genotypeCell(r),
      ...(has.baf ? [cell(r.baf)] : []), ...(has.log2r ? [cell(r.log2R)] : []),
      ...(has.x ? [cell(r.x)] : []), ...(has.y ? [cell(r.y)] : []),
      ...(has.quality ? [cell(r.quality)] : [])].join('\t'))
  }
  return `${out.join('\n')}\n`
}

export const CONVERTED_MARK = 'OriginMarker-converted-on-loading'

/**
 * The comment lines a converted table opens with.
 *
 * A CONVERTED SAMPLE IS NOT A FILE THE PERSON HAS ON DISK, and a report must not present it as one.
 * Every part dropped is named here with its own byte length and digest, so the report's digest of
 * the converted table covers a document that names theirs, and a reader holding the original files
 * can still follow the chain.
 *
 * It costs one extra read of each part, which `syngamyPdf.sha256` otherwise defers to export time
 * so that dropping a file stays instant. Only a file being CONVERTED pays it, and such a file is
 * read whole in the same step regardless, so the cost is one pass over bytes already in hand.
 */
export async function provenance(parts: readonly File[], what: string): Promise<string[]> {
  const lines = [
    CONVERTED_MARK, '',
    'THIS TABLE WAS CONVERTED WHEN IT WAS LOADED. It is not a vendor export and not a measured',
    'array of its own: it is the rows the files below gave, written in the shape this tool reads.',
    'Every channel is the channel those files carried, and a channel they did not carry is absent',
    'here too, and not one row of it was placed, filled or spelled at a guess.',
    '',
    what,
    '',
  ]
  for (const f of parts) lines.push(`  ${f.name}  ${f.size} bytes  sha256 ${await sha256(f)}`)
  return [...lines, '']
}

/** A dropped file's stem and plink extension, or null where its name carries none. A trailing `.gz`
 *  is taken off first: a part may be dropped compressed, and the stem is the same either way. */
export function plinkName(name: string): { stem: string; ext: string } | null {
  const bare = name.replace(/\.gz$/i, '')
  const dot = bare.lastIndexOf('.')
  if (dot <= 0) return null
  const ext = bare.slice(dot + 1).toLowerCase()
  return PLINK_EXT.has(ext) ? { stem: bare.slice(0, dot), ext } : null
}

/** The refusal for a set that is missing a file, naming every file absent by the name it would
 *  have. See part B3 of the rule file: a refusal that names no file fails this item. */
export function missingText(stem: string, want: readonly string[], missing: readonly string[]): string {
  const names = missing.map((e) => `${stem}.${e}`)
  const whole = want.map((e) => `${stem}.${e}`)
  return `Not scored: ${names.join(' and ')} ${missing.length > 1 ? 'are' : 'is'} missing. `
    + `A plink ${want.length === 3 ? 'binary set' : 'text set'} is ${whole.slice(0, -1).join(', ')} `
    + `and ${whole[whole.length - 1]}, and a set is read whole or not at all.`
}

/** The refusal for a position-less file with no map to place it: the cause, by name, rather than a
 *  file that read as zero markers for no stated reason. */
export const noMapText = (name: string, format: Format): string =>
  `Not scored: ${name} is a ${FORMAT_NAME[format]}, which carries marker identifiers and no `
  + 'position, ' + (CHIP.MARKER_MAP_PATH
    ? `and the ${CHIP.NAME} marker map that would place them could not be loaded. `
    : `and no marker map ships for the ${CHIP.NAME}, so there is nothing to place them with. `)
  + 'Nothing is placed at a guess, so every row of it would be dropped by name.'

/** `n markers`, singular where there is one: the run log is read by people. */
const markersText = (n: number) => `${n.toLocaleString('en-US')} marker${n === 1 ? '' : 's'}`

/** The refusal for a position-less file the map holds no marker of, which is what a file of ANOTHER
 *  chip looks like from here. Says the count it read, so the reader can see it was not an empty file. */
export const nonePlacedText = (name: string, format: Format, markers: number): string =>
  `Not scored: ${name} is a ${FORMAT_NAME[format]} of ${markersText(markers)}, and the ${CHIP.NAME} `
  + 'marker map holds none of them, so there is nothing to place. A file of another chip is placed '
  + "by that chip's map, which is given with the run rather than shipped."

/** How many marker rows a reader saw, placed or dropped by name. */
const lines = (r: { readonly dropped: Readonly<Record<string, number>> }, placed = 0) =>
  placed + Object.values(r.dropped).reduce((a, b) => a + b, 0)

/** `12 dropped: cause` for each cause, in one clause, or the empty string. */
const dropsText = (dropped: Readonly<Record<string, number>>): string => {
  const e = Object.entries(dropped)
  return e.length ? `; ${e.map(([k, v]) => `${v.toLocaleString('en-US')} dropped by name: ${k}`).join('; ')}` : ''
}

/** A file's bytes, inflated where it is gzipped. Whole, because `reader.readFileset` reads the
 *  binary genotype file by offset and cannot be given a stream. */
async function bytesOf(file: File): Promise<Uint8Array> {
  const raw = new Uint8Array(await file.arrayBuffer())
  if (!isGzip(raw)) return raw
  const body = new Blob([raw]).stream().pipeThrough(new DecompressionStream('gzip'))
  return new Uint8Array(await new Response(body).arrayBuffer())
}

export interface Dropped {
  /** One readable per-sample table per sample, in the order the files were dropped, a set taking
   *  the place of its first member. */
  files: File[]
  /** A set that is not whole, a file nothing can place, or a set holding more than one sample.
   *  Each names what is wrong; none is read in part. */
  refusals: string[]
  /** What was grouped and what was placed, with the counts, for the run log. */
  notes: string[]
}

/**
 * Dropped files as samples the page can read.
 *
 * A file that is already one readable sample is passed through UNTOUCHED, which is every file the
 * page read before this module. Only the two cases that did not fit are converted.
 */
export async function asSamples(dropped: readonly File[]): Promise<Dropped> {
  const out: Dropped = { files: [], refusals: [], notes: [] }

  // Candidacy, in the order of part B2: the name proposes, the bytes decide.
  const part = new Map<File, { stem: string; ext: string }>()
  for (const f of dropped) {
    const n = plinkName(f.name)
    if (n && filesetPart(await headBytes(f))) part.set(f, n)
  }
  const byStem = new Map<string, File[]>()
  for (const [f, n] of part) byStem.set(n.stem, [...(byStem.get(n.stem) ?? []), f])

  /** Each group's expected set, its members and the members it lacks. */
  const sets = new Map<string, { want: readonly string[]; members: File[]; missing: string[] }>()
  const owner = new Map<File, string>()
  for (const [stem, group] of byStem) {
    const exts = new Set(group.map((f) => part.get(f)!.ext))
    // The binary trio wherever any of its three extensions is present, the text pair otherwise. A
    // file of the stem outside that set reads as the single file it is, as it did before.
    const want: readonly string[] = PLINK_SETS[0].some((e) => exts.has(e)) ? PLINK_SETS[0] : PLINK_SETS[1]
    const members = group.filter((f) => want.includes(part.get(f)!.ext))
    if (!members.length) continue
    sets.set(stem, { want, members, missing: want.filter((e) => !exts.has(e)) })
    for (const f of members) owner.set(f, stem)
  }

  // ONE PASS, IN THE ORDER THE FILES WERE DROPPED. A set takes the place of its first member,
  // because the pages read the order as meaning something: Syngamy takes the first sample dropped
  // for the likely donor, and reordering here would silently change which sample that is.
  const seen = new Set<string>()
  for (const f of dropped) {
    const stem = owner.get(f)
    if (stem !== undefined) {
      if (seen.has(stem)) continue
      seen.add(stem)
      const { want, members, missing } = sets.get(stem)!
      if (missing.length) { out.refusals.push(missingText(stem, want, missing)); continue }
      const read = readFileset(await Promise.all(members.map(bytesOf)))
      if (read.refusal || !read.format) {
        out.refusals.push(`${stem}: ${read.refusal ?? 'not one fileset'}`)
        continue
      }
      const name = `${stem}.${want.join('+')}`
      const notes = await provenance(members, `${FORMAT_NAME[read.format]}, ${read.rows.length} markers, one sample.`)
      out.files.push(new File([tableText(read.rows, read.samples[0] ?? stem, notes)], name, { type: 'text/plain' }))
      out.notes.push(`${name}: ${FORMAT_NAME[read.format]}, ${members.length} files read as one sample, `
        + `${markersText(read.rows.length)}${dropsText(read.dropped)}`)
      continue
    }
    const head = await headRead(f)
    // Everything the page already read: passed through, not converted. A format carrying its own
    // position is never given a marker map here, for the reason in part A4 of the rule file.
    if (!head.format || !POSITIONLESS.has(head.format)) { out.files.push(f); continue }
    // Refused from the HEAD, before the whole file is read: which sample is the cell is not this
    // module's to choose, and reading 300 MB to say so would be a waste.
    const many = manySamples(head)
    if (many) { out.refusals.push(`${f.name}: ${many}`); continue }
    const markers = await loadMarkerMap()
    if (!markers) { out.refusals.push(noMapText(f.name, head.format)); continue }
    const reader = lineReader(markers)
    let rows: TableRow[] = []
    await eachLine(f, (line) => { const r = reader.push(line); if (r) rows.push(r) })
    if (reader.refusal) { out.refusals.push(`${f.name}: ${reader.refusal}`); continue }
    // An id written with different values is left out whole, its first row too (rule I1 R4).
    if (reader.conflicting.size) rows = rows.filter((r) => !reader.conflicting.has(r.probesetId))
    const whole = manySamples(reader)
    if (whole) { out.refusals.push(`${f.name}: ${whole}`); continue }
    // NOTHING PLACED IS SAID HERE, WHERE THE CAUSE IS KNOWN. Handed on, an empty table is refused
    // further down for having no markers on chromosomes 1 to 22, which is true and says nothing
    // about the map holding none of this file's markers.
    if (!rows.length) { out.refusals.push(nonePlacedText(f.name, head.format, lines(reader))); continue }
    const name = `${f.name}.placed.tsv`
    const notes = await provenance([f], `${FORMAT_NAME[head.format]} placed through the `
      + `${CHIP.NAME} marker map (${CHIP.MARKER_MAP_PATH}), ${rows.length} markers placed.`)
    out.files.push(new File([tableText(rows, reader.samples[0] ?? 'sample', notes)], name, { type: 'text/plain' }))
    out.notes.push(`${f.name}: ${FORMAT_NAME[head.format]}, placed through the ${CHIP.NAME} marker map: `
      + `${markersText(rows.length)} placed${dropsText(reader.dropped)}`)
  }

  return out
}
