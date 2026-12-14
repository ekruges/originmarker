/**
 * One reader for every accepted file: each turns its lines into rows of one table, ProbeRow, the
 * table the scoring reads. The table lives in memory only; nothing is written in any format.
 *
 * THE RULE THIS LAYER IS BUILT TO, written before it: web/src/FMT-UNIVERSAL-rule.md. A channel the
 * source carries is carried over unchanged; a channel the source does not carry is recorded as an
 * ABSENCE, never as a zero, a default or a number derived from another channel. So a genotype-only
 * format leaves log2R and baf null on every row AND names both columns in `missing`, and the
 * copy-number code then refuses on the absence instead of reading a number nothing measured.
 *
 * Accepted:
 *   axiom         the Axiom export (`.CEL.probes` and its spellings): ingest.headerMap and parseRow,
 *                 unchanged, so an Axiom file reads exactly as it always has. The same path reads a
 *                 per-sample Affymetrix summary export, whose column spellings are aliases in
 *                 platform.COLUMN_NAMES rather than a reader of their own;
 *   final-report  Illumina's GenomeStudio Final Report: an optional [Header] block, then [Data],
 *                 then one row per marker and sample (`SNP Name`, `Sample ID`, `Allele1 - AB`,
 *                 `Allele2 - AB`, `GC Score`, `B Allele Freq`, `Log R Ratio`, `Chr`, `Position`);
 *   table         the common genotype, B allele fraction and log R table: `Name`, `Chr`,
 *                 `Position`, then per sample `<id>.GType`, `<id>.B Allele Freq`, `<id>.Log R Ratio`;
 *   summary       a wide per-sample table carrying calls and the two RAW allele intensities and no
 *                 normalised channel, as a whole-genome Affymetrix array summary is published
 *                 (`<chp> Call Codes`, `<chp> Confidence`, `<chp> Signal A`, `<chp> Signal B`);
 *   intensity     a wide per-sample table carrying only the two raw intensities, as an Illumina
 *                 series publishes them (`<array>.X Raw`, `<array>.Y Raw`). No calls, no normalised
 *                 channel: see NO NORMALISATION HERE below;
 *   calls         a matrix of calls alone: a marker column and one column per sample, as an Axiom
 *                 or Birdseed genotype export is published. No position, no intensity;
 *   vcf           a VCF whose FORMAT carries GT, BAF and LRR. REF and ALT name the alleles; the
 *                 genotype is the count of ALT and BAF the fraction of ALT.
 *
 * Plink's binary trio and text pair are read by plink.ts, which needs bytes and more than one file.
 *
 * NO NORMALISATION HERE. Raw X and Y are not turned into a B allele fraction and a log R ratio. The
 * transform needs per-marker cluster centres, which are in no file: they come from a vendor cluster
 * file this project does not have, or they are estimated from a cohort, and then the fraction a
 * marker gets depends on which OTHER samples sat in the file. That is not a property of the file
 * being converted. The raw channel is carried through as the file wrote it, with the one
 * reparametrisation that adds nothing (`thetaR`), and the normalised channels stay absent.
 *
 * One sample per array. A file holding several samples reads its first and names the rest
 * (`samples`), and a caller refuses it with that cause: which sample is the cell is not the
 * reader's to choose.
 *
 * A line that is not a row is counted under the cause it was dropped for (`dropped`), so every line
 * after the header is a row or a named drop.
 *
 * With a chip's marker map (platform.MarkerMap), a marker the map holds is placed where the map
 * puts it on GRCh37, after the file's own place, where it gives one, is checked against the map's;
 * a marker the map holds with no GRCh37 place, or whose file place differs, is a named drop. A
 * marker the map does not hold is read as the file gives it. With no map nothing changes. The
 * formats carrying no position of their own are placed ONLY by such a map, and without one every
 * row is dropped by name rather than placed by guessing.
 *
 * Self-check:  node src/reader.check.ts
 */
import type { AB } from './informativity.ts'
import {
  NUCLEOTIDE, cellsOf, chromName, countCell, emptyCellTally, genotypeFormatText, genotypeOf, headerMap, inChromSet,
  markerId, parseRow, valueOf, type ColumnMap, type ProbeRow,
} from './ingest.ts'
import type { Build } from './buildref.ts'
import {
  COLUMN_LABEL, COLUMN_NAMES, SIGNAL_COLUMNS, emptyColumn, fileKind, idColumn, missingColumn, missingSignals, norm,
  type MarkerMap,
} from './platform.ts'
import { plinkRole, plinkRows, type PlinkRead } from './plink.ts'

export type Format = 'axiom' | 'final-report' | 'table' | 'vcf'
  | 'summary-matrix' | 'intensity-matrix' | 'calls-matrix' | 'confidences-matrix'
  | 'plink-bed' | 'plink-ped'

/** Each format as the run log names it. */
export const FORMAT_NAME: Record<Format, string> = {
  axiom: 'Axiom export', 'final-report': 'Illumina Final Report',
  table: 'genotype, B allele fraction and log R table', vcf: 'VCF with GT, BAF and LRR',
  'summary-matrix': 'per-sample summary table with calls and raw intensities',
  'intensity-matrix': 'per-sample raw intensity table',
  'calls-matrix': 'matrix of genotype calls, one column per sample',
  'confidences-matrix': 'matrix of call confidences, one column per sample',
  'plink-bed': 'plink binary genotypes', 'plink-ped': 'plink text genotypes',
}

/** A row of the table, with what a format other than Axiom's adds. */
/** The values a repeated id is judged on (rule I1), each compared as its text, as they print. */
const REPEAT_FIELDS = ['chrom', 'pos', 'genotype', 'baf', 'log2R', 'copyNumber', 'bestProbeset', 'x', 'y'] as const
const sameRow = (a: TableRow, b: TableRow): boolean => REPEAT_FIELDS.every((k) => String(a[k]) === String(b[k]))

export interface TableRow extends ProbeRow {
  /** The nucleotides allele A and allele B stand for, where the file names them. */
  alleles?: readonly [string, string]
  /** The maker's confidence in the call (GC Score, GQ), where the file carries it. */
  quality?: number | null
  /** Raw intensity of the A and the B allele, where the file carries them. Never converted into
   *  a normalised channel here: see the module docstring. */
  x?: number | null
  y?: number | null
}

/**
 * Polar form of a raw intensity pair, which is what the two normalised channels are read off.
 *
 * Carried because it adds nothing and loses nothing: given either coordinate and a scale the pair
 * comes back. An Illumina Final Report publishes `Theta` and `R` beside the B allele fraction and
 * the log R ratio already, so this is a column of the family rather than an invention. It is NOT a
 * B allele fraction: that needs the marker's three cluster centres, which no file carries.
 */
export const thetaR = (x: number, y: number): { theta: number; r: number } =>
  ({ theta: (2 / Math.PI) * Math.atan2(y, x), r: x + y })

// Every cell is read through ingest's rule I1 helpers, shared rather than re-spelled here: a second
// copy of a list of spellings is how one reader comes to read a dialect the other does not.
const split = (line: string, delim: string) => cellsOf(line, delim).map((c) => c.trim())
/** A raw allele intensity or a quality score. Not a signal column of rule I1 R5: a comma in a raw
 *  intensity can be a digit-group separator, so it is read as it always was. */
const num = (s: string | undefined): number | null => {
  if (s === undefined || s.trim() === '') return null
  const v = Number(s)
  return Number.isFinite(v) ? v : null
}
const bare = chromName

/** Genotype from two allele letters in A/B space; `-` is a no-call. */
const fromAlleles = (a1: string, a2: string): { gt: AB; ok: boolean } => genotypeOf(`${a1.trim()}${a2.trim()}`)

/** Genotype from one cell holding a whole call: ingest.genotypeOf, which every format shares. */
const fromGType = genotypeOf

/** Genotype from a VCF GT, as the count of ALT; a multi-allelic call is not read. */
function fromGT(g: string): { gt: AB; ok: boolean } {
  const a = g.split(/[/|]/)
  if (a.length !== 2) return { gt: 'NC', ok: false }
  if (a[0] === '.' || a[1] === '.') return { gt: 'NC', ok: true }
  if (!/^[01]$/.test(a[0]) || !/^[01]$/.test(a[1])) return { gt: 'NC', ok: false }
  const n = Number(a[0]) + Number(a[1])
  return { gt: n === 0 ? 'AA' : n === 1 ? 'AB' : 'BB', ok: true }
}

const row = (
  id: string, chrom: string, pos: number, gt: { gt: AB; ok: boolean }, raw: string,
  baf: number | null, lrr: number | null, extra: Partial<TableRow> = {},
): TableRow => ({
  probesetId: markerId(id), chrom: bare(chrom), pos, log2R: lrr, baf, copyNumber: null, genotype: gt.gt,
  bestProbeset: true, unreadableGenotype: !gt.ok, rawGenotype: raw, ...extra,
})

/** The index of the first cell matching one of the names, after lower-casing. */
const col = (cells: string[], ...names: string[]) => {
  const lc = cells.map((c) => c.toLowerCase())
  for (const n of names) { const i = lc.indexOf(n); if (i >= 0) return i }
  return -1
}

export const NOT_PLACED = "no GRCh37 position in the chip's marker map"
export const PLACE_DIFFERS = "the file's position differs from the chip's marker map"
export const NO_PLACE = 'no chromosome or position'

export interface LineReader {
  /** One line of the file, in order. The row it holds, or null for a header or a dropped line. */
  push(line: string): TableRow | null
  /** Null until a header has been recognised. */
  readonly format: Format | null
  /** The Axiom column map, for the readers that report on it (platform.missingSignals). */
  readonly map: ColumnMap | null
  /** Every sample the file names, in order; rows are the first one's. */
  readonly samples: readonly string[]
  /** The intensity and allele-fraction columns the file lacks, named, never dropped in silence. */
  readonly missing: readonly string[]
  /** Lines after the header that are not a row, by cause. */
  readonly dropped: Readonly<Record<string, number>>
  /** The first line that could have been a header, for a refusal that names what is missing. */
  readonly firstHeader: string
  /** The assembly the file states for itself, where it states one. Recorded, never trusted over
   *  the positions: see ingest.detectBuild. */
  readonly declared: { text: string; build: Build | null } | null
  /** Why this file cannot be read at all, though its header was recognised, or null. */
  readonly refusal: string | null
  /** For a file whose header was never recognised, what the file is where the reader knows it
   *  (platform.fileKind, rule C); null otherwise, and the caller names the missing columns. */
  readonly unreadable: string | null
  /** What rule I1 counted while reading: see READER-I1-2026-12-11-rule.md. */
  readonly counts: ReadCounts
  /** Ids written again with different values: every row of them is left out (R4). A streaming
   *  reader given them in advance (`lineReader(markers, leaveOut)`) gives none of their rows;
   *  without them it has given each one's first row before the second showed the conflict. */
  readonly conflicting: ReadonlySet<string>
  /** Lines of a repeated id not given as rows (R4), equal or not: not lines unread. */
  readonly repeated: number
  /** Lines after the header that are not blank and not a row, less the repeats: the lines the
   *  card says could not be read as a marker (fileScope.incompleteNotice). */
  readonly unread: number
  /** What the reader says of the file on every surface, in plain words; empty for a clean file. */
  readonly said: readonly string[]
}

export interface ReadCounts {
  /** Rows read, repeats included. */
  rows: number
  /** Distinct marker ids. */
  ids: number
  /** Lines repeating an id with equal values, read once. */
  equal: number
  /** Ids written again with different values. */
  conflicting: number
  /** Cells in a form the reader does not know, by column, with the first forms as written. */
  unknown: Record<string, number>
  forms: Record<string, string[]>
  /** Genotype cells in an unknown form that are nucleotide pairs. */
  nucleotide: number
  /** Rows naming a chromosome outside 1 to 22, X, Y, XY and MT, by the name written. */
  outside: Record<string, number>
  /** Signal columns the header names that hold no number on any row: read as absent (R6). */
  empty: string[]
}

/**
 * The share of genotypes in an unknown form above which a file is refused (R5): the largest share
 * measured over every clean public array, before it was used. See READER-I1-2026-12-11-shares.txt.
 * R4's refusal at L_rep is withdrawn under bar B2: it refused a file whose only repeats were seven
 * ids no reading uses. An id written with different values is left out, on every path, and said.
 */
export const L_GT = 0

/** The ids written with different values in a file already read once, for the streaming passes
 *  that read it again (rule I1 R4). Keyed by the file object the caller reads. */
export const conflictsOf = new WeakMap<object, ReadonlySet<string>>()

/** How many data rows R1 of the rule file reads before the calls-or-confidences verdict is fixed. */
const R1_ROWS = 20

/** How many of a file's first lines are kept for `platform.fileKind` to name the file by. */
const HEAD_LINES = 40

/** The column names of a long table, and the channels of a Final Report, which a matrix of samples
 *  must not carry: a header with any of them is not a calls matrix (rule C, C5). */
const CODE_COLUMN = [...new Set(['chr', 'chromosome', 'position', 'mapinfo', 'genotype', 'call',
  'sample id', 'sample name', 'gc score', 'theta', 'r', 'x', 'y', 'x raw', 'y raw',
  ...COLUMN_NAMES.chr, ...COLUMN_NAMES.position, ...COLUMN_NAMES.genotype, ...COLUMN_NAMES.baf, ...COLUMN_NAMES.log2r])]

// --- the wide per-sample table, which is three published shapes and one rule -----------------

/**
 * What a column of a wide table measures, by the suffix after the sample name.
 *
 * `ignore` is a column the file carries and this reader will not read, each for a stated reason:
 *   forced call codes            the same call with its no-calls forced to a genotype. Reading it
 *                                would turn a measurement that failed into one that succeeded.
 *   forward strand base calls    the same call in nucleotide space, which the A/B call beside it
 *                                already gives without needing a strand convention resolved.
 *
 * Longest match wins, so `forced call codes` is not read as `call codes` on a sample named for the
 * word before it. See R2 of the rule file.
 */
const ROLE: Record<string, 'genotype' | 'baf' | 'log2r' | 'x' | 'y' | 'quality' | 'ignore'> = {
  'forced forward strand base calls': 'ignore',
  'forward strand base calls': 'ignore',
  'forced call codes': 'ignore',
  'call codes': 'genotype',
  gtype: 'genotype',
  'b allele freq': 'baf',
  'b allele frequency': 'baf',
  'log r ratio': 'log2r',
  'x raw': 'x',
  'y raw': 'y',
  'signal a': 'x',
  'signal b': 'y',
  'gc score': 'quality',
  confidence: 'quality',
}
const ROLE_KEYS = Object.keys(ROLE).sort((a, b) => b.length - a.length)

/** A column's sample and role, or null where it names no role. The separator is a dot or a space,
 *  which is what the published shapes use, and it has to be present: a bare `x` column names no
 *  sample and is not part of a group. */
function group(cell: string): { sample: string; role: string } | null {
  // A role written with dots for its spaces (`B.Allele.Freq`, as R writes names) is that role (rule C, C3).
  const c = norm(cell).replace(/\./g, ' ')
  for (const k of ROLE_KEYS) {
    if (c.length <= k.length + 1) continue
    if (c[c.length - k.length - 1] === ' ' && c.endsWith(k)) {
      return { sample: cell.slice(0, c.length - k.length - 1), role: ROLE[k] }
    }
  }
  return null
}

/** Every sample of a wide header, in order of first appearance, with its columns by role. */
function groups(cells: string[]): { samples: string[]; at: Map<string, Record<string, number>> } {
  const samples: string[] = []
  const at = new Map<string, Record<string, number>>()
  cells.forEach((cell, i) => {
    const g = group(cell)
    if (!g || g.role === 'ignore') return
    let r = at.get(g.sample)
    if (!r) { r = {}; at.set(g.sample, r); samples.push(g.sample) }
    if (!(g.role in r)) r[g.role] = i
  })
  return samples.length ? { samples, at } : namedSamples(cells)
}

/**
 * Rule C, C2: with no sample group, a column naming no known column and followed directly by a B
 * allele fraction column and a log R ratio column, in either order, is its sample's genotype column;
 * a known column, a Final Report's `R` among them, is never a sample. GSE93353 writes
 * `Placenta_P030 | B_Allele_Freq | Log_R_Ratio`, one triple per sample.
 */
function namedSamples(cells: string[]): { samples: string[]; at: Map<string, Record<string, number>> } {
  const lc = cells.map(norm)
  const known = new Set([...Object.values(COLUMN_NAMES).flat(), ...CODE_COLUMN, ...ROLE_KEYS])
  const is = (i: number, k: 'baf' | 'log2r') => COLUMN_NAMES[k].includes(lc[i] ?? '')
  const samples: string[] = []
  const at = new Map<string, Record<string, number>>()
  for (let i = 0; i + 2 < cells.length; i += 1) {
    if (!lc[i] || known.has(lc[i]) || at.has(cells[i])) continue
    const [baf, log2r] = is(i + 1, 'baf') && is(i + 2, 'log2r') ? [i + 1, i + 2]
      : is(i + 1, 'log2r') && is(i + 2, 'baf') ? [i + 2, i + 1] : [-1, -1]
    if (baf < 0) continue
    samples.push(cells[i])
    at.set(cells[i], { genotype: i, baf, log2r })
  }
  return { samples, at }
}

export function lineReader(markers?: MarkerMap, leaveOut?: ReadonlySet<string>): LineReader {
  let format: Format | null = null
  let map: ColumnMap | null = null
  let firstHeader = ''
  let declared: { text: string; build: Build | null } | null = null
  let delim = '\t'
  const samples: string[] = []
  const dropped: Record<string, number> = {}
  let has = { baf: false, lrr: false }
  let placed = true
  const drop = (cause: string) => { dropped[cause] = (dropped[cause] ?? 0) + 1; return null }
  let parse: (line: string) => TableRow | null = () => null
  // Rule I1: every cell's verdict counted, and every id's first row kept to judge a repeat against.
  // The row is held anyway: on an 826k-marker array the map of rows holds 28 MB while a pass runs,
  // where one joined signature string per id held 308 MB.
  const tally = emptyCellTally()
  const sig = (k: string, s: string | undefined) => countCell(tally, k, s, valueOf(s))
  const seen = new Map<string, TableRow>()
  const conflicting = new Set<string>()
  const outside: Record<string, number> = {}
  let rows = 0, equal = 0, repeated = 0, nucleotide = 0, notRows = 0
  // The file's first lines and the first line naming a marker id column, for fileKind (rule C).
  const head: string[] = []
  let idHeader = ''
  /** The row as the reader gives it under R2 to R5, or null for a repeat of an id already read. */
  const kept = (r: TableRow | null): TableRow | null => {
    if (!r) return null
    rows += 1
    if (r.unreadableGenotype) {
      countCell(tally, 'genotype', r.rawGenotype, undefined)
      if (NUCLEOTIDE.test(r.rawGenotype)) nucleotide += 1
    }
    if (!inChromSet(r.chrom)) outside[r.chrom] = (outside[r.chrom] ?? 0) + 1
    const was = seen.get(r.probesetId)
    if (was === undefined) {
      seen.set(r.probesetId, r)
      if (!leaveOut?.has(r.probesetId)) return r
      repeated += 1
      return null
    }
    repeated += 1
    if (sameRow(was, r)) equal += 1
    else conflicting.add(r.probesetId)
    return null
  }
  /** Signal columns the header names: none holding a number on any row is an empty column. */
  const named = (): string[] => (format === 'axiom'
    ? SIGNAL_COLUMNS.filter((k) => typeof map?.[k] === 'number')
    : [...(has.lrr ? ['log2r'] : []), ...(has.baf ? ['baf'] : [])])
  const empty = (): string[] => (rows ? named().filter((k) => !tally.valued[k]) : [])
  const counts = (): ReadCounts => ({ rows, ids: seen.size, equal, conflicting: conflicting.size,
    nucleotide, unknown: tally.unknown, forms: tally.forms, outside, empty: empty() })

  const sniff = (line: string): string => (line.split('\t').length >= line.split(',').length ? '\t' : ',')

  function finalReport(cells: string[]): boolean {
    const c = {
      id: col(cells, 'snp name'), sample: col(cells, 'sample id', 'sample name'),
      a1: col(cells, 'allele1 - ab'), a2: col(cells, 'allele2 - ab'),
      gc: col(cells, 'gc score'), baf: col(cells, 'b allele freq'), lrr: col(cells, 'log r ratio'),
      chr: col(cells, 'chr', 'chromosome'), pos: col(cells, 'position', 'mapinfo'),
    }
    if (c.id < 0 || c.a1 < 0 || c.a2 < 0) return false
    format = 'final-report'
    has = { baf: c.baf >= 0, lrr: c.lrr >= 0 }
    placed = c.chr >= 0 && c.pos >= 0
    const seen = new Set<string>()
    parse = (line) => {
      const f = split(line, delim)
      const sample = c.sample >= 0 ? f[c.sample] ?? '' : ''
      if (!seen.has(sample)) { seen.add(sample); samples.push(sample) }
      if (sample !== samples[0]) return drop('another sample')
      const pos = c.pos >= 0 ? num(f[c.pos]) : null
      const id = markerId(f[c.id] ?? '')
      if (!id) return drop('no marker id')
      if ((c.chr < 0 || pos === null || !f[c.chr]) && !markers?.has(id)) return drop(NO_PLACE)
      return row(id, c.chr >= 0 ? f[c.chr] ?? '' : '', pos ?? NaN, fromAlleles(f[c.a1] ?? '', f[c.a2] ?? ''),
        `${f[c.a1] ?? ''}${f[c.a2] ?? ''}`, c.baf >= 0 ? sig('baf', f[c.baf]) : null,
        c.lrr >= 0 ? sig('log2r', f[c.lrr]) : null, { quality: c.gc >= 0 ? num(f[c.gc]) : null })
    }
    return true
  }

  /**
   * The wide per-sample table, in all three shapes it is published in. Which format it is named is
   * decided by the channels the FIRST sample's columns carry, never by the file's name: calls with
   * a normalised channel is the genotype table this reader has always read, calls with raw
   * intensities is a summary export, and raw intensities alone is an intensity export.
   */
  function wide(cells: string[]): boolean {
    const id = col(cells, ...COLUMN_NAMES.probeset_id)
    const chr = col(cells, 'chr', 'chromosome'), at = col(cells, 'position', 'mapinfo')
    const g = groups(cells)
    if (id < 0 || !g.samples.length) return false
    const c = g.at.get(g.samples[0])!
    // A group carrying only a quality column measures nothing this table holds, so the header is
    // not a wide table at all and the next reader is given its chance.
    if (c.genotype === undefined && c.x === undefined && c.y === undefined) return false
    samples.push(...g.samples)
    // Named by the channels the first sample's columns carry, in this order: a normalised channel
    // makes it the genotype table this reader has always read, whatever else is beside it; no calls
    // at all makes it an intensity export; calls beside raw intensities make it a summary export;
    // and calls alone are a genotype table with no signal.
    const signal = c.baf !== undefined || c.log2r !== undefined
    format = signal ? 'table'
      : c.genotype === undefined ? 'intensity-matrix'
        : c.x !== undefined || c.y !== undefined ? 'summary-matrix'
          : 'table'
    has = { baf: c.baf !== undefined, lrr: c.log2r !== undefined }
    placed = chr >= 0 && at >= 0
    parse = (line) => {
      const f = split(line, delim)
      const pos = at >= 0 ? num(f[at]) : null
      const mid = markerId(f[id] ?? '')
      if (!mid) return drop('no marker id')
      if ((pos === null || chr < 0 || !f[chr]) && !markers?.has(mid)) return drop(NO_PLACE)
      const raw = c.genotype === undefined ? '' : f[c.genotype] ?? ''
      return row(mid, chr >= 0 ? f[chr] ?? '' : '', pos ?? NaN,
        c.genotype === undefined ? { gt: 'NC', ok: true } : fromGType(raw), raw,
        c.baf === undefined ? null : sig('baf', f[c.baf]), c.log2r === undefined ? null : sig('log2r', f[c.log2r]),
        {
          ...(c.x === undefined ? {} : { x: num(f[c.x]) }),
          ...(c.y === undefined ? {} : { y: num(f[c.y]) }),
          ...(c.quality === undefined ? {} : { quality: num(f[c.quality]) }),
        })
    }
    return true
  }

  /**
   * A matrix of calls: a marker column, every other column one sample, nothing else.
   *
   * A confidences matrix has the IDENTICAL header, and read as genotypes it reports every marker a
   * no-call, which looks like a failed array rather than the wrong file of a pair. R1 of the rule
   * file separates them on the values of the first 20 data rows, so the verdict cannot be reached
   * from the header alone: rows are emitted as calls and the format flips to the confidences matrix
   * if the evidence arrives, at which point the caller refuses the whole file (`refusal`).
   */
  function callsMatrix(cells: string[]): boolean {
    const id = col(cells, ...COLUMN_NAMES.probeset_id)
    if (id < 0 || cells.length < 2) return false
    if (cells.some((c, i) => i !== id && (group(c) || CODE_COLUMN.includes(norm(c))))) return false
    samples.push(...cells.filter((_, i) => i !== id))
    format = 'calls-matrix'
    has = { baf: false, lrr: false }
    placed = false
    const sample = cells.findIndex((_, i) => i !== id)
    let rowsSeen = 0
    let everyCellNumeric = true
    let someCellOffCode = false
    parse = (line) => {
      if (format === 'confidences-matrix') return null
      const f = split(line, delim)
      if (rowsSeen < R1_ROWS) {
        rowsSeen += 1
        for (let i = 0; i < f.length; i += 1) {
          if (i === id || f[i] === '') continue
          const v = Number(f[i])
          if (!Number.isFinite(v)) everyCellNumeric = false
          else if (v !== -1 && v !== 0 && v !== 1 && v !== 2) someCellOffCode = true
        }
        if (everyCellNumeric && someCellOffCode) { format = 'confidences-matrix'; return null }
      }
      const mid = markerId(f[id] ?? '')
      if (!mid) return drop('no marker id')
      if (!markers?.has(mid)) return drop(NO_PLACE)
      const raw = f[sample] ?? ''
      return row(mid, '', NaN, fromGType(raw), raw, null, null)
    }
    return true
  }

  function vcf(cells: string[]): boolean {
    if (cells[0] !== '#CHROM' || cells.length < 10) return false
    samples.push(...cells.slice(9))
    format = 'vcf'
    parse = (line) => {
      const f = line.split('\t')
      const pos = num(f[1])
      if (!f[0] || pos === null) return drop(NO_PLACE)
      const ref = (f[3] ?? '').toUpperCase(), alt = (f[4] ?? '').toUpperCase()
      if (!/^[ACGT]$/.test(ref) || !/^[ACGT]$/.test(alt)) return drop('not a two-allele SNV')
      const keys = (f[8] ?? '').split(':')
      if (!has.baf && !has.lrr) has = { baf: keys.includes('BAF'), lrr: keys.includes('LRR') }
      const v = (f[9] ?? '').split(':')
      const at = (k: string) => { const i = keys.indexOf(k); return i >= 0 ? v[i] : undefined }
      const gt = at('GT') ?? ''
      const id = f[2] && f[2] !== '.' ? f[2] : `${bare(f[0])}:${pos}`
      return row(id, f[0], pos, fromGT(gt), gt, sig('baf', at('BAF')), sig('log2r', at('LRR')),
        { alleles: [ref, alt], quality: num(at('GQ')) })
    }
    return true
  }

  /** The row placed by the marker map, or a named drop. */
  const place = (r: TableRow | null): TableRow | null => {
    if (!r || !markers || !markers.has(r.probesetId)) return r
    const m = markers.get(r.probesetId)
    if (!m) return drop(NOT_PLACED)
    const given = Number.isFinite(r.pos) && r.chrom !== ''
    if (given && !(r.chrom === bare(m.fileChrom) && r.pos === m.filePos) && !(r.chrom === bare(m.chrom) && r.pos === m.pos)) {
      return drop(PLACE_DIFFERS)
    }
    return { ...r, chrom: m.chrom, pos: m.pos }
  }

  return {
    push(line: string): TableRow | null {
      if (head.length < HEAD_LINES) head.push(line)
      if (!format && !idHeader && !line.startsWith('#') && idColumn(line)) idHeader = line
      if (format) {
        if (!line.trim()) return null
        const r = format === 'axiom'
          ? kept(markers ? place(parseRow(line, map as ColumnMap, tally)) : parseRow(line, map as ColumnMap, tally))
          : kept(place(parse(line)))
        if (!r) notRows += 1
        return r
      }
      if (!line.trim()) return null
      if (line.startsWith('#CHROM')) {
        firstHeader = line
        vcf(line.split('\t'))
        return null
      }
      if (line.startsWith('#')) { declared = declared ?? buildLine(line); return null }
      // A Final Report's [Header] and [Data] markers; the settings lines between read as no header.
      if (/^\[/.test(line.trim())) return null
      if (!firstHeader) firstHeader = line
      const m = headerMap(line)
      if (m) { format = 'axiom'; map = m; firstHeader = line; return null }
      delim = sniff(line)
      const cells = split(line, delim)
      if (finalReport(cells) || wide(cells) || callsMatrix(cells)) { firstHeader = line; return null }
      return null
    },
    get format() { return format },
    get map() { return map },
    get samples() { return samples },
    get dropped() { return dropped },
    get declared() { return declared },
    get refusal() {
      if (format === 'confidences-matrix') return CONFIDENCES_REFUSAL
      if (format === 'intensity-matrix') return INTENSITY_REFUSAL
      return readRefusal(counts())
    },
    get unreadable() { return format ? null : fileKind(head, idHeader || firstHeader) },
    get missing() {
      const none = empty().map(emptyColumn)
      if (format === 'axiom') return [...missingSignals(map as ColumnMap), ...none]
      return [
        ...(placed || markers ? [] : ['no chromosome or position column: a file exported without them is placed only by the marker map of a chip the tool is proven on']),
        ...(has.lrr ? [] : [missingColumn('log2r')]), ...(has.baf ? [] : [missingColumn('baf')]), ...none,
      ]
    },
    get counts() { return counts() },
    get conflicting() { return conflicting },
    get repeated() { return repeated },
    get unread() { return notRows - repeated },
    get said() { return readerSaid(counts()) },
    get firstHeader() { return firstHeader },
  }
}


const n = (k: number) => k.toLocaleString('en-US')
const quoted = (forms: readonly string[] = []) => forms.map((f) => `"${f}"`).join(', ')
const label = (k: string) => COLUMN_LABEL[k] ?? k

/** Why rule I1 refuses a file, from what it counted, or null (R5). */
export function readRefusal(c: ReadCounts): string | null {
  if (!c.rows) return null
  const g = c.unknown.genotype ?? 0
  if (g / c.rows > L_GT) {
    return `Not scored: ${genotypeFormatText(g / c.rows, c.nucleotide > g / 2)} `
      + `The forms not read include ${quoted(c.forms.genotype)}.`
  }
  return null
}

/** What the reader says of a file on every surface: one sentence per thing it did. Empty for a
 *  clean file, so a clean file's card, record and output are unchanged. */
export function readerSaid(c: ReadCounts): string[] {
  const out: string[] = []
  for (const k of c.empty) {
    out.push(`The ${label(k)} column holds no number on any row, so it is read as absent: this file `
      + `gives no ${label(k)}, and the readings made from it have no data from this file.`)
  }
  for (const [k, m] of Object.entries(c.unknown)) {
    out.push(`${n(m)} ${label(k)} cell${m === 1 ? ' was' : 's were'} in a form the reader does not `
      + `know (${quoted(c.forms[k])}) and ${m === 1 ? 'was' : 'were'} left out: no `
      + `${k === 'genotype' ? 'call' : 'number'} is read from ${m === 1 ? 'it' : 'them'}.`)
  }
  const out2 = Object.entries(c.outside)
  if (out2.length) {
    const rows = out2.reduce((a, [, v]) => a + v, 0)
    out.push(`${n(rows)} row${rows === 1 ? ' names' : 's name'} a chromosome outside 1 to 22, X, Y, XY and MT `
      + `(${out2.map(([k, v]) => `"${k}" ${n(v)}`).join(', ')}); no reading counts ${rows === 1 ? 'it' : 'them'}.`)
  }
  if (c.equal) {
    out.push(`${n(c.equal)} line${c.equal === 1 ? '' : 's'} repeated a marker already read with the `
      + `same values; each marker was read once.`)
  }
  if (c.conflicting) {
    out.push(`${n(c.conflicting)} marker id${c.conflicting === 1 ? ' is' : 's are'} written more than `
      + 'once with different values; every row of them was left out.')
  }
  return out
}

/** Rule C, C7: raw intensities and no calls. Read as a file, every marker would be a no-call. */
export const INTENSITY_REFUSAL = 'Not scored: this is a per-sample raw intensity table (the two allele '
  + 'signals of each marker) with no genotype calls, which the tool requires. The calls are made from '
  + "these signals by the chip's clustering in the vendor's software: export the calls, with B allele "
  + 'fraction and log R ratio, and load those.'

export const CONFIDENCES_REFUSAL = 'Not scored: this is a matrix of call confidences, not of calls. '
  + 'The two are published as a pair with the same header, and read as calls this file reports every '
  + 'marker a no-call, which reads as a failed array rather than as the wrong file. Load the calls '
  + 'file of the pair. Nothing here reads a per-call confidence, so the confidences file is not an '
  + 'input on its own.'

/**
 * The assembly a file states for itself, from a comment line it writes.
 *
 * An Affymetrix export writes `#%genome-version-ucsc` and `#%genome-version-ncbi`; a VCF writes a
 * reference line. RECORDED, NOT TRUSTED: a file can say anything and a marker position cannot sit
 * in an assembly gap, so `ingest.detectBuild` stays the decisive test and this is what a
 * contradiction is reported against.
 */
export function buildLine(line: string): { text: string; build: Build | null } | null {
  const m = /^(?:#+%?(?:genome-version-\w+)|##reference)\s*=\s*(.+)$/i.exec(line.trim())
  if (!m) return null
  const text = m[1].trim()
  const t = text.toLowerCase()
  if (/hg19|grch37|b37|ncbi37/.test(t)) return { text, build: 'GRCh37' }
  if (/hg38|grch38|b38/.test(t)) return { text, build: 'GRCh38' }
  return { text, build: null }
}

/** Every row of a file held as lines, through one reader. */
export function readLines(lines: readonly string[], markers?: MarkerMap): { reader: LineReader; rows: TableRow[] } {
  const reader = lineReader(markers)
  const rows: TableRow[] = []
  for (const l of lines) { const r = reader.push(l); if (r) rows.push(r) }
  // An id written again with different values is left out whole, its first row too (R4).
  return { reader, rows: reader.conflicting.size ? rows.filter((r) => !reader.conflicting.has(r.probesetId)) : rows }
}

/**
 * Every row of a FILESET: the formats that are more than one file, or bytes rather than lines.
 *
 * Here rather than beside the conversion itself because this is where a refusal belongs. The
 * conversion module reports what the files are and what it could not read; the two refusals a
 * caller acts on, a set that is not a set and a set holding more than one sample, are the same two
 * a single file gets from `lineReader`, and a caller should not have to assemble them twice.
 *
 * The files may be given in any order and which one is which is read from each one's own bytes.
 */
export function readFileset(parts: readonly Uint8Array[]): FilesetRead {
  const r = plinkRows(parts)
  if (!r) return { format: null, rows: [], samples: [], dropped: {}, missing: [], refusal: NOT_A_FILESET }
  return { ...r, refusal: manySamples(r) }
}

export interface FilesetRead extends Omit<PlinkRead, 'format'> {
  format: Format | null
  refusal: string | null
}

/** Whether one file is part of a fileset at all, so a caller knows to look for the rest of it.
 *  Reads the file's own bytes; the head of it is enough. */
export const filesetPart = plinkRole

export const NOT_A_FILESET = 'Not scored: these files are not one fileset. A plink binary set is '
  + 'three files and a text set is two, and a set is read whole or not at all.'

/** The refusal for a file or a fileset holding more than one sample, or null for one. */
export const manySamples = (r: { readonly samples: readonly string[] }): string | null => (r.samples.length > 1
  ? `Not scored: the file holds ${r.samples.length} samples, and one array is read as one sample. `
    + 'Load each sample as its own file.'
  : null)
