/**
 * One reader for every accepted file: each turns its lines into rows of one table, ProbeRow, the
 * table the scoring reads. The table lives in memory only; nothing is written in any format.
 *
 * Accepted:
 *   axiom         the Axiom export (`.CEL.probes` and its spellings): ingest.headerMap and parseRow,
 *                 unchanged, so an Axiom file reads exactly as it always has;
 *   final-report  Illumina's GenomeStudio Final Report: an optional [Header] block, then [Data],
 *                 then one row per marker and sample (`SNP Name`, `Sample ID`, `Allele1 - AB`,
 *                 `Allele2 - AB`, `GC Score`, `B Allele Freq`, `Log R Ratio`, `Chr`, `Position`);
 *   table         the common genotype, B allele fraction and log R table: `Name`, `Chr`,
 *                 `Position`, then per sample `<id>.GType`, `<id>.B Allele Freq`, `<id>.Log R Ratio`;
 *   vcf           a VCF whose FORMAT carries GT, BAF and LRR. REF and ALT name the alleles; the
 *                 genotype is the count of ALT and BAF the fraction of ALT.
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
 * marker the map does not hold is read as the file gives it. With no map nothing changes.
 *
 * Self-check:  node src/reader.check.ts
 */
import type { AB } from './informativity.ts'
import { headerMap, parseRow, type ColumnMap, type ProbeRow } from './ingest.ts'
import { missingColumn, missingSignals, type MarkerMap } from './platform.ts'

export type Format = 'axiom' | 'final-report' | 'table' | 'vcf'

/** Each format as the run log names it. */
export const FORMAT_NAME: Record<Format, string> = {
  axiom: 'Axiom export', 'final-report': 'Illumina Final Report',
  table: 'genotype, B allele fraction and log R table', vcf: 'VCF with GT, BAF and LRR',
}

/** A row of the table, with what a format other than Axiom's adds. */
export interface TableRow extends ProbeRow {
  /** The nucleotides allele A and allele B stand for, where the file names them. */
  alleles?: readonly [string, string]
  /** The maker's confidence in the call (GC Score, GQ), where the file carries it. */
  quality?: number | null
}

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
}

const split = (line: string, delim: string) => line.split(delim).map((c) => c.trim())
const num = (s: string | undefined): number | null => {
  if (s === undefined || s.trim() === '') return null
  const v = Number(s)
  return Number.isFinite(v) ? v : null
}
const bare = (c: string) => c.trim().replace(/^chr/i, '')

/** Genotype from two allele letters in A/B space; `-` is a no-call. */
function fromAlleles(a1: string, a2: string): { gt: AB; ok: boolean } {
  const s = `${a1}${a2}`.toUpperCase()
  if (s === 'AA' || s === 'BB') return { gt: s, ok: true }
  if (s === 'AB' || s === 'BA') return { gt: 'AB', ok: true }
  if (s === '--' || s === '') return { gt: 'NC', ok: true }
  return { gt: 'NC', ok: false }
}

/** Genotype from a GenomeStudio GType cell. */
function fromGType(g: string): { gt: AB; ok: boolean } {
  const s = g.trim().toUpperCase()
  if (s === 'NC' || s === '--' || s === '') return { gt: 'NC', ok: true }
  return s.length === 2 ? fromAlleles(s[0], s[1]) : { gt: 'NC', ok: false }
}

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
  probesetId: id, chrom: bare(chrom), pos, log2R: lrr, baf, copyNumber: null, genotype: gt.gt,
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

export function lineReader(markers?: MarkerMap): LineReader {
  let format: Format | null = null
  let map: ColumnMap | null = null
  let firstHeader = ''
  let delim = '\t'
  const samples: string[] = []
  const dropped: Record<string, number> = {}
  let has = { baf: false, lrr: false }
  let placed = true
  const drop = (cause: string) => { dropped[cause] = (dropped[cause] ?? 0) + 1; return null }
  let parse: (line: string) => TableRow | null = () => null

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
      if (!f[c.id]) return drop('no marker id')
      if ((c.chr < 0 || pos === null || !f[c.chr]) && !markers?.has(f[c.id])) return drop('no chromosome or position')
      return row(f[c.id], c.chr >= 0 ? f[c.chr] ?? '' : '', pos ?? NaN, fromAlleles(f[c.a1] ?? '', f[c.a2] ?? ''),
        `${f[c.a1] ?? ''}${f[c.a2] ?? ''}`, c.baf >= 0 ? num(f[c.baf]) : null,
        c.lrr >= 0 ? num(f[c.lrr]) : null, { quality: c.gc >= 0 ? num(f[c.gc]) : null })
    }
    return true
  }

  function table(cells: string[]): boolean {
    const id = col(cells, 'name', 'snp name'), chr = col(cells, 'chr', 'chromosome'), at = col(cells, 'position')
    const gts = cells.map((x, i) => [x, i] as const).filter(([x]) => /\.gtype$/i.test(x))
    if (id < 0 || chr < 0 || at < 0 || !gts.length) return false
    for (const [x] of gts) samples.push(x.slice(0, -'.gtype'.length))
    const s = samples[0]
    const g = gts[0][1]
    const baf = col(cells, `${s}.b allele freq`.toLowerCase())
    const lrr = col(cells, `${s}.log r ratio`.toLowerCase())
    format = 'table'
    has = { baf: baf >= 0, lrr: lrr >= 0 }
    parse = (line) => {
      const f = split(line, delim)
      const pos = num(f[at])
      if (!f[id]) return drop('no marker id')
      if ((pos === null || !f[chr]) && !markers?.has(f[id])) return drop('no chromosome or position')
      return row(f[id], f[chr] ?? '', pos ?? NaN, fromGType(f[g] ?? ''), f[g] ?? '',
        baf >= 0 ? num(f[baf]) : null, lrr >= 0 ? num(f[lrr]) : null)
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
      if (!f[0] || pos === null) return drop('no chromosome or position')
      const ref = (f[3] ?? '').toUpperCase(), alt = (f[4] ?? '').toUpperCase()
      if (!/^[ACGT]$/.test(ref) || !/^[ACGT]$/.test(alt)) return drop('not a two-allele SNV')
      const keys = (f[8] ?? '').split(':')
      if (!has.baf && !has.lrr) has = { baf: keys.includes('BAF'), lrr: keys.includes('LRR') }
      const v = (f[9] ?? '').split(':')
      const at = (k: string) => { const i = keys.indexOf(k); return i >= 0 ? v[i] : undefined }
      const gt = at('GT') ?? ''
      const id = f[2] && f[2] !== '.' ? f[2] : `${bare(f[0])}:${pos}`
      return row(id, f[0], pos, fromGT(gt), gt, num(at('BAF')), num(at('LRR')),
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
    if (given && !(bare(r.chrom) === m.fileChrom && r.pos === m.filePos) && !(bare(r.chrom) === m.chrom && r.pos === m.pos)) {
      return drop(PLACE_DIFFERS)
    }
    return { ...r, chrom: m.chrom, pos: m.pos }
  }

  return {
    push(line: string): TableRow | null {
      if (format) {
        if (format === 'axiom') return markers ? place(parseRow(line, map as ColumnMap)) : parseRow(line, map as ColumnMap)
        if (!line.trim()) return null
        return place(parse(line))
      }
      if (!line.trim()) return null
      if (line.startsWith('#CHROM')) {
        firstHeader = line
        vcf(line.split('\t'))
        return null
      }
      if (line.startsWith('#')) return null
      // A Final Report's [Header] and [Data] markers; the settings lines between read as no header.
      if (/^\[/.test(line.trim())) return null
      if (!firstHeader) firstHeader = line
      const m = headerMap(line)
      if (m) { format = 'axiom'; map = m; firstHeader = line; return null }
      delim = sniff(line)
      const cells = split(line, delim)
      if (finalReport(cells) || table(cells)) { firstHeader = line; return null }
      return null
    },
    get format() { return format },
    get map() { return map },
    get samples() { return samples },
    get dropped() { return dropped },
    get missing() {
      if (format === 'axiom') return missingSignals(map as ColumnMap)
      return [
        ...(placed || markers ? [] : ['no chromosome or position column: a Final Report exported without Chr and Position is placed only by the marker map of a chip the tool is proven on']),
        ...(has.lrr ? [] : [missingColumn('log2r')]), ...(has.baf ? [] : [missingColumn('baf')]),
      ]
    },
    get firstHeader() { return firstHeader },
  }
}

/** Every row of a file held as lines, through one reader. */
export function readLines(lines: readonly string[], markers?: MarkerMap): { reader: LineReader; rows: TableRow[] } {
  const reader = lineReader(markers)
  const rows: TableRow[] = []
  for (const l of lines) { const r = reader.push(l); if (r) rows.push(r) }
  return { reader, rows }
}

/** The refusal for a file holding more than one sample, or null for one. */
export const manySamples = (r: LineReader): string | null => (r.samples.length > 1
  ? `Not scored: the file holds ${r.samples.length} samples, and one array is read as one sample. `
    + 'Load each sample as its own file.'
  : null)
