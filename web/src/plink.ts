/**
 * plink's binary trio and text pair, converted to rows of the one table (reader.TableRow).
 *
 * These two are read here rather than in reader.ts because neither is one file of lines: the binary
 * form is three files and two of them are bytes, and the text form is two. Everything else about
 * them follows the rule file (web/src/FMT-UNIVERSAL-rule.md) exactly as the line readers do.
 *
 * WHAT THESE FORMATS CARRY, AND WHAT THEY DO NOT. Genotypes and positions, and NOTHING ELSE. There
 * is no intensity in a plink fileset at all, in any variant of it, so `log2R` and `baf` are null on
 * every row and both columns are named in `missing`. The copy-number code then refuses on the
 * absence. A plink fileset can never support a copy-number claim and this is where that is said.
 *
 * WHICH FILE IS WHICH IS READ FROM THE BYTES. The binary genotype file is recognised by its two
 * magic bytes, and each text file by the shape of its first row: the number of fields, which of
 * them are numbers, and whether the last two are allele tokens. A file name decides nothing. The
 * one ambiguous pair, a variant table and a sample table both having six fields, is settled against
 * the LENGTH of the binary file, which fixes the two counts between them.
 *
 * WHICH NUCLEOTIDE IS ALLELE A. R3 of the rule file: the alphabetically earlier of the marker's two
 * named alleles. A marker naming only one allele, or more than two across the samples of a text
 * file, is dropped by name, because a single named allele cannot be assigned consistently with
 * another file of the same run that names two.
 *
 * A chip marker map is not applied to a plink fileset: the variant table carries its own positions.
 * A fileset on an older assembly is reported by the build detector and refused, never lifted; see
 * R4 of the rule file for why no chain file is read anywhere in this project.
 *
 * Self-check:  node src/plink.check.ts
 */
import type { AB } from './informativity.ts'
import { missingColumn } from './platform.ts'
import type { Format, TableRow } from './reader.ts'

/** Which file of a fileset a given run of bytes is. */
export type PlinkPart = 'bed' | 'bim' | 'fam' | 'ped' | 'map'

/** The two magic bytes every plink binary genotype file opens with. */
const MAGIC = [0x6c, 0x1b]

/** Tokens that mean the allele was not observed. */
const ABSENT = new Set(['0', '-', 'N', '.', ''])

/** plink's numeric chromosome codes above 22, and the drop for code zero (unplaced). */
const CHROM: Record<string, string> = { 23: 'X', 24: 'Y', 25: 'XY', 26: 'MT' }

export const ONE_ALLELE = 'the variant names only one allele, so allele A cannot be fixed'
export const THREE_ALLELES = 'the variant carries more than two alleles across the samples'
export const UNPLACED = 'the variant is on no chromosome'

const isNum = (s: string) => s !== '' && Number.isFinite(Number(s))
const fields = (l: string) => l.trim().split(/\s+/)

/** The first six fields of a sample or genotype row: a family, a sample, two parents, a sex code
 *  and a phenotype. Tested, because without it any six-column text file read as a sample table. */
const pedigree = (f: string[]) =>
  /^[012MF]$/i.test(f[4] ?? '') && (isNum(f[5] ?? '') || (f[5] ?? '').toUpperCase() === 'NA')

/** The first line with anything on it, decoded from at most the head of the file. */
function firstLine(bytes: Uint8Array): string {
  const head = new TextDecoder().decode(bytes.subarray(0, 8192))
  for (const l of head.split('\n')) if (l.trim()) return l
  return ''
}

/**
 * Which file of a fileset this is, from its content.
 *
 * A six-field row is a variant table when its last two fields are allele tokens and its first is a
 * chromosome code, and a sample table when its fifth and sixth are a sex code and a phenotype.
 * Neither test is decisive on a fileset whose alleles were recoded to 1 and 2, because then a
 * variant table passes both, which is why `plinkRows` re-checks the pair against the binary file's
 * length and swaps them if the lengths say so. A row passing neither test is no part of a fileset.
 */
export function plinkRole(bytes: Uint8Array): PlinkPart | null {
  if (bytes.length >= 3 && bytes[0] === MAGIC[0] && bytes[1] === MAGIC[1]) return 'bed'
  const f = fields(firstLine(bytes))
  if (f.length === 3 || f.length === 4) return isNum(f[f.length - 1]) ? 'map' : null
  if (f.length === 6) {
    const allelic = f.slice(4).every((a) => /^(?:[ACGTN]+|[0-2]|-|\.)$/i.test(a))
    const chrom = /^(?:chr)?(?:[0-9]|1[0-9]|2[0-6]|[XYM]|XY|MT)$/i.test(f[0])
    if (allelic && chrom && isNum(f[3])) return 'bim'
    return pedigree(f) ? 'fam' : null
  }
  // The pedigree columns, not the parity of the allele columns: a reader sniffing the head of a
  // file sees one truncated line, and a genotype row of a dense array is megabytes long.
  if (f.length > 6 && pedigree(f)) return 'ped'
  return null
}

export interface PlinkRead {
  format: Format
  rows: TableRow[]
  /** Every sample the fileset names, in order; rows are the first one's. */
  samples: string[]
  dropped: Record<string, number>
  /** The channels a plink fileset cannot carry, named so nothing downstream invents them. */
  missing: string[]
}

/** The two channels no plink fileset carries, in any of its forms. */
const NO_SIGNAL = (): string[] => [missingColumn('log2r'), missingColumn('baf')]

/** One variant's place and the two nucleotides its genotypes are written in. */
interface Variant { id: string; chrom: string; pos: number; a1: string; a2: string }

const text = (bytes: Uint8Array) => new TextDecoder().decode(bytes)

/** `chrom id cM bp a1 a2`, as the binary form's variant table writes it. */
const parseBim = (s: string): Variant[] => s.split('\n').filter((l) => l.trim()).map((l) => {
  const f = fields(l)
  return { id: f[1] ?? '', chrom: f[0] ?? '', pos: Number(f[3]), a1: f[4] ?? '', a2: f[5] ?? '' }
})

/** `chrom id cM bp`, or `chrom id bp` where the map was written without the genetic distance. No
 *  alleles, which is why a text fileset pools them from the genotypes instead. The same reader
 *  takes a six-field variant table, whose fourth field is the position too. */
const parseMap = (s: string): Variant[] => s.split('\n').filter((l) => l.trim()).map((l) => {
  const f = fields(l)
  return { id: f[1] ?? '', chrom: f[0] ?? '', pos: Number(f.length >= 4 ? f[3] : f[2]), a1: '', a2: '' }
})

/** The sample identifier of a sample-table or genotype-table row. */
const who = (f: string[]) => (f[1] ?? f[0] ?? '')

/** The chromosome as this project spells it, or null where the variant is unplaced. */
function chromOf(c: string): string | null {
  const b = c.trim().replace(/^chr/i, '').toUpperCase()
  if (b === '0' || b === '') return null
  return CHROM[b] ?? (b === 'M' ? 'MT' : b)
}

/**
 * R3: allele A is the alphabetically earlier of the two named alleles.
 *
 * Returns which of the two given alleles is A, or null where fewer than two are named. The order is
 * taken from the alleles and not from the file, so two files of one run that see the same two
 * alleles agree without being read together.
 */
export function alleleA(a: string, b: string): string | null {
  const x = a.toUpperCase(), y = b.toUpperCase()
  if (ABSENT.has(x) || ABSENT.has(y) || x === y) return null
  return x < y ? x : y
}

const abRow = (v: Variant, chrom: string, gt: AB, raw: string, a: string, b: string): TableRow => ({
  probesetId: v.id, chrom, pos: v.pos, log2R: null, baf: null, copyNumber: null, genotype: gt,
  bestProbeset: true, unreadableGenotype: false, rawGenotype: raw, alleles: [a, b], quality: null,
  x: null, y: null,
})

/**
 * Read a whole fileset, given its files in any order.
 *
 * Null where the files do not make a fileset, so a caller refuses with its own words rather than
 * being handed an empty table that reads as a file holding no markers.
 */
export function plinkRows(parts: readonly Uint8Array[]): PlinkRead | null {
  const roles = parts.map((p) => ({ bytes: p, role: plinkRole(p) }))
  const first = (r: PlinkPart) => roles.find((x) => x.role === r)?.bytes
  const bed = first('bed')
  // Every six-field text file, kept as a pair rather than as two named files: a fileset whose
  // alleles were recoded to 1 and 2 makes its variant table look exactly like its sample table,
  // and only the binary file's length tells them apart.
  if (bed) {
    const six = roles.filter((x) => x.role === 'bim' || x.role === 'fam').map((x) => x.bytes)
    return six.length === 2 ? readBed(bed, six[0], six[1]) : null
  }
  const ped = first('ped'), mapFile = first('map') ?? first('bim')
  if (ped && mapFile) return readPed(ped, mapFile)
  return null
}

/** The variant and sample counts a binary file of this length is consistent with. */
const fits = (bed: Uint8Array, variants: number, samples: number) =>
  samples > 0 && variants > 0 && 3 + variants * Math.ceil(samples / 4) === bed.length

function readBed(bed: Uint8Array, one: Uint8Array, two: Uint8Array): PlinkRead | null {
  const dropped: Record<string, number> = {}
  const drop = (cause: string) => { dropped[cause] = (dropped[cause] ?? 0) + 1 }
  // The third magic byte: 1 is one variant after another, 0 is one sample after another. Refused
  // rather than read transposed, because reading it the wrong way round silently returns one
  // marker's genotypes as one sample's.
  if (bed[2] !== 1) {
    return { format: 'plink-bed', rows: [], samples: [], missing: NO_SIGNAL(), dropped: { [SAMPLE_MAJOR]: 1 } }
  }
  const rowsOf = (b: Uint8Array) => text(b).split('\n').filter((l) => l.trim())
  // The six-field ambiguity, settled on the one fact that fixes both counts at once.
  const forward = fits(bed, rowsOf(one).length, rowsOf(two).length)
  const [bimBytes, famBytes] = forward ? [one, two] : [two, one]
  const variants = parseBim(text(bimBytes))
  const people = rowsOf(famBytes).map((l) => who(fields(l)))
  if (!fits(bed, variants.length, people.length)) {
    return { format: 'plink-bed', rows: [], samples: people, missing: NO_SIGNAL(), dropped: { [LENGTH_DISAGREES]: 1 } }
  }
  const stride = Math.ceil(people.length / 4)
  const rows: TableRow[] = []
  variants.forEach((v, i) => {
    const chrom = chromOf(v.chrom)
    if (chrom === null) return drop(UNPLACED)
    if (!Number.isFinite(v.pos)) return drop(UNPLACED)
    const a = alleleA(v.a1, v.a2)
    if (a === null) return drop(ONE_ALLELE)
    const code = bed[3 + i * stride] & 3
    // 0 is homozygous for the variant table's first allele, 1 is missing, 2 heterozygous, 3
    // homozygous for its second. Which of those two is allele A comes from R3, not from the order
    // the table lists them in.
    const first: AB = v.a1.toUpperCase() === a ? 'AA' : 'BB'
    const gt: AB = code === 0 ? first : code === 2 ? 'AB' : code === 3 ? (first === 'AA' ? 'BB' : 'AA') : 'NC'
    const other = v.a1.toUpperCase() === a ? v.a2.toUpperCase() : v.a1.toUpperCase()
    rows.push(abRow(v, chrom, gt, String(code), a, other))
  })
  return { format: 'plink-bed', rows, samples: people, dropped, missing: NO_SIGNAL() }
}

export const SAMPLE_MAJOR = 'the binary file is written one sample at a time, which this reader does not transpose'
export const LENGTH_DISAGREES = 'the binary file\'s length matches neither the variant count nor the sample count given beside it'

function readPed(ped: Uint8Array, mapFile: Uint8Array): PlinkRead {
  const dropped: Record<string, number> = {}
  const drop = (cause: string) => { dropped[cause] = (dropped[cause] ?? 0) + 1 }
  const variants = parseMap(text(mapFile))
  const seen: Set<string>[] = variants.map(() => new Set<string>())
  const samples: string[] = []
  let firstCall: string[] = []
  for (const l of text(ped).split('\n')) {
    if (!l.trim()) continue
    const f = fields(l)
    if (f.length < 6) { drop(SHORT_ROW); continue }
    const g = f.slice(6)
    // A row carrying fewer allele columns than the variant table has variants is a truncated file,
    // and its missing columns would otherwise read as no-calls rather than as a truncation.
    if (g.length !== 2 * variants.length) drop(COUNT_DISAGREES)
    if (!samples.length) firstCall = g
    samples.push(who(f))
    // Pooled across every sample of the file, which is what makes the A and B labels of a text
    // fileset the same labels for every sample in it.
    for (let i = 0; i < variants.length; i += 1) {
      for (const t of [g[2 * i], g[2 * i + 1]]) {
        const u = (t ?? '').toUpperCase()
        if (!ABSENT.has(u)) seen[i].add(u)
      }
    }
  }
  const rows: TableRow[] = []
  variants.forEach((v, i) => {
    const chrom = chromOf(v.chrom)
    if (chrom === null || !Number.isFinite(v.pos)) return drop(UNPLACED)
    const alleles = [...seen[i]].sort()
    if (alleles.length > 2) return drop(THREE_ALLELES)
    if (alleles.length < 2) return drop(ONE_ALLELE)
    const [a, b] = alleles
    const p = (firstCall[2 * i] ?? '').toUpperCase(), q = (firstCall[2 * i + 1] ?? '').toUpperCase()
    const raw = `${p}${q}`
    const gt: AB = ABSENT.has(p) || ABSENT.has(q) ? 'NC'
      : p === q ? (p === a ? 'AA' : 'BB') : 'AB'
    rows.push(abRow(v, chrom, gt, raw, a, b))
  })
  return { format: 'plink-ped', rows, samples, dropped, missing: NO_SIGNAL() }
}

export const SHORT_ROW = 'the genotype row stops before its sample is named'
export const COUNT_DISAGREES = 'the genotype row carries a different number of alleles than the variant table has variants'
