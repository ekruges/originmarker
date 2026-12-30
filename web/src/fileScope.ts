/**
 * What a file holds, against the chip it was read as: the chromosomes it does not hold, and the
 * lines that could not be read as markers.
 *
 * A file cut short is scored on what it holds. A chromosome it does not hold is left out of the
 * reading altogether, the count sentences name the chromosomes it does hold, and every surface
 * (the card, the report, the changes table) says the file is incomplete and names what is missing,
 * so no sentence, count or figure speaks of a chromosome the file does not hold as read.
 *
 * Self-check:  node src/fileScope.check.ts
 */
import type { BuildCall } from './ingest.ts'
import type { ParentageResult } from './parentage.ts'
import { dropParentGaps } from './pageSays.ts'
import { CHIP, IN_FILE_SHARE } from './platform.ts'

/**
 * A chromosome is in the file where the file holds at least this share of the markers the chip
 * carries on it (platform CHROM_MARKERS). One share for every chromosome, written before it was
 * run (joy-tables/dev/H-plan-item.md): an export holds every marker of a chromosome it holds and a
 * cut one holds part, so the bar is the midpoint, as platform.KNOWN_SHARE_MIN is.
 *
 * DEFINED IN platform.ts, beside the counts it is taken against, because the chip check applies the
 * same share to refuse a file that reaches it on no chromosome at all (platform.notEnoughFile).
 * Re-exported here under the name every reader of this module already uses.
 */
export { IN_FILE_SHARE }

const AUTOSOMES = Array.from({ length: 22 }, (_, i) => String(i + 1))

/**
 * The chip's chromosomes the file does not hold, in the chip's order. None where the chip's
 * counts are not known.
 *
 * `rebuilt` is for a parent built from haploid products. Such a file keeps a marker only where
 * enough products agree, so it is thin on every chromosome and not cut short. Its bar is taken
 * against its own share of the chip's autosomes, so a chromosome that is really absent is still
 * named.
 */
export function notInFile(
  byChrom: ReadonlyMap<string, { markers: number }>, chip: Readonly<Record<string, number>> | null = CHIP.CHROM_MARKERS,
  rebuilt = false,
): string[] {
  if (!chip) return []
  const held = (c: string) => byChrom.get(c)?.markers ?? 0
  const sum = (f: (c: string) => number) => AUTOSOMES.reduce((n, c) => n + f(c), 0)
  const bar = IN_FILE_SHARE * (rebuilt ? sum(held) / sum((c) => chip[c] ?? 0) : 1)
  return Object.keys(chip).filter((c) => !held(c) || held(c) < bar * chip[c])
}

/** "1 to 10", "1 to 5, 7 and 9 to 22, X and Y": autosomes as runs, then the rest by name. */
function named(chroms: readonly string[]): string {
  const parts: string[] = []
  const nums = chroms.filter((c) => AUTOSOMES.includes(c)).map(Number)
  for (let i = 0; i < nums.length; i += 1) {
    let j = i
    while (j + 1 < nums.length && nums[j + 1] === nums[j] + 1) j += 1
    parts.push(j > i ? `${nums[i]} to ${nums[j]}` : String(nums[i]))
    i = j
  }
  parts.push(...chroms.filter((c) => !AUTOSOMES.includes(c)))
  return parts.length > 1 ? `${parts.slice(0, -1).join(', ')} and ${parts[parts.length - 1]}` : parts[0] ?? ''
}

const chromosomes = (cs: readonly string[]): string => `chromosome${cs.length === 1 && !/ to /.test(named(cs)) ? '' : 's'} ${named(cs)}`

/** The autosomes the file holds, as a count sentence names them; undefined where it holds all 22. */
export function scopeOf(notIn: readonly string[]): string | undefined {
  const held = AUTOSOMES.filter((c) => !notIn.includes(c))
  if (held.length === AUTOSOMES.length) return undefined
  return held.length ? chromosomes(held) : 'the chromosomes in this file, none of 1 to 22'
}

const linesNotRead = (unread: number, of = ''): string => (unread
  ? `${unread.toLocaleString('en-US')} line${unread === 1 ? '' : 's'}${of} could not be read as a marker and `
    + `${unread === 1 ? 'was' : 'were'} left out.`
  : '')

/** What the card, the report and the changes table say of an incomplete file; null for a whole one. */
export function incompleteNotice(notIn: readonly string[], unread: number): { key: string; headline: string; body: string } | null {
  const lines = linesNotRead(unread)
  if (notIn.length) {
    return {
      key: 'file-incomplete',
      headline: 'THIS FILE IS INCOMPLETE.',
      body: `It holds no markers, or fewer than half of those the chip carries, on ${chromosomes(notIn)}, `
        + `so nothing here is said about ${notIn.length === 1 ? 'it' : 'them'}.${lines ? ` ${lines}` : ''}`,
    }
  }
  return lines ? { key: 'file-lines', headline: 'THIS FILE IS INCOMPLETE.', body: lines } : null
}

/**
 * What the card says of a parent's file cut short; null for a whole one. On the chromosomes it does
 * not hold the cell is read as with no parent loaded there (pageSays.dropParentGaps).
 */
export function parentNotice(who: 'father' | 'mother', notIn: readonly string[], unread: number): { key: string; headline: string; body: string } | null {
  const lines = linesNotRead(unread, ' of it')
  if (!notIn.length && !lines) return null
  return {
    key: `${who}-file-incomplete`,
    headline: `THE ${who.toUpperCase()}'S FILE IS INCOMPLETE.`,
    body: [notIn.length ? `It holds no markers, or fewer than half of those the chip carries, on ${chromosomes(notIn)}, `
      + `so on ${notIn.length === 1 ? 'it' : 'these'} the cell is read as with no parent loaded.` : '', lines].filter(Boolean).join(' '),
  }
}

/** What the card says of what the file reader did to a file (rule I1); null where it did nothing. */
export function readerNotice(said: readonly string[], who?: 'father' | 'mother'): { key: string; headline: string; body: string } | null {
  if (!said.length) return null
  return {
    key: who ? `${who}-file-read` : 'file-read',
    headline: who ? `THE ${who.toUpperCase()}'S FILE WAS NOT READ AS WRITTEN IN FULL.` : 'THIS FILE WAS NOT READ AS WRITTEN IN FULL.',
    body: said.join(' '),
  }
}

/**
 * What the card says where the assembly of the file's positions is not determined (ingest.buildVerdict);
 * null where it is. Positions are read as the file gives them, and the chromosome arms, features and
 * lengths they are placed against are GRCh37's.
 */
export function assemblyNotice(b: BuildCall): { key: string; headline: string; body: string } | null {
  if (b.build) return null
  const fit = b.illegal.GRCh37 > 0 && b.illegal.GRCh38 > 0
    ? 'The positions in this file fit neither GRCh37 nor GRCh38'
    : 'The assembly of the positions in this file could not be determined'
  return { key: 'assembly', headline: 'Assembly undetermined.', body: `${fit}, so they are read as the file gives them and placed against GRCh37.` }
}

/** Said on every file of a chip whose per-chromosome counts the tool does not carry. */
export const UNCHECKED = { key: 'file-unchecked', headline: 'Completeness not checked.',
  body: 'The tool carries no per-chromosome marker counts for this chip, so whether this file holds every chromosome is not checked on it.' }

/** The result fields for one sample's file: none on a whole file, so a whole file's result is unchanged. */
export function fileReadOf(
  byChrom: ReadonlyMap<string, { markers: number }>, unread: number, build?: BuildCall,
  chip: Readonly<Record<string, number>> | null = CHIP.CHROM_MARKERS,
): { fileScope?: string; fileNotices?: { key: string; headline: string; body: string }[] } {
  const notIn = notInFile(byChrom, chip)
  const scope = scopeOf(notIn)
  const notices = [incompleteNotice(notIn, unread), chip ? null : UNCHECKED, build ? assemblyNotice(build) : null].filter((n) => n !== null)
  return { ...(scope ? { fileScope: scope } : {}), ...(notices.length ? { fileNotices: notices } : {}) }
}

/** What one file of a run holds short of the whole: the chromosomes `notInFile` names (their rows
 *  are not read), the lines not read as a marker (LineReader.unread) and what the reader said. */
export interface FileGaps { notIn: readonly string[]; unread: number; said: readonly string[] }

/**
 * What a scored sample's result says of its files: the sample's own (fileReadOf, readerNotice), then
 * each parent's, said once, with the cell read on the chromosomes a parent's file does not hold as
 * with no parent loaded there (pageSays.dropParentGaps). `parents` pairs each parent's gaps with who
 * it is and the result read against it. THE PAGE, THE ROW RUNNER AND THE COMMAND LINE ALL CALL
 * THIS, so no surface says a file's scope another way. Each must also leave the rows of `notIn` out
 * of every read, as the page does.
 */
export function sayFileScope(
  result: ParentageResult, profile: { byChrom: ReadonlyMap<string, { markers: number }>; build?: BuildCall }, sample: FileGaps,
  parents: readonly (readonly [FileGaps | undefined, 'father' | 'mother', ParentageResult | undefined])[],
): void {
  Object.assign(result, fileReadOf(profile.byChrom, sample.unread, profile.build))
  const add = (n: { key: string; headline: string; body: string } | null) => { if (n) result.fileNotices = [...result.fileNotices ?? [], n] }
  add(readerNotice(sample.said))
  for (const [g, who, on] of parents) {
    if (!g) continue
    add(parentNotice(who, g.notIn, g.unread))
    add(readerNotice(g.said, who))
    if (on) dropParentGaps(on, g.notIn)
  }
  const pn = parents.flatMap(([g]) => g?.notIn ?? [])
  if (pn.length) result.parentScope = scopeOf([...sample.notIn, ...pn]) ?? 'chromosomes 1 to 22'
}

/**
 * A file's genotype calls as one key, whatever its name, size or row order: a sum of a hash of each
 * marker and its call, two ways, with the count. Two files with identical calls share a key.
 */
export interface CallPrint { n: number; a: number; b: number }
export const emptyPrint = (): CallPrint => ({ n: 0, a: 0, b: 0 })
export function addCall(p: CallPrint, id: string, gt: string): void {
  let h1 = 0x811c9dc5
  let h2 = 0x9e3779b9
  const s = `${id}\t${gt}`
  for (let i = 0; i < s.length; i += 1) {
    const c = s.charCodeAt(i)
    h1 = Math.imul(h1 ^ c, 16777619)
    h2 = Math.imul(h2 ^ c, 2246822507)
  }
  p.n += 1
  p.a = (p.a + (h1 >>> 0)) >>> 0
  p.b = (p.b + (h2 >>> 0)) >>> 0
}
export const printKey = (p: CallPrint): string => `${p.n}:${p.a.toString(16)}:${p.b.toString(16)}`

/**
 * The files of a run that are another loaded file, each with what the page says of it. A sample
 * whose calls equal an earlier sample's is its copy and is not scored a second time; a file loaded
 * as a parent whose calls equal a sample's is that sample, and is refused in the parent role.
 */
export function sameFiles(
  files: readonly { id: string; name: string; role: string; calls?: string }[],
): Map<string, string> {
  const out = new Map<string, string>()
  const samples = files.filter((f) => f.role === 'sample' && f.calls)
  for (const f of files) {
    if (!f.calls) continue
    const first = samples.find((s) => s.calls === f.calls)
    if (!first || first === f) continue
    out.set(f.id, f.role === 'sample'
      ? `Not scored: this file is a copy of ${first.name}, loaded before it: its genotype calls are identical, so it is one array and is scored once.`
      : `Refused as the ${f.role === 'donor' ? 'father' : 'mother'}: its genotype calls are identical to those of the sample ${first.name}, and a file cannot be the parent of itself.`)
  }
  return out
}
