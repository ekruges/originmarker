/**
 * Every change in a run as one tab-separated table.
 *
 * WHY THIS IS THE PRIMARY OUTPUT AND THE PDF IS THE RECORD. The reader of this tool is a
 * bioinformatician or research-track embryologist re-analysing arrays after the fact, and their
 * next step is joining these calls against their own sample metadata. A 12-page PDF is the wrong
 * artefact for that: it signals a clinical deliverable while the disclaimer says it is not one,
 * and it cannot be joined to anything. The table can.
 *
 * ONE ROW PER CHANGE, and the columns say where the parent came from rather than only what it is.
 * A parent MEASURED on the interval, one INHERITED from a genome-level call, and one that is a
 * bare direction are three different claims, and a table that flattened them into one "parent"
 * column would invite exactly the counting error the panel warns about.
 */
import type { ParentageResult } from './parentage.ts'
import { kindOf, NOT_REPORTED_SAYS, partGainsUnreadSays, reportOf, SEEN, seenLocus, WORD, type CardSays } from './pageSays.ts'
import { segmentCoords } from './segments.ts'
import { CHROM_LEN, type Build } from './buildref.ts'
import { directionOf, originText } from './timing.ts'
import { countedBreakPieces, fragileSiteText } from './fragileSites.ts'

export type TableChange = {
  chrom: string
  startBp: number
  endBp: number
  kind: string
  origin?: string
  band?: string
  confidence?: number
  inheritedMargin?: number
  stage?: string
  informative?: number
  why?: string
  /** The word the result card puts on this change (pageSays.WORD). */
  word?: string
  /** When it arose, as the page prints it (timing.originText): one word, or each stretch with its own. */
  when?: string
  /** The fragile site a break of this piece falls in (fragileSites.ts), on a counted change only. */
  fragile?: string
  /** Whether the piece's ends were placed (edgesPlacedText); absent on a row that is not a piece. */
  edges?: string
  /** The parent is the mother, read from the father's absence with no mother loaded. */
  inferred?: boolean
}

/** The download's words for whether a piece's two ends were placed. */
export const edgesPlacedText = (d: { placed?: boolean; arm?: string }): string | undefined =>
  (d.placed === undefined ? undefined : d.placed ? 'both ends placed'
    : d.arm ? 'neither end placed: an arm-level call' : 'neither end placed: the scan window that found the change')

export type TableSample = {
  name: string
  originClass?: string
  /** The result card's headline word (pageSays.headlineOf). */
  headline?: string
  zygosity?: string
  role?: string
  genomeRate?: number
  explainable?: number
  informative?: number
  stage?: string
  /** A sentence about the whole sample that bears on every row: on a sample under the part-gain
   *  line, that gains of part of a chromosome are not read (pageSays.partGainsUnreadSays). */
  note?: string
  changes: readonly TableChange[]
}

/**
 * One sample of the table, from the card's own reading. With no parent loaded `role` is empty: the
 * result's role is a placeholder there. On a sample not reportable every row's word is "not
 * reported", as on the card, and its class column states only how it read against the array.
 */
export function tableSampleOf(name: string, r: ParentageResult, says: CardSays,
  /** The array's assembly: a whole chromosome read with no parent carries that chromosome's length. */
  build?: string | null): TableSample {
  const breaks = new Set(countedBreakPieces(says.list))
  const len = CHROM_LEN[(build === 'GRCh38' ? 'GRCh38' : 'GRCh37') as Build]
  // A whole chromosome is its whole extent: with no parent its last marker is not kept, so its length.
  const endOf = (d: { chrom: string; locus: string; endBp: number }) =>
    (d.locus === `chr${d.chrom}` && !d.endBp && len[d.chrom] ? len[d.chrom] : d.endBp)
  // The row's own marker count: the test's over the interval, else the piece's own segment.
  const markersOf = (d: { chrom: string; startBp: number; endBp: number; informative?: number }) => d.informative
    ?? r.segments?.find((x) => x.chrom === d.chrom && segmentCoords(x).start === d.startBp && segmentCoords(x).end === d.endBp)?.markers
  // With the father alone a maternal origin is inferred from his absence, as the report's header says.
  const inferred = says.setup === 'measured' || says.setup === 'rebuilt'
  const failed = reportOf(r) === 'not reportable' && !says.defects.length && r.integrity?.headline
    ? `${r.integrity.headline}. Nothing on this sample is reported.` : undefined
  return {
    name,
    headline: says.head.word,
    originClass: r.originClass,
    zygosity: r.zygosity,
    role: r.noParent ? undefined : r.role,
    genomeRate: r.genomeRate,
    explainable: r.explainable,
    informative: r.informative,
    stage: r.stage?.stage,
    // EVERY STATED VERDICT REACHES EVERY SURFACE. This column is the download's one place for a
    // sentence about the whole sample, and before this it carried neither `limits` nor `notes`
    // nor the site verdict, so a reader joining the table against their own metadata saw the
    // calls and none of the statements about what the run could not see. Notes are a result and
    // follow the card, which withholds them where the sample is not reportable; limits and the
    // site verdict are statements about the reading itself and are printed either way.
    note: [...(r.fileNotices ?? []).map((n) => `${n.headline} ${n.body}`), failed, r.siteVerdict,
      says.list.partGainsUnread !== undefined ? partGainsUnreadSays(says.list.partGainsUnread) : '',
      ...(reportOf(r) === 'not reportable' ? [] : r.notes ?? []), ...(r.limits ?? [])]
      .filter(Boolean).join(' ') || undefined,
    // On a sample not reportable a row states what was seen against the rest of the array, with no
    // class, parent or evidence sentence that would state a copy lost or gained.
    changes: says.defects.map((d) => (says.list.notReported
      ? { chrom: d.chrom, startBp: d.startBp, endBp: endOf(d), kind: SEEN[directionOf(d.kind) ?? 'none'],
        stage: d.stage, informative: markersOf(d), word: 'not reported', edges: edgesPlacedText(d),
        why: d.arm ? `${seenLocus(d)}. ${NOT_REPORTED_SAYS}` : NOT_REPORTED_SAYS }
      : {
        // A chromosome with no DNA signal is not called a copy loss here either.
        chrom: d.chrom, startBp: d.startBp, endBp: endOf(d), kind: d.noSignal ? 'no-dna-signal' : d.kind,
        origin: d.origin, band: d.band, confidence: d.confidence, inferred: inferred && d.origin === 'maternal',
        inheritedMargin: d.inheritedMargin, stage: d.stage, informative: markersOf(d),
        why: d.why, word: WORD[kindOf(d, says.setup)], when: originText(d), fragile: breaks.has(d) ? fragileSiteText(d) : undefined,
        edges: edgesPlacedText(d),
      })),
  }
}

export const COLUMNS = [
  'sample', 'sample_headline', 'sample_origin_class', 'sample_zygosity', 'loaded_parent', 'material', 'sample_note',
  'chrom', 'start_bp', 'end_bp', 'edges_placed', 'span_mb', 'class', 'word', 'when_it_arose',
  'parent', 'parent_basis', 'band', 'confidence', 'inherited_margin',
  'independent_determination', 'informative_markers', 'fragile_site', 'evidence',
] as const

/**
 * How the parent on this row was arrived at, which decides whether the row is its own evidence.
 *
 * `inherited` rows in one sample are ONE determination however many rows carry it, so the
 * `independent_determination` column is 1 on the first and 0 on the rest. Anything summing that
 * column gets the number of real determinations rather than the number of rows.
 */
const basisOf = (c: TableChange): string => {
  if (c.band === 'inherited') return 'inherited-from-genome-call'
  if (c.band === 'F') return 'direction-only'
  if (!c.origin || c.origin === 'unclear') return 'none'
  if (c.inferred) return 'inferred-from-paternal-absence'
  return 'measured-on-interval'
}

const cell = (v: unknown): string => {
  if (v === undefined || v === null) return ''
  if (typeof v === 'number') return Number.isFinite(v) ? String(v) : ''
  // Tabs and newlines would break the format; the evidence text legitimately contains neither
  // after this, and a quote is not special in TSV.
  return String(v).replace(/[\t\r\n]+/g, ' ').trim()
}

export function syngamyTable(samples: readonly TableSample[]): string {
  const lines: string[] = [COLUMNS.join('\t')]
  for (const s of samples) {
    const head = [cell(s.name), cell(s.headline), cell(s.originClass), cell(s.zygosity), cell(s.role)]
    // A sample with a note and no change still gets its row, so the note is in the file.
    if (!s.changes.length && s.note) {
      lines.push([...head, cell(s.stage), cell(s.note), ...Array(COLUMNS.length - 7).fill('')].join('\t'))
      continue
    }
    let inheritedSeen = false
    for (const c of s.changes) {
      const basis = basisOf(c)
      // The first inherited row in a sample carries the determination; the rest carry none.
      let independent = '1'
      if (basis === 'inherited-from-genome-call') {
        independent = inheritedSeen ? '0' : '1'
        inheritedSeen = true
      } else if (basis === 'none') independent = '0'
      lines.push([
        ...head, cell(c.stage ?? s.stage), cell(s.note),
        cell(c.chrom), cell(c.startBp), cell(c.endBp), cell(c.edges),
        cell(Number.isFinite(c.endBp - c.startBp) ? ((c.endBp - c.startBp) / 1e6).toFixed(3) : ''),
        cell(c.kind), cell(c.word), cell(c.when),
        cell(c.origin === 'unclear' ? '' : c.origin), cell(basis), cell(c.band),
        // A CONFIDENCE ONLY WHERE ONE IS REPORTABLE. Bands C and D suppress their digits in the
        // interface for the reason the mosaicism episode established, and a table that carried
        // them anyway would be the channel through which they are quoted.
        cell(c.band === 'A' || c.band === 'B' ? c.confidence : undefined),
        cell(c.inheritedMargin), independent,
        cell(c.informative), cell(c.fragile), cell(c.why),
      ].join('\t'))
    }
  }
  return `${lines.join('\n')}\n`
}
