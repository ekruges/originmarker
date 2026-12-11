import { breathe } from './scan'
import { lrrWindows, sisterGains, sisterUnitOf, type LrrWindow } from './sisterGain'
import {
  collectParentRow, collectRow, emptyCollected, emptyParent, finishParent, noParent, parentRoleRefusal, scoreSample,
  type ParentIndex,
} from './scoreSample'
import { loadFounderPanel } from './answerKeys'
import { addCall, emptyPrint, fileReadOf, notInFile, parentNotice, printKey, readerNotice, sameFiles, scopeOf } from './fileScope'
import {
  emptyChipTally, idAt, idColumn, missingRequired, PANEL_UNREADABLE, recogniseChip,
  tallyChip, unreadableRefusal, useChip,
} from './platform'
import { FORMAT_NAME, conflictsOf, lineReader, manySamples } from './reader'
import { syngamyTable, tableSampleOf } from './syngamyTable'
import { ParentalBalancePanel } from './ParentalBalancePanel'
import { OverviewPanel } from './OverviewPanel'
import { armsFrom, overviewSampleOf, type Arms, type OverviewSample } from './overview'
import type { BalanceSample, PairedSample } from './parentalBalance'
import { useEffect, useRef, useState, type ReactNode } from 'react'
import { StageCallout } from './StageCallout'
import { ComparisonPanel } from './ComparisonPanel'
import {
  normaliseTrack, pooledRegions, pooledMarkers, type ComparisonResult,
} from './comparison'
import {
  Alert, Badge, Button, Group, Paper, Progress, SegmentedControl, Table, Text,
} from '@mantine/core'
import {
  accumulate, accumulateBaf, accumulateBuild, buildVerdict, emptyBafSums, emptyBuildSums,
  finishProfile, gates,
  type ChromStats, type Gate, type ProbeRow, type SampleProfile,
} from './ingest'
import { type AB } from './informativity'
import {
  agreement, classify, isAutosome, pair, pct,
  type ChromResult, type PairResult, type ParentageResult,
} from './parentage'
import {
  segmentCoords, MIN_SEGMENT_MARKERS, SEGMENT_LRT,
  type Segment,
} from './segments'
import type { Health } from './api'
import { int, utc } from './fmt'
import { EXAMPLE_CITATION, EXAMPLE_DENSITY, EXAMPLE_SETS, exampleFor, loadExample, type ExampleSet } from './examples'
import { analyseRuns, measureClustering, parseLocus, type RunResult } from './runlength'
import type { GainAnnotation } from './parentage'
import { sexCall } from './sexing'
import { type FeatureTrack } from './features'
import { fragileLines } from './fragileSites'
import type { Marker } from './informativity'
import { buildReportPdf, reportId, sha256, type ReportFile } from './syngamyPdf'
import { isInferredFile, parseInferredBanner, MARK_BYTES } from './inferredArray'
import { receiveHandoff, wantsHandoff } from './handoff'
import { syngamyLogText } from './logfile'
import { FeatureHeader, DropZone } from './FeatureHeader'
import { eachLine } from './fileLines'
import { asSamples } from './dropped'
import { RunLog } from './RunLog'
import { DefectCallout } from './DefectCallout'
import { plotData, type PlotData } from './plotSeries'
import { CallFigure, CellFigure, defectMark, rowMark, segmentMark, withheldMark, withheldRuns, type Mark } from './CallPlot'
import { runAlerts, type Defect } from './defects'
import {
  callTitle, cardSays, chromCells, countText, noSignalChroms, segmentSpanText, defectsForResult, gainCells, notReportable, seenHeading, segmentKindText, drawnOf, figureNote, kindBesideWord, MEASURED_WHERE, measuredSentence,
  PARENT_SENTENCE, readAgainst, seenMarkText, sexLine, tagOf, WORD, assemblyText, finalWhereOf, foldUnmeasured, dropParentGaps, NO_PARENT_TABLE_SAYS, listPieces, type TablePiece, type ChangeList, stageDoubtText,
  PARTLY_LOST_SAYS,
} from './pageSays'
import { groupUnits } from './abnormalities'
import { ORIGIN_WORD, readingOf, split, stretchText, timeGroup } from './timing'
import { stageFacts } from './stage'
import { sexBadge as sexBadgeOf, sexGates, shownSex, type SexMaterial } from './sexMaterial'
import { OTHER_LRT } from './otherParentLoss'
import { withheldCount, withheldHeading, withheldRows } from './withheld'
import { figureFooter } from './svgPdf'
import { reportMethods } from './syngamyPdf'
import {
  addCandidateRow, candidateGenomes, emptyCandidateTallies, findParent, fatherSearchText, type ParentSearchText,
} from './findParent'
/**
 * Syngamy - whether the two gametic genomes fused, and which parts of each survived.
 *
 * Files are read in this browser and there is no endpoint to send them to: these are a family's
 * arrays, and the terms promise nothing about a family is submitted or retained. The donor is
 * held as one call per marker and each sample streams against it, so memory stays flat.
 */

type Tag = 'READ' | 'PARSE' | 'CALL' | 'WARN' | 'DONE' | 'SCAN'
interface Line { tag: Tag; text: string }

const TAG_COLOR: Record<Tag, string> = {
  READ: 'var(--om-text-dim)',
  PARSE: 'var(--om-text-dim)',
  CALL: 'var(--om-blue)',
  WARN: 'var(--om-higher)',
  DONE: 'var(--om-blue)',
  SCAN: 'var(--om-text-dim)',
}

/**
 * The whole run reduced to what the parental comparison needs, one row per sample.
 *
 * ONLY MEASURED OR INHERITED PARENTS COUNT. A row graded F names no parent at all, and one whose
 * class blocks an origin never had one, so neither can contribute a side. The sample's parent is
 * the genome-level class where it has one, because that is what makes a uniparental genome the
 * clean comparison in the first place.
 */
/** Every scored sample of the run as the overview reads it, from the same card rows the cards count. */
function overviewRowsFor(entries: readonly Entry[]): OverviewSample[] {
  const rebuilt = !!entries.find((x) => x.role === 'donor')?.inferred
  return entries.filter((e) => e.result).map((e) => overviewSampleOf(
    cardSays(e.result!, e.maternal, e.paired?.originClass ?? e.result!.originClass, rebuilt).list,
    e.result!, e.result!.embryo))
}

function balanceRowsFor(entries: readonly Entry[]): BalanceSample[] {
  const out: BalanceSample[] = []
  for (const e of entries) {
    const r = e.result
    if (!r) continue
    const parent = r.originClass === 'gynogenetic' ? 'maternal' as const
      : r.originClass === 'androgenetic' ? 'paternal' as const : null
    // A sample that lost its class still declares which group it WOULD have joined, so an
    // exclusion correlated with quality is visible rather than silently repairing the balance.
    // A sample read with no parent loaded declares none.
    const declaredParent = r.noParent ? undefined : parent ?? (r.role === 'paternal' ? 'maternal' as const : 'paternal' as const)
    const events = defectsForResult(r)
      .filter((d) => d.origin && d.origin !== 'unclear' && d.band !== 'F')
      .map((d) => ({ cls: d.kind, chrom: d.chrom, startBp: d.startBp, endBp: d.endBp }))
    out.push({
      name: e.file.name,
      parent,
      declaredParent,
      originClass: r.originClass,
      informative: r.informative,
      explainable: r.explainable,
      material: r.stage?.stage ?? 'unknown',
      events,
    })
  }
  return out
}

/**
 * Biparental samples reduced to a within-sample maternal/paternal count.
 *
 * ONLY MEASURED ORIGINS COUNT HERE, and that is what keeps the design honest. The whole value of
 * comparing within one array is that both sides were read on the same chemistry in the same
 * reaction, so nothing about the array can favour one over the other. An inherited origin comes
 * from a genome-level call and would put every event in a sample on the same side; a direction-only
 * one carries no side at all. Either would import the between-sample confounds this design exists
 * to remove.
 */
function pairedRowsFor(entries: readonly Entry[]): PairedSample[] {
  const out: PairedSample[] = []
  for (const e of entries) {
    const r = e.result
    if (!r || r.originClass !== 'biparental') continue
    const measured = defectsForResult(r).filter((d) => d.band === 'A' || d.band === 'B'
      || d.band === 'C' || d.band === 'D')
    const maternalEvents = measured.filter((d) => d.origin === 'maternal').length
    const paternalEvents = measured.filter((d) => d.origin === 'paternal').length
    if (!maternalEvents && !paternalEvents) continue
    out.push({ name: e.file.name, maternalEvents, paternalEvents })
  }
  return out
}

/** Parents whose file is cut short, by their index: kept across Run presses with the index. */
const parentGaps = new WeakMap<object, { notIn: string[]; unread: number; said: readonly string[] }>()

/** How many log lines are kept. The oldest are dropped, so a run cannot grow the page without end. */
const LOG_LINES = 500

type Role = 'donor' | 'oocyte' | 'sample'
type State = 'profiling' | 'waiting' | 'running' | 'done' | 'failed'

interface Entry {
  id: string
  file: File
  role: Role
  state: State
  profile?: SampleProfile
  gates?: Gate[]
  result?: ParentageResult
  maternal?: ParentageResult
  paired?: PairResult
  error?: string
  /** This file is a genotype Germline reconstructed, not an array anyone measured. */
  inferred?: boolean
  /** Per-chromosome markers for the call plots, from the scoring pass. See plotSeries.ts. */
  series?: PlotData
  /** Lines after the header that could not be read as a marker, from loading. See fileScope.ts. */
  unread?: number
  /** The file's genotype calls as one key, from loading: equal keys are one array. See fileScope.ts. */
  calls?: string
  /** What the file reader said of the file on loading (rule I1, reader.readerSaid). */
  said?: readonly string[]
}

/** One parent held as a call per marker. The shape is scoreSample's, so the two cannot diverge.
 *  ponytail: two of these is ~130 MB on 825k-marker arrays. Fine on a desktop; if a laptop
 *  starts thrashing, the fix is a packed typed array keyed on a sorted probe list, not a cap. */
type DonorIndex = ParentIndex

/** A finished per-locus test, lifted to the page so the report can carry it. */
export interface LocusRun {
  chrom: string
  pos: number
  eventSizeBp?: number
  bySample: { name: string; results: RunResult[] }[]
}
interface Stage { id: string; markers: number; bytes: number; total: number }

const mb = (b: number): string => `${(b / 1e6).toFixed(1)} MB`

/** Hand a blob to the browser as a download. The only way anything leaves this page. */
function grab(blob: Blob, filename: string): void {
  const url = URL.createObjectURL(blob)
  const a = document.createElement('a')
  a.href = url
  a.download = filename
  document.body.appendChild(a)
  a.click()
  a.remove()
  URL.revokeObjectURL(url)
}


/**
 * Profile one file and run its sample gates. `inferred` is forwarded to `gates` and comes from the
 * file's reconstruction mark, never from the data.
 */
async function profileFile(
  file: File,
  onRow: ((r: ProbeRow) => void) | null,
  tick: (s: Partial<Stage>) => void,
  log: (tag: Tag, text: string) => void,
  inferred = false,
  role: 'parent' | 'sample' = 'sample',
  /** Why this pass reads the file, where it is read more than once: a file is streamed, never held. */
  pass = '',
  /** Chromosomes the file does not hold (fileScope.notInFile): their rows are not read at all. */
  skip?: ReadonlySet<string>,
): Promise<{ profile: SampleProfile; gates: Gate[]; unread: number; calls: string; said: readonly string[] }> {
  const byChrom = new Map<string, ChromStats>()
  const baf = emptyBafSums()
  const builds = emptyBuildSums()
  // Ids written with different values, from this file's first read: none of their rows is read.
  const leave = conflictsOf.get(file)
  const reader = lineReader(undefined, leave)
  let firstId = ''
  let n = 0
  let skipped = 0
  // The chip is recognised from the markers against the founder panel's. See platform.ts.
  // NO PANEL, NO READING. Everything this file is read against rests on it, the chip check first,
  // so a file is refused rather than scored with the panel missing: see platform.PANEL_UNREADABLE.
  const known = (await loadFounderPanel())?.freqB
  if (!known) throw new Error(PANEL_UNREADABLE)
  const chip = emptyChipTally()
  let firstHeader = ''
  // A header that never resolves may still name the marker id; the chip is then read from the ids.
  let idCol: ReturnType<typeof idColumn> = null
  const ids = emptyChipTally()
  const print = emptyPrint()
  log('READ', `${file.name}  ${mb(file.size)}${pass ? `, ${pass}` : ''}`)
  await eachLine(file, (line) => {
    if (!reader.format) {
      if (!firstHeader && line.trim() && !line.startsWith('#')) firstHeader = line
      reader.push(line)
      if (reader.format) {
        log('PARSE', reader.format === 'axiom'
          ? `header resolved, ${Object.keys(reader.map ?? {}).length - 1} columns mapped`
          : `header resolved: ${FORMAT_NAME[reader.format]}`)
        for (const m of reader.missing) log('WARN', `${file.name}: ${m}`)
      } else if (idCol) {
        const id = idAt(line, idCol)
        if (id && known) { ids.markers += 1; if (known.has(id)) ids.known += 1 }
      } else if ((idCol = idColumn(line))) firstHeader = line
      return
    }
    const r = reader.push(line)
    // A blank line is no line; any other that is not a row is counted as not read.
    if (!r) { if (line.trim()) skipped += 1; return }
    if (skip?.has(r.chrom)) return
    if (known) tallyChip(chip, r.probesetId, r.chrom, known)
    if (!firstId) firstId = r.probesetId
    addCall(print, r.probesetId, r.genotype)
    accumulate(r, byChrom)
    accumulateBaf(r, baf)
    accumulateBuild(r, builds)
    onRow?.(r)
    n += 1
    if (n % 100_000 === 0) { tick({ markers: n }); log('PARSE', `${int(n)} markers`) }
  }, (bytes) => tick({ bytes }))
  if (!reader.format) throw new Error(unreadableRefusal(missingRequired(firstHeader), idCol && known ? ids : null))
  if (reader.refusal) throw new Error(reader.refusal)
  const many = manySamples(reader)
  if (many) throw new Error(many)
  // RULE I1 R4: an id written with different values is left out whole, and its first row was read
  // before its second showed the conflict. The first read of a file, on loading, reads it again
  // without them; every later read is given them from the start.
  if (reader.conflicting.size && !leave) {
    if (onRow) throw new Error(`${file.name}: ids written with different values were found only on a later read. Load the file again.`)
    conflictsOf.set(file, new Set(reader.conflicting))
    return profileFile(file, onRow, tick, log, inferred, role,
      `read again without the ${int(reader.conflicting.size)} ids written with different values`, skip)
  }
  tick({ markers: n })
  // A repeated marker is not a line unread: the reader says it, read once or left out (rule I1 R4).
  skipped -= reader.repeated
  if (skipped) log('WARN', `${int(skipped)} rows unparseable, skipped`)
  for (const s of reader.said) log('WARN', `${file.name}: ${s}`)

  const profile: SampleProfile = {
    ...finishProfile(file.name, byChrom, baf, firstId, builds), build: buildVerdict(builds),
  }
  const call = recogniseChip(chip, profile.build, [...reader.missing])
  if (!call.proven) throw new Error(call.text)
  useChip(call.profile)
  const g = gates(profile, inferred, role)
  log('PARSE', `${int(n)} markers, ${byChrom.size} chromosomes`)
  log('CALL', `call rate over all markers ${pct(profile.callRate, 1)}, het ${pct(profile.hetRate, 1)}, `
    + `BAF spread at het calls ${Number.isFinite(profile.hetBafSd)
      ? profile.hetBafSd.toFixed(4) : 'n/a'}, `
    + `${role === 'parent' ? `sex ${profile.sex}, ` : ''}${profile.build.build ?? 'assembly undetermined'}`)
  for (const x of g) {
    if (x.verdict === 'exclude' || x.verdict === 'marginal') {
      log('WARN', `gate ${x.name}: ${x.verdict}`)
    }
  }
  return { profile, gates: g, unread: skipped, calls: printKey(print), said: reader.said }
}

/**
 * hg19 feature intervals, fetched once and shared. 13 KB gzipped, so it is fetched rather than
 * bundled, and a failure is not an error: placement is an addition to a run, never a gate on one.
 */
let featureTrack: FeatureTrack | null = null
let trackTried = false
async function loadFeatureTrack(): Promise<FeatureTrack | null> {
  if (featureTrack || trackTried) return featureTrack
  trackTried = true
  try {
    const r = await fetch(`${import.meta.env.BASE_URL}hg19_features.json`)
    // Normalised rather than cast. The shipped file stores intervals as tuples while every
    // consumer reads object fields, so a cast produced a track that matched nothing and said so
    // with a p value.
    if (r.ok) featureTrack = normaliseTrack(await r.json())
  } catch { /* offline or blocked; the run is unaffected */ }
  return featureTrack
}

export function SyngamyPage({ health }: { health?: Health | null }) {
  // Every figure file the page saves prints this version line.
  figureFooter.tool = health ? `OriginMarker ${health.version} (${health.release_codename})` : 'OriginMarker, version not reported'
  const [entries, setEntries] = useState<Entry[]>([])
  const [arms, setArms] = useState<Arms | null>(null)
  useEffect(() => { void loadFeatureTrack().then((t) => setArms(t ? armsFrom(t.gaps) : null)) }, [])
  /** Run-wide, because the comparison is a cohort question rather than a per-sample one. */
  const [comparison, setComparison] = useState<ComparisonResult | undefined>(undefined)
  const [donor, setDonor] = useState<DonorIndex | null>(null)
  const [oocyte, setOocyte] = useState<DonorIndex | null>(null)
  const [stage, setStage] = useState<Stage | null>(null)
  const [lines, setLines] = useState<Line[]>([])
  const [busy, setBusy] = useState(false)
  const [startedAt, setStartedAt] = useState<string | null>(null)
  const [examples, setExamples] = useState<ExampleSet | null>(null)
  const [saving, setSaving] = useState(false)
  const [locus, setLocus] = useState<LocusRun | null>(null)
  /** A file was removed since the last Run press. */
  const [removed, setRemoved] = useState(false)
  /** Several files labelled sperm: what the search found, and the file it named. */
  const [fatherSearch, setFatherSearch] = useState<(ParentSearchText & { namedId?: string }) | null>(null)
  const pick = useRef<HTMLInputElement>(null)

  // BUFFERED, because a line used to cost a React render and a 500-element array copy, and a run
  // writes hundreds of them in a burst. Three hundred lines was three hundred renders and 150,000
  // object copies, which is time spent on the log rather than on the analysis it describes.
  // The buffer flushes on a microtask, so a burst inside one chunk of work lands as one update and
  // is on screen before the next chunk starts.
  const logBuffer = useRef<Line[]>([])
  const flushLog = () => {
    if (!logBuffer.current.length) return
    const add = logBuffer.current
    logBuffer.current = []
    setLines((p) => [...p, ...add].slice(-LOG_LINES))
  }
  const downloadTable = () => {
    const rebuilt = !!entries.find((x) => x.role === 'donor')?.inferred
    const rows = entries.filter((e) => e.result).map((e) => tableSampleOf(e.file.name, e.result!,
      cardSays(e.result!, e.maternal, e.paired?.originClass ?? e.result!.originClass, rebuilt), e.profile?.build.build))
    const blob = new Blob([syngamyTable(rows)], { type: 'text/tab-separated-values' })
    const a = document.createElement('a')
    a.href = URL.createObjectURL(blob)
    a.download = `syngamy-changes-${new Date().toISOString().slice(0, 10)}.tsv`
    a.click()
    URL.revokeObjectURL(a.href)
  }

  const log = (tag: Tag, text: string) => {
    logBuffer.current.push({ tag, text })
    if (logBuffer.current.length === 1) queueMicrotask(flushLog)
  }
  const patch = (id: string, d: Partial<Entry>) =>
    setEntries((p) => p.map((e) => (e.id === id ? { ...e, ...d } : e)))

  // Opened from Germline with an array in hand. The reconstruction is passed across in
  // memory rather than through storage or a file picker, and lands here as the donor.
  const [handoff, setHandoff] = useState(() => wantsHandoff(window.location.hash))
  useEffect(() => {
    const stop = receiveHandoff((file, note) => {
      log('READ', `handed over from Germline: ${note}`)
      setHandoff(false)
      void add([file], () => 'donor')
    })
    return stop
    // Once, on mount. The opener only answers the first request.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [])

  const add = async (files: FileList | File[], roleFor?: (name: string) => Role | undefined) => {
    // SEVERAL FILES MAY BE ONE SAMPLE, and one file may need a marker map before it holds a row at
    // all. dropped.asSamples normalises what was dropped into the one shape this page reads, and
    // names what it would not read, so nothing below has to know that a sample can arrive as a
    // plink set or as a matrix carrying no positions. See web/src/dropped.ts.
    const dropped = await asSamples([...files])
    for (const n of dropped.notes) log('READ', n)
    for (const r of dropped.refusals) log('WARN', r)
    // Built OUTSIDE the state updater. Populating a local array from inside one and then looping
    // over it reads an array React has not filled yet, and every chip sits on "profiling".
    const seen = new Set(entries.map((e) => e.id))
    const fresh: Entry[] = []
    for (const f of dropped.files) {
      // A file given twice gets a chip of its own, so the run can say it is a copy: see fileScope.sameFiles.
      let id = `${f.name}:${f.size}`
      for (let k = 2; seen.has(id); k += 1) id = `${f.name}:${f.size}:${k}`
      seen.add(id)
      // The first file in is the likely donor and the rest samples. A guess, with the control
      // sitting on the chip to correct it.
      fresh.push({
        id,
        file: f,
        role: roleFor?.(f.name) ?? (entries.length + fresh.length === 0 ? 'donor' : 'sample'),
        state: 'profiling',
      })
    }
    if (!fresh.length) return
    setEntries((prev) => [...prev, ...fresh])

    // A reconstructed parent is a legitimate donor here and is the reason Germline writes one.
    // It is not a measured array, and every artefact of this run has to say which it was, so the
    // mark is read before anything is profiled rather than trusted to the file name.
    for (const e of fresh) {
      if (await isInferredFile(e.file)) {
        // On this object as well as in state: `patch` only queues an update, and the profiling
        // loop below reads these local entries.
        e.inferred = true
        patch(e.id, { inferred: true })
        log('WARN', `${e.file.name}: this is a RECONSTRUCTED genotype, not a measured array. `
          + 'Every call made against it inherits that, and the report says so throughout.')
      }
    }

    // Profile immediately, so the chip carries a shape and a quality read before anything is
    // compared. Nothing here needs the donor, which is why it can run on drop.
    for (const e of fresh) {
      setStage({ id: e.id, markers: 0, bytes: 0, total: e.file.size })
      try {
        const { profile, gates: g, unread, calls, said } = await profileFile(
          e.file, null,
          (x) => setStage((p) => ({
            id: e.id,
            total: e.file.size,
            markers: x.markers ?? (p?.id === e.id ? p.markers : 0),
            bytes: x.bytes ?? (p?.id === e.id ? p.bytes : 0),
          })),
          log, !!e.inferred, 'sample', 'read on loading for its chip and quality; a file is streamed, not held, so a run reads it again',
        )
        patch(e.id, { state: 'waiting', profile, gates: g, unread, calls, said })
      } catch (err) {
        const m = err instanceof Error ? err.message : String(err)
        log('WARN', `${e.file.name}: ${m}`)
        patch(e.id, { state: 'failed', error: m })
      }
    }
    setStage(null)
  }

  const loadExamples = async (set: ExampleSet) => {
    setBusy(true)
    setExamples(set)
    log('READ', `fetching the example "${set.label}": ${set.examples.length} public arrays`)
    try {
      const files = await Promise.all(set.examples.map((x) => loadExample(x)))
      const roles = new Map(set.examples.map((x) => [x.file.replace(/\.gz$/, ''), x.role]))
      setBusy(false)
      await add(files, (n) => roles.get(n))
    } catch (e) {
      setBusy(false)
      log('WARN', `examples: ${e instanceof Error ? e.message : String(e)}`)
    }
  }

  const save = async () => {
    setSaving(true)
    try {
      const files: ReportFile[] = []
      for (const e of entries) {
        // A candidate the search did not name was not a parent of this run.
        if (e.role === 'donor' && e !== fatherEntry) continue
        files.push({
          name: e.file.name,
          size: e.file.size,
          sha256: await sha256(e.file),
          role: e.role,
          markers: e.profile?.markers ?? 0,
          profile: e.profile,
          gates: e.gates,
          result: e.result,
          maternal: e.maternal,
          paired: e.paired,
          error: e.error,
          inferred: e.inferred,
        })
      }
      const rank = { donor: 0, oocyte: 1, sample: 2 }
      files.sort((a, b) => rank[a.role] - rank[b.role])
      const generatedAt = `${new Date().toISOString().replace('T', ' ').slice(0, 19)}Z`
      const id = reportId(files.map((f) => f.sha256).join('') + (startedAt ?? generatedAt))
      const blob = await buildReportPdf({
        files,
        donorHeterozygosity: donor?.heterozygosity ?? NaN,
        startedAt,
        generatedAt,
        tool: health ? `OriginMarker ${health.version} (${health.release_codename})`
          : 'OriginMarker',
        reportId: id,
        fromExamples: !!examples,
        locus,
        fatherSearch,
        // The run-wide feature comparison, if someone ran it. Without this line the field exists,
        // the drawing code exists, and the section never prints: input.comparison is always
        // undefined and the bundling silently does not happen.
        comparison,
      })
      grab(blob, `syngamy-report-${id}.pdf`)
    } finally {
      setSaving(false)
    }
  }

  const run = async () => {
    setBusy(true)
    setStartedAt(new Date().toISOString())
    setRemoved(false)
    let index = donor
    let maternalIndex = oocyte
    // ONE ARRAY IS SCORED ONCE, AND IS NEVER ITS OWN PARENT: identity is by genotype calls, never
    // by name or size. A sample's copy is left out here; a parent that is a sample is refused below.
    const same = sameFiles(entries.map((e) => ({ id: e.id, name: e.file.name, role: e.role, calls: e.calls })))
    for (const e of entries) {
      const why = same.get(e.id)
      if (why && e.role === 'sample') { log('WARN', `${e.file.name}: ${why}`); patch(e.id, { state: 'failed', error: why }) }
    }
    const live = entries.filter((e) => !(e.role === 'sample' && same.has(e.id)))

    const bar = (id: string, total: number) => (s: Partial<Stage>) =>
      setStage((p) => ({
        id,
        total,
        markers: s.markers ?? (p?.id === id ? p.markers : 0),
        bytes: s.bytes ?? (p?.id === id ? p.bytes : 0),
      }))

    // Both parents are indexed the same way and differ only in what they are then compared as,
    // which is the point: a maternal absence has to be measured by the same instrument as a
    // paternal one or the two rates cannot be set against each other.
    const indexParent = async (e: Entry, what: string): Promise<DonorIndex | null> => {
      const self = same.get(e.id)
      if (self) { log('WARN', `${e.file.name}: ${self}`); patch(e.id, { state: 'failed', error: self }); return null }
      patch(e.id, { state: 'running' })
      setStage({ id: e.id, markers: 0, bytes: 0, total: e.file.size })
      try {
        const pacc = emptyParent()
        // A chromosome the parent's file does not hold is not indexed: the cell is read there as with
        // no parent loaded. See fileScope.parentNotice.
        const notIn = e.profile ? notInFile(e.profile.byChrom) : []
        const { profile, gates: g } = await profileFile(
          e.file, (r) => collectParentRow(r, pacc), bar(e.id, e.file.size), log, !!e.inferred, 'parent', '', new Set(notIn),
        )
        // THE ONE REFUSAL THAT SHOULD STOP A RUN. Every downstream channel measures against the
        // loaded parent, so a parent array that failed its own gates cannot support any of them,
        // and continuing produces a report whose every row is a refusal traceable to this line.
        const parentBlocked = (g ?? []).filter((x) => x.verdict === 'exclude')
        if (parentBlocked.length) {
          log('WARN', `${what} failed ${parentBlocked.length} of its own gates: `
            + `${parentBlocked.map((x) => x.name).join(', ')}. Every channel below measures `
            + 'against this array, so nothing downstream can be trusted and the run stops here '
            + 'rather than producing a report of refusals')
          throw new Error(`parent array failed ${parentBlocked.length} gate(s)`)
        }
        // A RECONSTRUCTION CARRIES ITS OWN PARAMETERS AND THEY ARE NOT IN ITS GENOTYPES. The file
        // is homozygous at every marker, so its measured heterozygosity is 0.0% whatever the
        // reconstruction achieved, and the figure that matters was written to the banner at build
        // time. Read it here, where the parent is indexed, so every channel downstream sees it.
        const banner = e.inferred
          ? parseInferredBanner(await e.file.slice(0, MARK_BYTES).text()) ?? undefined
          : undefined
        const idx = finishParent(pacc, profile.build.build, banner)
        // A file that is not a parent's own DNA is refused in the role: see parentRoleRefusal.
        const refused = parentRoleRefusal(profile, !!e.inferred, e.role === 'oocyte' ? 'maternal' : 'paternal')
        if (refused) throw new Error(`${e.file.name} is ${refused}`)
        if (notIn.length || e.unread || e.said?.length) parentGaps.set(idx, { notIn, unread: e.unread ?? 0, said: e.said ?? [] })
        if (banner) {
          log('WARN', `${what} is a RECONSTRUCTED reference: ${banner.products} products, `
            + `${pct(banner.contamination, 3)} contamination. Its own heterozygosity of `
            + `${pct(banner.hRetained, 3)} and absence floor of ${pct(banner.spuriousAbsence, 3)} `
            + 'come from the banner, because a reconstruction reads 0% heterozygous by '
            + 'construction. Every call below inherits that')
        }
        log('DONE', `${what} indexed, ${int(idx.gt.size)} markers, `
          + `autosomal het ${pct(idx.heterozygosity, 3)}`)
        patch(e.id, { state: 'done', profile, gates: g })
        return idx
      } catch (err) {
        const m = err instanceof Error ? err.message : String(err)
        log('WARN', `${e.file.name}: ${m}`)
        patch(e.id, { state: 'failed', error: m })
        return null
      }
    }

    const candidates = entries.filter((e) => e.role === 'donor')
    const donorEntry = candidates.length === 1 ? candidates[0] : undefined
    // The index held may be a father a search named, not this file.
    if (donorEntry && (donorEntry.state !== 'done' || (fatherSearch && fatherSearch.namedId !== donorEntry.id))) {
      index = await indexParent(donorEntry, 'sperm donor')
      setDonor(index)
    }
    setFatherSearch(null)
    // SEVERAL FILES LABELLED SPERM: each is read against every sample by the parent check, and the
    // one whose genome alone is found is used as the father. See findParent.ts.
    // ponytail: every candidate is indexed and every sample read once more on each Run press;
    // keep the indexes across presses if runs of many candidates grow slow.
    if (candidates.length > 1) {
      index = null
      const freqB = (await loadFounderPanel())?.freqB
      const found: { e: Entry; p: DonorIndex }[] = []
      for (const e of candidates) {
        const p = await indexParent(e, `candidate father ${e.file.name}`)
        if (p) found.push({ e, p })
      }
      if (!freqB || !found.length) {
        log('WARN', freqB ? 'no candidate father could be read' : 'the founder panel did not load, and '
          + 'the search for the father needs its frequencies')
      } else {
        const gts = found.map((x) => x.p.gt)
        const cells = []
        for (const s of live.filter((e) => e.role === 'sample')) {
          const t = emptyCandidateTallies(found.length)
          log('READ', `${s.file.name}: read against ${found.length} candidate fathers`)
          setStage({ id: s.id, markers: 0, bytes: 0, total: s.file.size })
          try {
            await profileFile(s.file, (r) => addCandidateRow(t, gts, r, freqB), bar(s.id, s.file.size), log)
            cells.push(candidateGenomes(t))
          } catch (err) {
            log('WARN', `${s.file.name}: ${err instanceof Error ? err.message : String(err)}`)
          }
        }
        const search = findParent(cells, found.length)
        const said = fatherSearchText(search, found.map((x) => x.e.file.name))
        for (const r of said.rows) {
          log('CALL', `${r.name}: carries in ${r.carries}, none in ${r.none}, not shown in ${r.unshown}`)
        }
        log(search.outcome === 'named' ? 'DONE' : 'WARN', said.line)
        const named = search.named === null ? null : found[search.named]
        index = named?.p ?? null
        setFatherSearch({ ...said, namedId: named?.e.id })
      }
      setDonor(index)
    }
    const oocyteEntry = entries.find((e) => e.role === 'oocyte')
    if (oocyteEntry && oocyteEntry.state !== 'done') {
      maternalIndex = await indexParent(oocyteEntry, 'oocyte donor')
      setOocyte(maternalIndex)
    }

    // Computed once, not per sample: it is a property of the two parents, not of the embryo.
    const agree = index && maternalIndex ? agreement(index.gt, maternalIndex.gt) : NaN
    if (agree > 0.99) {
      log('WARN', `the two declared parents agree at ${pct(agree, 1)} of shared markers, which `
        + 'is one person in two files rather than two people')
    }

    // EITHER parent alone is enough. Nothing below this line is paternal except the label it is
    // given: the tally, the segments and the Mendelian exclusion all ask whether the LOADED
    // parent's copy is present, and which parent that is only decides what the answer is called.
    // Gating the whole run on a sperm donor meant an oocyte-only run silently did nothing at all.
    // WITH NO FILE LABELLED AS A PARENT THE RUN STILL READS WHAT NEEDS NONE. A parent that was
    // labelled and failed its own gates is different: that run stops, as above.
    const solo = index ?? maternalIndex ?? (donorEntry || oocyteEntry ? null : noParent())
    const soloRole: 'paternal' | 'maternal' = index ? 'paternal' : 'maternal'
    if (solo) {
      const pat = solo
      const mat = index ? maternalIndex : undefined
      // Genotypes retained per sample so that a sample's SIBLINGS in the same run can establish
      // which markers the embryo is heterozygous at. This is what removes the parental-array
      // requirement: unaffected cells of one embryo share both parents exactly. Kept as a plain
      // map per sample rather than streamed twice, since the run already holds every file.
      const sampleGt = new Map<string, Map<string, string>>()
      /** Finished samples, kept locally because patch() writes React state we cannot read back. */
      const finished: {
        id: string; result: ParentageResult; windows: LrrWindow[]
        pos: Map<string, { chrom: string; pos: number }>
      }[] = []
      // A RUN IS READ WHOLE. Sister arrays, units of one embryo and the parents are properties of
      // every array in the run, and Run is offered only after the files or their labels change, so
      // each press reads every sample again against the files loaded now.
      // ponytail: every sample is read again on each press, about 15 s each; keep each finished
      // sample's calls across Run presses if runs grow large.
      const queue = live.filter((e) => e.role === 'sample')
      // ONE IMPLEMENTATION OF THE ANSWER, in scoreSample.ts, which the command line and the
      // cross-surface check also call. What is left here is what only a browser has to do: read a
      // File, paint progress, and hold React state.
      // The founder panel, the parent-free answer key: with it the stage tells drop-in from a second
      // genome from noise on any material, with or without a parent. Null if it cannot be fetched,
      // which leaves the stage exactly as it was before panels.
      const readSample = async (s: (typeof queue)[number], sibs: Map<string, string>[]) => {
        const acc = emptyCollected(pat, mat, await loadFounderPanel())
        // A chromosome the file does not hold (a file cut short) is not read at all. See fileScope.ts.
        const notIn = new Set(s.profile ? notInFile(s.profile.byChrom) : [])
        const { profile, gates } = await profileFile(
          s.file, (r) => collectRow(r, pat, mat, acc), bar(s.id, s.file.size), log, false, 'sample', 'read again to score it', notIn,
        )
        // Which arrays are units of one embryo is a property of the run, not of this sample.
        const result = await scoreSample({ acc, profile, pat, mat, soloRole, sibs, sampleName: s.file.name, log })
        Object.assign(result, fileReadOf(profile.byChrom, s.unread ?? 0, profile.build))
        const rn = readerNotice(s.said ?? [])
        if (rn) result.fileNotices = [...result.fileNotices ?? [], rn]
        const maternal = acc.tm && mat
          ? classify(acc.tm, mat.heterozygosity, { role: 'maternal', yBearing: sexCall(acc.sex).yBearing })
          : undefined
        const paired = maternal ? pair(result, maternal, agree) : undefined
        // A parent's file cut short: said once on the card, and nothing said of that parent on the
        // chromosomes it does not hold.
        const gp = parentGaps.get(pat)
        const gm = mat ? parentGaps.get(mat) : undefined
        for (const [g, who, on] of [[gp, soloRole === 'paternal' ? 'father' : 'mother', result], [gm, 'mother', maternal]] as const) {
          if (!g) continue
          for (const n of [parentNotice(who, g.notIn, g.unread), readerNotice(g.said, who)]) {
            if (n) result.fileNotices = [...result.fileNotices ?? [], n]
          }
          if (on) dropParentGaps(on, g.notIn)
        }
        const pn = [...gp?.notIn ?? [], ...gm?.notIn ?? []]
        if (pn.length) result.parentScope = scopeOf([...notIn, ...pn]) ?? 'chromosomes 1 to 22'
        const series = { ...plotData(acc, {
          loaded: pat.absent ? null : { role: soloRole, gt: pat.gt }, second: result.parentWithheld ? null : mat?.gt ?? null,
        }), seen: notReportable(result) }
        // The 5 Mb window medians, kept because the sister reading in the post-pass needs this
        // cell's intensity after every cell's calls are known, and `acc` does not outlive this pass.
        return { profile, gates, result, maternal, paired, series,
          windows: lrrWindows(acc.cnByChrom), pos: acc.markerPos }
      }
      const othersOf = (id: string) => [...sampleGt.entries()].filter(([x]) => x !== id).map(([, m]) => m)
      // EVERY SAMPLE IS SCORED AGAINST EVERY OTHER ARRAY OF THE RUN, whatever the order of loading:
      // the genotype calls of all of them are read first, by the same tally the scoring keeps, so the
      // first sample scored sees the run as the last one does. A file that cannot be read has none,
      // and is left out of every other sample's run, as it is when it is scored. A run of one sample
      // has no other samples, so its calls are not read ahead.
      for (const s of queue.length > 1 ? queue : []) {
        log('READ', `${s.file.name}: genotype calls, for the run's other samples`)
        setStage({ id: s.id, markers: 0, bytes: 0, total: s.file.size })
        try {
          const acc = emptyCollected(pat, mat, await loadFounderPanel())
          await profileFile(s.file, (r) => collectRow(r, pat, mat, acc), bar(s.id, s.file.size), log, false, 'sample', '',
            new Set(s.profile ? notInFile(s.profile.byChrom) : []))
          sampleGt.set(s.id, acc.myGt)
        } catch {
          // Said when the sample itself is scored below.
        }
        await breathe()
      }
      let doneCount = 0
      for (const s of queue) {
        // Three things an operator can act on: which file, how many remain, and any refusal that
        // changes the final answer. Everything else belongs in the report.
        log('READ', `sample ${doneCount + 1} of ${queue.length}: ${s.file.name}`)
        doneCount += 1
        patch(s.id, { state: 'running' })
        setStage({ id: s.id, markers: 0, bytes: 0, total: s.file.size })
        try {
          const { profile, gates: g, result, maternal, paired, series, windows, pos } = await readSample(s, othersOf(s.id))
          // With no parent loaded there is no parent's absence to report, and soloRole is a placeholder.
          log('DONE', result.noParent
            ? `${s.file.name}: stage ${result.stage?.stage ?? 'unread'}, no parent loaded`
            : `${s.file.name}: ${paired?.originClass ?? result.originClass}, ${soloRole} `
              + `absent ${pct(result.genomeRate)} vs ceiling ${pct(result.explainable)}`
              + (maternal ? `, maternal absent ${pct(maternal.genomeRate)} vs ceiling `
                + `${pct(maternal.explainable)}` : ''))
          finished.push({ id: s.id, result, windows, pos })
          await breathe()
          patch(s.id, { state: 'done', profile, gates: g, result, maternal, paired, series })
        } catch (e) {
          const m = e instanceof Error ? e.message : String(e)
          log('WARN', `${s.file.name}: ${m}`)
          patch(s.id, { state: 'failed', error: m })
        }
      }

      // UNITS OF ONE EMBRYO, AND THE TIMING QUESTION THEY SETTLE.
      //
      // Whether a change came from the gamete or arose after fertilisation is not separable on one
      // cell. Across the units of one embryo it is rule B1 (timing.ts), read off each unit's own
      // card rows.
      //
      // THE GROUPING IS MEASURED RATHER THAN DECLARED. Two biopsies of one embryo are the same
      // genome and concord at 95.8% of shared called markers, against 54.9% for a parent-offspring
      // pair, so nobody has to label anything and a labelling slip cannot produce a confidently
      // wrong mechanism.
      // A GAIN THE SISTER'S LOSS POINTS AT. A copy one cell of an embryo lacks went to the other, so
      // the loss and the gain sit over one interval. The loss is the easy half: it stops the
      // genotyping. The gain is the hard half, because a third copy moves intensity by a fraction of
      // what a lost one does and a genome-wide scan for it must clear a bar set for everywhere it
      // might be. Told where to look it is one test.
      //
      // RUN OVER EVERY CELL OF THE RUN, NOT OVER THE GROUPS BELOW. sisterGain pairs cells by their
      // opposite-homozygote rate, because identity of calls is first order in dropout and these are
      // single cells; the grouping below uses identity and its threshold is set on trophectoderm
      // biopsies. Nesting this inside those groups would gate it behind the measure it exists to
      // avoid, and on blastomeres that gate almost never opens.
      if (finished.length > 1) {
        const sisterUnits = finished.map((u) => sisterUnitOf(u.result, u.windows,
          (sampleGt.get(u.id) ?? new Map()) as Map<string, AB>, u.pos))
        const found = sisterGains(sisterUnits)
        finished.forEach((u, i) => {
          u.result.sisterGains = found[i].map((g) => ({
            chrom: g.chrom, startBp: g.startBp, endBp: g.endBp, whole: g.whole,
            shift: g.shift, lrrZ: g.z, windows: g.windows,
          }))
          for (const g of found[i]) {
            log('DONE', `chr${g.chrom}${g.whole ? '' : ` ${(g.startBp / 1e6).toFixed(1)}-${(g.endBp / 1e6).toFixed(1)} Mb`}`
              + ' reads raised here and another array of this run, reading as the same genome, shows it'
              + ` lost: ${g.shift.toFixed(2)} log2 above this cell's own level, ${g.z.toFixed(1)} spreads`)
          }
          if (found[i].length) patch(u.id, { result: { ...u.result } })
        })
      }

      if (finished.length > 1) {
        const groups = groupUnits(finished, (a, b) => {
          const ga = sampleGt.get(a.id)
          const gb = sampleGt.get(b.id)
          return ga && gb ? agreement(ga as never, gb as never) : NaN
        })
        groups.forEach((group, gi) => {
          if (group.length < 2) return
          log('DONE', `${group.length} arrays are units of one embryo, by genotype concordance. `
            + 'Each change is read against the others for when it arose')
          // One call for the whole group, in timing.ts, so the page and the record harness read
          // the same rule off the same card rows.
          const timed = timeGroup(group.map((u) => readingOf(defectsForResult(u.result), u.result, !notReportable(u.result))))
          group.forEach((u, i) => {
            u.result.units = group.length
            u.result.embryo = gi
            u.result.uniformity = timed[i].map((e) => ({
              chrom: e.chrom, startBp: e.startBp, endBp: e.endBp, kind: e.kind, whole: e.whole, mechanism: e.mechanism, why: e.why,
              stretches: e.stretches, placed: e.placed,
            }))
            patch(u.id, { result: { ...u.result } })
            for (const m of u.result.uniformity) {
              for (const s of m.stretches) {
                log(s.mechanism === 'none' ? 'WARN' : 'DONE', `timing chr${m.chrom}`
                  + `${split(m.stretches) ? ` ${stretchText(s)}` : ''}: ${ORIGIN_WORD[s.mechanism] || 'no origin'}. ${s.why}`)
              }
            }
          })
        })
      }
    }
    setStage(null)
    setBusy(false)
  }

  // A file removed is a change too, though nothing is left waiting.
  const pending = entries.some((e) => e.state === 'waiting') || removed
  // The file the samples were scored against: the one labelled sperm, or the one a search named.
  const sperm = entries.filter((e) => e.role === 'donor')
  const fatherEntry = sperm.length > 1 ? sperm.find((e) => e.id === fatherSearch?.namedId) : sperm[0]
  // Either parent alone is enough to run. The analysis asks whether the LOADED parent's copy is
  // present, which is the same question whichever parent that is, so requiring a sperm donor
  // turned an oocyte-only run into a disabled button with no explanation.
  const hasDonor = entries.some((e) => e.role === 'donor')
  const hasParent = hasDonor || entries.some((e) => e.role === 'oocyte')

  return (
    <>
      {handoff && (
        <Alert color="blue" p="xs" mb={8}>
          <Text size="xs">
            Waiting for the reconstructed array from Germline. If nothing arrives, the tab that
            opened this one was closed: save the array there and drop it in here as the donor.
          </Text>
        </Alert>
      )}
      <FeatureHeader name="Syngamy" tagline="parent of origin from SNP arrays" />

      {lines.length > 0 && (
        <RunLog
          lines={lines}
          colours={TAG_COLOR}
          onDownload={() => grab(
            new Blob([syngamyLogText(lines, {
              tool: health ? `OriginMarker ${health.version} (${health.release_codename})`
                : 'OriginMarker',
              started: startedAt,
            }, {
              now: new Date().toISOString(),
              url: window.location.href,
              agent: navigator.userAgent,
            })], { type: 'text/plain;charset=utf-8' }),
            `syngamy-runlog-${new Date().toISOString().slice(0, 19).replace(/[:T]/g, '')}.txt`,
          )}
        />
      )}

      <Paper p="sm" mb={10}>
        <Group justify="flex-end" align="center" mb={8}>
          <Group gap={6}>
            <input
              ref={pick} type="file" multiple style={{ display: 'none' }}
              onChange={(e) => { if (e.target.files?.length) void add(e.target.files) }}
            />
            <Button variant="default" size="xs" disabled={busy}
              onClick={() => pick.current?.click()}
            >
              Add files&hellip;
            </Button>
            {entries.length === 0 && <Text size="xs" c="dimmed">Examples:</Text>}
            {entries.length === 0 && EXAMPLE_SETS.map((set) => (
              <Button key={set.id} variant="default" size="xs" disabled={busy} title={set.line}
                onClick={() => { void loadExamples(set) }}
              >
                {set.label}
              </Button>
            ))}
            <Button size="xs" disabled={busy || !pending} onClick={() => { void run() }}>
              Run
            </Button>
            {entries.some((e) => e.result) && (
              <Button variant="default" size="xs" disabled={busy || saving}
                onClick={() => { void save() }}
              >
                {saving ? 'Building\u2026' : 'Report (PDF)'}
              </Button>
            )}
            {/* THE JOINABLE OUTPUT, beside the record rather than behind it. A reader of this tool
                joins these calls against their own sample metadata, which a PDF cannot support. */}
            {entries.some((e) => e.result) && (
              <Button variant="default" size="xs" disabled={busy}
                onClick={() => { downloadTable() }}
                title="One row per change, tab separated"
              >
                Table (TSV)
              </Button>
            )}
            {entries.length > 0 && (
              <Button
                variant="subtle" size="xs" disabled={busy}
                onClick={() => {
                  setEntries([]); setDonor(null); setOocyte(null); setLines([]); setFatherSearch(null)
                  setStartedAt(null); setExamples(null); setLocus(null); setRemoved(false)
                }}
              >
                Clear
              </Button>
            )}
          </Group>
        </Group>

        <DropZone
          empty={entries.length === 0}
          prompt="Drop array exports here. Label a parent if one was arrayed; the rest are samples."
          onFiles={(f) => { void add(f) }}
        >
            <div style={{ display: 'flex', flexWrap: 'wrap', gap: 6 }}>
              {entries.map((e) => (
                <Chip
                  key={e.id} entry={e} busy={busy} stage={stage?.id === e.id ? stage : null}
                  onRole={(role) => patch(e.id, {
                    role,
                    state: e.profile ? 'waiting' : e.state,
                    result: undefined,
                    maternal: undefined,
                    paired: undefined,
                  })}
                  onRemove={() => { setEntries((p) => p.filter((x) => x.id !== e.id)); setRemoved(true) }}
                />
              ))}
          </div>
        </DropZone>

        {sperm.length > 1 && !fatherSearch && (
          <Alert color="gray" mt={8} p="xs">
            <Text size="xs">
              {sperm.length} files are labelled sperm. The run reads each against every sample,
              names the one whose genome is in them, and scores the samples against it.
            </Text>
          </Alert>
        )}
        {entries.filter((e) => e.role === 'oocyte').length > 1 && (
          <Alert color="orange" mt={8} p="xs">
            <Text size="xs">Only one file can be the oocyte donor.</Text>
          </Alert>
        )}
        {entries.length > 0 && !hasParent && (
          <Alert color="gray" mt={8} p="xs">
            <Text size="xs">
              No file is labelled as a parent. The run reads what needs none: the stage, the sex
              chromosomes, and copy number from the call rate and the intensity. Label one file
              sperm or oocyte to read which parent each chromosome came from. Either alone is
              enough, and loading both measures each side directly.
            </Text>
          </Alert>
        )}
      </Paper>

      {fatherSearch && (
        <Paper p="sm" mb={10}>
          <Text fw={600} size="xs" tt="uppercase" c="dimmed" mb={4} style={{ letterSpacing: '0.04em' }}>
            Which file is the father
          </Text>
          <Table fz="xs" withTableBorder={false} verticalSpacing={2} mb={6}>
            <Table.Thead>
              <Table.Tr>
                <Table.Th>Candidate</Table.Th><Table.Th>Carries in</Table.Th>
                <Table.Th>None in</Table.Th><Table.Th>Not shown in</Table.Th>
              </Table.Tr>
            </Table.Thead>
            <Table.Tbody>
              {fatherSearch.rows.map((r) => (
                <Table.Tr key={r.name}>
                  <Table.Td ff="monospace">{r.name}</Table.Td><Table.Td>{r.carries}</Table.Td>
                  <Table.Td>{r.none}</Table.Td><Table.Td>{r.unshown}</Table.Td>
                </Table.Tr>
              ))}
            </Table.Tbody>
          </Table>
          <Text size="xs" mb={4}>{fatherSearch.line}</Text>
          {fatherSearch.abstain && <Text size="xs" c="dimmed" mb={4}>{fatherSearch.abstain}</Text>}
          <Text size="xs" c="dimmed">{fatherSearch.limit}</Text>
        </Paper>
      )}

      {entries.filter((e) => e.result).map((e) => (
        <ResultCard
          key={e.id} entry={e}
          donorName={fatherEntry?.file.name ?? ''}
          oocyteName={entries.find((x) => x.role === 'oocyte')?.file.name ?? ''}
          rebuilt={!!fatherEntry?.inferred}
          expect={exampleFor(examples, e.file.name)?.expect}
          run={entries.map((x) => x.result)}
        />
      ))}

      {/*
        ONE COMPARISON OVER THE WHOLE RUN, NOT ONE PER SAMPLE. A single chip contributes a handful
        of regions, and under five the matched null has no shape at all: the answer would be "no
        conclusion" on almost every card. Pooled across every sample the run becomes a dataset, and
        the question is a cohort question anyway. Do the changes THIS EXPERIMENT found sit where the
        genome breaks anyway? That is not a property of one embryo.

        The regions carry their sample name so the grid stays readable and a coincidence can be
        traced back to the array it came from.
      */}
      {/* THE QUESTION THE TOOL EXISTS FOR, across the whole run rather than one sample. */}
      {entries.some((e) => e.result) && <OverviewPanel samples={overviewRowsFor(entries)} arms={arms} />}
      {/* Whose genome a sample carries needs a parent: with none loaded on any sample it has nothing to compare. */}
      {entries.some((e) => e.result && !e.result.noParent) && (
        <ParentalBalancePanel
          samples={balanceRowsFor(entries)}
          paired={pairedRowsFor(entries)}
        />
      )}
      {entries.some((e) => e.result) && (
        <ComparisonPanel
          regions={pooledRegions(entries, (sg) => segmentCoords(sg as never)).map((x) => x.region)}
          regionNames={pooledRegions(entries, (sg) => segmentCoords(sg as never)).map((x) => x.name)}
          markerPositions={pooledMarkers(entries)}
          loadTrack={loadFeatureTrack}
          existing={comparison}
          onDone={setComparison}
          sampleName={`${entries.filter((e) => e.result).length} samples in this run`}
          build={entries.find((e) => e.profile)?.profile?.build.build ?? 'assembly undetermined'}
        />
      )}

      {entries.some((e) => e.result) && (
        <LocusTest
          entries={entries} donor={donor} oocyte={oocyte} log={log}
          onResult={setLocus}
        />
      )}

      <RunInformation
        entries={entries} startedAt={startedAt} health={health} examples={!!examples} comparison={comparison}
        father={fatherEntry?.state === 'done' ? fatherEntry.file.name : undefined}
      />
    </>
  )
}

/* --- chip ----------------------------------------------------------------------------------- */

const STATE_COLOUR: Record<State, string> = {
  profiling: 'gray', waiting: 'gray', running: 'genomeBlue', done: 'genomeBlue', failed: 'red',
}

function Chip({ entry, busy, stage, onRole, onRemove }: {
  entry: Entry
  busy: boolean
  stage: Stage | null
  onRole: (r: Role) => void
  onRemove: () => void
}) {
  const { file, role, state, profile, result } = entry
  // With no parent the tile says what was read, the stage; `unclear` there is a refused array.
  const verdict = result?.noParent
    ? (result.stage?.stage === 'failed' ? 'unclear' : result.stage?.stage)
    : entry.paired?.originClass ?? result?.originClass
  const running = state === 'profiling' || state === 'running'

  return (
    <div
      className="om-chip"
      style={{
        border: '1px solid var(--om-border)',
        borderLeft: `3px solid ${verdict && verdict !== 'unclear' ? 'var(--om-blue)'
          : verdict === 'unclear' ? 'var(--om-higher)'
            : state === 'failed' ? '#c92a2a' : 'var(--om-border-strong)'}`,
        borderRadius: 2,
        background: '#fff',
        width: 318,
        maxWidth: '100%',
        padding: '6px 8px',
      }}
    >
      <Group gap={5} wrap="nowrap" align="center" mb={4}>
        <Text size="xs" fw={600} truncate style={{ flex: 1, minWidth: 0 }} title={file.name}>
          {file.name}
        </Text>
        <Badge
          size="xs" variant="light" style={{ flex: 'none', maxWidth: 'none' }}
          color={verdict ? (verdict === 'unclear' ? 'orange' : 'genomeBlue') : STATE_COLOUR[state]}
        >
          {result?.noParent && result.stage?.stage === 'failed' ? 'failed' : verdict?.replace(/[_-]/g, ' ') ?? state}
        </Badge>
        <button
          type="button" onClick={onRemove} disabled={busy || running} aria-label="Remove"
          style={{
            border: 0, background: 'none', cursor: 'pointer', padding: 0, lineHeight: 1,
            color: 'var(--om-text-dim)', flex: 'none', fontSize: 13,
          }}
        >
          ×
        </button>
      </Group>

      {/* On upload this is the sample's own per-chromosome heterozygosity; after a run it becomes
          paternal absence against that sample's noise ceiling. Both answer "what shape is this
          genome" at a glance, which is what the chip is for. */}
      <div style={{ height: 42, marginBottom: 4 }}>
        {running ? (
          <Progress value={stage?.total ? (stage.bytes / stage.total) * 100 : 0} size="sm" animated />
        ) : result && !result.noParent ? (
          <ChromStrip chroms={result.chroms} ceiling={result.explainable} />
        ) : profile ? (
          <ProfileStrip profile={profile} />
        ) : null}
      </div>

      <Group gap={4} wrap="nowrap" align="center" className="om-chip-foot">
        <SegmentedControl
          size="xs" value={role} disabled={busy || running} onChange={(v) => onRole(v as Role)}
          data={[{ label: 'sperm', value: 'donor' }, { label: 'oocyte', value: 'oocyte' },
            { label: 'sample', value: 'sample' }]}
          styles={{ root: { flex: 'none' }, label: { padding: '1px 6px', fontSize: 10 } }}
        />
        <Text
          size="xs" c="dimmed" ff="monospace" ta="right"
          style={{ flex: 1, minWidth: 0, whiteSpace: 'nowrap' }}
        >
          {running && stage
            ? `${int(stage.markers)} · ${mb(stage.bytes)}/${mb(stage.total)}`
            : result?.noParent && profile
              ? `${pct(profile.callRate, 0)} of all markers called · no parent`
            : result
              ? `${pct(result.genomeRate)} of ${pct(result.explainable)}`
              : profile
                // No stage before a run, so a sample's heterozygosity sex is not shown: on a
                // pronucleus it reads female. See sexMaterial.ts.
                ? `${int(profile.markers)} mk · ${pct(profile.callRate, 0)}${role === 'sample' ? '' : ` · ${profile.sex}`}`
                : mb(file.size)}
        </Text>
      </Group>

      {entry.error && <Text size="xs" c="red" mt={2}>{entry.error}</Text>}
    </div>
  )
}

/** One measured parent, as the line of numbers the call was made on. */
function Axis({ label, r }: { label: string; r: ParentageResult }) {
  const margin = r.genomeRate / r.explainable
  return (
    <Text size="xs" c="dimmed" ff="monospace">
      {label && `${label} `}absent {pct(r.genomeRate)} &middot; ceiling {pct(r.explainable)} &middot;{' '}
      {Number.isFinite(margin) ? `${margin.toFixed(1)}x` : '-'} &middot;{' '}
      {int(r.informative)} informative
      <br />
      {/* The ceiling's own two factors, so a ratio that fell is readable as the ceiling rising
          rather than the signal shrinking. They are what it is the product of. */}
      &nbsp;&nbsp;from {pct(r.noCallRate, 1)} no-call &times; {pct(r.hetFraction, 1)} het
      {Number.isFinite(r.dispersion) && (
        <>
          {' '}&middot; spread {r.dispersion.toFixed(2)} across chromosomes, cleanest{' '}
          {pct(r.minChromRate)}
        </>
      )}
    </Text>
  )
}

/**
 * One sample: what was found in the first two lines, the changes, the figure, then how it was read.
 *
 * The word and its line come from pageSays.headlineOf, the changes from pageSays.changeList; the
 * PDF and the summary table read the same two, so the three cannot disagree.
 */
/** The stage panel's facts, its doubt as the report prints it (pageSays.stageDoubtText). */
function stageCard(r: ParentageResult, profile: Entry['profile'], run: readonly (ParentageResult | undefined)[]) {
  if (!r.stage || !profile) return null
  const f = stageFacts(r.stage, profile, undefined, r.sexMaterial)
  return { ...f, doubt: stageDoubtText(f.doubt, r, run) }
}

function ResultCard({ entry, donorName, oocyteName, rebuilt, expect, run }: {
  entry: Entry; donorName: string; oocyteName: string; rebuilt: boolean
  /** Every sample's result in the run, for what the stage doubt says across one embryo. */
  run: readonly (ParentageResult | undefined)[]
  /** The bundled example's own line: what this card should say. */
  expect?: string
}) {
  const [open, setOpen] = useState(false)
  const r = entry.result!
  const m = entry.maternal
  const originClass = entry.paired?.originClass ?? r.originClass
  const { setup, list, head, title } = cardSays(r, m, originClass, rebuilt)
  const sexBadge = sexBadgeOf(r.sexChromosome, r.sexMaterial, !notReportable(r))
  const marks = marksOf(r, entry.series, list)
  // The ratio is kept for the reader and said to be what it is: pooled over every autosome, the
  // changed ones included, so a cell's own losses raise it.
  const pooled = [r, m].filter((x): x is ParentageResult => !!x && !x.noParent)
    .map((x) => `the ${x.role === 'paternal' ? 'father' : 'mother'}'s ${(x.genomeRate / x.explainable).toFixed(1)}x`)

  return (
    <Paper p={0} mb={12}>
      <div style={{
        padding: '13px 16px 10px',
        background: head.decided ? 'var(--mantine-color-genomeBlue-0)' : 'var(--mantine-color-orange-0)',
      }}
      >
        <Text size="xs" c="dimmed" mb={2}>
          {entry.file.name} &middot; {readAgainst(r, !!m, donorName, oocyteName)}
        </Text>
        <Group gap={10} align="baseline">
          <Text
            style={{ fontSize: 26, fontWeight: 700, letterSpacing: '-0.01em', lineHeight: 1.1 }}
            c={head.decided ? 'genomeBlue.9' : 'orange.9'}
          >
            {head.word}{countText(list)}
          </Text>
          {r.spermType !== 'unknown' && (
            <Badge size="sm" variant="outline" color="genomeGrey">
              {r.spermType.replace('_', '-')} sperm
            </Badge>
          )}
          {!r.noParent && (
            <Badge size="sm" variant="outline" color="genomeGrey">
              {r.zygosity.replace(/_/g, ' ')}
            </Badge>
          )}
          {/* An aneuploid sex chromosome is an abnormality like any other and is coloured as one. */}
          {sexBadge && (
            <Badge
              size="sm"
              variant={r.sexChromosome!.aneuploid ? 'filled' : 'outline'}
              color={r.sexChromosome!.aneuploid ? 'orange' : 'genomeGrey'}
              title={r.sexChromosome!.why}
            >
              {sexBadge}
            </Badge>
          )}
          {/* A chromosome with no row is the one result a reader cannot see, so it is named here. */}
          {(r.unmeasured ?? []).length > 0 && (
            <Badge
              size="sm" variant="outline" color="genomeGrey"
              title={r.unmeasured.map((u) => `chr${u.chrom}: ${u.why}`).join('\n')}
            >
              {r.unmeasured.length} not measured
            </Badge>
          )}
          {m && <Badge size="sm" variant="outline" color="genomeGrey">both parents measured</Badge>}
          {rebuilt && !m && <Badge size="sm" variant="outline" color="genomeGrey">father rebuilt</Badge>}
        </Group>
        <Text size="sm" mt={3}>{head.line}</Text>
        {expect && <Text size="sm" mt={3}><b>Example.</b> {expect}</Text>}
        <RunAlerts r={r} />
      </div>
      <div style={{ padding: '2px 16px 12px' }}>
        <DefectCallout
          list={list} setup={setup}
          plot={(g) => {
            const mk = rowMark(g.pieces, r.segments, loadedRole(r), entry.series?.endBp.get(g.chrom), g.deeper)
            // The title comes from the row, not from the figure: pageSays.callTitle, which reads
            // the same origin the row does, so the two cannot name different parents.
            return mk ? <CallFigure mark={seenMark(g.word === 'not reported', { ...mk, sentence: callTitle(g) })} data={entry.series} marks={marks} name={plotName(entry)} /> : null
          }}
        />
        {fragileLines(list).map((f, i) => <Text key={i} size="xs" c="dimmed" mt={4}>{f}</Text>)}
        <Withheld r={r} list={list} />
        <CellFigure data={entry.series} marks={marks} name={plotName(entry)} title={title}
          note={figureNote(list, drawnOf(r, defectsForResult(r)))} />
        <Group gap={12} align="center" mt={8}>
          <button
            type="button" className="om-primer-toggle" aria-expanded={open}
            onClick={() => setOpen((o) => !o)}
          >
            <span className="om-primer-toggle-caret">{open ? '▾' : '▸'}</span>
            <span>How this was read</span>
          </button>
        </Group>
        {open && (
          <div style={{ paddingTop: 4 }}>
            <Section title="How sure each word is">
              {!r.noParent && (
                <Text size="xs" mb={4} style={{ maxWidth: 780, lineHeight: 1.5 }}>
                  The headline reads each loaded parent&apos;s genome chromosome by chromosome, and the
                  cell&apos;s copy number. The genome-wide absence ratio
                  {pooled.length ? ` (${pooled.join(', ')} the noise ceiling)` : ''} is pooled over every
                  autosome, the changed ones included, so it decides the headline only where it calls a
                  parent absent.
                </Text>
              )}
              {!r.noParent && <Text size="xs" mb={4} style={{ maxWidth: 780, lineHeight: 1.5 }}>{PARENT_SENTENCE}</Text>}
              {(['two-ways', 'whole', 'second-test', 'run-only', 'allele-scan', 'unnamed', 'intensity', 'gain-parent', 'imbalance', 'doubled'] as const)
                .filter((k) => !r.noParent && measuredSentence(k, setup) !== 'Not measured on the answer key in this setup.')
                .map((k) => (
                  <Text key={k} size="xs" mb={2} style={{ maxWidth: 780, lineHeight: 1.45 }}>
                    <b>{WORD[k]}</b>: {kindBesideWord(k)} {measuredSentence(k, setup)}
                  </Text>
                ))}
              <Text size="xs" c="dimmed" mt={4}>Counts are right of scored, by kind of call and setup, {MEASURED_WHERE}.</Text>
            </Section>
            {entry.series && (
              <Section title="What each row of the figure shows">
                {entry.series.tracks.filter((t) => t.shown).map((t) => (
                  <Text key={t.key} size="xs" mb={2} style={{ maxWidth: 780, lineHeight: 1.45 }}>
                    <b>{t.label}</b>: {t.tech}
                  </Text>
                ))}
                <Text size="xs" c="dimmed" mt={2}>Every bar of a row holds as many markers; the grey band is the middle 80% of this cell&apos;s chromosomes with no change.</Text>
              </Section>
            )}
            <div style={{ marginTop: 6 }}>
              {!r.noParent && <Axis label={m ? 'paternal' : ''} r={r} />}
              {m && <Axis label="maternal" r={m} />}
            </div>
            <StageCallout facts={stageCard(r, entry.profile, run)} />
            {r.gains.length > 0 && (
              <div style={{ marginTop: 10 }}>
                <Text size="xs" fw={700} mb={4}>{seenHeading(notReportable(r), 'Extra copies, and where they came from')}</Text>
                {r.gains.map((g) => (
                  <div key={g.where} style={{ fontSize: 11, marginBottom: 5, lineHeight: 1.45 }}>
                    <span style={{ fontFamily: 'var(--om-mono)', fontWeight: 600 }}>{finalWhereOf(r.segments)(g.where)}{tagOf(r)(finalWhereOf(r.segments)(g.where))}</span>
                    {'  '}
                    <span style={{ color: g.called ? 'var(--om-blue)' : 'var(--om-higher)' }}>{gainCells(notReportable(r), g).origin}</span>
                    <div style={{ color: 'var(--om-text-dim)' }}>{gainCells(notReportable(r), g).why}</div>
                  </div>
                ))}
              </div>
            )}
            {notReportable(r) ? null : <SegmentCallout segments={r.segments} />}
            <GainCallout gains={r.gains.map((g) => ({ ...g, where: finalWhereOf(r.segments)(g.where) }))} seen={notReportable(r)} tag={tagOf(r)} />
            {entry.paired && entry.paired.notes.length > 0 && (
              <Section title="Both parents">
                {entry.paired.notes.filter((x) => !head.decided || !/cannot be classified/.test(x))
                  .map((x) => <Text key={x} size="xs" mb={3}>{x}</Text>)}
                {Number.isFinite(entry.paired.agreement) && (
                  <Text size="xs" c="dimmed" mt={3}>
                    The two parents agree at {pct(entry.paired.agreement, 1)} of shared markers.
                  </Text>
                )}
              </Section>
            )}
            <SampleDetail
              result={r} maternal={m} profile={entry.profile!} gates={entry.gates!}
              series={entry.series} name={plotName(entry)}
            />
          </div>
        )}
      </div>
    </Paper>
  )
}
function DotTrack({ points, rules, band, height = 42, ariaLabel }: {
  points: { key: string; y: number; weight: number; over: boolean; title: string }[]
  rules: { y: number }[]
  /** Everything at or below this height is inside the explainable range. Shaded, so a point
   *  clearing it is visible as leaving a region rather than as crossing a thin line. */
  band?: number
  height?: number
  ariaLabel: string
}) {
  if (!points.length) return null
  const W = 320
  const H = height
  const pad = 5
  const span = H - pad * 2
  const maxW = Math.max(...points.map((p) => p.weight), 1)
  const step = W / points.length
  const yPix = (v: number) => pad + span * (1 - Math.max(0, Math.min(1, v)))
  const floor = yPix(0)

  return (
    <svg
      viewBox={`0 0 ${W} ${H}`} preserveAspectRatio="none" role="img" aria-label={ariaLabel}
      style={{ width: '100%', height: H, display: 'block' }}
    >
      {points.map((p, i) => (i % 2 === 1 ? (
        <rect key={`z${p.key}`} x={i * step} y={0} width={step} height={H} fill="var(--om-zebra)" />
      ) : null))}

      {band !== undefined && (
        <rect
          x={0} y={yPix(band)} width={W} height={floor - yPix(band)}
          fill="var(--om-blue)" opacity={0.07}
        />
      )}

      {rules.map((r, i) => (
        <line
          key={i} x1={0} y1={yPix(r.y)} x2={W} y2={yPix(r.y)}
          stroke="var(--om-border-strong)" strokeWidth={0.6} strokeDasharray="3,2"
        />
      ))}

      {/* Stems. A dot alone floats; a stem ties it to the baseline and the profile of the whole
          genome becomes one silhouette. */}
      {points.map((p, i) => (
        <line
          key={`s${p.key}`}
          x1={i * step + step / 2} y1={floor} x2={i * step + step / 2} y2={yPix(p.y)}
          stroke={p.over ? 'var(--om-higher)' : 'var(--om-blue)'}
          strokeWidth={1} opacity={p.over ? 0.5 : 0.25}
        />
      ))}

      {points.map((p, i) => {
        const r = 1.6 + 2.2 * Math.sqrt(p.weight / maxW)
        return (
          <g key={p.key}>
            {p.over && (
              <circle
                cx={i * step + step / 2} cy={yPix(p.y)} r={r + 1.8}
                fill="none" stroke="var(--om-higher)" strokeWidth={0.8} opacity={0.45}
              />
            )}
            <circle
              cx={i * step + step / 2} cy={yPix(p.y)} r={r}
              fill={p.over ? 'var(--om-higher)' : 'var(--om-blue)'}
              opacity={p.over ? 1 : 0.75}
              stroke="#fff" strokeWidth={0.5}
            >
              <title>{p.title}</title>
            </circle>
          </g>
        )
      })}
      <line x1={0} y1={floor} x2={W} y2={floor} stroke="var(--om-border)" strokeWidth={0.6} />
    </svg>
  )
}

/** After a run: paternal absence as a multiple of this sample's own noise ceiling. */
function ChromStrip({ chroms, ceiling }: { chroms: ChromResult[]; ceiling: number }) {
  if (!chroms.length || !Number.isFinite(ceiling) || ceiling <= 0) return null
  const CAP = 10
  return (
    <DotTrack
      ariaLabel="per-chromosome paternal absence as a multiple of the noise ceiling"
      rules={[{ y: 1 / CAP }, { y: 3 / CAP }]}
      band={3 / CAP}
      points={chroms.map((c) => {
        const mult = c.rate / ceiling
        return {
          key: c.chrom,
          y: Math.min(1, mult / CAP),
          weight: c.informative,
          over: c.verdict !== 'present',
          title: `chr${c.chrom}: ${pct(c.rate, 2)} absent, ${mult.toFixed(1)}x ceiling, `
            + `${int(c.informative)} informative`,
        }
      })}
    />
  )
}

/** On upload: this sample's own per-chromosome heterozygosity, before anything is compared. A
 *  uniparental genome already sits flat along the floor here. */
function ProfileStrip({ profile }: { profile: SampleProfile }) {
  const chroms = [...profile.byChrom.entries()]
    .filter(([, v]) => v.called > 50)
    .sort((a, b) => a[0].length - b[0].length || a[0].localeCompare(b[0]))
  if (!chroms.length) return null
  // 2pq is bounded above by 0.5, so that is the axis top rather than a chosen one.
  const TOP = 0.5
  return (
    <DotTrack
      ariaLabel="per-chromosome heterozygosity"
      rules={[{ y: profile.hetRate / TOP }]}
      points={chroms.map(([c, v]) => ({
        key: c,
        y: (v.het / v.called) / TOP,
        weight: v.called,
        over: false,
        title: `chr${c}: het ${pct(v.het / v.called, 1)}, ${int(v.called)} called`,
      }))}
    />
  )
}

/* --- detail ---------------------------------------------------------------------------------- */

/** A table wider than the column it sits in scrolls inside its own box rather than pushing
 *  the card off the screen. Every table below is wider than a phone. */
const Scroll = ({ children }: { children: ReactNode }) => (
  <div className="om-scroll-x">{children}</div>
)

function Section({ title, children }: { title: string; children: ReactNode }) {
  return (
    <div style={{ marginTop: 10 }}>
      <Text fw={600} size="xs" tt="uppercase" c="dimmed" mb={3} style={{ letterSpacing: '0.04em' }}>
        {title}
      </Text>
      {children}
    </div>
  )
}

function Facts({ items }: { items: [string, ReactNode][] }) {
  return (
    <Scroll>
      <Table withTableBorder withColumnBorders>
        <Table.Tbody>
          {items.map(([k, v]) => (
            <Table.Tr key={k}>
              <Table.Td style={{ width: '30%' }}>{k}</Table.Td>
              <Table.Td ff="monospace">{v}</Table.Td>
            </Table.Tr>
          ))}
        </Table.Tbody>
      </Table>
    </Scroll>
  )
}

const GATE_COLOUR: Record<string, string> = {
  usable: 'green', marginal: 'orange', exclude: 'red', report_only: 'gray',
}

function Quality({ profile: p, gates, material, sexChromosome }: {
  profile: SampleProfile; gates: Gate[]; material?: SexMaterial
  sexChromosome?: { yBearing: boolean | null; yWhy?: string }
}) {
  // The heterozygosity sex stands only where two copies are shown. See sexMaterial.ts.
  const g = sexGates(gates, material)
  return (
    <>
      <Facts items={[
        ['Markers', int(p.markers)],
        ['Called, of all markers', `${int(p.called)}   ${pct(p.callRate, 1)}`],
        ['No-call', pct(p.nocallRate, 2)],
        ['Heterozygous, of called', pct(p.hetRate, 2)],
        // Two different measurements, so they sit together: how many heterozygotes SURVIVED, and
        // how far the survivors SCATTERED. The second is what decides the amplification class.
        ['Allele-fraction spread at het calls', Number.isFinite(p.hetBafSd)
          ? `${p.hetBafSd.toFixed(4)}   ${p.hetBafSd <= 0.11 ? 'unamplified' : 'amplified'}`
          : '-'],
        ['chrX / autosomal het', p.chrXHetRatio === null ? '-' : p.chrXHetRatio.toFixed(3)],
        ['Sex', shownSex(p.sex, material, sexChromosome)],
        ['Product', p.product],
        ['Assembly', assemblyText(p.build)],
        ['Coding', `${p.coding.verdict}   ${p.coding.note}`],
        ['Mean BAF, AA / AB / BB', [p.coding.meanBafHom0, p.coding.meanBafHet, p.coding.meanBafHom2]
          .map((x) => (x === null ? '-' : x.toFixed(3))).join('   ')],
      ]}
      />
      <Scroll>
        <Table withTableBorder withColumnBorders mt={6}>
          <Table.Thead>
            <Table.Tr>
              <Table.Th style={{ width: '24%' }}>Gate</Table.Th>
              <Table.Th ta="right" style={{ width: '10%' }}>Value</Table.Th>
              <Table.Th style={{ width: '13%' }}>Verdict</Table.Th>
              <Table.Th>Basis</Table.Th>
            </Table.Tr>
          </Table.Thead>
          <Table.Tbody>
            {g.map((x) => (
              <Table.Tr key={x.name}>
                <Table.Td>{x.name}</Table.Td>
                <Table.Td ta="right" ff="monospace">{x.value === null ? '-' : pct(x.value, 1)}</Table.Td>
                <Table.Td>
                  <Badge size="xs" variant="light" color={GATE_COLOUR[x.verdict] ?? 'gray'}>
                    {x.verdict.replace(/_/g, ' ')}
                  </Badge>
                </Table.Td>
                <Table.Td><Text size="xs" c="dimmed">{x.detail}</Text></Table.Td>
              </Table.Tr>
            ))}
          </Table.Tbody>
        </Table>
      </Scroll>
    </>
  )
}

/**
 * Chromosomal change, said once and prominently, at the top of the detail.
 *
 * A partly lost chromosome is the finding a reader is least likely to go looking for and most
 * likely to need: the whole-chromosome verdict for it is "unclear", which reads like an absence
 * of information rather than a located event. So this states it before anything else in the
 * detail, in the same visual language the tool uses for a warning, and the table below it carries
 * the numbers rather than replacing the sentence.
 */
/** What each segment kind is, in one line, because they are different events and a reader must
 *  not read a copy loss as a parental one or the reverse. */
// THE PARENT COMES FROM THE SEGMENT, NOT FROM THE LOADED ROLE. The absence scan runs once per
// parent against that parent's own homozygous markers, so a segment carries which run found it.
// Labelling every one with the loaded role was right while only one run existed and names the
// wrong parent on every segment the second run finds. Falls back to the role, which is what a
// single-parent run means by definition.
// A segment carries `lrrShift` exactly when a likelihood scan of otherParentLoss.ts made it. Those
// scans score on their own scale, divided by the array's clustering, so each row is read against
// the threshold of the scan that made it.
const fromAlleleScan = (sg: Segment): boolean => sg.lrrShift !== undefined
const thresholdOf = (sg: Segment): number => (fromAlleleScan(sg) ? OTHER_LRT : SEGMENT_LRT)
/** Intensity change across a row in log2, signed; a dash where it was not measured. */
const intensityText = (sg: Segment): string => (
  sg.lrrShift !== undefined && sg.lrrShift !== null && Number.isFinite(sg.lrrShift)
    ? `${sg.lrrShift > 0 ? '+' : ''}${sg.lrrShift.toFixed(2)}` : '–')

/** What a segment row shows, for the hover on its plot box. */
const segmentLines = (sg: Segment, quiet: ReadonlySet<string>, seen = false): string[] => {
  const co = segmentCoords(sg)
  if (seen) return [`${segmentKindText(true, sg)}, chr${sg.chrom}`, `${int(co.start)}-${int(co.end)}`, `${int(sg.markers)} markers`]
  return [
    `${segmentKindText(false, sg, quiet)}, chr${sg.chrom}`,
    `${int(co.start)}-${int(co.end)}, ${co.interval}`,
    `${segmentSpanText(sg)}, ${int(sg.markers)} markers`,
    `missing-copy signal ${pct(sg.rate, 1)} inside, ${pct(sg.nullRate, 1)} with both copies present`,
    `score ${sg.arm ? 'n/a' : sg.score.toFixed(0)} against ${thresholdOf(sg)}, intensity ${intensityText(sg)}`,
  ]
}

/** A figure mark on a sample not reportable: what was seen, with no lines that name a change. */
export const seenMark = (seen: boolean, m: Mark): Mark => (seen ? { ...m, ...seenMarkText(m), lines: [], said: undefined } : m)

const plotName = (e: Entry): string => e.file.name.replace(/\.[^.]*$/, '')

/** The loaded parent's role, or none. */
export const loadedRole = (r: ParentageResult): 'paternal' | 'maternal' | null => (r.noParent ? null : r.role)

/** Every printed change and every run found and withheld, as the cell figures mark them. */
/**
 * What the figure marks: every change the card lists, plus the runs it found and withheld.
 *
 * The card counts only some of those rows, so each mark carries the word the counting rule gave it
 * and the figure's list says so on the line. A figure that marked eleven things under a headline of
 * ten changes, with nothing to tell them apart, reads as a contradiction.
 */
export function marksOf(r: ParentageResult, data: PlotData | undefined, list?: ChangeList): Mark[] {
  // Matched on what a change IS, not on object identity: the card builds its own list from its own
  // pass over the result, so the two sets of rows are equal in value and different in identity.
  const key = (d: Defect) => `${d.chrom}|${d.startBp}|${d.endBp}|${d.kind}`
  const status = new Map<string, Mark['status']>()
  for (const g of list?.counted ?? []) for (const d of g.pieces) status.set(key(d), 'counted')
  for (const g of list?.once ?? []) for (const d of g.pieces) status.set(key(d), 'one reading')
  for (const g of list?.seen ?? []) for (const d of g.pieces) status.set(key(d), 'also seen')
  for (const g of list?.notReported?.rows ?? []) for (const d of g.pieces) status.set(key(d), 'not reported')
  const marks: Mark[] = []
  for (const d of defectsForResult(r)) {
    const m = defectMark(d, r.segments, loadedRole(r), data?.endBp.get(d.chrom))
    if (m) marks.push({ ...m, status: status.get(key(d)) })
  }
  for (const sg of withheldRuns(r.refusals)) marks.push(withheldMark(sg, loadedRole(r)))
  // On a sample not reportable every mark states what was seen, never a copy lost or gained.
  if (notReportable(r)) return marks.map((m) => ({ ...seenMark(true, m), status: 'not reported' as const }))
  return marks
}

/** Opens or closes a row's chromosome plot. */
const PlotToggle = ({ open, onClick }: { open: boolean; onClick: () => void }) => (
  <button
    type="button" onClick={onClick} aria-expanded={open}
    style={{
      border: '1px solid var(--om-border-strong)', background: open ? 'var(--om-head-bg)' : '#fff',
      font: 'inherit', fontSize: 11, padding: '0 5px', marginRight: 6, cursor: 'pointer',
    }}
  >
    {open ? 'hide plot' : 'plot'}
  </button>
)

/**
 * Where each extra copy came from, or why that cannot be said.
 *
 * A gain with no origin is still shown. Hiding it would leave the reader believing the tool had
 * nothing to say about a finding it did make, and the reason for the refusal is the useful part:
 * an extra copy of the same homologue is bit-identical to a single copy and no channel this
 * array carries can see it.
 */
function GainCallout({ gains, seen = false, tag = () => '' }: { gains: GainAnnotation[]; seen?: boolean; tag?: (where: string) => string }) {
  if (!gains.length) return null
  return (
    <div style={{ marginTop: 10, border: '1px solid var(--om-border)', padding: '10px 12px' }}>
      <Text size="xs" fw={700} mb={6}>
        {seenHeading(seen, 'Extra copies, and where they came from')}
      </Text>
      {gains.map((g) => (
        <div key={g.where} style={{ marginBottom: 8 }}>
          <div style={{ fontSize: 12 }}>
            <span style={{ fontFamily: 'var(--om-mono)', fontWeight: 600 }}>{g.where}{tag(g.where)}</span>
            <span style={{ color: 'var(--om-text-dim)' }}>{' '}{gainCells(seen, g).kind}{' \u00b7 '}</span>
            <span style={{ color: g.called ? 'var(--om-blue)' : 'var(--om-higher)', fontWeight: 600 }}>
              {gainCells(seen, g).origin}
            </span>
          </div>
          <div style={{ fontSize: 11, color: 'var(--om-text-dim)', lineHeight: 1.45 }}>{gainCells(seen, g).why}</div>
        </div>
      ))}
      <Text size="xs" c="dimmed" style={{ lineHeight: 1.45 }}>
        Not validated on a true positive: no confirmed gain with a known origin exists in the
        material behind these thresholds, so this has been shown to refuse correctly and never to
        fire correctly. See the audit.
      </Text>
    </div>
  )
}

/**
 * Where the regions landed. Positional only, and the null is stated on the page rather than left
 * to the reader, because the number means nothing without it: a region is only callable where
 * markers are, so the comparison is against intervals carrying the same number of markers.
 */


/**
 * What would stop an operator, above the fold.
 *
 * ALL THREE OF THESE WERE COMPUTED AND SHOWN NOWHERE. The run decided the sample was damaged, or
 * that the material is not what the operator declared, or that the parental array is not the sex
 * its slot requires, and then the page printed the findings as though none of it had happened. A
 * warning behind a collapsed "Detail" toggle is a warning nobody reads, so this sits in the header
 * with the badges, before any result.
 */
function RunAlerts({ r }: { r: ParentageResult }) {
  const alerts = runAlerts(r)
  if (!alerts.length) return null
  return (
    <div style={{ marginTop: 8 }}>
      {alerts.map((a) => (
        <div
          key={a.key}
          style={{
            border: '1px solid var(--om-higher)',
            borderLeftWidth: 3,
            padding: '7px 10px',
            marginBottom: 6,
            fontSize: 12,
            lineHeight: 1.5,
          }}
        >
          <div style={{ fontWeight: 700, color: 'var(--om-higher)' }}>{a.headline}</div>
          <div style={{ color: 'var(--om-text-dim)', marginTop: 2 }}>{a.body}</div>
        </div>
      ))}
    </div>
  )
}

function SegmentCallout({ segments }: { segments: Segment[] }) {
  if (!segments.length) return null
  return (
    <Section title="What the scans read">
      <Text size="xs" mb={4} style={{ maxWidth: 760, lineHeight: 1.5 }}>
        A whole chromosome&apos;s reading does not say where on it a change sits, so it is also
        scanned in stretches. Two different things are read. <b>A parent&apos;s copy missing</b> means that
        parent&apos;s alleles are absent over the stretch: the DNA there came from the other parent.
        <b> Copy lost</b> or <b>extra copy</b> means the DNA itself is absent or added, called only
        where the array stopped genotyping and the intensity agrees by at least 1.0 log2.
      </Text>
      <Text size="xs" c="dimmed" style={{ maxWidth: 760, lineHeight: 1.5 }}>
        Measured over 46 arrays, that intensity requirement takes the copy-number scan from 31 regions,
        including a 44.9 Mb one on a bulk diploid adult who cannot have it, to 17 with none on any of
        the six bulk arrays. Extra copies are found by the same machinery with the shift reversed,
        validated on a constructed positive class: a block of a whole-chromosome-gain array spliced
        into a clean one is called an extra copy at all four sizes tested, and the same splice from a
        euploid array returns nothing.
      </Text>
    </Section>
  )
}


function SampleDetail({ result: r, maternal, profile, gates: g, series, name }: {
  result: ParentageResult; maternal?: ParentageResult; profile: SampleProfile; gates: Gate[]
  series?: PlotData; name: string
}) {
  const sex = r.chroms.filter((c) => c.chrom === 'X' || c.chrom === 'Y' || c.chrom === '23')
  const [plotAt, setPlotAt] = useState<number | null>(null)
  const [heldAt, setHeldAt] = useState<number | null>(null)
  const held = withheldRuns(r.refusals)
  const plotSg = plotAt === null ? undefined : r.segments[plotAt]
  return (
    <>
      <Section title={maternal ? 'Evidence, sperm donor' : 'Evidence'}>
        <Scroll>
          <Table withTableBorder withColumnBorders>
            <Table.Thead>
              <Table.Tr>
                <Table.Th style={{ width: '30%' }}>Measurement</Table.Th>
                <Table.Th ta="right" style={{ width: '14%' }}>Observed</Table.Th>
                <Table.Th ta="right" style={{ width: '14%' }}>Reference</Table.Th>
                <Table.Th>Reference is</Table.Th>
              </Table.Tr>
            </Table.Thead>
            <Table.Tbody>
              {/* A row about a parent prints only where one is loaded. */}
              {!r.noParent && (
                <Row label="Paternal alleles absent" obs={pct(r.genomeRate)}
                  ref_={pct(r.explainable)} basis="no-call rate x heterozygous fraction"
                />
              )}
              {!r.noParent && (
                <Row label="Alleles the donor lacks" obs={pct(r.nonParentalRate)}
                  ref_={pct(r.secondParentExpected)} basis="half the donor's heterozygosity"
                />
              )}
              <Row label="Heterozygous BAF band" obs={pct(r.hetBand)} ref_="8%"
                basis="diploid 15-16%, uniparental 1.3-3.4%"
              />
            </Table.Tbody>
          </Table>
        </Scroll>
      </Section>

      {maternal && (
        <Section title="Evidence, oocyte donor">
          <Scroll>
            <Table withTableBorder withColumnBorders>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th style={{ width: '30%' }}>Measurement</Table.Th>
                  <Table.Th ta="right" style={{ width: '14%' }}>Observed</Table.Th>
                  <Table.Th ta="right" style={{ width: '14%' }}>Reference</Table.Th>
                  <Table.Th>Reference is</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <Row label="Maternal alleles absent" obs={pct(maternal.genomeRate)}
                  ref_={pct(maternal.explainable)} basis="no-call rate x heterozygous fraction"
                />
                <Row label="Alleles the donor lacks" obs={pct(maternal.nonParentalRate)}
                  ref_={pct(maternal.secondParentExpected)} basis="half the donor's heterozygosity"
                />
              </Table.Tbody>
            </Table>
          </Scroll>
        </Section>
      )}

      {sex.length > 0 && (
        <Section title={seenHeading(notReportable(r), 'Sex chromosomes')}>
          {r.sexChromosome && (
            <Text size="xs" c="dimmed" mb={6} style={{ maxWidth: 780, lineHeight: 1.5 }}>
              {sexLine(r.sexChromosome, r.sexMaterial)}
            </Text>
          )}
          {/* With no parent the main table's sentence says this reading was not made; said once. */}
          {r.noParent ? null : <ChromTable chroms={sex} ceiling={r.explainable} seen={notReportable(r)} rows={defectsForResult(r)} />}
        </Section>
      )}

      <Section title={seenHeading(notReportable(r), maternal ? 'Chromosomes, sperm donor' : 'Chromosomes')}>
        <ChromTable chroms={r.chroms} ceiling={r.explainable} seen={notReportable(r)} rows={listPieces(cardSays(r, maternal, r.originClass, false).list)} noParent={r.noParent} />
      </Section>

      {r.segments.length > 0 && (
        <Section title={seenHeading(notReportable(r), 'Segments inside a chromosome')}>
          <Text size="xs" c="dimmed" mb={6} style={{ maxWidth: 780, lineHeight: 1.5 }}>
            {PARTLY_LOST_SAYS} These are the
            regions inside a chromosome where a parent&rsquo;s alleles or the DNA itself are
            missing, or where there are extra copies, at a rate the rest of this genome does not
            reach. Each row says which.
          </Text>
          <Scroll>
          <Table striped withTableBorder>
            <Table.Thead>
              <Table.Tr>
                <Table.Th>Chromosome</Table.Th>
                <Table.Th>Change</Table.Th>
                <Table.Th ta="right">Span</Table.Th>
                <Table.Th ta="right">Markers</Table.Th>
                <Table.Th ta="right">Absent</Table.Th>
                <Table.Th ta="right">Against</Table.Th>
                <Table.Th ta="right">Score</Table.Th>
                <Table.Th ta="right">Threshold</Table.Th>
                <Table.Th ta="right">Intensity</Table.Th>
              </Table.Tr>
            </Table.Thead>
            <Table.Tbody>
              {r.segments.map((sg, i) => (
                <Table.Tr key={`${sg.chrom}:${sg.startBp}:${i}`}>
                  <Table.Td>
                    {series ? (
                      <PlotToggle open={plotAt === i} onClick={() => setPlotAt(plotAt === i ? null : i)} />
                    ) : null}
                    chr{sg.chrom}
                    <Text span size="xs" c="dimmed" ff="monospace">
                      {' '}{int(segmentCoords(sg).start)}&ndash;{int(segmentCoords(sg).end)}
                    </Text>
                    <Text
                      span
                      size="xs"
                      ff="monospace"
                      c={segmentCoords(sg).localised ? 'dimmed' : 'var(--om-higher)'}
                    >
                      {' '}{segmentCoords(sg).localised ? segmentCoords(sg).interval : `edges ${segmentCoords(sg).interval}`}
                    </Text>
                  </Table.Td>
                  <Table.Td>{segmentKindText(notReportable(r), sg, noSignalChroms(r.chroms))}</Table.Td>
                  <Table.Td ta="right" ff="monospace">
                    {segmentSpanText(sg)}
                  </Table.Td>
                  <Table.Td ta="right" ff="monospace" c="dimmed">{int(sg.markers)}</Table.Td>
                  {/* A gain's rate is not a share of anything absent, so its row has none under Absent. */}
                  <Table.Td ta="right" ff="monospace">{sg.kind === 'copy-gain' ? '\u2014' : pct(sg.rate, 2)}</Table.Td>
                  <Table.Td ta="right" ff="monospace" c="dimmed">{sg.kind === 'copy-gain' ? '\u2014' : pct(sg.nullRate, 2)}</Table.Td>
                  <Table.Td ta="right" ff="monospace">{sg.arm ? 'n/a' : sg.score.toFixed(0)}</Table.Td>
                  <Table.Td ta="right" ff="monospace" c="dimmed">{thresholdOf(sg)}</Table.Td>
                  <Table.Td ta="right" ff="monospace">{intensityText(sg)}</Table.Td>
                </Table.Tr>
              ))}
            </Table.Tbody>
          </Table>
          </Scroll>
          {plotSg && series ? (
            <CallFigure
              mark={seenMark(notReportable(r), segmentMark(plotSg, loadedRole(r), segmentLines(plotSg, noSignalChroms(r.chroms), notReportable(r)), undefined, undefined,
                noSignalChroms(r.chroms).has(plotSg.chrom) && plotSg.kind !== 'copy-gain'))}
              data={series} marks={marksOf(r, series)} name={name}
            />
          ) : null}
          <Text size="xs" c="dimmed" mt={4} style={{ maxWidth: 780, lineHeight: 1.5 }}>
            Two scans make these rows and they score on different scales, so each score is read
            against its own scan&rsquo;s threshold. The window scan reports a log-likelihood ratio
            against {SEGMENT_LRT}; the scans of one parent&rsquo;s alleles report one divided by the
            array&rsquo;s own clustering, against {OTHER_LRT}. A score just over its threshold is a
            weak finding rather than a strong one.
          </Text>
          <Text size="xs" c="dimmed" mt={4} style={{ maxWidth: 780, lineHeight: 1.5 }}>
            Intensity is the mean log R across the row less the rest of its chromosome, in log2,
            shown for rows from the allele scans. A fall supports a loss; the row stands on its
            alleles either way. A dash means it was not measured.
          </Text>
          <Text size="xs" c="dimmed" mt={4} style={{ maxWidth: 780, lineHeight: 1.5 }}>
            The span is the resolution, not the event: the smallest region the window scan can
            call is {int(MIN_SEGMENT_MARKERS)} informative markers, which on this array covers
            anywhere from a few hundred kilobases to tens of megabases depending on marker density.
            A real event smaller than that is reported at the size of the window that found it.
          </Text>
        </Section>
      )}

      {held.length > 0 && series && (
        <Section title={seenHeading(notReportable(r), 'Runs found and withheld')}>
          {held.map((sg, i) => (
            <div key={`${sg.chrom}:${sg.startBp}`} style={{ fontSize: 12, marginBottom: 3 }}>
              <PlotToggle open={heldAt === i} onClick={() => setHeldAt(heldAt === i ? null : i)} />
              <span style={{ fontFamily: 'var(--om-mono)' }}>
                chr{sg.chrom} {int(segmentCoords(sg).start)}&ndash;{int(segmentCoords(sg).end)}
              </span>
              <Text span size="xs" c="dimmed">
                {' '}{(segmentCoords(sg).spanBp / 1e6).toFixed(2)} Mb, {int(sg.markers)} markers, withheld
              </Text>
              {heldAt === i ? (
                <CallFigure mark={seenMark(notReportable(r), withheldMark(sg, loadedRole(r)))} data={series} marks={marksOf(r, series)} name={name} />
              ) : null}
            </div>
          ))}
        </Section>
      )}

      {maternal && (
        <Section title="Chromosomes, oocyte donor">
          <ChromTable chroms={maternal.chroms} ceiling={maternal.explainable} seen={notReportable(r)} rows={listPieces(cardSays(r, maternal, r.originClass, false).list)} />
        </Section>
      )}

      <Section title="Sample quality"><Quality profile={profile} gates={g} material={r.sexMaterial}
        sexChromosome={r.sexChromosome} /></Section>

      {/* The verdict for a site the run was asked about. Printed on every surface: one only the
          command line could show is one most readers never see. */}
      {r.siteVerdict && (
        <Section title="Site asked about">
          <Text size="xs">{r.siteVerdict}</Text>
        </Section>
      )}
      {[...new Set([...r.limits, ...maternal?.limits ?? []])].length > 0 && (
        <Section title="Limits">
          {[...new Set([...r.limits, ...maternal?.limits ?? []])].map((l) => (
            <Alert key={l} color="orange" p="xs" mb={4}><Text size="xs">{l}</Text></Alert>
          ))}
        </Section>
      )}
      {/* The run's own notes state what it found; on a sample not reportable that is not a result. */}
      {!notReportable(r) && [...new Set([...r.notes, ...maternal?.notes ?? []])].length > 0 && (
        <Section title="Findings">
          {[...new Set([...r.notes, ...maternal?.notes ?? []])].map((n) => (
            <Text key={n} size="xs" mb={3}>{n}</Text>
          ))}
        </Section>
      )}
    </>
  )
}

function ChromTable({ chroms, ceiling, seen = false, rows = [], noParent = false }: {
  chroms: ChromResult[]; ceiling: number; seen?: boolean
  /** No parental array loaded: the table's reading was not made, and one sentence says so. */
  noParent?: boolean
  /** The sample's change list, which states the final call where a whole call was withdrawn. */
  rows?: TablePiece[]
}) {
  if (noParent) return <Text size="xs" c="dimmed">{NO_PARENT_TABLE_SAYS}</Text>
  const { shown, line } = foldUnmeasured(chroms, seen, rows)
  const bare = line ? <Text size="xs" c="dimmed">{line}</Text> : null
  if (!shown.length) return bare
  return (
    <>
    <Scroll>
      <Table withTableBorder withColumnBorders>
        <Table.Thead>
          <Table.Tr>
            <Table.Th>Chr</Table.Th>
            <Table.Th ta="right">Absent</Table.Th>
            <Table.Th ta="right">Missing / informative</Table.Th>
            <Table.Th ta="right">x ceiling</Table.Th>
            <Table.Th>Verdict</Table.Th>
          </Table.Tr>
        </Table.Thead>
        <Table.Tbody>
          {shown.map((c) => (
            <Table.Tr key={c.chrom}>
              <Table.Td>chr{c.chrom}</Table.Td>
              <Table.Td ta="right" ff="monospace">{pct(c.rate, 2)}</Table.Td>
              <Table.Td ta="right" ff="monospace" c="dimmed">
                {int(c.absent)} / {int(c.informative)}
              </Table.Td>
              <Table.Td ta="right" ff="monospace" c="dimmed">
                {/* A ratio against the ceiling is a finding, and a chromosome whose calls are not
                    measuring it has none. Printing 18.4x beside "not measured" invites the
                    reader to take the number anyway. */}
                {c.verdict === 'not_measured' ? '\u2014' : (c.rate / ceiling).toFixed(1)}
              </Table.Td>
              <Table.Td>
                {c.verdict === 'present'
                  ? <Text span size="xs" c="dimmed">present</Text>
                  : (
                    <Badge size="xs" variant="light"
                      color={c.verdict === 'expected_absent' || c.verdict === 'not_measured' || seen
                        ? 'gray' : 'orange'}
                    >
                      {chromCells(seen, c, rows).verdict}
                    </Badge>
                  )}
                {chromCells(seen, c, rows).note && <Text span size="xs" c="dimmed"> &middot; {chromCells(seen, c, rows).note}</Text>}
              </Table.Td>
            </Table.Tr>
          ))}
        </Table.Tbody>
      </Table>
    </Scroll>
    {bare}
    </>
  )
}

function Row({ label, obs, ref_, basis }: {
  label: string; obs: string; ref_: string; basis: string
}) {
  return (
    <Table.Tr>
      <Table.Td>{label}</Table.Td>
      <Table.Td ta="right" ff="monospace" fw={600}>{obs}</Table.Td>
      <Table.Td ta="right" ff="monospace" c="dimmed">{ref_}</Table.Td>
      <Table.Td><Text size="xs" c="dimmed">{basis}</Text></Table.Td>
    </Table.Tr>
  )
}

/* --- per-locus deletion test ---------------------------------------------------------------- */

const VERDICT_COLOUR: Record<string, string> = {
  significant_run: 'orange',
  no_significant_run: 'gray',
  below_resolution: 'gray',
  undefined_father_heterozygous: 'gray',
}


/**
 * The per-locus test, asked of a position rather than of the genome.
 *
 * The genome-wide call says whether a paternal contribution arrived. This asks whether it is
 * specifically absent AROUND ONE SITE, from the length of the run of consecutive markers where
 * the father's obligate allele is undetected.
 *
 * It requires the oocyte donor and refuses without her, for the reason `origin.py` refuses:
 * paternal PRESENCE cannot be established at any single marker without someone who could not
 * have supplied the allele, so the informative set would hold absences only, nothing could break
 * a run, and the statistic would have no null to be significant against.
 *
 * The sample is re-read rather than retained. Its genotypes were streamed and discarded to keep
 * memory flat, and reading one chromosome again costs less than holding every marker of every
 * sample against the chance that someone asks this question.
 */
function LocusTest({ entries, donor, oocyte, log, onResult }: {
  entries: Entry[]
  donor: DonorIndex | null
  oocyte: DonorIndex | null
  log: (tag: Tag, text: string) => void
  onResult: (r: LocusRun | null) => void
}) {
  const [text, setText] = useState('')
  const [size, setSize] = useState('')
  const [rows, setRows] = useState<{ name: string; results: RunResult[] }[] | null>(null)
  const [busy, setBusy] = useState(false)
  const [err, setErr] = useState('')

  const samples = entries.filter((e) => e.result && e.state === 'done')
  const locus = parseLocus(text)

  const run = async () => {
    if (!locus || !donor || !oocyte) return
    setBusy(true)
    setErr('')
    setRows(null)
    // Dropped before the run, not only on failure: a report built mid-test must not carry the
    // previous locus beside the new one's heading.
    onResult(null)
    const eventSizeOfInterestBp = size.trim() ? Number(size.replace(/[,_ ]/g, '')) : undefined
    log('CALL', `per-locus test at chr${locus.chrom}:${int(locus.pos)}, `
      + `${samples.length} sample(s)`)
    try {
      const out: { name: string; results: RunResult[] }[] = []
      for (const e of samples) {
        const markers: Marker[] = []
        const embryo = new Map<string, AB>()
        // The absence indicator on every OTHER chromosome, in marker order, which is the null the
        // run-length p-value is read against. Measured away from the locus on purpose: a real
        // event is contiguous by definition and would inflate the null it is judged against.
        const elsewhere = new Map<string, { pos: number; absent: boolean }[]>()
        await profileFile(e.file, (r) => {
          const c = r.chrom.replace(/^chr/i, '').toUpperCase()
          if (c !== locus.chrom) {
            if (!isAutosome(c)) return
            const fa = donor.gt.get(r.probesetId)
            if (fa !== 'AA' && fa !== 'BB') return
            if (r.genotype === 'NC') return
            const arr = elsewhere.get(c) ?? []
            arr.push({ pos: r.pos, absent: r.genotype !== 'AB' && r.genotype !== fa })
            elsewhere.set(c, arr)
            return
          }
          markers.push({ rsid: r.probesetId, chrom: r.chrom, pos: r.pos })
          embryo.set(r.probesetId, r.genotype)
        }, () => {}, () => {})
        const clustering = measureClustering([...elsewhere.values()].map((xs) =>
          xs.sort((a, b) => a.pos - b.pos).map((x) => x.absent)))
        log('CALL', `${e.file.name}: artefact runs ${clustering.ratio.toFixed(1)}x independence `
          + `over ${int(clustering.n)} markers off chr${locus.chrom}`
          + `${clustering.independent ? '' : ', so no run-length p-value is reported'}`)
        // q is the rate at which a marker shows paternal absence while the paternal genome IS
        // present, and this sample's own genome-wide absence rate measures exactly that. The
        // Kothiyal floor is a LOWER bound on it, so leaving q at the floor on an amplified sample
        // shrinks r_min and makes significance easier to reach: it over-calls. Usable only where
        // the paternal genome is present genome-wide, since where it is absent that rate is not a
        // spurious rate at all; qHat falls back to the floor for those.
        const qEmpirical = e.result?.verdict === 'parent_genome_present'
          ? e.result.genomeRate : null
        out.push({
          name: e.file.name,
          results: analyseRuns(markers, donor.gt, oocyte.gt, embryo, locus.chrom, locus.pos, {
            qEmpirical,
            clustering,
            ...(eventSizeOfInterestBp !== undefined && Number.isFinite(eventSizeOfInterestBp)
              ? { eventSizeOfInterestBp } : {}),
          }),
        })
        log('DONE', `${e.file.name}: ${out[out.length - 1].results
          .map((r) => `${r.window} ${r.verdict.replace(/_/g, ' ')}`).join(', ')}`)
      }
      setRows(out)
      onResult({
        chrom: locus.chrom,
        pos: locus.pos,
        eventSizeBp: eventSizeOfInterestBp !== undefined
          && Number.isFinite(eventSizeOfInterestBp) ? eventSizeOfInterestBp : undefined,
        bySample: out,
      })
    } catch (x) {
      const m = x instanceof Error ? x.message : String(x)
      setErr(m)
      log('WARN', `per-locus test: ${m}`)
    } finally {
      setBusy(false)
    }
  }

  return (
    <Paper p="sm" mb={10}>
      <Text fw={600} size="xs" tt="uppercase" c="dimmed" mb={4} style={{ letterSpacing: '0.04em' }}>
        Per-locus deletion test
      </Text>
      {/*
        * BOTH parents, and the gate has to say so. This test needs a marker where one parent
        * could not have supplied the allele, so it needs two people, and the run below returns
        * immediately without both. The form used to be gated on the oocyte alone, which was
        * correct until oocyte-only runs became possible: after that a run with only an oocyte
        * rendered the form, enabled the button, and did nothing when it was pressed. A control
        * that is live in a state where it cannot act is worse than one that is absent.
        */}
      {!oocyte || !donor ? (
        <Alert color="orange" p="xs">
          <Text size="xs">
            This test needs <b>both</b> parents and is not run without them
            {!donor && !oocyte ? ', and neither is loaded'
              : !donor ? ', and the sperm donor is missing' : ', and the oocyte donor is missing'}.
            Presence cannot be established at any single marker without someone who could not have
            supplied the allele: the informative set would hold absences only, nothing could break
            a run, and the run-length statistic would have no null to be significant against. Label
            one file {!donor ? 'sperm' : 'oocyte'} and run again. Parent of origin, sperm type and
            segmental loss above need one parent only and are unaffected.
          </Text>
        </Alert>
      ) : (
        <>
          <Group gap={6} align="flex-end" wrap="wrap" mb={6}>
            <input
              value={text}
              onChange={(ev) => setText(ev.target.value)}
              onKeyDown={(ev) => { if (ev.key === 'Enter' && locus && !busy) void run() }}
              placeholder="chr7:117559590"
              aria-label="Variant position"
              className="om-mono"
              style={{
                flex: '1 1 190px', minWidth: 0, fontSize: 13, padding: '5px 8px',
                border: '1px solid var(--om-border-strong)', borderRadius: 2,
              }}
            />
            <input
              value={size}
              onChange={(ev) => setSize(ev.target.value)}
              placeholder="event bp (optional)"
              aria-label="Event size of interest, in base pairs"
              className="om-mono"
              style={{
                flex: '0 1 150px', minWidth: 0, fontSize: 13, padding: '5px 8px',
                border: '1px solid var(--om-border-strong)', borderRadius: 2,
              }}
            />
            <Button size="xs" disabled={!locus || busy} onClick={() => { void run() }}>
              {busy ? 'Reading\u2026' : 'Test'}
            </Button>
          </Group>
          <Text size="xs" c="dimmed" mb={6}>
            The position of the variant, in this array&apos;s assembly. An event size turns an
            absent run into an explicit &quot;below resolution&quot; rather than letting it read
            as no event.
          </Text>
          {text && !locus && <Text size="xs" c="orange">Not a position: try chr7:117559590.</Text>}
          {err && <Text size="xs" c="red">{err}</Text>}
          {rows?.map((r) => (
            <div key={r.name} style={{ marginTop: 10 }}>
              <Text size="xs" fw={600} mb={3}>{r.name}</Text>
              <Scroll>
                <Table withTableBorder withColumnBorders>
                  <Table.Thead>
                    <Table.Tr>
                      <Table.Th>Window</Table.Th>
                      <Table.Th ta="right">L3 markers</Table.Th>
                      <Table.Th ta="right">Longest run</Table.Th>
                      <Table.Th ta="right">r_min</Table.Th>
                      <Table.Th ta="right">p</Table.Th>
                      <Table.Th>Verdict</Table.Th>
                    </Table.Tr>
                  </Table.Thead>
                  <Table.Tbody>
                    {r.results.map((w) => (
                      <Table.Tr key={w.window}>
                        <Table.Td>{w.window.replace(/_/g, ' ')}</Table.Td>
                        <Table.Td ta="right" ff="monospace">{int(w.nL3)}</Table.Td>
                        <Table.Td ta="right" ff="monospace">{int(w.longestRun)}</Table.Td>
                        <Table.Td ta="right" ff="monospace">{w.rMin ?? '-'}</Table.Td>
                        <Table.Td ta="right" ff="monospace">
                          {w.nL3 ? w.runP.toExponential(1) : '-'}
                        </Table.Td>
                        <Table.Td>
                          <Badge
                            size="xs" variant="light"
                            color={VERDICT_COLOUR[w.verdict] ?? 'gray'}
                          >
                            {w.verdict.replace(/_/g, ' ')}
                          </Badge>
                        </Table.Td>
                      </Table.Tr>
                    ))}
                  </Table.Tbody>
                </Table>
              </Scroll>
              {r.results.map((w) => (
                <Text key={w.window} size="xs" c="dimmed" mt={3}>
                  <b>{w.window.replace(/_/g, ' ')}:</b> {w.note}
                </Text>
              ))}
            </div>
          ))}
        </>
      )}
    </Paper>
  )
}

/* --- log and run information ------------------------------------------------------------------ */


/** What a citation needs and nothing else. The reasoning behind the numbers is in the PDF. */
/** What this sample withheld, and why: every refusal and every row not reported, closed by default. */
function Withheld({ r, list }: { r: ParentageResult; list: ChangeList }) {
  const rows = withheldRows(r, list)
  return (
    <details style={{ fontSize: 12, marginTop: 8 }}>
      <summary style={{ cursor: 'pointer', color: 'var(--om-text-dim)' }}>{withheldHeading(withheldCount(rows))}</summary>
      {rows.map((w, i) => (
        <div key={i} style={{ padding: '2px 0 2px 12px' }}>
          <b>{w.what}</b>: {w.why}{w.measured ? ` (${w.measured})` : ''}
        </div>
      ))}
    </details>
  )
}

/** The methods paragraph for the run, as the report prints it, with a button to copy it. */
function MethodsText({ text, refs }: { text: string; refs: string[] }) {
  const [copied, setCopied] = useState(false)
  const all = [text, ...refs].join('\n\n')
  return (
    <div style={{ marginTop: 8, fontSize: 12 }}>
      <Group gap={8} align="center">
        <Text fw={600} size="xs" tt="uppercase" c="dimmed" style={{ letterSpacing: '0.04em' }}>Methods</Text>
        <button type="button" className="om-primer-toggle"
          onClick={() => { void navigator.clipboard?.writeText(all).then(() => setCopied(true)) }}>
          {copied ? 'Copied' : 'Copy'}
        </button>
      </Group>
      <p style={{ margin: '4px 0' }}>{text}</p>
      {refs.map((x) => <p key={x} style={{ margin: '2px 0', color: 'var(--om-text-dim)' }}>{x}</p>)}
    </div>
  )
}

function RunInformation({ entries, startedAt, health, examples, father, comparison }: {
  entries: Entry[]
  startedAt: string | null
  health?: Health | null
  examples: boolean
  father?: string
  comparison?: ComparisonResult | null
}) {
  const done = entries.filter((e) => e.state === 'done')
  if (!done.length) return null
  const tool = health ? `OriginMarker ${health.version} (${health.release_codename})` : 'OriginMarker'
  const methods = reportMethods({
    tool, comparison: comparison ?? undefined,
    files: done.map((e) => ({ name: e.file.name, size: e.file.size, sha256: '', role: e.role, markers: 0,
      profile: e.profile, result: e.result, maternal: e.maternal, paired: e.paired, inferred: e.inferred })),
  })
  const samples = done.filter((e) => e.result)
  const builds = [...new Set(done.map((e) => e.profile?.build.build ?? 'undetermined'))]

  return (
    <Paper p="sm" mb={10}>
      <Text fw={600} size="xs" tt="uppercase" c="dimmed" mb={4} style={{ letterSpacing: '0.04em' }}>
        Run information
      </Text>
      <Facts items={[
        ['Started', startedAt ? utc(startedAt) : '-'],
        ['Tool', health
          ? `OriginMarker ${health.version} (${health.release_codename})` : 'OriginMarker'],
        // With no father loaded there is no donor to name.
        ...(father ? [['Donor', father] as [string, ReactNode]] : []),
        ['Samples', String(samples.length)],
        ['Assembly', builds.join(', ')],
        ...(examples
          ? [['Example data', `${EXAMPLE_CITATION} ${EXAMPLE_DENSITY}`] as [string, ReactNode]]
          : []),
      ]}
      />
      <MethodsText text={methods.text} refs={methods.cites.map((c) => c.ref)} />
    </Paper>
  )
}
