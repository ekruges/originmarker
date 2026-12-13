// THE TWO SURFACES MUST GIVE ONE ANSWER. Run: node cli/crossSurface.check.ts
//
// The browser and the command line each answer "which parent's copy is this". They are different
// programs reading the same file, and twice they answered differently about the same losses on the
// same array: once because the command line assembled its tally without the B-allele frequency,
// which moved the sample across the diploid heterozygosity boundary, and once because a refusal
// verdict was renamed and only one surface's gate still matched it.
//
// Neither was reachable by any check. Every other check in this repo tests a unit; the disagreement
// lived in how each surface ASSEMBLED those units, which is exactly the seam a unit test cannot
// see. So this one runs a whole array through both surfaces and compares the answers.
//
// It runs on a synthetic array built here, so it runs in CI with no data to supply. Set OM_ARRAYS
// to a directory holding `parent.probes` and `sample.probes` and it additionally pins the answer on
// real material; when that is unset it says so rather than passing quietly.
import assert from 'node:assert/strict'
import { execFileSync } from 'node:child_process'
import { mkdtempSync, writeFileSync, readdirSync, readFileSync, rmSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { join } from 'node:path'
import { gunzipSync } from 'node:zlib'

// Every fixture folder this check makes is removed when it exits, failed or not. /tmp on the dev box
// is memory, and each run makes four folders holding two full arrays each.
const made: string[] = []
process.on('exit', () => { for (const d of made) rmSync(d, { recursive: true, force: true }) })
const tmpDir = (prefix: string) => { const d = mkdtempSync(join(tmpdir(), prefix)); made.push(d); return d }

const W = new URL('../web/src/', import.meta.url).pathname
const ingest = await import(`${W}ingest.ts`)
const score = await import(`${W}scoreSample.ts`)
const defects = await import(`${W}defects.ts`)
const panelKeys = await import(`${W}answerKeys.ts`)
const platform = await import(`${W}platform.ts`) as typeof import('../web/src/platform.ts')

// ---------------------------------------------------------------- a synthetic array
//
// Deliberately simple and deliberately DECIDABLE. The sample carries one parental genome and is
// missing two whole chromosomes, which is the shape that exercises the path the two surfaces
// disagreed on: no dosage channel can reach a whole-chromosome loss on this material, so the
// answer has to come from the genome-level zygosity call, inherited by every event.

const CHROMS = Array.from({ length: 22 }, (_, i) => String(i + 1))
/**
 * Markers per chromosome.
 *
 * A chromosome needs 200 informative markers to be reported at all, and on a lost one only the
 * surviving quarter of calls are informative, so the per-chromosome count has to clear that floor
 * AFTER the collapse rather than before it. 2,400 did that, and it is no longer the binding floor.
 *
 * THE BINDING FLOOR IS NOW HOW MUCH FILE THIS IS. `platform.notEnoughFile` refuses a file holding
 * under half the markers the chip carries on EVERY one of its chromosomes, because such a file is
 * read against no chromosome at all and before that gate existed it was scored in silence. At 2,400
 * each, every chromosome of this fixture sat under that bar and both surfaces refused the whole
 * thing. Half of the chip's SMALLEST autosome is the cheapest count that clears it, and it is read
 * off the chip here rather than written as a number, so the fixture cannot drift away from the gate.
 */
const PER_CHROM = Math.ceil(platform.IN_FILE_SHARE
  * Math.min(...CHROMS.map((c) => platform.CHIP.CHROM_MARKERS![c])))
const LOST = new Set(['13', '19'])
// Marker ids the shipped founder panel holds, so the command line reads these files as the proven
// chip (web/src/platform.ts). Both surfaces score them without the panel.
const PANEL_IDS = [...(panelKeys.parsePanel(gunzipSync(readFileSync(
  new URL(`../web/public/${panelKeys.FOUNDER_PANEL_PATH}`, import.meta.url))).toString('utf8')).freqB!.keys())]
const idOf = (chrom: string, i: number) => PANEL_IDS[(Number(chrom) - 1) * PER_CHROM + i]

// THE FIXTURE IS BUILT TO THE NUMBERS A REAL RUN PRODUCED, and that is the point of these three.
//
// Zygosity is read from the fraction of B-allele frequencies in the heterozygous band, and falls
// back to genotype heterozygosity against half the parent's own rate only where no frequencies
// exist. Those two measures do not have to agree, and on the array this fixture is modelled on
// they landed on OPPOSITE SIDES of the 0.08 boundary: 0.058 by band, 0.090 by genotype, against a
// parent measuring 0.170 and therefore a fallback threshold of 0.085.
//
// A fixture built on round numbers agrees with itself either way and cannot tell the two measures
// apart. This one straddles the boundary exactly as the real array does, so discarding the
// frequencies flips the genome-level call, which is what it did in production.
const PARENT_HET = 0.170
const SAMPLE_HET = 0.090
/** Share of heterozygous CALLS whose intensity is not balanced: 0.090 by genotype, 0.058 by band. */
const BAND_EXTREME = 0.355

/**
 * How often the OTHER parent transmits the same allele as the loaded one, in the biparental
 * fixture below.
 *
 * NOT A FREE PARAMETER. Drawing the two transmitted alleles as independent coin flips put that
 * fixture at 47.3% heterozygous, which no genome reaches: the stage inference rejected the array
 * as failed, and the block below was then asserting that an array the tool has rejected still
 * names a parent. Two people share the common allele at most markers of a panel like this one, so
 * modelling that is what makes the fixture the material its own heading claims. At this share it
 * reads 13.4% heterozygous, which the inference calls amplified single-cell material.
 */
const OTHER_PARENT_SHARES = 0.86

/** A deterministic stream, so a failure is the code changing and never the draw changing. */
function rng(seed: number): () => number {
  let x = seed >>> 0
  return () => {
    x ^= x << 13; x >>>= 0
    x ^= x >> 17
    x ^= x << 5; x >>>= 0
    return x / 0x100000000
  }
}

const HEAD = 'probeset_id\tchr\tposition\tlog2R\tbaf\tcopy_number\tgenotype\tBestProbeset'

/**
 * One parent and one gynogenetic sample.
 *
 * The parent is an ordinary diploid. The sample carries none of it: at every marker where the
 * parent is homozygous, the sample reads the allele the parent does not have, which is what a
 * genome with no paternal contribution looks like to this tool. Two chromosomes are absent
 * outright, with their calls dropped and their intensity down, which is how a whole-chromosome
 * loss presents.
 */
function synthesise(): { parent: string; sample: string } {
  const r = rng(20260820)
  const parent = [HEAD]
  const sample = [HEAD]
  for (const chrom of CHROMS) {
    for (let i = 0; i < PER_CHROM; i += 1) {
      const id = idOf(chrom, i)
      const pos = 100_000 + i * 90_000
      // 17% heterozygous, which is what the loaded parent of the real run measures.
      const pg = r() < PARENT_HET ? 1 : (r() < 0.5 ? 0 : 2)
      parent.push([id, chrom, pos, (r() * 0.1 - 0.05).toFixed(4),
        pg === 1 ? (0.5 + (r() - 0.5) * 0.06).toFixed(4) : (pg === 0 ? 0.02 : 0.98).toFixed(4),
        '2.0', String(pg), '1'].join('\t'))

      const lost = LOST.has(chrom)
      // Homozygous end to end, and at the OPPOSITE allele wherever the parent is homozygous.
      // Some markers read heterozygous anyway: that is amplification error and every real array
      // carries it. The rate is set where a real one sat, for the reason under BAND_EXTREME.
      const noise = r() < SAMPLE_HET
      const sg = noise ? 1 : pg === 0 ? 2 : pg === 2 ? 0 : (r() < 0.5 ? 0 : 2)
      // A heterozygous CALL whose intensity is nowhere near balanced. This is the difference
      // between the two measures of zygosity, and it is the whole reason the fixture is built to
      // these numbers rather than round ones.
      const bandExtreme = noise && r() < BAND_EXTREME
      const called = lost ? r() < 0.25 : true
      sample.push([id, chrom, pos,
        (lost ? -0.85 : 0) + (r() * 0.1 - 0.05),
        sg === 1 && !bandExtreme ? 0.5 + (r() - 0.5) * 0.06
          : sg === 1 ? (r() < 0.5 ? 0.03 + r() * 0.02 : 0.95 + r() * 0.02)
            : sg === 0 ? 0.02 + r() * 0.02 : 0.96 + r() * 0.02,
        lost ? '1.0' : '2.0',
        called ? String(sg) : '-1', '1'].join('\t'))
    }
  }
  return { parent: parent.join('\n'), sample: sample.join('\n') }
}

/**
 * One parent and one BIPARENTAL sample missing the loaded parent's copy of two chromosomes.
 *
 * The other fixture is uniparental, where the parent is not in question and every event inherits
 * one genome-level answer. This is the case a lab actually brings: a cell with both parents in it,
 * where naming the parent takes Mendelian evidence. At a marker where the loaded parent is
 * homozygous AA, losing that parent's copy leaves the sample reading BB, an allele the parent does
 * not have. Dropout removes alleles and never invents one, so BB there means the parent's copy is
 * gone. That is what `callOneParentOrigin` reads, and it is the only fixture here that exercises
 * the verdict-to-parent mapping: the uniparental path names its parent without consulting it.
 */
function synthesiseBiparental(): { parent: string; mother: string; sample: string } {
  const r = rng(20260821)
  const parent = [HEAD]
  const mother = [HEAD]
  const sample = [HEAD]
  for (const chrom of CHROMS) {
    for (let i = 0; i < PER_CHROM; i += 1) {
      const id = idOf(chrom, i)
      const pos = 100_000 + i * 90_000
      const pg = r() < PARENT_HET ? 1 : (r() < 0.5 ? 0 : 2)
      parent.push([id, chrom, pos, (r() * 0.1 - 0.05).toFixed(4),
        pg === 1 ? (0.5 + (r() - 0.5) * 0.06).toFixed(4) : (pg === 0 ? 0.02 : 0.98).toFixed(4),
        '2.0', String(pg), '1'].join('\t'))

      const lost = LOST.has(chrom)
      // What the loaded parent transmitted, and what the other parent transmitted alongside it.
      const fromLoaded = pg === 1 ? (r() < 0.5 ? 0 : 1) : (pg === 0 ? 0 : 1)
      const fromOther = r() < OTHER_PARENT_SHARES ? fromLoaded : 1 - fromLoaded
      // THE OTHER PARENT AS AN ARRAY, consistent with what she transmitted rather than drawn
      // beside it: heterozygous at the same rate, and otherwise homozygous for the allele the
      // sample received from her, so no marker asks her to transmit an allele she does not carry.
      const mg = r() < PARENT_HET ? 1 : 2 * fromOther
      mother.push([id, chrom, pos, (r() * 0.1 - 0.05).toFixed(4),
        mg === 1 ? (0.5 + (r() - 0.5) * 0.06).toFixed(4) : (mg === 0 ? 0.02 : 0.98).toFixed(4),
        '2.0', String(mg), '1'].join('\t'))
      // On a lost chromosome the loaded parent's allele is not there at all, so the sample is
      // homozygous for whatever the other parent gave: at a parent-AA marker that reads BB.
      const alleles = lost ? [fromOther, fromOther] : [fromLoaded, fromOther]
      const sg = alleles[0] + alleles[1]
      const called = lost ? r() < 0.55 : r() < 0.98
      sample.push([id, chrom, pos,
        (lost ? -0.60 : 0) + (r() * 0.1 - 0.05),
        sg === 1 ? 0.5 + (r() - 0.5) * 0.08 : sg === 0 ? 0.02 + r() * 0.02 : 0.96 + r() * 0.02,
        lost ? '1.0' : '2.0',
        called ? String(sg) : '-1', '1'].join('\t'))
    }
  }
  return {
    parent: parent.join('\n'), mother: mother.join('\n'), sample: sample.join('\n'),
  }
}

// ---------------------------------------------------------------- surface A: the browser's path
//
// This is what SyngamyPage does per sample, with the File reader replaced by a string split. Every
// decision below it is scoreSample's, which is the point: there is nothing here to keep in step.

function rowsOf(text: string) {
  const lines = text.split('\n')
  let h = -1
  for (let i = 0; i < 60; i += 1) if (lines[i] && !lines[i].startsWith('#')) { h = i; break }
  const map = ingest.headerMap(lines[h])
  assert.ok(map, 'the synthetic header must parse through the shipped ingest')
  const out = []
  for (let i = h + 1; i < lines.length; i += 1) {
    const r = ingest.parseRow(lines[i], map)
    if (r) out.push(r)
  }
  return out
}

async function browserAnswer(
  parentText: string, sampleText: string, role = 'paternal', motherText?: string,
) {
  const pacc = score.emptyParent()
  let byChrom = new Map(); let bafSums = ingest.emptyBafSums(); let first = ''
  for (const r of rowsOf(parentText)) {
    if (!first) first = r.probesetId
    ingest.accumulate(r, byChrom)
    ingest.accumulateBaf(r, bafSums)
    score.collectParentRow(r, pacc)
  }
  const pProfile = ingest.finishProfile('parent', byChrom, bafSums, first)
  const pat = score.finishParent(pacc, pProfile.build.build)

  let mat = null
  if (motherText) {
    const macc = score.emptyParent()
    let mChrom = new Map(); let mBaf = ingest.emptyBafSums(); let mFirst = ''
    for (const r of rowsOf(motherText)) {
      if (!mFirst) mFirst = r.probesetId
      ingest.accumulate(r, mChrom)
      ingest.accumulateBaf(r, mBaf)
      score.collectParentRow(r, macc)
    }
    mat = score.finishParent(macc, ingest.finishProfile('mother', mChrom, mBaf, mFirst).build.build)
  }

  const acc = score.emptyCollected(pat, mat)
  byChrom = new Map(); bafSums = ingest.emptyBafSums(); first = ''
  for (const r of rowsOf(sampleText)) {
    if (!first) first = r.probesetId
    ingest.accumulate(r, byChrom)
    ingest.accumulateBaf(r, bafSums)
    score.collectRow(r, pat, mat, acc)
  }
  const profile = ingest.finishProfile('sample', byChrom, bafSums, first)
  const result = await score.scoreSample({
    acc, profile, pat, mat, soloRole: role, sibs: [], sampleName: 'sample',
    log: () => {},
  })
  return result
}

/** The rows a reader compares, from either surface, in one shape. */
const comparable = (result: {
  originClass?: string; zygosity?: string
  dosageCalls?: unknown[]; oneParent?: unknown[]
}, role: 'paternal' | 'maternal') => {
  const rows = new Map<string, { verdict: string; origin: string | null; band?: string }>()
  for (const c of (result.dosageCalls ?? [])) {
    const d = c as { where: string; verdict: string; band?: string; parent?: string }
    rows.set(d.where, {
      verdict: d.verdict,
      origin: d.parent ?? defects.parentNamed(d.verdict, role),
      band: d.band,
    })
  }
  for (const c of (result.oneParent ?? [])) {
    const g = c as {
      where: string; verdict: string; band?: string
      twoParents?: boolean; parent?: 'paternal' | 'maternal' | null
    }
    // The same resolution the command line performs. With both arrays loaded the parent is on the
    // row, because it comes from which side reported its own copy absent.
    const named = g.twoParents ? (g.parent ?? null) : defects.parentNamed(g.verdict, role)
    if (!named && rows.has(g.where)) continue
    rows.set(g.where, { verdict: g.verdict, origin: named, band: g.band })
  }
  return {
    originClass: result.originClass,
    zygosity: result.zygosity,
    rows: [...rows.entries()].sort(([a], [b]) => a.localeCompare(b)),
  }
}

// ---------------------------------------------------------------- surface B: the command line

function cliAnswer(dir: string, role = 'paternal', otherFile?: string) {
  const outText = execFileSync(process.execPath, [
    '--experimental-strip-types',
    new URL('./om.ts', import.meta.url).pathname,
    'origin', join(dir, 'parent.probes'), join(dir, 'sample.probes'),
    '--role', role, '--json', '--no-panel',
    ...(otherFile ? ['--other', join(dir, otherFile)] : []),
  ], { encoding: 'utf8', maxBuffer: 64 * 1024 * 1024 })
  return JSON.parse(outText) as {
    originClass?: string; zygosity?: string
    events: { locus: string; verdict: string; origin: string | null; band?: string }[]
  }
}

const cliComparable = (a: ReturnType<typeof cliAnswer>) => ({
  originClass: a.originClass,
  zygosity: a.zygosity,
  rows: a.events.map((e) => [e.locus, { verdict: e.verdict, origin: e.origin, band: e.band }])
    .sort((x, y) => String(x[0]).localeCompare(String(y[0]))),
})

// ---------------------------------------------------------------- 1. the synthetic array
{
  const { parent, sample } = synthesise()
  const dir = tmpDir('om-cross-')
  writeFileSync(join(dir, 'parent.probes'), parent)
  writeFileSync(join(dir, 'sample.probes'), sample)

  const web = comparable(await browserAnswer(parent, sample) as never, 'paternal')
  const cli = cliComparable(cliAnswer(dir))

  // FIRST, IS THE ANSWER RIGHT. Agreement alone is not correctness: both surfaces now share every
  // decision, so a defect in the shared code moves them together and this comparison would still
  // pass. What is asserted here is the truth of the fixture, which is known because it was built:
  // one parental genome, and exactly the two chromosomes that were removed.
  assert.equal(web.originClass, 'gynogenetic',
    `the sample carries one parental genome and none of the loaded parent's, so it must read `
    + `gynogenetic. Got ${web.originClass}.`)
  assert.equal(web.zygosity, 'uniparental_homozygous',
    `a genome with one parental contribution is homozygous end to end. Got ${web.zygosity}.`)
  assert.deepEqual(web.rows.map(([where]) => where).sort(), ['chr13', 'chr19'],
    `exactly the two removed chromosomes must be reported, no more and no fewer. Got `
    + `${JSON.stringify(web.rows.map(([w]) => w))}. Extra rows are noise being read as biology; `
    + 'missing rows are events being lost.')
  for (const [where, row] of web.rows) {
    assert.equal(row.origin, 'maternal',
      `${where} was removed from a genome with no paternal copy in it, so the lost copy was `
      + `maternal by construction. Got ${row.origin}.`)
  }

  assert.equal(cli.originClass, web.originClass, 'the genome-level call must match')
  assert.equal(cli.zygosity, web.zygosity, 'the zygosity must match')
  assert.deepEqual(cli.rows, web.rows,
    'THE TWO SURFACES DISAGREE ABOUT THE SAME FILE. This is the failure this check exists for: '
    + 'one of them is reading rows differently, mapping verdicts differently, or has grown a '
    + 'second implementation of a channel.')

  const named = web.rows.filter(([, v]) => v.origin).length
  console.log(`  synthetic array: ${web.rows.length} event(s), ${named} with a named parent, `
    + `identical on both surfaces (${web.originClass}, ${web.zygosity})`)
}

// ---------------------------------------------------------------- 1b. a biparental array
//
// The case a lab brings. Both parents are in the cell, so the parent is genuinely in question and
// has to be MEASURED rather than inherited from a genome-level call.
{
  const { parent, sample } = synthesiseBiparental()
  const dir = tmpDir('om-cross-bi-')
  writeFileSync(join(dir, 'parent.probes'), parent)
  writeFileSync(join(dir, 'sample.probes'), sample)

  const web = comparable(await browserAnswer(parent, sample) as never, 'paternal')
  const cli = cliComparable(cliAnswer(dir))

  assert.equal(web.zygosity, 'diploid',
    `a cell carrying both parents is heterozygous where they differ, so it must read diploid. `
    + `Got ${web.zygosity}. If this fails the fixture stopped being biparental, and the mapping `
    + 'below is no longer being exercised.')
  assert.notEqual(web.originClass, 'gynogenetic',
    'the loaded parent IS present here, so the genome-level absence call must not fire')

  const named = web.rows.filter(([, v]) => v.origin)
  assert.ok(named.length >= 1,
    `the loaded parent's copy was removed from ${[...LOST].join(' and ')}, which is Mendelian `
    + 'evidence needing no detection floor, so at least one event must name a parent. Got '
    + `${web.rows.length} event(s), ${named.length} named.`)
  for (const [where, row] of named) {
    assert.equal(row.origin, 'paternal',
      `${where} is missing the LOADED parent's copy, and the loaded parent here is paternal, so `
      + `the lost copy is paternal. Got ${row.origin}. An inverted verdict-to-parent mapping `
      + 'reads exactly like this.')
  }

  assert.equal(cli.zygosity, web.zygosity, 'the zygosity must match')
  assert.deepEqual(cli.rows, web.rows,
    'THE TWO SURFACES DISAGREE ABOUT THE SAME BIPARENTAL FILE.')
  console.log(`  biparental array: ${web.rows.length} event(s), ${named.length} naming a `
    + `measured parent, identical on both surfaces (${web.zygosity})`)
}


// ---------------------------------------------------------------- 1c. BOTH PARENTAL ARRAYS
//
// The run the tool is actually for, and a distinct code path rather than a variation on the last
// one. The Mendelian channel is right 0.8539 of the time about a loaded parent's OWN copy being
// absent and 0.2890 about the other parent's, measured on material where the answer is known from
// dissection, so with both arrays each is asked only the question it can answer. That selection
// happens in scoreSample and had to reach the command line too, or the two surfaces would answer
// the same three files differently.
{
  const { parent, mother, sample } = synthesiseBiparental()
  const dir = tmpDir('om-cross-two-')
  writeFileSync(join(dir, 'parent.probes'), parent)
  writeFileSync(join(dir, 'mother.probes'), mother)
  writeFileSync(join(dir, 'sample.probes'), sample)

  const one = comparable(await browserAnswer(parent, sample) as never, 'paternal')
  const web = comparable(await browserAnswer(parent, sample, 'paternal', mother) as never, 'paternal')
  const cli = cliComparable(cliAnswer(dir, 'paternal', 'mother.probes'))

  // DETECTION MUST NOT MOVE. A second parental array is evidence about origin, not about copy
  // number. If the event list changes, something outside the origin channels read it.
  assert.deepEqual(web.rows.map(([w]) => w).sort(), one.rows.map(([w]) => w).sort(),
    'loading the second parent changed WHICH events were found, which it must not: '
    + `${JSON.stringify(web.rows.map(([w]) => w))} against `
    + `${JSON.stringify(one.rows.map(([w]) => w))}`)
  assert.equal(web.zygosity, one.zygosity, 'and the genome-level call must not move either')

  // AND THE PARENT IS STILL THE RIGHT ONE. The fixture removed the LOADED parent's copy, and the
  // loaded parent is paternal, so every named row must read paternal on both surfaces. An inverted
  // two-parent rule reads exactly like this and nothing else in this file would catch it.
  const named = web.rows.filter(([, v]) => v.origin)
  assert.ok(named.length >= 1,
    `at least one event must name a parent with both arrays loaded. Got ${web.rows.length} `
    + `event(s), ${named.length} named.`)
  for (const [where, row] of named) {
    assert.equal(row.origin, 'paternal',
      `${where} is missing the PATERNAL copy by construction, so with both arrays loaded the `
      + `paternal array is the one that can see it. Got ${row.origin}.`)
  }

  assert.deepEqual(cli.rows, web.rows,
    'THE TWO SURFACES DISAGREE WITH BOTH PARENTAL ARRAYS LOADED. The command line reaches this '
    + 'path through --other; if that flag is not wired to the same inputs, or the row is resolved '
    + 'to a parent differently on the two sides, this is where it shows.')
  assert.equal(cli.zygosity, web.zygosity)
  console.log(`  both parental arrays: ${web.rows.length} event(s), ${named.length} naming a `
    + 'parent from the array that can see it, identical on both surfaces')
}

// ---------------------------------------------------------------- 1d. which candidate is the father
//
// Several files labelled sperm. The page reads each candidate against each sample through
// findParent.ts and names the father; `om father` must name the same one with the same counts.
{
  const findParent = await import(`${W}findParent.ts`)
  const answerKeys = await import(`${W}answerKeys.ts`)
  const r = rng(20261116)
  // Markers per chromosome, the same count and for the same reason as PER_CHROM: a file holding
  // under half of every chromosome the chip carries is not enough file to read (notEnoughFile).
  // Ids the shipped founder panel holds, which is what the chip is recognised by; `--panel` below
  // names only the frequencies the parent check reads (CHIP-ROUTE-2026-12-11-rule.md R2).
  const N = PER_CHROM
  const ids: [string, string, number][] = CHROMS.flatMap((c) => Array.from({ length: N }, (_, i) =>
    [c, idOf(c, i), 100_000 + i * 40_000] as [string, string, number]))
  // Rare alleles across the parent check's range of founder frequencies, on either allele.
  const q = ids.map((_, i) => { const f = 0.06 + 0.12 * r(); return i % 2 ? f : 1 - f })
  const allele = (i: number) => (r() < q[i] ? 1 : 0)
  const adult = () => ids.map((_, i) => allele(i) + allele(i))
  const give = (g: number) => (g === 1 ? (r() < 0.5 ? 1 : 0) : g / 2)
  const [father, mother, stranger] = [adult(), adult(), adult()]
  const child = () => ids.map((_, i) => give(father[i]) + give(mother[i]))
  const pronucleus = ids.map((_, i) => 2 * give(mother[i]))
  const file = (g: number[]) => [HEAD, ...ids.map(([c, id, pos], i) => [id, c, pos, '0.0000',
    g[i] === 1 ? '0.5000' : g[i] === 0 ? '0.0200' : '0.9800', '2.0', String(g[i]), '1'].join('\t'))].join('\n')
  const panelText = ['probeset\tfreqB\tn', ...ids.map(([, id], i) => `${id}\t${q[i].toFixed(4)}\t40`)].join('\n')
  const dir = tmpDir('om-cross-father-')
  const arrays: Record<string, number[]> = { 'stranger.probes': stranger, 'father.probes': father,
    'cell1.probes': child(), 'cell2.probes': child(), 'pn.probes': pronucleus }
  for (const [n, g] of Object.entries(arrays)) writeFileSync(join(dir, n), file(g))
  writeFileSync(join(dir, 'panel.tsv'), panelText)
  const freqB = answerKeys.parsePanel(panelText).freqB
  const samples = ['cell1.probes', 'cell2.probes', 'pn.probes']

  const web = (cands: string[]) => {
    const idx = cands.map((n) => {
      const acc = score.emptyParent()
      for (const row of rowsOf(file(arrays[n]))) score.collectParentRow(row, acc)
      return score.finishParent(acc, null).gt
    })
    return findParent.findParent(samples.map((n) => {
      const t = findParent.emptyCandidateTallies(cands.length)
      for (const row of rowsOf(file(arrays[n]))) findParent.addCandidateRow(t, idx, row, freqB)
      return findParent.candidateGenomes(t)
    }), cands.length)
  }
  const cli = (cands: string[]) => JSON.parse(execFileSync(process.execPath, [
    '--experimental-strip-types', new URL('./om.ts', import.meta.url).pathname, 'father',
    ...samples.map((n) => join(dir, n)), '--candidates', cands.map((n) => join(dir, n)).join(','),
    '--panel', join(dir, 'panel.tsv'), '--json',
  ], { encoding: 'utf8', maxBuffer: 64 * 1024 * 1024 })) as {
    outcome: string; named: string | null; rows: { carries: number; none: number; unshown: number }[]
  }
  for (const cands of [['stranger.probes', 'father.probes'], ['stranger.probes']]) {
    const w = web(cands)
    const c = cli(cands)
    // The answer first: the fixture's father, with the mother's pronucleus abstaining.
    assert.equal(w.outcome, cands.includes('father.probes') ? 'named' : 'none')
    if (w.named !== null) assert.equal(cands[w.named], 'father.probes')
    assert.equal(c.outcome, w.outcome, 'THE TWO SURFACES NAME DIFFERENT FATHERS FROM THE SAME FILES.')
    assert.equal(c.named, w.named === null ? null : cands[w.named].replace(/\.probes$/, ''))
    assert.deepEqual(c.rows.map(({ carries, none, unshown }) => ({ carries, none, unshown })), w.counts)
  }
  console.log('  several candidate fathers: the father named, and none with him left out, '
    + 'identical on both surfaces')
}

// ---------------------------------------------------------------- 2. no third implementation
//
// A shared module only helps while it is the only caller. These are the channels that decide a
// parent; anything outside scoreSample.ts calling one directly is a second answer being born.
{
  // Each channel, and the one module allowed to contain it: its own, which declares it, and
  // scoreSample.ts, which calls it.
  const CHANNELS: [string, string][] = [
    ['callDosageOrigin', 'dosageOrigin.ts'],
    ['uniparentalOrigin', 'uniparentalOrigin.ts'],
    ['callOneParentOrigin', 'oneParentOrigin.ts'],
    ['callBothParentsOrigin', 'bothParentsOrigin.ts'],
  ]
  const src = new URL('../web/src/', import.meta.url).pathname
  const offenders: string[] = []
  for (const f of readdirSync(src)) {
    if (!/\.tsx?$/.test(f) || f.endsWith('.check.ts')) continue
    if (f === 'scoreSample.ts') continue
    const text = readFileSync(join(src, f), 'utf8')
    for (const [c, home] of CHANNELS) {
      if (f === home) continue
      if (new RegExp(`\\b${c}\\s*\\(`).test(text)) offenders.push(`${f} calls ${c}`)
    }
  }
  assert.deepEqual(offenders, [],
    'a parental-origin channel is being called outside scoreSample.ts, which is how the two '
    + 'surfaces came to disagree in the first place')
  console.log(`  ${CHANNELS.length} origin channels, called from scoreSample.ts and nowhere else`)
}

// ---------------------------------------------------------------- 3. real material, when supplied
{
  const dir = process.env.OM_ARRAYS
  if (!dir) {
    console.log('  real arrays: NOT CHECKED. Set OM_ARRAYS to a directory holding parent.probes '
      + 'and sample.probes to pin the answer on real material.')
  } else {
    const web = comparable(await browserAnswer(
      readFileSync(join(dir, 'parent.probes'), 'utf8'),
      readFileSync(join(dir, 'sample.probes'), 'utf8'),
    ) as never, 'paternal')
    const cli = cliComparable(cliAnswer(dir))
    assert.equal(cli.originClass, web.originClass)
    assert.equal(cli.zygosity, web.zygosity)
    assert.deepEqual(cli.rows, web.rows, 'the two surfaces disagree on real material')
    console.log(`  real arrays: ${web.rows.length} event(s), identical on both surfaces `
      + `(${web.originClass}, ${web.zygosity})`)
  }
}

console.log('crossSurface.check.ts: one answer, whichever surface asks')
