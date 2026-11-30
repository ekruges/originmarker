// The registry of bars against the scoring code. Run: node --experimental-strip-types src/bars.check.ts
//
// The scoring code is every module scoreSample.ts and the run's sister reading (sisterGain.ts) import,
// followed import by import. A named
// numeric constant is a top-level `const NAME =` (exported or not), NAME in capitals, whose value
// is a number, arithmetic on numbers, Math functions and names in capitals, or the name of another
// such constant. Each must be in bars.BARS or bars.NOT_BARS, and every entry must still exist.
import assert from 'node:assert/strict'
import { existsSync, readdirSync, readFileSync } from 'node:fs'
import { BARS, NOT_BARS, PHYSICS, SAMPLE_SIZE, barValue, barsApplied, barIn } from './bars.ts'
import { AXIOM, cytoSnp12, useChip, NOT_VALIDATED_TEXT } from './platform.ts'

const dir = new URL('./', import.meta.url).pathname
const closure = new Set<string>()
const stack = ['scoreSample.ts', 'sisterGain.ts']
while (stack.length) {
  const f = stack.pop()!
  if (closure.has(f) || !existsSync(dir + f)) continue
  closure.add(f)
  for (const m of readFileSync(dir + f, 'utf8').matchAll(/from '\.\/([\w.]+?)(?:\.ts)?'/g)) stack.push(`${m[1]}.ts`)
}

const DECL = /^(export )?(?:const|let) ([A-Z][A-Z0-9_]*)\s*(?::\s*[A-Za-z.]+\s*)?=\s*(.*?)\s*(?:\/\/.*)?$/
const VALUE = /^(?:[\d_]+(?:\.\d+)?(?:e[-+]?\d+)?|[A-Z][A-Z0-9_]*|Math\.\w+|[-+*/()\s])+$/
/** A constant that reads its value from the chip profile: `NAME = CHIP.FIELD`. */
const CHIP = /^CHIP\.[A-Z][A-Z0-9_]*$/
const raw: { file: string; name: string; value: string }[] = []
for (const file of closure) {
  for (const line of readFileSync(dir + file, 'utf8').split('\n')) {
    const m = DECL.exec(line)
    // platform.ts holds the profile: only its exported constants are constants of the scoring.
    if (file === 'platform.ts' && !m?.[1]) continue
    if (m && m[3] && (VALUE.test(m[3]) || CHIP.test(m[3]))) raw.push({ file, name: m[2], value: m[3] })
  }
}
// A bare name counts only where it names another constant found here: an alias of a number.
const numeric = new Set(raw.filter((c) => !CHIP.test(c.value) && /[\d(*/+-]/.test(c.value) || /Math\./.test(c.value)).map((c) => c.name))
const isChipNumber = (v: string) => CHIP.test(v) && typeof (AXIOM as Record<string, unknown>)[v.slice('CHIP.'.length)] === 'number'
const chipNamed = new Set(raw.filter((c) => isChipNumber(c.value)).map((c) => c.name))
const found = raw.filter((c) => numeric.has(c.name) || numeric.has(c.value) || isChipNumber(c.value) || chipNamed.has(c.value))
const key = (c: { file: string; name: string }) => `${c.file}:${c.name}`

// ---------------------------------------------------------------- every named constant is placed
{
  const placed = new Set([...BARS.map(key), ...Object.keys(NOT_BARS)])
  const missing = found.filter((c) => !placed.has(key(c))).map(key)
  assert.deepEqual(missing, [], `named constants of the scoring code in neither BARS nor NOT_BARS: ${missing.join(', ')}`)
  const live = new Set(found.map(key))
  const stale = [...placed].filter((k) => !live.has(k))
  assert.deepEqual(stale, [], `registry entries with no constant in the scoring code: ${stale.join(', ')}`)
  const both = BARS.map(key).filter((k) => k in NOT_BARS)
  assert.deepEqual(both, [], `in both lists: ${both.join(', ')}`)
  assert.equal(new Set(BARS.map(key)).size, BARS.length, 'no bar is listed twice')
  const named = BARS.map((b) => b.name)
  assert.deepEqual(named.filter((n, i) => named.indexOf(n) !== i), [], 'no two bars share a printed name')
  console.log(`${found.length} named constants: ${BARS.length} bars, ${Object.keys(NOT_BARS).length} not bars`)
}

// ---------------------------------------------------------------- a constant the scoring never reads is not a bar
{
  for (const k of ['dosageOrigin.ts:MAX_HET_BAF_SD', 'refine.ts:REFINE_CALL_FLOOR']) {
    assert.ok(k in NOT_BARS && !BARS.some((b) => key(b) === k), `${k} decides nothing in the scoring, so it is not a bar`)
    const name = k.split(':')[1]
    const own = new RegExp(`(?:let|const) ${name}\\b|^\\s*${name}(?: =|:) `)
    const reads = [...closure].filter((f) => f !== 'bars.ts').flatMap((f) => readFileSync(dir + f, 'utf8').split('\n')
      .filter((l) => l.includes(name) && !/^\s*(\/\/|\*)/.test(l) && !own.test(l)).map((l) => `${f}: ${l.trim()}`))
    assert.deepEqual(reads, [], `${name} is read by the scoring: list it as a bar with what it decides`)
  }
}

// ---------------------------------------------------------------- the bare bars once found, now named
// A bare number in a condition cannot be told from arithmetic by its text, so this sees only the
// kinds converted: in parentage.ts and ingest.ts, a comparison against a 200-marker count or the
// 0.35 to 0.65 band, and a call rate compared against 0.60 or 0.75.
{
  const bare: string[] = []
  for (const f of ['parentage.ts', 'ingest.ts']) {
    readFileSync(dir + f, 'utf8').split('\n').forEach((l, i) => {
      if (/^\s*(\/\/|\*)/.test(l)) return
      if (/[<>]=?\s*(200|0\.35|0\.65)\b/.test(l) || /\bcr\s*[<>]=?\s*0\.(60?|75)\b/.test(l)) bare.push(`${f}:${i + 1}`)
    })
  }
  assert.deepEqual(bare, [], `bare bars left: ${bare.join(', ')}`)
}

// ---------------------------------------------------------------- every number has a bin
// A number of the scoring code is one of three things. A fact about the chip it was measured on is
// a field of the chip's profile (platform.ts) and the module's constant only names it. A number that
// holds on any chip is in PHYSICS, or in SAMPLE_SIZE when it is the fewest values a statistic
// reads. Nothing else is allowed.
{
  const chip = found.filter((c) => CHIP.test(c.value))
  const literal = found.filter((c) => !CHIP.test(c.value))
  const binned = new Set([...PHYSICS, ...SAMPLE_SIZE])
  const unbinned = literal.map(key).filter((k) => !binned.has(k))
  assert.deepEqual(unbinned, [], `named constants with no bin (physics, measured on the array, or a profile field): ${unbinned.join(', ')}`)
  const live = new Set(literal.map(key))
  const staleBin = [...binned].filter((k) => !live.has(k))
  assert.deepEqual(staleBin, [], `binned names that are not a literal constant of the scoring code: ${staleBin.join(', ')}`)
  const all = [...PHYSICS, ...SAMPLE_SIZE]
  const both = all.filter((k, i) => all.indexOf(k) !== i)
  assert.deepEqual(both, [], `in two bins: ${both.join(', ')}`)
  const fields = new Set(Object.keys(AXIOM))
  const noField = chip.filter((c) => !fields.has(c.value.slice('CHIP.'.length))).map(key)
  assert.deepEqual(noField, [], `constants naming a profile field that does not exist: ${noField.join(', ')}`)
  console.log(`${chip.length} constants read the profile, ${PHYSICS.length} physics, ${SAMPLE_SIZE.length} sample sizes`)
}

// ---------------------------------------------------------------- no profile value written bare in the scoring
// The literal scan: a decimal of three or more places equal to a profile value, in code (not a
// comment or a string) of a scoring module, outside a named constant's own line, is a second copy of
// a chip number. Values of two places or fewer (0.5, 0.05, 0.90) recur as plain physics and are left
// to the registry above: this scan finds the distinctive measured values, not every copy.
{
  const files = new Set(closure)
  const more = ['inferredReference.ts', 'productTriage.ts', 'runlength.ts']
  while (more.length) {
    const f = more.pop()!
    if (files.has(f) || !existsSync(dir + f)) continue
    files.add(f)
    for (const m of readFileSync(dir + f, 'utf8').matchAll(/from '\.\/([\w.]+?)(?:\.ts)?'/g)) more.push(`${m[1]}.ts`)
  }
  const values = new Set<number>()
  for (const v of Object.values(AXIOM)) if (typeof v === 'number' && Number.isFinite(v) && !Number.isInteger(v) && String(v).split('.')[1].length > 2) values.add(v)
  // Physics that equals a profile value by chance, each with its reason.
  const ALLOWED: Record<string, string> = {
    'stage.ts:0.005': 'the lower clamp on an implied dropout, a numerical guard',
  }
  const hits: string[] = []
  for (const f of files) {
    if (f === 'platform.ts' || f.endsWith('.tsx')) continue
    const code = readFileSync(dir + f, 'utf8').replace(/\/\*[\s\S]*?\*\//g, (m) => m.replace(/[^\n]/g, ' ')).split('\n')
    code.forEach((l, i) => {
      if (DECL.test(l)) return
      const t = l.replace(/\/\/.*$/, '').replace(/'(?:[^'\\]|\\.)*'|`(?:[^`\\]|\\.)*`|"(?:[^"\\]|\\.)*"/g, "''")
      for (const m of t.matchAll(/(?<![\w.])\d*\.\d+(?!\w)/g)) {
        if (values.has(Number(m[0])) && !ALLOWED[`${f}:${m[0]}`]) hits.push(`${f}:${i + 1} ${m[0]}`)
      }
    })
  }
  assert.deepEqual(hits, [], `a chip value written bare in the scoring: ${hits.join(', ')}`)
}

// ---------------------------------------------------------------- every profile field is read
{
  const read = new Set<string>()
  for (const f of readdirSync(dir)) {
    if (!/\.tsx?$/.test(f) || f.endsWith('.check.ts') || f === 'platform.ts') continue
    for (const m of readFileSync(dir + f, 'utf8').matchAll(/\b(?:CHIP|p)\.([A-Z][A-Z0-9_]*)/g)) read.add(m[1])
  }
  const unread = Object.keys(AXIOM).filter((k) => !read.has(k))
  assert.deepEqual(unread, [], `profile fields no module reads: ${unread.join(', ')}`)
}

// ---------------------------------------------------------------- the profile follows the run's chip
// Every constant that names a profile field is set again when the run's chip changes, and so is every
// value derived from one, so a second chip's run reads none of the proven chip's numbers.
{
  const scaled = Object.fromEntries(Object.entries(AXIOM).map(([k, v]) => [k, typeof v === 'number' ? v * 1.37 + 0.011 : v])) as typeof AXIOM
  const mods: Record<string, Record<string, unknown>> = {}
  for (const f of closure) mods[f] = await import(dir + f)
  useChip(scaled)
  try {
    // An exported constant is read back; one the module keeps to itself is read from its setter.
    const follows = (c: { file: string; name: string; value: string }) => (c.name in mods[c.file]
      ? mods[c.file][c.name] === (scaled as Record<string, unknown>)[c.value.slice('CHIP.'.length)]
      : readFileSync(dir + c.file, 'utf8').includes(`  ${c.name} = p.${c.value.slice('CHIP.'.length)}\n`))
    const stale = found.filter((c) => isChipNumber(c.value) && !follows(c)).map(key)
    assert.deepEqual(stale, [], `constants that do not follow the run's chip: ${stale.join(', ')}`)
    assert.equal(mods['oneParentOrigin.ts'].MAX_REGION_HET, scaled.DEFAULT_Q + scaled.DROPIN_CEILING)
    assert.equal(mods['otherParentLoss.ts'].EDGE_DROP, scaled.LR_DROP)
    assert.equal(mods['segments.ts'].SEGMENT_GAIN_SHIFT, scaled.SEGMENT_LRR_SHIFT * (Math.log2(3) - 1))
    assert.notEqual(barsApplied({ parents: 0, run: false, comparison: false }).find((b) => b.name === 'HAPLOID_MAX_HET')?.value, AXIOM.HAPLOID_MAX_HET, 'the bars printed follow the chip')
  } finally { useChip(AXIOM) }
  assert.equal(barsApplied({ parents: 0, run: false, comparison: false }).find((b) => b.name === 'HAPLOID_MAX_HET')?.value, AXIOM.HAPLOID_MAX_HET)
  // A value computed once, at load, from a chip constant would not follow: none is left.
  const names = found.filter((c) => isChipNumber(c.value)).map((c) => c.name).join('|')
  const atLoad = new RegExp(`^(?:export )?const [A-Za-z_0-9]+[^=]*=[^>]*\\b(?:${names})\\b`)
  const fixed: string[] = []
  for (const f of closure) readFileSync(dir + f, 'utf8').split('\n').forEach((l, i) => { if (atLoad.test(l) && !/=>/.test(l)) fixed.push(`${f}:${i + 1}`) })
  assert.deepEqual(fixed, [], `values computed at load from a chip constant: ${fixed.join(', ')}`)
  // A profile read kept in a const (a table or a name) is read once: every one is a let the module's
  // onChip sets again.
  const once: string[] = []
  for (const f of readdirSync(dir)) {
    if (!/\.tsx?$/.test(f) || f.endsWith('.check.ts') || f === 'platform.ts') continue
    const src = readFileSync(dir + f, 'utf8')
    src.split('\n').forEach((l, i) => {
      const m = /^(?:export )?(const|let) ([A-Za-z_0-9]+)[^=]*= CHIP\.([A-Z_0-9]+)/.exec(l)
      if (m && (m[1] === 'const' || !src.includes(`  ${m[2]} = p.${m[3]}\n`))) once.push(`${f}:${i + 1}`)
    })
  }
  assert.deepEqual(once, [], `profile reads that do not follow the run's chip: ${once.join(', ')}`)
}

// ---------------------------------------------------------------- the second chip's profile
// Every field it does not measure is named not validated, and only those; the run's constants read
// it; a bar it did not measure prints so, a measured one does not, and on Axiom no bar does.
{
  const cyto = cytoSnp12(new Map())
  assert.deepEqual(Object.keys(cyto).sort(), Object.keys(AXIOM).sort(), 'the same fields as the proven chip')
  assert.equal(AXIOM.NOT_VALIDATED.length, 0)
  const measured = Object.keys(AXIOM).filter((k) => (cyto as Record<string, unknown>)[k] !== (AXIOM as Record<string, unknown>)[k])
  const structural = ['PANEL_ID_MAP', 'NAME', 'NOT_VALIDATED', 'FOUNDER_PANEL_PATH']
  const unmeasured = Object.keys(AXIOM).filter((k) => !measured.includes(k) && !structural.includes(k))
  // Set on this chip but not validated: the rungs (three drop-outs are Axiom's), the haploid line (no
  // haploid material) and the ceiling (no two-genome material).
  const setNotValidated = ['STAGE_BOUNDS', 'HAPLOID_MAX_HET', 'MAX_DIPLOID_HET']
  assert.deepEqual([...cyto.NOT_VALIDATED].filter((k) => !setNotValidated.includes(k)).sort(), unmeasured.sort(),
    'every field holding the proven chip\'s value is named not validated')
  for (const k of setNotValidated) assert.ok(cyto.NOT_VALIDATED.includes(k) && measured.includes(k), `${k} is set and named`)
  for (const k of ['DELIVERED', 'SHIPPED_MAPS', 'F80_CHROMOSOME', 'VALIDATION_UNITS', 'SYSTEMATIC_ERROR_BOUND', 'ORIGIN_WITHOUT_CLASS']) {
    assert.ok(cyto.NOT_VALIDATED.includes(k), `the accuracy table ${k} is not validated`)
  }
  const mods: Record<string, Record<string, unknown>> = {}
  for (const f of ['segments.ts', 'stage.ts', 'sexing.ts', 'refine.ts']) mods[f] = await import(dir + f)
  useChip(cyto)
  try {
    assert.equal(mods['segments.ts'].MIN_SEGMENT_MARKERS, cyto.MIN_SEGMENT_MARKERS)
    assert.equal(mods['stage.ts'].HAPLOID_MAX_HET, cyto.HAPLOID_MAX_HET)
    assert.equal(mods['sexing.ts'].Y_CALL_MIN, cyto.Y_CALL_MIN)
    assert.equal(mods['refine.ts'].MIN_INTERVAL_MARKERS, cyto.MIN_INTERVAL_MARKERS)
    const bars = barsApplied({ parents: 2, run: true, comparison: true })
    const seg = bars.find((b) => b.name === 'MIN_SEGMENT_MARKERS')!
    const lrt = bars.find((b) => b.name === 'SEGMENT_LRT')!
    assert.ok(!seg.notValidated && !barValue(seg).includes(NOT_VALIDATED_TEXT), 'a measured bar prints its value')
    assert.ok(lrt.notValidated && barValue(lrt).endsWith(`(${NOT_VALIDATED_TEXT})`), 'an unmeasured bar says so')
  } finally { useChip(AXIOM) }
  assert.ok(barsApplied({ parents: 2, run: true, comparison: true }).every((b) => !b.notValidated), 'on Axiom every bar is validated')
}

// ---------------------------------------------------------------- no value is written in the registry
{
  const src = readFileSync(dir + 'bars.ts', 'utf8')
  assert.ok(!/value:\s*-?[\d.]/.test(src), 'a value in bars.ts is a literal')
  for (const b of BARS) assert.ok(Number.isFinite(b.value), `${b.name} reads as a number`)
  assert.ok(BARS.every((b) => b.says && !/\d/.test(b.says)), 'each line says what the bar does, with no number in it')
}

// ---------------------------------------------------------------- the same name in two files
{
  const byName = new Map<string, { file: string; value: string }[]>()
  for (const c of found) byName.set(c.name, [...byName.get(c.name) ?? [], c])
  const twice = [...byName].filter(([, v]) => v.length > 1)
  for (const [name, v] of twice) console.log(`  named twice: ${name} ${v.map((x) => `${x.file} ${x.value}`).join(' | ')}`)
}

// ---------------------------------------------------------------- what applies where
{
  const none = barsApplied({ parents: 0, run: false, comparison: false })
  assert.ok(none.every((b) => !b.need), 'with no parent, no run and no comparison only bars every sample uses apply')
  assert.ok(!none.some((b) => b.need?.parent), 'no parental bar with no parent')
  const one = barsApplied({ parents: 1, run: false, comparison: false })
  const two = barsApplied({ parents: 2, run: false, comparison: false })
  assert.ok(one.some((b) => b.need?.parent === 'one') && !one.some((b) => b.need?.parent === 'two'), 'one parent: the one-parent bars, not the two-parent ones')
  assert.ok(two.some((b) => b.need?.parent === 'two') && !two.some((b) => b.need?.parent === 'one'), 'both parents: the two-parent bars, not the one-parent ones')
  assert.ok(!one.some((b) => b.need?.run), 'no run bar with no other array in the run')
  assert.ok(barsApplied({ parents: 1, run: true, comparison: false }).some((b) => b.need?.run && b.need.parent), 'a run with a parent reads the run bars')
  assert.throws(() => barIn(none, 'ABSENCE_MARGIN'), 'a bar not applied cannot be quoted')
  assert.equal(barValue({ value: 3_000_000, unit: 'bp' }), '3 Mb')
  assert.equal(barValue({ value: 3, unit: 'x' }), '3x')
  assert.equal(barValue({ value: 2400, unit: 'markers' }), '2400 markers')
}

// ---------------------------------------------------------------- the report prints the registry, not a typed table
{
  const pdf = readFileSync(dir + 'syngamyPdf.ts', 'utf8')
  assert.ok(!pdf.includes('Constants and where they come from'), 'the typed table of constants is gone from the report')
  assert.ok(/barsApplied\(/.test(pdf), 'the report lists the bars from the registry')
}
console.log('bars.check: ok')
