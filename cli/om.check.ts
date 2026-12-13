// Self-check for the tunable thresholds. Run: node cli/om.check.ts
//
// The command line exists to move thresholds the web tool does not expose. That creates one
// danger worth testing for directly.
//
//   OMITTING EVERY DIAL MUST BE THE SHIPPED CONFIGURATION. If the optional arguments changed any
//   default, the browser tool and the command line would quietly disagree, and every validation
//   figure in the audit would apply to neither. The web tool passes nothing, so "nothing" has to
//   mean exactly what the constants say.
//
//   A DIAL THAT DOES NOTHING IS WORSE THAN NO DIAL. The first version of the CLI advertised
//   --max-region-het and silently ignored it, because that threshold lived inside the module and
//   was not a parameter. The flag parsed, the run completed, and the number came out unchanged.
//   Each one is asserted to actually move the answer.
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import * as inferredArray from '../web/src/inferredArray.ts'
import {
  inferStage, MAX_DIPLOID_HET, HAPLOID_MAX_HET, BULK_HETEROZYGOSITY,
  BAND_DIPLOID_CERTAIN,
} from '../web/src/stage.ts'
import {
  callOneParentOrigin, REGION_MIN_MARKERS, MAX_REGION_HET, CALL_POSTERIOR, DEFAULT_Q, GENOTYPE_ERROR,
  DROP_IN,
} from '../web/src/oneParentOrigin.ts'
import type { AB } from '../web/src/informativity.ts'

const p = (hetRate: number, callRate = 0.95, hetBand?: number) => ({ hetRate, callRate, hetBand })

// --- 1. no options is the shipped configuration, on every branch --------------------------------
{
  const explicit = {
    maxDiploidHet: MAX_DIPLOID_HET,
    haploidMaxHet: HAPLOID_MAX_HET,
    bulkHeterozygosity: BULK_HETEROZYGOSITY,
    bandDiploidCertain: BAND_DIPLOID_CERTAIN,
  }
  // One case per branch: not-a-genome, failed, haploid, PB1, band veto, and each diploid rung.
  for (const c of [
    p(0.52, 0.55), p(0.004, 0.22), p(0.004), p(0.074), p(0.04, 0.95, 0.22),
    p(0.168), p(0.150), p(0.135), p(0.116), p(NaN),
  ]) {
    assert.deepEqual(inferStage(c), inferStage(c, explicit),
      `passing the shipped constants explicitly must equal passing nothing, at het ${c.hetRate}`)
    assert.deepEqual(inferStage(c), inferStage(c, {}))
  }
}

const pairs = (n: number, f: (i: number) => [AB, AB]): [AB, AB][] =>
  Array.from({ length: n }, (_, i) => f(i))

{
  const cases: [AB, AB][][] = [
    pairs(2_000, (i) => ['AA', i % 10 < 3 ? 'AB' : 'AA']),
    pairs(2_000, (i) => ['AA', i % 10 < 3 ? 'BB' : 'AA']),
    pairs(2_000, () => ['AA', 'AA']),
    pairs(20, () => ['AA', 'AB']),
  ]
  for (const c of cases) {
    assert.deepEqual(
      callOneParentOrigin(c, 0.20),
      callOneParentOrigin(c, 0.20, DEFAULT_Q, GENOTYPE_ERROR, DROP_IN, {
        minMarkers: REGION_MIN_MARKERS, maxRegionHet: MAX_REGION_HET, callPosterior: CALL_POSTERIOR,
      }),
      'the shipped constants passed explicitly must equal passing nothing',
    )
    assert.deepEqual(callOneParentOrigin(c, 0.20), callOneParentOrigin(c, 0.20, DEFAULT_Q,
      GENOTYPE_ERROR, DROP_IN, {}))
  }
}

// --- 2. every dial actually moves the answer ----------------------------------------------------
{
  // A mixture is failed by default; raising the ceiling admits it as a genome.
  assert.equal(inferStage(p(0.52, 0.55)).stage, 'failed')
  assert.equal(inferStage(p(0.52, 0.55), { maxDiploidHet: 0.70 }).stage, 'bulk')

  // The haploid boundary moves in both directions.
  assert.equal(inferStage(p(0.099, 0.95, 0.03)).stage, 'haploid')
  assert.notEqual(inferStage(p(0.099, 0.95, 0.03), { haploidMaxHet: 0.05 }).stage, 'haploid')

  // The anchor changes the dropout the shortfall implies.
  assert.ok(inferStage(p(0.135), { bulkHeterozygosity: 0.30 }).dropout
    > inferStage(p(0.135)).dropout, 'a higher anchor implies more dropout for the same sample')

  // The band veto can be switched off by raising it out of reach.
  assert.notEqual(inferStage(p(0.04, 0.95, 0.22)).stage, 'haploid')
  assert.equal(inferStage(p(0.04, 0.95, 0.22), { bandDiploidCertain: 0.99 }).stage, 'haploid')
}

{
  // The marker floor.
  const few = pairs(20, () => ['AA', 'BB'])
  assert.equal(callOneParentOrigin(few, 0.20).verdict, 'refused')
  assert.notEqual(callOneParentOrigin(few, 0.20, DEFAULT_Q, GENOTYPE_ERROR, DROP_IN,
    { minMarkers: 10 }).verdict, 'refused')

  // The region heterozygosity ceiling. This is the one that silently did nothing.
  const junk = pairs(2_000, (i) => ['AA', i % 10 < 6 ? 'AB' : 'AA'])
  assert.equal(callOneParentOrigin(junk, 0.30).verdict, 'refused')
  assert.notEqual(callOneParentOrigin(junk, 0.30, DEFAULT_Q, GENOTYPE_ERROR, DROP_IN,
    { maxRegionHet: 0.95 }).verdict, 'refused',
  'raising the ceiling must actually admit the region, or the flag is decoration')

  // The posterior a call must reach. Asserted against the posterior actually achieved rather
  // than against 1.0: with two thousand clean markers the posterior IS 1.0 in floating point,
  // so 1.0 is a reachable bar and testing against it proves nothing.
  const clear = pairs(2_000, (i) => ['AA', i % 10 < 3 ? 'BB' : 'AA'])
  const got = callOneParentOrigin(clear, 0.20)
  assert.notEqual(got.verdict, 'refused')
  // THE GATE AND THE DISPLAYED NUMBER ARE ON DIFFERENT SCALES, DELIBERATELY, and this test has to
  // use the gate's own. `callPosterior` asks whether the MODEL is sure enough to name a hypothesis,
  // and the model is decisive over hundreds of Mendelian markers: it reaches 1.0 in floating point.
  // The reported confidence asks something else, how likely the CALL is right once model risk is
  // included, and is capped at 1 - 0.206 by what the validation supports. Testing the gate against
  // the reported number would compare a raw likelihood against a bounded one and refuse everything.
  assert.equal(callOneParentOrigin(clear, 0.20, DEFAULT_Q, GENOTYPE_ERROR, DROP_IN,
    { callPosterior: 1 + 1e-9 }).verdict, 'refused',
  'a bar above any reachable likelihood must refuse the call')
  assert.notEqual(callOneParentOrigin(clear, 0.20, DEFAULT_Q, GENOTYPE_ERROR, DROP_IN,
    { callPosterior: 0.99 }).verdict, 'refused',
  'and a bar the likelihood clears must not')
  assert.ok(got.posterior < 1 - 0.2,
    `the DISPLAYED number is bounded by the validation, got ${got.posterior}. If this ever `
    + 'approaches 1 the cap has been lost and the number is claiming certainty nobody validated')
}

// --- 3. the dials cannot be used to manufacture a call from nothing ------------------------------
//
// Loosening a threshold may admit a region the defaults refuse. It must never turn an absence of
// evidence into a named parent: with no informative markers there is nothing for any setting to
// work on, and the refusal has to survive every dial being opened at once.
{
  const none = callOneParentOrigin([], 0.20, DEFAULT_Q, GENOTYPE_ERROR, DROP_IN,
    { minMarkers: 0, maxRegionHet: 1, callPosterior: 0 })
  assert.equal(none.markers, 0)
  assert.notEqual(none.verdict, 'known-parent-lost')
  assert.notEqual(none.verdict, 'other-parent-lost')
}


// --- A RECONSTRUCTED PARENT LEAVES THIS PROCESS MARKED, OR NOT AT ALL ----------------------------
//
// `om reconstruct --out` writes a file of homozygous calls belonging to an identifiable person.
// inferredArrayText is what gives it the banner and INFERRED_MARK that stop it being re-imported
// as a measured array, and it also carries the contamination figure a reader needs to interpret
// anything built on it. The command line once hand-rolled its own header instead and wrote the
// file with none of that, which no test caught because the writer was tested and the caller was
// not. This asserts the caller.
{
  const src = readFileSync(new URL('./om.ts', import.meta.url), 'utf8')
  assert.ok(src.includes('inferredArrayText('),
    'om reconstruct must write through inferredArrayText, which marks the file')
  assert.ok(!/probeset_id\\tchr\\tposition\\tlog2R/.test(src),
    'a second, unmarked array writer has reappeared in the command line')
  const text = inferredArray.inferredArrayText({
    genotype: new Map([['AX-1', 'AA']]) as never,
    locus: () => ({ chrom: '1', pos: 100 }),
    products: ['p1', 'p2'], mMin: 2, contamination: 0.02, spuriousAbsence: 0.01,
    hRetained: 0.17, side: 'maternal', reportId: 'test', generatedAt: 'now', build: null,
  })
  assert.ok(inferredArray.inferredMark(text.slice(0, inferredArray.MARK_BYTES)),
    'the marked writer must produce a file its own detector finds')
}


console.log('om.check.ts: all assertions passed, including no-options equalling the shipped '
  + 'configuration on every branch, and every dial actually moving the answer')

// --- om constants says which constants a flag sets, and only those -----------------------------
{
  const { execFileSync } = await import('node:child_process')
  const om = new URL('./om.ts', import.meta.url).pathname
  const cli = (...a: string[]) => execFileSync(process.execPath, ['--experimental-strip-types', '--no-warnings', om, ...a], { encoding: 'utf8' })
  const listed = JSON.parse(cli('constants', '--json')) as Record<string, { flag?: string }>
  const src = readFileSync(om, 'utf8')
  const flagged = Object.fromEntries([...src.matchAll(/num\('([a-z-]+)', \w+\.([A-Z_]+)\)/g)]
    .filter((m) => m[2] in listed).map((m) => [m[2], `--${m[1]}`]))
  const said = Object.fromEntries(Object.entries(listed).filter(([, x]) => x.flag).map(([n, x]) => [n, x.flag]))
  assert.deepEqual(said, flagged, 'om constants marks exactly the constants a flag sets')
  assert.ok(Object.keys(said).length < Object.keys(listed).length, 'most constants are not flags')
  const help = cli('help') + cli('constants')
  assert.ok(!/[Ee]very (constant|one) .*is a flag|every tunable/.test(help), 'no text says every constant is a flag')
  assert.ok(help.includes('which a flag sets') && help.includes('can be set by a flag'), 'the help says what om constants lists')
}

// --- a file is read whole, gzipped or not, through a pipe, and never in silence cut short ------
//
// The command line inflates gzip a chunk at a time through zlib's native handle (om.ts inflater),
// because Node has no public synchronous streaming inflate. A file of many chunks, plain, gzipped
// and piped, must reach the same last line; one cut short must be refused, not read as shorter.
{
  const { execFileSync } = await import('node:child_process')
  const { gzipSync } = await import('node:zlib')
  const { mkdtempSync, writeFileSync, rmSync } = await import('node:fs')
  const { tmpdir } = await import('node:os')
  const { join } = await import('node:path')
  const om = new URL('./om.ts', import.meta.url).pathname
  const dir = mkdtempSync(join(tmpdir(), 'om-stream-'))
  try {
    // A marker id column and too little else for any format, so the refusal counts every row it read.
    const n = 1_500_000
    const text = ['probeset_id\tchr', ...Array.from({ length: n }, (_, i) => `AX-${(i * 7919) % 99991}x${i}\t1`)].join('\n')
    const gz = gzipSync(text)
    writeFileSync(join(dir, 'a.txt'), text)
    writeFileSync(join(dir, 'a.bin'), gz)
    writeFileSync(join(dir, 'cut.bin'), gz.subarray(0, gz.length >> 1))
    const run = (...a: string[]) => {
      try {
        execFileSync(a[0], a.slice(1), { encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] })
        return ''
      } catch (e) { return String((e as { stderr: string }).stderr).replace(/^om: \S+: /, '') }
    }
    const refusal = (file: string) => run(process.execPath, '--experimental-strip-types', '--no-warnings', om, 'stage', file)
    // Through a shell pipe, where /dev/stdin is a pipe that opens by path.
    const piped = (file: string) => run('sh', '-c', 'cat "$1" | "$0" --experimental-strip-types --no-warnings "$2" stage /dev/stdin',
      process.execPath, file, om)
    const plain = refusal(join(dir, 'a.txt'))
    assert.match(plain, new RegExp(`of its ${n.toLocaleString('en-US')} markers`), plain)
    assert.equal(refusal(join(dir, 'a.bin')), plain, 'gzip is read by its bytes, whole, whatever the name')
    assert.equal(piped(join(dir, 'a.bin')), plain, 'a pipe is read in one pass')
    assert.match(refusal(join(dir, 'cut.bin')), /gzip stream is damaged or cut short/)

    // A file its head names is refused from the head (STREAM-FIX R3): an IDAT whose gzip stream is
    // cut far past the head is named, where a read to the end would meet the cut.
    let x = 7
    const noise = Array.from({ length: 400_000 }, () => (x = (x * 48271) % 2147483647).toString(16)).join('\n')
    const idat = gzipSync(`IDAT\n${noise}`)
    assert.ok(idat.length > 4 * 262_144, 'the cut is well past the head')
    writeFileSync(join(dir, 'idat.bin'), idat.subarray(0, idat.length - 1000))
    assert.match(refusal(join(dir, 'idat.bin')), /^Not scored: this is an Illumina IDAT file/)

    // An id written again with different values is left out whole on this surface too (STREAM-FIX
    // R1): ten ids, one written twice, and the chip refusal counts the nine kept.
    const ids = Array.from({ length: 10 }, (_, i) => `rs${900_000 + i}\t1\t${(i + 1) * 1000}\tAA`)
    writeFileSync(join(dir, 'dup.txt'), ['name\tchr\tposition\tgenotype', ...ids, 'rs900003\t1\t4000\tAB'].join('\n'))
    const dup = refusal(join(dir, 'dup.txt'))
    assert.match(dup, /1 marker id is written more than once with different values/, dup)
    assert.match(dup, /of its 9 /, dup)
  } finally { rmSync(dir, { recursive: true, force: true }) }
}
