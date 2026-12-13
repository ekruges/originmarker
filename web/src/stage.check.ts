// Self-check for stage inference. Run: node src/stage.check.ts
//
// Two properties matter more than the boundaries themselves.
//
//   QUALITY BEFORE PLOIDY. A failed amplification drives heterozygosity toward zero, so without a
//   call-rate gate it is classified as haploid and handed a confident parameter set instead of
//   being rejected. The two cannot be separated by heterozygosity, so quality decides first.
//
//   HAPLOID IS A DIFFERENT AXIS, BUT NOT A UNIFORM ONE. A PB2, pronucleus or sperm carries one
//   chromatid and has true heterozygosity of zero. A FIRST polar body carries a dyad, and distal to
//   each crossover its sister chromatids differ, so roughly 44% of its genome is genuinely
//   heterozygous. An earlier version of this module asserted all haploid heterozygosity was error.
//
//   EVERY SHORTFALL ESTIMATE CARRIES ITS CONFOUNDS. Consanguinity, LOH, UPD and ancestry all
//   depress heterozygosity and are absorbed into the number, so the number must not travel alone.
import assert from 'node:assert/strict'
import {
  inferStage, locus, dropoutFromReplicates, BULK_HETEROZYGOSITY, HAPLOID_MAX_HET, allelePloidy,
  BAND_DIPLOID_CERTAIN, MAX_DIPLOID_HET,
  BULK_MAX_BAF_SD, stageFacts, amplificationWord, hetSpread, HET_SPREAD_LOCALISED,
  stageDefaults, NO_ALLELE_FRACTION,
} from './stage.ts'
import { AXIOM, cytoSnp12, useChip } from './platform.ts'

const p = (hetRate: number, callRate = 0.95) => ({ hetRate, callRate })

// --- 1. each stage is reached by its measured heterozygosity -------------------------------------
{
  assert.equal(inferStage(p(0.168)).stage, 'bulk')
  assert.equal(inferStage(p(0.150)).stage, 'trophectoderm')
  assert.equal(inferStage(p(0.135)).stage, 'single-cell')
  assert.equal(inferStage(p(0.116)).stage, 'blastomere')
}

// --- 2. haploid is separated from the diploid stages ---------------------------------------------
//
// Measured haploid products run 0.002 to 0.10, which spans both a single chromatid at the drop-in
// floor and a first polar body with real heterozygosity. All must come back haploid rather than
// blastomere, and none may carry a large dropout parameter. Each carries a low band (0.03), as a
// file with B allele fraction does: with none, the line names no material (R7, see section 4e).
{
  for (const h of [0.002, 0.021, 0.055, 0.099]) {
    const s = inferStage({ ...p(h), hetBand: 0.03 })
    assert.equal(s.stage, 'haploid', `${h} heterozygous must read haploid, got ${s.stage}`)
    assert.ok(s.dropout < 0.05,
      'a genome with no heterozygotes has no heterozygote to drop, so dropout must stay small')
    assert.ok(s.why.includes('one genome'))
  }
  // And the boundary sits in the gap rather than on either population.
  assert.ok(HAPLOID_MAX_HET > 0.10 && HAPLOID_MAX_HET < 0.116)
}

// --- 3. dropout rises monotonically as material gets scarcer --------------------------------------
{
  const stages = [0.168, 0.150, 0.135, 0.116].map((h) => inferStage(p(h)).dropout)
  for (let i = 1; i < stages.length; i += 1) {
    assert.ok(stages[i] > stages[i - 1],
      `dropout must rise as template count falls, got ${stages.join(' ')}`)
  }
}

// --- 4. A FAILED REACTION IS REFUSED FOR WHAT IT IS, NOT FOR ITS CALL RATE ---------------------
//
// An array with no DNA does not stop calling: on this platform it calls 42% to 75% of markers at
// random, so it reads heterozygous and its calls carry no information, and it is refused for that.
// Call rate alone refuses nothing. Where one genome and a heavily dropped-out diploid read alike,
// the alleles against a loaded parent tell them apart.
{
  const random = inferStage({ ...p(0.004, 0.22), information: 0.9 })
  assert.equal(random.stage, 'failed', 'calls that are mostly noise are refused at any heterozygosity')
  assert.equal(random.refusedBy, 'no-genotype-signal')
  assert.ok(!Number.isFinite(random.dropout), 'and carry no usable dropout parameter')
  assert.equal(random.basis, 'none')
  assert.equal(inferStage({ ...p(0.20, 0.50), information: 0.62 }).refusedBy, 'no-genotype-signal')
  // Genuine calls at a low call rate are read.
  assert.equal(inferStage({ ...p(0.004, 0.22), information: 0.04, hetBand: 0.03 }).stage, 'haploid')
  assert.notEqual(inferStage(p(0.30, 0.31)).refusedBy, 'call-floor' as never)
  assert.equal(inferStage(p(NaN)).stage, 'unknown')

  const states = (n: Record<string, number>) => Object.entries(n).flatMap(([s, k]) => Array(k).fill(s))
  // A diploid whose heterozygotes dropped out reads haploid by heterozygosity; its alleles say two.
  const dropped = inferStage({ ...p(0.03, 0.80), copyStates: states({ disomic: 15, 'other-lost': 4, 'parent-lost': 3 }) })
  assert.equal(dropped.ploidy, 'diploid', 'most chromosomes carry a second genome: not haploid')
  assert.notEqual(dropped.stage, 'haploid')
  // A product reads one parent's copy alone; a chaotic genome with one copy of each parent's chromosomes
  // reads neither.
  assert.equal(inferStage({ ...p(0.03, 0.80), copyStates: states({ 'other-lost': 20, 'no-template': 2 }) }).stage, 'haploid')
  assert.equal(allelePloidy(states({ 'other-lost': 7, 'parent-lost': 5, 'no-template': 10 })), undefined)
  assert.equal(allelePloidy(states({ 'other-lost': 9, undecided: 13 })), undefined, 'too few chromosomes state anything')
  // Drop-in hides ploidy from heterozygosity and the band; the alleles still show one genome.
  const dropInHaploid = inferStage({ ...p(0.35, 0.80), dropIn: 0.30, information: 0.10,
    copyStates: states({ 'other-lost': 21, disomic: 1 }) })
  assert.equal(dropInHaploid.stage, 'haploid')
  assert.equal(dropInHaploid.dropInCorrected, 0.30)
  assert.equal(inferStage({ ...p(0.35, 0.80), dropIn: 0.30, information: 0.10 }).ploidy, 'unknown',
    'and without a parent it stays unknown')
  // Under the ceiling, drop-in lifts a haploid past the haploid line; with it removed it is one genome.
  const lifted = { ...p(0.15, 0.78), dropIn: 0.12, information: 0.05 }
  assert.notEqual(inferStage(lifted).stage, 'haploid', 'by heterozygosity alone it reads diploid')
  assert.equal(inferStage({ ...lifted, copyStates: states({ 'other-lost': 21, disomic: 1 }) }).stage, 'haploid')
  // Two copies of one parent's genome read one parent's alleles but diploid heterozygosity: diploid.
  assert.notEqual(inferStage({ ...p(0.16, 0.90), dropIn: 0.02, information: 0.03,
    copyStates: states({ 'other-lost': 22 }) }).stage, 'haploid', 'a uniparental diploid is not haploid')
}

// --- 4a. THE LADDER IS CLOSED AT THE TOP AS WELL AS THE BOTTOM ----------------------------------
//
// Found on real laboratory arrays. The ladder was open above: any value at or over the bulk
// boundary matched bulk, so an array reading 52% heterozygous at a 55% call rate was classified as
// bulk genomic DNA and given a dropout of 0.008, the most confident parameter set here. That is
// the same failure as calling a dead array haploid, at the other end and with worse consequences,
// since every downstream likelihood then treats a mixture as pristine material.
{
  for (const h of [0.30, 0.52, 0.56, 0.90]) {
    const s = inferStage(p(h, 0.55))
    assert.equal(s.stage, 'failed', `${h} heterozygous is not a genome, got ${s.stage}`)
    assert.ok(!Number.isFinite(s.dropout))
    assert.ok(s.why.includes('ceiling'))
  }
  // The ceiling must clear what a real diploid can reach: its own rate plus drop-in at the
  // highest rate measured here, 0.168 + (1 - 0.168) * 0.0525 = 0.212.
  const maxReal = BULK_HETEROZYGOSITY + (1 - BULK_HETEROZYGOSITY) * 0.0525
  assert.ok(MAX_DIPLOID_HET > maxReal,
    `a diploid with maximal drop-in reaches ${maxReal.toFixed(3)} and must not be rejected`)
  assert.equal(inferStage(p(maxReal, 0.95)).stage, 'bulk')
  // And a call rate above the floor does not rescue an impossible heterozygosity.
  assert.equal(inferStage(p(0.52, 0.99)).stage, 'failed')
}

// --- 4b. FIRST polar bodies are not homozygous, and are not treated as error ----------------------
//
// A PB1 carries a dyad, and distal to each crossover its two sister chromatids differ, so about 44%
// of its genome is genuinely heterozygous at an expected h near 0.074. The first version asserted
// all haploid heterozygosity was error, which mis-parameterises exactly this material.
{
  const pb1 = inferStage({ ...p(0.074), hetBand: 0.03 })
  assert.equal(pb1.stage, 'haploid')
  assert.ok(pb1.caveat.includes('FIRST polar body') || pb1.templates.includes('chromatids'),
    'a sample sitting where a PB1 sits must say so rather than calling its heterozygosity error')

  const pb2 = inferStage({ ...p(0.008), hetBand: 0.03 })
  assert.equal(pb2.stage, 'haploid')
  assert.equal(pb2.templates, '1 chromatid', 'a single chromatid is a different object from a dyad')
}

// --- 4c. every shortfall-based call carries its confounds -----------------------------------------
//
// The estimate absorbs consanguinity, LOH, UPD and ancestry, and an East Asian sample against this
// European anchor shifts by enough to change the stage. If that is not stated with the number, the
// number reads as a measurement.
{
  for (const h of [0.168, 0.150, 0.135, 0.116]) {
    const c = inferStage(p(h))
    assert.ok(c.caveat.includes('ancestry'), 'ancestry bias must travel with the estimate')
    assert.ok(c.caveat.includes('replicate'), 'and the better estimator must be named')
  }
}

// --- 4c2. the dropout's basis names the figure that set it ---------------------------------------
//
// The dropout is the larger of the heterozygosity shortfall and the stage's floor. The label beside it
// once said "heterozygosity shortfall" while printing the floor, beside a sentence giving the shortfall.
{
  let floors = 0
  for (const h of [0.168, 0.150, 0.135, 0.116]) {
    const c = inferStage(p(h))
    const implied = Number(/implies ([\d.]+)% dropout/.exec(c.why)![1]) / 100
    if (c.dropout > implied + 0.0005) {
      floors += 1
      assert.equal(c.basis, 'stage-default', 'the floor set the figure, so the basis is the floor')
      assert.ok(c.why.includes("this stage's floor"), 'and the sentence says the floor is the figure used')
    } else assert.equal(c.basis, 'heterozygosity-shortfall')
  }
  assert.ok(floors > 0, 'at least one of these sits under its stage floor')
}

// --- 4d. the replicate estimator inverts correctly, and is a lower bound --------------------------
{
  for (const d of [0.05, 0.199, 0.308]) {
    const phi = (2 * d) / (1 + d)
    assert.ok(Math.abs(dropoutFromReplicates(phi) - d) < 1e-9,
      `phi = 2d/(1+d) must invert to d, failed at ${d}`)
  }
  // Correlated failure lowers the discordant fraction, so the recovered value must fall too:
  // the estimator is a lower bound rather than unbiased.
  const d = 0.199
  const phiIdeal = (2 * d) / (1 + d)
  const pBoth = d * d + 0.25 * d * (1 - d)
  const pOne = 2 * (d - pBoth)
  const phiCorr = pOne / (pOne + (1 - 2 * d + pBoth))
  assert.ok(dropoutFromReplicates(phiCorr) < dropoutFromReplicates(phiIdeal),
    'shared failures must make the estimate an underestimate, not an overestimate')
}

// --- 4e. the BAF band vetoes a haploid call, and only vetoes ------------------------------------
//
// Intensity sees a heterozygous locus whether or not the caller dropped it, so a band at the
// diploid line means two genomes however few heterozygotes survived. The converse does NOT hold on
// amplified material: 91 of 120 measured non-haploid arrays fall inside the haploid band range,
// so a low band must not be allowed to confirm one genome.
{
  const h = 0.04
  // With no B allele fraction neither veto can be read, so the line names no material (R7).
  const unread = inferStage({ hetRate: h, callRate: 0.95 })
  assert.equal(unread.stage, 'unknown', 'without band evidence no haploid reading')
  assert.equal(unread.caveat, NO_ALLELE_FRACTION)

  const vetoed = inferStage({ hetRate: h, callRate: 0.95, hetBand: 0.22 })
  assert.notEqual(vetoed.stage, 'haploid', 'a diploid-range BAF band must veto the haploid call')
  assert.ok(vetoed.dropout > 0.5, 'and the sample it produces instead is barely powered')
  assert.ok(vetoed.why.includes('one template'))

  // A low band is uninformative on WGA material, so it changes nothing in the other direction.
  assert.equal(inferStage({ hetRate: h, callRate: 0.95, hetBand: 0.03 }).stage, 'haploid')
  assert.equal(inferStage({ hetRate: h, callRate: 0.95, hetBand: NaN }).stage, 'unknown')

  // The veto never reclassifies material that was already diploid by heterozygosity.
  assert.equal(inferStage({ hetRate: 0.150, callRate: 0.95, hetBand: 0.30 }).stage, 'trophectoderm')
  // Noise still outranks it: calls that are mostly random are refused, not rescued by their band.
  assert.equal(inferStage({ hetRate: h, callRate: 0.22, hetBand: 0.30, information: 0.9 }).stage, 'failed')
  // And a low call rate of genuine calls is read like any other, band veto included.
  assert.notEqual(inferStage({ hetRate: h, callRate: 0.22, hetBand: 0.30, information: 0.04 }).stage, 'haploid')
  assert.ok(BAND_DIPLOID_CERTAIN >= 0.15)
}

// --- 5. an unusually clean array of a lossy stage is not credited with bulk amplification ---------
//
// The floor exists so that one good blastomere does not get a bulk dropout parameter and with it a
// confidence its template count cannot support.
{
  const s = inferStage(p(0.120))
  assert.equal(s.stage, 'blastomere')
  assert.ok(s.dropout > 0.15, `a blastomere must not be credited with bulk dropout, got ${s.dropout}`)
}

// --- 6. the marker floor varies by stage, which was the point ------------------------------------
{
  assert.equal(inferStage(p(0.168)).markerFloor, 100, 'bulk needs fewer markers')
  assert.equal(inferStage(p(0.116)).markerFloor, 200, 'a blastomere needs more')
  assert.ok(inferStage(p(0.150)).markerFloor < inferStage(p(0.116)).markerFloor)
}

// --- 7. template counts are reported, since they are the reason for the rest ----------------------
{
  assert.ok(inferStage(p(0.168)).templates.includes('10^6'))
  assert.equal(inferStage(p(0.116)).templates, '2')
  assert.equal(inferStage({ ...p(0.021), hetBand: 0.03 }).templates, '1 chromatid',
    'a PB2, pronucleus or sperm is one chromatid, not loosely one genome')
}

// --- 8. locus formatting is the conventional one --------------------------------------------------
{
  assert.equal(locus('6', 39302, 294904), 'chr6:39,302-294,904')
  assert.equal(locus('X', 1_000_000, 2_500_000), 'chrX:1,000,000-2,500,000')
  // Fractional base positions cannot exist; they must not reach the string.
  assert.equal(locus('1', 100.6, 200.2), 'chr1:101-200')
}

// --- 9. the bulk figure is the one every shortfall is measured against ----------------------------
{
  assert.equal(BULK_HETEROZYGOSITY, 0.168)
  const s = inferStage(p(BULK_HETEROZYGOSITY))
  assert.ok(s.dropout < 0.03, 'a sample at the bulk rate has essentially no dropout')
}

// --- THE STAGE LADDER NEEDS BOTH AXES, NOT JUST HETEROZYGOSITY -----------------------------------
//
// Heterozygosity says how many heterozygotes SURVIVED, which tracks template count. BAF spread at
// heterozygous calls says how far the survivors SCATTERED, which tracks amplification. Every
// constant keyed to stage encodes the second: drift alone spans 0.0011 to 0.0193 across these
// classes. Measured over 877 arrays, the ladder on heterozygosity alone put 176 amplified arrays
// on the BULK rung, median scatter 0.232 against unamplified DNA's 0.088, and handed them the
// tightest drift constant in the module. Adding the second axis leaves 18 on that rung at 0.0772.
{
  // Bulk-level heterozygosity. Without the spread, this is bulk, as it always was.
  const noSd = inferStage({ hetRate: 0.168, callRate: 0.97 })
  assert.equal(noSd.stage, 'bulk', 'absent a spread the ladder behaves exactly as before')

  // Same heterozygosity, unamplified scatter: still bulk.
  const clean = inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.088 })
  assert.equal(clean.stage, 'bulk', 'genuine genomic DNA keeps the rung it earned')

  // Same heterozygosity, AMPLIFIED scatter: demoted, not rejected.
  const amp = inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.232 })
  assert.notEqual(amp.stage, 'bulk',
    'an array scattering like amplified material must not be handed the bulk parameter set on the '
    + 'strength of having retained its heterozygotes')
  assert.equal(amp.stage, 'trophectoderm',
    'and it is DEMOTED by heterozygosity rather than discarded: this one kept the most template, '
    + 'so it lands on the highest amplified rung')

  // The boundary itself, and that it is the one already carried for excluding an array outright.
  assert.equal(BULK_MAX_BAF_SD, 0.11)
  assert.equal(inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.109 }).stage, 'bulk')
  assert.notEqual(inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.111 }).stage, 'bulk')

  // It is a dial, and it moves the answer.
  assert.equal(inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.232 },
    { bulkMaxBafSd: 0.5 }).stage, 'bulk', 'a loosened dial restores the old behaviour')

  // THE EXPLANATION MUST BE THE REASON THE RUNG WAS REACHED, not a reason that argued against it.
  // Before this, a demoted sample was told "17.2% heterozygous ... which is where trophectoderm
  // material sits", crediting heterozygosity for a rung heterozygosity had said bulk about. That is
  // a plausible wrong answer, which is the thing this project treats as worse than an error.
  assert.ok(amp.why.includes('would have read as bulk'),
    `a demoted sample must say what it would otherwise have been: ${amp.why}`)
  assert.ok(amp.why.includes('spreads by'), 'and the measurement that demoted it')
  assert.ok(amp.why.includes('placed at trophectoderm by its heterozygosity instead'),
    'and how the new rung was chosen')
  assert.ok(!clean.why.includes('would have read as'),
    'a sample that was never demoted must not carry demotion language')

  // THE SECOND AXIS TOUCHES ONLY THE TOP RUNG. A blastomere is already placed by heterozygosity
  // and amplified scatter is expected there, so nothing below bulk may move.
  for (const h of [0.150, 0.130, 0.110]) {
    const before = inferStage({ hetRate: h, callRate: 0.9 }).stage
    const after = inferStage({ hetRate: h, callRate: 0.9, hetBafSd: 0.25 }).stage
    assert.equal(before, after, `the ${before} rung must not move: it never claimed to be unamplified`)
  }
}

// --- THE RUN PANEL SHOWS BOTH AXES, AND CANNOT DISAGREE WITH THE CALL ----------------------------
//
// The stage sets the drift floor, the variance inflation, the detection floors and the dropout that
// parameterises every directional call below it, across a seventeen-fold range. A reader who cannot
// see which stage was inferred cannot judge any number underneath it, so it is the first thing in
// a run rather than a line in a log.
{
  const amp = inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.232 })
  const f = stageFacts(amp, { hetRate: 0.168, hetBafSd: 0.232 })
  assert.equal(f.stage, 'trophectoderm')
  assert.equal(f.hetRate, 0.168, 'the survived axis')
  assert.equal(f.hetBafSd, 0.232, 'and the scattered axis, separately')
  assert.equal(f.amplified, true)
  assert.equal(f.demotedFromBulk, true, 'the panel must say when heterozygosity was overruled')

  const clean = inferStage({ hetRate: 0.168, callRate: 0.97, hetBafSd: 0.088 })
  const g = stageFacts(clean, { hetRate: 0.168, hetBafSd: 0.088 })
  assert.equal(g.stage, 'bulk')
  assert.equal(g.amplified, false)
  assert.equal(g.demotedFromBulk, false)
  assert.ok(amplificationWord(g).includes('unamplified'))
  assert.ok(amplificationWord(f).includes('amplified'))

  // DEMOTION IS READ FROM THE CALL'S OWN REASON, not recomputed, so the panel and the call cannot
  // drift apart and tell a reader two different stories about the same sample.
  assert.equal(f.demotedFromBulk, amp.why.includes('would have read as bulk'))

  // A file with no allele fractions must say the axis is absent rather than imply unamplified,
  // since an absent measurement and a low one lead to opposite conclusions.
  const blind = stageFacts(inferStage({ hetRate: 0.168, callRate: 0.97 }), { hetRate: 0.168 })
  assert.equal(blind.amplified, null)
  assert.ok(Number.isNaN(blind.hetBafSd))
  assert.ok(amplificationWord(blind).includes('not measured'))
}

// --- A LOCALISED EXCESS IS A GENOME; A UNIFORM ONE IS NOT -------------------------------------
//
// MAX_DIPLOID_HET refuses an array above the ceiling a single diploid can reach, and its caveat
// says the causes are not separable from each other. They are separable by SHAPE. A genome with
// chromosomes at the wrong copy number is elevated on those and normal on the rest; a mixture of
// two people, a contaminated reaction and a destroyed array are elevated everywhere, because two
// genomes differ at every marker. The figures below are the measured ones from GSE148488.
{
  // `callRate` defaults to 1, so a chromosome is fully genotyped unless a test says otherwise.
  const chroms = (rates: number[], callRate = 1) => new Map(
    rates.map((r, i) => [String(i + 1), {
      markers: 10_000, called: Math.round(callRate * 10_000),
      het: Math.round(r * callRate * 10_000),
    }]),
  )
  // Fewer than five measurable autosomes is a refusal to report a spread, not a spread of zero.
  assert.ok(Number.isNaN(hetSpread(chroms([0.1, 0.1, 0.1, 0.1]))))
  assert.ok(Number.isNaN(hetSpread(new Map([['1', { markers: 10_000, called: 10, het: 1 }]]))),
    'a chromosome under the call floor does not count toward the five')

  // A CHROMOSOME WHOSE CALL RATE HAS COLLAPSED IS NOT IN THE STATISTIC. It has lost its
  // heterozygotes to dropout rather than to hemizygosity, and letting it in is what lets
  // amplification failure read as a genome with chromosomes at one copy.
  const halfDropped = new Map([
    ...chroms(Array.from({ length: 11 }, () => 0.168)),
    ...[...chroms(Array.from({ length: 11 }, () => 0.002), 0.30)]
      .map(([c, v]) => [String(Number(c) + 11), v] as [string, typeof v]),
  ])
  assert.ok(hetSpread(halfDropped) < HET_SPREAD_LOCALISED,
    'eleven collapsed chromosomes must not read as eleven hemizygous ones')
  // The same eleven at a NORMAL call rate are hemizygous, and must read as localised.
  const halfHemizygous = new Map([
    ...chroms(Array.from({ length: 11 }, () => 0.168)),
    ...[...chroms(Array.from({ length: 11 }, () => 0.002))]
      .map(([c, v]) => [String(Number(c) + 11), v] as [string, typeof v]),
  ])
  assert.ok(hetSpread(halfHemizygous) >= HET_SPREAD_LOCALISED,
    String(hetSpread(halfHemizygous)))

  // AND THE THRESHOLD IS UNREACHABLE BY ELEVATION, which is the correction this block records.
  // Elevating any number of chromosomes by 2x, which is more than a copy number can do, cannot
  // cross it; collapsing five of twenty-two does.
  for (const k of [1, 3, 5, 8, 11, 16]) {
    const lifted = Array.from({ length: 22 }, (_, i) => (i < k ? 0.336 : 0.168))
    assert.ok(hetSpread(chroms(lifted)) < HET_SPREAD_LOCALISED,
      `2x on ${k} chromosomes reads ${hetSpread(chroms(lifted)).toFixed(3)}`)
  }
  const collapsed5 = Array.from({ length: 22 }, (_, i) => (i < 5 ? 0.002 : 0.168))
  assert.ok(hetSpread(chroms(collapsed5)) >= HET_SPREAD_LOCALISED,
    `collapse on 5 reads ${hetSpread(chroms(collapsed5)).toFixed(3)}`)

  // Uniform: every chromosome at the same elevated rate. This is the mixture signature, and the
  // two measured cells with the highest heterozygosity read 0.014 and 0.028.
  assert.ok(hetSpread(chroms(Array.from({ length: 22 }, () => 0.62))) < HET_SPREAD_LOCALISED)

  // AND THE THRESHOLD SITS IN A MEASURED GAP, three times above the highest uniform cell and
  // below the lowest localised one. Pinned so it cannot drift without this check failing.
  assert.equal(HET_SPREAD_LOCALISED, 0.50)
  assert.ok(0.155 < HET_SPREAD_LOCALISED && HET_SPREAD_LOCALISED < 0.689,
    'the value must stay inside the gap the corpus measured')
}

console.log('stage.check.ts: all assertions passed, including quality gated before ploidy, '
  + 'first polar bodies not treated as error, and confounds travelling with every estimate')


// --- THE STAGE TABLE FOLLOWS THE PANEL IT IS GIVEN ------------------------------------------------
//
// Every boundary in the table is a heterozygosity, which is a property of which markers a panel
// carries. Bulk arrays of this corpus run 0.141 to 0.170 on Axiom, 0.201 to 0.308 on Affymetrix
// 250K Nsp and 0.301 to 0.316 on Illumina CytoSNP-12, so an Axiom-derived ceiling refuses an
// undamaged bulk array on either of the other two.
{
  const { panelScale, PANEL_SCALE_MAX } = await import('./stage.ts')
  const bulkOnRichPanel = { hetRate: 0.3075, callRate: 0.969 }
  assert.equal(inferStage(bulkOnRichPanel).stage, 'failed',
    'unanchored, the ceiling refuses a normal bulk array on a richer panel: the defect itself')
  assert.equal(inferStage(bulkOnRichPanel, { panelHeterozygosity: 0.2485 }).stage, 'bulk',
    'anchored to the panel its parent is on, the same array is bulk')

  // THE RUNGS DO NOT MOVE WITH THE PANEL. Scaling them put a bulk array onto an amplified rung,
  // where the relationship verdict is withheld, and the tool stopped warning that an array was in
  // its own parental slot. Whatever the panel, a sample at bulk heterozygosity reads as bulk.
  assert.equal(inferStage({ hetRate: 0.20, callRate: 0.95 }, { panelHeterozygosity: 0.31 }).stage,
    'bulk', 'a rich panel must not demote a bulk array to an amplified rung')
  assert.equal(inferStage({ hetRate: 0.1157, callRate: 0.42 }, { panelHeterozygosity: 0.2008 }).stage,
    inferStage({ hetRate: 0.1157, callRate: 0.42 }).stage,
    'the rung a sample lands on is the same with or without a panel anchor')

  // SCALED UP ONLY. A parent's own dropout depresses its heterozygosity and says nothing about the
  // panel, and one bad parental array reads high, so the ratio is floored at one and capped.
  assert.equal(panelScale(0.05), 1)
  assert.equal(panelScale(undefined), 1)
  assert.ok(panelScale(0.31) > 1.8 && panelScale(0.31) <= PANEL_SCALE_MAX)
  assert.equal(panelScale(10), PANEL_SCALE_MAX)

  // AND AN ARRAY HAS TO BE IN A STATE TO ANCHOR ANYTHING. Bulk arrays across the panels measured
  // here call 0.81 to 0.99; the arrays that wrongly inflated the anchor, by being dropped into
  // their own parental slot, called 0.53 to 0.59.
  const { PANEL_ANCHOR_CALL_RATE } = await import('./stage.ts')
  assert.ok(PANEL_ANCHOR_CALL_RATE > 0.59 && PANEL_ANCHOR_CALL_RATE <= 0.81)

  // An explicit threshold from a caller is honoured as given rather than scaled underneath it.
  assert.equal(inferStage(bulkOnRichPanel, { panelHeterozygosity: 0.31, maxDiploidHet: 0.25 }).stage,
    'failed')

  // What must keep failing still fails on any panel.
  assert.equal(inferStage({ hetRate: 0.60, callRate: 0.95 }, { panelHeterozygosity: 0.31 }).stage,
    'failed', 'a 60% heterozygous array is not a genome on any panel')
  assert.equal(inferStage({ hetRate: 0.20, callRate: 0.30, information: 0.9 }, { panelHeterozygosity: 0.31 }).stage,
    'failed', 'calls that are mostly noise are refused on any panel')
}

// PLOIDY IS A DIFFERENT QUESTION FROM MATERIAL, and until this it had no answer. `stage` says what
// kind of sample an array is, so a diploid cell came back 'trophectoderm' and nothing anywhere said
// it carried two genomes. These pin the word to each case inferStage already distinguishes.
{
  const call = (hetRate: number, callRate = 0.95) =>
    inferStage({ hetRate, callRate } as never)

  assert.equal(call(0.168).ploidy, 'diploid',
    'bulk diploid heterozygosity is a diploid, and must say so rather than only naming the material')
  assert.equal(call(0.13).ploidy, 'diploid', 'an amplified diploid is still a diploid')
  assert.equal(inferStage({ hetRate: 0.02, callRate: 0.95, hetBand: 0.03 }).ploidy, 'haploid', 'one chromatid carries one genome')
  assert.equal(inferStage({ hetRate: 0.074, callRate: 0.95, hetBand: 0.03 }).ploidy, 'haploid',
    'a first polar body is a dyad and still one genome, however heterozygous it reads')
  assert.equal(call(0.40).ploidy, 'not one genome',
    'over the diploid ceiling is two people or a contaminated reaction, not a ploidy')
  assert.equal(inferStage({ hetRate: 0.15, callRate: 0.2, information: 0.9 }).ploidy, 'unknown',
    'calls that are mostly noise say nothing about how many genomes were there')
  assert.equal(call(0.15, 0.2).ploidy, 'diploid',
    'a low call rate of genuine calls at diploid heterozygosity is a diploid read sparsely')
  assert.equal(call(NaN).ploidy, 'unknown', 'no profile, no ploidy')

  // A declared stage carries the same answer as an inferred one of the same name.
  assert.equal(stageDefaults('trophectoderm').ploidy, 'diploid')
  assert.equal(stageDefaults('haploid').ploidy, 'haploid')

  // The one that matters to a reader: every stage that names real diploid material says diploid.
  for (const s of ['bulk', 'trophectoderm', 'single-cell', 'blastomere'] as const) {
    assert.equal(stageDefaults(s).ploidy, 'diploid', `${s} is diploid material`)
  }
}

console.log('stage.check.ts: ploidy is reported separately from the material')

// ---------------------------------------------------------------- OVER THE CEILING, THE ANSWER KEYS SAY WHY
//
// Three physical causes put an array over the ceiling, and the panel answer keys separate them. Each
// case below is one of them, and the last pins that nothing changes where the keys are absent or the
// array was never over the ceiling.
{
  const over = { hetRate: 0.32, callRate: 0.75 }

  // Calls at chance: refused, under its real cause.
  const noise = inferStage({ ...over, dropIn: 0.27, information: 1.1 })
  assert.equal(noise.stage, 'failed')
  assert.equal(noise.refusedBy, 'no-genotype-signal')

  // Still too heterozygous once drop-in is removed: a second genome, refused.
  const two = inferStage({ hetRate: 0.45, callRate: 0.75, dropIn: 0.05, information: 0.1 })
  assert.equal(two.stage, 'failed')
  assert.equal(two.refusedBy, 'second-genome')
  assert.equal(two.ploidy, 'not one genome')

  // Excess drop-in: one genome, staged, with the drop-in stated, and NOT put on the haploid rung,
  // because drop-in corrected heterozygosity does not separate one copy from two on this material.
  const one = inferStage({ ...over, dropIn: 0.27, information: 0.1 })
  assert.notEqual(one.stage, 'failed', `one genome with drop-in is staged. Got ${one.why}`)
  assert.notEqual(one.stage, 'haploid')
  assert.equal(one.dropInCorrected, 0.27)
  assert.equal(one.ploidy, 'unknown', 'how many copies is not separable once heavy drop-in is removed')
  assert.ok(/drop-in/.test(one.why), `and the reason names it: ${one.why}`)

  // AND THE BAF BAND DOES NOT RESCUE IT. Drop-in fills the band as it inflates heterozygosity: two
  // haploid pronuclei of GSE148488 read it as diploid at drop-in of 0.30 and 0.43. So a corrected
  // array is unknown in ploidy however its band reads, rather than wrongly called two copies.
  const banded = inferStage({ ...over, hetBand: 0.5, dropIn: 0.27, information: 0.1 })
  assert.equal(banded.ploidy, 'unknown', 'a band filled by drop-in is not evidence of two copies')
  assert.equal(banded.dropInCorrected, 0.27)
  // While on an array that needed no correction the band still decides, as it always has.
  assert.equal(inferStage({ hetRate: 0.09, callRate: 0.8, hetBand: 0.5 }).ploidy, 'diploid')

  // NOTHING ELSE MOVES. Without the keys the ceiling behaves as it always has, and an array under
  // the ceiling is staged identically with or without them.
  const bare = inferStage(over)
  assert.equal(bare.stage, 'failed')
  assert.equal(bare.refusedBy, 'heterozygosity-ceiling')
  for (const p of [{ hetRate: 0.14, callRate: 0.85 }, { hetRate: 0.08, callRate: 0.84 },
    { hetRate: 0.20, callRate: 0.60 }]) {
    const a = inferStage(p)
    const b = inferStage({ ...p, dropIn: 0.27, information: 0.1 })
    assert.deepEqual(b, a, `an array under the ceiling is staged the same with the keys: ${JSON.stringify(p)}`)
  }
}

// --- a chip with no haploid material: under its diploid floor is not called haploid -----------
{
  const c = cytoSnp12(new Map())
  useChip(c)
  try {
    const floor = c.HAPLOID_MAX_HET
    const under = inferStage(p(floor - 0.005, 0.5))
    assert.equal(under.stage, 'unknown')
    assert.match(under.why, /under every diploid cell measured on this chip/)
    assert.match(under.why, /a haploid reading is not validated on this chip/)
    const at = inferStage(p(floor, 0.5))
    assert.ok(at.stage === 'blastomere' && at.ploidy !== 'haploid', 'the lowest diploid cell reads diploid')
    assert.equal(inferStage(p(c.BULK_HETEROZYGOSITY, 0.9)).stage, 'bulk')
  } finally { useChip(AXIOM) }
}

console.log('stage.check.ts: over the ceiling, noise, a second genome and drop-in are told apart')
