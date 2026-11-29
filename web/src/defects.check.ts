// Self-check for the defect display mapping. Run: node src/defects.check.ts
//
// This file exists because of what the module it tests can get wrong. Showing a confident parent
// for a region that never had one, or naming the WRONG parent, is the most damaging thing this UI
// can do: the reader cannot tell a mislabelled call from a correct one by looking at it.
//
//   THE LOADED PARENT IS NOT ALWAYS THE FATHER. A single-parent verdict says whose copy is
//   missing relative to whoever was loaded. Reading 'known-parent-lost' as paternal is only
//   correct when the loaded parent WAS the father, and the display was doing exactly that.
//
//   TWO PARENTS OUTRANK ONE. Where dosage from both parents already named a side, a single-parent
//   call must not overwrite it; it fills a gap rather than competing.
import assert from 'node:assert/strict'
import {
  defectsFrom, headline, findingToDefect, originBlockedByClass, KIND_WORD, withMechanism,
} from './defects.ts'
import type { Segment } from './segments.ts'
import type { GainAnnotation } from './parentage.ts'
import type { StageCall } from './stage.ts'

const seg = (chrom: string, startBp: number, endBp: number): Segment => ({
  chrom,
  startBp,
  endBp,
  kind: 'copy-loss',
  markers: 900,
  rate: 0.42,
  refined: false,
} as unknown as Segment)

// The key both sides join on. Written the way the pipeline writes it, so a change to that format
// breaks this test rather than silently unjoining the two halves of the display.
const whereOf = (s: Segment, start: number, end: number) =>
  `chr${s.chrom} ${(start / 1e6).toFixed(1)}-${(end / 1e6).toFixed(1)}Mb`

const one = (where: string, verdict: string) => ({
  where, verdict, posterior: 0.994, markers: 1_420, exclusive: 5_130, why: 'test',
})

// --- 1. a single-parent verdict is read against the parent that was actually loaded ------------
{
  const s = seg('21', 14_300_000, 46_700_000)
  const w = whereOf(s, 14_300_000, 46_700_000)

  const father = defectsFrom([s], [], [], [one(w, 'known-parent-lost')], 'paternal')
  assert.equal(father[0].origin, 'paternal', 'the loaded father lost his copy')

  // The same verdict with the MOTHER loaded is the opposite answer. This parameter was always
  // here and always correct; the caller passed the literal 'paternal' to it, because the result
  // did not carry its own role and so there was nothing truthful to pass. The result carries it
  // now, and this asserts the direction the caller depends on.
  const mother = defectsFrom([s], [], [], [one(w, 'known-parent-lost')], 'maternal')
  assert.equal(mother[0].origin, 'maternal', 'the loaded mother lost hers; it is not paternal')

  // And 'other-parent-lost' names the parent who was NOT loaded, in both directions.
  assert.equal(defectsFrom([s], [], [], [one(w, 'other-parent-lost')], 'paternal')[0].origin,
    'maternal')
  assert.equal(defectsFrom([s], [], [], [one(w, 'other-parent-lost')], 'maternal')[0].origin,
    'paternal')

  // A verdict that named nobody must not name anybody.
  for (const v of ['both-present', 'refused']) {
    const d = defectsFrom([s], [], [], [one(w, v)], 'paternal')[0]
    assert.equal(d.origin, 'unclear', `${v} is not a parent`)
    assert.equal(d.basis, undefined, 'and carries no basis, since nothing was established')
  }
}

// --- 2. two-parent dosage is not overwritten by a single-parent call ---------------------------
{
  const s = seg('16', 1_000_000, 9_000_000)
  const w = whereOf(s, 1_000_000, 9_000_000)
  const ann = { where: w, origin: 'maternal copy missing', why: 'from dosage', called: true }

  const d = defectsFrom([s], [], [ann as unknown as GainAnnotation],
    [one(w, 'known-parent-lost')], 'paternal')[0]
  assert.equal(d.origin, 'maternal', 'both parents outrank one; the single-parent call must yield')
  assert.equal(d.basis, 'two-parent')
}

// --- 3. a run with no parental genotype still reports the position ------------------------------
//
// The coordinates come from intensity and owe nothing to a parent, so withholding them because
// origin is unknown would hide a real finding behind a missing field.
{
  const s = seg('6', 39_302, 294_904)
  const d = defectsFrom([s], [], [], [], 'paternal')[0]
  assert.equal(d.origin, 'unclear')
  assert.equal(d.locus, 'chr6:39,302-294,904', 'position is unconditional and conventionally written')
  assert.ok(d.why.includes('not determined'))
  assert.equal(d.exclusive, undefined, 'and no evidence count is invented for it')
}

// --- 4. the Mendelian evidence reaches the display ----------------------------------------------
//
// The exclusive-marker count is the one number on a single-parent run that a reader can check
// without trusting the model: dropout removes alleles and cannot invent one. It was being
// computed and discarded.
{
  const s = seg('21', 14_300_000, 46_700_000)
  const w = whereOf(s, 14_300_000, 46_700_000)
  const d = defectsFrom([s], [], [], [one(w, 'known-parent-lost')], 'paternal')[0]
  assert.equal(d.exclusive, 5_130)
  assert.equal(d.informative, 1_420)
  assert.equal(d.posterior, 0.994)
  assert.equal(d.basis, 'one-parent')
}

// --- 4b. dosage fills what genotypes cannot reach, and never overrides them ----------------------
//
// The two channels answer the same question from different measurements and are not
// interchangeable. A whole chromosome is detected by its genotype call rate collapsing, so on
// those events the genotype channel has no evidence left and dosage is the only one that can
// speak. Where genotypes DID answer, dosage must not change it.
{
  const s = seg('21', 10_873_592, 48_088_571)
  const w = whereOf(s, 10_873_592, 48_088_571)
  const dose = [{ where: 'chr21', verdict: 'loaded-parent', shift: 0.118, z: 6.4,
    impliedF: 0.382, window: 9_100, why: 'from dosage',
    confidence: 0.9961, band: 'A', limitedBy: 'none' }]

  // Genotypes silent: dosage answers, and says so.
  const filled = defectsFrom([s], [], [], [], 'paternal', undefined, dose)[0]
  assert.equal(filled.origin, 'paternal')
  assert.equal(filled.basis, 'dosage')
  assert.equal(filled.channel, 'dosage')
  assert.equal(filled.z, 6.4)
  assert.equal(filled.impliedF, 0.382)
  assert.equal(filled.shift, 0.118)
  // The calibrated number and its band travel with the call, because a parent without a
  // confidence is the thing this tool must never show.
  assert.equal(filled.confidence, 0.9961)
  assert.equal(filled.band, 'A')

  // The two channels do NOT share a vocabulary, and that is deliberate rather than an oversight.
  // 'loaded-parent' is the dosage channel's; the obligate-het channel keeps 'known-parent-lost'
  // because a missing haplotype really is missing there, whereas a dosage sign inverts under a
  // gain. A dosage call still carrying the old word must not be read as an answer.
  const stale = defectsFrom([s], [], [], [], 'paternal', undefined,
    [{ ...dose[0], verdict: 'known-parent-lost' }])[0]
  assert.equal(stale.origin, 'unclear',
    'a dosage verdict in the retired vocabulary must not be silently honoured')

  // Genotypes answered: dosage must not touch it.
  const geno = defectsFrom([s], [], [], [one(w, 'other-parent-lost')], 'paternal', undefined, dose)[0]
  assert.equal(geno.origin, 'maternal', 'the genotype answer stands')
  assert.equal(geno.basis, 'one-parent')
  assert.equal(geno.channel, 'genotype')

  // The loaded parent decides the direction here too.
  assert.equal(defectsFrom([s], [], [], [], 'maternal', undefined, dose)[0].origin, 'maternal')

  // Every verdict short of naming a parent names nobody. 'imbalance-unassigned' is the important
  // one: an event IS present and the class is deliberately withheld, so it must not leak a parent.
  for (const v of ['imbalance-unassigned', 'no-imbalance', 'not-evaluable', 'array-excluded']) {
    const r = defectsFrom([s], [], [], [], 'paternal', undefined,
      [{ ...dose[0], verdict: v }])[0]
    assert.equal(r.origin, 'unclear', `${v} must not name a parent`)
    assert.equal(r.basis, undefined)
  }
}

// --- 5. the material is carried with the call, including when it is not usable ------------------
{
  const s = seg('21', 14_300_000, 46_700_000)
  const stage = {
    stage: 'blastomere', dropout: 0.308, basis: 'heterozygosity-shortfall',
    templates: '2', markerFloor: 200, caveat: 'c', why: 'w',
  } as StageCall
  const d = defectsFrom([s], [], [], [], 'paternal', stage)[0]
  assert.equal(d.stage, 'blastomere')
  assert.equal(d.dropout, 0.308)
  assert.equal(d.dropoutBasis, 'heterozygosity-shortfall')

  // A failed array has no dropout figure. It must arrive as absent rather than as NaN, which
  // renders as "NaN" in a chip and reads to a reader as a measurement that came out strange.
  const dead = { ...stage, stage: 'failed', dropout: NaN, basis: 'none' } as StageCall
  const f = defectsFrom([s], [], [], [], 'paternal', dead)[0]
  assert.equal(f.stage, 'failed')
  assert.equal(f.dropout, undefined)
  assert.equal(f.dropoutBasis, undefined)
}

// --- EVERY NAMED PARENT CARRIES A NUMBER, WHICHEVER CHANNEL NAMED IT ------------------------------
//
// This is the invariant the whole confidence rework exists for, and it was violated for a release:
// the DOSAGE channel emitted a band while the two genotype channels emitted a bare parent name. A
// reader comparing rows saw the weakest evidence carrying the only number, which reads as the
// opposite of the truth. If a channel can name a parent, it must be able to say how sure it is.
{
  const s = seg('7', 1_000_000, 9_000_000)
  const w = whereOf(s, 1_000_000, 9_000_000)

  // two-parent channel
  const ann = [{ where: w, kind: 'segment' as const, origin: 'maternal', why: 'two-parent',
    called: true, confidence: 0.9993, band: 'A' }]
  const twoParent = defectsFrom([s], ann, [], [], 'paternal')[0]
  assert.equal(twoParent.origin, 'maternal')
  assert.equal(twoParent.confidence, 0.9993, 'the two-parent channel must supply its own number')
  assert.equal(twoParent.band, 'A', 'and it is the only channel allowed to reach the top band')

  // obligate-het one-parent channel, which is capped at B by construction
  const onep = defectsFrom([s], [], [], [{ where: w, verdict: 'known-parent-lost',
    posterior: 0.9992, markers: 4200, exclusive: 610, why: 'genotype', band: 'B' }], 'paternal')[0]
  assert.equal(onep.origin, 'paternal')
  assert.equal(onep.confidence, 0.9992)
  assert.equal(onep.band, 'B',
    'the obligate-het channel must never present as band A: its failure mode is dropout, which is '
    + 'the same event as the observation')

  // AND THE INVARIANT ITSELF: a named parent with no number must not be constructible from any
  // channel that supplies one.
  for (const d of [twoParent, onep]) {
    assert.ok(d.origin === 'unclear' || Number.isFinite(d.confidence),
      `${d.basis} named ${d.origin} with no confidence attached`)
    assert.ok(d.origin === 'unclear' || d.band, `${d.basis} named a parent with no band`)
  }

  // An unnamed origin carries no number either, rather than a fabricated 0.5.
  const none = defectsFrom([s], [], [], [], 'paternal')[0]
  assert.equal(none.origin, 'unclear')
  assert.equal(none.confidence, undefined, 'no origin means no confidence, not a coin flip')
}

// --- THE TAXONOMY'S FINDINGS ENTER THE SAME LIST, WITH THE SAME SHAPE -----------------------------
//
// There must be no second display. A copy-neutral event, an isodisomy and a deletion are different
// measurements of the same kind of thing, and a reader compares them against each other. Giving the
// new classes their own panel would reproduce the defect this release exists to fix, where the
// strongest evidence carried the least visible confidence because it lived somewhere else.
{
  const f = { cls: 'cnn-loh' as const, chrom: '7', startBp: 1_000_000, endBp: 14_000_000,
    wholeChromosome: false, evidence: 'heterozygosity 2.1% against 17.0%', flag: 'dropout floor' }
  const d = findingToDefect(f)
  assert.equal(d.kind, 'cnn-loh')
  assert.equal(d.chrom, '7')
  assert.ok(d.locus.includes('chr7'), 'it must carry a genome-browser locus like any other defect')
  assert.ok(d.why.includes('heterozygosity'))
  assert.ok(d.why.includes('Dropout floor'), 'the caveat travels with the finding, as its own sentence')
  assert.equal(d.basis, undefined,
    'no channel has scored an origin yet, and an absent basis must not imply one declined')

  // A SCORED FINDING GETS THE SAME TREATMENT AS ANY OTHER EVENT. Same channel, same band, same
  // confidence, so a reader comparing a copy-neutral row against a deletion row is comparing like
  // with like rather than two different kinds of number.
  const scored = findingToDefect(f, undefined, {
    verdict: 'other-parent', shift: 0.09, z: 5.1, impliedF: 0.31, why: 'from dosage',
    confidence: 0.9964, band: 'A', limitedBy: 'none',
  }, 'paternal')
  assert.equal(scored.origin, 'maternal', "'other-parent' against a paternal load is maternal")
  assert.equal(scored.basis, 'dosage')
  assert.equal(scored.confidence, 0.9964)
  assert.equal(scored.band, 'A')
  assert.equal(scored.impliedF, 0.31)
  assert.ok(scored.why.includes('From dosage'), 'the scorer\'s reasoning joins the evidence, as its own sentence')

  // And the same call against a maternal load names the father.
  assert.equal(findingToDefect(f, undefined, {
    verdict: 'other-parent', shift: 0.09, z: 5.1, impliedF: 0.31, why: 'x',
  }, 'maternal').origin, 'paternal')

  // A BLOCKED CLASS IGNORES A SCORED CALL rather than trusting it. Nothing should be scoring a
  // triploidy, so a call arriving on one is a caller error and not evidence.
  const blocked = findingToDefect({ cls: 'triploidy', chrom: 'genome', startBp: 0, endBp: 0,
    wholeChromosome: true, evidence: 'thirds occupied', originBlocked: 'no parent from bands' },
  undefined, { verdict: 'other-parent', shift: 0.2, z: 9, impliedF: 0.6, why: 'nonsense',
    confidence: 0.999, band: 'A' })
  assert.equal(blocked.origin, 'unclear',
    'a class with no parental origin must not acquire one from a stray call')
  assert.equal(blocked.confidence, undefined)

  // A class whose ORIGIN IS BLOCKED BY THE CLASS must not read like one that merely failed.
  const tri = findingToDefect({ cls: 'heterodisomy', chrom: '7', startBp: 0, endBp: 159e6,
    wholeChromosome: true, evidence: 'copy number two and heterozygosity normal',
    originBlocked: 'needs both parents alongside the embryo' })
  // Triploidy came off this list: with a genotyped parent, allele fraction at the parent's
  // homozygous markers puts their allele at one third or two thirds and names the extra set.
  assert.ok(!originBlockedByClass('triploidy'))
  // The three that remain are genuine platform limits rather than channel limits.
  assert.ok(originBlockedByClass('heterodisomy'))
  assert.ok(!originBlockedByClass('cnn-loh'),
    'copy-neutral LOH CAN carry a parent, and is in fact the largest-signal class of the three')
  assert.ok(headline(tri).includes('no parental origin exists for this class'),
    `a structurally impossible origin must say so: ${headline(tri)}`)
  assert.ok(!headline(tri).includes('chrgenome'), 'a genome-wide finding must not read as a chromosome')

  // Every class must have a phrase a clinician can read without knowing the code's vocabulary.
  for (const k of ['cnn-loh', 'isodisomy', 'segmental-upd', 'triploidy', 'haploidy', 'complex',
    'monosomy', 'trisomy', 'segmental-deletion', 'segmental-duplication', 'gamete-de-novo']) {
    assert.ok(KIND_WORD[k] && KIND_WORD[k].length > 4, `${k} has no readable phrase`)
  }
}

// --- TIMING REACHES THE DISPLAY, AND ITS ABSENCE IS NOT A BLANK -----------------------------------
//
// The timing a page computes must reach the row it was computed for, and only that row.
{
  const s7 = seg('7', 5_000_000, 25_000_000)
  const base = defectsFrom([s7], [], [], [], 'paternal')

  // No uniformity: untouched, and no fabricated mechanism.
  assert.equal(withMechanism(base, undefined)[0].mechanism, undefined)
  assert.equal(withMechanism(base, [])[0].mechanism, undefined)

  const row = base[0]
  const at = (mechanism: 'meiotic' | 'consistent-with-gamete' | 'mitotic-not-all' | 'mitotic-reciprocal' | 'none', o = {}) =>
    withMechanism(base, [{ chrom: '7', startBp: row.startBp, endBp: row.endBp, kind: row.kind,
      mechanism, why: '3 of 3 units carry this loss, 0 read chromosome 7 normal', ...o }])[0]

  // Matched to its own row: same chromosome, edges and kind.
  const uniform = at('meiotic')
  assert.equal(uniform.mechanism, 'meiotic')
  assert.ok(uniform.mechanismWhy!.includes('3 of 3 units'))
  assert.equal(at('meiotic', { startBp: row.startBp + 1 }).mechanism, undefined,
    'another change on the chromosome does not lend its timing')
  assert.equal(at('meiotic', { kind: 'copy-gain' }).mechanism, undefined)
  assert.equal(at('meiotic', { chrom: '9' }).mechanism, undefined)
  // No origin is no origin word, and the row keeps the reason the report prints.
  const none = at('none', { why: 'one unit of this embryo was read; one cell cannot say when a change arose' })
  assert.equal(none.mechanism, 'none')
  assert.equal(none.mechanismWhy, 'one unit of this embryo was read; one cell cannot say when a change arose')
  assert.ok(!/gamete|fertilisation/.test(headline({ ...none, origin: 'paternal' as const })), headline(none))
  assert.equal(withMechanism([{ ...row, kind: 'cnn-loh' }], [{ chrom: '7', startBp: row.startBp, endBp: row.endBp,
    kind: 'cnn-loh', mechanism: 'none', why: 'a change with no direction carries no origin' }])[0].mechanism, undefined,
  'a row with no direction is not timed')

  // The headline carries the words decided for each call, with or without a named parent.
  const withOrigin = { ...uniform, origin: 'paternal' as const }
  assert.ok(headline(withOrigin).endsWith(' · from the gamete'), headline(withOrigin))
  assert.ok(headline({ ...withOrigin, mechanism: 'consistent-with-gamete' as const })
    .endsWith(' · consistent with the gamete (two cells read)'))
  assert.ok(headline({ ...withOrigin, mechanism: 'mitotic-not-all' as const }).endsWith(' · after fertilisation'))
  assert.ok(headline({ ...withOrigin, mechanism: 'mitotic-reciprocal' as const }).endsWith(' · after fertilisation'))
  assert.ok(headline({ ...uniform, origin: 'unclear' as const }).endsWith(' · from the gamete'))
  assert.ok(!headline({ ...withOrigin, mechanism: undefined }).includes('gamete')
    && !headline({ ...withOrigin, mechanism: undefined }).includes('fertilisation'),
    'a single-unit run must not imply a timing it never measured')

  // A change whose stretches read differently carries the stretches, never one word.
  const st = [
    { fromBp: row.startBp, toBp: 15e6, mechanism: 'consistent-with-gamete' as const, why: '2 of 2 units carry this loss, 0 read chromosome 7 normal' },
    { fromBp: 15e6, toBp: row.endBp, mechanism: 'none' as const, why: '1 of 2 units carry this loss, 0 read chromosome 7 normal' },
  ]
  const parts = at('none', { stretches: st, why: 'its stretches read differently' })
  assert.equal(parts.mechanism, undefined)
  assert.deepEqual(parts.mechanismStretches, st)
  assert.ok(headline(parts).endsWith(' · origin read by stretch'), headline(parts))
  assert.equal(at('meiotic', { stretches: [{ ...st[0], mechanism: 'meiotic' }] }).mechanismStretches, undefined,
    'one stretch, or stretches of one word, is one word')
}

// --- WHICH RUN FOUND A PARENTAL-ABSENCE SEGMENT IS WHOSE ALLELES ARE MISSING --------------------
//
// The absence scan runs once per parent, over the markers where THAT parent is homozygous. The
// run that produced a segment therefore names the parent by construction. While only one run
// existed every segment belonged to the loaded parent and the display could assume it; the second
// run names the other parent, and an assumed role is then wrong on every segment it finds.
{
  const absent = (p?: 'paternal' | 'maternal'): Segment => ({
    ...seg('4', 1_000_000, 20_000_000), kind: 'parental-absence', absentParent: p,
  } as unknown as Segment)
  const w = whereOf(absent(), 1_000_000, 20_000_000)

  // The maternal run on a paternally-loaded sample. This is the case the second run created.
  const d = defectsFrom([absent('maternal')], [], [], [], 'paternal')[0]
  assert.equal(d.origin, 'maternal', 'the run that found it names the parent, not the loaded role')
  assert.equal(d.basis, 'two-parent', 'the second run exists only where both parents are loaded')
  assert.equal(d.channel, 'genotype')
  assert.ok(d.why.includes('by construction'), d.why)

  // THE SHARE IS ON THE SEGMENT. It was read from the annotation map keyed on a coordinate
  // string, which matched a parental-absence segment 0 times in 69 over the 31 public cells, so
  // the conflict test could not fire and the corroboration claim was empty. `sg.alleleGain` is
  // where the scan puts it. Negative shift means the paternal share is depleted; that convention
  // is scored against the hand karyotype on 11 events, right on 11.
  const withShare = (p: 'paternal' | 'maternal', shift: number): Segment => ({
    ...absent(p), alleleGain: { shift, informative: 640, verdict: 'imbalance' },
  } as unknown as Segment)

  const ok = defectsFrom([withShare('maternal', 0.47)], [], [], [], 'paternal')[0]
  assert.equal(ok.origin, 'maternal', 'run and share agree')
  assert.ok(ok.why.includes('share inside the window agrees'), ok.why)
  assert.equal(ok.confidence, undefined,
    'neither channel is calibrated for this question, so no number is attached')

  // AND WHERE THEY DISAGREE, NEITHER IS PRINTED.
  const clash = defectsFrom([withShare('maternal', -0.47)], [], [], [], 'paternal')[0]
  assert.equal(clash.origin, 'unclear', 'a disagreement names no parent')
  assert.equal(clash.confidence, undefined, 'and carries no confidence')
  assert.ok(clash.why.includes('disagree'), clash.why)

  // A RUN-NAMED PARENT TAKES NO NUMBER FROM A CHANNEL THAT NAMED SOMETHING ELSE. A single-parent
  // verdict's posterior belongs to the parent it named, not to this one.
  const borrowed = defectsFrom([withShare('maternal', 0.47)], [], [],
    [one(w, 'known-parent-lost')], 'paternal')[0]
  assert.equal(borrowed.origin, 'maternal')
  assert.equal(borrowed.confidence, undefined, 'no borrowed posterior')

  // A WINDOW BOTH RUNS CALLED NAMES NO PARENT, whatever else agrees with it. Both parents'
  // alleles cannot be the missing ones over one region, so the region stands and the parent does
  // not. Measured at 35 of 69 parental-absence segments over 31 public cells, on 6 of them.
  const contested = { ...withShare('maternal', 0.47), contested: true } as unknown as Segment
  const c = defectsFrom([contested], [], [], [], 'paternal')[0]
  assert.equal(c.origin, 'unclear', 'both runs called it, so neither parent is named')
  assert.equal(c.confidence, undefined)
  assert.ok(c.why.includes('BOTH parents'), c.why)
  assert.equal(c.locus, 'chr4:1,000,000-20,000,000', 'and the region is still reported')

  // One parent loaded: no second run exists, so the loaded role is the parent by definition and
  // the old behaviour is unchanged.
  const solo = defectsFrom([absent(undefined)], [], [], [], 'maternal')[0]
  assert.equal(solo.origin, 'unclear', 'with no annotation and no run there is nothing to name')
  const soloAnn = { where: w, origin: 'maternal copy missing', why: 'x', called: true }
  assert.equal(defectsFrom([absent(undefined)], [],
    [soloAnn as unknown as GainAnnotation], [], 'maternal')[0].origin, 'maternal')
}

console.log('defects.check.ts: all assertions passed, including a single-parent verdict read '
  + 'against the parent actually loaded rather than assumed paternal, and a parental-absence '
  + 'segment named by the run that found it rather than by the loaded role')
