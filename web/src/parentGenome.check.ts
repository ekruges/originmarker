/**
 * The parent-genome reading keeps its sign under any dropout, and noise is not read as a genome.
 */
import assert from 'node:assert/strict'
import {
  emptyCarryTally, addCarry, carryCall, parentGenome, parentGenomeNotice, parentGenomeRefusal,
  RARE_MAX, RARE_MIN, PRESENT_MIN, ENRICHMENT_MIN, UNRELATED_SHARE_MAX,
  type CarryCall, type CarryTally,
} from './parentGenome.ts'

// A deterministic stream of uniform numbers, so the check is the same on every run.
let seed = 12345
const rnd = () => { seed = (seed * 1103515245 + 12345) % 2147483648; return seed / 2147483648 }

type Kind = 'child' | 'stranger' | 'haploid-stranger' | 'product' | 'noise'

/**
 * One chromosome against an adult. `f` is the frequency, in the sample's population, of the allele the
 * adult is homozygous for at rare markers; `dropout` the chance a heterozygote loses one allele. Where
 * the adult is the common homozygote the rare allele stays at the founders' 0.1: shared ancestry
 * raises an allele's frequency only where the adult is known to hold it.
 */
function tally(kind: Kind, f: number, dropout: number, n = 600, losesAdult = 0.5): CarryTally {
  const t = emptyCarryTally()
  // `losesAdult` is the chance that the allele a dropout removes is the one inherited from the adult.
  const observe = (fromAdult: string, other: string): string => {
    if (fromAdult === other) return fromAdult + fromAdult
    if (rnd() < dropout) return rnd() < losesAdult ? other + other : fromAdult + fromAdult
    return 'AB'
  }
  for (let i = 0; i < n; i += 1) {
    // Rare class: the adult is BB where B is rare (founder frequency 0.1).
    // Control class: the adult is AA at markers of the same class.
    for (const adult of ['BB', 'AA'] as const) {
      const fromPopulation = () => (rnd() < (adult === 'BB' ? f : 0.1) ? 'B' : 'A')
      let g: string
      if (kind === 'noise') g = ['AA', 'AB', 'BB'][Math.floor(rnd() * 3)]
      else if (kind === 'product') g = adult
      else if (kind === 'child') g = observe(adult[0], fromPopulation())
      else if (kind === 'haploid-stranger') { const a = fromPopulation(); g = a + a }
      else g = observe(fromPopulation(), fromPopulation())
      addCarry(t, adult, g, 0.1)
    }
  }
  return t
}
// 2,000 markers a class, a large chromosome, so that one chromosome's reading is not the draw's.
const chrom = (kind: Kind, f: number, dropout: number, n = 2000): CarryCall => carryCall(tally(kind, f, dropout, n))

// The sign holds at every dropout, which is what the opposite-homozygote rate cannot do.
for (const dropout of [0, 0.3, 0.6, 0.9, 1]) {
  assert.equal(chrom('child', 0.12, dropout).state, 'present', `a child at dropout ${dropout}`)
  assert.equal(chrom('stranger', 0.12, dropout).state, 'absent', `a stranger at dropout ${dropout}`)
}
// A stranger of the adult's own ancestry holds the allele far more often and still reads without it.
assert.equal(chrom('stranger', 0.4, 0.5).state, 'absent', 'a stranger of the same ancestry')
assert.equal(chrom('haploid-stranger', 0.12, 0).state, 'absent', "the other parent's pronucleus")
assert.ok(chrom('product', 0.12, 0).d > 0.95, "the adult's own product reads near one")
assert.equal(chrom('noise', 0.12, 0).state, 'noise', 'calls that are not a genome are not read')
assert.equal(chrom('child', 0.12, 0.5, 20).state, 'thin', 'too few markers are not read')

// Only a homozygous adult at a marker of known frequency is tallied, and only a called sample.
const t = emptyCarryTally()
addCarry(t, 'AB', 'AA', 0.1); addCarry(t, 'NC', 'AA', 0.1); addCarry(t, 'BB', 'NC', 0.1)
addCarry(t, 'BB', 'BB', undefined); addCarry(t, 'BB', 'BB', 0.5)
// An allele no founder holds is not tallied, in either class.
addCarry(t, 'BB', 'BB', 0); addCarry(t, 'BB', 'AA', RARE_MIN / 2); addCarry(t, 'AA', 'AA', 0)
assert.deepEqual(t, emptyCarryTally())
addCarry(t, 'BB', 'BB', RARE_MAX); addCarry(t, 'AA', 'AB', 1 - RARE_MAX); addCarry(t, 'AA', 'BB', 0.05)
assert.deepEqual(t, { same: 1, het: 1, opp: 0, ctlSame: 0, ctlHet: 0, ctlOpp: 1 })

// The genome verdict.
const many = (kind: Kind, k: number, f = 0.12) => Array.from({ length: k }, () => tally(kind, f, 0.5))
assert.equal(parentGenome(many('child', 22)).verdict, 'carries')
assert.equal(parentGenome(many('stranger', 22)).verdict, 'none')
assert.equal(parentGenome(many('noise', 22)).verdict, 'unshown')
// A child that lost this parent's copy of most chromosomes still carries the genome on the rest.
assert.equal(parentGenome([...many('child', PRESENT_MIN), ...many('stranger', 19)]).verdict, 'carries')
assert.equal(parentGenome([...many('child', PRESENT_MIN - 1), ...many('stranger', 20)]).verdict, 'unshown')


// A child whose dropout takes the adult's allele four times in five reads below zero on every
// chromosome, and its heterozygotes still say whose it is. A stranger's never do, of any ancestry.
const lopsided = Array.from({ length: 22 }, () => tally('child', 0.12, 0.5, 600, 0.8))
assert.ok(lopsided.every((x) => carryCall(x).state === 'absent'), 'D alone reads the child as a stranger')
assert.equal(parentGenome(lopsided).verdict, 'carries')
assert.ok(parentGenome(lopsided).enrichment >= ENRICHMENT_MIN)
assert.ok(!(parentGenome(many('stranger', 22)).enrichment >= 3), 'under 3, or too few heterozygotes to read')
assert.ok(parentGenome(many('stranger', 22, 0.4)).enrichment < ENRICHMENT_MIN, 'a stranger of the same ancestry')
// That stranger is built four times as likely as the founders to hold the adult's rare allele, and
// shows it at a share over the most any measured unrelated pair has (K9): never `carries`, and its
// absence is not claimed either. Only the error K9 accepts, "not shown to be a parent", which is true.
{
  const sameAncestry = parentGenome(many('stranger', 22, 0.4))
  assert.equal(sameAncestry.verdict, 'unshown')
  assert.ok(sameAncestry.absenceNotShown! > UNRELATED_SHARE_MAX, String(sameAncestry.absenceNotShown))
  assert.equal(parentGenome(many('stranger', 22)).absenceNotShown, undefined, 'the founders\' own rate reads under it')
}

// A poor array of a true child: 60 markers a chromosome and nine heterozygotes in ten dropped. Few
// chromosomes clear the bar alone; none reads without the genome, and the genome as a whole carries it.
// A stranger on the same thin chromosomes reads without it throughout and is not admitted.
const thinChild = Array.from({ length: 22 }, () => tally('child', 0.12, 0.9, 60))
assert.ok(thinChild.filter((x) => carryCall(x).state === 'present').length < PRESENT_MIN)
assert.ok(thinChild.every((x) => carryCall(x).state !== 'absent'))
assert.equal(parentGenome(thinChild).verdict, 'carries')
assert.notEqual(parentGenome(Array.from({ length: 22 }, () => tally('stranger', 0.12, 0.9, 60))).verdict, 'carries')
assert.notEqual(parentGenome(Array.from({ length: 22 }, () => tally('stranger', 0.4, 0.9, 60))).verdict, 'carries')

// A haploid stranger whose only heterozygous calls are noise, three times as common at the adult's
// rare homozygotes as elsewhere: the ratio is high and it is not read.
{
  const noisy = Array.from({ length: 22 }, () => {
    const x = emptyCarryTally()
    for (let i = 0; i < 3000; i += 1) {
      addCarry(x, 'BB', rnd() < 0.06 ? 'AB' : rnd() < 0.12 ? 'BB' : 'AA', 0.1)
      addCarry(x, 'AA', rnd() < 0.02 ? 'AB' : rnd() < 0.1 ? 'BB' : 'AA', 0.1)
    }
    return x
  })
  const g = parentGenome(noisy)
  assert.ok(Number.isNaN(g.enrichment), 'too few heterozygous calls to read an enrichment')
  assert.equal(g.verdict, 'none')
}

// --- THE SLOT IS REFUSED ONLY WHERE THE SAMPLE'S OWN GENOME COUNT DECIDES IT -------------------
//
// A `none` verdict has three causes the alleles cannot separate, and `parentGenomeNotice` says so.
// What separates them is the sample's own genome count: a cell holding TWO parental genomes is no
// haploid product, and a cell that lost every chromosome of one parent would not read as holding
// two. So `diploid` licenses the refusal and nothing else does. These are the cases, with the
// reading of the array itself and never a declaration.
{
  const none = parentGenome(Array.from({ length: 22 }, () => tally('stranger', 0.1, 0.0)))
  assert.equal(none.verdict, 'none', 'the fixture this section rests on')
  assert.equal(none.present, 0)
  assert.ok(none.absent >= 10)

  // DECIDED. The cell holds two genomes and none of them is this adult's.
  const r = parentGenomeRefusal(none, 'diploid', 'father')
  assert.ok(r, 'a diploid cell carrying none of the loaded adult\'s genome refuses the slot')
  // ONE SENTENCE THAT NAMES ALL THREE THINGS: what was handed over, what was expected, and the
  // test that failed with its numbers. A refusal a biologist cannot act on is a bare error code.
  assert.match(r!.headline, /^Refused as the father: /, 'it names the slot it refuses')
  assert.match(r!.headline, /none of this file's genome is in this cell/, 'what was handed over')
  assert.match(r!.headline, /this cell holds two parental genomes of its own/, 'what was expected')
  assert.match(r!.headline, new RegExp(`${none.absent} of ${none.read} chromosomes read are without`),
    'and the measurement the refusal was made on')
  assert.match(r!.headline, /is not this cell's father\.$/)
  assert.equal(r!.headline.split('. ').length - 1, 0, 'the headline is one sentence')
  assert.ok(!r!.headline.includes('\u2014') && !r!.body.includes('\u2014'))
  // It says what the run still does, so a reader is not left thinking the cell was thrown away.
  assert.match(r!.body, /read as with no father loaded/)
  assert.match(r!.body, /no row names a parent/)

  // NOT DECIDED, AND EACH OF THESE KEEPS THE NOTICE INSTEAD. The haploid case is the one the tool
  // cannot answer from one array at all: a maternal pronucleus against the true father and a
  // paternal pronucleus against a stranger are the same measurement. See findParent.ts.
  for (const p of ['haploid', 'unknown', 'not one genome'] as const) {
    assert.equal(parentGenomeRefusal(none, p, 'father'), null, `${p} does not decide it`)
    assert.ok(parentGenomeNotice(none, 'father'), `and ${p} keeps the notice`)
  }

  // A VERDICT THAT IS NOT `none` IS NEVER REFUSED, whatever the sample is: an adult whose genome IS
  // in the cell, and one the cell is too thin to read either way, are not wrong files.
  const carries = parentGenome(Array.from({ length: 22 }, () => tally('child', 0.1, 0.2)))
  assert.equal(carries.verdict, 'carries')
  assert.equal(parentGenomeRefusal(carries, 'diploid', 'father'), null)
  const unshown = parentGenome(Array.from({ length: 22 }, () => tally('noise', 0.1, 0.2)))
  assert.equal(unshown.verdict, 'unshown')
  assert.equal(parentGenomeRefusal(unshown, 'diploid', 'mother'), null)
  assert.equal(parentGenomeRefusal({ ...none, verdict: 'unread' }, 'diploid', 'father'), null)
}

// --- `none` IS SAID ONLY UNDER THE UNRELATED CEILING (K9) ------------------------------------------
// A stranger's array shows the adult's rare alleles at their population rate, c* near 0. A 50/50 mix
// of a stranger's cell with the adult's child, read where D still comes out absent, shows them far
// more often: absence is not shown, and nothing is refused.
{
  const stranger = parentGenome(Array.from({ length: 22 }, () => tally('stranger', 0.1, 0.0)))
  assert.equal(stranger.verdict, 'none')
  assert.equal(stranger.absenceNotShown, undefined)
  // Built by hand: at the adult's rare homozygotes the mix reads the rare allele (same or het) on 72%
  // of calls and the other homozygote on 28%, more than the same one, so D is negative; at the common
  // homozygotes it reads the rare allele on 20%. The heterozygote enrichment, 0.52 / 0.15, is under its
  // bar, so nothing reads `carries`. c* = (0.72 - 0.20) / 0.80 = 0.65, over the line.
  const mixed = Array.from({ length: 22 }, (): CarryTally =>
    ({ same: 200, het: 520, opp: 280, ctlSame: 800, ctlHet: 150, ctlOpp: 50 }))
  assert.ok(mixed.every((x) => carryCall(x).state === 'absent'), 'the fixture reads absent on every chromosome')
  const g = parentGenome(mixed)
  assert.equal(g.verdict, 'unshown')
  assert.ok(Math.abs(g.absenceNotShown! - 0.65) < 1e-9 && g.absenceNotShown! > UNRELATED_SHARE_MAX)
  assert.equal(parentGenomeRefusal(g, 'diploid', 'mother'), null, 'absence not shown refuses nothing')
  const n = parentGenomeNotice(g, 'mother')!
  assert.match(n.headline, /not shown to be a parent/)
  assert.ok(!/none of|is not in|absent from/.test(n.headline + n.body), 'no sentence says the genome is absent')
  assert.match(n.body, /share of 0\.65, over the 0\.43 /)
  // Under the line `none` stands: 0.50 at the rare homozygotes, 0.20 at the common, c* 0.375.
  const under = Array.from({ length: 22 }, (): CarryTally =>
    ({ same: 150, het: 350, opp: 500, ctlSame: 800, ctlHet: 150, ctlOpp: 50 }))
  assert.equal(parentGenome(under).verdict, 'none')
}

console.log('parentGenome.check ok')
