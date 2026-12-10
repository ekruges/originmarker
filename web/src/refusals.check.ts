/**
 * A withheld claim is always recorded, always with its cause and its numbers.
 *
 * The census that scores refusals against published truth reads `result.refusals`. A field cleared
 * without a record is a refusal the census cannot see, which is how a gate goes on throwing away
 * confirmed calls unmeasured. So the two lists are pinned to each other at the source, and every
 * record is required to carry a cause from the closed list and a non-empty measurement.
 */
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { CAUSE_SAYS, PHYSICAL_CAUSES, isPhysical } from './refusals.ts'

const src = readFileSync(new URL('./scoreSample.ts', import.meta.url), 'utf8')

// 1. THE ERASE-ALL BLOCK: every field it clears is a field it records.
{
  const start = src.indexOf('  if (uninterpretable) {\n    log(\'WARN\', \'no chromosomal changes')
  assert.ok(start > 0, 'the stage refusal block must exist where this check looks for it')
  const end = src.indexOf('\n  }\n', start)
  const block = src.slice(start, end)
  const cleared = new Set([...block.matchAll(/c\.([A-Za-z]+) = undefined/g)].map((m) => m[1]))
  const listed = /for \(const claim of \[([^\]]+)\] as const\)/.exec(block)
  assert.ok(listed, 'the block must record its claims from an explicit list')
  const recorded = new Set([...listed![1].matchAll(/'([A-Za-z]+)'/g)].map((m) => m[1]))
  assert.deepEqual([...cleared].sort(), [...recorded].sort(),
    'a field cleared on a refused array must be a field recorded before it is cleared. Cleared: '
    + `${[...cleared].join(', ')}. Recorded: ${[...recorded].join(', ')}.`)
  // Matched as an assignment to a field, since the guard `c[claim] === undefined` also contains
  // the text "= undefined" and sits before the push.
  assert.ok(block.indexOf('refusals!.push') < block.search(/c\.[A-Za-z]+ = undefined/),
    'the records are written BEFORE the fields are cleared, or the withheld value is already gone')
}

// 2. EVERY RECORD CARRIES A CAUSE AND ITS NUMBERS.
{
  const pushes = [...src.matchAll(/refusals!\.push\(\{([\s\S]*?)\}\)/g)].map((m) => m[1])
  assert.ok(pushes.length >= 6,
    `six refusal points are recorded: stage fields, relatedness, copy scan, absence segments, `
    + `findings, integrity. Found ${pushes.length}.`)
  for (const p of pushes) {
    assert.ok(/cause:/.test(p), `a refusal record without a cause: {${p.trim().slice(0, 80)}}`)
    assert.ok(/measured:/.test(p), `a refusal record without its measurement: {${p.trim().slice(0, 80)}}`)
    // A literal, `stageCause` (the stage's own cause) or the integrity call's cause, each typed to
    // the same closed list.
    const expr = /cause: ([^,\n]+)/.exec(p)?.[1] ?? ''
    const literals = [...expr.matchAll(/'([a-z-]+)'/g)].map((m) => m[1])
    assert.ok(literals.length || /\bstageCause\b|\bintegrity\.cause\b/.test(expr),
      `a cause that is neither a name, stageCause nor the integrity call's cause: ${expr}`)
    for (const cause of literals) {
      assert.ok(cause === 'proxy' || isPhysical(cause),
        `cause '${cause}' is neither physical nor 'proxy'. The closed list: ${PHYSICAL_CAUSES.join(', ')}`)
    }
  }
}

// 3. THE LIST IS CLOSED. Adding a cause is a decision about what counts as a physical failure,
// and it should show up here as one, not slip in through a string.
assert.deepEqual([...PHYSICAL_CAUSES], ['no-template', 'no-genotype-signal', 'second-genome',
  'no-intensity-reference', 'parents-uninformative', 'parent-not-loaded', 'baf-displaced',
  'parent-genome-absent', 'allele-channel-flat'])

// 4. EVERY CAUSE HAS THE WORDS A SURFACE PRINTS. A cause added to the list without an entry here
// reaches a reader as an empty string, which is the bare code the records exist to replace.
for (const c of PHYSICAL_CAUSES) {
  assert.ok(CAUSE_SAYS[c] && CAUSE_SAYS[c].length > 10, `cause '${c}' has no sentence in CAUSE_SAYS`)
}

// 5. A REFUSED PARENTAL SLOT IS EMPTIED BEFORE THE CELL IS CLASSIFIED, NOT AFTER.
//
// This is an ordering, so it is pinned as one. `scoreSample` refuses the adult in a parental slot
// whose genome is in none of a two-genome cell (parentGenome.parentGenomeRefusal) and carries the
// refusal out by emptying the tallies that adult's genotypes filled, so every channel takes the
// no-parent path it already has. If that emptying were to move BELOW the `classify` call, the
// reading against the wrong person would already have been computed and printed: on a real
// trophectoderm cell against a real egg donor who is not its mother, that reading was a 3.82%
// absence rate against a 1.62% ceiling, uniform across the genome, reported as a candidate MIXED
// SAMPLE. A reader would be told the embryo is contaminated when the wrong file is in the slot.
{
  const emptied = src.indexOf('const patRefused = parentGenomeRefusal(')
  assert.ok(emptied > 0, 'the parental-slot refusal must exist where this check looks for it')
  const classified = src.indexOf('const result = classify(')
  assert.ok(classified > 0, 'the classify call must exist where this check looks for it')
  assert.ok(emptied < classified,
    'a refused parental slot is emptied BEFORE classify reads it, or the wrong reading is computed')
  const block = src.slice(emptied, classified)
  // Exactly the three fields `parentage.tallyRow` writes from the parent's genotype, and the flag
  // that tells the prose a parent is not loaded. A field it writes before it looks at the parent is
  // parent-free and must NOT be cleared: that is where the stage, the call rates and the intensity
  // come from, and those readings stand whatever file was in the slot.
  for (const field of ['t.byChrom.clear()', 't.nonParental = 0', 't.nonParentalDen = 0',
    't.noParent = true']) {
    assert.ok(block.includes(field), `the refusal must empty ${field}`)
  }
  for (const kept of ['callByChrom', 'lrrByChrom', 'bafByChrom', 'hetDevByChrom', 'yCalled']) {
    assert.ok(!block.includes(kept),
      `${kept} needs no parent and is not cleared by a refused parental slot`)
  }
}

console.log('  ok   refusals.check.ts')
