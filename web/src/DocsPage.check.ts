// Self-check for the docs' structure.
//
// Section numbers used to be typed into each heading by hand, and this check existed to
// catch them drifting from the nav. They are derived from SECTIONS order now, the way
// citation numbers always were, so there is nothing left to drift: what remains is that
// every nav entry has a section, every section is in the nav, and no cross-reference points
// at an id that does not exist.
// Run: node src/DocsPage.check.ts
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'

const src = readFileSync(new URL('./DocsPage.tsx', import.meta.url), 'utf8')

// Either quote style: a label containing an apostrophe has to be double-quoted, and a
// parser that only read single quotes would drop that entry and report it as a Section with
// no nav entry, which is a confusing way to say "your label has an apostrophe in it".
const nav = [...src.matchAll(/\{ id: '([\w-]+)', label: (?:'[^']+'|"[^"]+")(?:, group: '[^']+')? \}/g)].map((m) => m[1])
const heads = [...src.matchAll(/<Section id="([\w-]+)" title="/g)].map((m) => m[1])

assert.ok(nav.length > 0 && heads.length > 0, 'parsed nothing: the regexes have drifted')
assert.deepEqual(
  [...heads].sort(), [...nav].sort(),
  'every nav entry needs exactly one Section, and every Section an entry',
)

// A heading that still typed its own number would print it twice: "5 · 5 · The star".
for (const [, id, title] of src.matchAll(/<Section id="([\w-]+)" title="([^"]*)"/g)) {
  assert.ok(!/^\d+\s*·/.test(title), `${id}'s title still hard-codes its number: ${title}`)
}

// Cross-references render whatever number their target holds, so they can no longer say the
// wrong one. They can still name a section that does not exist, which renders as "section 0".
for (const [, id] of src.matchAll(/<SecRef id="([\w-]+)" \/>/g)) {
  assert.ok(nav.includes(id), `a cross-reference points at '${id}', which is not a section`)
}

// Every primer warning on the panel, and the primer form, link here by this exact route
// (primers.py's PRIMER_DOCS, mirrored in api.ts). A rename that missed it would leave every
// note on the page pointing at nothing.
assert.ok(nav.includes('primers'), "the primer notes link to '#/docs/primers'")

console.log(`DocsPage.check OK (${nav.length} sections, nav == headings, cross-refs resolve)`)

// EVERY SECTION BELONGS TO A PART. The nav and the body both render the part above the first
// section that carries it, so a section without one silently joins whatever came before it.
{
  const entries = [...src.matchAll(/\{ id: '([\w-]+)', label: (?:'[^']+'|"[^"]+")(, group: '[^']+')? \}/g)]
  for (const [, id, group] of entries) {
    assert.ok(group, `${id} has no group: it would fold into the part above it`)
  }
}

// NUMBERS THE PANEL DOCS STATE, AGAINST WHERE THEY LIVE. The markers asked on each side per material
// are computed in Python (panelbuilder.markers_per_side) and pinned by a test of that module; the page
// cannot import Python, so it is compared with the test's own expected counts, which pytest compares
// with the code.
{
  const test = readFileSync(new URL('../../tests/test_panelbuilder.py', import.meta.url), 'utf8')
  const m = /\{"bulk": (\d+), "biopsy": (\d+), "single_cell": (\d+)\}/.exec(test)
  assert.ok(m, 'tests/test_panelbuilder.py no longer pins the counts per side')
  const [, bulk, biopsy, cell] = m
  const flat = src.replace(/\s+/g, ' ')
  assert.ok(flat.includes(`${bulk} on each side for bulk DNA, ${biopsy} for a trophectoderm biopsy and ${cell} for a single cell`),
    `the panel docs must state ${bulk}, ${biopsy} and ${cell} markers on each side, as the code asks`)
}

// THE HANDOVER PAGE AND THE README. Every number the handover states is either a count the code or a
// committed file holds, or a figure quoted from the changelog; each is compared with its source here,
// so a page that drifts from either fails. The page stays under 150 lines.
{
  const read = (p: string) => readFileSync(new URL(`../../${p}`, import.meta.url), 'utf8')
  const flat = (s: string) => s.replace(/\s+/g, ' ')
  const hand = read('docs/handover.md')
  const h = flat(hand)
  const log = flat(read('CHANGELOG.md'))
  assert.ok(hand.trimEnd().split('\n').length < 150, 'docs/handover.md must stay under 150 lines')
  const sc = read('scripts/scorecard.sh')
  const jobs = /the (\d+) suite jobs/.exec(sc)?.[1]
  assert.ok(jobs && h.includes(`runs the ${jobs} suite jobs`), `the handover must say the scorecard runs ${jobs} suite jobs`)
  const compose = read('docker-compose.yml')
  const port = /"(\d+):\d+"/.exec(compose)?.[1]
  assert.ok(port && h.includes(`http://localhost:${port}`), `the handover must name the port docker-compose.yml publishes (${port})`)
  for (const [said, quoted] of [
    ['36 chromosome rows of 8 with-parent records', '36 chromosome rows of 8 with-parent records'],
    ['five embryos carry 80 of the 260 breaks', 'Five embryos carry 80 of the 260 breaks'],
    ['3 events and 4 chromosomes', 'on 3 events and 4 chromosomes'],
    ['rests on 30 readings', 'The panel enters 30 readings on this chip'],
    ['17 of 23 and 47 of 57', '17 of 23 stated one genome and 47 of 57 stated two'],
    ['under its 90% bar', 'against a bar of 90% each'],
    ['Four cells the lab\'s tables list as "chrX loss (no copy)"', 'The other 4 print a finding, not a loss'],
    ['under 70%', 'not read where the call rate on chromosomes 1 to 22 is under 70%'],
  ]) {
    assert.ok(h.includes(said), `the handover no longer says "${said}"`)
    assert.ok(log.includes(quoted), `the changelog no longer says "${quoted}", which the handover quotes`)
  }
  const readme = read('README.md')
  for (const link of ['docs/handover.md', 'docs/scorecard.md']) {
    assert.ok(readme.includes(`(${link})`), `README.md must link ${link}`)
  }
  // The validation records describe older versions; each says which, and points at the scorecard.
  for (const [file, v] of [['docs/validation.md', '5.37.1'], ['docs/validation-2.0.md', '2.0.0']]) {
    const head = flat(read(file).split('\n').slice(0, 8).join('\n'))
    assert.ok(head.includes(`> This page describes OriginMarker ${v}.`) && head.includes('(scorecard.md)'),
      `${file} must open by naming the version it records (${v}) and pointing to the scorecard`)
  }
  console.log('DocsPage.check: panel counts, handover and README match their sources')
}
