// Self-check for the Syngamy docs' structure, on the same terms as DocsPage.check.ts.
//
// Section numbers are derived from SECTIONS order, so nothing can drift between a heading and
// the nav. What remains checkable is that every nav entry has a section and every section a nav
// entry, that no cross-reference points at an id that does not exist, and that every citation
// marker names a real citation. That last one matters more here than on the panel docs: a
// reference list is the part a reviewer checks first, and a [n] pointing at nothing renders as
// nothing at all rather than as an error.
// Run: node src/SyngamyDocs.check.ts
import assert from 'node:assert/strict'
import { readFileSync } from 'node:fs'
import { CITATIONS } from './citations.ts'

const src = readFileSync(new URL('./SyngamyDocs.tsx', import.meta.url), 'utf8')

const nav = [...src.matchAll(/\{ id: '([\w-]+)', label: (?:'[^']+'|"[^"]+")(?:, group: '[^']+')? \}/g)].map((m) => m[1])
const heads = [...src.matchAll(/<Section id="([\w-]+)" title="/g)].map((m) => m[1])

assert.ok(nav.length > 0 && heads.length > 0, 'parsed nothing: the regexes have drifted')
assert.deepEqual(
  [...heads].sort(), [...nav].sort(),
  'every nav entry needs exactly one Section, and every Section an entry',
)
assert.ok(nav.length > 20, `a smaller page than intended: ${nav.length} sections`)
assert.equal(new Set(nav).size, nav.length, 'a duplicated section id would break its anchor')

// A heading that typed its own number would print it twice: "5 · 5 · The three measurements".
for (const [, id, title] of src.matchAll(/<Section id="([\w-]+)" title="([^"]*)"/g)) {
  assert.ok(!/^\d+\s*·/.test(title), `${id}'s title still hard-codes its number: ${title}`)
}

for (const [, id] of src.matchAll(/<SecRef id="([\w-]+)" \/>/g)) {
  assert.ok(nav.includes(id), `a cross-reference points at '${id}', which is not a section`)
}

// Every inline [n] must resolve. Ref renders null for an unknown id, so a typo would silently
// drop the marker and leave a sentence citing nothing.
const cited = [...src.matchAll(/<Ref id="([\w-]+)" \/>/g)].map((m) => m[1])
assert.ok(cited.length >= 5, `too few citations for a page making this many claims: ${cited.length}`)
for (const id of cited) {
  assert.ok(id in CITATIONS, `a citation marker names '${id}', which is not in CITATIONS`)
}

// The five works this page's argument rests on. Losing one silently would leave the claim
// standing without its source, which is the specific failure this project cares about.
for (const id of ['ma_2017', 'egli_2018', 'zuccaro_2020', 'natesan_2014', 'ado']) {
  assert.ok(cited.includes(id), `${id} is no longer cited anywhere on the page`)
}

// The route the header links to, and the one the other pages point across at. It lives in one
// constant now, which the shell turns into every anchor on the page, so that constant is the
// thing to pin.
assert.ok(/const PREFIX = 'syngamy-docs'/.test(src), 'the anchor route has changed')
assert.ok(src.includes('docsHelpers(PREFIX, SECTIONS)'),
  'section numbering must come from the shell, bound to this page\'s own route')

// Every documentation page links to the other two, in both directions.
const panel = readFileSync(new URL('./DocsPage.tsx', import.meta.url), 'utf8')
const prog = readFileSync(new URL('./GermlineDocs.tsx', import.meta.url), 'utf8')
for (const [name, other] of [['the panel docs', '#/docs'], ['Germline', '#/germline-docs']]) {
  assert.ok(src.includes(`href: '${other}'`), `this page must link to ${name}`)
}
assert.ok(panel.includes("href: '#/syngamy-docs'"), 'the panel docs must link here')
assert.ok(prog.includes("href: '#/syngamy-docs'"), 'the Germline docs must link here')

console.log(`SyngamyDocs.check OK (${nav.length} sections, ${cited.length} citation markers, `
  + 'nav == headings, cross-refs and citations resolve)')

// EVERY SECTION BELONGS TO A PART. The nav and the body both render the part above the first
// section that carries it, so a section without one silently joins whatever came before it.
{
  const entries = [...src.matchAll(/\{ id: '([\w-]+)', label: (?:'[^']+'|"[^"]+")(, group: '[^']+')? \}/g)]
  for (const [, id, group] of entries) {
    assert.ok(group, `${id} has no group: it would fold into the part above it`)
  }
}

// NUMBERS AND WORDS THE PAGE STATES, AGAINST WHERE THEY LIVE.
//
// A number the code holds is rendered from its constant, so it cannot drift; what can drift is the
// page going back to typing it. So each such statement must render from its constant. Words the page
// quotes from what the tool prints must still be what the tool prints, and a figure the page quotes
// from a release's measurement must still be in that changelog entry.
{
  const flat = (s: string) => s.replace(/\s+/g, ' ')
  const page = flat(src).replace(/&quot;/g, '"').replace(/&apos;/g, "'")
  const read = (p: string) => readFileSync(new URL(p, import.meta.url), 'utf8')
  for (const expr of [
    '{REST_MIN_MARKERS}', '{pct(AXIOM.Y_BAF_READABLE, 0)}', '{pct(AXIOM.Y_BAF_PRESENT, 0)}',
    '{pct(AXIOM.Y_BAF_ABSENT, 0)}', '{pct(AXIOM.CALL_COLLAPSE, 0)}', '{FRAGILE_SITES.length}',
    '{END_BP / 1e6}', '{ARM_MARGIN_BP / 1e6}', '{WINDOW_SAYS}', '{NOT_PLACED_TAG}',
    '{NO_PARENT_TABLE_SAYS}', '{CYTOSNP12_NAME}', '{NOT_VALIDATED_TEXT}', '{PROVEN_CHIP}',
    '{CHROM_MIN_MARKERS}', '{BULK_MAX_BAF_SD}',
  ]) assert.ok(page.includes(expr), `the page must render ${expr} from the code, not type its value`)
  // Typed back by hand, these values would sit beside the constant and one of the two would drift.
  for (const [typed, name] of [['26 common fragile sites', 'FRAGILE_SITES'], ['at least 200 markers', 'REST_MIN_MARKERS'],
    ['Illumina HumanCytoSNP-12', 'CYTOSNP12_NAME'], ['(edges not placed)', 'NOT_PLACED_TAG']]) {
    assert.ok(!page.includes(typed), `"${typed}" is typed into the page: render ${name} instead`)
  }
  const code = (f: string) => flat(read(`./${f}`))
  for (const [quoted, file] of [
    ['45,X: one X and no Y', 'sexChromosome.ts'], ['47,XXY or a mix of cells', 'sexChromosome.ts'],
    ['Not reportable, so no change is reported.', 'pageSays.ts'],
    ['Seen on this array, not reported', 'DefectCallout.tsx'], ['Overview (TSV)', 'OverviewPanel.tsx'],
    ['Withheld, and why: ', 'withheld.ts'], ["Of this embryo's ", 'pageSays.ts'],
    ['changes with a gain or a loss', 'overview.ts'], ['and the sex chromosomes', 'pageSays.ts'],
    ['No gain or loss found', 'pageSays.ts'], ['--marker-map', '../../cli/om.ts'], ['--id-map', '../../cli/om.ts'],
  ]) assert.ok(code(file).includes(quoted), `the page quotes "${quoted}", which ${file} no longer prints`)
  const columns = code('syngamyTable.ts')
  for (const col of ['edges_placed', 'fragile_site', 'when_it_arose']) {
    assert.ok(page.includes(`<Code>${col}</Code>`), `the page must name the download's ${col} column`)
    assert.ok(columns.includes(`'${col}'`), `the download has no ${col} column`)
  }
  const log = flat(read('../../CHANGELOG.md'))
  for (const [said, quoted] of [
    ['8 parents and 21 day-4 cells', '8 parents and 21 day-4 cells'],
    ['68 further cells', '68 further cells'], ['16 of 39 stated changes were found', '16 of 39 stated changes found'],
    ['named right on 2 and wrong on none', 'the parent named right on 2 and wrong on none'],
    ['13, 14, 15, 21 and 22 on this chip', '(13, 14, 15, 21 and 22 on this chip)'],
    ['"16p arm"', '"16p arm"'],
    ['HAPLOID · 7 changes · 1 finding', 'HAPLOID · 7 changes · 1 finding'],
  ]) {
    assert.ok(page.includes(said), `the page no longer says "${said}"`)
    assert.ok(log.includes(quoted), `the changelog no longer says "${quoted}", which the page quotes`)
  }

  // docs/scorecard.md, against the files the scorecard is made from.
  const card = flat(read('../../docs/scorecard.md'))
  const arrays = read('../../audit/validate/public-arrays.tsv').split('\n')
    .filter((l) => l && !l.startsWith('#') && !l.startsWith('saved\t'))
  const bytes = arrays.reduce((a, l) => a + Number(l.split('\t')[3]), 0)
  assert.ok(card.includes(`${arrays.length} files, ${bytes.toLocaleString('en-US')} bytes`),
    `docs/scorecard.md must state ${arrays.length} files, ${bytes.toLocaleString('en-US')} bytes`)
  assert.ok(card.includes(`${arrays.length - 1} SNP array files`), 'docs/scorecard.md must count the arrays')
  const cells = new Set(read('../../audit/zuccaro-table-s3.tsv').split('\n')
    .filter((l) => l && !l.startsWith('#') && !l.startsWith('gsm\t')).map((l) => l.split('\t')[0])).size
  assert.ok(card.includes(`each of the ${cells} cells of Table S3`), `docs/scorecard.md must say ${cells} cells`)
  const jobs = /the (\d+) suite jobs/.exec(read('../../scripts/scorecard.sh'))?.[1]
  assert.ok(card.includes(`Runs the suite**: ${jobs} jobs`), `docs/scorecard.md must say ${jobs} jobs`)
  const version = /VERSION = "([^"]+)"/.exec(read('../../originmarker/build_info.py'))![1]
  const leaves = (x: unknown): number => (x && typeof x === 'object' ? Object.values(x).reduce((a: number, v) => a + leaves(v), 0) : 1)
  const lines = leaves(JSON.parse(read(`../../audit/validate/scorecards/${version}.json`)))
  assert.ok(card.includes(`6.29.0 to ${version} (${lines} lines)`),
    `docs/scorecard.md must list the scorecards up to ${version} with its ${lines} lines`)
  // docs/embryo-batch.md, against the run it summarises (audit/truth/embryo-batch-<version>.txt).
  {
    const md = read('../../docs/embryo-batch.md')
    const v = /OriginMarker (\d+\.\d+\.\d+) reports/.exec(md)?.[1]
    assert.ok(v, 'docs/embryo-batch.md must name the version that produced it')
    const res = read(`../../audit/truth/embryo-batch-${v}.txt`)
    const block = (h: string) => res.split('=== ').find((b) => b.startsWith(h)) ?? ''
    const row = (text: string, label: string) => (new RegExp(`^ +${label} +([\\d. ]+)$`, 'm').exec(text)?.[1] ?? '')
      .trim().split(/ +/)
    const mdRow = (label: string, from: number) => (md.split('\n').filter((l) => l.startsWith(`| ${label} |`))[from] ?? '')
      .split('|').slice(2, -1).map((x) => x.trim())
    for (const st of ['cell fragment', 'cleavage blastomere', 'polar body', 'pronucleus', 'stem cell line',
      'trophectoderm', 'whole embryo', 'whole zygote']) {
      const [arrays, , usable] = row(block('SAMPLES BY STAGE'), st)
      const [, affected, rate, events, whole, segment] = row(block('ABNORMALITIES BY STAGE'), st)
      assert.deepEqual(mdRow(st, 0), [arrays, usable, affected, rate, events, whole, segment],
        `docs/embryo-batch.md's ${st} row differs from the ${v} run`)
    }
    const mech = block('MECHANISM')
    const [w, sg] = mech.split('SEGMENTS')
    const tot = (t: string) => row(t, 'TOTAL')
    const labels = ['from the gamete', 'consistent with the gamete (two cells read)', 'after fertilisation, reciprocal',
      'after fertilisation, not in all units', 'no origin word']
    labels.forEach((l, i) => {
      const esc = l.replace(/[()]/g, '\\$&')
      const cells = (new RegExp(`^\\| ${esc} \\|(.*)\\|$`, 'm').exec(md)?.[1] ?? '').split('|').map((x) => x.trim())
      assert.deepEqual(cells, [tot(w)[i], tot(sg)[i]], `docs/embryo-batch.md's "${l}" row differs from the ${v} run`)
    })
    const flatMd = flat(md)
    const emb = /embryos represented: (\d+), of which (\d+)/.exec(res)!
    assert.ok(flatMd.includes(`${emb[1]} embryos are represented, ${emb[2]} of them`), 'embryo counts differ from the run')
    const both = /both parents on the array: (\d+) of (\d+)/.exec(res)!
    assert.ok(flatMd.includes(`${both[1]} of the ${both[2]} usable arrays are assessed`), 'parent-assessed count differs from the run')
    console.log(`SyngamyDocs.check: docs/embryo-batch.md matches the ${v} run`)
  }
  console.log('SyngamyDocs.check: rendered constants, quoted words, changelog figures and scorecard.md match their sources')
}
