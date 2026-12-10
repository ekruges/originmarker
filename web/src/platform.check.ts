// Self-check for chip recognition and column naming. Run: node src/platform.check.ts
import assert from 'node:assert/strict'
import {
  AXIOM, IN_FILE_SHARE, KNOWN_SHARE_MIN, cytoSnp12, emptyChipTally, missingRequired, missingSignals,
  notEnoughFile, PANEL_UNREADABLE, PROVEN_CHIP, recogniseChip, tallyChip, unreadableLines,
} from './platform.ts'
import { headerMap } from './ingest.ts'

const known = new Set(Array.from({ length: 1000 }, (_, i) => `AX-${i}`))
const tally = (ids: string[], chrom = '7') => { const t = emptyChipTally(); for (const id of ids) tallyChip(t, id, chrom, known); return t }
const build37 = { build: 'GRCh37' as const, illegal: { GRCh37: 0, GRCh38: 9 }, tested: 5000, note: 'GRCh37' }
const noBuild = { build: null, illegal: { GRCh37: 40, GRCh38: 20 }, tested: 5000, note: 'both builds place markers illegally' }

/**
 * A whole chromosome 21, the chip's smallest at 11,655 markers, at a given founder-panel share.
 *
 * WHY A WHOLE CHROMOSOME. `recogniseChip` asks two questions of a file: WHICH chip its markers are
 * from, which the panel share answers over the rows present, and whether there is enough of that
 * chip to read, which `notEnoughFile` answers against the chip's own per-chromosome counts. A
 * section about the first question has to clear the second, or it is refused for a reason it is not
 * about. The padding ids are not in the panel, so the share is exactly the one asked for.
 */
const CHR21 = AXIOM.CHROM_MARKERS!['21']
const bigKnown = new Set(Array.from({ length: CHR21 }, (_, i) => `AX-21-${i}`))
const wholeTally = (share: number) => {
  const t = emptyChipTally()
  const hit = Math.round(share * CHR21)
  for (let i = 0; i < CHR21; i += 1) tallyChip(t, i < hit ? `AX-21-${i}` : `rs-21-${i}`, '21', bigKnown)
  return t
}

// --- 1. THE PROVEN CHIP IS RECOGNISED FROM ITS MARKERS -----------------------------------------
{
  assert.equal(recogniseChip(wholeTally(0.97), build37).proven, true)
  // THE SHARE IS A RATIO OF THE ROWS PRESENT, so the first 1% of an export reads as the whole does
  // and the share alone can never say a file is cut short. It said this file was the proven chip
  // and the file was then scored on 1% of itself; `notEnoughFile` is what refuses it now, and the
  // section at the end of this file is where that is checked.
  const axiom = [...known].slice(0, 970).concat(Array.from({ length: 30 }, (_, i) => `AX-x${i}`))
  const tenRows = recogniseChip(tally(axiom.slice(0, 10)), noBuild)
  assert.equal(tenRows.knownShare, 1, 'ten rows of this chip read the same share as the whole file')
  assert.equal(tenRows.proven, false, 'and ten rows are refused, for holding too little of it')
}

// --- 2. ANOTHER CHIP IS REFUSED, WITH EVERY CAUSE NAMED ---------------------------------------
{
  const other = Array.from({ length: 500 }, (_, i) => `rs${i}`)
  const call = recogniseChip(tally(other), noBuild, ['no intensity (log2 ratio) column (looked for log2r)'])
  assert.equal(call.proven, false)
  if (call.proven) throw new Error('unreachable')
  assert.equal(call.causes.length, 3)
  assert.match(call.text, /^Not scored: this file is not from the UK Biobank Axiom chip/)
  assert.match(call.text, /holds 0 of its 500 autosomal markers \(0\.0%\)/)
  assert.match(call.text, /Genome build not recognised/)
  assert.match(call.text, /No intensity \(log2 ratio\) column/)
  assert.ok(!/damaged/i.test(call.text))
  assert.ok(!call.text.includes('—'))
  // Just under the bar is refused, at it is not. On a whole chromosome, so the verdict turns on the
  // share and not on how much file there is.
  const at = (share: number) => recogniseChip(wholeTally(share), build37).proven
  assert.equal(at(KNOWN_SHARE_MIN - 0.001), false)
  assert.equal(at(KNOWN_SHARE_MIN), true)
  // An empty file is not the proven chip, and markers off the autosomes are not counted: the panel
  // holds none, so an Axiom export's X and Y rows would otherwise lower its share.
  assert.equal(recogniseChip(emptyChipTally(), build37).proven, false)
  assert.equal(tally(['AX-1', 'AX-2'], 'X').markers, 0)
  assert.match((recogniseChip(tally(['AX-1'], 'Y'), build37) as { text: string }).text, /no markers on chromosomes 1 to 22/)
}

// --- 3. SIGNAL COLUMNS ARE READ UNDER COMMON NAMES OR NAMED AS MISSING -------------------------
{
  const illumina = headerMap('probeset_id\tchr\tposition\tgenotype\tGSM1.B Allele Freq\tGSM1.Log R Ratio')!
  assert.equal(illumina.baf, 4)
  assert.equal(illumina.log2r, 5)
  assert.deepEqual(missingSignals(illumina), [])
  const bare = headerMap('probeset_id,chr,position,genotype')!
  assert.deepEqual(missingSignals(bare).map((m) => m.split(' (')[0]), ['no intensity', 'no B allele fraction column'])
  // The Axiom spellings are unchanged.
  const axiom = headerMap('probeset_id\tchr\tposition\tlog2R\tbaf\tcopy_number\tgenotype\tBestProbeset')!
  assert.equal(axiom.log2r, 3)
  assert.equal(axiom.baf, 4)
  const zuccaro = headerMap('probeset_id,chr,position,genotype,normalized_intensity,baf')!
  assert.equal(zuccaro.log2r, 4)
}

// --- 4. AN UNREADABLE HEADER IS READ AS ANOTHER CHIP FROM ITS IDS, OR NAMES WHAT IT LACKS -------
{
  const finalReport = 'SNP Name\tGC Score\tAllele1 - AB\tAllele2 - AB\tB Allele Freq\tLog R Ratio'
  assert.equal(headerMap(finalReport), null)
  const missing = missingRequired(finalReport)
  assert.deepEqual(missing.map((m) => m.split(' (')[0]), ['no chromosome column', 'no position column', 'no genotype call column'])
  // GenomeStudio's preamble, then the data header, then rows: refused as another chip, with the share.
  const lines = ['[Header]', 'GSGT Version\t1.9.4', '[Data]', finalReport,
    ...Array.from({ length: 50 }, (_, i) => `rs${i}\t0.9\tA\tB\t0.5\t0.1`)]
  const text = unreadableLines(lines, known)
  assert.match(text, /^Not scored: this file is not from the UK Biobank Axiom chip/)
  assert.match(text, /holds 0 of its 50 markers \(0\.0%\)/)
  assert.match(text, /No chromosome column \(looked for chr, chromosome\)/)
  // The same layout with Axiom ids is not called another chip: its columns are named instead.
  const axiomIds = [finalReport, ...[...known].slice(0, 50).map((id) => `${id}\t0.9\tA\tB\t0.5\t0.1`)]
  assert.match(unreadableLines(axiomIds, known), /^Not scored: the reader could not find the columns it needs/)
  // No marker column at all: the columns are named.
  assert.match(unreadableLines(['a,b,c', '1,2,3'], known), /No marker id column \(looked for probeset_id, snp name, name, /)
  assert.match(missingRequired('probeset_id,chr,position')[0], /^no genotype call column \(looked for genotype, /)
  assert.equal(missingRequired('probeset_id,chr,position').length, 1)
  // Illumina's marker column resolves where the other three are present.
  const named = headerMap('SNP Name\tchr\tposition\tgenotype\tLog R Ratio')!
  assert.equal(named.probeset_id, 0)
  assert.equal(named.log2r, 4)
}

// A PANEL THAT CANNOT BE READ REFUSES THE FILE, and the sentence says what is not reported rather
// than leaving the reader to find out that the chip was never checked.
{
  assert.match(PANEL_UNREADABLE, /^Not scored: the shipped founder panel could not be read/)
  assert.ok(PANEL_UNREADABLE.includes(PROVEN_CHIP), 'it names the chip that cannot be shown')
  for (const withheld of ['whose genome is in the cell', 'the material and its drop-in',
    'the sex chromosomes', 'every call read against one parent']) {
    assert.ok(PANEL_UNREADABLE.includes(withheld), `it names what is withheld: ${withheld}`)
  }
  assert.ok(!/not checked|unchecked/.test(PANEL_UNREADABLE),
    'and it does not offer carrying on with the chip unchecked')
}

// --- A FILE FROM THE CHIP WITH TOO LITTLE OF IT IN IT IS REFUSED --------------------------------
//
// The panel share is taken over the rows PRESENT, so it proves a one-row file as readily as a whole
// one and cannot be the test for completeness. These sections hold the two halves apart: the file
// that reaches half of SOME chromosome keeps the "scored on what it holds" behaviour, and only the
// file that reaches half of NONE is refused. Every count below is the chip's own CHROM_MARKERS.
{
  const C = AXIOM.CHROM_MARKERS!
  // A tally built with the chromosome of each marker, as tallyChip builds it from rows. Every id is
  // in the panel, so the file IS the proven chip and completeness is the only question left.
  const all = { has: () => true } as unknown as ReadonlySet<string>
  const held = (per: Record<string, number>) => {
    const t = emptyChipTally()
    for (const [c, n] of Object.entries(per)) {
      for (let i = 0; i < n; i += 1) tallyChip(t, `AX-${c}-${i}`, c, all)
    }
    return t
  }

  // The real failure: an export cut short. Chromosome 1 carries 65,268 markers on this chip, so
  // 5,000 rows of it reach half of nothing, and the file is not scored.
  const cut = held({ 1: 5_000 })
  const why = notEnoughFile(cut, C)
  assert.ok(why, 'a file holding 5,000 of chromosome 1\'s 65,268 markers is not enough file')
  assert.match(why!, /holds 5,000 markers on chromosomes 1 to 22/)
  assert.match(why!, /its fullest is chromosome 1, with 5,000 of 65,268/)
  const call = recogniseChip(cut, build37)
  assert.equal(call.proven, false, 'and the chip check refuses it rather than proving it')
  if (call.proven) throw new Error('unreachable')
  // IT IS NOT TOLD IT IS FROM ANOTHER CHIP. It is from this one; there is not enough of it.
  assert.match(call.text, /^Not scored: this file is from the UK Biobank Axiom chip, but there is not enough of it to read\./)
  assert.ok(!/is not from the/.test(call.text), 'a short file of this chip is not called another chip\'s')
  assert.match(call.text, /half the markers the chip carries on it/, 'and the bar is stated')

  // THE OTHER HALF, AND IT IS THE LARGER ONE. A file cut to whole chromosomes keeps every existing
  // behaviour: it is scored, and fileScope names the chromosomes it does not hold.
  assert.equal(notEnoughFile(held({ 21: C['21'] }), C), null, 'one whole chromosome is enough file')
  // Exactly at the bar, which is where fileScope.notInFile also admits a chromosome.
  assert.equal(notEnoughFile(held({ 21: Math.ceil(IN_FILE_SHARE * C['21']) }), C), null,
    'half of one chromosome is the bar, and the bar is met rather than missed')
  assert.ok(notEnoughFile(held({ 21: Math.ceil(IN_FILE_SHARE * C['21']) - 1 }), C),
    'one marker under the bar on every chromosome is not enough file')
  // Spread thin over every autosome: no chromosome readable, and a count alone would not catch it.
  const thin = held(Object.fromEntries(Array.from({ length: 22 }, (_, i) => [String(i + 1), 4_000])))
  assert.equal(thin.markers, 88_000)
  assert.ok(notEnoughFile(thin, C), '88,000 markers spread over 22 autosomes reads no chromosome')

  // A WHOLE FILE IS NEVER REFUSED, which is withdrawal criterion 2 of the rule.
  assert.equal(notEnoughFile(held(C as Record<string, number>), C), null)

  // A CHIP WHOSE PER-CHROMOSOME COUNTS ARE NOT CARRIED IS NOT ASKED. fileScope.UNCHECKED already
  // says completeness is not checked there, and a question that cannot be put is not a refusal.
  assert.equal(cytoSnp12(new Map()).CHROM_MARKERS, null)
  assert.equal(notEnoughFile(cut, null), null)
  // And a file with no autosomal row at all keeps its own older cause rather than this one.
  assert.equal(notEnoughFile(emptyChipTally(), C), null)
  const none = recogniseChip(emptyChipTally(), noBuild)
  assert.equal(none.proven, false)
  if (none.proven) throw new Error('unreachable')
  assert.match(none.text, /no markers on chromosomes 1 to 22/)
}

console.log('platform.check: ok')
