// plink's two filesets, converted to the one table. Run: node --experimental-strip-types src/plink.check.ts
//
// One set of genotypes is written twice, once as the binary trio and once as the text pair, and the
// two must give the same rows: the binary form says which allele a call is homozygous for by a code
// relative to its variant table, and the text form says it in nucleotides, so a reader that gets R3
// of the rule file wrong gives the two files different answers on the same data.
//
// The other thing this check holds: a plink fileset carries NO intensity in any of its forms, so
// every row leaves both normalised channels null AND both columns are named missing. Downstream the
// absence is what makes the copy-number code refuse, and a zero there would have it read a number
// nothing measured.
import assert from 'node:assert/strict'
import { LENGTH_DISAGREES, ONE_ALLELE, SAMPLE_MAJOR, alleleA, plinkRole, plinkRows } from './plink.ts'
import { NOT_A_FILESET, readFileset } from './reader.ts'
import { missingColumn } from './platform.ts'

const bytes = (s: string) => new TextEncoder().encode(s)

// Five variants over three samples. The fourth is the case a careless reader gets wrong: its
// variant table names the alleles in the order T then C, so the code for "homozygous for the first
// allele" is the B homozygote and not the A one. The fifth names one allele and must be dropped.
const BIM = ['1 rs1 0 1000 A G', '1 rs2 0 2000 G A', '2 rs3 0 3000 C T',
  '23 rs4 0 4000 T C', '3 rs5 0 5000 0 A'].join('\n')
const FAM = ['F1 S1 0 0 1 -9', 'F1 S2 0 0 2 -9', 'F2 S3 0 0 1 -9'].join('\n')
const MAP = ['1 rs1 0 1000', '1 rs2 0 2000', '2 rs3 0 3000', '23 rs4 0 4000', '3 rs5 0 5000'].join('\n')
// Sample 1 then 2 then 3 in the low bits of each byte: 0 homozygous for the first allele, 1 missing,
// 2 heterozygous, 3 homozygous for the second.
const BED = new Uint8Array([0x6c, 0x1b, 0x01, 40, 40, 42, 43, 0])
const PED = [
  'F1 S1 0 0 1 -9  A A  G G  C T  C C  A A',
  'F1 S2 0 0 2 -9  A G  G A  C T  T C  A A',
  'F2 S3 0 0 1 -9  A G  G A  C T  T C  A A',
].join('\n')

/** What both filesets must say, taken from the data and not from either reader. */
const WANT = [
  { probesetId: 'rs1', chrom: '1', pos: 1000, genotype: 'AA', alleles: ['A', 'G'] },
  { probesetId: 'rs2', chrom: '1', pos: 2000, genotype: 'BB', alleles: ['A', 'G'] },
  { probesetId: 'rs3', chrom: '2', pos: 3000, genotype: 'AB', alleles: ['C', 'T'] },
  { probesetId: 'rs4', chrom: 'X', pos: 4000, genotype: 'AA', alleles: ['C', 'T'] },
]

// ---------------------------------------------------------------- which file is which, from bytes
{
  assert.equal(plinkRole(BED), 'bed')
  assert.equal(plinkRole(bytes(BIM)), 'bim')
  assert.equal(plinkRole(bytes(FAM)), 'fam')
  assert.equal(plinkRole(bytes(MAP)), 'map')
  assert.equal(plinkRole(bytes(PED)), 'ped')
  assert.equal(plinkRole(bytes('not a plink file at all\n')), null,
    'six columns of prose is not a sample table')
  console.log('plink: each file of a fileset recognised from its own content')
}

// ---------------------------------------------------------------- the two forms give one table
for (const [form, parts] of [
  ['plink-bed', [BED, bytes(BIM), bytes(FAM)]],
  ['plink-ped', [bytes(PED), bytes(MAP)]],
] as const) {
  // In any order: a caller hands over the files it was given, not a sorted fileset.
  for (const order of [parts, [...parts].reverse()]) {
    const r = plinkRows(order)
    assert.ok(r, `${form}: the fileset reads`)
    assert.equal(r.format, form)
    assert.deepEqual(r.samples, ['S1', 'S2', 'S3'], `${form}: every sample named`)
    assert.deepEqual(r.rows.map((x) => ({
      probesetId: x.probesetId, chrom: x.chrom, pos: x.pos, genotype: x.genotype,
      alleles: [...(x.alleles ?? [])],
    })), WANT, `${form}: the same rows as the other form`)
    // A variant naming one allele is dropped by name, never read as a homozygote of a label this
    // file alone would pick.
    assert.deepEqual(r.dropped, { [ONE_ALLELE]: 1 }, `${form}: the monomorphic variant dropped by name`)
    // NO INTENSITY IN A PLINK FILESET, so nothing is reported as having measured one.
    for (const x of r.rows) {
      assert.equal(x.log2R, null); assert.equal(x.baf, null)
      assert.equal(x.x, null); assert.equal(x.y, null)
      assert.equal(x.unreadableGenotype, false)
    }
    assert.deepEqual(r.missing, [missingColumn('log2r'), missingColumn('baf')],
      `${form}: both channels named as missing rather than dropped in silence`)
  }
  console.log(`${form}: ${WANT.length} rows, one variant dropped by name, no intensity claimed`)
}

// ---------------------------------------------------------------- R3, stated as its own rule
{
  // The order the file lists the alleles in does not decide which is A, so two files of one run
  // that see the same two alleles agree without being read together.
  assert.equal(alleleA('G', 'A'), 'A')
  assert.equal(alleleA('A', 'G'), 'A')
  assert.equal(alleleA('T', 'C'), 'C')
  // Fewer than two named alleles: no assignment, so the caller drops the variant.
  assert.equal(alleleA('0', 'A'), null)
  assert.equal(alleleA('A', 'A'), null)
  assert.equal(alleleA('A', ''), null)
  console.log('plink: allele A is the alphabetically earlier of the two named alleles')
}

// ---------------------------------------------------------------- the ambiguity the length settles
{
  // Alleles recoded to 1 and 2 make the variant table look exactly like the sample table: both are
  // six fields opening with something that reads as a chromosome. Only the binary file's length
  // separates them, and it must do so whichever order the pair arrives in.
  const bim2 = bytes(['1 rs1 0 1000 1 2', '1 rs2 0 2000 1 2', '2 rs3 0 3000 1 2',
    '23 rs4 0 4000 1 2', '3 rs5 0 5000 1 2'].join('\n'))
  const fam2 = bytes(['1 1 0 0 1 1', '1 2 0 0 2 1', '2 3 0 0 1 1'].join('\n'))
  assert.equal(plinkRole(fam2), 'bim', 'the sample table is not separable from the variant table alone')
  for (const order of [[BED, bim2, fam2], [BED, fam2, bim2]]) {
    const r = plinkRows(order)
    assert.ok(r)
    assert.equal(r.rows.length, 5, 'five variants over three samples, as the length says')
    assert.deepEqual(r.samples, ['1', '2', '3'])
  }
  console.log('plink: the six-field ambiguity settled on the binary file length, in either order')
}

// ---------------------------------------------------------------- what is refused rather than read
{
  // One sample at a time rather than one variant at a time. Read the wrong way round this returns
  // one marker's genotypes as one sample's, which nothing downstream could notice.
  const major = new Uint8Array([...BED])
  major[2] = 0
  const t = plinkRows([major, bytes(BIM), bytes(FAM)])
  assert.ok(t)
  assert.deepEqual(t.rows, [])
  assert.deepEqual(t.dropped, { [SAMPLE_MAJOR]: 1 })

  // A binary file whose length fits neither count: the fileset is not one fileset.
  const short = new Uint8Array([0x6c, 0x1b, 0x01, 40, 40])
  const s = plinkRows([short, bytes(BIM), bytes(FAM)])
  assert.ok(s)
  assert.deepEqual(s.rows, [])
  assert.deepEqual(s.dropped, { [LENGTH_DISAGREES]: 1 })

  // Files that are not a fileset at all: null, so a caller refuses in its own words rather than
  // being handed an empty table that reads as a file holding no markers.
  assert.equal(plinkRows([bytes(BIM)]), null)
  assert.equal(plinkRows([bytes(PED)]), null)
  assert.equal(plinkRows([]), null)
  console.log('plink: a transposed file, a length that disagrees and an incomplete set are refused')
}

// ---------------------------------------------------------------- a variant on no chromosome
{
  const bim = bytes(['0 rs1 0 1000 A G', '1 rs2 0 2000 G A'].join('\n'))
  const fam = bytes(['F1 S1 0 0 1 -9'].join('\n'))
  const bed = new Uint8Array([0x6c, 0x1b, 0x01, 0, 0])
  const r = plinkRows([bed, bim, fam])
  assert.ok(r)
  assert.deepEqual(r.rows.map((x) => x.probesetId), ['rs2'], 'an unplaced variant is not a row')
  assert.equal(Object.values(r.dropped)[0], 1)
  console.log('plink: an unplaced variant dropped by name')
}

// ---------------------------------------------------------------- the door a caller goes through
{
  // The conversion module reports what it read; the refusals a caller acts on are assembled once,
  // beside the single-file reader's, so no caller has to put them together itself.
  const whole = readFileset([BED, bytes(BIM), bytes(FAM)])
  assert.equal(whole.format, 'plink-bed')
  assert.match(whole.refusal ?? '', /3 samples/, 'three samples in one set is the many-samples refusal')
  assert.equal(whole.rows.length, WANT.length)
  const one = readFileset([new Uint8Array([0x6c, 0x1b, 0x01, 0, 0]),
    bytes(['0 rs1 0 1000 A G', '1 rs2 0 2000 G A'].join('\n')), bytes('F1 S1 0 0 1 -9')])
  assert.equal(one.refusal, null, 'one sample is no refusal')
  // Files that are not a set: refused by name, not handed back as a table of no markers.
  const part = readFileset([bytes(BIM)])
  assert.equal(part.format, null)
  assert.equal(part.refusal, NOT_A_FILESET)
  assert.deepEqual(part.rows, [])
  console.log('plink: the fileset door carries the same two refusals a single file gets')
}

console.log('plink.check: ok')
