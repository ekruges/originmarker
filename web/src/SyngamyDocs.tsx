import { type ReactNode } from 'react'
import { Alert, Anchor, Code, List, Table, Text, Title } from '@mantine/core'
import { CITATIONS, formatCitation } from './citations'
import type { Health } from './api'
import { EXAMPLE_CITATION, EXAMPLE_FILES, EXAMPLE_MARKERS, EXAMPLE_SETS, EXAMPLE_STRIDE } from './examples'
import { DocsShell, docsHelpers, docsSectionFromHash, type DocSection } from './DocsShell'
import { AXIOM, COLUMN_NAMES, CYTOSNP12_NAME, NOT_VALIDATED_TEXT, PROVEN_CHIP } from './platform'
import { NOT_PLACED_TAG } from './timing'
import { END_BP, FRAGILE_SITES } from './fragileSites'
import { NO_PARENT_TABLE_SAYS } from './pageSays'
import { ARM_MARGIN_BP } from './overview'
import { REST_MIN_MARKERS } from './partLost'
import { ABSENCE_ERROR_FLOOR, ABSENCE_MARGIN, BAF_EXTREME_FLOOR, CALL_RATE_FLOOR, CHROM_MIN_MARKERS, HET_BAND_EXCESS, HET_BAND_HI, HET_BAND_LO, pct } from './parentage'
import { COMPLEX_CALL_RATE, CONSANGUINITY_CHROMOSOMES, UPD_NO_STRETCH_RATE } from './abnormalities'
import { ALLELE_GAIN_MIN_INFORMATIVE, HETERO_ABSOLUTE_MIN, MIN_INFORMATIVE_DEFAULT, PAIR_DIRECTION_P } from './gainOrigin'
import { WINDOW_SAYS, MIN_SEGMENT_MARKERS, NULL_FLOOR, SEGMENT_GAIN_SHIFT, SEGMENT_LRR_SHIFT, SEGMENT_LRT } from './segments'
import { DIPLOID_MIN, HAPLOID_MAX, ONE_PARENT_DIPLOID_MIN, ONE_PARENT_HAPLOID_MAX } from './obligateHet'
import { CALL_POSTERIOR } from './oneParentOrigin'
import { VETO_MAX_F } from './originPosterior'
import { ALPHA } from './comparison'
import { MIN_REGIONS } from './features'
import { BULK_MAX_BAF_SD } from './stage'

/**
 * Syngamy's own documentation, on the same furniture as the panel docs and at its own route.
 *
 * It is a separate page rather than more sections in the other one because it answers a
 * different question. The panel docs are about choosing markers before an experiment; this is
 * about reading arrays after one. A reader arrives here already holding files.
 */

const ORDER = Object.keys(CITATIONS)
const numberOf = (id: string) => ORDER.indexOf(id) + 1

const PREFIX = 'syngamy-docs'
const docHref = (id: string) => `#/${PREFIX}/${id}`

export const synSectionFromHash = (hash: string): string => docsSectionFromHash(PREFIX, hash)

function Ref({ id }: { id: string }) {
  const n = numberOf(id)
  if (n < 1) return null
  return (
    <Anchor
      href={docHref(`ref-${id}`)} className="om-mono" style={{ fontSize: 11 }}
      aria-label={`reference ${n}`}
    >
      [{n}]
    </Anchor>
  )
}

export const SECTIONS: DocSection[] = [
  { id: 'what', label: 'What this answers', group: 'Overview' },
  { id: 'why', label: 'Why the variant site cannot answer it', group: 'Overview' },
  { id: 'biology', label: 'The biology, from first principles', group: 'Overview' },
  { id: 'array', label: 'What a SNP array actually measures', group: 'Overview' },
  { id: 'using', label: 'Using the page', group: 'Overview' },
  { id: 'formats', label: 'File formats it accepts', group: 'Overview' },
  { id: 'axes', label: 'The three measurements', group: 'Method' },
  { id: 'bound', label: 'The noise bound, derived per sample', group: 'Method' },
  { id: 'unrelated', label: 'The constant that had to be abandoned', group: 'Method' },
  { id: 'classes', label: 'Reading the verdict', group: 'Method' },
  { id: 'band', label: 'The uncalled band', group: 'Method' },
  { id: 'chrx', label: 'Sperm type from chrX, not chrY', group: 'Method' },
  { id: 'oocyte', label: 'Adding the oocyte donor', group: 'Method' },
  { id: 'inferred', label: 'When the donor array is reconstructed', group: 'Method' },
  { id: 'locus', label: 'The per-locus deletion test', group: 'Method' },
  { id: 'confidence', label: 'Confidence, and why no percentage', group: 'Method' },
  { id: 'gates', label: 'Quality gates', group: 'Quality checks' },
  { id: 'assembly', label: 'Assembly detection, and no liftOver', group: 'Quality checks' },
  { id: 'chrom', label: 'Per-chromosome and segmental results', group: 'Chromosomal changes' },
  { id: 'aneuploidy', label: 'Aneuploidy: whole chromosomes', group: 'Chromosomal changes' },
  { id: 'changelist', label: 'The change list, and what each row says', group: 'Chromosomal changes' },
  { id: 'breakpoints', label: 'How precisely a breakpoint is placed', group: 'Chromosomal changes' },
  { id: 'gainorigin', label: 'Where an extra copy came from', group: 'Chromosomal changes' },
  { id: 'alleleGain', label: 'An extra whole chromosome, from the alleles', group: 'Chromosomal changes' },
  { id: 'segments', label: 'Chromosomal change: segments', group: 'Chromosomal changes' },
  { id: 'contribution', label: 'One parent or two, per chromosome', group: 'Chromosomal changes' },
  { id: 'oneparent', label: 'Parental origin from one parent', group: 'Chromosomal changes' },
  { id: 'dosage', label: 'Whole chromosomes, from allele dosage', group: 'Chromosomal changes' },
  { id: 'taxonomy', label: 'Every class, and the ones that cannot be answered', group: 'Chromosomal changes' },
  { id: 'comparison', label: 'Feature comparison, and why it is optional', group: 'Chromosomal changes' },
  { id: 'stage', label: 'Material, amplification and stage', group: 'Reference' },
  { id: 'report', label: 'The report, and how to cite it', group: 'Reference' },
  { id: 'examples', label: 'The bundled example data', group: 'Reference' },
  { id: 'backend', label: 'What the backend adds', group: 'Reference' },
  { id: 'cli', label: 'Command line', group: 'Reference' },
  { id: 'validation', label: 'Validation record', group: 'Reference' },
  { id: 'limits', label: 'Scope and limits', group: 'Reference' },
  { id: 'privacy', label: 'Privacy and data handling', group: 'Reference' },
  { id: 'references', label: 'References', group: 'Reference' },
]

const { Section, SecRef } = docsHelpers(PREFIX, SECTIONS)

export function SyngamyDocsPage({ health }: { health: Health | null }) {
  return (
    <DocsShell
      prefix={PREFIX}
      sections={SECTIONS}
      health={health}
      title="Syngamy documentation"
      subtitle={
        <>
          Which parent contributed the genome in this sample, from SNP array genotypes.
          Research use only, not a clinical diagnostic.
        </>
      }
      siblings={[
        { label: 'Germline documentation', href: '#/germline-docs' },
        { label: 'Panel documentation', href: '#/docs' },
      ]}
    >

        {/* --- 1 ------------------------------------------------------------------------- */}
        <Section id="what" title="What this answers">
          <Text mb={8} fw={600}>
            The open question this is aimed at: which parental genome a MITOTIC segmental change
            fell on. Whole-chromosome aneuploidy is already known to be overwhelmingly maternal and
            maternal-age dependent, and segmental imbalance is already known to be predominantly
            paternal, so re-deriving either validates the tool rather than adding biology. What is
            open is the parental split of post-zygotic segmental events specifically, and it is
            open for a structural reason: haplotype methods DEFINE a mitotic event as one showing a
            normal biparental haplotype pattern, so the method that yields the meiotic parental
            split cannot in principle yield the mitotic one. A self-referenced allele-dosage
            channel does not carry that definition, which is what makes this the contribution
            rather than a weaker version of karyomapping.
          </Text>
          <Text mb={8}>
            You have a sample from an experiment that is already finished: an embryo, a
            blastomere, a cell line. You may also have an array from the sperm donor, the oocyte donor or both. The question
            is which of the two parental genomes is present in that sample, and on which
            chromosomes. Syngamy answers it from the genotypes alone.
          </Text>
          <Text mb={8}>
            The three outcomes it separates are:
          </Text>
          <List size="sm" spacing={4} mb={10}>
            <List.Item>
              <b>Biparental.</b> Both parents contributed. The ordinary case.
            </List.Item>
            <List.Item>
              <b>Androgenetic.</b> Only the sperm donor&apos;s genome is present. The maternal
              complement is missing, and what is there traces entirely to him.
            </List.Item>
            <List.Item>
              <b>Gynogenetic.</b> No paternal contribution anywhere. Only the maternal genome.
            </List.Item>
          </List>
          <Text mb={8}>
            With an oocyte donor array as well, a fourth outcome becomes reachable:{' '}
            <b>neither parent</b>, meaning the sample belongs to neither of the two people you
            declared. See <SecRef id="oocyte" />.
          </Text>
          <Text>
            It also reports which parts of a genome are missing rather than only whether any of
            it is, so a paternal contribution present on twenty-one chromosomes and absent on one
            reads as that rather than as &quot;present&quot;. See <SecRef id="chrom" />.
          </Text>
        </Section>

        {/* --- 2 ------------------------------------------------------------------------- */}
        <Section id="why" title="Why the variant site cannot answer it">
          <Text mb={8}>
            Suppose an embryo carried a paternal mutation and, after editing, the site reads
            wild-type. Two histories produce that reading and they are not the same result:
          </Text>
          <List size="sm" spacing={4} mb={10} type="ordered">
            <List.Item>
              The mutant allele was <b>repaired</b> to wild-type, and the embryo now carries two
              wild-type copies, one from each parent.
            </List.Item>
            <List.Item>
              The mutant allele was <b>lost</b>. The paternal chromosome carrying it was cut and
              not restored, so what remains is the maternal wild-type copy alone. The site reads
              wild-type because there is only one allele left to read.
            </List.Item>
          </List>
          <Text mb={8}>
            An assay that looks only at the variant site cannot distinguish these, because both
            give the same base at that position. This is not hypothetical: it is the substance of
            a published disagreement about whether human embryos perform inter-homologue repair{' '}
            <Ref id="ma_2017" /> <Ref id="egli_2018" />, and subsequent work found that Cas9
            cleavage in human embryos frequently removes the cut chromosome in segments up to a
            whole arm rather than repairing it <Ref id="zuccaro_2020" />.
          </Text>
          <Text mb={8}>
            Markers away from the cut site separate the two. They were not the editing target, so
            whatever happened at the variant, they still report which parental chromosome is
            physically present. If the paternal chromosome is gone, every paternal-only allele
            along it is gone with it, and that is a signal spread over thousands of markers rather
            than one base.
          </Text>
          <Alert color="blue" p="xs" mb={4}>
            <Text size="xs">
              This is the same logic the panel half of this tool builds panels for, run in the
              opposite direction. There, you choose flanking markers before an experiment. Here,
              you already have genome-wide genotypes and read origin off them directly.
            </Text>
          </Alert>
        </Section>

        {/* --- 3 ------------------------------------------------------------------------- */}
        <Section id="biology" title="The biology, from first principles">
          <Text mb={8}>
            If you already know this, skip to <SecRef id="array" />. Nothing below is unusual, but
            every later section depends on it being precise.
          </Text>
          <Title order={3} mt={14} mb={4}>Two copies, one from each parent</Title>
          <Text mb={8}>
            A human somatic cell carries 22 pairs of autosomes plus two sex chromosomes. At any
            given position you therefore have two alleles. One came from the egg, one from the
            sperm. At a SNP with two variants, conventionally called A and B, your genotype at
            that position is AA, AB or BB. AB is <b>heterozygous</b>: you carry one of each. AA
            and BB are <b>homozygous</b>.
          </Text>
          <Title order={3} mt={14} mb={4}>Syngamy</Title>
          <Text mb={8}>
            Syngamy is the fusion of the two gametic nuclei at fertilisation, the moment the
            single-copy egg genome and the single-copy sperm genome become one two-copy genome.
            The tool is named for it because everything it reports is a statement about whether
            that fusion happened and what survived it.
          </Text>
          <Title order={3} mt={14} mb={4}>Obligate alleles</Title>
          <Text mb={8}>
            The whole method turns on one observation. Take a marker where the sperm donor is
            homozygous, say AA. Every sperm he produces carries an A at that marker, without
            exception, because he has nothing else to give. So if a sample inherited a paternal
            genome, it <b>must</b> carry at least one A there. That A is his <b>obligate
            allele</b>.
          </Text>
          <Text mb={8}>
            Now look at the sample. If it reads BB, it carries no A, and it therefore cannot have
            inherited that stretch of chromosome from him. One such marker is noise. Ten thousand
            of them, on a chromosome where he is homozygous at each, is not.
          </Text>
          <Text mb={8}>
            Markers where he is <b>heterozygous</b> (AB) are useless for this test in the other
            direction: he could have transmitted either allele, so seeing either one in the sample
            proves nothing. They are excluded from the absence measurement entirely, which is why
            the tool reports an &quot;informative&quot; marker count well below the number of
            markers on the chip.
          </Text>
          <Title order={3} mt={14} mb={4}>Androgenote and gynogenote</Title>
          <Text mb={8}>
            An <b>androgenote</b> has only paternal chromosomes. This arises when the egg genome
            fails to participate, and the paternal set is typically then duplicated, giving a
            genome that is two identical paternal copies and therefore homozygous nearly
            everywhere. A <b>gynogenote</b> is the mirror image: only maternal chromosomes.
            Neither is viable, and both are relevant here because both occur in embryo experiments
            and both can be mistaken for something else if you look only at the variant site.
          </Text>
          <Text>
            Homozygosity is why the tool measures zygosity separately from parentage. A genome
            that is homozygous almost everywhere has one allele per position, so it cannot also
            hold a second parent&apos;s complement, whatever the other measurements suggest.
          </Text>
        </Section>

        {/* --- 4 ------------------------------------------------------------------------- */}
        <Section id="array" title="What a SNP array actually measures">
          <Text mb={8}>
            An array does not read bases. It measures fluorescence from two probes per marker, one
            for each allele, and a clustering model turns the pair of intensities into a call. Two
            derived quantities matter here, and knowing what they are makes the rest of this page
            readable.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Tbody>
                <ExRow
                  k="Genotype call"
                  v="AA, AB, BB, or no-call. A no-call means the point fell outside every cluster, so the platform declined to call it. At one marker it is not evidence of anything; it is a measurement that failed. A chromosome whose calls collapse together is read as a copy change."
                />
                <ExRow
                  k="B-allele frequency (BAF)"
                  v="The fraction of signal coming from the B probe, between 0 and 1. A true AA sits near 0, BB near 1, and a heterozygote near 0.5. It is continuous, so it survives a genotype call being dropped."
                />
                <ExRow
                  k="Log R ratio"
                  v="Total intensity against a reference, which reports copy number. Read for whole-chromosome and segment copy changes, the sex chromosomes and copy-neutral loss of heterozygosity; not used to call parentage. The allele-coding check reads BAF, not this."
                />
              </Table.Tbody>
            </Table>
          </Wide>
          <Title order={3} mt={14} mb={4}>Allele dropout, and why it dominates</Title>
          <Text mb={8}>
            An embryo biopsy is a handful of cells, sometimes one. There is not enough DNA to
            hybridise, so it is amplified first, and amplification is uneven: one of the two
            alleles at a position may be amplified far less than the other, or not at all. When
            that happens a genuine AB is measured as AA or BB. This is <b>allele dropout</b>, and
            it is the single largest source of error in this entire workflow{' '}
            <Ref id="ado" /> <Ref id="natesan_2014" />.
          </Text>
          <Text mb={8}>
            Its consequence is precise and worth stating carefully, because the whole calibration
            in <SecRef id="bound" /> follows from it. Dropout can manufacture a false
            paternal-absence call, but only by one route: the sample was genuinely heterozygous,
            the paternal allele dropped, and the call became homozygous for the maternal one. It
            cannot manufacture absence at a marker where the sample is genuinely homozygous,
            because there is no second allele to lose.
          </Text>
          <Alert color="blue" p="xs" mb={4}>
            <Text size="xs">
              BAF survives dropout in a way the genotype call does not. A dropped heterozygote
              still has intensity from both probes, so its BAF still sits mid-band even though its
              genotype was called homozygous or not at all. That is why zygosity is read from BAF,
              and why the BAF band is counted <i>before</i> no-calls are discarded.
            </Text>
          </Alert>
        </Section>

        {/* --- 5 ------------------------------------------------------------------------- */}
        <Section id="using" title="Using the page">
          <Text mb={10}>
            Four steps. Nothing is uploaded at any point, so the only cost of a run is your own
            machine&apos;s time.
          </Text>

          <Title order={3} mt={14} mb={4}>1. Add the files</Title>
          <Text mb={8}>
            Drop array exports on the box, or use <b>Add files</b>. Each becomes a chip. Every
            file is read and profiled the moment it lands, before anything is compared, so the
            chip shows a shape and a quality read immediately: marker count, call rate, the sex call on a file labelled as a parent,
            and a small per-chromosome heterozygosity track. Nothing in that first pass needs a
            donor, which is why it can run on drop.
          </Text>
          <Text mb={8}>
            The <b>Examples</b> buttons load a public run instead. See <SecRef id="examples" />.
          </Text>

          <Title order={3} mt={14} mb={4}>2. Label them</Title>
          <Text mb={8}>
            Each chip carries a three-way control: <Code>sperm</Code>, <Code>oocyte</Code>,{' '}
            <Code>sample</Code>. Either parent alone is enough, and a run with neither reads what needs no
            parent and names none. Several files may be labelled sperm: the run then names the one
            whose genome is in the samples. One may be the oocyte
            donor, which is optional and strongly recommended. Everything else is a sample. The
            first file added is guessed to be the sperm donor and the rest samples; correct it on
            the chip.
          </Text>
          <Alert color="orange" p="xs" mb={10}>
            <Text size="xs">
              Labelling is the input the tool can check least, and it is the one that matters
              most. A sample labelled as the donor produces a confident, wrong, entirely
              plausible answer. The tool checks that a file labelled sperm carries a Y and one
              labelled oocyte does not, and names no parent when they disagree. It asks whether
              the parental array is a parent of each sample, where the material can separate a
              parent from a stranger. With both parents supplied it checks that they are two
              different people (see <SecRef id="oocyte" />). Past that, nothing can tell it that
              the file you called the sperm donor is the right man.
            </Text>
          </Alert>

          <Title order={3} mt={14} mb={4}>3. Run</Title>
          <Text mb={8}>
            The parent files are read once and held as one call per marker. Each sample is then
            streamed against them, and its genotypes are kept for the run because cells of one
            embryo are read against each other, so memory grows with the number of samples. The run log records every stage, and downloads as a text file with
            a build and debug footer.
          </Text>

          <Title order={3} mt={14} mb={4}>4. Read the result</Title>
          <Text mb={8}>
            Each sample gets a card: what was found in large type with the number of changes, one
            line under it, the changes with one word each (found two ways, consistent, one
            reading, also seen, or position only with no parent loaded), the figure of every chromosome, and a <b>How this was read</b> toggle opening
            how sure each word is, the evidence tables, the quality read and every gate. <b>Report (PDF)</b> then writes the whole thing out. See{' '}
            <SecRef id="report" />.
          </Text>
        </Section>

        {/* --- 6 ------------------------------------------------------------------------- */}
        <Section id="formats" title="File formats it accepts">
          <Text mb={8}>
            The browser reads four layouts, one sample per file: an Axiom export; an Illumina
            Final Report (an optional <Code>[Header]</Code> block, then rows with{' '}
            <Code>SNP Name</Code>, <Code>Allele1 - AB</Code>, <Code>Allele2 - AB</Code>,{' '}
            <Code>Chr</Code> and <Code>Position</Code>); a genotype, B allele fraction and log R
            ratio table (<Code>Name</Code>, <Code>Chr</Code>, <Code>Position</Code>, then{' '}
            <Code>&lt;id&gt;.GType</Code>, <Code>&lt;id&gt;.B Allele Freq</Code>,{' '}
            <Code>&lt;id&gt;.Log R Ratio</Code>); and a VCF whose FORMAT carries GT, BAF and LRR.
            A file holding more than one sample is refused with the count. A file must also be
            recognised from its markers as the {PROVEN_CHIP} chip, or it is refused with the
            cause. The delimiter is sniffed rather than assumed: tab and comma are both handled.
            For an Axiom export four columns are required; the rest are used when present and
            their absence is reported rather than guessed around.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th style={{ width: 170 }}>Column</Table.Th>
                  <Table.Th style={{ width: 90 }}>Needed</Table.Th>
                  <Table.Th>Also accepted as</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <Table.Tr>
                  <Table.Td className="om-mono">probeset_id</Table.Td>
                  <Table.Td>required</Table.Td>
                  <Table.Td>{COLUMN_NAMES.probeset_id.slice(1).join(', ')}: the marker identifier files are joined on</Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td className="om-mono">chr, position</Table.Td>
                  <Table.Td>required</Table.Td>
                  <Table.Td>used for per-chromosome results and assembly detection</Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td className="om-mono">genotype</Table.Td>
                  <Table.Td>required</Table.Td>
                  <Table.Td>
                    AA/AB/BB, Axiom numeric codes 0/1/2/-1, and the usual no-call tokens
                    (NC, --, ---, ?, .). Nucleotide pairs are refused rather than assigned:
                    see below.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td className="om-mono">baf</Table.Td>
                  <Table.Td>strongly wanted</Table.Td>
                  <Table.Td className="om-mono">{COLUMN_NAMES.baf.slice(1).join(', ')}</Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td className="om-mono">log2r</Table.Td>
                  <Table.Td>optional</Table.Td>
                  <Table.Td className="om-mono">
                    {COLUMN_NAMES.log2r.slice(1).join(', ')}
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td className="om-mono">copy_number</Table.Td>
                  <Table.Td>optional</Table.Td>
                  <Table.Td className="om-mono">copynumber, cn</Table.Td>
                </Table.Tr>
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            The alias lists are not decoration. The same UK Biobank Axiom array ships as a
            tab-separated <Code>.CEL.probes.txt</Code> writing <Code>log2R</Code> in one dataset
            and a comma-separated <Code>.CEL.txt</Code> writing{' '}
            <Code>normalized_intensity</Code> in another, from the same lab, with the columns in a
            different order. Matching one spelling would silently drop the entire intensity
            channel on the other.
          </Text>
          <Title order={3} mt={14} mb={4}>Without BAF</Title>
          <Text mb={8}>
            Zygosity falls back to genotype heterozygosity, which is the weaker measure because
            dropout attacks it directly, and the result carries a stated limit saying so. Supply
            BAF where you can.
          </Text>
          <Title order={3} mt={14} mb={4}>Nucleotide genotypes are refused here</Title>
          <Text mb={8}>
            A file writing <Code>AG</Code> rather than <Code>AB</Code> has no inherent A/B
            assignment: which nucleotide is &quot;A&quot; is a per-marker convention. Harmonising
            those must pool across every file in the run, never per file, or two files can be
            assigned opposite conventions at the same marker and every comparison at it becomes
            garbage. This page reads one file at a time and cannot pool, so it refuses such a
            file and says so on the <b>genotype format</b> gate rather than assigning a
            convention it cannot justify. The Python package pools them across the samples of one PLINK <Code>.ped</Code> file; its
            command line reads every other file alone and does not pool across files. See{' '}
            <SecRef id="backend" />.
          </Text>
          <Title order={3} mt={14} mb={4}>Beyond the browser</Title>
          <Text>
            The <Code>om</Code> command line runs this page&apos;s reader, and given a second
            chip&apos;s maps (<Code>--marker-map</Code>, <Code>--id-map</Code>) also reads that
            chip. The Python package (<SecRef id="cli" />) additionally reads VCF with read depth
            (GT, AD and DP fields), Illumina FinalReport in wide and long layouts including the
            bracketed header preamble, HapMap raw exports, and PLINK binary{' '}
            <Code>.bed/.bim/.fam</Code> and text <Code>.ped/.map</Code>. It also reads
            structural-variant VCFs (see <SecRef id="backend" />).
          </Text>
          <Title order={3} mt={14} mb={4}>One chip, one profile</Title>
          <Text mb={8}>
            Every number of the scoring that is a fact about the chip (its heterozygosity, call rate,
            drop-out, intensity and allele-fraction scales, its marker density and its stage rungs)
            lives in one profile, and a run takes the profile of the chip its arrays are recognised
            as. The page reads the {PROVEN_CHIP} chip, recognised from its markers. A file from
            another chip is refused with each cause that can be named, and a run whose arrays are
            not all one chip is refused, because parents and cells are matched marker by marker. A
            file with no position on GRCh37 drops its rows under that named cause unless a marker
            map is given.
          </Text>
          <Text mb={8}>
            <b>A second chip, {CYTOSNP12_NAME}, on the command line.</b> Its profile is measured on
            the 8 parents and 21 day-4 cells of the public series GSE60909. Its files are on NCBI36,
            so the map that places its markers on GRCh37 and the map that joins them to the founder
            panel are inputs, given as <Code>--marker-map</Code> and <Code>--id-map</Code>; neither
            ships with the tool, and nothing from the chip maker&apos;s manifest does. A field the
            series could not measure keeps the {PROVEN_CHIP} value and every surface that uses it
            prints <i>{NOT_VALIDATED_TEXT}</i>. The haploid reading is one of them: the series holds
            no haploid material. Drop-out is heavy on this material, so few changes are found:
            scored once and blind on 68 further cells of the series with both parents, 16 of 39
            stated changes were found, none of the wrong kind, and the parent was named right on 2
            and wrong on none (CHANGELOG 6.31.0).
          </Text>
        </Section>

        {/* --- 7 ------------------------------------------------------------------------- */}
        <Section id="axes" title="The three measurements">
          <Text mb={10}>
            Every call comes from three numbers, and each is compared against a reference derived
            from the data in front of it rather than a constant fitted somewhere else. That is the
            central design decision of this tool and <SecRef id="unrelated" /> explains what forced
            it.
          </Text>

          <Title order={3} mt={14} mb={4}>1. Paternal absence rate</Title>
          <Text mb={8}>
            Across autosomal markers where the sperm donor is homozygous and the sample is called,
            the fraction at which his obligate allele is missing. This is the axis that carries the
            call: it separates a present paternal genome from an absent one by roughly thirty-fold.
          </Text>
          <Text mb={8}>
            Its reference is the noise bound of <SecRef id="bound" />.
          </Text>

          <Title order={3} mt={14} mb={4}>2. Alleles the donor lacks</Title>
          <Text mb={8}>
            The fraction of called autosomal markers where the sample carries an allele the sperm
            donor does not possess at all. Such an allele came from somewhere else, which means a
            second parent. This is the only axis that can separate a paternal-only genome from a
            biparental one, because his own alleles are present in both cases and absence therefore
            cannot tell them apart.
          </Text>
          <Text mb={8}>
            Its reference is <b>half his heterozygosity</b>, and that is derived rather than
            fitted. A second parent can supply an allele he lacks only at markers where he is
            homozygous, which happens at a rate of{' '}
            <Code>p&sup2;q + q&sup2;p = pq</Code> summed over markers. His own heterozygosity is{' '}
            <Code>2pq</Code> summed over the same markers. So the expected second-parent signal is
            exactly half of a quantity the file already reports.
          </Text>
          <Alert color="orange" p="xs" mb={10}>
            <Text size="xs">
              This axis separates by about 1.6-fold, not thirty. Treat a call that sits near its
              boundary as provisional, and note that the tool says so in the result when it lands
              there.
            </Text>
          </Alert>

          <Title order={3} mt={14} mb={4}>3. Heterozygous BAF band</Title>
          <Text mb={8}>
            The fraction of autosomal markers whose BAF falls between {HET_BAND_LO} and{' '}
            {HET_BAND_HI}. On unamplified DNA a genome with two different parental copies reads 15
            to 16% in that band and a uniparental homozygous genome 1.3 to 3.4%. Amplification puts
            homozygous calls in the band too, so the band is read against the same array&apos;s
            homozygous calls: two parental copies when it sits more than{' '}
            {pct(AXIOM.HET_BAND_EXCESS, 0)} above the band at those calls. The flat{' '}
            {pct(AXIOM.HET_BAND_DIPLOID, 0)} boundary measured on unamplified DNA is used only when
            no homozygous call reads in the band.
          </Text>
          <Text>
            Dropout does not empty this band: a biparental embryo at 33% dropout still reads 22.2%.
            Drop-in does fill it, so zygosity is not read from the band where the array&apos;s
            measured drop-in reaches {pct(AXIOM.HET_BAND_EXCESS, 0)}, or, where drop-in is not
            measured, where the call rate is under {pct(AXIOM.CALL_RATE_FLOOR, 0)}.
          </Text>
        </Section>

        {/* --- 8 ------------------------------------------------------------------------- */}
        <Section id="bound" title="The noise bound, derived per sample">
          <Text mb={8}>
            An absence rate means nothing on its own. Against what? Every sample has its own noise,
            and a sample with 47% of its calls missing will show far more spurious absence than one with 0.4%,
            for reasons that have nothing to do with parentage.
          </Text>
          <Text mb={8}>
            The bound this tool uses is:
          </Text>
          <Wide>
            <Table withTableBorder>
              <Table.Tbody>
                <Table.Tr>
                  <Table.Td className="om-mono" style={{ fontSize: 13 }}>
                    explainable absence = no-call rate &times; heterozygous fraction + {AXIOM.ABSENCE_ERROR_FLOOR}
                  </Table.Td>
                </Table.Tr>
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            It follows directly from <SecRef id="array" />. Dropout manufactures paternal absence
            only by turning a genuinely heterozygous call homozygous while discarding the paternal
            allele. So the rate at which it can do so scales with <b>both</b> how much is dropping
            out and how much of the genome is heterozygous in the first place. Neither term alone
            is a bound: a genome that is homozygous everywhere is immune however much drops out,
            and a genome with no dropout has nothing to inflate.
          </Text>
          <Text mb={8}>
            The trailing {AXIOM.ABSENCE_ERROR_FLOOR} is a residual floor for genotyping error on clean data, measured at
            0.03% and 0.05% on files with essentially no dropout. Without it a near-perfect array
            would have a reference of zero and any single error would exceed it.
          </Text>
          <Title order={3} mt={14} mb={4}>How tightly it holds</Title>
          <Text mb={8}>
            The bound has to cover every true parent-offspring pair without being so loose that it
            covers unrelated ones. Measured against pairs of known relationship:
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th>Sample</Table.Th>
                  <Table.Th ta="right">No-call</Table.Th>
                  <Table.Th ta="right">Het</Table.Th>
                  <Table.Th ta="right">No-call &times; het</Table.Th>
                  <Table.Th ta="right">Observed</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <NumRow c={['PennCNV offspring', '0.4%', '31.8%', '0.13%', '0.05%']} />
                <NumRow c={['Androgenote 02', '13.6%', '1.3%', '0.18%', '0.16%']} />
                <NumRow c={['Androgenote 04', '13.7%', '2.0%', '0.27%', '0.22%']} />
                <NumRow c={['Zuccaro A8', '46.9%', '22.2%', '10.4%', '9.69%']} />
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            The product alone covers every one, before the floor is added, and none by more than a factor of about two and a half. The last
            row is the important one: a true father-offspring pair scoring 9.69% absence, which is
            higher than some genuinely unrelated pairs score. Only a per-sample bound puts that
            number in the right place.
          </Text>
          <Text>
            A call of &quot;absent&quot; requires an absence of at least <b>{ABSENCE_MARGIN} times</b> this bound. See{' '}
            <SecRef id="band" />.
          </Text>
        </Section>

        {/* --- 9 ------------------------------------------------------------------------- */}
        <Section id="unrelated" title="The constant that had to be abandoned">
          <Text mb={8}>
            This section documents a method that was implemented, measured, and discarded. It is
            here because the alternative is the obvious design, and anyone evaluating this tool
            should know it was tried and why it fails.
          </Text>
          <Text mb={8}>
            The obvious approach: two unrelated people mismatch at some characteristic rate, so
            measure that rate once and compare every sample against it. A sample near it is
            unrelated; a sample well below it is the child.
          </Text>
          <Text mb={8}>
            Measured across more than fifty pairs, the &quot;unrelated&quot; rate ranged from{' '}
            <b>6.8% to 50.3%</b>. It is not a constant. It depends on how much ancestry the two
            people happen to share, and on how noisy the file standing in for the father is.
          </Text>
          <Alert color="orange" p="xs" mb={10}>
            <Text size="xs">
              Worse, the two populations overlap. Zuccaro embryo A8 scores 9.69% against its own
              father. Genuinely unrelated pairs in the same dataset score 5.1% to 5.6%. A single
              threshold placed anywhere gets one of those two wrong, and it is not a matter of
              choosing the threshold better: no threshold on that axis separates them.
            </Text>
          </Alert>
          <Text mb={8}>
            The per-sample bound resolves this because it asks a different question. Not &quot;is
            this rate high compared to other people&apos;s rates&quot; but &quot;is this rate
            higher than <i>this file&apos;s own quality</i> can account for&quot;. A8&apos;s 9.69%
            is unremarkable for a sample with 47% of its calls missing and 22% in the heterozygous
            band. The same 9.69% from a clean array, such as the PennCNV offspring above with a
            bound of 0.63%, would be about fifteen-fold over it and would be called absent.
          </Text>
          <Text>
            With that change the tool called 9 of 9 known relationships correctly, with no
            population constant in the call. See <SecRef id="validation" />.
          </Text>
        </Section>

        {/* --- 10 ------------------------------------------------------------------------ */}
        <Section id="classes" title="Reading the verdict">
          <Text mb={8}>
            The class is assembled from the three axes in a fixed order, and zygosity is consulted
            first because it constrains what the others can mean.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th style={{ width: 150 }}>Class</Table.Th>
                  <Table.Th>Reached when</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <Table.Tr>
                  <Table.Td><b>androgenetic</b></Table.Td>
                  <Table.Td>
                    The genome is homozygous (its heterozygous B-allele band exceeds the band at
                    its own homozygous calls by no more than {pct(HET_BAND_EXCESS, 0)}) and the
                    paternal absence rate is at or below the bound. One allele per position, and those alleles are
                    his, so there is no room for a second complement. Zygosity settles this without
                    consulting the narrower axis. Also reached when the genome is diploid, paternal
                    alleles are present, and alleles he lacks fall below the second-parent
                    expectation, which is consistent with two sperm; that case is flagged as
                    provisional in the result.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>gynogenetic</b></Table.Td>
                  <Table.Td>
                    Paternal absence exceeds the bound three-fold. No paternal contribution
                    anywhere. With only the sperm donor supplied this is an inference from his
                    absence, not a measurement of her presence.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>biparental</b></Table.Td>
                  <Table.Td>
                    The genome is diploid, paternal alleles are present, and alleles he lacks
                    exceed half his heterozygosity.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>neither parent</b></Table.Td>
                  <Table.Td>
                    Both parents supplied, and both are absent. Unreachable without an oocyte donor
                    array. See <SecRef id="oocyte" />.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>unclear</b></Table.Td>
                  <Table.Td>
                    The evidence does not separate the options. The stated limits on the result
                    say why, and in the uncalled band they name what would settle it. See{' '}
                    <SecRef id="band" />.
                  </Table.Td>
                </Table.Tr>
              </Table.Tbody>
            </Table>
          </Wide>
          <Text>
            Alongside the class the card reports zygosity, sperm type, the informative marker
            count, and both the observed rate and the reference it was measured against, so the
            margin is visible rather than implied.
          </Text>
        </Section>

        {/* --- 11 ------------------------------------------------------------------------ */}
        <Section id="band" title="The uncalled band">
          <Text mb={8}>
            Between the bound and three times it, nothing is called. This is a deliberate refusal
            and not an oversight.
          </Text>
          <List size="sm" spacing={4} mb={10}>
            <List.Item>
              At or below the bound: <b>present</b>. The absence observed is no more than this
              sample&apos;s own noise can produce.
            </List.Item>
            <List.Item>
              Above three times the bound: <b>absent</b>.
            </List.Item>
            <List.Item>
              In between: <b>uncalled</b>, with the reason stated.
            </List.Item>
          </List>
          <Text mb={8}>
            The band exists because a noisy diploid sample can reach the unrelated range against
            its own parent, as A8 does. In that region the measurement genuinely does not
            distinguish the hypotheses, and reporting a call would be reporting a coin flip with a
            number attached.
          </Text>
          <Text mb={8}>
            The result says what would resolve it, which is almost always the same thing: the other
            parent&apos;s array. That measures dropout directly instead of bounding it, and
            it turns an inference into a measurement.
          </Text>
          <Alert color="orange" p="xs">
            <Text size="xs">
              Adding data can move a call <i>into</i> the uncalled band. If a sample&apos;s array
              is poor enough that the maternal side cannot be resolved on it, supplying the oocyte
              donor changes a confident single-parent call into an honest &quot;unclear&quot;. That
              is the tool working, not failing, and the per-parent rates in the detail view say
              which side is unresolved and by how much.
            </Text>
          </Alert>
        </Section>

        {/* --- 12 ------------------------------------------------------------------------ */}
        <Section id="chrx" title="Sperm type from chrX, not chrY">
          <Text mb={8}>
            The conventional way to ask whether a sperm genome is present is to look for a Y
            chromosome. It does not work, and understanding why is worth a minute because it is
            the concrete thing this tool does that a chrY test cannot.
          </Text>
          <Text mb={8}>
            A sperm carries either an X or a Y, never both. So a sample containing a complete
            paternal genome delivered by an X-bearing sperm has <b>no Y at all</b>. A chrY test
            reads that identically to a sample with no paternal contribution whatsoever. The two
            are opposite findings and the test cannot separate them.
          </Text>
          <Text mb={8}>
            Syngamy reads chrX instead, using the same obligate-allele logic as everywhere else. If
            the sperm donor&apos;s alleles are present on chrX as well as the autosomes, the sperm
            was X-bearing. If they are present on the autosomes but absent on chrX <i>and</i> the
            sample&apos;s chrY reads present on its own markers, it was Y-bearing and the sample
            simply has no paternal X, which
            is ordinary sex determination rather than a loss. That case is labelled{' '}
            <Code>expected absent</Code> and excluded from the loss count.
          </Text>
          <Text mb={8}>
            The chrY half of that is a measurement, not an inference, and the distinction is
            load-bearing. Reading &quot;he must have sent a Y&quot; from the missing X alone is
            circular, and on a sample carrying no chrY at all it would exempt a genuine paternal X
            deletion as ordinary sex determination while asserting a Y chromosome the file does
            not show. Where the paternal X is absent and chrY does not read present, the loss is
            reported as a loss and no sperm type is claimed.
          </Text>
          <Alert color="blue" p="xs" mb={10}>
            <Text size="xs">
              The exemption is strictly paternal. A mother transmits an X to a child of either sex,
              so an absent maternal X is a real finding and is never exempted. The code carries the
              two roles separately for exactly this reason.
            </Text>
          </Alert>
          <Text>
            On one real four-sample set, three of the four had no chrY, so the lab&apos;s existing
            XY test could not separate them. The SNP measurement separated them by 15 to 40-fold:
            one gynogenetic, two androgenetic from X-bearing sperm.
          </Text>
        </Section>

        {/* --- 13 ------------------------------------------------------------------------ */}
        <Section id="oocyte" title="Adding the oocyte donor">
          <Text mb={8}>
            An oocyte donor array is optional. It is also the single highest-value thing you can
            add, and this section is precise about what it buys because &quot;more data is
            better&quot; is not an argument.
          </Text>
          <Text mb={8}>
            With her array, each sample is tallied against both parents in the same pass, by the
            same measurement, and the class is read off the pair. The two rates are comparable only
            because the instrument is identical: the ceiling is a property of the <i>sample</i>, so
            both parents are measured against the same one.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th>Paternal</Table.Th>
                  <Table.Th>Maternal</Table.Th>
                  <Table.Th>Class</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <NumRow plain c={['present', 'present', 'biparental']} />
                <NumRow plain c={['present', 'absent', 'androgenetic']} />
                <NumRow plain c={['absent', 'present', 'gynogenetic']} />
                <NumRow plain c={['absent', 'absent', 'neither parent']} />
                <NumRow plain c={['either unresolved', '', 'unclear']} />
              </Table.Tbody>
            </Table>
          </Wide>
          <Title order={3} mt={14} mb={4}>What only the pair can do</Title>
          <List size="sm" spacing={6} mb={10}>
            <List.Item>
              <b>Separate gynogenetic from neither-parent.</b> With the father alone, a maternal
              origin is the shape left behind by his absence. It is an inference, and a sample
              belonging to some third person produces exactly the same shape. Measuring her
              directly separates them.
            </List.Item>
            <List.Item>
              <b>Confirm an androgenote rather than infer it.</b> The maternal complement being
              absent becomes a measurement against her own array instead of a deduction from allele
              sharing.
            </List.Item>
            <List.Item>
              <b>Catch a duplicate parent.</b> Two arrays of one person pass both tests and yield a
              confident biparental call. The tool compares the two declared parents against each
              other and says so if they agree at over {pct(AXIOM.PARENT_AGREEMENT_MAX, 0)} of
              shared markers, which is a duplicate or a relabelled file rather than two people.
            </List.Item>
            <List.Item>
              <b>Enable the per-locus test.</b> Without her, paternal presence cannot be
              established at any individual marker at all. See <SecRef id="locus" />.
            </List.Item>
          </List>
          <Alert color="orange" p="xs">
            <Text size="xs">
              When one parent is resolved and the other is not, the pair is reported as{' '}
              <b>unclear</b>. The class name does not carry the resolved half, so the result
              says it in words: which parent&apos;s contribution is confirmed present or absent,
              and that only the other parent is open. The per-parent rates are all shown.
            </Text>
          </Alert>
        </Section>

        {/* --- 14 ------------------------------------------------------------------------ */}
        <Section id="inferred" title="When the donor array is reconstructed">
          <Text size="sm" mb={10}>
            The donor here does not have to be an array anyone measured. Germline reconstructs a
            parent&rsquo;s genotype from the haploid cells that parent produced and writes it out
            as an array file, which drops in here as the donor. That is the case an experiment
            with no array of the parent has, and it is the reason the file exists.
          </Text>
          <Text size="sm" mb={10}>
            It does not have to arrive through a file picker. Germline&rsquo;s export list
            carries a <b>Download and open in Syngamy</b> button, which saves the array and opens
            this page in a new tab with it already loaded as the donor. The file is passed
            between the two tabs in memory rather than through browser storage, so no copy of a
            reconstructed person&rsquo;s genotype is left behind after the run; the saved file is
            the only copy that persists, and it is the one you keep for the record. If the
            browser blocks the new tab the array is still saved and can be dropped in here by
            hand, which the button says at the time.
          </Text>
          <Text size="sm" mb={10}>
            Such a file is detected rather than taken on trust. It carries a machine-readable mark
            in its first bytes; this page reads that mark on drop, says so in the run log, and
            states it in the result summary of the report, so a page lifted out of context still
            says what the calls were made against. Nothing is blocked: using one is the intended
            workflow.
          </Text>
          <Text size="sm" mb={10}>
            Two things change in how the numbers read. A reconstruction is homozygous at every
            marker by construction, so it contributes none of the heterozygous markers a measured
            array does, and an absence rate against it is not the same quantity as an absence rate
            against a measured array. The two must not be compared with each other. It also covers
            only the markers the products could establish, which is fewer than the array carries,
            and a fraction of its calls are heterozygous sites every product happened to agree on
            and which it therefore asserts as homozygous. Germline reports that fraction as
            contamination and writes it into the file&rsquo;s own banner.
          </Text>
          <Text size="sm">
            Everything else on this page behaves the same way: the same absence rate, the same
            three bands, the same refusals. The ceiling adds one term: the absence a true haploid
            product reads through the reconstruction&rsquo;s own contamination, taken from the
            file&rsquo;s banner, and the parent&rsquo;s heterozygosity is read from the banner
            too. Validation in version 3.5.0, before that term was added, on an experiment where
            the sperm donor&rsquo;s real array was held back and used only to mark the result: 16
            of 18 arrays callable and all 16 agreeing with it, no inversions. Adding the term
            moved one verdict over 44 pairings.
          </Text>
        </Section>

        <Section id="locus" title="The per-locus deletion test">
          <Text mb={8}>
            Everything above is a rate across the genome. This asks a different question about one
            place: is the paternal contribution specifically absent <i>around this variant</i>. It
            appears under the results once a run has finished, as a box taking a position.
          </Text>
          <Text mb={8}>
            Type the variant&apos;s coordinate in the array&apos;s own assembly, as{' '}
            <Code>chr7:117559590</Code>. Each sample is re-read, and the chromosome holding the
            position is scored marker by marker: 1 where the sperm donor&apos;s allele is provably present, 0 where it
            is provably absent, and nothing at all where the marker cannot say. The statistic is
            the length of the longest <b>run</b> of consecutive absences, against the longest run
            that independent genotyping error would produce at the same marker count.
          </Text>
          <Text mb={8}>
            Contiguity is the whole point. Scattered absences are error; a deletion removes a
            stretch. Three windows are reported, within 25 kb and within 10 Mb of the position on
            either side, and the whole chromosome, because an
            event smaller than the local marker spacing cannot produce a run at all.
          </Text>
          <Text mb={8}>
            The threshold depends on how often a marker shows paternal absence when the paternal
            genome <i>is</i> present, and that rate is taken from this sample&apos;s own
            genome-wide absence rather than from a published floor. It matters: the floor is a
            lower bound, so using it on amplified material demands a shorter run than the data
            warrants. At a 5% spurious rate the required run is 4 markers where the floor asks 2,
            and at 30% it is 8. The required run is never below 2 in any case, because contiguity
            is the discriminator and a run of one has none to offer.
          </Text>
          <Alert color="orange" p="xs" mb={10}>
            <Text size="xs">
              <b>This test needs the oocyte donor and refuses without her.</b> Absence is Mendelian
              and needs nothing from her: a homozygous father must transmit his allele, so an
              embryo lacking it is missing the paternal contribution whatever she carries. Presence
              is an identity claim, and the embryo carrying his allele only shows it came from{' '}
              <i>him</i> if she could not have supplied it, which needs her homozygous for the
              other allele. Without that, nothing can score as present, so nothing can break a run,
              and the statistic has no null to be significant against. In that mode a normal
              chromosome 20 produced a run of 3 across 35 Mb at p = 2.5e-07.
            </Text>
          </Alert>
          <Text mb={8}>
            Supplying an event size you care about turns an absent run into an explicit{' '}
            <b>below resolution</b> rather than letting it read as no event. The smallest event a
            window can resolve is r_min times its median spacing of usable markers, and the result
            prints that size; an event shorter than it cannot produce a significant run however
            real it is.
          </Text>
          <Alert color="blue" p="xs">
            <Text size="xs">
              What the run does not tell you: it does not separate copy loss from copy-neutral
              loss of heterozygosity, since both remove paternal alleles contiguously and only the
              intensity channel distinguishes them. The marker count is printed beside every
              verdict because a window holding few informative markers carries little power even
              when it clears the threshold.
            </Text>
          </Alert>
        </Section>

        {/* --- 15 ------------------------------------------------------------------------ */}
        <Section id="confidence" title="Confidence, and why no percentage">
          <Text mb={8}>
            The tool never prints &quot;87% confident&quot;. That is a considered refusal, and
            since it is the first thing a reviewer will ask about, here is the full reasoning.
          </Text>
          <Title order={3} mt={14} mb={4}>The internal number is meaningless as a probability</Title>
          <Text mb={8}>
            The likelihood ratio between &quot;paternal genome present&quot; and &quot;absent&quot;,
            computed across a genome-wide array, runs past 10<sup>10000</sup> on a typical sample.
            Converting that to a percentage gives 100.000...% with thousands of nines. It is not
            wrong, and it is not information: it measures how many markers were read, not whether
            the answer is right.
          </Text>
          <Title order={3} mt={14} mb={4}>The honest number is empirical accuracy</Title>
          <Text mb={8}>
            What a reader actually wants is: when this tool makes a call, how often is it correct?
            That is a property of the method against ground truth, not of one sample. On the nine
            pairs of known relationship of the first validation (version 2.0.0) it called{' '}
            <b>9 of 9 correctly</b>. The 95% lower confidence bound on 9 of 9 is roughly 72%.
          </Text>
          <Text mb={8}>
            To claim 99% accuracy with the same confidence would take about 300 consecutive correct
            calls; for 95%, about 59. Printing any percentage before then would be asserting
            precision the validation does not support.
          </Text>
          <Title order={3} mt={14} mb={4}>What is reported instead</Title>
          <Text>
            The margin. Every call shows the observed rate, the reference it was measured against,
            and the ratio between them. A call at 30x its ceiling and a call at 3.1x are both
            &quot;absent&quot;, and a reader can see instantly that they are not equally
            comfortable. That is information a single percentage would destroy.
          </Text>
          <Text mt={8}>
            Under the ratio sit the two figures the ceiling is built on: this sample&apos;s
            no-call rate and its heterozygous fraction. The ceiling is their product plus a fixed
            genotyping-error floor of {pct(ABSENCE_ERROR_FLOOR, 1)}. A ratio that fell between two runs can
            mean the signal shrank or the ceiling grew, and those have opposite implications for
            whether to repeat the array. The factors say which one moved.
          </Text>
        </Section>

        {/* --- 15 ------------------------------------------------------------------------ */}
        <Section id="gates" title="Quality gates">
          <Text mb={8}>
            One gate withholds a single CHROMOSOME rather than the file. If fewer than{' '}
            {pct(BAF_EXTREME_FLOOR, 0)} of a chromosome&rsquo;s B-allele frequencies sit at an
            extreme, outside 0.15 to 0.85, its
            probes clustered badly and its genotype calls are not measuring it. No verdict is
            reported for that chromosome and the reason is printed in its place.
          </Text>
          <Text mb={8}>
            This catches something no allelic statistic can see. When a chromosome mis-clusters,
            every measure built on genotypes agrees that the parental allele is missing, because
            they are all reading the same broken calls, and the result is indistinguishable from a
            real chromosome-scale loss. Measured across the five paternal pronuclei of the bundled
            series, each a meiotic product of the sperm donor and so present on every autosome:
            correctly clustered chromosomes run 75.2% to 97.6% extreme, while one chromosome ran
            13.0% and was reported <b>absent at 18.36%</b> on a sample whose genome-wide verdict is
            present. The gap between those is empty by a factor of 5.8. A genuinely trisomic
            chromosome also fails this gate, since its allelic ratios cluster at a third and two
            thirds; that is the right outcome. A gain is not called from the allelic ratio of a
            chromosome whose genotypes are not being measured, and the allele scan in{' '}
            <SecRef id="alleleGain" /> reads the share at opposite-homozygote markers instead, which
            this gate does not govern.
          </Text>
          <Text mb={8}>
            Every file is also put through gates on load. They report; they do not silently drop
            anything. Each returns <Code>usable</Code>, <Code>marginal</Code>,{' '}
            <Code>exclude</Code> or <Code>report only</Code>, and all appear in the detail view
            and the PDF. The six below run on every file, with a seventh, <Code>two-person
            mixture</Code>, that always reads report only because nothing here is validated to
            detect one. Two more appear only when they fire: heterozygosity per chromosome, and a
            genotype format this page cannot read.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th style={{ width: 150 }}>Gate</Table.Th>
                  <Table.Th>What it catches</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <Table.Tr>
                  <Table.Td><b>call rate</b></Table.Td>
                  <Table.Td>
                    Below {pct(CALL_RATE_FLOOR, 0)} is under the only published threshold measured on amplified material{' '}
                    <Ref id="natesan_2014" />. A parent array there stops the run, since every channel
                    is measured against it. A sample is reported as marginal and still read: an
                    array with no DNA keeps calling at random and is refused for that by its
                    information ratio, so call rate is not what refuses it. 60 to 75% is marginal. Note the
                    Axiom vendor gate of 97% was established on unamplified bulk DNA and would
                    reject nearly every embryo biopsy, which is why it is not used here.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>het-to-hom asymmetry valid</b></Table.Td>
                  <Table.Td>
                    Below 60% call rate, erroneous heterozygous calls become common, so a
                    heterozygous call is no longer robust and any partition resting on it loses its
                    guarantee. The gate reports that rather than quietly relying on it; the
                    erroneous calls themselves are measured as drop-in against the founder panel,
                    and where drop-in fills the heterozygous band, zygosity is read from the
                    alleles instead.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>genome-wide LOH</b></Table.Td>
                  <Table.Td>
                    Heterozygosity near zero across every chromosome: a candidate abnormal
                    fertilisation or failed genome unification. Under{' '}
                    {pct(AXIOM.HET_RATE_MIN, 0)} heterozygous a measured array reads{' '}
                    <Code>exclude</Code>; a reconstructed reference reads report only, since it is
                    homozygous by construction. The published criterion is qualitative and
                    clustered by embryo, which a single unlabelled file cannot reproduce, so the
                    reason names a candidate rather than reproducing that filter.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>heterozygosity plausible</b></Table.Td>
                  <Table.Td>
                    A diploid human genome cannot be 56% heterozygous. One real amplified
                    blastomere measured exactly that at 67% call rate, passed every other gate as
                    merely marginal, and produced a sex call contradicting the other blastomere of
                    the same embryo. An upper bound catches it directly: above{' '}
                    {pct(AXIOM.HET_RATE_MAX, 0)} excluded, above {pct(AXIOM.HET_RATE_MARGINAL, 0)}{' '}
                    marginal. The same test runs on each autosome alone, and any one above{' '}
                    {pct(AXIOM.CHROM_HET_RATE_MAX, 0)} excludes the file, because intact chromosomes
                    can dilute a failed one under the genome-wide bounds.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>numeric genotype coding</b></Table.Td>
                  <Table.Td>
                    Axiom&apos;s 0/1/2/-1 export leaves which numeral means which homozygote as a
                    convention rather than a fact. Unlike the nucleotide convention this one is
                    detectable, by checking the numeric calls against mean BAF, and an inverted
                    file is excluded rather than analysed backwards.
                  </Table.Td>
                </Table.Tr>
                <Table.Tr>
                  <Table.Td><b>sex call</b></Table.Td>
                  <Table.Td>
                    From the chrX to autosome heterozygosity ratio: under{' '}
                    {AXIOM.SEX_RATIO_MALE_MAX} reads male (heterozygous only in the pseudoautosomal
                    region) and over {AXIOM.SEX_RATIO_FEMALE_MIN} female. Known-sex bulk arrays of
                    this chip measure about 0.11 for a man and about 1.1 for a woman. Dropout
                    cancels in a ratio, so it survives amplified material. On a sample not shown to
                    carry two genomes the gate reads report only. The sex the result states is
                    read separately, from chrX copy number and chrY&apos;s own markers. A value
                    between the bands is reported and not resolved: a chrX copy-number abnormality, a pooled file and contamination
                    all land there, and guessing is the one place this could invert a declared
                    role.
                  </Table.Td>
                </Table.Tr>
              </Table.Tbody>
            </Table>
          </Wide>
          <Text>
            On a sample, a gate reading <Code>exclude</Code> does not stop the run (on a parent
            array it does, since every channel is measured against the parent). It appears on the sample,
            in the detail view and in the report, and it is your decision what to do about it. The
            tool refuses to make quality judgements silently.
          </Text>
          <Title order={3} mt={14} mb={4}>A low call rate, and the one line it draws</Title>
          <Text mb={8}>
            A sample is not refused for its call rate. Copy number is read from the intensity of
            every marker, called or not, and on arrays calling under {pct(COMPLEX_CALL_RATE, 0)} the uncalled markers still
            carry signal. What a low call rate can break is read on each chromosome. A chromosome
            whose intensity reads lost and whose own calls are at noise (half or more of them
            heterozygous, where noise calls run about two thirds) is reported as{' '}
            <i>no DNA signal from this chromosome: consistent with the chromosome gone from the cell; a chromosome
            that did not amplify cannot be told from it on one array</i>. On the known answers it
            falls on 41 chromosomes the answer calls lost and on none it calls normal, with 23
            doubtful labels set aside. It is counted as the loss it was counted as before; only its
            words change.
          </Text>
          <Text mb={8}>
            One line remains, and it is the tool&apos;s, not a measured failure: on a sample calling
            under 70% on chromosomes 1 to 22, a gain of part of a chromosome is not read. Every base
            cell of the known-answer list calls at 70% or over, and the one allele test a part gain
            has (two alleles over the stretch) is not asked of a one-extra-copy step. The sample
            lists each such gain as withheld, with its call rate. Whole-chromosome gains and losses,
            pieces lost and the no-signal statement are read at any call rate.
          </Text>
        </Section>

        {/* --- 16 ------------------------------------------------------------------------ */}
        <Section id="assembly" title="Assembly detection, and no liftOver">
          <Text mb={8}>
            A marker position means nothing without knowing which reference assembly it is stated
            against, and array exports frequently do not say. Getting it wrong misplaces every
            marker and silently corrupts anything positional.
          </Text>
          <Text mb={8}>
            The assembly is detected from the positions themselves. Each marker is checked against
            the UCSC <Code>chromInfo</Code> and <Code>gap</Code> tables for GRCh37 and GRCh38: a
            position past the end of its chromosome, or inside an assembly gap, is illegal under
            that build. Counting illegal placements under each and comparing gives the answer,
            with the counts and the number tested reported rather than just a verdict.
          </Text>
          <Alert color="orange" p="xs" mb={10}>
            <Text size="xs">
              <b>No liftOver is performed, and no chain file is shipped.</b> UCSC chain files carry
              a non-commercial field-of-use restriction that an Apache 2.0 project cannot
              sublicense. So a build mismatch is <i>detected and reported</i>, never silently
              corrected. Where the mismatch matters, the affected step does not read bundled positional data
              at coordinates it cannot trust: the sibling scaffold leaves the genetic map unread and
              says so, and the arm reading of a whole-chromosome call is made on GRCh37 only.
            </Text>
          </Alert>
          <Text>
            Lab Axiom exports are GRCh37 and the bundled genetic maps are GRCh38. On such a run the
            scaffold does not read the map at those coordinates: it computes distances at a uniform
            1 cM per Mb, which ignores hotspots, and says its odds are indicative rather than
            calibrated.
          </Text>
        </Section>

        {/* --- 17 ------------------------------------------------------------------------ */}
        <Section id="chrom" title="Per-chromosome and segmental results">
          <Text mb={8}>
            A genome-wide rate hides the finding that matters most. Zuccaro reports Cas9 cleavage
            removing segments up to a whole chromosome arm <Ref id="zuccaro_2020" />, and a sample
            missing the paternal contribution on one chromosome still has a low genome-wide
            absence rate.
          </Text>
          <Text mb={8}>
            So every chromosome is reported separately: informative markers, missing count, rate,
            the multiple of the ceiling, and a verdict. Chromosomes with fewer than {CHROM_MIN_MARKERS} informative
            markers are omitted, because the rate there is too noisy to place against the ceiling
            at all.
          </Text>
          <Title order={3} mt={14} mb={4}>The pseudoautosomal region</Title>
          <Text mb={8}>
            Chromosome X is reported in two rows rather than one. PAR1 and PAR2 sit on both the X
            and the Y and recombine between them, so a Y-bearing sperm still delivers the father&apos;s
            PAR alleles while the rest of his X is legitimately gone. Pooled into a single chrX
            figure that distinction is invisible; split, the <code>X:PAR</code> row reads present
            on exactly the samples where <code>X</code> reads expected_absent, which is a positive
            control on the sample rather than an inference about it. The boundaries come from the
            GRC assembly region reports, and the split is skipped when the assembly could not be
            determined: PAR2 is at a different address in GRCh37 and GRCh38, and guessing would
            put ordinary chrX markers into a control. Roughly 976 informative markers fall in the
            PAR on a full Axiom array, so on the one-in-eight example subsets the row falls under
            the {CHROM_MIN_MARKERS}-marker floor and is omitted.
          </Text>
          <Title order={3} mt={14} mb={4}>Spread between chromosomes</Title>
          <Text mb={8}>
            The report gives the coefficient of variation of the per-chromosome rate alongside the
            cleanest chromosome. Measured on the bundled arrays: 1.11 for two arrays of one man,
            0.76 for a degraded but true parent-offspring pair, 0.11 for an unrelated adult, 0.10
            for a 50:50 blend of two unrelated genomes. A relationship interrupted by a loss is
            patchy and reaches the ceiling somewhere; a genome that differs everywhere by the same
            amount does not.
          </Text>
          <Text mb={8}>
            Where a sample already sits in the uncalled band and its absence is uniform with no
            chromosome near the ceiling, the report says the shape is two genomes blended rather
            than one genome missing pieces, and that no reanalysis separates them. It is worth
            being explicit about what this does not do: uniformity alone does not identify a
            mixture. An unrelated adult measures 0.112 and a blend 0.104, which is no separation
            at all. The statistic distinguishes a genome-wide difference from one confined to part
            of the genome, and it is consulted only where the rate is already ambiguous.
          </Text>
          <Title order={3} mt={14} mb={4}>Below the chromosome</Title>
          <Text mb={8}>
            The backend goes finer, and two constraints keep the finer analysis honest:
          </Text>
          <List size="sm" spacing={6} mb={10}>
            <List.Item>
              <b>Physical compactness.</b> A run of consecutive absent markers is split wherever
              the gap between them exceeds ten times the local informative spacing. Adjacency in
              the list of informative markers is not adjacency on the chromosome, and marker
              deserts would otherwise let a &quot;run&quot; span a region containing no evidence.
            </List.Item>
            <List.Item>
              <b>Whole-chromosome detection keyed to completeness.</b> A whole-chromosome loss is
              recognised by every informative marker being absent, not by the longest run being
              long. Deserts fragment runs, so a genuine whole-chromosome loss can present as
              several runs rather than one.
            </List.Item>
          </List>
          <Text>
            Segment rates are anchored to the calibrated noise bound rather than estimated from the
            distribution of observed window rates. An earlier version estimated them as the 10th
            and 90th percentiles of that distribution, which finds two populations even in a
            uniform genome: it carved a sample present everywhere at 0.16% into 28 &quot;absent&quot;
            segments, and a gynogenetic sample into 720. That is what a percentile-based
            segmenter does when there is nothing to segment.
          </Text>
        </Section>

        {/* --- 18 ------------------------------------------------------------------------ */}
        <Section id="aneuploidy" title="Aneuploidy: whole chromosomes">
          <Text mb={8}>
            A chromosome that has been lost yields no DNA, so the array reads nothing at its probes
            and cannot genotype it. That is one signal: the <b>call rate collapses</b> on that
            chromosome, under {pct(AXIOM.CALL_COLLAPSE, 0)} of the genome&rsquo;s median rate, while every
            allelic statistic there only looks noisy. It is a genotype-level reading and needs no
            intensity. It sees only a chromosome absent from the array: a chromosome at one copy, or
            at three, still genotypes. So intensity is the second way in. A chromosome whose median
            log2 ratio sits more than {AXIOM.Z_CHROMOSOME} of the array&rsquo;s own spreads between its
            chromosomes from their centre, and at least {AXIOM.COPY_SHIFT_FLOOR.toFixed(2)} log2 from it
            ({AXIOM.COPY_SHIFT_GAIN_FLOOR.toFixed(2)} upward, {AXIOM.COPY_SHIFT_FLOOR_BULK.toFixed(2)} on
            unamplified DNA), is read as changed with no collapse. Either way, the whole call then
            stands only where each arm carries it (below).
          </Text>
          <Text mb={8}>
            Measured over 1,012 chromosome observations from 46 arrays across three experiments,
            eleven chromosomes sat at 0.20 to 0.41 times their genome&rsquo;s median call rate and
            the other 1,001 at 0.78 to 1.16. The gap is empty by a factor of 1.9. Every one of the
            eleven also carried an intensity shift of 1.59 to 2.04 log2 where the rest never left
            &minus;0.79 to +0.42, so two channels that fail in unrelated ways agree on every event.
          </Text>
          <Text mb={8}>
            <b>Which way it went</b> comes from the sign of the intensity shift, on either way in. A
            collapsed chromosome whose intensity clears neither bar is read as a loss. Six of the
            eleven collapsed chromosomes sat at &minus;1.59 to &minus;2.04 and five at +1.60 to
            +1.95. A gain clears a lower floor than a loss because a third copy is log2(3/2) = 0.585
            where a lost copy is 1.0. This reading names no parent for a gain: a third copy makes the
            sample miss fewer of either parent&rsquo;s alleles, so absence cannot say whose it is. The
            alleles can, in <SecRef id="alleleGain" />.
          </Text>
          <Title order={3} mt={14} mb={4}>A whole call stands only where each arm carries it</Title>
          <Text mb={8}>
            One median and one call fraction per chromosome let a change on one arm pass for the
            whole chromosome. So each arm with at least {REST_MIN_MARKERS} markers carrying a log R is
            read on its own, against the same centre and floor the whole call cleared, at half that
            floor. An arm carries a loss where its shift is at or below minus half the floor, or where
            its call fraction is under {pct(AXIOM.CALL_COLLAPSE, 0)} and its shift is not raised; it
            carries a gain where its shift is at or above half the floor. The whole call stands where
            both arms carry it. The p/q boundary is the UCSC hg19 band table&apos;s, one fixed position
            for each of the 22 autosomes. A chromosome with one usable arm (13, 14, 15, 21 and 22 on
            this chip) keeps the whole reading, as does a file not read as GRCh37.
          </Text>
          <Text mb={8}>
            A withdrawn call goes to the piece scans like any chromosome not called whole. Where they
            place nothing of its kind on the arm that carries it, that arm is printed as an arm-level
            call, for example &quot;16p arm&quot;, its edge at the centromere and its extent inside the
            arm stated as not placed. It passes the same gates as any piece. The rule only narrows or
            removes a whole call; it never adds one.
          </Text>
          <Title order={3} mt={14} mb={4}>Whose copy went</Title>
          <Text mb={8}>
            Where something survives on the chromosome, the parent is determinable from it. If the
            declared parent&rsquo;s alleles are still present on what remains, the copy that went
            was the other parent&rsquo;s; if they are absent, it was theirs. Where nothing remains,
            or where the sample carries none of that parent&rsquo;s genome anywhere, no parent is
            attached and the report says that rather than guessing. A chromosome whose intensity
            reads lost and whose own calls are noise prints that it has no DNA signal{' '}
            (<SecRef id="gates" />); it is counted as a loss, and a loss piece on it names no parent.
          </Text>
          <Title order={3} mt={14} mb={4}>A correction this replaced</Title>
          <Text mb={8}>
            Three of these chromosomes were previously diagnosed as array mis-clustering and
            withheld, on the reasoning that a paternal pronucleus is its father&rsquo;s on every
            autosome by construction. That reasoning was wrong, and the series this tool is
            validated against exists precisely because chromosomes ARE lost in these embryos. Both
            a loss and a mis-clustering depress the allelic ratio; the call rate is what separates
            them, because a mis-clustered chromosome still calls and an absent one cannot. The
            allelic-ratio gate of <SecRef id="gates" /> now applies only where the chromosome is
            still being genotyped.
          </Text>
        </Section>

        <Section id="changelist" title="The change list, and what each row says">
          <Text mb={8}>
            Each sample&apos;s card holds one list of rows, and every surface reads that list: the
            card, the figure, the run overview, the changes download and the report. So they cannot
            disagree about what was found.
          </Text>
          <Title order={3} mt={14} mb={4}>A change is a gain or a loss</Title>
          <Text mb={8}>
            The card counts its gains and losses as changes. Every other row, such as a segment
            from one parent only or uneven parental shares, is a finding, counted on its own, for
            example &quot;HAPLOID · 7 changes · 1 finding&quot;. A genome too disturbed to read
            against is one finding. A stretch seen once and not confirmed is listed apart and not
            counted. With no parent loaded a gain is read from intensity alone, so it is listed as
            seen once, as the same reading is with a parent loaded: the counted no-parent gains were
            right on 6 of the 10 the answer key could judge. The count line names what the list read: &quot;No gain or loss found on
            chromosomes 1 to 22&quot;, or &quot;on chromosomes 1 to 22 and the sex chromosomes&quot;
            where those were read.
          </Text>
          <Title order={3} mt={14} mb={4}>A sample that cannot be reported</Title>
          <Text mb={8}>
            Where a sample is not reportable, its card prints no count and the line &quot;Not
            reportable, so no change is reported.&quot; What was read on it is kept, closed, under
            &quot;Seen on this array, not reported&quot;. Each such row states only how the reading
            sat against the rest of the array (higher, lower, or read unlike it) and is marked not
            reported on the card, the figure, the download and the report. It carries no parent and
            no origin word, and it is not counted when its sister cells are read.
          </Text>
          <Title order={3} mt={14} mb={4}>The sex chromosomes are rows too</Title>
          <Text mb={8}>
            chrY is read from its own markers, not from the chip&apos;s calls, because the chip
            leaves chrY uncalled on a sample it reads as female. Where the array&apos;s own
            homozygous autosomal calls read at least {pct(AXIOM.Y_BAF_READABLE, 0)} at one allele, a
            Y is present where at least {pct(AXIOM.Y_BAF_PRESENT, 0)} of its markers read one allele
            at male intensity, and absent where {pct(AXIOM.Y_BAF_ABSENT, 0)} or fewer do. Between those,
            or where the allele fractions cannot be read, the Y is read from its calls and its
            intensity only where the two agree; otherwise it is not read, and a Y not read blocks every
            constitution of X alone. The sex word is &quot;male&quot; only with a Y present and the X
            in the male band, &quot;female&quot; only with no Y and the X in the female band, and
            otherwise &quot;not read&quot; with the reason. The sex line, the sex word, the badge and
            the row come from this one reading.
          </Text>
          <Text mb={8}>
            A constitution with a sex chromosome missing or extra (45,X, 47,XXX, 47,XXY) is a loss
            or a gain and counts as a change. A Y beside two different X prints &quot;47,XXY or a mix
            of cells&quot;, a finding, because one array does not separate the two. Where chrX calls
            under {pct(AXIOM.CALL_COLLAPSE, 0)} of the genome&apos;s rate, no X is left, and the
            stage decides the meaning: no X and no Y is a loss; no X is a loss in a cell shown to
            hold two genomes and nothing in a haploid cell with a Y; where the file does not show
            which, it is a finding. A normal complement, or no reading, gives no row. The figures
            draw chromosomes 1 to 22 only and say the sex row is not drawn.
          </Text>
          <Title order={3} mt={14} mb={4}>An edge that was not placed</Title>
          <Text mb={8}>
            Some pieces are found by a scan window and never placed more finely. Their printed ends
            are the window&apos;s, and a true edge may lie inside or outside it. Such a piece says{' '}
            <i>{WINDOW_SAYS}</i>, its coordinates and length carry{' '}
            <i>{NOT_PLACED_TAG}</i>, and the changes download says so in its{' '}
            <Code>edges_placed</Code> column. An arm-level call (<SecRef id="aneuploidy" />) is
            unplaced in the same way: its edge sits at the centromere and its extent inside the arm
            is not measured. <SecRef id="breakpoints" /> describes the edges that are placed.
          </Text>
          <Title order={3} mt={14} mb={4}>A break in a fragile site</Title>
          <Text mb={8}>
            A placed edge of a counted gain or loss of part of a chromosome that falls in one of
            the {FRAGILE_SITES.length} common fragile sites mapped to the base{' '}
            <Ref id="georgakilas_2014" /> is marked: one line per break under the card&apos;s change
            list and in the report, and the <Code>fragile_site</Code> column of the download. An
            edge within {END_BP / 1e6} Mb of the chip&apos;s first or last marker on its chromosome
            is the chromosome&apos;s end, not a break. Nothing is marked on an unplaced edge, a row
            seen once, a finding, or a sample not reported. The mark is a position, not a cause: on
            the breaks this tool prints, breaks fall in these sites no more often than chance
            (<Code>audit/truth/fragile-sites-2026-11-25.txt</Code>).
          </Text>
          <Title order={3} mt={14} mb={4}>When a change arose, in the download</Title>
          <Text mb={8}>
            The origin word of <SecRef id="taxonomy" /> is read on stretches, so a call over
            stretches that read differently gives each stretch its own line, in the opened row, the
            report&apos;s timing table and the download&apos;s <Code>when_it_arose</Code> column.
          </Text>
          <Title order={3} mt={14} mb={4}>The run overview</Title>
          <Text mb={8}>
            Under the cards, one flat table counts the run, and it downloads with the <b>Overview (TSV)</b> button:
            samples by stage and by whether they can be reported (reportable, limited, not
            reportable); changes with a gain or a loss, by direction, by whole chromosome, arm or
            piece, and by parent; losses that are chromosomes with no DNA signal; findings; stretches
            seen once; and embryos with how many units each holds, with the origin word printed on
            each change. It counts what the cards count, never raw rows, and a sample that cannot be
            reported is counted and adds no change. An arm is a piece that runs from within{' '}
            {ARM_MARGIN_BP / 1e6} Mb of the chromosome&apos;s end to within {ARM_MARGIN_BP / 1e6} Mb
            of the centromere; every other piece is a piece. A check that shares no code with the
            table recounts it.
          </Text>
          <Title order={3} mt={14} mb={4}>With no parent loaded</Title>
          <Text>
            Nothing names a parent. The figure titles, the report, the run log and the chromosome
            tables say what was read. The table that needs a parent&apos;s genotypes is replaced by
            one sentence: <i>{NO_PARENT_TABLE_SAYS}</i> A stretch with no heterozygous calls is named
            as that: parents who share the stretch by descent give the same reading as both copies
            from one parent, and only a parent&apos;s array tells the two apart.
          </Text>
        </Section>

        <Section id="breakpoints" title="How precisely a breakpoint is placed">
          <Text size="sm" mb={10}>
            The scan finds a region by sliding windows of {int(AXIOM.MIN_SEGMENT_MARKERS)} markers and
            up, stepping a quarter of a window at a time. Those window edges are an artefact of the
            scan rather than a measurement of the event: the step alone quantises them to a median
            1.96 Mb. Measured against 848 events spliced from real arrays at known marker
            positions, a window edge lands a median 373.5 markers from the truth, 2.51 Mb, with a
            p95 of 15.46 Mb.
          </Text>
          <Text size="sm" mb={10}>
            Once the window has found roughly where the event is, the edges are refined at marker
            resolution by coordinate ascent on the same segment-versus-background likelihood ratio
            the scan already uses. Median error 9 markers, 0.063 Mb: forty times better, and it
            localises more events than the window edge did, 629 of 848 against 412. Circular
            binary segmentation and binary segmentation were measured on the same constructs; both
            beat the window edge, both lost to this, and both cost more compute.
          </Text>
          <Text size="sm" mb={10}>
            <b>No breakpoint is reported as a single number.</b> A point estimate would claim about
            151 times more precision than the calibration supports. Each placed edge carries an interval
            from a profile likelihood-ratio drop, and the drop is {AXIOM.LR_DROP} rather than the nominal
            chi-squared 1.92: the nominal value gives 75.5% coverage of a nominal 95%, and
            deflating by the measured variance-inflation factor still only reaches 92.0%. Twelve
            was calibrated empirically to 96.9% on 470 edges. Both bootstrap families fail
            outright at 64.9% to 66.7%, and widening the block length does not rescue them, because
            the failure is model misspecification rather than the resampling scheme.
          </Text>
          <Text size="sm" mb={10}>
            Three limits travel with every interval. It is conditional on the event having been
            localised at all, and an event that does not localise says so rather than being given
            a wide interval, because unconditional coverage never exceeded 74.3% for any method
            measured. It was calibrated at a call rate of 0.70 and over. Below that, positional
            error rises from 6 to 9 markers up to 160 to 222 and coverage falls to 0.81, and the
            interval is not held back there: a loss piece is read at any call rate, and a gain piece
            is not read under a {pct(AXIOM.COMPLEX_CALL_RATE, 0)} call rate on chromosomes 1 to 22. And the drop of {AXIOM.LR_DROP} is a
            property of this array, this call-rate range and this amplification artefact; it is
            not a chi-squared quantile and will not transfer to another platform without being
            recalibrated on known events in that material.
          </Text>
          <Text size="sm">
            Intensity plays no part in placing the edge of a piece read from a parent&rsquo;s alleles.
            It localises 6% of these events against 74% for the allele channel, because an origin
            switch is a haplotype substitution with no dosage step to find at all, and combining the
            two is worse than the allele channel alone. The copy scans place their edges by the same
            refinement on their own marks: a change found on markers with no call is placed on
            those, and a gain found on intensity on markers whose log R is in the top
            {pct(1 - AXIOM.GAIN_NOMINATION_QUANTILE, 0)} of the sample&rsquo;s own. See{' '}
            <SecRef id="segments" />.
          </Text>
        </Section>

        <Section id="gainorigin" title="Where an extra copy came from">
          <Text size="sm" mb={10}>
            A gain is two different questions depending on what the cell is, and they are answered
            by different evidence.
          </Text>
          <Text size="sm" mb={10}>
            In a cell carrying <b>one parent&rsquo;s genome</b>, which is what a pronucleus is,
            everything present came from that parent already, so which parent is not in question.
            What is worth asking is whether the extra copy is that parent&rsquo;s OTHER homologue,
            which is a meiotic error, or a duplicate of the same one, which is mitotic. Only one of
            those is visible. A haploid genome cannot be heterozygous, so every heterozygous call
            in one is amplification error; an extra copy that is the other homologue differs from
            the first wherever the parent is heterozygous, and the region reads far above that
            error rate. Measured AUC 1.000 from 50 markers upward, holding even on degraded arrays
            running 24% to 45% spurious heterozygosity. A duplicate of the SAME homologue is
            bit-identical to a single copy at every marker: measured AUC 0.037 to 0.119, which is
            at chance, and intensity does not rescue it either. So the tool reports the meiotic
            case and, where the evidence is absent, says an identical duplicate cannot be
            distinguished from a normal single copy. <b>That is not the same as reporting no
            gain</b>, and it does not say so.
          </Text>
          <Text size="sm" mb={10}>
            In a cell carrying <b>both parents</b>, allele dosage names the parent. At a marker
            where the parents are homozygous for different alleles a euploid cell carries one of
            each, and an extra copy tips the ratio toward whoever supplied it. Two details are
            load-bearing. Each marker is converted to a paternal allele share before anything is
            averaged, because in raw B-allele frequency an extra paternal copy pushes the value
            down at one kind of marker and up at the other, so a statistic that mixes them cancels
            the signal to nothing. And the centre is the sample&rsquo;s own genome-wide median,
            never the theoretical 0.5: against a reconstructed parent the theoretical value is
            biased toward maternal by up to 0.077, which is 46% to 72% of the entire band
            separation and enough to invert calls outright.
          </Text>
          <Text size="sm" mb={10}>
            It is a window statistic and never a per-marker one. The per-marker spread is 0.0585 in
            bulk material, 0.1410 in a trophectoderm biopsy and 0.3079 in a single amplified cell,
            against a band separation of 0.167, so a per-marker call is worthless at every stage.
            It requires {MIN_INFORMATIVE_DEFAULT} informative markers, at every stage. On five real
            single-cell arrays scored against a bulk-genotyped father, where every window is euploid,
            the worst two-way error at that count is 0.30%, under a 1% bar; on a trio with a trisomy
            built from the parents&rsquo; own alleles and half the alleles dropping, the direction is
            recovered at 1.00. That costs a median 23.8 Mb, so a whole chromosome, an arm or a large
            part of one can be annotated and a focal gain cannot.
          </Text>
          <Text size="sm" mb={10}>
            The background a region is judged against is the median of the sample&rsquo;s OTHER
            chromosomes, not its genome-wide rate. Where several chromosomes carry an event, a
            genome-wide rate is lifted by the very events under test and each one reads as
            ordinary. This is the same failure the segment scan solves with an external
            per-chromosome null, and it is solved the same way here.
          </Text>
          <Text size="sm" mb={10}>
            <b>With two bulk parents the tool also looks for an extra copy directly, without waiting
            for the call rate or the intensity to flag one.</b> See the next section. On an
            amplified single cell those detectors rarely fire, and the genome-wide centre used
            above is the wrong reference in a cell with several events.
          </Text>
          <Alert color="orange" p="xs">
            <Text size="xs">
              <b>This channel has still never fired on a confirmed gain.</b> Its band positions and
              marker requirements are measured on constructed contrasts, and every dosage event in
              the material behind them is a loss. The only array in that validation set carrying
              whole-chromosome gains is a 42% call-rate QC failure, which is not a positive control. What has since been
              shown on real gains was shown by the allele scan in <SecRef id="alleleGain" />, which
              is a different statistic on a different reference, and says nothing about this one.
            </Text>
          </Alert>
        </Section>

        <Section id="alleleGain" title="An extra whole chromosome, from the alleles">
          <Text size="sm" mb={10}>
            With both parents loaded, the same markers that name a missing copy name an extra one.
            At a marker where the parents are homozygous for opposite alleles a euploid cell is one
            of each, which is a paternal allele share of one half. An extra paternal copy raises
            the share toward two thirds and an extra maternal copy lowers it toward one third. The
            statistic is the median share over a chromosome&rsquo;s informative markers, judged
            against the OTHER chromosomes of the same cell that read both parents: their median is
            the centre and their median absolute deviation is the scale, so every cell is its own
            null. A noisy or chaotic cell earns a wide scale and refuses rather than over-calls.
            The scale has a floor, because the cleanest cells measure 0.005 and would otherwise
            turn a 0.03 shift into a certainty.
          </Text>
          <Text size="sm" mb={10}>
            <b>Allele ratios alone cannot tell an extra copy from a partial loss of the other
            parent.</b> An extra maternal copy in every cell and a paternal copy lost in half of
            them both put the maternal share at two thirds. Total copy number separates them:
            three copies against one and a half. So intensity is a gate here and never the
            detector. A shift that clears the bar with the intensity at least two of that
            cell&rsquo;s OWN intensity spreads above its own level is reported as an <b>extra
            copy</b> and names the parent who supplied it. The bar is the cell&rsquo;s own spread
            rather than a fixed log2 figure because the spread of chromosome intensity within one
            amplified cell runs from 0.042 to 0.246 across cells, so any fixed figure is several spreads in a clean cell
            and under one in a noisy one. The same shift with less intensity than that is reported
            as an <b>imbalance</b> and names nobody: below the cell&rsquo;s level a partial loss of
            the other parent fits, and in between neither an extra copy nor a loss is supported.
          </Text>
          <Text size="sm" mb={10}>
            <b>With one parent, which is how a laboratory with a reconstructed parent works, the
            same test runs on a different share.</b> At markers where the loaded parent is
            homozygous, the share of the allele it lacks is read without selecting on the
            cell&rsquo;s own calls. It sits at the cell&rsquo;s disomic level on a chromosome with one
            copy of each parent, at two thirds of that level with an extra copy of the loaded
            parent&rsquo;s chromosome, and at four thirds with an extra copy of the other&rsquo;s. Expressed
            as the loaded parent&rsquo;s share it is one half, two thirds or one third, and it is
            judged against the same cell&rsquo;s disomic chromosomes. Where intensity has already
            called the gain, the alleles only say whose: a parent is named at three of the
            cell&rsquo;s spreads, and never for a gain intensity has not called, since one
            parent&rsquo;s share is too noisy to detect a gain alone. On extra chromosomes built on
            real arrays and held out from that bar, it named the parent of 52 of the 68 gains
            intensity called, none wrongly, and agreed with both measured parents on all 47 both
            named. Whole chromosomes only.
          </Text>
          <Text size="sm" mb={10}>
            <b>Both numbers are also read together as a likelihood, which is reported beside the
            verdict and does not decide it.</b> Six states over a grid of cell fraction and
            chemistry compression, including the state that says this chromosome&rsquo;s intensity
            is not measuring its copy number at all. It separates two statements the verdict above
            treats as one. Which parent ends up over-represented, the <b>tilt</b>, rests on the
            alleles. Whether that came from an extra copy or a missing one rests on the intensity,
            which carries a per-chromosome baseline a single cell cannot measure. On cells the model
            was not tuned on the tilt was wrong on 4 of the 287 rows it named and the direction on 1
            of 121, so the direction is read as a call above a posterior of {PAIR_DIRECTION_P} and the parent is
            never taken from the model. Where the thresholds above detect nothing, which is every
            gain carried by a third of the cells, the tilt still names the over-represented parent
            on about four rows in ten and is right on 96 percent of those.
          </Text>
          <Text size="sm" mb={10}>
            It needs two bulk parental arrays, a genome that reads both parents on at least six
            other chromosomes, and {ALLELE_GAIN_MIN_INFORMATIVE} informative markers on the chromosome. It does not say
            whether the extra copy is meiotic or mitotic, and it does not find an arm on its own:
            an arm-sized duplication dilutes over its chromosome and often falls below the bar. A
            piece another scan has called is read with the same statistic over its own markers,
            against the same chromosomes of the cell.
          </Text>
          <Alert color="orange" p="xs">
            <Text size="xs">
              <b>A candidate with its numbers, never a certainty.</b> Whole extra copies built into
              19 real two-parent cells, one chromosome and one parent at a time, were named with the
              right parent 95 times in 95 and the wrong one never. A clean cell detected one 93
              times in 128 and a noisy cell twice in 40, since a wide scale is supposed to refuse,
              and cells wider than 0.10 are not built into at all. On real events the picture is
              thinner: the hand karyotype
              of Zuccaro 2020 lists eight gains with a named parent on those cells, and the tool as
              shipped calls none of them, because two sit on a cell the stage inference refuses and
              the rest are arm-sized or in cells too chaotic to scale. With the stage declared, the
              6q duplication on the refused cell is called with the right parent and its trisomy 15
              leaves as an imbalance, for the reason given below. The same cells carry
              chromosomes the scan calls that the hand karyotype lists as normal; the authors
              tabulated losses, so those are not counted as errors. On a second platform and a second laboratory, Illumina arrays of day-4
              blastomeres with both parents, the share names the right parent on all five of the
              published events that move at all, and in one cell separates an extra maternal
              chromosome 22 from an extra paternal chromosome 6 in opposite directions. That was
              computed from the arrays directly. The tool reads that chip with a profile measured on
              8 parents and 21 cells of the series, its allele-gain bars carried over from the Axiom
              chip and printed as not validated there; on 68 further cells scored blind with both
              parents it found 16 of 39 stated changes and named the parent right on 2 and wrong on
              none. It does not say whether an extra copy is meiotic or mitotic. And it reads
              a full extra copy only: gains built into real cells at a cell fraction of 0.3 and 0.5
              were detected 0 times in 120, because dropout has already spread these markers toward
              0 and 1 and a half-strength shift does not move their median. Partial losses built the
              same way are reported as an imbalance, which names nobody, 37 times in 60, and as an
              extra copy of the other parent <b>0</b> times. That last number was 3 while the
              intensity bar was an absolute +0.15 log2, which is several spreads in a clean cell and
              under one in a noisy one; it is now two of the cell&rsquo;s own intensity spreads. The
              change costs sensitivity honestly: full constructed gains detected fall from 37 in 60
              to 33, and one of the two real hand-called gains the tool could name now leaves as an
              imbalance, because its cell&rsquo;s intensity cannot separate a real extra copy from
              three untouched chromosomes reading almost as high.
            </Text>
          </Alert>
        </Section>

        <Section id="segments" title="Chromosomal change: segments">
          <Text mb={8}>
            A chromosome that is only PARTLY lost is the case the per-chromosome verdict cannot
            report. Its absence rate is the average of a missing region and a present one, so it
            lands between the two references and the chromosome comes back <b>unclear</b>. That
            reads as an absence of information when it is in fact a located event, and a reader
            skimming a table of chromosomes has no reason to look further. So segments are scanned
            for separately and stated at the top of the sample, in the same visual language as a
            warning, before the tables that carry the numbers.
          </Text>
          <Text mb={8}>
            <b>What is reported.</b> Each region carries its chromosome and coordinates, its
            physical span, the number of called informative markers inside it, the local absence
            rate, the rate it was scored against, and its score. It is a <b>loss of one
            parent&rsquo;s contribution</b> over that region: the loaded parent&rsquo;s, or with both
            parents loaded, the parent named on it. It is not a statement about physical copy
            number: whether the region is deleted or present in two copies from one parent needs
            intensity, which the second scan below reads. And it is not a gain: this scan calls no
            gain, and extra copies are read by the copy-number scan below.
          </Text>
          <Title order={3} mt={14} mb={4}>The null is external, and that is the whole design</Title>
          <Text mb={8}>
            Each window is scored against the median per-chromosome absence rate of that
            sample&rsquo;s OTHER chromosomes, floored at {pct(NULL_FLOOR, 1)}. Scoring against the sample&rsquo;s
            own genome-wide rate fails exactly where it matters: a large event inflates the rate it
            is being tested against, so the biggest losses score lowest. Taking a median rather
            than a mean is what stops several events from doing it collectively, and excluding the
            chromosome under test is what stops one from doing it alone.
          </Text>
          <Text mb={8}>
            A consequence worth stating: a genome where EVERY chromosome is replaced produces no
            segments, because there is nothing clean to form a null from. That is correct rather
            than a gap. A wholly non-paternal genome is what the genome-wide verdict is for, and it
            calls it.
          </Text>
          <Title order={3} mt={14} mb={4}>The threshold is empirical, never a closed-form tail</Title>
          <Text mb={8}>
            A Bonferroni-corrected exact binomial and an Erdos-Renyi run-length scan both fail
            here, for the same reason the per-locus p-value did: absence artefact on amplified
            material is spatially clustered, and a tail computed under independence reports
            artefact as significant. Measured on this platform, runs of two occur 6 to 10 times
            more often than independence predicts on single cells and about twice as often on bulk.
          </Text>
          <Text mb={8}>
            So the threshold comes from genomes known to carry nothing: paternal pronuclei of the
            sperm donor, each a meiotic product of his and so present on every autosome, with the
            truth coming from the aspiration rather than from any reading of the array.
            <b> False segments: 0 over 88 chromosome scans</b>, on the four arrays that are single
            pronuclei. The calling threshold is {SEGMENT_LRT}.
            <br /><br />
            <b>Corrected.</b> This said 0 over 110 scans at a maximum score of 139, over five
            arrays. The fifth, pMII-2, is not a single pronucleus: it stages as a blastomere at
            12.1% heterozygous where its four siblings read 7.6 to 9.6, and it carries a real chr1
            event that an external review measured independently. Rerun through the shipped
            pipeline, that event scores 4,828 and 1,840 in two pieces, which cannot sit in a set
            whose maximum is 139. It was being counted as noise inside the null the threshold was
            fitted on, so the old figure was optimistic by an unknown margin and the new one
            excludes the array rather than the event.
            <br /><br />
            Out of sample, on three poor products of the same donor at call rates of 0.54 to 0.59,
            read with a declared stage:{' '}
            <b>2 false segments over 58 chromosome scans</b>, both on one of the three, scoring 356
            and 311 against that real chr1 event at 4,828. The threshold is still fitted on the
            clean null it is evaluated against, so it awaits an out-of-sample clean cohort, and the
            score is printed beside every segment so a marginal call reads as marginal.
          </Text>
          <Title order={3} mt={14} mb={4}>The floor, and why a marker count is not a resolution</Title>
          <Text mb={8}>
            Titrated on real material rather than simulated noise: a block of a maternal
            pronucleus spliced into a clean paternal one of the same series, so the segment is a
            genuine alternative genome carrying real amplification artefact. Twelve constructions
            per size, four backgrounds by three donors.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th>Spliced markers</Table.Th>
                  <Table.Th style={{ textAlign: 'right' }}>Score</Table.Th>
                  <Table.Th style={{ textAlign: 'right' }}>Against null max 139</Table.Th>
                  <Table.Th>Called</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <NumRow c={['1,200', '152 to 197', '1.09x', 'no']} plain />
                <NumRow c={['2,400', '431 to 556', '3.1x', 'yes']} plain />
                <NumRow c={['4,800', '968 to 1319', '7.0x', 'yes']} plain />
                <NumRow c={['9,600', '1807 to 2450', '13x', 'yes']} plain />
                <NumRow c={['19,200', '3489 to 4582', '25x', 'yes']} plain />
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            The floor is {MIN_SEGMENT_MARKERS.toLocaleString('en-US')} called informative markers, where separation becomes real rather
            than merely nonzero. The previous 200-marker floor was not a weak test, it was no test
            at all.
          </Text>
          <Text mb={8}>
            <b>The span is the resolution, not the event.</b> Marker spacing on this array runs
            from about 1 bp to 21 kb, so a fixed window of 2,400 markers covers anywhere from about
            a tenth of a megabase to tens of megabases depending where it falls. Where the edge
            search does not place an event&rsquo;s edges, the event is printed at the size of the
            window that found it, and its coordinates and length are marked &ldquo;edges not
            placed&rdquo;: each true edge may lie inside or outside that window. Both
            numbers travel with every segment for that reason, and only one of them is a
            resolution.
          </Text>
          <Text mb={8}>
            A chromosome withheld by the allelic-ratio gate of <SecRef id="gates" /> is not
            scanned either. Its genotype calls are not measuring it, and the same broken calls
            would produce a confident segment inside it.
          </Text>

          <Title order={3} mt={16} mb={4}>Two indicators, because they are two events</Title>
          <Text mb={8}>
            The scan above asks where a <b>parent&rsquo;s alleles</b> are missing. A region can do
            that with its DNA entirely present, if it came from the other parent alone. A second
            scan asks where <b>the DNA itself</b> is not there, and reads it from the array no
            longer calling: a region that is gone stops producing genotypes. Both are reported,
            labelled, and never merged, because reading one as the other is the mistake that
            matters.
          </Text>
          <Text mb={8}>
            A copy loss is called only where the no-call rate rises AND the intensity falls by at
            least {SEGMENT_LRR_SHIFT.toFixed(1)} log2, over at least 1 Mb. That requirement is doing real work rather than being
            cautious: across 46 arrays the scan without it returns 31 regions, one of them a 44.9 Mb
            loss on the sperm donor&rsquo;s own bulk DNA, who is a diploid adult and cannot have
            one. With it, 17 survive and <b>none fall on any of the six bulk diploid arrays</b>,
            whose truth is zero. The regions it rejects carry shifts of &minus;0.72 to +0.38; those
            it keeps carry &minus;0.97 to &minus;1.94.
          </Text>
          <Text mb={8}>
            The largest call in that data is a contiguous 38 Mb loss at the start of one
            chromosome, reaching 85% no-call against a 14% background at &minus;1.94 log2, reported
            with its coordinates and length like every other.
          </Text>
          <Text mb={8}>
            <b>Extra copies</b> are proposed on intensity rather than on the no-call rate, which an
            extra copy barely moves: a window is proposed where markers read high against the
            sample&rsquo;s own intensity, and kept where its median rises by at least{' '}
            {SEGMENT_GAIN_SHIFT.toFixed(2)} log2, the share of the loss bar a third copy carries,
            over at least 3 Mb. A gain of part of a chromosome is not read where the call rate on
            chromosomes 1 to 22 is under {pct(COMPLEX_CALL_RATE, 0)}, and the sample says so. No
            segmental gain occurs anywhere in those 46 arrays, so its positive class is
            <b> constructed</b>, by the method already used to set the marker floor: a block of one
            real array spliced into another of the same series, on the same platform from the same
            lab, so it carries real amplification artefact rather than a simulated shift. The block
            reads +1.60 to +1.95 log2, far above the +0.585 of a third copy, so it is an
            exaggerated gain. The block comes from a chromosome this tool calls as a
            whole-chromosome gain, spliced into the same chromosome of an array carrying no event.
          </Text>
          <Text mb={8}>
            Four constructions, four detections, the right direction every time, at 12.6x to 100x
            the threshold: 2,400 markers scores 3,162 over 6.9 Mb, and 19,200 scores 25,007 over
            62.8 Mb, each at about 82% no-call against a 12% background. The identical construction
            with the block taken from a <b>euploid</b> array returns nothing at all four sizes, so
            what is being measured is the gain and not the act of splicing, and the recipient
            unspliced returns nothing on every autosome. The reported interval lands within 3.5 Mb
            of the spliced one at three different offsets, and below the marker floor the scan
            refuses rather than answering weakly.
          </Text>
          <Text mb={8}>
            What that does and does not establish: the direction, the threshold and the
            localisation behave on a large real gain. It does <b>not</b> establish a false-positive rate
            for gains in the wild, because a spliced boundary is sharper than most biological ones.
            Whole-chromosome gains are validated on unconstructed data, in{' '}
            <SecRef id="aneuploidy" />, where the effect is an order of magnitude larger.
          </Text>

          <Title order={3} mt={16} mb={4}>Mosaicism is not reported from genotypes</Title>
          <Text mb={8}>
            A mosaic sample is a mixture of cell lineages, only some carrying the event, and the
            obvious way to look for one is the same absence indicator everything above uses. That
            is refused, and the reason is structural rather than a matter of power.
          </Text>
          <Text mb={8}>
            A genotype call is a threshold on the allelic ratio. The AB-against-BB boundary on
            these arrays sits at a B-allele frequency of 0.9168, measured over 115,199 heterozygous
            and 372,656 homozygous calls. A chromosome present at mosaic fraction <i>f</i> has a
            true ratio of 1/(2&minus;<i>f</i>), which does not cross that boundary until{' '}
            <i>f</i> = 0.909. Below that the genotype does not change at all, so the marker carries
            no information about the mosaic whatever, and adding markers buys nothing: detection
            power is 0.000 to 0.250 at every fraction from 0.02 to 0.80.
          </Text>
          <Text mb={8}>
            The dispersion measure of <SecRef id="classes" /> must not be pressed into this either.
            It tells a blend of two whole genomes from a partial loss, which is a different
            question, and against uniform artefact its separation ratio runs 0.58 at{' '}
            <i>f</i> = 0.10 to 1.00 at 0.80. A ratio at or below one is no separation at any
            fraction.
          </Text>
          <Text mb={8}>
            <b>What is read instead</b> is the continuous B-allele frequency, which is not
            thresholded and moves from the first percent. Each chromosome&rsquo;s mean deviation
            from 0.5 over its heterozygous sites is compared against the sample&rsquo;s own other
            chromosomes, in standard deviations. The contrast being internal is load-bearing rather
            than tidy: a degraded array has a globally shifted ratio, so any absolute deviation
            measure calls the whole genome mosaic, and a contrast cannot, because the shift sits in
            both terms.
          </Text>
          <Text mb={8}>
            Measured on four bulk diploid arrays with no mosaic anywhere, 88 chromosome
            observations, the contrast runs &minus;1.65 to 5.18. Titrating a mosaic loss onto one
            chromosome of those same arrays, shifting the observed ratio and keeping each
            array&rsquo;s own noise:
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th>Fraction of cells</Table.Th>
                  <Table.Th style={{ textAlign: 'right' }}>Contrast, four arrays</Table.Th>
                  <Table.Th>Detected</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <NumRow c={['0.15', '3.4  1.1  7.9  4.0', 'none']} plain />
                <NumRow c={['0.20', '5.2  2.1  12.2  6.3', '1 of 4']} plain />
                <NumRow c={['0.30', '9.7  4.6  22.7  12.5', '3 of 4']} plain />
                <NumRow c={['0.50', '21.3  11.7  48.5  28.6', 'all 4']} plain />
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            So detection is reliable from about half the cells and partial from a third, against a
            structural floor of nine tenths for the genotype route. Array quality dominates the
            rest: the same fraction reads 33.8 on one array and 128.4 on another.
          </Text>
          <Text mb={8}>
            <b>No fraction is reported</b>, only that a mixture is present. Inverting the statistic
            to a fraction is biased low by roughly half, because the same truncation that hides a
            mosaic from the genotype also removes the most-shifted markers from the mean. And the
            axis is withheld entirely on a uniparental genome: that is homozygous by construction,
            so it has no heterozygous sites for a mixture to shift, and any deviation there is
            artefact.
          </Text>

          <Title order={3} mt={16} mb={4}>
            Meiosis I versus meiosis II is not called near the centromere
          </Title>
          <Text mb={8}>
            Whether an extra chromosome arose at the first or second meiotic division is read, by
            convention, from whether the region around the centromere carries both of the
            parent&rsquo;s homologues or two copies of one. Crossovers make distal regions
            unreliable for it, so the window has to be tight, and on this array the tight window is
            empty. Informative markers within 2 Mb of the centromere, meaning the father is
            heterozygous and the mother homozygous: <b>chromosome 9 has none at all</b>,
            chromosome 16 has one and chromosome 15 has three, against a median of 30 across the
            autosomes. At 1 Mb the power is zero on twelve of twenty-two.
          </Text>
          <Text mb={8}>
            Zero markers is an absence of data rather than a noise problem, and no threshold
            recovers it. These regions are probe-poor because they are repeat-rich, which is a
            property of the sequence and not of the vendor, so a different SNP array does not help
            much either. Widening the window trades the problem for crossover contamination.
          </Text>
          <Text mb={8}>
            A second reason to leave it alone on this platform: at a real trisomy an AAB locus is
            called AB by the array, so a meiosis II isodisomy is not reliably called homozygous by
            the genotype channel in the first place.
          </Text>

          <Title order={3} mt={16} mb={4}>
            Which homologue an extra chromosome carries, in a one-parent cell
          </Title>
          <Text mb={8}>
            The opposite question: a sample has TWO copies of a chromosome where it should have
            one, so where did the extra come from? With both parents loaded, in a cell carrying
            both, the alleles name the parent who supplied it. In a cell carrying one
            parent&rsquo;s genome the tool reports the extra copy as that parent&rsquo;s other
            homologue where the region reads heterozygous at twice this array&rsquo;s background
            and at least {pct(HETERO_ABSOLUTE_MIN, 0)}, and otherwise that a duplicate of one
            homologue cannot be told from one copy. The measurements below are what heterozygosity
            can and cannot separate in such a cell.
          </Text>
          <Text mb={8}>
            Three mechanisms produce two copies in a nominally haploid sample: his one copy
            replicated, both his homologues retained, or a chromosome from someone else kept. The
            first is invisible by construction. Duplicating a chromosome changes no genotype at any
            marker, so allelic evidence cannot see it at all, and the copy count itself needs
            intensity.
          </Text>
          <Text mb={8}>
            The other two were constructed from real arrays: a haploid paternal pronucleus as the
            background, with one chromosome merged either with a second pronucleus of the SAME
            father, which is two independent draws of his genome, or with a maternal pronucleus,
            which is a different person. Heterozygosity at the father&rsquo;s heterozygous sites
            says both his homologues are there; heterozygosity at his HOMOZYGOUS sites says the
            extra material is not his, since he cannot supply a second allele where he has only
            one. Each ratio is self-normalised against the sample&rsquo;s own other chromosomes.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Thead>
                <Table.Tr>
                  <Table.Th>Construction</Table.Th>
                  <Table.Th style={{ textAlign: 'right' }}>Het at father-het</Table.Th>
                  <Table.Th style={{ textAlign: 'right' }}>Het at father-hom</Table.Th>
                </Table.Tr>
              </Table.Thead>
              <Table.Tbody>
                <NumRow c={['nothing added, 88 chromosome observations',
                  'median 1.01, max 2.03', 'median 1.01, max 1.91']} plain />
                <NumRow c={['his copy duplicated', 'no change at all', 'no change at all']} plain />
                <NumRow c={['both his homologues', '1.46 to 7.25', '1.19 to 2.17']} plain />
                <NumRow c={['a chromosome from someone else', '3.74 to 4.99', '2.18 to 3.17']} plain />
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            The classes overlap the noise. A chromosome carrying no extra material at all reaches
            2.03 on the statistic, while the weakest real second-genome construction reaches 1.46,
            so the null runs straight through the signal. And the two mechanisms that ARE both real
            events separate by 2.17 against 2.18, a margin of half a percent. So these ratios do
            not tell his other homologue from a chromosome of someone else.
          </Text>
          <Text mb={8}>
            One further limit sits behind all of that, and it would apply even with clean
            separation. The statistic detects material that is <b>not paternal</b>. It does not
            detect material that is <b>maternal</b>: measured against the true mother and against
            an unrelated adult at matched array quality, the two are indistinguishable. Dispermy, a
            second sperm, contamination from another man in the lab, a swapped sample and a
            genuinely retained maternal chromosome all produce the same signature. So even where an
            extra chromosome is detectable, calling it maternal is an inference from an assumed
            pedigree rather than a measurement, and it would need the oocyte donor&rsquo;s own array
            to become one.
          </Text>
        </Section>

        <Section id="contribution" title="One parent or two, per chromosome">
          <Text size="sm" mb={10}>
            Beside every chromosome&rsquo;s verdict the report now says whether that chromosome
            carries <b>one parental contribution or two</b>. This is the question that matters on
            material past the pronucleus stage, where a cell can be biparental overall and
            uniparental on part of its genome. A verdict for the whole array would hide exactly
            that.
          </Text>
          <Text size="sm" mb={10}>
            The evidence is heterozygosity at markers where a parent is homozygous. A cell carrying
            only that parent&rsquo;s genome cannot be heterozygous there at all, so every such call
            is amplification error; a cell carrying a second parent&rsquo;s genome reads
            heterozygous wherever the two parents differ. With both parents loaded the informative
            markers are those where they are homozygous for opposite alleles, and the measured
            boundaries are {pct(HAPLOID_MAX, 0)} and {pct(DIPLOID_MIN, 0)}. With one parent the signal is diluted to wherever the
            unseen parent differs, so the boundaries move to {pct(ONE_PARENT_HAPLOID_MAX, 1)} and {pct(ONE_PARENT_DIPLOID_MIN, 1)}, every call is marked
            provisional, and the tool refuses more often.
          </Text>
          <Text size="sm" mb={10}>
            <b>With one parent, or a parent that is itself amplified, it is reported and never used
            as a gate.</b> Nothing is admitted or refused on the strength of it. With two bulk
            parents it also names the parent whose copy a chromosome lost, where other chromosomes
            of the same genome carry both parents. Two reasons for the limit, both measured rather
            than assumed. The boundaries hold for
            a reference parent that is bulk DNA; scored against a reference that is itself an
            amplified single cell they do not separate at all, because dropout turns that
            reference&rsquo;s heterozygous markers into apparent homozygotes until conditioning on
            them stops meaning anything. And the older B-allele band gate, which remains in use for
            triage where no parent is available, was only ever measured on a haploid meiotic
            product against a bulk adult: on 120 post-zygotic arrays 91 fall inside its haploid
            range. Neither statistic is safe as a general ploidy branch, so neither is used as one.
          </Text>
        </Section>

        <Section id="oneparent" title="Parental origin from one parent">
          <Text size="sm" mb={10}>
            With a single parental array loaded, the tool names which parent&rsquo;s copy is missing
            across a region. It rests on a Mendelian fact rather than a threshold: a parent who is
            homozygous <b>AA</b> has no B to give, so a sample reading <b>BB</b> at that marker
            cannot be carrying that parent&rsquo;s copy. Dropout cannot manufacture the observation,
            because dropout removes an allele and never invents one. Where this reading and the
            chromosome&rsquo;s copy-state reading name different copies, the line names no parent.
          </Text>
          <Text size="sm" mb={10}>
            Three hypotheses are weighed at every informative marker, being those where the loaded
            parent is homozygous: both copies present, the loaded parent&rsquo;s copy lost, the
            other parent&rsquo;s copy lost. A heterozygous sample argues both are present; a sample
            carrying the allele the parent lacks argues that parent&rsquo;s copy is gone. The
            region&rsquo;s evidence is the product of the per-marker likelihoods, and a call is made
            only above a {CALL_POSTERIOR} posterior.
          </Text>
          <Text size="sm" mb={10}>
            <b>There is no allele share and no centre here, deliberately.</b> Two earlier attempts
            formed a share and centred it on the sample&rsquo;s own median. For every allele
            frequency below one half the majority of these markers sit at the top of the range, so
            the median IS the ceiling and one direction had no room to move: every call came back
            the same way. A quantity that is never centred cannot be mis-centred.
          </Text>
          <Text size="sm" mb={10}>
            Validated on a real HapMap CEPH trio with the mother hidden and only the father given to
            the caller: <b>12 of 12 correct</b> across dropout from 0.050 to 0.450. The child is
            euploid, so each loss is constructed from the family&rsquo;s own alleles, which is what
            makes the truth exact rather than assumed. Markers carrying the allele the loaded parent
            lacks numbered 5,130 to 5,172 when his copy was removed, and exactly zero when the other
            parent&rsquo;s was.
          </Text>
        </Section>

        <Section id="dosage" title="Whole chromosomes, from allele dosage">
          <Text size="sm" mb={10}>
            The section above answers from genotypes, and there is one class of event where they
            carry the least. <b>A whole chromosome is detected by the collapse of its genotype call
            rate</b>, and the parent is named from genotypes, so on exactly those events most
            markers carry no genotype, though their B-allele frequency is still read. Measured on a
            public series: all four segmental losses were scored from genotypes and all three
            whole-chromosome losses were refused.
          </Text>
          <Text size="sm" mb={10}>
            Allele dosage is read whether or not a genotype is emitted, so it survives the collapse.
            Orient so the loaded parent&rsquo;s own allele reads low, keep the markers where that
            parent is homozygous, and take the centre of the distribution. A dosage at the high end
            requires that parent&rsquo;s copy to be absent, because a copy that is present
            contributes its own allele and holds the value down.
          </Text>
          <Text size="sm" mb={10}>
            <b>Every measurement is made against the rest of that same array&rsquo;s genome.</b> This
            is not a refinement, it is the whole method. Measured with no event present at all, the
            raw one-parent statistic sits at &minus;0.031 on a trophectoderm biopsy and &minus;0.023
            on a blastomere, and it points at the parent that was <i>not</i> genotyped. On a
            trophectoderm biopsy that offset is the shift a real mosaic fraction of 0.117 would
            produce, so an uncorrected reading carries a standing bias toward blaming the parent you
            do not have. The cause is the orientation itself: the loaded parent&rsquo;s allele is
            the one always identifiable, so dropout of the other parent&rsquo;s allele moves
            readings toward it more often than the reverse. Subtracting the array&rsquo;s own genome
            removes it.
          </Text>
          <Text size="sm" mb={10}>
            <b>The uncertainty is set by how much the array wanders, not by how many markers it
            carries.</b> Systematic drift within an array does not average down: against a sampling
            term of 0.002 to 0.010 it runs 1.4 to 1.9 times as large on amplified material, and
            readings are spatially correlated over 1.0 to 2.2 Mb, so a twelve-megabase interval
            holds 5.5 to 12 independent blocks whatever its marker density. Effective independent
            markers saturate near 250 per chromosome out of nine hundred or more. Adding markers
            past that point buys nothing, and treating them as independent is how a decisive-looking
            score arrives on a chromosome that is verified normal.
          </Text>
          <Text size="sm" mb={10}>
            <b>Four questions, in this order, and the first two are asked before the data.</b> Could
            any array of this kind, at this interval width, answer at all? Then: is this particular
            array usable? Then: is there an imbalance? And only last: which parent. The order
            matters because nearly every amplified array fails a strict
            quality gate, so asking quality first would report a QC failure for what is really a
            limit of the study design, and send you to re-run a sample when what you need is a
            second genotyped parent or a wider interval.
          </Text>
          <Text size="sm" mb={10}>
            <b>Not evaluable is a different answer from refused</b>, and the tool distinguishes them.
            Refused says this array was too poor. Not evaluable says no array of this kind at this
            width could have answered, whatever its quality. For a loss read against one parent, a
            twelve-megabase interval is out of reach on every amplified material, and a single
            blastomere has no detection floor at any mosaic fraction up to 0.70. A copy-neutral
            event, or a second genotyped parent, lowers these floors. Genotyping the second parent is worth
            about threefold in the smallest detectable fraction and is the largest single
            improvement available.
          </Text>
          <Text size="sm" mb={10}>
            <b>The parent is a probability with a band, not a yes or no.</b> Which parent a shift
            names depends on the copy-number class, because a gain inverts the direction that a loss
            and a copy-neutral event share: at a mosaic fraction of 0.10 the loaded parent&apos;s copy
            reads +0.0263 under a loss and -0.0238 under a gain. On amplified material the class is
            usually not resolved, so the class is not assumed. It is marginalised into the answer
            along with the fraction, and what comes back is a calibrated probability. Four bands: very
            confident, confident, weak and direction only, and weak and not for reporting, and below
            them a grade for no usable evidence. Only the top two bands print their number; the
            weak bands print their words, and the weakest graded band measures 0.58 to 0.68 on
            amplified material.
          </Text>
          <Text size="sm" mb={10}>
            <b>One situation still withholds the parent.</b> On amplified material, where the implied
            gain fraction is under {VETO_MAX_F} and total signal strength cannot resolve the direction, a
            small loss and a small gain both fit and they name opposite parents. Measured accuracy of
            a stated parent there is zero out of 34 on trophectoderm and zero out of 18 on
            blastomere: not weakly wrong, reliably inverted. No threshold on the observations
            separates those rows, because they are inverted precisely because the observations cannot
            tell a small gain from a small loss. The event, its interval and its evidence are all
            still reported, and a second parental array removes the situation entirely by resolving
            the class outright rather than by threshold.
          </Text>
          <Text size="sm" mb={10}>
            <b>Supplying total signal strength matters more than it looks.</b> It never names a
            parent and cannot: at a fixed class and fraction its contribution is identical for both
            parents and cancels. What it does is settle the class, and once the class is settled the
            direction stops being ambiguous. Measured over 140,000 injections carrying the real noise
            of 35 arrays: with it, gains in the top band are right 0.9992 of the time; without it,
            the handful of gains that reach the top band are right none of the time.
          </Text>
          <Text size="sm" mb={10}>
            <b>The intensity channel joins the detection and never the direction.</b> Total signal
            strength says whether dosage is reduced, but it cannot say whose copy went: on haploid
            products of a known parent, intensity cannot distinguish maternal from paternal at all,
            while oriented dosage separates the same arrays decisively. The two channels are
            combined with a correlation measured on this statistic over 81 arrays, which is
            &minus;0.058 on bulk DNA but +0.49 to +0.63 on every amplified material, because a
            chromosome that amplified poorly reads low in both. Treating them as independent, which
            is the usual assumption, would overstate the combined evidence by about a quarter on a
            trophectoderm biopsy.
          </Text>
        </Section>

        <Section id="comparison" title="Feature comparison, and why it is optional">
          <Text size="sm" mb={10}>
            <b>It answers a different question, so it is a different report.</b> Everything else
            here asks whose a change is. This asks whether the change sits where the genome breaks
            anyway: common fragile sites, long genes, centromeres and telomeres, and the latest
            replicating points in an embryonic stem line. A segmental loss at one of those has a
            mundane explanation available that a loss elsewhere does not. It is a prior on how to
            read a result, not a verdict on it.
          </Text>
          <Text size="sm" mb={10}>
            <b>It used to run automatically and print into the main report, and that was the
            problem.</b> Met side by side with a parental call, a coincidence with the fragile
            compartment reads as evidence about that call. It is not. The late-replicating fragile
            compartment is established on both parental genomes from the first cell cycle, so a
            region sitting in it is no more paternal than maternal. The analysis now runs on
            request, carries that sentence on every output, and is folded into the main report only
            once someone has chosen to run it.
          </Text>
          <Text size="sm" mb={10}>
            <b>The null is the whole thing.</b> A region can only be called where informative
            markers are, and marker density tracks gene density, so a comparison against the genome
            at large reports an enrichment for almost any feature. Each region is compared instead
            against intervals drawn on the same chromosome carrying the same number of informative
            markers as the region itself. The charts draw that null rather than summarising it,
            because a permutation p is uninterpretable without it: a ratio near one reaches a small
            p when the null is tight, and a reader shown only the p would call that a finding.
          </Text>
          <Text size="sm" mb={10}>
            <b>Four charts in the report, because there are four plain questions.</b> The
            observation against its own null, on one shared axis so features can be compared. The
            null itself, with the observation marked in it. The same thing as a fold
            so they can be ranked. And a grid of which region touched which feature, which is where
            an enrichment resting on two regions out of twenty becomes visible instead of hiding
            inside a p value. Significance is called at {ALPHA} divided by the number of feature sets
            tested, since testing many features against one set of regions is otherwise a way of
            finding whichever one fits.
          </Text>
          <Text size="sm" mb={10}>
            <b>Too few regions is not a negative result.</b> Under {MIN_REGIONS} regions the null
            has no shape, and the result says no conclusion either way rather than an absence of
            coincidence.
          </Text>
        </Section>

        <Section id="stage" title="Material, amplification and stage">
          <Text size="sm" mb={10}>
            <b>The stage is read from two measurements, not one, and it used to be one.</b>
            Heterozygosity says how many heterozygous markers SURVIVED, which tracks how much
            template the sample had. The spread of allele fraction at those surviving markers says
            how far they SCATTERED, which tracks how much amplification it went through. Those are
            different things and they come apart. Every constant this tool keys to stage encodes the
            second one: the drift floor alone spans 0.0011 to 0.0193 across the classes, a
            seventeen-fold range.
          </Text>
          <Text size="sm" mb={10}>
            <b>Reading only heterozygosity put amplified samples on the bulk rung.</b> Measured
            across 877 arrays of this platform, the four classes assigned that way had allele
            fraction spreads of 0.229, 0.232, 0.241 and 0.251 at the median, which is no separation
            at all against a within-class range of 0.10 to 0.13. Worse, 176 arrays scattering at
            0.232, which is amplified material, were called bulk genomic DNA because they had
            retained enough heterozygous markers, and were handed the most confident parameter set
            in the tool. Unamplified DNA scatters at about 0.088.
          </Text>
          <Text size="sm" mb={10}>
            <b>Bulk now requires both.</b> Enough heterozygosity AND unamplified scatter, with the
            line at {BULK_MAX_BAF_SD}, the figure MoChA uses to exclude an array outright. An array failing it is not rejected, it is moved down to the amplified
            rungs and its heterozygosity decides which one, since that is the right axis for how
            many cells contributed. On the same 877 arrays this leaves 18 on the bulk rung with a
            median spread of 0.0772.
          </Text>
          <Text size="sm" mb={10}>
            The developmental stage of a sample is inferred from the array rather than declared, and
            it is bundled into every output. Nothing is asked of you that the data already answers.
          </Text>
          <Text size="sm" mb={10}>
            <b>Dropout is a sampling failure during amplification.</b> A heterozygous locus in a
            single cell is represented by one molecule per allele before amplification. If that
            molecule fails to prime in the early cycles it is absent from everything downstream and
            the marker reads homozygous. Nothing about the genome changed; the reaction lost it.
          </Text>
          <Text size="sm" mb={10}>
            <b>The ladder below is a set of calibration constants, not a copy-number model.</b> Bulk
            DNA drops 0.013, a trophectoderm biopsy of five to ten cells 0.050, a single embryonic
            stem cell 0.199 and a cleavage-stage blastomere 0.308. An earlier version of this page
            attributed those figures to template count. It cannot be that: if each template failed
            independently, calibrating on the single-cell rung would predict 0.0000055 for a
            fifteen-template biopsy against a measured 0.050, and exactly zero for bulk against a
            measured 0.013. The low rungs are dominated by genotyping error rather than by loss;
            0.013 sits inside this platform&rsquo;s own replicate disagreement, measured here at
            3.31% between technical replicates of one bulk sample.
          </Text>
          <Text size="sm" mb={10}>
            <b>Why a blastomere and a single stem cell differ is unresolved</b>, and this page no
            longer offers a mechanism. An experiment varying reaction conditions across more than
            three thousand single-cell amplifications found amplicon size, DNA degradation,
            freeze-thaw and cell number all mattered while cell type had little or no effect{' '}
            <Ref id="piyamongkol_2003" />. A
            previous version of this section attributed the difference to chromatin state; that is
            the mechanism that study looked for and did not find. First polar bodies, which carry
            one genome, have also been reported with the lowest dropout of three cell types{' '}
            <Ref id="rechitsky_1998" />, so template count does not order these data either.
          </Text>
          <Text size="sm" mb={10}>
            <b>The heterozygosity shortfall is a correlate, not a measurement.</b> Consanguinity,
            copy-neutral loss of heterozygosity, uniparental disomy and ancestry differing from the
            anchor all depress heterozygosity and are absorbed into the number: first-cousin parents
            shift it by +0.050, twenty percent of the genome in LOH by +0.160, and an East Asian
            sample against this European-derived anchor by +0.155, which is enough to read bulk DNA
            as a single cell. A stage read from heterozygosity alone carries that caveat in its own
            output rather than leaving it to be discovered. Where two amplifications of one genome
            exist, the discordance between them recovers dropout with no population anchor at all,
            and the caveat names it as the better figure. The tool does not compute it from a run.
          </Text>
          <Text size="sm" mb={10}>
            <b>A failed reaction is refused for what it is, not for its call rate.</b> An array
            with no DNA does not stop calling: on this platform it calls 42% to 75% of markers at
            random, reads 58% to 67% heterozygous, and its calls carry no information, which is
            what refuses it. A call-rate floor once stood in for that, on the reasoning that failure
            drives heterozygosity toward zero and reads as one genome; over 1,001 arrays it fired on
            none. What heterozygosity genuinely cannot do is tell one genome from a diploid whose
            heterozygotes dropped out. Where a parent is loaded, measured or reconstructed, the
            alleles do: a diploid carries the other parent&rsquo;s alleles on most chromosomes
            through any dropout, and a haploid product on none.
          </Text>
          <Text size="sm" mb={10}>
            <b>Haploid material is a different axis, and not a uniform one.</b> A second polar body,
            a pronucleus or a sperm carries one chromatid and has no heterozygous sites, so its
            heterozygous calls are error. A <i>first</i> polar body carries a dyad, and distal to
            every crossover its two sister chromatids carry different haplotypes: roughly 44% of
            that genome is genuinely heterozygous with no dropout at all. A sample sitting where a
            first polar body sits is labelled as one rather than having its real heterozygosity
            counted as noise.
          </Text>
          <Text size="sm" mb={10}>
            <b>The B-allele-frequency band can veto a haploid call but cannot confirm one.</b>
            Intensity sees a heterozygous locus whether or not the genotype caller dropped it, so a
            sample whose band sits at the diploid line carries two genomes however few heterozygous
            calls survived, and that is the one remaining path by which a heavily dropped-out
            diploid was still being read as one genome. The converse fails on this material and was
            measured failing: across 120 non-haploid arrays spanning blastomeres, trophectoderm
            biopsies and stem cell lines, 91 fall inside the haploid band range, because
            amplification widens the heterozygote band and fills the homozygote band until the two
            are one distribution. So a low band is treated as no evidence at all.
          </Text>
          <Text size="sm" mb={10}>
            <b>A stage word that does not count genomes says so, and says how many cells share the
            doubt.</b> Where the stage word may not name how many genomes a cell carries, and the
            run holds three or more cells of the same embryo (grouped as in{' '}
            <SecRef id="taxonomy" />), the note adds how many of them carry the same doubt, for
            example &quot;Of this embryo&apos;s 4 cells in this run, 3 carry this doubt.&quot; It is a
            count, with no cut in it.
          </Text>
        </Section>

        <Section id="report" title="The report, and how to cite it">
          <Text mb={8}>
            <b>Report (PDF)</b> writes the whole run out as a paginated document intended for a
            supplementary file. It is typeset in the browser, for the same reason the genotypes are
            read there: there is no server to send them to.
          </Text>
          <Text mb={8}>It contains, in order:</Text>
          <List size="sm" spacing={4} mb={10} type="ordered">
            <List.Item>
              Run identity: report id, generation time, run start, software version, both donors
              with marker counts and hash prefixes, donor heterozygosity, assembly, and a statement
              of how the data was handled.
            </List.Item>
            <List.Item>
              A summary table, one row per sample, with each margin against its own ceiling.
            </List.Item>
            <List.Item>
              Per sample: the class in a filled bar, every measured rate, the material and how it
              was staged, the complete quality read, every quality gate, and any findings and
              limits. With a parent loaded it adds an evidence table per parent giving observed
              value, reference and what the reference is, and a full per-chromosome table per
              parent; with none, one sentence says that reading was not made.
            </List.Item>
            <List.Item>
              Under each sample, &quot;Withheld, and why: N&quot;: every refusal with its cause, the
              gate that fired and the numbers it fired on, and every row not reported. The page
              lists the same, closed by default.
            </List.Item>
            <List.Item>
              Methods, first a paragraph written in the past tense from the run itself: the chip,
              the genome build, which parent was loaded, the version, how each reading was made and
              the bars applied, with a sentence only for a step the run took. The page offers the
              same paragraph with a copy button.
            </List.Item>
            <List.Item>
              Interpretation, including the confidence reasoning in <SecRef id="confidence" />.
            </List.Item>
            <List.Item>
              Every bar the scoring compared a measurement against in this run, with its value and
              a line on what it decides, read from the code itself. Bars of a step the run did not
              take are not listed.
            </List.Item>
            <List.Item>
              Each input file with its size, marker count and full SHA-256, so a reviewer can
              confirm the inputs without being sent them.
            </List.Item>
            <List.Item>Citations.</List.Item>
          </List>
          <Text mb={8}>
            Every page carries the research-use disclaimer and a footer identifying the tool,
            version, report id, generation time and page number. The report id is derived from the
            file hashes and the run start, so two runs are very unlikely to share one, and the filename carries the
            same id as the document header.
          </Text>
          <Text mb={8}>
            Every figure saves as a vector PDF beside its SVG: lines and fills as paths, text as
            selectable text, no image, titled as the page titles it, with the version in a footer.
          </Text>
          <Title order={3} mt={14} mb={4}>The run log</Title>
          <Text>
            The log is deliberately <i>not</i> in the PDF. It downloads separately as a text file
            with a build and debug footer, which is the right shape for pasting into a bug report
            and the wrong shape for a supplementary file.
          </Text>
        </Section>

        {/* --- 19 ------------------------------------------------------------------------ */}
        <Section id="examples" title="The bundled example data">
          <Text mb={8}>
            Three buttons, three runs: <b>Both parents</b>, <b>One parent</b> and <b>No parent</b>.
            They load {EXAMPLE_FILES.length} public arrays in all, so the tool can be tried without
            a family&apos;s data. They come from {EXAMPLE_CITATION}
          </Text>
          <Text mb={8}>
            Each file is every {ordinal(EXAMPLE_STRIDE)} marker of the release file,{' '}
            {int(EXAMPLE_MARKERS)} per file, the same rows in each, on the same chip. The probe classification, which
            this tool never reads, is dropped. <b>No value is rounded or altered.</b> This is the
            thinnest density at which every card prints what the full arrays print. At every third
            marker the ten-change cell has lost too many chromosomes for the oocyte donor&apos;s
            check to read her genome there, and that card falls to unclear.
          </Text>
          <Text mb={8}>
            The cells of GSE148488 were picked by measurement, not by hand: every open cell of the study&apos;s
            karyotype table was scored on this code in all three setups, and the cells kept are the
            ones whose card states what the table states with nothing else added. The second file
            labelled sperm is an unrelated man, so the run has to find the father.
          </Text>
          {EXAMPLE_SETS.map((set) => (
            <div key={set.id} style={{ marginBottom: 14 }}>
              <Title order={3} mb={4}>{set.label}</Title>
              <Text size="sm" mb={6}>{set.line}</Text>
              <Wide>
                <Table striped withTableBorder>
                  <Table.Thead>
                    <Table.Tr>
                      <Table.Th style={{ width: 110 }}>Accession</Table.Th>
                      <Table.Th style={{ width: 70 }}>Role</Table.Th>
                      <Table.Th>What it is, what the card says, and the published statement</Table.Th>
                    </Table.Tr>
                  </Table.Thead>
                  <Table.Tbody>
                    {set.examples.map((e) => (
                      <Table.Tr key={e.gsm}>
                        <Table.Td className="om-mono">{e.gsm}</Table.Td>
                        <Table.Td>{e.role === 'donor' ? 'sperm' : e.role}</Table.Td>
                        <Table.Td>
                          <Text size="sm">{e.what}</Text>
                          <Text size="xs">{e.expect}</Text>
                          <Text size="xs" c="dimmed">{e.source}</Text>
                        </Table.Td>
                      </Table.Tr>
                    ))}
                  </Table.Tbody>
                </Table>
              </Wide>
            </div>
          ))}
        </Section>

        {/* --- 20 ------------------------------------------------------------------------ */}
        <Section id="backend" title="What the backend adds">
          <Text mb={8}>
            The browser runs the rate-based analysis in full: parent of origin, zygosity, sperm
            type, per-chromosome results, both parents. That is the whole north-star question and
            it needs nothing else.
          </Text>
          <Text mb={8}>
            The Python package goes further in three directions the page does not expose. The
            per-locus deletion test of <SecRef id="locus" /> runs in the browser too, and fits its
            spurious-violation rate the same way.
          </Text>

          <Title order={3} mt={14} mb={4}>Bidirectional cross-check</Title>
          <Text mb={8}>
            With both parents, a further discriminator becomes available. A genuine paternal
            deletion cannot produce maternal-absence calls in the same region, because the maternal
            chromosome is intact there. Dropout produces both. The test is a binomial likelihood
            ratio between those two hypotheses over the same window, with an explicit
            insufficient-evidence outcome when neither is supported.
          </Text>

          <Title order={3} mt={14} mb={4}>Sibling haplotype scaffold</Title>
          <Text mb={8}>
            Across several embryos from one couple, a two-state forward-backward chain over
            co-inheritance assigns which paternal homologue each sample received. Confidence
            saturates on the genetic map rather than on marker count, since two markers a
            centimorgan apart carry less independent information than their count suggests. It
            refuses to read the map at all on an assembly mismatch.
          </Text>

          <Title order={3} mt={14} mb={4}>Read-level and structural evidence</Title>
          <Text mb={8}>
            Structural-variant VCFs are read and matched to a locus, so a called deletion
            corroborates an absence run. Absence of a call is never reported as absence of an
            event, which is a different statement and the file cannot support it.
          </Text>

          <Title order={3} mt={14} mb={4}>Format normalisation</Title>
          <Text>
            The page reads an Axiom export, an Illumina Final Report, a table of genotype, B allele
            fraction and log R ratio, and a VCF carrying the three. The other readers listed in{' '}
            <SecRef id="formats" /> live here, along with cross-file harmonisation. Nucleotide-to-AB assignment pools across every sample in the run rather
            than being decided per file, because a per-file decision can assign two files opposite
            conventions at the same marker.
          </Text>
        </Section>

        {/* --- 21 ------------------------------------------------------------------------ */}
        <Section id="cli" title="Command line">
          <Text mb={8}>
            The Python analysis runs standalone with no server and no browser, as{' '}
            <Code>python -m originmarker.origin --father sperm.txt --samples embryo1.txt embryo2.txt</Code>.
            The parentage scan needs only a paternal file and one or more samples. A second
            command line, <Code>om</Code> (<Code>cli/om.ts</Code>), runs the modules the page runs
            and exposes each constant as a flag; its commands are listed in the README.
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Tbody>
                <ExRow k="--father" v="paternal array export. Required." mono />
                <ExRow k="--samples" v="one or more sample exports, scanned for parent of origin" mono />
                <ExRow k="--mother" v="maternal array export. Omit to run the degraded mode, which refuses the per-locus test." mono />
                <ExRow k="--embryo" v="a single embryo or biopsy export, in place of --samples: scanned for parent of origin, or with --chrom and --pos for the per-locus path" mono />
                <ExRow k="--chrom, --pos" v="variant chromosome and position, in the array's build. Omit to scan parent of origin only." mono />
                <ExRow k="--product" v="array product name, which sets the chrX probe offset. Leave unspecified rather than guessing: a wrong product applies the wrong offset." mono />
                <ExRow k="--mutant-allele, --phase-route" v="which allele is the mutant one, and how that was established. The route is recorded verbatim rather than inferred." mono />
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            Every module carries a runnable self-check that asserts against real measured values
            rather than against itself, and the browser arithmetic is pinned to the same fixtures
            as the Python so a divergence between them fails a test instead of reaching a result.
          </Text>
          <Text>
            The <Code>--product</Code> flag is worth care. It defaulted to a named array once, and
            that applied one platform&apos;s chrX probe offset to another platform&apos;s data,
            producing a plausible and wrong result. It now defaults to unspecified.
          </Text>
        </Section>

        {/* --- 22 ------------------------------------------------------------------------ */}
        <Section id="validation" title="Validation record">
          <Text mb={8}>
            What follows is the record of the first controls the method was run against, each of
            which changed the code. The current measure of the tool is its scorecard, which{' '}
            <Code>scripts/scorecard.sh</Code> rebuilds from public data (<Code>docs/scorecard.md</Code>);
            the scorecard of each release is committed under <Code>audit/validate/scorecards/</Code>.
          </Text>
          <Title order={3} mt={14} mb={4}>Positive control</Title>
          <Text mb={8}>
            A published trio with a male offspring. His X is entirely maternal, by biology rather
            than by any paper&apos;s claim, so the paternal contribution on chrX must be absent and
            everywhere else present. Measured: chrX 4,324 of 4,324 informative markers absent, and
            autosomal absence at 0.05% against a 0.13% bound.
          </Text>
          <Text mb={8}>
            The same run surfaced two deletions not previously flagged: a de novo 71 kb deletion on
            chromosome 3 and an inherited one on chromosome 11, both confirmed independently by the
            log R ratio channel, which the parentage test never reads.
          </Text>
          <Title order={3} mt={14} mb={4}>The pronucleus audit</Title>
          <Text mb={8}>
            The strongest ground truth available for this question, and the reason it is worth
            more than a larger number of ordinary cases: Zuccaro et al. separated the two
            pronuclei of a fertilised zygote by micromanipulation and arrayed each one alone{' '}
            <Ref id="zuccaro_2020" />. A paternal-nucleus sample contains one parental genome and
            a maternal-nucleus sample the other, physically, before any statistic is applied.
          </Text>
          <Text mb={8}>
            Run over 27 arrays from that series, 26 cases with bench ground truth:
          </Text>
          <Wide>
            <Table striped withTableBorder>
              <Table.Tbody>
                <ExRow k="Correct" v="22" />
                <ExRow k="Refused" v="4, each declining to name a class and saying why" />
                <ExRow k="Incorrect" v="0" />
                <ExRow
                  k="Passing every gate"
                  v="22 of 23 correct, 1 refused, 0 incorrect"
                />
                <ExRow
                  k="Donor identification"
                  v="7 of 7 maternal pronuclei resolved to exactly one of four egg donors, the
                     runner-up 10 to 18 times further away"
                />
              </Table.Tbody>
            </Table>
          </Wide>
          <Text mb={8}>
            The four refusals are the informative part. Three are paternal pronuclei at 54% to 59%
            call rate, the three of the series with the heaviest drop-in, which fills their
            heterozygous band. Zygosity was withheld for them on a call-rate gate; it is now read
            from their alleles against the sperm donor, which show one genome on two of them and
            say nothing on the third, at drop-in of 0.41. On the axis that matters it had all three
            right, detecting the paternal
            genome as present at 0.44x, 0.49x and 0.45x of their ceilings. The fourth is the
            noisiest of eight egg-donor arrays, landing at 1.08x inside the uncalled band while
            the other seven, unrelated to the sperm donor in exactly the same way, are called at
            4.8x to 7.7x.
          </Text>
          <Alert color="blue" p="xs" mb={10}>
            <Text size="xs">
              That audit found a real defect and it is worth stating plainly. Its first run
              returned <b>three incorrect calls</b>: haploid paternal pronuclei reported as
              biparental, because spurious heterozygous calls on a poor array pushed the BAF band
              over the diploid threshold. The tool had already excluded all three on its
              call-rate gate and already printed that heterozygous calls were untrustworthy
              there, and the classifier used them anyway. Zygosity was then withheld below that
              floor in both implementations. The command line still withholds it there. The page
              now reads it from the alleles against a loaded parent where they decide, withholds it
              from the heterozygous band where measured drop-in alone fills the band, and falls
              back to the call-rate floor only where no founder panel is loaded. The full record, and a report for every case, is in the repository under{' '}
              <Code>audit/</Code>.
            </Text>
          </Alert>
          <Title order={3} mt={14} mb={4}>Earlier known-relationship pairs</Title>
          <Text mb={8}>
            <b>9 of 9 correct</b> across three androgenotes, one gynogenote, three unrelated pairs
            and two bulk trios, judged against a bound drawn from each sample&apos;s own noise
            rather than from a population constant. See <SecRef id="confidence" /> for what that does and does not license.
          </Text>
          <Title order={3} mt={14} mb={4}>A correction worth recording</Title>
          <Text mb={8}>
            During validation, 35 absence runs genome-wide in a clean trio were briefly read as a
            failure, on the reasoning that it was far above the per-test analytic rate. That was
            wrong. A normal human genome carries hundreds of deletions, and 32 of the 35 had
            physically plausible spans. The error was comparing a genome-wide count against a
            per-test threshold. It is recorded here because a validation section that only lists
            successes is not evidence of anything.
          </Text>
          <Title order={3} mt={14} mb={4}>Bugs found and fixed by validation</Title>
          <List size="sm" spacing={4}>
            <List.Item>
              Presence was scored without consulting the mother, so at a paternal deletion, wherever
              a heterozygous mother transmitted the same allele, the marker read as present. This
              broke runs at roughly half of maternal heterozygous markers and turned a chrX loss of
              4,324 markers into a reported run of 21.
            </List.Item>
            <List.Item>
              Markers that could not speak were folded in as evidence of presence rather than
              excluded, which both broke runs and inflated the marker count.
            </List.Item>
            <List.Item>
              The segment reported was the longest anywhere on the chromosome rather than the one at
              the variant, so a normal chromosome 3 was reported at 7,499 markers and 359 standard
              deviations.
            </List.Item>
            <List.Item>
              A runner re-derived significance downstream of the gates, bypassing the
              no-mother refusal and reporting paternal loss on three samples whose paternal genome
              was present at 0.2%.
            </List.Item>
            <List.Item>
              The chrX probe offset was applied when deriving one quantity but not when
              interpreting chrX, so a male&apos;s single X read as two maternal copies.
            </List.Item>
            <List.Item>
              A wide multi-sample genotype file was read as its first sample only, dropping the rest
              silently. Found by the tool&apos;s own harmonisation no-op test.
            </List.Item>
          </List>
        </Section>

        {/* --- 23 ------------------------------------------------------------------------ */}
        <Section id="taxonomy" title="Every class, and the ones that cannot be answered">
          <Text size="sm" mb={10}>
            <b>Silence used to read as absence.</b> This tool found three things: a parental
            absence, a copy loss and a copy gain. Anything else was not looked for, and a report
            listing what was found told you nothing about what was never checked. There was no way
            to tell &quot;this array has no uniparental disomy&quot; from &quot;this tool has never
            looked for uniparental disomy&quot;. Every class is now enumerated, including the ones
            that cannot be answered, and each says what it rests on.
          </Text>
          <Text size="sm" mb={10}>
            <b>Four classes need no parental array at all.</b> Copy-neutral loss of heterozygosity,
            where both copies came from one parent and the copy number never changed. Uniparental
            isodisomy, from a run of homozygosity spanning a chromosome. Triploidy, from allele
            fractions sitting at a third and two thirds with the half band vacated, which a diploid
            genome cannot produce. And a genome too disturbed to reference against, which is not a
            quality failure: the array may be perfect and the genome is what is disturbed.
          </Text>
          <Text size="sm" mb={10}>
            <b>Copy-neutral is the easiest class to assign a parent to, not the hardest.</b> It
            displaces the parent-allele share by half the mosaic fraction, against a quarter for a
            deletion, because copy number never changes and so the genotype caller never degrades.
            The detector will not fire on a window whose intensity has moved: that is a deletion,
            and calling it copy-neutral would name the wrong event and then invert its origin.
          </Text>
          <Text size="sm" mb={10}>
            <b>No run found is not no disomy.</b> A run of homozygosity finds ISOdisomy, where the
            two copies are the same homologue. Heterodisomy leaves copy number at two and
            heterozygosity normal, so nothing in an embryo alone can see it, and{' '}
            {pct(UPD_NO_STRETCH_RATE, 0)} of confirmed uniparental disomy carries no significant
            run at all. Both facts travel with every negative result rather than sitting in a
            footnote. Runs on {CONSANGUINITY_CHROMOSOMES} or more chromosomes at
            once are the pattern of shared parental ancestry rather than disomy, and the calls are
            flagged rather than withdrawn: the runs are real, what they imply is what changes.
          </Text>
          <Text size="sm" mb={10}>
            <b>Three limits cannot be lifted by any array of this platform.</b> Uniparental
            heterodisomy needs both parents alongside the embryo. A tandem duplication cannot be
            told from an inserted one, because neither channel carries positional information about
            where a duplicated segment landed. And reverse segregation is a named blind spot: both
            homologues separate sister chromatids at the first division and non-sisters at the
            second, and in 20 of 26 observed cases the copy number was normal, so it is invisible to
            any copy-number method. It was the most frequent non-canonical pattern across 23
            complete meioses. No marker density fixes that one, because the rule is wrong rather
            than underpowered.
          </Text>
          <Text size="sm" mb={10}>
            <b>Two more become answerable when you supply more.</b> A second parental array lifts
            heterodisomy. Units of the same embryo can say whether a change came from the gamete
            or arose after fertilisation, which one cell cannot. The report lists which walls
            still stand for the run you actually did.
          </Text>
          <Text size="sm" mb={10}>
            <b>You do not have to tell it which arrays are the same embryo.</b> Load them and it
            works that out, because two biopsies of one embryo are the same genome: they agree at
            95.8% of shared called markers, against 54.9% for a parent and child. Asking you to
            declare the grouping would have been easier and worse, since a mislabelled group
            produces a confidently wrong answer about mechanism, and the separation here is
            forty-one points wide. Where two or more units are found, each change is read against
            the others, stretch by stretch: the breakpoints of all the cells of the embryo cut each
            chromosome, so one stretch reads the same in every cell. Every unit carrying it, same
            direction and same parent where both name one: from the gamete with three units or
            more, consistent with the gamete with two, because two cells can share an error made at
            the first division. One unit gaining what another loses, or a change some units carry
            while another reads that stretch measured normal: after fertilisation. Anything else,
            and any single cell, prints no origin word. A change over stretches that read
            differently gives each stretch its own word. Each call states how many units carry it
            and how many read normal.
          </Text>
        </Section>

        <Section id="limits" title="Scope and limits">
          <Text mb={8}>
            <b>This is research decision support, not a clinical diagnostic.</b> Nothing here is
            validated for clinical use and no result should inform a transfer decision.
          </Text>
          <List size="sm" spacing={6} mb={10}>
            <List.Item>
              <b>It detects a mosaic only above about a third of cells, and does not date an
              aneuploidy to a meiotic division.</b>{' '}
              Detection reads the continuous allelic ratio, since the genotype has a structural
              floor at 90% that adding markers does not move; that reading reports no fraction, and the region around the centromere carries too few informative markers to
              separate the two divisions, and on chromosome 9 it carries none at all. Both are in{' '}
              <SecRef id="segments" /> with their measurements.
            </List.Item>
            <List.Item>
              <b>Gains are read with less reach than losses.</b>{' '}
              Extra copies are called, and the parent of an extra whole chromosome is named from
              the alleles: see <SecRef id="gainorigin" /> and <SecRef id="alleleGain" />. A gain of
              part of a chromosome is not read where the call rate on chromosomes 1 to 22 is under{' '}
              {pct(COMPLEX_CALL_RATE, 0)}, the line at or over which it has been checked against
              known answers. Markers where a parent is heterozygous do not find a gain: measured
              three ways, they found no gain the intensity reading misses. They name the parent of a
              gain once it is found, right on 77 of 77 calls with one parent and 13 of 14 with two.
              This is a stated limit.
            </List.Item>
            <List.Item>
              <b>The page does not phase.</b> It reports which parent contributed, not which of that
              parent&apos;s two chromosomes. Phase requires an informative relative, reads long
              enough to span the markers, or typed gametes. The command line&apos;s sibling
              scaffold of <SecRef id="backend" /> assigns which paternal homologue each embryo
              received where several embryos of one father are loaded, and names the groups from
              one embryo typed outside the array.
            </List.Item>
            <List.Item>
              <b>It cannot detect what the array cannot see.</b> Balanced rearrangements, low-level
              mosaicism below the resolution of a single biopsy, and anything in a region the chip
              does not cover are invisible to it.
            </List.Item>
            <List.Item>
              <b>It checks your labels only so far.</b> It checks that each parental array is the
              sex its slot needs, that two parents are two different people, and whether each
              parent&apos;s genome is in each cell. With more than one candidate father loaded it
              names the one whose genome the cells carry, and names none where two carry. It cannot
              tell a parent from that parent&apos;s close relative.
            </List.Item>
            <List.Item>
              <b>Consanguinity degrades the second-parent axis.</b> Related parents share alleles,
              so a second parent supplies fewer alleles the first lacks, and that axis already only
              separates by 1.6-fold.
            </List.Item>
            <List.Item>
              <b>A single sample cannot reproduce embryo-clustered criteria.</b> Some published
              quality filters operate across all biopsies of one embryo. The quality gates read one
              sample at a time, so they flag candidates rather than reproducing the published
              filter.
            </List.Item>
            <List.Item>
              <b>Contamination is not modelled.</b> A mixed sample can present as biparental. The
              heterozygosity-plausible gate catches gross cases; it is not a contamination assay.
            </List.Item>
            <List.Item>
              <b>No liftOver.</b> A build mismatch is reported, never corrected. See{' '}
              <SecRef id="assembly" />.
            </List.Item>
          </List>
          <Text>
            Confirm any result that matters by an independent method. The tool is built to make
            that confirmation easy to specify: the report lists every bar the run compared a
            measurement against, and each withheld call with the gate and the numbers it fired on.
          </Text>
        </Section>

        {/* --- 24 ------------------------------------------------------------------------ */}
        <Section id="privacy" title="Privacy and data handling">
          <Text mb={8}>
            Array files from an embryo experiment are among the most identifying artefacts in this
            workflow: they describe a family. The terms promise that nothing about a family is
            submitted or retained, and the architecture is what makes that promise checkable rather
            than merely stated.
          </Text>
          <List size="sm" spacing={6} mb={10}>
            <List.Item>
              <b>There is no endpoint to send them to.</b> Every file is read by the browser using
              the file streaming API. No genotype is transmitted, and no request carrying one
              exists in the code.
            </List.Item>
            <List.Item>
              <b>Nothing is stored.</b> Parent genotypes live in memory for the run and are dropped
              when you clear or reload the page. There is no local database and no cache.
            </List.Item>
            <List.Item>
              <b>The report is built in the tab.</b> The PDF is typeset in the browser rather than
              on a server, specifically so that producing it does not require uploading anything.
            </List.Item>
            <List.Item>
              <b>Hashes travel instead of files.</b> The report carries the SHA-256 of each input,
              which lets a reviewer confirm they hold the same file without a file ever moving.
            </List.Item>
          </List>
          <Text>
            You can verify all of this: open the network panel and run an analysis. The requests
            are for the page and its own files (the founder panel every array is read against, the
            genome map that places chromosome arms, the logo the report carries), a status check
            of the server, and, if you use them, the bundled example files. None carries a
            genotype.
          </Text>
        </Section>

        {/* --- 25 ------------------------------------------------------------------------ */}
        <Section id="references" title="References">
          <ol style={{ paddingLeft: 20, margin: 0 }}>
            {ORDER.map((id) => {
              const c = CITATIONS[id]
              return (
                <li key={id} id={`ref-${id}`} style={{ marginBottom: 8, scrollMarginTop: 12 }}>
                  <Text size="sm">
                    {formatCitation(c)}{' '}
                    {c.url && (
                      <Anchor href={c.url} target="_blank" rel="noreferrer" size="sm">
                        {c.doi ?? 'link'}
                      </Anchor>
                    )}
                  </Text>
                  {c.note && <Text size="xs" c="dimmed">{c.note}</Text>}
                </li>
              )
            })}
          </ol>
        </Section>
    </DocsShell>
  )
}

/* --- helpers, matching the panel docs ---------------------------------------------------- */

const Wide = ({ children }: { children: ReactNode }) => (
  <div style={{ overflowX: 'auto', marginBottom: 10 }}>{children}</div>
)

const ExRow = ({ k, v, mono }: { k: string; v: string; mono?: boolean }) => (
  <Table.Tr>
    <Table.Td
      className={mono ? 'om-mono' : undefined}
      style={{ width: 190, color: 'var(--om-text-dim)' }}
    >
      {k}
    </Table.Td>
    <Table.Td style={{ whiteSpace: 'normal' }}>{v}</Table.Td>
  </Table.Tr>
)

/** A row whose leading cell is a label and whose rest are figures, right-aligned and monospaced
 *  so a column of percentages can be read down. `plain` for rows whose cells are words. */
const NumRow = ({ c, plain }: { c: string[]; plain?: boolean }) => (
  <Table.Tr>
    {c.map((v, i) => (
      <Table.Td
        key={v + String(i)}
        className={i && !plain ? 'om-mono' : undefined}
        ta={i && !plain ? 'right' : undefined}
      >
        {v}
      </Table.Td>
    ))}
  </Table.Tr>
)

const int = (n: number): string => n.toLocaleString('en-US')

const ordinal = (n: number): string => {
  const s = ['th', 'st', 'nd', 'rd']
  const v = n % 100
  return `${n}${s[(v - 20) % 10] ?? s[v] ?? s[0]}`
}
