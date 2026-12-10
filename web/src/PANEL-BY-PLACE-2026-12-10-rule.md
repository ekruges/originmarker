# A founder panel keyed by place, not by one chip's part numbers

Written 2026-12-10 before any measurement. The claim, the rule, the bars, what a failure means.
Results go in section 5, pass or fail.

## 0. What stops the corpus today

The first run of the shipped tool on a corpus series refused, correctly and by name:

    Not scored: this file is not from the UK Biobank Axiom chip, the only chip this tool is proven
    on, so none of its numbers apply. The founder panel holds 0 of its 3,999 autosomal markers
    (0.0%); a UK Biobank Axiom file has all of its autosomal markers in the panel.

The reader was not the problem. GSE93353's file resolved all six of its columns through aliases
already in `platform.ts`, with no conversion, and 3,999 autosomal markers were counted. The
refusal is the founder panel:

- `web/public/panel/founders-gse186441.tsv.gz` is `probeset  freqB  n` on `AX-…` ids.
- `web/public/chip/axiom-ukb-wcsg-na35-grch37.tsv.gz` is `marker  chrom  pos  fileChrom  filePos`,
  also on `AX-…`.
- **Neither file holds a single rs id.** GSE93353 names its markers `rs3094315`.

Zero overlap, so zero founders called, so the run stops at `MIN_FOUNDERS_CALLED: 100`. This is not
one series: GSE93353, GSE39332, GSE33522, GSE25925 and GSE25864 are all Illumina text files with
positions and no Axiom part numbers.

## 1. Why a position key is the right key, and the hazard that makes it dangerous

An allele frequency is a property of a variant, not of a chip. The two shipped files join on the
Axiom probeset id to give `chrom  pos  freqB  n`, which any file carrying positions can be looked
up in. Nothing is fetched, no vendor annotation is read, no chain file is involved.

**The hazard is allele orientation, and it crosses wires rather than dropping markers.** `freqB` is
the frequency of the allele the Axiom chip calls B. Another chip at the same position may call the
other allele B. In `parentGenome.addCarry`:

    const own = parent === 'BB' ? freqB : 1 - freqB
    if (own >= RARE_MIN && own <= RARE_MAX) { ...signal class... }
    else if (own >= 1 - RARE_MAX && own <= 1 - RARE_MIN) { ...control class... }

`parent` is the genotype label from the file being read, in the NEW chip's convention. `freqB`
comes from the panel, in Axiom's. A flip turns `own` into `1 - own`, which moves a marker out of
the signal class and into the control class. The control class is the one that says the signal is
not noise. A panel that ignores orientation would therefore not lose markers; it would feed the
scorer its control markers as signal and its signal markers as control, at an unknown rate, and
every number would still print.

**Orientation is settled from the cohort, not from a vendor file.** At a marker, the share of B
across many unrelated arrays of the new chip estimates that chip's own freqB. Compare it to the
panel's `f`: the hypothesis nearer the observation wins. This is the same shape as the cohort
cluster centres in `NORM-XY-rule.md`, and it carries the same honest consequence, which is stated
here rather than discovered later: **a panel resolved this way is a property of the sample AND the
cohort it was read beside.** The provenance must say so.

The reason this is sound rather than a fudge: where the two hypotheses are too close to separate,
the marker is one the consumer already discards. Both classes require `own` inside [0.02, 0.20] or
[0.80, 0.98]. A marker whose `f` sits near 0.5 falls in neither class and is never read. So the
markers where orientation cannot be decided are exactly the markers whose orientation does not
matter. **Bar C2 tests that claim rather than assuming it.**

## 2. The rule

- A new input table `chrom  pos  freqB  n`, built by `audit/` from the two files already in the
  repository. No download, no vendor annotation, no chain file.
- A chip whose files carry positions resolves the panel by place. Orientation per marker is decided
  from the cohort read in the same run, by the margin in C2.
- A marker whose orientation cannot be decided at that margin is **dropped from the panel for that
  run** and counted, not guessed and not silently kept.
- The run states, in its provenance, that the panel was resolved by place against a named cohort,
  how many markers it covered and how many were dropped undecided.
- The Axiom path is untouched: an Axiom file resolves the panel by probeset id exactly as now.
- Every bar not measured on the new chip goes in that chip's `NOT_VALIDATED`, so the run says which
  of its numbers are the proven chip's and therefore do not apply.

## 3. The bars

- **C1. Coverage.** The share of GSE93353's autosomal markers the position-keyed panel places.
  **If this is under 50% the route is abandoned** and this file records that the two chips do not
  overlap enough to share a panel. Measured before anything is built.
- **C2. Orientation decidable where it matters.** Of covered markers whose panel `f` is outside
  [0.20, 0.80], the share where the cohort separates `f` from `1 - f` by at least 0.10 in observed
  B share must be **at least 95%**. Below that, the dropped fraction is too large to call the panel
  resolved and the rule is narrowed to the markers that do decide.
- **C3. The proven chip does not move.** `scripts/scorecard.sh` on GSE148488 must reproduce the
  6.37.0 scorecard's 88 lines **exactly**. A chip-independent panel that changes the proven chip's
  numbers is wrong, whatever it unlocks.
- **C4. Nothing is silently adopted.** A run on the new chip lists in `NOT_VALIDATED` every number
  taken from the Axiom profile, and the page and the CLI both say so. Checked by the existing
  requirements and bars audits, not by reading the file.
- **C5. It produces a capability, not a table.** At least one GSE93353 quad must score end to end
  and return per-chromosome origin calls. A panel that loads and scores nothing has shipped
  nothing, which is requirement 12 of the requirements audit.

All five must pass. C1 under 50% stops the lane on its own.

## 4. What is deliberately not decided here

- Whether the new chip's own bars (dropout rungs, heterozygosity floors) should be measured. They
  should, eventually, and until then they sit in `NOT_VALIDATED`. This lane admits a chip; it does
  not validate one.
- The placenta-and-cord agreement test over 109 conceptuses. That is the measurement this unlocks,
  not this lane's bar, and it gets its own pre-registration so a tool change and the measurement
  that judges it are never decided in the same file.

## 5. Results

### C1 FAILS at 20.61% against a bar of 50%. The lane as written here is stopped.

Measured on om-dev from the two files in the repository, joined on the Axiom probeset id, against
all 492,625 autosomal markers of GSE93353:

| | |
|---|---|
| panel probesets | 803,906 |
| of those placed by the shipped Axiom map | 803,906, at 796,564 distinct positions |
| GSE93353 autosomal markers | 492,625 |
| placed by the position-keyed panel | **101,516 (20.61%)** |
| of those, f outside [0.20, 0.80], the only class either arm reads | 70,374 |
| of those, f inside [0.20, 0.80], never read | 31,142 |

Section 3 says "if this is under 50% the route is abandoned", so it is, under this file.

### The bar was the wrong quantity, and saying so after seeing the number cannot rescue it

C1 was there to answer one question: do the two chips overlap enough to share a panel. It asked
that as a **share of the foreign chip's markers**. The tool's own requirements are **absolute
counts**, and they are committed constants, not judgements made today:

- `MIN_FOUNDERS_CALLED: 100` — `web/src/platform.ts:219`
- `MIN_SAME_HOM: 10_000` — `web/src/platform.ts:216`
- `MIN_CARRY_MARKERS = 50` per chromosome — `web/src/parentGenome.ts:61`

101,516 placed markers, 70,374 of them in the class the scorer reads, is about 3,200 per autosome
against a floor of 50. So the question C1 existed to answer has the opposite answer to the bar C1
set: the chips do overlap enough.

**That realisation arrived after the measurement, so it does not pass this lane.** A bar recognised
as wrong once its result is known is a bar being fitted, whatever the argument for it. The lane
stops here with C1 recorded as failed, and the question is put again in
`PANEL-BY-PLACE-2-2026-12-10-rule.md`, whose bar is read off the three committed constants above
rather than off the 101,516.

### Two things worth keeping from the measurement itself

**The shipped Axiom map places every one of the panel's 803,906 probesets.** 796,564 distinct
positions, so about 7,300 probesets share a position with another. A position-keyed panel therefore
has to say what it does with a collision, which no bar in this file asked about and which the next
file must.

**31,142 of the 101,516 covered markers are ones the scorer never reads**, because their frequency
sits in the middle where neither the signal class nor the control class takes them. Any coverage
figure that counts them overstates what a panel delivers. The next file counts the usable class.
