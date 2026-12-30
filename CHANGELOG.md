# Changelog

Releases are named after the biology of crossing over. All dates 2026.

The entries below are unusually detailed about bugs. That is deliberate: this tool's output
informs which parental allele an embryo inherited, so a plausible wrong answer is worse than
an error. An error gets investigated; a plausible wrong answer gets used. Anyone deciding
whether to trust a panel from an older build deserves to know exactly what it got wrong.

---

## 6.39.1 "Microhomology"

**A rebuilt parent is read on every chromosome his file holds.** A chromosome counts as being in a
parent's file when the file holds at least half of the chip's markers there. A parent rebuilt from
single-copy cells states a genotype at about half of the chip's markers or fewer everywhere, so the
page set most of his chromosomes aside as "not in this file" and withheld every parental call on
them. The page has done this since 6.33.0. A rebuilt parent's file is now judged against its own
share of the chip: a chromosome is missing when it holds less than half of what his autosomes hold
together, or nothing at all. A measured array is judged as before.

On 213 one-parent readings of public arrays with 274 chromosomes of known parental origin, 215 are
named correctly, against 156 in 6.38.0, and the parent named is the same on every chromosome as
when none is set aside. On 39 two-parent readings, 113 of 137 are named correctly before and after
and no parent named changes. A panel read against a rebuilt parent in 6.33.0 to 6.39.0 may lack
parental calls it could have made: read it again.

## 6.39.0 "Microhomology"

**A targeted cut is read on each side of it, against three references.** The dosage at a targeted
site was read in a window centred on the cut, which averages the lost side with the intact one. The
cut ladder reads spans outward from the cut on each side, from half a megabase to the whole
chromosome, against the rest of the chromosome, the cell's undisturbed majority, and the per-probe
reference's own zero, which is the only one that can read a loss covering most of a chromosome.
Every rung is judged against its own threshold, measured on 11,836 uncut coordinates of 44
verified-clean cells: 4.75 at a megabase to 40.69 at a whole chromosome. On a laboratory's 52
readable hand-called segmental calls it reads 48 where the shipped window scan reads 9; on
constructed edges, 195 of 204 near-nullisomy edges against 66, and 94 of 200 one-copy edges against
2. Nothing the scan catches is missed by it. Its price is stated beside it: it fires at 17% of
uncut control sites against the scan's 6.2%, and at 0.2% of verified-clean coordinates against 0%.
Where the two disagree the ladder governs, and the scan's silence is reported as unconfirmed with
its cause: real one-copy events read -0.37 to -0.49, inside the -0.72 to +0.38 of the artefacts the
scan's gate was set against, so no setting of that gate separates them.

**A level reads as copies, with an interval.** One copy is not the midpoint between two and none:
the span over the step is 4.7 on autosomes, so a midpoint rule reads about a third of a copy high.
The floor is the autosomal near-nullisomy at -1.82, never chrY's -0.87, which is a full copy too
high. Each probe's cohort median is subtracted first, because probe bias on this platform is a fixed
field of sd 0.37 log2 that does not average down with span. Every copy reading carries that
reference's own level at the site: where 39 of 90 cells carry one 16q loss, a reference built from
them sits 0.4473 log2 low there, enough to erase 0.80 of a copy from the cells that carry it and add
0.82 to those that do not.

**Whether material is uniparental is read from one array; which parent, from none.** Two allele
channels over the autosomes, each with its threshold at the euploid controls' own centile. Over 83
euploid arrays and 32 whole-genome one-copy arrays, the middle band's prominence reads AUC 0.916 and
finds 24 of the 32 at 5 of 83 euploid, and the longest homozygous run, no-calls skipped, reads 0.888
and finds 26. Intensity cannot answer this at all, AUC 0.343, because every intensity reference is
normalised inside the cell. One array names no parent: Y-bearing material is paternal, 8 of the 32,
and the rest are not thereby maternal. Over 601 arrays read with no parent, no sentence names a
parent its evidence does not support. The labels are the hand caller's own karyotype calls, and
every reading says so.

**The array is asked what it is, and refuses by name where it cannot say.** One cohort normalises
the sex chromosomes against a sex-matched reference and three do not, so a male cell's chrX reads
-0.009 there and -0.39 elsewhere, with nothing declaring which. A Y-bearing cell settles it; a cell
with no Y is refused rather than given a default that is wrong half the time. Whether material is
bulk DNA is refused always, because no number in an array separates it from a very clean cell.

**Where these show.** The readings are carried in the result; the page, the report and the command
line print none of them yet. The report's methods count the 8 thresholds they add and list them in
the bar table, which on some reports adds a page. Nothing else any surface prints changes.

**Recorded as open.**
- The dispersion factor the ladder divides by rises from 68.5 at 76 markers to 1,675 at 23,455,
  twenty-four-fold where the fitted exponent predicts about threefold. At the widest spans it rests
  on as few as four bins. A larger divisor only withdraws a call, never makes one.
- The ladder fires at most of the hand-called rows read as nothing. Whether those are wrong calls or
  steps not called is not decided here; ten of ten copy-neutral calls re-read independently carry a
  real intensity step, so the rate is an upper bound on the ladder's error.
- A per-probe reference does not yet leave out an event its cohort shares; its level is printed
  instead, and a median does not move until over half the cohort carries the event.

**What was run.** The full gate on the merged tree, 94 jobs, none failed, against the full output of
the 6.38.0 code. The 4,332 built-event records and all 30 suite files are identical. All 853 row
records change only in the report: the methods name the release and count 8 more bars, the bar table
lists them, and on 260 records it runs a page longer, which moves the page count and footers. No
other field of any record moves. The scorecard on GSE148488 equals 6.38.0's, 88 of 88 lines. Before
the merge the parents lane read the same rows on both trees, and no chromosome's named parent
changes.

---

## 6.38.0 "Protospacer"

**A file is read for what it holds, or refused with the true cause.** Six ways a file used to be
read wrong without a word now read right or say why. Over 152 clean files, 135 public arrays and the
17 shipped examples, none of the six occurs, and nothing read today changes: 121 row-runner records
are byte-identical and the command line prints the same. Against the clean file of the same cell:
lower-case `x` and `y` are the sex chromosomes (11 of 11 rows read XY as XY), decimal commas read (6
of 6), and an empty allele-fraction or log R column reads as the column removed, with the record
naming the channel absent. Ids that repeat with conflicting values are left out and the run says so;
on one cell that brought back a lost monosomy 17, and on another the ten changes the repeats had
hidden. A file that is not a genotype export is refused by what it is: IDAT, CEL and CHP files are
named with the reading each needs, a GenePix or copy-number-only table is said to carry no allele
channel, a Final Report without allele columns is no longer counted as "6 samples", and a raw
intensity file exits 2 with "no genotype calls" where it used to finish at a call rate of 0.00%.

**A chromosome the file does not carry readably is withheld on every path.** The page already
withheld it. The row runner and the command line read the few no-calls left on it as a loss: on a
file where 44,753 of chromosome 5's 46,379 ids conflict, they called 5 lost from the 1,626 rows
left. Every path now says 5 was not read and calls nothing on it, in the page's words. A parent's
file is read the same way: on a chromosome it holds under half the chip's markers on, the row runner
now reads the cell as with no parent loaded, as the page already did.

**The reader holds 280 MB less while it reads a file.** Telling a repeated marker id from a new one
held one joined string per id, 308 MB on an 826k-marker array where a map of the rows takes 28 MB, and
that took the built-event runner past its 1024 MB heap on every job that builds a gain from a parent.
A repeat is now judged against the first row of its id, value by value, and reads equal exactly where
it did.

**The command line streams its files.** A file cut at an arbitrary byte is refused from its head at
124 MB where it crashed at 2,406 MB, and a 185-sample matrix at 122 MB where it took 2,018 MB. Each
line is decoded from its own bytes, which took the heaviest batch from 2,462 MB to 962 MB and the
other from 1,647 MB to 713 MB. A format that can only be refused is refused from its first lines
instead of after streaming about 4 GB for two hours. On the merged tree the streaming reader was found
saying conflicting ids were left out while keeping them, because it bypassed the filter the page
uses; it now leaves them out on both. The 135 public arrays read the same before and after.

**The chip is recognised from its own markers.** 104 of 104 and 114 of 114 PsychArray adults read as
single-cell material and now read bulk, the highest implied dropout 3.6%. `--panel` alone no longer
reads a different chip as Axiom: it is refused, naming 0 of 492,625 autosomal markers found, and the
run names the profile it used. A one-sample Axiom matrix reads with no map flag, and a gzipped marker
map reads byte-identically to the plain one. An array that is bulk-like overall with its
heterozygosity localised, a dispermic androgenetic mole on unamplified tissue, now reads stage
unknown with that cause, where it read single-cell.

**`om father` never names a woman's file.** The parent check asks whether a file's genome is in the
cell, and a cell carries its mother's as surely as its father's, so a mother could be named as the
father. A candidate reads female only where the Y reading and the X heterozygosity agree; a female
candidate is never named and the output says why, and where sex cannot be read the file counts for
no one. 0 of 14 runs name a woman, and both true-father runs still name him.

**A file with no allele fraction is not read as haploid.** Its stage is unknown and the caveat says
the haploid reading needs the allele fraction the file lacks. A cell's file with that column removed
read haploid while both parents' genomes were found in it. In a parent slot such a file is still
refused at or under the 10.5% haploid line, now in words that do not say haploid; true adults read
14.1% and up and are read as before. The 99 clean records are identical.

**"None of this parent's genome" is said only where absence is shown.** The verdict reads the share
of the adult's rare alleles the array shows beyond the rate at which it shows rare alleles the adult
lacks, c* = (c - r) / (1 - r), which drop-in, a second embryo or a third genome cannot move. Over 227
unrelated pairs c* runs 0.069 to 0.430. Over 0.430 the array shows that adult's alleles more than
any unrelated adult's has, as a 50/50 mix holding the mother's child and a triploid holding her whole
genome do at 0.67 to 0.72, and the verdict is "not shown to be a parent" with the reason, never "none
of her genome". The 102 rows that read "none" on 6.37.0 sit at 0.07 to 0.27, so this moves none of them.
Two of them read "not shown" in this release for another reason: with the chromosomes their
father's file does not carry withheld, they read 9 and 8 chromosomes, under the 10 a "none" needs.
The one error this can make is an unrelated adult over 0.430 reading "not shown", which is still
true.

**A cell carrying one parent's genome gets the class its zygosity says.** On an amplified single
cell drop-in fills the heterozygous band, so the class was chosen while zygosity was still unknown
and fell through to "unclear" with no reason given, printed beside a zygosity the alleles had read
as uniparental homozygous. The class now follows that same allele reading, only where no class was
reached and only toward one parent. 14 of 14 resolved pronuclei read the correct parent and none a
wrong one, and the 102 known-biparental arrays still read biparental.

**Two parents or one is decided between two stated hypotheses.** The diploid class compared a rate
with its own expectation under the two-parent hypothesis, so a true biparental sample fell on the
wrong side about half the time: one printed androgenetic at a margin of 0.54% while 18,927 of the
18,948 markers where its parents are opposite homozygotes read heterozygous in it. Both hypotheses
are now stated, two parents and one parent at the chip's genotype error rate, and the class goes to
the one the count favours ten to one, or reads unclear. Where the error rate measures zero the class
is withheld. Each call prints both predictions and the margin. All 102 placenta and cord arrays of
its series read biparental, and 0 of 26 pronucleus, sperm and egg-donor rows move.

**A site the run finds nothing at says which stage declined it.** Where a window over the site was
proposed and the gate refused it, the verdict says so with the number the gate fired on; where no
window was proposed, it says the gate was never asked. Of 1,440 constructed losses the scan missed
1,422 the first way and 16 the second, so one wording for both pointed a reader at the wrong half.
A site on a chromosome called lost whole now answers with that call instead of "nothing found", and
an array with no undisturbed majority to centre its intensity on says so. The command line now
prints the notes as well as the limits, and the download carries the limits, the notes and the site
verdict, where it carried none of them.

**The second chip reads against a panel of its own.** The HumanCytoSNP-12 v2.1 read the proven
chip's founder panel through an id map whose allele orientation was never established. Its own
panel is now built from 846 adult blood arrays on that chip, the frequencies derived from their raw
intensities by the clustering 6.37.0 measured, and every autosome clears the carry floor (chromosome
22 lowest, 68 against 50). A real CytoSNP-12 array reads bulk at 30.58% heterozygosity against the
chip's measured 31.0%, and its loaded parent is shown to be a parent, where the proven chip's panel
reads 0 of 0 chromosomes. A chip whose bulk heterozygosity is not measured is refused, naming
`--bulk-heterozygosity`: read with another chip's figure, a healthy adult man's blood read as a
single cell with 43.6% dropout and gynogenetic. Joining the shipped panel to another chip by
position was measured and dropped, because 347 usable markers arrived where 1,100 are needed.

**With no parent loaded, a gain read from intensity alone is listed as seen once.** It was counted.
The counted no-parent gains were right on 6 of the 10 the answer key could judge, and the same
reading with a parent loaded is already listed apart for being right about half the time. The row
stays on the card with its evidence; the sex-chromosome line stays counted. It is counted again when
a kind of gain row is right on at least 90% of at least 10 rows from independent arrays.

**A stated limit, now in the tool's own words.** Markers where a parent is heterozygous do not find a
gain: measured three ways, they found no gain the intensity reading misses. They name the parent of a
gain once found, right on 77 of 77 calls with one parent and 13 of 14 with two. `om taxonomy` prints
it under trisomy and segmental duplication, and the documentation's scope section states it.

**The constructed-loss harness is on main.** Losses built into real arrays are scored on both loss
channels apart, so the testing phase runs from main.

**Measured and withdrawn.** Telling a wrong file in a parent slot (a sibling's cell, a cell of the
same embryo) from the right one on amplified cells: four methods were registered before they were
run (the file read against the cell in 10 Mb stretches, the file's own drop-in, a kinship score
against the mother, and the stage reading), and each failed its own bar, because an amplified multi-cell biopsy and an adult's array
overlap on every per-file measure this data allows. None shipped, so no true parent is refused by
any of them. The question stays open.

**Recorded as failed, and open.**
- `om stage` does not yet withhold a chromosome the file does not carry readably, so on such a file
  its stage line can differ from the row runner's by that chromosome. With the chromosome taken out,
  all five measured rows match exactly.
- A thinned export of the proven chip (about 83,000 markers) is refused whole by the chip check, so
  no notice of what it lacks can print. Whether it reads right at that density is measured next.
- A parent file refused by the chip check is handled two ways: the page scores the cell against the
  other parent without saying the file was refused, the row runner refuses the row.
- Under a 60% call rate the page reads zygosity from the alleles against a loaded parent and the
  Python command line reports it unknown. The page's reading was right on the 3 of 71 rows where it
  applies; the Python command line has no founder panel to read it from.
- A cell's file with its allele-fraction column removed, read with both parents, lists 6 stretches
  seen once where the clean file lists none. Each names no parent and is graded F.
- A cell's file with no allele fraction, loaded as a father, is accepted and said to read as failed.

**What was run.** The full gate on the release tree, 94 jobs, none failed. The 4,332 built-event
records equal the gate baseline's. Of 30 suite files 28 equal it, and the 2 that differ, by 3 census
lines, read the same on 6.37.0, so they predate this release. The same 853 rows were run on 6.37.0
to read this release alone: 300 records are identical and 553 change. 312 change only in what is
printed, the download's note column and the 0.430 ceiling among the bars a row lists. 182 rows whose
father's file is a reconstruction now say the father's file is incomplete and read the chromosomes
it lacks with no parent: 112 parent names are withdrawn, none is added, one changes (a lost
chromosome on a haploid cell, now named from the whole-genome reading), two findings are added and
one removed, and two "none" verdicts read "not shown". 56 no-parent rows list 79 intensity-only
gains as seen once. 3 haploid cells carrying only the father's genome read androgenetic where they
read unclear. The first gate run, on the tree before the reader fix, stopped 20 of its 48
built-event shards at the 1024 MB heap and is recorded as failed; the two trees' outputs are
identical wherever both finished. The scorecard on GSE148488 equals 6.37.0's, 88 of 88 lines. On the
page: a no-parent chromosome 3 gain sits under seen once as one reading; a mother over the ceiling
reads "not shown to be a parent" at 0.67 with no sentence of absence; a cell's file with no allele
fraction reads stage unknown with the caveat; and a public trio with both parents loaded reads 3
changes and 1 seen once.

---

## 6.37.0 "Resolution"

**Raw X and Y intensities become the two channels the scoring reads.** An archive that publishes
only the two raw intensity values could be read as a table and scored on nothing: the B allele
frequency and the log R ratio were absent, and every channel that needs them refused. The cluster
centres those channels are derived from live in no file, so they are estimated from a cohort, and
which cohort did the estimating is recorded with the result. On the 5,062-array products-of-
conception series the centres are estimated from its 2,173 adult blood arrays alone, because the
miscarriage tissue is roughly 60% abnormal and clustering on it would calibrate on the thing being
detected. 79.25% of markers on the v1.0 platform and 73.39% on v2.1 resolve three clusters, and the
log R ratio resolves on 99.998%. A marker whose clusters cannot be separated is reported unresolved
and never given a value.

Two things were measured rather than assumed. 98.16% of the known-diploid blood arrays read every
autosome within 0.15 of zero. And in the miscarriage tissue the gains rank chromosomes 16, 22, 15,
21, 13, 14 and 18, which is the published first-trimester trisomy spectrum, from centres estimated
on adult blood carrying none of those trisomies.

**A file that is not what it is said to be now fails loudly and says which test failed.** Given an
unrelated adult in a parental slot the run used to finish and report a candidate mixed sample,
telling a reader their embryo was contaminated on the strength of a comparison with the wrong
person. It now refuses, naming that none of the file's genome is in the cell while the cell holds
two parental genomes of its own. On four real embryo cells, each against its own egg donor and a
stranger, four of four wrong files refuse and none of the four true mothers does; the statistic
runs -0.108 to +0.272 on a true mother and -0.653 to -0.618 on a stranger. A file too small to read
refuses with its own counts, where a real export cut to 5,000 markers was previously scored. With
the founder panel missing the command line used to print a stage for a chip it could not identify
and exit cleanly; it now exits 2.

**One table of column roles reads every major SNP array text format.** The Illumina raw intensity
matrix, the Affymetrix calls matrix, the Affymetrix summary and SNP 6.0 wide tables, the Affymetrix
per-sample long export, and PLINK in both its binary and text forms all now read, through one
detector rather than a reader each. A real 185-sample Affymetrix call matrix that produced format
null and zero rows now reads 825,656 rows with no unreadable genotypes. A confidences file shares
its header with a calls file and is refused by name, because nothing reads a per-call confidence
and read as calls it would report every marker a no-call. A run whose arrays are not all one genome
build refuses, as a run of mixed chips already did.

**Where the allele channel carries no structure, the tool says so instead of reading it.** Whole-
genome amplification can flatten the heterozygous cluster at 0.5 that this channel is read against,
and the scoring went on reading it anyway, so which parent supplied an extra copy could be answered
off a channel holding nothing. The shape of the allele fractions inside the band is now measured as
the mean distance of the in-band readings from 0.5, and compared against the 0.175 a band with no
structure in it sits at, which is arithmetic rather than a measurement and so has nothing to tune.
Above it the channel is declined, the decline is printed with its own numbers, and the gain and loss
rows that would have named a parent from the alleles name nobody and carry no confidence. Copy
number from the intensity, and whose allele is absent from the genotype calls, do not use this
channel and are unchanged.

Of 12 bulk adult donor arrays none declines, at a median of 0.0345. Of 108 amplified embryo cells 5
decline, and of 15 pronuclei 12 do: on that last material the in-band readings are pushed to the
band's edges, so the channel is worse than uninformative there. Five real arrays were diffed as
whole runs between the two heads and are byte-identical apart from the added line, a parental
absence segment keeping its confidence of 0.7809253907553079 over 9,600 markers.

**A named site gets a verdict, or the reason it cannot have one.** `om origin --site chr:pos` asks
what the run can say about one position: whether a called edge is near enough to attribute, whether
the change is elsewhere, or whether the array was blind there. The null, the rate a lost copy reads
and the informative markers all come from where the chromosome-level blindness gate takes them, so
the limit printed for a site and the gate deciding blindness cannot quote different numbers. A run
with one parental array cannot measure that rate at all and says so rather than borrowing a
published figure. On a real blastomere the scan needs 2,548 informative markers at chr1:100,000,000,
about 15.1 Mb at the density there, and the same count at chr16:30,000,000 comes to about 12.6 Mb;
both are above what the chip allows, so silence at either is reported as blindness and not as
absence.

**How good a rebuilt parent can get is now measured.** Over 638 chromosomes called in both arms a
measured parent and a parent rebuilt from pronuclei agree on 633, and four of the five disagreements
sit inside the method's own noise. Contamination falls from 0.092 at two pronuclei to 0.026 at
eight, but the knee is at six and the eighth product is worth 0.009. What stays unrecoverable is
dropout rather than marker density: of the positions below the depth bar, 131 had no product speak
and 16,441 had all eight speak and say something impossible for a haploid cell. Three attempts to
close the remaining gap were registered in advance and all three failed their own bars, and the
reason generalises: the estimator is already invariant to per-marker confidence, so the error cannot
be corrected from the products alone.

**A plink set dropped on the page reads as one sample.** PLINK comes as three files or as two, and
the page's drop box took one file to be one sample, so a set could only be read from the command
line. Files sharing a stem with plink extensions are now grouped and handed to the fileset reader
whole, and the sample carries the set's name. A set that is not whole is refused by naming the file
it lacks, `sample.fam is missing`, instead of by saying the files are not a fileset. Which file is
which is still read from the bytes: the names decide only what belongs together and what to call
what is absent, and a file whose name ends in a plink extension but whose contents are an array
export is read as that export.

**Marker maps for both profiled chips now ship.** Three of the formats this tool reads carry marker
identifiers and no position, so without a map every row of them is dropped by name, and neither
chip's map was in the tree. A UK Biobank Axiom map of 845,487 markers and a HumanCytoSNP-12 v2.1 map
of 294,602 are built by `tools/build_marker_map.py` from each vendor's published annotation, and
each map's header records the source, its digest and the command that rebuilds it. No chain file is
read at any point: the CytoSNP-12 map in use until now had its positions lifted through a UCSC
chain, which is licensed for non-commercial use only and so cannot be sublicensed under this
repository's licence. The maps are served as static files and fetched only when a dropped file's own
format carries no position, so they add nothing to the page's JavaScript; a format that carries its
own positions is never given one. A real 836,727-marker Affymetrix call matrix dropped on the page
now places 836,725 of its markers and drops 2 by name, where before it produced no rows at all.

---

## 6.36.0 "Resection"

**A loss of part of a chromosome is found on its intensity, not only where the array stopped
calling.** The scan that nominates a candidate piece read one channel: the markers the array failed
to genotype. A real loss leaves that channel quiet wherever the array keeps calling across it, and
such a piece was never offered to the magnitude test at any depth. The same fault was found and
answered on the gain side; the loss side kept it until now. A second arm nominates on the intensity
itself, from the markers under the 0.30 quantile of the sample's own reference chromosomes, and a
candidate then has to clear the tests the loss arm already applied: a median fall of a whole copy,
2,400 markers, and 1 Mb of reported span. Nothing was loosened to let it through, and a region both
channels see is still reported once.

**What that changes in a panel.** Edges move toward where they are stated. On the arrays this tool
was not built on, an edge within 1 Mb of the stated one went from 9 to 11 and within 5 Mb from 25 to
29, and the median distance from a stated edge fell from 3.00 Mb to 2.35 Mb. Three chromosomes that
carried no segment at all now carry one. Where a whole-chromosome call had been withdrawn and an
arm-wide stand-in stood in its place, the printed piece is now the window the scan found, so a claim
that read as the whole of 10q may now read as a span inside it.

**What it does not change.** No further loss of part of a chromosome is found: 15 of 40 stated
segmental losses before, 15 of 40 after. Whole-chromosome losses, 31 of 49, and euploid cells left
alone, 32 of 32, are untouched. A panel from 6.35.0 names the same pieces this build names; they are
placed better.

**What it costs.** One chromosome stated normal now carries a loss call, 1172 of 1179 left alone
before against 1171 of 1179 after, and one chromosome stated as a gain is now called the other way.
That cost was weighed against the edge placement and accepted rather than avoided. Anyone comparing
a 6.35.0 panel against this one should expect a small number of pieces on chromosomes that were
silent before, and should read a new piece on an otherwise normal chromosome with that in mind.

**The scorecard command runs on a smaller machine.** `scripts/scorecard.sh` rebuilds the father from
his eight pronuclei, which needs about 3.5 GB of V8 old space. Node sizes its default old space from
the memory of the machine it is on, so on a smaller one that rebuild aborted near the heap limit and
the scorecard could not be produced at all by the one command the script documents. It now asks for
a 4 GB old space where the caller has set no `NODE_OPTIONS` of their own, and says so in its header.
Anyone whose scorecard run died there was hitting the script and not their machine.
---

## 6.35.0 "Lyonization"

**One X is not read as two.** With a parent loaded, a cell with one X and no Y printed "XX: chrX
sits -0.31 log2 from this sample's autosomes, which is two copies". That branch took two X as its
answer whenever the level was short of a copy step, and did not read the heterozygous calls on
X, which the reading with no parent already did. X is now read the same way with a parent as
without. Such a cell prints "not read: chrX reads one copy by its calls and chrY is absent", in
every setup. It does not yet print 45,X: see what is open, below.

**A piece of X is not a whole X.** A gain of Xp alone, 0 to 40 Mb, printed "47,XXX: an extra X"
with a whole-chromosome row, because the median of X crossed the copy step. A whole X gain or
loss is now called only where both arms carry it, each by the whole step. A piece is said as a
piece: "a gain of a piece of X, not of the whole X".

**The number of Y is not read, and the line says so.** A cell with two Y printed "XY". Before
anything was built the Y level was measured on every XY record: 74.8% of all 107, and 92.0% of
the 25 public ones, sit within 0.29 log2 of their median, where 95% was asked for a count to be
built. So none is built, and a line with a Y now ends "The number of Y is not read."

**Tried on the real arrays and not shipped.** Reading X against only the autosomes the card
leaves unchanged repaired a built cell with 12 losses and broke a real one: a public cell with 13
losses went from XX to "47,XXX", because in a chaotic cell the unchanged set includes chromosomes
with almost no signal. Withdrawn. A change to how a cell's level is set (changed chromosomes set
aside, and the two-copy group named by its alleles) found four built losses that are missed with
no parent, and more built gains (46 to 48, and 94 to 102 held out, every named one right). On the
real arrays it moved the counted calls of 33 of 853 records, 27 of them lab cells read with no
parent, in both directions: whole losses gone on about twelve, new ones on about eight. It is not
released until each of those is scored against the answer key.

**Still open, stated as it is.** The X level is not centred on the array's own two-X level (two X
read +0.29 on the public arrays, one X about -0.3), which is why one X prints "not read" and not
45,X. Cells in which most chromosomes are changed: untouched chromosomes can read as lost or
gained, and the untouched X as a third X. A present mother said to be absent under drop-in above
5% or in a mixed sample: two measures were tried on real pairs and neither separates a true
parent of a cell with heavy drop-out from an unrelated adult. A sibling's cell accepted as the
father. A damaged parent file blamed on the sample. With a parent loaded no gain is counted in
the headline, and with none a gain is counted on its intensity alone; the public cells hold too
few gains to say which is right.

**What was run.** The 853 real arrays: no call, count, segment, origin, sex or stage moves. 377
sex lines gain the sentence about Y, and one XY line now gives its heterozygous calls as the
reason where it gave the level. The 4,332 built events and the 30 suite files are identical. On
the attacker's own built arrays, 48 cases in four setups each: the four sex-chromosome faults
print as above, and the 148 control records keep their call, word, badge and X level.

## 6.34.0 "Nonpaternity"

**A run that withholds every parent names none anywhere.** With the two parents' files swapped the
card said "No parent is named", and then the whole-chromosome rows, the figure, the report table
and the command line each named one. The step that withholds a parent was skipped for
whole-chromosome rows. Where the card withholds parents, nothing names one now.

**A file that reads as one genome is refused as a parent.** A pronucleus loaded as the father was
accepted and used to name parents. A file the stage reads as haploid is now refused as a parent,
and as a candidate father, with the cause. A parent rebuilt from pronuclei is the stated
exception, and it is known by the banner its file carries. A parent rebuilt by a build older
than the banner reads as haploid and is refused in the same words: rebuild it, and its file says
what it is and records its sex.

**A rebuilt parent carries its sex.** A mother rebuilt from her own cells and loaded as the father
was used as labelled. A rebuilt parent now records the sex its products read and is held to the
slot rule a measured parent is held to. One built before this, with no recorded sex, says so.

**Twenty sentences that contradicted another sentence.** No call, count, segment, origin or
number moved; each sentence is corrected where it is made, so two surfaces read from one place,
and each has a check. Among them: a figure said "a copy gone" where the change list said the
parents were unbalanced, and "both copies gone" where copy number was withheld; a limit said no
window could clear the calling threshold beside scores over it; "No parent is named on any
interval of this array" stood beside named parents (it is the dosage channel's statement and now
says so); "the un-genotyped parent" was printed on runs with both parents genotyped; the methods
text gave one rule for every printed segment where two scans with two rules made them; a note
said a chromosome "is reported as gained" after its whole call had been withdrawn; and a
haploid-staged card said "one genome" beside "with a second parent's copy".

**Still open, stated as it is.** A sibling's cell, or another cell of the same embryo, loaded as
the father is accepted and used to name parents. The stage reading cannot tell it from a parent:
two true mothers in the test lists do not read as bulk DNA, and the sibling's cell does, so a rule
to refuse every parent file that is not bulk was checked on the real parents first and dropped.
Open from the same pass: the sex chromosome count with a parent loaded (a cell with one X and no
Y reads XX, XYY reads XY, a gain of part of X reads as a whole X); cells in which most
chromosomes are changed, where untouched chromosomes can read as lost or gained; the parent
check above 5% drop-in and in mixed samples, where a present mother is said to be absent; and a
damaged parent file blamed on the sample. A rule reading a long run with no heterozygous calls
as a loss by its level was built, changed 0 of 49 built cases, and was dropped.

**What was run.** The 853 real arrays: no call, count, segment or origin moves. On 835 only
printed words and the new record of a parent's sex move. The other 18 are cells run against a
father rebuilt in October by a build that wrote no banner; the new rule refused that file as
haploid, as it must refuse a file that does not say what it is. The banner was added to that file
with its calls unchanged, and the 18 rows, run again, match the released build in every call. The
4,332 built events and the 30 suite files are identical. These faults were found by three
attackers with the code open: 55 cases of wrong relatives, 97 built arrays read four ways, and
about 1,650 printed numbers recomputed from the raw files of 20 public samples (all matched). Of
the 40 faults they found this release closes 23, and one was not a fault.

## 6.33.0 "Nonsense Mutation"

**A file cut short says so.** A sample file that stopped at chromosome 11 got a card reading "No
gain or loss found on chromosomes 1 to 22" and "present on every chromosome", and a half line
was counted as a marker. A line that stops before a required column is now not a marker; it is
counted and reported. A chromosome on which the file holds no markers, or fewer than half of
those the chip carries there, is not in the file, and no sentence, count or figure speaks of it.
The card, the download and the report say the file is incomplete and name what is missing. The
same holds for a parent's file: on the chromosomes it does not hold, the cell is read as with no
parent loaded, where before the card said both copies were present on every chromosome. On a
chip whose per-chromosome counts the tool does not carry, a file says completeness is not checked.

**One file loaded twice is one array.** A second copy was dropped without a word, a renamed copy
got a second card, and a file given as the parent of itself ran as if no parent were labelled.
Files are now compared by their genotype calls. A copy is named as a copy and scored once, and a
file given as its own parent is refused in that role with the cause.

**An assembly that cannot be determined is said on the card.** It was said only in a closed
section.

**The one-array reading of the missing parent counted the parent's no-calls.** With one parent
loaded, every marker that parent's array did not call was tallied as homozygous, so each scored
as an opposite homozygote: 4.7 to 6.4% from that alone, against 0.3 to 0.6% at the markers the
parent did call. Only called markers are now counted. On the 36 chromosome rows where this
reading disagreed with the copy-state reading, it named the father's copy on all 36; it now
names the mother's on 34, which the published table has on 33, and the father's on 2 rows of
chromosome 6 that the table gives as "paternal 6p only". The 130 rows where the two readings
agreed are unchanged. The card followed the copy-state reading before and after, so no printed
call moves; the sentence that the two readings disagree is now on 2 rows, from 36.

**Measured, and stated as it is: whole losses with no parent loaded.** The scorecard has no arm
with no parent, so this had not been measured. On the 93 published cells with stated answers,
read with no parent: of 200 stated whole-chromosome losses 23 are counted and 1 is printed as a
finding, 43 sit on samples the tool does not report, and 133 are printed as nothing. 10 whole
losses are counted on chromosomes stated normal, all on 4 cells of one series; 0 of 1,168 on the
other. With parents the same cells' losses are found. A rule reading a lost chromosome from its
heterozygosity was run once and dropped: it found 55 of 127 and flagged 94 of 1,149 normal
chromosomes. Nothing in the tool changes for this in 6.33.0.

**What was run.** The 853 real arrays: the repaired reading moves on 9 records and the version in
the methods text on all; no other field moves. The 4,332 built events and the 30 suite files are
identical. In the browser, with public arrays: two cut sample files, a cut parent file, one file
twice under one name and under two, a file as its own parent, a table on another build, and two
clean controls whose cards are unchanged. These faults were found by twelve hostile inputs, an
independent reader of all 853 arrays, and a check of the answer key.

`scripts/release-check.sh` fails where a commit carries an author, committer or co-author that
is not the owner or a GitHub bot.

---

## 6.32.0 "Annotation"

**The documentation says what the tool does, claim by claim.** Every testable sentence of the
embryo documentation page, the README, the scorecard guide, the batch guide and the documentation
home was traced to the code, a check or a committed results file. 908 match. 215 were wrong, stale
or could not be traced, and were corrected or removed. In the panel and germline pages every
number was traced, and every sentence about something changed since 6.19; their other sentences
were not gone through one by one. The two validation write-ups are records of versions 5.37.1 and
2.0.0: each now says so at its head and names the scorecard as the measure of the current version.

**What the documentation gained.** A section on the change list and what each row says: a change
against a finding, a sample not reported, the sex chromosome rows and how chrY is read, an edge
that was not placed and the `edges_placed` column, fragile sites and the `fragile_site` column,
`when_it_arose`, the overview table, and the wording with no parent loaded. The rule that a whole
chromosome call stands only where each arm carries it. One profile per chip, and the second chip.
The stage note's count of cells sharing its doubt. The report's withheld list, methods paragraph
and vector figures. The panel's 4, 6 and 12 markers on each side for bulk DNA, a biopsy and a
single cell. The batch guide was made again from a 6.31.0 run over the three public series and
states the origin rule the tool applies now.

**A documented number that drifts fails a check.** The documentation pages render the code's
constants instead of repeating them. The checks fail where a page types a number of its own, where
a quoted string or a download column is no longer in the code, where a figure quoted from this
changelog differs on either side, where the scorecard guide differs from its data files or the
current scorecard, where a table of the batch guide differs from the committed run, and where a
validation record loses its version line.

**A handover page.** `docs/handover.md`: what each part of the repository is, how to run the site,
the command line and the checks, how a release is made, how the scorecard is reproduced, what a
scoring gate is, the answer keys and the sealed arrays, how a chip profile is added, and the open
points this changelog states.

**Four printed faults found while tracing.** The sentence on the chrX heterozygosity ratio named
bands the call does not use (near 0.02 and 0.7 to 0.8); it now prints the two values the call
compares with, read from the chip profile. The report cited "9 of 9 correct" from an old version
as its accuracy; it now points to the scorecard published with the version. Two constants the
scoring does not read, `MAX_HET_BAF_SD` and `REFINE_CALL_FLOOR`, are no longer listed among the
bars a report applies. `om constants` and its help say what the command lists: the named constants
with their values, and the seven a flag can set.

**Stated as it is, not changed.** With one parent the tool prints "this parent, other homologue
(meiotic)" from heterozygosity alone. The Python command line withholds zygosity under a 60% call
rate, where the page reads it from the alleles. The documentation says both.

**What was run.** The 853 real arrays, the 4,332 built events and the 30 suite files: no call,
count, segment, origin or number moves against 6.31.0. Three printed fields move on every record:
the version in the methods text, and the two lists of bars a report applies. In the browser, the
four documentation pages and two samples with real arrays; the chrX sentence is held by its check,
since neither sample prints it.

---

## 6.31.0 "Hybridization"

**Every number that belongs to a chip lives in one profile.** The scoring modules held the Axiom
chip's numbers as their own constants. Each is now a reference into one profile, and a run takes
the profile of the chip its arrays are recognised as. One reader takes an Axiom export, an
Illumina Final Report, a table of genotype, B allele fraction and log R ratio, and a VCF that
carries the three. A file with more than one sample is refused with the count, a file with no
position on GRCh37 drops its rows under that named cause unless a marker map is given, and a run
that mixes two chips is refused with the cause. The five lengths written as a count of markers
stay profile fields: measured as a length times a file's own marker density they do not give the
shipped count on every array, and no rounding was added to make them. On the 853 real arrays, the
4,332 built events and the 30 suite files nothing moves.

**A second chip: Illumina HumanCytoSNP-12 v2.1, measured on public cells.** Its profile is
measured on 8 parents and 21 day-4 cells of GSE60909, each number with its source arrays. The
marker map places 298,458 of 298,563 markers on GRCh37 by lifting the files' own NCBI36 positions
through the UCSC chain; 105 do not lift. Bulk heterozygosity 0.310. The stage rungs are measured
on the statistic the stage reads: bulk 0.2892, single cell 0.0844, the lowest diploid cell 0.0339.
All 8 parents stage bulk and all 21 cells stage as diploid single cells in each of four setups.
Drop-out is heavy on this material: at markers where a cell must be heterozygous, 67% are not
called and 71% of those called read homozygous. A haploid reading has no material on this chip, so
it is marked not validated, as is every field that was not measured there, and each surface that
would use one prints "not validated on this chip". Nothing from the chip maker's manifest ships,
and the marker map and the map to the panel's ids are inputs, not bundled.

**Scored once, blind.** 68 further cells of the same series were set aside before the profile was
measured and read once, in four setups. The answer key was built from the paper's supplement
(Zamani Esteki et al. 2015, Tables S7 to S10 and Figure S14) by a scorer who had not seen the code,
and frozen before the output was opened. With both parents: 48 cells reported, 16 of 39 stated
changes found, none of the wrong kind, the parent named right on 2 and wrong on none, and no
change printed on the 4 chromosomes the paper states normal. With the father alone the same. With
the mother alone 16 of 39, the parent right on 1 and wrong on 1. With no parent 19 of 44. The two
bars written beforehand are met (parent 2 of 3 against 5 in 8; invented 0 of 4 against 0.0943),
on 3 events and 4 chromosomes, which is little to rest on. Most of the key is read from a figure
with no coordinates, and the paper states almost nothing normal. Nothing was changed after the
score.

**Markers of one population do not drive a call there.** On the open cells, with the panel markers
whose frequency differs most between the founders' groups left out, none of the calls the panel
enters changes. The panel enters 30 readings on this chip, so the test is narrow.

**A stage note says how many cells of the embryo share its doubt.** Where a stage word may not
name how many genomes a cell carries, and the run holds three or more cells of the same embryo,
the note adds how many of them carry the same doubt. It is a count, with no cut in it. A rule to
stage one genome from one array was tried first on arrays with a stated count: 17 of 23 stated one
genome and 47 of 57 stated two read right, against a bar of 90% each, so no stage word was built
on it.

**What was run.** The 853 real arrays, the 4,332 built events and the 30 suite files: identical to
6.30.0 but for the version named in the methods text. The count line is in no record of those
lists, which hold no run of three cells of one embryo with a doubted cell; it was read on the page
with real arrays, three cells in both loading orders and two cells.

---

## 6.30.0 "Allelic Dropout"

**A sample under the 70% call rate is read.** No sample is refused whole for its call rate.
Whole chromosomes and loss pieces are read at any call rate. A gain of part of a chromosome is
not read where the call rate on chromosomes 1 to 22 is under 70%, and the sample says so,
reportable or not: those gains are checked against known answers only at 70% and over, and on the
one answered array under it (S2 row 110) the tool would print two gains the answer does not have.
A line on call rate moves with the gain itself (a gain built into an array at 70.3% takes it to
69.9%), and a line on alleles fails on 18 of 19 true part gains of the papers, so neither is
used. Today this withholds 15 segments on 7 records of 5 open arrays. On 1,428 known answers
built under 70%: 0 false calls on 147 control chromosomes, and false gains rise on no set. On the
real rows 82 changes are newly printed, on 22 records, all under 70%. One built event moves: a
whole chr7 gain on an array that calls 69.9% with it in, which 6.29.0 read as not reportable; it
is now reported, and its two gain pieces withheld with the reason.

**A chromosome with no DNA signal says so.** Where its intensity reads lost and its own calls are
noise (a heterozygous share of 0.5 or more), every surface prints "no DNA signal from this
chromosome: consistent with the chromosome gone from the cell; a chromosome that did not amplify
cannot be told from it on one array". It is still counted as a loss, and the counts say how many
of a run's losses are such chromosomes. It falls on 41 chromosomes the answer calls lost and none
it calls normal (23 doubtful labels set aside). At 70% and over only the words move, on 106
chromosome entries of 50 records. A loss piece on it names no parent.

**An edge the tool did not place says so.** Such a piece printed its scan window as its edges,
and the window does not hold the true edge: on built events the edge lies inside it on 1 of 28
loss pieces and 66 of 97 gain pieces. It now prints "not placed: the scan window that found the
change; each true edge may lie inside or outside it", its coordinates and length carry "edges
not placed", and the download has an `edges_placed` column. On the 853 rows: 48 no-parent, 33
with-parent and 73 lab copy pieces. A fifth rule to place them was run once and dropped: it put
the six guide pieces within 0.4 Mb (13 to 14 Mb off today), but placed 105 of 170 built gain
edges within 1 Mb (0.618) against its bar of 0.628, and on 36 edges it cut a piece short of
signal still at its level, 25 by more than 5 Mb.

**An unplaced edge is not a break, and the fragile-site test of 6.29.0 is corrected.** Run again
with the same seed and rules: as shipped, 260 breaks, 6 in a site against 13.26 expected
(one-sided share 0.997), 7.52 by length, HumCFS 88 against 83.28. With unplaced edges left out,
178 breaks: 5 against 10.24 (0.984), 5.70 by length, HumCFS 52 against 57.12 (0.84). So 82 of
the 260 were edges the tool had not placed. No more than chance either way. Five fragile-site
lines leave the cards, all on window edges. `audit/truth/fragile-sites-2026-11-25.txt` holds
both runs.

**The sister-gain reading reads a sister's lost piece.** It took a piece's ends from fields the
live result does not carry, so only a whole lost chromosome was mirrored. A new check fails on
6.29.0 and passes now. No record moves: 7 open lab embryos hold a same-genome pair where one
cell prints a lost piece, and in none does the sister read raised over it.

**Two rules measured and dropped.** The father's-copy scan reading heterozygous calls as the
mother's does: with a measured father, found at 3 Mb 39 to 46 of 69 against a bar of 47; with a
rebuilt father no size moved. Its built test was repaired first (one loss donor read with 27%
drop-in; a donor must now read as two genomes with no drop-in). The step across a break, where
the scan proposes a piece and rejects it: 2 of the lab's 12 stated gain pieces found, but gains
on 8 of 72 quiet arrays (seven on chr19, one in the HLA region). A gain on a segment with one
parent was measured and nothing built: on 14 published cells a 5 to 40 Mb piece is found 8 of
168 times with one parent and with two; a whole or arm gain 10 of 84 with one against 13 with two.

**The scorecard is made by one command from public data.** `scripts/scorecard.sh` fetches the 136
files of GSE148488 (2.6 GB, each by checksum), rebuilds the father from his 8 pronuclei, runs the
30 suite jobs and writes the 87 lines as JSON and a table. Two runs from fresh checkouts are byte
for byte equal. About 1 h 40 min and 8 GB at two jobs at once (`docs/scorecard.md`).

**With no parent loaded nothing names a parent.** The whole-cell figure's title, the report's
footer, the run log and the chromosome tables say what was read, and the table that needs a
parent's genotypes is replaced by one sentence saying that reading was not made. A stretch with
no heterozygous calls is named as that: parents who share the stretch by descent give the same
reading as both copies coming from one parent, and only a parent's array tells the two apart. A
one-array origin line that disagrees with the copy-state reading names no parent; the two
disagree on 36 chromosome rows of 8 with-parent records, and which is right is not scored.

**Wording and the download.** A stage word that may not name the sample says so, however the
sample was staged. A sentence about copies holds for a cell of one genome or two. A table prints
a change at its final coordinates, and a row with one copy lost is not called absent DNA. A
detail line says which reading named the parent and which reached no verdict. In the download a
whole chromosome carries its length, a row its own marker count, a maternal origin read from the
father's absence says so, and a failed sample has a row that says it failed. The integrity
headline says it counts readings, and the overview's "limited" counts only samples whose copy
number is not read. No code word is printed in a sentence.

**What was run.** The 853 real arrays: against 6.29.0, at 70% and over no call or number moves;
under 70% the 82 changes above are new. The 4,332 built events: 4,331 identical and the one
above. The scorecard differs from 6.29.0's on 0 of 87 lines. Over the wording changes no call,
count, segment, origin or number moved on any row, and the built events and the 30 suite files
are identical. In the browser, 18 cases with real arrays on the final build, read by a checker
that did not write the changes; each fault it listed was then searched for on a rerun.

`audit/gate/pool.check.sh` pins the load the pool reads, so the check runs on a busy host.

---

## 6.29.0 "Fragile Site"

**A cell reads the same whatever order its run was loaded in.** The page scored each cell against
the arrays loaded before it, so the first cell of a run was read without the others. Scored that
way, 56 of 91 cells in 19 runs changed with the order of loading: the calls taken from sister
cells on 40, the mother read from the run on 29. The page now reads every array's genotype calls
first and scores each cell against all the others, and 0 of 91 change in any order. The audit
runner already scored this way, so no record moves. The sentences on why a run's other arrays
were not used each name their own test, and with no parent loaded they name no parent.

**The note on a whole sample names the cause the array measured.** The record of a whole-sample
call carried a stand-in cause on every branch. It now carries what was measured: most of the
genotype calls are random, where the stage failed on that; no normal level is left to read
intensity against, where 30% or more of the autosomes are changed or fewer than 80% share one
copy state; and no cause where the label withholds nothing. On the 148 open lab arrays and the
124 records of the 31 published cells the stand-ins fall from 84 and 107 to 12 and 7. No call and
no number moves on any of the 853 rows.

**A sample under the 70% call rate keeps its stand-in, and says only what was measured.** Those
12 and 7 are one branch. On 49 of the 64 open arrays under that line the markers with no call
still carry intensity (their median is not below the tenth percentile of the called markers'),
so the tool does not say the DNA is missing there. The line is one the tool draws, and reading
those samples is its own piece of work.

**Wording on damaged samples.** Each printed call rate names the markers it was counted over:
the stage's rate is over all markers, the whole-sample rate over chromosomes 1 to 22, and the
two were printed under one label. A value that was not measured is not listed. The 70.0% bar is
printed one way. A row about a parent is not printed with no parent loaded. The amplification
word states the 0.11 bar it was read against. A count of changed autosomes says what it counts.
No path into the repository is printed on a card, and a check fails on one.

**A break in a fragile site says so.** The edge of a counted gain or loss of part of a chromosome
that falls in one of the 26 fragile sites mapped to the base (Georgakilas et al. 2014, Table 3)
is marked: one line per break under the card's change list and in the report, and a
`fragile_site` column in the download. Nothing is marked on a row seen once, on a finding or on
a sample not reported.

**Breaks fall in fragile sites no more often than chance.** The test was written before it ran:
each break redrawn 10,000 times on its own chromosome among stretches of the same marker count;
breaks within 1 Mb of a guide site left out (20); the cells of one embryo counted once. Of 260
breaks, 6 fall in a site against 13.3 expected (one-sided share 0.997). On the second list, the
124 band-sized sites of HumCFS (Kumar et al. 2019), 88 against 83.3 (0.27). The first expectation
is tilted by one site: the chip carries FRA6H, the HLA region, at about 4.6 times the marker
density of the rest of chromosome 6, and 6.9 of the 13.3 fall there. Redrawn by length, which is
not the test's rule and is given for comparison, the expectation is 7.5. Five embryos carry 80
of the 260 breaks, so a share from this test is less certain than it looks. A second count with
separate code gives the same numbers (`audit/truth/fragile-sites-2026-11-25.txt`).

**What was run.** The 853 real arrays: against 6.27.1 no call, count, segment, origin or number
moves; the fields that move are the whole-sample cause (418 records), the withheld and
not-reported texts, the 70.0% strings (19), the page count of 15 reports, and the new fragile
field. The 4,332 built events are identical. Of the 30 suite files 24 are identical; the six
invariance files differ on 116 lines, each only in the whole-sample cause. In the browser, the
merged build on eight samples with real arrays, alone and with a parent.

Browser checks put array files under `web/public/_check/`; that folder is now ignored by git.

---

## 6.28.1 "Linkage Map"

**A panel build no longer needs Ensembl to tell which markers the chip carries.** 6.28.0 asked
Ensembl's assembly map, once for each new window, where the chip's GRCh37 positions fall in
GRCh38. With that service out of reach a build stopped at the chip filter with the reason and
gave no panel, which happened on the day 6.28.0 went live. The probe list now ships each probe's
GRCh38 position beside its GRCh37 one, taken once from Ensembl's assembly map (release 116), and
the filter reads it: no call is made between the gnomAD fetch and the shortlist, and the code
that made one is gone.

Of the chip's 825,656 probes, 824,084 have one GRCh38 position. The other 1,572 have none in
the map and are never offered (`audit/truth/chip-grch38-2026-11-25.txt`). The markers offered are
the same as before: probe for probe on the test window in ABCC8 (95), and on six windows on
other chromosomes read both ways (F5, CFTR, BRCA1, GJB2, MECP2, LDLR). The test panel builds with
every network call made to fail. The file is 9.6 MB.

---

## 6.28.0 "Flanking Marker"

**The marker panel asks for as many markers as the material needs, and offers only markers the
lab's chip carries.** The builder asked for three markers on each side of a variant whatever the
DNA, and offered every common SNP in the window: 1,202 around the test variant in ABCC8, of which
the lab's chip (UK Biobank Axiom) carries 95.

**How many on each side.** Three is ESHRE's number of markers that must read on each side
(Carvalho 2020). A marker does not always read: it can get no call, or read as one allele. The
panel now asks for the fewest markers that leave at least three readable with a 95% chance, from
how often a marker reads in the material tested. The query names the material; a query that names
none is built for a single cell, so it never asks for too few.

| Material | Arrays | Read as two alleles | No call | One allele | Asked on each side |
|---|---|---|---|---|---|
| Bulk DNA | 16 | 91.9% | 3.4% | 4.8% | 4 |
| Trophectoderm biopsy | 8 | 80.7% | 12.0% | 7.2% | 6 |
| Single cell | 14 | 45.6% | 31.7% | 22.7% | 12 |

The rates are counted on the lab chip's public series GSE148488. Where the two parents' arrays
are opposite homozygotes the child must show both alleles, and the share of those sites that did
is the rate, on arrays that carry both parents and on their unchanged chromosomes
(`audit/truth/panel-reads-2026-11-25.txt`). They rest on few families: the single cells come
from one couple, the biopsies from two and the bulk lines from one. A second count with separate
code gives the same nine shares and the same three counts. The share counts a wrong call in a parent's own array
as a failure, because a panel's markers are picked from parents' arrays in the same way. That is
what the one-allele share of bulk DNA is: across 16 bulk lines of one couple, a site that reads as
one allele in one line does so in a sibling line 74% of the time, against 2.8% if the lines failed
apart (`audit/truth/panel-recur-2026-11-25.txt`). Less the bulk share, the one-allele share is
0.29 in a single cell and 0.03 in a biopsy; published figures are 25% (van Uum 2012) and 2.98%
(Volozonoka 2018). The coverage card, every export and the docs state the count, the rates and
where they were measured; the JSON export gives the chance aimed for and the chance reached.

**Only markers the chip carries.** A marker is offered only where a probe of the chip sits at its
position, and each row of the table shows the probe. The probe list (825,656 probes, their ids and
GRCh37 positions, from the public series' own files) ships as `data/chip/axiom-ukb-probes.tsv.gz`.

**The form and the build say the same thing.** A Build pressed straight after typing a value used
the value from before, and a number still being typed was replaced by the default. Build and
Resolve now use what the fields show at the click. A value out of range is refused with its range,
by the page and by the API on its own. A panel on screen says what it was built for (material,
window, lowest frequency, ancestry) and says so when the form no longer matches it. A search in
words shows what was read from the words. The form's fields carry plain labels, and a refused
build leaves the last panel and the typed values in place.

**A reference record is not a variant.** ClinVar keeps, under some rsIDs, a record of the
unchanged base (its HGVS ends in "="). The resolver could take it for the variant: rs6025 resolved
as C>C with no frequency. Such records are skipped, and rs6025 resolves as C>T.

Array scoring is not touched: no file the scoring reaches changed.

---

## 6.27.1 "Processivity"

**Nothing the tool reads or reports changes. Reading an array takes less time.** For every marker
the scoring looked the probe's name up in several tables: the reference panel and its frequencies,
each parent's genotypes, and the sample's own call, allele fraction and position. Most of the time
of the per-marker tally went to those lookups. Each probe name now gets a number the first time it
is seen (`web/src/probeIndex.ts`), and the tables are read and written by that number. The number
is never written into a result. Measured on one machine at the same load, a batch of built
known-answer events takes 26% less time, arrays read with no parent 15% less, and arrays read with
a parent 32% less.

**Nothing changed in any record.** The 853 real arrays, the 4,332 built events and the 18 suite
files were scored again with this build: every record is identical to 6.27.0's in every field.
In the browser, the three built-in examples (both parents, one parent, no parent) and a full-size
trio with a second embryo added printed the same page text, the same figures, the same table and
the same run log on 6.27.0 and on this build.

**The gate's job pool** (`audit/gate/pool.sh`). A lane the pool sees for the first time starts
level with the busiest lane and no longer goes ahead of work already queued, and
`pool.sh first <lane>` puts one lane before the rest.

---

## 6.27.0 "Metaphase Spread"

**The report says what decided each sample and what it held back.** It listed fifteen constants
typed out by hand, the same for every run, and no refusal at all. It now lists every bar the
scoring compared a measurement against in this run, each read from the constant itself with a
one-line description, from one registry (`web/src/bars.ts`): with no parent loaded no parental bar
is listed, and the bars of the run's other arrays only where there were any. A check fails when a
named constant of the scoring code is neither a bar nor listed as one with its reason; 220 are
placed today, 178 bars and 42 not. Under each sample the report prints "Withheld, and why: N":
every refusal with its cause, the gate that fired and the numbers it fired on, and every row not
reported; the page lists the same, closed by default. On the 15 named records the 81 withheld
items equal the records' own counts. Every page names the version, or says it was not reported,
and reads "page N of M".

**What is withheld is said in plain words, and only what counts against a sample is listed.** Each
number in a cause carries its name and its unit, a rate as a percent; a measured value with no
plain name fails a check. A call rate inside a cause says it is over chromosomes 1 to 22, since
the quality table beside it prints the rate over all markers and the two differ in the last
digit. A whole-sample call is listed only where it counts against the sample (nothing reported,
or copy number not read), in one sentence on what was found; a sample whose changes were measured
against an undisturbed rest of the genome has no such entry. Of the 853 records, 291 lose an
entry that withheld nothing and 209 keep theirs. A cause states no count of changes, so it cannot
differ from the card's.

**A methods paragraph for the run loaded.** Written in the past tense from the run itself: the chip,
the genome build, which parent was loaded, the version, how copy number, parent of origin, the sex
chromosomes and origin across cells were read, and the bars applied, every number read from the
registry. A sentence appears only for a step the run took: no parental sentence with no parent,
no origin sentence for a single cell, a sentence on sex-chromosome rows only where a sample has
one. Two citations, both from the checked literature list, each only where the code reads the
measurement that paper made: Peiffer 2006 on every run, Verdyck 2022 with both parents. The page
offers it with a copy button; the report prints it first under Methods. It states the markers in
each file and how many of them were called on chromosomes 1 to 22.

**Every figure saves as a vector PDF.** Beside each "Save SVG", a "Save PDF": lines and fills as
paths, text as selectable text, no image, titled as the page titles the figure, with the version in
a footer; the cell figure also saves one file of the cell and every zoom. A sex-chromosome row has
no figure (the figures draw chromosomes 1 to 22) and the cell figure's note says so. On the 15 named
records all 85 figure files parse, hold no image and carry the page's title.

**One name and one definition for each bar.** Two pairs of bars shared a name and bound different
things; they are now the ploidy and trisomy band half-widths and the one-parent and sister region
marker floors. Drop-in and bulk heterozygosity, each defined twice with one value, are defined once.
The sister reading's error rate and call posterior are named apart from the genotype channel's,
which they only equal today. The per-chromosome marker floor, the heterozygous allele-fraction
band and the quality gates' call rates were bare numbers and are named bars. No value changed: the
853 records (330 published cells with no parent, 252 with a parent, 271 lab rows) are identical
outside the report's own text, and the suite and the 4,382 built events did not move.

**No name from the code in a printed sentence.** The stage explanation named a function, one
sentence named a source file, and the withheld causes printed field names. A check
(`web/src/prose.check.ts`) now reads every sentence the page and its report are built from and
fails on a code identifier or a source file name. The report's table of bars keeps each bar's
constant name in its own column, as the key to the public source.

**Three faults of 6.26.0 corrected before it went live.** The sentence on the undrawn
sex-chromosome row was printed twice in a figure's caption, in the title and in the note; it is
in the note only (54 records). A sample not reportable printed a timing row for each reading
that is neither a gain nor a loss; it prints one line, that no timing is read on such a sample.
The run log's range of chromosomes ran from the first seen to the last seen ("chr3 to chr2"); it
runs in chromosome order, as does a list of them (44 log lines on the 853 records).

---

## 6.26.0 "Gonosome"

Went live together with 6.27.0.

**The sex chromosomes are in the change list.** The list held chromosomes 1 to 22, so a cell with
no X left printed no loss, and "47,XXY or a mix of cells" was counted nowhere. The sex reading the
tool already makes now gives a row, with no new measurement: a constitution with a sex chromosome
missing or extra (45,X, 47,XXX, 47,XXY) is a loss or a gain and counts as a change; a reading that
names two possibilities is a finding; a normal complement, or no reading, gives no row. Where chrX
calls under 60% of the genome's rate, so no X template is left, the ploidy decides: no X and no Y
is a loss in one genome or two, no X is a loss in a cell shown to hold two genomes, nothing in a
haploid cell with a Y, and a finding where the file does not show which. The row goes to every
surface the card feeds (overview, download, report, origin by stretch, not reported on a sample
not reportable). The figure draws chromosomes 1 to 22 only and says the sex row is not drawn.
Where the sex chromosomes were read, the count sentence drops "on chromosomes 1 to 22".

On the 853 records (330 published cells with no parent, 252 with a parent, 271 lab rows): 49
findings, 36 of them "47,XXY or a mix of cells", and 11 losses, no gains; 6 of them on samples not
reportable, listed as not reported. Of the 9 cells the lab's revised tables list as "chrX loss (no
copy)", 4 print an X loss counted as a change and 1 a loss listed as not reported (its sample is
not reportable). **The other 4 print a finding, not a loss:** they carry a Y, and the file does not
show whether the cell holds one genome or two, so one genome with a Y is not ruled out. No cell
stated normal XX or XY (141 cells) prints a sex change. The card and the overview agree on all 853;
nothing moved outside the sex rows. Two X losses gain an origin word, "consistent with the gamete
(two cells read)", on one pair of lab cells.

**One statement of the sex chromosomes.** The sex line, the sex word, the badge and the new row now
come from one reading, so they cannot disagree. A cell with no X and no Y left reads "No X and no Y
found" on its line and "no sex named: no sex chromosome was found" as its word, where the line said
"Not read" and the word named the stage. An XY the reading prints is "male", and a badge names only
what the word names: "one X" and "XX or one X" badges go, and a sample not reportable shows none.
The report prints its timing table whenever a gain or a loss of a grouped cell is timed; it sat
under the extra-copy table, so a cell with no gain lost it (26 of 33 grouped cells with an origin
word, the X-loss pair among them). The figure counts what it draws and says the sex-chromosome row
is counted on the card and not drawn.

---

## 6.25.2 "Breakpoint"

**Nothing the tool reads or reports changes.** The audit gate is faster: scored results are kept
and reused where no scoring code changed, a planner says which stages a change needs, one job pool
serves every lane on the scoring machine, and numeric sorts and medians are faster with the same
result.

Scored results are kept in a store keyed by a hash of the scoring code and of the input files'
bytes (`audit/gate/store.ts`; `audit/truth/score-array.ts` is the scoring half of the audit runner,
moved unchanged). The hash is over the top-level statements the scoring can reach
(`audit/gate/closure.ts`), not over whole files, because `scoreSample.ts` imports `pageSays.ts`,
where the wording lives. A change that moves only wording rebuilds every record from the store. The
store reads an array only where the open list (`audit/gate/seal.py`, from the split file) names it;
a sealed or exposed array is refused before a byte of it is read. The planner
(`audit/gate/plan.ts <base> <head>`) prints, per stage, score, surfaces, run or nothing. The pool
(`audit/gate/pool.sh`) starts up to the cores less one, admits a job by the measured memory of its
kind, and never starts a job twice.

`web/src/sortNumbers.ts` sorts numbers through a Float64Array, and takes a median or quantile that
reads one sorted position by selection; where an array holds NaN, -0 or a non-number it falls back
to the comparator, so every value is the one the comparator sort gave. It is used at the window,
chromosome and genome medians, the gain-nomination quantile and the copy scans' window medians.
`isAutosome` is a lookup over the names its pattern matches.

On the 330 no-parent rows, the 252 rows with a parent and the 271 lab rows, the 4,332 records of the
built events and the 18 suite files, every record and file is identical to 6.25.1. Measured: a
wording-only gate about 15 minutes; a gate after a scoring change 12.1 job-hours against about 22
(1 h 45 min on the pool with another lane on it).

How a lane runs its gate: `plan.ts <base> <head>`; `audit/gate/ship.sh <head> <dir on tesla>`;
`pool.sh submit <lane> <queue>`; `pool.sh wait <lane>`.

---

## 6.25.1 "Breakpoint"

**Nothing the tool reads or reports changes.** The audit runner is faster, and the known-answer
harness is now in the repository.

The audit runner (`audit/truth/run.ts`) now writes the page's sister reading over each row's run,
with the result's `copyReference`, and scores each array of a run once: an array that has its own
row later in the shard is scored as that row and its record kept, and a row reads only the pairs
that include it (`sisterGainsFor` in `web/src/sisterGain.ts`, the same loop the page's
`sisterGains` now runs for each cell, with identical output). On two lab experiments read with their
runs, 27 arrays took 56:40 before and 13:24 after, and 21 arrays 30:29 and 9:24, with every record
identical. On the 330 no-parent rows, the 252 rows with a parent and the 271 lab rows, every field
the runner wrote before is identical to the unchanged runner on 6.25.0.

The known-answer harness (`audit/validate/known-answer.ts` and `known-answer-run.ts`), which builds
gains and losses at known places and amounts into real cells and scores them with the shipped
`scoreSample`, was run from copies outside the repository; it is now tracked.

---

## 6.25.0 "Breakpoint"

**An origin word belongs to a stretch of DNA, not to the shape of a call.** When a change came
from the gamete or arose after fertilisation was read once per call, so two cells of one embryo
could print two words for one stretch: one cell printed chromosome 17 as one whole loss, "after
fertilisation", while its sister printed a loss over the first 52.6 Mb, "consistent with the
gamete (two cells read)", and a gain over the rest. Origin is now read on the stretches cut by the
breakpoints of all the cells of the embryo, edges under 1 Mb apart taken as one breakpoint, so
one stretch prints one word in every cell. A call over stretches that read differently gives each
stretch its own line in the opened row, the report's timing table and the changes download (new
column `when_it_arose`), named as part of the call ("chr17 0.0 to 52.6 Mb, part of the
whole-chromosome loss"); its figure heading says the origin is read by stretch, and the overview
counts it as read differently. On the lab cohort and the 31 published cells, stretches printing two
words in two cells of one embryo went from 2 to 0; the calls that moved were the 7 named before
the run, and none reads opposite to the papers.

**Origin is read among reportable cells only.** A sample not reportable prints no origin word on
any row, and is not counted as a cell that carries or lacks a change when its sisters are read: a
cell whose normal level cannot be told cannot show that it shares a loss. 23 calls lose their
word, all named before the run: Table S2 rows 96 and 97 (row 96 not reportable, row 97 left as one
reportable cell) and one pair of published cells. Calls reading "consistent with the gamete"
went from 180 to 158, "after fertilisation" from 10 to 8, "from the gamete" stayed at 3.

**The sister test never pairs a haploid cell with a diploid one.** It admitted three pairs of a
cell staged haploid with diploid cells of the published series, and four such pairs on the lab
cohort. It now admits 10 pairs on the published cells (was 13) and 183 on the lab cohort (was
187), and gains and loses nothing else.

**Display corrections.** A whole-chromosome figure heading prints no span: with no parent
its end was 0, so it read "Whole chromosome 17 (0 Mb)". The run log of a sample not reportable
prints its gains, losses and stretches with the seen words, never "copy missing" or a parent, on
all 172 such records, and its origin lines, one interval or several for one reason, read "origin
not read: the sample is not reportable" with no class ("3 copy-loss intervals not evaluable" named
a change on 90 of them). The report's timing table lists gains and losses only: a finding has no
origin to time and is listed in its own table, so each finding of a sample was printed twice. Where
a cell of a group gets no origin for a change, the opened row now says why, in the report's words
("When it arose: not called. One unit of this embryo was read; one cell cannot say when a change
arose."). Where a whole-chromosome call was withdrawn after the chromosome was read,
the chromosome table no longer prints the withdrawn "LOST: ..."; it names the pieces the change
list holds ("not called whole: read in pieces, loss 0.0 to 52.6 Mb, gain 52.6 to 78.4 Mb"), on 179
chromosomes of 79 records.

---

## 6.24.0 "Euploid"

**A change is a gain or a loss.** With no parent loaded the result card counted every row as a
change, so a copy-neutral row such as a segment from one parent only was a change on the card and
a finding in the overview: Table S2 row 97 read "8 changes" over the overview's 7 changes and 1
finding. The card now counts its gains and losses as changes and names the other rows as
findings ("HAPLOID · 7 changes · 1 finding"), by the one direction the overview counts with. The
report's bar reads the same. Which rows are counted, seen once or also seen does not change.

**A sample that cannot be reported shows no result.** The overview already counted such a sample
and took no change from it, while its card could read "2 changes" above "DAMAGED SAMPLE". The
card now prints no count and the line "Not reportable, so no change is reported."; what was read
on it is kept, closed, under "Seen on this array, not reported", each row marked not reported on
the card, the figure, the changes download and the report. Where the genome is too disturbed to
reference, the notice says the positions stand and that no gain or loss is reported because the
cell's normal level cannot be told.

**The report carries the sex-chromosome line** the page prints, its constitution and its reason,
so "47,XXY or a mix of cells" is no longer on the card and missing from the report.

**No parent is named where none was loaded.** The changes download wrote `loaded_parent:
maternal` on a run with no parent, and the report's line above each sample read against a sperm
donor. Both are now empty of a parent; a run with the mother alone names her. With no parent at
all the report names no oocyte donor and infers nothing: its methods say no parental array was
supplied and no parental origin is named, and the notes, evidence tables, interpretation and
constants of the parental test are left out. With the father alone it still says a maternal origin
is inferred from paternal absence.

**Five more places where one sample said two things.**

- **The figure's note counts as the card does.** It said "the card counts 2 of them as changes"
  under a header of "1 change". It now takes the card's changes and findings, names what it draws
  beyond the list's rows (more pieces of one row, runs found and withheld), and on a sample not
  reportable says none of what is drawn is reported.
- **A finding does not read as a loss.** A copy-neutral row with no parent loaded read "a parent's
  copy missing" and "Read from copy number". It is now named by its class ("segment from one
  parent only") and says it is neither a gain nor a loss.
- **A row on a sample not reportable states only what was seen**: higher than the rest of this
  array, lower than it, or read unlike it, on the card, the figure, the changes download (its class
  column, with no parent or evidence sentence) and the report. The sample's notice no longer
  states a loss as a fact.
- **The count sentence names what the list reads, every time**: "1 change found on chromosomes 1
  to 22, 2 findings." or "No gain or loss found on chromosomes 1 to 22", so it cannot contradict
  the sex-chromosome line beside it. No count changes.
- **The report lists findings as findings**, on their own line under the summary and apart from
  the changes in its table, by the card's split.
- **An arm seen on a sample not reportable is no call**: the row names the arm and that its edge and
  extent inside the arm are not placed, on the card, the download and the report.
- **One guard for every state word.** A sample whose genome is too disturbed keeps its
  per-chromosome states, and the chromosome tables still printed "LOST: ..." and the report's
  aneuploidy table "LOSS" under a card that reports no gain or loss. One function now decides the
  word every chromosome, stretch, extra copy and figure bar may print; on a sample not reportable it
  prints only how the reading sat against the rest of the array, keeps the rates and log2 beside
  it, and each such table's heading says its readings are seen and not reported.
- **The figure's note adds up**: it says how many drawn readings the counted rows are, so one
  change drawn as two pieces reads "1 change and 0 findings, drawn as 2 readings".

Measured on 853 records (330 answer-key rows with no parent, 252 open rows with a parent, 271
laboratory rows): the card's changes and findings equal the overview's on every one; every
overview table recounts with 0 mismatches and is unchanged; the 172 samples not reportable print
no change anywhere, their 758 rows and 878 download rows all marked not reported; the report
carries the sex line on all 36 cells read 47,XXY or a mix of cells; no call, coordinate, sex field
or origin word moves; the validation suite does not move.

## 6.23.0 "Chromosome Arm"

**A whole-chromosome call stands only where each arm carries it.** The whole-chromosome test reads
one median intensity and one call fraction per chromosome, so a change on one arm holding most of
the chromosome's markers, or a deep loss on one arm that drags the call fraction down, printed as
a whole-chromosome loss or gain. Each arm with at least 200 markers is now read on its own,
against the same centre and the same floor the whole call cleared, at half that floor. The p/q
boundary is the UCSC hg19 band table's, 22 fixed positions. A chromosome with one usable arm
(13, 14, 15, 21 and 22 on this chip) keeps today's reading, as does a chromosome the alleles also
read whole, and a file not read as GRCh37.

- **A withdrawn call goes to the piece scans.** Both the loss scan and the gain scan run on it,
  like any chromosome not called whole. Where they place nothing of its kind on the arm that
  carries it, that arm is printed as an arm-level call, its edge at the centromere and its extent
  inside the arm stated as not placed. It passes the same gates as any piece, so a call can be
  withheld with its named cause; one is, a 19q gain on a drop-in cell with no parent.
- **No call is added.** The rule only narrows or removes a call the whole test made. No
  chromosome without a call on 6.19.0 gains one on the answer-key rows, the laboratory rows, the
  72 quiet arrays or the published cells.

Measured on 10,018 built events: whole losses printed whole 490 to 489 and gains 684 to 683 (the
two that go are the faintest, and each prints an arm call); arm events printed whole 137 to 12
losses and 207 to 17 gains; the share found unchanged at every size and amount. On the answer key
every stated piece called whole is no longer whole (10 of 10 with no parent, 7 of 7 with a
parent) and every stated whole loss and gain stays whole. On the laboratory rows exactly the 8
calls the arm reading named move. The validation suite does not move.

**One source for chromosome arms.** The run's overview table classed a piece as an arm against
the centromere gap of the shipped feature table, a window about 3 Mb wider than the boundary the
whole-call rule reads. Both now read the same boundary, and the overview's own recount reads it
from the band table independently. Two no-parent losses that reached the old window and not the
new one move from arm to piece; nothing else in any overview count moves.

**Three display corrections.** No call and no number moves.

- **An arm-level row reads as one when it is closed.** Its size cell printed the piece's span in
  Mb, which reads as a measured length, while the opened row, the TSV and the PDF say its edge
  and extent inside the arm are not placed. The cell now names the arm, for example "16p arm".
- **A whole-chromosome row in the report's timing table prints no coordinates.** Since 6.21.0 it
  printed "0.0-0.0Mb" where no parent was loaded, because its end is the chromosome's length only
  where one was. It now prints "chrN, whole chromosome".
- **The overview's changes line says what it counts.** Since 6.22.0 it was labelled as the result
  cards count, but it counts only rows with a gain or a loss; a row with neither is a finding,
  which the card's header also counts. It is now labelled "changes with a gain or a loss", on the
  page, in the download and in the recount.

Record: `audit/truth/whole-call-2026-11-22.txt`.

## 6.22.0 "Chromosome Spread"

**A run is counted in one flat table, on the page under the run and as its own download
(Overview TSV).** Samples by stage and by whether they can be reported (reportable, limited,
not reportable); changes by direction, by whole chromosome, arm or piece, and by parent;
embryos and how many units each holds; and the origin word printed on each change. Copy-neutral
readings, uneven shares and a genome too disturbed to reference against are counted as findings
on their own line, and stretches seen once and not confirmed on another.

- **Counted as the result cards count, never from raw rows.** A change is a row the card counts.
  Raw rows overcount: 644 against 563 on the laboratory cohort, 240 against 121 with both parents.
- **A sample that cannot be reported is counted and contributes nothing.** The 60 such samples of
  the laboratory cohort hold 322 card rows; none is in the change lines.
- **An arm** is a piece that runs from within 5 Mb of the chromosome's end to within 5 Mb of the
  centromere. Every other piece is a piece.
- **Plain.** A bordered table of label and count, with no colour band, badge or chart.

A check that shares no code with the table recounts every number from the records it summarises
and runs in `scripts/checks.sh`; a wrong number fails it. It matched every line, 0 mismatches, on
the 330 no-parent rows, each parent arm of the 270 with-parent rows and the 271 laboratory rows.
On the laboratory cohort the table reads: 271 samples, 122 reportable, 89 limited, 60 not
reportable; 222 changes, 176 losses (137 whole, 2 arm, 37 piece) and 46 gains (26 whole, 1 arm,
19 piece); 19 findings; 15 embryos of two or more units. No record moves.

Record: `audit/truth/overview-counts-2026-11-22.txt`.

## 6.21.0 "Zygote"

**From the gamete or after fertilisation is now read the way the papers read it, across the
cells of one embryo.** The old rule called a change meiotic where it looked the same in every
cell, from a uniformity test whose figures ("meiotic 64 of 64 uniform, post-zygotic 6 of 7
non-uniform") no record in the repository reproduces. It printed "from the gamete" on changes the
paper's whole embryo shows arose after fertilisation: 18 with both parents and 8 with none on the
published cells. Among the units of one embryo, as the page already groups them:

- **From the gamete:** every unit carries a change of the same direction, overlapping, and of the
  same parent where each names one. It needs three units. With two it reads "consistent with the
  gamete (two cells read)", because two cells can share an error made at the first division.
- **After fertilisation:** another unit gains what one loses over the same interval, or some
  units carry the change while another reads that chromosome normal. "Normal" means measured,
  with no row of any kind on it, in a cell the tool can report on; a missing row is not enough.
- **Otherwise nothing.** One cell, a cell in no group, or a row with no direction carries no
  origin word anywhere. Every origin states how many units carry it and how many read normal.

Measured against the papers' own karyotypes, with the rule applied to them by separate code: 0
calls opposite to the paper in every set and parent arm, and 0 "from the gamete" on a change the
paper shows arose after fertilisation (before: 8 with no parent, 10 with the measured father, 8
with a rebuilt father, 18 with both). On the published cells "from the gamete" goes from 14, 15,
10 and 29 to 0 in the four arms, as their groups hold two cells each; on the laboratory cohort
from 34 to 3, all three in groups of three or four units. Neither one-parent arm prints an origin
the two-parent arm calls the other way. No per-sample call moves: every record of the 600
answer-key rows and the 271 laboratory rows is identical outside the origin words.

The uniformity figures are removed from the reason, the PDF, the docs page and the stated
limits, with the uniformity test they belonged to. Which cells count as one embryo is unchanged
here; that grouping is its own item.

Record: `audit/truth/origin-rule-2026-11-22.txt`.

## 6.20.0 "Sex Body"

**chrY is read from its own markers, not from the chip's calls.** The chip leaves chrY uncalled
on any sample it reads as female from its X heterozygosity, so "chrY has calls" and "chrX is
heterozygous" were one signal, and a cell with two X and a Y the chip left uncalled printed XX.
Where the array's own homozygous autosomal calls read at least 90% polarised, a Y is now present
where at least 75% of its markers read one allele at male intensity, and absent where 60% or
fewer do. Between those bars, or where the allele fractions cannot be read, the old reading stands
only where the calls and the intensity agree with each other; otherwise the Y is not read, and a
Y not read blocks every X-only constitution. The calls are never evidence of absence. The bars
come from a measuring pass and were fixed before the build.

- **A Y beside two different X prints a finding, not XX.** "47,XXY or a mix of cells, which one
  array does not separate", with the share of Y markers reading one allele and the array's own
  floor beside it. It is never stored or counted as a 47,XXY constitution, an XX or an XY.
- **One source for the sample's sex word.** The header and Sample quality word came from the X
  band alone, beside the Y reading the sex-chromosome line used. It is now made in one place from
  both: "male" only with a Y present and the X in the male band, "female" only with no Y and the X
  in the female band, and otherwise "not read" with the reason. On 871 records the word and the
  sex-chromosome line never state different sexes. A loaded parent's own word is unchanged.

Measured on 330 open rows with no parent, 270 with a parent and 271 laboratory rows, against
6.19.0. Printed sex lines that change: 34, 10 and 22. Truth-labelled Y readings right: 44 to 46
with no parent, 51 to 53 with a parent, 126 to 138 on the laboratory rows, with one reading right
before and not read now (a cell stated XX whose Y markers read 62% one allele). The 13 laboratory
cells with a stated Y all read one, and none prints XX or "female". No known no-Y array reads a Y,
and no 45,X, 47,XXX or 47,XXY is printed. Three with-parent cells that printed "male" with chrY
absent now read "not read: chrX reads one copy by its calls and chrY is absent". Every autosome
field of every record is unchanged. The sperm type moves on one cell, from Y-bearing to unknown,
because its Y is no longer read. The validation suite does not move.

Record: `audit/truth/sex-y-signal-2026-11-22.txt`.

## 6.19.0 "Sibling"

A gain read because another cell of the same embryo shows the loss over the same interval
(plan item 3.1, the last of Joy's four gain asks). A copy one daughter cell lacks went to the
other, so the loss and the gain sit over one interval. The loss stops the array genotyping and
is the easy half; a genome-wide scan for the gain must clear a bar set for everywhere it might
be, and told where to look it is one test.

**Which cells count as sisters is measured, not declared.** The draft trusted the embryo label.
On the laboratory's own arrays only 129 of 431 pairs sharing a label read as one genome, and 29
of the draft's 30 calls came from a cell that was a different genome. A pair now counts only
where the two arrays agree on more than 86% of their shared called markers, taken off the
chromosomes either cell reports a change on.

**The exclusion is the rule, not a detail.** Two cells of one embryo that lost opposite parental
copies of a region read as opposite homozygotes across that whole region, which this project had
already measured at 0.053 to 0.056 on four of 122 same-embryo blastomere pairs. That is exactly
the reciprocal event this reading hunts, so comparing whole genomes pushes the pairs worth
reading above any gate while two quiet siblings stay under it.

**Calibrated against published embryo membership**, which is independent of the gain counts the
item is gated on: 31 published cells, 51 true sister pairs and 414 pairs of different embryos,
175 of them full siblings. No pair of different embryos reaches 0.8577, so the threshold admits
16 of the 51 sisters and none of the 414. The two rules considered first both fail on this
truth: an opposite-homozygote rate of 0.02 admits 23 sisters and 7 non-sisters, because sibling
pairs sit under that gate, and the 0.90 agreement the page uses to group units of one embryo is
set on trophectoderm biopsies and admits only 4 of 51 blastomere sisters.

**What it finds on the open arrays: nothing, and the reason is in the data rather than the rule.**
Over 257 arrays the rule finds 272 true sister pairs and reads 302 intervals, calling 12. None of
the 12 falls on a chromosome any table states a value for, and no stated normal or stated loss is
called. Of the 67 stated gains on these arrays only 11 sit on a cell that has a true sister, and
for none of those 11 does the sister report that chromosome lost; ten of the eleven are whole
chromosomes of one heavily aneuploid cell, which is not ten mis-segregations with a reciprocal
sister. On the 31 published cells, in all three parent arms alike, it reads 3 intervals and calls
nothing.

**So nothing is printed on a card.** The readings are recorded on the result and written to the
run log. A kind of call may only state how often it is right from a measured rate, and the rate
here is 0 of 0: there is no stated gain to score it on. A card claim waits for a run that supplies
one. A cell with no sister in the run, or whose only companion is another genome, is untouched.

Measurements: `audit/truth/sister-gain-2026-11-19.txt`. The pair harness
(`audit/truth/sister-pairs.ts`) checks its own byte loop against `parentage.agreement` on sampled
pairs, so there is one definition of the measure.

Also recorded, as tried and useless: `8*oo*hh/hx^2` is one under a single-genome dropout model
whatever the dropout and whatever the genome's heterozygosity, and it behaves as derived,
correlating -0.064 with the implied dropout against -0.383 for plain agreement. It carries no
signal about genome sharing at all, 0.380 on true sister pairs against 0.345 on the rest.

Found and not fixed here: `SAME_EMBRYO_AGREEMENT` is 0.90 because two trophectoderm biopsies
concord at 95.8%, while two blastomeres of one embryo sit at 0.68 to 0.85. The page's unit
grouping, which drives the gamete-borne against post-zygotic call, therefore does not group
genuine sisters on cleavage-stage cells. It fails closed, reporting fewer units and withholding
rather than answering wrongly. Its calibration is its own item.

## 6.18.0 "Duplication"

**The tool finds extra copies.** It called 13 of the 52 gains the papers state on its open cells and
printed 9 gains that are not there on 2 of the 72 arrays stated free of variation. It now calls 16
and prints none that are not there. Every rule and every gate line below was written down before
anything was built or scored (`audit/truth/gains-called-2026-11-18.txt`).

- **A raised chromosome has to still carry two different alleles.** A third copy of a normal
  chromosome carries a homologue from each parent, so it keeps every marker whose allele fraction
  sits off the two homozygous poles. One homologue doubled keeps none. A raised chromosome is
  printed as a gain only where it holds at least half as many off-pole markers as the chromosomes
  it is measured against. Where there is nothing to read the test against, fewer than 200 markers
  with an allele fraction or fewer than 4 reference chromosomes, it does not act and the limits say
  so, because a veto that fires on a file format is not evidence.
- **The whole-chromosome floor asked too much of a gain.** A third copy is 0.585 in log2 against a
  lost copy's 1.0, so one floor for both directions asks 1.71 times as much of a gain as of a loss,
  and the real third copies in this material read 0.23 to 0.34. The whole-chromosome floor is now
  0.30 against the cell's own level, measured as the lowest level that costs nothing: it recovers 2
  stated gains and adds no call on 1,656 chromosomes published normal or on the 1,188 chromosomes
  of the quiet arrays. The loss floors are untouched.
- **The piece arm keeps its old bar, and the reason is written down.** Run once at the lower floor
  it printed 21 gains on 12 of the 72 quiet arrays, all in dense-probe windows. A piece arm needs a
  second channel, not a smaller number. That channel is the allele side and it is not built here.
- **A gain piece spans at least 3 Mb,** the floor the loss scans already use. Measured rather than
  declared: over 636 records of 391 open arrays, all 6 printed gain pieces under 3 Mb are wrong by
  the paper and each sits in a probe cluster at 2.9 to 9.4 times normal density, while no piece
  that is right is under 10 Mb.
- **The tool no longer reports the opposite direction.** With one parent, a chromosome read as
  having lost a parent's copy is no longer printed that way where its intensity sits at or above
  +0.30, on a cell whose own level is a normal chromosome. A lost copy cannot raise intensity at
  all, so evidence too weak to assert a gain is still enough to refuse its opposite.
- **A gain's own note quoted the wrong number.** It quoted the loss floor, so a gain called at a
  third copy's worth read back as "at least 0.40 log2 ... over the 0.33 that four arrays of one
  biopsy disagree by". Both halves were false. It now quotes the bar the gain was actually called
  at, pinned by a check.

What the gate says, in full, against 6.16.0 on the same lists and the same machine:

- Gains called on the published cells, 13 to 16 of 52. The three newly called all agree with what
  the paper states for that cell. One hand call is lost, on the cell whose raised chromosomes are
  its only two-homologue ones in a mostly one-copy genome, which are not third copies.
- False gains on the 72 quiet arrays, 9 on 2 arrays to 0 on 0. Losses printed on those arrays are
  unchanged at 15.
- Stated normal chromosomes left alone: nothing falls in any of the three arms, and three arms rise.
  Gains printed on a stated-normal chromosome with a parent loaded go from 1 in each arm to 0.
- Losses untouched: two claims move on the 600-row harness, both on one chromosome of one cell, and
  both are right by the paper. No copy-loss call, coordinate or two-parent loss moves anywhere.
- One gate line could not be met as written and was rewritten with the evidence underneath it
  rather than weakened to let the item pass. Of three built gains that printed as a lost parent,
  the one the intensity can see is fixed; the other two sit on chromosome 22, which reads a third
  of a copy below the cell's own level before anything is built on it, so the construction lands
  at +0.166 and -0.001 and no rule keyed on intensity can reach them.

Also added: a check that refuses any tracked results file naming an array, by accession, by a cell
label carrying four or five digits, by laboratory barcode or by a published unit id. One file had
drifted into naming cells by the last four digits of their accession; it is fixed, both cohorts in
it now carry a stated numbering, and the keys stay untracked.

## 6.17.0 "Dosage"

**One figure for every change the tool calls, drawing how many copies each parent gave.** The page
used to draw a loss one way and had no picture for a gain at all. There is now a single quantity
behind every bar, and the same picture shows a loss, a gain and a normal chromosome.

- **The quantity.** Total copies, from how much DNA sits in a bin against the level that cell holds
  on its own chromosomes the paper calls normal, multiplied by that parent's share of the DNA,
  which is read off the alleles alone. One copy from each parent is normal, so a missing copy draws
  as a bar that falls to nothing on one parent's side and stays put on the other, and an extra copy
  draws as a bar that rises on the side that gave it.
- **The product earns its place on the hard cells.** Measured on 28 open cells with both parents
  measured: 107 whole losses, 20 loss pieces, 6 published gains, 954 stated-normal tracks. It
  matches the better of its two ingredients everywhere and never falls below either. On cells
  carrying many changes, where the level the cell is measured against is itself shifted, loss
  pieces separate 1.00 of the time against 0.43 for intensity alone, and gains 1.00 against 0.50.
  The split between the parents needs no reference level, so only the total depends on one
  (`audit/truth/gain-figure-levers-2026-11-17.txt`).
- **Level bands fixed before any picture was drawn**, weighting the three classes equally so the
  954 normal tracks do not swamp the 6 gains: none below 0.68 copies, one copy from 0.68 to 1.65,
  two above that. A missing copy lands in "none" 96% of the time, a normal track in "one copy" 92%,
  a doubled copy in "two" five times of six. The axis stops at 2.9: above four copies in one cell
  the reading is amplification, not a count.
- **Bars are binned by position, not by marker count.** Markers where the parents carry different
  alleles are about 3 in 100 of the array, so a bar of a fixed marker count covered tens of
  megabases and a whole cell collapsed into two or three blocks. Bars are 10 Mb across the cell,
  2.5 Mb on a single stretch, and a bar holding fewer than 8 markers joins the one before it rather
  than reading as a level measured on almost nothing.
- **A deck, then a zoom on each change.** The whole cell first, then one figure per called change at
  2.5 Mb. Each changed chromosome carries one number beneath it, and the deck carries a numbered
  list of the changes as chips, so a cell with many changes reads without the labels piling up.
- **Colour says the direction, weight says whether the card counts it.** A loss and a gain carry
  different colours, and a reading the card does not count is drawn in the same colour at lower
  weight rather than greyed out, which previously hid every gain. A class that is neither a loss
  nor a gain takes neutral grey.
- **A saved figure stands alone.** It carries its own title and caption, and the whole deck saves as
  one file.

Also added, as the record behind the above: what heterozygosity and intensity each contribute to
telling 0, 1, 2 and 3 copies apart (`audit/truth/het-and-copies-2026-11-17.txt`). Heterozygosity
alone does not separate an extra copy at all, and moves the wrong way on pieces, which is why no
row of the figure draws it.

## 6.16.0 "Concordance"

**A result card no longer says two things about one sample.** Six places where parts of one card
contradicted each other, found by reading every result the card can print and shooting each one.
No call, parent, coordinate or count changes: the 600-row harness output is byte-identical on both
lists, same checksum.

- **The figure named a parent the row withheld.** A stretch whose row read "a parent's copy
  missing, parent not named" drew a figure headed "the father's copy is missing", because the
  figure composed its own sentence and fell back to whichever parent's array was in the slot. The
  scoring settles it: that stretch carries no parent. One function now builds the words for the
  row and for the figure's title from the row's own reading, so the two cannot disagree whatever
  draws them. Which track the figure draws still follows the loaded array, because that is the
  evidence the call rests on, and the track keeps its own label.
- **A row printed an internal code word**, "segmental upd", where every other row speaks plainly.
  It now reads "segment from one parent only", and names the parent where there is one.
- **A one-genome cell could be headed BIPARENTAL**, beside its own badge reading uniparental and
  its own notice saying none of the loaded mother's genome is in the array. A cell that reads one
  genome cannot be biparental; that combination now reads unclear, with the disagreement named.
- **A damaged sample no longer gets a parental verdict.** The integrity grade already said "do not
  read parental calls from this sample" and the headline is a parental call. Below the call rate
  this tool can reference against, the card says so instead. The changes, positions and badges
  stand, which is what that grade leaves standing. **This also moves one published cell** (call
  rate 67.5%, the only published cell graded uninterpretable) from both parents to unclear in all
  three setups; no other published cell and no bundled example changes.
- **With only the mother loaded the header ended in "vs" and nothing**, because the name printed
  there was always the sperm donor's. It names the array that was actually loaded.
- **A gzipped array is read by both pages.** The drop zone refused a `.probes.gz` as having no
  columns although the file picker offers it and the other page's own text says a table may be
  gzipped. Both pages now read a file by its first two bytes rather than its name, through one
  reader shared with the panel and the examples, where there were four copies of that test before.

Left as it stands, with the reason recorded: a pronucleus is headed gynogenetic against one adult
and androgenetic against another who is not its parent. Both cards already carry the caveat that
the reading holds only if the loaded array is this sample's parent, and the header now names which
array that is. Reading it as unclear instead would be the only verdict a pronucleus could get with
one parent loaded.

## 6.15.0 "Null Allele"

**A file is refused when the founder panel cannot be read, instead of being scored without it.**
The panel was fetched with a deliberate fallback: null on any failure, because "without a panel
the stage behaves exactly as it did before panels existed." That stopped being true. The chip
check of 6.8.0, the per-chromosome parent check, the one-parent copy states, the other-parent
scan, the drop-in rate the material is read with, the sex line that follows the material, and
finding the father among several files all rest on the panel now. Scored without it, a run
reports different changes with different coordinates, a different material, a different sex and
a confident one-genome verdict where the correct run says unclear, and says none of it.

- **Why it failed, which is not where it looked.** The panel was read with `Response.blob()`,
  which stages a body of this size through the browser's blob store, and that needs room on the
  volume holding the browser profile. On a nearly full volume the call fails outright: measured
  with 6.9 MB free, `blob()` fails where `arrayBuffer()` on the same file in the same page
  succeeds three times out of three. It is read as a buffer now, which stays in the page. The
  file is still inflated from its first two bytes rather than its name, because a host that sends
  it with `Content-Encoding: gzip` delivers it already inflated.
- **What a reader saw before.** The page fell to UNCLEAR and printed "too few chromosomes could
  be read to show the father's genome in this cell": a sentence about the cell, for a shipped
  file that did not load.
- **What happens now.** Every file is refused on its own card, with the reason and the list of
  readings that are not being reported. Nothing is scored unchecked, which is the point of the
  chip check: without the panel the tool cannot show a file came from the chip its thresholds
  were measured on.
- No call, parent, coordinate or count changes where the panel loads: the 600-row harness output
  is byte-identical on both lists, and the harness reads the panel from disk rather than through
  the browser.

Also in this release: `audit/catalogue-2026-11-17/`, one entry per result the card can print, with
what each case needs and the six that no open public array produces.

## 6.14.0 "Trophectoderm"

**The Examples button becomes three, one per setup, and every card names a result.** The old
set was built to show refusals: five of its nine samples were meant to read "neither parent",
one was the father's own second array, and a new reader saw one clean pass in nine. The new
set holds no negative control and no refusal.

- **Both parents.** A sperm donor, an unrelated man, an egg donor and three of her cells. The
  run finds the father: his genome is in 3 of 3 cells and the other man's in none. The cells
  then read: a child with nothing changed; a child missing the father's copy of 6q, found two
  ways; and a blastomere with ten changes, five naming the mother's copy and five the
  father's, six of them whole chromosomes. Each matches what the published karyotype states.
- **One parent**, the laboratory's everyday setup: the same three cells with the sperm donor
  alone. The father is still found among the two candidates, and the two changes that only the
  mother can settle are listed as seen once, not confirmed, instead of being dropped or
  claimed.
- **No parent**: a cell alone, read for its stage, its sex chromosomes and copy number,
  including a published 16q deletion that this version prints as a piece rather than a whole
  chromosome.
- The files are every second marker where the old set was every eighth. At every third, the
  ten-change cell has lost too many chromosomes for the egg donor's check to read her genome,
  and at every fourth the cards fall further; thinning the parent files alone fails the same
  way, because the parent check reads markers where that parent carries one allele twice.
  A press downloads 49.9, 40.5 or 26.0 MB.
- `cli/examples.check.ts` runs all three sets and pins every row of every change list.

## 6.13.0 "Deletion"

**A chromosome lost in part is no longer called lost whole.** Since 6.0.0 a deep loss over part of
a chromosome could move that chromosome's median past both whole-chromosome gates; the tool then
called the whole chromosome lost and never looked for the piece or the edge where it was cut. A
chromosome called lost whole is now read again in pieces. Where the rest of it reads at the cell's
own level, the pieces are printed instead of the whole call; where the rest is a copy down as well,
the whole call stands and a piece a further copy down is printed beside it as "second copy lost
too"; pieces covering 80% of the chromosome are the whole loss. No constant is new. On the open
rows the 7 published break coordinates lost since 5.54.0 have an edge within 5 Mb again (7 of 7),
and 29 of all 195 published coordinates do, against 12. Stated whole losses found and stated
normals left alone are identical in every setup. 48 chromosome-rows change; 17 of them are a stated
piece that had printed as a whole loss. A first run turned 7 stated whole-loss rows into pieces; the
rest test was corrected to read the cell's own level without asking for significance, and to treat
pieces over 80% of the chromosome as the whole loss, and the rerun turned none. Shortfall: on the
stated chr16 pieces the printed start is a raw window edge 11 to 12 Mb from the published
coordinate, so the kind of change is now right and that edge is not.

Results: `audit/truth/part-lost-chromosome-2026-11-17.txt`.

## 6.12.0 "Karyogram"

**The result card says what was found, and the figure shows it.** Correct calls used to sit
under an "UNCLEAR" headline, "no call" chips and "0 of N at band A or B", and the plot for each
call drew raw points that showed no finding. No call, parent or coordinate changed in this
release; what changed is how a result is stated and drawn.

- **Headline.** It reads each loaded parent's genome chromosome by chromosome. On the 31
  published cells it reads BOTH PARENTS on 24 with both parents loaded (was BIPARENTAL on 10,
  UNCLEAR on 21) and FATHER + SECOND PARENT on 26 with the father alone (was UNCLEAR on 26 and
  GYNOGENETIC on 2, which the paper contradicts; those 2 now read UNCLEAR with the disagreement
  named). The headline counts the changes found two ways or consistent. A stretch one reading
  reports is listed as seen once, not confirmed, and is not counted.
- **One word per change, from measured accuracy.** "found two ways", "consistent", "one
  reading", "also seen" or "position only", by the kind of call, with that kind's agreement with
  the published karyotype one click away and in the PDF. What tracks right and wrong is the
  kind of call, not the old band: a whole chromosome with a parent's copy missing agrees on 89
  of 96, 93 of 103 and 92 of 102 (both parents, the measured father, a rebuilt father); a
  stretch from the newer allele scans on 3 of 17, 5 of 21 and 7 of 24. Where a stretch sits
  where the paper states a change, the parent named was right on 59 of 59.
- **One count, one set of coordinates and one pair of numbers per change**, on the card, in
  the PDF and in the figure. A loss printed as adjacent pieces is one change. A stretch the
  copy scan and an allele scan both report is one row, still "one reading": the two scans read
  one signal, and on the published cells the second confirmed nothing.
- **The figure.** Under the list, one figure of the whole cell: each loaded parent's copy,
  present or missing, across the 22 chromosomes, in bars of 200 markers, with the cell's own
  normal range drawn behind them and a line under each change. With one parent the other
  parent's copy is drawn where the run's other cells give her; with none, heterozygous calls,
  DNA present and copy number. An opened change shows the same quantity along its chromosome.
  A change the cell cannot show by eye is not drawn on its own, and says so. Titles and row
  labels state the finding, not how it is computed; the computation is in the hover and under
  "How this was read".
- **A widely disturbed genome is one sentence**, not a row among the changes.
- **With one parent loaded, an opened whole-chromosome change quotes the one-parent score it
  rests on.** It used to print a count of opposite-homozygote markers, which needs both parents.
- **Layout.** One aligned list; confirmed changes carry the strong treatment and unconfirmed
  rows are plain; an opened change states its finding once and folds coordinates and method
  under "Details".

Known shortfall: with one parent loaded, on a biopsy of several cells, a true whole-chromosome
loss can show as a small dip (the father's copy at 72% on the lost chromosome against 86% on the
rest, where 41% against 86% is the middle case with a rebuilt father). The call is unaffected. An extra copy has no figure yet.
Results: `audit/truth/page-says-2026-11-17.txt`, `audit/truth/call-plot-levers-2026-11-17.txt`.

## 6.11.0 "Barr Body"

**With a parent loaded, 47,XXY is printed only where the X level can carry it, and a woman's
array no longer reads a Y chromosome.** Two faults in the sex-chromosome reading with a parent:

- The tool read two X wherever chromosome X was not shown a copy step under the autosomes, and
  added a Y where one was read. On amplified single cells an XY cell often sits short of that
  step, so 26 of 270 with-parent rows, 13 public cells, printed 47,XXY, the example's loss cell
  among them. Now, with a Y, a cell whose heterozygous calls on X read one X is XY (unless X
  sits two copy steps down); bulk DNA with X at the autosomes' level and no heterozygosity
  reading one X is still 47,XXY; everything else is left unresolved, with the reason that this
  X level cannot separate one X from two, or that X sits further down than one copy and its
  calls do not show it absent. On the 270 rows: 18 now read XY, 8 unresolved, none 47,XXY.
- A file that called none of its chromosome Y markers was taken for a chip that never
  genotypes Y, and an intensity test built for such chips then read a Y on bulk DNA: a public
  egg donor printed 47,XXY with the sperm donor loaded. On the UK Biobank Axiom chip a man calls
  nearly all of the 812 chromosome Y markers and a woman none, so a file that calls none has no
  Y. She now reads XX with a parent and with none.

With no parent nothing changed, and no other reading or record moved. Results:
`audit/truth/xxy-with-parent-2026-11-17.txt`.

**The answer key has a third state, "exposed".** Two arrays of a sealed unit were bundled as
example files, and the examples check runs them, so they were never held out. They are now
marked exposed: scored neither with the open arrays nor with the sealed ones, and the scoring
scripts refuse a run that holds one. The sealed set is 123 arrays.

## 6.10.0 "Pseudoautosomal"

**With no parent loaded, the page says what chromosomes X and Y show, and no longer prints
"female" on a one-genome cell.** Since 6.0.0 no chromosome X row was built with no parent, so the
sex-chromosome reading was unresolved on every array, with a false reason ("chromosome X carries
no intensity"), while the page printed a sex from heterozygous calls on X: "female" on 26 of 28
cells stated to carry one X, nearly all pronuclei, where every heterozygous call is noise. Now chrX
gets a row from its call rate and intensity, with the pseudoautosomal region of either assembly
left out, and the line reads what X and Y show:

- chrX present, one copy step under the autosomes (at least 0.40 log2 and less than two steps),
  and chrY present: XY. One genome cannot hold X a step under its autosomes. On an array shown to
  hold two copies, heterozygous calls on X with chrY also give XY, where intensity and chrY do not
  contradict them and chrX is less than two steps down.
- chrX two copy steps or more under the autosomes and still called: not read. It is further down
  than one copy, and its calls do not show it absent either.
- chrX at the autosomes' level and no chrY: "one X" on a cell staged haploid, XX where two copies
  of the autosomes are shown, and otherwise "XX or one X": XX if the cell holds two genomes, one X
  if it holds one, which the file does not settle.
- chrX between the levels, over the autosomes, or at their level with chrY present: not read, with
  the reason. No 45,X, 47,XXX or 47,XXY is printed with no parent.

The heterozygosity sex in Sample quality is printed only where two copies are shown, and a sample
file shows no sex before a run. Every unresolved reading gives a reason true of the file.

Against stated answers on 290 open arrays with no parent
(audit/truth/sex-no-parent-2026-11-16.txt):

| | 6.9.0 | this release |
|---|---|---|
| one X: printed female or XX, of 28 | 26 | 3 |
| one X: "one X" or "XX or one X" | 0 | 23 |
| XX: printed XX, of 12 | 12 | 6 |
| XX: "XX or one X" | 0 | 6 |
| XY: printed XY, of 15 | 13 | 10 |
| printed and contradicted by the stated answer | 28 | 5 |

**What it still gets wrong, and why.** Five stated answers are contradicted. Three cells stated to
carry one X print XX: their heterozygosity, with drop-in removed, sits just past the line for two
copies and the stage reads them as two genomes. One stated XY prints XX, with chrX at -0.16 and no
chrY genotyped. One stated XY reads "one X", staged haploid with no chrY genotyped. On three
amplified XY cells chrX sits short of the copy step and stays unread: on amplified single cells X
does not sit a clean copy step below the autosomes, so the step alone reads fewer XY than the
heterozygous calls did. With no parent a noisy single cell cannot be reliably told to hold one
genome or two, and a sex reading cannot be better than that.

With a parent loaded every reading is as before, and every autosome record is unchanged on the 600
answer-key rows.

---

## 6.9.0 "Segregation"

**With one parent loaded, a run's other draws of the other parent now name the parent of an extra
chromosome, and a one-parent run names it more often than a two-parent run.** The run's other
arrays are joined into embryos. Embryos and haploid products that carry one of the same mother's
copies are grouped by how often, window by window, they share it; no array of hers is needed. Each
draw votes on her genotype, weighted by its own drop-in and dropout, and the two-parent test runs
on the result where the one-cell rules of 6.7.0 named no parent. The sample's own embryo never
votes (audit/truth/mother-from-the-run-2026-11-16.txt, rule and pass tests written before code).

| parent of a constructed gain named | both parents | measured father | rebuilt father |
|---|---|---|---|
| of 60, the run's other arrays given | 37 | 47 (6.7.0: 44) | 44 (6.7.0: 37) |
| of 158 on held-out chromosomes, the same | 92 | 99 (6.7.0: 81) | 97 (6.7.0: 74) |
| wrong parent | 0 | 0 | 0 |

With the other parent's extra copy built as both of her homologues and as the same homologue twice,
44 and 50 are named with the measured father and 41 and 48 with the rebuilt one, none wrong. On
chromosomes that should read normal the one-parent arms name a gain on 0 of 477 with the run's
other arrays given; the two-parent run names 3 on the same chromosomes. No stated loss becomes a
gain. Every array that voted as a draw belongs to the sample's own mother, on the public run (338
arrays) and on the laboratory experiment whose mother's array exists, where her array was the truth
and not an input.

**What it needs, and says.** Two or more other draws of the same mother in the run, each showing
her alleles and clean enough to group. The limits text of a sample says how many were used, or why
none were: none loaded, too few, or the sample's own calls too noisy to tell which arrays share its
mother. A cell read alone is scored exactly as in 6.7.0 (44 and 37 of 60, 81 and 74 of 158), and
its record is identical on all 600 answer-key rows. With both parents or with none nothing changes.

**Two things it does not do.** With the measured father, 3 of the 158 constructed gains are still
printed as a lost parent: the intensity scan misses them, so the 6.7.0 rule does not reach them.
And against a parent rebuilt from pronuclei, two embryos of one mother can be joined into one,
which costs a draw and cannot add one from another mother.

---

## 6.8.0 "Cortical Reaction"

**A file from another chip is refused, with the reason, everywhere a file is read.** The tool is
proven on one chip, the UK Biobank Axiom array, and until now it applied that chip's numbers to any
file with the right columns, printing a haploid stage and a damaged-sample banner on Illumina
arrays that said nothing about the sample, and a parent rebuilt from such files would have been
built with Axiom's numbers. A file is now read only when at least half of its autosomal markers
are in the founder panel: every Axiom file read measures 100% (365 arrays), the two Illumina
series 0% (68 arrays). Any other file is not scored on the Syngamy page, not used as a product on
the Germline page, and refused by every command of the command line, `om father` included, each
with the same words and every cause it can name: how many of its markers the panel holds, a genome
build neither GRCh37 nor GRCh38 fits, a missing intensity or allele-fraction column.

The reader also takes Illumina's names for the marker, intensity and allele-fraction columns
("SNP Name", "Log R Ratio", "B Allele Freq", with or without a per-sample prefix), so an Illumina
Final Report is refused as another chip with its panel share rather than as a file with columns
missing, and a missing intensity or allele-fraction column is named rather than dropped. Only
autosomes count toward the share: the panel holds none of the chip's X and Y markers, and a
truncated Axiom export still reads 100%.

On Axiom nothing changes: all 600 records of the truth set's with-parent and no-parent rows are
identical (audit/truth/unknown-chip-2026-11-16.txt). This is the first piece of reading other
chips, not the feature: the recognition lives in `web/src/platform.ts`, where the per-chip profile
will go.

---

## 6.7.0 "Premature Separation"

**With one parent loaded, the parent of an extra chromosome is named more often, and a gain the
intensity calls is no longer reported as a missing parent.** Three rules, written before any code
(audit/truth/extra-copy-one-parent-2026-11-16.txt):

1. A chromosome the intensity scan calls a gain is never reported as missing a parent's copy,
   whatever its copy state reads. It is scored as carrying both parents and goes to the gain test.
   A lost copy cannot raise intensity. An extra copy of one parent can push the copy state past the
   line that reads a missing parent, and each one-parent arm printed a lost parent on 3 of the 60
   constructed gains that way.
2. For a parent rebuilt from pronuclei, each marker where he reads homozygous is weighted in the
   gain test by the chance that he really is, from the founder frequency of the allele he lacks and
   the fewest pronuclei the rebuild requires at a marker. A measured parent has weight 1.
3. Where those name no parent, a second route can name the other parent only: at the loaded
   parent's homozygous markers where the allele he lacks is common and the sample is called
   heterozygous, the median share of that allele, against the same median on the cell's other
   two-parent chromosomes. Upward only: two copies of an allele the loaded parent does not carry
   can only come from the other parent, however the extra copy arose.

Nothing changes with both parents loaded, with none, or on a chromosome intensity does not call a
gain.

| parent of a constructed gain named | both parents | measured father | rebuilt father |
|---|---|---|---|
| of 60 | 37 | 44 | 37 (was 26) |
| of 158 on held-out chromosomes | 92 | 81 | 74 (was 57) |
| wrong parent | 0 | 0 | 0 |
| a constructed gain printed as a lost parent, of 60 | 0 | 0 | 0 |
| the same, of 158 | 0 | 3 | 0 |

The measured-father arm is new in the suite. On the 60 a one-parent run now names the parent as
often as a two-parent run or more often. On the held-out chromosomes it does not yet: two parents
know both genotypes at every marker, one parent knows the other only through founder frequencies.
The 3 of 158 are gains the intensity scan misses, which rule 1 therefore does not reach.

Zero wrong also holds where the other parent's extra copy is built as both of that parent's
homologues and as the same homologue twice (42 and 45 named with the measured father, 35 and 39
with the rebuilt one). The suite's own construction mixes the two.

On the 270 with-parent rows and the 330 no-parent rows every record is identical to 6.4.0. In the
validation suite only the constructed-gain lines moved, all up or new; the census and invariance
lines are identical.

---

## 6.6.0 "Pedigree"

**Load every sperm array of an experiment and the page says which one is the father.** More than
one file may now carry the sperm label. Each candidate is read against each sample by the existing
parent check, unchanged and with no new threshold. A sample names a candidate when exactly one
carries; a run names the father when exactly one candidate carries on any of its samples. Samples
that carry no candidate count for or against none: a maternal pronucleus, a polar body and a noise
array all read that way. The page prints a table (each candidate: carries in, none in, not shown
in), names the father or says none of them is, and scores the samples against the one it named.
With none named the samples are scored with no father loaded, and the page says so. The same table
is printed in the PDF report, and `om father` gives it on the command line.

Measured on the open arrays with 22 men offered as candidates and none labelled (the sperm donor of
each experiment, and 20 men of the founder panel's public series): the true father is named on 77
of the 77 public cells and 8 of the 8 cells of one laboratory experiment that the labelled check
carries, a wrong man on none; with the true father left out no man is named on 106 of 106 and 31
of 31; a father rebuilt from his pronuclei is named exactly as his measured array is
(audit/truth/find-the-father-2026-11-16.txt).

**What it cannot tell.** A parent from a close relative of that parent: two candidates who are
brothers, or a father and his son, can both carry, and then neither is named. This limit is stated
on the page and has not been measured on related men. A sample carries its mother's genome too, so
her file is labelled oocyte, not sperm: offered as a candidate father she carries, and the page
then names nobody rather than choose.

**Run reads every sample again after any change to the loaded files or their labels.** Adding a
parent after the samples were scored, or relabelling a file, left the earlier results on the page
unchanged when Run was pressed. Scoring is otherwise unchanged.

---

## 6.5.0 "Ideogram"

**Every loss or gain the page prints now opens a plot of its chromosome.** Allele fraction above,
log R below, position in Mb, with a box over the called stretch. The box comes from the tool's own
edges, with the edge intervals drawn pale at each end. A whole-chromosome call boxes the whole
chromosome, and a run found and withheld is drawn dashed and labelled withheld. Hovering the box
shows what the row shows; hovering a dot shows that marker's position, call, allele fraction and
log R. Where a loaded parent is homozygous, a marker showing only one parent's letter takes that
parent's colour. The log R panel carries the cell's median and the median inside the box, so a loss
or a gain reads as lower or higher at a glance. Each plot saves as an SVG file.

The plot data comes from the one scoring pass, with no second read of the file: at most 4,000
markers per chromosome, drawn by a seeded sample so one file always shows the same points, about
1.2 MB per sample and about half a second per cell (`web/src/plotSeries.ts`, with its check).
Scoring is unchanged: the run records of two published cells are byte-identical to 6.4.1.

The segment table now scrolls inside its own box on a narrow screen. From 6.4.0 its nine columns
pushed the whole page sideways under about 560 px.

Not in this release: a row's plot shows that row's box and the withheld runs, not the other calls
on the same chromosome, and there is no zoom, so a run under 3 Mb is about 11 px wide.

---

## 6.4.1 "Proofreading"

**Nothing the tool reads or reports changes.** A check that failed without cause is fixed, and the
open dependency groups are taken.

The timing check (`web/src/scan.check.ts`) first shows that its own instrument can see a rescan, by
timing a pass that is quadratic on purpose. That one measurement was a single draw at each size,
one size after the other, while the scans themselves were already timed as the fastest of five
interleaved draws. A single draw at 100,000 markers lasts a few milliseconds, so one slow draw
there is enough to halve the ratio. It read 1.61x against a floor of 2x on the CI run of 6.4.0 and
failed the build on code that had not changed, and 2.55x to 3.71x on a quiet machine, where a
quadratic pass should read 4x. The instrument check now uses the same interleaved fastest-of-five
measurement as the assertions it vouches for, and reads 3.9x to 5.6x, quiet or with four cores
busy. The limit is unchanged.

The dependency groups: npm minor and patch (Mantine 9.8.0, React 19.3.1, vite 8.3.8, plugin-react
6.3.0, oxlint 1.93.0, types/node 26.6.6) and pip minor and patch (fastapi 0.162.5, reportlab 5.1.0,
pytest 9.2.0, primer3-py 2.4.0). The Python tests pass on the new versions, and the page was run in
a browser on the new npm versions before the release. fastapi 0.162 marks the `root_path` argument
as deprecated; the app still takes its prefix that way and `tests/test_root_path.py` passes.

---

## 6.4.0 "Sister Chromatid"

**How small a loss the scans find is now measured, every run carries an interval on its edges, and a
run under 3 Mb can be settled by another cell of the same embryo.** Table S3 states one segment loss
under 3 Mb, so none of this could be read off the answer key. Losses were built instead
(`audit/validate/constructed-losses.ts`): the rows of a cell published with a monosomy of a named
parent, which holds one copy with its own amplification artefact, replace the same stretch of a cell
of the same father whose chromosome is published normal. 2,515 constructions of 1 to 10 Mb on 16
recipient cells, against the measured father and the father rebuilt from his pronuclei
(audit/truth/built-losses-2026-11-15.txt).

**The smallest loss found**, on arrays read without drop-in:

| built loss | the mother's copy, measured father | the mother's copy, rebuilt father | the father's copy, measured father | the father's copy, rebuilt father |
|---|---|---|---|---|
| 2 Mb | 73%, withheld | 38%, withheld | 23% | 4% |
| 3 Mb | 82% | 73% | 41% | 17% |
| 5 Mb | 95% | 88% | 64% | 45% |
| 10 Mb | 100% | 100% | 91% | 65% |

The father's copy is read from one signal and the mother's from two, and its donors are the noisier
cells, since the published paternal monosomies sit in them. On arrays read with drop-in nothing
under 5 Mb is found. A control stretch, 10 Mb of a cell whose chromosome is published normal, prints
nothing on 330 of 330, and on 108 of 108 with the other arrays of the embryo supplied.

**Edges.** A run from the likelihood scans printed "not localised", because the interval of the window
scan was never computed for it. Each now carries one on both edges: every place the edge could sit
with the run's score within 12 of its best, the window scan's bound. A found run's edge sits a median
0.03 to 0.2 Mb from the true cut, and the true cut is inside the interval on 98% to 100% of edges. The
intervals are wider than the edges need, a median 1.5 to 6.8 Mb.

**A run under 3 Mb.** With one parent and one array a stretch the parents share reads as a loss of the
other parent's copy, so 6.2.0 withholds such a run. It is now reported on a second line, either of two.

Another array of the same embryo. Arrays of one embryo carry the same two parental copies: what the
parents share reads as missing in all of them, and a loss in one does not. Another array of the run
is taken as the same embryo where, at markers where the loaded parent is homozygous and this array
shows the allele it lacks, the other shows it too on 75% or more of blocks of 500; arrays of one
embryo read 79% to 100% and arrays of two embryos of one couple 31% to 69%. It settles a run where its
own score for the other parent's alleles across the run is 15 or more. With the other biopsies of the
recipient's embryo supplied, 63 of the 64 built losses under 3 Mb that the alleles see are printed
against the measured father: 69% of those built at 2 Mb, 57% at 1.5 Mb, 24% at 1 Mb. The shared
stretch of 6.2.0 stays withheld with four other arrays of its embryo loaded; arrays of the couple's
other embryo show the mother's alleles across it, which is why an array is asked only once it reads
as the same embryo. On the page a sample left with such a run withheld is read once more when the run
holds every array, so an array loaded after it counts.

Intensity, by the calibrated test: the run's mean 4.5 or more of the array's own spread below the
centre of stretches of as many markers. It settles 2 of 108 built losses, which is what a single cell
allows, and one run of 1.9 Mb in a laboratory cell at 13.6.

On the 270 rows of 6.3.0 nothing printed is gone and three runs are new: that laboratory run, and the
two pieces of a stated loss of the mother's copy that the measured father withheld, settled by another
cell. The measured father prints the mother's segment losses on 5 of 7, the rebuilt father on 5, both
parents on 7. The 2.5 Mb stated loss stays withheld: the arrays labelled as its embryo do not read
as one genome. With no parent every record is identical to 6.3.0. The validation suite is identical
to the 6.3.0 scorecard on 67 of 67 lines.

**Page faults fixed.** The segment table put every row under "Segments where the paternal genome is
missing" and quoted the window scan's threshold of 250 for all of them, so from 6.2.0 a loss of the
mother's copy found with the father loaded sat under a paternal heading beside a score of a
different scale. Each row now names what changed, with the same words as the row above the table,
and is read against the threshold of the scan that made it, 250 or 15. From 6.3.0 a run from the
likelihood scans carried its intensity change and the page showed it nowhere; it is now in the
table and beside the row, as support, not as a condition. A Run press that adds a sample reads
every sample of the run again: a sample scored by an earlier Run press was otherwise never read
with the new array, so a second array of an embryo settled nothing unless both went in before one
Run press. Since 6.0.0, with no parent loaded, the file's strip drew a parent's absence that was
never measured and the run log named the mother; neither happens now. With both parents loaded, two
rows of the list of changes that start at the same marker shared one key, so the page could draw
one and drop the other; each row now has its own.

## 6.3.0 "Double-Strand Break"

**A parent's own copy missing on a short segment is now found, and a parent rebuilt from few cells
finds what a measured one does.** The window scan needs 2,400 of a parent's homozygous markers in a
window. A father rebuilt from his pronuclei carries fewer, and against him 6.2.0 printed 10 of the 13
stated losses of the father's copy on a segment, where the measured father prints 13.

**The reading (`otherParentLoss.scanOwnCopy`).** The scoring of 6.2.0, pointed at the loaded parent's
own alleles. At markers where that parent is homozygous, is the call the opposite homozygote: with
both copies at e + d x q, fitted on the array's reference chromosomes, and with that parent's copy
gone at e + a x q, the rate the other parent's allele shows alone. Runs are scored by log-likelihood
ratio divided by the array's clustering, at the threshold of 15, from 1 Mb: a haplotype the parents
share does not make an opposite homozygote, so this direction needs no 3 Mb floor. It runs for each
loaded parent, and where the window scan already reports a segment over a run, that segment stands.

| 31 cells, printed | both parents | measured father | rebuilt father |
|---|---|---|---|
| the father's segment losses | 13 of 13 | 13 of 13 | 13 of 13 (was 10) |
| the mother's segment losses | 7 of 7 (was 5) | 4 of 7 | 5 of 7 |
| whole-chromosome losses | 102 of 150 (was 100) | 104 (was 102) | 102 (was 101) |
| stated-normal chromosomes left alone | 433 of 477 (was 446) | 436 (was 446) | 445 (was 452) |
| parent of a stated loss, right / wrong | 110 / 2 | 109 / 2 | 110 / 2 |

No segment 6.2.0 printed is gone. With both parents the mother's own alleles read the two stated
losses of her copy that no arm printed, in two cells that have lost most of their chromosomes. With
no parent and against an unrelated adult every record is identical to 6.2.0 (330 and 133 rows). The
validation suite is identical on 64 of 67 lines; the three that moved count the claims on
published-normal chromosomes, one in each arm, and are the runs of the next paragraph.

**It prints losses on chromosomes the published table states normal.** 13 with both parents, 10
against the measured father, 9 against the rebuilt one. Of the runs printed on stated-normal
chromosomes, those the window scan already gave or that a second line supports are 45 of 47, 33 of 34
and 23 of 25; support is a fall in intensity of 0.20 or more across the run, or the same stretch in
another array of the embryo. Among them: about 6 Mb at the end of chromosome 4, the father's copy, in
three cells of one embryo, intensity down 0.5 to 0.7; and 1.5 Mb at the tip of chromosome 19 in two
cells of another. Not supported: 24 Mb in one trophectoderm biopsy in every arm, 9 Mb of the mother's
copy with both parents, and 104 Mb against the rebuilt father where the window scan prints the same
stretch against the measured one. The list is in audit/truth/own-copy-segments-2026-11-15.txt.

**An extra copy is not read as a loss.** An extra copy of one parent outnumbers the other's allele,
which drops out of the calls and reads as that parent's copy missing. The first run printed three
such runs, two on chromosomes with a stated gain of the other parent; intensity rises across them by
0.24 to 0.40, which a lost copy cannot do. 6.2.0 refused a run only under a gain segment from the
intensity scan, which asks a larger rise than one extra copy gives a single cell. A run is now also
refused where its own intensity stands 0.20 or more above the rest of its chromosome, in both
directions of the scan.

**Intensity is beside a run, not a condition on it.** The rule first asked that intensity fall across
a run by the calibrated bar. Tested before any code: same-length stretches of a single cell differ
by 0.1 to 0.4 across the genome, two of the stated losses read 3.7 and 4.4 against the bar of 4.5,
and within one chromosome a long run has too few same-length stretches to quote a figure. Each run
carries its intensity change (`lrrShift`).

## 6.2.0 "Loss of Heterozygosity"

**With one parent loaded, the tool now finds a stretch missing the OTHER parent's copy.** The absence
scan reads the loaded parent's own alleles, so such a stretch read present throughout. On the 31
Table S3 cells, with the father alone, 6.1.0 printed none of the 7 stated losses of the mother's copy
on a segment; with both parents it prints 5.

**The reading (`otherParentLoss.ts`).** A marker is seen where the sample's call shows an allele the
loaded parent's copy would not give it: the allele that parent lacks where it is homozygous, a
heterozygous call where it is heterozygous. On the array's own chromosomes that carry both parents
the seen rate is fitted as b + a x q where the parent is homozygous, q the founders' frequency of the
allele it lacks, and as h where it is heterozygous. With the other parent's copy gone the rate is b.
A run of markers scores the summed log-likelihood ratio, gone against present.

Calls on amplified cells fail in clusters, and scored as independent calls a noisy array reads runs
on normal chromosomes as high as real losses on a clean one. Each array's score is divided by the
variance of its own 500-marker block sums over the binomial variance. After the division 954 readings
of stated-normal chromosomes against the father reach 8.0 and the stated losses read 27 to 525, in an
experiment run before the rule was written; the threshold is 15.

A run is reported from 3 Mb, where under 3% of the homozygous calls at the loaded parent's homozygous
markers inside it are the homozygote that parent cannot give, on a genome read as two parents', and
not where intensity reads a gain over half of it: an extra copy of the loaded parent's outnumbers the
other parent's alleles and they drop out of the calls.

| 31 cells, printed | both parents | measured father | rebuilt father |
|---|---|---|---|
| the mother's segment losses | 5 of 7 | 4 of 7 (was 0) | 5 of 7 (was 0) |
| the father's segment losses | 13 of 13 | 13 of 13 | 10 of 13 |
| whole-chromosome losses | 100 of 150 | 102 | 101 (was 100) |
| stated-normal chromosomes left alone | 446 of 477 | 446 (was 448) | 452 (was 454) |
| parent of a stated loss, right / wrong | 107 / 2 | 108 / 2 (was 104 / 2) | 106 / 2 (was 100 / 2) |

Every new call sits on a stated loss of the mother's copy or where the two-parent run prints one
from the mother's own alleles; the two stated-normal chromosomes newly called in each one-parent arm
are two of those. With both parents loaded, with no parent, and against an unrelated adult, every
record is identical to 6.1.0 (39, 330 and 133 rows). The validation suite is identical on 63 of 65
lines; the two that moved are the claims on published-normal chromosomes in the one-parent arms, 32
to 35 and 24 to 28, against 45 with both parents.

**A stated limit: under 3 Mb, with one parent and one cell.** Where both parents carry the same
haplotype the sample shows no allele the loaded parent lacks, exactly as where the other parent's
copy is gone, and nothing in one parent's alleles separates the two. Such runs reach a score of 40 on
normal chromosomes, at the lactase region, HLA and dense probe clusters. So a run of 1 to 3 Mb that
passes every other test is withheld, recorded with its place, and named in the sample's limits. The
one stated loss the measured father misses is about 2.5 Mb and scores 24; the rebuilt father reads it
at 3.3 Mb and prints it. Counting what is printed or withheld, the one-parent arms read 6 of the 7
and two parents 5: 9 runs are withheld on the 270 rows scored, the 2.5 Mb loss, three pieces of a
second stated loss that no arm prints, and one shared stretch stated normal in two cells among them. Other cells of the same embryo could tell a shared stretch from a loss, and
on two normal embryos they read as one genome; the embryo carrying this loss does not, so no rule was
built on it (audit/truth/one-parent-segments-2026-11-15.txt).

**The one-parent naming no longer contradicts a segment.** The step that names the absent parent on
a segment from one array counts opposite homozygotes at every marker where the loaded parent is
homozygous, including markers where no founder carries another allele and an opposite homozygote can
only be a miscall. On a stretch at one copy those reach 5%, over its 3% bound, and against the
measured father it named the father on all 8 new segments. A segment this scan finds is named by the
scan and is not put to that step. Found by reading the page, not the scores.

**`audit/truth/parity.py`** prints the table above from the run records, one command, and with a
suite scorecard adds the constructed gains. Two faults of the first run, a haploid product read
against a rebuild and a paternal duplication read as a maternal absence, are in the results file with
the changes that removed them.

## 6.1.0 "Identity by State"

**The parent check now reads a reconstructed parent, by the rule it reads a measured one.** A parent
rebuilt from its own haploid cells is the laboratory's usual configuration, and 6.0.0 left it
unchecked: a rebuild of the wrong adult was read as 5.54.0 read any wrong adult.

Two changes to the reading make one rule serve both. Alleles no founder holds are left out: the
adult's homozygote for one is more often a miscall than a genotype, a rebuild made from amplified
cells has many, and other amplified arrays repeat them, which admitted three noisy unrelated arrays
against one rebuild. And the heterozygote enrichment is read only where a fifth of the sample's calls
at those markers are heterozygous: against a rebuild, near-homozygous cells read an enrichment over 5
from heterozygous calls that are noise. The bars do not move.

On 825 open arrays against two fathers, each measured and rebuilt (audit/truth/
rebuilt-parent-check-2026-11-15.txt, the rule written before it was run): every true child is
carried against the measured array and against the rebuild, 78 of 78; no unrelated array is, of some
660 against each; and no array reads "carries" against one and "none" against the other. Against the
nine measured adults of 6.0.0 the same rule carries 124 of 124 true children and none of 927
unrelated pairs.

In the tool, against the rebuilt father, the 31 Table S3 cells and the 18 arrays of the laboratory's
second experiment keep the stage, zygosity, printed calls and named parents of 6.0.0, and 133
unrelated arrays against him are given no copy state and no parent. With measured parents nothing
printed moves. The suite is identical to 6.0.0 on all 65 lines (audit/validate/scorecards/6.1.0.json).

**One parent against two, as it stands.** Segment losses: 18 of 20 with both parents, 13 with the
measured father, 10 with the rebuilt one. All seven of the mother's are missed with the father alone,
which has no reading of her copy along a chromosome; a scan from the allele the father lacks was
tried and its markers are too sparse to reach a window. This is the next thing to close.

## 6.0.0 "Identity by Descent"

**The tool now asks whether the array in the parental slot is a parent before it reads an allele
against it, runs with no parent at all, and reads copy number against the chromosomes most of the
cell shares.** All three come from scoring 5.54.0 against every stated answer on disk
(audit/truth/baseline-5.54.0-2026-11-14.txt), which is new in this release and described below.

**What 5.54.0 got wrong, measured.** Against an unrelated adult the one-parent copy state reads that
adult's copy lost on every chromosome, and the stage took that for a single genome: 17 of 31
published diploid cells were staged haploid and 29 called uniparental. Against an unrelated adult of
the sample's own ancestry it read two copies instead: 517 chromosomes of 39 cells were read as
carrying a man's genome who is not their father. Nothing on the page said so in either case.

**Whose genome is this (`parentGenome.ts`).** At markers where the adult is homozygous for an allele
the founder panel holds at 0.2 or under, D is the sample's same homozygotes less its opposite ones,
over its calls. Dropout turns a child's heterozygotes into both kinds in equal numbers, so a child
reads above zero at any dropout and anyone else below it. E is the share of heterozygous calls
there over the same share where the adult is the common homozygote; a heterozygote needs both
alleles, so no dropout makes one. An array carries the adult's genome on three chromosomes clear by
D, or on E at 5 or over, or where the genome as a whole reads above zero and no chromosome reads
without it. On 825 open arrays against nine adults: 124 of 124 true children carry, and none of 927
unrelated pairs, none of 37 pairs of shared ancestry and none of 1,215 pairs with a noise array.
As a pronucleus label it agrees with the laboratory's on 32 of 36 and declines the other 4.

Where the genome is not shown, the copy states no longer reach the stage or the zygosity, no parent
is given to a chromosome by them, and the page says which of the two it is: none of the adult's
genome in the array, or not shown either way. With both parents loaded and neither genome in the
array, no parent is named on the run. A RECONSTRUCTED parent is not read yet and behaves as before.

**No parent.** With no file labelled as a parent the run reads the stage, the sex chromosomes and
copy number, and gives no chromosome a parent. Before this the run did nothing. The first version of
it had no chromosome rows at all, because rows were built from the parental markers, so a
whole-chromosome call had nowhere to stand; `classify` now adds a row for a chromosome the parent
offers nothing on.

**The intensity null (`intensityNull.majorityScale`).** The whole-chromosome null was the median and
spread of the 22 autosome medians, which holds while three or four are displaced. A cell with nine
chromosomes a copy up has two tight groups of medians, the spread spans the gap, and nothing is
called. The null is now taken inside the largest group of medians that stand within 0.20 of a
neighbour; an array with no such gap reads exactly as before. A chromosome two thirds heterozygous
has no template and is left out. A group of four or more above the majority is reported as gained
only if it carries at most 0.9 of the majority's heterozygous calls, since one step up is a third
copy over two or two copies over a majority at one. The segment scans take their baseline from the
same chromosomes: over every marker, a cell missing ten chromosomes printed eleven gained segments
on the twelve it has. On a drop-in array a gained segment is printed only where the alleles show a
normal majority.

Printed, with no parent, on the 330 open arrays with a stated answer (5.54.0's column is its code
read against an unrelated adult, since it does not run without one):

| | fresh, 5.54.0 | fresh, 6.0.0 | seen, 5.54.0 | seen, 6.0.0 |
|---|---|---|---|---|
| stated normal, left alone | 1197 of 1200 | 1197 of 1200 | 465 of 477 | 456 of 477 |
| stated whole loss, found | 13 of 50 | 31 of 50 | 10 of 150 | 25 of 150 |
| stated whole gain, found | 4 of 54 | 10 of 54 | 0 of 1 | 0 of 1 |
| cells stated aneuploid, any call | 0 of 2 | 0 of 2 | 31 of 64 | 42 of 64 |
| cells stated euploid, no call | 5 of 5 | 5 of 5 | 32 of 32 | 32 of 32 |

Of the 21 calls on chromosomes stated normal among the seen arrays, 18 are chromosomes with no
template in the array. Seven stated gains the old code printed against a stand-in are now withheld;
they are listed in audit/truth/v6-2026-11-15.txt with the reason.

**With the true parent nothing moved.** On the 31 Table S3 cells with their father: 102 of 150 whole
losses, 13 of 20 segment losses, 93 parents named of which 91 right and 2 wrong, in both versions;
one gain printed on a chromosome stated normal is gone.

**The answer key (`audit/truth`).** `build.py` joins the supplementary tables of Zuccaro 2020, Turocy
2026 and Jerabek 2026, the GEO metadata and the laboratory's sheets to the arrays: 989 arrays, 604
with a stated fact. 125 arrays are sealed by a hash of their unit's name and nothing has been run on
them; `score.py` refuses a run that contains one. `run.ts` writes what `scoreSample` reports for each
array, printed or withheld, and `score.py` scores it.

**The validation suite** (audit/validate/scorecards/6.0.0.json, against 5.54.0's): 47 of 65 lines are
identical. Constructed gains read by intensity rise from 38 to 46 of 60, and from 68 to 88 of 158 on
the held-out chromosomes; the parent is named with one rebuilt parent on 26 and 57 of them, from 24
and 52, with none wrong; claims on a chromosome published normal fall by one in each configuration.
A lost chromosome's parent is confirmed on 89, 91 and 90 with 2 wrong, as before, and stage and
zygosity are equal across configurations on 31 of 31.

**What this does not do.** One parent is still behind two in two places: segment losses, 13 of 20
against 18 of 20, and the parent of a constructed extra chromosome, 26 of 60 against 37 of 60. The
parent check does not read a reconstructed parent. How many genomes an array holds cannot be read
where it carries none of the loaded parent's genome, or where no parent is loaded, beyond what the
parent-free stage says. The results, the disagreements between arrays and published tables, and
these limits are in audit/truth/v6-2026-11-15.txt.

## 5.54.0 "Repulsion Phase"

**With one parent, the tool now says which parent gave an extra chromosome.** One parent is the
laboratory's whole configuration, and until now an extra copy seen by intensity was left without a
parent there. The one-parent copy state reads, at markers where the loaded parent is homozygous, the
share of the allele that parent lacks, without selecting on the cell's own calls, which is what
disabled the old one-parent route. An extra copy of the loaded parent's chromosome leaves the other
parent's alleles a third of the copies, not a half; an extra copy of the other's, two thirds. As a
share of the loaded parent's alleles that is 2/3 or 1/3 against 1/2. Each whole chromosome's share is
read by the same test two parents use, against the same cell's disomic chromosomes. Intensity detects
the gain and the alleles only say whose: a parent is named at three times the cell's own spread
(`ONE_PARENT_ORIENT_Z`), and never for a gain intensity has not called, since one parent's share is
too noisy to detect one alone (on half a cell's markers it put a gain on a chromosome published
normal).

Tested on extra chromosomes of known origin built on real arrays, by re-weighting five published-normal
GSE148488 cells' own allele intensities (audit/one-parent-gain-result-2026-11-14.txt, pre-registered):

| | first six chromosomes, where the bar was set | sixteen held-out chromosomes |
|---|---|---|
| gains intensity calls | 38 | 68 |
| parent named, against the rebuilt father alone | 24 | 52 |
| named wrong | 0 | 0 |
| agreeing with both measured parents | 22 of 22 | 47 of 47 |
| named on an unmodified chromosome | 0 | 0 |

The first pass, which used the two-parent bar unchanged, named 9 of 60 and failed its own bar of half;
it is reported as such. On the 31 Table S3 cells nothing but the gain rows moved, in any
configuration, and the one-parent reading names no gain's parent on a chromosome published normal,
where two parents name 3. Segmental gains are not attempted: a partial gain dilutes a whole
chromosome's share.

**A validation suite, one command.** `audit/validate/run.sh` runs, in sequence, the census against
Table S3 in all three parent configurations; metamorphic tests against the rebuilt father, where
shuffling the markers and swapping the A/B coding must change nothing and halving them must contradict
nothing; and the constructed gains, original and held out. With the laboratory series and the full
array list it adds the hold-out rebuild and the no-parent survey. `audit/validate/scorecard.py` turns
the lot into one scorecard and lists every number that moved since the previous one. On this release
against the rebuilt father, shuffling and swapping changed nothing on 31 of 31 cells, and halving
contradicted nothing; its scorecard is kept as `audit/validate/scorecards/5.54.0.json`, the baseline
the next release is diffed against.

---

## 5.53.0 "Coupling Phase"

**No array is refused for its call rate, and the alleles say how many genomes a cell carries.**
Surveyed over every array this project holds, 1,122 files and 1,001 distinct arrays
(audit/call-floor-result-2026-11-12.txt, pre-registered in audit/call-floor-preregistration.txt):

- **The stage's call-rate floor fired on none of them.** The lowest call rate is 0.421, over the 0.40
  floor. An array with no DNA does not stop calling. The seven recorded as having none call 42% to 75%
  of markers, at random, read 58% to 67% heterozygous, and were already refused as no genotype signal.
  The floor's premise, that a failed reaction drives heterozygosity toward zero and reads as one genome,
  is the opposite of what failure does on this platform. It is removed, and the information ratio now
  refuses mostly-random calls at any heterozygosity, not only over the ceiling.
- **The case it stood for exists at high call rate.** GSE148488's GSM4552364, a chaotic diploid with 15
  chromosomes carrying both parents, was staged haploid at 88% called. Where a parent is loaded,
  measured or reconstructed, the one-parent copy state now supplies the ploidy heterozygosity cannot
  (`stage.allelePloidy`). Disomic on half the chromosomes is two genomes, never haploid. One copy of
  one parent on NORMAL_MAJORITY_MIN of them is one genome, staged haploid where heterozygosity with the
  measured drop-in removed is at the haploid level, over the ceiling or under it. GSM4552364 is now a
  blastomere in every configuration, and three of GSE148488's four drop-in paternal pronuclei, diploid
  or of unknown ploidy before, are haploid.
- **Zygosity had the same fault in a second floor.** `CALL_RATE_FLOOR` withheld it below 60% called,
  which fires on 113 of the 1,001 arrays, on the strength of three pronuclei that are GSE148488's three
  heaviest drop-in products. Zygosity is now read from the alleles where they decide: one genome or two
  by the copy state; both parents' alleles, drop-in removed, on two or more autosomes. That is read from
  the opposite-homozygote reading with two parents, or from chromosomes in the disomic range
  (DISOMIC_LOW 0.343) with one. Where the heterozygous band is still read, it is withheld when measured
  drop-in reaches the band margin, since drop-in alone fills it. The call rate stands in only where no
  founder panel is loaded. Stage and zygosity are identical on all 31 Zuccaro cells between both
  parents, the measured father and the rebuilt father; three chaotic cells had read diploid with two
  parents and unknown with one.
- **With both parents, one more cell is read.** GSM4472405, a drop-in chaotic cell, had no zygosity,
  so no parent was named on it. It now gains 7 confirmed losses, 1 contradicted, and the wrong parent
  on chr4 that every one-parent configuration already reported.
- **A sample's quality table no longer says "excluded"** for a call rate under 60%; it says marginal,
  since the sample is read and what refuses it is measured directly. A parent array there still stops
  the run.

**Tested on real arrays made to fail.** 20 arrays of known ploidy were degraded over 35 conditions of
locus and allele dropout, with the no-DNA signal drawn as measured on Table S3's nullisomic
chromosomes. None reached a 40% call rate. With the father loaded, no diploid was staged haploid at any
dropout (0 of 175), and haploid recall rose from 140 to 262 of 525. Every refusal was the physical one.

Known limits. Without a parent, heterozygosity cannot tell one genome from two on heavily amplified
material: 292 of the 708 arrays staged diploid with no parent read at the haploid level once their
drop-in is removed, one of them a haploid pronucleus. With a parent loaded, as in every run of the
application, the alleles decide. At 55% locus dropout with near-total allele dropout the alleles fall
silent and 25 degraded haploid arrays still read diploid, from heterozygosity just under the ceiling.

---

## 5.52.1 "Haplotype Block"

**Withholding arrays and rebuilding from the rest found three faults in 5.52.0, and all three are
fixed.** Every product of a parent was scored against a rebuild from its siblings, every array outside
a group was judged against it, and each laboratory cell of series S23 was withheld in turn, the father
rebuilt by `om reconstruct` from the other seventeen and the cell scored against that rebuild and against
the measured sperm donor. Pre-registered in audit/withholding-preregistration.txt; scored in
audit/withholding-result-2026-11-11.txt.

**Copy number was withheld from every haploid product.** The normal-majority test counted disomic
chromosomes, and a haploid product has none: it reads one copy everywhere. It now takes the share of the
genome's commonest copy state, two copies or one copy of either parent, so a haploid reads its own
majority and a chaotic genome still reads none. No template is never a state a majority can share, so
noise still fails. The Zuccaro cells read the same as before; on S23 the copy-number scan runs again on
every pronucleus, and S23-14's chr4 loss at 0.07 to 42.0 Mb, which the laboratory's sheet records as a
segmental loss of chr4 5.8 to 38, is reported against the rebuilt father as against the measured one.

**The mask stopped at window boundaries, and a shared stretch does not.** Where a stretch every product
carries identically fills only part of a window, the window read diluted and stayed in, and a product
carrying the other haplotype read its father's allele absent there. The mask now runs on two window
grids, the second shifted half a window, and walks outward from each masked run to the second marker
where the products disagree. Each product scored against a rebuild from the others, windows where it
reads its father's allele absent over 5%:

| | no mask | 5.52.0 | now |
|---|---|---|---|
| S23, each of 6 against the other 5 | 136 | 10 | 1 |
| GSE148488, each of 8 against the other 7 | 537 | 421 | 404 |

The rest on GSE148488 are its drop-in products' own errors. Against the father's own array, the eight
pronucleus rebuild's homozygous calls where he is heterozygous fall from 2.081% to 1.997%.

**A chaotic diploid could pass as a product.** The product test read the genome as one average, and a
chromosome with no template has no allele contrast, so it reads like a product's. GSM4472405, a chaotic
cell of GSE148488 (7 chromosomes one copy, 8 no template, 5 disomic, 2 missing the father), averaged
under the bar and was admitted in 78 of 163 rebuilds. A product carries only its parent's chromosomes, so
now none of them may read in the range where a chromosome missing that parent's copy reads, from 0.675
(the 5% quantile of that range on Table S3). Over every rebuild from four to seven of the GSE148488
father's pronuclei and four or five of S23's, a withheld product's highest chromosome read at most 0.626,
and GSM4472405's at least 0.702. The rule was chosen after the first pass found the fault; its threshold
was measured before it. A share-of-chromosomes rule was tried first and dropped, since rebuild error
from four siblings put real products under the chaotic cell. A chromosome a product lacks reads no
template and does not count, and on a marker subset too sparse to read any chromosome alone the genome
reading stands.

**The last stand-in gate on a drop-in array is gone.** The detectors for events that leave copy number
unchanged were switched off on every drop-in array with no physical cause named. Each is now judged on
what drop-in does to it. Drop-in only ever adds heterozygous calls, so it can break a run of
homozygosity and never make one: those detectors run. Over the 31 Zuccaro cells, the 7 drop-in cells
gave no finding on a chromosome published normal, and the 24 others one. Triploidy reads where the B
allele frequencies band, which drop-in moves (two haploid pronuclei read diploid by their band at drop-in
of 0.30), so it is withheld there under a new physical cause, `baf-displaced`. The complex-genome count
reads copy number, so it is withheld wherever copy number is, on record; before, it was dropped silently.

**A UPD on a chromosome with one copy.** A chromosome down to one copy reads homozygous end to end. Where
copy number is read it is filtered as a loss; where copy number had no reference, the run was classed as a
disomy of one parent, which asserts two copies. On GSE148488 that put a UPD or isodisomy on 10 chromosomes
of 4 chaotic cells, every one published monosomic or deleted. Copy-neutral classes (copy-neutral LOH,
isodisomy, heterodisomy, segmental UPD) now go where copy number goes, under the same cause. This was in
5.52.0 too, since the normal-majority gate it added withholds copy number on chaotic cells.

**The noise bar means something physical.** The information ratio reads as the share of an array's
homozygous calls that are random, which a synthetic check now pins: a sample whose calls are a fraction
f random reads f. `NO_INFORMATION_MIN` was 0.60; it is 0.50, the point past which an array is more noise
than genome and every reading built on its genotypes, the drop-in correction included, reads the noise.
No decision on the laboratory's 95 arrays or the 31 Zuccaro cells moves. The one array near it, S12-56,
read 0.565 against the earlier panel and 0.608 against this one, either side of the old bar; it is now
refused against both, as about 60% random. The refusal says so in those words.

**A failed stage's refusals carry its cause.** When the stage names a physical failure, no genotype
signal or a second genome, every claim it clears is now recorded under that cause rather than as a proxy.
The call-rate floor, a declared failure and the bare heterozygosity ceiling still name none, and stay
proxies.

---

## 5.52.0 "Haplotype Block"

**One parent, rebuilt from the children, now gives what two measured parents give.** The laboratory's
material never has both parents arrayed. It has one, reconstructed from that parent's haploid products,
and until now the claims that needed two parents were simply absent there. Measured over the 31 cells of
GSE148488 with a published Zuccaro 2020 Table S3 karyotype, against both measured parents and against the
father rebuilt from his eight pronuclei alone (audit/one-parent-state-result-2026-11-11.txt):

| | two measured parents | one rebuilt father |
|---|---|---|
| stage | | identical, 31 of 31 |
| copy-number calls, made or withheld | | identical on all 15 cells carrying any |
| which parent a lost chromosome came from, confirmed | 82 | 90 |
| wrong parent | 1 | 2, the same two chromosomes every configuration gets wrong |
| any claim on a published-normal autosome | 45 | 25 |

**Which copy is gone, from one parent.** `oneParentState.ts`: at markers where the parent is homozygous,
the share of the allele the parent lacks, read once where no founder carries it (the drop-in baseline)
and once where it is common, and scaled per chromosome. A disomic chromosome reads near 0.5, one that
lost the other parent's copy near 0, one that lost this parent's near 1. Drop-in raises both readings and
cancels. With one parent it now sets `lostParent`, under the guard the two-parent reading uses. It cannot
see an extra copy: gains still need intensity.

**Copy number needs a normal majority, shown from the alleles.** Intensity is read against the array's
own per-chromosome median, which is a normal chromosome only when most are. The share of decided
autosomes the copy state reads disomic is that test, and below 0.80 copy number is withheld under
`no-intensity-reference`, with the allele claims kept. It reads 0.000 to 0.727 on the 12 cells published
chaotic and 0.909 or more on the 17 published readable and not chaotic; the two published failures read
0. Claims contradicting a published-normal autosome fall from 57 to 45 with two parents, all of it
intensity claims on chaotic cells.

**The copy-number scan no longer depends on how many parents are loaded.** It skipped chromosomes the
alleles named as missing a parent, and that name exists only with two. It scans every chromosome, and a
whole-chromosome loss it restates is reported once.

**Germline admits a product on its alleles, not its heterozygosity.** Drop-in on an amplified haploid
product raises its heterozygous calls without adding the other parent's alleles, so the ploidy gate set
such products aside. Every member of the group is now judged against a rebuild from the others, and every
other array against the group's, by the same allele share: under 0.20 is a product, over 0.75 the other
parent, between or with no allele contrast refused. The gate still decides who enters the pair table,
since a diploid there splits a group, but what it set aside comes back in here. All eight paternal
pronuclei of GSE148488 are admitted (r -0.107 to 0.012), where five were usable before. A group of four
can start a build, since four is what leave-one-out already judges a five-product group's members
against; the build itself still needs five. `om reconstruct` follows the same rule: the stage sorts
instead of refusing, `--allow-diploid` is gone, and a frequency panel is required.

**And masks the stretches it cannot see.** With n products, 2 x 0.5^n of any region where the parent is
heterozygous is carried identically by all of them, so the products agree and the rebuild calls the
parent homozygous there, wrongly, for every child at once. Before this the five-product rebuild read the
father's chr15 lost in eight normal cells. Per 5 Mb window, product disagreement over founder
heterozygosity, against the genome's median of that ratio; under 0.6 the window is masked. Against the
father's own array, the share of the rebuild's homozygous calls where he is heterozygous falls from 3.25%
(five pronuclei, unmasked) to 2.08%. The rebuild's own contamination figure, a model that treats markers
as independent, understates both by about a point.

On the laboratory's series S23, with no parent loaded, the rebuild finds six products of one parent and
eight of the other, and refuses four. Its rebuilt father matches the measured sperm donor's array, which
was not used, at 99.46%. Against the laboratory's sample sheet, all fourteen calls agree; of the four
refused, two are recorded there as having no usable DNA, and two as paternal, one from a zygote noted as
a poor egg.

**A new founder panel.** `web/public/panel/founders-gse186441.tsv.gz` holds B allele frequencies of 182
unrelated adults of GSE186441 (constitutional blood DNA, Axiom UK Biobank, after quality and duplicate
filtering): pooled frequencies only, no one's genotype. It replaces `founders.tsv.gz`, under a new name
because the CDN caches by name. Monomorphic markers, the drop-in key, are those at frequency 0 or 1 with
100 or more founders called. Its calibration, in its header, is panel = 1.040 x parents + 0.0626, fitted
over the 29 GSE148488 cells whose calls carry information (r 0.973). The panel's built-in offset on
unamplified arrays is 0.017 and 0.036 for the laboratory's two bulks and 0.020 to 0.046 for the GSE148488
donors, so the calibration carries over. On the laboratory's 95 arrays the stage is unchanged on 92. Two
drop-in-corrected cells change rung, and S12-56, whose information ratio sat 0.035 under
NO_INFORMATION_MIN, now sits 0.008 over it and is refused as `no-genotype-signal`. GEO places no
restriction on reuse; a claim on the submitter's own record was not checked.

**A reconstructed parent no longer scales the stage ceiling.** Its heterozygosity is an estimate that
moves with which products went in: 15.5% from five pronuclei, 19.3% from eight, for a man whose array
reads 16.7%. Scaling by it moved one cell's rung between one parent and two.

Known limits. Which parent lost a chromosome is claimed on published-normal chromosomes 9 times against
4 with two parents; three are on one cell at a drop-in of 0.12, just under the 0.20 bar. The mask is
measured on one father; a mother rebuilt from polar bodies is a different problem and is untested.

---

## 5.51.0 "Linkage Equilibrium"

**The heterozygosity ceiling now says which of three physical failures it found, with no parent
needed, and an array that is one genome read badly is staged instead of refused.** The laboratory's
material carries one parent, reconstructed from the children, so 5.50.0 reached none of it: its
drop-in needed two measured parents, and the information ratio is off for a reconstructed one.

**A founder panel is the parent-free answer key.** `web/public/panel/founders.tsv.gz` lists 393,204
markers where four unrelated people, the sperm donor and egg donors A, B and C of the public series
GSE148488, are all called the same homozygote. It enters the existing tallies as a pair of parents that
always agree, so drop-in and the information ratio are read against it with the same arithmetic as
against parents. The browser fetches it once and the command line reads the same file through one
parser; `--panel` points at another, such as one a laboratory builds from its own bulk arrays and keeps
private, and `--no-panel` scores without one. It holds no laboratory data. A panel carries its own
calibration in its header, since the offset is a property of who its founders are.

Validated 1:1 before anything used it, over the 31 GSE148488 cells with a published Table S3 karyotype,
each read against a panel built WITHOUT its own parents: drop-in r = 0.9983 against the two-parent
reading, panel = 0.932 x parents + 0.0424; the information ratio gives the same noise verdict on all 31.
On every haploid paternal pronucleus the panel drop-in equals the heterozygosity to within 0.011,
which is what one copy should read. The shipped panel's offset was measured on two unrelated
laboratory bulk arrays, which read 0.074 and 0.071 against it.

**Over the ceiling, three outcomes.** Calls whose information ratio against the panel is at or over
NO_INFORMATION_MIN are refused as `no-genotype-signal`. Heterozygosity still over the ceiling with the
panel drop-in removed is refused as `second-genome`. Otherwise the excess is drop-in on one genome: the
array is staged at the heterozygosity it would show at the drop-in the rungs were measured with, and
marked as drop-in corrected. Drop-in corrupts both heterozygosity and the BAF band, so a corrected
array's ploidy is `unknown`; two haploid pronuclei read their band as diploid at drop-in of 0.30 and
0.43. Nothing changes where no panel is loaded or an array is under the ceiling.

On a corrected array the allele claims are read and copy number is not. Whole-chromosome copy number,
the copy-number scan and the event list are withheld under `no-intensity-reference`: a normal majority
to normalise against has not been shown, and the localised-excess test reads 0.07 to 0.18 on every
array over the ceiling, chaotic or not, against its 0.50, so it cannot show one.

**Against a preregistration** (`audit/drop-in-stage-preregistration.txt`), census over the 31 cells,
both with two measured parents and with the father reconstructed from five of his pronuclei alone:
stage and its refusal identical in both on 31 of 31; whole-chromosome copy number identical; on the 22
arrays under the ceiling, no stage and no claim moved; two measured parents keep 82 confirmed lost
parents and no new wrong parent. With the one reconstructed father, the laboratory's configuration, 15
allele claims now stand on seven arrays that had none, 8 confirmed: among them the three hand-called
del(6q)(pat) deletions 5.42.1 recorded as lost to this refusal, and both paternal monosomy 5s. Of the 7
contradicted, 5 are on a cell published chaotic and 2 on embryo-1 biopsies where allele and intensity
agree against Table S3 on every sister, and are listed for adjudication. One prediction failed: the
drop-in pronuclei are no longer refused as not a genome, but no test here yet accepts them as haploid
products for a reconstruction.

**On the laboratory's 93 arrays,** with the shipped panel: the 67 under the ceiling are unchanged; of
the 26 it refused, 22 are refused as no-genotype-signal at information ratios of 1.04 to 1.24, and 4
are staged as one genome with drop-in of 0.19 to 0.53. One of those four reads an information ratio of
0.565, under the 0.60 cut by 0.035, and is reported as borderline rather than moved past the line
fixed in advance.

**Known and not changed here.** The copy-number scan skips a chromosome the alleles name as missing a
parent, which exists only with two measured parents, so copy-number segments can differ between one
parent and two on exactly those chromosomes; a check pins that it is the only difference. And copy
number on a drop-in array waits on a normal-majority test read from the alleles.

---

## 5.50.0 "Mismatch Repair"

**Which parent's copy is gone is now read with the array's own measured drop-in removed, and a cell
refused for drop-in keeps those calls.** This is the over-refusal the laboratory has raised
repeatedly, and it had been "fixed" about eight times, each time by confirming a threshold was right
on its own terms or by giving a refusal a better sentence. Nothing ever counted what the refusals threw
away. This release counts it first, and then changes only what the count shows is wrong.

**Every withheld claim is now a record.** Each refusal point writes the claim, the chromosome, the gate
that fired, its cause, the numbers it fired on and the value it would have reported, before it clears
anything. Causes come from a closed list of six physical failures: no template, no genotype signal, a
second genome, no intensity reference, uninformative parents, a parent not loaded. Every gate that does
not measure one of those is recorded as `proxy` with its name, so each can be scored and removed in
turn. `inferStage` names which failed branch fired. A check pins every cleared field to a record
written before it is cleared, and requires a cause and a measurement on each.

`audit/refusal-census.ts` runs the shipped `scoreSample` on all 31 GSE148488 cells with a published
Zuccaro 2020 Table S3 karyotype and both parents, and scores made and withheld claims by type and
direction against it, wrong parent apart. It found two refusals. The heterozygosity ceiling refused 9
of the 31 cells; on the five that are single genomes it withheld 13 abnormal claims the published
karyotype confirms and 96 normal ones, to stop 2 errors, while its real catches sat on the two cells
published chaotic and one near-empty array. And below it, a refusal no gate admitted to: 14
published monosomies left undecided, because a lost parent was named only under a heterozygous
fraction of 0.20, and drop-in puts heterozygous calls on a one-copy chromosome. On the 8 of those with
counts the fraction read 0.211 to 0.402, while the lost parent's allele read 0.005 to 0.095 and the
survivor's 0.57 to 0.78. The direction was never in doubt; the line was.

**Drop-in is measured on each cell.** Where both measured parents carry the same homozygote the sample
can only be that homozygote, so a heterozygous call there is drop-in (`answerKeys.ts`). It reads 0.0084
on bulk DNA, 0.018 to 0.06 on most single cells and blastomeres, 0.10 to 0.16 on some trophectoderm,
and 0.24 to 0.32 on the cells the ceiling refuses. `hetCall` removes it before applying the validated
boundaries: (fraction - d) / (1 - d), and each one-parent share over (1 - d). The shares as read stay on
the result beside the corrected ones, and the reason states the drop-in removed. On the material the
boundaries were validated on the correction is negligible.

**The heterozygosity ceiling no longer clears which-parent calls** where the information ratio against
a measured parent says the calls carry genotype information. Drop-in raises heterozygosity without
moving which parent's allele is present. A declared failure and a collapsed call rate still clear
everything, and copy number, segments and the event list stay withheld on any refused array, since
intensity is not corrected by any of this. The label on such a cell now says exactly that, rather than
telling the reader to ignore the parental calls it shows.

**Scored on the census, against a preregistration written before the code:** 82 confirmed lost parents
against 78, none lost, none changed, no new wrong parent. The two refused-cell monosomies the census
found are named, with the published parent. 2 new calls fall on chromosomes published normal, both on
trophectoderm biopsies and both with intensity in the same direction, and are listed for adjudication
in `audit/lost-parent-preregistration.txt`: on one cell the call reads a quarter of a full shift beside
a published monosomy reading the full one, and on the other intensity is flat for all eleven of its
confirmed monosomies too.

**A rule was tried first and withdrawn.** A likelihood test against a floor measured at
same-homozygote markers took confirmed calls from 78 to 20: that floor is a two-copy template's error
and a lost chromosome is one copy, and it treated chromosomes as varying only by sampling. It never
shipped. The correction that did ship was chosen after seeing that result, so its census score is not
independent validation and is stated that way; it needs confirming on material it was not designed on.

---

## 5.49.0 "Unequal Exchange"

**Segmental gains are now nominated on intensity, because the channel that finds losses cannot
find them.** `scanCopyNumber` proposes a candidate window where the array STOPPED GENOTYPING and
then asks the intensity to agree. A missing copy takes the DNA away and the array stops calling; an
extra copy leaves every marker present. Measured inside hand-called gains that scan did find, the
no-call rate runs 74% to 99% against an array baseline near 40%, which is amplification damage.
Inside the gains it never proposed, 40% to 58%, barely over that baseline, which is what a third
copy produces. Of 26 hand-called gains the no-call channel loses 8 to nomination and 0 to the
intensity gate, so no gate setting could ever have reached them.

`scanCopyGain` nominates on intensity instead: a marker counts when its log R exceeds the 0.70
quantile of that sample's OWN autosomal distribution, and the null is the median rate over its
other autosomes, the same `externalNull` the no-call arm uses. Taking the cut from the sample makes
it self-calibrating and introduces no absolute intensity threshold, which matters because a
per-chromosome cohort offset is real inside one laboratory and does not transfer between them
(correlation -0.06 on this platform) and amplification scales each cell's deviations differently.
It reaches 25 of 26 gains and 0 of 67 losses, the second by construction: a lost copy cannot read
intensity-high. `scanCopyNumber` is not modified, so the loss arm cannot move.

A region both channels see is reported once. The gain arm receives the no-call arm's segments and
drops anything reciprocally overlapping them.

**A segmental call can no longer claim less than a megabase.** `MIN_SEGMENT_MARKERS` assumes probes
are evenly spread and this platform clusters them: at mean density the marker floor spans about
8.7 Mb, and inside a cluster the same 2,400 markers fit into a tenth of one. Five such calls
appeared, three of them at the SAME chr19 locus on three unrelated arrays, which is a property of
the probe layout and not of any genome. `MIN_SEGMENT_SPAN_BP` applies to the span a call REPORTS,
which is the refined interval rather than the window searched; gating the window instead left all
five in place. The smallest hand-called region is 3.0 Mb, so 1 Mb costs no recall, and an invariant
check pins that nothing either arm reports is under the floor.

**The gain gate is no longer symmetric.** A hemizygous loss is log2(1/2) and a third copy is
log2(3/2), so a single magnitude asked 1.71x as much of a gain as of a loss and sat above the event
it existed to admit; the constructed gain controls cleared it only because the spliced donor block
read +1.60 to +1.95. Each arm is now gated at the same fraction of its own expected magnitude,
which also makes the gate independent of per-cell amplification scale, since that factor multiplies
both expectations and cancels. On this corpus it rejects nothing in either direction.

**A benchmark correction that matters more than any of the above.** The copy-number scan is
withheld when `inferStage` returns 'failed', because it normalises against the sample's own
per-chromosome median and a genome with no normal majority has none to offer. The audit harness
called the scan unconditionally, so every recall figure recorded against one laboratory's hand
calls was measured on a path this tool does not take on that material. 8 of the 21 cells carrying
hand calls stage failed, and they hold 23 of the 26 hand-called gains and 23 of the 67 losses.
Counted on what the tool actually does, gains are 1 of 26 rather than 11 and losses 32 of 67 rather
than 44; on readable material, 1 of 3 gains and 32 of 44 losses. The gains question is not
answerable on that corpus, and the disagreement is about which cells are readable.

Specificity is therefore measured against Zuccaro 2020 Table S3, which publishes a per-chromosome
karyotype for 31 arrayed cells, 477 autosomes of them read normal. Intensity nomination adds ONE
disagreement on a cell not published chaotic, against a bar of one fixed before the run. When it
does find a gain the material is intact: the four it recovered read homozygous-pole fractions of
0.715 to 0.840 where the gains the old scan found sat at a median of 0.340.

Separately recorded and NOT addressed here: 28 of the 30 baseline disagreements on that published
set are on five cells Zuccaro hand-called chaotic aneuploid, and 31 of the 34 on seven once the gain
arm runs, where this tool's 'failed' stage does not fire. (This entry first said "two cells": the
count was grouped by the karyotype text, which is spelled two ways, and not by cell.) 25 of the 34
sit on chromosomes whose foreign-allele rate at same-homozygote markers is 4.0 to 9.7 times the
cell's median, the signature of a chromosome with no template, so the tool's loss call there may be
right and the published "normal" wrong. Neither can be shown from this data.

---

## 5.48.0 "Free Recombination"

**A refusal can now say that the calls themselves carry no information, which is a different
failure from a thin array and from a contaminated one.** 5.47.0 split the refusal by what the
parents offered against what this array returned, and both branches still describe an array that
read too little. Neither reaches the array that read plenty and read it wrongly. Those arrive at
the heterozygosity ceiling, which refuses them in full and whose own wording concedes it cannot
tell a chaotic genome from two people in one well.

The statistic is an information ratio. Over markers where the sample and a reference are both
called homozygous, R is the observed rate of opposite homozygotes divided by the rate independence
predicts from the two arrays' own allele composition. Two arrays carrying real genotypes disagree
far less often than chance, so R sits well below 1 even between strangers. R at 1 is the value a
sample with no information about any genome takes by construction. A two-person mixture reads LOWER
than a single genome rather than higher, because a homozygous call in a mixture requires every
contributor to carry that allele, so the direction of the deviation says which failure it is. That
is the part the heterozygosity ceiling cannot do, and it is why the reason is worth stating.

`MAX_HET_BAF_SD` is not that statistic and the measurement says so. Across 112 Axiom arrays the 25
with no information read a heterozygous-BAF spread of 0.158 to 0.168 while informative amplified
arrays read 0.173 to 0.345. The ranges do not overlap and the FAILURES ARE THE LOWER GROUP, so any
upper threshold on that spread refuses good single cells and passes every failed array.

Measured over 112 Axiom arrays at 825,656 markers, each scored only against reference arrays from
a different laboratory prefix. 73 read informative, 14 unresolved, 25 carry no information. Sorted,
R steps 0.381, 0.591, 0.701, 0.966, and the 25 above that gap run 0.966 to 1.135. Of the 31 arrays
over the heterozygosity ceiling, 25 carry no genotype information and 6 still do, at R from 0.222
to 0.591; the previous reason described those 6 no better than the other 25.

**One pre-registered prediction failed and only the half that survived ships.** The prediction was
that at most 2% of arrays would land between the two cuts, all of them under a 0.50 call rate. 14
of 112 landed there, 12.5%, at call rates to 0.947. The cause is the reference: the method wants
unrelated BULK arrays and this corpus holds none, so every reference is a single cell carrying its
own errors, which lifts R for every sample. It does not touch the upper cut, where the gap is 0.21
wide. So the no-information branch ships and `INFORMATIVE_MAX` does not fire: R below 0.30 is not
reported as a positive statement of array quality until bulk references exist. The failure is
recorded in audit/noise-information-ratio-2026-11-08.txt rather than resolved by moving the bar.

**A shipped sentence that was false is gone.** `whyNotInformative` told the reader that a rerun is
what fixes a whole-array failure. Across 29 groups of replicate arrays in public data on this
platform, not one group straddled these gates, and in one group the second run reproduced all 8
collapsed chromosomes of the first. The limit is the amplified material, not the hybridisation, so
the wording now says the array as a whole failed, that this is the array and not the chromosome,
and that running the same product again is unlikely to change it.

**Nothing is reclassified.** The branch writes to `result.limits` only. No predicate that decides
whether a call is made is touched, no chromosome moves between refused and called, and no array
changes stage. A check reads the shipped source and fails if that block ever writes anything other
than a reason, which is the same pin 5.47.0 took for its offered-count split.

---

## 5.47.0 "Obligate Crossover"

**A refusal now says whether the array failed or the chromosome had nothing to read.** Both came
back as a thin-markers or thin-call-rate sentence, and they call for opposite responses: one is
fixed by rerunning the array and the other is fixed by nothing, because it is a property of the
parents' genotypes or of that one chromosome. A reader could not tell which they had.

Two separate splits, because the refusal has two branches.

On the MARKER-COUNT branch the question is what the parents offered. `HetTally.offered` is the
number of markers the parents make informative on a chromosome, counted before this sample's own
calls are looked at, so it is an upper bound on what any array could return there. Under the floor,
no array can do better and the refusal says so. Over it, with the sample returning far less, the
array is what failed. The count changes no verdict: whether a call is made is still decided by what
the sample returned, and a check pins that at every boundary.

On the CALL-RATE branch the question is what the rest of the array managed, and this is the branch
that fires in practice: 200 informative markers is a low floor against the ten thousand or so a
chromosome offers, so a sample has to lose nearly everything before the marker count is what stops
the call. A chromosome genotyped at 17% on an array that reached 95% is a failure confined to that
chromosome. The same 17% on an array that reached 22% is the array. The comparison is against the
array's own rate rather than a fixed threshold, because array chemistry varies between runs.

**A chromosome the array failed on no longer disappears.** `chroms` excludes any chromosome under
200 informative markers, and it should: a rate taken from forty markers is not a measurement and
would widen every null the other chromosomes are read against. But the chromosome was leaving the
REPORT along with the measurement. An autosome the array failed to genotype produced no row, no
call and no reason anywhere, so a panel missing a chromosome looked exactly like a panel on which
that chromosome was fine. This was the one case the previous release's reasons never reached, and it
is the case that matters most, because a failed array is what produces it.

`ParentageResult.unmeasured` carries those chromosomes with the same reasons. The web panel shows
them as a "not measured" badge whose tooltip gives the reason per chromosome, and the unclear table
labels them NOT MEASURED. On a synthetic array handed back with a fiftieth of one chromosome's
markers, the refusal names the array and states both counts; on the same array untouched, nothing
is reported unmeasured.

**chrX is no longer blamed on the parents.** The opposite-homozygote channel counts autosomes only,
so the offered count for a sex chromosome is zero by construction. Read through the new wording that
became "the parents are opposite homozygotes at only 0 sites on this chromosome", which states as a
fact about the family something that is a fact about which channel ran. Every withheld chrX in the
laboratory and PCSK9 series carried it. A sex chromosome now says the channel does not apply to it
and names the one that does.

Measured over 459 arrays in seven corpora. 3,065 chromosomes were withheld and every one states a
reason, as in 5.46.0; what changed is which reason. 2,469 of them are the collapsed-call-rate
refusal, and that is the split that matters: 2,398 name the array and 71 name the chromosome alone.
596 are sex chromosomes, which previously read as the parents offering nothing and now say the
channel does not apply. A further 42 chromosomes had produced no row at all, in two of the seven
corpora; they now say the parents offered markers this array did not read. Every stated call rate
was re-derived from the array it describes and none disagreed, and no array changed stage.

The marker-count split did not fire once: no autosome in any of the 459 reached the floor on the
offered count. 200 informative markers is low against the ten thousand or so a chromosome offers,
so a sample reaches the call-rate refusal long before it reaches that one. The branch is kept and
checked because it is the honest answer where it applies, not because these corpora needed it.

---

## 5.46.0 "Euploidy"

**A withheld call now says why it was withheld.** A chromosome whose markers or call rate were too
thin simply carried no contribution, and nothing anywhere recorded the reason. On a real run that is
the commonest result a reader cannot interpret. `whyNotInformative` now returns the reason in words
and `ChromResult.contributionWithheld` carries it. The explanation lives beside the predicate it
mirrors, and a check pins them to each other at every boundary so the two cannot drift into printing
a reason for a call that was made, or none for one refused.

Measured over 12 cells of the public corpus: 232 chromosomes carried a call and 50 were withheld, 32
of them for a call rate under the floor and 18 for too few informative markers. All 50 now state
which, where previously all 50 stated nothing.

**A diploid cell now says it is diploid.** The stage axis names the MATERIAL an array came from:
blastomere, trophectoderm, bulk, single-cell. It never named how many genomes were present, so a
diploid cell was only ever described as a trophectoderm. `StageCall.ploidy` reports that separately,
as haploid, diploid, not one genome, or unknown. Every branch of `inferStage` already distinguished
these to reach its own answer; none of them said so.

Nothing is reclassified by this. The same arrays reach the same stages, and the ploidy word states
what the existing branch had already concluded. A first polar body still stages haploid and now also
reads haploid in ploidy, which is the case most likely to look wrong and is not: a dyad is one
genome however heterozygous it reads.

---

## 5.45.6 "Heterodisomy"

**Linkage tried, and imperfect phasing is worse than none.** Every earlier configuration treats each
marker on its own and pays a mixture penalty: the rival hypothesis is that the missing parent is
heterozygous, which marker by marker sums over which embryos inherited which of her two haplotypes,
giving a per-embryo likelihood ratio of 1.891 where the ratio against a parent carrying none of the
allele is 17.2. She has only two haplotypes, so the split of embryos between them is a property of a
region and estimable from every marker in it.

The affinity that carries phase is co-heterozygosity, not agreement. Two embryos sharing a maternal
haplotype both read heterozygous at 0.1299 and across haplotypes at 0.0075, a 17-fold separation.
Overall agreement runs the other way, because at a heterozygous rate of 0.36 the both-homozygous
case dominates and opposite-haplotype pairs agree more often, 0.64 against 0.54, so seeding on least
agreement picks the wrong pair.

The split works and the method still gets worse: 9.82-fold separation of the 17 available, and
precision 0.6084 against 0.7006 unphased. Back-solving the rates, a third of the richer side belongs
on the other side. One cause was a bug of mine, two seeds on one side against one on the other so
the larger side won every tie; fixing it moved separation from 9.40 to 9.82 and precision not at all.

The finding is that imperfect phasing is actively harmful. A misassigned embryo that did inherit the
allele reads heterozygous on the side that should be reading drop-in, which is indistinguishable
from the parent being homozygous for it, so split error manufactures the signal the test looks for.
The phased estimator is overconfident in proportion to its split error while the unphased mixture is
merely weak.

Twelve configurations are now recorded, and the root is traced end to end: a blastomere call rate of
0.41 means a pair of embryos is jointly called at 0.17 of markers, about 18 joint observations per
window, co-heterozygosity counts of 2.3 against 0.14 that overlap, a third of one side misassigned.
The two requirements are exact and no public set meets both: about thirty embryos calling at each
marker from one couple, and a call rate at or above 0.6 so phasing can find the split. GSE60909 has
the embryos at a call rate of 0.23 to 0.55; GSE148488 has the call rate at six embryos. Each dataset
holds one half.

Audit only. No shipped code changed.

---

## 5.45.5 "Heterodisomy"

**Better public material found and run, three model errors fixed, and the reconstruction's
requirement now derived rather than guessed.** GSE148488 holds one usable family with six embryos.
GSE60909 arrays both parents of a couple alongside blastomeres of fourteen embryos over two IVF
cycles, mostly one blastomere each, with eleven further families carrying both parents and
blastomeres for calibration.

The Mendelian anchor holds on it: a blastomere reads heterozygous at 0.3057 where the missing parent
is homozygous for the allele the known parent lacks, 0.1362 where she is heterozygous and 0.0157
where she carries none, a ratio of 2.24 against Mendel's 2.0. The call rate also differs by class,
0.339 against 0.562, which no earlier round accounted for.

Three errors, each measured on the other eleven families and none on the family being reconstructed.
Drop-in was assumed at 0.0435 from bulk Axiom arrays and is 0.02087 here over 3,995,030
observations. The per-cell rates were derived from a dropout parameter inferred from a blastomere's
own heterozygosity, and measured directly over 5,651,612 observations the real dropout is near 0.69
rather than the 0.474 inferred. Drop-in is per probe: 7,092 of 167,680 probes read 15 percent or
more heterozygous, and a per-probe rate shrunk toward the global one lifts precision from 0.6438 to
0.7006.

Ten configurations are now recorded and the best is 0.7006 against a pre-registered 0.95. The
requirement follows from the measured rates. The hypothesis that competes is not that she carries
none of the allele but that she is heterozygous, a mixture in which each embryo independently
inherits or does not, so the per-embryo ratio is 1.891 and not 17.2. Comparing against the wrong
rival predicted 580 markers per chromosome where the measurement gives 10, which is how it was
caught. Thirty calling embryos clears both bars at 250 markers per chromosome, and at this
material's call rate of 0.41 that is about seventy-five embryos arrayed, or about fifty at the call
rates of GSE148488. The largest single-couple set in GEO is fourteen.

Audit only. No shipped code changed.

---

## 5.45.4 "Heterodisomy"

**The probe filter that would close the reconstruction's gap needs material this corpus does not
have.** The residual error is correlated drop-in, which belongs to the probe, so the bad probes
should be identifiable from another family: where both of its parents are homozygous for the same
allele their child cannot be heterozygous, and every heterozygous call there is artefact.

The corpus holds exactly one other family with an unambiguous single mother, and the estimate it
gives is 0.25154 over 8,000,684 such observations, with 57.68 percent of probes reading 20 percent or
more heterozygous. That is not a probe artefact rate; it is the reference being wrong. Those 20
arrays include gynogenetic, androgenetic, chaotic and two-person samples, whose genotypes bear no
fixed relation to the parents assigned to them, so the markers counted as impossible are not. Applied
anyway the filter trades yield for precision without clearing both bars: 0.8000 on 25 markers, and
1.0000 on ten markers spread over ten autosomes, which is one per chromosome and not a reference.

That closes the reconstruction with eight configurations and three mechanisms recorded: six embryos
rather than thirty arrays, correlated drop-in within an embryo collapsing the realized likelihood
ratio from 64 to 3.7, and the artefact reference needed to fix the second being unavailable. What a
laboratory would need is now three requirements with numbers attached rather than a guess: nine or
more independent embryos from one couple counted as embryos, a per-probe drop-in estimate from
arrays confirmed biparental, and the marker's own allele frequency, which is the one ingredient
already in hand and which raises the bound from 0.7636 to 0.9716 at six embryos.

Audit only. No shipped code changed.

---

## 5.45.3 "Heterodisomy"

**The parent reconstruction reaches 0.7107 and no further, and both mechanisms that bound it are
now measured.** Conditioning on each marker's own allele frequency, estimated from ten unrelated
donor arrays with the family's own two held out, improves precision exactly as the prior argument
says it should: 0.6017 at a minimum frequency of 0.10, rising to 0.6611 at 0.45. Combined with the
per-embryo likelihood it reaches 0.7107, against a pre-registered criterion of 0.95 and at a yield
of 58 markers per chromosome where the channel refuses below 200. Seven configurations have now been
measured and recorded.

The first bound is that six embryos carry six independent transmissions, so the likelihood ratio at
an all-heterozygous reading is 2^6. Nine embryos are needed for 0.95, and the corpus holds one
usable family with six.

The second bound is tighter and is why conditioning on the prior does not close the gap. At a
minimum allele frequency of 0.40 the prior odds are 1.87 to 1 and the ratio should be 64, which
would leave 2.9 percent of asserted markers on a heterozygous parent. The measurement finds 32.9
percent, so the realized ratio is 3.7. An embryo that inherited nothing looks as though it did
whenever drop-in reads heterozygous across its cells, and drop-in belongs to the marker rather than
the cell. The hard vote makes this worst for a large embryo: "any cell reads heterozygous" has a
ten-cell embryo voting yes with probability 0.36 having inherited nothing. The per-embryo likelihood
recovers part of that and stops, because its own assumption that an embryo's cells are independent
given its genotype is the one the correlation violates.

What a laboratory would need is therefore two numbers rather than one: nine or more independent
embryos from a single couple, and a per-probe drop-in estimate. Below that the one-array naming
shipped in 5.45.0 is the better route and it works.

Audit only. No shipped code changed.

---

## 5.45.2 "Heterodisomy"

**Reconstructing a missing parent needs independent EMBRYOS, not arrays, and nine of them.** 5.45.1
pinned that a parent asserted only heterozygous contributes nothing to the two-parent tally, which
is defined on opposite homozygotes. That objection names the fix rather than closing the question:
the siblings prove more than heterozygosity. At a marker where the known parent is AA, a missing
parent who is BB sends the other allele to every child, one who is AB to half, and one who is AA to
none, so the vote fraction separates her three genotypes and BB is the genotype the tally consumes.

Built and measured against a held-out maternal array. Voting by array, precision was 0.2038 and it
FELL as the threshold rose, reaching 0.0656 at unanimity. A model running backwards has the wrong
sample size: those 30 arrays are 8, 7, 10, 2, 1 and 2 cells of six embryos, and cells of one embryo
carry the same genome, so unanimity across 30 arrays is unanimity across six transmissions. Voting
by embryo instead, precision runs the right way, 0.1039 to 0.4985. Replacing the vote with a
per-embryo likelihood gives 0.4805 at a median of 279 markers per chromosome.

This is also why the het-only rebuild read 0.627: its threshold was derived from a sample size of 30
when the effective one was six.

The ceiling is arithmetic. At this panel's heterozygosity the prior odds at a known-parent-homozygous
marker are 19.8 to 1 against the wanted genotype, and unanimity across n embryos cuts them by
0.5^n: 0.7636 at six embryos, 0.9282 at eight, 0.9627 at nine. Nine are needed for 0.95. The public
corpus holds exactly one family with a single unambiguous mother and more than one embryo, and it
has six. The measured 0.4805 falls below even the six-embryo ceiling, by the mechanism measured
earlier: drop-in belongs to the marker, so a bad probe reads heterozygous in every cell of every
embryo, which both the vote and the likelihood assume cannot happen.

So the reconstruction is built in the form that could work, and its requirement is stated as a
number a laboratory can act on rather than as a guess. No material available here meets it.

Audit only. No shipped code changed.

---

## 5.45.1 "Heterodisomy"

**Why a heterozygosity-only reconstruction of a missing parent cannot feed the two-parent channel,
pinned as a check.** The two-parent tally is defined on opposite homozygotes: one parent AA and the
other BB. A reconstruction built from diploid siblings can only assert that the missing parent is
heterozygous, because an embryo reading AB at a father-AA marker proves she carries B while AA
proves nothing. An AB assertion is never an opposite homozygote with anything, so such a reference
contributes zero informative markers to the channel it was built to supply. That is now asserted
over every genotype combination, alongside a positive case showing the tally does count a real
opposite homozygote.

This is separate from, and prior to, the 0.627 precision recorded in 5.44.3 and 5.44.4. The
reconstruction's problem is not only that it is imprecise but that its output is the wrong kind of
reference. With the one-array naming shipped in 5.45.0 the work it was meant to make possible is
done another way.

Audit and checks only. No shipped code changed.

---

## 5.45.0 "Heterodisomy"

**With one parent array the absent parent is now named.** Until this release a run holding a single
parent raised the row and withheld the parent, because the only statistic consulted was
heterozygosity that is missing, and missing heterozygosity is what dropout produces. Two statistics
computed inside the region settle it without the second array. Markers where the loaded parent is
heterozygous say whether one contribution is present or two. Markers where that parent is
homozygous say whether the copy that remains is theirs: at a father-AA marker a sample reads BB
only if his copy is absent, since he cannot transmit B.

  contributions   loaded parent's copy   result
  two             either                 nothing is named
  one             present                the unloaded parent's copy is gone
  one             absent                 the loaded parent's own copy is gone

Measured against the published karyotype with only the father loaded. Over 89 hand-called
whole-chromosome losses carrying a parent label, 79 named correctly and 1 wrongly. Over all 22
hand-called deletions with a parent label, resolved to coordinates through the cytoband track, 15
named correctly and 0 wrongly. Of 486 chromosomes the table reads as normal, 3 are named. End to
end through the shipped pipeline on 24 cells, 53 named correctly and 1 wrongly, where before this
release it named none of them.

The boundary on the opposite-homozygote rate is not a separating gap and is not presented as one.
The medians are 0.57 percent where the loaded copy is present with the other parent gone, 2.46
percent where the chromosome is normal, and 11.57 percent where the loaded copy is absent, and the
ranges overlap. Sweeping the boundary from 1.5 to 6.0 percent leaves the result identical at 79
right, 1 wrong and 3 false, so the choice is not carrying the answer; 8 percent and above degrade
it. The overlap comes from one cell reading 0.63 to 0.68 heterozygous on both marker classes across
every autosome, which is two people or a contaminated reaction, and the first statistic reads two
contributions on all of it so the rule declines to name it.

**The blindness recorded in 5.44.4 fails closed here, which is why this wiring works where the
substitution did not.** A genome carrying two haplotypes of one parent reads two contributions and
a present copy, so it lands on the first row of the table and nothing is named. 5.44.3 tried to
replace the sample-level call with the parent-heterozygous class and broke two self-checks; this
adds a naming layer on regions another detector raised and leaves every existing call alone.
`crossSurface.check.ts`, which the substitution could not pass, passes unchanged.

`scoreSample.check.ts` asserted that a one-array row must NOT carry a parent. That encoded the
limitation this release closes rather than a requirement, so it now asserts the measured direction
instead, and the new assertion was confirmed to fail when the direction is flipped. Rows carry
`oneArrayNamed` so a reader can tell a one-array name from a Mendelian call made against both
parents, and the stated reason carries both marker counts and both rates.

**What this does not do.** It names a parent on a region something else raised. On the same 24 cells
74 hand-called labelled losses have no row raised at all, which is the event detector's coverage and
is unchanged by this release.

---

## 5.44.5 "Achiasmate"

The informative floor's control, and a correction to the reason it was changed.

**The reason given for replacing the median-autosome floor was wrong.** 5.44.0 replaced a floor
measured against a fraction of the sample's own median autosome, on the grounds that it had refused
a chr22 carrying 17 percent of that median and chr22 is simply a small chromosome. That chromosome's
own call rate is 0.354, so it is genuinely collapsed and the shipped rule refuses it too. The
replacement was right for a different reason, now measured over 682 chromosomes of 31 samples: the
discarded rule measures a sample against itself, so a sample whose every chromosome has collapsed
has an equally collapsed median and every chromosome clears the fraction. One cell carries ten
autosomes at call rates of 0.564 to 0.593 and the discarded rule passes all ten. The shipped rule
refuses 63 chromosomes, none with a call rate at or above 0.60, and catches 62 collapsed
chromosomes the discarded rule passes, down to a call rate of 0.214.

**The laboratory series' chromosome set is unchanged by that floor.** Since the floor moved, the
set had to be derived again under the shipped rule rather than the absolute floor alone: 154 of 154
chromosomes pass both, nothing is dropped by the call-rate condition, and 111 of 154 at 72.1 percent
reproduces exactly. The parent-heterozygous class gives 90 of 154 at 58.4 percent on the same
chromosomes, which is the same direction as the blindness recorded in 5.44.4.

Audit and documentation only. No shipped code changed and no emitted call moves.

---

## 5.44.4 "Achiasmate"

Two negative results, both measured on real arrays, both pinned so they cannot be re-attempted by
accident.

**The parent-heterozygous one-parent call stays out of the verdict, and now there is a measurement
saying why.** 5.44.2 found that class scores better on the published karyotype, 0.9667 against
0.9068, and 5.44.3 shipped it unwired because substituting it broke two self-checks. The open
question was whether those checks encoded a real requirement. They did. A sample carrying two
haplotypes of ONE parent is heterozygous wherever a crossover separated them, so it reads high on
this class while no second parent contributed anything. On real arrays of a series with a genotyped
egg donor and no father, the two samples carrying her genome alone read 0.3408 and 0.3734 against
0.3974 for the biparental sample in the same series: under 0.03 of separation, so no boundary
divides them. The shipped call gets one of those right and declines the other; the replacement calls
both biparental, asserting a paternal contribution that does not exist. The better karyotype score
comes from that corpus's one-contribution cases being monosomies, where a single haplotype reads low
in both classes. `obligateHet.check.ts` now pins the overlap, so the substitution cannot be made
without the check refusing.

**The het-only parent rebuild cannot reach useful precision on this material, by any vote rule.**
5.44.3 recorded 0.627 precision against a modelled 0.992 and diagnosed the cause: drop-in is a
property of the marker rather than of the embryo, so a bad probe collects a vote from every sample
and the observed count flattens where independence predicts a fall of nine orders of magnitude. The
fix that follows from that diagnosis is a two-sided window, since a truly heterozygous mother
transmits a given allele to about half her children and so cannot approach a unanimous vote. At
thirty children and a dropout of 0.144 the vote is Binomial(30, 0.428) and an upper bound of 21
discards 0.0695 percent of true markers. It buys 0.0018 of precision, 0.6271 to 0.6289. Sweeping the
bound across its whole range tops out at 0.6823 precision for 0.2928 completeness, at a setting far
tighter than Mendel licenses. The false assertions are spread across the vote range rather than
concentrated at unanimity, in the same mid-range bins where a true maternal heterozygote sits, so
the vote count carries no information that separates them. The formulation is sound and the limit is
the material.

Neither of these changes a single call the tool emits. The reason they are written down at this
length is that both were close calls with a plausible wrong answer on the other side of them.

---

## 5.44.3 "Achiasmate"

**The reconstruction machinery is verified against a measured parent, and the better marker class
is implemented and tested without being wired into a verdict.** No behaviour changes.

**The parent reconstruction, run where five or more products exist.** Earlier rounds closed this on
`om reconstruct` refusing the laboratory's material, which is a fact about the material rather than
about the method. Run on seven maternal pronuclei of one egg donor who is herself arrayed:

| | opposite-homozygote rate | the shipped caller's reading |
|---|---|---|
| the rebuild against her own measured array | **0.0024** over 506,858 markers | this parent only, a duplicate or a haploid product |
| a held-out product against a rebuild from the other six | **0.0071** over 469,951 | her product, staged haploid |
| a paternal pronucleus against her rebuild | **0.1117** over 466,384 | **unrelated** |

Sixteenfold between a true product and a non-product. The rebuild retains 533,823 markers at a
parent heterozygosity of 16.47 percent against this platform's 16.8 percent bulk diploid rate, with
contamination at 0.723 percent. Dropping to six products raised that to 1.619, which is the
direction the floor predicts.

**The marker class the one-parent channel discards is implemented as `hetCallOneParent`, with its
measurement in the docstring and eight assertions on it.** Over 1,021 chromosome-observations
against the authors' published karyotype, the same two-hypothesis rule on both classes:

| class | one contribution | two contributions | overall |
|---|---|---|---|
| parent-homozygous | 0.490 | 0.953 | 0.9068 |
| parent-heterozygous | **0.777** | **0.988** | **0.9667** |

**It is not wired into the verdict, and the attempt is recorded.** Substituting it changed calls on
the synthetic fixtures in ways two other self-checks depend on: `scoreSample.check.ts` lost a row a
single-parent run must produce, and `crossSurface.check.ts` lost the parent on both events of a
synthetic gynogenetic array. Falling back to the older class where the new one refuses did not fix
it, so the new call changes verdicts rather than merely declining more often. The consumers need
tracing before it can replace anything, and the two checks that caught it are the reason the
attempt was reverted rather than shipped.

**And the floor from 5.44.0 cost nothing measurable.** Its control had failed, with 63 of 682 public
chromosomes losing their contribution call, so every scored figure was re-measured:

```
detection, deletion-bearing     15 of 22   unchanged   paternal 10 of 14, maternal 5 of 8
attribution, the run channel    15 of 15   unchanged
attribution, the window share   11 of 11   unchanged
copy-number segments on an admitted cell   0   unchanged
```

Nothing scored moved. The refusals cost no detection and no attribution, which is what a gate
refusing unmeasured chromosomes should do.

---

## 5.44.2 "Achiasmate"

**Two findings, one of which reverses a conclusion this project published yesterday.** Seven
predictions fixed in `audit/arm-b-and-rebuild-preregistration.txt`. No behaviour changes; both are
records of what was measured.

**The marker class the one-parent caller discards is substantially better, and 5.44.0 said it was
not.** Same two-hypothesis rule applied to both classes, posterior 0.95, scored per chromosome
against the published karyotype with each parent loaded in turn, 1,021 observations per class:

| class | one contribution | two contributions | overall | answered |
|---|---|---|---|---|
| parent-homozygous, shipped | 50 of 102, **0.4902** | 874 of 917, 0.9531 | 0.9068 | 99.8% |
| parent-heterozygous, excluded | 80 of 103, **0.7767** | 907 of 918, 0.9880 | **0.9667** | 100.0% |

Better on both truth classes. The weak arm goes from 0.49 to 0.78, and the false calls on
chromosomes the hand reads as normal fall from 43 in 918 to 11 in 918. Against this directory's
objective of detections minus twice the false calls at k = 2, the excluded class scores 965 against
838 and answers more chromosomes, so it clears the two-term bar on both arms. It is the first
statistic here to do so.

5.44.0 concluded the opposite. It measured the raw rate distributions, found they overlap, and
closed the question. A likelihood ratio over the same overlapping distributions does far better,
because it uses the marker count as well as the rate. **Measuring a separation is not scoring a
caller**, and only the second answers the question that was asked. Not shipped here: using this
class means replacing a two-boundary rule with a likelihood ratio on a shipped verdict, and that
takes its own pre-registration.

**And the het-only parent rebuild is built, validated on a family where the mother is arrayed, and
does not work.** 30 samples over 6 embryos, one father, derived k = 6:

```
modelled precision     0.9920      MEASURED  0.6271   over 103,188 asserted markers
modelled completeness  0.9977      MEASURED  0.3839   of 168,540 true het markers
```

The formulation is sound. Leaving each embryo out in turn gives 0.6024 to 0.6344 against an all-in
0.6271, so the hold-out works and no sibling leakage inflates it. And precision does not fall as
samples enter, 0.5454 at four against 0.6271 at thirty, so the one-sided rule does avoid the
majority-vote collapse it was designed against.

**The precision model is wrong because drop-in is a property of the marker, not of the embryo.** At
father-homozygous markers where the mother is truly homozygous, against what independent drop-in
predicts:

| votes of 30 | observed | expected | ratio |
|---|---|---|---|
| 6 | 5,384 | 496 | 11 |
| 10 | 2,645 | 0.11 | 2.5e4 |
| 14 | 2,654 | 2.2e-6 | **1.2e9** |

The count flattens at roughly 2,650 markers from ten votes through fourteen where independence
predicts a nine-order fall. A bad probe collects a vote from every sample, so no vote threshold can
suppress what every sample agrees on. An external review's own caveat named this mechanism and said
it was unmeasured for the diploid case. It is measured now.

Part of the 37 percent may be the reference rather than the rebuild: a marker where fourteen of
thirty children read heterozygous and the mother reads homozygous is more likely her call being
wrong. That accounts for the flat tail and not the mid-range, where six to nine votes contribute
14,862 against 584 expected.

---

## 5.44.1 "Achiasmate"

**The identifier gate read the working tree, so a file staged after it ran was never checked, and
one got through.** A laboratory barcode in an audit script added in 5.44.0 passed the check,
committed, and pushed. The gate fired on the next run, at deploy time, which is after the push.

`git grep` without a revision searches the working tree. The gate now reads `--cached`, which is
what is staged and therefore what is about to be committed, and the tracked-array check reads the
index too. Verified by staging a file carrying a barcode and watching the gate refuse it.

The barcode is redacted from that script and from every other file added in this round. The gate's
own comment says why this class of failure is unrecoverable, and it is: the commit is in a public
repository's history, and rewriting history does not un-publish. It is recorded here instead.

No behaviour changes in the tool.

---

## 5.44.0 "Achiasmate"

**A chromosome that was barely genotyped no longer reports a parental-contribution call.** Four
predictions fixed in `audit/marker-class-preregistration.txt`; three failed and the fourth
reproduced an external review's figures to four decimals. The control failed too and is recorded.

The defect: one chromosome of a laboratory series was called at **2,034 of the 11,655 markers** the
array holds for it, a call rate of 0.175, and reported **55.1 percent** heterozygous where its seven
siblings read 0.07. It carries 1,605 informative markers, so it clears the absolute floor of 200
comfortably, and its informative share of called markers is 0.789, which is the series median.
Nothing about the count is unusual. The chromosome was not measured.

The denominator took two attempts, and the first was wrong. A fraction of the sample's median
autosome refuses chr22 of a public cell for carrying 17 percent of what the median autosome carries,
and chr22 is simply a small chromosome: a count compared across chromosomes of different sizes
cannot work. The chromosome's own call rate separates it with nothing at all between 0.175 and
0.813, and `CALL_COLLAPSE = 0.60` already existed in `parentage.ts` for the same question, so this
adds no constant.

**The control failed.** The pre-registration said the public corpus would be unaffected. 63 of 682
chromosomes lose their contribution call. Every one sits at a chromosome call rate of 0.30 to 0.58,
below the 0.60 the project already calls collapsed, and the cells are the degraded ones: two are
refused at the genome level already, and on the one accepted chaotic cell the refused chromosomes
are chr16, chr17 and chr20, three of the four that produced self-contradictory contested segments.

**The marker-class claim did not reproduce.** The review argued the one-parent caller discards the
class that carries the signal, and measured a clean separation on 175 chromosome-observations with
truth labels it assigned itself. On 1,063 observations against the authors' published karyotype both
classes overlap:

| class | one contribution | two contributions | |
|---|---|---|---|
| parent-homozygous, shipped | median 0.0789, max 0.4606 | median 0.1141, min 0.0604 | overlaps |
| parent-heterozygous, excluded | median 0.1488, max 0.4320 | median 0.3352, min 0.1334 | overlaps |

The excluded class separates better, a ratio of medians of 2.25 against 1.45, which is the direction
its mechanism predicts. Neither gives a boundary. Its figure of 111 of 154 reproduces exactly on the
laboratory series, and it is the correct answer rather than a defect: those seven samples read
heterozygosity of 0.040 to 0.064, so they are single pronuclei, and a haploid product's chromosomes
are uniparental.

**And the reconstruction plan for the laboratory's own material is closed by its own grouping.**
`om reconstruct` refuses both experiments, and the refusal is the finding. The products that carry a
genome other than the measured parent's split into three groups of 4, 2 and 1 where the pairs file
records one parent, which confirms independently that several donors are present. The other
experiment's four products group together with a fifth alone.

So **both experiments are exactly one haploid product short of the floor of five.** That is a
specific request to the laboratory rather than a change to the software, and it is the most useful
thing this round produced.

---

## 5.43.2 "Asynapsis"

**The two segment statistics fail on different events, and together they reach 18 of 22.** Three
predictions fixed in `audit/opposite-hom-floor-preregistration.txt`, all three failed on the first
run because of a defect in my measurement, and the corrected run does not meet the bar either, for
a reason that was in the bar when I wrote it. No behaviour changes.

**A correction to 5.43.1 first.** It said the opposite-homozygote set carries the events the diluted
set cannot, and supported that by putting 245 markers at a likelihood ratio of 514. The null in
that arithmetic was 0.021, which is the intact rate on the **one-parent-homozygous** set. On the
opposite-homozygote set a marker is obligate heterozygous, so a single allele dropping out reads as
absence, and this project's own calibration has intact chromosomes reaching 0.627. The derived
floor therefore spans about 200 markers to 9,500 depending on the cell, not a single figure.

**The first run failed because the statistic was applied at the wrong scale.** The survivor share is
a whole-chromosome quantity and I scored segmental events with it. A `del 12p (pat)` covers 27
percent of chr12, so the chromosome-wide share stays near intact, which is correct and makes the
classification meaningless: three such cells produced derived floors of 8,344, 23,352 and 83,654
markers.

**Measured inside the hand-called region, the separation is wide.** 22 deletion-bearing clauses with
cytoband coordinates, the share reading the surviving parent's allele alone inside the region
against the same over the rest of that chromosome:

| | |
|---|---|
| share inside the region | 0.78 to 0.94 |
| share over the rest of the chromosome | 0.04 to 0.36 |
| clauses whose derived floor fits the markers available | **14 of 22** |

**And it is not the same 14.**

| | |
|---|---|
| the shipped diluted statistic | 15 of 22 |
| this one, at its derived per-region floor | 14 of 22 |
| both | 11 |
| this one alone | **3**, all `del(6q)(pat)` on cells the ceiling refuses |
| the shipped one alone | 4, a chr8 event and three `del 12p` clauses |
| union | **18 of 22** |

The three it reaches alone are on arrays where the shipped scan reports nothing whatever. The four
it misses carry 219 to 245 markers against floors of 236 to 337, short by a factor of 1.1 to 1.5.
And the two chr16 events the shipped scan goes blind on are near misses here: 206 markers against a
floor of 248, and 194 against 279. Both clear at a threshold near 208 rather than 250, where the
shipped statistic cannot reach them at any threshold because its null has risen past the boundary.

**Nothing ships, and the reason is a fault in how I built the run.** The bar prices detections
against calls on chromosomes the hand reads as normal, weighted at two. This run measured only
detections: the share was computed inside regions the karyotype already names, so there is no
measurement of how often the statistic would call a region on a normal chromosome. A statistic
scored on half of a two-term bar cannot clear it.

So the union of 18 of 22 is the most detection this corpus has shown, and it is a statement about
two statistics rather than a result that can be adopted. Combining them is a different proposition
from replacing one with the other, and it needs the false-call arm measured by a scan that was not
told where to look. That is the next pre-registration.

---

## 5.43.1 "Asynapsis"

**The segment null was never the binding constraint, and no replacement ships.** Three predictions
fixed in `audit/null-replacement-preregistration.txt`, two failed, and the file said in advance
that a failure of the first stops the work. No behaviour changes.

The plan was to replace the median null with an estimator derived from the shape of the
per-chromosome absence distribution. Measured against the authors' karyotype over the 31 cells:

| what the hand karyotype says | n | median | p90 |
|---|---|---|---|
| this parent's copy lost | 131 | 0.0987 | 0.1152 |
| the chromosome **normal** | 954 | **0.0210** | 0.0411 |

The upper mode is where it was predicted, against a measured event rate of 0.1153. The lower mode
is not. An intact chromosome on this material reads ten times the null floor, and the blindness
boundary from 5.43.0 is 0.0253, so an untouched chromosome already sits at its edge.

**And no estimator can repair that.** Taking the median over only the chromosomes the hand reads as
normal, which is the best a within-sample null could do with oracle knowledge, leaves eight of the
twenty usable cells blind. Four of those eight carry 18 to 21 normal autosomes of 22, so their
median already *is* a clean chromosome. On the cleanest, 20 normal against 2 abnormal, the oracle
null is 0.0287 against a boundary of 0.0253.

The contrast is what binds: 0.021 against 0.0987, a factor of 4.7, scoring 188 over the minimum
window of 2,400 markers against a threshold of 250. Replacing the median moves a number that was
not stopping the scan.

**Where the limit is, and it is the second route to the same place.** The diluted set needs about
4,800 markers to clear at this contrast, and an event covering 18 percent of a chromosome does not
contain that many one-parent-homozygous markers; a window that large placed over it would be half
normal sequence. On markers where both parents are homozygous for opposite alleles a biparental
sample is obligate heterozygous, so a lost copy reads absence near 1 instead of near 0.1:

| marker set | markers in 16q23.1-tel | event rate | LRT | clears 250? |
|---|---|---|---|---|
| one-parent-homozygous | ~2,700 | 0.0987 | 188 | no |
| opposite-homozygote | 245, counted | 0.70 or above | 514 | yes |

At an event rate of 0.80 against this null, 97 markers suffice.

`audit/segment-statistic-preregistration.txt` already tested that statistic and recorded it failing
a bar by one chromosome, on a grid whose two most conservative settings later turned out to reach
1.84 and 36.62 percent of chromosomes. An external review then argued its window floor should be
derived from contrast rather than searched. This measurement supplies the contrast, and the derived
floor is around a hundred markers rather than 2,400. That is the next pre-registration.

---

## 5.43.0 "Asynapsis"

**The segment scan can go blind on a chromosome and say nothing about it, and now it says so.**
Seven predictions fixed in advance in `audit/null-breakdown-preregistration.txt`. Two of an
external review's three failed, its diagnosis is right in substance and wrong in mechanism, and the
arithmetic that replaces it is exact.

Each chromosome is scored against `externalNull`, the median absence rate over this sample's other
autosomes. A median holds while most of them are unaffected and not past that, and 8 of the 31
public cells carry 11 or more abnormal autosomes of 22.

A true single-parent loss does not drive absence to 1. Measured from the two parental genotypes
alone, with no allele-frequency spectrum assumed: **0.1244** against the mother and **0.1153**
against the father, over roughly 650,000 markers each. That agrees with the 11.6 to 12.0 percent
dissected paternal pronuclei read against the egg donors, which is the same quantity measured
independently on real single-parent material.

Put together, the likelihood ratio a real loss can reach over the minimum window of 2,400 markers:

| the null the chromosome is scored at | LRT a true loss reaches | clears the threshold of 250? |
|---|---|---|
| 0.0020, the floor | 958 | yes |
| 0.0140 | 403 | yes |
| 0.0280 | **226** | no |
| 0.0605 | 67 | no |

The boundary is a null of **0.0253**. Two of the three cells carrying a hand-called
`del 16q23.1-tel (mat)` that this scan misses read chr16 maternal nulls of 0.0280 and 0.0282, with
the event present at full strength, 0.1096 and 0.1145. They are scored and fall 24 short. Six times
the marker floor cannot help, because the deficit is in the ratio rather than the count.

`canDetectLoss` now asks that question per chromosome, and a limit line names every autosome where
the answer is no. Silence on such a chromosome is no longer indistinguishable from a chromosome
carrying nothing. `lossSignalRate` supplies the event rate from the two parental genotypes, so the
test references the parents and not this sample's other chromosomes.

**The review's own predictions.** Its P1 and P2 both failed: the null is raised seven to fourteen
times the floor and nowhere near the 0.10 predicted, so the window rate exceeds it and nothing is
discarded before scoring. The suppression is in the likelihood ratio, not in the pre-scoring gate.
Its P3 held on all 17 contested windows: every one reads a ratio of 0.503 to 0.586 against 0.5 for
perfect symmetry, with both absence rates at 0.096 to 0.234. Both parents depleted equally over the
same window, with no exception, which no single lost copy produces. Those windows are dropout and
the symmetry is the signature.

The third missed chr16 event is **not** explained. Its null is 0.0140, inside the detectable range,
and its window rate is 0.0355, a third of what a true loss produces. The signal itself is weak and
the cause is open.

**Two estimates the review flagged, now counted.** The opposite-homozygote markers inside
16q23.1-tel are **245** against a floor of 200, not the 171 it scaled to, so the obligate set can
speak at window scale on this event. And the two survivor-share normalisations differ by a factor
of two to three on the refused cells: dividing by all informative markers gives 0.22 to 0.52 where
dividing by `onlyA + onlyB` gives 0.59 to 0.92. The second is invariant to how many heterozygous
calls survived and is the one that works on this material. It is not adopted, because
`SURVIVOR_MIN` is calibrated against the first denominator and cannot be carried over.

What that normalisation does show, on four cells the tool refuses and reports nothing for: the
mother's allele alone predominates on chr6 on all four, so the father's copy is the missing one,
which is the direction the hand karyotype gives on four of four.

**Not changed:** the null itself. No robust estimate of location over the sample's own chromosomes
survives past half of them being affected, so a replacement may have to stop referencing the sample
altogether. That is a separate pre-registration scored against the 595-autosome truth.

**A check that was never there.** `RECIPROCAL_OVERLAP` shipped in 5.40.0 with its value pinned by
no test. The block asserting it was written, reported as passing, and never written to disk; the
import line landed and the assertions did not. Both it and the new boundary are now in
`segments.check.ts`, and each was confirmed to fail when the constant it guards is altered.

---

## 5.42.1 "Dyad"

**The diploid heterozygosity ceiling was tested against twenty amplified arrays of a genome known
to be diploid, and it stands.** No behaviour changes. This closes the largest open question in the
project against the change it was expected to license.

`MAX_DIPLOID_HET` is built on drop-in of 0.0525 measured on bulk material and applied unchanged to
amplified single cells. Five cells of GSE148488 that it refuses read 0.318 to 0.376 heterozygous
while the authors' karyotype reads two of them "normal for other chromosomes" and one "46,XX", and
they carry three hand-called `del(6q)(pat)` deletions that are lost to the refusal. The hypothesis,
from an external review and from this project, was that drop-in on whole-genome-amplified material
is a different and larger process than on bulk.

Measured on GSE60909: twenty single cells from Epstein-Barr-transformed lymphoblastoid lines of two
siblings, amplified by MDA or PicoPlex, against multi-cell control DNA of the same two genomes
unamplified. 279,998 autosomal probes.

| chemistry | n | heterozygosity | drop-in | drop-out |
|---|---|---|---|---|
| MDA | 10 | 0.048 to 0.121 | **0.001 to 0.011** | 0.296 to 0.852 |
| PicoPlex | 10 | 0.147 to 0.264 | 0.033 to 0.249 | 0.108 to 0.740 |
| their own unamplified controls | 4 | **0.314 to 0.318** | | |

**Amplification does not raise heterozygosity. It lowers it.** Every one of the twenty single cells
reads below its own unamplified control of the same genome, MDA by a factor of three to six and
PicoPlex by 1.2 to 2. The median amplified drop-in is 0.033, which is *lower* than the 0.0525 bulk
figure the ceiling uses, a ratio of 0.62. Two of twenty read above 0.25, at 0.264 and 0.253.

So the hypothesis fails in the direction that decides it. The five refused cells read 1.9 to 2.2
times the bulk diploid rate of the panel they are on, and an amplified single cell of a diploid
genome cannot reach twice its platform's baseline when amplification moves the rate downward. The
ceiling is refusing them correctly and the three deletions stay missed with a reason on the record
instead of an open question.

What that leaves on the ceiling's own list of causes is two individuals mixed at an uneven ratio or
a contaminated reaction. That agrees with the earlier finding that those cells carry roughly 46
percent of their heterozygous mass outside all three expected BAF bands, and a by-eye karyotype
reads relative copy number across chromosomes, which a low-level mixture does not disturb. Not
pursued: the pre-registration fixed the stop here.

**The panel scaling has a direct measurement now.** CytoSNP-12 bulk diploid DNA reads 0.314 to
0.318 against Axiom's 0.168, so an Axiom ceiling applied to CytoSNP material would refuse four
undamaged bulk genomes. `stage.ts` already says the ceiling must be scaled by the panel in use and
why; these four arrays are what that rests on. What transfers between platforms is the ratio of
amplified drop-in to bulk drop-in, 0.62, and not either rate.

---

## 5.42.0 "Dyad"

Six predictions fixed in advance, five held and one failed. The one that failed takes a shipped
behaviour with it, and the statistic that replaced it is the first one here validated against
material whose truth does not come from reading an array.

**The spread statistic was named for the wrong sign, and the confound it could not see was real.**
At the panel's 0.168 diploid rate across 22 autosomes, elevating chromosomes by 1.5x reaches a
spread of at most 0.204 and by 2.0x at most 0.353, while driving chromosomes to hemizygous level
reaches 0.538 at five of twenty-two. So a threshold of 0.50 documented as detecting a
heterozygosity EXCESS is unreachable by any elevation a copy number can produce and is crossed by
COLLAPSE. The constant's own derivation said so and was not read: half the chromosomes at one copy
is the deficit branch, because a hemizygous chromosome has no heterozygotes left to call.

That made the confound load-bearing. A monosomy collapses heterozygosity on its chromosome and so
does a region that failed to amplify; one is a genome and the other is not. The spread is now
computed only over chromosomes whose call rate is at or above 0.60, the floor the per-chromosome
mis-clustering gate already uses, because a chromosome at one copy is still genotyped while one
that did not amplify is not. No new constant.

**Validated on four classes, two of them with truth that no array reading produced.**

| class | arrays | reads localised |
|---|---|---|
| uniform diploid, truth structural | 5 bulk parental arrays, call rate 0.82 to 0.98 | **0 of 5** |
| uniform hemizygous, truth by dissection | 15 MII pronuclei, one copy of every autosome | **0 of 15** |
| normal genome, poor array | GSM4472421, hand-read 46,XX at call rate 0.67 | 0 |

The pronuclei are the demonstration. The old unconditioned statistic read 0.982, 0.792, 0.774 and
0.349 on four of them, so it would have called three dissected haploid products chaotic genomes.
The conditioned statistic reads 0.251, 0.182, 0.228 and 0.100 on the same four. Across the 31
hand-karyotyped cells it tracks the hand-called abnormal autosome share at r = 0.322 and the call
rate at r = 0.023, so it is fourteen times more associated with real aneuploidy than with dropout,
where the statistic it replaces was driven by dropout outright.

**And on this corpus it admits nothing, so the refusal split of 5.41.0 is reverted in effect.**

| cell | unconditioned | conditioned | hand karyotype |
|---|---|---|---|
| GSM4472409 | 0.778 | **0.181** | 12 monosomies, 10 nullisomies: 22 of 22 abnormal |
| GSM4472405 | 0.689 | **0.128** | 8 monosomies against 13 normal autosomes |

The pre-registration predicted the first and not the second. GSM4472409 has no normal majority to
contrast against, so a high reading on it could only be dropout at a 0.53 call rate, and that
held. GSM4472405 was predicted to survive because 8 of 21 is genuinely localised, and it does not:
its spread came from chromosomes that are not being genotyped. So the one hand-called segmental
deletion that 5.41.0 recovered was admitted for a reason that was dropout, not hemizygosity.
0 of 9 refused cells are now admitted and segmental detection returns to 15 of 22. The gate stays,
because it is correct and tested on four negative classes, and it fires on nothing here.

What follows is that the three `del(6q)(pat)` events on cells the hand karyotype reads as near
normal are blocked by `MAX_DIPLOID_HET` alone, and nothing else. That ceiling is derived for bulk
material at 0.168 plus drop-in measured at 0.0525 and applied unchanged to amplified single cells
reading 0.318 to 0.376.

**Detection is now measured against coordinates rather than chromosome names.** Every figure this
project has published joined a called segment to a hand-called event by chromosome, so a segment
anywhere on a chromosome counted as detecting an event anywhere else on it.
`audit/ucsc-hg19-cytoband.tsv` is the UCSC hg19 cytoBand track, and `audit/karyotype_regions.py`
resolves all 28 of Table S3's segmental clauses to GRCh37 coordinates with none unparsed.

| | any overlap | reciprocal overlap >= 0.5 |
|---|---|---|
| deletions | 15 of 22 | **14 of 22** |
| duplications | 2 of 6 | **0 of 6** |

No deletion was being counted by a chromosome join that position does not support, so that figure
survives. The duplication figure does not: the one event previously reported as detected,
`dup 16q21-tel (pat)` at 57.4 to 90.4 Mb, is matched by a segment at 46.5 to 62.3 Mb, a reciprocal
overlap of 0.112. The other is 0.064. The absence channel detects no duplication at any meaningful
overlap, which is what it should do, and the earlier "1 of 5" was an artefact of the join.

**Three hypotheses about specific events were tested and all three failed.** They are recorded
because each one was someone's best candidate.

The three terminal `del 16q23.1-tel (mat)` misses were predicted to be a thin maternal marker set.
The maternal-homozygous informative count on chr16 is **14,322 to 14,991 markers** against a floor
of 2,400, six times over. Not a marker-count problem, and the three sibling cells still fail
identically for a reason now unknown.

The duplication reported by the absence channel was predicted to carry `absentParent: maternal`,
on the mechanism that a paternal duplication puts BAF at one third and miscalls the mother's
allele to absent. It reads **paternal**, and at 46.5 to 62.3 Mb it barely overlaps the duplication
at all. Both channels are firing in the same wrong place rather than reading the real event
backwards.

A triploid was predicted to show an empty BAF half band. The refused cells read 17.3 to 24.1
percent in the half band against 25.1 to 65.0 percent on euploid controls, which is depleted, but
their one-third and two-third bands read 8.8 to 15.3 and 18.3 to 25.9 percent against controls at
2.9 to 10.3, and roughly 46 percent of their heterozygous mass falls outside all three bands. That
is smearing, not a one-third and two-third structure. No support for triploidy and no threshold is
set on it.

---

## 5.41.1 "Chimaera"

**The segment grid's reachability is measured rather than inferred from a median, and both earlier
statements about it were wrong.** `scanChromosome` returns nothing when a chromosome carries fewer
markers than the window minimum, so a grid point above a chromosome's informative count is not a
conservative setting but an absent one. Over 106 cells against their own two parents, 2,332
chromosome-cells, the informative count per chromosome runs 105 to 2,660 around a median of 1,034:

| window minimum | chromosomes it can scan at all |
|---|---|
| 2400 | 43 of 2,332, 1.84% |
| 1200 | 854 of 2,332, 36.62% |
| 600 | 1,953 of 2,332, 83.75% |
| 300 | 2,273 of 2,332, 97.47% |
| 150 | 2,320 of 2,332, 99.49% |

An external review put the 2400 and 1200 rows at zero, from the median alone. The largest
chromosomes carry up to 2,660 markers and do clear 2400, so it is 1.84 percent and not zero. My own
note in 5.40.0 said both rows performed no scan, which is right for 2400 within rounding and wrong
for 1200: a third of chromosomes were scanned there, which makes it a genuinely conservative
setting rather than an absent one.

What stands is that a grid whose two most conservative rows reach 1.84 and 36.62 percent of
chromosomes is not five settings of one statistic, and the rule that searched it was choosing among
points of very unequal coverage without that being recorded. Declaring the window as a fraction of
a chromosome's informative markers would have made it visible in the specification.

No behaviour changes. The census also records the informative set at 23,864 markers per cell on the
autosomes, 3.41 percent of those called, split 12,192 where the father is AA and the mother BB and
13,411 the other way round, both counted.

---

## 5.41.0 "Chimaera"

Four measurements fixed in advance in `audit/refusal-split-preregistration.txt` and run once. One
prediction held by a margin not worth having, one shipped figure failed to reproduce, and the
change that follows recovers one event where a manual override recovers four.

**A chaotic genome is a genome, and it was being refused as though it were a mixture.**
`MAX_DIPLOID_HET` refuses an array reading above the ceiling a single diploid can reach, and its own
caveat says the causes behind that are not separable from one another. They are separable by
shape. Two individuals mixed, a contaminated reaction and a destroyed array are elevated at every
marker, because two genomes differ everywhere. A genome with chromosomes at the wrong copy number
is elevated on those and normal on the rest.

Measured on the nine refused cells of GSE148488, against the authors' own karyotype:

| | call rate | heterozygosity | spread | hand karyotype |
|---|---|---|---|---|
| GSM4472409 | 0.53 | 0.312 | **0.778** | chaotic aneuploid |
| GSM4472405 | 0.58 | 0.279 | **0.689** | chaotic aneuploidy |
| five cells | 0.67 to 0.77 | 0.316 to 0.376 | 0.070 to 0.155 | two read normal, one 46,XX |
| GSM4552418 | 0.56 | 0.641 | 0.028 | chr6p fragment only |
| GSM4552422 | 0.75 | 0.618 | 0.014 | failed |

Three groups, and the hand karyotype agrees with all three. `HET_SPREAD_LOCALISED` is pinned at
0.50, inside a gap running from 0.155 to 0.689, so no value in that gap changes an answer here,
which is equally why this corpus cannot calibrate it more finely.

On a genome whose excess is localised, the **allele** channels now run and the **intensity**
channels do not. The absence scan reads whose alleles are missing from markers where one parent is
homozygous, and needs informative markers and a call rate. The copy-number scan normalises against
this sample's own per-chromosome median, and a genome without a normal majority has no such
median. That is the laboratory's own request from 21 October, that knowing which one is which
matters on cells carrying many gains and losses, and its own corollary about what log R normalises
to, answered as one thing. The whole-chromosome verdicts stay withheld: two further gates stand in
their way and neither has been measured on this material.

**What it recovers, honestly.** Declaring the stage by hand recovers all four hand-called
`del(6q)(pat)` events on refused cells, each naming the right parent. The automatic rule recovers
**one**: segmental detection goes from 15 of 22 to 16 of 22, paternal 10 of 14 to 11 of 14. The
other three cells read spreads of 0.133 to 0.154, so their excess is uniform and the rule declines
to call them chaotic, correctly by its own definition. They are blocked by the ceiling itself,
derived as 0.168 plus drop-in at 0.0525 for bulk material and applied unchanged to amplified single
cells reading 0.318 to 0.376. That ceiling exists because an array at 52% heterozygous and a 55%
call rate was once classified as bulk genomic DNA and handed the most confident parameter set in
the module. Raising it is not a one-line change and it is the largest open item this work found.

The invariant holds. No accepted cell changed: 34 contested segments, 23 of 23 channel agreement
and every previously detected event are identical. Parental-absence segments go 69 to 81, all on
one admitted cell, and copy-number segments on an admitted cell are 0 as required.

**The shipped false-positive figure for the segment scan was wrong.** The application said five
paternal pronuclei of the sperm donor "reach a maximum score of 139 over 110 chromosome scans" and
"False segments on those genomes: 0 of 110". Rerun through the shipped pipeline it is 2 of 110, and
both are the chr1 event on pMII-2 that `segments.check.ts` already records as real and as having
been counted as noise when the threshold was fitted. It scores **4,828 and 1,840** in two pieces,
which cannot sit in a set whose maximum is 139.

pMII-2 also stages as a blastomere at 12.1% heterozygous where its four siblings read 7.6 to 9.6,
agreeing with the independent finding that the tube is not a single pronucleus. The figure is
corrected to **0 false segments over 88 chromosome scans**, on the four arrays that are single
pronuclei, with the array excluded rather than the event.

**And a specificity figure now exists for poor material, out of sample.** Three paternal products
of the same donor at call rates of 0.54 to 0.59, which the stage inference refuses and a declared
stage admits, give **2 false parental-absence segments over 58 chromosome scans**, both on one of
the three, scoring 356 and 311 against that real event at 4,828. Their truth is the aspiration
rather than a reading of the array, and they are out of sample from the null the threshold was
fitted on. No threshold is raised on the strength of two numbers from one array.

**The MZ pronuclei's parents no longer rest on the paper.** GEO names an egg donor for every sample
in the series except these fifteen, so the pairing had been cited. Every maternal pronucleus reads
0.57 to 1.04 percent against donor B and 10.2 to 12.7 against every other array; every paternal
pronucleus that is a single pronucleus reads 0.73 to 0.85 against the sperm donor and 11.6 to 12.0
against all four egg donors. One egg donor, and no other.

---

## 5.40.0 "Nullisomy"

Five tests fixed in advance in `audit/contested-flag-preregistration.txt` and run once, after an
external review of 5.39.0. Two predictions were wrong and are recorded as wrong. The review's own
headline claim does not survive either, and the mechanism that refutes it is in this repository's
code rather than in the argument.

**The window allele share was never reaching the defect list, so the conflict test could not
fire.** 5.39.0 said that where the run and the share agree, the share supplies the confidence a
reader sees. No share ever arrived. The defect list joined the share through an annotation map
keyed on a coordinate string rounded to 0.1 Mb, and that key matched a parental-absence segment
**0 times in 69** over the 31 public cells. The share is on the segment, as `alleleGain`, and
nothing read it.

It is read now. The share reaches the 23 of 69 segments that carry one, the conflict test is
reachable, and it fires zero times: those 23 agree with the run 23 of 23. No confidence is
attached to a parent named this way, by either channel. The run has no error model, because if the
segment is real the marker set makes the parent follow; the share's own posterior is over the tilt,
which is a different question from which parent is depleted. A parent named by the run also no
longer borrows a number from a single-parent verdict that had named something else, which it could
before.

**Reciprocal overlap replaces bare intersection, and on this corpus it changes one segment.** The
old test marked a pair contested on any interval intersection, which at near-chromosome window
lengths is satisfied by any two events on one chromosome: one arm losing the father's copy and the
other losing the mother's is two findings, not one contested region. The test is now reciprocal
overlap at 0.5, the conventional criterion for calling two interval calls the same event, pinned
as `RECIPROCAL_OVERLAP` and not fitted here.

The prediction was that 16 of the 18 measured pairs would clear it and three segments would
recover a parent. On the refined edges the test actually uses, 17 of 18 clear it and **one**
segment recovers. Contested falls from 35 of 69 to 34. Refinement moves the two windows toward
each other rather than apart: GSM4552378 chr15 reads 0.396 on the scanning-window edges and 0.984
on the refined ones, and 13 of the 18 pairs sit at 0.98 or above once refined. The pre-registration
named that risk before the run, which is why the failure is legible. The rule is kept: it is
correct, and it earns its place against a case this corpus does not contain.

**Detection was being reported on a denominator that included events the channel cannot see.** An
absence scan cannot see a copy that is present twice, and 5 of the 27 hand-called segmental events
are duplication-only. Every figure previously quoted as 16 of 27, 11 of 17 paternal and 5 of 10
maternal, was computed over all 27 and counted one duplication as a hit.

| segmental detection, corrected | |
|---|---|
| deletion-bearing events an absence scan can see | 22 |
| detected | 15 of 22 |
| paternal | 10 of 14 |
| maternal | 5 of 8 |
| duplication-only events | 5, of which 1 is reported |

That one is a defect, recorded and not repaired here because it belongs to a different channel:
GSM4552365 chr16, hand-called `dup 16q21-tel (pat)`, comes back with kinds
`copy-loss,parental-absence`. An absence scan fired on a duplication and the copy-number channel
called a loss where the hand reads a gain. The other four return nothing, which is correct.

**The run channel has a number for the first time.** Its accuracy was assumed to be 1.0 and had
never been scored against anything. On all 15 detected deletion-bearing events with a hand-named
parent, the run names the parent the hand names: **15 of 15**. The share speaks on 11 of those and
is right on 11. Neither channel is ever wrong, and neither is ever right where the other is wrong,
so the ladder that puts the run above the share is untestable on this corpus. It is a convention
adopted for a stated reason, not a validated ordering, and the documentation now says so.

**Why a cell that is nullisomic on 21 of 22 autosomes produces no segment at all.** The review
argued the contested set is mostly real nullisomy, on the grounds that six cells carry hand-called
nullisomy or a failed karyotype and six carry contested pairs. The cell lists overlap on three.
Measured:

| cell | stage | call rate | segments | contested | not measured |
|---|---|---|---|---|---|
| GSM4552418 | failed | 0.56 | 0 | 0 | 21 |
| GSM4472409 | failed | 0.53 | 0 | 0 | 10 |
| GSM4552422 | failed | 0.75 | 0 | 0 | 21 |
| GSM4552385 | blastomere | 0.80 | 4 | 4 | 0 |
| GSM4552386 | blastomere | 0.77 | 4 | 4 | 0 |
| GSM4552420 | trophectoderm | 0.70 | 7 | 6 | 0 |

All three cells the argument depends on read stage `failed`, which returns an empty segment list
before the scan runs. Nullisomy cannot reach the contested flag on them. The three contested cells
the review did not list reach the scan on ordinary stages at call rates of 0.70 to 0.80, and the
hand karyotype reads zero nullisomic chromosomes on any of them. So the contested windows are not
nullisomy, and reporting them as nullisomy would report it on the one population where the hand
reading excludes it. The prediction was right about the outcome and named the wrong one of two
gates: on the failed cells the chromosomes are `not_measured` rather than in `lostByAlleles`.

**Two of the five window settings in the segment statistic grid were empty rather than
conservative.** `scanChromosome` returns `[]` when a chromosome carries fewer markers than the
window minimum, and the opposite-homozygote set carries about 1,034 per chromosome at the median,
so the rows at 2400 and 1200 performed no scan. They contributed no detection and no false call
because nothing was tested. `audit/segment-statistic-preregistration.txt` records it, and the
exact count of chromosomes scannable at each grid window is being measured rather than inferred
from the median.

---

## 5.39.0 "Hemizygous"

**The second absence run named a parent that nothing showed.** 5.38.0 made the segmental absence
scan run once per parent and recorded which run produced each segment, which is the parent by
construction: the marker set is that parent's own homozygous genotypes. No surface read it. Three
places labelled every parental-absence segment with the loaded parent's role, one of them with the
literal string `paternal`, which was correct while one run existed and names the wrong parent on
every segment the second run finds. That is the 5 of 10 maternal events the second run was added
for. All three now read the segment's own field, and the defect list takes the parent from the run
rather than inferring it.

Over the 31 cells of GSE148488 that have both parents arrayed and a hand karyotype in Table S3:

| | |
|---|---|
| parental-absence segments | 69 |
| carrying which run found them | 69, being 43 paternal and 26 maternal |
| also carrying a window allele share | 23 |
| the two channels agree | 23 of 23 |

The allele share inside the window is a separate statistic over the same region and reads a loss
the same way round, so the two are directly comparable. They have never named opposite parents.
Where they do, the row now names none: resolving a conflict silently would print a confidence
calibrated on runs that had none beside a parent half the evidence contradicts. That rule is
asserted by a self-check and by nothing else, since the case has not occurred.

**A window that BOTH runs called names no parent, which is 35 of those 69 segments.** The two runs
read different marker sets, so one region can clear the threshold in both, and that is not an
event: a lost copy takes one parent's alleles with it. Both parents' alleles depleted over one
window is either a region missing both copies, which the intensity channel already calls as a copy
loss on its own evidence, or dropout wide enough to clear the window minimum of 2,400 markers.

18 overlapping pairs occur, on 6 of the 31 cells, involving 35 of the 69 segments; one cell carries
four of them and one segment is in two. The spans are nearly chromosome-length, which reads as a
globally depleted genome rather than as located events. The region is kept and the parent is
withheld, with a limit line naming both candidate causes. Nothing is filtered: detection is
identical before and after at 11 of 17 paternal and 5 of 10 maternal hand-called segmental events,
and no hand-called event loses its parent to the flag.

Whether withholding the parent is the right response, or whether such a cell should have its
segment calls withheld entirely, or whether the contested windows should be resolved by their
intensity, is not settled here. All three fit the measurement. Choosing between them after seeing
which six cells are affected is the mistake `audit/` exists to record, so the question is written
up in `audit/CONSULT-segmental-parent-of-origin.md` rather than answered.

**A seam test rather than three fixed instances.** Any file under `web/src` that carries the
"alleles absent" label must also read `absentParent`, found by reading the sources. A fourth
surface added later fails the suite instead of shipping a label that names the wrong parent on
every segment the second run finds. This is the fourth defect of the shape where a capability
exists, a test covers the function, and a caller skips it.

**The trio manifest that every public audit depends on could not be rebuilt.** Five audits read
`trio_manifest_full.csv` out of the array directory and nothing in the repository produced it: it
was written once by hand and lived beside the arrays, so a reviewer could not reproduce any of
them, and a machine without that copy could not run them at all. `audit/geo_trio_manifest.py`
builds it from GEO's own `!Sample_source_name_ch1`, which the submitters filled in as "blastomere
from gamete combination egg donor A and sperm donor" on every sample that has a donor, with the
parental arrays identified by GEO's own supplementary filenames. It refuses a row it cannot source,
which is the fifteen 2PN pronuclei whose source name carries no donor letter and which are not in
Table S3 either. All 31 cells with a hand karyotype get both parents.

---

## 5.38.1 "Reductional"

**5.38.0 does not compile, and was tagged and pushed anyway, because neither gate that should have
stopped it could.** The type error is small: the segmental absence scan attaches which parent a
segment belongs to by spreading the segment and adding the field, and the two mapped branches
widened that field to `string`, which `Segment` does not accept. Annotating the two callbacks with
their return type fixes it. Nothing about what the scan measures changes, and no shipped number
moves.

What matters is why it got out. `scripts/checks.sh` ran every self-check through tsx, which strips
types without checking them, so the suite reported "all checks passed" on a tree that does not
build. It has type-checked the Python half with compileall since it was written and never the
TypeScript half at all. That half is now checked there, and a reintroduced error fails the suite.

`scripts/deploy.sh` did run the build, and could not fail on it. `set -e` exempts a command
followed by `&&`, so `npm run build >/dev/null 2>&1 && echo ok` printed nothing on failure and the
script continued to copy a non-compiling tree to the host, where the Docker build caught it after
the tarball had landed. The build output was discarded too, so the error had to be reproduced by
hand to find out what it was. The build is now a gate that exits non-zero and prints what went
wrong, which is what every other check in that script already did.

The tag `v5.38.0` is left where it is. It names a commit that does not build, and moving a pushed
tag hides that rather than recording it.

---

## 5.38.0 "Reductional"

**The segmental absence scan asked only one parent's question, so a deletion of the other parent's
copy was never looked for.** The scan reads markers where a parent is homozygous and asks whether
that parent's allele is missing. It was gated on the first parent, which left a loss of the second
parent's copy reading present at every marker in the window. On the 31 hand-karyotyped cells of
GSE148488 that have both parents arrayed, that showed as 11 of 17 paternal segmental events found
and **0 of 10 maternal**. The scan now runs a second time against the other parent's own
homozygous markers, which is a different marker set of the same size, so the window minimum and
the threshold carry over unchanged. Maternal segmental detection goes from 0 of 10 to **5 of 10**,
and a segment now records which run produced it rather than leaving the parent to be inferred from
context. A segment also carries what the alleles say inside its own window: a whole chromosome
averages an arm-sized event over its full length, which is why an arm can read near zero there and
plainly here. On the hand-called events the scan reaches, the window share names the depleted
parent correctly on every one.

**A reconstructed parent was being judged by the parameters of a measured array.** A genotype
rebuilt from a parent's own haploid products is homozygous at every marker by construction, so two
numbers that the rest of the pipeline reads off a parental file are wrong on such a file, in
opposite directions.

The first is the reference's own false absence. Where the real parent is heterozygous the rebuild
calls her homozygous, and a true haploid product of hers carries the other allele at half of those,
which reads as an opposite homozygote through no fault of the sample. `classify` has taken that
floor as an argument since it was written, and `scoreSample` never supplied it, so every row scored
against a reconstruction was judged against a ceiling calibrated for a measured array. It is now
passed, from the reconstruction's own banner.

The second is the parent's heterozygosity, which on a rebuild reads 0.0%. A guard withholds the
second-parent expectation below `PANEL_HET_FLOOR` for exactly that reason and is right to: a
nonzero rate against a zero expectation reads as biparental on no evidence. What was wrong is that
the true figure is known, written on the file's own banner, and nothing read it. The banner is now
parsed and threaded through the parent index, so a reconstruction carries its parameters wherever
it goes, with the measured 0.0% kept beside the substituted figure so a reader can see which is
which. A banner that cannot be read leaves the zero in place and withholds, rather than falling
back to treating the file as measured: withholding on a reconstruction is right, guessing is not.

Measured over 44 pairings, the two repairs push opposite ways. The absence floor moves one verdict;
the heterozygosity moves five origin classes. All 26 rows scored against a measured reference are
identical before and after, which is the control. Parent heterozygosity enters only
`secondParentExpected` and never the absence term, so the second repair cannot move an absence
verdict by construction.

**`om reconstruct --out` wrote a rebuilt parent that was indistinguishable from a measured array.**
`inferredArrayText` exists to give such a file its banner, its `INFERRED_MARK` and the
contamination figure a reader needs to interpret anything built on it, and the mark is what stops
the file being re-imported as though it had been measured. The command line hand-rolled its own
header instead and wrote none of it. The writer was tested and the caller was not. The command line
now writes through `inferredArrayText`, and a check asserts both that it does and that a second
array writer has not reappeared.

All three of these are the same defect shape: a capability exists, a test covers the function, and
a caller skips it. The tests added here assert the seam rather than the instances. Every file that
builds a parent index must also read the banner, found by grep, so a loader added later without it
fails instead of shipping silently.

**A second segmental statistic was pre-registered, measured, and did not ship.** The absence scan
reads markers where one parent is homozygous, where a lost copy still reads present about half the
time because the other parent may be heterozygous. The alternative reads only markers where both
parents are homozygous for opposite alleles, where a lost copy shows at every marker, on a set
roughly fifteen times smaller: about 1,034 markers per chromosome against about 16,000. Whether
the undiluted signal pays for the marker count is not settled by arithmetic. A power calculation
written in advance said the diluted set should win and a first look said the opposite, and that
first look chose its operating point on the cells it then reported.

The split, the rule for picking the operating point and the bar for shipping were committed before
the held-out half was scored, in `audit/segment-statistic-preregistration.txt`. 31 cells, 16 tuning
and 15 held out, truth from the authors' own by-eye karyotype of every arrayed cell.

| held out, at the point the rule picked | deletions found | segmental only | on hand-normal |
|---|---|---|---|
| shipped, 2400/250 | 76 of 102 | 12 of 14 | 12 of 224 |
| opposite-homozygote, 150/80 | 85 of 102 | 13 of 14 | 13 of 224 |

The bar required at least as many deletions **and** no more chromosomes the hand karyotype reads as
normal. It met the first and missed the second by one chromosome, so the shipped statistic stays.
The bar was written to require both precisely so a near miss could not be argued into a pass, and
this is a near miss. Two further things are recorded rather than acted on. The halves came out
badly uneven in what matters, 50 hand-called deletions on the tuning half against 102 on the
held-out half, which splitting by cell cannot control for and which the secondary endpoint asking
whether the halves differ is what caught. And the rule picked the most aggressive point on the
grid, because its cap was the shipped statistic's own rate on the loose tuning half, which is a
defect in the rule rather than in the data. A point at window 300 and LRT 250 finds one fewer
deletion than the shipped statistic while calling less than half as many hand-normal chromosomes,
and is **not** adopted, because it is read off the held-out half and a point chosen that way
carries none of the protection the pre-registration exists to provide. What would settle it is
independent cells rather than another pass over these 31.

**The calls reported on the laboratory's own sheets are now reproducible.** They were produced by a
script that was never committed, so no one could re-derive them, a reviewer included.
`audit/lab-zygote-check.ts` runs every array through `scoreSample` end to end with the parental
arrays named at run time, and prints the genome-level class beside the stage and zygosity that gate
it. It interprets nothing itself. Where a named parental array exists, the pipeline reproduces what
was reported. Sixteen apparent disagreements traced to a wrong pairing in the re-derivation rather
than to the original calls: the samples concerned read 4.1 to 10.6 percent opposite homozygotes
against the array assigned to them as father, where a true product of that man reads 0.49 to 0.63.
No sample is named in the harness; the pairing comes from a file supplied at run time and is not
tracked. The harness also now recognises the public series' own sample names and `.CEL.txt`
extension, which it did not, so the public cells were invisible to it and it silently scored a
smaller set than it appeared to.

---

## 5.37.1 "Equational"

**Three figures describing the allele gain scan were left behind by 5.36.0 and are remeasured.**
When 5.36.0 replaced the absolute +0.15 log2 intensity floor with two of the cell's own intensity
spreads, the constructed-gain table in the validation record and the summary in the application
were not rerun. Both still quoted 49 whole extra copies detected in 60 on clean cells, measured on
94 builds over three chromosomes under the floor that no longer exists. Under the gate that ships,
over 168 builds across six chromosomes and 19 cells, a clean cell detects one 93 times in 128 and a
noisy cell twice in 40, with the right parent 95 times in 95 and the wrong one never. The old
figure overstated clean-cell sensitivity by nine points, and the record now says so rather than
quietly replacing it.

The same two places described the intensity gate itself as an absolute +0.15 log2, which it has
not been since 5.36.0, and described the constructed intensity as a flat +0.3 offset, which it has
never been: a build moves the intensity by what the copy costs, 0.513 log2((2 + f)/2) for a gain
and the sign reversed for a loss. Solving each arm back out of its two builds at one fraction
recovers 0.503, which is that constant rather than a free one.

No behaviour changes. Every number here was already being computed correctly; the prose describing
it was not.

---

## 5.37.0 "Equational"

**The pair of numbers behind every gain call is now read as a likelihood over six states, and a
held-out split decides which of its two statements may be trusted.** 5.36.0 left the allele gain
scan deciding on the share and the intensity separately, each against its own threshold, and
recorded the cost: a real maternal trisomy left as an imbalance because its intensity was only 1.8
of its cell's own spreads, and 0 of 120 constructed mosaic gains detected at all. The likelihood
weighs the two together over a grid of cell fraction and the chemistry compression measured on two
chips, with a sixth state for the case that matters most, which is that a chromosome's intensity is
not measuring its copy number. That sixth state is the whole separation between the real trisomy,
whose intensity sits 0.2 of a spread from what its share predicts for a gain, and the constructed
half loss that the old absolute floor called a gain, which sits 1.1 away.

**An extra copy from one parent and a missing copy from the other are the same tilt.** They move the
allele share the same way, so the share alone fixes which parent ends up over-represented and only
the intensity can say whether a copy was added or lost. The two are now reported as two statements
rather than one, because they are not equally reliable: every one of the 22 wrong-direction calls
over 300 constructed builds was on a chromosome whose own baseline intensity already sat between
+0.18 and +0.49, against -0.05 to +0.10 on every arm that never erred. Solving each arm for that
baseline recovers the chip compression at 0.503, so the construction is honest about intensity.
Within one cell an offset that size is not separable from a real copy number change by intensity
alone and the cell's own intensity spread does not reveal it, which is why such a call can carry a
posterior of 1.00 and why no threshold on the posterior reaches it. A wrong direction flips the
named parent too, so the two errors cancel and the tilt survives: right on 262 of 267 named builds.

**What the split permits, and what it refused.** 840 builds over 19 cells, thresholds picked on 10
cells and applied unchanged to the 9 the model had not seen. The split, both threshold rules and the
primary endpoint were committed before the held-out half was scored, in
`audit/gain-origin-split-preregistration.txt`.

| held out, at the thresholds picked on the other cells | named | wrong |
|---|---|---|
| the tilt, at 0.75 | 287 of 450 | 4, 1.4% against a 1% bar |
| the direction, at 0.995 | 121 of 450 | 1, 0.8% against a 5% bar |

The direction is now read as a call at a posterior of 0.995 and `PAIR_DIRECTION_P` pins that value,
because the error rate quoted beside every row clearing it was measured there and nowhere else. The
tilt failed its bar by 0.4 of a percentage point and is **not** promoted: the parent on a row still
comes from the thresholds, and the tilt is reported beside it with its own posterior. The bar was
fixed in advance so that a near miss could not be argued into a pass.

**What this adds where the thresholds see nothing.** At a third of the cells the shipped thresholds
detect 0 of 180 constructed events and the tilt is named on 77 of the 180 held-out builds, right on
74. On the eight real hand-called gains and duplications the thresholds name 0 and the tilt names 3,
right on all 3; three of the five not named are cells refused before any chromosome is scored. Three
of three is not a rate, and is recorded because the pre-registration said that set would be read
once and reported whatever it said.

**The split also showed the tuning half was optimistic.** Zero wrong tilts at 0.75 on the cells the
threshold was chosen on, four on the cells it was not. Reading the tuning half alone would have
reported a perfect tilt, which is the whole reason for splitting by cell rather than by chromosome:
chromosomes within one cell share the amplification, the dropout and the intensity baseline spread
that drive the errors.

`audit/gain-origin-split.ts` runs the rules rather than restating them, and refuses a directory
holding more than one run, since shards cover disjoint cells and a repeated build means two code
versions over the same arms reading as a larger sample than exists.

---

## 5.36.0 "Mosaic"

**The intensity gate on the allele gain scan is now the cell's own intensity spread, not an
absolute number, and that removes a class of false call at a stated cost.** 5.35.2 recorded that 3
of 60 constructed partial losses were reported as an extra copy of the other parent, which is the
error the gate exists to prevent. The cause was measured: within one cell the median absolute
deviation of chromosome intensity runs 0.042 to 0.246 over the 30 scorable cells, median 0.092,
which is 4.9 times the same cell's share spread, so a fixed +0.15 floor is several spreads in a
clean cell and under one in a noisy one. Both cells that failed sit at the noisy end and their
chromosome 3 already read +0.29 and +0.46 before anything was built into it.

The bar is now two of the cell's own intensity spreads, measured against the same reference
chromosomes the share is measured against. Two is the conventional one-sided bar and is not fitted
to the test that found the defect: in the median cell it works out at +0.18, close to the floor it
replaces, while in the noisiest it is +0.29 and in the cleanest +0.08. The same 300 builds:

| | absolute +0.15 | two of the cell's own spreads |
|---|---|---|
| partial losses at half called a gain | 3 of 60 | **0 of 60** |
| full gains detected | 37 of 60 | 33 of 60 |
| of those, right parent | 37 | 33 |
| real hand-called gains named | 2 of 8 | 1 of 8 |

**The real event it costs is reported rather than regretted.** The maternal trisomy 15 of
GSM4472422 now leaves as an imbalance. Its share says maternal at 6.8 of that cell's own spreads
and is not in doubt; its intensity reads +0.32 and cleared the old floor. But that cell's 19
hand-normal chromosomes run -0.18 to +0.22, so +0.32 is 1.8 of its own spreads and three untouched
chromosomes sit at +0.18 to +0.22. Under the old floor those three would have passed the intensity
test as readily, and were not called only because their share did not move. The old gate had that
trisomy right by luck.

Discarding a parent the share named clearly is the cost of deciding on either number alone. A
likelihood over the pair, which would weigh a decisive share against a weak intensity, is the
resolution and is not built. The measurement that motivates it is in `audit/gain-origin-mosaic.txt`:
a gain moves the intensity about twice its share shift and a loss about once, downward, and that
ratio holds at every mosaic fraction.

---

## 5.35.2 "Trisomy"

**Two measured limits of the allele gain scan, one of them a failure of its own gate.** Gains and
partial losses were built into real two-parent cells at cell fractions of 0.3 and 0.5, 300 builds
over 16 cells, and the shipped pipeline run on the result (`audit/gain-origin-mosaic.txt`).

A mosaic gain is silent. 0 of 120 were detected. At a fraction of half the share should move +0.10
and the measured median movement is +0.012: dropout has already spread these markers toward 0 and
1, so scaling one allele by 1.5 barely moves a marker reading 0.95, while a full extra copy, which
scales by 2, does move it. The channel reads a gain present in every cell and says nothing about
one present in half of them, which is the commoner finding in a biopsy.

And the intensity gate fails on 3 of 60 partial losses at half, which is exactly the error it
exists to prevent. All three are chromosome 3 of two cells whose untouched chromosome 3 already
reads high: a 50 percent loss removes 0.21 log2 and leaves the intensity at +0.16 and +0.28, over
the +0.15 floor, so a partial loss of one parent is reported as an extra copy of the other. 8 of
the 60 stay over the floor and 3 of those also clear the share bar. The floor is absolute and the
per-chromosome intensity of an amplified cell is not. 34 of the 60 were reported as an imbalance,
which names nobody and is the intended outcome.

The construction is harsher than the biology in one way, since a real partial loss also removes the
heterozygosity these markers are selected on and would often leave the biparental class first, and
softer in another, since it leaves the genotype calls alone. So 3 in 60 is an upper bound on an
otherwise undisturbed cell rather than a rate for real mosaic embryos. Both limits are now in the
module, the documentation and the validation record. No threshold was moved to suit them: tuning a
constant to the test that found it is how a measurement becomes a decoration.

---

## 5.35.1 "Trisomy"

**Three statements about gains were left stale by 5.35.0 and are corrected.** The documentation
said a trisomic chromosome failing the mis-clustering gate was the right outcome "because gains are
not called on this platform at all", which the allele scan had just stopped being true; the older
dosage channel's notice said no confirmed gain with a known parent exists anywhere; and the
breakpoints audit said the same in its own words. Each now says what it means: the dosage channel
has still never fired on a confirmed gain and its notice stands for that channel, and what has been
shown on real gains was shown by the allele scan, which is a different statistic on a different
reference.

**The allele share tested on a second platform and a second laboratory.** GSE60909 (Zamani Esteki
et al. 2015, PMID 25983246) is Illumina HumanCytoSNP-12: day-4 blastomeres amplified by MDA, both
parents of each family on the same chip, and a published per-cell answer key. Of the eight events
the paper names a parent for, five move at all and the share names the right parent on all five.
The three that do not move are two arm-sized duplications and one chromosome with 76 informative
markers. Across the eight cells the paper reads as euploid on the autosomes, 176 chromosomes were
judged and 2 reach the bar, one of them chromosome 20 in both cells of one embryo in opposite
directions. One cell, E09_Bl347, carries an extra maternal chromosome 22 and an extra paternal
chromosome 6, and the share separates them in opposite directions, -9.4 and +7.6, against the same
18 reference chromosomes of that cell.

**And the tool reports none of it.** On those cells the stage inference reads haploid or failed and
the zygosity call returns unknown, so the scan is gated off on all 16 blastomeres of the family
tested: 0 chromosomes scored. The statistic transfers to another chip and another laboratory; the
pipeline does not read that chip. That is the same gating question the chaotic cells raise, now
with a second body of data behind it. `audit/gain-origin-pgd.ts` runs the pipeline there and
`audit/gain-origin-second-platform.txt` holds the table.

---

## 5.35.0 "Trisomy"

**With both parents loaded, the tool now names the parent who supplied an extra whole chromosome,
from the alleles, without waiting for the call rate or the intensity to flag one.** The gain
channel that existed named a parent only for a gain somebody else had detected, and judged it
against the genome-wide median share. On an amplified single cell the detectors rarely fire: the
shipped pipeline reported no gain row on any of the six Zuccaro cells carrying a hand-called gain.
And the genome-wide centre is the wrong reference in a cell with several events: the median share of
five of the 31 two-parent cells sits between 0.15 and 0.76, against 0.44 to 0.54 over the
chromosomes the alleles call biparental.

At markers where the parents are opposite homozygotes a euploid cell reads a paternal allele share
of one half, an extra paternal copy raises it toward two thirds and an extra maternal copy lowers it
toward one third. Each chromosome's median share is judged against the other biparental chromosomes
of the same cell, whose median is the centre and whose median absolute deviation is the scale, so a
noisy or chaotic cell earns a wide scale and refuses rather than over-calls. The bar is six of the
cell's own spreads and a shift of 0.08, on 200 informative markers, with at least six other
chromosomes to serve as the reference. The scale has a floor of 0.02, since the cleanest cells
measure 0.005.

**Intensity is a gate and never the detector, because allele ratios alone cannot tell an extra copy
from a partial loss of the other parent.** An extra maternal copy in every cell and a paternal copy
lost in half of them both put the maternal share at two thirds. Total copy number separates them,
three against one and a half. A shift that clears the bar with the intensity at least +0.15 log2
above the cell's own level is reported as an extra copy and names the parent. The same shift with
less is an imbalance and names nobody. The floor is half of the weakest compression measured for
one extra copy on any chemistry (58 percent of 0.585). It was fixed after seeing the real cells,
which showed 13 chromosomes called gains with the intensity at +0.02 to +0.13, so the real-event
numbers below are not independent evidence for that one constant.

**Measured, in two arms that cannot carry the claim alone.**

| arm | result |
|---|---|
| real events: the eight gains with a named parent that Zuccaro 2020 lists on the 31 cells with both parents arrayed | as shipped, 0 of 8 called, because two sit on a cell the stage inference refuses and the rest are arm-sized or in cells too chaotic to scale; read with the stage declared, the refused cell's two gains are called, **2 of 2 with the right parent**, the maternal trisomy 15 and the paternal 6q duplication |
| gains built into real two-parent cells (one chromosome, one parent, the named parent's allele doubled and the intensity raised by 0.3, the rest of the cell untouched, built only into chromosomes that read euploid on the untouched cell) | 94 built over 18 cells: clean cells (scale under 0.03) **49 of 60 called, 49 of 49 with the right parent**; noisy cells 1 of 22; chaotic cells 0 of 12; **0 wrong parents in 94** |

The same cells carry 12 chromosomes called gains or imbalances that the hand karyotype lists as
normal. They are not counted as errors, because the authors tabulated the events they were looking
for and that was losses. Sibling cells settle two of them: all four blastomeres of embryo B read
maternal alleles over-represented on chromosome 16, and a sibling of the hand-called maternal
trisomy 15 in embryo 1 reads maternal over-representation on chromosome 15 while its own hand call
says normal.

**What it does not do.** It does not say meiotic or mitotic, it does not resolve arms (an arm-sized
duplication dilutes over its chromosome and mostly falls under the bar), and a clean cell detects a
whole-chromosome extra copy about four times in five and a noisy one about one in twenty. It is a
candidate with its numbers, capped at band C. It needs two bulk parental arrays and the same
conditions as the allele count, and a refused array reports nothing.

**Proved on the whole corpus before release.** The 27 steps the validation record cites ran on
5.34.0 and on this build against the same files: the GSE148488 trios at full caps, both blastomere
series, the 13 moles, the GSE19247 sperm and blastomeres on both marker sets, the 12 PGD families, the
cell lines and karyotyped series, the CytoScan arrays, the 884 lab arrays of all four folders, the
trio calibration, the hand-karyotype comparison and the Germline audit. Every run exits 0 on both.
26 of the 27 logs are identical line for line over the whole log. The 27th, the stress audit,
differs on one line: its determinism arm reports 21,469 bytes before and 27,835 now, because every
chromosome carries its allele-gain record, and the result is identical on re-run. The chain started
before two late edits, an explanatory string for a file with no intensity column and the page badge;
neither touches scoring, and the pipeline self-checks pass on the final code.

**A correction to 5.34.0.** The record said the alleles name the losses on the refused chaotic cells
and that lifting the stage refusal would report them. It would not. With the stage declared, the
genome-level zygosity of the two most affected cells still reads unknown and the allele count is
gated on a diploid call, so 0 of the 23 losses are named, and the sample-level damaged verdict says
no parent is named on such a cell. Three gates stand in the way, not one. The statistic is not what
blocks them: on those cells the heterozygous share is 7 to 18 percent and the surviving parent's
share 79 to 91 percent.

---

## 5.34.0 "Homologue"

**The Mendelian channel is gated on both parents being seen, not on ploidy.** Its guard asked
only whether the genome is diploid, and a diploid genome that carries one parent throughout
passes that: a complete hydatidiform mole, or a parent's own array dropped into the sample slot.
On either, every chromosome reads the loaded parent's copy present and the other's absent, which
is true and says nothing about any interval. The guard now uses the same measured condition as
the allele count, at least two autosomes reading both parents at the markers where the loaded
parent is homozygous, and applies it only where the reference array is bulk, since against an
amplified reference the per-chromosome reading does not separate and the gate would refuse at
random.

**A chromosome the alleles read as missing one parent is no longer scanned for absence segments
inside it.** One event, one row. The copy-number scan already skipped whole chromosomes; the
absence scan did not.

**The command line prints the allele counts.** The page and the PDF carried them; `om origin`
printed only the channels that ran on top of them. Each whole chromosome with an absent parent,
or a mixed signal, now has its own row with the counts, under the channel name `alleles`.

**The band between the boundaries is reported.** A chromosome with 200 or more informative
markers, a heterozygous share between 0.20 and 0.45, and one parent's allele alone at 0.55 or
more is now a MIXED row: the counts, no parent named, not counted as an event. Of the 30 such
chromosomes on the Zuccaro cells, 13 clear the floor, 8 of them hand-called monosomies and 4
hand-called normal, so it is a flag for a reader and not a call. Six of the hand-called losses
the alleles do not reach sit exactly here.

**A two-parent example ships.** The bundled set had no oocyte donor, so the allele count could not
be seen on the site. Egg donor D and her blastomere embryo C, Cas9 injected at fertilisation and
hand-karyotyped with twelve monosomies, are now in the set, with the sperm donor, at every second
marker rather than every eighth: a per-chromosome count needs 200 informative markers and at an
eighth no chromosome reaches it. Her array is over the diploid ceiling and the run says so, which
is the rule below demonstrated on the material it was written for. The sample headline and badges
count these chromosomes beside the changes the call rate and intensity found, as "missing one
parent's copy by the alleles"; they stay out of the deviant-fraction bound, which protects the
dosage channel's self-reference and nothing the alleles use.

**Proved on the whole corpus before release.** Every harness the validation record cites, 27 in
all, ran on 5.33.1 and on this build against the same files: the GSE148488 trios at full caps,
the two blastomere series, the 13 moles, the GSE19247 sperm and blastomeres on both marker sets,
the 12 PGD families, the cell lines and karyotyped series, the CytoScan arrays, the 884 lab arrays
of all four folders, the trio calibration, the hand-karyotype comparison and the Germline audit.
Every run exits 0 on both. 23 logs are identical. Four differ, each by the change above: the
hand-karyotype comparison prints the counts on chromosomes it used to leave blank and names the
mother over the ceiling by the rule rather than by accession, the trio calibration prints the
excluded parent by the rule, the determinism arm's output grew by the new fields and is still
identical on re-run, and the Germline audit differs only in its output path.

**One rule for a parental array that is not one person.** Egg donor D of GSE148488 was excluded
by name in the trio calibration and accepted by the hand-karyotype comparison. Both now apply
`stage.parentOverCeiling`: a parental array over the diploid heterozygosity ceiling, scaled by the
panel the other parent defines, is two people or a contaminated reaction. The application reports
it as a limit on the run and withholds nothing, because the array's homozygous calls still make
markers informative and the allele count reads only those. With one parent loaded there is
nothing to judge against and the rule is silent.

---

## 5.33.1 "Gamete"

The footer links to the repository on GitHub, beside Documentation and Terms.

Also the dependency groups of 13 October: npm minor and patch (Mantine 9.7.1, vite 8.3.4, oxlint
1.87.0, plugin-react 6.1.2, types/node 26.6.5) and pip minor and patch (fastapi 0.143.0, uvicorn
0.54.0, anthropic 1.13.0, primer3-py 2.3.1). `tests/test_nl.py` checks the request shape against
the installed SDK, and passed on 1.13.0 in CI before the merge.

---

## 5.33.0 "Gamete"

**Progenitor is now Germline.** The tool rebuilds a parent's genotype from that parent's haploid
cells, and the old name said who the parent is rather than what the tool reads. Germline names
the source: the germ cells, read one meiotic product at a time, and the parent's germline genome
that comes back. Every route, page, PDF title, docs section, audit harness and record carries the
new name; `#/progenitor` and `#/progenitor-docs` still open the right pages. The reconstruction
mark inside an exported array file is unchanged, so a file written under the old name is still
recognised as a reconstruction.

**The allele count no longer runs on a genome that carries one parent throughout.** Found by
running the bundled Syngamy example with both donors set: the father's own bulk array, loaded as
a sample, is diploid and androgenetic, every chromosome reads his allele alone, and 5.32.0 put
eight "maternal copy absent" rows on it. Each is true and all are empty. The condition the method
rests on, a genome that carries both parents elsewhere, is now measured rather than assumed: at
least two autosomes must read both parents at the opposite-homozygote markers before any
chromosome of that genome is read as missing one. The genome-level class was tried first and
rejected, because a cell that has lost one parent's copy on half its chromosomes reads
gynogenetic or androgenetic as a whole, and excluding it by class threw away thirteen correct
calls. An androgenetic genome cannot reach the biparental boundary on even one chromosome; a
chaotic cell reaches it on every chromosome it kept. The Zuccaro comparison, rerun under this
gate:

| hand call, true parents loaded | the alleles, shipped pipeline |
|---|---|
| monosomy with a parent named, on the 27 arrays the tool scores (85) | same parent **78**, other parent **1**, declined 4, read as both copies present 2 |
| intact chromosome on those arrays (477) | a parent named on 2, both on one blastomere whose file copy number reads 0.8 to 0.9 there |
| monosomy on the 4 arrays the stage inference refuses outright (23) | not reported: a refused array reports nothing, by design |
| the Mendelian channel on the 78 | agrees on 78, declines on 0 |
| a different egg donor as mother | a parent named on 9 chromosomes of 682, 0 of them wrong; under 5.32.0 it was 37 |

Unchanged from 5.32.0 on the true parents, and the wrong-mother arm now collapses as it should: with
a mother who is not the mother, few chromosomes read both parents, so the condition fails and the
genome is left alone.

Exercised end to end on real arrays before release: the Germline example reconstruction in the
browser, the handoff audit on eight pronuclei of GSE148488 (his own arrays present, the maternal
pronuclei absent), the Germline accuracy audit (35 correct, 6 refused, 0 incorrect, unchanged),
and the command line on a trophectoderm cell with both real parents (eight chromosomes named,
each matching the hand karyotype).

---

## 5.32.0 "Monosomy"

**With both parents loaded, the alleles now find a whole-chromosome loss on a single cell that the
intensity cannot see, and name the parent whose copy is missing.** At markers where the parents are
homozygous for opposite alleles, a cell carrying both copies of a chromosome reads heterozygous,
and a cell carrying one parent's copy alone reads that parent's allele and nothing else. Dropout
cannot fake the second pattern: it removes a heterozygote's alleles at random, not one parent's
allele at every marker of a chromosome. The tool already tallied the heterozygous share at these
markers per chromosome (obligateHet.ts) and reported it without using it. It now also counts whose
allele remains, and a chromosome reading one parent's allele alone, on a genome that carries both
parents elsewhere, is reported as missing the other parent's copy.

The reason this was needed is measured. Zuccaro 2020 karyotyped every arrayed cell by eye and
recorded which parent's copy each monosomy lost. Of 111 whole-chromosome losses so recorded on
cells with both parents arrayed, 53 sit inside 0.2 log2R of the genome, where no intensity floor
can reach them, and the call rate on a one-copy chromosome of an amplified cell is ordinary. Those
chromosomes never reached the Mendelian channel, because that channel runs on events already
detected. On the same arrays, the allele count reads as follows:

| chromosomes | heterozygous share | surviving parent's share |
|---|---|---|
| intact, 490 | 0.355 to 0.960 | never above 0.627 |
| lost, 105 | 0.034 to 0.213 | never below 0.735 |

The boundaries are the ones obligateHet.ts already carried, 0.20 and 0.45, measured earlier on
68 arrays; the floor for naming a survivor is new at 0.70, inside the measured gap. Two bulk
parental arrays are required, because a reconstructed or single-cell reference is homozygous at
markers where the parent is not, and every such marker reads as the other parent's absence.

| hand call, true parents loaded | the alleles, shipped pipeline |
|---|---|
| monosomy with a parent named, on the 27 arrays the tool scores (85) | same parent **78**, other parent **1**, declined 4, read as both copies present 2 |
| intact chromosome on those arrays (477) | a parent named on 2, both on one blastomere whose file copy number reads 0.8 to 0.9 there |
| monosomy on the 4 arrays the stage inference refuses outright (23) | not reported: a refused array reports nothing, by design |
| the Mendelian channel on the 78 | agrees on 78, declines on 0 |
| a different egg donor as mother | 0 wrong parents named; the maternal-loss half is still found (34), the paternal-loss half is not |

The four refused arrays carry 23 of the 29 misses, and on every one of them the alleles read the
loss as plainly as on the scored arrays (heterozygous share 7 to 18 percent, survivor 79 to 91
percent). Whether a cell with eight to twelve monosomies should be refused as "no genome reads this
way" or reported chromosome by chromosome is a decision the stage inference currently makes for
the whole array, and it is left as it stands here. The one wrong parent and the two hand calls the
alleles read as intact are listed in `audit/zuccaro-table-s3-results.txt`.

**What the alleles do not say is the copy number.** One parent's allele alone is what a monosomy
reads, and it is also what an isodisomy reads: the other parent's copy is absent in both, and only
the intensity separates one remaining copy from two. So the new reading sets the absent parent
and leaves the copy number to the call rate and the intensity. A chromosome with an absent parent
and no intensity verdict is reported as a parental absence, with the one-or-two question stated,
which is as far as a hand karyotype of the same cell can go. The synthetic fixture's isodisomy
chromosome keeps its isodisomy finding and gains no loss. Where the allele count and the Mendelian
channel name different parents the row says unclear and shows both.

**The embryo summary read the wrong channel.** `audit/embryo/summary.ts` took the parent of a
whole-chromosome loss from the dosage rows, which on amplified material decline on most of them,
while the page reads the Mendelian rows. It now reads the Mendelian rows first, then the allele
count, then dosage.

**Lab sample identifiers were tracked, and the release guard did not see them.** The guard matched
the shape of an array filename and not the bare barcode, five digits, a dash and two digits, so
that shape sat in the audit narratives, the per-array result tables and the regions scripts from
13 August. The tables are now untracked and live under `audit/local/` on the machine holding the
arrays, beside a map from pseudonym to prefix; the narratives and scripts name lab experiments by
pseudonym (S01 to S24); and the guard refuses the bare shape, with the boundaries that keep a DOI,
a coordinate range and a UUID from matching it. The history is not rewritten: a public repository
does not forget, and the guard's own note says so.

---

## 5.31.1 "Capacitation"

**The free-text parser moves to the 1.x Anthropic SDK.** `messages.create` in 1.0 and later takes no
`temperature`; the call passed `temperature=0`, which under 1.x is a `TypeError` rather than an
`APIError`, so it would have escaped the handler that turns a provider failure into a readable
refusal and surfaced as a 500. The pin was held at 0.122.0 for that reason. The reply shape, which
`temperature=0` plus a code-fence regex used to approximate, is now stated to the API as a JSON
schema in `output_config.format`: five keys, each required and nullable, matching the prompt one
for one. The fence regex stays as the defensive path.

`tests/test_nl.py` checks the request against the installed SDK's own `Messages.create`
signature, so a parameter the SDK drops fails in CI instead of on a live key, and checks that the
schema names exactly the keys the prompt asks for. One live call runs under `RUN_LIVE=1` with a key.

Also: the npm minor and patch group of 28 September (Mantine 9.6.2, vite 8.3.1, oxlint 1.85.0).

---

## 5.31.0 "Capacitation"

**Two thresholds were measured on one chemistry and applied to every other, and each refused real
material.** A newborn's own gDNA was refused as "not a genome". Every trisomy on bulk DNA was
refused as too small to be a chromosome. Both are now properties of the panel and the material in
front of the tool.

### The diploid ceiling refused undamaged bulk arrays

The stage inference rejected any array over 25% heterozygous, a figure derived from one panel's
16.8% rate plus drop-in. Heterozygosity is a property of which markers a panel carries:

| panel | bulk heterozygosity |
|---|---|
| Axiom GPL28377 | 0.141 to 0.170 |
| Affymetrix 250K Nsp GPL3718 | 0.201 to 0.308 |
| Illumina CytoSNP-12 GPL13829 | 0.301 to 0.316 |

On two of the three, a normal bulk array sits above the ceiling. A newborn's gDNA at a 96.9% call
rate and 30.8% heterozygous read `failed`, and so would every bulk parent of the twelve PGD
families. The ceiling and the dropout anchor now scale with the parental array's heterozygosity,
which is measured on the same panel as the sample. They scale up only, because a parent's own
dropout can only depress its own figure, and they are capped at twice the anchor.

**The stage rungs are deliberately not scaled.** Scaling those too moved one bulk array of the
stress corpus onto an amplified rung, where the relationship verdict is withheld, and the tool
stopped warning that an array had been put in its own parental slot on one run in eight. The battery
caught it; a check now pins both halves.

This also corrects a claim in the validation record. Two of four two-person mixtures were said to be
refused by the stage inference. They were refused by this ceiling, which also refuses undamaged
arrays on that panel, so it was never evidence of mixture detection.

### The magnitude floor refused every trisomy on bulk DNA

A whole-chromosome call needs both a significant z and a shift of at least 0.40 log2. That 0.40 is
there because four arrays of ONE biopsy disagree with each other by 0.33, which is an amplification
artefact. Bulk DNA does not carry it. Measured on Affymetrix CytoScan 750K miscarriage material:

| | |
|---|---|
| a stated trisomy shifts by | 0.299 to 0.357 |
| one array's own spread between chromosomes | 0.0155 |
| largest drift on any autosome of 60 stated-normal arrays | 0.070 |

So the floor sat above every real positive on the chemistry. It now follows the material: 0.40
amplified, 0.14 on bulk, the latter twice the worst measured drift and under half the weakest
positive.

| stated, 189 bulk arrays | 5.30.1 | 5.31.0 |
|---|---|---|
| trisomy 13 | 0/21 | 20/21 |
| trisomy 16 | 0/20 | 18/20 |
| trisomy 18 | 0/7 | 7/7 |
| trisomy 21 | 1/18 | 18/18 |
| trisomy 22 | 0/20 | 20/20 |
| **all gains** | **1/86** | **83/86, 96.5%** |
| triploidy | 20/23 | 20/23 |
| 45,X | 0/20 | 17/20 |
| stated free of variation, clean | 58/58 | 58/58 |

### Three series, and a reader for a fourth file format

GSE207887 (189 bulk miscarriage arrays), GSE163799 (23 with a stated microduplication) and GSE21732
(48 embryos of a balanced t(2;20) carrier with both parents, one published karyotype per sample).
`audit/cytoscan/convert.py` reads the Affymetrix Command Console binary that carries them: log2
ratio, genotype calls, and a B-allele frequency computed by clustering each marker's raw A and B
signals across the cohort, because the file's own BAF column is empty.

Triploidy is emitted on real material for the first time: 20 of 23 stated cases, with no false
triploidy on any of the 58 negatives.

### Chromosome X was being written out as chromosome Y

`audit/cytoscan/convert.py` mapped the numeric chromosome codes in a Command Console file with a
fixed table: 23 to X, 24 to Y, 25 to MT. Those numbers are not a convention. A CytoScan 750K file
numbers chrX as 24 and chrY as 25 and carries no 23 at all, and states exactly that in its own
`Chromosomes/Summary` dataset. So every chrX marker of both CytoScan series was written out as
chrY, and chrY itself was written as mitochondrial. The converter now reads the names the file
states and records them beside the markers.

Autosomes were never affected, and no autosomal result moves: gains stay 83/86, triploidy 20/23,
the 58 negatives stay clean. What was affected was everything that reads a sex chromosome, which on
that corpus was reading the wrong one.

chrY carries no genotype calls on that platform: its genotyping algorithm calls chrX and the
autosomes and leaves chrY alone. Its 4,135 copy-number probes are now carried through staging as
intensity with no genotype, rather than dropped for having no call.

### One X is a male or a monosomy, and chrY is what decides

The sex call read chrX heterozygosity alone. A 46,XY male and a 45,X female both carry one X and
neither is heterozygous outside the pseudoautosomal region, so every 45,X read as male and no
monosomy X could be reported. `web/src/sexChromosome.ts` measures the copy number and consults
chrY, and chrX now carries an intensity measurement like any other chromosome.

| measured on 189 bulk arrays with a stated karyotype | log2 |
|---|---|
| chrX, one copy (20 stated 45,X and 26 normal males) | -0.49 to -0.63 |
| chrX, two copies (33 normal females) | -0.05 to +0.01 |
| chrY minus chrX, normal male | +0.09 |
| chrY minus chrX, stated 45,X | -1.78 |
| chrY minus chrX, normal female | -2.25 |

chrY is judged against the array's OWN chrX rather than an absolute level. The threshold measured
on a panel that genotypes chrY sits inside the male cluster on a panel that does not, and calling
it absolutely named four normal males a monosomy. Both sex chromosomes are single-copy in a male,
so the array carries its own reference.

45,X is now called on 17 of 20 stated cases, with no array of the other 144 called a monosomy. The
three not called read TWO X copies with female heterozygosity, 0.79 to 0.85 of their own autosomal
rate: whatever the karyotype of the pregnancy, those three arrays are not reading one X.

Three gates stay shut. The question is not asked of material that is not expected to carry two of
each chromosome, so a pronucleus carrying one X is not a monosomy. The intensity-only chrY path is
open to bulk DNA only, because the array that reads chrY at -0.10 while genotyping none of it is an
amplified single cell. And where chrY cannot be measured at all, the tool reports one X and says
that a male karyotype and a monosomy are not separable on that file, rather than naming the
commoner one.

### Limits that now carry numbers

- A segment under 2,400 markers is not reported, which is 8.3 Mb on the densest panel here and
  34.3 Mb on the sparsest. The 15 stated microduplications are 0.6 to 2.6 Mb, so 0 of 15 are
  reported and none could be. On 43 further bulk arrays stated to carry a pathogenic CNV of
  unstated size, the tool reports an imbalance on 8 and a SEGMENT on 1. The class is exercised on
  stated-positive material for the first time, and what it measures is the floor.
- A sex chromosome constitution is reported only on material expected to be diploid, and 47,XXX
  and 47,XXY are emitted by the same rule but have no stated case in any corpus here, so neither
  has been measured.
- On GSE21732 the tool refuses 45 of 51 arrays on call rate, calls 2 of 6 listed whole-chromosome
  events on the rest, and reports nothing on the four normal and balanced-carrier arrays.

## 5.30.1 "Isodisomy"

**Clustered rates now carry both ends of their interval.** The uncertainty record said that a
cluster-robust interval measured 3.5 to 5.8 times wider than the naive one, and left the reader to
apply that factor. A factor measured on a different arm is not a correction. Where observations
share an array, `audit/intervals.ts` prints the Wilson interval over all observations and the
Wilson interval over the arrays, which are the two ends between which the true interval lies.

| claim | k/n | independent | by array |
|---|---|---|---|
| trio-resolved attributions correct | 8/8 | 67.6% to 100% | 4/4 arrays, 51.0% to 100% |
| false positives, adult donors | 0/242 | 0% to 1.6% | 0/11 arrays, 0% to 25.9% |
| false calls, euploid lines and donors | 1/1584 | 0% to 0.4% | 1/72 arrays, 0.2% to 7.5% |
| all parental calls correct | 263/263 | 98.6% to 100% | cluster count not recorded |

Two arms were marked clustered and are not: the mirrored-loss arms are twelve arrays carrying one
constructed event each, so their intervals stand as printed. The row for all parental calls says its
cluster count is not recorded rather than borrowing one from another arm.

The rates 5.30.0 measured are in the table too: 0 heterozygosity-loss findings on 144 one-complement
genomes bounds that rate at 2.6% per genome, isodisomy flagged on 4 of 4 accepted arrays, 100 of 100
moles read as one parental contribution, and 3 of 4 two-person mixtures tripping a signal.

Narrowing the genuinely clustered rows needs a cluster bootstrap over arrays, and that needs each
array's own numerator and denominator. The harnesses emit the pooled figure, so that is the open
item. Nothing in `web/src` is touched by this release.

## 5.30.0 "Isodisomy"

**Heterozygosity-loss findings are measured against the array, not against the ploidy label.**
Uniparental disomy was reported on genomes whose ploidy the tool had refused to call, and a low call
rate was reported as a chaotic genome. Both were false findings on material whose answer is known.

### Runs of homozygosity had no self-reference

`detectUpd` reported any homozygous run past 13.5 Mb. The run-finder admits heterozygotes up to 5% of
markers, so on an array whose own heterozygosity sits near that rate a chromosome reads as one long
run whatever it carries. The only guard excluded a genome called `uniparental`, and a genome whose
ploidy was refused, `unknown`, went straight past it.

It now carries the three bounds `detectLoh` already had, with no new constant: a background
heterozygosity of at least `LOH_MIN_BACKGROUND_HET`, a run long enough to expect
`LOH_MIN_EXPECTED_HET` heterozygotes at that background, and a depletion of at least `LOH_DEPLETION`
against it. Driven with the ploidy call withheld on genomes whose answer is known
(`audit/upd-premise.ts`):

| set | arrays | findings, 5.29.0 | findings, 5.30.0 |
|---|---|---|---|
| GSE12713 complete moles, monospermic | 100 | 2,200 | **0** |
| GSE19247 single sperm | 29 | 384 | **0** |
| GSE148488 pronuclei | 15 | 163 | **0** |
| GSE148488 adult donors, segmental | 12 | 4 | 0 |
| GSE60909 parents and grandparents, segmental | 32 | 13 | 2 |
| GSE18932 stated isodisomy, on the stated chromosome | 8 | 8 | 7 |

Every finding on a one-complement genome is false by biology. The isodisomy array that drops expects
380 heterozygotes on chr8 at its own 5.8% background, under the 400 the bound was measured at, and
the stage inference refuses that array at a 38.1% call rate before any finding is reported.

Blocking `unknown` outright was not the fix. All eight arrays of the only outside isodisomy control
read `unknown`, and blocking them removes every true call.

### A low call rate was reported as a complex genome

`detectComplex` fired on deviant autosomes or on a call rate under 0.70. Its contract is that it
describes the genome and not the array, and `integrity.ts` already reports a low call rate as a
damaged sample. The call-rate path asserted a chaotic genome on arrays whose karyotypes say
otherwise:

| arrays the tool accepts | 5.29.0 | 5.30.0 |
|---|---|---|
| GSE18932 normal-karyotype blastocysts, with a complex call | 2 of 2 | 0 of 2 |
| GSE18932 isodisomy cell lines, false findings | 4 complex, 13 segmental UPD | 0 |

It now fires on deviance only. The dosage channel still refuses self-reference under that call rate,
read from the array rather than from the finding.

### Across 600 arrays

`audit/coverage.ts`, the same 600 arrays in both releases. Only the classes changed here moved:

| class | arrays, 5.29.0 | arrays, 5.30.0 | instances, 5.29.0 | instances, 5.30.0 |
|---|---|---|---|---|
| segmental uniparental disomy | 282 | 36 | 2,976 | 178 |
| whole-chromosome isodisomy | 61 | 15 | 244 | 35 |
| complex or chaotic genome | 170 | 12 | 170 | 12 |

Monosomy, trisomy, segmental deletion, copy-neutral LOH and haploidy are identical, and the 12 adult
donors carry no class a healthy adult cannot.

The full regression battery, 19 harness runs on the same inputs as the last full run, reads
identically in 17 of 19 logs. The handoff audit gains one line, the new mixture gate, reading the
same on a measured array and on a reconstruction. The determinism check still scores one array
identically twice, in a result 19,273 bytes long rather than 23,219, because the removed findings
are no longer serialised.

### What a file without intensity cannot show is stated

On genotype-only input a gain is invisible and a loss reads the same as isodisomy. The run now says
both as a limit, and a disomy finding made without intensity is reported as loss-or-isodisomy.

### Mixed samples: stated, not gated

Every sample carries a `two-person mixture` gate reading `report_only`, not tested. No gate ships
because none could be validated: excess-heterozygosity checks see only contamination above 5 to 10%,
and the array method reads B-allele frequencies against population allele frequencies (Jun et al.
2012, added to the verified citations). On six real mixtures of GM00323 (male) and GM00321 (female)
in GSE18932:

| | arrays | stage refused | sex call ambiguous | either |
|---|---|---|---|---|
| pure lines | 2 | 0 | 0 | 0 |
| two-person mixtures | 4 | 2 | 3 | 3 |

The mixture that is 75% female trips neither.

### "0 of 47 monosomies" and "4 of 8 isodisomies" were refusals

Neither figure was a miss. All 47 karyotype-listed monosomies in GSE20975 and GSE18932, and 189 of
their 191 normal arrays, sit under the 40% call-rate floor, where the tool reports nothing and says
so. Four of the eight isodisomy arrays sit there too, at 36.4 to 39.4%. The other four are flagged
4 of 4, as they were in 5.29.0. The floor is not moved to reach the refused ones.

### Also

- The whole-chromosome magnitude gate measures from `lrrNull.centre`, the origin `calibratedZ` uses,
  instead of a marker-pooled genome median that weights large chromosomes and is pulled toward an
  aneuploid one. Shifts moved by 0.001 to 0.013 and the 12-harness battery was unchanged.
- Comments in `parentage.ts`, `relatedness.ts`, `ingest.ts`, `scoreSample.ts` and `Syngamy.tsx` state
  the constraint rather than its history. No behaviour change.
- Harnesses: `cellline-truth` takes line sex from Cellosaurus (CVCL_7280, CVCL_7279) instead of a
  series field that contradicts itself; `karyotype-truth` and `cellline-truth` score a refusal apart
  from a miss. Added `upd-premise`, `karyotype-truth`, `cellline-truth`, `mole-genotype`, `coverage`,
  `detection-limit`, `intervals`, `pgd-families` and the GPL3718 converter.

## 5.29.0 "Plasmogamy"

**The Progenitor handoff could not complete.** A reconstructed parent was refused by Syngamy before
a single call was made, so the one artefact the two halves of this tool exist to pass between them
never crossed. Two bugs, one in each half of the crossing.

### A reconstruction is zero percent heterozygous by construction

Progenitor builds a parent from haploid meiotic products, and it can only assert that parent's
HOMOZYGOUS sites. A marker where the products disagree is exactly a marker where the parent is
heterozygous, and no single haploid product carries both alleles, so there is nothing to write
there. `inferredReference.ts` therefore emits `AA` and `BB` and never `AB`, which is correct and is
what the Mendelian channel wants: a marker counts for a parent only where that parent is homozygous.

`gates()` read the resulting 0.000000 heterozygosity as its `genome-wide LOH` signature, a candidate
abnormal fertilisation, and returned `exclude`. A parent array that fails its own gates stops the
run, on the reasoning that every channel below measures against it. So the refusal was correct
machinery pointed at the wrong kind of file.

The mark that separates the two was already written into the file by Progenitor and already read on
drop by Syngamy. It never reached the gates. It does now, and only two gates consult it:

| gate | as a measured array | as a reconstruction |
|---|---|---|
| call rate | usable | usable |
| het-to-hom asymmetry valid | usable | **report_only** |
| genome-wide LOH | **exclude** | **report_only** |
| heterozygosity plausible | usable | usable |
| numeric genotype coding | report_only | report_only |
| sex call | report_only | report_only |

Both changed gates ask about heterozygosity. Every gate that asks about the DATA is untouched, and
`audit/handoff-truth.ts` asserts that: `gates unrelated to heterozygosity that changed: 0`.

### The mark was read and then thrown away

`isInferredFile` fires on drop and calls `patch(e.id, { inferred: true })`. That queues a state
update, while the profiling loop immediately below iterates the same LOCAL entry objects. So the
gates were told the file was measured on the very run that had just identified it as a
reconstruction. The flag is now set on both.

### It was opened, not weakened

A gate can be made to pass by lowering it. The reconstruction has to still work after crossing, and
that is scored against the man himself, who was never given to it. Built from 8 paternal pronuclei
at a marker depth the module chose without seeing him:

| array | verdict | non-parental rate |
|---|---|---|
| his own array, replicate 1 | parent genome present | 0.0277, against 0.0119 explainable |
| his own array, replicate 2 | parent genome present | 0.0431, against 0.0145 explainable |
| maternal pronucleus | no parental contribution | 0.1451 |
| maternal pronucleus | no parental contribution | 0.1379 |
| maternal pronucleus | no parental contribution | 0.1482 |

His own arrays sit at 0.028 to 0.043 and every genome that is not his at 0.138 to 0.148.

### Also in this release

`audit/progenitor.ts` had not run since the corpus changed file naming: it looked for `.CEL.txt.gz`
and the arrays are `.probes.gz`. It reads either now, and the audit it performs, a man's genotype
rebuilt from his sons' pronuclei and scored against his own array, returns **35 correct, 6 refused,
0 incorrect**. `audit/progenitor-report.ts` read `build_info.py` from the wrong directory and so
could not write its record at all.

New harnesses, each against an answer stated by someone other than this tool: `handoff-truth`
(the crossing above), `mole-truth` (13 complete hydatidiform moles), `blastomere-truth` (within-embryo
agreement, where identity must be 1:1 and copy number must not be), `duplicate-truth` (the same DNA
twice), `meiotic-segregation` (sperm are 1:1 X to Y, an egg carries no Y), `panel-truth`,
`gse19247-relatedness`, and `gse19247-detection`.

---

## 5.28.0 "Gene Conversion"

**Detection and attribution put to real data with a known answer, including a public study from
another laboratory on a third array chemistry.** One shipped bug fixed, one converter defect found
and fixed, and one sensitivity limit measured rather than described.

### The bug: a parent named on a genome whose ploidy was refused

The Mendelian channel was gated on `!zygosity.startsWith('uniparental')`. That expression reads as
"biparental" and is not: it is also true for `unknown`, which is the tool DECLINING to say how many
parental contributions are present. A refusal is not a negative answer, and the comment directly
above that line says the channel names the WRONG parent on a one-parent genome.

`knownBiparental` replaces it, and the distinction is named once rather than inlined. On a
genotype-only export the old gate produced 4 named parents at zygosity `unknown`; it now produces 0.

Verified against every harness that carries known truth, before and after:

| | before | after |
|---|---|---|
| zygote origin, 14 pronuclei | 11 correct, 0 wrong | identical |
| parental power, constructed mirror losses | 12/12 and 10/12, 0 wrong | identical |
| replicates, 14 groups over 42 arrays | 14/14 zygosity, 0 contradictions | identical |

Nothing that was already right changed.

### Attribution, against truth computed outside this tool

`audit/attribution-truth.ts`. Where the father is homozygous for one allele and the mother for the
other, a normal child is obliged to be heterozygous; if a region carries only the mother's allele
the paternal copy is the one that went. That is decided in a few lines over both parental arrays and
never consults the scorer.

| | |
|---|---|
| real events where the trio could answer | 8 |
| **correct** | **8** |
| wrong | **0** |
| named nothing where the trio could answer | 0 |
| pronuclei, one complement by dissection, parents named on them | **0 over 15 arrays** |

The margins were not close: 479 to 1, 1115 to 8, 235 to 1. Two further events sat just under the
200-marker floor this harness demands, at 109 and 112 informative markers, and read 109 to 0 and
112 to 0 with the tool calling paternal on both.

**The truth reproduces the source paper without being told it.** Every chromosome 6 loss lands on
the PATERNAL side, and chromosome 6 is where Cas9 cut EYS on the allele the father carried.

One pronucleus in the control arm is the case the fix was for: 12 events, zygosity `unknown`, one
parental complement by the dissection. Nothing is named on it.

**The reciprocal arm is vacuous and is reported as such.** No interval was named by BOTH the
father-loaded and mother-loaded runs, so its zero contradictions rest on nothing. When the mother is
loaded against a paternal loss the answer is the unreliable direction and the tool withholds, which
is correct behaviour and also leaves the test with nothing to compare.

### Detection, and the question was overdetection

`audit/detection-truth.ts`. A living adult gamete donor carries no autosomal whole-chromosome loss,
so their arrays are a specificity set that costs nothing and assumes nothing.

| | |
|---|---|
| bulk adult donors | 11 arrays, 242 autosome observations |
| **whole-chromosome false positives** | **0** |
| per-autosome false positive rate | **0.00000** |

Sensitivity with a position attached, on the same series: Cas9 cut EYS, which is on chromosome 6.

| | |
|---|---|
| arrays carrying an event on chr6 | 9/40 = 0.225 |
| mean over the other 21 autosomes | 1.24/40 = 0.031 |
| **enrichment** | **7.3x** |
| **chr6 rank** | **1 of 22** |
| chr6 segments spanning the cut site | 6 of 16, identical under GRCh37 and GRCh38 |

**Chromosome 19 ranks second at 8 of 40, and that is not a random runner-up.** chr19 is the
chromosome whose technical replicates disagreed and forced `COPY_SHIFT_FLOOR` into existence in
5.20.0. A known artefact-prone chromosome sitting just behind the targeted one is a caveat on this
result, not a footnote to it.

Structural validity, which is a separate question from whether a call is right:

| | arrays | threw | structurally invalid events |
|---|---|---|---|
| GSE148488 and the laboratory corpus | 116 | 0 | **0** |
| GSE19247, third chemistry | 180 | 0 | **0** |

Start past end, coordinates off the end of the chromosome they claim, non-finite numbers, zero
markers behind a call, duplicate loci, and per-array counts no genome could carry. None occurred.

### A public study, another laboratory, a third array chemistry

GSE19247 carries 367 more arrays on GPL8855, a different chip from the GPL6985 arm used in 5.26.0,
and it carries both halves of the question in one series: 247 lymphoblasts of a karyotype-confirmed
trisomy 21 individual, and 69 lymphoblasts of two euploid reference pedigrees prepared the same way
on the same chips. `cluster.py` now reads either platform's manifest schema; the GPL6985 path was
checked to be unchanged to the address before anything ran, 342,946 of them, `array_equal` true.

**The first run of it was wrong, and the cause was this repository's converter.** Sensitivity came
back 0 of 58 while chromosome 21 was called on 8 of 25 EUPLOID cells: inverted. `toprobes.py` built
its per-marker reference as the median across every array in the series, and GPL8855 is 247 trisomy
cells out of 367. A median does not survive a 67 percent majority, so on chromosome 21 the reference
WAS the trisomy level. Measured, as chr21 log2R minus each array's own median:

| | with the all-array reference | with a blood reference |
|---|---|---|
| trisomy 21 | +0.2131 | **+0.5457** |
| euploid Coriell 1463 | -0.3774 | **-0.0060** |
| euploid Coriell 1423 | -0.3841 | **-0.0218** |

log2(3/2) is 0.585. The separation was 0.590 the whole time: the biology was intact and only the
OFFSET was wrong, which put the trisomies at +0.21, under `COPY_SHIFT_FLOOR`, and never called.
`--ref-match` now names the arrays the baseline is built from. It is set to the blood samples, a
different family and tissue from either scored group, so the reference and the test cannot share
their errors. GPL6985 was never affected: its trisomy share is 32 percent and its median stayed
euploid.

With that corrected, false positives on euploid material fell from 22 to **5 over 2,134 autosome
observations**, and chromosome 21 on euploid cells went from 11 calls to **0**.

### The limit, measured rather than described

Sensitivity on that series remains **0 of 58**, and the reason is not the threshold being slightly
wrong. `Z_CHROMOSOME` compares a chromosome against the spread of the SAME ARRAY's other
chromosomes. On these single cells, at a 0.67 call rate, that spread is about 0.28 log2 units, an
order of magnitude above a clean array's, so a textbook trisomy at +0.54 reaches z = 1.91 against a
threshold of 5.49.

**No threshold separates them.** Over 880 euploid autosome observations, where every reading is
noise by construction:

| cut | trisomies caught | euploid false calls |
|---|---|---|
| 1.5 | 35/40 | 209/880 |
| 2 | 16/40 | 144/880 |
| 3 | 2/40 | 54/880 |
| **5.49, shipped** | **0/40** | **0/880** |

Euploid noise reaches 5.34 and the strongest trisomy reaches 2.56, so the two overlap outright. The
shipped value is the only one that buys silence rather than false calls, and silence is the right
purchase.

**Where the information actually lives.** Between arrays, not within them: trisomy chr21 sits at
+0.5457 and euploid at -0.006, which is a clean group separation and is why the numpy cohort
analysis of this same data reaches AUC 0.9991. A per-array instrument cannot reach a cohort
statistic. Closing this gap needs a reference cohort, which is a design change and not a constant.

So, on heavily amplified single cells, this tool reports nothing rather than reporting wrongly. That
is a real limit on what it can be used for and it belongs beside the specificity numbers above, not
under them.

### Three harness defects found, all in this repository's own test code

None reached a conclusion, and each was caught by a result looking wrong rather than by a check
failing. Recorded because the pattern matters more than the individual mistakes.

| | effect |
|---|---|
| a whole-chromosome row's count read as `markers`, which is named `informative` | 35 valid calls reported as structurally invalid |
| the converter reference above | an entire external validation inverted |
| the verdict-to-parent mapping reimplemented as a regex, against a vocabulary that does not exist | 8 correct attributions scored as silence |

The third is now `defects.parentNamed`, the shipped function both other surfaces already use, whose
switch is exhaustive so an unhandled verdict is a compile error rather than a silent null.

---

## 5.27.0 "Resolvase"

**The three limits 5.26.0 named were attacked with real data instead of being restated.** One of
them was not a limit at all: it was two bugs in shipped code, and the second was introduced by the
fix for the first. The other two are real, and are now measured rather than asserted.

### The zygosity boundary, where 5.26.0 blamed the wrong component

5.26.0 concluded that the converted B-allele frequency was broken and that the tool was therefore
untested. `audit/baf-shape.ts` checks that conclusion against something no threshold here can move:
a marker CALLED AB sits in the heterozygous cluster, so its B-allele frequency must be 0.5.

| | AB fraction | BAF at AB calls | homozygotes on an exact 0 or 1 | homBand |
|---|---|---|---|---|
| GSE148488 adults, bulk | 0.1549 | **0.5035** | **0.0%** | 0.0020 |
| GSE148488 children | 0.1700 | **0.5017** | **0.0%** | 0.0034 |
| GSE19247 blood, bulk | 0.1651 | **0.4886** | 85.2% | **0.0000** |
| GSE19247 lymphoblasts, single cells | 0.0703 | **0.5036** | 70.5% | **0.0000** |
| GSE19247 sperm, single cells | 0.0548 | **0.4919** | 79.5% | **0.0000** |

The scale is correct on both platforms, and bulk material agrees across them at 0.1549 against
0.1651. **So the 5.26.0 conclusion was wrong.** The real mechanism is narrower and it is a property
of the tool, not of the file: `HET_BAND_EXCESS` subtracts the mid-band mass at HOMOZYGOUS calls, and
that quantity only exists when the genotype and the B-allele frequency were derived independently.
Affymetrix calls genotypes with one algorithm and computes the allelic ratio with another, so the
two disagree at 0.2 to 0.3 percent, and that disagreement IS the noise floor. A cluster-file BAF is
a function of the same theta the genotype came from, so a marker called homozygous cannot read
mid-band and the floor is structurally 0.0000.

**The bug.** The branch read a zero floor as "this array has no amplification smear to correct for"
and applied the UNAMPLIFIED boundary to single sperm cells, the most heavily amplified material in
the series. Absence of a floor and inability to measure one are different facts, and the code had no
way to tell them apart. Now it does, from the share of homozygous calls pinned to an exact endpoint:
`BAF_CLAMPED_FLOOR`, 0.0 percent on Affymetrix against 70 to 85 percent on a cluster file.

**The second bug, which was the first fix.** Sending those files to the genotype fallback instead
made the platform worse, not better:

| converted GSE19247, 58 arrays of known ploidy | right | WRONG | refused |
|---|---|---|---|
| as shipped in 5.26.0 | 35 | **23** | 0 |
| after detecting the clamp and using the genotype fallback | 20 | **38** | 0 |
| after refusing the middle of that fallback | 12 | **7** | 39 |

The fallback split at half the loaded parent's heterozygosity with no gap. Measured as a share of
that heterozygosity, single sperm cells sit at 0.322 and single lymphoblasts at 0.414 with OPPOSITE
true answers, because what put them there is dropout rather than ploidy. No threshold placed between
0.322 and 0.414 means anything; a boundary that reads the sperm right reads the lymphoblasts wrong
for the same reason. Bulk blood sits clear of both at 0.971, more than twice the lymphoblast
figure, and is the one material of the three still answered: 3 of 5, with 0 wrong and 2 falling in
the refused gap.

`GT_FALLBACK_HAPLOID_MAX` and `GT_FALLBACK_DIPLOID_MIN` refuse the middle, which is the shape
`HAPLOID_MAX` against `DIPLOID_MIN` and `ONE_PARENT_HAPLOID_MAX` against `ONE_PARENT_DIPLOID_MIN`
already have. Amplified material with no usable B-allele frequency now gets no zygosity call at all,
and says so.

**AND IT IS A TRADE, NOT A CLEAN WIN.** The build answers 58 of 58 and gets 23 wrong; this answers
19 and gets 7 wrong. The 30 single lymphoblasts it used to call correctly are now refused outright.
Those 30 were right by coincidence rather than by measurement: the flat unamplified boundary of 0.08
happens to sit just under their band of 0.0903, and the same boundary on the same platform produced
all 23 wrong sperm calls. A coincidence that holds on one material and fails on another is not a
validated call. Fewer answers and a third of the errors is the right side of that trade for a tool
whose output decides which parental allele an embryo inherited.

Affymetrix is unchanged to the array: 11 of 15 pronuclei, 22 of 25 children and 12 of 12 adults
before and after, including a pre-existing single wrong pronucleus call that this release does not
touch and does not explain.

Both are pinned by checks that FAIL against the previous code, verified by reverting each in turn.
Every existing check passed against both bugs, which is the same way the genome-level class
inversion survived in 5.25.0: the fixtures had no case where the two differed.

**The boundary itself is still validated on one platform only.** Testing it needs a second series
with independently derived genotypes and B-allele frequencies, and a cluster-file export is
structurally not that whatever is done to it. What changed is that the tool now detects when the
correction cannot be computed instead of silently substituting a boundary that does not apply.

### What the zygosity change cost on the platform it was already right on

Nothing measurable. `audit/replicates.ts`, 14 groups and 42 real arrays, before and after:

| | before | after |
|---|---|---|
| same zygosity | 14/14 | 14/14 |
| same integrity verdict | 14/14 | 14/14 |
| same whole-chromosome set | 14/14 | 14/14 |
| same segment set | 13/14 | 13/14 |
| same named parents, by chromosome | 13/14 | 13/14 |
| one locus given two different parents | 0 | 0 |

That matters more than it looks. The fix changes a branch every array passes through, and the
platform it was aimed at is not the platform the tool is used on. An improvement on a second series
that quietly degraded the first would be a bad trade whatever the second series said.

### Generation inversion: the limit is real, and now it is measured

The claim in `relatedness.ts` is that direction cannot be recovered from two genotype files, because
under Hardy-Weinberg the parent-child joint distribution is exchangeable. That is true and it is
about a PAIR. The standard configuration for this tool loads both parents, so a third array exists,
and a third array is not covered by the theorem: a mother is her child's parent and a stranger to
the child's father. `audit/generation-inversion.ts` scores every complete trio in both directions
and asks whether that difference is visible.

**It is not.** Over 8 complete trios:

| | correct run | inverted run |
|---|---|---|
| opposite-homozygote rate, second array against the sample | 0.0187 to 0.1239 | 0.0653 |
| window floor, same pair | 0.0300 to 0.1050 | 0.0750 |

Both inverted values sit INSIDE the correct range, so neither statistic separates. The reason is the
same one that limits every other relatedness question here: in the correct configuration the second
array is compared against amplified material, and amplification manufactures opposite homozygotes
out of a real relative faster than unrelatedness does out of a stranger.

The one-parent arm is the control and separates nothing either, which is what the theorem predicts
and what keeps the two-parent result from being an artefact of the setup. The docstring stands as
written.

**The honest weakness of this measurement**: the series carries one sperm donor and one egg donor,
so the inverted arm is a single pair measured eight times. Its two numbers are exact repeats. A
second series with more donors would be worth more than more trios from this one.

Worth recording separately: across the 8 inverted runs the tool still named 2 parents, against 8
named across the 8 correct ones. Nothing refuses an inverted run.

### The relationship verdict, which was saying the same word for opposite facts

`audit/relationship-separability.ts`, 106 children and 318 pairs, every child against its manifest
parent, against a SECOND array of that same parent as a control, and against a donor who is not its
parent by identity rather than by accession. The replicate control tracks the true parent in every
material, which is what makes the stranger arm about relatedness and not about batch.

| material | true parent | a stranger | separable |
|---|---|---|---|
| bulk | 0.0032 to 0.0142 | 0.0531 to 0.0574 | yes, +0.0389 |
| blastomere | 0.0213 to 0.0497 | 0.0679 to 0.1068 | yes, +0.0182 |
| single-cell | 0.0139 to 0.0487 | 0.0641 to 0.0908 | yes, +0.0154 |
| trophectoderm | 0.0056 to 0.0749 | 0.0545 to 0.1177 | NO, they overlap |

Three of four separate, which reads like an argument for a per-material threshold. **It is not, and
the reason is in this repository already.** `audit/relatedness-by-material.ts` measured the same
question on different trios and found true blastomere parents reaching 0.0658 where these reach
0.0497. Pooling both independent samplings, a true blastomere parent reaches 0.0658 and a stranger
starts at 0.0679: a margin of 0.0021. That is not a threshold, it is two samplings that have not
overlapped yet. Only bulk holds across both, and `OPPOSITE_HOM_MAX` already is that number. **No new
gate is added.**

What the run does establish is narrower and was costing something real:

| blastomere, as shipped | verdict |
|---|---|
| against its own confirmed father, 9 arrays | 9x `unrelated` |
| against a stranger, 9 arrays | 9x `unrelated` |

The same word for opposite facts. That is worse than silence: a reader seeing `unrelated` on a
correct run has been told something false, and one seeing it on a wrong run cannot tell the two
apart. The verdict is now withheld on material that cannot carry it, with the reason given in its
place. The rate and the marker count are still reported, because those are measurements rather than
conclusions and a reader can weigh them.

**And the new check has a hole, named rather than left to be found.** The material it tests is the
SAMPLE's, because that is the array the tool infers a stage for, while the statistic depends on
whichever of the two arrays is amplified. In the intended configuration the parental slot holds bulk
genomic DNA and that is correct. Put an amplified array in the parental slot and a bulk one in the
sample slot, which is exactly the inverted configuration above, and a verdict is still reported on a
pair the statistic cannot read: a child and its own father come back `unrelated` at 0.0653. Keying
on the parental array's material instead was tried previously and refused two genuine parental
arrays, so it is not simply the missing half of this check.

### Known and not fixed

With zygosity `unknown` the Mendelian channel still runs, because it gates on
`zygosity.startsWith('uniparental')` and a refusal is not that string. So a genome whose ploidy this
release newly declines to call can still have a parent named on it, and the comment directly above
that line says the channel names the WRONG parent on a one-parent genome. It is pre-existing rather
than introduced here. It is not changed in this release because the candidate fix would also gate
the Affymetrix arrays refused by the call-rate floor, and the pronuclei path currently returns 11 of
14 correct with 0 wrong; moving it needs that measured first, not assumed.

---

## 5.26.0 "Heteroduplex"

**Every threshold in this tree was measured on one series, and until now nothing had ever asked
whether that mattered.** This release adds four harnesses that put the tool against known answers it
did not come from: a second public study on a different platform, the laboratory's own targeted
experiments, technical replicates, and the parental power question. No shipped code changes.

### A second study, a second laboratory, a second chemistry

GSE19247 (Vanneste 2009), Illumina rather than Affymetrix, roughly half the marker density, public.
`audit/gse19247/toprobes.py` converts it into the format the tool reads so `scoreSample` itself can
be run on it, rather than only the numpy side-analysis that already lived here.

**255 arrays, 0 threw.** Detection transfers:

| | |
|---|---|
| change found on chr21, karyotype-confirmed trisomy 21 | 16/82 |
| other chromosomes per array | 0.07 of 21 available |
| **chr21 rate against per-other-chromosome rate** | **0.195 against 0.003, a 65-fold enrichment** |
| those same cells read as diploid | 80/82 |
| blood, ordinary diploid tissue, read as diploid | 4/5 |

The pre-existing numpy validation also re-ran clean after every change made since it was written:
AUC 0.9991 over 83 trisomy against 27 control, chr21 ranking first of 22 autosomes.

### And one thing that is NOT validated, which is the point of running it

The converted B-allele frequency cannot support the zygosity call, and
`audit/zygosity-crossplatform.ts` is what establishes that rather than a hunch:

| set | band | homBand | excess |
|---|---|---|---|
| GSE148488 pronuclei, known haploid | 0.0359 | 0.0033 | 0.0327 |
| GSE19247 sperm, known haploid | 0.1362 | **0.0000** | 0.1362 |
| GSE19247 lymphoblast, known diploid | 0.0903 | **0.0000** | 0.0903 |

Two impossibilities. `homBand` is identically zero, because the piecewise map saturates at exactly 0
and 1, so the homozygous-cluster correction `HET_BAND_EXCESS` is built on cannot exist. And the
known HAPLOID sperm carry more mid-band mass than the known DIPLOID lymphoblasts, which is backwards.

So the run reading 20 of 23 sperm cells as diploid is a failure of the CONVERTER. It is not evidence
against the tool, and it is not evidence for it either: **the zygosity boundary remains validated on
one platform only.** The arm is kept and still printed, because deleting a failing arm is how a
limitation becomes invisible.

### The laboratory's own experiments, where the targeted locus is known before the array is read

`audit/lab-targets.ts`. Truth comes from the experimental design, matched on locus words rather than
on any sample identifier, and the directory is supplied at run time.

| group | usable | on target | other chromosomes per array |
|---|---|---|---|
| chromosome 16 targeted | 15 | 6 | 0.07 |
| HBB, chromosome 11 | 17 | 3 | 0.71 |
| experimental controls | 17 | n/a | 0.35 |
| karyotyped euploid 46,XY | 1 | n/a | 0.00 |

As a per-chromosome rate that is **0.40 against 0.0033 for chr16, about 120-fold**, and 0.18 against
0.034 for HBB, about 5-fold. The karyotyped euploid sample reports nothing at all. 61 arrays, no
crashes, on a tab-separated export the public series does not use.

### Same DNA, twice

`audit/replicates.ts`, over 14 groups and 42 arrays of GSE148488 where `_repN` names one biopsy run
more than once.

| | |
|---|---|
| same zygosity, same integrity verdict, same whole-chromosome set | 14/14 |
| same segment set | 13/14 |
| same material inferred | 11/14 |
| **one locus given two different parents** | **0** |

The material label is the least reproducible thing the tool prints, and the events are the most.

### Whether the tool can see both parents equally

`audit/parental-power.ts`, because a detector with unequal power answers a question about inequality
by construction.

Informative markers, paternal against maternal, over the usable trios: skew **1.058**, inside the
1.4 the shipped comparison already refuses beyond. On the pronuclei, where a whole parental
complement is genuinely absent, recovery is 0.9870 when the paternal side is missing and 0.7208 when
the maternal side is, and those intervals overlap at this n. On mirrored constructed losses,
paternal 12/12 and maternal 10/12 with **zero wrong parents either way**, against a negative control
of **0/12**.

That control was wrong in the first version and is worth recording: it selected "a donor who is not
the father", and since the corpus has exactly one sperm donor it fell back to the father himself, so
the control was the true arm again and passed 12 of 12 while proving nothing.

---

## 5.25.0 "Parthenote"

**A genome carrying only the mother was reported as carrying only the father.** For a zygote-stage
sample the genome-level class IS the answer, so this inverted the foundational call on every
maternal run. Found by putting every pronucleus of GSE148488 through the whole pipeline for the
first time, in `audit/zygote-origin.ts`.

### What it did

`classify` decided the class like this:

```
originClass = present ? 'androgenetic' : 'gynogenetic'
```

`present` means the LOADED parent's genome is present. Naming that androgenetic is right only when
the loaded parent is the father. Every surface of this tool supports loading the mother alone and
says so in its own comment: *either parent alone is enough, nothing below this line is paternal
except the label it is given*. The label was the part that never followed.

Measured on the seven maternal pronuclei, each resolved to egg donor B by linkage and loaded under
its true maternal role:

| | before | after |
|---|---|---|
| correct at genome level | 4/14 | **11/14** |
| **wrong parent** | **7/14** | **0/14** |
| silent | 3/14 | 3/14 |

All seven maternal pronuclei were reported androgenetic. They are gynogenetic. The eight paternal
ones were right for the wrong reason, since the hardcoded class happened to match.

Four sites were wrong: the uniparental class, its mirror, and two notes keyed on the class NAME
rather than on the loaded parent, so they inverted with it. One of those explained a duplicated
maternal genome as "two sperm".

### Why nothing caught it

**Every check in the repo loaded a paternal parent.** The whole suite passed against the bug, and
still passes against the fix. The new check scores one fixture twice, once under each role, and
requires the two classes to be mirror images. It fails on the exact previous behaviour.

### The arms should agree, and that is the fix working

The genome-level class is a property of the genome, not of which array was loaded. Loading the
mother says "her genome is all that is here"; loading the father says "he contributed nothing".
Both mean gynogenetic. After the fix the two arms agree on 13 of 14. Before it they disagreed on 12
of 14, precisely because one of them was inverted.

### The per-chromosome channel was never affected

`trio-calibration.ts` reports 0.8539 with zero wrong parents and that stands. It measures the
Mendelian channel directly, and `scoreSample` switches that channel OFF on a uniparental sample
because one genome-level statement is better than twenty-two rows repeating it. So the number
everyone quoted for the original use case was measured on a channel the original use case does not
run. That gap is what this release closes.

---

## 5.24.0 "Zona Pellucida"

**Every safety check this tool performed was displayed by nothing, and the wrong array in the
parental slot went unnoticed.** Until now every harness here asked whether the science was right.
This release asks a different question: what happens when the person driving it makes a mistake.
`audit/stress.ts` is the new suite, on real arrays throughout.

### The wrong array in the parental slot

Eight children of the published trios, each scored against five wrong files. Every file is a valid,
high-quality array of a real person; the only thing wrong is which slot it went into.

| scenario | parents named before | after |
|---|---|---|
| control, the correct file | 8 | 8 |
| the true MOTHER declared paternal | 4 | **0** |
| an unrelated adult as the parent | 2 | **0** |
| a sibling as the parent | 4 | **0** |
| the sample as its own parent | 0 | 0 |
| the child in the parent slot, parent scored as the sample | 35 | 31 |

Four distinct operator errors produced confidently named parents, with nothing on the page to say
otherwise. Generation inversion produced more named parents than the correct run. Three of the four
are now silent, and the correct run is unchanged.

**GENERATION INVERSION IS THE ONE THAT REMAINS, and it is named rather than quietly left out.** Put
the child in the parental slot and score the parent as the sample, and the tool still names 31
parents across 8 runs. It cannot be caught from genotypes: the opposite-homozygote statistic is
symmetric by construction, so parent-child and child-parent are the same hypothesis, and an adult
genuinely does carry alleles its child did not inherit. Every one of those 8 runs raised at least
one alert, so the run is flagged even though the rows are not withheld. What resolves it is
declaring the material: a sperm donor's bulk gDNA scored as though it were an embryo trips the
declared-material check, which this release also makes visible for the first time.

Nor can the parental array's own stage label be used to catch it. That was considered and rejected
on evidence already in the tree: the label refused two genuine parental arrays, an egg donor's bulk
gDNA at a 0.9837 call rate and a cumulus sample at 0.951, both mislabelled single-cell.

### The parental slot now has to match the role it was loaded under

A sperm donor is male and an egg donor is female, so the paternal array carries a chromosome Y.
`sexing.ts` has read Y since long before this release and nothing ever asked it about the PARENT.
Measured over the 12 donor arrays of GSE148488, roles taken from the GEO titles rather than from
this tool:

| | Y call ratio |
|---|---|
| 4 sperm donor arrays | 1.029 to 1.039 |
| 8 egg donor arrays | 0.000, all eight |

Twelve of twelve, with nothing in between: this is the presence or absence of a chromosome, not a
threshold on a noisy quantity. A conflict withholds every named parent and says so. The events and
their positions survive, because the channels that found them never read the parental array's sex.
A panel with too few Y probes to answer is NOT a conflict and withholds nothing.

### Three warnings that reached no surface at all

The run decided a sample was too damaged to interpret, or that the material was not what the
operator declared, and then every surface printed the findings as though none of that had happened.
An audit of the three surfaces found zero of the three anywhere:

| signal | computed | browser | report | command line |
|---|---|---|---|---|
| damaged-sample flag | yes | no | no | no |
| declared material disagrees with the array | yes | no | no | no |
| parental array does not match its slot | new | no | no | no |

All three now render from one shared list, above the result rather than behind a toggle.

### The relationship statistics were only in the command line

`om link` could tell a parent from a sibling and from an unrelated adult. The browser could not,
because those functions lived in the CLI file. They now live in `web/src/relatedness.ts` and both
surfaces call them. One crash fixed on the way: the windowed test assumed both files carry the same
probe set and threw `Cannot read properties of undefined` from inside `Array.sort` when they do not,
which is what happens whenever a lab mixes panel versions.

### And that statistic cannot gate a parental call on this material

Wiring it as a gate withheld every named parent on eight of eight CORRECT runs. A real blastomere
against its genetically confirmed father reads 0.0276 opposite homozygotes over 524,821 markers,
against a 0.020 gate. Amplification drops alleles; a heterozygous marker that loses one is CALLED
homozygous, and if what it kept is the allele the parent lacks, the pair reads as opposite
homozygotes. The statistic is inflated by exactly what single-cell material has most of, in the
direction that makes a parent look like a stranger.

A per-material threshold was then measured rather than assumed, in
`audit/relatedness-by-material.ts`. Of 76 trios the tool refuses 36 outright as `failed`, so those
never reach this code; on the 40 that remain:

| material | true parents | an unrelated donor | separable |
|---|---|---|---|
| esc-line | 0.0013 to 0.0110 | 0.0531 to 0.0562 | yes, a five-fold gap, n=16 |
| esc-single | 0.0077 to 0.0311 | 0.0592 to 0.0803 | yes, but n=4 |
| blastomere | 0.0183 to 0.0658 | 0.0693 to 0.1161 | a 5 percent margin, n=8 |
| trophectoderm | 0.0035 to 0.0831 | 0.0567 to 0.0954 | NO, they overlap by 0.0263 |

The shipped 0.020 fires on 8 of 8 true blastomere fathers, 2 of 4 esc-single and 4 of 12
trophectoderm. Trophectoderm, the commonest PGT material, has no threshold at all. So the verdict is
computed and reported, and gates nothing. An alarm that fires on the correct run trains an operator
to ignore alarms.

### Two corrections to measurements made in this release

Both were caught by controls and are recorded because the numbers were quoted before they were
right. The first version of the by-material table picked the "unrelated" donor by accession, so for
a trio fathered by sperm donor rep 1 it selected rep 2: the same person. A replicate arm was added
so this cannot recur silently, and it now tracks the true father in every material. The second
reading of that table took a 0.53 opposite-homozygote rate on trophectoderm as wrong fathers in the
manifest. Those 23 arrays read 55 to 62 percent heterozygosity against a panel expectation of about
17; they are mixed or contaminated samples, and `inferStage` already calls every one of them
`failed`.

### `om cohort` stops on a swapped reference instead of emptying a folder

One reference is scored against a whole directory, so a wrong array there does not produce one wrong
answer, it produces a directory of them: every sample comes back with its parents withheld and no
reason attached to the run, which reads as "this cohort has no events" rather than "you loaded the
wrong file". The check runs once, before anything is scored.

### A truncated parental array is partial, not wrong

Checked rather than assumed, because the suite first flagged it as a failure. A file cut to half its
rows covers chr1 to chr8 and nothing after. On a real blastomere it returns the SAME two chr6 calls
as the whole array, identical: the markers it lacks carry no parental genotype at all, which is a
no-call rather than an absence, so it cannot manufacture a false one. The suite now asserts that
property, that a truncated parent's calls are a subset of the whole array's, which is stronger than
demanding silence.

### Also

The relationship test is skipped on an array the tool has already refused, which it cannot inform
and which costs 3.45 seconds a sample. Determinism is pinned: one input scored twice is
byte-identical.

---

## 5.23.0 "Polar Body"

**The obvious way to cut the two-parent false-call rate was measured, and it costs more than it
saves.** 5.22.0 loads both parental arrays and names a parent only from the side reporting its own
copy absent, which took the direction from 0.2890 to 0.8539 and left a false-call rate of 0.0203
overall and 0.0813 on blastomeres. The natural next move is to demand that the two arrays agree
before naming anyone. This release measures that filter rather than assuming it.

The other array pointing at the same parent by the weak direction is real signal, enriched 5.8x in
true calls:

| | agreed | total | rate |
|---|---|---|---|
| true calls, the 14 pronuclei | 89 | 263 | 0.338 |
| false calls, the 76 trios | 2 | 34 | 0.059 |

But as a gate the arithmetic is one-sided. Requiring agreement removes 32 of the 34 false calls and
174 of the 263 true ones. The channel would name a parent on 89 events instead of 263: two thirds
of every real answer surrendered to remove a false-call rate already under one in fifty. The weak
direction is only 0.2890 accurate on its own, so its silence is barely evidence.

So corroboration stays on the row, shown to the reader, and is never required. The counts are in
`TWO_PARENT_ACCURACY.corroboration` and pinned by a check, so the next person who reaches for the
filter finds the measurement instead of re-deriving the intuition.

No scoring behaviour changes in this release. `audit/trio-calibration.ts` now reports corroboration
counts in both arms.

---

## 5.22.0 "Reciprocal"

**Load both parental arrays and every loss gets answered by the channel's reliable direction
instead of half of them getting its unreliable one.** The Mendelian channel answers two questions
and they were never equally answerable. Measured on the 14 linkage-resolvable pronuclei of
GSE148488, 308 chromosomes, where exactly one parental complement is missing and which one is known
from the dissection rather than from this tool:

| loaded array | question | correct |
|---|---|---|
| its own copy is absent | `known-parent-lost` | 0.8539 [0.6784, 1.0000] |
| the other parent's copy is absent | `other-parent-lost` | 0.2890 [0.1273, 0.4506] |

Same arrays, same events, same code. The difference is structural: the first rests on alleles the
loaded parent does not carry, and dropout cannot manufacture an allele; the second has to be read
from heterozygosity that is not there, and missing heterozygosity is exactly what dropout produces.
In the weak arm the channel returned both-copies-present on 172 of 308 chromosomes that carry no
second parental complement at all.

The tool loaded only the first parental array for this channel however many were supplied, so about
half of all losses were answered by the direction that is wrong about seven times in ten. With both
arrays each is now asked only the question it can answer: a paternal loss is a `known-parent-lost`
when the father is loaded, a maternal loss when the mother is. On the same 14 pronuclei, both
arrays loaded:

    correct parent named   0.8539 [0.6784, 1.0000]   263 named, 45 refused
    WRONG PARENT NAMED     0

No likelihood is combined and no independence is assumed between the two readings, because they are
two readings of one genome and are not independent. The rule selects which of two existing calls to
believe, on a boundary fixed by a measurement that predates it. It was written before it was
measured, deliberately: tuning it to these numbers would be fitting it to the set it is scored on.

Where both arrays report their own copy absent, nothing is named. That asserts no parental copy is
present at all, which is nullisomy, and on amplified material it is more often the array than the
genome. Both answers cannot be true and picking one would be picking at random.

**The cost, which is real and is on one material.** Two arrays are asked where one was, so each
carries its own chance of a spurious answer. On the 76 usable trios, where every autosome carries
both copies by pedigree and any named parent is therefore false:

| material | arrays | one array | both arrays |
|---|---|---|---|
| trophectoderm | 36 | 0.0000 | 0.0000 |
| esc-line | 16 | 0.0000 | 0.0000 |
| esc-single | 4 | 0.0000 | 0.0000 |
| blastomere | 19 | 0.0335 | 0.0813 |
| pooled | 76 | 0.0084 | 0.0203 |

Every false call in both arms is on a blastomere. On a trophectoderm biopsy or an ESC the second
array costs nothing measurable. On a single cell it roughly doubles the false-call rate, from about
one intact chromosome in thirty to about one in twelve. That arm scores every autosome, which is a
worst case by construction: the shipped tool runs this channel only where another channel already
detected an event, so what it is exposed to is a far smaller and already-selected population.

**A gain still names nobody, and this is where that mattered.** Every channel underneath answers one
question: whose copy is absent. On a loss that is the origin of the loss. On a gain they are
opposites. An isodisomic trisomy carries three copies from one parent and none from the other, so
the channel correctly reports the other parent's copy missing, and passing that through as the
origin of a copy-gain would print the wrong parent at the confidence of a right one. The row is
still shown, under a heading that says whose copy is absent; what is withheld is the leap from
there to the origin of the gain, which needs the allelic ratio splitting one-third against
two-thirds and is not measured here. The gate lives in the one function that resolves a row to a
parent, and the event class is a required argument of it rather than an optional one.

**`om origin` takes `--other`.** Both surfaces reach the same path, and the cross-surface check now
runs a three-file case: a real event, both arrays, compared row for row between the browser's
pipeline and the command line. On a real trophectoderm array with the paternal copy of chr16 and
the maternal copy of chr20 removed, the shipped command line names paternal and maternal
respectively, with one array and with two.

---

## 5.21.0 "Blastomere"

**A whole-chromosome detector that reads intensity had no sense of scale, and four arrays paid
for it.** 5.18.0 added intensity as a second entry channel because the call rate alone sees only a
chromosome absent from the array: a chromosome at one copy still genotypes, and on bulk DNA it
genotypes perfectly, so 0 of 271 constructed whole-chromosome events entered at all. The new
channel compares a chromosome against the spread of the array's own chromosomes, which is the
right null and carries no physical scale whatever. On a clean array that spread is around 0.005
log2, so a shift of 0.15 clears any threshold built on it, and no copy state lives at 0.15.

Over the 137 public arrays of GSE148488 the relative test alone took whole-chromosome events from
39 to 43, and all four additions sat at absolute log2 ratio 0.20 to 0.33. Three copies against two
is log2(3/2) = 0.585 and one against two is -1.0, so none of the four was at a state that exists.
Technical replicates say what they were: GSM4472424, 25, 26 and 27 are four arrays of one
trophectoderm biopsy and read +0.174, +0.201, +0.163 and +0.168 on chr19, and exactly one of them
was called a gain. In the blastomere pair GSM4552427/28 the array with the smaller shift is the one
flagged.

Detection now asks both questions: is the shift wider than this array's own noise, and is it large
enough to be a chromosome. The floor is 0.40, which sits under the smallest trisomy observed on
real material of this corpus, 0.559 on trophectoderm, and over the largest false shift, 0.33. All
four false calls go, the false-positive rate on 264 autosomes of adult bulk gDNA known to be at two
copies returns to 0 of 264, every one of the other 47 events across the corpus is preserved
unchanged, and constructed trisomies and monosomies on real bulk and trophectoderm arrays still
detect with the correct direction. What the floor costs is stated where it is set: a trisomy
present in under about 64 percent of cells reads below it and is not detected. That band is exactly
where four arrays of one biopsy disagree with each other.

**A gain was naming a parent, and the measurement behind the name reads nothing on a gain.** Which
parent lost a copy is read from absence: how often the sample lacks an allele that parent had to
transmit. A third copy removes nothing, so a sample with three copies is missing fewer alleles
whichever parent supplied the extra one, and a maternal and a paternal trisomy both land in the
same low-absence branch. The tool answered "the other parent" for both, in a sentence that also
described the event as a loss. Gains now name no parent and say why. Whose extra copy it is comes
from the allelic ratio splitting one-third against two-thirds, which this tool does not measure.

**Band F named a parent in one of the two channels.** The dosage channel has withheld the parent in
band F since a genome with no paternal contribution at all was told its paternal copy was the one
lost. The genotype channel shares the band ladder and never had the guard: it refused only when its
raw posterior missed the calling bar, so a region decisive under the model and knocked down to
chance by the systematic error bound still printed a name. Measured through the shipped
composition, `other-parent-lost` at reported confidence 0.4824 and 0.5291. Both now refuse. No row
on real material moves, since 0 band-F rows named a parent across the 76 usable trios in either
arm, so this closes a hole rather than changing an answer anyone has seen. The band ladder's own
documentation had asserted the guard was structural for both channels; it is now.

**An isodisomic trisomy was being deleted.** Runs of homozygosity are suppressed on a chromosome
already called whole, because a chromosome at one copy is hemizygous end to end and the full-length
run it produces would be classified as isodisomy, which asserts two copies from one parent on an
event that has one. The filter ran on every aneuploid chromosome rather than only the one-copy
ones, so a trisomy that is homozygous end to end lost its second finding. That is the
trisomy-rescue and imprinting mechanism, a separate fact from the gain, and the gain row does not
carry it. The filter now runs on losses.

**The accuracy figures are measured over every usable trio, and split by material.** The
specificity arm ran on the first 24 trios; it now runs on all 76 by default. More importantly it is
no longer one number. A blastomere is one cell and a trophectoderm biopsy is five to ten, so they
do not drop out at the same rate and cannot share a false-call rate, and the pooled figure is
dominated by whichever material a dataset holds most of. On intact chromosomes of real children,
where both-copies-present is correct by pedigree, with the true parent loaded and with an unrelated
adult:

| material | arrays | true parent | unrelated adult |
|---|---|---|---|
| trophectoderm | 36 | 0.0000 [0.0000, 0.0000] | 0.0025 |
| esc-line | 16 | 0.0000 [0.0000, 0.0000] | 0.0057 |
| esc-single | 4 | 0.0000 [0.0000, 0.0000] | 0.3523 |
| blastomere | 19 | 0.0335 [0.0047, 0.0623] | 0.1555 |

Read the blastomere row before using this on cleavage-stage material. About one chromosome in
thirty comes back with a false loss on a genome that has both parental copies, against none in 792
trophectoderm chromosome calls. The two arms still separate by a factor of 4.6, so the call is
reading parentage and not noise, but a single blastomere call is one observation and not a result.
Pooled, the true-parent arm is 0.0084 [0.0006, 0.0161] and the unrelated-adult arm 0.0598 [0.0230,
0.0966], both over 76 arrays.

The direction figures are unchanged and were reproduced on this run: with the loaded parent's own
copy genuinely absent the call is right 0.8539 of the time, and with the other parent's copy absent
0.2890. The asymmetry is structural. Absence of the loaded parent's allele is Mendelian and dropout
cannot manufacture it; absence of the other parent's copy has to be read from heterozygosity that
is not there, which is what dropout produces. The channel errs toward silence: across 308
chromosomes of pronuclei with a non-parent loaded it named the wrong parent zero times, and across
the matching arm it returned both-copies-present on 172 chromosomes that carry one parental
contribution.

---

## 5.20.0 "Amphimixis"

**The browser and the command line were two programs answering one question, and they are now
one.** The per-sample scoring lived inside a React component, 868 lines of it, which meant nothing
outside the running page could import it: not the command line, which therefore carried its own
version, and not any check, which is why every disagreement between the two was found by reading
output by hand. 5.19.0 fixed two such disagreements. This removes the conditions for a third.

`web/src/scoreSample.ts` now holds the whole per-sample pipeline, and both surfaces call it. The
component reads a File, paints progress and holds state; the command line reads a file and prints.
Every channel, guard, threshold and refusal below that is one implementation. `eventsOf`,
`callOver`, `dosageOver` and `untransmittedOver` are deleted rather than kept in step, along with
the command line's own parent index, which had been keeping only called autosomal markers where
the browser kept every row: a marker missing from a parent index reads as a no-call downstream, so
the two produced different tallies before any channel had run.

**Two faults this exposed on material where the loaded parent's copy is genuinely in question.**

*The Mendelian channel never ran on a sample whose only changes were whole chromosomes.* 5.18.0
added whole-chromosome events to that channel because it is the better instrument for them, and
needs no detection floor, but the surrounding guard still asked whether any SEGMENT had been found.
A sample carrying two whole-chromosome losses and nothing else skipped the block entirely and fell
through to the dosage channel, which cannot reach those events on amplified material. The clearest
event the tool sees was the one guaranteed to miss its best channel. The guard now asks whether
there is an event.

*And it must not run on a genome carrying one parental contribution.* That channel reads "the
loaded parent's copy is absent here", which on a uniparental genome is true of every chromosome by
construction and says nothing about any interval. It also names the wrong parent: on a gynogenetic
genome the copy missing from a chromosome was the maternal one, because that was the only copy
there. Same guard, and the same reasoning, as the copy-neutral and runs-of-homozygosity detectors.

**Verdicts are exhaustive.** Two channels use two vocabularies, and the mapping from a verdict to a
parent had been written out by hand at five call sites, one of which had drifted. It is now one
function whose switch is exhaustive over both unions, so adding or renaming a verdict is a compile
error there rather than a silent "no parent" wherever a call site was not updated.

**A check that runs a whole array through both surfaces and compares the answers.** It builds its
own arrays, so it runs anywhere: one uniparental and one biparental, the second being the case
where naming the parent takes measurement rather than inheritance. The fixtures are built to the
numbers real material produced, including a sample whose two measures of zygosity fall on opposite
sides of the 0.080 boundary, because a fixture on round numbers agrees with itself either way and
cannot tell those measures apart. It asserts the answer as well as the agreement: both surfaces
sharing one defect would agree perfectly. Point it at real arrays with `OM_ARRAYS` and it pins
those too, and says so plainly when they are absent rather than passing quietly. It catches all
five of the faults described in this entry and in 5.19.0 when they are reintroduced.

**The performance check was failing about one run in ten while the code was correct.** Its growth
threshold sat inside its own noise: 20 runs measured single timings scattering from 0.46 to 2.70
against a limit of 2.0, on scans that are linear and centre on 1.0. The estimator was the problem,
not the threshold. Each timing is now the fastest of five draws, since contention only ever adds
time, which brings the same measurements to 0.81 to 1.59 and leaves the limit meaning something.
The whole-run ceiling was a performance target rather than the lock-up detector it is documented
as: 1.5 to 1.8 seconds idle, 4.5 to 6.2 on a busy machine, against a 4 second budget. It is now 20
seconds, above every loaded measurement and far below the 9-second-idle regression it exists to
catch. And the harness is now pointed at a deliberately quadratic pass and has to report it, so a
threshold that has stopped measuring anything fails rather than passes.

**A sentence splitter was cutting decimals in half.** Reason text is full of measured numbers, and
splitting on every full stop turned "0.78x" into "0." and "78x". The number was destroyed when the
sentences were rejoined, and the shared-reasoning block compared fragments rather than sentences,
so a half sentence led it. It now splits only where a full stop is followed by whitespace, which a
decimal point never is.

On the array that prompted 5.19.0, both surfaces report the same two whole-chromosome losses,
both maternal at 5.0x, from the same code.

---

## 5.19.0 "Syngamy"

**Running the whole pipeline on the real corpus found three faults that no component test could
see.** Every measurement since 5.11 had been made on synthetic injections or on real arrays feeding
one function at a time. None of it ran the tool end to end on real files, and all three of these
only appear when you do.

**The command line discarded every B-allele frequency.** `baf: null`, hardcoded where the tally is
built. `classify` derives zygosity from the fraction of BAFs in the heterozygous band and falls
back to genotype heterozygosity only when that is unavailable, so discarding them forced the
fallback. The two quantities land on opposite sides of the 0.080 boundary on real material: a
gynogenetic array reads 0.058 by band and 0.090 by genotype. The same array was therefore
uniparental in the browser and diploid on the command line, and no channel that inherits from the
genome-level call could ever fire on that surface.

**Band F named a parent everywhere except the one place it was fixed.** 5.14.0 enforced the rule
inside the web run's own scoring loop, which left every other caller unchanged. On a real
gynogenetic array, a genome with NO paternal contribution at all, the command line named the
paternal copy as the affected one on both of its whole-chromosome losses. The rule now lives in
`callDosageOrigin`, so every caller inherits it, and the verdict is `imbalance-unassigned` rather
than `not-evaluable`: those are different claims, one saying no array of this kind could answer and
the other saying this array answered and the answer was at chance.

**The command line had no uniparental channel.** It now consults it after the genotype and dosage
channels, so a measured answer still wins.

Together, on the array that prompted this: two whole-chromosome losses, both **maternal at 5.0x**,
where before the same command named them paternal on a genome that has no paternal DNA.

Across 27 real arrays run through the real pipeline: 24 report no events at all, three report one or
two maternal events, and the one array that fails its own stage inference reports its events with no
parent attached to them.

---

## 5.18.0 "Cleavage"

**The most obvious events were being called by the worst channel.**

A blastomere carries BOTH parental genomes. At a marker where the loaded parent is homozygous, a
sample carrying both copies reads heterozygous exactly when the other parent transmitted the
alternate allele; remove the loaded parent's copy and that marker reads homozygous for an allele
the parent does not have. Dropout removes alleles, it cannot invent one, so this is Mendelian and
needs no detection floor at all. The dosage channel's floors exist because a mosaic fraction shifts
a mean; this asks whether an allele is present.

That channel was run on SEGMENTS only. A whole chromosome gained or lost, which is the clearest
event this tool sees, was asked of the dosage channel alone, which on amplified material returns
band D or F. The clearest events had the weakest answer.

Measured by construction on real biparental arrays: one parent's copy removed across a chromosome,
both directions built from the same array so nothing but the removed parent differs.

| set | calls | per-array accuracy |
|---|---|---|
| all biparental arrays | 131 of 160 | 0.819 +/- 0.108 |
| arrays that resolve to a stage | **92 of 100** | **0.920 +/- 0.100** |
| arrays their own inference rejects | 39 of 60 | 0.650 +/- 0.166 |

The channel now runs on whole-chromosome events too and is preferred there, with the dosage call
kept behind it. The split between the second and third rows is why an array that fails its own
stage inference is excluded rather than reported weakly: the same channel on the same experiment
drops to 0.650 there, which is not a weaker answer, it is a different thing.

The harness is `audit/blastomere-origin.ts` and its table `audit/blastomere-origin.csv`. It found
two faults in itself before it found anything about the tool: it passed an options object where a
positional dropout number was expected, which made every one of 160 calls refuse, and it initially
included arrays their own inference rejects in a single pooled figure.

---

## 5.17.0 "Interphase"

**Chromosomal changes were being overcalled, and the overcall was noise dressed as biology.**

One sample reported 32 chromosomal changes. Every one was a uniparental disomy, and every one took
its parent from a single genome-level call that had already said the entire genome is uniparental.

A genome with one parental contribution is homozygous END TO END BY CONSTRUCTION, so every long run
of homozygosity in it is that one call restated. Measured across this project's arrays: uniparental
samples return 23 to 24 of these, the sample above returned 32, and the two bulk diploid controls,
where any call is a false positive, return 2 each. `detectUpd` is now gated on zygosity exactly as
`detectLoh` has been since 5.12.0. The guard should have been added to both at once. On the sample
that reported 32, it is now 0, leaving its two real whole-chromosome losses.

**An array that failed its own quality inference still produced findings.** One example array reads
31.2% heterozygous where a single diploid tops out near 25% on this platform, and the stage
inference says so in those words: no genome reads this way, so this is not a stage. It went on to
yield 22 findings. Every detector reads a genome's statistics against itself, which is only
meaningful where the array is reading a genome, so an array that did not resolve to a stage now
produces an empty event list carrying the stage's own sentence as the reason. Detecting structure
there is not a conservative reading of weak data, it is reading noise as biology.

**One section, not two.** Whole-chromosome aneuploidy had a panel of its own, so a reader comparing
a whole-chromosome loss against a segmental one was comparing two boxes with different
vocabularies, different confidence treatment and no shared ordering. Aneuploidy is now a change in
the one list, carrying its parent and, where a channel measured one, its confidence and band. The
separate panel and its explanatory paragraph are gone.

---

## 5.16.0 "Anaphase II"

Four outstanding items, and two defects found while closing them.

**The injection harness was missing the channel that resolves the class, and that changes a claim
made in 5.14.0.** It supplied no intensity at all, so every call either had a shift so large the
class did not matter, landing in A, or an unresolved class, landing in F. A bimodal outcome with
nothing between, which is why it could not reproduce the original series' graded C and D. Supplying
intensity with the array's measured WINDOW-level log2R spread as its error, rather than the
per-marker spread over root n, gives it a middle: log2R is spatially correlated, so 600 markers in
a window are nowhere near 600 independent readings.

With that, **band F measures 0.51 to 0.56, which is chance, not the 0.27 to 0.44 reported in
5.14.0**. That figure was taken under a condition no real array is in. The conclusion is unchanged
and its reason is better: a band at chance carries no information about which parent it was, so F
names none. The mechanism holds under both conditions, 1,693 of 1,693 calls class-unresolved without
intensity and 195 of 195 with it.

**Band D is corrected.** The harness now reproduces band A within 0.005 and band D within 0.06 on
every material it covers, while running optimistic at B and C. So D is taken from the new series,
which measures the range D actually spans since F was carved out of it, and A, B and C stay on the
original series, which is the harder measurement. Bulk keeps its pooled figure and is marked as
such, because only one bulk array exists and one array cannot give a clustered interval.

**`pairedWithinSample` had no callers.** Built in 5.12.1, never wired, which made it the ninth
feature this repository has shipped complete and unreachable. It now runs from the panel on
biparental samples, counting maternal against paternal events inside the same array where quality,
marker count and amplification are identical on both sides by construction. Only MEASURED origins
contribute: an inherited one would put every event in a sample on the same side, and a
direction-only one carries no side at all.

**The requirements audit was blind to everything added since it was written.** It certified 11 MET
while `parentalBalance`, `pairedWithinSample`, `uniparentalOrigin` and `syngamyTable` were not
mentioned once, which is how two modules shipped unwired under a check built to prevent exactly
that. Three requirements are added. One is structural rather than a named list, because a named list
goes stale the same way: every module under `web/src` that exports something must be imported by a
file that is not its own test. It immediately found `FigureSvg`, the on-screen figure renderer made
dead by the 5.9.0 decision to move analytical figures to the report, which is now deleted. The audit
reads 14 MET, 0 PARTIAL, 0 NOT MET.

**The feature comparison counted windows, not events.** One change cut into twelve abutting windows
by a sliding detector arrived as twelve separate regions, so a single event got twelve independent
chances to coincide with a fragile site. That inflates the observed overlap AND its significance
together, because the null is drawn per region. This is the same unit defect a methods review found
in the parental aggregation, living in a second place nobody had looked. Regions within 1 Mb on one
chromosome are now merged before comparison, and a merged region is named for its own extent rather
than for whichever window came first.

---

## 5.15.0 "Univalent"

**Every grade now states what it is worth, and the panel that answers the driving question is
reachable.**

The `inherited` grade carried no accuracy at all. It does now, and against DISSECTION rather than
inference: fifteen single pronuclei were dissected from 2PN zygotes, so which parent each carries
is known physically. The genome-level call returns **12 correct, 0 wrong, 3 declined**. That is the
accuracy every inherited row rests on, because the grade is that call inherited.

The floor is clustered on the ZYGOTE, which is the sampling unit: the two pronuclei of one zygote
come from one fertilisation, and every paternal pronucleus in the series comes from a single sperm
donor. Eight zygotes with zero events give a one-sided 95% bound of 0.3123, so the reportable floor
is **0.688**. Treating the 12 calls as independent would claim 0.779, which is the cluster error a
methods review already measured at 3.5 to 5.8x too narrow on this material. What the series cannot
support is stated with it: a dissected pronucleus has been through neither syngamy nor a mitosis, so
mosaicism, post-zygotic loss and chimaerism are structurally absent, and this is an upper bound on
embryo performance rather than an estimate of it.

**The injection series was rebuilt to stop measuring itself, and it still cannot replace the A to D
table.** The first version injected `shiftMean`, the caller's own forward model, so the caller met
exactly the displacement it expected. It now derives the true allele fraction by COUNTING COPIES,
adds each array's own empirical error taken from its spread around 0.5 at informative sites, and
applies allele dropout in runs of two as measured on this material. Bands A through D still return
1.000, where the original series measured C at 0.81 and D at 0.60. That is a limit of this harness,
not a finding about the tool, so the original table stands and the new series stays in a separate
file. What it does establish, robustly across two harness designs and two parent arrays, is band F
below chance.

**`parentalBalance` is reachable.** It had no callers through four releases, which made it the
eighth feature this repository has shipped complete and never wired. A run-level panel now feeds it
from the same change list the per-sample panel and the export use, so the three cannot disagree.
Only measured or inherited parents contribute a side; a row graded F names no parent and cannot.

The panel leads with what it cannot do, because a reader who does not see a refusal will read a
null as a finding. On the bundled examples it refuses on three independent grounds at once and says
all three: five maternal against one paternal genome is below the hard floor, the groups differ by
1.92x in artefact propensity, and the exclusions were two maternal against zero paternal.

---

## 5.14.0 "Spindle"

**Band F named a parent. Measured, it names the WRONG one more often than the right one, so it
names none.**

Grade F was added in 5.11.1 so that nothing left a run ungraded, and it named the parent the
evidence leaned toward. That was reasoned, not measured. An injection series on real arrays now
measures it: 600-marker regions displaced by exactly the shift a known parent's copy being affected
produces, called back through the shipped code, clustered by array. Band F recovers the parent
**0.27 to 0.44** of the time. Below chance.

The series identifies the mechanism rather than leaving it as a number. **Every call reaching band
F had an unresolved copy-number class, 1,693 of 1,693 on one array.** A gain inverts the sign map
that loss and copy-neutral loss of heterozygosity share, so with the class open the direction of
the shift carries no information about which parent it was. The accuracy dips furthest below chance
at the moderate fractions where both classes stay live: 0.27 at a mosaic fraction of 0.30 against
0.56 at 0.05.

So an F row now reports the event, its location and its class, and states that the parent is not
recoverable. Every row still carries a grade, which is what stops a refusal being a different kind
of output from an answer. What F no longer carries is a guess.

**A defect in the band table, introduced by the same release.** `bands_measured.csv` measured band
D as everything below 0.75, because that was the whole tail when it was made. Carving F out of that
tail at 0.55 left `BAND_ACCURACY` reporting the pooled figure for D: the number beside D had been
measured over a range that by then included F. The new series separates them, measuring 0.63 for D
against 0.42 for F on trophectoderm, and F is typed out of the accuracy table entirely because a
band measured below chance has no number a reader should be given.

**The harness is in the repo and it had a bug worth recording.** Its first version selected the
sample's own homozygous calls as the informative set. The channel reads the opposite set: sites
where the LOADED PARENT is homozygous and the sample reads in the central band, which is where the
sample is heterozygous. Every marker it chose fell outside the window, and it returned band A
accuracies of 0.09 to 0.38, worse than guessing. That is the signature of a broken harness rather
than a broken caller, and it is why the corrected series is reported and the first one is not.

The new series is `audit/bands_measured_f_series.csv`, kept beside the original rather than
replacing it: its injections use the caller's own forward model, so its A, B and C figures carry no
model misspecification and are optimistic. What it establishes is the comparison WITHIN itself,
where D and F differ by 0.2 and F sits below chance.

---

## 5.13.0 "Metaphase"

**The copy-neutral detection floor is measured now, on arrays where any call at all is a false
positive.**

The methods review named one measurement worth making before anything else: the tract-scale
false-positive rate for apparent loss of heterozygosity on this platform, as a function of tract
length. Nobody has published it. Two of this project's own arrays are bulk diploid and biparental
by construction, call rate 0.98 with heterozygosity 0.170 and 0.172, so a copy-neutral call
anywhere in them is a false positive by definition. Sliding this detector's own test across them:

| window (markers) | 600 | 900 | 1,200 | 1,500 | 1,800 | 2,100 |
|---|---|---|---|---|---|---|
| diploid control A | 0.0097 | 0.0029 | 0.0023 | 0.0020 | 0.0012 | 0.0000 |
| diploid control B | 0.0077 | 0.0047 | 0.0039 | 0.0010 | 0.0000 | 0.0000 |

At the 600 markers the scan uses, about one window in 110 fires on a genome carrying no event at
all, reaching a depletion of 0.90 against a threshold of 0.65. The rate reaches zero at 1,800 to
2,100 markers, where the worst depletion seen is 0.54 to 0.64.

On amplified material the same sweep measures 0.066 to 0.290 at 600 markers. One array fires on
17.3% of windows even at 4,800 markers, median span 19.4 Mb.

Expressed as EXPECTED HETEROZYGOTES, which is what a window can test without knowing the array's
tier in advance, the zero-crossing sits at 146 to 362 across seven arrays spanning heterozygosity
0.040 to 0.172. `LOH_MIN_EXPECTED_HET` is set to 400, which clears the worst of them. The previous
value of 100 was reasoned from the relative error of a ratio and was too low by a factor of 3.6;
this one is measured. The full sweep is in `audit/false-tract-rate.csv`, arrays lettered rather
than named.

**Three fixtures were inside the unmeasurable regime and are corrected.** They asked for a
copy-neutral call on 1,000-marker windows at a background of 0.17, which expects 170
heterozygotes, where the measurement puts the zero-crossing at 1,800 to 2,100 markers for that
background. The rates they test are unchanged, so they still ask what they always asked; only the
window is now large enough for the answer to mean something.

---

## 5.12.1 "Karyogamy"

The remaining items from the methods review.

**The joinable output exists.** A reader of this tool joins its calls against their own sample
metadata, which a 12-page PDF cannot support: it signals a clinical deliverable while the
disclaimer says it is not one. `Table (TSV)` writes one row per change with the location, the
class, the parent, and crucially HOW the parent was arrived at. A parent measured on the interval,
one inherited from a genome-level call, and a bare direction are three different claims, and a
column that flattened them would invite the counting error the panel warns about. An
`independent_determination` column carries 1 on the first inherited row of a sample and 0 on the
rest, so anything summing it gets the number of real determinations rather than the number of rows.
Bands C and D export no confidence, for the same reason they no longer print one. The change list
is now built once and shared with the panel, so the two cannot drift.

**The within-embryo design is available.** Comparing gynogenetic against androgenetic genomes
compares two groups of samples, and every quality difference between those groups is a rival
explanation. A biparental sample carries both parental genomes in the same array, on the same
chemistry in the same reaction, so counting maternal against paternal events WITHIN each sample
removes every between-sample confound at once and a paired test is far more powerful per sample.
`pairedWithinSample` runs an exact two-sided sign test, ties excluded as carrying no direction, and
reports nothing below six informative samples because even perfect agreement cannot reach alpha
there. Only events with a MEASURED per-event origin may enter, which is what keeps the design
honest.

**The stated purpose is the open question rather than the settled one.** Whole-chromosome
aneuploidy is already established as overwhelmingly maternal, and segmental imbalance as
predominantly paternal, so re-deriving either validates the tool rather than adding biology. What
is open is the parental split of MITOTIC segmental events, and for a structural reason: haplotype
methods define a mitotic event as one showing a normal biparental haplotype pattern, so the method
that yields the meiotic split cannot in principle yield the mitotic one. A self-referenced dosage
channel does not carry that definition.

**Two display defects a real run surfaced.** A band F row printed a named parent beside the words
"no call", which says two opposite things in one line; C, D and F now each say what they are. And
the independent-unit banner read "not 1" when a sample had a single inherited change.

---

## 5.12.0 "Karyogamy"

Everything an external methods review found, acted on and checked. Its response and measurement
table are in `audit/`. Each finding below was reproduced against this repo before being fixed.

**Copy-neutral LOH fired on genomes that have no heterozygosity to lose.** The detector measures
depletion RELATIVE to the array's own mean heterozygosity, so as that mean approaches zero the
ratio is dominated by counting noise and any threshold is cleared by nothing at all. Reproduced
here: an event-free genome of 800 windows at a true heterozygosity of 0.001 returned 39 findings
from no event whatsoever. Two guards now: a genome whose zygosity is uniparental is excluded
outright, because the event is not defined in it, and a window must expect at least 100
heterozygotes before its rate is used. Event-free genomes now return zero at every heterozygosity
tested, and a planted 80% depletion is still found on all 60 of its windows.

**The zygosity channel emitted a number that carried no information.** It was monotone in the
margin printed beside it and in nothing else, a reparameterisation wearing three decimal places.
Every value it could produce was band D until the margin passed roughly 13,000x, and the observed
range compressed into 0.03 while sharing a band whose measured accuracy is 0.60 to 0.64. A
deductive inference is not 60% accurate. The channel now emits a verdict, its margin, and the basis
for it, and renders as "inherited" rather than borrowing a measured band. The cap it used bounds
the GENOME-LEVEL call; the inheritance step has no error of its own, so the bound was on the wrong
link.

**Bands C and D no longer print digits.** Band D is four percentage points over guessing. The
PGT-A mosaicism episode is the precedent: a low-specificity intermediate category is quoted
downstream regardless of its label, and the field's corrective was to withdraw the category rather
than improve the caveat. A and B carry their number; C reads "weak"; D reads "not evaluable". The
measurement stays in the expanded detail and the export.

**1,272 rows were one determination.** The panel now states the independent-unit count before the
rows: how many changes take their parent from a single genome-level call, and that if that call is
wrong they are all wrong together.

**The aggregation was wrong in four ways and is rebuilt.** The pooled rate is not a symmetric
function of the labels, so the permutation null did not hold its size: measured at 0.164 against a
nominal 0.05 under a 1.5x marker skew. It is replaced by the rank-sum of per-sample counts, which
measures 0.030 on the same test. The marker denominator is gone: marker count spans 1.82x across
these arrays while artefact propensity spans 19.7x and the two are negatively correlated, so
dividing by markers amplified the confounder rather than removing it. Groups are now matched on the
explainable-noise ceiling instead. The countable unit is distinct events, merged within 1 Mb,
because a sliding detector cuts one change into as many rows as it has windows, and the headline is
the fraction of genomes carrying any change, the one unit immune to both slicing and sensitivity.
A quality-correlated exclusion is now refused: in the motivating run the three arrays that fell out
were the three worst and all three were paternal, which silently repaired the balance of the
survivors.

**Thresholds replaced with measured ones.** MIN_PER_GROUP 3 to 5, because at 3 against 3 the exact
two-sided floor is 0.100 and cannot clear alpha at any effect size. MAX_POWER_SKEW 1.5 to 1.4. A
reporting floor of 20 per group is added, below which a result is labelled exploratory. The
achievable floor is now exact, 2/C(n, min), which returns 0.100 at 3v3 and 0.0286 at 4v4 where the
previous form returned 0.1429 and 0.0423.

**The example series is described accurately.** Verified against the GEO record: the single-genome
arrays are DISSECTED PRONUCLEI from normally fertilised biparental 2PN zygotes, collected 20h after
Cas9 RNP injection, not gynogenetic and androgenetic conceptuses. So uniparental status is
established by dissection, which makes them a strong positive control for detection; and a
dissected pronucleus has been through neither syngamy nor a mitosis, so sensitivity measured on
them is an upper bound on embryo performance rather than an estimate of it. The aggregation's
methods paragraph now states what such a run cannot answer.

**A failed parent array stops the run.** Every channel measures against the loaded parent, so an
array that failed its own gates cannot support any of them and continuing produced a report whose
every row was a refusal traceable to one line. The run also reports which sample it is on and how
many remain.

---

## 5.11.3 "Pronucleus"

**The zygosity channel could only ever fire on half the samples, and it was the half that made the
answer come out one way.**

`uniparentalOrigin` tested absence of the LOADED parent for every sample. Absence is large only
when the loaded parent is MISSING, so with a sperm donor loaded, a gynogenetic genome clears the
gate and an androgenetic genome cannot: it CONTAINS the loaded parent, so its absence sits below
the explainable ceiling by construction. Measured on this project's own audit set, the gate fired
on 14 of 14 gynogenetic samples, margins 4.77 to 17.44, and 0 of 8 androgenetic ones, margins 0.09
to 0.62. Half the samples returned nothing, without a word.

The consequence runs one direction. Any aggregation fed from these rows would have found a maternal
excess whatever the biology, because the paternal group could not contribute a single called event.
`parentalBalance` is not wired to a run, so nothing was published from it, but that is the result it
would have produced.

Which route established the class now decides which measurement supports it. A genome MISSING the
loaded parent is carried by absence, as before. A genome CARRYING the loaded parent is carried by
zygosity: the fraction of calls in the heterozygous band, against the level a second parental
contribution would produce. Absence cannot speak to that case at all, because a parent that is
present is not absent.

The second measurement also refuses what the first was admitting. Three androgenetic arrays sit at
heterozygous-band 0.15 to 0.16, above the 0.08 a second contribution produces, so they are not
established as carrying one parental genome at all. The absence route had been letting them through
on evidence that says the opposite. After the change: 14 of 14 gynogenetic and 5 of 8 androgenetic,
with those three refused.

Found by an external methods review of the consult brief in `audit/`, and confirmed here against
`audit/results.json` before acting on it. The review's response and its measurement table are
committed alongside, because the rest of it names further defects that are not addressed in this
release: the copy-neutral detector on a homozygous genome, the aggregation's denominator and
statistic, and whether this channel should emit a number at all.

---

## 5.11.2 "Pronucleus"

**The confidence floor was chance for a three-way question, applied to a two-way one.**

`reportedConfidence` was written for the one-parent Mendelian channel, which chooses among three
hypotheses: both copies present, the loaded parent's copy absent, the other parent's absent. Chance
there is one third, and that is the floor it starts from. The uniparental channel asks whether a
change is maternal or paternal, where chance is one half. Starting its scale at one third reported
an uninformative answer as WORSE than a coin flip and pulled every number above it down in
proportion. The floor is now a parameter and the two-way channel passes its own. A genome called
uniparental at 12.9x its ceiling moved from 0.665 to 0.706.

The rate at which evidence buys confidence is also no longer a chosen number. It is anchored to
`ABSENCE_MARGIN`, the threshold at which a genome is declared uniparental at all, so a sample
sitting exactly at the threshold lands halfway from chance to the cap, and below it there is no
call to inherit from.

**Why every row still prints band D, which is a finding rather than a fix.** The bands were set for
the dosage channel, which has an injection series behind it and a measured accuracy of 0.9972 in
band A. Any channel capped at 1 - 0.206 = 0.794 by this project's 13-unit validation can only ever
occupy band D, with the top 5.5% of its range reaching C and bands A and B unreachable at any
evidence. Measured on the shipped code before this release: 1000x over the ceiling returned 0.736.

That cap is a zero-event bound on the one-parent Mendelian ORIGIN call, 251 of 251 across 13
independent units. The uniparental inference fails in different ways: the genome-level call being
wrong, contamination, chimaerism. None of those is what those units measured, so the bound was
reached for because it was the nearest available and not because it describes this claim. Raising
it needs a basis this project does not yet have, so it is unchanged here and recorded in
`audit/CONSULT-parental-balance-and-workflow.md` for the methods review.

---

## 5.11.1 "Pronucleus"

**Nothing leaves without a grade, and the panel that shows them is readable.**

A grade F is added below D. A to D are unchanged and still measured, each with its own accuracy
from the injection series. F is not measured: it means a parent was named from evidence that
reaches no measured band, or from no interval evidence at all. It is typed OUT of the accuracy
table rather than merely left blank, so an ungraded row cannot borrow a measured one's number, and
it renders in the warning colour rather than the dim grey C and D use, because the failure this
guards against is an unusable row reading as a quiet one. Every F row ends "Do not report or count
this row".

Three rungs reach it. Where the dosage channel refuses, the displacement it measured anyway is
carried out with the refusal instead of being blanked, so the row names a direction and says there
is nothing behind it. Where the interval carried no usable marker at all, the direction comes from
genome-wide absence of the loaded parent, stated as a property of the genome and not of that
interval. A finding covering the whole genome has no interval to score and is graded the same way.

**A class that cannot have an origin is not a measurement that failed**, and the two no longer read
alike: the first shows "not applicable", the second a grade.

**Several places paired an ABSENT confidence with band D.** Band D is measured at about 0.62, so
that handed ungraded rows a real band's accuracy. Absent is now F in `gainOrigin`,
`oneParentOrigin` and `originPosterior`. One refusal in `oneParentOrigin` does carry a real
posterior and is now graded from that number rather than pinned to D.

**Whole-chromosome aneuploidy consulted no origin channel at all.** It read its own field and
printed "parent not determined" while the scored call for the same chromosome named the parent. It
now falls back to that call and prints its confidence and band.

**The change panel is a grid of chips rather than a wall of paragraphs.** One run produced 64
regions in one sample, each with a headline, an evidence row and a paragraph, and 58 of those
paragraphs were the same sentence, because a parental origin on a uniparental genome is inherited
from one genome-level call and is identical for every region by construction. A change is now one
line carrying where, what, whose and how sure, with the confidence on the face of the chip in the
band's colour, and everything else behind a click. Reasoning shared by more than one change is
stated once underneath. Counts lead: how many changes, the parental split, and how many are at band
A or B.

**`parentalBalance.ts` is included but is not wired to anything yet.** It compares maternal-only
against paternal-only genomes, normalised per 100,000 informative markers, with a label-permutation
null. It refuses rather than reports when the groups are not measured equally well, and marks a
class underpowered where the group sizes admit no p below the corrected threshold. It ships here so
it is under the check suite; the run does not call it.

---

## 5.11.0 "Pronucleus"

**A run of 18 samples produced 1,272 detected regions and not one parental origin. Every row read
"not evaluable". The question had been asked of the wrong channel.**

A sub-chromosomal interval on single-cell material has no detection floor at any mosaic fraction,
with one genotyped parent or two. That is measured and it is true. It is also the answer to
"which of two parents does this shift point at", and that question only arises when both parents
are present.

Eight of those samples were gynogenetic and seven androgenetic. A gynogenetic embryo carries
maternal DNA and no paternal complement, so a chromosome lost from it was maternal, because there
was no other chromosome there to lose. It is Mendelian, it needs no detection floor, and the run
had already established it at the genome level: 9.04% absence against a 0.70% ceiling, 12.9x, on
580,133 informative markers.

This is the same error 5.10.0 removed from triploidy and complex genomes, in a new place. A limit
that is real for the DOSAGE channel was applied to a case the ZYGOSITY channel had already
answered.

`uniparentalOrigin` names the parent for every change in a confidently uniparental sample. It is
consulted only where dosage returned nothing, so a measured answer always wins over an inherited
one, and it stays silent on biparental samples, unclear ones, samples whose zygosity was not
resolved, and genome-level calls that did not clear their own ceiling.

**It cannot reach band B, and that is deliberate.** The channel has no injection series, so nothing
would justify claiming a calibration. It is bounded by the same systematic error bound as every
other channel, from 13 validation units, so its ceiling is 1 - 0.206 = 0.794. Confidence rises with
how decisive the genome-level call was: 1.5x over ceiling gives 0.466, 12.9x gives 0.665. Every
change in one sample carries the SAME answer and the same confidence, because they all rest on one
genome-level call, and the wording says so rather than letting a reader count 1,272 independent
confirmations of a single fact.

**The first version of this was dead on arrival and its own tests passed.** It compared zygosity
against 'uniparental', which is not one of the three shipped values, so it returned nothing on
every real sample. The check now imports the `Zygosity` type and uses the value the application
produces. This is the seventh time this repository has shipped a feature that passed tests written
against a fixture the application never sees, which is why `audit/requirements.check.ts` exists.

---

## 5.10.4 "Dictyate"

**The log collapse in 5.10.3 only covered one of the two places that log.** Origin results were
written twice, once by the loop that scores each finding and once by the loop over all the calls,
and only the second was collapsed. So a run still printed 195 copy-neutral refusals and 25
uniparental ones in full, and every result appeared twice. Fixed by having one logging site rather
than two: the scoring loop no longer logs, and the single site that does groups refusals by CLASS
as well as by reason, so a summary says what it stood for instead of lumping copy-neutral events in
with uniparental disomy.

**Findings were still one line each.** One run produced 183 copy-neutral regions whose lines
differed only in their measurements, and reading the 183rd told a reader nothing the first had not.
The first of each kind is printed in full, then one line saying how many more there were and which
chromosomes they were on. Every finding keeps its own numbers in the genome viewer, the report and
the export, which is where they are meant to be compared; the log is a narrative of the run.

Measured on the same nine example arrays: 38 warnings and 44 result lines became 12 and 22, and the
run went from 30 s to 19 s.

---

## 5.10.3 "Dictyate"

**Most of a run on single-cell material was spent preparing evidence for questions already known to
be unanswerable.**

Whether any array of a given kind can name a parent at a given width is a table lookup. It depends
on the material, the class, whether the interval is a whole chromosome, and how many parents are
genotyped, and on nothing measured. `callDosageOrigin` asks it first and says so in a comment. The
caller was assembling the evidence before making the call.

That evidence is dominated by the background, which is the rest of the array however narrow the
interval is. On single-cell material with one genotyped parent, every SEGMENT floor is undefined at
every mosaic fraction up to 0.70. A real run on that material: 729,285 called markers, 144 findings,
every one of them a segment, so 144 backgrounds were built and discarded, and 310 of the 331
refusals it printed were the same sentence. Measured on a synthetic array of the same shape, that
was 2.2 s of a 3.2 s sample.

The reachability question is now asked before the array is read, and the background is skipped when
the answer is no. The interval's own markers are still gathered, so the refusal still reports how
many it covered and the report keeps its window column. Same stage, 2157 ms to 335 ms.

The predicate is exported as `originUnreachable` and read by both the caller and the call, rather
than each testing the floor for itself. A caller that skipped the background for a call that then
used it would compute a verdict against an empty reference and would not announce it, so
`dosageOrigin.check.ts` now walks the full cross product of material, class, width and parent count
and requires the two to agree on all 48 combinations, 17 unreachable and 31 reachable.

**The marker index no longer sorts what is already sorted.** An array export lists markers in
genomic order, so the permutation was the identity and building it cost a comparator call per
marker to discover that. It is checked instead, and a file that does arrive out of order still
sorts. Index build 856 ms to 450 ms, with a check that shuffled input returns the same rows and the
same bounded slice.

A sample of this shape now takes 1.28 s where it took 3.22 s.

**And the run log stopped being most of the work.** Writing a line copied the whole 500-line buffer
and re-rendered the log, so a run that wrote several hundred lines spent its time on the log rather
than on the analysis it was describing. Lines are now buffered and flushed together, so a burst
inside one chunk of work is one update and is on screen before the next chunk starts.

The lines themselves were mostly repeats. Of 330 warnings in one run, 319 were the same sentence:
no array of this kind at this width can answer, whatever the data says. It is worth reading once. A
refusal is now printed once per distinct reason, with how many intervals it covered and which
chromosomes they were on, and a named parent is always printed in full because it is an answer. The
per-interval table is unchanged in the report and the export.

**The deploy gate no longer waits twelve minutes on a host it cannot reach.** A host blocked by the
network times out on every attempt rather than answering, so thirty patient retries at the full
timeout each ran for about twelve minutes before the on-host fallback was tried, and the deploy
looked hung. Waiting for a container to finish starting is worth thirty tries; waiting for a
firewall to change its mind is not. A DNS or timeout failure now falls through after two tries and
asks the host itself, which is the check that was going to answer anyway. Twenty-eight seconds
instead of seven hundred and twenty. A WRONG answer still never falls back.

Findings had the same problem from the other side: a hundred runs of homozygosity each repeated the
same paragraph about what isodisomy is and what its absence does not rule out. Every finding is
still printed with its own measurements, and the shared explanation appears once.

---

## 5.10.2 "Dictyate"

**The build had been failing since 5.9.0 and the suite passed locally every time.**

`comparison.ts` reads an open-ended set of feature tracks from `track.extra`, and the property it
reads was never added to the shipped `FeatureTrack`. It existed only in an uncommitted edit, so the
repository typechecked against a file that was never pushed. Every release since 5.9.0 was red on
GitHub: first the build, on the missing property, and from 5.9.2 the checks as well, once a test
was added for a track the scorer does not enumerate.

The widened type is now declared where it is used, as `ScannableTrack` in `comparison.ts`, rather
than assumed of a type defined elsewhere. Nothing outside this module changed.

The behaviour the test asks for is now real rather than assumed. A track carried in the open-ended
set that no scoring mode enumerates was appearing in neither the tested list nor the untestable
one, so it was dropped without a word. That is the same defect this module objects to two comments
higher up, committed against itself: a figure listing four features where five were scanned says
nothing about the fifth. Every track the run scanned now gets a row, and one that was carried
without being scored says so and reports its interval count. The step is additive, so when the
scorer does enumerate these they arrive scored and it has nothing left to add.

**Deploying now stops on a dirty working tree instead of warning about it.** The checks run against
the working tree, so an uncommitted file can make them pass while the same checks fail on what was
committed. That is exactly how the above went unnoticed for five releases: a warning was printed
every time and read past. Set `ALLOW_DIRTY=1` to deploy uncommitted state deliberately.

---

## 5.10.1 "Dictyate"

A run locked the page. The copy-neutral scan rescanned every marker of a chromosome inside its own
window loop: about 216 windows over chr1's 65,000 markers is 28 million operations and 216
full-length allocations on that chromosome alone, and the whole genome ran as a single task. The
tab was frozen for its duration and the run log appeared all at once at the end, if it appeared at
all. Markers are now sorted once per chromosome, heterozygote counts come from a prefix sum, and
each window reads a binary-searched slice.

Scoring the parental origin of a finding walked the marker map three times over, once per finding,
and built a fresh two-element row for every marker it passed. Twenty-five findings on an 825,000
marker array is twenty million short-lived allocations holding the same values. The array is now
flattened once per sample into rows grouped by chromosome, and each finding takes a slice; the rows
are shared rather than rebuilt. Measured on a synthetic array at full size, that stage went from
9.0 s to 0.5 s, and a whole run from 9.0 s to 1.7 s.

The work is also broken into pieces that hand the page back between them, so the log paints as the
run proceeds rather than after it. Each phase says what it is about to do and how much of it there
is: how many windows over how many chromosomes, how many markers went into the runs-of-homozygosity
pass, how many findings the taxonomy produced, and how many of those are being scored for parental
origin.

**A scoring path dropped part of its own background.** Reached only through the rewrite above and
never released: for an event covering part of a chromosome, the rest of that same chromosome
belongs in the background it is compared against, and those are the markers nearest the event. Not
a rounding difference on a half-chromosome event. Caught before release by a check that compares
the new path against the one it replaced, marker for marker.

**The yield could stall a background tab.** Also never released. The first version handed the page
back with requestAnimationFrame, which does not fire at all while a tab is hidden, so a run the
user switched away from would wait indefinitely. That is a worse failure than the slow scan it was
meant to fix, since the slow one at least finished. It now yields through a MessageChannel message,
which is neither paused when hidden nor throttled to one a second the way a chained timer is.

**Nothing in this repository could have caught any of it.** The scan was quadratic in the size of
the array, so it only misbehaved at a size no fixture had, and it lived inside a React component
body where no check could reach it. Both scaling passes now live in `web/src/scan.ts`, and
`scan.check.ts` runs them at 825,000 markers, the size of a real array. It asserts on the shape of
the growth curve rather than on a stopwatch: cost per marker at four times the array size, where a
linear pass is flat and a quadratic one costs four times as much. Verified by putting the shipped
quadratic scan back, which the check rejects at 2.53x against a 2.0x limit while healthy builds
measure 0.84x to 1.30x. It also holds a whole-run budget, checks the yield fires once per
chromosome, and checks that progress continues with no requestAnimationFrame available at all.

---

## 5.10.0 "Dictyate"

Both partial requirements are closed, and neither was closed by lowering the bar.

**Two classes were declared origin-unreachable on reasoning that was true of one channel.**

A triploid's extra set: the taxonomy said band structure cannot say whose it is, which is true of
band structure ALONE, since the thirds are there whichever parent contributed. With a genotyped
parent the ambiguity disappears, and every run this tool is built for has one. At a marker where
the loaded parent is homozygous, a triploid carries one of their alleles plus two of the other
parent's, or two of theirs plus one of the other's, so their allele sits at one third or at two
thirds and the two are a third of the scale apart. Called by occupancy over many markers rather
than per-marker assignment, matching the trisomy mechanism, because per-marker band calling needs a
BAF spread under 0.053 and fails on every amplified class.

A complex genome: every DOSAGE statistic here is self-referenced against the array's own genome,
and a genome this disturbed has no undisturbed remainder to reference against. That was applied to
every channel, and the obligate-het channel is not self-referenced at all. It is Mendelian: a
parent who is AA has no B to give, and that holds however disturbed the rest of the genome is. A
complex genome now refuses the dosage channel and keeps the genotype one, which is narrower and
truer than refusing everything.

**And the genotype channel's confidence now varies with the evidence.** It reported the likelihood,
which is conditioned on the model being right and is decisive over hundreds of near-independent
Mendelian markers: 1.0000 at every evidence level tested, including both sides of the point where
the verdict flips. Two things changed. The reported number is bounded by what the validation
supports rather than by what the likelihood computes, using this project's own cluster-robust
figure: 251 of 251 correct from 13 independent units gives a zero-event error bound of 0.206, and
the review says in terms that quoting the uncorrected number overstates by a factor of 17. And the
ordering comes from the LOG MARGIN over the next-best hypothesis rather than from the probability,
because once the log-likelihoods are normalised the best hypothesis reaches exactly 1.0 in floating
point and every difference between a marginal call and an overwhelming one is gone. A first attempt
read the probability and clamped it, which reported the clamp rather than the evidence.

The reported confidence now spans 0.53 to 0.79 across the usable range, dips at the point where the
verdict flips, and cannot reach the top band. The CALLING GATE still runs on the raw likelihood,
which is the question it asks: whether the model is sure enough to name a hypothesis. The two are
different questions on different scales and the tests say so.

Three classes remain unanswerable and are named rather than counted: heterodisomy needs both
parents, tandem and inserted duplications carry no positional difference in either channel, and
reverse segregation is normal in copy number in 20 of 26 observed cases.

---

## 5.9.2 "Karyotype"

A requirements audit that runs against the shipped code, and three fixes a review found.

**The audit is the substantive addition.** Every other check in this repository tests a unit; this
one calls the functions a user's run calls and prints what each original requirement actually
produces. It exists because features here have repeatedly shipped complete, documented and never
wired: an origin read from a sign without its class, a timing test nothing called, a feature track
that matched nothing, an array gate that silenced every amplified sample, a report argument never
passed. Each passed its own tests, because each test exercised a fixture the application never
sees. The audit runs in `scripts/checks.sh` and currently reports nine requirements met and two
partial, with the partials named rather than rounded up.

**The shared axis is guarded at both ends.** Everything downstream reads a feature's `observed` as
a share of regions: the axis is labelled in percent, the bars share one scale, the grid compares it
against a per-region count. A scoring mode returning a density or a covered-base count instead puts
a foreign quantity on that axis, and it rescales every OTHER bar with it. Measured: a density value
of 20.09 shrank a real fragile-site result of 0.417 to 1.9% of the plot width and printed it as
"2009%". Such a value is now carried as untestable with the reason rather than charted, and the
axis calculation refuses it a second time at the line that computes it.

**Per-region overlap is indexed.** It linear-scanned every interval of every track for every
region, which for a whole-genome track of half a million intervals is hundreds of millions of
comparisons on the browser's main thread. Now grouped by chromosome and binary-searched, verified
against brute force on 12,000 random queries and on the abutting, nested and cross-chromosome cases
a binary search is most likely to get wrong.

**And the audit printed under the wrong heading**, which is cosmetic but makes a passing gate read
as belonging to the check above it.

---

## 5.9.1 "Karyotype"

Restores the service. 5.8.0 and 5.9.0 shipped codenames that were not on the release ladder, and
`build_info.current()` raises on an unknown name. `/api/health` calls it on every request, so both
releases returned 500 for the whole service rather than failing cosmetically.

`release-check.sh` passed both. It validated that a codename was not REUSED and that it matched the
changelog heading, and never checked that it EXISTED, which is the half that the application
enforces at runtime. It now fails a build whose codename is absent from RELEASES, verified by
running it against a name that is not there.

Both missing names are added to the ladder rather than the releases being renamed, since they are
already tagged and published.

---

## 5.9.0 "Karyotype"

A genome viewer replaces the charts on screen, and the analytical panels move to the report.

**The headline is a map now.** Every autosome to scale on one shared base-pair axis, detected
regions drawn on the chromosome itself, and one lane beneath each for every site class the tool
scans for. Chromosome extents and centromere positions come from the gap annotations already in the
track, so the ideogram cannot drift out of step with the features drawn on it. One axis across all
rows, for the same reason the enrichment panel shares one: per-row scaling would make chr21 and chr1
look the same size.

**It is a viewer rather than a picture.** A region is clickable and answers for itself: its span,
every site class it overlaps, and whether any of them offers an alternative explanation. Lanes can
be hidden from the key. The report keeps the static figure, which is the same geometry and colours
without the interaction a printed page cannot carry.

**A star marks a region with a mundane explanation available**, and getting that flag right took
two attempts. Flagging on contact would have starred nearly everything, since late-replication
valleys cover most of the genome. Flagging on significance alone starred 27 of 27 regions on a real
run, because significance is a statement about the SET and can hold for a class the null already
expects three regions in four to overlap. The flag now also requires the class to reach twice the
chance rate, which makes it mean what a reader takes it to mean: this region sits somewhere it
usually would not. On a test set with six of twelve regions planted on real fragile sites, exactly
those six are starred.

**The panels were silently dropping features they could not test.** A track with no computable p
vanished from the figure, so a reader saw four features listed where five were scanned and had no
way to know about the fifth. Untestable classes are now carried, named under panel A, and shown in
the region matrix, which is about coverage rather than power.

**And the figures are one composed set.** Every panel shares a width and a label column, so a
feature reads straight down the whole figure. Capped intervals rather than bars, so a range does
not look like a quantity. A legend. Frequency axes on the permutation nulls. The region matrix is
transposed to keep features as rows, which also avoids rotated text the report's renderer cannot
draw.

---

## 5.8.0 "Nondisjunction"

The comparison figures are rebuilt to be readable and to be the same figure on screen and in print.

**They had no axes.** No tick marks, no tick labels, no stated unit. A reader could see that one bar
was longer than another and could not recover a number from it. Every figure now carries an axis
with ticks at round values, chosen on the 1-2-5 progression a person would pick, and every axis
states what it measures.

**Screen and report were two implementations of one picture.** The same figure was 260 units wide
in one and 210 in the other, with rows 26 high against 18, and they were maintained separately. Two
drawings of one idea drift, and a reader who notices the drift has to distrust both. Layout now
happens once and emits a list of marks; each renderer only knows how to draw a line, a rectangle, a
dot and a string, so a divergence is not expressible.

**One typographic scale**, one palette, one set of margins, shared by both. Panel letters A to D so
a caption can refer to a part. Captions generated from the data that produced the figure, so one
lifted off the page into a manuscript arrives with its method attached. Significance carried by a
symbol as well as by colour, so a figure survives being printed in grey.

**And panel D was drawing an empty matrix.** It read region names out of the enrichment's `hits`
field, which holds FEATURE names, so nothing ever matched: the grid reported that no region touched
any feature while the panel beside it reported coincidence on the same data. Per-region overlap is
now computed against the track directly and indexed by position, and a check asserts the two panels
agree, since two panels of one figure contradicting each other is worse than either alone.

---

## 5.7.2 "Synizesis"

Two of the three outstanding items are closed. The third could not be, and the attempt is recorded
rather than shipped.

**The calibration maps are fitted and shipped.** Not the methods review's, which were specified,
never delivered, and could not be reproduced because the corpus carries no material labels. These
are fitted on THIS implementation's posterior over THIS corpus's noise, keyed on the material the
tool assigns at runtime, which is self-consistent by construction: they calibrate the assignment
actually made rather than one needing labels nobody has. Fitted leave-one-array-out, so every
accuracy quoted comes from rows the map never saw.

They were checked against the raw posterior before being shipped, because a map that does not help
is complexity for nothing. Expected calibration error, raw to mapped: 0.0165 to 0.0065 on bulk,
0.0129 to 0.0089 on trophectoderm, 0.0135 to 0.0081 on single ESC, 0.0085 to 0.0014 on blastomere.
They are the default, so a caller gets a calibrated number without knowing they exist, and passing
an empty calibration still yields the raw posterior with its own warning attached. The material
keys are a stand-in and say so: with no labels, the arrays were split into four noise tiers and
each named for the material it is characteristic of, so these calibrate the noise a material
carries rather than the material.

**Copy-neutral loss of heterozygosity is scanned at segment resolution.** Half-overlapping windows
of 600 markers as well as the whole chromosome, so a partial event is reported at its own extent
rather than as the entire chromosome. Both scales are kept on purpose: the chromosome pass is the
one with a detection floor on amplified material, since a 12 Mb-scale interval has none at any
mosaic fraction with one parent. The redundancy that leaves is collapsed by keeping the widest
interval covering a position, because a precise extent that comes back not-evaluable is worth less
to a reader than a coarse one carrying a parent and a confidence.

**The genotype channel's saturation could not be fixed and the attempt is documented.** Its
posterior returns 1.0000 across every evidence level, and the intended repair was the one that
worked for the dosage channel: marginalise the nuisance parameter instead of plugging it in, since
dropout is estimated from a heterozygosity shortfall whose own caveat lists four confounds absorbed
into it. Implemented and measured, it moved the answer in the fifth decimal place, 0.999869 at its
most favourable, and cost five times the compute. It was reverted.

The reason it fails is worth stating: the saturation is not caused by treating dropout as known. A
Mendelian likelihood over hundreds of near-independent markers really is that decisive under its own
model, and the real error rate on this channel is set by contamination, a mislabelled sample and
model mis-specification, none of which any nuisance parameter represents. So the honest handling
remains the one already in place: the channel is capped below the top band, reports itself
uncalibrated, and its band rather than its digits is the output.

---

## 5.7.1 "Synizesis"

The comparison was never bundled into the main report, because the caller did not pass it.

The field was on the report input, the drawing code was in place, the standalone report worked and
the panel offered it. Every part was present except the argument, so `input.comparison` was always
undefined and the section silently never printed. The addon ran, produced a result, and contributed
nothing to the report it was supposed to fold into.

One line fixes it. What was missing was the check, which now builds the real report both ways and
looks: with a comparison it must carry the charts and the caveat and be larger, and without one it
must carry no trace at all, since an empty section reads as a negative and this analysis has a
genuine negative that must not be confusable with absence.

Measured on the shipped feature track: standalone report 22 kB, main report with the section 39 kB,
main report without it 18 kB.

---

## 5.7.0 "Synizesis"

Three defects were between a detected abnormality and its parental origin, so most classes were
detected and then refused a call. And the feature comparison now runs over the whole run.

**The array gate silenced every amplified sample.** A BAF-spread threshold at 0.11, adopted from
MoChA, refused 9 of the 14 worked examples and 852 of 877 arrays in the reference corpus: every
single cell, blastomere and trophectoderm biopsy. On exactly the material this tool exists for, no
parent was ever named. It was redundant rather than protective, and that was measured before it
was removed: over injections carrying the real per-chromosome noise of 35 arrays, band A accuracy
on the noisiest third is 0.9993 against 0.9999 on the cleanest. Array noise already reaches the
answer through the self-referenced standard error, so a noisy array earns a lower band rather than
a silence. What replaces it is the refusal that has a reason: a genome with no undisturbed
remainder has nothing to self-reference against, which is a property of the genome rather than a
verdict on the array.

**The taxonomy's findings were scored only when a whole-chromosome aneuploidy happened to be
present.** The scorer was nested inside a guard that read the whole-chromosome set alone, so a run
whose changes were all copy-neutral events or runs of homozygosity got no origin on any of them,
which is most of what the taxonomy detects.

**And those findings were labelled segments when they are whole chromosomes.** Copy-neutral
detection runs one window per chromosome, so every one of them spans a chromosome, but each was
reported as a segment and scored against the segment floor. On amplified material that floor does
not exist at any mosaic fraction, so the class was detected and then refused for a reason that did
not apply to it. Measured on single-cell material: the same event reads not-evaluable as a segment
and band A as a whole chromosome. The finding's own class now picks its floor too, which matters
because copy-neutral is the largest-signal class rather than the hardest.

What remains refused is refused honestly: a 13.7 Mb segment on single-cell material with one parent
has no detection floor at any fraction, and an array with a call rate of 0.530 has nothing left to
reference against. Both say so, and both name the second parental array as the remedy.

**The feature comparison runs over the whole run rather than per sample.** One chip contributes a
handful of regions and the matched null has no shape under five, so a per-sample comparison
answered "no conclusion" on almost every card. Pooled, the run is a dataset, and the question was a
cohort question anyway. Marker positions are unioned rather than concatenated, since two arrays of
one platform share almost every marker and counting each twice would inflate the density the null
is matched on. Region names carry their sample so a coincidence can be traced back.

**A fourth chart: the permutation null itself, with the observation marked in it.** The most
defensible figure of the set, and it costs nothing because the enrichment already computed the
distribution. A p value is a summary of that picture and summaries mislead both ways: a ratio near
one reaches a small p when the null is tight, a large ratio reaches nothing when it is broad. An
observation the permutation never reached is drawn at the edge and labelled as outside, which is
the strongest result this analysis produces.

---

## 5.6.0 "Bouquet"

The feature comparison becomes an optional addon with its own report, and the defect that made it
meaningless is fixed.

**The defect, which is the important half.** The shipped hg19_features.json stores each interval as
["1", 61300000, 84900000, "FRA1B"], while FeatureInterval is an object and every consumer reads
`f.chrom` and `f.startBp`. On a tuple those are undefined, so the overlap test compared undefined
against a chromosome name and returned false for every marker of every region. The enrichment
reported ZERO overlap with every feature on every real run, whatever the regions actually
overlapped, and attached a p value to it. Nothing failed, because every test built intervals as
objects: the suite exercised a shape the application never sees. Tracks are now normalised on load
and both shapes are accepted, so the fix does not depend on regenerating a data file.

Measured after the fix, on the shipped track: regions placed on real fragile sites read 100%
overlap against a 12% null, fold 8.36, p=0.0012; the same regions moved 40 Mb away read 0% and the
analysis flags long genes instead. Before it, both read zero. The check that was missing now loads
the file the application actually loads and asserts both halves, since either alone passes with a
broken track.

**Why it is now optional.** It answers a different question from the rest of the run. Everything
else asks whose a change is; this asks whether the change sits where the genome breaks anyway. Met
side by side, the second reads as evidence about the first, and it is not: the late-replicating
fragile compartment is established on both parental genomes from the first cell cycle. So it no
longer runs automatically, no longer prints into the main report, and carries that sentence on
every output.

**What it produces.** A panel under each run, shut until opened, with three charts: the observation
against its own null on one shared axis, the same thing as a fold so features can be ranked, and a
grid of which region touched which feature, which is where an enrichment resting on two regions out
of twenty becomes visible instead of hiding inside a p value. Plus what a coincidence with each
feature would mean, and methods generated from the run that produced them rather than written once
and left to drift. Significance is called at 0.05 divided by the number of feature sets tested.

It has its own PDF, and folds into the main report once it has been run, drawn by the same function
from the same numbers. Until then the main report omits it entirely rather than printing an empty
section, because a heading with nothing under it reads as a negative and this analysis has a
genuine negative that must not be confusable with absence. Under five regions it says there is no
answer rather than reporting no coincidence.

Segments and taxonomy findings are both compared: a copy-neutral event and an isodisomy are
chromosomal changes exactly as a deletion is. Comparing only segments left the panel reporting zero
regions on runs whose changes were all findings.

The release-name ladder was spent again; eight names are added.

---

## 5.5.2 "Telomere"

The deploy gate was reporting a failure on a host that was serving correctly, and it did so three
releases running.

Outbound DNS is blocked in some environments this script runs from, so the tunnel-routed URL returns
nothing while the site is perfectly healthy. The gate read an empty answer as a wrong answer and
printed FAIL for 5.4.0, 5.5.0 and 5.5.1, all three of which were live and correct. A gate that cries
wolf is a gate people stop reading, which is the reason its retry window was widened in 5.0.1 and
the same lesson arriving a second time.

An EMPTY answer now falls back to asking the host itself, over the connection the script already
used to deploy, and says so in those words when it passes that way. A WRONG answer never falls back:
that is a real failure and stays one, which is verified rather than assumed.

---

## 5.5.1 "Telomere"

Measured whether "call M by absence of P" is the weaker arm here, as an external review said it
would be. It is not, and no correction ships.

The review measured a maternal-origin gain on trophectoderm as correct 0.402 of the time against
0.727 for the paternal arm, a 32.5-point gap, and instructed that the two arms be calibrated
separately. Its stated mechanism was that the loaded parent's markers anchor the frame, so the arm
needing displacement away from the anchor loses.

Measured on this implementation over 210,000 injections carrying the real noise of 35 arrays and
split by which parent's copy was actually affected: the gain gap is 1.3 points and runs the OTHER
way, the largest gap anywhere is 2.5 points, and the top band reads 0.9999 against 0.9995. The
32.5-point asymmetry is absent.

The reason is architectural rather than lucky. The anchoring the review describes is the directional
null this project removed earlier: a raw one-parent centroid sitting at -0.031 on trophectoderm
under no event, which self-referencing against the array's own genome brought to -0.001..+0.006. The
two arms are now exact mirrors, with the maximum of |mean(loaded) + mean(other)| over every class
and fraction at 0.00e+0 and mirrored observations giving posteriors that sum to 1.000000000.

So fitting the review's asymmetry onto this statistic would have biased every maternal call by up to
32 points toward a defect already engineered out. The check file now pins the mirror symmetry, so
the anchoring cannot return unnoticed and quietly penalise exactly the calls a one-parent cohort
depends on. Method and the full split in audit/calibration/FINDINGS.txt.

---

## 5.5.0 "Telomere"

The stage the run inferred is now shown in the run, and both measurements behind it are exportable.

**In the run.** A material panel opens each result, because the stage sets every number below it:
the drift floor, the variance inflation, the detection floors and the dropout that parameterises
every directional call, across a seventeen-fold range. A reader who cannot see which stage was
inferred cannot judge anything underneath it.

The panel shows the two axes side by side with what each one means, since they are easy to confuse
and they measure different things. Heterozygosity is how many heterozygous markers SURVIVED, which
tracks how much template there was. Allele-fraction spread at those markers is how far the
survivors SCATTERED, which tracks amplification. Where heterozygosity alone would have read as bulk
and the spread overruled it, the panel says so in its heading rather than presenting the demoted
rung as though heterozygosity had chosen it.

**The reason now matches the reasoning.** A demoted sample previously reported "17.2% heterozygous
... which is where trophectoderm material sits", crediting heterozygosity for a rung heterozygosity
had argued against. It now states what it would otherwise have been, the spread that demoted it,
and how the new rung was chosen. A plausible wrong explanation is the failure this project treats
as worse than an error.

**Exportable.** The spread appears in the streaming log and therefore the downloaded log file, in
the sample quality table, in the PDF's material section and quality card, and in `om stage --json`.

Also removes an em dash from the stage log line.

---

## 5.4.0 "Chromatid"

The stage ladder measured the wrong axis on its top rung. It now reads two.

**The defect.** Developmental stage was assigned from heterozygosity alone, in bands about 0.02
wide. Heterozygosity says how many heterozygous markers SURVIVED, which tracks template count. It
says nothing about how far the survivors SCATTERED, which is what amplification does and what every
constant keyed to stage actually encodes: drift alone spans 0.0011 to 0.0193 across these classes,
a seventeen-fold range.

**Measured across 877 arrays of this platform.** The four classes the ladder assigned had allele
fraction spreads at heterozygous calls of 0.229, 0.232, 0.241 and 0.251 at the median. That is no
separation against a within-class range of 0.10 to 0.13. And 176 arrays scattering at 0.232, which
is amplified material, were classified as bulk genomic DNA because they had retained enough
heterozygous markers to clear the top rung, then handed a drift constant seventeen times tighter
than a blastomere's. Unamplified DNA scatters at about 0.088.

**The correction.** Bulk requires enough heterozygosity AND unamplified scatter. The threshold is
0.11, the figure this project already carried from MoChA for excluding an array outright, sitting
between unamplified DNA at 0.088 and amplified material at 0.21 to 0.30. An array failing it is
demoted rather than rejected, and its heterozygosity picks which amplified rung, since that is the
right axis for how many cells contributed. Only the top rung is affected: a blastomere never
claimed to be unamplified, so nothing below bulk moves.

**Effect on the same corpus.** The bulk rung goes from 176 arrays at a median spread of 0.232 to 18
at 0.0772. All 158 reclassified arrays move to trophectoderm, placed by their heterozygosity. Among
the worked examples shipped with the tool, the four that keep the bulk rung read 0.0755 to 0.0885,
and two that were previously bulk on heterozygosity alone, at 0.1133 and 0.1482, are demoted.

The sample profile now carries the spread, computed in the same streaming pass that already summed
allele fraction at heterozygous calls, so it costs nothing. `--bulk-max-baf-sd` is the dial.

---

## 5.3.0 "Centromere"

The timing question is answered: whether a segmental change was carried by the gamete or arose
after fertilisation. It was shipped in 5.2.0 as dead code and is now live.

**What was wrong.** `callUniformity` existed, was tested, was described in the documentation and
printed by `om taxonomy` telling users that a second unit of the same embryo would answer this. It
was never called, and the unit count was hardcoded to one, so a user who did exactly what the tool
instructed got the identical unanswerable result. A promise that cannot be kept is worse than an
absent feature, and the check that now covers this says so in those words.

**How the grouping is decided.** Not by asking. Two biopsies of one embryo are the same genome and
concord at 95.8% of shared called markers, against 54.9% for a parent-offspring pair, a figure this
project had already measured for catching a parent labelling accident. Arrays are grouped by that
concordance, so nothing has to be labelled and a labelling slip cannot produce a confidently wrong
mechanism. Membership requires agreement with every member of a group rather than any one of them,
which stops a chain of near-misses merging two embryos through an intermediate.

**How the call is made.** An event present in every unit was carried by the gamete; one present in
some is confined to a lineage. Measured: meiotic 64 of 64 uniform, post-zygotic 6 of 7 non-uniform.
Events are matched between units by OVERLAP rather than identical edges, because two biopsies do
not place a breakpoint the same way and the intervals span tens of megabases against a breakpoint
resolution of about 8.7 kb. Requiring identical coordinates would have reported every genuinely
uniform event as non-uniform, inverting the answer.

The timing appears in the headline beside the parent, in its own report table, and lifts
gamete-borne change off the list of classes the run cannot answer. On a single-unit run it is
absent rather than blank, and the report says what would supply it.

---

## 5.2.1 "Interference"

The taxonomy's findings are now scored for parental origin through the same path as everything
else, which is what 5.2.0 claimed and did not do.

A copy-neutral event and an isodisomy carry a parental origin exactly as a deletion does, but they
arrived in the defect list with the origin unresolved because nothing had scored them. The dosage
scorer was chromosome-scoped and inline; it now takes the interval as a predicate and is used
twice, so a finding is measured over its OWN interval rather than borrowing its chromosome's
answer, and gets the same posterior, the same four bands and the same class-inversion veto.

Classes whose origin is blocked by the class itself are skipped rather than scored and discarded,
and a stray call arriving on one is ignored rather than trusted: a triploidy must not acquire a
parent from a number that means nothing for it.

Two log lines compared a dosage verdict against 'refused', which belongs to the genotype channel
and never appears there, so both reported success for every outcome including a withheld parent.
The trisomy mechanism gate is now also conditioned on the interval being a whole chromosome, since
copy number three is a whole-chromosome property and asking it of a sub-chromosomal interval
returns the by-exclusion answer every time.

---

## 5.2.0 "Interference"

The full taxonomy of chromosomal abnormality, including the classes that cannot be answered, with
every new class wired into the same machinery the old ones use.

**What was wrong before.** This tool found three things: a parental absence, a copy loss and a copy
gain. Everything else an embryologist looks at was not looked for, and silence read as absence. A
reader had no way to separate "this array has no uniparental disomy" from "this tool has never
checked for uniparental disomy". Fourteen classes are now enumerated, each saying what it rests on
and what a parental origin for it rests on.

**Four classes are newly detected, and need no parental array at all.** Copy-neutral loss of
heterozygosity, from heterozygosity depletion against the array's own background with copy number
unchanged. Uniparental isodisomy and segmental uniparental disomy, from runs of homozygosity past
the 13.5 Mb reporting length. Triploidy, from allele fractions occupying the one-third and
two-thirds bands while vacating the half band, which a diploid genome cannot do. And a genome too
disturbed to self-reference, which is reported as a finding in its own right rather than as a
refusal: the array may be perfect and the genome is what is disturbed.

**The copy-neutral detector will not fire on a deletion.** Depleted heterozygosity is equally the
signature of a lost copy, and calling that copy-neutral would name the wrong event and then invert
its origin, since loss and gain read opposite signs. A window whose intensity has moved belongs to
the deletion detector and is left to it. Where no intensity is supplied the class is reported as
loss-or-copy-neutral rather than assumed. The calling threshold also sits clear of the false-positive
floor: dropout that clusters rather than scattering already puts 1% of event-free windows at 40%
depletion.

**No run found is not no disomy, and the negative says so.** Runs find isodisomy, where both copies
are the same homologue. Heterodisomy leaves copy number at two and heterozygosity normal and is
invisible from an embryo alone, and 32% of confirmed uniparental disomy carries no significant run
at all. Both facts travel with every result rather than sitting in documentation. Runs across four
or more chromosomes are the pattern of shared parental ancestry, and those calls are flagged rather
than withdrawn: the runs are real, what they imply is what changes.

**Three limits are named so nobody chases them.** Uniparental heterodisomy needs both parents
alongside the embryo. Tandem versus inserted duplication carries no positional information in
either channel. Reverse segregation is a blind spot rather than a power problem: in 20 of 26
observed cases the copy number was normal, and it was the most frequent non-canonical pattern
across 23 complete meioses, so no marker density fixes it. Two further walls are conditional and
lift when the user supplies more, and the report lists which still stand for the run actually done.

**Everything goes through one list, not a second panel.** The new classes enter the same defect
display, the same headline with its confidence band, the same PDF, with a readable phrase for each
so a clinician need not know the code's vocabulary. Where a class carries no parental origin at all,
that is stated as a property of the class rather than left as an empty field, because a structural
impossibility and a failed attempt must not look alike. `om taxonomy` prints the whole table.

---

## 5.1.0 "Disjunction"

Every origin channel now emits a confidence and a band, not just the dosage one. Measuring what
those numbers are worth turned up a defect in the two channels that were already shipping.

**The gap this closes.** 5.0.0 gave the dosage channel a calibrated posterior and left the other
two alone, so a two-parent genotype call, which is the strongest evidence this tool has, printed a
bare parent name while a weak dosage call printed 0.62 beside it. The formatting told a reader the
opposite of the truth. All three channels now carry a number, a band and a reason, through the
defect list, the callout and all three PDF tables.

**The defect that found.** Both genotype channels return a posterior that does not vary. Measured
on the shipped obligate-het channel: 1.0000 at 0, 2, 8, 40, 120 and 300 exclusive markers out of
400. It flips its verdict between 8 and 40 and never moves its number. The two-parent share model
behaves the same way once given a realistic error, reading 0.9974 at the calling margin and 1.0000
everywhere above it. A number that does not vary is not a confidence.

This is not a fault in either likelihood. It is what a ratio over hundreds of near-independent
Mendelian markers does when taken at face value. The real error rate on those channels is set by
things no likelihood here represents: contamination, a mis-specified dropout rate, a sample that is
not the one on the label. So on those two channels the BAND is the output and the digits are not,
both are capped below the top band, and both report themselves uncalibrated. Only the dosage
posterior, which marginalises its nuisance parameters rather than plugging them in and floors its
error with drift that does not average down, earned its bands from measurement.

**The standard error on the two-parent channel is floored.** Sampling error alone is about 0.002
over the marker counts this channel sees, which would make any deviation clearing the 0.056 margin
read as certainty. The floor is the margin itself, the project's own long-standing estimate of
where this statistic stops being trustworthy, with sampling added in quadrature beneath it. This is
the same lesson the dosage channel learned from drift.

**What is still outstanding.** Giving the genotype channels a confidence that discriminates needs
the treatment the dosage channel got: marginalise the nuisance parameters, and validate against a
parent-child truth set. No such truth set exists in the corpus to hand. The families its filenames
suggest are not families under test, one nominal parent reading 55% heterozygous against a
diploid's 16.8%, so no pair from it can serve.

Detection is unchanged in this release. Nothing new is found; what is found is now reported with a
confidence on every channel.

---

## 5.0.1 "Anaphase"

The PDF said the dosage table carried a confidence column and it did not. The column is now there,
printing the calibrated number and its band, grey for bands C and D so a weak number cannot be read
as a strong one. A parent printed without its confidence is the exact failure 5.0.0 set out to
remove, and the report was still doing it.

---

## 5.0.0 "Anaphase"

Parental origin is no longer read from the sign of the allele-dosage shift. It is a calibrated
posterior that marginalises the copy-number class, and it comes with a confidence number and a
band on every call.

**The bug this fixes, stated plainly.** The dosage channel named a parent by taking the sign of the
self-referenced centroid shift, inverting it through the loss formula whenever the copy-number
class was unresolved. That default was not conservative. Gain inverts the map that loss and
copy-neutral LOH share: at a mosaic fraction of 0.10 the loaded parent's copy reads +0.0263 under a
loss and -0.0238 under a gain, so the same positive shift names opposite parents depending on a
class the tool usually could not resolve. On trophectoderm and blastomere material 89 to 100% of
detected events resolve an origin without a class, so the assumption was untested in the majority
regime rather than at the edges. Measured wrong-parent rate for a true low-fraction gain scored
that way: 0.551 to 0.580 at f = 0.05, across four material classes. Worse than chance, and
systematically so, because a sign inversion is not noise. Anyone who read a parental origin for a
gain or a possible gain from build 4.x should re-run it.

**What replaces it.** The class and the mosaic fraction are both marginalised into a posterior
probability that the affected copy came from the un-genotyped parent. The intensity channel feeds
the class and never the origin: at a fixed class and fraction its term is identical under both
parental hypotheses and cancels exactly. Where intensity resolves the class the posterior sharpens;
where it does not, it hedges across the inverting map and lands near 0.5, which is the honest
answer instead of a confident wrong one.

**Four bands, and every one of them carries its number.** A very confident, B confident, C weak and
direction only, D weak and not for reporting. Band D is not a coin flip: measured 0.604 to 0.636
with array-clustered intervals that all exclude 0.50, and calibrated within itself to within 1.2
points, so suppressing its number would hide a calibration that can be demonstrated. What changes
across bands is the words beside the number, not whether a number appears. Bands C and D render
dimmed so a weak number cannot be mistaken for a strong one at a glance.

**Two thresholds retired.** The 0.30 sign-security bound is gone: it was calibrated against
wrong-parent rates that were themselves produced by assuming the class, and on blastomere material
it refused 24.1% of events that sit in a band measured at 0.9971. A single threshold on fraction
cannot express this in any case, since fraction explains only 51.7% of the variance in achievable
confidence. The detection floor also no longer gates assignment. By the time a parent is named a
detection has already been made at z >= 2.576, and re-applying a power threshold refused events the
array did in fact see. The floor stays where it belongs, on the question of whether any array of
this kind at this width could answer, and as reported information on the call.

**One cell still withholds a parent.** Amplified material, an implied gain fraction under 0.15, and
an intensity channel that does not resolve the direction at 99%. There a small loss and a small
gain both explain the observation and name opposite parents, and the measured accuracy of a stated
parent is 0 of 34 on trophectoderm and 0 of 18 on blastomere. The event, its interval and its
evidence are all still reported. Only the parent is withheld, with the remedy stated: a second
parental array resolves the class categorically rather than by threshold.

**Calibration, measured here rather than asserted.** The recalibration maps this design calls for
were not available, and could not be honestly refitted, because the corpus carries no material
labels and the staging function separates ploidy rather than amplification. So the question that
decides whether the posterior is safe without them was measured directly: 140,000 injections
carrying the real per-chromosome noise of 35 arrays. Expected calibration error 0.0039, erring
under-confident in the middle bands by 2 to 3 points, which is the conservative direction. Band A
reads 0.99955 over 64,522 rows with no intensity channel at all. Every posterior the tool emits
until the maps arrive says in its own reason text that it is not recalibrated. Method, numbers and
limits in `audit/calibration/FINDINGS.txt`.

That measurement also reproduced the one defect independently. With no intensity supplied, true
gains reaching the top bands are correct 0 of 60. The algebraic gate was then tested and does not
work: a gain cannot displace more than 0.1296 at the fraction ceiling, but noise carries true gains
above it, so gating there demotes zero rows and catches zero errors. It is an identifiability limit
rather than a tuning failure, and it is now confirmed rather than assumed.

**Breaking.** The dosage channel's verdicts are `loaded-parent` and `other-parent`, replacing
`known-parent-lost` and `other-parent-lost`. The old names presumed a loss, which is exactly what
that channel cannot presume. The obligate-het channel keeps its own vocabulary, where a missing
haplotype really is missing and no gain can invert it. A dosage verdict in the retired vocabulary
is no longer honoured rather than being silently read as an answer. The `--sign-secure-f` dial is
removed with the threshold it controlled.

**Trisomy mechanism.** `SPH` is renamed `not-BPH`. Meiosis II non-disjunction with a crossover
produces both-homologue tracts distal to the centromere, so the both-versus-single homologue
distinction is not meiotic versus mitotic, and the second category pools non-recombinant meiosis II
with post-zygotic duplication. The call now states what it pools instead of inviting a reader to
hear a mechanism the data does not choose.

**Release names.** The ladder in `build_info.py` had been spent, and 4.14.0 and 4.15.0 took
"Kinetochore" and "Recombinase" back from 2.0.0 and 3.0.0. Six new names are added and
`release-check.sh` now fails a build that reuses one.

---

## 4.15.0 "Recombinase"

Two channels built on markers the tool has always discarded.

### Added

- **The untransmitted-haplotype channel.** Every origin call this project has made used markers
  where the loaded parent is HOMOZYGOUS. `untransmitted.ts` uses the complement, a disjoint set of
  comparable size that was simply unused: 27,302 to 58,571 markers per array. Where that parent is
  heterozygous and the sample reads homozygous, the transmission is determined, so the parent gave
  the allele shown and withheld the other.

  The advantage is not a cleverer statistic. The marker set is CLEAN BY CONSTRUCTION: in the
  parent-homozygous window only 32 to 90% of markers are truly heterozygous in the child, because
  the other parent often transmits the same allele, and those carry no information while still
  counting toward the denominator. Here every marker carries information. Measured 1.40 to 1.98x
  signal-to-noise above the obligate-het channel, on every amplified material at every fraction.

  **It is the only channel that gives a single blastomere a floor at all.** Against one parent that
  case has none at any fraction to 0.70, and still none at eight cells. Through this one it has
  0.628. That is above the callable bound, so this converts a material impossibility into a
  measurable quantity rather than into an answer, which is a different sentence to a reader.

  It also yields a per-array error rate needing no external truth: readings whose dosage sits at
  the extreme opposite to their own genotype call, measured 1.7 to 13.8% on this platform.

- **Trisomy mechanism from band occupancy.** Both parental homologues puts the other parent's share
  at 1/3 in one band; a duplicated single homologue puts it at 1/3 or 1.0 in two, neither at 2/3.
  The diagnostic is OCCUPANCY rather than a mean, which is what makes it work here: a per-marker
  three-band assignment needs BAF spread under 0.053 and misassigns 13 to 22% on every amplified
  class, while a fractional occupancy over hundreds of markers is insensitive to per-marker
  dispersion. AUC 1.000 from 400 markers.

  Reported positively for both-homologues only. The single-homologue bands are also populated by an
  ordinary euploid genome, so occupancy there has power 0.134 against euploid and means nothing
  alone.

### Fixed

- **The mechanism call is gated on copy number three being established**, and the gate was added
  because the ungated version got it wrong on real data: a euploid chromosome of a confirmed
  parent-child pair came back "SPH", confidently, by exclusion. It answers that for every normal
  chromosome, because a euploid genome populates both of the bands it reasons from. Asking the
  question at all requires the copy number first.

---

## 4.14.0 "Kinetochore"

Fewer refusals, by asking the right questions separately instead of one question that fails as a
whole. Twelve of twenty-four material-state-parent combinations are now callable where the module
previously recognised four.

### Changed

- **Origin and class are separate verdicts.** This is the largest single source of refusals removed.
  Power to detect an allelic imbalance exceeds power to resolve which state produced it, and on the
  material this tool targets the gap is total: at 400 informative markers 100% of detected events on
  trophectoderm and blastomere resolve an ORIGIN and none resolves a CLASS. A caller emitting one
  verdict had to refuse every one of them, discarding an origin it could support. `classVerdict` and
  `classWhy` are now their own fields, and an unresolvable class no longer takes the origin with it.
  Lifting the class needs a three to fivefold narrower window log2R spread, measured at 0.17-0.22
  against the 0.029-0.081 required, and four times the markers buys 1.2-1.4x. It is not reachable by
  collecting more of the same, so it is reported rather than chased.

- **Floors are state-aware and parent-count aware.** The module shipped with loss-only floors and so
  refused the class it handles BEST. Copy-neutral LOH is the largest-signal state at every material,
  because copy number stays at 2 and the genotype caller never degrades: median call rate 0.867 at
  copy-neutral log2R against 0.287 below -1.5. On a trophectoderm biopsy with ONE parent its origin
  floor is 0.186, comfortably callable, where a loss on the same array is 0.625.

- **A second parent is now modelled as an input, not an aspiration.** On the same single file it
  moves a TE whole chromosome from 0.625 to 0.186, a factor of 3.36, where one cell to five moves
  0.186 to 0.135, a factor of 1.38. The app passes the count automatically; the CLI takes
  `--parents 2`.

- **A trophectoderm loss reports an unassigned imbalance rather than nothing.** It has a floor of
  0.625, too high for the sign to be secure but not absent, so the event is reported without a
  parent instead of being refused as unevaluable. Only one combination has no floor at all and it
  stays refused: a single blastomere loss against one parent, at any fraction to 0.70 and still none
  at eight cells. That is a material limit and no file the user can load moves it.

---

## 4.13.3 "Cohesin"

### Fixed

- **The mosaic-fraction inversion was the loss formula applied to every state.** A methods review
  derived the full algebra and verified it by brute-force copy counting to 1.1e-16. The three
  inversions differ: f = 4d/(1+2d) for a loss, 4d/(1-2d) for a gain, 2d for copy-neutral LOH. At
  d = 0.04 those are 0.148, 0.174 and 0.080. Sharing the loss form was correct on losses and wrong
  in the OPPOSITE direction on gains, which is the worse way to be wrong: the error inflates the
  fraction rather than shrinking it. `fractionFromShift` now takes the state.

### Corrected

- **Copy-neutral LOH is the easiest class to assign a parent to, not the hardest.** Rank order by
  deviation is CNN-LOH > loss > gain at every mosaic fraction, because copy number stays at 2 so
  the genotype caller does not degrade: median call rate 0.867 at copy-neutral log2R against 0.287
  below -1.5. The intuition that a class with no copy-number signal must be hardest is backwards.
  Detection is the hard half there, 1.75 to 17.1x harder than assignment.

- **"A gain shifts about a third as much as a loss" is the f = 1 endpoint.** The pooled ratio is
  (2-f)/(2+f), which is 0.905 at f = 0.1 and 0.818 at f = 0.2, so the mosaic-range penalty is 1.1
  to 1.7x rather than 3x.

- **"The signal that finds the event destroys the evidence that assigns it" is half wrong.** At a
  vendor no-call the discrete genotype carries 0.0000 bits about origin but the continuous BAF
  carries 0.0471, and BAF is present at 88-91% of them; the cause is low intensity, not an
  off-cluster reading. Discretisation throws the information away, not the event. The refusal on
  whole-chromosome losses survives for a different reason: in this dataset a loss large enough to
  see in one cell co-occurs with an array too damaged to self-reference, and the two are perfectly
  confounded. All 70 whole-chromosome losses sit on arrays with 40-100% of autosomes deviant.

- The review is committed at `audit/ORIGIN-CONSULT.md` with `boundary_of_certainty.csv` and
  `refusal_taxonomy.csv`, so the 22 verdicts and 14 refusal conditions can be read rather than
  paraphrased.

---

## 4.13.2 "Cohesin"

### Added

- **Continuous integration.** Dependabot has been opening grouped pull requests against nothing, so
  the merge-if-green design in its config was unavailable and every bump was checked by hand. Three
  jobs, so a failure names itself: build and lint, the self-checks plus the bundled examples, and
  release metadata.

- **`scripts/checks.sh`**, which runs all 31 self-checks each from the directory it needs. A
  `for f in src/*.check.ts` from the repo root reports PanelTable and PrimerOptions as failing,
  because they resolve their component through Vite at `/src/...` against the working directory.
  The failure is a false alarm that costs a re-run to establish, and a runner that cries wolf
  teaches you to skim its output.

- **`scripts/release-check.sh`**, asserting the version the build reports, the newest changelog
  entry, the codename and the citation table all agree. It found five releases with no changelog
  entry at all on its first run: 4.12.1 through 4.13.1 were committed and deployed while the
  edits meant to document them silently matched nothing. Those entries are now written.

- **`scripts/deploy.sh`**, replacing six steps run by hand every release, with the health check as
  a gate that exits non-zero rather than output someone has to read. A release once shipped
  reporting the previous version and was caught only because the output happened to be read.

- **`cli/examples.check.ts`**, the only check here that guards an answer rather than a build. Each
  bundled example carries an `expect` string making specific numeric claims, and nothing verified
  them, so any threshold moved in this project could falsify one silently. It runs the shipped
  modules over the files a user actually downloads and asserts the opposite-homozygote rates,
  second parental contributions and inferred dropouts still match the prose.

---

## 4.13.1 "Cohesin"

### Fixed

- **The per-locus deletion test did nothing when only an oocyte donor was loaded.** Its form was
  gated on the oocyte alone, which was correct until 4.8.3 made oocyte-only runs possible. After
  that a run with only an oocyte rendered the form and enabled the Run button while the handler
  returned immediately for want of the sperm donor: no result, no error, no spinner. The gate asks
  for both parents now and names whichever is missing. A control that is live in a state where it
  cannot act is worse than one that is absent. The test itself was never broken; it needs a marker
  where one parent could not have supplied the allele, so it needs two people.

---

## 4.13.0 "Cohesin"

### Added

- **A second family in the bundled examples**, found by searching the public deposits rather than
  reusing the series already in hand. A donor and two of its children from GSE290961, on the same
  Axiom platform. The pair is the point: the same relationship read from bulk DNA and from a single
  amplified cell. One links at 1.11% opposite-homozygote with a 9.0% second parental contribution
  and reads dropout 0.008; the other at 1.82% with 8.7% and reads 0.193. Nothing is declared for
  either. No example showed that contrast before.

- **The subset's cost is stated where the examples are defined.** Linkage, stage inference and
  whole-chromosome events survive every-eighth-marker sampling because each uses a whole genome or
  a whole chromosome. A segmental change does not: the resolution floor is 2,400 informative
  markers and a 12 Mb region holds about 390 at that density.

### Searched and not found

No sample carrying a chromosomal change attributable to a parent. GSE186407 is 166 arrays with no
parental DNA. GSE290961 has 158 arrays, nine bulk-quality candidates, six with confirmed children,
and 22 arrays carrying a whole-chromosome event. The two sets do not intersect, and not by
accident: every array with an event has a call rate between 0.587 and 0.868 and a BAF spread
between 0.219 and 0.300, against 0.061 to 0.085 for the bulk arrays. In this material a detected
whole-chromosome loss travels with a collapsed call rate.

Provenance corrected: the examples header claimed every file came from one series, which three no
longer do. The second is cited by accession, no publication having been confirmed for it.

---

## 4.12.3 "Tetrad"

### Added

- **A Syngamy example that passes.** Every example was a refusal or a negative, so the set read as
  though the tool only ever says no. GSM4472424 is a trophectoderm biopsy of the donor's own child,
  confirmed at a 0.66% opposite-homozygote rate with a second contribution at 14.7% of 74,399
  markers and no chromosomal change. It also carries the intensity column, which none of the
  others do: without it the copy-number channel is dead on every bundled example.

---

## 4.12.2 "Tetrad"

### Added

- **Both origin channels in the report.** A genotype table carrying the exclusive-marker count,
  which is the one number checkable without trusting the model, and a dosage table for whole
  chromosomes with the shift, its z, the implied fraction and the central window. Separate tables,
  because the two answer the same question from different measurements and a reader needs to know
  which one answered.

- **A documentation section on the dosage channel**: why self-referencing is the method rather than
  a refinement, why drift and not marker count sets the uncertainty, the order the four questions
  are asked in, and why no parent is named below a mosaic fraction of 0.30.

### Fixed

- **The documentation nav scrolls inside itself.** At 35 sections the list outgrew the viewport,
  and a sticky element taller than the screen hides its own tail, so the last sections could not be
  reached without scrolling the article. Mobile opts out, being a full-width header there.

---

## 4.12.1 "Tetrad"

### Added

- **The measured correlation between the dosage and intensity channels, and a joint term using it.**
  The review fitted this on technical-replicate differences (-0.055 to +0.036) and means (up to
  -0.46); neither applies to the shipped statistic, which is self-referenced, and that subtraction
  removes exactly the artefact separating those two figures. Measured on the shipped quantity over
  81 arrays: bulk -0.058, blastomere +0.486, esc-single +0.508, trophectoderm +0.633. Bulk is
  independent and every amplified material is strongly correlated, the opposite of what quadrature
  assumes, which would overstate the joint z by 1.27x on trophectoderm.

  Intensity enters DETECTION and never DIRECTION. On haploid products of a known parent log2R
  cannot distinguish maternal from paternal (p = 0.54) while oriented dosage separates them at
  1.3e-15, so the joint term decides whether an event is present and the dosage sign alone decides
  whose it is.

---

## 4.12.0 "Tetrad"

The dosage channel rebuilt to the methods review's specification. 4.11.0 stopped it naming a
parent; this is the statistic that earns the right back, and mostly declines to use it.

### Changed

- **The statistic is a self-referenced centroid shift, not a band-occupancy likelihood.** Orient so
  the loaded parent's own allele is low, keep markers where that parent is homozygous, take the
  central window 0.20 to 0.80, and subtract the same quantity computed on the array's OWN other
  chromosomes. Self-referencing is what removes the directional null: the raw one-parent null sits
  at -0.031 on trophectoderm and -0.023 on blastomeres under no event, pointing at the parent that
  was not genotyped, and on TE that offset is the shift a real mosaic fraction of 0.117 would
  produce. Subtracting the array's own genome brings the null median to -0.001..+0.006.

- **The standard error is floored by within-array drift, not by sampling.** Drift does not average
  down with more markers: against a sampling term of 0.0019-0.0102 it runs 1.44-1.90x larger on
  amplified material. Omitting it is how a z of 15 arrives on a chromosome independently verified
  diploid. Variance inflation from spatial correlation is applied per material (bulk 0.94,
  blastomere 3.63 per chromosome), because effective independent markers saturate near 250 per
  chromosome out of a nominal 900-1,100 and adding markers past that buys nothing.

- **The mosaic fraction is inverted correctly**, f = 4d/(1+2d) from E[BAF] = 1/(2-f), not f = 2d
  from the per-cell form, which understates it about 1.8x.

- **The guard's two jobs are split.** Array quality is a property of the array, asked once, using
  MoChA's gate of BAF spread above 0.11 at heterozygous sites. Evidence is the centroid shift. The
  old single guard conflated them and keyed on a proxy for call rate.

- **Evaluability is decided before the data is read**, from measured detection floors: a 12 Mb
  interval is out of reach on every amplified material, and a blastomere against one parent has no
  floor at any fraction to 0.70. Those return `not-evaluable` rather than a refusal, and the
  distinction is the point. A refusal says this array was bad; not-evaluable says no array of this
  kind at this width could have answered, which sends a reader to change the design rather than
  re-run a sample. That question is asked FIRST for the same reason: nearly every amplified array
  fails the MoChA gate, so asking quality first would report a QC failure for a study-design limit.

- **A parent is named only above an implied fraction of 0.30.** Below it, between half and all
  detections name the wrong parent. Between detection and that bound the verdict is
  `imbalance-unassigned`: the event is reported, the class is withheld.

### Verified against the arrays that produced the wrong answers

- The pronucleus chr1 that once returned both-copies-present at posterior 1.0000 is now
  `array-excluded`, on BAF spread of 0.256 at heterozygous sites against the 0.11 gate, which is a
  property of the array rather than a proxy for it.
- The two chr16 trophectoderm biopsies now read `not-evaluable`, naming the interval width and the
  material, which is the output the review specified for them.

---

## 4.11.0 "Diakinesis"

The dosage channel stops naming a parent. A methods review measured its null and the result is
disqualifying as written.

### Fixed

- **The one-parent null is off-centre, and it points at the parent that was NOT genotyped.** Raw
  centroid null medians are -0.031 on trophectoderm and -0.023 on blastomeres under NO event at
  all. On TE that offset is the shift a genuine mosaic fraction of 0.117 would produce. The
  mechanism is the orientation step itself: the loaded parent's allele is the one always
  identifiable, so dropout of the other parent's allele moves readings toward it more often than
  the reverse. This module's check asserts symmetry between the two DIRECTIONS of the statistic and
  that assertion holds; it does not protect against a null that is off-centre to begin with, which
  is a distinction worth keeping in mind about symmetry tests generally.

- **And the error is confident.** On the honest null the wrong-sign tail reaches z = -15.9 at the
  0.1st percentile, with 0.6% of null units beyond |z| = 10. Below a mosaic fraction of 0.3, the
  proportion of detections naming the WRONG parent runs 0.50 to 1.00. Posterior 1.0000 on noise is
  not a bug that was fixed in 4.10.0; it is reachable whenever the statistic is not self-referenced
  against the array's own clean genome, which this one is not.

  The channel now reports the EVENT and withholds the CLASS. That is the published response to this
  exact dilemma: MoChA left 29% of its events unassigned because power to detect an imbalance
  exceeded power to resolve which imbalance it was.

### Corrected

- **The mosaic expectation was wrong by a factor of (2-f).** An earlier note reasoned that a mosaic
  fraction f displaces the expected dosage to 0.5 + 0.5f. That is the mean of PER-CELL frequencies
  and assumes a monosomic cell contributes as much DNA as a disomic one. An array reads POOLED
  dosage and the loss removes template from the denominator too, so the correct expectation is
  1/(2-f). The old form overstates displacement up to 1.95x at low f, puts the 0.65 band edge at
  f = 0.30 where it truly sits at 0.46, and understates an inverted fraction about 1.8x. In logit
  space the shift is additive, -log(1-f), which is the form to build a likelihood in. Loss WITH
  reduplication is the exception, where total DNA is unchanged and (1+f)/2 is right, so the two
  mechanisms differ about twofold in implied f and must be separated by log2R before any fraction
  is quoted.

- **Mosaicism does not live in the unresolved readings**, which was the premise the guard added in
  4.10.0 rests on. Measured across stages, the unresolved zone's share of band redistribution never
  reaches a majority at any f. Below f = 0.3 in a blastomere it is 0.02 to 0.20 while the extremes
  take 0.57 to 0.92: at low f the shift is a change in the allele-dropout BALANCE, readings tipping
  from one extreme to the other, not intermediate readings accumulating.

- **Two biopsies of one embryo agreeing is not evidence.** Under the null with no event, this
  statistic correlates 0.73 between replicate arrays and the unresolved fraction correlates 0.91,
  because the drift is a reproducible property of the DNA and its amplification. The agreement
  between the two chr16 biopsies was quoted here as an internal consistency check; it is not one.

- **The blastomere in the 4.10.0 note is a paternal pronucleus** (GSM4774681), not a blastomere,
  and its chr1 is genuinely absent rather than noise: only 10.0% of its chr1 markers reach
  log2R > -0.5 against 77.2% elsewhere. A region can be a complete loss and still produce a
  middle-band-rich profile that a band-occupancy likelihood reads as "both copies present". The 3x
  guard refused it for the wrong reason, keying on a proxy for call rate.

The review is committed at `audit/MOSAIC-AUDIT.txt` with its own limits section.

---

## 4.10.3 "Diplotene"

### Reverted

- **4.10.2's concurrent Ensembl prefetch made resolution slower and is withdrawn.** Measured on the
  deployed build: 69s against a 35s baseline, and one request reached 125s and was cut off by the
  tunnel with a 524. The reasoning behind it was wrong in a way worth writing down. Ensembl's
  throttle is not a simple per-second cap that concurrency can hide under: concurrent requests from
  one IP queue behind each other or are penalised, so three at once cost more than three in a row.
  Two of the three were speculative as well, since the gene lookup is only a fallback and the
  assembly call is not always reached, so it was adding load to a throttled endpoint to warm a
  cache that often went unread.

  The helper is kept in place, disabled, carrying its numbers, because the next person to read that
  page will have the same idea and should not have to re-run the experiment.

  The measurement that stands: NCBI answers in 0.09s, gnomAD moves 928 KB in 0.14s, Ensembl takes
  12.8s for a 2 KB record and 18.9s for a 426-byte one, and Ensembl's own /info/ping answers in
  0.30s from the same container. The route is fine and the payloads are tiny. The cost is per-IP
  throttling at Ensembl and it is not something this end can optimise around by rearranging calls.

---

## 4.10.2 "Diplotene"

### Fixed

- **Variant resolution was spending its whole wall time waiting on Ensembl, one call at a time.**
  Measured from the deployed container: NCBI E-utilities answers in 0.09s and gnomAD moves 928 KB
  in 0.14s, while rest.ensembl.org takes 12.8s for a 2 KB variation record and 18.9s for a
  426-byte gene lookup. Its own `/info/ping` answers in 0.30s from that same container, so the
  route is fine and the payloads are tiny: this is per-IP throttling, which charges for round
  trips rather than bytes. Those Ensembl calls depend only on the record just resolved and not on
  each other, so they were costing the sum of their latencies for no reason.

  `prefetch_for` now issues them together as soon as the record exists, so the sequential code
  below finds the cache warm and pays the slowest instead of the sum.

  **Nothing about any result changes.** The prefetch computes nothing, decides nothing and returns
  nothing. It issues the same GETs the existing call sites are about to issue, and every one of
  those keeps its own retry count, its own error handling and its own wording, including the
  distinction between "Ensembl says no such variant" and "Ensembl did not answer". A prefetch
  failure is discarded and the real call then behaves exactly as it did before, same outcome and
  same error text. The only observable difference is latency.

  Not the diagnosis that was tried first. An NCBI API key was added on the theory that the 3
  requests per second cap was the constraint; NCBI was never the bottleneck and the key changes
  nothing here, though it is harmless and remains set.

---

## 4.10.1 "Diplotene"

### Added

- **The dosage channel is wired into the app, not only the command line.** 4.10.0 shipped the
  module and exposed it through `om origin --channel`, which left the browser tool unable to answer
  the events the channel exists for. Syngamy now retains allele dosage for every marker rather than
  every called marker, since a no-call still has an intensity reading and on a collapsed chromosome
  those are the only readings left, and calls whole-chromosome origin from it against a background
  taken from the rest of the genome.

- **The defect callout gains `channel` and `excluded dosage` chips.** The two channels answer the
  same question from different measurements and are not interchangeable, so a reader deciding how
  much to trust a call needs to know which one produced it.

- **Dosage fills what genotypes cannot reach and never overrides them.** Where the genotype channel
  answered, its answer stands; dosage only speaks where a whole chromosome left it with no
  evidence. `defects.check.ts` asserts both directions, and that a refused dosage call names nobody.

---

## 4.10.0 "Diplotene"

Parental origin from allele dosage, for the events genotypes structurally cannot answer.

### Added

- **`dosageOrigin.ts` calls which parent's copy is missing from the B-allele frequency** rather
  than from genotype calls. 4.8.5 recorded why this is needed: a whole-chromosome loss is DETECTED
  by the collapse of its genotype call rate and ASSIGNED from genotypes, so the signal that finds
  the event destroys the evidence that would name its parent. All four segmental losses in
  GSE148488 scored and all three whole-chromosome losses refused, which is not a coincidence of
  three. Dosage is read whether or not a genotype is emitted, so it survives the collapse.

  The Mendelian fact is the same one the genotype channel rests on. At a marker where the loaded
  parent is homozygous, oriented so its own allele is low: a HIGH dosage requires that parent's
  copy to be absent, since a present copy would contribute its allele and hold the dosage at or
  below the middle. A MIDDLE dosage requires both copies, since one copy cannot be heterozygous.
  Each is impossible under the alternatives, which is where the power is.

  **It is not a share and it is not centred.** Two earlier attempts formed a paternal allele share
  and centred it on the sample's own median, and for a one-parent informative set the median IS the
  ceiling, so upward headroom was zero by construction and six one-directional results followed.
  What is counted here is the rate of an event impossible under the alternative, in each direction
  separately, by the same code with the orientation flipped. The check asserts the two loss
  directions are equally reachable from the same weight of evidence, which is the property those
  six results violated.

- **`om origin --channel auto|genotype|dosage|both`**, defaulting to dosage for whole chromosomes
  and genotypes elsewhere, and naming which channel produced each answer.

### Fixed

- **The dosage channel returned both-copies-present at posterior 1.0000 from unusable intensity**,
  which is the same failure as 4.8.5 in the other channel and was caught before shipping only by
  comparing a chromosome against the rest of its own genome. A middle-band reading is impossible
  with one copy, so it is enormously informative for two copies being present, and a region whose
  intensity is noise scatters readings into that band. On a real blastomere:

      chr1              call 30.7%   own  7.7%   middle 49.7%   excluded 5.4%   between 37.2%
      its other chroms  call 83.7%   own 88.1%   middle  4.0%   excluded 0.9%   between  7.1%

  The tell is the BETWEEN band, which no hypothesis predicts: a genome resolves its alleles into
  clusters and a region that does not is not being measured. The region is now compared against the
  sample's own genome, because amplification sets that baseline per array.

  **The guard cannot separate unmeasurable from mosaic.** In a single cell an unresolved dosage is
  noise, since one genome cannot be partly anything. In a multi-cell biopsy a mosaic loss genuinely
  puts the average between the bands. Both are refused, which is right for a blastomere and
  conservative for a biopsy. Two trophectoderm biopsies of one embryo showed 29.9% and 23.7%
  unresolved over a chr16 loss and were refused here while the genotype channel called them.

### Not yet demonstrated

The channel is validated on synthetic regions and guarded against the failure that reached
posterior 1.000, but every real region tested so far has been refused by the unresolved-dosage
guard. It has not yet produced a positive call on laboratory material, and should not be quoted as
though it has.

---

## 4.9.0 "Bivalent"

Everything the browser tool does, available on the command line, with the thresholds exposed.

### Added

- **`cli/om.ts`.** The web tool is a mindless drag and drop by design: it infers what it can,
  refuses what it cannot, and offers no knob whose correct setting the user would have to know.
  This is the opposite end. Eight commands covering stage inference, linkage, one-parent origin,
  whole-directory cohort runs, the haploid census, parental reconstruction, positional enrichment,
  and a listing of every tunable with its provenance. `--json` on any of them.

  It imports the modules the app runs, so it cannot drift from the app or skip a guard it applies.

- **The thresholds are now parameters rather than constants read from module scope.** `inferStage`
  takes an optional boundary set, `callOneParentOrigin` takes an optional threshold set, and both
  default to the measured values, so the web tool passing nothing is exactly the shipped
  configuration. `cli/om.check.ts` asserts that equivalence on every branch of both functions,
  which is what stops the two front ends from quietly disagreeing.

  It also asserts that each dial actually moves the answer. The first version of the CLI
  advertised `--max-region-het` and silently ignored it, because that threshold lived inside the
  module and was not a parameter: the flag parsed, the run completed, and the number came out
  unchanged. A dial that does nothing is worse than no dial.

  Loosening a threshold can admit a region the defaults refuse. It cannot manufacture a call from
  nothing, and that is asserted too: with no informative markers the refusal survives every dial
  being opened at once.

- **Any command run off its defaults says so**, in the text output and as a `tuning` key in the
  JSON, naming each constant and both values. A number produced under a changed constant is not
  comparable with one produced under the defaults, and the validation figures do not apply to it.

---

## 4.8.5 "Holliday"

### Fixed

- **The one-parent caller issued confident verdicts on genotypes that were not measuring the
  region.** Found on a real array rather than by inspection: a blastomere with a call-rate collapse
  on chromosome 1, 69% no-call, read 59.7% heterozygous across the markers where the father is
  homozygous. Where the loaded parent is homozygous a biparental sample can only be heterozygous
  when the OTHER parent transmitted the allele this one lacks, which is the panel's allele
  frequency, so 59.7% is not a genome. The likelihood took the heterozygote count at face value,
  because a heterozygote is near-impossible under either deletion hypothesis, and returned
  both-copies-present at **posterior 1.000** from an input carrying no information.

  `MAX_REGION_HET = 0.40` now refuses the region instead. The ceiling clears `q` plus drop-in at
  the top of the measured range, so a real region is never refused, and the check asserts that
  directly. This is the region-level form of the array-level ceiling added in 4.8.4, and it exists
  for the same reason: an impossible rate is evidence about the reaction, not about the genome.
  A confident verdict from meaningless input is worse than a refusal, because only the refusal is
  visible to the reader.

---

## 4.8.4 "Holliday"

### Fixed

- **An array reading 52% heterozygous was classified as bulk genomic DNA.** The stage ladder was
  closed at the bottom, where a failed amplification drives heterozygosity toward zero, and open at
  the top, where `BOUNDS.find` matched bulk for any value at or above 0.158. So a mixture of two
  individuals, or a contaminated reaction, was called bulk DNA and handed a dropout of 0.008, the
  most confident parameter set in the module, and every downstream likelihood then treated it as
  pristine material. This is the same failure the review found at the haploid end, at the other end
  and with worse consequences.

  Found on real arrays rather than by inspection: four in one experiment read 0.53-0.56 heterozygous
  at 0.45-0.59 call rate, which is over twice what any single genome can reach.

  The ceiling is `MAX_DIPLOID_HET = 0.25`. A diploid on this panel reads 0.168, the European anchor
  is already the highest of the ancestries measured against it, and drop-in at the top of the range
  measured here adds (1 - 0.168) x 0.0525, giving 0.212 as the most a real diploid can show. Above
  the ceiling the array is reported as failed, and the caveat says what it cannot distinguish:
  mixture, contamination and outright failure look alike there, and only differ from a genome.

---

## 4.8.3 "Holliday"

Everything the detail box could say, and a run that starts from either parent.

### Fixed

- **A run with only an oocyte donor did nothing at all.** The sample loop was gated on a sperm
  donor being present, so an oocyte-only run left the Run button disabled behind a notice saying
  one file must be labelled sperm. Nothing below that gate was paternal except the label it was
  given: the tally, the segments and the Mendelian exclusion all ask whether the LOADED parent's
  copy is present, and which parent that is only decides what the answer is called. Either parent
  alone now runs.

- **A single-parent verdict was read as paternal whichever parent was loaded.** `defectsFrom` has
  always taken the loaded parent as an argument and has always used it correctly; the caller passed
  the literal `paternal`, because the result did not carry its own role and there was nothing
  truthful to pass. On an oocyte-only run that would have printed PATERNAL over a maternal loss,
  which is the one failure this display's own documentation calls the most damaging thing it can
  do. `ParentageResult` now carries `role` and every label in the result view reads it: the
  aneuploidy callout, the segment section heading and its explanation, and the kind label that
  previously read "paternal alleles absent" as a fixed string.

- **The exclusive-marker count was computed and discarded.** It is the one number on a
  single-parent run a reader can check without trusting the model: a parent who is AA has no B to
  give, and dropout removes alleles without inventing one, so markers carrying an allele the loaded
  parent lacks are Mendelian exclusion rather than a statistic. It now has a chip. Measured
  5,130-5,172 when the loaded parent's copy was removed on a real trio and exactly 0 when the other
  parent's was.

- **The `false-het` chip could never render.** `phi` was declared on the defect and never populated
  by anything, so the chip was unreachable. Removed rather than left as a field that looks
  available.

### Added

- **Material and dropout are chips on the defect box**, so the stage the run inferred travels with
  the finding rather than living only in the log and the report. A failed array contributes no
  dropout chip rather than one reading NaN, which a reader would take for a measurement that came
  out strange.

- **`defects.check.ts`**, which the module's own header has promised since it was split out of the
  component for exactly this reason. It pins the direction of a single-parent verdict in both
  roles, that two-parent dosage is never overwritten by a single-parent call, that a run with no
  parent still reports its coordinates, and that a failed stage arrives as absent rather than NaN.

---

## 4.8.2 "Holliday"

### Fixed

- **A heavily dropped-out diploid can no longer be called haploid.** The call-rate gate added in
  4.8.1 catches an array that failed outright, but not a blastomere that amplified acceptably and
  simply lost most of its heterozygotes: at 0.40 dropout it sits at 0.101 heterozygous, below the
  0.105 boundary, and was called one genome. The BAF band now vetoes that. Intensity sees a
  heterozygous locus whether or not the genotype caller kept it, and intermediate signal at a large
  fraction of markers cannot come from a single template, so a band at the diploid line decides
  against haploid however few heterozygous calls survived.

  **The veto is one-directional, deliberately.** The review asked for band position as a required
  second signal in both directions; this project has the measurement that it does not work that
  way here. Across 120 non-haploid arrays spanning blastomeres, trophectoderm biopsies and ESC
  lines, 91 fall inside the haploid band range and 22 blastomeres sit below the diploid-exclusion
  floor, because amplification widens the heterozygote band and fills the homozygote band until the
  two are one distribution. A low band is therefore treated as no evidence of one genome, and the
  recommendation was adopted only in the direction it survives contact with this material.

---

## 4.8.1 "Holliday"

The stage mechanism asserted in 4.8.0 was put to an external review. Three of its six claims did not
survive, and one of them was a failure mode rather than a wording problem: an array whose
amplification failed outright was being classified as haploid and handed a confident parameter set.
This release retracts what was wrong, fixes what was broken, and states the remaining uncertainty in
the output rather than in a footnote.

### Fixed

- **A failed amplification can no longer be classified as haploid.** Near-total dropout drives
  heterozygosity toward zero, which is exactly where a polar body sits, so on heterozygosity alone
  the two are indistinguishable. 4.8.0 read one as the other and attached a confident dropout of
  0.02 to what was noise. Call rate is now gated first, at `QC_CALL_FLOOR = 0.40`, and an array
  below it is reported as `failed` with no dropout figure at all.

- **A `failed` array no longer voids the one-parent caller silently.** Its dropout is not a number,
  and passing that into the likelihood would have produced `NaN` posteriors that compare false
  against every threshold, so a failed array would have refused every call for an invisible reason.
  It now takes the most conservative dropout measured on any stage.

### Changed

- **The ladder is documented as calibration constants, not as a copy-number model.** If each
  template failed independently with probability f, calibrating f on the single-cell rung predicts
  0.0000055 dropout for a 15-template biopsy against a measured 0.050, four orders of magnitude out,
  and exactly 0 for bulk against a measured 0.013. The bulk and biopsy rungs are therefore not
  template loss: 0.013 sits inside this platform's own replicate error, measured at 3.31% marker
  disagreement between technical replicates of one bulk sample, 98.4% of it heterozygote to
  homozygote. The numbers are unchanged and still measured; the mechanism claimed for them is
  withdrawn.

- **The chromatin explanation for blastomere against single ES cell is withdrawn.** A published
  experiment varying reaction conditions across more than 3,000 single-cell amplifications found
  amplicon size, DNA degradation, freeze-thaw and cell number all affected dropout while cell type
  had little or no effect (Piyamongkol 2003), which is the mechanism 4.8.0 asserted and the one that
  study looked for and did not find. A same-laboratory comparison also reports first polar bodies,
  carrying one genome, with the lowest dropout of three cell types (Rechitsky 1998), so template
  count does not order these data either. The difference is unresolved and is now stated as such.

- **First polar bodies are no longer treated as homozygous.** A PB1 carries a dyad, and distal to
  each crossover its two sister chromatids carry different haplotypes: roughly 44% of a PB1 genome
  is genuinely heterozygous, expected heterozygosity about 0.074 with no dropout whatsoever. 4.8.0
  called every heterozygous site in a haploid sample an error, which mis-parameterises exactly this
  material. A sample in that band is now labelled `1 homologue, 2 chromatids` and says so.

- **Every heterozygosity-shortfall estimate now carries its confounds in its own output.**
  Consanguinity, copy-neutral LOH, uniparental disomy and ancestry differing from the anchor all
  depress heterozygosity and are absorbed into the figure: first-cousin parents bias it +0.050, 20%
  of the genome in LOH +0.160, and an East Asian sample against this European-derived anchor +0.155,
  which is enough to classify bulk DNA as a single cell with nothing in the output indicating a
  problem. `StageCall` gains `basis` and `caveat`, both printed in the report.

### Added

- **`dropoutFromReplicates` estimates dropout with no population anchor.** Among markers called
  heterozygous in at least one of two amplifications of one genome, the discordant fraction is
  2d/(1+d), so d = phi/(2-phi). It is immune to consanguinity, LOH, UPD and ancestry, because those
  change which markers are heterozygous and not the chance a heterozygous one survives twice. Two
  limits are documented with it: correlated failure biases it low in proportion, to 0.90x at 10%
  shared failures and 0.50x at 50%, so it is a lower bound; and it has a floor set by the platform's
  own genotyping error, returning about 0.10 on bulk replicates where true dropout is near zero.

- The review and the model behind it are committed at `audit/STAGE-AUDIT.txt` and
  `audit/stage_audit_core.py`, so the arithmetic above can be re-run rather than taken on trust.

---

## 4.8.0 "Holliday"

Stage inferred from physics rather than fitted, carried in every output, and regions written the
way a genome browser writes them.

### Added

- **`stage.ts` infers the developmental stage of each array, grounded in template copy number.**
  Allele dropout is a sampling failure during amplification and its rate is set by how many
  template molecules the reaction started from. A locus in bulk DNA is present in millions of
  copies, so losing every copy of one allele is impossible; the same locus in a single cell is
  present in exactly two, and a heterozygote survives only if both amplify. Nothing about the
  genome changed, the reaction lost it.

      bulk genomic DNA      >10^6 cells    ~2x10^6 templates/locus    dropout 0.013   floor 100
      trophectoderm         5-10 cells     10-20 templates            0.050           floor 100
      single ES cell, WGA   1 cell         2 templates                0.199           floor 200
      cleavage blastomere   1 cell         2 templates                0.308           floor 200

  The last two both start from two molecules yet differ nearly two-fold, which is chromatin rather
  than copy number: a blastomere is in a rapid cell cycle with a decondensed, replication-active
  genome that primes less reliably.

  **RETRACTED in 4.8.1.** The dropout figures are measured and stand; the copy-number mechanism and
  the chromatin explanation do not. See 4.8.1.

- **Haploid material is separated before any diploid stage.** A polar body, pronucleus or sperm
  carries one genome and is homozygous by construction, so on heterozygosity alone it resembles a
  catastrophically dropped-out diploid; reading it as one would attach a nonsensical dropout to it.
  The boundary sits in the empty gap between measured populations, 0.002-0.10 for haploid products
  against 0.116 for the lowest diploid.

  **PARTLY RETRACTED in 4.8.1.** A FIRST polar body is not homozygous, and a failed amplification
  reached this branch and was called haploid. Both corrected in 4.8.1.

- **Stage is bundled into the result** and printed in the report, with its template count, the
  dropout it implies and the marker floor it sets. A failed array is called unknown and given the
  most conservative dropout rather than the most flattering.

- **The marker floor now varies by stage**, which the previous release recorded as outstanding:
  `MIN_INFORMATIVE_TROPHECTODERM` and `MIN_INFORMATIVE_BULK` existed and were never used.

### Changed

- **Regions are written `chr6:39,302-294,904`**, the conventional genome-browser form, in the
  callout chips and in the report's segment table. Thousands separators included because these are
  read by people, and an unseparated nine-digit coordinate is where a reader loses an order of
  magnitude.

- Documentation gains two sections, on parental origin from one parent and on material,
  amplification and stage, both stating the mechanism rather than the setting.

---

## 4.7.1 "Pachytene"

Stage handled without asking, and breakpoint intervals readable in the unit they live in.

### Fixed

- **Refined intervals print in kilobases below a megabase.** A refined edge is a median 151
  markers, which is tens of kilobases, and rendering that as `+/-0.06 Mb` threw away the precision
  the refinement bought. Now `+/-60 kb`, and where the two edges agree it prints one figure rather
  than the same number twice separated by a slash, which read as more precision than was claimed.

- **Allele dropout is inferred from the sample instead of proxied by its no-call rate.** Those are
  different quantities: a no-call is a marker with no genotype, dropout is a heterozygote read as a
  homozygote. Heterozygosity is the correct readout, since dropout removes one allele of a
  heterozygote and depresses the observed rate below the bulk figure for the platform.

  This is what makes stage handling automatic. A trophectoderm biopsy and a blastomere differ
  six-fold in dropout, 0.050 against 0.308, and the difference is visible in the arrays, so the
  user is never asked which they dropped. The check pins the inference across four stages, that it
  is monotone, that degenerate input falls back to the worst stage rather than the most optimistic,
  and that it stays bounded.

### Known

`MIN_INFORMATIVE_TROPHECTODERM` and `MIN_INFORMATIVE_BULK` are exported and unused; the marker
floor is still the strictest value at every stage. Dropout now adapts, the floor does not.

---

## 4.7.0 "Pachytene"

**Parental origin from one parent.** A run with only the sperm donor now names which parent's copy
is missing, per region.

### The evidence

Validated on a real HapMap CEPH trio, chr21, NA12891 x NA12892 -> NA12878, with the trio confirmed
from the genotypes rather than a pedigree file. The child is euploid, so each loss is constructed
from the family's own alleles, which is what makes the truth exact: both parents are genotyped, so
the surviving allele under each loss is known rather than assumed. **The mother is then hidden and
only the father is given to the caller.**

    scenario                  verdict              posterior   exclusive markers
    ADO 0.050  keep mother    known-parent-lost        1.000              5172
    ADO 0.050  keep father    other-parent-lost        1.000                 0
    ADO 0.050  keep both      both-present             1.000               147
    ADO 0.450  keep mother    known-parent-lost        1.000              5160
    ADO 0.450  keep father    other-parent-lost        1.000                 0
    ADO 0.450  keep both      both-present             1.000              1163

    12 of 12 correct, across dropout from 0.050 to 0.450, with only the father loaded.

The `exclusive` column is the mechanism. It counts markers where the loaded parent is homozygous
and the sample carries the allele that parent does not have. When his copy is gone the count is
5,130 to 5,172; when the OTHER parent's copy is gone it is exactly 0, at every dropout rate.

### Why it works where two attempts failed

**A parent who is AA has no B to give.** So a child reading BB at that marker cannot be carrying
his copy, and dropout cannot manufacture the observation, because dropout removes an allele and
never invents one. The estimator is that fact counted properly, with the two ways it can be faked
priced in.

There is no allele share and no centre, which is what killed the earlier attempts: a share centred
on its own median could only move one way, because for every q below 0.5 the median IS the ceiling.
Each marker here contributes a likelihood and the region evidence is their product, so neither
direction is privileged. The check pins symmetry, that the caller is not a constant function, and
that raising dropout to 0.6 cannot turn an intact region into a loss.

### Added

- `oneParentOrigin.ts`, and its verdict feeds the chromosomal-change callout, so a sperm-only run
  shows a named parent with `basis: one parent`, the informative marker count and the posterior.
- The display mapping is pinned in both parent roles: with the sperm donor loaded
  `known-parent-lost` reads paternal, with a maternal reference it reads maternal, and two-parent
  dosage still outranks the single-parent call where both exist.

### Still true

The sibling-referenced caller from 4.6.0 remains inert and unused. This release does not repair it;
it makes it unnecessary for the single-parent case.

---

## 4.6.1 "Synapsis"

A red callout that leads with WHOSE copy, and an honest report that 4.6.0's sibling caller does not
work.

### Added

- **Chromosomal change now has its own callout, and origin is the headline.** A reader wants whose
  copy first and the coordinates second, so the parent is the large text and the evidence sits
  beneath it as chips: interval, span, refined edge, event type, informative markers, posterior,
  false-heterozygous fraction, and which channel the call rests on. Where origin cannot be
  determined the headline says so in the same place and the same size, because a defect with no
  origin is a result rather than a missing field.

- **`defects.ts` carries the mapping, separately from the markup.** Which origin is shown, and what
  is said when there is none, is the layer where a mistake does real damage, so it is testable on
  its own. The check pins the case that matters: a region with no annotation must not borrow a
  neighbour's origin, must not claim a basis, and must keep its coordinates, since position needs
  no parental genotype.

### Fixed

- **A homologue call is no longer displayed as a named parent.** The uniparental path writes
  "this parent, other homologue (meiotic)", which names no parent; a prefix match would have shown
  it as one.

### Does not work

- **The sibling-referenced caller shipped in 4.6.0 is inert.** Measured against the intensity
  channel on real arrays, 8 embryos with 3 or more arrayed cells: of 74 regions the intensity
  channel called a copy-loss, the sibling caller reported no deletion for all 74, and reported no
  deletion for all 74 matched negatives as well. Sensitivity 0.000, specificity 1.000. It is a
  constant function and carries no information. Two candidate causes are open, an allele-dropout
  parameter fed the array's no-call rate instead, and sibling-established heterozygous markers that
  are not reliably heterozygous, and they have not been distinguished. Stated here rather than
  quietly patched.

---

## 4.6.0 "Synapsis"

Parental origin without a parental array. The blocker was never the method.

### Added

- **`siblingOrigin.ts` calls which parental copy is missing using the embryo's OWN event-free
  cells as the reference.** Multiple blastomeres of one embryo share both parents exactly, so where
  an event is present in some cells and absent in others, the unaffected siblings establish that
  embryo's heterozygous sites and the affected cell is read against them. No parental array is
  involved at any point.

  Three hypotheses per region: the reference-side copy lost, the other copy lost, and no deletion.
  Posterior over the three, called only above 0.95, refused otherwise.

- **There is no centre in it, deliberately.** Each marker contributes a likelihood and the region's
  evidence is their product. The quantity that was previously mis-centred does not exist here.

- **Drop-in measured on this platform**, on 113 same-genome array pairs across four experiments:
  medians 0.0390 to 0.0525. False heterozygosity is the only one-directional term in this
  construction, because a falsely heterozygous marker always retains the reference allele, so it is
  reported with every call and bounds it. Above 0.15 the call is refused rather than downgraded.

- **The sibling agreement rule scales with the panel**, `>=ceil(k/2)` with a floor of 2. Under a
  fixed rule of two the false-het fraction RISES with panel size, 0.0019 at two siblings to 0.0675
  at ten, because more cells give a spurious call more chances to appear. Adding arrays would have
  made the bias worse while appearing to make the call more reliable. Under the majority rule it
  falls to 0.0000 at ten.

### Fixed

- **`recentre` is documented as unusable for a one-parent marker set, and why.** The one-parent
  asymmetry recorded in earlier audits was not a geometric limit. The two loss hypotheses are
  symmetric about the disomic expectation; the asymmetry came from centring on a median that IS the
  boundary of that distribution's support, since for every q below 0.5 the majority of markers sit
  exactly at 1.0. A statistic whose centre is a boundary point can only move one way, which is what
  produced this project's one-directional results. Dropout was never the cause: expected share is
  invariant in it, 0.8754 to 0.8748 across ADO 0.000 to 0.600.

- **`paternalShareOneParent` is marked do-not-use.** It selects on the scored cell's own
  heterozygosity, which selects the markers where both alleles survived and forces the share to 0.5
  at every one of them. No information survives the conditioning. Retained rather than deleted so
  that callers fail loudly.

### Not done

The module is not wired into Syngamy, which streams one sample at a time and would need a two-pass
restructure to hold a sibling panel. The audit harness is the route that reads many arrays at once.

---

## 4.5.0 "Chiasma"

4.0 said where a chromosomal change is and which parent an extra copy came from. This release
answers the question actually asked of the data: when a piece of a genome is MISSING, whose was it,
and where does it sit.

### Added

- **Losses now name which parent's copy is missing.** Only gains carried a parental annotation
  before, and in this material a loss is the more common event. The direction INVERTS between the
  two: an extra paternal copy raises the paternal allele share and a missing one removes it, so the
  same deviation names opposite parents depending on the event. Passing a loss through the gain
  call named the wrong parent every time. `callLossOrigin` writes that down once, and a test now
  fails if the two calls ever agree.

- **Each chromosome reports one parental contribution or two**, from heterozygosity at markers
  where a parent is homozygous. Reported, never used as a gate: the boundaries hold for a bulk
  reference parent, and against a single-cell reference they do not separate at all.

- **Called regions are scored for WHERE they sit**, against common fragile sites, genes over
  500 kb, centromeres and telomeres, and ENCODE Repli-seq late-replication valleys. Needs only
  breakpoint position and no parental genotype, so it runs on every sample.

  The null is the substance of it. A region can only be called where the array carries markers and
  where amplification produced calls, and marker density tracks gene density, so intervals drawn
  uniformly along the genome report an enrichment for almost any feature. Each null interval is
  drawn on the same chromosome carrying the same number of informative markers as the observed
  region. The self-check constructs a genome where marker density and feature position are
  deliberately confounded and requires no enrichment to be reported, because that failure is
  invisible in the output: it produces a confident p from a biased comparison.

- **The report plots the null**, not just a p value. Observed against the middle 95% of the null
  per feature, and for anything clearing 0.05 the null distribution itself with the observation
  marked. On this material a ratio of 0.97 reached p 0.002 because the null was narrow, and a
  reader shown only the p would take that for a finding. A methods section is included that can be
  pasted rather than paraphrased.

### Fixed

- **The one-parent ploidy boundaries were wrong, and quietly so.** They were 0.12 and 0.30, scaled
  from the two-parent figures and marked provisional in the source rather than measured. Against a
  bulk parent across nine of his children, his one-genome products read 0.0428 to 0.0587 and his
  biparental children 0.0894 upward. BOTH CLASSES SAT UNDER THE OLD 0.12 BOUND, so every biparental
  child of a single genotyped parent was called uniparental. Now 0.065 and 0.085.

  Anyone who ran a single-parent reference on a 4.0.x build should re-run: the affected calls read
  "one parent's genome and nothing else" for cells that had two.

### Changed

- **The informative-marker floor halves, 400 to 200**, which halves the smallest region that can
  carry a parental label from a median 47.6 Mb to 23.8 Mb. Re-measured on the material it governs
  by the criterion it was originally set by, and both halves were required, since specificity alone
  cannot justify a floor: a caller that never calls has no error.

      specificity   0.0030 two-way error at 200 markers, against a 1% bar, on five biparental
                    real WGA arrays scored against a bulk-genotyped father, where every window is
                    euploid so any directional call is an error
      sensitivity   1.00 at 200 markers with half the alleles dropping, 0.87 at 50, on a real CEPH
                    trio with a trisomy built from the parents' own alleles and dropout drawn from
                    a Markov model fitted to real arrays (a marker beside a dropped one is 2.18x
                    more likely to drop)

### Validation

- **Gain detection on 330 karyotype-confirmed trisomy 21 cells**, 100 re-karyotyped blind by an
  independent laboratory. AUC 0.9779 against 114 confirmed euploid on one platform, 0.9991 against
  27 on the other. Inside the trisomy cells the affected chromosome ranks first of 22 autosomes on
  both, which is what shows the statistic reads dosage and not amplification.
- **Parental origin on a real CEPH trio**, its structure established from the genotypes rather than
  from a pedigree file: 0.0002 opposite homozygotes for parent-child against 0.0677 for the couple.
  Nine of nine calls correct, including refusing the euploid child.
- **1,189 copy-number regions across four experiments**, 318 gains and 871 losses, each scored
  against every feature set.
- **Per-allele calling bias measured against meiosis**, where segregation fixes the true ratio at
  exactly one half: 0.4934 over 127,826 markers, a bias of -0.0066.

### Not claimed

No parental split is admissible from this material. Six one-directional results were produced while
building this release and every one was an artefact; each is recorded in the audit with the
measurement that exposed it, including that a self-derived null turns platform failure into a
parental result, that a single-parent reference cannot see a paternal loss at all, and that
reconstructing a father from the cells being scored is circular.

The parental origin of a biologically real trisomy remains unvalidated: no public series carries
one with both parents genotyped. Detection is validated on 330 real cases; naming the parent of one
is not.

---

## 4.0.1

A positive control for the parental direction of a gain. 4.0.0 shipped that annotation shown only
to refuse correctly and to be orientation-safe, never to fire correctly, because no confirmed
trisomy with a known parent exists in either body of data. That gap is now partly closed.

### Added

- **The direction is recovered on a real array, both ways.** Constructed by the same method an
  external review used and labelled the same way: re-weighting real per-marker allele intensities
  rather than simulating genotypes. The array is the sperm donor's own zygote, 12,185 informative
  markers, one parent genotyped and the mother absent, which is the one-parent path the tool marks
  provisional.

      euploid, untouched    deviation +0.0000  ->  unclear     correct
      paternal gain 2:1     deviation +0.1502  ->  paternal    correct
      maternal gain 1:2     deviation -0.1714  ->  maternal    correct

  Runs as `node --experimental-strip-types audit/gain-positive-control.ts`.

- **And it proves the recentring on real data rather than by argument.** That array's own centre
  is 0.5993, not the theoretical 0.5000. Judged against the theoretical centre its UNTOUCHED
  euploid genome sits +0.0993 away, over the margin, and would be reported as a paternal gain that
  is not there. Recentring on the sample's own median puts it at exactly +0.0000. Both numbers are
  now pinned in the module's check, so the one design decision that would invert calls cannot be
  undone silently.

Still not checked against a real trisomy, and the tool still says so everywhere it makes the call.

## 4.0.0 "Crossover"

Chromosomal change is specific now: every breakpoint is measured rather than read off a scanning
window, and every extra copy is asked where it came from.

Breakpoints are measured, not read off a scanning window. This is the precondition for
everything the lab wants to do next with them.

### Added

- **Marker-resolution breakpoint refinement.** The scan slides windows of 2,400 markers and up,
  stepping a quarter of a window, and used to report the winning window's EDGES as the event's
  coordinates. Those edges are an artefact of the scan: the step alone quantises them to a median
  1.96 Mb. Measured against 848 events spliced from real arrays at known marker positions, the
  window edge lands a median 373.5 markers from the truth, 2.51 Mb, with a p95 of 15.46 Mb.

  Once the window has found roughly where the event is, coordinate ascent on the two edges at
  marker resolution finds where it actually starts and stops, evaluating the same
  segment-versus-background likelihood ratio the scan already uses. Off a cumulative sum each
  candidate is O(1). Median error 9 markers, 0.063 Mb: **40x better**, and it localises more
  events than the window edge did, 629 of 848 against 412. Circular binary segmentation and binary
  segmentation were measured on the same constructs; both beat the window edge, both lost to this,
  and both cost more.

- **A confidence interval on every breakpoint, and no bare coordinates.** A point estimate would
  claim 151x more precision than the calibration supports. The interval is a profile
  likelihood-ratio drop, and the drop is 12 rather than the nominal chi-squared 1.92: the nominal
  value gives 75.5% coverage of a nominal 95%, and deflating by the measured variance-inflation
  factor only reaches 92.0%. Twelve was calibrated empirically to 96.9% on 470 edges. Every
  bootstrap fails outright, 64.9% to 66.7%, and widening the block length does not rescue them,
  because the failure is model misspecification rather than the resampling scheme.

  On the lab's own chr4 event the intervals come out at 0.23 Mb and 0.40 Mb.

### Fixed

- **One event was being reported as two.** Peak-picking ran on window coordinates, so an event
  straddling a window boundary survived as two adjacent non-overlapping hits. On a real array a
  chr4 loss was reported as 0.06-5.84 Mb plus 5.85-38.29 Mb; refinement resolves both to one
  region running to 42 Mb, which is also what the laboratory record says, singular. The pick is
  now re-run on the sharpened coordinates, so an event that straddles a boundary is counted once.
  This would have double-counted events in exactly the enrichment analysis the precision was built
  for.

### Added: where an extra copy came from

- **Every gain is annotated with its origin, or with the reason there is none.** A gain is two
  different questions and the tool answers whichever one the material supports.

  In a cell carrying ONE parent's genome, which is what a pronucleus is, the parent is not in
  question. What is asked instead is whether the extra copy is that parent's OTHER homologue,
  which is meiotic, or a duplicate of the same one, which is mitotic. A haploid genome cannot be
  heterozygous, so the other homologue shows as heterozygosity far above the array's error rate:
  AUC 1.000 from 50 markers, holding even on degraded arrays at 24-45% spurious heterozygosity. A
  duplicate of the SAME homologue is bit-identical to a single copy: AUC 0.037 to 0.119, below
  chance, and intensity does not rescue it. So the meiotic case is reported and the identical case
  is reported as indistinguishable from a normal single copy, which is NOT the same as reporting
  no gain, and the wording says so.

  In a cell carrying both parents, allele dosage names the parent, at 400 informative markers by
  default. Two details are load-bearing and both are checked. Each marker is converted to a
  paternal allele share before anything is averaged, because in raw B-allele frequency an extra
  paternal copy pushes the value down at father-AA markers and up at father-BB markers, so a
  statistic that mixes them cancels the signal to exactly nothing. And the centre is the sample's
  own median, never the theoretical 0.5, which against a reconstructed parent is biased toward
  maternal by up to 0.077, or 46-72% of the whole band separation, and inverts calls.

  Medians, never means. On a single amplified cell the mean band separation compresses 36% to
  0.106, which would put the bands inside the decision margin and refuse every single-cell gain;
  the medians do not compress. That is asserted as a test rather than left as a comment.

### Fixed while building it

- **The gain background was self-referential.** The first implementation judged a chromosome's
  heterozygosity against the genome-wide rate, so where several chromosomes carry an event the bar
  is lifted by the very events under test and each one reads as ordinary. This is the same failure
  the segment scan already solves with an external per-chromosome null, made again. The background
  is now the median of the OTHER chromosomes, floored, with thin chromosomes excluded.

### Refused, and stated in the code

- **Intensity plays no part.** log2R localises 6% of these events against 74% for the absence
  channel, because half of what this tool looks for is an origin switch, a haplotype substitution
  with no dosage step to find at all. Combining the two is worse than absence alone, 53% against
  74%. The same conclusion the copy-number scan reached independently.
- **Refinement below a 0.70 call rate is not reported.** Positional error rises from 6-9 markers
  to 160-222 and coverage falls to 0.81.
- **An event that does not localise says so** rather than being given a wide interval.
  Unconditional coverage never exceeded 0.743 for any method measured; the shortfall is a
  localisation failure and no interval width fixes it.
- **Naming a parent for a gain needs a biparental cell and both parents loaded.** On a
  uniparental product the question does not arise and the tool says so rather than reporting a
  parent it inferred from nothing.
- **Focal gains cannot be annotated on a single amplified cell.** 400 informative markers span a
  median 47.6 Mb; a 5 Mb region carries a median 51. Whole chromosomes and large arms can be
  annotated, focal events cannot, and the refusal names the marker count.
- **NOT VALIDATED ON A TRUE POSITIVE.** The bands and marker requirements are measured, but on
  constructed contrasts: no confirmed gain with an independently known parent of origin exists in
  the material behind them, where every dosage event is a loss. This has been shown to refuse
  correctly and has never been shown to fire correctly. The one array in the set carrying
  whole-chromosome gains is a 42% call-rate QC failure and the tool refuses all five of its gains,
  which is the right answer and not a positive control. Stated on the page, in the report and in
  the documentation, not only here.
- **The 2,400-marker floor is unchanged.** An external review measured a full-contrast floor of
  800, which conflicts with this project's standing 2,428-marker figure, and the conflict cannot
  be resolved from the record. Changing it would trade a measured floor for an unreconciled one.

## 3.7.2

Hotfix. An external review of the chromosomal-change work found two things wrong with what this
repo says about itself. Neither changes a call the tool makes today; both would have if the
statements had been trusted one step further.

### Fixed

- **A real event was sitting in the clean-genome calibration set.** `segments.check.ts` described
  the five paternal pronuclei the segment null was calibrated on as "present on every autosome".
  They are not: GSM4774681 (pMII-2) carries a chr1 event, measured at absence 0.190 against 0.0105
  genome-wide with log2R -1.79 and a multiscale LRT of 5,411 against a leave-one-out threshold of
  134. Checked here against the subset this repo ships, scoring that product against a reference
  built from the other four: chr1 is its worst chromosome at 9.78% absence against 1.04%
  genome-wide, 9.4x, which corroborates the direction on 460 informative markers. The same check
  flags pMII-6 chr20 at 12x, so the number of affected arrays is not established either.

  A real event counted as noise makes every false-positive rate derived from that set optimistic
  by an unknown margin. The thresholds are NOT changed here: swapping them without recalibrating
  on a verified-clean set trades a known bias for an unknown one. The claim is corrected, the
  consequence is stated, and the recalibration is an open item.

- **The ploidy gate is documented for what it actually covers.** The BAF-band gate separates a
  haploid meiotic product from a bulk diploid adult, which is the only distinction it was measured
  on, and it does that correctly on all 46 arrays this tool has run. It does not generalise: on 120
  post-zygotic arrays, 91 fall inside the haploid band range and 22 blastomeres sit below the
  diploid-exclusion floor, because whole-genome amplification widens the heterozygote band and
  fills the homozygote band until they are one distribution. It was never wrong here; it would
  have become wrong the moment it was reused as a general ploidy branch.

### Added

- **`obligateHet.ts`**, the statistic that does separate there, against the day the tool handles
  cleavage-stage material. Heterozygous fraction at markers where a parent is homozygous: haploid
  products measure 0.047 to 0.100 and the lowest post-zygotic array 0.4213, a gap four times the
  width of the entire haploid range, where the BAF band has no gap at all. Boundaries at 0.20 and
  0.45 sit inside that gap rather than on either edge, which means the lowest observed diploid is
  refused rather than called, and that is the intended trade.

  It carries its own limits. With one parent instead of two the diploid signal is diluted to the
  markers where the unseen parent differs, so the boundaries narrow, every call is marked
  provisional, and the same fraction can be a call with two parents and a refusal with one. Under
  200 informative markers it refuses outright. Nothing is wired to it yet.

## 3.7.1

Progenitor's tagline read "builds a parent\u2019s SNP array" on the live page, with the escape
printed rather than the apostrophe. A JSX attribute in quotes is raw text and does not process
string escapes, so the six characters went straight to the screen. Found while screenshotting the
page for a presentation, which is the only reason anyone looked at that line closely.

## 3.7.0

The two halves of a run are joined up. Progenitor builds the array; Syngamy is what you point it
at; between them sat a file picker.

### Added

- **Download and open in Syngamy**, under the inferred-array export. Saves the file, opens
  Syngamy in a new tab, and hands the array across already loaded as the donor. The saved copy is
  still written, because a run you cannot reproduce from disk is not a run; the handoff is the
  convenience on top of it.

  The transfer is a `postMessage` between the two tabs rather than storage. `localStorage` caps
  out around 5MB and this file is three times that, `sessionStorage` is per tab and its
  inheritance by an opened tab is not something to rely on, and IndexedDB would work but leaves a
  copy of an identifiable person's reconstructed genotype sitting in the browser after the run,
  which is the one thing this tool has always refused to do. The new tab asks and the opener
  answers, in that order, because the opener cannot know when the receiver's listener is mounted
  and a message sent before then is simply lost.

  The new tab says what it is waiting for while it waits, and says what to do if nothing arrives.

### Fixed

- **A blocked popup no longer destroys the run it came from.** The obvious way to write this is
  `window.open(url, '_blank')`, and it has a bad failure mode that showed up on the first test:
  the target differs from the current page only by its hash, so a browser blocking the popup can
  fall back to navigating THAT tab to it instead. Measured: `window.open` returned null, meaning
  the code believed it had failed, and the current tab navigated to Syngamy anyway, taking the
  finished Progenitor run and the array it was handing over with it.

  The blank tab is now opened first, with no URL at all, and only pointed at Syngamy once it is
  known to exist. An empty target has nothing to fall back to, so a blocked open stays blocked:
  the page stays put, the file is still saved, and the button says so.

## 3.6.1

One button at a time. 3.6.0 put all three steps in the toolbar at once, where two of them sat
disabled until their turn came: three buttons together, two of them dead, is a worse instruction
than one.

Run is the only control in the toolbar now. The build button appears at the foot of the
reconstruction section once there is a group worth building, one per buildable group since with
more than one that is the actual decision, and it names the parent it is about to build. The
call button appears below the reference once there is an array to score against, with a line
saying it re-reads every file and why. Each disappears when its step is done.

## 3.6.0

Progenitor is a SNP array builder that also calls parental origin, rather than the other way
round, and it no longer freezes the tab while it works.

### Fixed

- **The page stopped locking up.** Two passes had no yield in them and nothing to show, so a run
  spent tens of seconds looking hung. Both now report progress and hand the main thread back
  between chunks.

  The arithmetic underneath was also doing several times the work it needed to. Choosing the
  agreement depth called the full build once per candidate depth, and a build materialises a
  600,000-entry map, so picking a threshold cost more than the build it was picking for; there is
  now a path returning the one scalar that choice needs. Contamination was a SECOND full pass
  over every probe, with a map lookup each, to recover a number the first pass already had. And
  every build rebuilt an 825,657-element array of probe pairs to iterate over. Measured on an
  18-array experiment, the blocking arithmetic went from roughly ten seconds to 2.4, and what
  remains is chunked.

  What is NOT optimised away is the re-read: scoring an array needs its B-allele frequencies, and
  the allele codes held in memory carry only genotypes, so every file streams a second time. That
  is most of the wall clock. It now sits behind its own button and reports per file.

### Changed

- **Three buttons instead of one.** Compare the products, build the reference, then call the
  arrays. Each states what it is about to do, and the expensive step is no longer reached by
  surprise: a run that turns out to have three parent groups can stop after the first.

- **Every step logs what it is doing.** Each pair with its rate, shared marker count and verdict;
  each group with its members, its Y-bearing products and whether it clears the floor; each rung
  of the depth ladder with the ascertainment it retains; each array as it is scored, and for
  reference members the depth and marker count of the leave-one-out build behind it.

- **The groups are stated, not only plotted.** Membership led with a concordance matrix, which is
  the evidence and is unreadable past about eight products. A roster above it now names the
  members of each group, which one is the father and on what basis, which group the reference
  came from, and which groups sit under the floor. The report carries the same, with Y-bearing
  counts per group.

- **Framed as what it is.** The page builds a parent's SNP array out of the cells that parent
  produced. Parental origin is what scoring arrays against that array gives you, not the other
  way round.

### Added

- **A methods paragraph written to be pasted into a paper.** Prose rather than documentation:
  what was gated and at what threshold, how products were grouped and why chained links are not
  accepted, how chromosome Y named the parent and when that naming is withheld, how the depth was
  chosen, what contamination means, and how a call is read. Bracketed where the text depends on
  the samples rather than on the software.

- **The Egli Lab and Columbia University Irving Medical Center are named** in the README and at
  the foot of every documentation page. The Columbia Stem Cell Initiative mark was already on the
  home page; nothing said it in words.

## 3.5.3

3.5.0 documented a safety property it had not implemented, and left the exports and pages
describing the feature as it was before it. Both fixed.

### Fixed

- **The inferred-array mark now does something.** The export banner said, and the docs repeated,
  that a reconstructed genotype carries a machine-readable mark "which the tools that ingest
  arrays look for". Nothing looked for it. Two things do now.

  Syngamy reads the mark on drop, before anything is profiled. It warns in the run log and states
  it in the first section of the report, naming the file and saying that absence measured against
  a reconstruction is not the same quantity as absence against a measured array. Nothing is
  blocked: using one as the donor is the intended workflow and the reason the file is written.

  Progenitor REFUSES such a file as a product. This is the direction that could have been quietly
  wrong. The ploidy gate does reject the file as currently written, but only because the export
  carries no BAF column and an undefined band lands on "borderline" - a column happening to be
  absent, not a reconstruction being recognised. On its genotypes the file is homozygous at every
  marker, which is 0% heterozygosity and the cleanest haploid product ever submitted. Add a BAF
  column or convert the file and it would pass, fold a reference into itself, agree with itself
  everywhere, and report a contamination of nothing.

### Changed

- **The run manifest records how the parent was named.** A `naming` block: which side was
  reconstructed, which group is the father's, whether naming was withheld and for which of the
  three reasons, and the Y verdict for every product. The per-sample rows already carried the
  origin call; there was no record of what the naming rested on.

- **Documentation caught up with 3.5.0.** The Progenitor exports table lists six artefacts rather
  than five and describes the new one. The samples CSV and run manifest entries say they carry the
  origin call. "Using the page" describes what Run actually does now. Syngamy's docs gained a
  section on using a reconstructed donor: how it is detected, what is stated where, and the two
  ways its numbers are not comparable with a measured array's. The README and the home page card
  described Progenitor as reconstructing a genotype, which was its 3.4 scope.

## 3.5.2

Laboratory sample identifiers had reached three source files in 3.5.0 and 3.5.1, in comments
citing the two arrays that set the chromosome Y thresholds and the one that turned out not to be
a parent array. The measurements are what those comments are for and they are unchanged; the
identifiers are gone. Nothing else changed.

## 3.5.1

The validation record for 3.5.0, written down. No behaviour changed.

### Validation

3.5.0 shipped with one experiment's answer checked against a held-back sperm array. Three further
tests were run afterwards, on everything else available, and are now on the docs page.

- **A second held-back parent array, on an independent public dataset.** Reconstructed from five
  pronuclei, the reference reads the father's own bulk array at 0.03x and a SECOND array of the
  same man at 0.09x, both present, and his own zygote at 0.75x. Two unrelated oocyte donors read
  3.06x, absent, and 2.44x, refused. No wrong answer.

- **Specificity, on 26 arrays of other people.** One experiment's paternal reference against every
  array of the two unrelated experiments: not one reads as carrying him. Nineteen decisive at
  1.75x to 10.84x, seven uncalled, five of those already excluded by the gates.

- **Robustness to depth.** Rebuilding from five of the eight products moves no call: 17 of 18
  identical, one degrading to a refusal, no inversion. Contamination rises from 0.48% to 2.24%
  across that drop, which is where the refusal comes from.

- **The Y as an independent witness.** Y-bearing is read from chromosome Y call rate and intensity
  and shares nothing with the autosomal agreement that produces the call. Across the twelve
  Y-bearing arrays in three experiments the two never disagree: seven agree, five are refused by
  the autosomal side, all of them low-quality arrays.

### Measured and deliberately not acted on

- **The BestProbeset column stays ignored.** These arrays flag 7,180 of 825,656 probes as not
  best, and 95% of those sit at a locus that already has a best probeset, so honouring the flag
  looked like an obvious improvement. It is not one. Filtering to best probes only moves no call
  of 18, shifts every ratio by at most 0.07x, raises contamination from 0.483% to 0.492% rather
  than lowering it, and costs 5,795 markers. The flag is parsed and ignored on purpose, and this
  is the measurement saying so.

- **The one array with no row in the laboratory record is not a parent array.** It sits in the
  same folder as an experiment that has no sperm array, and would have anchored it. It does not:
  every one of that experiment's 17 arrays reads no parental contribution against it at 2.17x to
  10.22x. It is an unrelated female diploid.

## 3.5.0

Progenitor calls parental origin. Drop an experiment's arrays in and it works out which came from
which parent, with no array of either parent anywhere in the run.

### Added

- **Parental origin for every array, from products alone.** The reconstruction was already the
  hard part and it stopped one step short: it established which arrays share a parent and how
  contaminated a reference built from them would be, then left the question the whole thing exists
  for unanswered. Now every array that goes in is scored against the reconstructed genotype, not
  only the ones it was built from. An array carrying that parent's genome came from that parent;
  one decisively lacking it came from the other.

  Which parent gets reconstructed is not chosen and does not need to be. The largest group that
  clears the five-product floor is built, whichever parent it belongs to, because the other side
  reads off it. An experiment whose paternal products are too few but whose maternal ones are not
  is answered by reconstructing the mother.

  Arrays the gates excluded are called too, and their rows say so. A product has to be a clean
  haploid cell to go INTO a reference; that is not a reason to withhold an answer ABOUT it, and a
  fused or half-failed zygote is the case this gets asked about most.

- **Naming the reconstructed parent, from chromosome Y.** Grouping products by shared parent says
  nothing about which parent: a set of siblings looks the same either way. A maternal cell cannot
  carry a Y, so a group with one Y-bearing product is the father's.

  TWO measurements are required and neither is sufficient. Each rule alone inverts a real
  experiment. Call rate alone is wrong on an array that genotypes 86.2% of its Y probes while its
  Y intensity sits a full log2 below its own autosomes, exactly where arrays with no Y sit: an
  absent chromosome still produces calls, and taking that at its word names a maternal group
  paternal and inverts every call in it. Intensity alone is wrong in the other direction, on an
  array reading -0.10 log2 while calling not one Y probe.

  Requiring both separates cleanly over 46 arrays: Y-bearing arrays call 93.7% to 97.3% of their Y
  probes at +0.16 to +0.43 log2, and every other array either calls 0.0% or sits at -0.81 to
  -1.25. Naming is withheld rather than guessed where no group carries a Y, where more than one
  does, and where the file's Y panel is too thin to ask. The split between the two sides holds in
  every case; only the naming is withheld.

- **The reconstructed genotype is exported as an array file.** It was withheld for several
  releases on the reasoning that a file of homozygous calls belonging to an identifiable person
  could be re-imported as though it had been measured. That reasoning was right about the hazard
  and wrong about the gain: reconstructing a parent exists in order to have something to call
  parental origin against, and an experiment with no array of that parent has nothing else to use.
  It is written now, and the hazard is handled where it lives. Every such file opens with a banner
  saying it is not a measured array and carries a machine-readable mark saying the same. The
  banner lines are comments the header sniffer skips, so it loads anywhere a real export does, and
  it can be dropped into Syngamy as the donor to call arrays the Progenitor run never saw.

### Changed

- **Run does the whole run.** It used to compare pairs and stop, then wait again for a choice of
  which group to reconstruct, which is not a decision the person holding the folder can make
  better than the arrays can. One press now groups, names, reconstructs and calls. Sample chips
  appear as each file finishes rather than when the whole batch does, they carry the origin call
  once there is one, and the answer sits at the top of the page rather than four sections down.

### Validation

Three experiments, 46 arrays, no array of either parent used anywhere in the pipeline. On the one
experiment where the answer is known independently, the sperm donor's own array was held back and
used only to mark the result: 16 of 18 arrays were callable and all 16 agree with it, including
two the laboratory record has the wrong way round. The other two are below the call-rate floor and
read unclear against both. No inversions.

The remaining two experiments have no such array. Both are internally consistent: the group named
paternal by its Y is the group the arrays labelled paternal fall in, and in one of them the
buildable group is the mother's, which the run reports as such and reads the paternal side off.

## 3.4.2

The segmental gain direction is no longer unvalidated, and the report no longer tells the reader
that gains are not called.

### Added

- **A positive class for segmental GAINS, constructed from real arrays.** 3.4.0 shipped the gain
  direction with its status stated plainly: no segmental gain occurs anywhere in the 46 arrays, so
  it had never been shown to fire on a true positive. It now has been, by the method already used
  to set the marker floor rather than by simulation. A block of one real array is spliced into
  another of the same series, on the same platform from the same lab, so it carries genuine
  trisomic intensity and genuine amplification artefact. The block is taken from a chromosome this
  tool already calls as a whole-chromosome gain (0.34x to 0.41x call rate at +1.60 to +1.95 log2)
  and spliced into the same chromosome of an array carrying no event.

      spliced markers   span      no-call       score    verdict
           2,400         6.9 Mb   83% vs 12%    3,162    copy-gain
           4,800        14.0 Mb   82% vs 12%    6,256    copy-gain
           9,600        30.6 Mb   82% vs 12%   12,312    copy-gain
          19,200        62.8 Mb   82% vs 12%   25,007    copy-gain

  Four of four, the right direction every time, at 12.6x to 100x the threshold. The IDENTICAL
  construction with the block taken from a euploid array returns nothing at all four sizes, so
  what is being measured is the gain and not the act of splicing, and the recipient unspliced
  returns nothing on every autosome. Localisation was checked at three offsets: the reported
  interval lands within 3.5 Mb of the spliced one on a 40 to 47 Mb block. Below the marker floor
  the scan refuses rather than answering weakly, at 600 and at 1,200 markers.

  What this does NOT establish is a false-positive rate for gains in the wild, because a spliced
  boundary is sharper than most biological ones. That is stated wherever the result is quoted.

- **`origin.py` gained the copy-number scan.** `scan_copy_number` and `SEGMENT_LRR_SHIFT` mirror
  the TypeScript, and `Segment` carries the `kind` that distinguishes the two channels. The
  self-check pins both languages to the same fixture: 9,600 markers, 8,009 no-calls, 47,995,000 bp
  span, score 14,298.1603, kind copy-loss, identical to sixteen significant figures. A divergence
  here would be invisible to a user, who only ever runs one of the two.

### Fixed

- **The report told the reader that gains are not called on this platform.** That sentence was
  correct when it was written and became false in 3.4.0, when the copy-number channel shipped. The
  per-sample callout now names which of the two findings it is looking at, and says what each one
  means, since `parental alleles absent` and `copy loss` are different claims about a region and
  were being introduced by the same paragraph.

- **The Methods section described only the allelic channel.** A reader reconstructing the analysis
  from the report would not have learnt that a second scan runs on a different indicator, nor that
  the intensity requirement is what separates a real deletion from a region the array merely failed
  on. Both are now stated, along with the constant and its measurement in the constants table.

## 3.4.1

The report's first section now says whether a chromosome is missing, rather than leaving it to a
per-sample block further down.

### Changed

- **Chromosomal change is flagged in the Result summary.** A reader who takes only the first
  section of the PDF was previously told the origin call and the absence rates, and had to reach
  the per-sample detail to learn that a chromosome was gone. Whole-chromosome and segmental
  changes now appear twice in that first section: as a banded line above the table naming the
  affected samples and what was found in each, and as a per-sample column in the table itself.
  The coordinates and the evidence stay where they were, below.

  Samples with nothing found read "none detected" rather than being left blank, and the note
  under the table says what that does and does not mean: a region under the size floor, or one on
  a chromosome whose calls are not measuring it, is not reported either way.

- The summary table was over-wide and ran past the right margin when an oocyte donor was loaded.
  Every column is narrower; the table now ends exactly at the margin in both layouts.

## 3.4.0

Segmental copy number, on a second indicator. The aneuploidy work is now complete on both scales
and in both directions.

### Added

- **Segmental gains and losses, with their coordinates and length.** A second segment scan, on a
  different indicator from the first and deliberately so. The existing one asks where a PARENT's
  alleles are missing, which a region can do with its DNA entirely present, if it came from the
  other parent alone. This asks where the DNA itself is not there, read from the array no longer
  calling: a region that is gone stops producing genotypes. Both events are real, both are
  reported, and they are labelled rather than merged.

  A region is called only where the no-call rate rises AND the intensity agrees by at least 1.0
  log2. That requirement is load-bearing rather than cautious. Across 46 arrays the scan without
  it returns 31 regions, one of them a 44.9 Mb loss on the sperm donor's own bulk DNA, who is a
  diploid adult and cannot have one. With it, 17 survive and NONE fall on any of the six bulk
  diploid arrays, whose truth is zero. Rejected regions carry shifts of -0.72 to +0.38; kept ones
  carry -0.97 to -1.94.

  The largest call is a contiguous 38 Mb loss at the start of one chromosome, reaching 85% no-call
  against a 14% background at -1.94 log2.

  EXTRA COPIES use the same machinery with the shift reversed, and the status of that direction is
  stated plainly rather than implied: no segmental gain occurs anywhere in those 46 arrays, so it
  has never been shown to fire on a true positive, only never to fire on a true negative.
  Whole-chromosome gains ARE validated, where the effect is an order of magnitude larger.

## 3.3.0

Whole-chromosome aneuploidy, called from the call rate. And a correction: three chromosomes this
tool was suppressing as artefact are real losses.

### Added

- **Aneuploidy calling.** A chromosome that has been lost yields no DNA, so the array reads
  nothing at its probes and cannot genotype it. The call rate on that chromosome collapses while
  every allelic statistic there merely looks noisy. That is a genotype-level signal needing no
  intensity, which matters because fine copy-number work on amplified material is refused
  elsewhere in this tool for measured reasons.

  Over 1,012 chromosome observations from 46 arrays across three experiments, eleven chromosomes
  sat at 0.20x to 0.41x their genome's median call rate and the other 1,001 at 0.78x to 1.16x. The
  gap is empty by a factor of 1.9. All eleven also carried an intensity shift of 1.59 to 2.04 log2
  where the rest never left -0.79 to +0.42, so two channels that fail in unrelated ways agree on
  every event.

  The sign of that shift says which way it went, used only after the call rate has established
  that something is wrong: six sat at -1.59 to -2.04 and five at +1.60 to +1.95. So gains ARE
  called at whole-chromosome scale, where the effect is an order of magnitude larger than the
  noise that forced the refusal of finer copy-number work.

  Whose copy went is read from what survives: if the declared parent's alleles are still present
  on the remainder, the copy that went was the other parent's; if absent, it was theirs. Where
  nothing remains, or the sample carries none of that parent's genome anywhere, no parent is
  attached and the report says so.

### Fixed

- **Three real chromosome losses were being suppressed as array mis-clustering.** The 3.0.4 gate
  withheld any chromosome whose allelic ratio was depressed, on the reasoning that a paternal
  pronucleus is its father's on every autosome by construction. That reasoning was wrong: the
  series this tool is validated against exists precisely because chromosomes ARE lost in these
  embryos, so a pronucleus can genuinely lack one.

  Both a loss and a mis-clustering depress the allelic ratio. The CALL RATE separates them,
  because a mis-clustered chromosome still calls and an absent one cannot. The gate now applies
  only where the chromosome is still being genotyped, and a collapsed one is reported as the loss
  it is. Every chromosome the gate had suppressed carries a call rate at 0.28x to 0.36x and an
  intensity shift near -1.8, which is a lost chromosome and not a clustering failure.

## 3.2.1

Documentation catching up with 3.2.0. The mosaic contrast shipped after the report's Methods and
constants table were written, so it reached the PDF only as a limit and was not described or
sourced there.

### Added

- A Methods paragraph for the mosaic scan in the report, and the mosaic contrast in the report's
  constants table with the measurement behind it: four bulk diploid arrays with no mosaic ran
  -1.65 to 5.18 over 88 chromosome observations, against 9.7 to 22.7 at a third of cells.

### Changed

- The README said Syngamy reports which parental genome is present and on which chromosomes. It
  now reports which REGIONS within them too, and has since 3.1.0.

## 3.2.0

The last two items in the review. A mosaic is now detected from the allelic ratio, and the
segment scan exists in both implementations rather than one.

### Added

- **Mosaic detection, from the continuous allelic ratio rather than the genotype.** A genotype
  call is a threshold on that ratio, the AB-against-BB boundary sits near 0.917, and a chromosome
  present in a fraction f of cells has a true ratio of 1/(2-f), which does not cross that boundary
  until f = 0.909. Below it the call never changes, so no number of markers helps. The ratio
  itself is not thresholded and moves from the first percent.

  Each chromosome's mean deviation from 0.5 over its heterozygous sites is contrasted against the
  sample's OWN other chromosomes. That being internal is load-bearing: a degraded array has a
  globally shifted ratio, so an absolute deviation measure calls the whole genome mosaic, and a
  contrast cannot, because the shift sits in both terms.

  Measured on four bulk diploid arrays with no mosaic anywhere, 88 chromosome observations, the
  contrast runs -1.65 to 5.18. Titrated by shifting the observed ratio on one chromosome and
  keeping each array's own noise:

      fraction of cells   contrast, four arrays        detected
          0.15             3.4   1.1   7.9   4.0        none
          0.20             5.2   2.1  12.2   6.3        1 of 4
          0.30             9.7   4.6  22.7  12.5        3 of 4
          0.50            21.3  11.7  48.5  28.6        all 4

  So the floor is half the cells for a reliable call and a third for a partial one, not the 0.20 an
  earlier estimate suggested. Still far below the genotype route's structural floor of nine tenths.

  NO FRACTION IS REPORTED, only that a mixture is present: inverting the statistic is biased low by
  roughly half, because the truncation that hides a mosaic from the genotype also removes the
  most-shifted markers from the mean. The axis is withheld entirely on a uniparental genome, which
  is homozygous by construction and has no heterozygous sites for a mixture to shift.

- **The segment scan now exists in Python as well**, pinned to the TypeScript by a self-check on
  the same planted event: 9,600 markers, 48.0 Mb, rate 0.108, score 2244 in both. The two
  implementations had diverged when the scan shipped in the browser only, and a divergence there is
  invisible to a user, who runs one of them and never the other.

## 3.1.3

The last three items from the independent review. One deletion and two refusals that had no
measurement written beside them.

### Removed

- **The insertion state is gone from the copy-number state space**, along with the hypothesis only
  it could reach. It was there so the mechanism ledger could report an insertion as not tested
  rather than excluded, but the ledger never read the state space: that entry is built from
  whether reads and a construct sequence were supplied. So the state bought nothing, and it cost
  something real. An insertion adds no probeset and alters no genotype at any of the 825,656 fixed
  markers, so its emissions were bit-identical to the normal diploid state in both channels, and
  two states with identical emissions split the posterior between them. The normal state was being
  reported at roughly half its true probability wherever the prior allowed the other.

  Nine states, not ten. A test now pins that nothing in the space shares emissions with the normal
  state, which is the property that made this worth removing rather than merely tidy.

### Changed

- **Mosaic detection from genotypes is refused, with the reason.** No such feature existed, but
  nothing said why one should not be added. A genotype call is a threshold on the allelic ratio,
  and the AB-against-BB boundary sits at 0.9168 over 115,199 heterozygous and 372,656 homozygous
  calls. A chromosome at mosaic fraction f has a true ratio of 1/(2-f), which does not cross that
  boundary until f = 0.909, so below that the genotype does not change and the marker carries no
  information at all. Power is 0.000 to 0.250 at every fraction from 0.02 to 0.80. Adding markers
  buys nothing against a structural floor.

  Recorded alongside it: the continuous B-allele frequency reaches f = 0.20 as a per-chromosome
  contrast, four to six times better, using data already in the files. That is a different
  evidence channel with its own validation burden and is noted as available rather than claimed.

- **Meiosis I versus meiosis II is refused near the centromere, with the marker counts.** Within
  2 Mb of the centromere the informative markers, father heterozygous and mother homozygous, number
  ZERO on chromosome 9, one on chromosome 16 and three on chromosome 15, against a median of 30.
  At 1 Mb the power is zero on twelve of twenty-two autosomes. That is an absence of data rather
  than a noise problem and no threshold recovers it; the regions are probe-poor because they are
  repeat-rich, which is a property of the sequence rather than the vendor.

  Also on record: at a real trisomy an AAB locus is called AB by the array, so a meiosis II
  isodisomy is not reliably called homozygous by the genotype channel to begin with.

## 3.1.2

The other half of the copy-number work was built, measured, and refused. This entry is the
measurement, so nobody attempts it again from the same evidence.

### Changed

- **Attributing an extra chromosome to a parent is refused, on measurement rather than caution.**
  The question was: a sample has two copies of a chromosome where it should have one, so whose is
  the extra? Three mechanisms produce that, and they were constructed from real arrays rather than
  simulated: a haploid paternal pronucleus as background, with one chromosome merged either with a
  second pronucleus of the SAME father, which is two independent draws of his genome, or with a
  maternal pronucleus, which is a different person.

  The first mechanism, his one copy replicated, is invisible by construction: duplicating a
  chromosome changes no genotype at any marker.

  The other two were measured, self-normalised against the sample's own other chromosomes:

      construction                    het at father-het    het at father-hom
      nothing added, 88 observations  median 1.01 max 2.03  median 1.01 max 1.91
      both his homologues             1.46 to 7.25          1.19 to 2.17
      a chromosome from someone else  3.74 to 4.99          2.18 to 3.17

  The null runs through the signal. A chromosome carrying nothing extra reaches 2.03 while the
  weakest real second-genome construction reaches 1.46. And the two mechanisms that are both real
  events separate by 2.17 against 2.18, half a percent. Neither call is available.

  An earlier pass looked far more promising because the control range was taken from four
  observations of one chromosome, 0.79 to 1.27. Measured properly across 88 chromosome
  observations the null maximum is 2.03. The gap was in the sample size, not in the genome.

- **Recorded alongside it**, from the independent review: even with clean separation the statistic
  detects material that is NOT PATERNAL, never material that is MATERNAL. The true mother and an
  unrelated adult are indistinguishable on it at matched array quality. Dispermy, a second sperm,
  lab contamination, a swapped sample and a genuinely retained maternal chromosome all produce the
  same signature, so the attribution would need the oocyte donor's own array to be a measurement
  rather than an inference from an assumed pedigree.

- The refusal appears in the segments documentation with its table, and in scope and limits.

## 3.1.1

Chromosomal change is stated where a reader will see it, rather than left to be inferred from a
table of chromosomes.

### Changed

- **A segmental loss now announces itself.** It was reported only in a table below the fold, which
  is the wrong place for it: the whole-chromosome verdict for a partly lost chromosome is
  "unclear", and that reads as an absence of information rather than a located event, so a reader
  skimming the result has no reason to look further.

  It now appears three times over. As a filled badge in the sample headline beside the sperm type
  and the zygosity, so it is visible without opening anything. As a bordered callout at the top of
  the detail, naming the chromosomes, the total span and each region's coordinates and rate. And
  as a banded block in the report PDF directly under the sample's class, before the axis numbers.

  Each says the same three things: the paternal genome is missing over these regions, the
  whole-chromosome verdict cannot show it, and it is a LOSS rather than a statement about physical
  copy number or a gain, since gains are not called on this platform in either channel.

### Added

- **A Methods paragraph for the scan** in the report, and the segment floor, the segment threshold
  and the allelic-ratio floor in the report's constants table, each with the measurement behind it.

- **A documentation section** covering why the null is external, why the threshold is empirical
  rather than a closed-form tail, the titration that set the 2,400-marker floor, and why a marker
  count is not a resolution on an array whose spacing runs from 1 bp to 21 kb.

## 3.1.0

Syngamy now reports WHERE along a chromosome the paternal genome is missing, not only whether a
whole chromosome is. First half of the copy-number work; the half an independent review found
recoverable.

### Added

- **Segmental loss detection.** A chromosome that is partly lost reads as neither present nor
  absent: the rate lands between the two references, the chromosome comes back unclear, and the
  part that IS missing goes unreported. A multiscale scan now finds those regions and reports each
  with its span, its marker count, its local absence rate, the rate it was scored against, and its
  score.

  Three things had to be right, each measured rather than chosen.

  The null is EXTERNAL: the median per-chromosome rate over the sample's OTHER chromosomes. Scoring
  a window against the sample's own genome-wide rate misses the largest events, because a big event
  inflates the rate it is being tested against.

  The threshold is EMPIRICAL, never a closed-form tail. A Bonferroni exact binomial and an
  Erdos-Renyi run-length scan both fail here for the same reason the run-length p-value did:
  absence artefact on amplified single cells is spatially clustered, so a tail computed under
  independence calls artefact significant. Measured on five genomes carrying no event, 110
  chromosome scans, the maximum score reached was 139. The threshold sits at 250.

  The floor is 2,400 called informative markers, titrated on real material: a block of a maternal
  pronucleus spliced into a clean paternal pronucleus of the same series, so the segment is a
  genuine alternative genome carrying real amplification artefact. Twelve constructions per size.
  At 1,200 markers the weakest scores 152 against a null maximum of 139, which is 1.09x and not a
  detection; at 2,400 the weakest scores 431, which is 3.1x. The old 200-marker floor was not a
  weak test, it was no test at all.

  False segments on the five genomes known to carry none: **0 of 110 chromosome scans.** That
  threshold is fitted on the same null it is evaluated against, so it awaits an out-of-sample
  clean cohort, and the score is printed beside every segment so a marginal call reads marginal.

  A chromosome withheld by the mis-clustering gate is not scanned either: the same broken calls
  would produce a confident segment inside it.

### Fixed

- **Localisation, caught during titration.** Merging every overlapping window across scales
  reported a 12 Mb loss as spanning 231 Mb, because a whole-chromosome window carrying a diluted
  version of the same event overlaps the tight one. Replaced with peak-picking: the highest-scoring
  window wins and everything overlapping it is discarded as another view of the same event.

### Changed

- Segments appear in the result page, in the report PDF, and in the run log. The span is stated as
  the resolution rather than the event, because a marker count is not a resolution on an array
  whose spacing runs from 1 bp to 21 kb.

## 3.0.4

A chromosome whose genotype calls are not measuring it now gets no verdict. Found while scoping
the copy-number feature, in shipped code rather than in the new work.

### Fixed

- **Array mis-clustering was being reported as a chromosome-scale paternal loss.** When a
  chromosome's probes cluster badly its genotype calls come back systematically wrong, absence
  rises to something indistinguishable from a real loss, and every genotype-derived measure agrees
  with it, because they are all reading the same broken calls. Nothing in the tool caught it.

  On the bundled series this was live: **GSM4774681 chromosome 1 was reported ABSENT at 18.36%**
  on a sample whose genome-wide verdict is "parent genome present". That sample is one of the
  sperm donor's own paternal pronuclei, so every autosome of it is his by construction. It is also
  one of the five arrays this project certifies as clean and validates against.

  Only the allelic ratio shows the cause, so a per-chromosome gate now runs before any verdict:
  at least 40% of a chromosome's B-allele frequencies must sit outside 0.15 to 0.85. Measured
  across the five paternal pronuclei, 110 chromosomes: correctly clustered ones run **0.752 to
  0.976**, and the false event ran **0.130**. The gap is empty by a factor of 5.8. With the gate
  in place exactly one chromosome of 110 is withheld and it is the one that was wrong; nothing
  real is suppressed.

  A withheld chromosome reports its measured extremeness and the reason in place of a verdict,
  and its ratio against the ceiling is blanked in both the table and the report, because a ratio
  is a finding and a chromosome that was never measured has none. A genuinely trisomic chromosome
  fails this gate too, since its allelic ratios cluster at a third and two thirds rather than at
  the extremes. That is correct rather than a cost: gains are not called on this platform in
  either channel, so the alternative to withholding is a wrong answer.

## 3.0.3

An independent adversarial review of the per-locus run-length statistic found its null false on
the material this tool targets. The p-value is withheld until a sample earns it.

### Fixed

- **The run-length p-value assumed something that is not true of amplified single cells.** The
  statistic's whole principle, stated in its own module, is that "artefacts are independent
  across markers, real structural events are contiguous", and the p-value is the Erdos-Renyi tail
  under that assumption. It is false here. Measured on the public series, maximal runs of two or
  more against the independence prediction at the same fitted rate: **6.1x to 10.3x** on haploid
  pronuclei, and **2.0x to 2.1x** even on bulk gDNA from unrelated adults. Every material class
  exceeds the model, single cells by roughly an order of magnitude, so a run of ordinary artefact
  reaches a length the model calls impossible and the tail reports significance for it.

  Independence is now measured rather than assumed, on the sample's own absence indicator across
  every chromosome except the one under test, because a real event is contiguous by definition
  and would otherwise inflate the null it is about to be judged against. A sample that does not
  demonstrate independence gets no p-value at all: the run length is still reported as the
  observation it is, and the new `independence_not_demonstrated` verdict says why, with the
  measured excess in the note. A sample that supplies no off-locus markers gets no p-value
  either, because nothing has shown the null holds.

  Both implementations are fixed together. The shared fixture pins the arithmetic of the tail,
  which is unchanged; the gate is a separate property with its own checks.

  This is the second time a statistic in this project was validated on the wrong material class.
  The first was the same assumption, checked on bulk gDNA, where it does hold.

### Changed

- **`UNIFORM_CV` may not be extended to mosaicism**, and now says so with the measurement.
  Against uniform artefact its separation ratio is 0.58 at f=0.10, 0.83 at 0.30 and 1.00 at 0.80.
  A ratio at or below 1 is no separation at any fraction. The shipped use, telling a blend of two
  whole genomes from a partial loss, is a different question and is unaffected. Also recorded:
  the 1.106 figure in its calibration is a same-individual replicate, the easiest control in the
  set, and carries no weight.

- **A number in `emissions.py` was overstated.** Its mosaic-BAF correction was described as
  "nearly three standard deviations at a typical sigma_BAF of 0.03". Heterozygous BAF sd on the
  arrays this tool reads is 0.088, so the error is 0.95 sd, not 2.8. The correction itself stands.

## 3.0.2

One line of throat-clearing removed from the References section of both documentation pages.
No code changes.

---

## 3.0.1

An accuracy audit for Progenitor, and the report sections the other two tools already had.

### Added

- **A second accuracy audit, for Progenitor**, on 19 public arrays from the same GEO series the
  Syngamy audit uses. A man's genotype is reconstructed from eight of his sons' paternal
  pronuclei and graded against his own array, which the reconstruction never sees: 35 correct,
  6 refused, 0 incorrect. He reads present at 0.12x and 0.18x on his two replicate arrays, and
  the nine genomes that are not his read absent at 4.71x to 9.11x. Membership put the five usable
  products in one group and split them from seven maternal pronuclei with zero misread pairs
  out of 45.

  The series carries his own bulk DNA beside the pronuclei, which turns three modelled quantities
  into measured ones: ascertainment against his real 16.66% heterozygosity, contamination by
  asking his array which asserted homozygotes are really heterozygous, and absence on nine
  genomes known not to be his. His two replicate arrays bound what the ground truth itself can be
  wrong about, at 4.15%.

  A density sweep rebuilds the reference on disjoint slices of the array, down to every sixteenth
  marker: 31 references, 310 classifications, all clean. One array density is one observation.

  Two results are recorded rather than resolved. Predicted contamination sits 0.6 to 1.1
  percentage points below observed at every depth, which is inside the replicate floor, so this
  data cannot separate a model that understates it from a truth that overstates it; the direction
  is stated, since if the model is the wrong one it is optimistic. And the sub-floor cases score
  the parent rather than an offspring, because this series contains no offspring of these
  products, so they do not reproduce the measurement the five-product floor was set from.

- **Methods, Files read and Citation in the Progenitor report**, and **Methods and Citation in
  the panel report**, both written from the actual run rather than from a template, and both
  naming the refusals that fired. Parity with the Syngamy report, which has carried all three
  since 2.0.

### Changed

- The ploidy gate moves out of `ProductPanel.tsx` into `productTriage.ts`. It is the gate the
  whole feature stands on, and living in a `.tsx` put it out of reach of every check that runs
  under node, including the audit, which then could not exercise the shipped rule at all.

- Syngamy's run log sits at the top of the page, where Progenitor's already was.

## 3.0.0 "Recombinase"

The enzyme class that catalyses strand invasion and exchange.

Progenitor: a parent's genotype reconstructed from the haploid cells that parent produced, with
no array of the parent. The first release in which a reference the tool built itself can carry a
verdict, which is why the release is major and why most of the work below is the refusals.

### Added

- **Progenitor.** Drop several haploid meiotic products of one parent, a pronucleus, a polar
  body, a single sperm, and the parent's genotype is reconstructed from them. Where the parent is
  homozygous every product carries that allele and the site is recovered exactly. Where the parent
  is heterozygous each product carries one at random, so the site is recognised only by observing
  both alleles, and a site where every product happened to agree enters the reference as
  homozygous. That single error is the whole method's uncertainty, it is quantified per run, and
  it is reported next to every number derived from it.

  Depth is chosen by measurement rather than by a rule of thumb. A marker enters when at least
  `m` products called it and agreed; the tool takes the deepest `m` whose retained marker set
  still holds 90% of the heterozygosity the products imply. An earlier rule fixing `m = n - 1` is
  right at five products and wrong at eight, where it demanded seven agreeing calls and left the
  marker set at roughly 62% of the genome's heterozygosity. Against a father whose real array
  gives 16.66% heterozygosity,
  the m>=2 estimate lands at 16.93% with no array of him in the calculation.

  The agreement probability is measured, not assumed. Products are not independent at a
  heterozygous site, because a probe with allele-specific dropout calls the same homozygote in
  every product. Over 133,631 heterozygous markers the excess above 2^(1-m) runs 1.24x at m=2 to
  1.42x at m=4 and vanishes by m=6.

- **Membership before reconstruction, from concordance alone.** Every pair of products is
  compared before anything is built, because a reference built from two people is worse than no
  reference. Measured across two experiments: 4.68% to 9.70% opposite homozygotes between products
  of one father over 46 pairs, and 9.88% to 16.10% between products of different fathers over 45.
  The separation is real and the margin is 0.18 of a percentage point, and one genuine
  cross-father pair sits at 9.88%, under the same-parent cut. So a per-pair label is not evidence
  of membership: grouping requires every pair inside a group to agree, as an exact maximum clique.
  Single linkage merges two men through that one edge. A greedy all-pairs pass returns the wrong
  partition outright and was replaced after a synthetic case caught it, which the real products,
  all of one father, could not have.

  This is not hypothetical. A series of fourteen products split into groups of nine and five on
  concordance alone, with no reference and no prompting: it holds two sperm donors.

- **A refusal below five products.** At three and fewer, every true offspring tested inverted to a
  decisive wrong answer rather than to a refusal, 24 of 24 across two experiments. The tool
  declines to build rather than returning a weak answer.

- **Six things a reconstructed reference will not report**, each measured coming out wrong rather
  than guessed at, and each travelling with the results into every export. Chief among them:
  androgenetic against biparental, because that axis derives from the parent's own heterozygosity
  and a reconstruction is homozygous everywhere by construction.

- **Five more public example arrays load with one click**, from the same GEO series as
  Syngamy's, GSE148488 (Zuccaro et al. 2020). Every sixteenth marker, 51,604 each, served from
  this instance and subsampled without altering any value. They are the five paternal pronuclei
  of one man, chosen because they are a positive case: they pass every gate, group as one,
  reconstruct and verify. Someone seeing the feature for the first time should see it work
  before they see it refuse. The terms of use name them alongside Syngamy's.

- **Documentation for Progenitor**, and five exports: a Letter PDF in the same format as the
  Syngamy report, pairwise concordance and the concordance matrix as CSV, per-sample results
  including every excluded file with its reason, and the whole run as JSON. Every artefact repeats
  on every page that the reference was inferred rather than measured, so a page lifted out of
  context still says so. The CSV provenance sits in a leading `#` block, which pandas and R skip,
  so the file still loads in one call.

  The reconstructed genotype itself is not exported. The build is deterministic, so the product
  files and their checksums are the reference. A file of homozygous calls belonging to an
  identifiable person, re-importable as though it were a measured array, is a hazard with no
  matching gain.

### Fixed

- **The noise ceiling ignored the reference's own false absence, so true products read unclear.**
  At a contaminated marker the reference asserts a homozygote where the parent is really
  heterozygous, and a haploid product carries the other allele half the time. That is absence
  through no fault of the sample, it equals half the contamination, and the tool already computed
  and displayed it while leaving it out of the ceiling that decides present against absent. Every
  true product was therefore judged against a ceiling roughly its own size: on the five public
  pronuclei, three of five read unclear at 1.10x to 1.32x. Admitting it puts all five at 0.12x to
  0.50x. The error direction is the dangerous one, calling a true relative unrelated.

  The term is passed only where it applies. A diploid sample needs the minor allele from its other
  parent as well, so its added absence is far smaller, and the diploid path is calibrated without
  one: an unrelated adult reads 3.37x against the reconstruction and 3.35x against the father's
  real array. Nothing about a run against a measured parental array changes.

- **Two products of one parent could be told apart by an unstripped filename.** Membership keys on
  the product name, and the name was taken with its extension in one place and without it in
  another, so a group's members failed to match the loaded files.

### Changed

- **Validated against a second father held out entirely.** 18 arrays, 16 agreeing with the answer
  his real array gives, with 0 inversions and 0 false relationships. His own replicate array is
  recognised at 0.14x by a reference built from nothing but his sons' pronuclei.

- **The browser and Python implementations are pinned to each other.** The arithmetic exists twice
  on purpose, and the storage differs because a tab cannot afford what a workstation can: Python
  holds per-marker observation lists, the browser holds one `Uint8Array` of allele codes per
  product, so eight products of 825,657 probes cost about 6.6 MB rather than tens of millions of
  boxed tuples. A cross-implementation check compares every quantity a reader is shown, at every
  depth, plus the grouping and the synthetic case that broke the greedy implementation. It reports
  0 divergences.

- The three documentation pages now share one shell, so their numbering, deep links and furniture
  cannot drift. Each links to the other two as buttons rather than as a sentence of prose.

- The landing page names all three tools rather than two.

---

## 2.4.2

README trimmed to what a repo README is for. No code changes.

---

## 2.4.1 "Kinetochore"

Two ways the noise ceiling could be trusted when it was not measuring anything.

### Fixed

- **A failed array can no longer manufacture a relationship from its own noise ceiling.** The
  ceiling is the no-call rate times the heterozygous band, so an array whose band is artefact
  gets a ceiling wide enough to swallow an unrelated genome's absence entirely and report it as
  present. Three arrays with bands of 36.9% to 43.0% produced ceilings near 19% and were called
  as carrying a parental genome they are unrelated to, at 6.4% to 11.9% absence. A band above
  30% is now refused outright: a diploid genome reads 15% to 16%, and dropout inflates that only
  into the high twenties.

  The bound is on the band rather than the call rate, and the public series settles why. Zuccaro
  A8 sits at a 53.0% call rate with a 22.2% band, and the tool reads it correctly in both
  directions: present against its own father at 0.91x, refused against two unrelated egg donors
  at 1.16x and 1.18x. A call-rate gate would have discarded that. The failing arrays sit within
  three points of A8 on call rate and fourteen points away on the band.

- **A parent with no heterozygosity no longer resolves the second-parent axis.** That axis is
  derived from the parent's own heterozygosity, so a parent showing none drives the expectation
  to 0.00% and the comparison then reads biparental for any nonzero rate, on no evidence. The
  expectation is now withheld below `PANEL_HET_FLOOR` and the call goes to unclear. A genotype
  reconstructed from haploid meiotic products is homozygous everywhere by construction, so this
  was reachable from ordinary use rather than only from a malformed file.

### Added

- The Columbia Stem Cell Initiative mark on the landing page, linking to the lab this was built
  for. Landing page only, and above the research-use notice rather than inside it.

### Changed

- The test fixtures built parents who were homozygous at every marker, which is what let the
  second defect survive: the second-parent axis was asserted on in four tests and exercised in
  none of them. Parents now carry the 17% heterozygosity a real person does, assigned
  independently of the sample's genotype so the informative denominator is not shrunk. Two
  synthetic checks also set every B-allele frequency to 0.5, a 100% band that no genome
  produces; both now use 16%.

---

## 2.4.0 "Kinetochore"

Three quantities the tool measured and did not report. None of these changes a verdict; they
change what a reader can see behind one.

### Added

- **The pseudoautosomal region is scored apart from the rest of chrX.** PAR1 and PAR2 sit on
  both the X and the Y and recombine between them, so a Y-bearing sperm delivers paternal PAR
  alleles while the rest of the X is legitimately absent. Pooled into one chrX bucket that
  positive control was invisible: the row now appears as `X:PAR` and reads present on exactly
  the samples where `X` reads expected_absent. Boundaries from the GRC assembly region reports,
  and the split is skipped entirely when the assembly could not be called, since PAR2 is at a
  different address in the two builds and guessing would put ordinary chrX markers into a
  control. On a full Axiom array roughly 976 informative markers fall in the PAR; on the
  shipped one-in-eight example subsets 122 do, below the 200-marker floor, so the row appears
  on real arrays rather than on the demonstrations.
- **The noise ceiling now reports the two factors it is the product of**, the no-call rate and
  the heterozygous fraction, next to the ratio in the browser and in the report. A ratio that
  fell between two runs can mean the signal shrank or the ceiling grew, and those have opposite
  implications. The factors say which.
- **Dispersion between chromosomes is reported**, as the coefficient of variation of the
  per-chromosome absence rate together with the cleanest chromosome. Measured on the shipped
  arrays: 1.11 for two arrays of one man, 0.76 for a degraded but true parent-offspring pair,
  0.11 for an unrelated adult, and 0.10 for a 50:50 blend of two unrelated genomes. Where a
  sample already sits in the uncalled band and the absence is uniform across every chromosome
  with none of them reaching the ceiling, the report now says the shape is a blend rather than
  a partial loss, and that no reanalysis separates the two genomes.

  Worth stating plainly, because the reverse is easy to assume: uniformity does not identify a
  mixture on its own. An unrelated adult and a blend measure 0.112 against 0.104, which is no
  separation at all. What the statistic distinguishes is a genome-wide difference from one
  confined to part of the genome, and it is consulted only where the rate is already ambiguous.

### Fixed

- `parental_origin` accepts a known assembly rather than always inferring one, for callers
  holding a manifest.

---

## 2.3.1 "Kinetochore"

The rest of the audit's list, and a test of its central proposal that falsifies it.

### Added

- **The two implementations are now pinned against each other**, which is the guarantee a
  docstring had claimed for months without a test behind it and which the audit found violated on
  every pair it tried. `tools/gen_parentage_fixture.py` writes what `origin.py` computes on the
  shipped examples; `parentage.check.ts` asserts the browser reproduces the class, zygosity,
  sperm type, verdict and six rates to within 1e-6. Verified live rather than assumed: perturbing
  one constant by 0.0001 fails it with the sample and quantity named. After the 2.2.x and 2.3.0
  fixes the two agree exactly on all four cases.
- The CLI's verdicts are role-neutral, `parent_genome_present` and `no_parental_contribution`,
  matching the browser. The old names asserted "paternal" even when the call was made against the
  oocyte donor.

### Changed

- The shipped description of example A8 said biparental. Since 2.2.1 withheld zygosity below a
  60% call rate it returns unclear, which is the correct answer on a 53% call rate and is now what
  the example and the documentation say.

### Tested and not adopted

- **The audit's answer to open question A does not survive contact with the data.** Its proposal
  was to separate structural missingness from dropout by the heterozygous fraction: dropout
  converts heterozygous calls to homozygous so the fraction falls, while markers that were never
  assayed leave it unchanged. The audit derived this by simulation and said testing it against the
  real files was the obvious next step.

  Measured. On the HapMap individuals typed on a different panel, which is the structural case,
  the heterozygous fraction of called markers is 31.08% against 19.34% for the well-called
  individuals on the same platform, a ratio of 1.61. On the amplified Zuccaro material, which is
  the dropout case, it is 31.98% against 16.43%, a ratio of 1.95. Both rise, and the dropout case
  rises further, so the statistic does not separate them and points the wrong way if used.

  The reason is already recorded in this codebase: below a 60% call rate the dominant artefact on
  amplified material is spurious heterozygous calls, not clean allele dropout. The textbook
  het-to-hom conversion is real but it is not what moves the measured fraction. Open question A
  stays open, with one proposed answer now closed off.

---

## 2.3.0 "Kinetochore"

Responds to an independent scientific audit of the 2.x inference path. Every finding below was
re-derived from the shipped data before being acted on; one recommended fix was implemented and
removed, with the reason recorded in the code.

### Fixed

- **The chrY denominator collapsed to zero against a female parent.** Counting chrY probes only
  where the *parent* was called meant an oocyte donor, who calls no chrY, gave a denominator of
  zero, so a Y-bearing sample read as not Y-bearing. Whether a sample carries a Y is a property of
  that sample, so the denominator is now chrY probes on its own array. Introduced in 2.2.1 by the
  fix that made the chrX exemption require a chrY measurement.
- **The heterozygosity gate was genome-wide when the failure is per chromosome.** A real
  blastomere carried ten of twenty-two autosomes with no homozygous B-allele population at all,
  68.9% heterozygous, while twelve intact chromosomes diluted the genome-wide figure to 32% and
  nothing fired. Evaluated per chromosome it fires immediately. Re-running the pronucleus audit,
  it also flags one broken chromosome each on three haploid pronuclei the audit had passed
  (chr1 60%, chr13 61%, chr21 55%) and does not fire on the clean bulk-DNA donor.
- **The CLI inferred a Y-bearing sperm from a missing paternal X without consulting chrY**, which
  is circular: X loss and chrX assay failure produce the same observation. It now requires the
  chrY measurement and reports `unknown` when the two do not corroborate, which is what the
  browser has always done.
- **The duplicate-parent check used 0.99 where the ingestion layer already used 0.90.** Real
  replicate arrays of one person concord at 95.8% and a parent-offspring pair at 54.9%, so the
  threshold sat above the thing it was meant to catch and missed every genuine duplicate.
- **The pseudoautosomal region was stated as 1.99% of chrX.** Measured on the shipped array it is
  6.80% (178 of 2,617 markers, GRCh37 PAR1 and PAR2), understated 3.4-fold. The sex bands rest on
  the measured chrX-to-autosome ratio, not on that figure, so no call was affected.
- **A docstring claimed the two implementations are pinned by a shared fixture.** They are not.
  The per-locus layer is; the parentage layer is not, and the audit found the two sides differing
  on every pair it tried. The claim is removed rather than restated.

### Investigated and not taken

- **A goodness-of-fit gate on the per-chromosome likelihood ratio.** The audit is right that the
  ratio ranks two hypotheses without asking whether the winner fits. Implemented, it refused a
  genuine whole-chromosome loss: at 31.5% absence the data sits 51 sigma from the 5.5% unrelated
  rate, because a missing chromosome is a third state more extreme than unrelated, not a poor fit
  to it. The ratio only reaches its threshold when the observation is at or beyond one of the two
  rates, so its decisive calls are directionally sound. The audit's concrete case, fifteen
  chromosomes called on a mis-clustered array, is caught by the per-chromosome heterozygosity gate
  above, which is where that failure actually lives. Reasoning recorded at the call site.

---

## 2.2.6 "Kinetochore"

### Fixed

- **The run log stopped following itself.** It scrolled to the bottom on each new line and then
  read its own geometry back in the `onScroll` that assignment triggers. Landing mid-append, that
  read often computed a false "the reader has scrolled up", after which every further line
  arrived below the fold in silence. The component now marks its own scrolls and ignores them,
  scrolls in a layout effect so the move lands in the same frame the line paints, and treats
  anything within 24px of the bottom as still at the bottom rather than 4px, which sub-pixel
  positions alone could exceed. Scrolling up to read still holds position, and returning to the
  bottom resumes following.

---

## 2.2.5 "Kinetochore"

### Changed

- **Served at `originmarker.app` as well as `ezrakruger.cc/originmarker`, from one container.**
  No second image and no per-host build was needed: `app/main.py` reads `ROOT_PATH` into
  `FastAPI(root_path=...)`, which strips the prefix only when the request carries it, so one
  process answers both `/api/health` and `/originmarker/api/health`; and the frontend is built
  with vite `base: './'`, so its assets resolve at either depth. Tunnel ingress rules added for
  the apex and `www`.
- The terms say the service runs at both hostnames and that they are one instance sharing a
  cache, rate limits and downtime, so choosing one over the other buys nothing.
- README, the deploy runbook, `app/main.py` and `vite.config.ts` name both.

---

## 2.2.4 "Kinetochore"

A second audit suite, covering the readers the pronucleus audit never touched: 163 cases across
the HapMap and VCF paths, against published pedigrees. 132 correct, 6 refused, 25 incorrect, and
the 25 are one failure mode that is documented rather than patched.

### Added

- **`audit/FORMATS.txt` and `audit/formats.py`.** HapMap CEU chr22 (International HapMap Project,
  174 individuals, 52 complete trios, nucleotide genotypes, build 36) and the 1000 Genomes phase 3
  chr22 related-samples VCF, with father and mother taken from the published 1000G pedigree.
  Every one of the 52 documented father-child pairs and 52 mother-child pairs is called correctly,
  at 0.00x to 0.06x of its ceiling.
- A limit fires when the parent's heterozygosity says the marker set is not a polymorphic panel.
  Every rate here is calibrated on common-SNP arrays, where a parent runs 15-19% heterozygous; the
  1000G VCF runs 3.2%, because it is a whole-genome variant callset whose sites are mostly rare
  and cannot show absence in anyone. Those sites dilute the denominator, and the unrelated pair
  reading 4.1% absence on the array reads 0.69% in the callset. Annotated, never adjusted for.

### Known limitation, found here and deliberately not patched

- **A presence call is only as strong as the ceiling it cleared.** The test is one-sided: present
  means the observed absence is no larger than this sample's own noise could manufacture. Where
  the call rate is low that bound reaches 5-22%, and an unrelated adult showing 7-10% absence sits
  under it. All 25 incorrect calls are that, on HapMap individuals typed on one panel only and so
  carrying 35% call rates.

  A guard refusing presence below the call-rate floor was written and reverted: it breaks the case
  the method exists for, Zuccaro embryo A8, a true father-offspring pair at a 53% call rate whose
  9.69% absence is higher than genuinely unrelated pairs at 5.1-5.6%. The second axis does not
  separate them either, since a real biparental embryo sits on the same side as an unrelated
  adult. The margin is printed beside every call for this reason; `audit/FORMATS.txt` sets out the
  evidence in full.

---

## 2.2.3 "Kinetochore"

### Fixed

- **The browser could not read AB-space genotypes at all.** The parser recognised only Axiom's
  numeric codes 0/1/2/-1, so a file spelling its calls `AA`, `AB`, `BB` (which is what most
  exports write) came back as 100% no-call, was excluded on its call rate, and said nothing about
  why. The file was fine; only the dialect was unknown. AB space, `BA`, and the usual no-call
  tokens (`NC`, `--`, `---`, `?`, `.`) are now read.
- **Nucleotide genotypes were silently swallowed rather than refused.** A file writing `AG` also
  read as no-call with no explanation. Which nucleotide is allele A is a per-marker convention
  that has to be resolved by pooling across every sample in a run, which a page reading one file
  at a time cannot do, so these are now refused explicitly on a new **genotype format** gate that
  names the dialect and points at the command line, which does pool.
- The documentation claimed the browser accepted nucleotide pairs. It did not, and now says so.

  Missed by the accuracy audit because all 27 of its arrays are Axiom numeric exports: the audit
  covered the statistics thoroughly and the ingestion layer through exactly one path.

---

## 2.2.2 "Kinetochore"

### Fixed

- **The terms did not contain the promise the rest of the project cites them for.** Five modules
  and the Syngamy documentation tell a reader that "the terms promise nothing about a family is
  submitted or retained". The terms said no such thing, and section 4 said the opposite: "the
  tool takes a variant identifier and nothing else". That has been false since 1.5.0, when the
  carrier genotype loader arrived, and 2.0 widened it from one carrier's VCF to a family's
  arrays. There is now a section 5 that makes the promise in full: files are read in the browser,
  no endpoint accepts a genotype, the report is typeset locally for the same reason, and the
  reader is told how to confirm it in their own network panel. Two of its sentences are pinned by
  `tests/test_terms.py` so a rewrite cannot drop them again.
- **The terms said the tool "cannot determine which parental allele an embryo inherited."** That
  was written for 1.x and Syngamy does exactly that. Section 1 now describes both halves and
  draws the line the docs draw: which parent contributed is reported, which of that parent's two
  chromosomes came through is not.

### Changed

- The one-line description everywhere it appears (meta description, landing page, README) now
  names both halves: marker panels before an experiment, parent of origin after one.
- Terms section 6 names the bundled example arrays as public GEO data served under NCBI's terms.

---

## 2.2.1 "Kinetochore"

A self-audit of the 2.0 surface, going after what had been deferred, asserted without a check, or
left matching a backend that was itself wrong. Five defects, each with a check that fails if it
returns. The accuracy audit re-ran unchanged: 22 correct, 4 refused, 0 incorrect, no case moved.

### Fixed

- **The chrX exemption was inferred from the absent X itself, not measured.** A male offspring has
  no paternal X, so that absence is exempted rather than reported as a loss. The browser decided
  "he sent a Y" from the chrX rate alone, which is circular: on a sample calling no chrY at all it
  exempted a genuine paternal X deletion as ordinary sex determination and reported
  `Y_bearing sperm` on the strength of a chromosome the file does not show. A silent false
  negative on exactly the event this tool exists to detect. Now gated on a chrY measurement, as
  `origin.py` already did; where the X is absent and no Y is called, the loss is reported and no
  sperm type is claimed.
- **The per-locus test used a lower bound as if it were the rate.** The Kothiyal floor is
  explicitly a lower bound on the spurious-violation rate, and the browser left `q` there for
  every sample. A lower `q` shrinks the required run, so the test over-called: at a 5% spurious
  rate it demanded 2 markers where 4 are needed, and at 30% it demanded 2 where 8 are. It now
  fits `q` from the sample's own genome-wide absence rate, which measures exactly that quantity,
  and falls back to the floor only where the paternal genome is absent and the rate would not
  mean that.
- **`r_min` could be 1, making a single marker a significant run.** Below n = 3 the threshold came
  back as 1, so one absent marker cleared it at p = 0.0063 on the strength of being the only
  marker in the window. Contiguity is the entire discriminator and a run of one has none, so the
  threshold is now never below 2, in both implementations.
- **The locus box accepted `chr0` and `chr23` through `chr99`**, which parsed and then matched no
  marker. Restricted to 1-22, X and Y.
- **An unresolved pair discarded the parent it had resolved.** With one parent confirmed and the
  other in the uncalled band, the class must stay unclear, but the note said only "at least one
  parent is unresolved" and dropped a contribution that had been measured with margin. It now
  names which parent is settled and which way.

### Changed

- A self-check fixture asserted the old chrX behaviour: it built a sample with an absent paternal
  X and no chrY and expected the exemption to fire. The fixture now carries the chrY it was
  implicitly claiming.

---

## 2.2.0 "Kinetochore"

### Added

- **An accuracy audit against 27 public arrays**, in `audit/`: the harness, the record as a text
  file, and a report PDF for each of the 26 scored cases. The data is GEO GSE148488, where
  Zuccaro et al. separated the two pronuclei of a fertilised zygote by micromanipulation and
  arrayed each alone, so the answer exists physically before any statistic is applied. Result:
  22 correct, 4 refused, 0 incorrect, and 22 of 23 correct on samples passing every quality
  gate. The egg-donor identification matrix resolved 7 of 7 maternal pronuclei to exactly one of
  four donors, with the runner-up 10 to 18 times further away. The harness drives the same
  modules the browser runs.

### Fixed

- **Zygosity was asserted from heterozygous calls the tool had already declared untrustworthy.**
  Below a 60% call rate erroneous heterozygous calls are common, which is why the ingestion
  gates exclude there and the het-to-hom gate prints "SUSPENDED"; the classifier then read the
  heterozygous BAF band anyway. On three isolated paternal pronuclei at 53.8%, 55.6% and 59.1%
  call rate, each haploid and therefore homozygous by construction, the spurious band of 18-27%
  pushed zygosity to "diploid" and each was reported **biparental**. Zygosity is now withheld
  below that floor in both `origin.py` and `web/src/parentage.ts`, and the class falls to unclear
  with the reason stated. Absence is unaffected and still called, since it is Mendelian: on the
  paternal axis all three were already right, at 0.44x, 0.49x and 0.45x of their ceilings. Found
  by the audit above, which is what it was for.

---

## 2.1.1 "Kinetochore"

### Added

- The report carries the per-locus deletion test when one has been run: the locus, the declared
  event size, and per sample a row per window with the L3 marker count, how many of those the
  sample was called at, total absences, longest run, r_min, p, the maternal mirror run and the
  window's resolution floor, then each window's own note. Methods says the test ran and over
  which windows, since it is written from the run rather than from a template.

---

## 2.1.0 "Kinetochore"

### Added

- **The per-locus deletion test runs in the browser**, as a box under the results taking a
  variant position. Each sample is re-read, one chromosome of it, and scored marker by marker;
  the statistic is the longest run of consecutive paternal absences against the longest run
  independent genotyping error would produce at the same marker count. Three windows, 25 kb,
  10 Mb and the whole chromosome. An optional event size turns an absent run into an explicit
  "below resolution" rather than letting it read as no event.

  It requires the oocyte donor and refuses without her, for the reason the command line refuses:
  absence is Mendelian and needs nothing from her, but presence is an identity claim and needs
  her homozygous for the other allele. Without that nothing scores as present, nothing breaks a
  run, and the statistic has no null.

  The sample is re-read rather than retained, because its genotypes were streamed and discarded
  to keep memory flat.
- Its own documentation section, and the marks linking to the source and the author now appear
  on the Syngamy documentation as they do on the panel documentation.

### Fixed

- **`scoreMarker` scored paternal presence without consulting the mother**, the same defect
  `origin.score_paternal` was fixed for and documents at length. At a paternal deletion the
  embryo is hemizygous for the maternal allele, so wherever a heterozygous mother transmitted
  the allele the father also carries, the call still contains his allele and read as "present".
  That breaks the run at roughly half of all mother-heterozygous markers. The browser statistic
  was unreachable from the UI until now, so nothing shipped a wrong answer, but it would have
  the moment the test was exposed.
- The role control and the stat line shared one row on a 318px chip, so "female" ran off the
  edge and "ambiguous" further still. They stack.
- The two links under the search box had no separator.

---

## 2.0.1 "Kinetochore"

### Fixed

- **The landing page had no route to Syngamy.** The header carries the only link to it and
  the landing page hides the header, so the front page could not reach the other half of the
  tool at all. The hero now links to both halves.
- **The Syngamy documentation route rendered with no site header**, because it fell through
  the `atHome` test and was treated as the landing page.
- **Syngamy was unusable on a phone.** The chip is sized for two-up on a desktop and at 375px
  was wider than the drop zone holding it, so chips spilled past the dashed border and clipped
  their own right-hand column. They now fill the width they have, and the role control and the
  stat line stack rather than fighting for one row.
- **Every table in the Syngamy detail view overflowed its card**, since none had a scroll box.
  All 21 of them now scroll inside their own width, the way the panel documentation's tables
  already did.
- **The footer squeezed the disclaimer into a one-word column.** It and the version and links
  sat at either end of one nowrap row, and the links cannot give way, so at 375px the
  disclaimer was left about 100px. They stack below 700px.
- **The header wrapped to three lines at 375px**, leaving the wordmark, the nav and the status
  badge on separate rows. "Documentation" shortens to "Docs" below 700px, which fits the
  wordmark and both links on one line.

---

## 2.0.0 "Kinetochore"

The structure that couples a chromosome to the spindle and pulls it to a pole.

1.x builds a marker panel before an experiment. 2.0 reads the experiment afterwards: given a
sperm donor's array and a sample's, it reports which parental genome is present and on which
chromosomes. Cas9 cleavage in a human embryo frequently removes the cut chromosome rather than
repairing it, and a wild-type read at the variant site cannot tell a correction from a loss, so
the question is answered away from the cut site instead.

Research use only. Not a clinical diagnostic.

### Added

- **Syngamy**, at `#/syngamy`. Drop array exports, label one the sperm donor, run. Each sample
  is classified androgenetic, gynogenetic, biparental or unclear, per chromosome as well as
  genome-wide. Files are read in the browser and there is no endpoint to send them to.
- **Three measurements, each against a reference derived from the data in front of it.**
  Paternal absence against the rate that sample's own noise can produce, taken as its no-call
  rate times its heterozygous fraction; alleles the donor lacks against half his heterozygosity,
  which is what a second parent contributes; zygosity from the fraction of B-allele frequencies
  in the heterozygous band. No population constant appears anywhere in the calculation.
- **Sperm type from the chrX rate, not chrY.** An X-bearing sperm delivering a complete paternal
  genome leaves no Y, so a chrY test reads it identically to no paternal contribution at all.
  On one four-sample set, three of four had no chrY and the SNP measurement separated them by 15
  to 40-fold. The chrX exemption for a Y-bearing sample is paternal only: a mother transmits an
  X to a child of either sex, so an absent maternal X is a real finding.
- **An oocyte donor array is accepted alongside the sperm donor.** Each sample is tallied
  against both in one pass and classified from the pair. That measures the maternal side instead
  of inferring it, which separates a sample lacking a paternal contribution from one belonging
  to `neither_parent`. The two declared parents are also compared against each other, since two
  arrays of one person pass both tests and yield a confident biparental call.
- **An uncalled band between the noise bound and three times it.** A noisy diploid sample can
  reach the unrelated range against its own parent, so that region is left uncalled with the
  reason stated rather than guessed. The other parent's array measures dropout directly and
  settles it.
- **Six quality gates on every file**, reported and never applied silently: call rate against
  the only published threshold measured on amplified material, suspension of the het-to-hom
  asymmetry below that threshold, genome-wide LOH, an upper bound on heterozygosity that a
  diploid genome cannot exceed, detection of inverted numeric genotype coding, and a sex call
  from the chrX to autosome heterozygosity ratio.
- **Assembly detection from marker positions** against the UCSC chromInfo and gap tables. No
  liftOver is performed and no chain file is shipped: those carry a non-commercial field-of-use
  restriction Apache 2.0 cannot sublicense. A mismatch is reported, and the steps that depend on
  coordinates refuse rather than proceed.
- **A citable report**, typeset in the browser so producing it needs no upload. Per sample: the
  class, every measured rate with the reference it was compared against, a full per-chromosome
  table per parent, the quality read, all six gates, findings and limits. Then Methods written
  from the run, why no confidence percentage is reported, every constant with its provenance,
  and each input file with its SHA-256.
- **Five public example arrays load with one click**, from GEO GSE148488. Every eighth marker,
  no value altered, so the calls are the ones the full 825,657-marker files give.
- **Syngamy documentation** at `#/syngamy-docs`, cross-linked with the panel documentation in
  both directions. Twenty-five sections from the biology through the method, the validation
  record, scope and limits.
- **Backend beyond the browser**: a per-locus deletion test with a run-length statistic, a
  bidirectional cross-check that a real paternal deletion cannot produce maternal-absence calls,
  a sibling haplotype scaffold whose confidence saturates on the genetic map rather than on
  marker count, structural-variant VCF corroboration, and readers for VCF, Illumina FinalReport,
  HapMap raw and PLINK.

### Notes on what it refuses to assume

- **No confidence percentage.** The per-sample likelihood ratio runs past 10^10000, which is
  not a probability any reader should be handed. The honest figure is the method's empirical
  accuracy, 9 of 9 correct on pairs of known relationship, whose 95% lower bound is roughly 72%.
  About 300 consecutive correct calls would be needed to claim 99%. The margin is reported
  instead: the observed rate, the reference, and the ratio between them.
- **The per-locus test refuses to run without the mother.** Paternal presence cannot be
  established at any single marker without someone who could not have supplied the allele. The
  informative set holds absences only, nothing can break a run, and the statistic has no null to
  be significant against. Dropout cannot be fitted either. In that mode a normal chromosome 20
  produced a run of 3 across 35 Mb at p = 2.5e-07, so it is refused rather than reported. Parent
  of origin, sperm type and segmental loss need no mother and are unaffected.
- **An "unrelated" mismatch rate is not a constant.** Measured across more than fifty pairs it
  ranged from 6.8% to 50.3%, and the populations overlap: one embryo scores 9.69% against its
  own father while genuinely unrelated pairs score 5.1% to 5.6%. No threshold separates them,
  which is why the reference is derived per sample.
- **A run is split where markers are too far apart.** Consecutive absent markers separated by
  more than ten times the local informative spacing are not one run: adjacency in the
  informative subsequence is not adjacency on the chromosome. Whole-chromosome loss is keyed to
  every informative marker being absent, not to the longest run, since marker deserts fragment
  runs.
- **Segment rates are anchored to the calibrated bound**, not estimated from the distribution of
  observed window rates. Percentile estimation finds two populations in a uniform genome: it
  carved a sample present everywhere at 0.16% into 28 "absent" segments, and a gynogenetic
  sample into 720.
- **Nucleotide-to-AB harmonisation pools across every file in a run**, never per file, or two
  files can be assigned opposite conventions at the same marker.
- **A no-call is excluded, not counted as evidence** in either direction. The heterozygous BAF
  band is counted before that exclusion, because a marker whose genotype failed still has an
  intensity reading and a dropped heterozygote sits mid-band.

### Fixed

- **Presence was scored without consulting the mother.** At a paternal deletion the embryo is
  hemizygous-maternal, so wherever a heterozygous mother transmitted the same allele the marker
  read as present. This broke runs at roughly half of maternal heterozygous markers and reported
  a chrX loss of 4,324 markers as a run of 21.
- **Markers that could not speak were folded in as presence** rather than excluded, which broke
  runs and inflated the marker count at the same time.
- **The segment reported was the longest anywhere on the chromosome**, not the one at the
  variant, and counted scattered markers. A normal chromosome 3 was reported at 7,499 markers
  and 359 standard deviations.
- **A runner re-derived significance downstream of the gates**, bypassing the no-mother refusal
  and reporting paternal loss on three samples whose paternal genome was present at 0.2%.
- **The chrX probe offset was applied when deriving the compression factor but not when
  interpreting chrX**, so a male's single X read as two maternal copies.
- **`--product` defaulted to a named array**, applying one platform's chrX offset to another's
  data and giving 0.456 against a measured 0.59. It defaults to unspecified.
- **A wide multi-sample genotype file was read as its first sample only**, dropping the rest
  silently.
- **The column alias resolver did not strip hyphens**, so `Allele1 - Forward` missed its alias,
  the tab split failed, and parsing fell through to whitespace.
- **Findings were listed as limitations** in the report's Methods. Limits are now held
  separately from notes.
- **Assembly detection ran only inside the scaffold branch**, so a parentage-only run reported
  "undetermined" for data proven GRCh37.
- **The browser and Python disagreed on the BAF band.** The browser returned early on a no-call
  before counting it, giving 0.92% against Python's 1.27% on the same file and shifting the
  noise ceiling with it.
- **The Kothiyal 2019 reference named the wrong journal.** It is Journal of Computational
  Biology 26:405-419, not BMC Genomics.

---

## 1.5.1 "Cohesin"

### Changed

- The carrier's genotype file can be chosen in Manual input, alongside the query, instead of
  only after the panel is built. Only the file reference is taken there: nothing is read
  until the build lands and there is a window to filter it against, and it is applied to the
  results without a second action.

---

## 1.5.0 "Cohesin"

The ring complex holding sister chromatids together, without which crossovers could not be
resolved correctly.

### Added

- **Load the carrier's own genotypes.** Every figure this panel ranks on is a population
  prior, and the lab protocol's first two steps are to genotype the carrier and drop the
  markers where that person turns out to be homozygous. Given their VCF or SNP-array export,
  the panel now does that step: each marker is reported as heterozygous, homozygous, no-call
  or not in the file, the shortlist can be filtered to the markers that are genuinely
  informative, and the both-sides coverage count is recomputed on a real person instead of an
  average.

  **The file never leaves the browser.** There is no endpoint that receives it. A carrier's
  sequencing file is the most identifying artefact in this workflow, and the terms promise
  nothing about a family is submitted or retained, so it is parsed in the page and forgotten
  when the panel is cleared or rebuilt. A whole-genome VCF is streamed and discarded down to
  the panel's window as it reads, so it never has to fit in memory.

- **A documentation chapter on choosing between SNP array, WGS and PCR**, and on what the
  carrier's data does and does not settle. The short version: sequencing the carrier tells
  you which markers are informative and finds rare ones no chip carries, but it does not give
  you phase. Short reads span hundreds of bases and these markers sit tens of kilobases from
  the variant, so which marker allele rides on the pathogenic chromosome still comes from an
  informative relative, from reads long enough to span the distance, or from typing gametes.

### Notes on what it refuses to assume

- **Not in the file is kept separate from homozygous reference.** A variants-only VCF omits
  every site where the sample matches the reference, so absence usually means homozygous and
  in an uncalled region means nothing was measured. Only an all-sites or gVCF file
  distinguishes them, so absent markers are left uncounted rather than assumed either way.
- **A file on another assembly is detected rather than silently mis-joined.** Markers are
  matched by rsID first, because an rsID survives an assembly difference and a coordinate
  does not. If the rsID-matched sites systematically disagree about position, the page says
  the file looks like a different build and reports the offset.
- **Heterozygosity is strand-invariant**, which is what makes array exports safe to read
  here: a file reported on the opposite strand turns A/G into T/C and both are still one
  allele of each. The A/T and C/G ambiguity that plagues array merging cannot turn a
  heterozygote into a homozygote.
- Loaded genotypes are cleared on a rebuild. They were filtered to the previous window as
  they streamed, so against a wider one every new marker would read as "not in the file" when
  the file may well carry it.

---

## 1.4.1 "Tetrad"

### Changed

- The genome check moved to the top of the primer dialog, above the settings grid: it is the
  one control in there anyone acts on, and the knobs below it are mostly provenance.
- Starting a check now scrolls the page back to the build log and opens it, from either
  button. The log sits above the table, so a reader who started the run from a marker row was
  being shown progress somewhere they were not looking.

---

## 1.4.0 "Tetrad"

The four chromatids of a paired chromosome, the unit crossover acts on.

Responds to an independent scientific audit of the methodology. The audit found no errors in
the statistics or genetics that is implemented; every change here closes a gap between what
the method assumes and the inputs it silently accepted, or improves a displayed figure.

### Added

- **mtDNA variants are refused at resolve time.** Mitochondrial DNA is maternally inherited,
  does not recombine, and is often heteroplasmic, so "which parental chromosome an embryo
  inherited" is undefined and flanking-SNP linkage does not apply. A chrM variant used to
  resolve like any point variant and hand back a thin panel that looked valid; it now returns
  a clear statement that the method does not apply.
- **A "cases this tool does not handle, or cannot detect" section** in Scope and limits:
  de novo variants, uniparental disomy, mosaicism, consanguinity, mtDNA and repeat expansions,
  each with the consequence for a panel. The tool never meets the family, so most of these it
  cannot detect and names as the reader's to rule out.

### Fixed

- **gnomAD exome frequencies were fetched and then dropped.** The single-variant query asked
  for both the genome and exome callsets but read only the 76k genomes. A coding pathogenic
  variant, which is most of this tool's input, carries its frequency in the 730k exomes and
  can be sparse or absent from the genomes, so the rarity card could read blank while a good
  exome answer sat unused. The verdict and the headline frequency now take whichever callset
  observed more chromosomes at the site, and both callsets are shown on the card and in every
  export. The LD-usable verdict is unchanged: it remains gated on the 1000 Genomes count.

### Changed

- The primer field reference notes that the 69 C Tm default is deliberately stringent, higher
  than routine genotyping, and can be lowered toward 60 C for a standard single-anneal assay.
- The star's 1 Mb clause is explained as inert at the default window (every candidate is
  already well inside 1 Mb) and binding only if the window is widened; ESHRE's 2 Mb
  "acceptable but not advisable" allowance is noted for that case.

---

## 1.3.4 "Diakinesis"

### Added

- A dismissable nudge at the top of the candidate list recommending a genome check on the
  primer pairs. Its button reopens the build log and streams the verification into it.
- A download button on the build log that exports it as a .txt, with a footer line carrying
  the release, job, instance URL, timestamp and data versions.

---

## 1.3.3 "Diakinesis"

### Fixed

- **Free-text descriptions never resolved.** The intent prompt forbade the model to recall
  an rsID, so "the sickle cell mutation, in Africans" returned no variant at all rather than
  rs334. It now names the standard identifier for a described variant, while still never
  emitting a coordinate; the identifier is confirmed by live lookup as before.

---

## 1.3.2 "Diakinesis"

Terms of use, brought up to what the app actually does. No behaviour changed.

### Changed

- **The terms disclose the two things that leave the server carrying your input**, which they
  did not. Section 5 was called "Third-party data" and described only what is retrieved:
  - **Free text with no identifier in it is sent verbatim to Anthropic's API**, to be read by
    a small model. Text containing an rsID, HGVS or a ClinVar accession is read here by a
    regular expression and reaches no model at all. The distinction is the whole privacy
    story of that box, the terms already asked readers to keep identifying information out of
    it, and they never said why.
  - **Primer sequences are sent to UCSC** when the check is asked for. They come from the
    reference genome rather than any sample, and nothing else from the query goes with them.
- **Primers are in the terms at all now.** Section 1 described a tool that proposes markers,
  which stopped being the whole of it in 1.3.0. A primer pair is a candidate in the same
  sense a marker is: nothing here has run a PCR, a reference is not a patient's genome, and a
  private variant under a primer site causes exactly the dropout the design cannot see.
- **Section 6 no longer lets "no tracking" imply "nothing leaves".** They are different
  claims and only the first was true. It says which is which, and that browser history stays
  in the browser.
- **Section 7 states the one dependency that is not Apache 2.0.** primer3-py is GPLv2, which
  is why it is optional and absent from the default image. Redistributing an image built with
  it switched on makes the combined work GPLv2. Previously the terms said "redistribute,
  including commercially" with no qualification.
- **Section 4 says whose UCSC quota the check spends.** It is the operator's key answering for
  UCSC's published limit, which is why it is rate limited per client.

### Added

- A check that fails when the app reaches a host the terms do not name, and when the terms
  stop saying a load-bearing thing ("not a clinical diagnostic", "candidate", "wet-lab",
  "GPLv2"). Prose drifts from code silently and in one direction: someone adds an outbound
  call, every test passes because the call works, and the terms keep saying it does not
  happen. It reads the rendered prose with the hrefs stripped, because the first version of
  it passed a gutted disclosure on the strength of a leftover URL.

---

## 1.3.1 "Diakinesis"

A patch, so it keeps 1.3.0's name.

### Added

- **The primer design is now reachable from Manual input**, which is where it was always
  meant to be. Pick which markers get a pair, and set every constraint they are designed
  under: the melting temperatures, the lengths, the composition, the product window, the
  reaction conditions the Tm is only meaningful beside, and the mask. The form seeds from the
  server's own numbers, so what is on screen is what the build is asked for.
- **A checkbox to check every pair against the genome as part of the build**, for anyone who
  would rather wait once than build and then press a second button. It states the cost beside
  itself: UCSC allows one query every 15 seconds, so it adds about 15 s per designed pair
  while the panel alone takes 20 to 60 s. The build log names each verdict as it lands, so a
  long run is not a blank wait, and it is off unless ticked, every time.

### Fixed

- **The Manual input primer form has never rendered for anyone.** It draws only against a
  server that states its defaults, which is right: the numbers must come from the engine that
  will use them rather than a copy in the browser. `/api/health` never sent them. So the
  section was gated on a field that did not exist, the flag beside it said primers were
  enabled, and the form was simply absent with nothing anywhere reporting a problem.
- **The build log claimed no pair had been checked, in builds that then checked them.** It
  said "none has been checked against the genome by this build", which was true when the
  design emitted it and false three lines later once the bundled check ran in the same job,
  about the same pairs, into the same console. It says "not yet" now, which is true on both
  paths.
- **A bundled check held a build slot for the whole of its wait**, found by watching the live
  site refuse an ordinary build while two ticked boxes sat waiting on UCSC. The slot bounds
  BUILDS, as its `MAX_CONCURRENT_BUILDS` name says, and the default is 2: two people ticking
  the box therefore blocked panel builds for everyone, for minutes, over work that had
  finished. The slot goes back when the build ends now. Verification stays bounded by the
  per-client budget and by the process-wide gate, which is what was keeping it polite anyway.
- **`npx tsc --noEmit` type-checks nothing, and the README told you to run it.** `tsconfig.json`
  is a solution file with `"files": []` and two references, so bare tsc has no inputs and
  exits 0 over a codebase that does not compile: only `tsc -b` follows the references. Proven
  rather than reasoned: a deliberate type error exits 0 under `--noEmit` and 2 under `-b`.
  Nothing shipped broken, because `npm run build` runs `tsc -b` and was in the same gate, but
  the line above it was pure reassurance. The README now documents the command that checks.

### Security

- **The bundled check spends the verification budget, not the build budget.** Both routes to
  UCSC reach one published daily quota, and the budgets differ: 20 builds a client per window
  against 4 verification runs. Charged only to the build budget, the checkbox would have been
  a five-fold rate-limit bypass on someone else's server. It is charged to the same key the
  button spends, and a test fails if that stops being true.

---

## 1.3.0 "Diakinesis"

The final condensation of prophase I, chiasmata still holding the homologues.

### Added

- **Primer design for the markers that meet the flanking criteria.** Each one gets a
  candidate FWD/REV pair for genotyping it by PCR, designed by primer3 against a reference
  template fetched around the marker, and folded into the PDF, CSV, XLSX and JSON. Defaults
  are 20 to 35 bases, GC 40 to 60%, Tm 69 C, product under 600 bp, GRCh38. Every field is
  settable, from the panel's own primer box or through the API, and the settings a panel was
  built under travel with it as provenance.
- **Common variants are masked out of both primer sites.** This is the part that matters. A
  primer sitting on a common SNP fails to bind in exactly the carriers who have it, their
  allele goes unamplified, and a heterozygote is read as a homozygote: allele dropout, which
  is silent and yields a genotype that looks clean and is wrong. The pool of markers is also
  the pool of hazards, so every gnomAD variant at or above the mask floor is excluded from
  under both primers, and the marker itself sits in the product under neither of them.
- **Optional verification against the whole genome**, through UCSC In-Silico PCR, behind a
  button and never part of a build: UCSC publishes one request every 15 seconds, so a public
  URL that verified on its own would spend the owner's quota on visitors who never looked at
  the result. It needs a UCSC API key (`deploy/README-deploy.md` says where to get one) and
  reports itself unavailable without one rather than offering a button that cannot run.
- **A primers chapter in the documentation**: every field with its bounds and what it
  constrains, what each warning means, what a clean in-silico result is and is not worth, and
  the steps to obtain a key. The field table is generated from the form's own field list, so
  a knob that reaches the form and not the docs fails the typecheck.

### Fixed

- **A verified pair kept the warning saying it had never been verified.** The verdict was
  written onto the pair as a bare state code, so a pair UCSC had called dangerous still
  carried "NOT CHECKED AGAINST THE GENOME" on the same row, and the reader was being asked to
  trust exactly one of two statements the same document made. The finding itself, naming the
  loci and their positions, reached only the build log: never the table, never the PDF. The
  verdict's own words are welded onto the pair now, and the caveat with them.
- **The check asked UCSC a narrower question than UCSC asks itself, and reported the answer
  as genome-wide.** Max product size went out at 1000 bp against hgPcr's own default of 4000.
  Measured against the live endpoint with a pair known to give one 549 bp product: at 400 the
  product is not reported at all. So the field bounds the search rather than filtering its
  result, and a pair whose second locus amplified between 1001 and 4000 bp came back holding
  one product, classified clean, and printed VERIFIED CLEAN (in silico) on a filed PDF. That
  is the multi-locus pass this lane exists to prevent, reached without a single component
  behaving incorrectly. It cut the other way too, since a design may ask for a 3000 bp
  product: that product could not be reported, and its absence classified as "found no
  product, do not order", which was our own request accusing a good pair. The question is
  UCSC's default now, the design has a server-side ceiling below it, and a check fails if
  either moves.
- **A page listing two loci could come back holding one.** The parser decided a line was a
  FASTA header before stripping the HTML around it, so a header whose ">" UCSC had wrapped or
  escaped was skipped as quietly as a sequence line, without being marked unreadable. The
  remaining product then classified as a clean single band. Tags come off and entities decode
  before that test now, so the test and the regex read the same text.
- **A UCSC timeout was rendered as a UCSC finding.** The page had no name for the state that
  means "asked, and the answer could not be read", so a timeout or a spent quota drew a red
  DANGER badge and a banner reading "In-silico PCR contradicts N primer pairs in this panel",
  over pairs UCSC had never answered about. The PDF from the same job id said NOT VERIFIED
  for all of them: one job, two documents, and two different instructions. Not verified is
  now neither dangerous nor clean, which are separate questions and were fixed together, as
  answering only the first renders a quota stop green.
- **The daily verdict on alt scaffolds overclaimed.** A hit on chr6 and one on a chr6 alt
  haplotype are usually one locus reported twice, and the note asserted flatly that the pair
  amplified more than one locus and must be redesigned. It says products rather than loci
  now, and names the ambiguity where alt or fix scaffolds are among the hits. The state stays
  DANGER: hgPcr cannot separate a redundant alt copy from a real second locus on that
  haplotype, and guessing toward clean is this tool's worst direction to guess in.
- **A UCSC key in `.env` never reached the container.** Compose reads that file for variable
  substitution and passes nothing it was not asked to, and the key was not named in the
  environment block. The key could be correctly generated, correctly stored, and the feature
  would still report itself unavailable, with no error anywhere: every layer behaving exactly
  as written. A test now fails if any key-shaped variable the app reads is not forwarded.
- **The JSON export shipped the shortlist twice in two different shapes.** The file writes it
  once inside `candidates` and again whole under `recommended`, and only the first was given
  its primers and its ancestry column, so a reader who took the shortlist rather than
  filtering the candidates got the lesser copy of the same marker.

### Changed

- **Every repeated block on the panel is one sentence and a link now.** Each warning carries
  a short form and a long one, written beside each other in the engine so they cannot drift.
  The table takes the short one; the exports keep the full wording, because a filed page
  cannot follow a link. The not-checked warning goes from 242 characters to 67, the mask note
  from 244 to 71, and the primer form's six paragraphs of constraint move to the docs.
- **The primer box is collapsed behind a thin line.** Four lines of detail under every marker
  is a table nobody reads. What collapsing never does is hide a finding: a dangerous pair and
  a failed design open themselves, the verdict sits on the summary line either way, and the
  panel-level alert lists every dangerous pair regardless of what is open.
- **The star's key is a key again.** It said what the criteria were, next to every star,
  beside a hover that already said it; it names the claim now and links to the chapter.
- Documentation section numbers derive from the section list, the way citation numbers always
  have. Inserting a chapter used to renumber eight headings and strand every cross-reference
  that named one.
- primer3-py stays an optional dependency and is not in `requirements.txt`: it is GPLv2 and
  this repo is Apache 2.0. Absent, panels build exactly as before and simply carry no
  primers. Nothing from kent/isPcr is vendored; verification calls UCSC's hosted service.

### Known limitations

- Verification is bounded at 4000 bp, which is UCSC's own bound and not an exhaustive search:
  a second locus amplifying wider than that is still invisible to it.
- A clean in-silico result is not a wet-lab validation. It does not model cycling conditions,
  and it cannot see a carrier's private variants under a primer site, which cause dropout
  exactly where the reference cannot show it.

---

## 1.2.0 "Zygotene"

The substage where homologues find each other and begin to pair.

### Added

- **Local query history.** Click the search box and your previous queries drop down, each
  with its candidate count and an x to forget it, plus Clear all. It lives in your browser
  and goes nowhere: no account, no server, nothing about anyone leaves the page. Storage
  that is full, disabled, or holding another version's garbage degrades to an empty list
  rather than taking the search box down.
- **A star on markers that meet ESHRE's flanking criteria**, in the table and in all four
  exports. What it means, exactly: within 1 Mb of the variant, no recombination hotspot in
  between on an assessed map, and no position disagreement between gnomAD and Ensembl. It
  is a structural check, not a ranking, and not a claim about any carrier's genotype.

### Why the star is a predicate and not a top-three

**There is no convention for a "top 3".** ESHRE's PGT-M recommendations (doi:
10.1093/hropen/hoaa018) do give real numbers, but a different shape: *at least three SNPs
proximal and three SNPs distal*, within 1 Mb of the variant, avoiding known hotspots. That
is six, per side, as a minimum count, not a ranking. ESHRE's own informativity rank is a
function of the couple's actual genotypes, which this tool structurally cannot have: it
proposes candidates and has no genotypes (R3), and 2pq is a population prior, not a
genotype (R4). So "strongest" in the only sense the convention defines is not computable
here, and claiming it would be an invented recommendation printed on a filed PDF.

**Starring the top 3 by the existing rank would have been actively harmful.** On the
reference ABCC8 panel, the three top-ranked markers are all on the same side and all three
have a recombination hotspot between them and the variant. Starring them would endorse
exactly the markers the tool's own coverage flag warns about, and violate the both-sides
rule on the same page that states it.

**So the star is a predicate, and it is not capped.** Every marker meeting the criteria
gets one; the count per side is reported against ESHRE's minimum of three. A cap would
force an ordering, and no source gives an exchange rate between heterozygosity and
distance: on the reference panel, capping at three would star a marker 24 kb away over one
125 bp away on a 0.01 difference in a population prior. The five unstarred qualifiers are
not worse than the three starred ones, and a star saying so would be a fabrication.

The label says "meets ESHRE's structural criteria". It never says strongest, best, or
recommended.

### Fixed

- **The history dropdown could submit a variant you never named.** Highlight a row, type a
  character that filters it out, press Enter, and the panel built for whichever row had
  slid into that index: a plausible wrong answer, produced silently. The selection index is
  a reference into a list that re-filters as you type, and resetting it in an effect runs
  after paint, which is too late for the keypress that follows. It resets in the same
  handler that changes the list now.
- **The arrow keys did nothing.** The input's own key handler and the combobox's collided,
  and the result was neither: navigation silently never ran. All keys are handled in one
  place now.
- **The export contradicted itself on 349 rows.** The criteria are evaluated over the
  shortlist, and the column is written for every candidate, so ~1,200 markers nobody judged
  shipped a False verdict. Several were nearer the variant than the starred ones, and the
  printed note routes a reader looking for a fourth marker straight into them. The field is
  None where it was not assessed, and the column prints empty: False is an assertion,
  absence is not.
- Four documentation cross-references named the wrong section number after the previous
  release inserted a section. A check now derives them from the section list.

---

## 1.1.0 "Leptotene"

The beginning of prophase I, where chromosomes first condense into threads.

### Added

- **A build log you can watch.** A dropdown beside the progress bar streams what the engine
  is actually doing, one tagged line per event: `[FETCH]` a request going out, `[CACHE]` one
  answered from disk and how old that answer is, `[INFO]` a count, `[SKIP]` sites dropped
  and why, `[WARN]` something worth reading, `[DONE]` the summary. It survives the build
  finishing, which is when it is most useful, and a late subscriber replays the whole log
  rather than joining midway.
- **The monogram on the PDF and XLSX masthead**, rendered from `web/public/favicon.svg` at
  export time. Page 1 only.

### Fixed

- **A provider URL, with its query string, reached the browser.** A failed call raised an
  error built from the raw URL, and the job's error text is both shown to the user and
  appended to the build log. The NCBI api_key travels in that query string. It did not in
  fact leak, but only because the URL was truncated at 80 characters and the key happens to
  be appended last: two couplings nothing asserted, one reordered dict away from publishing
  the key. The error is now built from the same scrubbed label the log uses, and a check
  drives a real failing call and asserts the key is absent.
- **`NM_000518.5(HBB):c.20A>T, MAF at least 0.1` did not resolve.** The search box decided
  client-side whether text was an identifier, and its HGVS test was a substring search, so
  any text containing `:c.` was posted whole, modifiers included, as the variant. The
  predicate is deleted: everything goes to the one parser, which is the server's. This also
  fixes free text being switched off refusing `rs334 in Europeans`, which needs no model.

### Changed

- The monogram's geometry is checked across its three copies. `favicon.svg` feeds the tab
  icon, the PDF and the spreadsheet; `Mark.tsx` holds a copy because its colours are CSS
  variables and the favicon's must be literal. Changing one used to leave the other alone,
  silently, with every gate green. The colours are still allowed to differ; the geometry is
  not, and a check says so.
- The log tag set is likewise pinned across Python and TypeScript.

### Performance

**No speedup shipped, and the measurements say why.** A cold build is 6.8 s, about 70% of it
waiting on the network. The candidates worth trying were tried and rejected on evidence:

- **The fan-out is CPU-bound, not network-bound.** Against a warm cache, one worker takes
  1,027 ms and eight take 887 ms: eight times the workers buys 1.16x. `json.loads` is 40 ms
  per 3.7 MB chunk and does not release the GIL, so ~890 ms is a floor no worker count
  removes. Sixteen workers is slower than eight.
- **Bigger requests are not fewer costs.** 40 kb chunks (7 requests instead of 13) measured
  *slower* than 20 kb (1.35 s vs 1.07 s): the cost is bytes and parsing, not round trips.
  10 kb was far worse at 5.97 s.
- **Nothing unread is worth removing.** The region query reads every field it asks for.
  Populations are 68% of the payload and gnomAD cannot filter them server-side.
- `annotate` is linear, and gnomAD's own run-to-run variance on an identical request is 8x
  (1.07 s vs 8.67 s), which is the noise floor any future claim here has to clear.

---

## 1.0.0 "Synaptonemal"

The protein scaffold that zips paired homologues together along their length.

**First public release.** Open source under Apache 2.0. Versioning restarts at semver here:
the 1.x/2.x numbers below were pre-release build counters, not compatibility promises.

### Added

- **Free-text input.** Two paths, and the difference is not cosmetic. Name an identifier
  (rsID, HGVS, ClinVar accession) and a regex reads it: no model runs, and it costs
  nothing. Describe the variant in words and a model is asked what you meant, answering
  from its own knowledge.
- **The model cannot touch a coordinate.** The typed query it fills has no field for a
  chromosome, position, strand or allele, so the coordinate on every panel came from a live
  lookup regardless of how the variant was named. This is a property of the code rather
  than a promise, and it was attacked specifically: extra coordinate keys are ignored,
  coordinate-shaped identifiers are refused by an allow-list.
- **A gene cross-check.** Any gene symbol in your own text is compared against the gene of
  the record that actually resolved. Ask for "the ABCC8 splice mutation" and get a variant
  in HBB, and it refuses rather than warns. It reads the resolved record, never the model's
  claim about itself: a model wrong about the variant can be wrong about its gene in the
  same breath.
- **Model provenance in every export.** A panel whose variant a model chose says so, in the
  CSV, JSON, XLSX and on the PDF variant card, and it says the two things separately: the
  model chose which variant, and it did not supply the coordinate. Previously a panel built
  from prose was byte-identical to one typed by hand.
- **An intent cache**, so identical prose is not billed twice.
- Documentation of all of the above, including what it cannot do.
- The monogram: a geometric sans ring around the wordmark's own serif M, outlined from the
  Merriweather glyph rather than redrawn. It is the site icon and the corner mark.
- Rotating input examples cycling the accepted forms.

### Fixed

- **The search box accepted one character at a time.** A component declared inside the
  render body took a fresh identity every render, so React remounted the whole subtree on
  each keystroke and destroyed the input's focus.
- **The gene extractor could not read `C9orf72`.** HGNC's Cxorfy convention carries
  lowercase, which a capitals-only pattern reads straight past. The commonest genetic cause
  of ALS was invisible to the safeguard.
- `MB` was excluded as a unit, but it is also myoglobin. Units are now stripped before gene
  extraction, so `500MB` is a window and `MB` is a gene.
- Ordinary report jargon (NIPT, CVS, WES, MLPA and others) read as gene symbols and refused
  correct answers, after billing for them.
- Legitimate aliases (`SUR1` for ABCC8, `ND1` for MT-ND1) were refused with no way past it.

### Known limitations

A gene symbol you lowercase reads as prose, and the cross-check then stays silent exactly
as if you had named no gene. Capitalisation is what separates a symbol from an ordinary
word here, and relaxing that makes every English word a symbol. Documented rather than
papered over.

---

## 2.4 "Bivalent"

A pair of synapsed homologues, held together by the chiasmata between them.

### Fixed

- **Default ranking used a best-case-over-ancestries statistic.** With no ancestry selected
  (the default), the primary sort key was the maximum expected heterozygosity across the
  eight gnomAD populations. That is not a prior for any carrier: it is the order statistic
  E[max], upward-biased by construction (+0.09 absolute, +26% relative on a representative
  locus), and each marker's figure came from a different population, so the ranking assumed
  a different ancestry for every row. One marker held a core slot advertising 2pq = 0.4884,
  the African value; for a Northern European family the same marker is 0.1418, and for an
  East Asian family 0.0241. Ranking is now on the global 2pq. On the reference panel this
  changed 15 of 20 shortlisted markers, took the count of markers with 2pq < 0.10 from 2 to
  0, and improved the worst-case marker in all eight populations.
- **Every export declared a ranking basis the engine did not use.** Exports stated "global
  2pq prior" while the sort keyed on the max across populations. The engine now names the
  quantity that produced the order, and exports render that name verbatim rather than
  restating it, so the two cannot drift apart again.
- **The PDF still labelled flanks `tel`/`cen`.** The engine moved to `lower coord` /
  `higher coord` in 2.3, but the PDF recomputed the label from the sign of the distance.
  This is the artifact that gets printed and filed, and it was anatomically inverted for
  every gene on a q arm.
- **`rs334` (sickle cell) resolved to a haplotype record.** ClinVar's relevance ranking
  returns eight haplotypes ahead of the HbS allele, each pairing it with a second HBB
  variant. A haplotype record resolves cleanly by returning one constituent's position with
  the haplotype's own classification, so the canonical sickle cell rsID produced a panel
  labelled "other" instead of "Pathogenic". Records describing combinations of variants
  (haplotype, compound heterozygote, diplotype) are now recognised by object type and
  refused with an explanation.
- **The client-side ranking mirror diverged from the engine.** `rank.ts` still fell back to
  the max-across-populations statistic, so the table headed "Engine rank" was ordered on it
  for all candidates while the PDF reported a different basis. Screen and export now agree
  for every row.
- **Concurrent builds shared one fetch ledger.** The ledger records the age of the data and
  supplies `queried_utc`, which is the data date printed on a filed export. It was a module
  global: thread-safe, but not build-safe. Two builds in one process shared it, so an export
  could carry the other panel's data date. Now scoped per build.
- **A failed ClinVar efetch was diagnosed as a structural variant.** The failure was
  swallowed, and the empty alleles fell through to the copy-number guard, refusing a routine
  SNV with a message that contradicted itself: "is single nucleotide variant (...), which
  has no single reference and alternate allele". An efetch failure now reports as a failed
  lookup.
- **A position disagreement between sources produced no panel-level warning.** The
  cross-check runs after selection, so a marker gnomAD and Ensembl place differently was
  already shortlisted when the disagreement surfaced, and it appeared only in that marker's
  own cell. It now raises a coverage flag, which renders in the UI and in all four exports.
- **Panels reported the live server's Ensembl release, not their own.** One frozen panel
  could render two different release numbers as the server moved on beneath it. The release
  is captured at build time; when it is unknown the panel says so rather than borrowing the
  current value.
- **PDF printed an allele frequency at full float precision** (`0.012718820176763365`) four
  lines above its own banner rendering the same quantity as `1.27e-2`.

### Changed

- Module self-checks now run under `pytest`. They existed and were never executed: with the
  ranking defect reintroduced, the suite still reported 54 passed. It now fails.
- Both test factories (Python and TypeScript) defaulted the global and max-across-population
  heterozygosities to the same number, making the two quantities indistinguishable by
  construction. They now default apart.
- Tests: 49 to 69.

---

## 2.3 "Holliday"

The four-armed branched junction intermediate that resolves into a crossover.

### Fixed

- **Genetic distances beyond the end of a chromosome map were clamped and reported as
  measurements.** The bundled maps stop short of the telomeres (chr11 by ~11 kb), and
  positions past the last map point collapsed onto a single value, reporting cM = 0 and
  recombination fraction = 0 sourced as deCODE. A fabricated theta of zero does not merely
  mislead: it ranks as a perfect marker. Positions off the map are now extrapolated at the
  documented 1 cM/Mb fallback and flagged as approximate.
- **`chrX` was labelled sex-averaged and is not.** The bundled chrX reads 1.297 cM/Mb
  against 1.175 (chr7) and 1.160 (chr8). A genuinely sex-averaged X must sit well below the
  autosomes, since paternal meioses are a third of X transmissions and contribute no
  crossovers outside the pseudoautosomal regions. It is the female map: correct for a female
  carrier, and an overstatement for a male one. It now says which.
- **Hotspot detection was off by one on both bounds**, so a hotspot outside the queried span
  could be reported for it.
- **Coverage was blind to recombination.** Eight of twenty shortlisted markers on the
  reference panel have a recombination hotspot between them and the variant, and coverage
  reported no flags. Sides are now judged on markers clear of an intervening hotspot, with
  "not assessed" kept distinct from "clear": an unmapped chromosome can never reach the
  hotspot threshold, so a negative there means unmeasured, not safe.
- **`tel`/`cen` flank labels were anatomically inverted for every gene on a q arm** (roughly
  60% of the genome, including CFTR, BRCA2, SMN1, MECP2, FMR1, and every acrocentric, whose
  p arm carries no genes). No centromere table exists anywhere in the tool, so it was
  asserting an anatomical fact it never looked up. Sides are now named by coordinate.
- **gnomAD quality filters were never requested**, so 33 QC-failed sites in the reference
  window were offered as candidates. Artifacts have inflated heterozygosity, so the ranking
  actively preferred them.
- **A failed 1000 Genomes join was reported as a count of zero**, i.e. a lie about the data
  rather than an admission that the lookup failed. Now reported as unavailable.
- **ClinVar significance was read from the first RCV rather than the variation-level
  aggregate**, and the significance and review status were scraped by independent passes, so
  they could describe different submissions.
- **`queried_utc` was wall-clock "now" even for a panel assembled entirely from cache.** The
  panel now reports both when it was built and how old the data in it is.
- **The natural-language rate limiter billed for refusals.** The global cap was tested after
  the model call, so a rejected request still cost money.
- **The free-text parser took the first identifier and discarded the rest**, so "not
  rs1801133, I mean rs151344623" built the wrong panel. It now refuses and names both.
- **The locus track's y-axis named an ancestry while plotting the global statistic.**
- **Rate limiting could be bypassed** by supplying an `X-Forwarded-For` header, since
  proxies append to it and the first entry is client-controlled.
- Error paths no longer leak module paths or raw provider errors to the browser.

### Added

- Mobile support.
- Recombination hotspot annotation and per-marker genetic distance from the bundled deCODE
  2019 map.

---

## 2.2 "Pachytene"

The substage of prophase I in which crossing over actually occurs.

### Fixed

- **Free text resolved to an arbitrary real variant.** ClinVar's esearch is a full-text
  search, and the code took the first hit on trust, so the phrase "a pathogenic variant"
  returned a real gene at real coordinates with no indication anything was wrong. Only
  identifiers are accepted now, and every candidate record must reconcile against the query
  before it is used.
- **The first ClinVar hit was not always the right one.** `rs1801133` (MTHFR, chr1) returned
  four records, the first of which is a CPS1 variant on chr2. All candidates are now fetched
  in one call and the one that reconciles is used.
- A copy-number variant resolved to empty alleles and a nonsense gnomAD identifier rather
  than being refused.
- The variant could appear as a marker for itself.
- Strand was reported as plus when it was unknown.
- A failed gnomAD chunk returned an empty list instead of raising.

### Added

- Genome-wide verification sweep against live data across all 23 chromosomes, both strands,
  and SNV/insertion/deletion/duplication classes, cross-checking every coordinate against a
  second source.

---

## 2.1 "Synapsis"

The lengthwise pairing of homologous chromosomes that has to happen before they can exchange
anything.

### Changed

- Two-tone wordmark.
- Removed the decorative helix.

---

## 1.0 "Chiasma"

The X-shaped point where two chromatids have crossed over: the visible evidence of
recombination, and the event every flanking marker is chosen to bracket.

First complete release.

### Added

- Panel builder: resolve a variant, enumerate common flanking SNPs from gnomAD, rank by
  expected heterozygosity and proximity, select a balanced panel covering both sides.
- Coordinates from live APIs only (ClinVar, Ensembl, gnomAD). No hardcoded positions.
- CSV, JSON, XLSX and PDF exports, each self-describing: build, both variant forms, source
  versions, timestamps, the wet-lab protocol, and the disclaimer.
- Progress streaming, docs with verified citations, optional LDlink annotation.
- Landing page, documentation.
