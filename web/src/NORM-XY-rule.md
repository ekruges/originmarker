# Cohort normalization of raw X and Y into a B allele fraction and a log R ratio: the rule, written before the code

Pre-registration, written 2026-12-10 and committed on its own, before the stage exists. Every
constant, every discrimination rule and every pass bar below is fixed here. None was chosen on
anything the stage went on to find on real arrays, and none will be moved to make a result pass.

## Why this is a separate stage and not part of the file reader

`FMT-UNIVERSAL-rule.md` R5 declined this work and the reason is correct. A raw intensity matrix
carries X and Y and nothing else. The three cluster centres a B allele fraction is read off live in
no file. Estimated from a cohort, the number a marker gets depends on which other samples sat
beside it, so it is not a property of the file and a lossless converter cannot produce it without
lying about what it is.

So the centres are estimated once, from a NAMED COHORT, and recorded as a cohort-level artifact.
Every value this stage emits carries that cohort's identity. Two B allele fractions estimated from
different cohorts are different measurements and this stage refuses to let them be mixed silently.

## The corpus, and the control set

GSE39332, "Chromosomal analysis of products of conception", Levy et al. The series publishes raw X
and Y only, in ten gzipped matrices, markers down and `<array>.X Raw` / `<array>.Y Raw` across.

Roles are read from the series' own GEO metadata, from the `sample id`, `sample type`, `subject`
and platform fields of each sample record. 5,062 arrays, every one of them accounted for:

| platform | chip | arrays | markers in the matrix | products of conception | control blood |
| --- | --- | --- | --- | --- | --- |
| GPL8856 | HumanCytoSNP-12 v1.0 | 3,033 | 299,671 | 1,652 | 1,327 |
| GPL13829 | HumanCytoSNP-12 v2.1 | 2,029 | 297,481 | 1,181 | 846 |

THE CONTROL COHORT IS BLOOD, AND IT IS WHAT MAKES THIS NOT CIRCULAR. The products of conception
are miscarriage tissue: the paper reports a classical cytogenetic abnormality in 59.4% of the
true-fetal specimens, so centres estimated on them would be calibrated on the very thing the
centres are used to detect. Adult blood is diploid. The cohort is therefore defined, for each
platform separately:

> every array of that platform whose GEO `sample type` is `blood` and whose `subject` is `mother`,
> `father` or `surrogate`.

1,327 arrays on GPL8856 and 846 on GPL13829.

Three exclusions, each stated with its reason, so the cohort is not quietly widened later:

1. THE 50 BUCCAL ARRAYS ARE EXCLUDED, 27 paternal and 23 maternal. Buccal DNA is adult and diploid
   too, so excluding them loses a defensible 50 arrays. They are excluded because a cluster centre
   is a position in dye space and a different tissue, with a different extraction, is the kind of
   difference a cluster file is sensitive to. The cohort is one tissue.
2. THE 2 ARRAYS WHOSE SUBJECT IS `unknown` ARE EXCLUDED, although their sample type is blood.
   Nothing establishes that an unknown subject is an adult, and the diploid claim rests on that.
3. THE 1 SEMEN AND 2 STEM CELL ARRAYS ARE EXCLUDED. Semen is haploid. A cultured stem cell line is
   neither the tissue nor reliably diploid.

The two platforms are never pooled. v1.0 and v2.1 are different bead pools, so a marker's cluster
position on one is not a measurement of its position on the other.

## The transform, which is standard and is not invented here

Per cell, from the raw pair:

    theta = (2 / pi) * atan2(Y, X)        in [0, 1] for non-negative X and Y
    R     = X + Y

This is the Illumina polar form, the same one `reader.thetaR` already computes in the format layer
and the same one the Peiffer 2006 definition of the B allele fraction is written against. It is
NOTED, not followed, that this series' own GEO `data_processing` field describes the submitters'
fallback as `radial = sqrt(chX^2 + chY^2)` with `theta = arcsine(chY / radial)`. That is a monotone
reparametrisation of the same angle on a different scale, so it orders cells identically, but the
piecewise-linear B allele fraction below is defined against the `atan2` scale and mixing the two
scales would put the centres and the cells on different axes.

A cell contributes nothing, to a centre or to an output, unless X and Y are both finite and
X + Y > 0. Both channels zero is the series' own stated not-a-number case. A NEGATIVE X or Y is
counted and excluded rather than clamped: these are raw bead intensities and a negative one is not
a measurement on this scale.

## How the centres are estimated

### The sufficient statistic, because the cohort does not fit in memory

The cohort is 1,327 arrays by 299,671 markers, which is 4.0e8 cells, and the machine that can
reach the data has under 1 GB of memory free. So the pass is streaming, one matrix at a time, and
what it accumulates per marker is a 50-bin histogram of theta over [0, 1] carrying, per bin:

    n_b   cells in the bin
    s_b   sum of theta over them
    r_b   sum of R over them

That is 50 bins by 299,671 markers, which is 90 MB, and it is a complete sufficient statistic for
everything below: every centre is a mean over a set of whole bins, and `s_b` makes that mean EXACT
rather than binned. The bins decide only which cells group together, never where the group's centre
is reported.

### The centres themselves

Lloyd's algorithm, k = 3, on the binned theta axis, weighted by `n_b`:

- SEEDS at theta = 1/6, 1/2, 5/6, the midpoints of the three equal thirds of the axis. They are
  data-independent, and they are where AA, AB and BB sit at a marker whose two dyes respond
  equally.
- TWO ITERATIONS, fixed, not run to convergence. Each iteration assigns every bin to the nearest
  current centre by the bin's own midpoint and recomputes each class's centre as the exact mean of
  theta over its assigned cells, `sum(s_b) / sum(n_b)`, with its R centre the exact mean of R over
  the same cells, `sum(r_b) / sum(n_b)`.
- Fixed seeds plus a fixed iteration count is a stated rule with no free parameter. Three fixed
  windows alone would not do: Illumina cluster positions shift per marker, and an AA cluster that
  has drifted above 1/3 would leak into the middle window and corrupt the AB centre. Letting the
  centres walk to the clusters is what fixes that, and two steps is what a 50-bin histogram of
  three separated clusters needs.

THE CEILING, STATED NOW. A marker whose clusters are displaced so far that two Lloyd steps do not
reach them gets wrong centres. More iterations are not the answer, because a rule that runs until
it stops moving has no stated stopping point and a marker whose distribution is not three clusters
will converge to something anyway. Such a marker is caught, if at all, by the resolution tests
below, and the honest statement is that some are not caught.

### MIN_CLUSTER_N = 20

A class whose assigned count is under 20 does not establish a centre. 20 because a count of 20 has
a relative standard error of 22%, so the class is an established genotype group rather than a
handful of outliers, and because 20 cells of the smaller cohort's 846 is a floor of 2.4% on the
rarest genotype's frequency, which for a biallelic marker is a minor allele frequency near 0.15.

The consequence is stated in advance and is not a defect: THIS METHOD CANNOT RESOLVE A RARE
MARKER. A marker whose minor allele frequency in these cohorts is under roughly 0.15 never shows 20
homozygotes of the minor allele, so its BB centre is not measured and it does not resolve. Nothing
about the cohort size changes that for the rarest markers, and estimating an unobserved centre by
extrapolating from the two that were observed is exactly the forcing this project refuses.

### The two resolution flags, which are independent

- `bafResolved` iff all three classes have n >= 20 AND the centres are strictly ordered with
  cAB - cAA >= 0.10 and cBB - cAB >= 0.10. The separation floor is 0.10 because it is five
  histogram bins: centres closer than that are not resolved by the statistic used to measure them,
  and a B allele fraction read off them would have a denominator smaller than its own resolution.
- `lrrResolved` iff at least ONE class has n >= 20.

These are separate because they need different things. A B allele fraction needs all three centres.
A log R ratio needs only an R expectation at the cell's theta, and at a marker that is monomorphic
in 846 adults the one cluster's R is measured as well as any marker's. Refusing a log R ratio there
would be throwing away a real measurement, which is the opposite of the discipline.

A marker failing both flags is UNRESOLVED and this stage emits nothing for it, in any sample. It is
reported as unresolved with the reason named: too few cells, a missing class, or centres too close.

## How the centres are applied to one sample

The B allele fraction, only where `bafResolved`, is the standard piecewise-linear reading:

    theta <= cAA             ->  0
    cAA < theta < cAB        ->  0.5 * (theta - cAA) / (cAB - cAA)
    cAB <= theta < cBB       ->  0.5 + 0.5 * (theta - cAB) / (cBB - cAB)
    theta >= cBB             ->  1

The log R ratio, only where `lrrResolved`:

    Rexp = piecewise-linear interpolation of (centre theta, centre R) over the classes that have
           n >= 20, held flat outside the outermost such centre
    LRR  = log2(R / Rexp),  absent if Rexp <= 0

THE CEILING OF THE FLAT EXTENSION, STATED NOW. At a marker where only one class resolved, a cell
far from that class gets its R expectation from the only centre there is, so its log R ratio carries
whatever the true slope of R against theta would have corrected. Illumina's own normalisation holds
R flat beyond its end clusters as well, so this is the family's behaviour rather than an invention,
but it is a real bias at a monomorphic marker in a sample that is not homozygous there.

## The cohort is recorded, because that is the fact the format layer refused to hide

A `CentreTable` carries the cohort's name, its platform, the number of control arrays in it, and a
digest over the sorted GEO accessions of those arrays. Every emitted value is tagged with it. Two
tables with different digests are different measurements: the stage refuses to apply one table's
centres to a run whose other samples were normalised by another.

No chip barcode is written to any tracked file. The cohort is identified by GEO accession and by
digest.

## Chromosome assignment, for the scoring only

Chromosome comes from the Illumina HumanCytoSNP-12 v2.1 manifest, `GenomeBuild 37.1`, joined by
marker name, for BOTH platforms. The GEO platform table GPL13829 also carries a `Chr` and a
`Position`, and ITS POSITIONS ARE NOT GRCh37: `cnvi0111185` sits at 99,429,780 there against
100,631,779 in the manifest. Its chromosome column is used only as a cross-check on the join.

A marker that does not join gets no chromosome. It still receives a B allele fraction and a log R
ratio, because the transform does not need a position, and it is excluded from every per-chromosome
statistic below. Chromosome assignment is a property of the scoring, not of the normalization.

## The pass bars

### Bar 1, marker resolution

> BAF resolves on at least 50% of the matrix's markers on EACH platform, and LRR on at least 90%.

50% because HumanCytoSNP-12 is a tag-SNP content set, so most of its markers are common, and the
minor allele frequency floor that MIN_CLUSTER_N imposes is near 0.15, which a clear majority of a
common-SNP panel clears. Below half the array the method has lost the array. 90% for the log R
ratio because it needs one class only, which every marker carrying any signal has.

### Bar 2, the known-diploid control arrays

The control arrays are adult blood: 22 diploid autosome pairs, and the answer for them is known
independently of this corpus. After each array's own autosomal median log R ratio is subtracted,
which is what `originmarker/normalize.py` already does for the centring:

> (a) On at least 95% of control arrays, EVERY one of the 22 autosomes carrying at least 1,000
>     markers with a log R ratio has a per-chromosome median log R ratio within 0.15 of zero.
> (b) On at least 95% of control arrays, the fraction of autosomal B allele fractions in the
>     project's own heterozygote band, `HET_BAND_LO` 0.35 to `HET_BAND_HI` 0.65, is between 0.10
>     and 0.50.

0.15 in (a) because a whole-chromosome trisomy on a compressed array shows about +0.35 and a
monosomy about -0.6, so a diploid chromosome has to sit well inside a third of the smaller of
those. The band in (b) is wide on purpose: it tests that a diploid sample shows a substantial
heterozygote class at all, which is the thing a broken B allele fraction destroys, and it is not a
measurement of the heterozygosity rate.

### Bar 3, the cohort against the published counts

Levy et al., Obstet Gynecol 2014;124(2 Pt 1):202-209, PMID 25004334, reports on this exact cohort:
of 2,389 specimens, 1,861 of true fetal origin, 1,106 of those with a classical cytogenetic
abnormality, being 945 aneuploidy, 114 triploidy and 47 structural or tetraploidy. There are no
per-sample labels, so no individual array can be scored. The cohort can be.

The caller used for this bar is deliberately crude and is NOT this project's caller. It exists to
test that the two channels carry what they claim, and its cut is bar 2's own diploid ceiling, so
the control false-positive rate is bounded at 5% by bar 2 by construction:

> for each autosome with at least 1,000 markers carrying a log R ratio, take its median log R ratio
> after the array's autosomal median is removed; call a gain at >= +0.15 and a loss at <= -0.15; an
> array is aneuploid if any autosome is called.

> (a) The aneuploid rate among the 2,833 products-of-conception arrays is at least 4 times the rate
>     among the 2,173 control arrays.
> (b) That rate lands between 20% and 60%. Levy's 945 aneuploidies are 39.6% of all specimens and
>     50.8% of the true-fetal ones; the denominators here are arrays rather than specimens and this
>     caller has no segmental arm, so the range is wide on both sides of the published figure. A
>     result outside it is not moving toward the published counts.
> (c) Among the autosomal calls, GAINS OUTNUMBER LOSSES. Autosomal trisomy dominates the
>     first-trimester loss spectrum and autosomal monosomy is almost never seen in a detectable
>     pregnancy loss. This is the sharpest prediction available without labels, it does not depend
>     on the absolute level of any cut, and a pipeline with its log R ratio sign inverted or its
>     reference wrong fails it outright.

### Bar 4, triploidy, which only the B allele fraction can see

A uniform triploid genome has a flat log R ratio once the array's own median is removed, so bars 2
and 3 are blind to it. Its B allele fraction sits in bands at 1/3 and 2/3. For each array, over
autosomal markers where BAF resolved:

    triploid strips = [1/3 - 0.05, HET_BAND_LO) and (HET_BAND_HI, 2/3 + 0.05]
    ratio = fraction of values in the strips / fraction in the band HET_BAND_LO to HET_BAND_HI

The strips are the theoretical 1/3 and 2/3 plus or minus 0.05, truncated at the project's own
heterozygote band edges so no value is counted by both statistics. 0.05 because one histogram bin
is 0.02 in theta, which is a little over 0.02 in B allele fraction near the middle of the range, so
0.05 is more than two bins of resolution.

> The cut is the 99.9th percentile of that ratio over the 2,173 CONTROL arrays, which are known
> diploid. The method passes if the number of products-of-conception arrays above that cut is at
> least 1% and at most 15% of them. Levy reports 114 triploidies, 4.8% of specimens.

### What a failure means

If the method misses a bar, it is recorded as missing it and dropped. A recorded failure on 5,062
public arrays is a real result and a publishable limit on what raw X and Y can be made to carry. A
bar moved after a result is neither.
