# Stage, abnormality, parent and origin across three public embryo series

What OriginMarker 6.31.0 reports over three publicly deposited human embryo series, grouped the
way a batch is usually asked about: how many samples at each developmental stage, how many
chromosome abnormalities at each, which parent each one came from, and whether the change came
from the gamete or arose after fertilisation.

The numbers below are the output of `audit/embryo/summary.ts` run on 6.31.0, kept in full in
`audit/truth/embryo-batch-6.31.0.txt`. Stage and embryo identity come from each series' own GEO
metadata, read by `audit/embryo/geo_sheet.py`; they are the submitters' statements, not anything
this tool inferred.

| series | sample arrays | material |
|---|---|---|
| GSE148488 | 121 | pronuclei, cleavage blastomeres, trophectoderm biopsies, both parents arrayed |
| GSE186407 | 166 | cleavage blastomeres, polar bodies, cell fragments, no parents |
| GSE290961 | 158 | cleavage blastomeres, whole embryos, no parents |

445 sample arrays are scored. 355 of them are usable: the rest are samples the tool reads as
failed, which is itself the result for that array.

## Samples and abnormalities by stage

| stage | arrays | usable | with any change | rate | events | whole chromosomes | segments |
|---|---|---|---|---|---|---|---|
| cell fragment | 7 | 2 | 1 | 0.50 | 1 | 1 | 0 |
| cleavage blastomere | 320 | 265 | 173 | 0.65 | 817 | 479 | 338 |
| polar body | 14 | 14 | 8 | 0.57 | 11 | 5 | 6 |
| pronucleus | 15 | 13 | 9 | 0.69 | 30 | 7 | 23 |
| stem cell line | 25 | 25 | 11 | 0.44 | 15 | 4 | 11 |
| trophectoderm | 52 | 25 | 19 | 0.76 | 44 | 24 | 20 |
| whole embryo | 6 | 6 | 2 | 0.33 | 3 | 1 | 2 |
| whole zygote | 6 | 5 | 3 | 0.60 | 3 | 2 | 1 |

Whole chromosomes and segments are counted apart because their error rates are not the same
thing. A segment call on an amplified single cell has no stated-answer corpus of this size behind
it, so the segment counts are a rate of reported events rather than a rate of real ones.

## From the gamete or after fertilisation

An error carried by the egg or the sperm is in every cell of the embryo; one made at a division
after fertilisation is not. One array cannot tell them apart, so the tool reads the units of one
embryo together (`web/src/timing.ts`), stretch by stretch, with the breakpoints of all its cells
cutting each chromosome. Only reportable cells take part.

- **From the gamete:** every unit carries a change of the same direction, overlapping, and of the
  same parent where each names one, in three units or more.
- **Consistent with the gamete (two cells read):** the same in exactly two units, because two
  cells can share an error made at the first division.
- **After fertilisation:** one unit gains what another loses over the same stretch (reciprocal),
  or some units carry the change while another reads that stretch measured normal (not all).
- **None:** anything else, and any single unit.

| | whole chromosomes | segments |
|---|---|---|
| from the gamete | 8 | 10 |
| consistent with the gamete (two cells read) | 4 | 5 |
| after fertilisation, reciprocal | 78 | 52 |
| after fertilisation, not in all units | 155 | 77 |
| no origin word | 278 | 257 |

The reciprocal row stands on its own: a gain in one cell against a loss in its sister over the
same stretch is one chromosome split between two daughter cells. The "not in all units" row is
also consistent with the change being missed in the other units, which happens on amplified single
cells, so read it as an upper bound.

97 embryos are represented, 77 of them by two or more arrays.

## Which parent

Naming a parent needs both parents genotyped. Of these three series only GSE148488 arrayed them,
so 69 of the 355 usable arrays are assessed and the other two series are left blank rather than
guessed.

| | whole chromosomes | segments |
|---|---|---|
| paternal | 80 | 18 |
| maternal | 55 | 8 |
| not called | 44 | 142 |

## Chromosome 21

1 of the 355 usable arrays carries a chromosome 21 gain (a whole chromosome, after fertilisation by
the not-all rule) and 15 carry a chromosome 21 loss.

## What this does not cover

- **No laboratory array is in it.** Only the three public series are read.
- **Parent of origin is answerable on 69 arrays**, the ones with both parents arrayed.
- **Origin across cells is answerable only where an embryo contributed two or more units**: 77 of
  the 97 embryos represented.
