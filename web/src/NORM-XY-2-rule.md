# Cohort normalization, second pre-registration: the centre search runs to a stated convergence

Written 2026-12-10, after `NORM-XY-rule.md` had been committed and its accumulation pass had run,
and BEFORE any of that rule's four bars had been read. Committed on its own. What follows changes
exactly one thing about the first rule and leaves everything else, the four bars included, word for
word as they are.

## What the first rule got wrong, and how that was found

`NORM-XY-rule.md` fixes the centre search at TWO Lloyd iterations seeded at theta = 1/6, 1/2, 5/6,
and states the ceiling that choice has: "a marker whose clusters are displaced so far that two
Lloyd steps do not reach them gets wrong centres".

That ceiling is not a corner case on this chip. An internal diagnostic, run on the centres
themselves and not on any bar, printed the distribution of the AB centre over the markers that
resolved: 5% at 0.495, 50% at 0.608, 95% at 0.674. A heterozygote on HumanCytoSNP-12 does not sit
near theta = 1/2. It sits near 0.61, which means the B channel reads about 41% brighter than the A
channel at an equal-allele cell, and that is a property of the chip's chemistry rather than of any
sample.

Seeds at 1/6, 1/2, 5/6 put the first assignment boundaries at 1/3 and 2/3. An AB cluster above 2/3
is therefore SPLIT by that boundary on the first step, with its upper half handed to the BB class,
and the second step inherits the split instead of repairing it. The reported AB distribution piling
up just under 0.674 is that truncation showing in its own output. One marker was read off the raw
histogram by hand to confirm it: three visible clusters near 0.22, 0.68 and 0.95 were reported as
centres 0.235, 0.563 and 0.780, with the third centre sitting between two real clusters and
belonging to neither.

The first rule's stated reason for refusing convergence was that "a rule that runs until it stops
moving has no stated stopping point". That reason was wrong. A stopping point can be stated.

## The one change

> The centre search is Lloyd's algorithm with the same seeds, the same per-bin assignment and the
> same exact class means, run until NO CENTRE MOVES BY MORE THAN 1e-6 in theta between two
> successive iterations, to a maximum of 50 iterations. A marker whose search has not settled by
> the 50th iteration is UNRESOLVED in both channels and is reported with that reason named.

1e-6 because the centres are a mean of theta over whole bins of a 50-bin statistic, so a move
below a millionth of the axis cannot change which bin any cell belongs to and the iteration has
reached a fixed point. 50 because Lloyd on three clusters of a 50-bin one-dimensional histogram has
at most 50 distinct assignments to walk through, so a search still moving at 50 is not converging
at all rather than converging slowly.

## What does not change

The cohort, both platforms' control sets, the exclusions, the transform, the 50-bin sufficient
statistic, MIN_CLUSTER_N = 20, MIN_SEPARATION = 0.10, the two independent resolution flags, the
piecewise-linear B allele fraction, the flat-outside R expectation, the cohort digest, the
chromosome source, and ALL FOUR PASS BARS with every number in them. The bars are deliberately
identical so the two methods are two readings of one measurement and not two measurements.

The accumulation pass is not repeated. The 50-bin statistic is a property of the cohort and of the
arrays, not of the search that reads centres off it, so both methods are derived from the same
saved statistic and neither can be a different read of the data.

## What is reported in addition, and is not a bar

How far apart the two searches put the centres: the number of markers that both methods resolve
whose centres differ by more than one bin width, 0.02, and the number above 0.05 and 0.10. This is
the measured size of the first rule's stated ceiling. It is a report, not a test, and no threshold
is attached to it.

## Which result stands

Both. The first rule's four bars are read and recorded as they fall, and this rule's four bars are
read and recorded as they fall, and the record says which search produced which. If the first
method clears its bars, that is not a reason to hide that its centres are displaced at a measurable
fraction of markers, and if the second clears them while the first does not, the first is a
recorded failure rather than a draft.
