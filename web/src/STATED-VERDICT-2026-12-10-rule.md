# A stated verdict for every site, and the stage that declined it named

Written 2026-12-10, before the measurement, in the shape every other rule file in this directory
takes: the defect, the rule, the bars, and what a failure means. Nothing below section 5 was
written after seeing a result. The results go in section 5, whatever they are.

Item 3.21 of the closing plan, with its second line: "must report nomination failure and gate
failure separately."

## 0. The defect, in one paragraph

6.37.0 already ships `siteVerdict.ts` and wires it at `scoreSample.ts` under `if (input.site)`,
so a named site does get a sentence. Two things are still wrong with it and they are the open
part of the item. **First, the sentence cannot say which stage declined.** `siteVerdict` is handed
`result.segments` and nothing else, so when no segment sits at the site it reports `below-limit`
or `none-detectable` and both wordings open "no change was called here". Item 3.20 measured the
split of 1440 constructed losses as 1422 nomination, 16 the gate, 0 downstream, 2 called: almost
every miss happens before the gate is consulted at all, because `scanCopyNumber` nominates only
where the array stopped calling and `scanCopyLoss` only where intensity reads low, so a loss that
does neither is never offered to the gate at any threshold. A reader given "no change was called"
cannot tell the gate refused a proposal from the nominator never making one, and item 3.23
established that the two call for opposite responses: the loss gate's threshold is not the cause
(published full monosomies read chr9 -0.412, chr17 -0.276, chr19 -0.193, chr5 +0.060 against a
shipped `SEGMENT_LRR_SHIFT` of 1.0), so a reader who mistakes a nomination failure for a gate
failure tunes the half of the scan that was never asked. **Second, the verdict reaches one surface
out of four.** `result.siteVerdict` is printed by `cli/om.ts` alone; the card, the report and the
download never read the field. In the other direction `result.notes` is printed by the card
(`Syngamy.tsx:2016`) and the report (`syngamyPdf.ts:1073`) and never by the command line, and
three lines of `scoreSample.ts` (851, 1001, 1054) delete a `limits` entry and replace it with a
`notes` entry, so on the command line both the limit and its replacement are invisible. A verdict
nobody can read is not a verdict.

### The surface matrix as shipped, measured by grep before any change

Three fields on `ParentageResult` carry stated prose: `limits`, `notes`, `siteVerdict`. Four
surfaces a reader sees: the card (`web/src/Syngamy.tsx`), the report
(`web/src/syngamyPdf.ts`), the download (`web/src/syngamyTable.ts`, the changes TSV, which
`Syngamy.tsx:376` writes) and the command line (`cli/om.ts`).

| field | card | report | download | command line |
|---|---|---|---|---|
| `limits` | yes, 2008 | yes, 1074 | no | yes, 730 |
| `notes` | yes, 2016 | yes, 1073 | no | **no** |
| `siteVerdict` | **no** | **no** | **no** | yes, 717 |

6 of 12 cells carry the field. No field reaches all four surfaces. That is the measured defect
behind the second half of this item, and B1 below is the bar on it.

## 1. The rule

**1a. Every site asked about gets exactly one verdict, and the verdict names the stage that
declined.** The kinds, with the condition that selects each, in the order tested:

1. `not-readable` - `notReadable` is set (the array was refused, a chromosome was not measured in
   this run, or the loss rate cannot be measured from one parental array). The reason is reported
   verbatim. Nothing else is asked.
2. `attributable` - a refined edge of a segment on this chromosome lies within
   `CUT_EDGE_TOLERANCE_BP` of the site.
3. `not-localised` - a segment covers the site and refinement placed no edge on it.
4. `edge-elsewhere` - a segment covers the site, refinement placed its edges, and the nearest lies
   further than the tolerance.
5. `gate-declined` **(new)** - no segment covers the site, and a window a nominator proposed on
   this chromosome does cover it. The gate refused a proposal that was made. The sentence states
   which channel proposed it and the number the gate fired on: the window's span against
   `MIN_SEGMENT_SPAN_BP`, or its median log2 ratio against the genome median and the shift the
   gate required.
6. `below-limit` - nothing covers the site, no window was proposed covering it, and this array
   could not have resolved an event here (`markersNeededForLoss` is null or exceeds
   `MIN_SEGMENT_MARKERS`). The sentence states the marker count and, where local density can be
   measured, the limit in megabases.
7. `none-detectable` - nothing covers the site, no window was proposed covering it, and the array
   could have resolved one down to a stated size. The only outcome that is evidence of absence.

Kinds 6 and 7 are nomination failures and say so: no proposal was made here, so the gate was
never asked. Kind 5 is a gate failure and says so. Neither sentence may be reachable from the
other by dropping a clause: see B4.

The plan names five kinds. This is seven because two of its five are split on measurements already
in the repo: "below this array's detection limit" splits into blindness (6) and true absence (7),
which is the whole point of the item and already shipped in 6.37.0, and the new split is 5 against
6 and 7, which is the plan's second line.

**1b. The nominator has one definition.** The windows the per-site verdict reads must be the
windows the scan proposed, not a second scan that could drift from it. `scanCopyNumber` and
`scanCopyLoss` each get their nominating window list from a named exported function
(`noCallWindows`, `lowIntensityWindows`) and the site verdict calls the same function with the
same arguments. No nominator logic is written twice.

**1c. Every stated verdict reaches every surface.** `siteVerdict` is printed by the card, the
report, the download and the command line. `notes` is printed by the command line. All 12 cells of
the matrix in section 0 carry their field.

**1d. No call moves.** This item adds prose and extracts a nominator. It changes no threshold and
no call. `scanCopyNumber` and `scanCopyLoss` return what they returned.

## 2. The bars

Measured on om-dev (container 259 on tesla) against `/root/scdata` (GSE148488, 136 arrays,
already fetched). The real trio is the published one in `web/src/examples.ts`: sperm donor
GSM4472397 in the paternal slot, egg donor GSM4472408 as `--other`, trophectoderm GSM4472410 as
the sample. Sites are named by chromosome and position only.

- **B1. Surface reach.** The matrix of section 0, re-measured by grep after the change. Pass
  requires 12 of 12. **Fail if any of the four surfaces cannot print a stated verdict.**
- **B2. Every site gets exactly one verdict and no site gets none.** A constructed sweep of at
  least 200 sites in `siteVerdict.check.ts`, covering every kind, plus at least 6 sites on the
  real trio through `cli/om.ts origin --site`. Pass requires: every site returns a kind, every
  kind is one of the seven, and `verdictText` returns a sentence over 20 characters with no ragged
  whitespace for every one. **Fail if one site returns no verdict or an empty sentence.**
- **B3. A detection-limit verdict states the limit as a number.** Over both sweeps, every
  `below-limit` and `none-detectable` sentence either contains a digit immediately governing the
  string `Mb`, or contains no `Mb` at all and says in words what could not be measured. Pass
  requires 0 sentences that claim a size without a number. **Fail on 1 or more.**
- **B4. Nomination failure and gate failure never collapse into one wording.** Pass requires all
  four: the `gate-declined` sentence and the `below-limit` sentence are not equal; the
  `gate-declined` sentence contains the word `gate` and a number the gate fired on; the
  `below-limit` and `none-detectable` sentences each state that no proposal was made; and no
  sentence of one stage contains the other stage's statement. **Fail if any of the four fails.**
- **B5. No call moves.** `cli/om.ts origin --json` on the real trio, run on `main` as shipped and
  on this branch, compared on the `events` array and the `limits` array. Pass requires byte
  identity of `events` and of every `limits` entry present on both. **A difference withdraws the
  whole change**: a reporting item that alters a call is not a reporting item.
- **B6. The repo's own gates.** `scripts/checks.sh` passes with 0 failures and
  `scripts/release-check.sh` exits 0. **Fail withdraws the change.**
- **B7. The scorecard lines must not move.** Written and left unmeasured: `scripts/scorecard.sh`
  serialises the host and the owner runs it. B5 is the part of B7 this lane can measure, on the
  trio rather than the corpus. Recorded as unmeasured in section 5.

## 3. What a failure means

B5 or B6 failing withdraws the change entirely and this file records the number that withdrew it.
B1 failing means the verdicts are written and unreadable, which is the defect this item exists to
close, so it withdraws the surface half and the file says which surface refused. B2, B3 or B4
failing means the wording is wrong rather than the mechanism, and the wording is corrected once:
a second correction of the same bar is a tuning cycle and the bar is recorded as failed instead.

## 4. What is deliberately not built

- No site input in the browser. The web never sets `input.site`, so the card, report and download
  print the verdict when a run carries one and print nothing when it does not. Adding a cut-site
  field to the run page is a user-flow build the item does not ask for, and a verdict rendered
  from a field the scorer already sets is not speculative: the same `ParentageResult` reaches all
  four surfaces.
- No gain-side nomination record. `markersNeededForLoss` and `eventRate` make this module's limit
  a loss limit, so the windows recorded are the two channels that can propose a loss. The gain
  nominator is left out and this line is the record of that.
- No overview TSV change. `overview.ts` is a per-change count table with no prose column; the
  changes TSV (`syngamyTable.ts`) is the download the report names as its primary output.

## 5. Results

Written after the measurement.
