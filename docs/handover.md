# Handover

What a new maintainer needs to run, check, release and extend OriginMarker, each point with its file.

## What is here

Three tools on one site. The panel builder picks flanking SNP markers around a variant (Python,
served by an API). Syngamy reads SNP arrays after an experiment and says which parental genome is
present, where, and what changed (TypeScript, in the browser). Germline rebuilds a parent's array
from that parent's haploid cells (TypeScript, in the browser).

| Path | What it holds |
|---|---|
| `originmarker/` | the Python library: panel building, array reading, the HMM, the report writer |
| `originmarker/build_info.py` | the version and the release name (`VERSION`, `CODENAME`, `RELEASES`) |
| `app/` | the FastAPI service; `app/main.py` is its only entry point |
| `web/` | the single-page site; `web/src/` holds every scoring module Syngamy and Germline run |
| `web/src/scoreSample.ts` | what one sample's array says, from its marker rows |
| `web/src/platform.ts` | the chip profiles: every number of the scoring that is a fact about the chip |
| `web/src/bars.ts` | the registry of every bar the scoring compares a measurement against |
| `cli/om.ts` | the `om` command line, the same modules the browser runs |
| `data/` | the recombination maps (`data/maps/`) and the Axiom probe list (`data/chip/`) |
| `audit/` | the accuracy audits, the known-answer harness, the gate tools and their records |
| `audit/truth/` | the real-row runner (`run.ts`), the answer join (`build.py`) and dated results files |
| `audit/validate/` | the validation suite (`run.sh`), the scorecard code and the committed scorecards |
| `audit/gate/` | the tools that compare one commit's records with another's |
| `docs/` | this page, how to make the scorecard, and records of older versions |
| `tests/` | Python tests, offline against recorded API responses in `tests/fixtures/` |
| `tools/` | one-off analysis scripts whose numbers the docs cite |
| `scripts/` | checks, release check, scorecard and deploy |
| `deploy/` | the citation verifier and a note on free-text search |
| `CHANGELOG.md` | every release, newest first, with what changed and what was measured |

## Run it locally

With Docker: `docker compose up -d --build`, then <http://localhost:8091>. No API key is required;
the optional ones are listed in `docker-compose.yml`. Without Docker, `README.md` (Running it) gives
the three commands: a Python virtual environment, `uvicorn app.main:app`, and `npm run dev` in `web/`.
Syngamy and Germline need no server: genotype files are read in the browser and never sent.

The command line needs node 22: `node --experimental-strip-types cli/om.ts <command>`. With no
command it prints its help. The commands are listed in `README.md`. With every flag left out it
runs the configuration the web tool runs.

## The checks

- `scripts/checks.sh` runs every self-check, each from the folder it needs, and exits with the
  number that failed: every `web/src/*.check.ts` (the docs checks among them), the `cli` checks,
  the requirements audit, the guard that no results file names an array, the fragile-site tables,
  the scorecard table, the gate tools' checks, the overview table recounted by separate code,
  `tsc -b` and `compileall` of the Python.
- `scripts/release-check.sh` checks that the version in `originmarker/build_info.py` equals the
  newest changelog heading and carries its release name, that the name is on the ladder and not
  reused from another release line, that no array data and no lab sample identifier is staged, and
  that every shipped citation is in the citation verifier. `--tag` also requires the tag.
- The docs checks (`web/src/SyngamyDocs.check.ts`, `GermlineDocs.check.ts`, `DocsPage.check.ts`)
  fail when a number the docs state differs from the code's constant or from the committed result
  it quotes.
- CI (`.github/workflows/ci.yml`) runs the build and lint, `scripts/checks.sh`, the examples check,
  one Python route test and `scripts/release-check.sh` on every push to `main` and every pull
  request. The full Python suite is `pytest tests/` (`README.md`, Tests).

## Make a release

1. Bump `VERSION` and `CODENAME` together in `originmarker/build_info.py`; the name is the next
   unused entry of `RELEASES`.
2. Add the changelog entry at the top of `CHANGELOG.md`, headed `## <version> "<name>"`, saying what
   changed and what was run.
3. Run `scripts/checks.sh` and `scripts/release-check.sh`; both must exit 0.
4. Commit on `main` and tag the commit `v<version>`; `scripts/release-check.sh --tag` fails
   without the tag.
5. Run `scripts/deploy.sh` from a clean checkout of `main`. It runs the release check, the checks
   and the build, stops on a dirty tree, copies the tree to the server named in the script, starts
   it, and then asks `/api/health` on each public host for the version. The deploy fails unless
   every host reports the version just built.
6. Push `main` and the tag.

## Reproduce the scorecard

`scripts/scorecard.sh <data folder> <out folder>` fetches the public series GSE148488 by checksum,
rebuilds the father from his pronuclei, runs the 30 suite jobs and compares the result with
`audit/validate/scorecards/<version>.json`. Its last line is `IDENTICAL` or `DIFFERS` with each line
that moved. Time, memory and what each line means: `docs/scorecard.md`.

## The gate

A gate run asks one question of a change: do the tool's records move? It scores three sets with the
change and compares them with the same sets scored at the base commit:

- the real rows: every array of the answer lists, read as the page reads it (`audit/truth/run.ts`);
- the built events: gains and losses built at known places into real cells and scored with the
  shipped `scoreSample` (`audit/validate/known-answer-run.ts`);
- the suite files of `audit/validate/run.sh`, the outputs the scorecard is made from.

The steps: `audit/gate/plan.ts <base> <head>` says which stages a change must run, from the code it
can reach (`closure.ts`); `audit/gate/ship.sh` copies the commit's tree with its keys to the
scoring machine; `audit/gate/pool.sh` runs the jobs; `audit/gate/store.ts` keeps scored results
keyed by a hash of the scoring code and the input bytes, so a change that moves only wording
rebuilds records from the store. Rows and built events are compared record by record, field by
field (`audit/gate/same.py`; `--skip` sets fields such as run times aside); suite files are compared byte for byte.
**Identical** means every record of each set has the same value in every field, none is missing,
and every suite file is byte for byte the same. A difference is a finding to explain before a
release, never a tolerance.

## Answer keys and sealed arrays

`audit/truth/build.py` joins every stated answer (published supplementary tables and the
laboratory's sheets) to the arrays held, and splits the units into open and sealed by a hash of
each unit's name, so the split cannot depend on anything the tool reports. A unit is open when any
of its arrays belongs to a series the tool was developed or scored on. Sealed arrays are scored once per major version and never used to set a constant.
`audit/gate/seal.py` writes the list of arrays a gate may read; the store refuses any other file
before reading a byte of it. The answer files carry laboratory identifiers and are not tracked.

## Add a chip

1. Measure the chip's numbers on open arrays of that chip with stated answers, and add a profile
   to `web/src/platform.ts` the way `cytoSnp12` is added: the measured fields over the Axiom ones.
2. Every field not measured keeps the Axiom value and goes in the profile's `NOT_VALIDATED` list.
   Each surface that uses such a field prints "not validated on this chip".
3. A scoring module reads chip numbers only through the profile; `web/src/bars.check.ts` fails on a
   scoring constant that is neither a bar nor listed as one.
4. Nothing from the chip maker's manifest is bundled. A marker map placing the chip's markers on
   GRCh37, and a map joining them to the founder panel's ids, are inputs given to the command
   line (`--marker-map`, `--id-map`). The page reads the Axiom chip only.
5. Score the profile once, blind, on cells set aside before it was measured, and record the result
   in the changelog, as the second chip was (CHANGELOG 6.31.0).

## Known open points

Copied from the caveats the changelog states for 6.20.0 to 6.31.0.

- A gain of part of a chromosome is not read where the call rate on chromosomes 1 to 22 is under
  70%: those gains are checked against known answers only at 70% and over (6.30.0).
- An edge found by a scan window and not placed more finely is printed as not placed. No rule to
  place such edges met its bar (6.30.0).
- Where the one-array origin line and the copy-state reading disagree, no parent is named. They
  disagree on 36 chromosome rows of 8 with-parent records, and which is right is not scored (6.30.0).
- A gain on a segment read with one parent was measured and not built (6.30.0).
- Breaks fall in fragile sites no more often than chance, and five embryos carry 80 of the 260
  breaks counted, so that share is less certain than it looks (6.29.0, 6.30.0).
- The panel's markers per side rest on few families: the single cells come from one couple, the
  biopsies from two and the bulk lines from one (6.28.0).
- Four cells the lab's tables list as "chrX loss (no copy)" print a finding, not a loss: they carry
  a Y, and the file does not show whether the cell holds one genome or two (6.26.0).
- On the second chip the blind score met its two bars on 3 events and 4 chromosomes, most of its
  answer key read from a figure with no coordinates, and no haploid reading is validated there. The
  test that one population's markers do not drive a call rests on 30 readings. A rule to stage one
  genome from one array read right 17 of 23 and 47 of 57 times, under its 90% bar, and was not
  built (6.31.0).
