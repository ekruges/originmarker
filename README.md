<img src="docs/originmarker.svg" alt="OriginMarker" width="340">

[![ci](https://img.shields.io/github/actions/workflow/status/ekruges/originmarker/ci.yml?branch=main&style=flat-square&label=ci)](https://github.com/ekruges/originmarker/actions/workflows/ci.yml)
[![version](https://img.shields.io/github/v/tag/ekruges/originmarker?style=flat-square&label=version)](https://github.com/ekruges/originmarker/tags)
[![license](https://img.shields.io/github/license/ekruges/originmarker?style=flat-square)](LICENSE)
[![node](https://img.shields.io/badge/node-22-blue?style=flat-square)](.github/workflows/ci.yml)
[![python](https://img.shields.io/badge/python-3.12-blue?style=flat-square)](.github/workflows/ci.yml)

Builds a ranked, downloadable menu of candidate flanking SNP markers around a pathogenic variant,
for PGT-M linkage and karyomapping. Syngamy then reads SNP arrays after an experiment and reports
which parental genome is present, on which chromosomes, and across which regions within them.
Germline builds a SNP array for a parent nobody genotyped, out of the haploid cells that parent
produced. It works out which of the two parents it built from the Y those cells carry, writes the
array out as a file usable anywhere an array goes, and calls the parental origin of every input
against it.

Developed by & for the [Egli Lab](https://eglilab.com) at Columbia University Irving Medical
Center.

> **Research use only. Candidate markers require validation and per-family phasing in a
> qualified genetics laboratory. Not a clinical diagnostic.**

Live at **[originmarker.app](https://originmarker.app/)**, and in parallel at
**[ezrakruger.cc/originmarker](https://ezrakruger.cc/originmarker/)**.

Genotype files are read in the browser. There is no endpoint that receives one.

## Running it

```sh
docker compose up -d --build
```

Then <http://localhost:8091>. No API keys are required; optional ones are listed in
`docker-compose.yml` and the app degrades gracefully without them.

Without Docker:

```sh
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/uvicorn app.main:app --reload
cd web && npm install && npm run dev
```

The Syngamy analysis also runs standalone, with more than the page exposes:

```sh
python -m originmarker.origin --father sperm.txt --samples embryo1.txt embryo2.txt
```

## Automation

| | |
|---|---|
| `scripts/checks.sh` | every self-check, each from the directory it needs. A root-level loop reports two of them as failing for no reason |
| `scripts/release-check.sh` | the version the build reports, the newest changelog entry and the citation table must agree. Add `--tag` to require the tag too |
| `scripts/deploy.sh` | copy, rebuild and verify, with the health check as a gate rather than a printout |
| `cli/examples.check.ts` | the bundled examples still produce the rates their own text claims |
| `scripts/scorecard.sh` | the validation scorecard, made from public data and compared with the one committed for this version. See [docs/scorecard.md](docs/scorecard.md) |

CI runs the first, second and fourth on every push to main and every pull request, which is what makes
Dependabot's grouped minor and patch updates mergeable on a green check.

## Tests

```sh
export PANELBUILDER_CACHE=tests/fixtures PANELBUILDER_CACHE_TTL=0
.venv/bin/python -m pytest tests/
cd web && npm run build && for f in src/*.check.ts; do node "$f"; done
```

Offline, against recorded API responses in `tests/fixtures/`. `npm run build` is `tsc -b && vite
build`, and the `-b` is the typecheck: bare `tsc` has no inputs here and exits 0 regardless.

## Layout

| | |
|---|---|
| `originmarker/` | the library: panel building, array reading, the HMM, the report writer. Most modules carry a self-check, run as `python -m originmarker.<module>`; `buildref`, `emissions`, `hmm` and `normalize` are tested in `tests/` instead |
| `app/` | FastAPI over that library. `app/main.py` is the only entry point |
| `web/` | the SPA. Syngamy and Germline run entirely in the browser; nothing is uploaded |
| `data/` | the bundled deCODE recombination maps (23MB, `data/maps/`), read from disk and never re-downloaded, and the Axiom probe list (`data/chip/`) |
| `tests/` | offline, against recorded API responses in `tests/fixtures/` |
| `tools/` | one-off analysis scripts, kept because their numbers are cited in the docs |
| `audit/` | the accuracy audit and its record |
| `docs/` | how to make the scorecard (`scorecard.md`), the validation records of 2.0.0 and 5.37.1, and other write-ups |
| `deploy/` | the citation verifier and the note on enabling free-text search |

## Documentation

Method, scope, data sources and limitations: [Documentation](https://originmarker.app/#/docs),
[Syngamy](https://originmarker.app/#/syngamy-docs) and
[Germline](https://originmarker.app/#/germline-docs).

Version history and the bugs each release fixed: [CHANGELOG.md](CHANGELOG.md).

Accuracy audits and their records: [audit/](audit/).

The scorecard each release is checked against, and how to make it from public data with one
command: [docs/scorecard.md](docs/scorecard.md).

Handover: [docs/handover.md](docs/handover.md).

## Command line

`om` exposes the same modules the browser runs, with the stage thresholds, the linkage limit and the
reconstruction and enrichment settings as flags. The web tool infers them all and offers no knobs
on purpose; this does the opposite.

```bash
node --experimental-strip-types cli/om.ts constants
```

| | |
|---|---|
| `om stage <array>` | material, dropout, marker floor |
| `om link <parent> <sample>...` | parent and child, sibling, first-degree, this parent only (a duplicate or a haploid product), unrelated, or no verdict |
| `om father <sample>... --candidates <a,b,...>` | which candidate is the father of these samples |
| `om origin <parent> <sample>` | which parent's copy is missing, per region |
| `om cohort <dir> --ref <array>` | the same for every confirmed child under a directory |
| `om census <dir>` | haploid products per donor group |
| `om reconstruct <product>...` | a parent's genotypes from that parent's haploid cells |
| `om enrich <regions.tsv>` | positional enrichment against a marker-matched null |
| `om taxonomy` | every abnormality class, what it rests on and its limits |
| `om constants` | the named constants, their values and why, and which of them a flag can set |

Omitting every flag is exactly the configuration the web tool runs and the audits measured. Moving
one is printed in the output, since a number produced under a changed constant is not comparable
with the validation figures.

## License

[Apache 2.0](LICENSE).
