"""Build a chip's marker map from a published annotation, offline, by hand.

WHAT A MARKER MAP IS FOR. Three of the formats the conversion layer reads carry marker identifiers
and no position: an Affymetrix calls matrix, an Illumina raw intensity matrix and a whole-genome
array summary matrix. Without a map every row of such a file is dropped by name, because nothing in
this project places a marker at a guess. The map is that chip's published annotation reduced to the
one question the reader asks of it: where on GRCh37 does this marker sit.

NO CHAIN FILE IS READ, HERE OR ANYWHERE. web/src/buildref.ts records the licence position: UCSC's
assembly gap and chromosome length tables are free for any use and its chain files are free for
non-commercial use only, which cannot be sublicensed under this repository's Apache 2.0 licence. A
map lifted through a chain file carries that restriction into the map. So a map is built from an
annotation that publishes GRCh37 places itself, and the output records which one, with its digest.

THIS SCRIPT IS NOT PART OF THE TOOL. The tool reads a map; a person builds one, once per chip, and
commits the result. It is here so that "rebuild it from the source" is a command rather than a
description. See web/src/USABLE-FORMATS-2026-12-10-rule.md, part A.

Two source shapes, because the two vendors publish different files:

  affy-annot          an Affymetrix NetAffx annotation CSV: `#%` comment lines that declare the chip
                      type and the genome version, then a quoted CSV header carrying "Probe Set ID",
                      "Chromosome" and "Physical Position".
  illumina-manifest   an Illumina locus manifest CSV: a [Heading] block, then an [Assay] block whose
                      header carries Name, GenomeBuild, Chr and MapInfo, then [Controls].

Run:
  python3 tools/build_marker_map.py affy-annot \\
      GPL28377_Axiom_UKB_WCSG.na35.annot.csv.gz web/public/chip/<name>.tsv.gz \\
      --chip 'UK Biobank Axiom' --url '<where the source was downloaded from>'
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import re
import sys
from datetime import datetime, timezone

# A place the annotation does not give. Affymetrix writes three dashes, Illumina writes 0 or an
# empty cell, and both mean the same thing: this marker has no position in this annotation.
ABSENT = {"", "---", "0", "-", "NA", "n/a"}

# Chromosome names as the reader holds them, after its own `chr` prefix is stripped. A name outside
# this set is not written: a row the reader could not match to a chromosome is an unplaced row, and
# it is recorded as one rather than carried under a name nothing else uses.
CHROMS = {str(n) for n in range(1, 23)} | {"X", "Y", "XY", "MT"}

# Spellings of the mitochondrion and of the pseudoautosomal code that the two vendors use.
CHROM_ALIAS = {"M": "MT", "CHRM": "MT", "MITO": "MT", "23": "X", "24": "Y", "25": "XY", "26": "MT"}


def digest(path: str) -> tuple[int, str]:
    """The source's byte length and sha256, so the map names the exact file it was built from."""
    h = hashlib.sha256()
    n = 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
            n += len(chunk)
    return n, h.hexdigest()


def opened(path: str) -> io.TextIOBase:
    """The source as text, inflating it where it is gzipped. The magic number decides, not the
    name, because a published annotation is served under both spellings."""
    with open(path, "rb") as probe:
        gz = probe.read(2) == b"\x1f\x8b"
    raw = gzip.open(path, "rb") if gz else open(path, "rb")
    return io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")


def chrom_of(cell: str) -> str | None:
    """A chromosome name the reader will match, or None where the annotation gives none."""
    c = cell.strip().upper()
    if c in ABSENT:
        return None
    c = re.sub(r"^CHR", "", c)
    c = CHROM_ALIAS.get(c, c)
    return c if c in CHROMS else None


def pos_of(cell: str) -> int | None:
    """A one-based position, or None. A non-numeric or non-positive cell is an absence, never a 0."""
    c = cell.strip()
    if c in ABSENT:
        return None
    try:
        v = int(float(c))
    except ValueError:
        return None
    return v if v > 0 else None


def read_affy(path: str) -> tuple[list[tuple[str, str | None, int | None]], list[str], list[str]]:
    """An Affymetrix NetAffx annotation CSV.

    The `#%` lines are the file's own declaration of what it is, and the genome-version ones are
    quoted into the map's header: a map whose build rests on a claim nobody can trace is a map
    nobody can check. The claim is recorded and then tested against illegal placements anyway.
    """
    states: list[str] = []
    rows: list[tuple[str, str | None, int | None]] = []
    with opened(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                header = line
                break
            if re.match(r"^#%(chip_type|genome-version|netaffx-annotation)", line):
                states.append(line.strip().lstrip("#%").strip())
        else:
            raise SystemExit(f"{path}: no header row after the comment lines")
        cols = next(csv.reader([header]))
        want = ("Probe Set ID", "Chromosome", "Physical Position")
        try:
            i_id, i_chr, i_pos = (cols.index(c) for c in want)
        except ValueError:
            raise SystemExit(f"{path}: header lacks one of {want}; it has {cols[:8]}")
        for f in csv.reader(fh):
            if not f or len(f) <= max(i_id, i_chr, i_pos):
                continue
            rows.append((f[i_id].strip(), chrom_of(f[i_chr]), pos_of(f[i_pos])))
    return rows, list(want), states


def read_illumina(path: str) -> tuple[list[tuple[str, str | None, int | None]], list[str], list[str]]:
    """An Illumina locus manifest CSV.

    The [Assay] block is the loci; everything after the next bracketed section is controls and
    sentinels, which are not loci and are not written. The manifest states its build per locus, in
    a GenomeBuild column, and every distinct value it states is quoted into the map's header.
    """
    states: list[str] = []
    rows: list[tuple[str, str | None, int | None]] = []
    builds: dict[str, int] = {}
    with opened(path) as fh:
        reader = csv.reader(fh)
        # The rows before [Heading] are the publisher's own banner, not key/value pairs, so they are
        # not quoted as declarations: a provenance header made of misread cells is worse than none.
        heading = False
        for f in reader:
            if f and f[0].strip() == "[Assay]":
                break
            if f and f[0].strip() == "[Heading]":
                heading = True
            elif heading and len(f) > 1 and f[0].strip() and f[1].strip():
                states.append(f"{f[0].strip()} = {f[1].strip()}")
        else:
            raise SystemExit(f"{path}: no [Assay] section")
        cols = next(reader)
        want = ("Name", "Chr", "MapInfo")
        try:
            i_id, i_chr, i_pos = (cols.index(c) for c in want)
        except ValueError:
            raise SystemExit(f"{path}: [Assay] header lacks one of {want}; it has {cols[:8]}")
        i_build = cols.index("GenomeBuild") if "GenomeBuild" in cols else -1
        for f in reader:
            if f and f[0].strip().startswith("["):
                break
            if not f or len(f) <= max(i_id, i_chr, i_pos):
                continue
            if i_build >= 0 and len(f) > i_build:
                b = f[i_build].strip()
                builds[b] = builds.get(b, 0) + 1
            rows.append((f[i_id].strip(), chrom_of(f[i_chr]), pos_of(f[i_pos])))
    for b, n in sorted(builds.items(), key=lambda x: -x[1]):
        states.append(f"GenomeBuild column = {b} on {n} loci")
    return rows, list(want), states


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("kind", choices=("affy-annot", "illumina-manifest"))
    p.add_argument("source")
    p.add_argument("out", help="written gzipped when the name ends .gz")
    p.add_argument("--chip", required=True, help="the chip, spelled as platform.ChipProfile.NAME spells it")
    p.add_argument("--url", required=True, help="where the source was published, so a reader can fetch it again")
    a = p.parse_args()

    rows, cols, states = (read_affy if a.kind == "affy-annot" else read_illumina)(a.source)
    size, sha = digest(a.source)

    # ONE PLACE PER MARKER OR NO PLACE AT ALL. An annotation may carry a marker twice. Two rows
    # agreeing is one place; two rows disagreeing means the annotation does not fix a place, and the
    # marker is written as unplaced rather than resolved by taking whichever came first.
    place: dict[str, tuple[str, int] | None] = {}
    order: list[str] = []
    conflicts = 0
    for ident, chrom, pos in rows:
        if not ident:
            continue
        here = (chrom, pos) if chrom and pos else None
        if ident not in place:
            order.append(ident)
            place[ident] = here
        elif place[ident] != here:
            if place[ident] is not None:
                conflicts += 1
            place[ident] = None

    placed = sum(1 for k in order if place[k] is not None)
    built = datetime.now(timezone.utc).date().isoformat()
    rebuild = f"python3 tools/build_marker_map.py {a.kind} <source> {a.out} --chip {a.chip!r} --url {a.url!r}"
    head = [
        f"# {a.chip} marker map, GRCh37, built from the vendor's published annotation.",
        "#",
        "# NO CHAIN FILE WAS READ. The positions below are the ones the source annotation publishes",
        "# itself; none was lifted from another assembly. See web/src/buildref.ts for why, and",
        "# web/src/USABLE-FORMATS-2026-12-10-rule.md part A for the rule this file is built to.",
        "#",
        f"# source            {a.url}",
        f"# source bytes      {size}",
        f"# source sha256     {sha}",
        f"# columns read      {', '.join(cols)}",
        *[f"# source states     {s}" for s in states],
        f"# source rows       {len(rows)}",
        f"# markers written   {len(order)}",
        f"# placed            {placed}",
        f"# unplaced          {len(order) - placed}  (the annotation gives no chromosome or position,"
        " or gives two that disagree)",
        f"# disagreeing       {conflicts}  markers the annotation places twice, differently",
        f"# built             {built} by tools/build_marker_map.py",
        f"# rebuild           {rebuild}",
        "#",
        "# fileChrom and filePos repeat chrom and pos: the only place this map knows is the one the",
        "# annotation published, so a file carrying its own position is checked against that and",
        "# dropped by name where it disagrees, never silently moved.",
        "marker\tchrom\tpos\tfileChrom\tfilePos",
    ]
    body = io.StringIO()
    body.write("\n".join(head) + "\n")
    for k in order:
        v = place[k]
        body.write(f"{k}\t-\t-\t-\t-\n" if v is None else f"{k}\t{v[0]}\t{v[1]}\t{v[0]}\t{v[1]}\n")
    text = body.getvalue().encode("utf-8")
    if a.out.endswith(".gz"):
        # mtime 0, so rebuilding the same map from the same source gives the same bytes.
        with gzip.GzipFile(a.out, "wb", compresslevel=9, mtime=0) as f:
            f.write(text)
    else:
        with open(a.out, "wb") as f:
            f.write(text)
    print(f"{a.out}: {len(order)} markers, {placed} placed, {len(order) - placed} unplaced, "
          f"{conflicts} disagreeing, {len(text)} bytes of text")
    return 0


if __name__ == "__main__":
    sys.exit(main())
