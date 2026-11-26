#!/usr/bin/env python3
"""Fetch the public arrays the scorecard reads, and check every one by its checksum.

Reads audit/validate/public-arrays.tsv. For each file: one already in the folder with the listed
size and sha256 is kept; otherwise it is downloaded from its listed address to <name>.part, one
file at a time, a partial file resumed with a Range request, then checked and renamed. A file
whose checksum does not match stops the run with the file named, and is left as <name>.part.

GEO serves these files to a plain HTTPS request. If a request is refused (an HTTP error, or a page
in place of the file), nothing is retried: the address is printed so the file can be fetched by
hand into the folder, where the next run checks it like any other.

  usage: python3 -I audit/validate/fetch_public.py <data dir> [--check]
  --check   download nothing; exit 1 if any file is missing or wrong
"""
import hashlib
import sys
import urllib.error
import urllib.request
from pathlib import Path

LIST = Path(__file__).with_name('public-arrays.tsv')
AGENT = 'originmarker-scorecard-fetch'


def entries():
    for line in LIST.read_text().splitlines():
        if line and not line.startswith(('#', 'saved\t')):
            saved, _, url, size, sha = line.split('\t')
            yield saved, url, int(size), sha


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open('rb') as f:
        while b := f.read(1 << 20):
            h.update(b)
    return h.hexdigest()


def good(p: Path, size: int, sha: str) -> bool:
    return p.is_file() and p.stat().st_size == size and sha256(p) == sha


def download(url: str, part: Path, size: int) -> None:
    have = part.stat().st_size if part.exists() else 0
    if have >= size:
        part.unlink(); have = 0
    req = urllib.request.Request(url, headers={'User-Agent': AGENT, **({'Range': f'bytes={have}-'} if have else {})})
    with urllib.request.urlopen(req, timeout=120) as r:  # noqa: S310 - addresses come from the fixed list
        if have and r.status != 206:
            have = 0
        if 'text/html' in r.headers.get('Content-Type', ''):
            raise urllib.error.URLError('the server sent a web page, not the file')
        with part.open('ab' if have else 'wb') as f:
            while b := r.read(1 << 20):
                f.write(b)


def main(argv: list[str]) -> int:
    args = [a for a in argv[1:] if not a.startswith('--')]
    check_only = '--check' in argv
    if len(args) != 1:
        print(__doc__.strip().splitlines()[-2]); return 2
    data = Path(args[0]); data.mkdir(parents=True, exist_ok=True)
    rows = list(entries())
    kept = fetched = 0
    for i, (saved, url, size, sha) in enumerate(rows, 1):
        p = data / saved
        if good(p, size, sha):
            kept += 1; continue
        if p.exists():
            print(f'{saved}: on disk but its size or checksum is not the listed one; move it away and run again')
            return 1
        if check_only:
            print(f'{saved}: missing'); return 1
        part = data / (saved + '.part')
        print(f'[{i}/{len(rows)}] {saved}  {size:,} bytes  {url}', flush=True)
        try:
            download(url, part, size)
        except (urllib.error.URLError, OSError) as e:
            print(f'{saved}: not served ({e}). Fetch {url} by hand into {data} as {saved}, then run again.')
            return 1
        if not good(part, size, sha):
            print(f'{saved}: downloaded, but its size or checksum is not the listed one; left as {part.name}')
            return 1
        part.rename(p); fetched += 1
    print(f'{len(rows)} files checked by sha256: {kept} already there, {fetched} downloaded')
    return 0


if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
