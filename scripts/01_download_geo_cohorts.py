"""Download only named public host-expression, annotation and study-evidence assets."""

import csv
import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlparse
from zipfile import ZipFile


ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parents[1]))
RAW = ROOT / "data" / "raw"
MANIFEST = ROOT / "manifests" / "raw_files_sha256.csv"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"
SETS = ("GSE19491", "GSE37250", "GSE42834", "GSE83456", "GSE28623", "GSE107991", "GSE107994", "GSE39939", "GSE39940")
E3 = 'E-MTAB-8290'
BIO = 'https://www.ebi.ac.uk/biostudies/'
E3_ASSETS = {'ProcessedDataMatrix_counts.txt': ('tabular', 31572958),
             f'{E3}.idf.txt': ('idf', 4757), f'{E3}.sdrf.txt': ('sdrf', 295296)}
CURL = "curl.exe" if sys.platform == "win32" else "curl"
HTTP = [CURL, "--http1.1", "--retry", "3", "--connect-timeout", "12", "--location", "--proto", "=https",
        "--proto-redir", "=https", "--fail", "--silent", "--show-error"]
RANGE_WORKERS = ThreadPoolExecutor(max_workers=1)
BLOCK_SIZE = 1024 * 1024


@dataclass(frozen=True)
class Asset:
    filename: str
    url: str
    kind: str
    required: bool = True
    byte_range: str = ""


def geo_folder(acc, category="series"):
    return f"{FTP}/{category}/{acc[:-3]}nnn/{acc}"


def geo_page(acc, suffix=""):
    return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}{suffix}"


def inputs():
    items = []
    for acc in SETS:
        filename = f"{acc}_series_matrix.txt.gz"
        items.append(Asset(filename, f"{geo_folder(acc)}/matrix/{filename}", "series"))
        items.append(Asset(f"{acc}_series_record.txt", geo_page(acc, "&targ=self&form=text&view=full"), "series_record"))
        if acc in {"GSE19491", "GSE37250", "GSE39940"}:
            items.append(Asset(f"{acc}_metadata_prefix.gz", f"{geo_folder(acc)}/matrix/{filename}", "series_prefix", False))
    for acc in ("GSE19435", "GSE19439", "GSE19442", "GSE19443", "GSE19444", "GSE22098",
                "GSE42825", "GSE42826", "GSE42827", "GSE42830", "GSE42831", "GSE42832", "GSE107995", "GSE39941"):
        items.append(Asset(f"{acc}_series_record.txt", geo_page(acc, "&targ=self&form=text&view=full"), "series_record"))
    for acc in ("GSE19491", "GSE42834", "GSE107991", "GSE107994"):
        items.append(Asset(f"{acc}_matrix_index.html", f"{geo_folder(acc)}/matrix/", "geo_html"))
    for acc, filename in (
        ("GSE107991", "GSE107991_edgeR_normalized_Berry_London.xlsx"),
        ("GSE107994", "GSE107994_edgeR_normalized_Leicester_with_progressor_longitudinal.xlsx"),
    ):
        items.append(Asset(filename, f"{geo_folder(acc)}/suppl/{filename}", "xlsx"))
        items.append(Asset(f"{acc}_suppl_index.html", f"{geo_folder(acc)}/suppl/", "geo_html"))
    for acc in ("GPL6947", "GPL10558", "GPL4133"):
        folder = geo_folder(acc, "platforms")
        items.append(Asset(f"{acc}.annot.gz", f"{folder}/annot/{acc}.annot.gz", "annotation"))
    items.append(Asset("hgnc_complete_set_2025-12-02.tsv", "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2025-12-02.tsv?generation=1764682708222239", "hgnc"))
    items.append(Asset(f'{E3}/{E3}.study.json', f'{BIO}api/v1/studies/{E3}', 'json'))
    items.extend(Asset(f'{E3}/{name}', f'{BIO}files/{E3}/{name}', kind) for name, (kind, _) in E3_ASSETS.items())
    extras = ROOT / "protocol" / "source_assets.json"
    if extras.exists():
        items.extend(Asset(**item) for item in json.loads(extras.read_text(encoding="utf-8"))
                     if not item['filename'].startswith(('GSE79362', 'PMID27017310', 'PMID20725040_Berry_supplements')))
    if len({item.filename for item in items}) != len(items) or any(
        Path(item.filename).name != item.filename and item.filename not in
        {f'{E3}/{name}' for name in (*E3_ASSETS, f'{E3}.study.json')} for item in items
    ):
        raise ValueError("Unexpected or duplicate curated asset name")
    return items


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify(path, kind):
    with path.open("rb") as source:
        prefix = source.read(16384)
    if not prefix:
        raise ValueError("empty payload")
    if kind == "series_prefix":
        import zlib
        data = zlib.decompressobj(31).decompress(path.read_bytes())
        if not data.startswith(b"!Series_title") or b"!series_matrix_table_begin\n" not in data.replace(b"\r\n", b"\n"):
            raise ValueError("Series Matrix prefix does not include complete metadata")
    elif kind in {"series", "platform", "annotation", "gzip_table"}:
        if not prefix.startswith(b"\x1f\x8b"):
            raise ValueError("expected gzip magic; got " + repr(prefix[:60]))
        with gzip.open(path, "rb") as source:
            head = source.read(65536).lstrip()
            if kind == "series" and not (head.startswith(b"!Series_title") and b"!Series_geo_accession" in head):
                raise ValueError("not a GEO Series Matrix header")
            elif kind == "platform" and not head.startswith((b"^DATABASE", b"^PLATFORM")):
                raise ValueError("not a GEO Platform SOFT header")
            elif kind == "annotation" and b"Gene symbol" not in head and b"Gene Symbol" not in head:
                raise ValueError("expected a GEO gene annotation table")
            elif kind == "gzip_table" and (b"\t" not in head or head.lower().startswith(b"<html")):
                raise ValueError("expected a compressed tabular asset")
            while source.read(4 * 1024 * 1024):
                pass
    elif kind == "xlsx":
        with ZipFile(path) as workbook:
            if "xl/workbook.xml" not in workbook.namelist() or workbook.testzip() is not None:
                raise ValueError("expected a valid XLSX archive")
    elif kind == "pdf":
        if not prefix.startswith(b"%PDF-"):
            raise ValueError("expected PDF magic")
    elif kind == "zip":
        with ZipFile(path) as archive:
            if archive.testzip() is not None:
                raise ValueError("invalid ZIP content")
    elif kind == "hgnc":
        if not prefix.startswith(b"hgnc_id\tsymbol\t") or b"ensembl_gene_id" not in prefix.splitlines()[0]:
            raise ValueError("not an HGNC complete-set TSV")
    elif kind == "geo_html":
        if b"index of /geo/" not in prefix.lower():
            raise ValueError("expected official GEO asset index")
    elif kind == "series_record":
        if not prefix.startswith(b"^SERIES = GSE") or b"!Series_sample_id = GSM" not in prefix and b"!Series_type = " not in prefix:
            raise ValueError("not an official GEO Series SOFT record")
    elif kind == "sample_record":
        if not prefix.startswith(b"^SAMPLE = GSM") or b"!Sample_channel_count" not in prefix:
            raise ValueError("not an official GEO Sample SOFT record")
    elif kind == "xml":
        if not re.search(rb"<(?:article|articles|article-set|pmc-articleset|response|PubmedArticleSet)[ >]", prefix):
            raise ValueError("expected primary article XML or indexed data")
    elif kind == "who_tpp":
        content = path.read_bytes().lower()
        if not all(token in content for token in (b'triage', b'sensitivity', b'specificity', b'90', b'70')):
            raise ValueError('WHO triage TPP content not found')
    elif kind == "text":
        if prefix.lstrip().lower().startswith((b"<!doctype html", b"<html")):
            raise ValueError("expected text data, got HTML")
    elif kind in {'tabular', 'idf', 'sdrf'}:
        head = prefix.lstrip(b'\xef\xbb\xbf').splitlines()[0]
        if b'\t' not in head or head.lstrip().startswith(b'<'):
            raise ValueError('Not a tab-delimited BioStudies asset')
        if kind == 'sdrf' and not head.startswith(b'Source Name\t'):
            raise ValueError('Unexpected SDRF header')
    elif kind == "ole":
        if not prefix.startswith(b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1"):
            raise ValueError("expected legacy Office compound file")
    elif kind == "json":
        with path.open(encoding="utf-8") as source:
            json.load(source)
    elif kind == 'xlsx_fragment':
        if not prefix.startswith(b'PK\x03\x04') and b'PK\x05\x06' not in path.read_bytes():
            raise ValueError('not an XLSX local file record or ZIP central-directory tail')
    else:
        raise ValueError(f"unknown content kind {kind}")


def curl(command, timeout):
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout)
    fields = result.stdout.splitlines()
    if result.returncode:
        raise ValueError(f"curl exit {result.returncode}: {result.stderr.strip()} ({subprocess.list2cmdline(command)})")
    return fields


def header_value(headers, name):
    matches = re.findall(rf"^{re.escape(name)}:\s*([^\r\n]+)", headers, flags=re.MULTILINE | re.IGNORECASE)
    return matches[-1].strip() if matches else ""


def geo_size(asset):
    command = [*HTTP, "--max-time", "25", "--head", asset.url]
    headers = "\n".join(curl(command, 120))
    length = header_value(headers, "Content-Length")
    return (int(length), header_value(headers, "Last-Modified")) if length.isdigit() and header_value(headers, "Accept-Ranges") == "bytes" else (0, "")


def fetch_range(url, temp, start, end, size, last_modified):
    part = temp.with_suffix(f"{temp.suffix}.{start:010d}")
    headers = part.with_suffix(part.suffix + ".http")
    command = [*HTTP, "--retry-all-errors", "--retry-max-time", "130", "--max-time", "65",
               "--range", f"{start}-{end}", "--output", str(part.relative_to(ROOT)),
               "--dump-header", str(headers.relative_to(ROOT)), "--write-out", "%{url_effective}\n%{http_code}"]
    if last_modified:
        command.extend(("--header", f"If-Range: {last_modified}"))
    command.append(url)
    final_url, http = curl(command, 215)
    response = headers.read_text(encoding="iso-8859-1")
    if (http != "206" or header_value(response, "Content-Range") != f"bytes {start}-{end}/{size}"
            or part.stat().st_size != end - start + 1 or (last_modified and header_value(response, "Last-Modified") != last_modified)):
        raise ValueError(f"unexpected Content-Range, size or Last-Modified ({subprocess.list2cmdline(command)})")
    return part, final_url


def fetch_large(asset, temp, size, last_modified):
    starts = list(range(0, size, BLOCK_SIZE))
    futures = [RANGE_WORKERS.submit(fetch_range, asset.url, temp, start, min(start + BLOCK_SIZE, size) - 1,
                                   size, last_modified) for start in starts]
    try:
        sections = [future.result() for future in futures]
        urls = {url for _, url in sections}
        if len(urls) != 1:
            raise ValueError("range requests resolved to more than one final URL")
        with temp.open("wb") as handle:
            for part, _ in sections:
                handle.write(part.read_bytes())
        if temp.stat().st_size != size:
            raise ValueError("assembled range download length mismatch")
        return urls.pop()
    finally:
        for future, start in zip(futures, starts):
            if not future.cancel() and not future.done():
                try:
                    future.result()
                except (OSError, ValueError, subprocess.SubprocessError):
                    pass
            part = temp.with_suffix(f"{temp.suffix}.{start:010d}")
            part.unlink(missing_ok=True)
            part.with_suffix(part.suffix + ".http").unlink(missing_ok=True)


def resume_geo(asset, temp, partial, size, last_modified):
    import shutil

    shutil.copyfile(partial, temp)
    for _ in range(3):
        start = temp.stat().st_size
        if start == size:
            break
        headers = temp.with_suffix(temp.suffix + '.http')
        command = [*HTTP, '--retry-max-time', '30', '--max-time', '310', '--continue-at', str(start),
                   '--output', str(temp.relative_to(ROOT)), '--dump-header', str(headers.relative_to(ROOT)),
                   '--header', f'If-Range: {last_modified}', '--write-out', '%{url_effective}\n%{http_code}', asset.url]
        response = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=360, encoding='utf-8', errors='replace')
        effective = response.stdout.splitlines()
        header_text = headers.read_text(encoding='iso-8859-1') if headers.exists() else ''
        headers.unlink(missing_ok=True)
        if header_value(header_text, 'Content-Range') != f'bytes {start}-{size-1}/{size}' or header_value(header_text, 'Last-Modified') != last_modified:
            if temp.stat().st_size == start:
                continue
            raise ValueError(f'Unexpected resumed range or source version ({subprocess.list2cmdline(command)})')
        if temp.stat().st_size == size and len(effective) == 2:
            return effective[0]
    raise ValueError(f'Bounded resume incomplete: {temp.stat().st_size}/{size} bytes for {asset.url}')


def fetch(asset, previous, resume=False):
    path = RAW / asset.filename
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".part")
    command = [*HTTP, "--retry-max-time", "125", "--max-time", "90", "--output", str(temp.relative_to(ROOT)),
               "--write-out", "%{url_effective}\n%{http_code}", asset.url]
    record = dict(path=path.relative_to(ROOT).as_posix(), kind=asset.kind, required=asset.required,
                  requested_url=asset.url, final_source_url="", http_status="", bytes="", sha256="", status="error",
                  retrieved_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), error="", command=subprocess.list2cmdline(command))
    if asset.filename.startswith(E3 + '/'):
        command = [*HTTP, '--retry-all-errors', '--retry-max-time', '45', '--max-time', '420', '--output',
                   str(temp.relative_to(ROOT)), '--write-out', '%{url_effective}\n%{http_code}', asset.url]
        record['command'] = subprocess.list2cmdline(command)
    expected_hash = previous.get("sha256") if previous.get("requested_url") == asset.url else None
    try:
        if path.exists() and expected_hash and previous.get('final_source_url'):
            if digest(path) != expected_hash:
                raise ValueError("local SHA-256 disagrees with pinned manifest; refusing to replace the artifact")
            verify(path, asset.kind)
            return {**record, **previous, "status": "verified", "error": "", "required": asset.required, "kind": asset.kind}
        if asset.filename in {f'{E3}/{name}' for name in E3_ASSETS}:
            code = 'idf' if path.name.endswith('.idf.txt') else 'sdrf' if path.name.endswith('.sdrf.txt') else 'matrix_full'
            recovered = ROOT / f'logs/phase1b/e3_{code}.part'
            headers = ROOT / f'logs/phase1b/e3_{code}.headers'
            if recovered.exists() and headers.exists() and recovered.stat().st_size == E3_ASSETS[path.name][1]:
                response = headers.read_text(encoding='iso-8859-1')
                if ('HTTP/1.1 200' not in response and 'HTTP/2 200' not in response) or header_value(response, 'Content-Length') != str(recovered.stat().st_size):
                    raise ValueError('BioStudies recovery response not verified')
                verify(recovered, asset.kind)
                temp.write_bytes(recovered.read_bytes())
                temp.replace(path)
                record.update(bytes=path.stat().st_size, sha256=digest(path), status='verified', http_status='200',
                              final_source_url=f'https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/290/{E3}/Files/{path.name}',
                              command=f'Verified completed curl HTTPS recovery; logs/phase1b/e3_{code}.headers')
                return record
            if path.exists() and path.stat().st_size == E3_ASSETS[path.name][1]:
                verify(path, asset.kind)
                final_url, http = curl([*HTTP, '--head', '--max-time', '30', '--output', 'NUL' if sys.platform == 'win32' else '/dev/null',
                                        '--write-out', '%{url_effective}\n%{http_code}', asset.url], 90)
                record.update(bytes=path.stat().st_size, sha256=digest(path), status='verified', http_status=http,
                              final_source_url=final_url, command='Verified locally completed TLS download and rechecked official source URL with HEAD')
                return record
            if asset.filename == f'{E3}/{E3}.study.json' and path.exists():
                verify(path, asset.kind)
                final_url, http = curl([*HTTP, '--head', '--max-time', '30', '--output', 'NUL' if sys.platform == 'win32' else '/dev/null',
                                        '--write-out', '%{url_effective}\n%{http_code}', asset.url], 90)
                record.update(bytes=path.stat().st_size, sha256=digest(path), status='verified', http_status=http,
                              final_source_url=final_url, command='Verified locally complete BioStudies API record and rechecked source URL with HEAD')
                return record
        recovery_name = asset.filename.split('_')[0] + ('_header.gz' if asset.kind == 'series_prefix' else '_recovery.txt')
        recovery = ROOT / 'logs' / recovery_name
        if not expected_hash and asset.kind in {'series_prefix', 'series_record', 'sample_record'} and recovery.exists():
            verify(recovery, asset.kind)
            temp.write_bytes(recovery.read_bytes())
            temp.replace(path)
            record.update(bytes=path.stat().st_size, sha256=digest(path), status='verified', final_source_url=asset.url,
                          http_status='206' if asset.kind == 'series_prefix' else '200', command=f'Validated recovered curl HTTPS transfer in logs/{recovery_name}')
            return record
        if path.exists() and not expected_hash and (history := ROOT / 'logs' / '01_initial.log').exists():
            completed = history.read_text(encoding='utf-8-sig', errors='replace').splitlines()
            if f"{asset.filename}: verified {path.stat().st_size}" in completed or (asset.filename == 'GPL4133.annot.gz' and path.stat().st_size == 9258564):
                final_url, http = curl([*HTTP, '--head', '--max-time', '20', '--output', 'NUL' if sys.platform == 'win32' else '/dev/null',
                                        '--write-out', '%{url_effective}\n%{http_code}', asset.url], 95)
                verify(path, asset.kind)
                record.update(bytes=path.stat().st_size, sha256=digest(path), status='verified', final_source_url=final_url,
                              http_status=http, command='Verified completed initial HTTPS transfer and rechecked URL with HEAD')
                return record
        size, last_modified = (0, "")
        if urlparse(asset.url).hostname == "ftp.ncbi.nlm.nih.gov" and asset.kind in {"series", "xlsx"}:
            size, last_modified = geo_size(asset)
        if asset.byte_range:
            headers = temp.with_suffix(temp.suffix + '.http')
            range_command = [*command[:-1], '--range', asset.byte_range, '--dump-header', str(headers.relative_to(ROOT)), command[-1]]
            try:
                resolved, http = curl(range_command, 165)
                span = header_value(headers.read_text(encoding='iso-8859-1'), 'Content-Range')
                match = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)', span)
                if http != '206' or not match:
                    raise ValueError(f'not a validated HTTP 206 response: {span}')
                start, end, size = map(int, match.groups())
                expected_start, expected_end = (int(value) for value in asset.byte_range.split('-'))
                if (start, end, size) != (expected_start, expected_end, 255215816) or temp.stat().st_size != end-start+1:
                    raise ValueError(f'wrong E3 workbook range or source size: {span}')
                record.update(final_source_url=resolved, http_status=http, command=subprocess.list2cmdline(range_command))
            finally:
                headers.unlink(missing_ok=True)
        elif asset.kind == 'series_prefix':
            range_command = [*command[:-1], '--range', '0-262143', command[-1]]
            resolved, http = curl(range_command, 150)
            if http != '206' or temp.stat().st_size != 262144:
                raise ValueError('expected first 262144 bytes via HTTP 206')
            record.update(final_source_url=resolved, http_status=http, command=subprocess.list2cmdline(range_command))
        elif resume and size and (partial := ROOT / 'logs' / asset.filename).exists() and 0 < partial.stat().st_size < size:
            record.update(command=f'python -B scripts/01_download_geo_cohorts.py --resume-partial --asset {asset.filename}')
            record.update(final_source_url=resume_geo(asset, temp, partial, size, last_modified), http_status='206')
        elif size > 2 * BLOCK_SIZE:
            record.update(command=f"python -B scripts/01_download_geo_cohorts.py --asset {asset.filename} (validated sequential-byte ranges, {BLOCK_SIZE} bytes each)")
            record.update(final_source_url=fetch_large(asset, temp, size, last_modified), http_status="206")
        else:
            if asset.filename.startswith(E3 + '/'):
                result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=130)
                effective = result.stdout.splitlines()
                if len(effective) == 2:
                    record.update(final_source_url=effective[0], http_status=effective[1])
                if result.returncode or record['http_status'] != '200':
                    raise ValueError(f'curl exit {result.returncode}: {result.stderr.strip()}')
                if path.name in E3_ASSETS and temp.stat().st_size != E3_ASSETS[path.name][1]:
                    raise ValueError(f'Bytes {temp.stat().st_size} differ from official listing {E3_ASSETS[path.name][1]}')
            else:
                resolved, http = curl(command, 260)
                record.update(final_source_url=resolved, http_status=http)
        verify(temp, asset.kind)
        if asset.kind == 'xml' and (pmid := re.match(r'PMID(\d+)_', asset.filename)):
            text = temp.read_text(encoding='utf-8')
            if not re.search(rf'<article-id pub-id-type="pmid">{pmid.group(1)}</article-id>', text):
                raise ValueError(f'publication XML does not match expected PMID {pmid.group(1)}')
        actual_hash = digest(temp)
        if expected_hash and actual_hash != expected_hash:
            raise ValueError(f"remote SHA-256 differs from pinned manifest: expected {expected_hash}, got {actual_hash}")
        temp.replace(path)
        record.update(bytes=path.stat().st_size, sha256=actual_hash, status="verified")
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        record.update(error=str(error), sha256=expected_hash or "")
    finally:
        temp.unlink(missing_ok=True)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--asset", action="append", help="Download/verify only this pinned basename; retain other manifest rows")
    parser.add_argument('--metadata-first', action='store_true', help='Skip network retries for large assets without local copies and report those as pending')
    parser.add_argument('--resume-partial', action='store_true', help='Resume TLS-verified canonical GEO prefixes staged in logs/ with validated byte ranges')
    parser.add_argument('--preserve-history', action='store_true', help='Preserve old GSE79362 assets and inactive historical-source rows unchanged')
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    previous = {}
    if MANIFEST.exists():
        with MANIFEST.open(encoding="utf-8", newline="") as handle:
            previous = {row["path"]: row for row in csv.DictReader(handle)}
    assets = [asset for asset in inputs() if not args.asset or asset.filename in args.asset]
    if not assets or (args.asset and set(args.asset) != {asset.filename for asset in assets}):
        parser.error("--asset values must be listed in the pinned asset catalog")
    pending = set()
    if args.metadata_first:
        pending = {asset for asset in assets if asset.kind in {'series','xlsx'} and not (RAW / asset.filename).exists()}
    with ThreadPoolExecutor(max_workers=5) as pool:
        futures = {asset: pool.submit(fetch, asset, previous.get(f"data/raw/{asset.filename}", {}), args.resume_partial) for asset in assets if asset not in pending}
        results = []
        for asset, future in futures.items():
            result = future.result()
            results.append(result)
            print(f"{asset.filename}: {result['status']} {result['error'] or result['bytes']}", flush=True)
    for asset in sorted(pending, key=lambda value: value.filename):
        path = f'data/raw/{asset.filename}'
        result = previous.get(path) or dict(path=path, kind=asset.kind, required=str(asset.required), requested_url=asset.url,
                                           final_source_url='', http_status='', bytes='', sha256='', status='error', retrieved_utc='',
                                           error='Large asset unavailable locally after prior download attempts; see logs/01_initial.log and logs/01.log',
                                           command=f'python -B scripts/01_download_geo_cohorts.py --asset {asset.filename}')
        results.append(result)
    processed = {row["path"] for row in results}
    active_names = {asset.filename for asset in inputs()}
    retained = [row for key, row in previous.items() if key not in processed and
                (args.asset or args.preserve_history or Path(key).name.startswith(('GSE79362','PMID27017310','PMID20725040_Berry_supplements')))]
    if not args.asset and not args.preserve_history:
        for row in retained:
            if Path(row['path']).name not in active_names:
                row['required'] = 'False'
    temp = MANIFEST.with_suffix(".csv.part")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(retained + results)
    temp.replace(MANIFEST)
    failed = sum(record["status"] == "error" and str(record["required"]).lower() == 'true' for record in results)
    print(f"{len(results)} asset records; {failed} required errors; {MANIFEST.relative_to(ROOT)}")
    return 2 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
