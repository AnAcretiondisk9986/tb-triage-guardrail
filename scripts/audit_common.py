"""Shared, read-only GEO parsers and output conventions for Phase 1."""

import csv
import gzip
import json
import os
import re
import io
import zlib
import struct
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(os.environ.get("TB_TRIAGE_ROOT", Path(__file__).resolve().parents[1]))
RAW, INTERIM, OUT = ROOT / "data" / "raw", ROOT / "data" / "interim", ROOT / "manifests"
DEV = ("GSE19491", "GSE37250", "GSE42834", "GSE83456", "GSE28623")
E3 = 'E-MTAB-8290'
ROLES = dict.fromkeys(DEV, "Development/LOCO") | {
    "GSE107991": "Technical pairing", "GSE107994": "Frozen E1", "GSE39939": "Frozen E2a",
    "GSE39940": "Frozen E2b", E3: "Frozen E3",
}
PLATFORMS = dict(zip(ROLES, ("GPL6947", "GPL10558", "GPL10558", "GPL10558", "GPL4133", "GPL20301", "GPL20301", "GPL10558", "GPL10558", "Ensembl release 95; no GPL")))
CHILDREN = {"GSE19491": ("GSE19435", "GSE19439", "GSE19442", "GSE19443", "GSE19444", "GSE22098"),
            "GSE42834": ("GSE42825", "GSE42826", "GSE42827", "GSE42830", "GSE42831", "GSE42832")}
RNA_FILES = {
    "GSE107991": "GSE107991_edgeR_normalized_Berry_London.xlsx",
    "GSE107994": "GSE107994_edgeR_normalized_Leicester_with_progressor_longitudinal.xlsx",
}
GSM = re.compile(r"GSM[0-9]+\Z")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(name, fields, rows, folder=OUT):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / name
    temp = path.with_suffix(path.suffix + ".part")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def as_json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def verified_files():
    source = OUT / "raw_files_sha256.csv"
    if not source.exists():
        return {}
    return {Path(row["path"]).name: row for row in read_csv(source) if row["status"] == "verified"}


def matrix_files(acc, pins):
    return [RAW / name for name in sorted(pins) if re.fullmatch(rf"{acc}(?:-GPL\d+)?_series_matrix\.txt\.gz", name)]


@dataclass
class Series:
    series: dict
    samples: dict
    matrix_ids: list


def parse_series(path, prefix_only=False):
    series = defaultdict(list)
    sample_fields = defaultdict(list)
    matrix_ids = []
    stream = (io.StringIO(zlib.decompressobj(31).decompress(path.read_bytes()).decode('utf-8', 'replace')) if prefix_only
              else gzip.open(path, "rt", encoding="utf-8", newline=""))
    with stream as source:
        rows = csv.reader(source, delimiter="\t")
        for row in rows:
            if not row:
                continue
            key, *values = row
            if key.startswith("!Series_"):
                series[key[8:]].extend(values)
            elif key.startswith("!Sample_"):
                sample_fields[key[8:]].append(values)
            elif key == "!series_matrix_table_begin":
                header = next(rows)
                if header[0] != "ID_REF" or len(set(header[1:])) != len(header[1:]) or not all(GSM.fullmatch(col) for col in header[1:]):
                    raise ValueError(f"{path.name}: malformed matrix GSM header")
                first = next(rows)
                if first != ["!series_matrix_table_end"]:
                    if len(first) != len(header):
                        raise ValueError(f"{path.name}: first expression row width does not match header")
                    matrix_ids = header[1:]
                break
    gsm_headers = sample_fields["geo_accession"]
    if len(gsm_headers) != 1:
        raise ValueError(f"{path.name}: expected one GEO accession row")
    ids = gsm_headers[0]
    if not ids or len(ids) != len(set(ids)) or not all(GSM.fullmatch(gsm) for gsm in ids):
        raise ValueError(f"{path.name}: missing or duplicate GSMs in metadata")
    if any(len(values) != len(ids) for repeats in sample_fields.values() for values in repeats):
        raise ValueError(f"{path.name}: sample metadata row width does not match GSM header")
    samples = {}
    for index, gsm in enumerate(ids):
        fields = {key: [values[index] for values in repeats] for key, repeats in sample_fields.items()}
        chars = defaultdict(list)
        for key in ("characteristics_ch1", "characteristics_ch2"):
            for value in fields.get(key, []):
                label, sep, detail = value.partition(":")
                chars[(key[-3:] + ":" + label.strip().lower()) if sep else key].append(detail.strip() if sep else value)
        samples[gsm] = {"fields": fields, "characteristics": dict(chars)}
    return Series(dict(series), samples, matrix_ids)


def normalize_id(value):
    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value).strip()


def field(sample, name):
    return " | ".join(dict.fromkeys(value for value in sample["fields"].get(name, []) if value.strip()))


def characteristic(sample, *names, channel="ch1"):
    return " | ".join(dict.fromkeys(value for name in names for value in sample["characteristics"].get(f"{channel}:{name}", []) if value.strip()))


def geo_url(acc):
    return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}"


def soft_record(acc, pins):
    filename = f"{acc}_series_record.txt"
    if filename not in pins:
        return {}
    values = defaultdict(list)
    for line in (RAW / filename).read_text(encoding="utf-8").splitlines():
        key, sep, value = line.partition(" = ")
        if sep and key.startswith("!Series_"):
            values[key[8:]].append(value)
    return dict(values)


def xlsx_header(acc, pins):
    from openpyxl import load_workbook

    name = RNA_FILES[acc]
    if name not in pins:
        return None
    book = load_workbook(RAW / name, read_only=True, data_only=True)
    try:
        sheet = book.active
        return sheet.title, [normalize_id(value) for value in next(sheet.values)]
    finally:
        book.close()


def acs_sample_key(title):
    match = re.fullmatch(r"(?:TB progressor|Control|Healthy control|Non-progressor)\s*\((.*)\)", title, re.IGNORECASE)
    return match.group(1).strip() if match else title


def junction_headers(pins):
    full_name = RNA_FILES['GSE79362']
    keys = ('book', 'shared_strings', 'sheet1_prefix', 'sheet2_prefix')
    filenames = {key: f'GSE79362_xlsx_{key}.partbin' for key in keys}
    if full_name in pins:
        from openpyxl import load_workbook

        book = load_workbook(RAW / full_name, read_only=True, data_only=True)
        try:
            if book.sheetnames != ['Sheet1', 'Sheet2']:
                raise ValueError('Unexpected E3 workbook sheets')
            result = []
            for sheet in book:
                header = [normalize_id(value) for value in next(sheet.values)]
                if header[:6] != ['entry', 'strand', 'chr', 'start', 'end', 'gene']:
                    raise ValueError(f'Unexpected E3 junction annotation columns for {sheet.title}')
                result.append((sheet.title, sheet.calculate_dimension(), header[6:]))
            return result
        finally:
            book.close()
    if not set(filenames.values()) <= pins.keys():
        return []

    def unpack(key):
        payload = (RAW / filenames[key]).read_bytes()
        signature, _, flags, method, _, _, _, _, _, name_len, extra_len = struct.unpack_from('<4s5H3I2H', payload)
        if signature != b'PK\x03\x04' or method != 8 or flags & 1:
            raise ValueError(f'Unsupported XLSX ZIP local record: {key}')
        return zlib.decompressobj(-15).decompress(payload[30 + name_len + extra_len:], 12_000_000)

    ns = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    members = ET.fromstring(unpack('book')).findall(f'.//{ns}sheet')
    if [node.attrib['name'] for node in members] != ['Sheet1', 'Sheet2']:
        raise ValueError('Unexpected E3 workbook sheets')
    strings = [''.join(cell.itertext()) for cell in ET.fromstring(unpack('shared_strings'))]
    results = []
    for sheet in ('Sheet1', 'Sheet2'):
        content = unpack(sheet.lower() + '_prefix')
        dimension = re.search(rb'<dimension ref="([A-Z]+[0-9]+:[A-Z]+[0-9]+)"', content)
        header = re.search(rb'<row r="1"[^>]*>.*?</row>', content, re.DOTALL)
        if not dimension or not header:
            raise ValueError(f'Incomplete workbook header for {sheet}')
        values = [strings[int(cell[0].text)] if cell.get('t') == 's' else cell[0].text for cell in ET.fromstring(header.group())]
        if values[:6] != ['entry', 'strand', 'chr', 'start', 'end', 'gene']:
            raise ValueError(f'Unexpected E3 junction annotation columns for {sheet}')
        results.append((sheet, dimension.group(1).decode('ascii'), values[6:]))
    return results


def rna_sample_keys(acc, header, samples):
    aliases = {gsm: [field(sample, "title")] for gsm, sample in samples.items()}
    columns = defaultdict(list)
    for index, value in enumerate(header):
        if value:
            columns[value.casefold()].append(index)
    key_map = {}
    for gsm, names in aliases.items():
        matches = {index for name in names if name for index in columns.get(name.casefold(), [])}
        if len(matches) == 1:
            key_map[gsm] = matches.pop()
        elif matches:
            raise ValueError(f"{acc}: ambiguous expression header join for {gsm}")
    if len(set(key_map.values())) != len(key_map):
        raise ValueError(f"{acc}: more than one GSM mapped to an expression column")
    return key_map
