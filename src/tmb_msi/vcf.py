"""Minimal, dependency-free VCF reader (plain text or gzip/BGZF)."""

from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterator, List, Optional, TextIO, Tuple

_INFO_RE = re.compile(r"^##INFO=<ID=([^,>]+),Number=([^,>]+),Type=([^,>]+)")
_CSQ_FORMAT_RE = re.compile(r"Format:\s*([^\"]+)")


def open_text(path) -> TextIO:
    """Open a text file that may be gzip/BGZF compressed."""
    path = Path(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8")
    return open(path, "r", encoding="utf-8")


@dataclass
class VcfHeader:
    meta: List[str] = field(default_factory=list)
    info: Dict[str, Dict[str, str]] = field(default_factory=dict)
    samples: List[str] = field(default_factory=list)
    csq_fields: Optional[List[str]] = None
    csq_key: Optional[str] = None
    tumor_sample: Optional[str] = None
    normal_sample: Optional[str] = None

    def info_number(self, key: str) -> Optional[str]:
        d = self.info.get(key)
        return d["Number"] if d else None


@dataclass
class VcfRecord:
    chrom: str
    pos: int
    id: str
    ref: str
    alts: List[str]
    qual: str
    filters: List[str]
    info: Dict[str, object]
    format_keys: List[str]
    sample_values: Dict[str, Dict[str, str]]

    @property
    def is_pass(self) -> bool:
        return self.filters == ["PASS"]


def parse_header_line(header: VcfHeader, line: str) -> None:
    header.meta.append(line)
    m = _INFO_RE.match(line)
    if m:
        key, number, typ = m.groups()
        header.info[key] = {"Number": number, "Type": typ}
        # VEP writes its annotation as INFO/CSQ (or a user-chosen key) whose
        # description ends with "Format: Allele|Consequence|...".
        if key == "CSQ" or "Ensembl VEP" in line:
            fm = _CSQ_FORMAT_RE.search(line)
            if fm:
                header.csq_key = key
                header.csq_fields = fm.group(1).strip().rstrip(">").strip().split("|")
        return
    if line.startswith("##tumor_sample="):
        header.tumor_sample = line.split("=", 1)[1].strip()
    elif line.startswith("##normal_sample="):
        header.normal_sample = line.split("=", 1)[1].strip()


def parse_info(text: str) -> Dict[str, object]:
    info: Dict[str, object] = {}
    if text in (".", ""):
        return info
    for item in text.split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            info[k] = v
        else:
            info[item] = True
    return info


def parse_record(line: str, samples: List[str]) -> VcfRecord:
    cols = line.rstrip("\n\r").split("\t")
    if len(cols) < 8:
        raise ValueError(f"Malformed VCF line (fewer than 8 columns): {line[:80]}")
    chrom, pos, vid, ref, alt, qual, filt, info = cols[:8]
    fmt_keys: List[str] = []
    sample_values: Dict[str, Dict[str, str]] = {}
    if len(cols) > 9:
        fmt_keys = cols[8].split(":")
        for name, raw in zip(samples, cols[9:]):
            values = raw.split(":")
            sample_values[name] = {k: (values[i] if i < len(values) else ".") for i, k in enumerate(fmt_keys)}
    filters = ["PASS"] if filt == "PASS" else ([] if filt == "." else filt.split(";"))
    return VcfRecord(
        chrom=chrom,
        pos=int(pos),
        id=vid,
        ref=ref.upper(),
        alts=[a.upper() if not a.startswith("<") else a for a in alt.split(",")],
        qual=qual,
        filters=filters,
        info=parse_info(info),
        format_keys=fmt_keys,
        sample_values=sample_values,
    )


def read_vcf(path) -> Tuple[VcfHeader, Iterator[VcfRecord]]:
    """Return the parsed header and an iterator over records."""
    fh = open_text(path)
    header = VcfHeader()
    first_record: Optional[str] = None
    for line in fh:
        if line.startswith("##"):
            parse_header_line(header, line.rstrip("\n\r"))
        elif line.startswith("#CHROM"):
            cols = line.rstrip("\n\r").split("\t")
            header.samples = cols[9:]
        elif line.strip():
            first_record = line
            break
    if not header.samples and first_record is None and not header.meta:
        fh.close()
        raise ValueError(f"{path}: not a VCF file (no header)")

    def records() -> Iterator[VcfRecord]:
        try:
            if first_record is not None:
                yield parse_record(first_record, header.samples)
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    yield parse_record(line, header.samples)
        finally:
            fh.close()

    return header, records()
