"""Build the per-allele annotation table used by the TMB and report code.

The pipeline this toolkit comes from produces a merged ANNOVAR + VEP table. This module
builds the same columns directly from an annotated Mutect2 VCF, so the toolkit can run on
any VCF annotated with VEP (CSQ) and/or ANNOVAR (table_annovar -vcfinput):

  CHROM POS REF ALT FILTER AS_FilterStatus AD_REF AD_ALT SAMPLE_DP MMQ Gene
  Consequence Func.refGeneWithVer ExonicFunc.refGeneWithVer <population AF columns> COSMIC_SAMPLE_COUNT
  ClinVar_Significance ClinVar_Oncogenicity
"""

from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Sequence

import pandas as pd

from .enrich import POP_AF_COLS
from .vcf import VcfHeader, VcfRecord, read_vcf

CSQ_SEVERITY = [  # most to least severe, for choosing one VEP consequence per allele
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
    "frameshift_variant", "stop_lost", "start_lost", "inframe_insertion", "inframe_deletion",
    "missense_variant", "protein_altering_variant", "splice_region_variant",
    "incomplete_terminal_codon_variant", "start_retained_variant", "stop_retained_variant",
    "synonymous_variant", "coding_sequence_variant",
]
DEFAULT_COSMIC_FIELDS = ("COSMIC_SAMPLE_COUNT", "COSMIC_CNT", "COSMIC_GENOMESCREENS_SAMPLE_COUNT")


def _decode(v: str) -> str:
    return v.replace("\\x3b", ";").replace("\\x3d", "=").replace("\\x2c", ",")


def choose_tumor_sample(header: VcfHeader, requested: Optional[str]) -> str:
    if requested:
        if requested not in header.samples:
            raise ValueError(f"Tumour sample '{requested}' not in VCF samples {header.samples}")
        return requested
    if header.tumor_sample and header.tumor_sample in header.samples:
        return header.tumor_sample
    if len(header.samples) == 1:
        return header.samples[0]
    if len(header.samples) == 2 and header.normal_sample in header.samples:
        return [s for s in header.samples if s != header.normal_sample][0]
    raise ValueError(f"Cannot determine the tumour sample among {header.samples}; use --tumor-sample")


def _vep_allele(ref: str, alt: str, alts: Sequence[str]) -> str:
    alleles = [ref] + list(alts)
    if all(a and a[0] == ref[0] for a in alleles) and any(len(a) != len(ref) for a in alleles):
        return alt[1:] or "-"
    return alt


def _csq_for_allele(header: VcfHeader, rec: VcfRecord, idx: int) -> List[Dict[str, str]]:
    if not header.csq_fields or header.csq_key not in rec.info or rec.info[header.csq_key] is True:
        return []
    entries = [dict(zip(header.csq_fields, e.split("|"))) for e in str(rec.info[header.csq_key]).split(",")]
    if "ALLELE_NUM" in header.csq_fields:
        return [e for e in entries if e.get("ALLELE_NUM") == str(idx)]
    alt = rec.alts[idx - 1]
    target = _vep_allele(rec.ref, alt, rec.alts)
    hit = [e for e in entries if e.get("Allele") in (target, alt)]
    return hit or (entries if len(rec.alts) == 1 else [])


def _pick_csq(entries: List[Dict[str, str]]) -> Dict[str, str]:
    """PICK=1 entry, else the canonical transcript, else the most severe consequence."""
    if not entries:
        return {}
    for key, val in (("PICK", "1"), ("MANE_SELECT", None), ("CANONICAL", "YES")):
        sel = [e for e in entries if (e.get(key) == val if val else bool(e.get(key)))]
        if sel:
            return sel[0]

    def rank(e):
        terms = e.get("Consequence", "").split("&")
        return min((CSQ_SEVERITY.index(t) for t in terms if t in CSQ_SEVERITY), default=len(CSQ_SEVERITY))
    return min(entries, key=rank)


def _info_for_allele(header: VcfHeader, rec: VcfRecord, key: str, idx: int) -> str:
    v = rec.info.get(key)
    if v is None or v is True:
        return ""
    v = _decode(str(v))
    parts = v.split(",")
    if header.info_number(key) == "A" and len(parts) == len(rec.alts):
        return parts[idx - 1]
    if header.info_number(key) == "R" and len(parts) == len(rec.alts) + 1:
        return parts[idx]
    return v


def vcf_to_table(path, tumor_sample: Optional[str] = None, pop_af_fields: Iterable[str] = POP_AF_COLS,
                 cosmic_fields: Iterable[str] = DEFAULT_COSMIC_FIELDS, annovar_db: str = "refGeneWithVer"):
    """One row per ALT allele (multi-allelic records split), in the pipeline's column layout."""
    header, records = read_vcf(path)
    tumour = choose_tumor_sample(header, tumor_sample)
    pop_af_fields = list(pop_af_fields)
    cosmic_fields = list(cosmic_fields)
    rows = []
    for rec in records:
        fmt = rec.sample_values.get(tumour, {})
        ad = fmt.get("AD", ".").split(",")
        raw_as, raw_mmq = rec.info.get("AS_FilterStatus"), rec.info.get("MMQ")
        as_parts = [] if raw_as in (None, True) else str(raw_as).split("|")
        mmq = [] if raw_mmq in (None, True) else str(raw_mmq).split(",")
        for idx, alt in enumerate(rec.alts, start=1):
            if alt.startswith("<") or alt in ("*", "."):
                continue
            all_csq = _csq_for_allele(header, rec, idx)
            csq = _pick_csq(all_csq)
            row = {
                "CHROM": rec.chrom, "POS": rec.pos, "REF": rec.ref, "ALT": alt,
                "FILTER": ";".join(rec.filters) if rec.filters else ".",
                "AS_FilterStatus": as_parts[idx - 1] if len(as_parts) == len(rec.alts) else "",
                "AD_REF": ad[0] if ad and ad[0] != "." else "",
                "AD_ALT": ad[idx] if len(ad) > idx else "",
                "SAMPLE_DP": fmt.get("DP", "") if fmt.get("DP", ".") != "." else "",
                "MMQ": f"{mmq[0]},{mmq[idx]}" if len(mmq) > idx else "",
                "Gene": csq.get("SYMBOL", "") or _info_for_allele(header, rec, f"Gene.{annovar_db}", idx),
                "Consequence": csq.get("Consequence", ""),
                "Func.refGeneWithVer": _info_for_allele(header, rec, f"Func.{annovar_db}", idx),
                "ExonicFunc.refGeneWithVer": _info_for_allele(header, rec, f"ExonicFunc.{annovar_db}", idx)
                .replace("_", " "),
            }
            for f in pop_af_fields:
                v = _info_for_allele(header, rec, f, idx)
                if not v and all_csq:
                    v = "&".join(e.get(f, "") for e in all_csq if e.get(f, "") not in ("", "."))
                row[f] = v
            cos = [(_info_for_allele(header, rec, f, idx) or csq.get(f, "")) for f in cosmic_fields]
            row["COSMIC_SAMPLE_COUNT"] = ",".join(x for x in cos if x and x != ".")
            row["ClinVar_Significance"] = (_info_for_allele(header, rec, "CLNSIG", idx)
                                           or csq.get("CLIN_SIG", ""))
            row["ClinVar_Oncogenicity"] = _info_for_allele(header, rec, "ONC", idx)
            rows.append(row)
    df = pd.DataFrame(rows)
    print(f"  [i] {path}: {len(df)} alleles, tumour sample {tumour}, "
          f"annotation: {'VEP' if header.csq_fields else ''}"
          f"{'+' if header.csq_fields and any(k.startswith('Func.') for k in header.info) else ''}"
          f"{'ANNOVAR' if any(k.startswith('Func.') for k in header.info) else ''}")
    return df, tumour


def add_population_table(df: pd.DataFrame, path) -> pd.DataFrame:
    """Merge a cohort allele-frequency table (chrom, pos, ref, alt, af) as User_Population_AF.

    Use for frequencies from populations under-represented in gnomAD. Alleles must be
    represented as in the VCF (normalise both with bcftools norm)."""
    t = pd.read_csv(path, sep="\t", dtype=str, comment="#")
    t.columns = [c.lower() for c in t.columns]
    for c in ("chrom", "pos", "ref", "alt", "af"):
        if c not in t.columns:
            raise ValueError(f"{path}: needs columns chrom, pos, ref, alt, af")
    key = lambda c, p, r, a: (str(c).replace("chr", ""), int(p), str(r).upper(), str(a).upper())  # noqa: E731
    af = {}
    for c, p, r, a, f in zip(t.chrom, t.pos, t.ref, t.alt, t.af):
        k = key(c, p, r, a)
        af[k] = max(float(f), af.get(k, 0.0))
    df = df.copy()
    df["User_Population_AF"] = [
        "" if (v := af.get(key(c, p, r, a))) is None else f"{v:g}"
        for c, p, r, a in zip(df["CHROM"], df["POS"], df["REF"], df["ALT"])]
    return df
