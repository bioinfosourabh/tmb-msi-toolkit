"""Tumour mutational burden over a callable territory (panel CDS with read depth >= min DP)."""

from __future__ import annotations

import bisect
import re
from collections import Counter, OrderedDict
from dataclasses import asdict, dataclass
from typing import Dict, List, Tuple

import pandas as pd

from . import enrich as _enrich
from .common import _clean, _num

CODING_TERMS = {
    "missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant",
    "inframe_insertion", "inframe_deletion", "protein_altering_variant",
    "incomplete_terminal_codon_variant", "coding_sequence_variant",
}
SYN_TERMS = {"synonymous_variant", "stop_retained_variant", "start_retained_variant"}
AV_CODING = {
    "nonsynonymous SNV", "stopgain", "stoploss", "startloss", "frameshift insertion",
    "frameshift deletion", "frameshift substitution", "nonframeshift insertion",
    "nonframeshift deletion", "nonframeshift substitution",
}
AV_SYN = {"synonymous SNV"}

# Order in which exclusion reasons are listed; also the order of the filter funnel.
REASON_ORDER = [
    ("filter", "FILTER not PASS"),
    ("territory", "outside callable territory"),
    ("coding", "non-coding / synonymous not counted"),
    ("vaf", "VAF below minimum"),
    ("dp", "depth below minimum"),
    ("alt", "alt reads below minimum"),
    ("population", "population AF / germline-like VAF in population DB"),
    ("artefact", "artefact hint (low mappability, inverted repeat)"),
    ("cosmic", "COSMIC sample count at or above exclusion threshold"),
]


@dataclass
class Settings:
    """TMB rules. Names follow the pipeline configuration (tmb_* keys)."""

    tmb_min_vaf: float = 0.05
    tmb_min_dp: float = 100
    tmb_min_alt: float = 5
    tmb_max_pop_af: float = 0.001
    tmb_no_synonymous: bool = False      # config: tmb_count_synonymous=1 -> False
    tmb_cosmic_exclude: float = 0        # >0: exclude COSMIC sample count >= N (TSO500 style: 50)
    tmb_high: float = 10
    tmb_germline_vaf_low: float = 0.35
    tmb_germline_vaf_high: float = 0.65
    tmb_germline_vaf_hom: float = 0.85

    def apply_germline_bands(self) -> None:
        _enrich.GERMLINE_VAF_BANDS = (self.tmb_germline_vaf_low, self.tmb_germline_vaf_high,
                                      self.tmb_germline_vaf_hom)

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


class Bed:
    """Merged BED intervals with point lookup."""

    def __init__(self, path: str):
        iv = {}
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c = line.rstrip("\n").split("\t")
                iv.setdefault(c[0], []).append((int(c[1]), int(c[2])))
        self.starts, self.ends, self.bp = {}, {}, 0
        for chrom, lst in iv.items():
            lst.sort()
            merged = []
            for s, e in lst:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.starts[chrom] = [s for s, _ in merged]
            self.ends[chrom] = [e for _, e in merged]
            self.bp += sum(e - s for s, e in merged)

    def contains(self, chrom: str, pos0: int) -> bool:
        st = self.starts.get(chrom)
        if not st:
            return False
        i = bisect.bisect_right(st, pos0) - 1
        return i >= 0 and pos0 < self.ends[chrom][i]


def _first_changed_pos0(pos, ref: str, alt: str) -> int:
    p = int(str(pos).strip())
    if len(ref) != len(alt) and ref[:1] == alt[:1]:
        return p            # indel anchor at POS -> first changed base is POS+1 (1-based)
    return p - 1


def _coding_class(row) -> str:
    csq = _clean(row.get("Consequence"))
    if csq:
        terms = set(csq.split("&"))
        if terms & CODING_TERMS:
            return "coding"
        if terms & SYN_TERMS:
            return "synonymous"
        return "noncoding"
    ef = {t.strip() for t in re.split(r"[;,]", _clean(row.get("ExonicFunc.refGeneWithVer")))}
    if ef & AV_CODING:
        return "coding"
    if ef & AV_SYN:
        return "synonymous"
    return "noncoding"


def _vtype(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    return "INDEL"


def compute_tmb(df: pd.DataFrame, bed: Bed, a: Settings, sample: str) -> Tuple[pd.DataFrame, Dict]:
    """Mark every allele as counted or not, with all reasons, and summarise TMB.

    Expects an enriched table (enrich() and add_artefact_hints()).
    """
    counted, reasons_out, keys_out = [], [], []
    n_type = Counter()
    for _, r in df.iterrows():
        reasons, keys = [], []

        def add(key, text):
            reasons.append(text)
            keys.append(key)

        eff = _clean(r.get("Mutect2_Effective_Filter"))
        if eff != "PASS":
            add("filter", f"FILTER={eff or '.'}")
        ref, alt = str(r["REF"]).strip(), str(r["ALT"]).strip()
        try:
            pos0 = _first_changed_pos0(r["POS"], ref, alt)
        except ValueError:
            pos0 = -1
        chrom_ = str(r["CHROM"]).strip()
        # indels: accept the anchor base or the first changed base
        if not (bed.contains(chrom_, pos0) or (len(ref) != len(alt) and bed.contains(chrom_, pos0 - 1))):
            add("territory", f"outside panel CDS with depth>={a.tmb_min_dp:g}")
        cls = _coding_class(r)
        if cls == "noncoding":
            add("coding", "non-coding")
        elif cls == "synonymous" and a.tmb_no_synonymous:
            add("coding", "synonymous (not counted)")
        ad_r, ad_a, dp = _num(r.get("AD_REF")), _num(r.get("AD_ALT")), _num(r.get("SAMPLE_DP"))
        if dp is None and ad_r is not None and ad_a is not None:
            dp = ad_r + ad_a
        vaf = r.get("VAF_num")
        vaf = None if vaf is None or pd.isna(vaf) else float(vaf)
        if vaf is None or vaf < a.tmb_min_vaf:
            add("vaf", f"VAF<{a.tmb_min_vaf:g}")
        if dp is None or dp < a.tmb_min_dp:
            add("dp", f"DP<{a.tmb_min_dp:g}")
        if ad_a is None or ad_a < a.tmb_min_alt:
            add("alt", f"alt reads<{a.tmb_min_alt:g}")
        paf = r.get("Population_Max_AF")
        in_popdb = paf is not None and not pd.isna(paf)
        if in_popdb and float(paf) >= a.tmb_max_pop_af:
            add("population", f"population AF>={a.tmb_max_pop_af:g}")
        elif in_popdb and vaf is not None and (
                a.tmb_germline_vaf_low <= vaf <= a.tmb_germline_vaf_high or vaf >= a.tmb_germline_vaf_hom):
            add("population", "germline-like VAF and present in population database")
        hint = _clean(r.get("Artefact_Hint"))
        if hint.startswith(("Inverted-repeat", "Same read family")):
            add("artefact", "inverted-repeat artefact")
        elif hint.startswith("Low mappability"):
            add("artefact", "low mappability")
        if a.tmb_cosmic_exclude > 0:
            cc = r.get("COSMIC_Sample_Count")
            if cc is not None and not pd.isna(cc) and float(cc) >= a.tmb_cosmic_exclude:
                add("cosmic", f"COSMIC count>={a.tmb_cosmic_exclude:g}")
        ok = not reasons
        counted.append("Yes" if ok else "No")
        reasons_out.append("." if ok else "; ".join(reasons))
        keys_out.append(",".join(keys) if keys else "counted")
        if ok:
            n_type[_vtype(ref, alt)] += 1

    df = df.copy()
    df["TMB_Counted"] = counted
    df["TMB_Exclusion_Reason"] = reasons_out
    df["TMB_Failed_Rules"] = keys_out

    n = sum(n_type.values())
    mb = bed.bp / 1e6
    if mb <= 0:
        tmb, status = "NA", "NA (no callable territory)"
    else:
        tmb = round(n / mb, 2)
        status = "High" if tmb >= a.tmb_high else "Low"
        if mb < 0.5:
            status += " (callable territory < 0.5 Mb - interpret with caution)"
    summary = {
        "sample": sample,
        "TMB_mut_per_Mb": tmb,
        "TMB_status": status,
        "counted_variants": n,
        "counted_SNV": n_type["SNV"],
        "counted_MNV": n_type["MNV"],
        "counted_indel": n_type["INDEL"],
        "callable_Mb": round(mb, 4),
        "min_VAF": a.tmb_min_vaf,
        "min_DP": a.tmb_min_dp,
        "min_alt_reads": a.tmb_min_alt,
        "max_population_AF": a.tmb_max_pop_af,
        "synonymous_counted": "No" if a.tmb_no_synonymous else "Yes",
        "cosmic_exclude_count": a.tmb_cosmic_exclude if a.tmb_cosmic_exclude > 0 else "off",
        "high_cutoff": a.tmb_high,
    }
    print(f"  [i] TMB: {tmb} mut/Mb ({status}) | counted {n} "
          f"(SNV {n_type['SNV']}, MNV {n_type['MNV']}, indel {n_type['INDEL']}) | callable {mb:.4f} Mb")
    return df, summary


def tmb_funnel(df: pd.DataFrame) -> List[Dict[str, object]]:
    """Filter funnel. 'removed' counts alleles whose first failed rule (in REASON_ORDER) is
    this one, so the 'remaining' column decreases step by step; 'failing_rule' counts all
    alleles that fail the rule, whatever else they fail."""
    total = len(df)
    first, anyfail = Counter(), Counter()
    for keys in df["TMB_Failed_Rules"]:
        if keys == "counted":
            continue
        ks = keys.split(",")
        first[ks[0]] += 1
        anyfail.update(set(ks))
    rows: List[Dict[str, object]] = [OrderedDict(step="input", description="alleles in table",
                                                 removed=0, failing_rule=0, remaining=total)]
    remaining = total
    for key, desc in REASON_ORDER:
        remaining -= first.get(key, 0)
        rows.append(OrderedDict(step=key, description=desc, removed=first.get(key, 0),
                                failing_rule=anyfail.get(key, 0), remaining=remaining))
    return rows
