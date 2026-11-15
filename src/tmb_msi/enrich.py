"""Somatic enrichment: allele-level filter, VAF, population AF, origin hint, COSMIC count,
and artefact hints."""

from __future__ import annotations

import bisect
import re
from collections import Counter
from typing import Iterable, List, Optional, Sequence

import pandas as pd

from .common import NAN, _clean, _col, _max_num, _num

# Population columns behind Population_Max_AF (TMB germline exclusion + Origin_Hint):
# gnomAD 4.1 exome / genome / joint including grpmax and South Asian, and the Regeneron
# Million Exome variant browser including its Indian and South Asian groups.
POP_AF_COLS = [
    "gnomad41_exome_AF", "gnomad41_exome_AF_grpmax", "gnomad41_exome_AF_sas",
    "gnomad41_genome_AF", "gnomad41_genome_AF_grpmax", "gnomad41_genome_AF_sas",
    "gnomAD4.1_joint_AF", "gnomAD4.1_joint_POPMAX_AF", "gnomAD4.1_joint_SAS_AF",
    "RegeneronME_ALL_AF", "RegeneronME_IND_AF", "RegeneronME_SAS_AF",
    "User_Population_AF",   # optional cohort table (tmb-msi --pop-table)
]

GERMLINE_VAF_BANDS = (0.35, 0.65, 0.85)   # het low, het high, hom; set from Settings


def _effective_filter(site_filter, as_status) -> str:
    """Allele-level filter after multi-allelic splitting.

    AS_FilterStatus is split per allele ('|' between alleles, ',' inside an allele -> '&'
    in the pipeline, ';' here). 'SITE' means the allele carries the site FILTER.
    """
    a = _clean(as_status)
    if a and a.upper() != "SITE":
        return a.replace("&", ";").replace(",", ";")
    return _clean(site_filter) or "."


def _origin_hint(eff: str, paf, vaf) -> str:
    lo, hi, hom = GERMLINE_VAF_BANDS
    if "germline" in eff.split(";"):
        return "Likely germline (Mutect2 germline filter)"
    if paf is not None and paf >= 0.01:
        return "Likely germline (population AF >= 1%)"
    if paf is not None and paf >= 0.001:
        return "Possible germline (population AF >= 0.1%)"
    if vaf is not None and (lo <= vaf <= hi or vaf >= hom):
        if paf is not None:
            return "Possible germline (VAF germline-compatible, in population DB)"
        return "Undetermined (VAF germline-compatible)"
    return "Undetermined (possible somatic)"


def enrich(df: pd.DataFrame, cosmic_count_cols: Sequence[str] = ()) -> pd.DataFrame:
    df = df.copy()
    df["Mutect2_Effective_Filter"] = [
        _effective_filter(f, a) for f, a in zip(_col(df, "FILTER"), _col(df, "AS_FilterStatus"))]

    vaf = []
    for r, a in zip(_col(df, "AD_REF"), _col(df, "AD_ALT")):
        r, a = _num(r), _num(a)
        vaf.append(a / (r + a) if r is not None and a is not None and r + a > 0 else NAN)
    df["VAF_num"] = vaf

    present = [c for c in POP_AF_COLS if c in df.columns]
    if present:
        paf = []
        for vals in zip(*[df[c] for c in present]):
            nums = [x for x in (_max_num(v) for v in vals) if x is not None]
            paf.append(max(nums) if nums else NAN)
        df["Population_Max_AF"] = paf
    else:
        print("  [!] no population AF columns found - Population_Max_AF empty")
        df["Population_Max_AF"] = NAN

    df["Origin_Hint"] = [
        _origin_hint(e, None if pd.isna(p) else p, None if pd.isna(v) else v)
        for e, p, v in zip(df["Mutect2_Effective_Filter"], df["Population_Max_AF"], df["VAF_num"])]

    cnt_cols = [c for c in cosmic_count_cols if c in df.columns] or \
        [c for c in df.columns if "SAMPLE_COUNT" in c.upper() and c.upper().startswith("COSMIC")]
    if cnt_cols:
        cnt = []
        for vals in zip(*[df[c] for c in cnt_cols]):
            nums = [x for x in (_max_num(v) for v in vals) if x is not None]
            cnt.append(max(nums) if nums else NAN)
        df["COSMIC_Sample_Count"] = cnt
    else:
        df["COSMIC_Sample_Count"] = NAN
    return df


def add_artefact_hints(df: pd.DataFrame, clustered_min_vaf: float = 0.10,
                       conc_max_vaf: float = 0.30, conc_delta: float = 0.03,
                       min_alt_mmq: float = 50, link_bp: int = 50) -> pd.DataFrame:
    """Artefact hints (reported; low-mappability calls are also left out of TMB).

    * Low-VAF clustered event: Mutect2 clustered_events call below clustered_min_vaf.
    * Concordant-VAF cluster: clustered_events/haplotype call below conc_max_vaf with another
      call within link_bp at a VAF within conc_delta. Independent somatic events rarely sit
      within 50 bp at the same VAF; reads from one artefactual molecule family do.
    * Low mappability: median MAPQ of the alt-supporting reads (Mutect2 MMQ, alt value)
      below min_alt_mmq - typical of paralog / pseudogene reads.
    """
    df = df.copy()
    n = len(df)
    hints: List[str] = ["."] * n
    if "Artefact_Hint" in df.columns:   # hints supplied upstream are kept
        hints = [_clean(h) or "." for h in df["Artefact_Hint"]]
    chrom = _col(df, "CHROM").astype(str).tolist()
    pos = [int(_num(p) or 0) for p in _col(df, "POS")]
    vaf = df["VAF_num"].tolist() if "VAF_num" in df.columns else [NAN] * n
    site = _col(df, "FILTER").astype(str).tolist()
    eff = _col(df, "Mutect2_Effective_Filter").astype(str).tolist()
    toks = [set(site[i].split(";")) | set(eff[i].split(";")) for i in range(n)]

    for i in range(n):
        if hints[i] != "." or pd.isna(vaf[i]):
            continue
        if "clustered_events" in toks[i] and vaf[i] < clustered_min_vaf:
            hints[i] = f"Low-VAF clustered event (VAF < {clustered_min_vaf:g})"

    by_chrom = {}
    for i in range(n):
        by_chrom.setdefault(chrom[i], []).append(i)
    for c in by_chrom:
        by_chrom[c].sort(key=lambda i: pos[i])
    starts = {c: [pos[i] for i in idx] for c, idx in by_chrom.items()}
    for i in range(n):
        if hints[i] != "." or pd.isna(vaf[i]) or vaf[i] >= conc_max_vaf:
            continue
        if not toks[i] & {"clustered_events", "haplotype"}:
            continue
        idx, ps = by_chrom[chrom[i]], starts[chrom[i]]
        lo = bisect.bisect_left(ps, pos[i] - link_bp)
        hi = bisect.bisect_right(ps, pos[i] + link_bp)
        for j in idx[lo:hi]:
            if j != i and not pd.isna(vaf[j]) and vaf[j] < conc_max_vaf \
                    and abs(vaf[j] - vaf[i]) <= conc_delta:
                hints[i] = (f"Concordant-VAF cluster (partner {chrom[j]}:{pos[j]} VAF {vaf[j]:.3f}, "
                            f"same read family likely)")
                break

    mmq = _col(df, "MMQ").astype(str).tolist()
    for i in range(n):
        if hints[i] != ".":
            continue
        parts = [p for p in re.split(r"[,|]", mmq[i]) if p.strip()]
        try:
            alt_mmq = float(parts[-1])
        except (ValueError, IndexError):
            continue
        if alt_mmq < min_alt_mmq:
            hints[i] = f"Low mappability (alt-read median MAPQ {alt_mmq:g} < {min_alt_mmq:g}; paralog/pseudogene)"

    df["Artefact_Hint"] = hints
    c = Counter(h.split(" (")[0] for h in hints if h != ".")
    print(f"  [i] artefact hints: {dict(c) or 'none'}")
    return df
