"""Clinical view, summary rows and output writers."""

from __future__ import annotations

import csv
import json
import re
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import pandas as pd

from . import __version__
from .common import _col

_EXCLUDE_CLINVAR = {
    "Benign", "Likely_benign", "Benign/Likely_benign",
    "Benign|other", "Benign/Likely_benign|other",
    "Benign|association", "Benign|drug_response",
    "Benign|protective", "Benign|risk_factor",
    "Likely_benign|other", "Benign|Affects",
    "Likely_benign|drug_response|other",
    "Likely_benign|Affects|association",
}
DEFAULT_ARTEFACTS = ("weak_evidence,strand_bias,strict_strand,orientation,base_qual,"
                     "map_qual,slippage,position,fragment,n_ratio,duplicate,possible_numt")
DEFAULT_EXCLUDE_GENES = r"^(HLA-|KIR[0-9]|MUC[0-9]|OR[0-9])"
NOTICE = "Research use only; not a validated clinical device."


def _af_mask(df, col, thr):
    if col not in df.columns:
        return pd.Series(True, index=df.index)
    s = df[col].astype(str).str.strip()
    num = pd.to_numeric(s.replace({".": None, "": None}), errors="coerce")
    return s.eq(".") | s.eq("") | num.isna() | (num <= thr)


def apply_clinical_filter(df: pd.DataFrame, artefacts: Sequence[str], hotspot_min: float,
                          exclude_genes: str = DEFAULT_EXCLUDE_GENES, min_vaf: float = 0.05,
                          min_alt: float = 5) -> pd.DataFrame:
    """Clinical review view. Germline / PON calls are kept; technical artefacts are dropped.

    Dropped: Mutect2 artefact filters, artefact hints, ClinVar benign, non-coding,
    synonymous, common population variants (gnomAD exome AF > 5% or genome AF > 10%),
    hypervariable gene families (exclude_genes), calls below min_vaf / min_alt.
    Rescue (overrides all of the above): ClinVar pathogenic, ClinVar oncogenic, or COSMIC
    sample count >= hotspot_min.
    """
    def col(n):
        return df[n].astype(str).str.strip() if n in df.columns else pd.Series("", index=df.index)

    clin = col("ClinVar_Significance")
    onc = col("ClinVar_Oncogenicity")
    csq = (col("Consequence") + " " + col("Func.refGeneWithVer") + " " + col("ExonicFunc.refGeneWithVer")).str.lower()
    eff = col("Mutect2_Effective_Filter")

    mask_path = clin.str.contains("pathogen", case=False, na=False)
    mask_onc = onc.str.contains("oncogenic", case=False, na=False)
    if hotspot_min > 0 and "COSMIC_Sample_Count" in df.columns:
        cos = pd.to_numeric(df["COSMIC_Sample_Count"], errors="coerce")
        mask_hot = cos.ge(hotspot_min).fillna(False)
    else:
        mask_hot = pd.Series(False, index=df.index)
    rescue = mask_path | mask_onc | mask_hot

    if artefacts:
        art_re = re.compile(r"(^|;)(" + "|".join(map(re.escape, artefacts)) + r")(;|$)")
        mask_art = eff.map(lambda s: bool(art_re.search(s)))
    else:
        mask_art = pd.Series(False, index=df.index)
    mask_hint = col("Artefact_Hint").replace("", ".").ne(".")

    mask_benign = clin.isin(_EXCLUDE_CLINVAR)
    mask_func = csq.str.contains(
        r"missense|frameshift|stop_gained|stop_lost|start_lost|splice_donor|splice_acceptor|splicing|inframe"
        r"|protein_altering|synonymous|coding_sequence|nonsynonymous|stopgain|stoploss|startloss"
        r"|nonframeshift", case=False, na=False)
    mask_syn = ~csq.str.contains("synonymous_variant|^synonymous snv| synonymous snv", case=False, na=False)
    mask_gnomad = _af_mask(df, "gnomad41_exome_AF", 0.05) & _af_mask(df, "gnomad41_genome_AF", 0.10)
    if exclude_genes:
        gene_re = re.compile(exclude_genes)
        mask_gene = ~col("Gene").map(lambda g: bool(gene_re.search(g)))
    else:
        mask_gene = pd.Series(True, index=df.index)
    vaf = pd.to_numeric(df.get("VAF_num", pd.Series(float("nan"), index=df.index)), errors="coerce")
    alt = pd.to_numeric(col("AD_ALT"), errors="coerce")
    mask_support = vaf.ge(min_vaf).fillna(False) & alt.ge(min_alt).fillna(False)

    keep = ((~mask_art | rescue) & (~mask_hint | rescue) & ~mask_benign
            & (mask_func | rescue) & (mask_syn | rescue) & (mask_gnomad | rescue)
            & (mask_gene | rescue) & (mask_support | rescue))
    print(f"  [i] clinical view: kept {int(keep.sum())}/{len(df)} | artefact-dropped "
          f"{int(((mask_art | mask_hint) & ~rescue).sum())} | rescued (ClinVar/COSMIC) {int(rescue.sum())}")
    return df.loc[keep].copy()


def build_summary(sample, df_enriched, tmb, msi, artefact_filters: str, n_filtered):
    rows = [
        ("Sample", sample),
        ("Analysis", "Somatic (Mutect2); germline calls retained, FILTER reported"),
        ("Variants in report (alleles, after splitting)", len(df_enriched)),
        ("Variants in filtered clinical view", n_filtered),
        ("TMB (mutations/Mb)", tmb["TMB_mut_per_Mb"]),
        ("TMB status", f"{tmb['TMB_status']} (High >= {tmb['high_cutoff']:g} mut/Mb)"),
        ("TMB counted variants (SNV / MNV / indel)",
         f"{tmb['counted_variants']} ({tmb['counted_SNV']} / {tmb['counted_MNV']} / {tmb['counted_indel']})"),
        ("TMB callable territory (Mb)", tmb["callable_Mb"]),
        ("TMB criteria",
         f"PASS; coding{' incl. synonymous' if tmb['synonymous_counted'] == 'Yes' else ''}; "
         f"VAF>={tmb['min_VAF']:g}; DP>={tmb['min_DP']:g}; alt reads>={tmb['min_alt_reads']:g}; "
         f"population max AF<{tmb['max_population_AF']:g}; COSMIC exclusion: {tmb['cosmic_exclude_count']}"),
    ]
    if msi:
        rows += [
            ("MSI tool", msi.get("tool", "NA")),
            ("MSI score (% unstable sites)", msi.get("score_pct", "NA")),
            ("MSI sites evaluated / unstable", f"{msi.get('total_sites', 'NA')} / {msi.get('unstable_sites', 'NA')}"),
            ("MSI cutoff (%)", msi.get("cutoff_pct", "NA")),
            ("MSI status", msi.get("status", "NA")),
        ]
    else:
        rows.append(("MSI", "not available"))
    tok = Counter()
    for e in df_enriched["Mutect2_Effective_Filter"]:
        for t in str(e).split(";"):
            tok[t] += 1
    rows.append(("Mutect2 filter counts (an allele can carry several)",
                 ", ".join(f"{k}={v}" for k, v in tok.most_common())))
    rows.append(("Origin hint counts",
                 ", ".join(f"{k}={v}" for k, v in df_enriched["Origin_Hint"].value_counts().items())))
    rows.append(("Clinical view drops artefact filters", artefact_filters))
    rows.append(("Notice", NOTICE))
    return rows


def write_tsv(rows: List[Dict[str, object]], path) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


AUDIT_COLUMNS = ["CHROM", "POS", "REF", "ALT", "Gene", "Consequence", "ExonicFunc.refGeneWithVer",
                 "Mutect2_Effective_Filter", "AD_REF", "AD_ALT", "SAMPLE_DP", "VAF_num",
                 "Population_Max_AF", "COSMIC_Sample_Count", "Artefact_Hint", "Origin_Hint",
                 "TMB_Counted", "TMB_Exclusion_Reason"]


def write_outputs(prefix, sample, df, tmb, funnel, msi, summary_rows, df_filtered, settings) -> None:
    prefix = str(prefix)
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    write_tsv([tmb], f"{prefix}.tmb.tsv")
    cols = [c for c in AUDIT_COLUMNS if c in df.columns]
    df[cols].to_csv(f"{prefix}.tmb_variants.tsv", sep="\t", index=False, float_format="%.4g")
    write_tsv(funnel, f"{prefix}.tmb_funnel.tsv")
    with open(f"{prefix}.summary.tsv", "w", encoding="utf-8") as fh:
        fh.write("field\tvalue\n")
        for k, v in summary_rows:
            fh.write(f"{k}\t{v}\n")
    df_filtered[[c for c in AUDIT_COLUMNS if c in df_filtered.columns]].to_csv(
        f"{prefix}.filtered.tsv", sep="\t", index=False, float_format="%.4g")
    report = {"sample": sample, "tool": "tmb-msi-toolkit", "version": __version__,
              "tmb": tmb, "tmb_funnel": funnel, "msi": msi or None,
              "settings": settings, "notice": NOTICE}
    Path(f"{prefix}.json").write_text(json.dumps(report, indent=2, default=str) + "\n")


TMB_MSI_COLUMNS = ["sample", "TMB_mut_per_Mb", "TMB_status", "TMB_variants", "TMB_callable_Mb",
                   "MSI_tool", "MSI_sites", "MSI_unstable", "MSI_score_pct", "MSI_cutoff_pct", "MSI_status"]


def tmb_msi_row(sample: str, tmb: Optional[Dict], msi: Optional[Dict]) -> Dict[str, object]:
    t = tmb or {}
    m = msi or {}
    return {"sample": sample,
            "TMB_mut_per_Mb": t.get("TMB_mut_per_Mb", "NA"), "TMB_status": t.get("TMB_status", "NA"),
            "TMB_variants": t.get("counted_variants", "NA"), "TMB_callable_Mb": t.get("callable_Mb", "NA"),
            "MSI_tool": m.get("tool", "NA"), "MSI_sites": m.get("total_sites", "NA"),
            "MSI_unstable": m.get("unstable_sites", "NA"), "MSI_score_pct": m.get("score_pct", "NA"),
            "MSI_cutoff_pct": m.get("cutoff_pct", "NA"), "MSI_status": m.get("status", "NA")}
