"""Command-line interface: tmb-msi {report,msi,territory,batch-summary}."""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path
from typing import List, Optional

import pandas as pd

from . import __version__
from .config import load_config
from .enrich import POP_AF_COLS, add_artefact_hints, enrich
from .msi import classify_msi, parse_msisensor, read_msi, write_msi_tsv
from .report import (TMB_MSI_COLUMNS, apply_clinical_filter, build_summary, tmb_msi_row, write_outputs,
                     write_tsv)
from .table import add_population_table, vcf_to_table
from .tmb import Bed, Settings, compute_tmb, tmb_funnel


def settings_from_config(cfg) -> Settings:
    return Settings(
        tmb_min_vaf=float(cfg["tmb_min_vaf"]), tmb_min_dp=float(cfg["tmb_min_dp"]),
        tmb_min_alt=float(cfg["tmb_min_alt"]), tmb_max_pop_af=float(cfg["tmb_max_pop_af"]),
        tmb_no_synonymous=str(cfg["tmb_count_synonymous"]).strip() in ("0", "no", "false"),
        tmb_cosmic_exclude=float(cfg["tmb_cosmic_exclude"] or 0), tmb_high=float(cfg["tmb_high_cutoff"]),
        tmb_germline_vaf_low=float(cfg["tmb_germline_vaf_low"]),
        tmb_germline_vaf_high=float(cfg["tmb_germline_vaf_high"]),
        tmb_germline_vaf_hom=float(cfg["tmb_germline_vaf_hom"]))


def cmd_report(a) -> int:
    cfg = load_config(a.config)
    for item in a.set or []:
        k, _, v = item.partition("=")
        if k not in cfg:
            raise SystemExit(f"unknown setting '{k}'")
        cfg[k] = v
    s = settings_from_config(cfg)
    s.apply_germline_bands()

    print("[1/5] Annotation table …")
    if a.table:
        df = pd.read_csv(a.table, sep="\t", dtype=str, keep_default_na=False)
        sample = a.sample or Path(a.table).name.split(".")[0]
    else:
        df, tumour = vcf_to_table(a.vcf, a.tumor_sample)
        sample = a.sample or tumour
    if a.pop_table:
        df = add_population_table(df, a.pop_table)

    print("[2/5] Effective filter, VAF, population AF, origin hint, COSMIC count, artefact hints …")
    df = enrich(df)
    df = add_artefact_hints(df, float(cfg["clustered_min_vaf"]), float(cfg["concordant_max_vaf"]),
                            float(cfg["concordant_delta"]), float(cfg["min_alt_mmq"]))

    print("[3/5] TMB …")
    df, tmb = compute_tmb(df, Bed(a.tmb_bed), s, sample)
    funnel = tmb_funnel(df)

    print("[4/5] MSI …")
    msi = {}
    if a.msi_tsv:
        msi = read_msi(a.msi_tsv)
    elif a.msi_raw:
        p = parse_msisensor(a.msi_raw)
        msi = classify_msi(sample, a.msi_tool, p["total_sites"], p["unstable_sites"], p["score_pct"],
                           cutoff=float(cfg["msi_cutoff"]) if cfg["msi_cutoff"] else None,
                           min_sites=int(float(cfg["msi_min_sites"])))
    if msi:
        print(f"  [i] MSI: {msi.get('tool')} score {msi.get('score_pct')}% -> {msi.get('status')}")

    print("[5/5] Clinical view, summary, outputs …")
    artefacts = [x.strip() for x in cfg["artefact_filters"].split(",") if x.strip()]
    df_filtered = apply_clinical_filter(df, artefacts, float(cfg["hotspot_rescue"]), cfg["exclude_genes"],
                                        float(cfg["report_min_vaf"]), float(cfg["report_min_alt"]))
    summary = build_summary(sample, df, tmb, msi, cfg["artefact_filters"], len(df_filtered))
    write_outputs(a.out_prefix, sample, df, tmb, funnel, msi, summary, df_filtered, cfg)
    if msi:
        write_msi_tsv(msi, f"{a.out_prefix}.msi.tsv")
    print(f"  [✓] {a.out_prefix}.{{tmb.tsv,tmb_variants.tsv,tmb_funnel.tsv,summary.tsv,filtered.tsv,json}}")
    for k, v in summary:
        print(f"      {k}: {v}")
    return 0


def cmd_msi(a) -> int:
    cfg = load_config(a.config)
    cutoff = a.cutoff if a.cutoff is not None else (float(cfg["msi_cutoff"]) if cfg["msi_cutoff"] else None)
    min_sites = a.min_sites if a.min_sites is not None else int(float(cfg["msi_min_sites"]))
    p = parse_msisensor(a.input)
    row = classify_msi(a.sample, a.tool, p["total_sites"], p["unstable_sites"], p["score_pct"],
                       cutoff=cutoff, min_sites=min_sites)
    write_msi_tsv(row, a.out)
    print("\t".join(row.values()))
    return 0


def cmd_territory(a) -> int:
    """Python equivalent of: mosdepth --fast-mode --quantize 0:DP: ... | keep bin DP: |
    bedtools intersect with the panel CDS | sort | bedtools merge."""
    opener = gzip.open if str(a.quantized).endswith(".gz") else open
    deep = {}
    with opener(a.quantized, "rt") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 4 and c[3].split(":")[0] == str(int(a.min_dp)):
                deep.setdefault(c[0], []).append((int(c[1]), int(c[2])))
    base = Bed(a.base_bed)
    out = []
    for chrom, ivs in deep.items():
        st, en = base.starts.get(chrom, []), base.ends.get(chrom, [])
        for s, e in ivs:
            for bs, be in zip(st, en):
                lo, hi = max(s, bs), min(e, be)
                if lo < hi:
                    out.append((chrom, lo, hi))
    out.sort()
    merged: List[list] = []
    for c, s, e in out:
        if merged and merged[-1][0] == c and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    with open(a.out, "w") as fh:
        for c, s, e in merged:
            fh.write(f"{c}\t{s}\t{e}\n")
    print(f"TMB callable territory (read depth >= {a.min_dp:g}): "
          f"{sum(e - s for _, s, e in merged) / 1e6:.4f} Mb -> {a.out}")
    return 0


def cmd_batch(a) -> int:
    rows = []
    for prefix in a.prefixes:
        t = pd.read_csv(f"{prefix}.tmb.tsv", sep="\t", dtype=str).iloc[0].to_dict() \
            if Path(f"{prefix}.tmb.tsv").exists() else None
        m = read_msi(f"{prefix}.msi.tsv") if Path(f"{prefix}.msi.tsv").exists() else None
        rows.append(tmb_msi_row((t or {}).get("sample", Path(prefix).name), t, m))
    write_tsv(rows, a.out)
    print(pd.DataFrame(rows, columns=TMB_MSI_COLUMNS).to_string(index=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="tmb-msi", description="TMB and MSI reporting. Research use only.")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    r = sub.add_parser("report", help="TMB (+ MSI) report for one sample")
    src = r.add_mutually_exclusive_group(required=True)
    src.add_argument("--vcf", help="annotated Mutect2 VCF (VEP CSQ and/or ANNOVAR), plain or gzip")
    src.add_argument("--table", help="per-allele annotation table in the pipeline layout (TSV)")
    r.add_argument("--tmb-bed", required=True, help="callable territory BED (panel CDS with depth >= tmb_min_dp)")
    r.add_argument("--config", help="KEY=VALUE configuration (see config/tmb_msi.conf.example)")
    r.add_argument("--set", action="append", metavar="KEY=VALUE", help="override one configuration value")
    r.add_argument("--sample")
    r.add_argument("--tumor-sample", help="tumour column in the VCF (default: ##tumor_sample or only sample)")
    r.add_argument("--pop-table", help="cohort AF table (chrom, pos, ref, alt, af) added to Population_Max_AF")
    m = r.add_mutually_exclusive_group()
    m.add_argument("--msi-tsv", help="{sample}.msi.tsv from 'tmb-msi msi'")
    m.add_argument("--msi-raw", help="msisensor-pro / msisensor2 summary output")
    r.add_argument("--msi-tool", choices=["msisensor-pro", "msisensor2"], default="msisensor2")
    r.add_argument("--out-prefix", required=True)
    r.set_defaults(func=cmd_report)

    s = sub.add_parser("msi", help="classify one MSIsensor summary file")
    s.add_argument("--input", required=True, help="msisensor-pro pro / msisensor2 msi output")
    s.add_argument("--tool", choices=["msisensor-pro", "msisensor2"], required=True)
    s.add_argument("--sample", required=True)
    s.add_argument("--out", required=True, help="{sample}.msi.tsv")
    s.add_argument("--cutoff", type=float, help="%% unstable sites (default 10 msisensor-pro / 20 msisensor2)")
    s.add_argument("--min-sites", type=int, help="fewer evaluable sites -> Indeterminate (default 50)")
    s.add_argument("--config")
    s.set_defaults(func=cmd_msi)

    t = sub.add_parser("territory", help="callable territory from a mosdepth --quantize BED and the panel CDS")
    t.add_argument("--quantized", required=True, help="mosdepth *.quantized.bed.gz (--quantize 0:DP:)")
    t.add_argument("--min-dp", type=float, required=True)
    t.add_argument("--base-bed", required=True, help="panel ∩ CDS BED")
    t.add_argument("--out", required=True)
    t.set_defaults(func=cmd_territory)

    b = sub.add_parser("batch-summary", help="one row per sample from {prefix}.tmb.tsv / .msi.tsv")
    b.add_argument("prefixes", nargs="+")
    b.add_argument("--out", required=True)
    b.set_defaults(func=cmd_batch)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    a = build_parser().parse_args(argv)
    try:
        return a.func(a)
    except (ValueError, FileNotFoundError) as exc:
        print(f"tmb-msi: error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
