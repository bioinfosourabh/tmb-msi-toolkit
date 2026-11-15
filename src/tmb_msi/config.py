"""Configuration file (KEY=VALUE, bash-compatible) with the pipeline's variable names."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict

DEFAULTS: Dict[str, str] = {
    # TMB
    "tmb_min_vaf": "0.05",
    "tmb_min_dp": "100",            # also defines the callable territory (bases with read depth >= this)
    "tmb_min_alt": "5",
    "tmb_max_pop_af": "0.001",      # max over gnomAD 4.1 (incl. grpmax, SAS) + Regeneron ME (incl. Indian)
    "tmb_count_synonymous": "1",    # 1 = count synonymous (FoundationOne style), 0 = non-synonymous only
    "tmb_cosmic_exclude": "0",      # >0 = exclude COSMIC sample count >= N (TSO500 style: 50)
    "tmb_high_cutoff": "10",        # mut/Mb
    "tmb_germline_vaf_low": "0.35",
    "tmb_germline_vaf_high": "0.65",
    "tmb_germline_vaf_hom": "0.85",
    # artefacts / clinical view
    "artefact_filters": "weak_evidence,strand_bias,strict_strand,orientation,base_qual,map_qual,"
                        "slippage,position,fragment,n_ratio,duplicate,possible_numt",
    "hotspot_rescue": "10",         # COSMIC sample count that keeps an artefact-flagged call (0 = off)
    "clustered_min_vaf": "0.10",
    "concordant_max_vaf": "0.30",
    "concordant_delta": "0.03",
    "min_alt_mmq": "50",
    "exclude_genes": r"^(HLA-|KIR[0-9]|MUC[0-9]|OR[0-9])",
    "report_min_vaf": "0.05",
    "report_min_alt": "5",
    # MSI
    "msi_cutoff": "",               # empty = 10 (msisensor-pro) / 20 (msisensor2)
    "msi_min_sites": "50",
}

_LINE = re.compile(r"""^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.*?)\s*$""")


def _strip_value(raw: str) -> str:
    raw = raw.strip()
    if raw[:1] in ("'", '"'):
        q = raw[0]
        end = raw.find(q, 1)
        return raw[1:end] if end > 0 else raw[1:]
    return raw.split("#", 1)[0].strip()


def load_config(path=None) -> Dict[str, str]:
    """Defaults updated with KEY=VALUE lines from a config file (comments with #)."""
    cfg = dict(DEFAULTS)
    if path:
        for line in Path(path).read_text().splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            m = _LINE.match(line)
            if m:
                cfg[m.group(1)] = _strip_value(m.group(2))
    return cfg
