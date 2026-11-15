"""MSI status from MSIsensor-pro (panel baseline) or MSIsensor2 (tumour-only models) output."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Optional

DEFAULT_CUTOFF = {"msisensor-pro": 10.0, "msisensor2": 20.0}
MSI_COLUMNS = ["sample", "tool", "total_sites", "unstable_sites", "score_pct", "cutoff_pct", "status"]


def parse_msisensor(path) -> Dict[str, Optional[str]]:
    """Read the summary written by `msisensor-pro pro` / `msisensor2 msi`.

    Line 1 is the header (Total_Number_of_Sites, Number_of_Somatic_Sites or
    Number_of_Unstable_Sites, %); line 2 holds the values.
    """
    lines = [ln.split() for ln in Path(path).read_text().splitlines() if ln.strip()]
    if not lines or "Total_Number_of_Sites" not in lines[0]:
        raise ValueError(f"{path}: not an MSIsensor summary file")
    if len(lines) < 2 or len(lines[1]) < 3:
        return {"total_sites": None, "unstable_sites": None, "score_pct": None}
    tot, uns, sc = lines[1][:3]
    return {"total_sites": tot, "unstable_sites": uns, "score_pct": sc}


def classify_msi(sample: str, tool: str, total_sites, unstable_sites, score_pct,
                 cutoff: Optional[float] = None, min_sites: int = 50) -> Dict[str, str]:
    """MSI-H if score >= cutoff; 'Indeterminate (sites<N)' with fewer than min_sites
    evaluable sites; NA when the tool produced no result."""
    if tool not in DEFAULT_CUTOFF:
        raise ValueError(f"tool must be one of {sorted(DEFAULT_CUTOFF)}")
    c = DEFAULT_CUTOFF[tool] if cutoff is None else float(cutoff)
    if total_sites in (None, ""):
        tot = uns = sc = st = "NA"
    else:
        tot, uns, sc = str(total_sites), str(unstable_sites), str(score_pct)
        if float(tot) < min_sites:
            st = f"Indeterminate (sites<{min_sites})"
        else:
            st = "MSI-H" if float(sc) >= c else "MSS"
    return {"sample": sample, "tool": tool, "total_sites": tot, "unstable_sites": uns,
            "score_pct": sc, "cutoff_pct": f"{c:g}", "status": st}


def write_msi_tsv(row: Dict[str, str], path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MSI_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(row)


def read_msi(path) -> Dict[str, str]:
    """Read a {sample}.msi.tsv written by write_msi_tsv (empty dict if absent)."""
    if not path or not Path(path).exists():
        if path:
            print(f"  [!] MSI file not found: {path}")
        return {}
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows[0] if rows else {}
