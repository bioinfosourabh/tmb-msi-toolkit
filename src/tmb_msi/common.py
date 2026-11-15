"""Value helpers shared by the annotation table, TMB and report code."""

from __future__ import annotations

import math
import re

import pandas as pd

MISSING = {"", ".", "nan", "NaN", "None", "<NA>", "NA"}
NAN = float("nan")


def _clean(v) -> str:
    if v is None:
        return ""
    try:
        if pd.isna(v):
            return ""
    except (TypeError, ValueError):
        pass
    s = str(v).strip()
    return "" if s in MISSING else s


def _num(v):
    s = _clean(v)
    if not s:
        return None
    try:
        f = float(s)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _max_num(v):
    """Largest number in a cell that may hold a list (',', '|', ';', '&')."""
    s = _clean(v)
    if not s:
        return None
    vals = []
    for t in re.split(r"[,|;&]", s):
        try:
            f = float(t)
        except ValueError:
            continue
        if math.isfinite(f):
            vals.append(f)
    return max(vals) if vals else None


def _col(df: pd.DataFrame, name: str) -> pd.Series:
    return df[name] if name in df.columns else pd.Series("", index=df.index, dtype=object)
