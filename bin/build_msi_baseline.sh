#!/usr/bin/env bash
###############################################################################
#  build_msi_baseline.sh - one-time MSIsensor-pro baseline for a panel
#
#  usage: build_msi_baseline.sh NORMALS.tsv OUT_DIR PANEL_BED REFERENCE.fasta [THREADS]
#
#  NORMALS.tsv : two tab-separated columns, one line per normal sample
#                   <name>   </path/to/name.bam>
#                10-20 MSS / normal samples sequenced on THIS panel and processed
#                by the same pipeline as the tumours.
#  Then set in the configuration:  msi_baseline="<OUT_DIR>/baseline/panel.list_baseline"
###############################################################################
set -euo pipefail

normals="${1:?NORMALS.tsv required}"
out="${2:?OUT_DIR required}"
panel_bed="${3:?PANEL_BED required}"
ref="${4:?REFERENCE fasta required}"
threads="${5:-8}"

for x in "$normals" "$panel_bed" "$ref"; do [ -s "$x" ] || { echo "ERROR: missing $x" >&2; exit 1; }; done
command -v msisensor-pro >/dev/null || { echo "ERROR: msisensor-pro not found" >&2; exit 1; }
command -v bedtools      >/dev/null || { echo "ERROR: bedtools not found" >&2; exit 1; }
n=$(grep -c . "$normals")
[ "$n" -ge 10 ] || echo "WARNING: only $n normals - 10-20 recommended"

mkdir -p "$out/baseline"

echo "[1/3] scanning microsatellites in the reference"
[ -s "$out/reference.list" ] || msisensor-pro scan -d "$ref" -o "$out/reference.list"

echo "[2/3] keeping sites inside the panel"
awk 'BEGIN{OFS="\t"} NR>1 { print $1, ($2>0?$2-1:0), $2 + $3*$5, NR }' "$out/reference.list" \
  | bedtools intersect -u -a stdin -b "$panel_bed" | cut -f4 > "$out/panel.rows"
awk 'NR==FNR{k[$1]=1; next} FNR==1 || (FNR in k)' "$out/panel.rows" "$out/reference.list" > "$out/panel.list"
echo "      panel microsatellites: $(($(wc -l < "$out/panel.list") - 1))"

echo "[3/3] building baseline from $n normals"
msisensor-pro baseline -d "$out/panel.list" -i "$normals" -o "$out/baseline" -b "$threads"

bl=$(find "$out/baseline" -maxdepth 1 -name '*_baseline' | head -n1)
if [ -n "$bl" ]; then
  echo "Done. Set in the configuration:  msi_baseline=\"$bl\""
else
  echo "Baseline step finished but no *_baseline file found in $out/baseline - check msisensor-pro output" >&2
  exit 1
fi
