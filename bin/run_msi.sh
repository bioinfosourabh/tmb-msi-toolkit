#!/usr/bin/env bash
# run_msi.sh - MSI for one tumour BAM, then classification with tmb-msi.
#
# usage: run_msi.sh SAMPLE BAM OUT_DIR CONFIG
#   writes OUT_DIR/SAMPLE (tool output) and OUT_DIR/SAMPLE.msi.tsv
#
# msisensor-pro with a panel baseline when msi_baseline is set (recommended; see
# bin/build_msi_baseline.sh), otherwise MSIsensor2 tumour-only with its hg38 models.
# Default cut-offs: 10% (msisensor-pro) / 20% (MSIsensor2); msi_min_sites -> Indeterminate.
set -euo pipefail
[[ $# -eq 4 ]] || { sed -n '2,11p' "$0" >&2; exit 2; }
SAMPLE="$1"; BAM="$2"; OUT="$3"; CONFIG="$4"
# shellcheck source=/dev/null
source "$CONFIG"
: "${msi_baseline:=}" "${msi_models:=}" "${msi_bed:=}" "${msi_threads:=4}"
mkdir -p "$OUT"
if [[ -n "$msi_baseline" ]]; then
    tool="msisensor-pro"
    msisensor-pro pro -d "$msi_baseline" -t "$BAM" -o "${OUT}/${SAMPLE}" -b "$msi_threads"
else
    tool="msisensor2"
    [[ -d "$msi_models" ]] || { echo "msi_models directory not found: $msi_models" >&2; exit 1; }
    region=()
    [[ -n "$msi_bed" ]] && region=( -e "$msi_bed" )
    msisensor2 msi -M "$msi_models" -t "$BAM" "${region[@]}" -o "${OUT}/${SAMPLE}" -b "$msi_threads"
fi
tmb-msi msi --input "${OUT}/${SAMPLE}" --tool "$tool" --sample "$SAMPLE" --config "$CONFIG" \
    --out "${OUT}/${SAMPLE}.msi.tsv"
