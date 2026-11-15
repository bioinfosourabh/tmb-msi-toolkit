#!/usr/bin/env bash
# tmb_callable_territory.sh - TMB denominator for one sample:
#   panel CDS restricted to bases with read depth >= tmb_min_dp in THIS sample.
#
# usage: tmb_callable_territory.sh SAMPLE BAM OUT_DIR CONFIG
#   writes OUT_DIR/SAMPLE.tmb_callable.bed (+ mosdepth files OUT_DIR/SAMPLE.tmb_depth.*)
#
# mosdepth --fast-mode counts both mates of an overlapping read pair, the same way Mutect2
# counts FORMAT DP / AD. Without it, a fully overlapping pair is counted once and the
# territory comes out at about half the depth used for the variant calls when inserts are
# shorter than twice the read length.
# Needs: mosdepth, bedtools. Config keys: tmb_min_dp, tmb_base_bed, cov_mapq, cov_flag, threads_mosdepth
set -euo pipefail
[[ $# -eq 4 ]] || { sed -n '2,14p' "$0" >&2; exit 2; }
SAMPLE="$1"; BAM="$2"; OUT="$3"; CONFIG="$4"
# shellcheck source=/dev/null
source "$CONFIG"
: "${tmb_min_dp:?}" "${tmb_base_bed:?}" "${cov_mapq:=20}" "${cov_flag:=1796}" "${threads_mosdepth:=4}"
for f in "$BAM" "$tmb_base_bed"; do [[ -s "$f" ]] || { echo "missing $f" >&2; exit 1; }; done
mkdir -p "$OUT"

mosdepth --fast-mode --quantize "0:${tmb_min_dp}:" --mapq "$cov_mapq" --flag "$cov_flag" \
    --threads "$threads_mosdepth" --no-per-base "${OUT}/${SAMPLE}.tmb_depth" "$BAM"
zcat "${OUT}/${SAMPLE}.tmb_depth.quantized.bed.gz" \
    | awk -v T="$tmb_min_dp" 'BEGIN{OFS="\t"} { split($4,q,":"); if(q[1]==T) print $1,$2,$3 }' \
    | bedtools intersect -a stdin -b "$tmb_base_bed" \
    | sort -k1,1 -k2,2n | bedtools merge > "${OUT}/${SAMPLE}.tmb_callable.part.bed"
mv -f "${OUT}/${SAMPLE}.tmb_callable.part.bed" "${OUT}/${SAMPLE}.tmb_callable.bed"
echo "TMB callable territory (read depth >= ${tmb_min_dp}): $(awk '{t+=$3-$2} END{printf "%.4f Mb", t/1e6}' "${OUT}/${SAMPLE}.tmb_callable.bed")"
