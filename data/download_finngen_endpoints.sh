#!/bin/bash
# Download the FinnGen R10 summary statistics read from disk by
# mr/scripts/mr_decode_to_fracture_falls.R.
#
# Publicly available, no registration required: https://r10.finngen.fi/
#
# The clinical-endpoint MR (mr/scripts/mr_st10_to_clinical_endpoints.R) uses the
# FinnGen release hosted on OpenGWAS instead (finn-b-* IDs, fetched over the
# API), so it needs no local download.
#
# Usage: bash data/download_finngen_endpoints.sh

source "${ALST_REPO:-.}/config/config.sh"

set -euo pipefail

OUTDIR="${ALST_DATA_DIR}/finngen_r10"
mkdir -p "$OUTDIR"

BASE_URL="https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10"

declare -A ENDPOINTS=(
  ["FALLS"]="Falls"
  ["M13_OSTEOPOROSIS"]="Osteoporosis"
  ["ST19_FRACT_FEMUR"]="Fracture of femur"
)

for code in "${!ENDPOINTS[@]}"; do
  label="${ENDPOINTS[$code]}"
  outfile="${OUTDIR}/finngen_R10_${code}.gz"

  if [ -s "$outfile" ]; then
    echo "[SKIP] ${label} (${code}) — already present"
    continue
  fi

  echo "[DOWNLOAD] ${label} (${code}) — approximately 800 MB"
  if ! curl -fL --retry 3 -o "$outfile" "${BASE_URL}_${code}.gz"; then
    echo "  [ERROR] download failed for ${code}" >&2
    rm -f "$outfile"
    exit 1
  fi
  echo "  [OK] $(du -h "$outfile" | cut -f1)"
done

echo ""
ls -lh "$OUTDIR"/
