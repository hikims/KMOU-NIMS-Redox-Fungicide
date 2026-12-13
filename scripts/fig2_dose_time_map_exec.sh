#!/usr/bin/env bash
# Purpose:
#   Compute the dose--time map of main Figure 2 and Supplementary Table S3
#   (beta = 8, A0 = 0, 0.1, ..., 5.0, 0 <= t <= 100).
# Driver:
#   drivers/main_fig2_dose_time_map.cpp
# Output:
#   results/dose_time_map/runs/A0_<A0>.txt      (one file per dose)
#   results/dose_time_map/B1_A0_Tobs_map.txt    (all doses, read by scripts/plot_fig2.py)
# Usage:
#   ./scripts/fig2_dose_time_map_exec.sh
# Environment (optional):
#   JOBS=8          number of doses run concurrently
#   MAP_THREADS=4   TBB threads per dose
#   TBB_PREFIX=...  TBB installation prefix (default: Homebrew on macOS)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

OUTPUT_ROOT="${OUTPUT_ROOT:-${REPO_ROOT}/results/}"
MACHINE_LABEL="${MACHINE_LABEL:-$(hostname -s)}"
JOBS="${JOBS:-8}"
export MAP_THREADS="${MAP_THREADS:-4}"

if [[ -z "${TBB_PREFIX:-}" && "$(uname -s)" == "Darwin" ]]; then
  for p in /opt/homebrew/opt/tbb /usr/local/opt/tbb; do
    [[ -d "$p/include/tbb" ]] && TBB_PREFIX="$p" && break
  done
fi

TARGET="main_fig2_dose_time_map"
make "${TARGET}" TBB_PREFIX="${TBB_PREFIX:-}" OUTPUT_ROOT="${OUTPUT_ROOT}" MACHINE_LABEL="${MACHINE_LABEL}"

MAP_DIR="${OUTPUT_ROOT}dose_time_map"
mkdir -p "${MAP_DIR}/runs" "${MAP_DIR}/logs"

DOSES=$(awk 'BEGIN { for (i = 0; i <= 50; i++) printf "%.1f\n", i / 10 }')

echo "Running ${TARGET} for $(echo "${DOSES}" | wc -l | tr -d ' ') doses, ${JOBS} at a time, ${MAP_THREADS} threads each"
start=$(date +%s)
echo "${DOSES}" | xargs -P "${JOBS}" -I{} sh -c \
  "./bin/${TARGET} {} > '${MAP_DIR}/logs/A0_{}.log' 2>&1 && tail -n 1 '${MAP_DIR}/logs/A0_{}.log'"

OUT="${MAP_DIR}/B1_A0_Tobs_map.txt"
{
  head -n 2 "${MAP_DIR}/runs/A0_0.000.txt"
  for a in ${DOSES}; do
    grep -v '^#' "${MAP_DIR}/runs/A0_$(printf '%.3f' "$a").txt"
  done
} > "${OUT}"

echo "Wrote ${OUT}"
echo "Elapsed: $(( ($(date +%s) - start) / 60 )) min"
