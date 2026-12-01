#!/usr/bin/env bash
# clear new-pixy fst tsvs, then submit pixy 2.2.3 fst-only arrays via 03_submit_pixy_new_all.sh
# vars: DEP, CORES, ARRAY_SPEC

set -euo pipefail

# slurm not on PATH in non-interactive ssh
export PATH="/opt/linux/rocky/8.x/x86_64/pkgs/slurm/24.11.1/bin:${PATH}"

PROJECT_DIR="${PROJECT_DIR:-$(cd "$(dirname "$0")" && pwd)}"

CORES="${CORES:-1 2 4 8 16}"
ARRAY_SPEC="${ARRAY_SPEC:-1-100%25}"
DEP="${DEP:-}"

RESULTS_DIR="${PROJECT_DIR}/data/results"

echo "=== Clearing existing new-pixy FST result TSVs ===" >&2
for ncores in ${CORES}; do
  f="${RESULTS_DIR}/pixy_new_fst_10Mb_cores_${ncores}.tsv"
  if [[ -f "${f}" ]]; then
    rm -f "${f}"
    echo "  removed $(basename "${f}")" >&2
  fi
done

echo "=== Submitting pixy 2.2.3 FST benchmark ===" >&2
echo "    Cores : ${CORES}" >&2
echo "    Array : ${ARRAY_SPEC}" >&2
[[ -n "${DEP}" ]] && echo "    Dep   : ${DEP}" >&2

STATS="fst" \
CORES="${CORES}" \
ARRAY_SPEC="${ARRAY_SPEC}" \
DEP="${DEP}" \
PROJECT_DIR="${PROJECT_DIR}" \
bash "${PROJECT_DIR}/03_submit_pixy_new_all.sh"
