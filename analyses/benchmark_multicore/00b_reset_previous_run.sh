#!/usr/bin/env bash
# wipe a previous benchmark run (results, pixy output, logs) before resubmitting; summaries are appended, so stale ones double every cell.
# keeps simulated vcfs except the collided seeds, which 01 then regenerates.
# usage: 00b_reset_previous_run.sh [--yes]   (dry run without --yes)

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
DATA_DIR="${PROJECT_DIR}/data"
VCF_DIR="${DATA_DIR}/vcfs/dm_10Mb"

# seeds whose VCFs were byte-identical (11 was built from 1's simulation)
COLLIDED_SEEDS=(1 11)

apply=0
[[ "${1:-}" == "--yes" ]] && apply=1

rm_path() {
  local p="$1"
  [[ -e "${p}" ]] || return 0
  if (( apply )); then
    rm -rf "${p}"
    echo "  removed  ${p#"${PROJECT_DIR}/"}"
  else
    echo "  would rm ${p#"${PROJECT_DIR}/"}"
  fi
}

echo "== results and per-cell summaries"
rm_path "${DATA_DIR}/results"

echo "== pixy working output"
for d in pixy_old_out pixy_new_out pixy_mem_out pixy_mem_old_out zarr zarr_mem; do
  rm_path "${DATA_DIR}/${d}"
done

echo "== logs"
rm_path "${PROJECT_DIR}/logs"

echo "== simulated VCFs (kept, except the collided seeds)"
if [[ -d "${VCF_DIR}" ]]; then
  for seed in "${COLLIDED_SEEDS[@]}"; do
    rm_path "${VCF_DIR}/dm_sim_vcf_seed_${seed}.vcf.gz"
    rm_path "${VCF_DIR}/dm_sim_vcf_seed_${seed}.vcf.gz.tbi"
  done
  # intermediates from tasks that died mid-simulation
  rm_path "${VCF_DIR}/_work"
  while IFS= read -r stray; do
    rm_path "${stray}"
  done < <(find "${VCF_DIR}" -maxdepth 1 -name '*.vcf' -print)

  kept=$(find "${VCF_DIR}" -maxdepth 1 -name '*.vcf.gz' | wc -l)
  echo "  ${kept} VCFs currently present (100 expected after 01 backfills)"
else
  echo "  ${VCF_DIR#"${PROJECT_DIR}/"} does not exist; 01 will simulate all seeds"
fi

if (( apply )); then
  echo
  echo "Reset complete. Next: sbatch 01_simulate_vcfs.sbatch (backfills the deleted seeds)."
else
  echo
  echo "Dry run — nothing deleted. Re-run with --yes to apply."
fi
