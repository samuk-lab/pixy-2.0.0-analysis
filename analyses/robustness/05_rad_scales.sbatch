#!/usr/bin/env bash
#SBATCH --job-name=rob_rad_scales
#SBATCH --partition=intel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --array=1-6
#SBATCH --output=logs/%x_%A_%a.out
# pixy at the locus, w<bp> and (downstream) pooled scales for wgs and each RAD dataset (Supplementary Note 3)
#   -> data/<arm>/scales/<dataset>/<scale>/<mode>/pixy_<stat>.txt; array assumes two enzyme pairs
# needs 04_rad_build.sbatch:  sbatch --dependency=afterok:<04 job id> 05_rad_scales.sbatch
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"
require_tool pixy

mapfile -t DATASETS < <(echo wgs; pair_ids)
TASK=$(( ${SLURM_ARRAY_TASK_ID:-1} - 1 ))
ARM="${ARMS[$(( TASK / ${#DATASETS[@]} ))]}"
DATASET="${DATASETS[$(( TASK % ${#DATASETS[@]} ))]}"
[[ -n "${ARM:-}" ]] || die "task ${SLURM_ARRAY_TASK_ID} is outside arms x datasets"

POPS="$(arm_pops "${ARM}")"
OUT="${MOD_DIR}/data/${ARM}/scales/${DATASET}"
WINDOWS="w10000,w100000,w1000000"

if [[ "${DATASET}" == "wgs" ]]; then
    info "[${ARM}/wgs] ${WINDOWS}"
    bash "${MOD_DIR}/lib/run_pixy_scales.sh" "$(arm_vcf "${ARM}")" "${POPS}" "${OUT}" "${WINDOWS}"
else
    RAD="${MOD_DIR}/data/${ARM}/rad/${ARM}.${DATASET}.vcf.gz"
    BED="${MOD_DIR}/data/${ARM}/rad/${ARM}.${DATASET}.rad_loci.bed"
    [[ -s "${RAD}" ]] || die "missing ${RAD} - run 04_rad_build.sbatch first"
    info "[${ARM}/${DATASET}] locus,${WINDOWS}"
    bash "${MOD_DIR}/lib/run_pixy_scales.sh" "${RAD}" "${POPS}" "${OUT}" "locus,${WINDOWS}" "${BED}"
fi
info "[${ARM}/${DATASET}] done"
