#!/usr/bin/env bash
#SBATCH --job-name=rob_uplift_ladder
#SBATCH --partition=intel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-10
#SBATCH --output=logs/%x_%A_%a.out
# multiallelic pi/dxy uplift under stricter extra-allele support (Supplementary Note 2, Figure S4c)
#   -> data/<arm>/uplift/<level>/w10000/<mode>/pixy_{pi,dxy}.txt; 2 arms x 5 levels of config/support_levels.tsv
# needs 02_depth_support.sbatch: sbatch --dependency=afterok:<02 job id> 03_uplift_ladder.sbatch
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"
require_tool pixy
require_tool bcftools

LEVELS_TSV="${MOD_DIR}/config/support_levels.tsv"
N_LEVELS=$(( $(wc -l < "${LEVELS_TSV}") - 1 ))
TASK=$(( ${SLURM_ARRAY_TASK_ID:-1} - 1 ))
ARM="${ARMS[$(( TASK / N_LEVELS ))]}"
IFS=$'\t' read -r LEVEL MIN_COPIES MIN_CARRIERS MIN_READS _ \
    < <(awk -v n=$(( TASK % N_LEVELS + 2 )) 'NR==n' "${LEVELS_TSV}")

VCF="$(arm_vcf "${ARM}")"; POPS="$(arm_pops "${ARM}")"
SUPPORT="${MOD_DIR}/data/${ARM}/support/${ARM}.extra_alleles.tsv.gz"
OUT="${MOD_DIR}/data/${ARM}/uplift/${LEVEL}"
WORK="${MOD_DIR}/data/_work/uplift/${ARM}_${LEVEL}"
mkdir -p "${OUT}" "${WORK}"
info "[${ARM}/${LEVEL}] min_copies=${MIN_COPIES} min_carriers=${MIN_CARRIERS} min_reads=${MIN_READS}"

if [[ "${LEVEL}" == "L0" ]]; then
    RUN_VCF="${VCF}"
else
    [[ -s "${SUPPORT}" ]] || die "missing ${SUPPORT} - run 02_depth_support.sbatch first"
    RUN_VCF="${WORK}/${ARM}.${LEVEL}.vcf.gz"
    bcftools view "${VCF}" \
        | python3 "${MOD_DIR}/lib/mask_weak_alleles.py" --support "${SUPPORT}" \
            --min-copies "${MIN_COPIES}" --min-carriers "${MIN_CARRIERS}" --min-reads "${MIN_READS}" \
        | bcftools view --trim-alt-alleles -Oz -o "${RUN_VCF}"
    tabix -f -p vcf "${RUN_VCF}"
fi

STATS="pi dxy" bash "${MOD_DIR}/lib/run_pixy_scales.sh" "${RUN_VCF}" "${POPS}" "${OUT}" w10000

rm -rf "${WORK}"
info "[${ARM}/${LEVEL}] done"
