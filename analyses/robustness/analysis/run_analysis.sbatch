#!/usr/bin/env bash
#SBATCH --job-name=rob_analysis
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
# run one robustness analysis script under SLURM
#   sbatch --job-name=rob_01 analysis/run_analysis.sbatch 01_corner_arms.R
set -euo pipefail

SCRIPT="${1:?usage: run_analysis.sbatch <script.R|script.py>}"
MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
cd "${MOD_DIR}/analysis"

echo "[$(date '+%F %T')] ${SCRIPT} on $(hostname), mem=${SLURM_MEM_PER_NODE:-NA}M"

case "${SCRIPT}" in
    *.R)
        module load R/4.5.2
        Rscript "${SCRIPT}"
        ;;
    *.py)
        # shellcheck disable=SC1091
        source "${MOD_DIR}/lib/common.sh"
        activate_env "${PY_ENV}"
        python3 "${SCRIPT}" "${@:2}"
        ;;
    *) echo "unknown script type: ${SCRIPT}" >&2; exit 2 ;;
esac

echo "[$(date '+%F %T')] done"
