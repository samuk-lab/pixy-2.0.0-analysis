#!/usr/bin/env bash
#SBATCH --job-name=rob_calib_merge
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
# re-runs 01_corner_arms.R (peak 1.4G)
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
# merge the 6 partial Tajima's D references into neutral_tajimaD_corner_reference.tsv, re-run 01_corner_arms.R
#   sbatch --dependency=afterok:<array job id> analysis/01b_merge_corner_reference.sbatch
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
cd "${MOD_DIR}/analysis"

shopt -s nullglob
PARTS=(neutral_tajimaD_corner_reference.p*_t*.tsv)
(( ${#PARTS[@]} == 6 )) || { echo "expected 6 partials, found ${#PARTS[@]}" >&2; exit 1; }

head -1 "${PARTS[0]}" > neutral_tajimaD_corner_reference.tsv
for p in "${PARTS[@]}"; do
    tail -n +2 "${p}" >> neutral_tajimaD_corner_reference.tsv
done
rm -f "${PARTS[@]}"

echo "wrote neutral_tajimaD_corner_reference.tsv:"
column -t neutral_tajimaD_corner_reference.tsv

module load R/4.5.2
Rscript 01_corner_arms.R
