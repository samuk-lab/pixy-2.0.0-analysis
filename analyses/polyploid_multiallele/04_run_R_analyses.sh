#!/bin/bash -l

#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=8G
#SBATCH --job-name=pixy_R_analyses
#SBATCH -p batch
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x.%j.out

# run the four figure-feeding summary scripts on data/aggregated/
# -> *_summary.tsv (read by figures/) + sanity-check pdfs in analysis/figs/
# usage: sbatch 04_run_R_analyses.sh or ./04_run_R_analyses.sh; RSCRIPT=/path/to/Rscript overrides

set -euo pipefail

cd "$(dirname "$(readlink -f "$0")")/analysis"

RSCRIPT="${RSCRIPT:-Rscript}"

ts() { date '+%F %T'; }

echo "[$(ts)] R analyses: starting in $(pwd)"
echo "[$(ts)] Rscript: $($RSCRIPT --version 2>&1 | head -1)"

for script in 03_missingness_sweep.R \
              07_thetaw_tajimaD.R \
              08_multiallelic_frac.R \
              11_dxy_fst_theta_sweep.R; do
    echo
    echo "[$(ts)] === Running $script ==="
    "$RSCRIPT" "$script"
    echo "[$(ts)] === Done: $script ==="
done

echo
echo "[$(ts)] All R analyses complete. Figures:"
ls figs/*.pdf
