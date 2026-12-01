#!/usr/bin/env bash
#SBATCH --job-name=rob_calib_d
#SBATCH --partition=intel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
# ploidy 8 / theta 0.100 needs ~30G: all genotype matrices are held at once
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --array=1-6
#SBATCH --output=logs/%x_%A_%a.out
# finite-sites neutral Tajima's D reference for the corner cells (Supplementary Note 1, Table S5)
# 6 tasks = ploidy {2, 8} x theta {005, 025, 100}; then:
#   sbatch --dependency=afterok:<this job id> analysis/01b_merge_corner_reference.sbatch
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"

# env built on first use (envs/calib_d.yml); submit --array=1 alone first to avoid a build race
ENV_CALIB=robustness_calib_d

# find the env by interpreter path: `conda run -n` can miss envs under other envs_dirs
calib_python() {
    local d
    for d in "${CALIB_ENVS_DIR:-${HOME}/.conda/envs}" \
             "${HOME}/.conda/envs" "$(conda info --base 2>/dev/null)/envs"; do
        if [[ -x "${d}/${ENV_CALIB}/bin/python3" ]]; then
            echo "${d}/${ENV_CALIB}/bin/python3"; return 0
        fi
    done
    return 1
}

if ! calib_python >/dev/null; then
    info "creating ${ENV_CALIB}"
    # --all clears a corrupted libmamba solv cache that --index-cache did not
    conda clean --all -y || true
    if command -v mamba >/dev/null 2>&1; then
        mamba env create -y -f "${MOD_DIR}/envs/calib_d.yml"
    else
        conda env create -y --solver=classic -f "${MOD_DIR}/envs/calib_d.yml"
    fi
fi
# activate_env cannot switch envs twice, so call the interpreter directly
CALIB_PY="$(calib_python)" || die "cannot find ${ENV_CALIB} after creating it"
info "using ${CALIB_PY}"

"${CALIB_PY}" -c "import msprime, allel; from pixy.calc import calc_tajima_d_stdev" \
    || die "${ENV_CALIB} is missing msprime, scikit-allel or pixy"

cd "${MOD_DIR}/analysis"

TASK=$(( ${SLURM_ARRAY_TASK_ID:-1} - 1 ))
PLOIDIES=(2 8)
TAGS=(005 025 100)
PLOIDY="${PLOIDIES[$(( TASK / ${#TAGS[@]} ))]}"
TAG="${TAGS[$(( TASK % ${#TAGS[@]} ))]}"

export N_WINDOWS="${N_WINDOWS:-40000}"
info "calibrating ploidy ${PLOIDY}, theta ${TAG}, N_WINDOWS=${N_WINDOWS}"

"${CALIB_PY}" 01b_calibrate_corner_tajimaD.py "${PLOIDY}" "${TAG}"

info "done ploidy ${PLOIDY} theta ${TAG}"
