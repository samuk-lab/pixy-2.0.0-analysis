#!/usr/bin/env bash
# build the three conda envs via sbatch

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(cd "$(dirname "$0")" && pwd)}"
LOG_DIR="${PROJECT_DIR}/logs"

mkdir -p "${LOG_DIR}"

SBATCH="${SBATCH:-$(command -v sbatch 2>/dev/null || true)}"
[[ -x "${SBATCH}" ]] || { echo "sbatch not found; set SBATCH" >&2; exit 1; }

submit_env() {
  local name="$1" yml="${PROJECT_DIR}/envs/$2"
  [[ -f "${yml}" ]] || { echo "Missing ${yml}" >&2; exit 1; }
  "${SBATCH}" \
    --job-name="env_${name}" \
    --partition=short \
    --ntasks=1 --cpus-per-task=1 \
    --mem=16G --time=01:00:00 \
    --output="${LOG_DIR}/env_${name}_%j.out" \
    --error="${LOG_DIR}/env_${name}_%j.err" \
    --wrap="source ~/.bashrc
            # clear the cached conda-forge index first: a stale index predating a
            # freshly published pixy release once made the solve fail *after* the old
            # env was already removed, destroying it.
            mamba clean --index-cache -y 2>/dev/null || true
            mamba env remove -n '${name}' -y 2>/dev/null || true
            mamba env create -f '${yml}'" \
  | awk '{print $NF}'
}

echo "=== Creating conda environments ==="
vcfsim_jid=$(submit_env vcfsim vcfsim.yml);       echo "  vcfsim    → job ${vcfsim_jid}"
pixy_old_jid=$(submit_env old_pixy pixy_old.yml); echo "  old_pixy  → job ${pixy_old_jid}"
pixy_new_jid=$(submit_env new_pixy pixy_new.yml); echo "  new_pixy  → job ${pixy_new_jid}"

echo ""
echo "All env jobs submitted. Monitor with:"
echo "  squeue -u \$USER -j ${vcfsim_jid},${pixy_old_jid},${pixy_new_jid}"

echo ""
echo "When the env jobs finish, follow the run order in README.md."
