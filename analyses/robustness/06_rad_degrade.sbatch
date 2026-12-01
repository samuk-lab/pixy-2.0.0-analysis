#!/usr/bin/env bash
#SBATCH --job-name=rob_rad_degrade
#SBATCH --partition=intel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --array=1-48
#SBATCH --output=logs/%x_%A_%a.out
# controlled degradation: sites, loci and frag ladders of config/ladders.tsv (Supplementary Note 4)
#   -> data/<arm>/degrade/task_<id>.<stat>.tsv; 48 tasks, resize if ladders/enzymes change; REPS=1 for a smoke test
# needs 04_rad_build.sbatch:  sbatch --dependency=afterok:<04 job id> 06_rad_degrade.sbatch
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"
require_tool pixy
require_tool bcftools

##########
# task table: arm, ladder, level, n_reps, dataset
##########
TASK_ID="${SLURM_ARRAY_TASK_ID:-1}"
TASK_LINE=$(
    for arm in "${ARMS[@]}"; do
        while IFS=$'\t' read -r ladder dataset level n_reps; do
            [[ "${ladder}" == "ladder" ]] && continue
            if [[ "${dataset}" == "rad" ]]; then
                for pair in $(pair_ids); do printf '%s\t%s\t%s\t%s\t%s\n' "${arm}" "${ladder}" "${level}" "${n_reps}" "${pair}"; done
            else
                printf '%s\t%s\t%s\t%s\twgs\n' "${arm}" "${ladder}" "${level}" "${n_reps}"
            fi
        done < "${MOD_DIR}/config/ladders.tsv"
    done | awk -v n="${TASK_ID}" 'NR==n'
)
[[ -n "${TASK_LINE}" ]] || die "task ${TASK_ID} is outside the task table"
IFS=$'\t' read -r ARM LADDER LEVEL N_REPS DATASET <<< "${TASK_LINE}"
N_REPS="${REPS:-${N_REPS}}"

POPS="$(arm_pops "${ARM}")"
WORK="${MOD_DIR}/data/_work/degrade/task_${TASK_ID}"
DEST="${MOD_DIR}/data/${ARM}/degrade/task_${TASK_ID}"
rm -rf "${WORK}"; mkdir -p "${WORK}" "$(dirname "${DEST}")"
rm -f "${DEST}".*.tsv
META_HDR=$'arm\tdataset\tladder\tlevel\trep'
info "[task ${TASK_ID}] ${ARM} ${DATASET} ${LADDER} level=${LEVEL} reps=${N_REPS}"

if [[ "${DATASET}" != "wgs" ]]; then
    RAD="${MOD_DIR}/data/${ARM}/rad/${ARM}.${DATASET}.vcf.gz"
    LOCI="${MOD_DIR}/data/${ARM}/rad/${ARM}.${DATASET}.rad_loci.bed"
    [[ -s "${RAD}" ]] || die "missing ${RAD} - run 04_rad_build.sbatch first"
fi

for (( rep = 1; rep <= N_REPS; rep++ )); do
    seed=$(( TASK_ID * 1000 + rep ))
    rw="${WORK}/rep_${rep}"; mkdir -p "${rw}"
    case "${LADDER}" in
        sites)
            { bcftools view -h "${RAD}"
              bcftools view -H "${RAD}" | awk -v s="${seed}" -v keep="${LEVEL}" 'BEGIN{srand(s)} rand()<keep'
            } | bgzip > "${rw}/deg.vcf.gz"
            tabix -f -p vcf "${rw}/deg.vcf.gz"
            bash "${MOD_DIR}/lib/run_pixy_scales.sh" "${rw}/deg.vcf.gz" "${POPS}" "${rw}/out" \
                locus,w100000,w1000000 "${LOCI}"
            ;;
        loci)
            awk -v s="${seed}" -v keep="${LEVEL}" 'BEGIN{srand(s)} rand()<keep' "${LOCI}" > "${rw}/loci.bed"
            [[ -s "${rw}/loci.bed" ]] || { info "rep ${rep}: no loci kept; skipping"; continue; }
            bcftools view -R "${rw}/loci.bed" "${RAD}" -Oz -o "${rw}/deg.vcf.gz"
            tabix -f -p vcf "${rw}/deg.vcf.gz"
            bash "${MOD_DIR}/lib/run_pixy_scales.sh" "${rw}/deg.vcf.gz" "${POPS}" "${rw}/out" \
                locus,w100000,w1000000 "${rw}/loci.bed"
            ;;
        frag)
            python3 "${MOD_DIR}/lib/frag_windows.py" --chrom "$(arm_config_lookup "${ARM}" chrom)" \
                --length "$(arm_config_lookup "${ARM}" chrom_size)" --n50 "${LEVEL}" --window 10000 \
                --seed "${seed}" > "${rw}/frag.bed"
            bash "${MOD_DIR}/lib/run_pixy_scales.sh" "$(arm_vcf "${ARM}")" "${POPS}" "${rw}/out" \
                locus "${rw}/frag.bed"
            ;;
        *) die "unknown ladder '${LADDER}'" ;;
    esac
    collect_pixy "${rw}/out" "${META_HDR}" "${ARM}"$'\t'"${DATASET}"$'\t'"${LADDER}"$'\t'"${LEVEL}"$'\t'"${rep}" "${DEST}"
    rm -rf "${rw}"
done

rm -rf "${WORK}"
info "[task ${TASK_ID}] done"
