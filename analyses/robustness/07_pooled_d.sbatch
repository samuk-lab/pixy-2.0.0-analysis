#!/usr/bin/env bash
#SBATCH --job-name=rob_pooled_d
#SBATCH --partition=intel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=1-150
#SBATCH --output=logs/%x_%A_%a.out
# Tajima's D when dispersed loci are pooled (Supplementary Note 3, Figure S5c)
# arms in config/pooled_d_arms.tsv; per replicate: vcfsim, keep RAD-like loci, pixy per locus and pooled
#   -> data/pooled_d/task_<id>.<stat>.tsv; 3 arms x 50 tasks x 20 reps; REPS_PER_TASK for a smoke test
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"
require_tool pixy
require_tool bcftools

NE=1720600; MU=5.49e-9; N_SAMPLES=10; PLOIDY=2
TASKS_PER_ARM=50
ARMS_TSV="${MOD_DIR}/config/pooled_d_arms.tsv"
TASK_ID="${SLURM_ARRAY_TASK_ID:-1}"
IFS=$'\t' read -r ARM SEQ_LEN RECOMB N_LOCI LOCUS_LEN SPACING N_REPS SEED_START _ \
    < <(awk -v n=$(( (TASK_ID - 1) / TASKS_PER_ARM + 2 )) 'NR==n' "${ARMS_TSV}")
[[ -n "${ARM:-}" ]] || die "task ${TASK_ID} is outside the arm table"
CHUNK=$(( (TASK_ID - 1) % TASKS_PER_ARM ))
REPS_PER_TASK="${REPS_PER_TASK:-$(( N_REPS / TASKS_PER_ARM ))}"
FIRST=$(( SEED_START + CHUNK * (N_REPS / TASKS_PER_ARM) ))

WORK="${MOD_DIR}/data/_work/pooled_d/task_${TASK_ID}"
DEST="${MOD_DIR}/data/pooled_d/task_${TASK_ID}"
rm -rf "${WORK}"; mkdir -p "${WORK}" "$(dirname "${DEST}")"
rm -f "${DEST}".*.tsv
META_HDR=$'arm\tseed'
info "[task ${TASK_ID}] ${ARM}: seeds ${FIRST}..$(( FIRST + REPS_PER_TASK - 1 )), ${N_LOCI} loci x ${LOCUS_LEN} bp"

POPS="${WORK}/pops.tsv"
for (( i = 1; i <= N_SAMPLES; i++ )); do printf 'tsk_%d\tpop1\n' "${i}"; done > "${POPS}"

for (( seed = FIRST; seed < FIRST + REPS_PER_TASK; seed++ )); do
    rw="${WORK}/rep_${seed}"; mkdir -p "${rw}"
    # same vcfsim call as ../polyploid_multiallele/02_run_arm.sh, no missing data
    if ! conda run -n vcfsim vcfsim --chromosome 1 --replicates 1 --seed "${seed}" \
            --sequence_length "${SEQ_LEN}" --ploidy "${PLOIDY}" --Ne "${NE}" --mu "${MU}" \
            --percent_missing_sites 0 --percent_missing_genotypes 0 \
            --output_file "${rw}/myvcf" --sample_size "${N_SAMPLES}" \
            --recombination_rate "${RECOMB}" >/dev/null 2>&1; then
        info "seed ${seed}: vcfsim failed; skipping"; rm -rf "${rw}"; continue
    fi
    bgzip -f "${rw}/myvcf${seed}.vcf"
    tabix -f -p vcf "${rw}/myvcf${seed}.vcf.gz"
    # contig name from the index; a "bcftools query | head" here dies of SIGPIPE under pipefail
    chrom="$(tabix -l "${rw}/myvcf${seed}.vcf.gz")"

    # evenly spaced loci, centred in their spacing interval; BED is 0-based half-open
    awk -v c="${chrom}" -v n="${N_LOCI}" -v len="${LOCUS_LEN}" -v sp="${SPACING}" \
        'BEGIN{OFS="\t"; off=int((sp-len)/2); for (i=0;i<n;i++) print c, i*sp+off, i*sp+off+len}' > "${rw}/loci.bed"
    awk 'BEGIN{OFS="\t"} NR==1{c=$1; s=$2} {e=$3} END{print c, s, e}' "${rw}/loci.bed" > "${rw}/pooled.bed"
    bcftools view -R "${rw}/loci.bed" "${rw}/myvcf${seed}.vcf.gz" -Oz -o "${rw}/rad.vcf.gz"
    tabix -f -p vcf "${rw}/rad.vcf.gz"

    export STATS="pi watterson_theta tajima_d"
    bash "${MOD_DIR}/lib/run_pixy_scales.sh" "${rw}/rad.vcf.gz" "${POPS}" "${rw}/out" locus "${rw}/loci.bed"
    mv "${rw}/out/locus" "${rw}/out/per_locus"
    bash "${MOD_DIR}/lib/run_pixy_scales.sh" "${rw}/rad.vcf.gz" "${POPS}" "${rw}/out" locus "${rw}/pooled.bed"
    mv "${rw}/out/locus" "${rw}/out/pooled"

    collect_pixy "${rw}/out" "${META_HDR}" "${ARM}"$'\t'"${seed}" "${DEST}"
    rm -rf "${rw}"
done

rm -rf "${WORK}"
info "[task ${TASK_ID}] done"
