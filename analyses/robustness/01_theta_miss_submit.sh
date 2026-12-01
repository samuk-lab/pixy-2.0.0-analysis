#!/bin/bash
# submit the theta x missingness corner arms (Figure S3, Table S5); arms from config/sim_params.tsv
# runs ../polyploid_multiallele/02_run_arm.sh + 03_concat_and_analyze.sh unmodified here -> data/aggregated/
#   ./01_theta_miss_submit.sh [--dry-run] [--include 'oct.*miss75']
set -euo pipefail

INCLUDE=""; DRY_RUN=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --include) INCLUDE="$2"; shift 2 ;;
        --dry-run) DRY_RUN=1; shift ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done

cd "$(dirname "$(readlink -f "$0")")"
HARNESS="$(cd ../polyploid_multiallele && pwd)"
PARAMS_TSV="config/sim_params.tsv"
N_ARRAY_TASKS="${N_ARRAY_TASKS:-100}"
CONCURRENT="${CONCURRENT:-50}"
PARTITION="${PARTITION:-short}"
TIMELIMIT="${TIMELIMIT:-01:45:00}"
CPUS="${CPUS:-2}"

for need in "${HARNESS}/02_run_arm.sh" "${HARNESS}/03_concat_and_analyze.sh" \
            "${HARNESS}/analysis/aggregate_one_rep.py" "${PARAMS_TSV}"; do
    [[ -s "${need}" ]] || { echo "missing ${need}" >&2; exit 1; }
done
mkdir -p logs data

ARMS=$(awk -F'\t' -v re="${INCLUDE}" 'NR>1 && (re=="" || $1 ~ re) {print $1}' "${PARAMS_TSV}")
[[ -n "${ARMS}" ]] || { echo "no arms matched" >&2; exit 1; }
echo "[submit] $(echo "${ARMS}" | wc -l | tr -d ' ') arm(s), ${N_ARRAY_TASKS} tasks each (%${CONCURRENT}), ${CPUS} cores/task, partition ${PARTITION}"

EXPORTS="ALL,N_ARRAY_TASKS=${N_ARRAY_TASKS},PARAMS_TSV=${PARAMS_TSV},AGGREGATOR=${HARNESS}/analysis/aggregate_one_rep.py"
JOB_IDS=()
for ARM in ${ARMS}; do
    CMD=(sbatch --parsable --job-name="run_${ARM}" --array="1-${N_ARRAY_TASKS}%${CONCURRENT}"
         --partition "${PARTITION}" --time "${TIMELIMIT}" --cpus-per-task="${CPUS}" --mem-per-cpu=1G --chdir "$(pwd)"
         --export="${EXPORTS},ARM_NAME=${ARM}" "${HARNESS}/02_run_arm.sh")
    if (( DRY_RUN )); then echo "  [DRY] ${CMD[*]}"; continue; fi
    JOB_ID=$("${CMD[@]}")
    JOB_IDS+=("${JOB_ID}")
    printf '  %-36s array %s\n' "${ARM}" "${JOB_ID}"
done
(( DRY_RUN )) && { echo "[submit] dry run: concat would follow with afterok on the above"; exit 0; }

DEP=$(IFS=':'; echo "${JOB_IDS[*]}")
CONCAT=$(sbatch --parsable --dependency="afterok:${DEP}" --partition "${PARTITION}" --time "${TIMELIMIT}" \
    --chdir "$(pwd)" --export="ALL,PARAMS_TSV=${PARAMS_TSV},ARMS=$(echo "${ARMS}" | tr '\n' ' ')" \
    "${HARNESS}/03_concat_and_analyze.sh")
echo "[submit] concat ${CONCAT} (afterok on ${#JOB_IDS[@]} arrays); aggregated arms -> data/aggregated/"
