#!/usr/bin/env bash
# robustness helpers: sibling-module paths, plus the empirical module's shell helpers
# (info, die, require_tool, activate_env, arm_config_lookup)

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
EMP_DIR="${EMP_DIR:-$(cd "${MOD_DIR}/../empirical-tests" && pwd)}"
POLY_DIR="${POLY_DIR:-$(cd "${MOD_DIR}/../polyploid_multiallele" && pwd)}"
# second copy of the empirical module to search for reference fastas
EMP_INPUT_DIR="${EMP_INPUT_DIR:-${EMP_DIR}}"

# arm_config_lookup reads ${PROJECT_DIR}/config/arms.tsv
PROJECT_DIR="${EMP_DIR}"
# shellcheck disable=SC1091
source "${EMP_DIR}/lib/common.sh"

# pixy 2.2.3 + bcftools + python 3.11; the env behind Figure 5
PY_ENV="${PY_ENV:-empirical_tests_pixy}"
ARMS=(anopheles arenosa)

# canonical filtered all-sites vcf (05c_filter output; FORMAT keeps GT and DP only)
arm_vcf() { echo "${EMP_DIR}/data/$1/vcfs/$1.all_sites.vcf.gz"; }

# raw GATK vcf, the only one that still carries FORMAT/AD
arm_raw_vcf() { echo "${EMP_DIR}/data/$1/vcfs/$1.gatk.p$(arm_config_lookup "$1" ploidy).raw.vcf.gz"; }

# single-chromosome reference fasta
arm_fasta() {
    local name d fa
    name="$(arm_config_lookup "$1" reference_name).$(arm_config_lookup "$1" chrom).fa"
    for d in "${EMP_DIR}" "${EMP_INPUT_DIR}"; do
        fa="${d}/data/$1/reference/${name}"
        if [[ -s "${fa}" ]]; then echo "${fa}"; return 0; fi
    done
    die "reference fasta ${name} not found under ${EMP_DIR} or ${EMP_INPUT_DIR}"
}

# 2-column pixy populations file (sample<TAB>population), written once per arm
arm_pops() {
    local out="${MOD_DIR}/data/$1/pops_$1.pixy.tsv"
    if [[ ! -s "${out}" ]]; then
        mkdir -p "$(dirname "${out}")"
        awk 'BEGIN{FS=OFS="\t"} /^#/||/^sample_id/{next} {print $1, $2}' \
            "${EMP_DIR}/config/pops_$1.tsv" > "${out}.$$" && mv "${out}.$$" "${out}"
    fi
    echo "${out}"
}

# enzyme pair ids from config/enzymes.tsv, one per line
pair_ids() { awk -F'\t' 'NR>1 {print $1}' "${MOD_DIR}/config/enzymes.tsv"; }

# append <outdir>/<scale>/<mode>/pixy_*.txt to <dest>.<stat>.tsv with metadata columns; one dest per task
#   collect_pixy <outdir> <meta header, tab-separated> <meta values, tab-separated> <dest prefix>
collect_pixy() {
    local outdir="$1" hdr="$2" vals="$3" dest="$4" out stat scale mode
    for out in "${outdir}"/*/*/pixy_*.txt; do
        [[ -s "${out}" ]] || continue
        stat="$(basename "${out}" .txt)"; stat="${stat#pixy_}"
        mode="$(basename "$(dirname "${out}")")"
        scale="$(basename "$(dirname "$(dirname "${out}")")")"
        if [[ ! -s "${dest}.${stat}.tsv" ]]; then
            printf '%s\tscale\tmode\t%s\n' "${hdr}" "$(head -n 1 "${out}")" > "${dest}.${stat}.tsv"
        fi
        awk -v m="${vals}"$'\t'"${scale}"$'\t'"${mode}" 'NR>1 {print m "\t" $0}' "${out}" >> "${dest}.${stat}.tsv"
    done
}
