#!/usr/bin/env bash
#SBATCH --job-name=rob_depth_support
#SBATCH --partition=intel
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --array=1-2
#SBATCH --output=logs/%x_%A_%a.out
# sequencing depth and read support for multiallelic calls (Supplementary Note 2; Table S3, Figure S4)
#   -> data/aggregated/<arm>.depth_per_sample.tsv, data/<arm>/support/<arm>.extra_alleles.tsv.gz
# filtered vcf has no FORMAT/AD, so read counts come from the raw GATK vcf; alleles matched by sequence
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"
require_tool bcftools

ARM="${ARMS[$(( ${SLURM_ARRAY_TASK_ID:-1} - 1 ))]}"
VCF="$(arm_vcf "${ARM}")"; RAW="$(arm_raw_vcf "${ARM}")"; POPS="$(arm_pops "${ARM}")"
[[ -s "${VCF}" ]] || die "missing filtered vcf: ${VCF}"
[[ -s "${RAW}" ]] || die "missing raw vcf: ${RAW}"

OUT="${MOD_DIR}/data/${ARM}/support"
AGG="${MOD_DIR}/data/aggregated"
mkdir -p "${OUT}" "${AGG}"

bcftools query -l "${VCF}" > "${OUT}/samples.txt"
cmp -s "${OUT}/samples.txt" <(bcftools query -l "${RAW}") \
    || die "[${ARM}] sample order differs between the raw and filtered vcfs"

##########
# per-sample depth
##########
info "[${ARM}] per-sample depth"
bcftools query -f '[%DP\t]\n' "${VCF}" \
    | python3 "${MOD_DIR}/lib/depth_support.py" depth --arm "${ARM}" \
        --samples "${OUT}/samples.txt" --pops "${POPS}" \
    > "${AGG}/${ARM}.depth_per_sample.tsv"

##########
# read support for extra alleles
##########
info "[${ARM}] multiallelic sites in the filtered vcf"
bcftools view -m3 -v snps "${VCF}" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
    | gzip > "${OUT}/${ARM}.multi_sites.tsv.gz"
zcat "${OUT}/${ARM}.multi_sites.tsv.gz" | cut -f1,2 > "${OUT}/${ARM}.multi_pos.tsv"
info "[${ARM}] $(wc -l < "${OUT}/${ARM}.multi_pos.tsv") multiallelic SNP sites"

info "[${ARM}] allelic depth from the raw vcf"
bcftools view -T "${OUT}/${ARM}.multi_pos.tsv" "${RAW}" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
    | python3 "${MOD_DIR}/lib/depth_support.py" support --multi "${OUT}/${ARM}.multi_sites.tsv.gz" \
    | gzip > "${OUT}/${ARM}.extra_alleles.tsv.gz"

info "[${ARM}] done: $(zcat "${OUT}/${ARM}.extra_alleles.tsv.gz" | tail -n +2 | wc -l) extra alleles"
column -t "${AGG}/${ARM}.depth_per_sample.tsv"
