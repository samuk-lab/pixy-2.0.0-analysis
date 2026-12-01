#!/usr/bin/env bash
#SBATCH --job-name=rob_rad_build
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:45:00
#SBATCH --array=1-2
#SBATCH --output=logs/%x_%A_%a.out
# in-silico ddRAD datasets from the WGS data (Supplementary Note 3), one per enzyme pair in config/enzymes.tsv
#   -> data/<arm>/rad/<arm>.<pair>.{rad_loci.bed,vcf.gz}, data/aggregated/<arm>.{rad_digest_summary,<pair>.loci}.tsv
set -euo pipefail

MOD_DIR="${MOD_DIR:-${SLURM_SUBMIT_DIR:-$(pwd)}}"
# shellcheck disable=SC1091
source "${MOD_DIR}/lib/common.sh"
activate_env "${PY_ENV}"
require_tool bcftools

ARM="${ARMS[$(( ${SLURM_ARRAY_TASK_ID:-1} - 1 ))]}"
VCF="$(arm_vcf "${ARM}")"; FASTA="$(arm_fasta "${ARM}")"
OUT="${MOD_DIR}/data/${ARM}/rad"
AGG="${MOD_DIR}/data/aggregated"
mkdir -p "${OUT}" "${AGG}"

info "[${ARM}] digesting ${FASTA}"
python3 "${MOD_DIR}/lib/rad_digest.py" --fasta "${FASTA}" --enzymes "${MOD_DIR}/config/enzymes.tsv" \
    --arm "${ARM}" --out-dir "${OUT}"
mv "${OUT}/${ARM}.rad_digest_summary.tsv" "${AGG}/"
column -t "${AGG}/${ARM}.rad_digest_summary.tsv"

for PAIR in $(pair_ids); do
    BED="${OUT}/${ARM}.${PAIR}.rad_loci.bed"
    RAD="${OUT}/${ARM}.${PAIR}.vcf.gz"
    [[ -s "${BED}" ]] || die "[${ARM}/${PAIR}] digest produced no loci"
    bcftools view -R "${BED}" "${VCF}" -Oz -o "${RAD}"
    tabix -f -p vcf "${RAD}"
    # loci are sorted and non-overlapping; BED is 0-based half-open, POS is 1-based
    bcftools query -f '%POS\n' "${RAD}" \
        | awk 'BEGIN{FS=OFS="\t"; n=0; i=0}
               NR==FNR {c[n]=$1; s[n]=$2; e[n]=$3; n++; next}
               {while (i<n && $1>e[i]) i++; if (i<n && $1>s[i]) k[i]++}
               END {print "chrom","start","end","length","n_callable";
                    for (j=0;j<n;j++) print c[j], s[j], e[j], e[j]-s[j], k[j]+0}' "${BED}" - \
        > "${AGG}/${ARM}.${PAIR}.loci.tsv"
    info "[${ARM}/${PAIR}] $(wc -l < "${BED}") loci, $(bcftools index -n "${RAD}") callable sites"
done
