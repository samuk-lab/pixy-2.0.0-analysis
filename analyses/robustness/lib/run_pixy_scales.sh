#!/usr/bin/env bash
# run pixy at each analysis scale, in biallelic and multiallelic mode
#   run_pixy_scales.sh <vcf.gz> <pops.tsv> <outdir> <scales> [windows.bed]
# <scales>: comma-separated "locus" (needs the BED) or "w<bp>" -> <outdir>/<scale>/<mode>/pixy_<stat>.txt
set -euo pipefail

VCF="$1"; POPS="$2"; OUT="$3"; SCALES="$4"; BED="${5:-}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"
STATS="${STATS:-pi dxy fst watterson_theta tajima_d}"
MODES="${MODES:-biallelic multi}"

for scale in ${SCALES//,/ }; do
    case "${scale}" in
        locus)
            [[ -s "${BED}" ]] || { echo "run_pixy_scales: scale 'locus' needs a BED file" >&2; exit 1; }
            win=(--bed_file "${BED}") ;;
        w[0-9]*)
            win=(--window_size "${scale#w}") ;;
        *)
            echo "run_pixy_scales: unknown scale '${scale}'" >&2; exit 1 ;;
    esac
    for mode in ${MODES}; do
        extra=()
        [[ "${mode}" == "multi" ]] && extra+=(--include_multiallelic_snps)
        [[ " ${STATS} " == *" fst "* ]] && extra+=(--fst_type hudson)
        mkdir -p "${OUT}/${scale}/${mode}"
        # shellcheck disable=SC2086
        pixy --stats ${STATS} \
            --vcf "${VCF}" \
            --populations "${POPS}" \
            "${win[@]}" \
            --n_cores "${THREADS}" \
            --output_folder "${OUT}/${scale}/${mode}" \
            --output_prefix pixy \
            "${extra[@]}"
    done
done
