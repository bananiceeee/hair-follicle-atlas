#!/usr/bin/env bash

set -euo pipefail

GTF="/home/data2/yanghe_niu/dnbc4_sc_ref/ref_dnbc4v3_chxmm_0601/chx1_and_mm39/genes/genes.gtf"

COUNTDIR="/home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count"

OUTDIR="/home/data2/yanghe_niu/260227sc_density2_ref_mm39/02.velo/01.loom"

THREADS=16
SAMTOOLS_MEMORY=4096


run_velocyto() {

    SAMPLE="$1"
    SAMPLE_DIR="$2"

    OUTS_DIR="${COUNTDIR}/${SAMPLE_DIR}/outs"

    BAM="${OUTS_DIR}/anno_decon_sorted.bam"

    BARCODES="${OUTS_DIR}/filter_matrix/barcodes.tsv.gz"

    CELL_SORTED_BAM="${OUTS_DIR}/cellsorted_anno_decon_sorted.bam"

    LOOM="${OUTDIR}/${SAMPLE}.loom"

    echo "========================================"
    echo "Running sample: ${SAMPLE}"
    echo "Start time: $(date)"
    echo "========================================"

    velocyto run \
        -b "${BARCODES}" \
        -o "${OUTDIR}" \
        -e "${SAMPLE}" \
        -@ "${THREADS}" \
        --samtools-memory "${SAMTOOLS_MEMORY}" \
        "${BAM}" \
        "${GTF}"

    if [[ ! -s "${LOOM}" ]]; then
        echo "ERROR: loom file was not generated or is empty:"
        echo "${LOOM}"
        exit 1
    fi

    echo "Loom generated successfully:"
    ls -lh "${LOOM}"

    echo "Deleting velocyto cell-sorted BAM..."

    rm -f \
        "${CELL_SORTED_BAM}" \
        "${CELL_SORTED_BAM}.bai"

    echo "Cell-sorted BAM deleted."
    echo "Original BAM retained:"
    echo "${BAM}"

    echo "Completed sample: ${SAMPLE}"
    echo "End time: $(date)"
    echo
}


run_velocyto "M-2" "M_2_cDNA1_bam"

run_velocyto "M-3" "M_3_cDNA3_bam"

run_velocyto "X-3" "X_3_cDNA4_bam"
