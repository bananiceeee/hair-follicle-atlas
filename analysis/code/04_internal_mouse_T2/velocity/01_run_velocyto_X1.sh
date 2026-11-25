#!/usr/bin/env bash

SAMPLE="X-1"

BAM="/home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count/X-1-bam/outs/anno_decon_sorted.bam"

BARCODES="/home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count/X-1-bam/outs/filter_matrix/barcodes.tsv.gz"

GTF="/home/data2/yanghe_niu/dnbc4_sc_ref/ref_dnbc4v3_chxmm_0601/chx1_and_mm39/genes/genes.gtf"

OUTDIR="/home/data2/yanghe_niu/260227sc_density2_ref_mm39/02.velo/01.loom"

THREADS=16
SAMTOOLS_MEMORY=4096

velocyto run \
  -b "${BARCODES}" \
  -o "${OUTDIR}" \
  -e "${SAMPLE}" \
  -@ "${THREADS}" \
  --samtools-memory "${SAMTOOLS_MEMORY}" \
  "${BAM}" \
  "${GTF}"
