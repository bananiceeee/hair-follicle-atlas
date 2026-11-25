#!/usr/bin/env bash
dnbc4tools rna run \
  --name X_2_cDNA2 \
  --cDNAfastq1 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/cDNA-library-2/E250195305_L01_cDNA-library-2_1.fq.gz \
  --cDNAfastq2 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/cDNA-library-2/E250195305_L01_cDNA-library-2_2.fq.gz \
  --oligofastq1 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/oligo-2/E250194808_L01_oligo-2_1.fq.gz \
  --oligofastq2 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/oligo-2/E250194808_L01_oligo-2_2.fq.gz \
  --genomeDir /home/data2/yanghe_niu/dnbc4_sc_ref/ref_dnbc4v3_chxmm_0601/chx1_and_mm39 \
  --outdir /home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count \
  --threads 20 \
  --no_bam \
  > /home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count/X_2_cDNA2.log 2>&1 &

