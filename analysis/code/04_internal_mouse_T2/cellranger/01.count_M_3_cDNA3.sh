#!/usr/bin/env bash
dnbc4tools rna run \
  --name M_3_cDNA3 \
  --cDNAfastq1 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/cDNA-library-3/E250194902_L01_cDNA-library-3_1.fq.gz \
  --cDNAfastq2 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/cDNA-library-3/E250194902_L01_cDNA-library-3_2.fq.gz \
  --oligofastq1 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/oligo-3/E250194808_L01_oligo-3_1.fq.gz \
  --oligofastq2 /home/data2/yanghe_niu/260227sc_density2_ref_mm39/rawdata/20260627/oligo-3/E250194808_L01_oligo-3_2.fq.gz \
  --genomeDir /home/data2/yanghe_niu/dnbc4_sc_ref/ref_dnbc4v3_chxmm_0601/chx1_and_mm39 \
  --outdir /home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count \
  --threads 20 \
  --no_bam \
  > /home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count/M_3_cDNA3.log 2>&1 &

