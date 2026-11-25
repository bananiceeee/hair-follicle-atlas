#!/usr/bin/env bash
dnbc4tools rna run \
  --name X-1 \
  --cDNAfastq1 /nas2/yanghe/260227sc_density2/rawdata/20260303/cDNA-X/E250174044_L01_cDNA-X_1.fq.gz \
  --cDNAfastq2 /nas2/yanghe/260227sc_density2/rawdata/20260303/cDNA-X/E250174044_L01_cDNA-X_2.fq.gz \
  --oligofastq1 /nas2/yanghe/260227sc_density2/rawdata/20260303/oligo-X/E250163028_L01_oligo-X_1.fq.gz \
  --oligofastq2 /nas2/yanghe/260227sc_density2/rawdata/20260303/oligo-X/E250163028_L01_oligo-X_2.fq.gz \
  --genomeDir /home/data2/yanghe_niu/dnbc4_sc_ref/ref_dnbc4v3_chxmm_0601/chx1_and_mm39 \
  --outdir /home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count \
  --threads 40 \
  --no_bam \
  > /home/data2/yanghe_niu/260227sc_density2_ref_mm39/01.count/X-1.log 2>&1 &

