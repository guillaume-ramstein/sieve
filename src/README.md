# Analyses of the SIEVE population
* **genotype_calling:** scripts for aligning DNB-seq sequence reads to the reference genome BdistachyonBd21_3_537_v1.0.fa and calling SNPs in the SIEVE population
* **variant_scoring:** scripts for scoring variants with SIFT, ESM, PlantCAD, and a2z. Scripts for scoring variants with PhytoExpr are available from https://figshare.com/articles/dataset/code_zip/24417076/1
* **mutant_analysis:** scripts for:
  1. formatting genotypic data
  2. QC and filtering lines
  3. making gene and variant annotations
  4. formatting phenotypic data
  5. running burden tests (regressing phenotypes on mutational load)
  6. making purging data (scoring allele fixation from M2 to M5)
  7. running gene depletion analysis (depletion of mutations by gene classes)
  8. running purging tests (regressing purging on variant scores)
