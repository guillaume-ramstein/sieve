#!/bin/bash

set -euo pipefail

input_dir=/home/ramstein/sieve/M2/data/

tmp_dir=${input_dir}tmp/
if [ ! -d "${tmp_dir}" ]; then mkdir -p ${tmp_dir}; fi

vcf_dir=${input_dir}vcf/
if [ ! -d "${vcf_dir}" ]; then mkdir -p ${vcf_dir}; fi

snp_files=(
    ${vcf_dir}Bd1.snps.filtered.vcf.gz
    ${vcf_dir}Bd2.snps.filtered.vcf.gz
    ${vcf_dir}Bd3.snps.filtered.vcf.gz
    ${vcf_dir}Bd4.snps.filtered.vcf.gz
    ${vcf_dir}Bd5.snps.filtered.vcf.gz
    )

output_snp_file=${vcf_dir}snps.combined.vcf.gz
output_snp_depths=${vcf_dir}snps.sample_depths.txt

indel_files=(
    ${vcf_dir}Bd1.indels.filtered.normalized.vcf.gz
    ${vcf_dir}Bd2.indels.filtered.normalized.vcf.gz
    ${vcf_dir}Bd3.indels.filtered.normalized.vcf.gz
    ${vcf_dir}Bd4.indels.filtered.normalized.vcf.gz
    ${vcf_dir}Bd5.indels.filtered.normalized.vcf.gz
    )

output_indel_file=${vcf_dir}indels.combined.vcf.gz
output_indel_depths=${vcf_dir}indels.sample_depths.txt

###################################################################
# 1. Combine and filter SNP variants
###################################################################
if [ ! -f "${output_snp_file}" ]; then

    list_file=${tmp_dir}snp_files.txt
    if [ -f "${list_file}" ]; then rm ${list_file}; fi

    for snp_file in ${snp_files[*]}
    do
        echo "${snp_file}" >> ${list_file}
    done

    bcftools concat -f ${list_file} -Ou \
    | bcftools view -f 'PASS,.' -Ou \
    | bcftools filter -S . -e 'FMT/DP=0 | FMT/DP="."' -Oz -o ${output_snp_file}

    tabix -f -p vcf ${output_snp_file}


fi


###################################################################
# 2. Combine and filter indel variants
###################################################################
if [ ! -f "${output_indel_file}" ]; then

    list_file=${tmp_dir}indel_files.txt
    if [ -f "${list_file}" ]; then rm ${list_file}; fi

    for indel_file in ${indel_files[*]}
    do
        echo "${indel_file}" >> ${list_file}
    done

    bcftools concat -f ${list_file} -Ou \
    | bcftools view -f 'PASS,.' -Ou \
    | bcftools filter -S . -e 'FMT/DP=0 | FMT/DP="."' -Oz -o ${output_indel_file}

    tabix -f -p vcf ${output_indel_file}

fi

###################################################################
# 3. Extract sequencing depth
###################################################################
bcftools query -f '%CHROM\t%POS[\t%DP]\n' ${output_snp_file} > ${output_snp_depths}

bcftools query -f '%CHROM\t%POS[\t%DP]\n' ${output_indel_file} > ${output_indel_depths}
