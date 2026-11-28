#!/bin/bash

set -euo pipefail

chromosome=$1

echo -e "\n\n******************************\nChromosome: ${chromosome}\n******************************"

input_dir=/home/ramstein/sieve/M2/data/

work_dir=/scratch/${SLURM_JOB_ID:-${SLURM_JOBID:-$$}}/
if [ ! -d "${work_dir}" ]; then mkdir -p ${work_dir}; fi

db_dir=${input_dir}db2/
db=${work_dir}${chromosome}

vcf_dir=${input_dir}vcf/
if [ ! -d "${vcf_dir}" ]; then mkdir -p ${vcf_dir}; fi

ref_file=/home/ramstein/sieve/M2/data/reference/BdistachyonBd21_3_537_v1.0.fa

variant_file=${vcf_dir}${chromosome}.vcf.gz

snp_file=${vcf_dir}${chromosome}.snps.vcf.gz
filtered_snp_file=${vcf_dir}${chromosome}.snps.filtered.vcf.gz

indel_file=${vcf_dir}${chromosome}.indels.vcf.gz
filtered_indel_file=${vcf_dir}${chromosome}.indels.filtered.vcf.gz
normalized_indel_file=${vcf_dir}${chromosome}.indels.filtered.normalized.vcf.gz

###################################################################
# 1. Call all variants
###################################################################
if [ ! -f "${variant_file}" ]; then

	cp -r ${db_dir}${chromosome} ${db}

	gatk --java-options "-Xmx130g" GenotypeGVCFs \
	-R ${ref_file} \
	-V gendb://${db} \
	-O ${variant_file}

fi

###################################################################
# 2. Select and filter SNP genotypes
###################################################################
if [ ! -f "${snp_file}" ]; then

	gatk --java-options "-Xmx130g" SelectVariants \
	-V ${variant_file} \
	--select-type-to-include SNP  \
	-O ${snp_file}

fi

if [ ! -f "${filtered_snp_file}" ]; then

	gatk --java-options "-Xmx130g" VariantFiltration \
	-V ${snp_file} \
	-filter "QD < 2.0" --filter-name "QD2" \
	-filter "QUAL < 30.0" --filter-name "QUAL30" \
	-filter "SOR > 3.0" --filter-name "SOR3" \
	-filter "FS > 60.0" --filter-name "FS60" \
	-filter "MQ < 40.0" --filter-name "MQ40" \
	-filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5" \
	-filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" \
	-O ${filtered_snp_file}

fi

###################################################################
# 3. Select and filter indels
###################################################################
if [ ! -f "${indel_file}" ]; then

	gatk --java-options "-Xmx130g" SelectVariants \
	-V ${variant_file} \
	--select-type-to-include INDEL \
	--select-type-to-include MIXED  \
	-O ${indel_file}

fi

if [ ! -f "${filtered_indel_file}" ]; then

	gatk --java-options "-Xmx130g" VariantFiltration \
	-V ${indel_file} \
	-filter "QD < 2.0" --filter-name "QD2" \
	-filter "QUAL < 30.0" --filter-name "QUAL30" \
	-filter "FS > 200.0" --filter-name "FS200" \
	-filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20" \
	-O ${filtered_indel_file}

fi

if [ ! -f "${normalized_indel_file}" ]; then

	bcftools norm -f ${ref_file} -m -any -Ou ${filtered_indel_file} \
	| bcftools norm -d exact -Ou \
	| bcftools view -v indels -Oz -o ${normalized_indel_file}

	bcftools index -t ${normalized_indel_file}

fi
