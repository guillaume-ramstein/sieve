bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO\n' snps.combined.plantCAD_scores.vcf.gz |
awk '{
  match($0, /plantCAD_zero_shot=([^;\t]+)/, arr);
  print $1, $2, $3, $4, arr[1];
}' OFS='\t' > plantCAD_scores.tsv
