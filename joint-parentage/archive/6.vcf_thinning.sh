##############
## THINNING ##
##############

## Removing SNPs from contig ends (and on short contigs), and SNPs close to one another
# Using 250 kb

# Extract contig lengths from the VCF header
gzcat COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf.gz \
	| grep "^##contig" \
	| sed 's/.*ID=\([^,]*\),length=\([0-9]*\).*/\1\t\2/' > contig_lengths.txt


# Build a BED file of valid regions (250 kb from each end)
awk 'BEGIN{OFS="\t"} {
	start = 250000
	end = $2 - 250000
	if (end > start) print $1, start, end
}' contig_lengths.txt > valid_regions.bed


# Filter with bcftools
bcftools view \
	-R valid_regions.bed \
	COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf \
	-O v -o edge_filtered.vcf


# Thin with vcftools
vcftools --vcf edge_filtered.vcf \
	--thin 250000 \
	--recode \
	--out thinned

