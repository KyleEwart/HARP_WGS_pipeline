#!/bin/sh
# Grid Engine options
#$ -N gvcf_filtering_relaxed
#$ -cwd
#$ -l h_vmem=32G
#$ -l h_rt=20:00:00
#$ -pe sharedmem 4
#$ -R y
#$ -o o_vcf-filtering_files
#$ -e e_vcf-filtering_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load igmm/apps/tabix/0.2.6

# Activate snippy environment
conda activate mypython

# Setting variables
vcf_basename=SRR5663647-10X_sorted-filtered-softclipped.raw
gvcf_basename=SRR17072472-10X_sorted-filtered-softclipped.raw
contig_regions=middle-contigs_regions.bed
repeat_bed=GCA_030028035.1_mHipAmp2.hap1_genomic_repeats.bed
threads=4

### Filtering the vcf file ###
# Biallelic SNPs
# Quality > 30
# Depth >=12, <=14
# Alternate alelle frequency > 0.3
# Mapping quality (of both reference and alternate) >= 40
bcftools view -i 'TYPE="snp" && N_ALT=1 && strlen(REF)=1 && strlen(ALT)=1 && QUAL>=30 && FMT/DP>=12 && FMT/DP<=14 && ((GT="0/1" && INFO/MQM>=40 && INFO/MQMR>=40) || (GT="1/1" && INFO/MQM>=40)) && (GT!="0/1" || MIN(FMT/AD)/FMT/DP > 0.3)' ${vcf_basename}.vcf > ${vcf_basename}_filt.vcf

# Only keep heterozygotes
bcftools view -g het -o ${vcf_basename}_filt_hets.vcf ${vcf_basename}_filt.vcf

# Removing intermediate file
rm ${vcf_basename}_filt.vcf


### Filtering the gvcf file ###
# Occasionally there can be issues with numbers coded scientific notation. If this is the case, these integers can be converted to floats with the below
sed 's/##FORMAT=<ID=GQ,Number=1,Type=Integer/##FORMAT=<ID=GQ,Number=1,Type=Float/' "${gvcf_basename}.gvcf" > temp && mv temp "${gvcf_basename}.gvcf"
sed 's/##FORMAT=<ID=QR,Number=1,Type=Integer/##FORMAT=<ID=QR,Number=1,Type=Float/' "${gvcf_basename}.gvcf" > temp && mv temp "${gvcf_basename}.gvcf"

# Then applying the same filtering as above to the variant and non-variant sites in slightly different ways due to formatting (not assuming variants)
bcftools view -i '((ALT="<*>" && FMT/DP>=12 && FMT/DP<=14) || (ALT!="<*>" && QUAL>=30 && FMT/DP>=12 && FMT/DP<=14 && ((GT="0/1" && INFO/MQM>=40 && INFO/MQMR>=40) || (GT="1/1" && INFO/MQM>=40)) && (GT!="0/1" || MIN(FMT/AD)/FMT/DP > 0.3)))' ${gvcf_basename}.gvcf > ${gvcf_basename}_filt.gvcf

# If a SNP was called as a homozygote (either reference or alternate), but has >0 evidence reads for a different allele (i.e. it could be a heterozygote), then remove
bcftools view -i '((ALT="<*>" && FMT/AO=0 && FMT/RO=FMT/DP) || (ALT!="<*>" && ((GT!="hom") || (GT="hom" && FMT/AO=FMT/DP && FMT/RO=0))))' ${gvcf_basename}_filt.gvcf -o ${gvcf_basename}_filt2.gvcf

# gzip and index the filtered gvcf
bcftools sort ${gvcf_basename}_filt2.gvcf -T $PWD | bgzip -@ ${threads} -c > ${gvcf_basename}_filt2.gvcf.gz
tabix -p vcf ${gvcf_basename}_filt2.gvcf.gz

# Removing intermediate files
rm ${gvcf_basename}_filt2.gvcf ${gvcf_basename}_filt2.gvcf


### Compare the VCF and gVCF ### 
# Extract the SNP regions from the filtered vcf into a bed file
awk 'BEGIN{OFS="\t"} !/^#/ {print $1, $2 - 1, $2}' ${vcf_basename}_filt_hets.vcf > targets.bed
# Removing intermediate file
rm ${vcf_basename}_filt_hets.vcf

# Retrieve these same SNPs in the gVCF
bcftools view -R targets.bed ${gvcf_basename}_filt2.gvcf.gz > COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf
# Removing intermediate file
rm ${gvcf_basename}_filt2.gvcf.gz ${gvcf_basename}_filt2.gvcf.gz.tbi


### Removing SNPs in repeat regions ###
bcftools view -T ^${repeat_bed} COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf -o COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf
# zip and index these files
bgzip -@ ${threads} COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf
tabix -p vcf COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf.gz
# Removing intermediate files
rm COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf


### Picking 1 SNP per (long) scaffold ###
# Pick the SNP closest to the midpoint of each region, specified in the bed file. This bedfile specifies the middle segment of each of the 41 longest scaffolds (i.e. >500kb from the ends of the scaffolds)
while read chrom start end; do
	mid=$(( (start + end) / 2 ))
	bcftools view -r ${chrom}:${start}-${end} COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf.gz | \
		grep -v "^#" | \
		awk -v mid=$mid '{
			diff = ($2 > mid) ? $2 - mid : mid - $2;
			if (NR == 1 || diff < mindiff) {
				mindiff = diff;
				best = $0;
			}
		} END { if (best) print best }'
done < ${contig_regions} > COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered_midpoint-snp-per-region.vcf

# Removing intermediate files
rm targets.bed COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf.gz COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf.gz.tbi
