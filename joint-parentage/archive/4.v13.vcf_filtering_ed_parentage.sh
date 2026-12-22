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
vcf_basename=SRR17072472-10X_sorted-filtered_refiltered-softclipped.raw
gvcf_basename=SRR17072457-10X_sorted-filtered_refiltered-softclipped.raw
repeat_bed=GCA_030028035.1_mHipAmp2.hap1_genomic_repeats.bed
threads=4

### Filtering the vcf file ###
# Biallelic SNPs
# Quality > 30
# Depth >=12, <=14
# Alternate alelle frequency > 0.3
# Mapping quality (of both reference and alternate) >= 40
#bcftools view -i 'TYPE="snp" && N_ALT=1 && QUAL>=30 && FMT/DP>=12 && FMT/DP<=14 && ((GT="0/1" && INFO/MQM>=40 && INFO/MQMR>=40) || (GT="1/1" && INFO/MQM>=40)) && (GT!="0/1" || MIN(FMT/AD)/FMT/DP > 0.3)' ${vcf_basename}.vcf > ${vcf_basename}_filt.vcf
bcftools view -i 'TYPE="snp" && N_ALT=1 && strlen(REF)=1 && strlen(ALT)=1 && QUAL>=30 && FMT/DP>=12 && FMT/DP<=14 && ((GT="0/1" && INFO/MQM>=40 && INFO/MQMR>=40) || (GT="1/1" && INFO/MQM>=40)) && (GT!="0/1" || MIN(FMT/AD)/FMT/DP > 0.3)' ${vcf_basename}.vcf > ${vcf_basename}_filt.vcf

# If a SNP was called as opposite homozygote, but has 1 or more evidence reads for the reference allele (i.e. it could be a heterozygote), then remove
# Note, probably don't need this step given that I'm only going to keep heterozygotes.
#bcftools view -i 'GT!="1/1" | FORMAT/RO<1' ${vcf_basename}_filt.vcf -o ${vcf_basename}_filt2.vcf
#rm ${vcf_basename}_filt.vcf

# As I'm not using the above (as I'm only selecting heterozygotes), I am just renaming the vcf for now
mv ${vcf_basename}_filt.vcf ${vcf_basename}_filt2.vcf

# Only keep heterozygotes
bcftools view -g het -o ${vcf_basename}_filt_hets.vcf ${vcf_basename}_filt2.vcf
rm ${vcf_basename}_filt2.vcf


### Filtering the gvcf file ###
# Reformat due to issues with scientific format (i.e. converting integers to floats)
cp ${gvcf_basename}.gvcf ${gvcf_basename}_temp.gvcf
sed 's/##FORMAT=<ID=GQ,Number=1,Type=Integer/##FORMAT=<ID=GQ,Number=1,Type=Float/' "${gvcf_basename}_temp.gvcf" > temp && mv temp "${gvcf_basename}_temp.gvcf"
sed 's/##FORMAT=<ID=QR,Number=1,Type=Integer/##FORMAT=<ID=QR,Number=1,Type=Float/' "${gvcf_basename}_temp.gvcf" > temp && mv temp "${gvcf_basename}_temp.gvcf"

# Then applying the same filtering as above to the variant and non-variant sites in slightly different ways due to formatting (not assuming variants)
bcftools view -i '((ALT="<*>" && FMT/DP>=12 && FMT/DP<=14) || (ALT!="<*>" && QUAL>=30 && FMT/DP>=12 && FMT/DP<=14 && ((GT="0/1" && INFO/MQM>=40 && INFO/MQMR>=40) || (GT="1/1" && INFO/MQM>=40)) && (GT!="0/1" || MIN(FMT/AD)/FMT/DP > 0.3)))' ${gvcf_basename}_temp.gvcf > ${gvcf_basename}_filt.gvcf
rm ${gvcf_basename}_temp.gvcf

# If a SNP was called as a homozygote (either reference or alternate), but has >0 evidence reads for a different allele (i.e. it could be a heterozygote), then remove
#bcftools view -i '((ALT!="<*>" || (ALT="<*>" && FORMAT/AO=0)) && ((GT!="hom") || (GT="hom" && FORMAT/RO=0)))' ${gvcf_basename}_filt.gvcf -o ${gvcf_basename}_filt2.gvcf
#bcftools view -i '((ALT!="<*>" || (ALT="<*>" && FORMAT/AO=0 && FORMAT/RO=FORMAT/DP)) && ((GT!="hom") || (GT="hom" && FORMAT/AO=FORMAT/DP && FORMAT/RO=0)))' ${gvcf_basename}_filt.gvcf -o ${gvcf_basename}_filt2.gvcf
bcftools view -i '((ALT="<*>" && FMT/AO=0 && FMT/RO=FMT/DP) || (ALT!="<*>" && ((GT!="hom") || (GT="hom" && FMT/AO=FMT/DP && FMT/RO=0))))' ${gvcf_basename}_filt.gvcf -o ${gvcf_basename}_filt2.gvcf

rm ${gvcf_basename}_filt.gvcf


### Compare between the two vcfs ### 
# Extract the SNP regions from the filtered vcf into a bed file
awk 'BEGIN{OFS="\t"} !/^#/ {print $1, $2 - 1, $2}' ${vcf_basename}_filt_hets.vcf > targets.bed
rm ${vcf_basename}_filt_hets.vcf

# Retrieve these same SNPs from the gvcf
# First need to gzip and index the filtered gvcf
bcftools sort ${gvcf_basename}_filt2.gvcf -T $PWD | bgzip -@ ${threads} -c > ${gvcf_basename}_filt2.gvcf.gz
tabix -p vcf ${gvcf_basename}_filt2.gvcf.gz
rm ${gvcf_basename}_filt2.gvcf
# Extract filtered heterozygotes from the vcf in the gvcf
bcftools view -R targets.bed ${gvcf_basename}_filt2.gvcf.gz > COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf
rm ${gvcf_basename}_filt2.gvcf.gz ${gvcf_basename}_filt2.gvcf.gz.tbi

### Filtering repeats ###
# Filter out variants found in repeat regions
bcftools view -T ^${repeat_bed} COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf -o COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf
# zip and index these files
bgzip -@ ${threads} COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf
tabix -p vcf COMPARISON_${vcf_basename}_IN_${gvcf_basename}_repeat-filtered.vcf.gz



# Thin the resultant file to ensure SNPs are in linkage equilibrium
#vcftools --vcf COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf --thin 100000 --recode --out thinned
#mv thinned.recode.vcf COMPARISON_${vcf_basename}_IN_${gvcf_basename}_thinned.vcf

#rm targets.bed thinned.log COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf
rm targets.bed COMPARISON_${vcf_basename}_IN_${gvcf_basename}.vcf
