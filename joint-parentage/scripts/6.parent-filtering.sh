#!/bin/sh
# Grid Engine options
#$ -N parent_filtering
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

# Activate python environment
conda activate mypython

# Setting variables
# Sample names (as set by the read groups in step 3)
parent1=SRR17072457-10X
parent2=SRR17072459-10X
repeat_bed=GCA_030028035.1_mHipAmp2.hap1_genomic_repeats.bed

# Occasionally there can be issues with numbers coded scientific notation. If this is the case, these integers can be converted to floats with the below
sed 's/##FORMAT=<ID=GQ,Number=1,Type=Integer/##FORMAT=<ID=GQ,Number=1,Type=Float/' parents.raw.vcf > temp && mv temp parents.raw.vcf
sed 's/##FORMAT=<ID=QR,Number=1,Type=Integer/##FORMAT=<ID=QR,Number=1,Type=Float/' parents.raw.vcf > temp && mv temp parents.raw.vcf

### Identifying opposite homozygotes in the parents ###
# Biallelic SNPs
# Quality >= 30
# Mapping quality (of both reference and alternate) >= 40
# Depth >=12, <=14 in each parent
# One parent homozygous reference (RR) and the other homozygous alternate (AA), with no reads for any other allele
# ([0] = parent1, [1] = parent2)
bcftools view -s ${parent1},${parent2} -i 'TYPE="snp" && N_ALT=1 && strlen(REF)=1 && strlen(ALT)=1 && QUAL>=30 && INFO/MQM>=40 && INFO/MQMR>=40 && FMT/DP[0]>=12 && FMT/DP[0]<=14 && FMT/DP[1]>=12 && FMT/DP[1]<=14 && ((GT[0]="RR" && FMT/RO[0]=FMT/DP[0] && GT[1]="AA" && FMT/AO[1:0]=FMT/DP[1]) || (GT[0]="AA" && FMT/AO[0:0]=FMT/DP[0] && GT[1]="RR" && FMT/RO[1]=FMT/DP[1]))' parents.raw.vcf -Oz -o parents_filt.vcf.gz
tabix -p vcf parents_filt.vcf.gz

### Removing SNPs in repeat regions ###
bcftools view -T ^${repeat_bed} parents_filt.vcf.gz -Oz -o parents_opposite-homs.vcf.gz
tabix -p vcf parents_opposite-homs.vcf.gz

# Extract the SNP positions into a bed file (used to genotype the offspring in step 7)
bcftools query -f '%CHROM\t%POS\n' parents_opposite-homs.vcf.gz | awk 'BEGIN{OFS="\t"} {print $1, $2 - 1, $2}' > parents_opposite-homs.bed

# Removing intermediate files
#rm parents_filt.vcf.gz parents_filt.vcf.gz.tbi
