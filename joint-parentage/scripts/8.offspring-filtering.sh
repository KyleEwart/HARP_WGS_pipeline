#!/bin/sh
# Grid Engine options
#$ -N offspring_filtering
#$ -cwd
#$ -l h_vmem=16G
#$ -l h_rt=4:00:00
#$ -pe sharedmem 2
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

# Occasionally there can be issues with numbers coded scientific notation. If this is the case, these integers can be converted to floats with the below
sed 's/##FORMAT=<ID=GQ,Number=1,Type=Integer/##FORMAT=<ID=GQ,Number=1,Type=Float/' offspring.raw.vcf > temp && mv temp offspring.raw.vcf
sed 's/##FORMAT=<ID=QR,Number=1,Type=Integer/##FORMAT=<ID=QR,Number=1,Type=Float/' offspring.raw.vcf > temp && mv temp offspring.raw.vcf

### Filtering the offspring genotypes ###
# Non-missing genotype
# Depth >=12, <=14 (same as the parents)
# Heterozygotes: minor allele >= 10% of reads, and >= 2 reads. This way, 1 alternate read (which could be error) does not get included.
# Homozygotes: no reads for any other allele
# Sites with ambiguous reads (e.g. a heterozygote with only 1 read for its second allele, which would be called homozygous) are removed, whatever genotype was called.
# Note, no QUAL filter is used, as QUAL is low whenever the offspring is homozygous for the reference allele.
bcftools view -i 'GT!="mis" && FMT/DP>=12 && FMT/DP<=14 && ((GT="het" && MIN(FMT/AD)/FMT/DP>=0.1 && MIN(FMT/AD)>=2) || (GT="hom" && (FMT/RO=FMT/DP || (FMT/RO=0 && FMT/AO=FMT/DP))))' offspring.raw.vcf \
	| bcftools sort -T $PWD -Oz -o offspring_filt.vcf.gz
tabix -p vcf offspring_filt.vcf.gz
