\#!/bin/sh
# Grid Engine options
#$ -N freebayes_SNP-calling
#$ -cwd
#$ -l h_vmem=32G
#$ -l h_rt=20:00:00
#$ -pe sharedmem 4
#$ -R y
#$ -o o_freebayes-calling_files
#$ -e e_freebayes-calling_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load igmm/apps/samtools/1.20

# Setting variables
bam_basename_gvcf=SRR17072459-10X_sorted-filtered_refiltered-softclipped
bam_dir=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/sharp/1SNP_per-contig
genome=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/sharp/GCA_030028035.1_mHipAmp2.hap1_genomic.fna
threads=4

# Index bams (if they haven't been indexed already)
if [ ! -f "${bam_dir}/${bam_basename_gvcf}.bam.bai" ]; then
	echo "Index file not found. Indexing alignment..."
	samtools index "${bam_dir}/${bam_basename_gvcf}.bam"
else
	echo "Alignment is already indexed."
fi

# Activate snippy environment
conda activate freebayes

# Second sample SNP calling. Output a gvcf, so that all (or a sample of) heterozygote sites can be compared.
freebayes --min-coverage 8 --min-alternate-fraction 0.1 --ploidy 2 --strict-vcf -f ${genome} ${bam_dir}/${bam_basename_gvcf}.bam --gvcf --gvcf-dont-use-chunk true > ${bam_basename_gvcf}.raw.gvcf
