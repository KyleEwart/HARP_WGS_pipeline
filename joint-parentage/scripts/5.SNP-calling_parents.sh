#!/bin/sh
# Grid Engine options
#$ -N freebayes_SNP-calling_parents
#$ -cwd
#$ -l h_vmem=32G
#$ -l h_rt=24:00:00
#$ -pe sharedmem 8
#$ -R y
#$ -o o_freebayes-calling_files
#$ -e e_freebayes-calling_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load igmm/apps/samtools/1.20

# Setting variables
bam_basename_parent1=SRR17072457-10X_sorted-filtered-softclipped
bam_basename_parent2=SRR17072459-10X_sorted-filtered-softclipped
bam_dir=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/alignments
genome=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/GCA_030028035.1_mHipAmp2.hap1_genomic.fna
threads=8

# Index bams (if they haven't been indexed already)
for bam in ${bam_basename_parent1} ${bam_basename_parent2}; do
	if [ ! -f "${bam_dir}/${bam}.bam.bai" ]; then
		echo "Index file not found. Indexing alignment..."
		samtools index "${bam_dir}/${bam}.bam"
	fi
done

# Activate freebayes environment
conda activate freebayes

# Index genome if it's not indexed (for the regions file)
if [ ! -f "${genome}.fai" ]; then
	samtools faidx ${genome}
fi


# Joint SNP calling of the two alleged parents (one VCF, with a genotype for each parent at every variable site).
# The offspring is not included, so it can't influence the parental genotype calls.
# Avoiding joint calling all 3 removes the chance of the joint calling genotype priors (such as HWE assumptions and use of a QUAL across all samples), therefore the the offspring genotyped blind.
freebayes --min-coverage 8 --min-alternate-fraction 0.1 --ploidy 2 --strict-vcf -f ${genome} \
	${bam_dir}/${bam_basename_parent1}.bam ${bam_dir}/${bam_basename_parent2}.bam > parents.raw.vcf

## If running parallel version
# Split the genome into 100 kb regions, so freebayes-parallel can call them in parallel
#fasta_generate_regions.py ${genome}.fai 100000 > regions.txt
#freebayes-parallel regions.txt ${threads} --min-coverage 8 --min-alternate-fraction 0.1 --ploidy 2 --strict-vcf -f ${genome} \
#	${bam_dir}/${bam_basename_parent1}.bam ${bam_dir}/${bam_basename_parent2}.bam > parents.raw.vcf

