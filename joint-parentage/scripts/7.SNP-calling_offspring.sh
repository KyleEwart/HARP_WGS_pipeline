#!/bin/sh
# Grid Engine options
#$ -N freebayes_SNP-calling_offspring
#$ -cwd
#$ -l h_vmem=32G
#$ -l h_rt=20:00:00
#$ -pe sharedmem 2
#$ -R y
#$ -o o_freebayes-calling_files
#$ -e e_freebayes-calling_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load igmm/apps/samtools/1.20

# Setting variables
bam_basename_offspring=SRR17072472-10X_sorted-filtered-softclipped
bam_dir=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/alignments
genome=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/GCA_030028035.1_mHipAmp2.hap1_genomic.fna
# SNPs that are opposite homozygotes in the parents (file produced in previous step)
target_SNPs=parents_opposite-homs.bed

# Index bam (if it hasn't been indexed already)
if [ ! -f "${bam_dir}/${bam_basename_offspring}.bam.bai" ]; then
	echo "Index file not found. Indexing alignment..."
	samtools index "${bam_dir}/${bam_basename_offspring}.bam"
fi

# Activate freebayes environment
conda activate freebayes

# Offspring SNP calling, only at the opposite homozygote sites from step 6 (--targets).
# --report-monomorphic: also report sites where the offspring is homozygous for the reference allele.
# --min-mapping-quality 40: read-level mapping quality filter (used instead of the MQM/MQMR filters, which don't exist for an allele with no reads)
# Note: --variant-input/--only-use-input-alleles are not used, as these crashed or stopped after the first contig in testing (freebayes v1.3.6).
freebayes --min-coverage 8 --min-mapping-quality 40 --ploidy 2 --strict-vcf -f ${genome} \
	--report-monomorphic --targets ${target_SNPs} \
	${bam_dir}/${bam_basename_offspring}.bam > offspring.raw.vcf

## If running parallel version
# Split the genome into 100 kb regions, so freebayes-parallel can call them in parallel
#fasta_generate_regions.py ${genome}.fai 100000 > regions.txt
#freebayes-parallel regions.txt ${threads} --min-coverage 8 --min-mapping-quality 40 --ploidy 2 --strict-vcf -f ${genome} \
#	--report-monomorphic --targets ${target_SNPs} \
#	${bam_dir}/${bam_basename_offspring}.bam > offspring.raw.vcf
