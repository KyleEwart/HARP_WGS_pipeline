#!/bin/sh
# Grid Engine options
#$ -N Repeat_masking2
#$ -cwd
#$ -l h_vmem=42G
#$ -l h_rt=40:00:00
#$ -pe sharedmem 8
#$ -R y
#$ -o o_repeatmasking2
#$ -e e_repeatmasking2

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02

# Activate snippy environment
conda activate repeats

# Variables
sample=mHipAmp2
assembly_basename=GCA_030028035.1_mHipAmp2.hap1_genomic
consensi_dir=/exports/eddie/scratch/kewart/repeats2/RM_766264/round-1
threads=8

# Change into the directory generated in step 4.1
cd ${consensi_dir}

# Classify repeats
RepeatClassifier -consensi consensi.fa -engine ncbi

#Run RepeatMasker
RepeatMasker -pa ${threads} -gff -lib consensi.fa.classified ${assembly_basename}.fasta

# Convert the repeats to a bed file
grep -v "^#" ${assembly_basename}.fasta.out.gff | awk 'BEGIN{OFS="\t"} {print $1, $4 - 1, $5}' | sort -k1,1 -k2,2n > ${assembly_basename}_repeats.bed
