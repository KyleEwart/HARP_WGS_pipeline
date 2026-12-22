#!/bin/sh
# Grid Engine options
#$ -N Repeat+masking
#$ -cwd
#$ -l h_vmem=42G
#$ -l h_rt=40:00:00
#$ -pe sharedmem 16
#$ -R y
#$ -o o_repeatmasking
#$ -e e_repeatmasking

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02

# Activate snippy environment
conda activate repeats

# Variables
wd=/exports/eddie/scratch/kewart/repeats
sample=mHipAmp2
assembly_basename=GCA_030028035.1_mHipAmp2.hap1_genomic
threads=8

cd ${wd}

#Build repeat database
BuildDatabase -name ${sample}_repeat_db -engine ncbi ${assembly_basename}.fasta

#Run RepeatModeler
RepeatModeler -pa ${threads} -engine ncbi -database ${sample}_repeat_db

