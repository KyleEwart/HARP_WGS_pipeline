#!/bin/sh
# Grid Engine options
#$ -N QC_trimming
#$ -cwd
#$ -l h_vmem=32G
#$ -l h_rt=4:00:00
#$ -pe sharedmem 4
#$ -R y
#$ -o o_files
#$ -e e_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load java/jdk-22.0.1

# Activate python environment, which has biopython configured
conda activate mypython

wd=/exports/eddie/scratch/kewart
reads_dir=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp
read1_basename=SRR17072472_155mill-10X_1
read2_basename=SRR17072472_155mill-10X_2
adapter_file=/home/kewart/scripts/harp/adapters.fasta
threads=4

cd ${wd}

# Trimming with bbduk
bash bbduk.sh -Xmx44g threads=${threads} \
	in1=${wd}/${read1_basename}.fastq.gz \
	in2=${wd}/${read2_basename}.fastq.gz \
	out1=${wd}/${read1_basename}_trimmed.fastq.gz \
	out2=${wd}/${read2_basename}_trimmed.fastq.gz \
	ref=${adapter_file} \
	ktrim=r k=23 mink=8 hdist=1 rcomp=t tbo
