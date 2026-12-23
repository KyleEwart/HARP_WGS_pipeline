#!/bin/sh
# Grid Engine options
#$ -N subsampling-reads
#$ -cwd
#$ -l h_vmem=20G
#$ -l h_rt=20:00:00
#$ -pe sharedmem 2
#$ -R y
#$ -o o_subsampling-reads
#$ -e e_subsampling-reads

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Subsampling
zcat ERR3078019_1.fastq.gz | head -n 660000000 | gzip > ERR3078019_subsampled-10x_1.fastq.gz
zcat ERR3078019_2.fastq.gz | head -n 660000000 | gzip > ERR3078019_subsampled-10x_2.fastq.gz
