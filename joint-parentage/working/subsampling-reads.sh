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
zcat file_1.fastq.gz | head -n 660000000 | gzip > file-subsampled_1.fastq.gz
zcat file_2.fastq.gz | head -n 660000000 | gzip > file-subsampled_2.fastq.gz
