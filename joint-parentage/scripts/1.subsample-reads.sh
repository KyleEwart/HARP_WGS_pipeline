#!/bin/sh
# Grid Engine options
#$ -N subsampling-reads
#$ -cwd
#$ -l h_vmem=32G
#$ -l h_rt=20:00:00
#$ -pe sharedmem 4
#$ -R y
#$ -o o_subsampling-reads
#$ -e e_subsampling-reads

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load igmm/apps/seqtk/1.4

## Subsampling 'SRR17072472' to 10x coverage (155 million forward and reverse reads)
# Read 1
seqtk sample -s100 SRR17072472_1.fastq.gz 0.89 > SRR17072472_1_temp.fastq
head -620000000 SRR17072472_1_temp.fastq > SRR17072472_155mill-10X_1.fastq
rm SRR17072472_1_temp.fastq SRR17072472_1.fastq.gz
gzip SRR17072472_155mill-10X_1.fastq

# Read 2
seqtk sample -s100 SRR17072472_2.fastq.gz 0.89 > SRR17072472_2_temp.fastq
head -620000000 SRR17072472_2_temp.fastq > SRR17072472_155mill-10X_2.fastq
rm SRR17072472_2_temp.fastq SRR17072472_2.fastq.gz
gzip SRR17072472_155mill-10X_2.fastq
