#!/bin/sh
# Grid Engine options
#$ -N download_chimp-data
#$ -cwd
#$ -l h_vmem=24G
#$ -l h_rt=30:00:00
#$ -pe sharedmem 2
#$ -R y
#$ -o o_download-chimp1
#$ -e e_download-chimp1

# Initialise the environment modules
. /etc/profile.d/modules.sh

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR307/008/ERR3078018/ERR3078018_1.fastq.gz
