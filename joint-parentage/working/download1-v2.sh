#!/bin/sh
# Grid Engine options
#$ -N download_chimp-data
#$ -cwd
#$ -l h_vmem=4G
#$ -l h_rt=30:00:00
#$ -R y
#$ -o o_download-chimp1
#$ -e e_download-chimp1

# Download reads (https; -c resumes partial downloads)
wget -c --tries=20 --timeout=60 --progress=dot:giga https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR307/008/ERR3078018/ERR3078018_1.fastq.gz
