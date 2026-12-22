#!/bin/sh
# Grid Engine options
#$ -N alignment_filtering
#$ -cwd
#$ -l h_vmem=34G
#$ -l h_rt=20:00:00
#$ -pe sharedmem 8
#$ -R y
#$ -o o_alignment-filtering_files
#$ -e e_alignment-filtering_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load igmm/libs/htslib/1.20
module load igmm/apps/samtools/1.20
module load roslin/bwa/0.7.18

# Set variables
wd=/exports/eddie/scratch/kewart/harp_alignments
sample=SRR17072472-10X
read1=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/trimmed/SRR17072472_155mill-10X_1_trimmed.fastq.gz
read2=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/trimmed/SRR17072472_155mill-10X_2_trimmed.fastq.gz
genome=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/GCA_030028035.1_mHipAmp2.hap1_genomic.fna
threads=8

cd ${wd}

# Indexing genome if it's not indexed
if [ ! -f "${genome}.bwt" ]; then
	echo "Index file not found. Indexing genome..."
	bwa index "${genome}"
else
	echo "Genome is already indexed."
fi

# Perform alignment
# A read group (with the sample name) is added, so freebayes can tell the samples apart when joint calling
bwa mem -t ${threads} -R "@RG\tID:${sample}\tSM:${sample}" ${genome} ${read1} ${read2} > ${sample}.sam

# Filtering out PCR duplicates and sorting
samtools view -Sb ${sample}.sam \
	| samtools sort -n -@${threads} - \
	| samtools fixmate -m - - \
	| samtools sort -@${threads} - \
	| samtools markdup -r - ${sample}_sorted-filtered_non-unique.bam

# Removing flagged multi-mapping reads
samtools view -h ${sample}_sorted-filtered_non-unique.bam | grep -v -e 'XA:Z:' -e 'SA:Z:' | samtools view -b > ${sample}_sorted-filtered.bam
rm ${sample}_sorted-filtered_non-unique.bam

# Index bam file
samtools index ${sample}_sorted-filtered.bam

# Remove 1) multi-mapped reads (in addition to previous multi-mapping filtering, based on flagged reads) and unaligned reads (-F 0x904), and remove reads with total soft-clipping ≥ 15 (sum of left + right)
samtools view -h -F 0x904 ${sample}_sorted-filtered.bam \
	| awk 'BEGIN{OFS="\t"; maxTotal=15} /^@/ {print; next}
		{
			cigar=$6; left=0; right=0;
			if(cigar ~ /^[0-9]+S/) { match(cigar,/^([0-9]+)S/,m); left=m[1]+0 }
			if(cigar ~ /[0-9]+S$/) { match(cigar,/([0-9]+)S$/,m); right=m[1]+0 }
			if(left + right < maxTotal) print
		}' \
	| samtools view -b -o ${sample}_sorted-filtered-softclipped.bam -

# Index bam
samtools index ${sample}_sorted-filtered-softclipped.bam

# Activate python environment with mosdepth configured
conda activate mypython

# Compute per base sequence depth
mosdepth --fast-mode ${sample}_sorted-filtered-softclipped_depth_out ${sample}_sorted-filtered-softclipped.bam
