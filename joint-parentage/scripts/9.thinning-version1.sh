#!/bin/sh
# Grid Engine options
#$ -N thinning
#$ -cwd
#$ -l h_vmem=16G
#$ -l h_rt=4:00:00
#$ -pe sharedmem 2
#$ -R y
#$ -o o_thinning_files
#$ -e e_thinning_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02
module load igmm/apps/samtools/1.20
module load roslin/bedtools/2.31.1

# Activate python environment
conda activate mypython

# Setting variables
genome=/exports/cmvm/eddie/eb/groups/ogden_grp/kyle/harp/GCA_030028035.1_mHipAmp2.hap1_genomic.fna
# Distance excluded from each end of a contig (bp)
edge=500000
# Window size (bp). One SNP is retained per window
window=5000000

### Making the regions bed file ###
# Index genome if it's not indexed (for the contig lengths)
if [ ! -f "${genome}.fai" ]; then
	samtools faidx ${genome}
fi

# The middle segment of each contig (>500kb from the ends), split into windows
awk -v edge=${edge} 'BEGIN{OFS="\t"} $2 - edge > edge {print $1, edge, $2 - edge}' ${genome}.fai \
	| bedtools makewindows -b - -w ${window} > regions.bed

### Picking 1 SNP per region ###
# Pick the SNP closest to the midpoint of each region (as in HARP)
bcftools view -h offspring_filt.vcf.gz > offspring_thinned.vcf
while read chrom start end; do
	mid=$(( (start + end) / 2 ))
	bcftools view -H -r ${chrom}:$(( start + 1 ))-${end} offspring_filt.vcf.gz | \
		awk -v mid=$mid '{
			diff = ($2 > mid) ? $2 - mid : mid - $2;
			if (NR == 1 || diff < mindiff) {
				mindiff = diff;
				best = $0;
			}
		} END { if (best) print best }'
done < regions.bed >> offspring_thinned.vcf
