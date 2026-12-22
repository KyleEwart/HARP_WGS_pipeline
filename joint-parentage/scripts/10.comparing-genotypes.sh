#!/bin/sh
# Grid Engine options
#$ -N comparing_genotypes
#$ -cwd
#$ -l h_vmem=8G
#$ -l h_rt=1:00:00
#$ -pe sharedmem 1
#$ -R y
#$ -o o_comparing_files
#$ -e e_comparing_files

# Initialise the environment modules
. /etc/profile.d/modules.sh

# Load modules
module load anaconda/2024.02

# Activate python environment
conda activate mypython

# Setting variables
parent1=SRR17072457-10X
parent2=SRR17072459-10X

### Extracting genotypes (as bases, e.g. A/G) ###
bcftools query -s ${parent1},${parent2} -f '%CHROM\t%POS[\t%TGT]\n' parents_opposite-homs.vcf.gz > parents_GT.tsv
bcftools query -f '%CHROM\t%POS[\t%TGT\t%AD]\n' offspring_thinned.vcf > offspring_GT.tsv

### Comparing the offspring to the parents at each site ###
# Parents are PP x QQ, so the offspring is compatible if PQ, and an exclusion if PP or QQ
awk 'BEGIN{FS=OFS="\t"; print "CHROM", "POS", "parent1", "parent2", "offspring", "offspring_AD", "result"}
	NR == FNR {p1[$1":"$2] = $3; p2[$1":"$2] = $4; next}
	{
		split(p1[$1":"$2], a, "/"); split(p2[$1":"$2], b, "/"); split($3, o, "/")
		compatible = ((o[1] == a[1] && o[2] == b[1]) || (o[1] == b[1] && o[2] == a[1]))
		print $1, $2, p1[$1":"$2], p2[$1":"$2], $3, $4, (compatible ? "compatible" : "exclusion")
	}' parents_GT.tsv offspring_GT.tsv > genotype_comparisons.tsv
rm parents_GT.tsv offspring_GT.tsv

### Summary ###
# LR = 2^n, where n = number of compatible loci (only if there are no exclusions)
# Exclusion probability = 1 - 0.5^n, where N = number of loci compared
awk 'BEGIN{FS="\t"} NR > 1 {N++; if ($7 == "compatible") n++; else e++}
	END {
		printf "Loci compared: %d\nCompatible: %d\nExclusions: %d\n", N, n, e
		printf "LR = 2^%d (log10 LR = %.2f)\n", n, n * log(2) / log(10)
		printf "Exclusion probability = %.10g\n", 1 - 0.5^N
	}' genotype_comparisons.tsv | tee genotype_comparisons_summary.txt
