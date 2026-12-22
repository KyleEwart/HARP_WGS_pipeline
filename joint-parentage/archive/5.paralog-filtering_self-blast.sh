####################################################
## IDENTIFYING POTENTIAL PARALOGOUS SNP ARTEFACTS ##
####################################################

# Target genome
genome=GCA_030028035.1_mHipAmp2.hap1_genomic.fasta

# Input VCF (without .vcf.gz suffix)
vcf_basename=COMPARISON_SRR17072472-10X_sorted-filtered_refiltered-softclipped.raw_IN_SRR17072457-10X_sorted-filtered_refiltered-softclipped.raw_repeat-filtered

# Flanking length (bp on either side of SNP)
flank=150

# BLAST identity threshold (%)
id_th=80

# Number of BLAST threads
threads=4

#########################################
## EXTRACT SNP COORDINATES AND SNP IDs ##
#########################################

# BED columns:
# 1 = CHROM
# 2 = START
# 3 = END
# 4 = SNP ID (CHROM:POS)
# 5 = ORIGINAL VCF POSITION

gzcat ${vcf_basename}.vcf.gz \
| grep -v "^#" \
| awk 'BEGIN{OFS="\t"}{
    id=$1":"$2
    print $1,$2-1,$2,id,$2
}' \
> ${vcf_basename}_temp1.bed

####################
## INDEX GENOME   ##
####################

if [ ! -f "${genome}.fai" ]; then
    echo "Index file not found. Indexing genome..."
    samtools faidx ${genome}
else
    echo "Genome index found."
fi

###############################
## GENERATE FLANKING REGIONS ##
###############################

eval "$(conda shell.bash hook)"
conda activate snippy-env

bedtools slop \
    -i ${vcf_basename}_temp1.bed \
    -g ${genome}.fai \
    -b ${flank} \
    > ${vcf_basename}_temp2.bed

#################################
## EXTRACT FLANKED FASTA FILES ##
#################################

bedtools getfasta \
    -fi ${genome} \
    -bed ${vcf_basename}_temp2.bed \
    -name \
    > ${vcf_basename}_temp2.fasta

##########################
## BLAST AGAINST GENOME ##
##########################

eval "$(conda shell.bash hook)"
conda activate blast

# Build blast database if not done already

if [ ! -f "${genome}.njs" ]; then
	echo "BLAST database files not found. Building BLAST database..."
	makeblastdb -in ${genome} -dbtype nucl
else
	echo "Genome index found."
fi

# Then perform BLAST
blastn \
    -query ${vcf_basename}_temp2.fasta \
    -db ${genome} \
    -out ${vcf_basename}_duplicate-BLASTing_temp.csv \
    -outfmt "10 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" \
    -num_threads ${threads}

####################################
## FILTER BY IDENTITY THRESHOLD   ##
####################################

awk -F',' -v th="$id_th" '$3 >= th' \
    ${vcf_basename}_duplicate-BLASTing_temp.csv \
    > ${vcf_basename}_blast_filtered.csv
# Note, could also include a query coverage filter, but leaving it out for now to be conservative

##################################################
## IDENTIFY SNP REGIONS WITH MULTIPLE BLAST HITS ##
##################################################

cut -d',' -f1 ${vcf_basename}_blast_filtered.csv \
	| sed 's/::.*//' \
	| sort \
	| uniq -c \
	| awk '$1 > 1 {print $2}' \
	> ${vcf_basename}_duplicated_regions.txt

###############################################
## CREATE LOOKUP OF SNP ID → CHROM/POSITION ##
###############################################

awk 'BEGIN{OFS="\t"}
{
    print $4,$1,$5
}' ${vcf_basename}_temp2.bed \
> ${vcf_basename}_snp_lookup.tsv

#################################
## IDENTIFY SNPS TO BE REMOVED ##
#################################

awk 'NR==FNR {dup[$1]; next}
     ($1 in dup){print $2"\t"$3}' \
     ${vcf_basename}_duplicated_regions.txt \
     ${vcf_basename}_snp_lookup.tsv \
     > ${vcf_basename}_bad_snps.coord.tsv

#################################
## FILTER THE ORIGINAL VCF     ##
#################################

gzcat ${vcf_basename}.vcf.gz \
| awk 'BEGIN{FS=OFS="\t"}
       NR==FNR {
           bad[$1":"$2]
           next
       }
       /^#/ {
           print
           next
       }
       {
           key=$1":"$2
           if(!(key in bad))
               print
       }' \
       ${vcf_basename}_bad_snps.coord.tsv - \
       > ${vcf_basename}_paralog-filtered.vcf

#################################
## SUMMARY                     ##
#################################

echo "Original SNP count:"
gzcat ${vcf_basename}.vcf.gz | grep -vc "^#"

echo "Removed SNP count:"
wc -l < ${vcf_basename}_bad_snps.coord.tsv

echo "Filtered SNP count:"
grep -vc "^#" ${vcf_basename}_paralog-filtered.vcf

#################################
## REMOVING TEMPORARY FILES    ##
#################################
rm ${vcf_basename}_temp1.bed \
	${vcf_basename}_temp2.bed \
	${vcf_basename}_temp2.fasta \
	${vcf_basename}_duplicate-BLASTing_temp.csv \
	${vcf_basename}_blast_filtered.csv \
	${vcf_basename}_snp_lookup.tsv \
	${vcf_basename}_duplicated_regions.txt \
	${vcf_basename}_bad_snps.coord.tsv

