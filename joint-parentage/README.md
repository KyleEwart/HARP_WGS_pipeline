**HARP joint parentage WGS analysis pipeline**
-------------

**This is a work in progress.** This folder contains working scripts for extending HARP to joint parentage testing. They are still being developed and tested, and should not be used for analysis yet.

This pipeline is used to compare an offspring WGS dataset with the WGS datasets of two alleged parents. Sites where the two alleged parents are opposite homozygotes (PP x QQ) are identified, and the offspring genotype is then observed at these sites: a heterozygote (PQ) is compatible with the alleged parents, while a homozygote is an exclusion. Sites are selected using the alleged parents' data only, and the offspring is genotyped separately.

Steps 1-4 are the same as the original HARP pipeline (see the 'scripts' folder in the main directory), except for the addition of read groups in step 3.


***Step 1. Subsampling raw reads***

Raw reads were subsampled to ~10x coverage using seqtk for each WGS dataset.

*Script:*  
`1.subsample-reads.sh`  


***Step 2. Trimming reads***

Raw reads are trimmed with bbduk. The adapters searched and trimmed can be found in the 'other' folder of the main directory.

*Script:*  
`2.trimming.sh`  


***Step 3. Aligning reads to genome***

Trimmed reads are aligned to the genome with bwa mem, adding a read group (sample name) required for joint SNP calling. PCR duplicates, multi-mappers, and reads with ≥15 bp of soft-clipped sequence (representing potential alignment artefacts) are removed using samtools.

*Script:*  
`3.alignment.sh`  


***Step 4. Characterising repeat regions***  

Generating a repeat database then characterising repeats in the genome (as a BED file):  
- *Characterise repeats* --> first a repeat database is generated, and repeat regions in the genome are subsequently modelled.  
- *Masking repeats* --> second, a repeat regions BED file is generated from the repeats characterised in the step above.  

*Scripts:*  
`4.1.finding-repeats.sh`  
`4.2.masking-repeats.sh`  


***Step 5. SNP calling in the alleged parents***

Joint SNP calling of the two alleged parents with freebayes. The offspring is not included, so it can't influence the parental genotype calls.

*Script:*  
`5.SNP-calling_parents.sh`  


***Step 6. Identifying opposite homozygotes in the alleged parents***

Stringent filtering is applied to the parental VCF, and sites where one alleged parent is homozygous for the reference allele and the other is homozygous for the alternate allele are retained. Homozygotes with any reads for another allele are removed. SNPs found in repeat regions (characterised above) are removed.

*Script:*  
`6.parent-filtering.sh`  


***Step 7. SNP calling in the offspring***

The offspring is genotyped with freebayes at the sites identified in step 6.

*Script:*  
`7.SNP-calling_offspring.sh`  


***Step 8. Filtering the offspring genotypes***

Offspring genotypes are filtered by depth (as for the parents). Sites with ambiguous reads are removed, which would otherwise cause false exclusions (e.g. a heterozygote with only one read for its second allele, called as a homozygote): heterozygotes require the minor allele to make up ≥10% of reads (and ≥2 reads), and homozygotes can't have any reads for another allele.

*Script:*  
`8.offspring-filtering.sh`  


***Step 9. Thinning SNPs***

One SNP is retained per region, being the SNP closest to the midpoint of the region (as in HARP). 500 kb is excluded from each end of each contig, and the regions are either:
- *Version 1* --> windows (e.g. 5 Mb) across the remaining length of each contig (i.e. one SNP per window).  
- *Version 2* --> the remaining length of each contig (i.e. one SNP per contig, as in HARP).  

*Scripts:*  
`9.thinning-version1.sh`  
`9.thinning-version2.sh`  


***Step 10. Comparing genotypes***

The offspring genotype is compared with the alleged parents at each site (compatible or exclusion). The number of compatible loci and exclusions are summarised, along with the HARP joint parentage likelihood ratio and exclusion probability.

*Script:*  
`10.comparing-genotypes.sh`  
