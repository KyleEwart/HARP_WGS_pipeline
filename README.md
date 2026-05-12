**HARP WGS analysis pipeline**
-------------

This pipeline was used to compute the number of heterozygote matches/mismatches between hippo WGS datasets, representing a hypothetical hippo poaching case. HARP match probability calculations were subsequently carried out on complete profile matches.  
The scripts outlined below are in the 'scripts' folder.

***Step 1. Subsampling raw reads***

Raw reads were subsampled to ~10x coverage using seqtk for each WGS dataset.

*Scripts:*  
`1.subsample-reads.sh`  


***Step 2. Trimming reads***

Raw reads are trimmed with bbduk. The adapters searched and trimmed can be found in the 'other' folder.

*Script:*  
`2.trimming.sh`  


***Step 3. Aligning reads to genome***

Trimmed reads are aligned to the genome with bwa mem. PCR duplicates, multi-mappers, and reads with ≥15 bp of soft-clipped sequence (representing potential alignment artefacts) are removed using samtools.

*Script:*  
`3.alignment.sh`  


***Step 4. SNP calling***

Perform SNP calling with freebayes. To enable comparison of heterozygote sites, one sample is called is as a VCF, while the ither is called as a gVCF.

*Script:*  
`4.SNP-calling.sh`  


***Step 5. Characterising repeat regions***  

Generating a repeat database then charactering repeats in the genome (as a BED file):  
- *Characterise repeats* --> first a repeat database is generated, and repeat regions in the genome are subsequently modelled.  
- *Masking repeats* --> second, a repeat regions BED file is generated from the repeats characterised in the step above.  

*Scripts:*  
`5.1.finding-repeats.sh`  
`5.2.masking-repeats.sh`  


***Step 6. Comparing heterozygotes across the VCF and gVCF files***

Stringent filtering is applied to both the VCF and gVCF files to be compared the variant files. Heterozygous sites in the VCF are extracted and searched within the gVCF file. Compared SNPs found in repeat regions (characterised above) are removed. Only SNPs 500 kb from each scaffold ends are retained.  

The BED file containing the characterised repeat regions, along with the BED file excluding the terminal 500 kb of each scaffold, are located in the ‘other’ directory.

*Script:*  
`6.comparing_hets.sh`  
