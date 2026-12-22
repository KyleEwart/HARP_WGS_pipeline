library(vcfR)
library(dplyr)

# ── Helper to extract GT and DP from a single VCF ──────────────────────────
read_vcf_calls <- function(filepath, sample_name) {
  dat <- read.vcfR(filepath)
  
  df <- data.frame(
    CHROM = dat@fix[, "CHROM"],
    POS   = as.integer(dat@fix[, "POS"]),
    REF   = dat@fix[, "REF"],
    ALT   = dat@fix[, "ALT"]
  )
  
  # ── Genotype ──────────────────────────────────────────────────────────────
  gt <- extract.gt(dat, element = "GT", as.numeric = FALSE)
  df$genotype <- as.vector(gt)
  df$genotype[is.na(df$genotype)] <- "0/0"  # ref hom blocks have no GT field
  
  # ── Call depth (DP) ───────────────────────────────────────────────────────
  dp <- extract.gt(dat, element = "DP", as.numeric = TRUE)
  df$depth <- as.vector(dp)
  
  # ── Allele depths (RO and AO) ─────────────────────────────────────────────
  ro <- as.vector(extract.gt(dat, element = "RO", as.numeric = TRUE))
  ao <- as.vector(extract.gt(dat, element = "AO", as.numeric = TRUE))
  
  df$allele_depth <- case_when(
    df$genotype == "0/0" ~ as.character(ro),           # ref hom: just RO
    df$genotype == "1/1" ~ as.character(ao),           # alt hom: just AO
    df$genotype == "0/1" ~ paste(ro, ao, sep = "/"),   # het: RO/AO
    TRUE ~ paste(ro, ao, sep = "/")                    # fallback for other GTs
  )
  
  # ── Rename columns with sample name ──────────────────────────────────────
  for (col in c("genotype", "depth", "allele_depth")) {
    colnames(df)[colnames(df) == col] <- paste0(col, "_", sample_name)
  }
  
  return(df)
}

# ── Read both VCFs ─────────────────────────────────────────────────────────
sample1 <- read_vcf_calls("COMPARISON_SRR17072472-10X_sorted-filtered_refiltered-softclipped.raw_IN_SRR17072457-10X_sorted-filtered_refiltered-softclipped.raw_repeat-filtered_thinned-100k.vcf", "SRR17072457")
sample2 <- read_vcf_calls("COMPARISON_SRR17072472-10X_sorted-filtered_refiltered-softclipped.raw_IN_SRR17072459-10X_sorted-filtered_refiltered-softclipped.raw_repeat-filtered_thinned-100k.vcf", "SRR17072459")

# ── Filtering complex variants ─────────────────────────────────────────────
sample1 <- sample1 %>%
  filter(nchar(REF) == 1 & (nchar(ALT) == 1 | ALT == "<*>"))

sample2 <- sample2 %>%
  filter(nchar(REF) == 1 & (nchar(ALT) == 1 | ALT == "<*>"))

# ── Intersect on shared sites (CHROM + POS) ────────────────────────────────
# inner_join keeps only sites present in both VCFs
#combined <- inner_join(
#  select(sample1, -ALT),
#  select(sample2, -ALT),
#  by = c("CHROM", "POS", "REF")  # REF should always match since same reference genome
#)

# Filter sites where the ALT allele differs between the 2 samples (i.e. a triallic SNP)
# Note, this might also be the case for the offspring. This is somehtign I could incorporate later when actually using the offspring vcf (rather than just poasting a fully heterozygous column)
bad_sites <- inner_join(
  select(sample1, CHROM, POS, ALT),
  select(sample2, CHROM, POS, ALT),
  by = c("CHROM", "POS")
) %>%
  filter(ALT.x != ALT.y & ALT.x != "<*>" & ALT.y != "<*>") %>%
  select(CHROM, POS)

combined_filtered <- inner_join(
  select(sample1, -ALT),
  select(sample2, -ALT),
  by = c("CHROM", "POS", "REF")
) %>%
  anti_join(bad_sites, by = c("CHROM", "POS"))


# ── Result ─────────────────────────────────────────────────────────────────
head(combined_filtered)
# CHROM | POS | REF | ALT | genotype_sample1 | depth_sample1 | genotype_sample2 | depth_sample2


# ── Add sample 3 (all heterozygotes by design) ────────────────────────────
combined_filtered$genotype_SRR17072472 <- "0/1"

# ── Count genotype combinations ───────────────────────────────────────────
combo_counts <- combined_filtered %>%
  count(genotype_SRR17072472, genotype_SRR17072457, genotype_SRR17072459) %>%
  arrange(desc(n))

combo_counts


# Looking at some specific cases
combined_filtered %>%
  filter(genotype_SRR17072457 == "0/0" & genotype_SRR17072459 == "0/0")



