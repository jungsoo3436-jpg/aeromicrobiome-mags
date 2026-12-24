## ============================================================================
## Air association of metagenome-assembled genomes (MAGs): source or survival?
## Park and Fowler, analysis script for the manuscript
## ----------------------------------------------------------------------------
## One script reproduces every number, figure and table in the paper from the
## input files listed in SECTION 0.
##
## Air association
##   Coverage (CoverM, minimap2 alignments) is divided by the quality-filtered
##   reads in each metagenome and expressed per 100 million reads. Each MAG is
##   scored at the site whose co-assembly produced it as
##   log2[(aerosol + 1e-4) / (mean of the two source metagenomes + 1e-4)].
##   >= +1 is air-enriched, <= -1 air-depleted, otherwise intermediate.
##   Sites whose aerosol metagenome has < 1% of reads mapped to the MAGs (MK and
##   RM) are excluded from all air association analyses.
##
## Outputs (written to results/)                       Manuscript item
##   Each figure is written as .pdf (vector) and .png (600 dpi) in SECTION 14.
##   Fig1_air_vs_source                               Figure 1
##   Fig2_phylum_composition                          Figure 2
##   Fig3_lineage_and_reference_habitat               Figure 3
##   Fig4_trait_odds_ratios                           Figure 4
##   FigS1_field_controls                             Supplementary Figure S1
##   FigS2_genome_novelty                             Supplementary Figure S2
##   FigS3_cutoff_sensitivity                         Supplementary Figure S3
##   FigS4_population_genomics                        not in the paper (values reported in the Results)
##   RQ3_closest_reference_habitat.tsv                Supplementary Table S1
##   SuppTable_marker_KO_verification.tsv             Supplementary Table S2
##   Robust_sporulation_in_Bacillota_summary.tsv      not in the paper (counts reported in the Results)
##   SuppTable_read_recruitment_and_composition.tsv   Table 1, Supp. Table S4
##   Robust_alternative_ratios_summary.tsv            Supplementary Table S5
##   SuppTable_air_enriched_MAGs.tsv                  Supplementary Table S6
##   Robust_category_models.tsv                       Supplementary Table S3
##   Robust_*.tsv                                     robustness checks (Section 13)
##   00_QC_*, *.tsv                                   QC checks and every statistic
##                                                    behind every figure
##   Robust_category_models_nested.tsv                site+phylum, Dairy Farm-only and within-phylum (no site) models
##   Robust_model_checks.tsv                          likelihood-ratio tests and fixed-effect refits (13.9)
##   Robust_pglmm_simulation.tsv                      simulation-based p values for the phylogenetic model (13.9)
##   sessionInfo.txt                                  R and package versions
##
## How to run
##   Run from the repository root; every path below is relative to it and
##   needs no editing. From a shell:  Rscript analysis/MAG_air_trait_analysis.R
##   In RStudio: set the working directory to the repository root and Source.
##   Required packages: data.table, dplyr, tidyr, stringr, ggplot2, scales,
##   patchwork, lme4, lmerTest, jsonlite, ape, phytools. Optional: ragg (PNG output).
## ============================================================================
## SECTION 0. SETTINGS  (the only section you normally need to edit)
## ============================================================================

## Repository root. Defaults to the current directory, so the script runs as-is
## from the repository root; AERO_BASE overrides it if you need to run elsewhere.
BASE <- Sys.getenv("AERO_BASE", ".")

## Input files (relative to BASE)
F_COV   <- "data/site_derep_all894_mean_cov.REBUILT.tsv"           # corrected coverage
F_META  <- "data/site_coassemble_HQ_MQ_checkm_gtdb.v2_summery.csv" # CheckM + GTDB-Tk, 894 bins
F_KO    <- "data/eggnog_allMAGs.KO_long.tsv"                       # MAG_id <tab> KO
F_RUMEN_READS <- "hpc/rumen_comparison/rumen_read_mapping_summary.tsv"  # Dairy Farm reads mapped to 4,941 rumen genomes
F_RUMEN_MAGS  <- "hpc/rumen_comparison/mags_rumen_best95.tsv"            # Dairy Farm MAGs with a rumen genome at ANI >= 95%
F_READS <- "data/read_counts_per_sample.tsv"  # samtools flagstat on the CoverM BAMs:
                                              # sample, primary, primary_mapped

## Output folder (created if missing). The eight published figure PDFs are also
## kept in figures/; a re-run writes the complete set, every statistic table and
## sessionInfo.txt here.
OUTDIR  <- "results"

## Air association = within-site log2 ratio of depth-normalised coverage:
##   own-site air sample / mean of own-site soil or water samples.
## Primary cutoff: at least 2-fold higher (enriched) or lower (depleted).
LFC_CUT     <- 1
## Cutoffs for the sensitivity analysis (Supplementary Figure S3): 1.5-, 2-, 3-, 4-, 9-fold.
## As an air share of (air + paired source) these are 60, 67, 75, 80 and 90%;
## 9-fold matches the old ">=90% air" rule.
LFC_CUTOFFS <- c(log2(1.5), 1, log2(3), 2, log2(9))
## Pseudocount added to normalised coverage before the log ratio
## (about the 5th percentile of non-zero normalised coverage)
PSEUDO      <- 1e-4
## Sites whose air sample has fewer than this % of reads mapping to the MAGs
## are reported but excluded from the enriched-vs-depleted tests, because
## every genome there sits at the detection floor (MK and RM: <0.1%).
MIN_AIR_MAPPED_PCT <- 1


## Bootstrap / permutation settings
B_BOOT <- 5000
set.seed(1)

## Figure text size. Axis text, axis titles, legends and facet labels all
## scale from this, so raising it enlarges every figure consistently.
## ggplot derives axis/legend text as 0.8 x base size.
BASE_FONT <- 15

## Colours (unchanged from the manuscript figures)
COL_ENR <- "#009E73"
COL_DEP <- "#7A7A7A"
COL_INT <- "#BDBDBD"
ENV_COLS <- c(Air = "#009E73", Soil = "#E69F00", Water = "#0072B2")
## Phylum colours shared by Figures 2 and 4; all other phyla are grey "Other"
PHY_COLS <- c(Bacteroidota = "#E69F00", Pseudomonadota = "#56B4E9",
              Actinomycetota = "#CC79A7", Bacillota = "#0072B2",
              Myxococcota = "#D55E00", Chlamydiota = "#F0E442",
              Planctomycetota = "#999933", Verrucomicrobiota = "#882255",
              Other = "grey80")
## Habitat colours for Figure 4 (ColorBrewer Set1; saturated, so they read
## differently from the pastel phylum colours)
HAB_COLS <- c("Animal-associated" = "#E41A1C", "Engineered/waste" = "#984EA3",
              "Food" = "#FF7F00", "Environmental" = "#377EB8", "Unknown" = "grey85")
PHY_PALETTE <- c("#E58606", "#5D69B1", "#52BCA3", "#99C945", "#CC61B0",
                 "#24796C", "#DAA51B", "#2F8AC4", "#764E9F", "#ED645A",
                 "#CC3A8E", "#A5AA99", "#9630EE", "#B79B6E", "#5B1A18")


## ============================================================================
## SECTION 1. PACKAGES AND HELPERS
## ============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(lme4)        # mixed models with phylum as a random effect
  library(lmerTest)    # P values for linear mixed models (Satterthwaite)
})

## Global figure defaults: minimum readable sizes for every plot, applied
## before any figure is built so later figures inherit them automatically.
theme_set(theme_classic(base_size = BASE_FONT))
theme_update(
  axis.title   = element_text(size = BASE_FONT),
  axis.text    = element_text(size = BASE_FONT * 0.85, colour = "black"),
  legend.title = element_text(size = BASE_FONT),
  legend.text  = element_text(size = BASE_FONT * 0.85),
  strip.text   = element_text(size = BASE_FONT * 0.9),
  plot.title   = element_text(size = BASE_FONT * 1.15, face = "bold"),
  plot.subtitle= element_text(size = BASE_FONT * 0.85)
)

setwd(path.expand(BASE))
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(OUTDIR, f)

## Collapse GTDB suffixes (Bacteroidota_A -> Bacteroidota)
collapse_phylum <- function(x) {
  x <- ifelse(is.na(x) | x == "" | x == "NA", "Unclassified", x)
  x <- str_replace(x, "_[A-Z]+$", "")
  str_replace(x, "_[0-9]+$", "")
}

hhi <- function(v) { p <- table(v) / length(v); sum(p^2) }

## ============================================================================
## SECTION 2. LOAD INPUTS
## ============================================================================
cov <- fread(F_COV)
setnames(cov, 1, "MAG_id")
SAMPLES   <- setdiff(names(cov), "MAG_id")
AIR_COLS  <- grep("^A_", SAMPLES, value = TRUE)
SOIL_COLS <- grep("^S_", SAMPLES, value = TRUE)
WAT_COLS  <- grep("^W_", SAMPLES, value = TRUE)

## Metadata: CheckM quality and GTDB-Tk taxonomy for all 894 bins; keep the
## 532 dereplicated genomes present in the coverage table.
meta <- fread(F_META, na.strings = c("N/A", "NA", "")) %>%
  transmute(MAG_id = as.character(MAG_id),
            quality, completeness, contamination,
            genome_size = as.numeric(genome_size),
            n50_contigs = as.numeric(n50_contigs),
            gc_percent  = as.numeric(gc_percent),
            gtdb_classification,
            gtdb_closest_ani = as.numeric(gtdb_closest_ani)) %>%
  filter(MAG_id %in% cov$MAG_id)
stopifnot(nrow(meta) == nrow(cov), !any(is.na(meta$genome_size)))

ko_long <- fread(F_KO, header = FALSE, col.names = c("MAG_id", "KO")) %>%
  distinct(MAG_id, KO)

## Sequencing depth: primary reads per sample (each read counted once)
reads <- fread(F_READS) %>% mutate(pct_mapped = 100 * primary_mapped / primary)
stopifnot(setequal(reads$sample, SAMPLES))
reads <- reads[match(SAMPLES, reads$sample), ]
cat("\n=== Reads per sample and % mapped to the 532 MAGs ===\n"); print(reads)

## Depth-normalised coverage: mean coverage per 100 million primary reads
cov_norm <- as.data.frame(cov)
for (s in SAMPLES) cov_norm[[s]] <- cov_norm[[s]] / (reads$primary[reads$sample == s] / 1e8)

cat("\nLoaded:", nrow(cov), "genomes x", length(SAMPLES), "samples;",
    n_distinct(ko_long$MAG_id), "genomes with KO annotation\n")


## ============================================================================
## SECTION 3. BUILD THE MAG TABLE
## ============================================================================
## All air-association metrics use depth-normalised coverage (cov_norm).
##   lfc_own      : PRIMARY. log2[(own-site air + PSEUDO) / (mean own-site soil
##                  or water + PSEUDO)]. Each site has one air sample and two
##                  soil or water samples, so this compares a genome with itself
##                  at the place it was assembled; differences in airborne
##                  biomass between sites cancel out.
##   air_fraction : descriptive only. Mean normalised coverage over the five
##                  air samples / (that + mean over soil + mean over water).
##   majority_env : environment type holding >50% of that pooled signal (Fig. 1A).
cov_df <- as.data.frame(cov)                     # raw coverage (overview plots, QC)
site_of_genome <- sub("\\..*$", "", cov_df$MAG_id)
site_of_sample <- substr(sub("^[A-Z]_", "", SAMPLES), 1, 2)

own_air <- own_env <- numeric(nrow(cov_norm))
for (i in seq_len(nrow(cov_norm))) {
  s <- site_of_genome[i]
  a <- SAMPLES[site_of_sample == s & SAMPLES %in% AIR_COLS]
  e <- SAMPLES[site_of_sample == s & !SAMPLES %in% AIR_COLS]
  stopifnot(length(a) == 1, length(e) >= 1)
  own_air[i] <- cov_norm[i, a]
  own_env[i] <- mean(unlist(cov_norm[i, e]))
}

## Sites whose air sample barely recruits MAG reads
air_map <- reads %>% filter(sample %in% AIR_COLS) %>%
  mutate(site = substr(sub("^A_", "", sample), 1, 2))
ASSESSABLE_SITES <- air_map$site[air_map$pct_mapped >= MIN_AIR_MAPPED_PCT]
cat("\nSites with an assessable air sample (>=", MIN_AIR_MAPPED_PCT, "% reads mapped):",
    paste(ASSESSABLE_SITES, collapse = ", "), "\n")

ko_totals <- ko_long %>% count(MAG_id, name = "total_KO")

mags <- cov_norm %>%
  transmute(
    MAG_id,
    site       = site_of_genome,
    air_norm   = rowMeans(across(all_of(AIR_COLS))),
    soil_norm  = rowMeans(across(all_of(SOIL_COLS))),
    water_norm = rowMeans(across(all_of(WAT_COLS)))
  ) %>%
  mutate(
    total_cov      = rowSums(cov_df[, SAMPLES]),           # raw, for overview plots
    pooled         = air_norm + soil_norm + water_norm,
    air_fraction   = ifelse(pooled > 0, air_norm   / pooled, NA_real_),
    soil_fraction  = ifelse(pooled > 0, soil_norm  / pooled, NA_real_),
    water_fraction = ifelse(pooled > 0, water_norm / pooled, NA_real_),
    own_air_norm   = own_air,
    own_env_norm   = own_env,
    lfc_own        = log2((own_air + PSEUDO) / (own_env + PSEUDO)),
    assessable     = site %in% ASSESSABLE_SITES,
    majority_env   = case_when(air_fraction   > 0.5 ~ "Air",
                               soil_fraction  > 0.5 ~ "Soil",
                               water_fraction > 0.5 ~ "Water",
                               TRUE ~ "No majority")
  ) %>%
  left_join(meta, by = "MAG_id") %>%
  left_join(ko_totals, by = "MAG_id") %>%
  mutate(
    domain = str_remove(str_extract(gtdb_classification, "d__[^;]+"), "^d__"),
    phylum = collapse_phylum(str_remove(str_extract(gtdb_classification, "p__[^;]+"), "^p__"))
  )

bact_all <- mags %>% filter(domain == "Bacteria")      # all sites (descriptive)
bact     <- bact_all %>% filter(assessable)            # sites used for the tests

classify <- function(df, cut) {
  df %>% mutate(air_group = case_when(
    lfc_own >=  cut ~ "Air-enriched",
    lfc_own <= -cut ~ "Air-depleted",
    TRUE ~ "Intermediate"))
}
bact     <- classify(bact, LFC_CUT)
bact_all <- classify(bact_all, LFC_CUT) %>%
  mutate(air_group = ifelse(assessable, air_group, "Not assessable"))

fwrite(mags, out("MAG_table_corrected.tsv"), sep = "\t")


## ============================================================================
## SECTION 4. QC  (stop if the corrected table does not behave correctly)
## ============================================================================
peak_sample <- SAMPLES[max.col(as.matrix(cov_df[, SAMPLES]), ties.method = "first")]
peak_site   <- substr(sub("^[A-Z]_", "", peak_sample), 1, 2)
own_peak    <- mean(peak_site == site_of_genome)

qc_site <- tibble(site = site_of_genome, own = peak_site == site_of_genome) %>%
  group_by(site) %>% summarise(n = n(), own_peak = sum(own), pct = 100 * mean(own))

cat("\n=== QC 1: genomes peaking in a sample from their own site ===\n")
print(qc_site)
cat(sprintf("Overall: %.1f%% (was 32.9%% with the scrambled table)\n", 100 * own_peak))
stopifnot(own_peak > 0.95)

chk <- cov_df[cov_df$MAG_id == "MK.bin.161", c("S_MK1", "S_MK2")]
cat("\n=== QC 2: MK.bin.161 coverage in MK soils (expected ~7.26 and ~10.83) ===\n")
print(chk)
stopifnot(abs(chk$S_MK1 - 7.263895) < 1e-3, abs(chk$S_MK2 - 10.834081) < 1e-3)

site_tab <- function(x) paste(names(table(x)), table(x), sep = ":", collapse = ", ")
counts_by_cutoff <- bind_rows(lapply(LFC_CUTOFFS, function(cut) {
  b <- classify(bact, cut)
  tibble(fold = round(2^cut, 2), log2_cut = round(cut, 3),
         n_enriched = sum(b$air_group == "Air-enriched"),
         n_intermediate = sum(b$air_group == "Intermediate"),
         n_depleted = sum(b$air_group == "Air-depleted"),
         enriched_by_site = site_tab(b$site[b$air_group == "Air-enriched"]),
         depleted_by_site = site_tab(b$site[b$air_group == "Air-depleted"]))
}))
cat("\n=== QC 3: group sizes at each cutoff ===\n")
print(counts_by_cutoff)

fwrite(qc_site,          out("00_QC_own_site_peak.tsv"), sep = "\t")
fwrite(counts_by_cutoff, out("00_QC_group_sizes_by_cutoff.tsv"), sep = "\t")


## ============================================================================
## SECTION 5. FIGURE 1  Air vs paired source
## ============================================================================
## Each MAG is compared with itself: abundance in the air sample vs the mean of
## the soil or water samples collected with it (its paired source). Sites are
## only the pairing unit and are not compared with each other.
##   A  Air vs paired-source abundance for every assessable bacterial MAG
##   B  Number of MAGs in each class
## Per-site breakdown is written to a table (Supp.), not plotted.
f1_df <- bact %>%
  mutate(air_group = factor(air_group, levels = c("Air-enriched", "Intermediate", "Air-depleted")),
         x = own_env_norm + PSEUDO, y = own_air_norm + PSEUDO)
grp_cols <- c("Air-enriched" = COL_ENR, "Intermediate" = COL_INT, "Air-depleted" = COL_DEP)

SITE_SHAPES <- c(DF = 16, VL = 17, BB = 15)
SITE_LABELS <- c(DF = "Dairy Farm", VL = "Vancouver Landfill", BB = "Burns Bog")
f1_df <- f1_df %>% mutate(site = factor(site, levels = names(SITE_SHAPES)))
f1b_df <- f1_df %>% count(air_group)
## Figure 1 is drawn in SECTION 14.

## Supplementary table: recovery and classes per sampling pair
supp_pairs <- bact_all %>%
  group_by(site) %>%
  summarise(MAGs = n(), HQ = sum(quality == "HQ"), MQ = sum(quality == "MQ"),
            assessable = first(assessable),
            air_enriched = sum(air_group == "Air-enriched"),
            intermediate = sum(air_group == "Intermediate"),
            air_depleted = sum(air_group == "Air-depleted"), .groups = "drop") %>%
  left_join(air_map %>% select(site, air_reads = primary, air_pct_mapped = pct_mapped), by = "site")
fwrite(supp_pairs, out("SuppTable_pairs_recovery_and_classes.tsv"), sep = "\t")
print(supp_pairs)


## ============================================================================
## SECTION 6. FIGURE 2  Phylum composition and dominance (HHI)
## ============================================================================
## Two tests are reported:
##   (1) bootstrap of each group separately (manuscript method), and
##   (2) a size-matched null: random subsamples of the air-depleted group of the
##       SAME size as the air-enriched group. HHI rises automatically in small
##       samples, so (2) is the fair comparison when group sizes differ.
two <- bact %>% filter(air_group != "Intermediate")
ph_enr <- two$phylum[two$air_group == "Air-enriched"]
ph_dep <- two$phylum[two$air_group == "Air-depleted"]
n_enr  <- length(ph_enr)

hhi_enr <- hhi(ph_enr); hhi_dep <- hhi(ph_dep)
boot_enr <- replicate(B_BOOT, hhi(sample(ph_enr, replace = TRUE)))
boot_dep <- replicate(B_BOOT, hhi(sample(ph_dep, replace = TRUE)))
delta_boot <- boot_enr - boot_dep
p_boot <- 2 * min(mean(delta_boot <= 0), mean(delta_boot >= 0))

null_size <- replicate(B_BOOT, hhi(sample(ph_dep, n_enr, replace = FALSE)))
p_size_matched <- (sum(null_size >= hhi_enr) + 1) / (B_BOOT + 1)

hhi_tbl <- tibble(
  n_enriched = n_enr, n_depleted = length(ph_dep),
  HHI_enriched = hhi_enr, HHI_depleted = hhi_dep, delta_HHI = hhi_enr - hhi_dep,
  boot_CI_low = quantile(delta_boot, 0.025), boot_CI_high = quantile(delta_boot, 0.975),
  p_bootstrap = p_boot,
  size_matched_null_mean = mean(null_size),
  size_matched_null_95 = quantile(null_size, 0.95),
  p_size_matched = p_size_matched
)
cat("\n=== HHI ===\n"); print(t(hhi_tbl))
fwrite(hhi_tbl, out("Fig2_HHI_stats.tsv"), sep = "\t")

phylum_tbl <- two %>%
  count(air_group, phylum) %>%
  group_by(air_group) %>% mutate(n_total = sum(n), pct = 100 * n / n_total) %>%
  ungroup() %>% arrange(air_group, desc(pct))
fwrite(phylum_tbl, out("Fig2_phylum_composition.tsv"), sep = "\t")

phy_order <- names(PHY_COLS)
p2_df <- phylum_tbl %>%
  mutate(phylum = ifelse(phylum %in% phy_order, phylum, "Other")) %>%
  group_by(air_group, n_total, phylum) %>% summarise(pct = sum(pct), .groups = "drop") %>%
  mutate(air_group = factor(air_group, levels = c("Air-enriched", "Air-depleted")))

null_df <- tibble(HHI = null_size)
## Figure 2 is drawn in SECTION 14.

## Within-site check: most air-enriched MAGs come from DF, so repeat the
## size-matched test using only DF genomes (removes between-site differences
## in phylum composition from the null).
df_two <- two %>% filter(site == "DF")
e_df <- df_two$phylum[df_two$air_group == "Air-enriched"]
d_df <- df_two$phylum[df_two$air_group == "Air-depleted"]
if (length(e_df) >= 3 && length(d_df) > length(e_df)) {
  null_df_site <- replicate(B_BOOT, hhi(sample(d_df, length(e_df), replace = FALSE)))
  hhi_df_tbl <- tibble(site = "DF", n_enriched = length(e_df), n_depleted = length(d_df),
                       HHI_enriched = hhi(e_df), HHI_depleted = hhi(d_df),
                       size_matched_null_mean = mean(null_df_site),
                       p_size_matched = (sum(null_df_site >= hhi(e_df)) + 1) / (B_BOOT + 1))
  cat("\n=== HHI within DF only ===\n"); print(t(hhi_df_tbl))
  fwrite(hhi_df_tbl, out("Fig2_HHI_withinDF.tsv"), sep = "\t")
}


## ============================================================================
## SECTION 7. CURATED MARKER GENE MAP  (47 KOs, 10 categories; Supplementary Table S2)
## ============================================================================
ko_trait_map <- tribble(
  ~Trait_Category, ~Gene, ~KO,
  "DNA_Repair_Genome_Stability", "recA", "K03553",
  "DNA_Repair_Genome_Stability", "uvrA", "K03701",
  "DNA_Repair_Genome_Stability", "uvrB", "K03702",
  "DNA_Repair_Genome_Stability", "uvrC", "K03703",
  "DNA_Repair_Genome_Stability", "uvrD", "K03657",
  "DNA_Repair_Genome_Stability", "mutS", "K03555",
  "DNA_Repair_Genome_Stability", "mutL", "K03572",
  "DNA_Repair_Genome_Stability", "lexA", "K01356",
  "Oxidative_Stress_Defense", "sodA/sodB", "K04564",
  "Oxidative_Stress_Defense", "katG", "K03782",
  "Oxidative_Stress_Defense", "ahpC", "K03386",
  "Oxidative_Stress_Defense", "trxB", "K00384",
  "Oxidative_Stress_Defense", "gor",  "K00383",
  "Resource_Storage_Compounds", "ppk1", "K00937",
  "Resource_Storage_Compounds", "ppk2", "K22468",
  "Resource_Storage_Compounds", "ppx",  "K01524",
  "Resource_Storage_Compounds", "phaA", "K00626",
  "Resource_Storage_Compounds", "phaB", "K00023",
  "Resource_Storage_Compounds", "phaC", "K03821",
  "Resource_Storage_Compounds", "glgA", "K00703",
  "Resource_Storage_Compounds", "glgC", "K00975",
  "Spore_Dormancy", "spo0A",   "K07699",
  "Spore_Dormancy", "spoIIAA", "K06378",
  "Spore_Dormancy", "spoIIAB", "K06379",
  "Spore_Dormancy", "spoIIE",  "K06382",
  "Pigmentation_UV_Protection", "crtB", "K02291",
  "Pigmentation_UV_Protection", "phr",  "K01669",
  "Pigmentation_UV_Protection", "crtI", "K10027",
  "EPS_Biofilm_Matrix", "bcsA", "K00694",
  "EPS_Biofilm_Matrix", "pgaA", "K11935",
  "EPS_Biofilm_Matrix", "pgaC", "K11936",
  "Desiccation_Osmoprotection", "otsA", "K00697",
  "Desiccation_Osmoprotection", "otsB", "K01087",
  "Desiccation_Osmoprotection", "betA", "K00108",
  "Desiccation_Osmoprotection", "ectA", "K06718",
  "Desiccation_Osmoprotection", "ectC", "K06720",
  "Acid_pH_Stress_Tolerance", "gadA/gadB", "K01580",
  "Acid_pH_Stress_Tolerance", "gadC",      "K20265",
  "Acid_pH_Stress_Tolerance", "ureC",      "K01428",
  "Membrane_Homeostasis_Mechanosensing", "mscL", "K03282",
  "Membrane_Homeostasis_Mechanosensing", "mscS", "K03442",
  "Membrane_Homeostasis_Mechanosensing", "cfa",  "K00574",
  "C1_and_Trace_Gas_Metabolism", "coxL", "K03520",
  "C1_and_Trace_Gas_Metabolism", "coxM", "K03519",
  "C1_and_Trace_Gas_Metabolism", "coxS", "K03518",
  "C1_and_Trace_Gas_Metabolism", "xoxF", "K23995",
  "C1_and_Trace_Gas_Metabolism", "mxaF", "K14028"
)
stopifnot(nrow(ko_trait_map) == 47, !any(duplicated(ko_trait_map$KO)))

## KO numbers verified against the KEGG KO list (rest.kegg.jp/list/ko,
## downloaded 22 Oct 2026). Corrections made on that date:
##   uvrD K03555 -> K03657 (K03555 is mutS); mutS K02335 -> K03555 (K02335 is polA);
##   katG K03781 -> K03782 (K03781 is katE); trxB K03671 -> K00384 (K03671 is trxA);
##   sodB K04565 removed (K04565 is Cu-Zn SOD; KEGG has one Fe-Mn SOD KO, K04564,
##   now labelled sodA/sodB); gadC K01581 -> K20265 (K01581 is ornithine
##   decarboxylase); mscL K03823 -> K03282; mscS K03824 -> K03442;
##   coxL and coxS were swapped (coxL = K03520, coxS = K03518);
##   hhyL K22216 and hhyS K22217 were not hydrogenase KOs (ilvD1, lactonase).
##   KEGG has no KO specific to the high-affinity group 1h [NiFe]-hydrogenase,
##   so hhyL/hhyS are dropped rather than replaced, keeping the list a priori
##   (47 genes).
F_KEGG <- "data/kegg_ko_list.tsv"
if (file.exists(F_KEGG)) {
  kegg <- fread(F_KEGG, header = FALSE, sep = "\t", col.names = c("KO", "kegg_definition"))
  ## KEGG uses a different symbol for three markers (same enzyme)
  kegg_synonym <- c(phaA = "atoB", phaB = "phbB", "sodA/sodB" = "SOD2")
  ko_check <- ko_trait_map %>% left_join(kegg, by = "KO") %>%
    mutate(symbol_found = mapply(function(g, d) any(sapply(c(strsplit(g, "/")[[1]],
                                  if (g %in% names(kegg_synonym)) kegg_synonym[[g]]),
                                  function(x) grepl(paste0("\\b", x, "\\b"), d, ignore.case = TRUE))),
                                 Gene, kegg_definition))
  fwrite(ko_check, out("SuppTable_marker_KO_verification.tsv"), sep = "\t")
  if (!all(ko_check$symbol_found)) {
    print(ko_check %>% filter(!symbol_found))
    stop("A marker KO does not match its gene symbol in KEGG; check the table above.")
  }
  cat("All", nrow(ko_check), "marker KOs match their gene symbols in KEGG.\n")
}

trait_labels <- c(
  DNA_Repair_Genome_Stability         = "DNA repair",
  Oxidative_Stress_Defense            = "Oxidative stress defense",
  Resource_Storage_Compounds          = "Storage compounds",
  Spore_Dormancy                      = "Sporulation",
  Pigmentation_UV_Protection          = "Pigmentation and UV protection",
  EPS_Biofilm_Matrix                  = "Extracellular polymeric substances",
  Desiccation_Osmoprotection          = "Desiccation and osmoprotection",
  Acid_pH_Stress_Tolerance            = "Acid tolerance",
  Membrane_Homeostasis_Mechanosensing = "Membrane homeostasis and mechanosensing",
  C1_and_Trace_Gas_Metabolism         = "C1 and trace gas metabolism"
)

## Presence matrix: one row per bacterial MAG, one column per marker gene (0/1)
pres_long <- ko_long %>%
  inner_join(ko_trait_map, by = "KO") %>%
  distinct(MAG_id, Gene) %>% mutate(present = 1L)
pres <- expand_grid(MAG_id = bact_all$MAG_id, Gene = ko_trait_map$Gene) %>%
  left_join(pres_long, by = c("MAG_id", "Gene")) %>%
  mutate(present = coalesce(present, 0L)) %>%
  left_join(ko_trait_map %>% select(Gene, Trait_Category), by = "Gene")

detected_genes <- pres %>% group_by(Gene) %>% summarise(n = sum(present)) %>%
  filter(n > 0) %>% pull(Gene)
cat("\nMarker genes detected in at least one bacterial MAG:", length(detected_genes), "of", nrow(ko_trait_map), "\n")
cat("Not detected:", paste(setdiff(ko_trait_map$Gene, detected_genes), collapse = ", "), "\n")


## ============================================================================
## SECTION 11B. RQ2  FILTERING HYPOTHESIS, PHYLOGENY-AWARE TESTS
## ============================================================================
## H (a priori): genomes enriched in air carry more atmospheric stress-tolerance
## traits than expected from their phylogeny and genome size.
##   1. Genome characteristics by group (annotation depth must be reported)
##   2. Mixed models: phylum as a random effect; annotation depth (log total
##      KOs), completeness and site as fixed effects. Two predictors:
##        group : air-enriched vs air-depleted (odds ratio, OR)
##        lfc   : continuous log2 air / paired source, all assessable MAGs
##   3. Within-phylum replication (Bacillota, Actinomycetota)
##   4. Smallest detectable effect, so a null result can be interpreted
MIN_PHY_N  <- 10                         # phyla with >= this many MAGs per group
WITHIN_PHY <- c("Bacillota", "Actinomycetota")

## ---- 1. Genome characteristics -------------------------------------------
two_g <- bact %>% filter(air_group != "Intermediate") %>%
  mutate(grp = factor(air_group, levels = c("Air-depleted", "Air-enriched")))
gchar <- two_g %>%
  select(grp, completeness, contamination, genome_size, gc_percent, total_KO) %>%
  pivot_longer(-grp, names_to = "variable") %>%
  group_by(variable, grp) %>%
  summarise(n = n(), median = median(value), q1 = quantile(value, 0.25),
            q3 = quantile(value, 0.75), .groups = "drop")
gtest <- bind_rows(lapply(c("completeness", "contamination", "genome_size", "gc_percent", "total_KO"),
  function(v) {
    y <- two_g[[v]]; if (v %in% c("genome_size", "total_KO")) y <- log(y)
    fit <- suppressMessages(lmerTest::lmer(y ~ grp + site + (1 | phylum), data = two_g %>% mutate(y = y)))
    co  <- summary(fit)$coefficients["grpAir-enriched", ]
    fit0 <- lm(y ~ grp + site, data = two_g %>% mutate(y = y))
    tibble(variable = v, scale = ifelse(v %in% c("genome_size", "total_KO"), "log", "raw"),
           effect_site_adj = coef(fit0)["grpAir-enriched"],
           p_site_adj = summary(fit0)$coefficients["grpAir-enriched", 4],
           effect_site_phylum_adj = co["Estimate"],
           t_site_phylum_adj = co["t value"],
           p_site_phylum_adj = co["Pr(>|t|)"])  # Satterthwaite df (lmerTest)
  }))
cat("\n=== Genome characteristics by group ===\n"); print(gchar, n = Inf); print(gtest)
fwrite(gchar, out("RQ2_genome_characteristics.tsv"), sep = "\t")
fwrite(gtest, out("RQ2_genome_characteristics_tests.tsv"), sep = "\t")

## ---- 2. Mixed models -------------------------------------------------------
mm_dat <- bact %>%
  mutate(grp = factor(ifelse(air_group == "Air-enriched", "Air-enriched",
                             ifelse(air_group == "Air-depleted", "Air-depleted", NA)),
                      levels = c("Air-depleted", "Air-enriched")),
         z_logKO = as.numeric(scale(log(total_KO))),
         z_compl = as.numeric(scale(completeness)),
         phylum  = factor(phylum))

fit_one <- function(df, formula, term, family = binomial) {
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  w <- NULL
  fit <- withCallingHandlers(
    tryCatch({
      f0 <- suppressMessages(glmer(formula, data = df, family = family, control = ctrl))
      list(fit = f0, co = summary(f0)$coefficients, singular = isSingular(f0))
    }, error = function(e) NULL),
    warning = function(x) { w <<- conditionMessage(x); invokeRestart("muffleWarning") })
  if (is.null(fit)) return(tibble(est = NA_real_, se = NA_real_, p = NA_real_, warn = "failed"))
  if (fit$singular && is.null(w)) w <- "phylum variance ~0 (singular)"
  co <- fit$co
  if (!term %in% rownames(co)) return(tibble(est = NA_real_, se = NA_real_, p = NA_real_, warn = "no term"))
  tibble(est = co[term, "Estimate"], se = co[term, "Std. Error"], p = co[term, "Pr(>|z|)"],
         warn = ifelse(is.null(w), "", w))
}

## Category level: genes present out of genes in the category (binomial)
cat_counts <- pres %>% filter(Gene %in% detected_genes) %>%
  group_by(MAG_id, Trait_Category) %>%
  summarise(k = sum(present), m = n(), .groups = "drop")

mm_category <- function(df, pred, counts = cat_counts) {
  term <- if (pred == "group") "grpAir-enriched" else "lfc_own"
  rhs  <- if (pred == "group") "grp" else "lfc_own"
  d0 <- counts %>% inner_join(df, by = "MAG_id")
  if (pred == "group") d0 <- d0 %>% filter(!is.na(grp))
  d0 %>% group_by(Trait_Category) %>%
    group_modify(function(x, k) {
      f <- as.formula(paste("cbind(k, m - k) ~", rhs, "+ z_logKO + z_compl + site + (1 | phylum)"))
      fit_one(x, f, term)
    }) %>% ungroup() %>%
    mutate(predictor = pred, padj = p.adjust(p, "BH"))
}

mm_gene <- function(df, pred, ptab = pres, genes = detected_genes) {
  term <- if (pred == "group") "grpAir-enriched" else "lfc_own"
  rhs  <- if (pred == "group") "grp" else "lfc_own"
  d0 <- ptab %>% filter(Gene %in% genes) %>% inner_join(df, by = "MAG_id")
  if (pred == "group") d0 <- d0 %>% filter(!is.na(grp))
  d0 %>% group_by(Trait_Category, Gene) %>%
    group_modify(function(x, k) {
      if (sum(x$present) < 5 || sum(1 - x$present) < 5) return(tibble())
      f <- as.formula(paste("present ~", rhs, "+ z_logKO + z_compl + site + (1 | phylum)"))
      fit_one(x, f, term) %>%
        mutate(prev_enr = if (pred == "group") mean(x$present[x$grp == "Air-enriched"]) else NA_real_,
               prev_dep = if (pred == "group") mean(x$present[x$grp == "Air-depleted"]) else NA_real_)
    }) %>% ungroup() %>%
    mutate(predictor = pred, padj = p.adjust(p, "BH"))
}

add_or <- function(x) x %>% mutate(OR = exp(est), OR_lo = exp(est - 1.96 * se), OR_hi = exp(est + 1.96 * se))
mm_cat_grp  <- add_or(mm_category(mm_dat, "group"))
mm_cat_lfc  <- add_or(mm_category(mm_dat, "lfc"))
mm_gene_grp <- add_or(mm_gene(mm_dat, "group"))
mm_gene_lfc <- add_or(mm_gene(mm_dat, "lfc"))

cat("\n=== RQ2 mixed model, category level (air-enriched vs depleted) ===\n")
print(mm_cat_grp %>% select(Trait_Category, OR, OR_lo, OR_hi, p, padj, warn) %>% arrange(p), n = Inf)
cat("\n=== RQ2 mixed model, category level (continuous log2 ratio) ===\n")
print(mm_cat_lfc %>% select(Trait_Category, OR, OR_lo, OR_hi, p, padj, warn) %>% arrange(p), n = Inf)
cat("\n=== RQ2 mixed model, gene level, BH < 0.1 ===\n")
print(bind_rows(mm_gene_grp, mm_gene_lfc) %>% filter(padj < 0.1) %>%
        select(predictor, Gene, OR, OR_lo, OR_hi, padj))
fwrite(bind_rows(mm_cat_grp, mm_cat_lfc),   out("RQ2_mixed_category_stats.tsv"), sep = "\t")
fwrite(bind_rows(mm_gene_grp, mm_gene_lfc), out("RQ2_mixed_gene_stats.tsv"), sep = "\t")

## ---- 3. Within-phylum replication (no random effect needed) ----------------
within_phy <- bind_rows(lapply(WITHIN_PHY, function(ph) {
  d <- mm_dat %>% filter(phylum == ph, !is.na(grp))
  ne <- sum(d$grp == "Air-enriched"); nd <- sum(d$grp == "Air-depleted")
  cat_counts %>% inner_join(d, by = "MAG_id") %>%
    group_by(Trait_Category) %>%
    group_modify(function(x, k) {
      fit <- tryCatch(suppressWarnings(glm(cbind(k, m - k) ~ grp + z_logKO + z_compl,
                                           family = binomial, data = x)), error = function(e) NULL)
      if (is.null(fit)) return(tibble(est = NA_real_, se = NA_real_, p = NA_real_))
      co <- summary(fit)$coefficients["grpAir-enriched", ]
      tibble(est = co["Estimate"], se = co["Std. Error"], p = co["Pr(>|z|)"])
    }) %>% ungroup() %>%
    mutate(phylum = ph, n_enr = ne, n_dep = nd, padj = p.adjust(p, "BH"))
})) %>% add_or()
cat("\n=== RQ2 within-phylum, category level ===\n")
print(within_phy %>% select(phylum, Trait_Category, n_enr, n_dep, OR, OR_lo, OR_hi, padj), n = Inf)
fwrite(within_phy, out("RQ2_within_phylum_category_stats.tsv"), sep = "\t")

## ---- 4. Smallest detectable effect (gene level) ----------------------------
## Two-proportion arcsine approximation, two-sided alpha 0.05, power 0.80,
## unadjusted. Gives the smallest prevalence in air-enriched MAGs (and OR)
## that this design would detect, given the prevalence in air-depleted MAGs.
n1 <- sum(mm_dat$grp == "Air-enriched", na.rm = TRUE)
n2 <- sum(mm_dat$grp == "Air-depleted", na.rm = TRUE)
h  <- (qnorm(0.975) + qnorm(0.80)) * sqrt(1 / n1 + 1 / n2)
mde <- mm_gene_grp %>%
  transmute(Trait_Category, Gene, prev_dep, prev_enr,
            detectable_up   = sin(pmin(pi / 2, asin(sqrt(prev_dep)) + h / 2))^2,
            detectable_down = sin(pmax(0,      asin(sqrt(prev_dep)) - h / 2))^2,
            OR_detectable_up   = (detectable_up / (1 - detectable_up)) / (prev_dep / (1 - prev_dep)),
            OR_detectable_down = (detectable_down / (1 - detectable_down)) / (prev_dep / (1 - prev_dep)))
cat(sprintf("\n=== Smallest detectable difference, n = %d vs %d (80%% power) ===\n", n1, n2))
print(summary(mde$detectable_up - mde$prev_dep))
fwrite(mde, out("RQ2_detectable_effects.tsv"), sep = "\t")

## ---- 4b. The same category models without the phylum term -------------------
## rb_site (site as the only covariate) is panel 1 of Fig. 3: the comparison
## before lineage and annotation depth are considered.
glm_category <- function(df, rhs_extra, label) {
  cat_counts %>% inner_join(df %>% filter(!is.na(grp)), by = "MAG_id") %>%
    group_by(Trait_Category) %>%
    group_modify(function(x, k) {
      f <- as.formula(paste("cbind(k, m - k) ~ grp", rhs_extra))
      fit <- tryCatch(suppressWarnings(glm(f, family = binomial, data = x)), error = function(e) NULL)
      if (is.null(fit) || !"grpAir-enriched" %in% rownames(summary(fit)$coefficients))
        return(tibble(est = NA_real_, se = NA_real_, p = NA_real_))
      co <- summary(fit)$coefficients["grpAir-enriched", ]
      tibble(est = co["Estimate"], se = co["Std. Error"], p = co["Pr(>|z|)"])
    }) %>% ungroup() %>% mutate(model = label, padj = p.adjust(p, "BH")) %>% add_or()
}
rb_site  <- glm_category(mm_dat, "+ site", "site only")
rb_nophy <- glm_category(mm_dat, "+ z_logKO + z_compl + site", "site, annotation depth, completeness")
rb_full  <- mm_cat_grp %>% mutate(model = "site, annotation depth, completeness, phylum (primary)")

## ---- Fig. 3: category-level odds ratios ------------------------------------
f3_or <- bind_rows(
  rb_site %>% mutate(phylum = NA_character_, nophy = TRUE),
  mm_cat_grp %>% mutate(model = sprintf("All phyla, phylum random effect (%d vs %d)", n1, n2)),
  within_phy %>% mutate(model = sprintf("Within %s (%d vs %d)", phylum, n_enr, n_dep))
) %>%
  filter(is.finite(OR_lo), is.finite(OR_hi), OR_hi / OR_lo < 1e3) %>%
  mutate(Trait = recode(Trait_Category, !!!trait_labels),
         sig = !is.na(padj) & padj < 0.05)
ord <- mm_cat_grp %>% arrange(est) %>% pull(Trait_Category) %>% recode(!!!trait_labels)
f3_or <- f3_or %>% mutate(Trait = factor(Trait, levels = ord))
## One panel per model, sharing the category axis. Model and group sizes are
## in the panel titles, so no colour legend is needed. Filled points: BH < 0.05.
## A category with no estimate in a panel (complete separation) is marked "n.e.".
f3_or <- f3_or %>%
  mutate(panel = case_when(!is.na(nophy) ~ sprintf("All phyla, site only\n(%d vs %d)", n1, n2),
                           is.na(phylum) ~ sprintf("All phyla, full model\n(%d vs %d)", n1, n2),
                           TRUE ~ sprintf("%s\n(%d vs %d)", phylum, n_enr, n_dep)))
panel_lv <- c(sprintf("All phyla, site only\n(%d vs %d)", n1, n2), sprintf("All phyla, full model\n(%d vs %d)", n1, n2),
              sprintf("%s\n(%d vs %d)", WITHIN_PHY, within_phy$n_enr[match(WITHIN_PHY, within_phy$phylum)],
                      within_phy$n_dep[match(WITHIN_PHY, within_phy$phylum)]))
f3_or <- f3_or %>% mutate(panel = factor(panel, levels = panel_lv))
f3_ne <- expand_grid(panel = factor(panel_lv, levels = panel_lv), Trait = factor(ord, levels = ord)) %>%
  anti_join(f3_or %>% distinct(panel, Trait), by = c("panel", "Trait"))
X_LIM <- c(0.02, 50)
## Figure 4 (odds ratios) is drawn in SECTION 14.

## ---- 5. Sensitivity to the enrichment cut-off (Supplementary Figure S3) ----
## The category mixed model is refitted with air-enriched and air-depleted
## MAGs defined at each cut-off in LFC_CUTOFFS (1.5- to 9-fold).
sens_mm <- bind_rows(lapply(LFC_CUTOFFS, function(cut) {
  d <- mm_dat %>%
    mutate(grp = factor(case_when(lfc_own >=  cut ~ "Air-enriched",
                                  lfc_own <= -cut ~ "Air-depleted",
                                  TRUE ~ NA_character_),
                        levels = c("Air-depleted", "Air-enriched")))
  add_or(mm_category(d, "group")) %>%
    mutate(fold = 2^cut,
           n_enr = sum(d$grp == "Air-enriched", na.rm = TRUE),
           n_dep = sum(d$grp == "Air-depleted", na.rm = TRUE))
}))
cat("\n=== Cut-off sensitivity, category mixed model ===\n")
print(sens_mm %>% select(fold, n_enr, n_dep, Trait_Category, OR, padj) %>%
        arrange(Trait_Category, fold), n = Inf)
fwrite(sens_mm, out("FigS3_cutoff_sensitivity_stats.tsv"), sep = "\t")

fs2 <- sens_mm %>%
  filter(is.finite(OR_lo), is.finite(OR_hi), OR_hi / OR_lo < 1e3) %>%
  mutate(Trait = factor(recode(Trait_Category, !!!trait_labels), levels = rev(ord)),
         cut_lab = factor(sprintf("%g", round(fold, 1)), levels = sprintf("%g", round(2^LFC_CUTOFFS, 1))),
         sig = !is.na(padj) & padj < 0.05)
n_lab <- sens_mm %>% distinct(fold, n_enr, n_dep) %>%
  mutate(lab = sprintf("%g-fold: %d vs %d", round(fold, 1), n_enr, n_dep)) %>% pull(lab)
## Supplementary Figure S3 is drawn in SECTION 14.


## ============================================================================
## SECTION 11D. RQ3  SOURCE HYPOTHESIS: HABITAT OF THE CLOSEST REFERENCE GENOME
## ============================================================================
## For MAGs with a species-level GTDB match (closest-reference ANI >= 95%),
## the habitat of that reference is taken from its NCBI BioSample record
## (datasets summary genome accession ... --as-json-lines; NCBI datasets
## v18.39.0, run 22 Oct 2026). Rules are keyword-based, applied in this order,
## and written out in full so they can be inspected:
##   1 Animal-associated : host is an animal or human, or source mentions an
##                         animal body site (gut, faeces, rumen, oral, skin ...)
##   2 Engineered/waste  : digester, sludge, wastewater, landfill, bioreactor,
##                         compost, bedding, food waste
##   3 Food              : cheese, dairy product, food
##   4 Environmental     : soil, sediment, water, marine, lake, spring, plant, alga
##   5 Unknown           : no informative field
F_REFSUM <- "data/closest_ref_summary.jsonl"
if (file.exists(F_REFSUM)) {
  suppressPackageStartupMessages(library(jsonlite))
  null_na <- function(x) if (is.null(x) || length(x) == 0) NA_character_ else as.character(x[1])
  refs <- bind_rows(lapply(readLines(F_REFSUM), function(l) {
    d  <- fromJSON(l, simplifyVector = FALSE)
    at <- d$assembly_info$biosample$attributes
    av <- setNames(vapply(at, function(z) null_na(z$value), ""),
                   tolower(vapply(at, function(z) null_na(z$name), "")))
    g  <- function(k) if (k %in% names(av)) av[[k]] else NA_character_
    tibble(gtdb_closest = d$accession, ref_organism = null_na(d$organism$organism_name),
           isolation_source = g("isolation_source"), host = g("host"),
           env_broad = g("env_broad_scale"), env_local = g("env_local_scale"),
           env_medium = g("env_medium"), metagenome_source = g("metagenome_source"))
  }))
  uninformative <- "^(missing|not applicable|not collected|na|n/a|none|unknown|mixed|metagenome|from type material|env[0-9]+|envo[:_][0-9]+)$"
  clean <- function(x) ifelse(is.na(x) | grepl(uninformative, trimws(x), ignore.case = TRUE), NA, x)
  refs <- refs %>% mutate(across(isolation_source:metagenome_source, clean))

  ## Keywords match at the start of a word (\\b), and short words that occur inside
  ## other words (colon/colony, oral/littoral, ear/near) must match as whole words.
  kw_animal  <- "\\b(gut|f(a)?eces|faecal|fecal|stool|rumen|ruminant|gastrointestinal|intestin|caec|colon\\b|oral\\b|tooth|teeth|dental|saliva|skin|ears?\\b|nasal|urine|vagin|milk|udder|joint|blood|wound|clinical|insect|grub|crustacean|mucus)"
  kw_plant_host <- "paris polyphylla|pseudopediastrum|plant|alga"
  kw_engineered <- "digest|sludge|wastewater|landfill|leachate|bioreactor|reactor|compost|bedding|fermentation bed|food waste|manure"
  kw_food    <- "cheese|dairy product|food|fermented"
  kw_env     <- "soil|sediment|water|marine|\\bsea|lake|river|spring|subsurface|mangrove|root|rhizosphere|oligotrophic|plant|alga|drainage"

  classify_habitat <- function(r) {
    txt <- tolower(paste(na.omit(c(r$isolation_source, r$env_broad, r$env_local,
                                   r$env_medium, r$metagenome_source)), collapse = " | "))
    h <- tolower(ifelse(is.na(r$host), "", r$host))
    if (nzchar(h) && !grepl(kw_plant_host, h)) return("Animal-associated")
    if (grepl(kw_animal, txt, perl = TRUE) && !grepl("manure", txt)) return("Animal-associated")
    if (grepl(kw_engineered, txt)) return("Engineered/waste")
    if (grepl(kw_food, txt)) return("Food")
    if (grepl(kw_env, txt, perl = TRUE) || grepl(kw_plant_host, h)) return("Environmental")
    "Unknown"
  }
  refs$habitat <- vapply(seq_len(nrow(refs)), function(i) classify_habitat(refs[i, ]), "")

  meta_acc <- fread(F_META) %>% transmute(MAG_id, gtdb_closest)
  hab <- bact %>% filter(air_group != "Intermediate", gtdb_closest_ani >= 95) %>%
    left_join(meta_acc, by = "MAG_id") %>% left_join(refs, by = "gtdb_closest") %>%
    mutate(habitat = coalesce(habitat, "Unknown"))
  fwrite(hab %>% select(MAG_id, site, air_group, lfc_own, phylum, gtdb_classification,
                        gtdb_closest, gtdb_closest_ani, ref_organism, isolation_source, host,
                        env_broad, env_local, env_medium, metagenome_source, habitat),
         out("RQ3_closest_reference_habitat.tsv"), sep = "\t")

  hab_tab <- hab %>% count(air_group, habitat) %>% group_by(air_group) %>%
    mutate(n_group = sum(n), pct = 100 * n / n_group) %>% ungroup()
  cat("\n=== RQ3 habitat of closest reference (species-level matches) ===\n")
  print(hab_tab, n = Inf)
  fwrite(hab_tab, out("RQ3_habitat_by_group.tsv"), sep = "\t")

  ## Test: animal-associated vs other informative habitats (Unknown excluded)
  hab_inf <- hab %>% filter(habitat != "Unknown") %>%
    mutate(animal = habitat == "Animal-associated")
  rq3_test <- bind_rows(
    tibble(subset = "BB, DF, VL", data = list(hab_inf)),
    tibble(subset = "DF only",    data = list(hab_inf %>% filter(site == "DF"))),
    tibble(subset = "BB, DF, VL; Unknown counted as not animal",
           data = list(hab %>% mutate(animal = habitat == "Animal-associated")))) %>%
    rowwise() %>%
    mutate(n_enr = sum(data$air_group == "Air-enriched"),
           n_dep = sum(data$air_group == "Air-depleted"),
           pct_animal_enr = 100 * mean(data$animal[data$air_group == "Air-enriched"]),
           pct_animal_dep = 100 * mean(data$animal[data$air_group == "Air-depleted"]),
           fisher_OR = unname(fisher.test(table(data$air_group, data$animal))$estimate),
           fisher_p  = fisher.test(table(data$air_group, data$animal))$p.value) %>%
    ungroup() %>% select(-data)
  cat("\n=== RQ3 test: animal-associated reference, air-enriched vs depleted ===\n")
  print(rq3_test)
  fwrite(rq3_test, out("RQ3_habitat_test.tsv"), sep = "\t")

  hab_cols <- c("Animal-associated" = "#D55E00", "Engineered/waste" = "#CC79A7",
                "Food" = "#F0E442", "Environmental" = "#0072B2", "Unknown" = "grey85")
}


## ============================================================================
## SECTION 11E. RQ3  PHYLOGENETIC SIGNAL OF AIR ASSOCIATION
## ============================================================================
## Tree: the 525 bacterial MAGs, from the GTDB-Tk bac120 marker alignment
## (HQ and MQ runs combined; identical sequences for MAGs in both), built with
## FastTree 2.1.11:  FastTree -wag -gamma bac_msa_525.faa > bac120_525_fasttree.nwk
## The alignment is written below if the tree file is missing.
## Tests (assessable sites only):
##   (a) Pagel's lambda of the within-site log2 ratio, raw and after removing
##       site means (lambda ~1 = trait follows the tree; ~0 = no signal),
##       also for DF and for VL + BB separately
##   (b) clustering of air-enriched MAGs: mean pairwise patristic distance
##       among them vs random sets of the same size (permutation)
F_TREE <- "data/bac120_525_fasttree.nwk"
F_MSA  <- c("data/gtdbtk_bac120_msa_HQ.fasta.gz", "data/gtdbtk_bac120_msa_MQ.fasta.gz")
suppressPackageStartupMessages({ library(ape); library(phytools) })
if (!file.exists(F_TREE) && all(file.exists(F_MSA))) {
  read_msa <- function(f) { x <- readLines(gzfile(f)); h <- grep("^>", x)
    setNames(vapply(seq_along(h), function(i) paste(x[(h[i] + 1):(c(h[-1], length(x) + 1)[i] - 1)], collapse = ""), ""),
             sub("^>(\\S+).*", "\\1", x[h])) }
  msa <- c(read_msa(F_MSA[2]), read_msa(F_MSA[1])); msa <- msa[!duplicated(names(msa), fromLast = TRUE)]
  ids <- bact_all$MAG_id; stopifnot(all(ids %in% names(msa)))
  writeLines(paste0(">", ids, "\n", msa[ids]), "bac_msa_525.faa")
  cat("\nTree file missing. Alignment written to bac_msa_525.faa; build the tree with:\n",
      "  FastTree -wag -gamma bac_msa_525.faa >", F_TREE, "\n")
}
if (file.exists(F_TREE)) {
  tr <- midpoint.root(read.tree(F_TREE))
  stopifnot(all(bact_all$MAG_id %in% tr$tip.label))
  tr_a <- keep.tip(tr, bact$MAG_id)

  lfc_raw <- setNames(bact$lfc_own, bact$MAG_id)
  lfc_res <- setNames(resid(lm(lfc_own ~ site, data = bact)), bact$MAG_id)
  lam_raw <- phylosig(tr_a, lfc_raw[tr_a$tip.label], method = "lambda", test = TRUE)
  lam_res <- phylosig(tr_a, lfc_res[tr_a$tip.label], method = "lambda", test = TRUE)

  D <- cophenetic(tr_a)
  enr <- bact$MAG_id[bact$air_group == "Air-enriched"]
  mpd <- function(x) mean(D[x, x][upper.tri(D[x, x])])
  obs_mpd  <- mpd(enr)
  null_mpd <- replicate(999, mpd(sample(tr_a$tip.label, length(enr))))
  ## same test within DF only (removes site from the null)
  df_ids <- bact$MAG_id[bact$site == "DF"]; enr_df <- intersect(enr, df_ids)
  obs_mpd_df  <- mpd(enr_df)
  null_mpd_df <- replicate(999, mpd(sample(df_ids, length(enr_df))))

  phylo_tbl <- tibble(
    test = c("Pagel lambda, log2 ratio", "Pagel lambda, log2 ratio minus site mean",
             "MPD air-enriched vs random (BB, DF, VL)", "MPD air-enriched vs random (DF only)"),
    n = c(length(lfc_raw), length(lfc_res), length(enr), length(enr_df)),
    statistic = c(lam_raw$lambda, lam_res$lambda, obs_mpd, obs_mpd_df),
    null_mean = c(NA, NA, mean(null_mpd), mean(null_mpd_df)),
    p = c(lam_raw$P, lam_res$P, (sum(null_mpd <= obs_mpd) + 1) / 1000,
          (sum(null_mpd_df <= obs_mpd_df) + 1) / 1000))
  ## Lambda by site subset (site means removed), so the signal does not rest on DF
  lam_sub <- bind_rows(lapply(list("DF", c("VL", "BB")), function(ss) {
    d  <- bact %>% filter(site %in% ss)
    x  <- setNames(d$lfc_own - ave(d$lfc_own, d$site), d$MAG_id)
    tt <- keep.tip(tr, d$MAG_id)
    l  <- phylosig(tt, x[tt$tip.label], method = "lambda", test = TRUE)
    tibble(test = paste0("Pagel lambda, log2 ratio minus site mean (", paste(ss, collapse = " + "), ")"),
           n = nrow(d), statistic = l$lambda, null_mean = NA_real_, p = l$P)
  }))
  phylo_tbl <- bind_rows(phylo_tbl, lam_sub)
  cat("\n=== RQ3 phylogenetic signal ===\n"); print(phylo_tbl)
  fwrite(phylo_tbl, out("RQ3_phylogenetic_signal.tsv"), sep = "\t")

  ## Fig. 4 (left): circular tree of the 525 bacterial MAGs in the style of
  ## iTOL colour ranges: black branches over pastel phylum sectors, an outer
  ## ring with each MAG's log2 air ratio (MK and RM MAGs: no segment) and
  ## points marking air-enriched MAGs. Legends sit in the corners.
  ## Fig. 4 (right): habitat of the closest species-level reference genome.
  ntip <- length(tr$tip.label)
  tip_phy <- bact_all$phylum[match(tr$tip.label, bact_all$MAG_id)]
  tip_phy <- ifelse(tip_phy %in% names(PHY_COLS), tip_phy, "Other")
  tip_grp <- bact_all$air_group[match(tr$tip.label, bact_all$MAG_id)]
  tip_lfc <- bact_all$lfc_own[match(tr$tip.label, bact_all$MAG_id)]
  tip_ok  <- bact_all$assessable[match(tr$tip.label, bact_all$MAG_id)]
  ## Site of origin of every MAG (outer ring). Colours differ from the phylum
  ## sectors and from the log2 ratio ring.
  tip_site  <- bact_all$site[match(tr$tip.label, bact_all$MAG_id)]
  SITE_COLS <- c(DF = "#332288", VL = "#AA4499", BB = "#44AA99", MK = "#DDCC77", RM = "#BBBBBB")
  SITE_NAMES <- c(DF = "Dairy Farm", VL = "Vancouver Landfill", BB = "Burns Bog", MK = "Minnekhada", RM = "Richmond Marsh")
  LFC_MAX  <- 4
  ring_pal <- colorRampPalette(c(COL_DEP, "white", COL_ENR))(101)
  ring_col <- ifelse(tip_ok, ring_pal[round((pmax(-LFC_MAX, pmin(LFC_MAX, tip_lfc)) + LFC_MAX) /
                                              (2 * LFC_MAX) * 100) + 1], NA)

  ## Figure 3 (tree and reference habitat) is drawn in SECTION 14.
}


## ============================================================================
## SECTION 11F. RQ4  POPULATION GENOMICS OF AIRBORNE VS SOURCE POPULATIONS
## ============================================================================
## Dairy Farm only: the one pair with enough air coverage for population-level
## analysis. inStrain v1.12.0 profiled each DF sample against the 233 DF
## genomes (--pairing_filter all_reads, because minimap2 flagged almost all
## reads unpaired), then compared samples pairwise.
##
## Two questions, each with its own confound control:
##   (a) Are airborne populations less genetically diverse than their source
##       populations (an aerosolisation bottleneck)?
##       Confound: nucleotide diversity rises with coverage, and air coverage
##       is lower. Controlled by rarefying both samples to the same depth
##       (--rarefied_coverage) and by restricting to coverage-matched genomes.
##   (b) Are airborne populations genetically distinct from source populations?
##       Measured as popANI over positions covered in both samples.
##       Control: the soil-vs-soil comparison gives the normal difference
##       between two samples of the SAME habitat.
##       Confound: popANI tracks the fraction of genome compared; handled by
##       restricting to pairs with a matched compared fraction.
DIR_IS      <- "data/instrain_DF"             # folder holding the inStrain tables
IS_SAMPLES  <- c(air = "A_DF1", soil1 = "S_DF1", soil2 = "S_DF2")
IS_RAR      <- c(5, 10)                       # rarefaction depths rerun
MIN_COV_IS  <- 5                              # min coverage per sample
MIN_BREADTH <- 0.5                            # min breadth_minCov per sample
MIN_COMPARED<- 0.5                            # min percent_compared for popANI

read_gi <- function(f) if (file.exists(f)) fread(f) else NULL

## ---- (a) nucleotide diversity, air vs soil --------------------------------
nd_compare <- function(subdir, col, min_cov = MIN_COV_IS) {
  gi <- lapply(IS_SAMPLES, function(s)
    read_gi(file.path(DIR_IS, subdir, sprintf("%s_genome_info.tsv", s))))
  if (any(vapply(gi, is.null, TRUE))) return(NULL)
  keep <- lapply(gi, function(x)
    x$genome[x$coverage >= min_cov & x$breadth_minCov >= MIN_BREADTH])
  ok <- Reduce(intersect, keep[c("air", "soil1")])        # air vs soil1
  if (length(ok) < 5) return(NULL)
  d <- tibble(genome = ok,
              air  = gi$air[[col]][match(ok, gi$air$genome)],
              soil = gi$soil1[[col]][match(ok, gi$soil1$genome)],
              air_cov  = gi$air$coverage[match(ok, gi$air$genome)],
              soil_cov = gi$soil1$coverage[match(ok, gi$soil1$genome)]) %>%
    mutate(log2_cov_ratio = log2(air_cov / soil_cov), delta = air - soil)
  d
}

nd_test <- function(d, label) {
  if (is.null(d) || nrow(d) < 5) return(tibble())
  m <- d %>% filter(abs(log2_cov_ratio) < 0.5)            # coverage-matched
  tibble(analysis = label, n = nrow(d),
         median_air = median(d$air), median_soil = median(d$soil),
         n_air_lower = sum(d$air < d$soil),
         p_all = suppressWarnings(wilcox.test(d$air, d$soil, paired = TRUE)$p.value),
         rho_cov_confound = suppressWarnings(cor(d$log2_cov_ratio, d$delta, method = "spearman")),
         n_cov_matched = nrow(m),
         p_cov_matched = if (nrow(m) >= 5)
           suppressWarnings(wilcox.test(m$air, m$soil, paired = TRUE)$p.value) else NA_real_)
}

nd_raw <- nd_compare(".", "nucl_diversity")
nd_tbl <- bind_rows(
  nd_test(nd_raw, "raw nucleotide diversity (default profile)"),
  nd_test(nd_compare(".", "nucl_diversity_rarefied"), "rarefied to 50x (default)"),
  bind_rows(lapply(IS_RAR, function(r)
    bind_rows(
      nd_test(nd_compare(sprintf("rar%d", r), "nucl_diversity_rarefied"),
              sprintf("rarefied to %dx, genomes >=%dx", r, MIN_COV_IS)),
      nd_test(nd_compare(sprintf("rar%d", r), "nucl_diversity_rarefied", min_cov = 2 * r),
              sprintf("rarefied to %dx, genomes >=%dx in both", r, 2 * r))))))
if (nrow(nd_tbl)) {
  cat("\n=== RQ4a: nucleotide diversity, airborne vs source populations (DF) ===\n")
  print(nd_tbl, width = Inf)
  fwrite(nd_tbl, out("RQ4_nucleotide_diversity_tests.tsv"), sep = "\t")
}

## ---- (b) popANI, with the soil-vs-soil control ----------------------------
F_CMP <- file.path(DIR_IS, "compare_genomeWide_compare.tsv")
popani <- NULL
if (file.exists(F_CMP)) {
  cmp <- fread(F_CMP) %>%
    mutate(s1 = str_extract(name1, "^[A-Z]_[A-Z]{2}[0-9]"),
           s2 = str_extract(name2, "^[A-Z]_[A-Z]{2}[0-9]"),
           pair = paste(s1, s2, sep = "_"),
           type = ifelse(str_detect(s1, "^A_") | str_detect(s2, "^A_"),
                         "Air vs soil", "Soil vs soil"))
  key_air  <- paste(IS_SAMPLES[["air"]],   IS_SAMPLES[["soil1"]], sep = "_")
  key_ctrl <- paste(IS_SAMPLES[["soil1"]], IS_SAMPLES[["soil2"]], sep = "_")
  wide <- cmp %>% filter(pair %in% c(key_air, key_ctrl)) %>%
    select(genome, pair, popANI, percent_compared) %>%
    pivot_wider(names_from = pair, values_from = c(popANI, percent_compared))
  pc_a <- paste0("percent_compared_", key_air); pc_c <- paste0("percent_compared_", key_ctrl)
  pa_a <- paste0("popANI_", key_air);           pa_c <- paste0("popANI_", key_ctrl)
  popani <- wide %>%
    filter(.data[[pc_a]] >= MIN_COMPARED, .data[[pc_c]] >= MIN_COMPARED) %>%
    transmute(genome, air_soil = .data[[pa_a]], soil_soil = .data[[pa_c]],
              pc_air_soil = .data[[pc_a]], pc_soil_soil = .data[[pc_c]],
              delta = air_soil - soil_soil, delta_pc = pc_air_soil - pc_soil_soil)
  matched <- popani %>% filter(abs(delta_pc) < 0.1)
  popani_tbl <- tibble(
    n = nrow(popani),
    median_air_soil = median(popani$air_soil), median_soil_soil = median(popani$soil_soil),
    n_air_soil_lower = sum(popani$air_soil < popani$soil_soil),
    p_all = suppressWarnings(wilcox.test(popani$air_soil, popani$soil_soil, paired = TRUE)$p.value),
    rho_compared_confound = cor(popani$delta_pc, popani$delta, method = "spearman"),
    n_compared_matched = nrow(matched),
    p_compared_matched = if (nrow(matched) >= 5)
      suppressWarnings(wilcox.test(matched$air_soil, matched$soil_soil, paired = TRUE)$p.value) else NA_real_,
    same_pop_air_soil = sum(popani$air_soil >= 0.99999),
    same_pop_soil_soil = sum(popani$soil_soil >= 0.99999))
  cat("\n=== RQ4b: popANI, airborne vs source, with soil-vs-soil control (DF) ===\n")
  print(popani_tbl, width = Inf)
  fwrite(popani_tbl, out("RQ4_popANI_tests.tsv"), sep = "\t")
  fwrite(popani,     out("RQ4_popANI_per_genome.tsv"), sep = "\t")
}

## ---- Population genomics figure -------------------------------------------------------------
## Both panels are paired, one point per genome, compared against the 1:1 line:
##   left  : nucleotide diversity in air vs soil (strictest depth match)
##   right : divergence between air and soil populations vs between the two
##           soil populations (within-habitat baseline)
## Points are coloured by air association class, as in Figure 1.
grp_cols5 <- c("Air-enriched" = COL_ENR, "Intermediate" = COL_INT, "Air-depleted" = COL_DEP)
add_grp <- function(d) d %>%
  mutate(MAG_id = sub("\\.fa(sta)?$", "", genome)) %>%
  left_join(bact %>% select(MAG_id, air_group), by = "MAG_id") %>%
  mutate(air_group = factor(air_group, levels = names(grp_cols5)))
if (!is.null(nd_raw) || !is.null(popani)) {
  if (!is.null(nd_raw)) {
    ## strictest depth-matched comparison: rarefied to the largest depth in
    ## IS_RAR, genomes with at least twice that coverage in both samples.
    ## All other comparisons are in RQ4_nucleotide_diversity_tests.tsv.
    r_max <- max(IS_RAR)
    best <- nd_compare(sprintf("rar%d", r_max), "nucl_diversity_rarefied", min_cov = 2 * r_max)
    use  <- add_grp(if (!is.null(best)) best else nd_raw)
  }
  if (!is.null(popani)) {
    ## divergence = 1 - popANI per 10 kb (popANI substitutions per 10 kb);
    ## pseudo-log axes so identical populations (0) stay on the plot
    pd <- add_grp(popani) %>%
      mutate(div_air = (1 - air_soil) * 1e4, div_soil = (1 - soil_soil) * 1e4)
  }
  ## The population genomics figure is drawn in SECTION 14.
}


## ============================================================================
## SECTION 11G. READ RECRUITMENT, SAMPLE COMPOSITION AND FIELD CONTROLS
## ============================================================================
## (a) Per-sample table: reads, % recruited to the 532 MAGs, and kraken2
##     composition (from the companion read-based analysis).
## (b) Field controls: collection fluid placed in the sampler and left open at
##     the site for the same duration without running the pump (passive
##     deposition plus handling). Libraries were obtained at DF and RM only.
##     Controls were mapped with the same minimap2 settings; reads per contig
##     come from samtools idxstats, summed per genome.
## Sample naming: the VL air library is labelled AC_VL2 in the read-based
## pipeline and A_VL2 here; it is the VL air sample, not a control.
F_IDX   <- "data/controls/genome_mapped_reads_17samples.tsv"
DIR_KR  <- "data/kraken_reports"            # gzipped Kraken2 reports, one per library
CONTROLS <- c("AC_DF2", "AC_RM2")
KR_NAME  <- c(A_VL2 = "AC_VL2")                 # kraken file name differences

read_flag_primary <- function(f) {
  x <- readLines(f)
  c(primary = as.numeric(sub(" .*", "", grep(" primary$", x, value = TRUE)[1])),
    mapped  = as.numeric(sub(" .*", "", grep(" primary mapped", x, value = TRUE)[1])))
}

if (file.exists(F_IDX)) {
  idx <- fread(F_IDX, header = FALSE,
               col.names = c("genome", "sample", "mapped_reads", "genome_length")) %>%
    filter(genome != "genome") %>%
    mutate(across(c(mapped_reads, genome_length), as.numeric))

  ctrl_depth <- bind_rows(lapply(CONTROLS, function(cs) {
    f <- file.path("data/controls", paste0(cs, ".flagstat.txt"))
    v <- read_flag_primary(f); tibble(sample = cs, primary = v[["primary"]], primary_mapped = v[["mapped"]])
  }))
  depth <- bind_rows(reads %>% select(sample, primary, primary_mapped), ctrl_depth)

  ## ---- (a) per-sample recruitment and composition --------------------------
  kr_one <- function(smp) {
    fn <- if (smp %in% names(KR_NAME)) KR_NAME[[smp]] else smp
    f <- file.path(DIR_KR, paste0(fn, ".kreport.gz"))
    if (!file.exists(f)) return(NULL)
    ## Read the gzipped report through a base-R connection. fread() can take a
    ## .gz path directly only if the optional R.utils package is installed, and
    ## this keeps the dependency list unchanged.
    k <- fread(text = readLines(gzfile(f, "rt")),
               header = FALSE, sep = "\t", quote = "",
               col.names = c("pct", "clade", "taxon", "rank", "taxid", "name")) %>%
      mutate(name = trimws(name))
    tot <- sum(k$clade[k$name %in% c("unclassified", "root")])
    g <- function(n) { v <- k$clade[k$name == n]; if (length(v)) 100 * v[1] / tot else 0 }
    tibble(sample = smp, kraken_pairs = tot, pct_unclassified = g("unclassified"),
           pct_bacteria = g("Bacteria"), pct_archaea = g("Archaea"), pct_fungi = g("Fungi"),
           pct_human = g("Homo sapiens"), pct_viruses = g("Viruses"))
  }
  comp <- bind_rows(lapply(depth$sample, kr_one))
  if (nrow(comp) == 0) {
    warning("No Kraken2 reports found in ", DIR_KR,
            "; the composition columns of SuppTable_read_recruitment_and_composition ",
            "will be NA.", call. = FALSE)
    comp <- tibble(sample = character(), kraken_pairs = numeric(),
                   pct_unclassified = numeric(), pct_bacteria = numeric(),
                   pct_archaea = numeric(), pct_fungi = numeric(),
                   pct_human = numeric(), pct_viruses = numeric())
  }
  recruit <- depth %>%
    mutate(type = case_when(sample %in% CONTROLS ~ "Field control",
                            str_detect(sample, "^A_") ~ "Air",
                            str_detect(sample, "^S_") ~ "Soil", TRUE ~ "Water"),
           site = substr(sub("^[A-Z]+_", "", sample), 1, 2),
           pct_mapped_to_MAGs = 100 * primary_mapped / primary,
           assessable_air = ifelse(type == "Air", pct_mapped_to_MAGs >= MIN_AIR_MAPPED_PCT, NA)) %>%
    left_join(comp, by = "sample") %>%
    mutate(pct_bacterial_reads_recruited = ifelse(pct_bacteria > 0,
                                                  pmin(100, 100 * pct_mapped_to_MAGs / pct_bacteria), NA)) %>%
    arrange(factor(type, levels = c("Air", "Field control", "Soil", "Water")), site)
  cat("\n=== Read recruitment and composition per sample ===\n")
  ## as.data.frame() so this prints through base R. recruit is a data.table,
  ## and print.data.table treats `n` as an ambiguous partial match in recent
  ## data.table versions.
  print(as.data.frame(recruit %>%
    select(sample, type, primary, pct_mapped_to_MAGs, pct_bacteria,
           pct_fungi, pct_human, pct_unclassified) %>%
    mutate(across(where(is.double), ~ round(.x, 2)))))
  fwrite(recruit, out("SuppTable_read_recruitment_and_composition.tsv"), sep = "\t")

  ## ---- (b) field controls vs air ------------------------------------------
  rpkm <- idx %>% left_join(depth %>% select(sample, primary), by = "sample") %>%
    mutate(rpkm = mapped_reads / (genome_length / 1e3) / (primary / 1e6)) %>%
    select(genome, sample, mapped_reads, rpkm)
  ctrl_pairs <- c(AC_DF2 = "A_DF1", AC_RM2 = "A_RM1")

  ctrl_top <- bind_rows(lapply(CONTROLS, function(cs) {
    rpkm %>% filter(sample == cs) %>% mutate(share_pct = 100 * mapped_reads / sum(mapped_reads)) %>%
      slice_max(mapped_reads, n = 15) %>%
      left_join(mags %>% select(genome = MAG_id, site, domain, gtdb_classification), by = "genome")
  }))
  fwrite(ctrl_top, out("Controls_top_genomes.tsv"), sep = "\t")

  ctrl_sim <- bind_rows(lapply(CONTROLS, function(cs) {
    w <- rpkm %>% select(genome, sample, rpkm) %>% pivot_wider(names_from = sample, values_from = rpkm)
    others <- setdiff(names(w), c("genome", CONTROLS))
    tibble(control = cs, sample = others,
           spearman_rho = vapply(others, function(o) cor(w[[cs]], w[[o]], method = "spearman"), 0))
  }))
  fwrite(ctrl_sim, out("Controls_profile_similarity.tsv"), sep = "\t")

  enr_df <- bact %>% filter(air_group == "Air-enriched", site == "DF") %>% pull(MAG_id)
  ctrl_cmp <- rpkm %>% filter(sample %in% c("A_DF1", "AC_DF2")) %>%
    select(genome, sample, rpkm) %>% pivot_wider(names_from = sample, values_from = rpkm) %>%
    mutate(air_enriched = genome %in% enr_df,
           in_bact = genome %in% bact_all$MAG_id,
           air_over_control = A_DF1 / AC_DF2)
  ctrl_sum <- ctrl_cmp %>% filter(air_enriched) %>%
    summarise(n = n(), median_ratio = median(air_over_control, na.rm = TRUE),
              min_ratio = min(air_over_control, na.rm = TRUE),
              n_zero_in_control = sum(AC_DF2 == 0))
  cat("\n=== DF air-enriched bacterial MAGs: active air sample vs passive field control ===\n")
  print(ctrl_sum)
  fwrite(ctrl_cmp, out("Controls_DF_air_vs_control.tsv"), sep = "\t")
  fwrite(ctrl_sum, out("Controls_DF_air_vs_control_summary.tsv"), sep = "\t")

  s1_cols <- c("Air-enriched" = COL_ENR, "Intermediate" = COL_INT, "Air-depleted" = COL_DEP)
  s1_df <- ctrl_cmp %>% filter(in_bact, str_detect(genome, "^DF\\.")) %>%
    left_join(bact %>% select(MAG_id, air_group), by = c("genome" = "MAG_id")) %>%
    mutate(air_group = factor(air_group, levels = names(s1_cols)),
           x = AC_DF2 + 1e-3, y = A_DF1 + 1e-3) %>%
    arrange(air_group == "Air-enriched")
  ## Panel B: the same comparison as shares of MAG-mapped reads (composition),
  ## which removes the difference in how many reads map to any MAG.
  ## Panel C: share in the DF aerosol vs the median share in the other four
  ## aerosol metagenomes (site specificity).
  share <- idx %>% group_by(sample) %>% mutate(ppm = 1e6 * mapped_reads / sum(mapped_reads)) %>% ungroup() %>%
    select(genome, sample, ppm) %>% pivot_wider(names_from = sample, values_from = ppm)
  other_air_s1 <- setdiff(intersect(AIR_COLS, names(share)), "A_DF1")
  s1b_df <- share %>% filter(genome %in% s1_df$genome) %>%
    mutate(other_air = apply(across(all_of(other_air_s1)), 1, median)) %>%
    left_join(bact %>% select(MAG_id, air_group), by = c("genome" = "MAG_id")) %>%
    mutate(air_group = factor(air_group, levels = names(s1_cols))) %>%
    arrange(air_group == "Air-enriched")
  ## Supplementary Figure S1 is drawn in SECTION 14.
}


## ============================================================================
## SECTION 12. SUPPLEMENTARY FIGURE S2  Genome novelty (closest-reference ANI, GTDB-Tk)
## ============================================================================
## Missing ANI = no reference genome close enough for GTDB-Tk to report one.
## The CDF uses the full group size as denominator, so MAGs without an ANI
## value are not silently dropped.
ANI_SPECIES <- 95
nov <- bact %>%
  filter(air_group != "Intermediate") %>%
  mutate(air_group = factor(air_group, levels = c("Air-enriched", "Air-depleted")))

nov_summary <- nov %>% group_by(air_group) %>%
  summarise(n = n(),
            n_missing_ANI = sum(is.na(gtdb_closest_ani)),
            pct_missing   = 100 * n_missing_ANI / n,
            n_with_ANI    = sum(!is.na(gtdb_closest_ani)),
            n_below_95    = sum(gtdb_closest_ani < ANI_SPECIES, na.rm = TRUE),
            pct_below_95_of_assigned = ifelse(n_with_ANI > 0, 100 * n_below_95 / n_with_ANI, NA_real_),
            .groups = "drop")
cat("\n=== Genome novelty ===\n"); print(nov_summary)
fwrite(nov_summary, out("FigS2_genome_novelty_summary.tsv"), sep = "\t")

## One stacked bar per group: share of MAGs whose closest GTDB reference is
## the same species (ANI >= 95%), a related species (ANI < 95%), or not
## reported (no reference close enough for GTDB-Tk to report an ANI).
nov_cls <- c("Same species (ANI of 95% or more)" = "#08519C",
             "Related species (ANI < 95%)" = "#9ECAE1",
             "No reported ANI" = "white")
nov_bar <- nov %>%
  mutate(cls = case_when(is.na(gtdb_closest_ani) ~ "No reported ANI",
                         gtdb_closest_ani >= ANI_SPECIES ~ "Same species (ANI of 95% or more)",
                         TRUE ~ "Related species (ANI < 95%)"),
         cls = factor(cls, levels = rev(names(nov_cls)))) %>%
  count(air_group, cls) %>% group_by(air_group) %>%
  mutate(N = sum(n), pct = 100 * n / N) %>% ungroup() %>%
  mutate(xlab = factor(sprintf("%s\n(n = %d)", air_group, N),
                       levels = unique(sprintf("%s\n(n = %d)", air_group, N)[order(air_group)])))
fwrite(nov_bar, out("FigS2_genome_novelty_classes.tsv"), sep = "\t")
## Supplementary Figure S2 is drawn in SECTION 14.


## ============================================================================
## SECTION 13. ROBUSTNESS CHECKS
## ============================================================================
## Added December 2026 after internal review. None of these replaces a primary
## analysis; each asks whether a result depends on one analytical choice.
##   13.1 Trait models without the phylum term (what lineage alone produces)
##   13.2 Finer control of relatedness: family random effect, within-phylum
##        models with site, and a phylogenetic logistic model on the tree
##   13.3 Reference habitat split into human and non-human animal hosts;
##        table of the air-enriched MAGs
##   13.4 MAGs carrying the glutamate decarboxylase system
##   13.4b Sporulation markers among Bacillota MAGs
##   13.4c Dairy Farm MAGs of a cattle rumen species, by class
##   13.5 Alternative definitions of air association (mapped-read
##        normalisation, site-centred ratio, detection filter)
##   13.6 Detectable effect restated for genes that are not near-universal
##   13.7 Field control and site specificity as shares of MAG-mapped reads

## ---- 13.1 Category models without phylum: fitted in Section 11B (rb_site, rb_nophy) ----

## ---- 13.2 Finer control of relatedness -------------------------------------
mm_dat <- mm_dat %>%
  mutate(family = str_remove(str_extract(gtdb_classification, "f__[^;]*"), "^f__"),
         family = factor(ifelse(is.na(family) | family == "", paste0("unclassified_", phylum), family)))
rb_family <- cat_counts %>% inner_join(mm_dat %>% filter(!is.na(grp)), by = "MAG_id") %>%
  group_by(Trait_Category) %>%
  group_modify(function(x, k)
    fit_one(x, cbind(k, m - k) ~ grp + z_logKO + z_compl + site + (1 | phylum) + (1 | family), "grpAir-enriched")) %>%
  ungroup() %>% mutate(model = "primary + family random effect", padj = p.adjust(p, "BH")) %>% add_or()

## within-phylum models with site added (the primary within-phylum models omit it)
rb_within_site <- bind_rows(lapply(WITHIN_PHY, function(ph) {
  d <- mm_dat %>% filter(phylum == ph, !is.na(grp))
  cat_counts %>% inner_join(d, by = "MAG_id") %>% group_by(Trait_Category) %>%
    group_modify(function(x, k) {
      fit <- tryCatch(suppressWarnings(glm(cbind(k, m - k) ~ grp + z_logKO + z_compl + site,
                                           family = binomial, data = x)), error = function(e) NULL)
      if (is.null(fit)) return(tibble(est = NA_real_, se = NA_real_, p = NA_real_))
      co <- summary(fit)$coefficients["grpAir-enriched", ]
      tibble(est = co["Estimate"], se = co["Std. Error"], p = co["Pr(>|z|)"])
    }) %>% ungroup() %>%
    mutate(model = paste0("within ", ph, ", with site"), padj = p.adjust(p, "BH"))
})) %>% add_or()

## Phylogenetic logistic model on the tree (Ives and Helmus 2011; ape::binaryPGLMM).
## Response: air-enriched (1) vs air-depleted (0). Predictor: share of the
## category's marker genes present. The phylogenetic covariance replaces the
## phylum term, so relatedness is modelled at every depth of the tree.
rb_pglmm <- NULL
if (exists("tr")) {
  pg_dat <- mm_dat %>% filter(!is.na(grp)) %>% mutate(enr = as.integer(grp == "Air-enriched"))
  tr_p <- keep.tip(tr, pg_dat$MAG_id)
  rb_pglmm <- cat_counts %>% inner_join(pg_dat, by = "MAG_id") %>%
    mutate(share = k / m) %>% group_by(Trait_Category) %>%
    group_modify(function(x, k) {
      x <- as.data.frame(x); rownames(x) <- x$MAG_id; x <- x[tr_p$tip.label, ]
      x$z_share <- as.numeric(scale(x$share))
      if (!is.finite(sd(x$share)) || sd(x$share) == 0) return(tibble(est = NA_real_, se = NA_real_, p = NA_real_, s2 = NA_real_))
      fit <- tryCatch(suppressWarnings(binaryPGLMM(enr ~ z_share + z_logKO + z_compl + site, data = x, phy = tr_p)),
                      error = function(e) NULL)
      if (is.null(fit)) return(tibble(est = NA_real_, se = NA_real_, p = NA_real_, s2 = NA_real_))
      i <- which(rownames(fit$B) == "z_share")
      tibble(est = fit$B[i, 1], se = fit$B.se[i, 1], p = fit$B.pvalue[i, 1], s2 = fit$s2)
    }) %>% ungroup() %>%
    mutate(model = "phylogenetic logistic model (enriched ~ marker share, per SD)", padj = p.adjust(p, "BH")) %>% add_or()
}
rb_models <- bind_rows(rb_site, rb_nophy, rb_full, rb_family, rb_within_site, rb_pglmm) %>%
  select(model, Trait_Category, OR, OR_lo, OR_hi, p, padj, any_of(c("warn", "s2")))
cat("\n=== 13.1-13.2 Category odds ratios under each model ===\n")
print(rb_models %>% mutate(across(c(OR, OR_lo, OR_hi), ~ round(.x, 2)), p = signif(p, 2), padj = signif(padj, 2)) %>%
        select(model, Trait_Category, OR, OR_lo, OR_hi, p, padj) %>% as.data.frame())
fwrite(rb_models, out("Robust_category_models.tsv"), sep = "\t")

## ---- 13.3 Reference habitat: human vs non-human animal hosts ---------------
if (exists("hab")) {
  kw_human <- "homo sapiens|\\bhuman\\b|\\bpatient\\b"
  kw_livestock <- "bos taurus|bovine|cattle|\\bcow\\b|\\box\\b|buffalo|sus scrofa|\\bpig\\b|swine|equus|horse|sheep|goat|ruminant|rumen|chicken|poultry"
  hab <- hab %>% mutate(
    host_txt = tolower(paste(coalesce(host, ""), coalesce(isolation_source, ""))),
    habitat_detail = case_when(
      habitat != "Animal-associated" ~ habitat,
      grepl(kw_human, host_txt, perl = TRUE) ~ "Animal: human",
      grepl(kw_livestock, host_txt, perl = TRUE) ~ "Animal: livestock",
      TRUE ~ "Animal: other or unspecified"))
  hab_detail <- hab %>% count(air_group, habitat_detail) %>% arrange(air_group, desc(n))
  cat("\n=== 13.3 Reference habitat, animal hosts split ===\n"); print(as.data.frame(hab_detail))
  fwrite(hab_detail, out("Robust_habitat_detail.tsv"), sep = "\t")
  ## Fisher tests on stricter definitions
  hab_inf2 <- hab %>% filter(habitat != "Unknown")
  ft <- function(d, flag, label) { t <- table(d$air_group, flag)
    f <- fisher.test(t); tibble(test = label, n_enr = sum(d$air_group == "Air-enriched"), n_dep = sum(d$air_group == "Air-depleted"),
      k_enr = sum(flag[d$air_group == "Air-enriched"]), k_dep = sum(flag[d$air_group == "Air-depleted"]),
      OR = unname(f$estimate), p = f$p.value) }
  noh <- hab_inf2 %>% filter(habitat_detail != "Animal: human")
  rb_hab_test <- bind_rows(
    ft(hab_inf2, hab_inf2$habitat == "Animal-associated", "animal-associated (primary)"),
    ft(noh, noh$habitat == "Animal-associated", "animal-associated, human-host references removed"),
    ft(hab_inf2, hab_inf2$habitat_detail == "Animal: livestock", "livestock host only"))
  cat("\n=== 13.3 Fisher tests ===\n"); print(as.data.frame(rb_hab_test))
  fwrite(rb_hab_test, out("Robust_habitat_tests.tsv"), sep = "\t")
}

## ---- 13.4 gad carriers and 13.3 table of air-enriched MAGs ------------------
gad <- pres %>% filter(Gene %in% c("gadA/gadB", "gadC")) %>%
  pivot_wider(id_cols = MAG_id, names_from = Gene, values_from = present) %>%
  rename(gadAB = `gadA/gadB`)
tax <- function(x, r) str_remove(str_extract(x, paste0(r, "__[^;]*")), paste0("^", r, "__"))
enr_tab <- bact %>% filter(air_group == "Air-enriched") %>%
  transmute(MAG_id, site, log2_ratio = round(lfc_own, 2), phylum,
            family = tax(gtdb_classification, "f"), genus = tax(gtdb_classification, "g"),
            species = tax(gtdb_classification, "s"), closest_ref_ANI = gtdb_closest_ani,
            genome_size_Mb = round(genome_size / 1e6, 2), completeness) %>%
  left_join(gad, by = "MAG_id")
if (exists("hab")) enr_tab <- enr_tab %>%
  left_join(hab %>% select(MAG_id, ref_organism, ref_host = host, ref_isolation_source = isolation_source,
                           ref_habitat = habitat_detail), by = "MAG_id")
gad_tab <- bact %>% filter(air_group != "Intermediate") %>% left_join(gad, by = "MAG_id") %>%
  filter(gadAB == 1 | gadC == 1) %>%
  transmute(MAG_id, site, air_group, log2_ratio = round(lfc_own, 2), phylum,
            family = tax(gtdb_classification, "f"), genus = tax(gtdb_classification, "g"), gadAB, gadC)
if (exists("hab")) gad_tab <- gad_tab %>% left_join(hab %>% select(MAG_id, ref_habitat = habitat_detail, ref_host = host), by = "MAG_id")
cat("\n=== 13.4 MAGs carrying gadA/gadB or gadC, by group and phylum ===\n")
print(as.data.frame(gad_tab %>% count(air_group, phylum, gadAB, gadC)))
cat("\nAir-enriched gad carriers:\n"); print(as.data.frame(gad_tab %>% filter(air_group == "Air-enriched")))
fwrite(gad_tab, out("Robust_gad_carriers.tsv"), sep = "\t")

## ---- 13.4b Sporulation markers among Bacillota MAGs --------------------------
## How many Bacillota MAGs in each air association class carry at least one of
## the four sporulation marker genes, and how many of those MAGs are Bacilli.
spor <- pres %>% filter(Trait_Category == "Spore_Dormancy") %>%
  group_by(MAG_id) %>% summarise(n_spor_markers = sum(present), .groups = "drop")
spor_tab <- bact %>% filter(phylum == "Bacillota") %>% left_join(spor, by = "MAG_id") %>%
  transmute(MAG_id, site, air_group, class = tax(gtdb_classification, "c"),
            family = tax(gtdb_classification, "f"), genus = tax(gtdb_classification, "g"),
            n_spor_markers)
spor_sum <- spor_tab %>% group_by(air_group) %>%
  summarise(n_MAGs = n(), n_with_marker = sum(n_spor_markers > 0),
            n_Bacilli = sum(class %in% "Bacilli"),
            n_Bacilli_with_marker = sum(class %in% "Bacilli" & n_spor_markers > 0),
            .groups = "drop")
cat("\n=== 13.4b Sporulation markers among Bacillota MAGs ===\n"); print(as.data.frame(spor_sum))
fwrite(spor_tab, out("Robust_sporulation_in_Bacillota.tsv"), sep = "\t")
fwrite(spor_sum, out("Robust_sporulation_in_Bacillota_summary.tsv"), sep = "\t")

## ---- 13.4c Dairy Farm MAGs of a cattle rumen species, by air association class ----
## A MAG belongs to a rumen species when it has ANI >= 95% to one of the 4,941
## rumen genomes (hpc/rumen_comparison). Fisher's exact test compares air-enriched
## with air-depleted Dairy Farm MAGs.
if (file.exists(F_RUMEN_MAGS)) {
  rumen_ids <- fread(F_RUMEN_MAGS)$MAG
  rum <- bact %>% filter(site == "DF") %>% mutate(rumen_species = MAG_id %in% rumen_ids)
  rum_tab <- rum %>% group_by(air_group) %>%
    summarise(n_MAGs = n(), n_rumen_species = sum(rumen_species), .groups = "drop")
  rum_ed <- rum %>% filter(air_group != "Intermediate")
  rum_ft <- fisher.test(table(factor(rum_ed$air_group == "Air-enriched", levels = c(FALSE, TRUE)),
                              factor(rum_ed$rumen_species, levels = c(FALSE, TRUE))))
  rum_tab$fisher_p_enriched_vs_depleted <- rum_ft$p.value
  cat("\n=== 13.4c Dairy Farm MAGs of a rumen species, by air association class ===\n")
  print(as.data.frame(rum_tab))
  fwrite(rum_tab, out("Robust_rumen_species_by_class.tsv"), sep = "\t")
}

## ---- 13.5 Alternative definitions of air association ------------------------
## (a) coverage normalised to reads that mapped to the MAG set (removes the
##     difference in the bacterial or MAG-derived share of each library)
## (b) primary ratio centred on the site median
## (c) detection filter from mapped read counts (and inStrain breadth at DF)
mapped <- setNames(reads$primary_mapped, reads$sample)
cov_map <- as.data.frame(cov); for (s in SAMPLES) cov_map[[s]] <- cov_map[[s]] / mapped[[s]] * 1e8
alt <- bact %>% select(MAG_id, site, lfc_own, air_group)
a_m <- e_m <- numeric(nrow(alt))
for (i in seq_len(nrow(alt))) {
  r <- match(alt$MAG_id[i], cov_map$MAG_id); s <- alt$site[i]
  a <- SAMPLES[site_of_sample == s & SAMPLES %in% AIR_COLS]; e <- SAMPLES[site_of_sample == s & !SAMPLES %in% AIR_COLS]
  a_m[i] <- cov_map[r, a]; e_m[i] <- mean(unlist(cov_map[r, e]))
}
alt <- alt %>% mutate(lfc_mapped = log2((a_m + PSEUDO) / (e_m + PSEUDO)),
                      lfc_centred = lfc_own - ave(lfc_own, site, FUN = median))
if (file.exists("data/controls/genome_mapped_reads_17samples.tsv")) {
  ix <- fread("data/controls/genome_mapped_reads_17samples.tsv", header = FALSE,
              col.names = c("MAG_id", "sample", "n_reads", "length")) %>%
    filter(MAG_id != "genome") %>% mutate(n_reads = as.numeric(n_reads), length = as.numeric(length))
  ix <- ix %>% mutate(exp_breadth = 1 - exp(-n_reads * 150 / length))
  own_air_s <- setNames(sapply(alt$site, function(s) SAMPLES[site_of_sample == s & SAMPLES %in% AIR_COLS]), alt$MAG_id)
  ixa <- ix %>% filter(MAG_id %in% alt$MAG_id) %>% filter(sample == own_air_s[MAG_id]) %>%
    select(MAG_id, air_reads = n_reads, air_exp_breadth = exp_breadth)
  alt <- alt %>% left_join(ixa, by = "MAG_id")
}
if (file.exists("data/instrain_DF/A_DF1_genome_info.tsv")) {
  gi <- fread("data/instrain_DF/A_DF1_genome_info.tsv") %>%
    transmute(MAG_id = sub("\\.fa(sta)?$", "", genome), air_breadth_DF = breadth)
  alt <- alt %>% left_join(gi, by = "MAG_id")
}
cls <- function(x) ifelse(x >= LFC_CUT, "Air-enriched", ifelse(x <= -LFC_CUT, "Air-depleted", "Intermediate"))
alt <- alt %>% mutate(grp_mapped = cls(lfc_mapped), grp_centred = cls(lfc_centred))
fwrite(alt, out("Robust_alternative_ratios_per_MAG.tsv"), sep = "\t")

alt_summary <- function(col_lfc, col_grp, label) {
  d <- mm_dat %>% select(-grp) %>% left_join(alt %>% select(MAG_id, lfc_alt = all_of(col_lfc), g_alt = all_of(col_grp)), by = "MAG_id") %>%
    mutate(grp = factor(ifelse(g_alt == "Intermediate", NA, g_alt), levels = c("Air-depleted", "Air-enriched")))
  enr_ids <- d$MAG_id[which(d$grp == "Air-enriched")]
  cm <- add_or(mm_category(d, "group"))
  top <- cm %>% arrange(p) %>% slice(1)
  acid <- cm %>% filter(Trait_Category == "Acid_pH_Stress_Tolerance")
  gs  <- d %>% filter(!is.na(grp)) %>% mutate(y = log(genome_size))
  g0  <- coef(lm(y ~ grp + site, data = gs))["grpAir-enriched"]
  g1f <- suppressMessages(lmerTest::lmer(y ~ grp + site + (1 | phylum), data = gs))
  g1  <- summary(g1f)$coefficients["grpAir-enriched", ]
  lam <- NA_real_
  if (exists("tr")) { x <- setNames(d$lfc_alt - ave(d$lfc_alt, d$site), d$MAG_id); tt <- keep.tip(tr, d$MAG_id)
    lam <- phylosig(tt, x[tt$tip.label], method = "lambda")$lambda }
  tibble(definition = label, n_enriched = length(enr_ids), n_intermediate = sum(d$g_alt == "Intermediate"),
         n_depleted = sum(d$g_alt == "Air-depleted"),
         enriched_by_site = site_tab(d$site[d$MAG_id %in% enr_ids]),
         shared_with_primary = length(intersect(enr_ids, bact$MAG_id[bact$air_group == "Air-enriched"])),
         pct_Bacillota_Actinomycetota = round(100 * mean(d$phylum[d$MAG_id %in% enr_ids] %in% c("Bacillota", "Actinomycetota")), 1),
         lambda_site_centred = round(lam, 3),
         n_categories_BH05 = sum(cm$padj < 0.05, na.rm = TRUE),
         categories_BH05 = paste(sprintf("%s (OR %.2f)", cm$Trait_Category[which(cm$padj < 0.05)], cm$OR[which(cm$padj < 0.05)]), collapse = "; "),
         acid_OR = round(acid$OR, 2), acid_padj = signif(acid$padj, 2),
         genome_size_diff_site_pct = round(100 * (exp(g0) - 1), 1),
         genome_size_diff_site_phylum_pct = round(100 * (exp(g1["Estimate"]) - 1), 1),
         genome_size_p_site_phylum = signif(g1["Pr(>|t|)"], 2))
}
alt <- alt %>% mutate(grp_primary = air_group)
rb_alt <- bind_rows(alt_summary("lfc_own", "grp_primary", "primary: per total reads"),
                    alt_summary("lfc_mapped", "grp_mapped", "per MAG-mapped reads"),
                    alt_summary("lfc_centred", "grp_centred", "primary ratio centered on site median"))
cat("\n=== 13.5 Alternative definitions of air association ===\n"); print(as.data.frame(t(rb_alt)))
fwrite(rb_alt, out("Robust_alternative_ratios_summary.tsv"), sep = "\t")

## detection of the air-enriched MAGs in their own aerosol library, and the
## spread of ratios among MAGs detected in both air and source
det <- alt %>% filter(air_group == "Air-enriched") %>%
  summarise(n = n(), min_air_reads = min(air_reads), median_air_reads = median(air_reads),
            n_exp_breadth_ge50 = sum(air_exp_breadth >= 0.5), min_exp_breadth = min(air_exp_breadth),
            n_DF = sum(site == "DF"), DF_min_breadth = min(air_breadth_DF[site == "DF"], na.rm = TRUE),
            DF_n_breadth_ge50 = sum(air_breadth_DF[site == "DF"] >= 0.5, na.rm = TRUE))
both <- alt %>% filter(air_exp_breadth >= 0.1)
det2 <- tibble(n_all = nrow(alt), n_air_exp_breadth_ge10 = nrow(both),
               by_site = site_tab(both$site),
               lfc_q05 = quantile(both$lfc_own, 0.05), lfc_q95 = quantile(both$lfc_own, 0.95),
               span_log2 = quantile(both$lfc_own, 0.95) - quantile(both$lfc_own, 0.05),
               all_q05 = quantile(alt$lfc_own, 0.05), all_q95 = quantile(alt$lfc_own, 0.95),
               n_at_pseudocount_floor = sum(bact$own_air_norm < PSEUDO))
cat("\n=== 13.5 Detection of air-enriched MAGs in air ===\n"); print(as.data.frame(det)); print(as.data.frame(det2))
fwrite(bind_cols(det, det2), out("Robust_detection.tsv"), sep = "\t")

## ---- 13.6 Detectable effect, excluding near-universal genes ------------------
mde2 <- mde %>% mutate(diff_up = detectable_up - prev_dep,
                       class = case_when(prev_dep > 0.9 ~ "near-universal (>90%)", prev_dep < 0.1 ~ "rare (<10%)", TRUE ~ "10 to 90%")) %>%
  group_by(class) %>% summarise(n_genes = n(), min_pts = 100 * min(diff_up), median_pts = 100 * median(diff_up), max_pts = 100 * max(diff_up))
cat("\n=== 13.6 Smallest detectable increase in prevalence (percentage points) ===\n"); print(as.data.frame(mde2))
fwrite(mde2, out("Robust_detectable_effects_by_prevalence.tsv"), sep = "\t")
fwrite(enr_tab, out("SuppTable_air_enriched_MAGs.tsv"), sep = "\t")
cat("\n=== 13.3 Air-enriched MAGs ===\n"); print(as.data.frame(enr_tab %>% select(MAG_id, log2_ratio, phylum, genus, gadAB, gadC, any_of(c("ref_host", "ref_habitat")))))


## ---- 13.7 Field control and site specificity as shares of MAG-mapped reads ----
## The primary control comparison uses reads per kilobase per million total reads,
## which also reflects how few control reads map to any MAG. Here each MAG is
## expressed as a share (parts per million) of the reads that mapped to the MAG
## set in each library, so libraries are compared by composition.
if (exists("ix")) {
  ixs <- ix %>% group_by(sample) %>% mutate(ppm = 1e6 * n_reads / sum(n_reads)) %>% ungroup()
  enr_df_ids <- bact$MAG_id[bact$air_group == "Air-enriched" & bact$site == "DF"]
  wide <- ixs %>% filter(MAG_id %in% enr_df_ids) %>% select(MAG_id, sample, ppm) %>%
    pivot_wider(names_from = sample, values_from = ppm)
  other_air <- setdiff(intersect(AIR_COLS, names(wide)), "A_DF1")
  ctrl_share <- wide %>% transmute(MAG_id, A_DF1, AC_DF2, ratio_air_to_control = A_DF1 / AC_DF2,
                                   other_air_median = apply(across(all_of(other_air)), 1, median),
                                   ratio_air_to_other_air = A_DF1 / other_air_median)
  rb_ctrl <- tibble(n = nrow(ctrl_share),
                    median_ppm_DF_air = median(ctrl_share$A_DF1), median_ppm_DF_control = median(ctrl_share$AC_DF2),
                    median_ratio_air_to_control = median(ctrl_share$ratio_air_to_control),
                    n_higher_in_control = sum(ctrl_share$ratio_air_to_control < 1),
                    median_ppm_other_air = median(ctrl_share$other_air_median),
                    median_ratio_air_to_other_air = median(ctrl_share$ratio_air_to_other_air),
                    min_ratio_air_to_other_air = min(ctrl_share$ratio_air_to_other_air),
                    n_ratio_other_air_lt2 = sum(ctrl_share$ratio_air_to_other_air < 2))
  cat("\n=== 13.7 DF air-enriched MAGs as shares of MAG-mapped reads ===\n"); print(as.data.frame(rb_ctrl))
  print(as.data.frame(ctrl_share %>% arrange(ratio_air_to_other_air) %>% head(6)))
  fwrite(ctrl_share, out("Robust_control_shares_per_MAG.tsv"), sep = "\t")
  fwrite(rb_ctrl, out("Robust_control_shares_summary.tsv"), sep = "\t")
}


## ---- 13.8 Which term removes the trait differences, and Dairy Farm only ----
## Nested series for the category models: site only (rb_site); site + phylum;
## site + annotation depth + completeness (rb_nophy); all terms (rb_full).
## Then the full model refitted on Dairy Farm MAGs only (no site term). All
## Dairy Farm MAGs were detected in the aerosol metagenome, so this model is
## also the comparison restricted to MAGs detected in air.
rb_fit_glmm <- function(df, rhs, label) {
  cat_counts %>% inner_join(df %>% filter(!is.na(grp)), by = "MAG_id") %>%
    group_by(Trait_Category) %>%
    group_modify(function(x, k) fit_one(x, as.formula(paste("cbind(k, m - k) ~ grp", rhs)), "grpAir-enriched")) %>%
    ungroup() %>% mutate(model = label, padj = p.adjust(p, "BH")) %>% add_or()
}
rb_site_phy <- rb_fit_glmm(mm_dat, "+ site + (1 | phylum)", "site, phylum")
mm_df   <- mm_dat %>% filter(site == "DF")
n_dfo <- table(mm_df$grp)
rb_dfo <- rb_fit_glmm(mm_df, "+ z_logKO + z_compl + (1 | phylum)",
                      sprintf("full model, Dairy Farm only (%d vs %d)", n_dfo["Air-enriched"], n_dfo["Air-depleted"]))
rb_within_nosite <- within_phy %>% mutate(model = paste0("within ", phylum, ", without site")) 
rb_nested <- bind_rows(rb_site_phy, rb_dfo, rb_within_nosite) %>%
  select(model, Trait_Category, OR, OR_lo, OR_hi, p, padj, any_of("warn"))
cat("\n=== 13.8 Nested and restricted category models ===\n")
print(rb_nested %>% mutate(across(c(OR, OR_lo, OR_hi), ~ signif(.x, 3)), p = signif(p, 2), padj = signif(padj, 2)) %>% as.data.frame())
fwrite(rb_nested, out("Robust_category_models_nested.tsv"), sep = "\t")

## ---- 13.9 Checks on the estimation of the mixed and phylogenetic models ----
## (a) Likelihood-ratio test of the air group term in the full category model,
##     as a check on the Wald test. (b) For singular fits (random-effect variance
##     estimated at zero) the mixed model reduces to the fixed-effect model; the
##     Dairy Farm-only model is refitted without the random effect to show this.
## (c) The phylogenetic model is fitted by penalised quasi-likelihood, whose
##     p values are approximate. For the categories with an unadjusted p < 0.05,
##     data are simulated under the null (no effect of marker share, with the
##     fitted covariates and phylogenetic variance) and the model is refitted,
##     giving a simulation-based p value.
N_PGLMM_SIM <- 0     # optional: set to 199 to run the simulation (two fits per replicate; can take more than an hour)
rb_lrt <- cat_counts %>% inner_join(mm_dat %>% filter(!is.na(grp)), by = "MAG_id") %>%
  group_by(Trait_Category) %>%
  group_modify(function(x, k) {
    ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
    f1 <- tryCatch(suppressWarnings(suppressMessages(glmer(cbind(k, m - k) ~ grp + z_logKO + z_compl + site + (1 | phylum), data = x, family = binomial, control = ctrl))), error = function(e) NULL)
    f0 <- tryCatch(suppressWarnings(suppressMessages(glmer(cbind(k, m - k) ~ z_logKO + z_compl + site + (1 | phylum), data = x, family = binomial, control = ctrl))), error = function(e) NULL)
    if (is.null(f1) || is.null(f0)) return(tibble(chisq = NA_real_, p_lrt = NA_real_, p_wald = NA_real_, phylum_sd = NA_real_))
    a <- anova(f0, f1)
    tibble(chisq = a$Chisq[2], p_lrt = a$`Pr(>Chisq)`[2],
           p_wald = summary(f1)$coefficients["grpAir-enriched", "Pr(>|z|)"],
           phylum_sd = attr(VarCorr(f1)$phylum, "stddev")[[1]])
  }) %>% ungroup() %>% mutate(padj_lrt = p.adjust(p_lrt, "BH"), padj_wald = p.adjust(p_wald, "BH"))
cat("\n=== 13.9a Full model: likelihood-ratio vs Wald test of air group ===\n"); print(as.data.frame(rb_lrt %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))

rb_dfo_glm <- glm_category(mm_df, "+ z_logKO + z_compl", "Dairy Farm only, no random effect") %>%
  select(Trait_Category, OR_glm = OR, p_glm = p) %>%
  left_join(rb_dfo %>% select(Trait_Category, OR_glmm = OR, p_glmm = p, warn), by = "Trait_Category")
cat("\n=== 13.9b Dairy Farm only: mixed model vs fixed-effect model ===\n"); print(as.data.frame(rb_dfo_glm %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
fwrite(rb_lrt %>% left_join(rb_dfo_glm, by = "Trait_Category"), out("Robust_model_checks.tsv"), sep = "\t")

if (exists("tr") && !is.null(rb_pglmm) && N_PGLMM_SIM > 0) {
  set.seed(20261210)
  sim_cats <- rb_pglmm$Trait_Category[which(rb_pglmm$p < 0.05)]
  rb_pg_sim <- bind_rows(lapply(sim_cats, function(cc) {
    x <- cat_counts %>% filter(Trait_Category == cc) %>% inner_join(pg_dat, by = "MAG_id") %>% mutate(share = k / m)
    x <- as.data.frame(x); rownames(x) <- x$MAG_id; x <- x[tr_p$tip.label, ]; x$z_share <- as.numeric(scale(x$share))
    f1 <- suppressWarnings(binaryPGLMM(enr ~ z_share + z_logKO + z_compl + site, data = x, phy = tr_p))
    f0 <- suppressWarnings(binaryPGLMM(enr ~ z_logKO + z_compl + site, data = x, phy = tr_p))
    i <- which(rownames(f1$B) == "z_share"); z_obs <- f1$B[i, 1] / f1$B.se[i, 1]
    B0 <- f1$B; B0[, 1] <- 0; B0[rownames(f0$B), 1] <- f0$B[, 1]
    sim <- binaryPGLMM.sim(enr ~ z_share + z_logKO + z_compl + site, data = x, phy = tr_p, s2 = f0$s2, B = B0, nrep = N_PGLMM_SIM)
    z_null <- sapply(seq_len(N_PGLMM_SIM), function(r) {
      xs <- x; xs$enr <- sim$Y[, r]
      fs <- tryCatch(suppressWarnings(binaryPGLMM(enr ~ z_share + z_logKO + z_compl + site, data = xs, phy = tr_p)), error = function(e) NULL)
      if (is.null(fs)) NA_real_ else fs$B[i, 1] / fs$B.se[i, 1]
    })
    ok <- is.finite(z_null)
    tibble(Trait_Category = cc, OR = exp(f1$B[i, 1]), z_obs = z_obs, p_pql = f1$B.pvalue[i, 1], s2 = f1$s2,
           n_sim = sum(ok), p_sim = (1 + sum(abs(z_null[ok]) >= abs(z_obs))) / (sum(ok) + 1),
           null_reject_rate_pql = mean(abs(z_null[ok]) > 1.96))
  }))
  cat("\n=== 13.9c Phylogenetic model: simulation-based p values ===\n"); print(as.data.frame(rb_pg_sim %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
  fwrite(rb_pg_sim, out("Robust_pglmm_simulation.tsv"), sep = "\t")
}


## ============================================================================
## SECTION 14. FIGURES
## ============================================================================
## Every figure is drawn here, from objects built in the sections above, with
## one shared style so that fonts, sizes, colours and wording match across the
## paper. Figures are drawn at their printed size (180 mm wide, 8 pt text) and
## written as vector PDF and 600 dpi PNG. Panel letters are part of the figure.
FIG_W    <- 180 / 25.4          # full page width, inches
FIG_PT   <- 8                   # text size, points
FIG_FONT <- "Arial"
if (requireNamespace("systemfonts", quietly = TRUE) &&
    !any(grepl("^Arial$", systemfonts::system_fonts()$family))) FIG_FONT <- "Liberation Sans"
if (!isTRUE(capabilities("cairo")) && !isTRUE(capabilities("aqua"))) FIG_FONT <- "Helvetica"   # base pdf() device has no Arial
## The base pdf() device (also used by R to measure text, e.g. Rplots.pdf) only
## knows Type 1 families. Register FIG_FONT there with Helvetica metrics so that
## text measurement never fails; the figure files themselves use the real font.
if (is.null(grDevices::pdfFonts()[[FIG_FONT]]))
  do.call(grDevices::pdfFonts, setNames(list(grDevices::pdfFonts()[["Helvetica"]]), FIG_FONT))
GRP_COLS <- c("Air-enriched" = COL_ENR, "Intermediate" = COL_INT, "Air-depleted" = COL_DEP)
SIG_LABS <- c(`TRUE` = "Adjusted p < 0.05", `FALSE` = "Not significant")

theme_fig <- theme_classic(base_size = FIG_PT, base_family = FIG_FONT) +
  theme(text              = element_text(colour = "black"),
        axis.title        = element_text(size = FIG_PT),
        axis.text         = element_text(size = FIG_PT - 0.5, colour = "black"),
        axis.line         = element_line(linewidth = 0.35),
        axis.ticks        = element_line(linewidth = 0.35, colour = "black"),
        legend.title      = element_text(size = FIG_PT),
        legend.text       = element_text(size = FIG_PT - 0.5),
        legend.key.size   = unit(3.2, "mm"),
        legend.margin     = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.background = element_blank(),
        strip.text        = element_text(size = FIG_PT, face = "bold"),
        strip.background  = element_blank(),
        plot.tag          = element_text(size = FIG_PT + 2, face = "bold"),
        plot.margin       = margin(2, 3, 1, 1, "mm"))
## Panel letter placed right above the y-axis line (used where a shared legend
## sits on top, so the letter stays with its panel)
tag_axis <- function(p, lab) p + labs(title = lab) +
  theme(plot.title.position = "panel",
        plot.title = element_text(size = FIG_PT + 2, face = "bold", hjust = 0, family = FIG_FONT,
                                  margin = margin(b = 1.5, unit = "mm")))
tag_panels <- function(p) p + plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = FIG_PT + 2, face = "bold", family = FIG_FONT))

## Devices. On macOS the Quartz PDF device is used (system fonts, no XQuartz
## needed); elsewhere Cairo PDF; otherwise base pdf() with Helvetica. ragg PNG
## is used when available.
open_pdf <- function(file, w, h) {
  if (isTRUE(capabilities("aqua")))
    grDevices::quartz(type = "pdf", file = file, width = w, height = h, pointsize = FIG_PT, family = FIG_FONT)
  else if (isTRUE(capabilities("cairo")))
    grDevices::cairo_pdf(file, width = w, height = h, pointsize = FIG_PT, family = FIG_FONT)
  else grDevices::pdf(file, width = w, height = h, pointsize = FIG_PT, family = "Helvetica")
}
open_png <- function(file, w, h) {
  if (requireNamespace("ragg", quietly = TRUE))
    ragg::agg_png(file, width = w, height = h, units = "in", res = 600, pointsize = FIG_PT, background = "white")
  else grDevices::png(file, width = w, height = h, units = "in", res = 600, pointsize = FIG_PT, bg = "white")
}
## Write one ggplot or patchwork as PDF and PNG
save_fig <- function(p, name, height_mm, width_mm = 180) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  open_pdf(out(paste0(name, ".pdf")), w, h); print(p); dev.off()
  open_png(out(paste0(name, ".png")), w, h); print(p); dev.off()
}

## ---- Figure 1: coverage in air against coverage in the paired source --------
f1_lim_x <- 10^c(floor(log10(min(f1_df$x))), ceiling(log10(max(f1_df$x)) * 2) / 2)
f1_lim_y <- 10^c(floor(log10(min(f1_df$y))), ceiling(log10(max(f1_df$y))))
p1a <- ggplot(f1_df, aes(x = x, y = y, colour = air_group, shape = site)) +
  geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = c(-1, 1) * LFC_CUT * log10(2),
              linetype = "dashed", colour = "grey35", linewidth = 0.35) +
  geom_point(size = 1.1, alpha = 0.85) +
  annotate("text", x = f1_lim_x[1] * 1.25, y = f1_lim_y[2] * 0.75, hjust = 0, vjust = 1,
           label = "More abundant\nin air", size = (FIG_PT - 0.5) / .pt, family = FIG_FONT,
           colour = COL_ENR, lineheight = 0.95) +
  annotate("text", x = f1_lim_x[2] * 0.8, y = f1_lim_y[1] * 1.6, hjust = 1, vjust = 0,
           label = "More abundant\nin source", size = (FIG_PT - 0.5) / .pt, family = FIG_FONT,
           colour = "grey30", lineheight = 0.95) +
  scale_x_log10(limits = f1_lim_x, labels = label_log(), expand = c(0, 0)) +
  scale_y_log10(limits = f1_lim_y, labels = label_log(), expand = c(0, 0)) +
  scale_colour_manual(values = GRP_COLS, guide = "none") +
  scale_shape_manual(values = SITE_SHAPES, labels = SITE_LABELS, name = NULL) +
  guides(shape = guide_legend(override.aes = list(size = 1.8, colour = "grey20"))) +
  labs(x = "Coverage in source (per 100 M reads)",
       y = "Coverage in air (per 100 M reads)") +
  theme_fig +
  theme(legend.position = c(0.015, 0.015), legend.justification = c(0, 0),
        legend.key.height = unit(3, "mm"), legend.spacing.x = unit(0.5, "mm"))
p1b <- ggplot(f1b_df, aes(x = air_group, y = n, fill = air_group)) +
  geom_col(colour = "black", linewidth = 0.25, width = 0.68) +
  geom_text(aes(label = n), vjust = -0.5, size = (FIG_PT - 0.5) / .pt, family = FIG_FONT) +
  scale_fill_manual(values = GRP_COLS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Air association class", y = "Number of MAGs") +
  theme_fig
save_fig(tag_panels(p1a + p1b + plot_layout(widths = c(1.25, 1))), "Fig1_air_vs_source", height_mm = 82)

## ---- Figure 2: phylum composition and its concentration ---------------------
p2_plot <- p2_df %>%
  mutate(phylum = factor(phylum, levels = phy_order),
         xlab = factor(sprintf("%s\n(n = %d)", air_group, n_total),
                       levels = sprintf("%s\n(n = %d)", levels(air_group),
                                        n_total[match(levels(air_group), air_group)])))
p2a <- ggplot(p2_plot, aes(x = xlab, y = pct, fill = phylum)) +
  geom_col(colour = "black", linewidth = 0.25, width = 0.7) +
  scale_fill_manual(values = PHY_COLS, name = "Phylum", drop = TRUE) +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "MAGs (%)") +
  theme_fig
p2b <- ggplot(null_df, aes(x = HHI)) +
  geom_histogram(bins = 40, fill = COL_DEP, colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = hhi_enr, colour = COL_ENR, linewidth = 0.7) +
  annotate("text", x = hhi_enr + 0.006, y = Inf, vjust = 1.3, hjust = 0, colour = COL_ENR,
           size = (FIG_PT - 0.5) / .pt, family = FIG_FONT, lineheight = 0.95,
           label = "Air-enriched\nMAGs") +
  scale_x_continuous(limits = c(min(0.08, min(null_df$HHI)), max(hhi_enr + 0.11, max(null_df$HHI))),
                     expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Phylum concentration (HHI)",
       y = "Number of random sets") +
  theme_fig
save_fig(tag_panels(p2a + p2b + plot_layout(widths = c(1, 1.15))), "Fig2_phylum_composition", height_mm = 78)

## ---- Figure 3: tree of the bacterial MAGs and habitat of the closest reference
if (exists("tr") && exists("ring_col")) {
  F3_H <- 146; F3_TREE_W <- 116; F3_KEY_H <- 78    # mm: height of (A) and (B), tree width, key panel height
  F3_BOT <- if (file.exists(F_RUMEN_READS) && file.exists(F_RUMEN_MAGS)) 42 else 0   # mm: height of (C) and (D)
  KEY_PT <- FIG_PT + 1                             # text size in the keys and panel (B)
  draw_fig3 <- function() {
    cx <- function(pt) pt / FIG_PT                       # text size in points -> cex
    ## tree on the left over the full height; keys top right; (B) bottom right
    ## (C) and (D), the comparison with cattle rumen genomes, form a third row
    if (F3_BOT > 0) {
      layout(matrix(c(1, 2, 1, 3, 4, 5), nrow = 3, byrow = TRUE), widths = c(F3_TREE_W, FIG_W * 25.4 - F3_TREE_W),
             heights = c(F3_KEY_H, F3_H - F3_KEY_H, F3_BOT))
      par(cex = 0.83)                                      # keep the text size of the two-row layout
    } else {
      layout(matrix(c(1, 2, 1, 3), nrow = 2, byrow = TRUE), widths = c(F3_TREE_W, FIG_W * 25.4 - F3_TREE_W),
             heights = c(F3_KEY_H, F3_H - F3_KEY_H))
    }
    ## (A) tree
    par(mar = c(0, 0, 0, 0), family = FIG_FONT, xpd = NA)
    R <- max(node.depth.edgelength(tr))
    xr <- 1.30; yr <- xr * F3_H / F3_TREE_W              # equal scale on both axes
    plot(tr, type = "fan", show.tip.label = FALSE, edge.width = 0.4, edge.color = "grey15",
         x.lim = c(-xr, xr) * R, y.lim = c(-yr, yr) * R, no.margin = TRUE)
    lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
    a_tip <- atan2(lp$yy[1:ntip], lp$xx[1:ntip])
    rr0 <- max(sqrt(lp$xx[1:ntip]^2 + lp$yy[1:ntip]^2)) * 1.01
    dth <- pi / ntip
    seg <- function(r1, r2, th, col) polygon(c(r1, r2, r2, r1) * cos(c(th - dth, th - dth, th + dth, th + dth)),
                                            c(r1, r2, r2, r1) * sin(c(th - dth, th - dth, th + dth, th + dth)),
                                            col = col, border = NA)
    for (k in seq_len(ntip)) {
      if (tip_phy[k] != "Other") seg(0.30 * rr0, rr0, a_tip[k], adjustcolor(PHY_COLS[[tip_phy[k]]], alpha.f = 0.55))
      if (!is.na(ring_col[k])) seg(rr0 * 1.02, rr0 * 1.12, a_tip[k], ring_col[k])
      seg(rr0 * 1.135, rr0 * 1.175, a_tip[k], SITE_COLS[[tip_site[k]]])
    }
    e <- which(tip_grp == "Air-enriched")
    points(rr0 * 1.215 * cos(a_tip[e]), rr0 * 1.215 * sin(a_tip[e]), pch = 21, bg = COL_ENR, col = "black",
           cex = 0.8, lwd = 0.5)
    text(grconvertX(0.012, "nfc", "user"), grconvertY(0.99, "nfc", "user"), "(A)", adj = c(0, 1),
         cex = cx(FIG_PT + 2), font = 2)
    ## keys for (A), in their own panel to the right of the tree
    par(mar = c(0, 0, 0, 0), family = FIG_FONT, xpd = NA)
    plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
    x0 <- 0.04
    lh <- strheight("M", cex = cx(KEY_PT)) * 1.75   # line height
    sw <- lh * 0.62                                        # swatch height
    sx <- sw * F3_KEY_H / (FIG_W * 25.4 - F3_TREE_W)     # square swatch
    key <- function(y, lab, col, border = "grey40") {
      rect(x0, y - sw / 2, x0 + sx, y + sw / 2, col = col, border = border, lwd = 0.4)
      text(x0 + sx * 1.6, y, lab, adj = c(0, 0.5), cex = cx(KEY_PT))
    }
    y <- 0.97
    text(x0, y, "Phylum (shaded sectors)", adj = c(0, 0.5), cex = cx(KEY_PT + 0.5), font = 2); y <- y - lh
    for (p in setdiff(names(PHY_COLS), "Other")) { key(y, p, adjustcolor(PHY_COLS[[p]], alpha.f = 0.55)); y <- y - lh }
    y <- y - lh * 0.5
    text(x0, y, "Inner ring: air to source", adj = c(0, 0.5), cex = cx(KEY_PT + 0.5), font = 2); y <- y - lh * 0.95
    text(x0, y, "coverage ratio (log2)", adj = c(0, 0.5), cex = cx(KEY_PT + 0.5), font = 2); y <- y - lh * 1.1
    kw <- 0.62
    rect(x0 + (0:100) / 101 * kw, y - sw / 2, x0 + (1:101) / 101 * kw, y + sw / 2, col = ring_pal, border = NA)
    rect(x0, y - sw / 2, x0 + kw, y + sw / 2, border = "black", lwd = 0.4)
    y <- y - lh * 0.95
    text(x0 + c(0, 0.5, 1) * kw, y, c("-4", "0", "4"), cex = cx(KEY_PT))
    y <- y - lh * 0.9
    text(x0, y, "depleted", adj = c(0, 0.5), cex = cx(KEY_PT - 0.5), col = "grey25")
    text(x0 + kw, y, "enriched", adj = c(1, 0.5), cex = cx(KEY_PT - 0.5), col = "grey25")
    y <- y - lh * 1.4
    text(x0, y, "Outer ring: site", adj = c(0, 0.5), cex = cx(KEY_PT + 0.5), font = 2); y <- y - lh
    for (s in names(SITE_COLS)) { key(y, SITE_NAMES[[s]], SITE_COLS[[s]]); y <- y - lh }
    y <- y - lh * 0.3
    points(x0 + sx / 2, y, pch = 21, bg = COL_ENR, col = "black", cex = 0.9, lwd = 0.5)
    text(x0 + sx * 1.6, y, "Air-enriched MAG", adj = c(0, 0.5), cex = cx(KEY_PT))

    ## (B) habitat of the closest species-level reference genome
    if (exists("hab_tab")) {
      hab_lv <- names(HAB_COLS)
      m <- hab_tab %>% mutate(habitat = factor(habitat, levels = hab_lv)) %>% arrange(habitat)
      mp <- m %>% select(air_group, habitat, pct) %>%
        pivot_wider(names_from = air_group, values_from = pct, values_fill = 0) %>% arrange(habitat)
      mn <- m %>% select(air_group, habitat, n) %>%
        pivot_wider(names_from = air_group, values_from = n, values_fill = 0) %>% arrange(habitat)
      gcol <- c("Air-enriched", "Air-depleted")
      mmB <- as.matrix(mp[, gcol]); rownames(mmB) <- as.character(mp$habitat)
      nnB <- as.matrix(mn[, gcol])
      ng  <- hab_tab %>% distinct(air_group, n_group)
      labB <- sprintf("%s\n(n = %d)", gcol, ng$n_group[match(gcol, ng$air_group)])
      par(mar = c(3.6, 3.8, 9.4, 0.6), las = 1, mgp = c(2.2, 0.5, 0), tcl = -0.25, family = FIG_FONT, xpd = NA,
          lwd = 0.7)
      bx <- barplot(mmB, col = HAB_COLS[rownames(mmB)], border = "white", names.arg = rep("", 2),
                    ylab = "", cex.axis = cx(KEY_PT), width = 1, space = c(0.35, 0.45),
                    xlim = c(0, 3.1), ylim = c(0, 100), yaxs = "i", lwd = 0.7)
      mtext("MAGs (%)", side = 2, line = 2.3, las = 0, cex = cx(KEY_PT))
      text(bx, -4, labB, adj = c(0.5, 1), cex = cx(KEY_PT))
      mid <- apply(mmB, 2, function(v) cumsum(v) - v / 2)
      for (j in 1:2) for (i in seq_len(nrow(mmB))) if (mmB[i, j] >= 6)
        text(bx[j], mid[i, j], nnB[i, j], cex = cx(KEY_PT),
             col = ifelse(rownames(mmB)[i] %in% c("Unknown", "Food"), "black", "white"))
      ## key above the bars, in one column, listed in stacking order (top to bottom)
      labs_h <- sub("Engineered/waste", "Engineered or waste", rev(rownames(mmB)))
      cols_h <- rev(HAB_COLS[rownames(mmB)])
      fx <- function(v) grconvertX(v, "nfc", "user"); fy <- function(v) grconvertY(v, "nfc", "user")
      text(fx(0.10), fy(0.94), "Habitat of the closest reference genome", adj = c(0, 0.5), cex = cx(KEY_PT + 0.5), font = 2)
      kx <- rep(0.10, length(labs_h))
      ky <- 0.89 - (seq_along(labs_h) - 1) * 0.044
      sy <- (fy(0.030) - fy(0)); sx <- (fx(0.030 * (F3_H - F3_KEY_H) / (FIG_W * 25.4 - F3_TREE_W)) - fx(0))
      for (i in seq_along(labs_h)) {
        rect(fx(kx[i]), fy(ky[i]) - sy / 2, fx(kx[i]) + sx, fy(ky[i]) + sy / 2, col = cols_h[i], border = "grey40", lwd = 0.4)
        text(fx(kx[i]) + sx * 1.35, fy(ky[i]), labs_h[i], adj = c(0, 0.5), cex = cx(KEY_PT))
      }
      text(fx(0.012), fy(0.975), "(B)", adj = c(0, 1), cex = cx(FIG_PT + 2), font = 2)
    }
    ## (C) Dairy Farm reads matching cattle rumen genomes; (D) Dairy Farm MAGs of a rumen species
    if (F3_BOT > 0) {
      fx <- function(v) grconvertX(v, "nfc", "user"); fy <- function(v) grconvertY(v, "nfc", "user")
      hbar <- function(v, labs, cols, xmax, xlab, vlab) {
        bx <- barplot(rev(v), horiz = TRUE, col = rev(cols), border = NA, names.arg = rep("", length(v)),
                      xlim = c(0, xmax), xaxs = "i", cex.axis = cx(KEY_PT), space = 0.35, lwd = 0.7)
        text(-xmax * 0.025, bx, rev(labs), adj = c(1, 0.5), cex = cx(KEY_PT))
        text(rev(v) + xmax * 0.02, bx, rev(vlab), adj = c(0, 0.5), cex = cx(KEY_PT))
        mtext(xlab, side = 1, line = 1.7, cex = cx(KEY_PT) * 0.83)
      }
      rr <- fread(F_RUMEN_READS)
      rr <- rr[match(c("A_DF1", "S_DF1", "S_DF2", "AC_DF2"), rr$sample), ]
      r_pct <- 100 * rr$reads_id95_len90 / rr$total_reads
      par(mar = c(2.9, 9, 2.2, 17), las = 1, mgp = c(2.0, 0.45, 0), tcl = -0.25, family = FIG_FONT, xpd = NA, lwd = 0.7)
      hbar(r_pct, c("Aerosol", "Soil 1", "Soil 2", "Field control"), c(COL_ENR, rep("grey55", 3)), 8,
           "Reads matching rumen genomes (%)", sprintf("%.2f", r_pct))
      text(fx(0.012), fy(0.98), "(C)", adj = c(0, 1), cex = cx(FIG_PT + 2), font = 2)
      rm_ids <- fread(F_RUMEN_MAGS)$MAG
      gD <- c("Air-enriched", "Intermediate", "Air-depleted")
      dfm <- bact %>% filter(site == "DF")
      nD <- sapply(gD, function(g) sum(dfm$air_group == g))
      kD <- sapply(gD, function(g) sum(dfm$air_group == g & dfm$MAG_id %in% rm_ids))
      par(mar = c(2.9, 10.2, 2.2, 2.2), las = 1, mgp = c(2.0, 0.45, 0), tcl = -0.25, family = FIG_FONT, xpd = NA, lwd = 0.7)
      hbar(100 * kD / nD, sprintf("%s (n = %d)", gD, nD), GRP_COLS[gD], 40,
           "MAGs of a rumen species (%)", as.character(kD))
      text(fx(0.012), fy(0.98), "(D)", adj = c(0, 1), cex = cx(FIG_PT + 2), font = 2)
    }
  }
  f3_h <- (F3_H + F3_BOT) / 25.4
  open_pdf(out("Fig3_lineage_and_reference_habitat.pdf"), FIG_W, f3_h); draw_fig3(); dev.off()
  open_png(out("Fig3_lineage_and_reference_habitat.png"), FIG_W, f3_h); draw_fig3(); dev.off()
}

## ---- Figure 4: odds ratios of marker gene presence --------------------------
f4_titles <- c(sprintf("All phyla\nadjusted for site\n(%d vs %d MAGs)", n1, n2),
               sprintf("All phyla\nfull model\n(%d vs %d MAGs)", n1, n2),
               sprintf("%s\nwithin phylum\n(%d vs %d MAGs)", WITHIN_PHY,
                       within_phy$n_enr[match(WITHIN_PHY, within_phy$phylum)],
                       within_phy$n_dep[match(WITHIN_PHY, within_phy$phylum)]))
names(f4_titles) <- panel_lv
f4_panel <- function(pn, tag) {
  d  <- f3_or %>% filter(panel == pn) %>% mutate(sig = factor(sig, levels = c(TRUE, FALSE)))
  ne <- f3_ne %>% filter(panel == pn)
  ggplot(d, aes(x = OR, y = Trait)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.35) +
    geom_errorbarh(aes(xmin = pmax(OR_lo, X_LIM[1]), xmax = pmin(OR_hi, X_LIM[2])), height = 0.28, linewidth = 0.4) +
    ## show.legend = TRUE keeps both keys in every panel (ggplot2 >= 4.0 blanks
    ## unused levels), so the four legends are identical and merge into one
    geom_point(aes(fill = sig), shape = 21, size = 1.9, colour = "black", stroke = 0.45, show.legend = TRUE) +
    geom_text(data = ne, aes(x = 1, y = Trait, label = "n.e."), size = (FIG_PT - 1) / .pt, family = FIG_FONT,
              colour = "grey35", inherit.aes = FALSE) +
    scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), labels = SIG_LABS, name = NULL,
                      drop = FALSE) +
    scale_x_log10(limits = X_LIM, breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10")) +
    scale_y_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, title = f4_titles[[pn]], tag = tag) +
    theme_fig +
    theme(plot.title = element_text(size = FIG_PT, face = "bold", hjust = 0.5, lineheight = 0.95,
                                    margin = margin(b = 2)),
          plot.tag = element_text(size = FIG_PT + 2, face = "bold", family = FIG_FONT),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(1, 2, 0, 0, "mm"))
}
## trait names are drawn as their own column, so that panel letter (A) sits on
## its panel and not at the left edge of the names
f4_names <- ggplot(tibble(Trait = factor(levels(f3_or$Trait), levels = levels(f3_or$Trait))),
                   aes(x = 1, y = Trait, label = str_wrap(Trait, 30))) +
  geom_text(hjust = 1, size = (FIG_PT - 0.5) / .pt, family = FIG_FONT, lineheight = 0.9) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_discrete(drop = FALSE) + coord_cartesian(clip = "off") +
  theme_void() + theme(plot.margin = margin(0, 1, 0, 0, "mm"))
f4_list <- lapply(seq_along(panel_lv), function(i) f4_panel(panel_lv[i], sprintf("(%s)", LETTERS[i])))
p4 <- wrap_plots(c(list(guide_area(), f4_names), f4_list), design = "#AAAA\nBCDEF",
                 heights = c(0.05, 1), widths = c(1.6, 1, 1, 1, 1), guides = "collect") +
  plot_annotation(caption = "Odds ratio (log scale)") &
  theme(legend.position = "top", legend.justification = "center", legend.direction = "horizontal",
        plot.caption = element_text(size = FIG_PT, hjust = 0.64, family = FIG_FONT, lineheight = 1.05,
                                    margin = margin(t = 2)))
save_fig(p4, "Fig4_trait_odds_ratios", height_mm = 88)

## ---- Supplementary Figure S1: Dairy Farm air against control and other air --
if (exists("s1_df") && exists("s1b_df")) {
  s1_panel <- function(d, xv, yv, xl, yl) {
    lim <- range(c(d[[xv]], d[[yv]]) + 1e-3)
    ggplot(d, aes(x = .data[[xv]] + 1e-3, y = .data[[yv]] + 1e-3, fill = air_group)) +
      geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.35) +
      geom_point(shape = 21, size = 1.5, alpha = 0.85, colour = "black", stroke = 0.2, show.legend = TRUE) +
      scale_x_log10(labels = label_log()) + scale_y_log10(labels = label_log()) +
      scale_fill_manual(values = GRP_COLS, name = NULL) +
      guides(fill = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
      labs(x = xl, y = yl) + theme_fig
  }
  ## shared legend in its own row above the panel letters
  ps1 <- guide_area() +
    tag_axis(s1_panel(s1_df,  "AC_DF2", "A_DF1", "Field control (RPKM)", "Dairy Farm air (RPKM)"), "(A)") +
    tag_axis(s1_panel(s1b_df, "AC_DF2", "A_DF1", "Field control (ppm)", "Dairy Farm air (ppm)"), "(B)") +
    tag_axis(s1_panel(s1b_df, "other_air", "A_DF1", "Other air samples, median (ppm)", "Dairy Farm air (ppm)"), "(C)") +
    plot_layout(design = "AAA\nBCD", heights = c(0.06, 1), guides = "collect")
  save_fig(ps1 & theme(legend.position = "top"), "FigS1_field_controls", height_mm = 70)
}

## ---- Supplementary Figure S2: similarity to the closest GTDB reference ------
nov_labs <- expression("Same species (ANI" >= "95%)", "Related species (ANI < 95%)", "No reported ANI")
p_nov <- ggplot(nov_bar, aes(x = xlab, y = pct, fill = cls)) +
  geom_col(colour = "black", linewidth = 0.25, width = 0.62) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = (FIG_PT - 0.5) / .pt, family = FIG_FONT,
            colour = ifelse(nov_bar$cls == names(nov_cls)[1], "white", "black")) +
  scale_fill_manual(values = nov_cls, breaks = names(nov_cls), labels = nov_labs,
                    name = "Closest reference genome in GTDB") +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "MAGs (%)") +
  theme_fig + theme(legend.text.align = 0)
save_fig(p_nov, "FigS2_genome_novelty", height_mm = 70, width_mm = 110)

## ---- Supplementary Figure S3: sensitivity to the fold cut-off ---------------
p_fs3 <- ggplot(fs2 %>% mutate(sig = factor(sig, levels = c(TRUE, FALSE))), aes(x = cut_lab, y = OR, fill = sig)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.35) +
  geom_errorbar(aes(ymin = OR_lo, ymax = OR_hi), width = 0.25, linewidth = 0.4) +
  geom_point(shape = 21, size = 1.9, stroke = 0.45, colour = "black") +
  scale_y_log10(breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10")) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"), labels = SIG_LABS, name = NULL, drop = FALSE) +
  facet_wrap(~ Trait, ncol = 5, labeller = label_wrap_gen(width = 22)) +
  labs(x = "Fold cut-off", y = "Odds ratio (95% CI)") +
  theme_fig +
  theme(legend.position = "top", panel.spacing = unit(3, "mm"),
        strip.clip = "off",
        strip.text = element_text(size = FIG_PT, face = "bold", lineheight = 0.95))
save_fig(p_fs3, "FigS3_cutoff_sensitivity", height_mm = 100)

## ---- Population genomics at Dairy Farm (figure not in the paper) -------------
if (exists("use") && exists("pd")) {
  s4_pt <- function() geom_point(shape = 21, size = 2, alpha = 0.85, colour = "black", stroke = 0.25, show.legend = TRUE)
  lim <- range(c(use$soil, use$air)) * c(0.9, 1.05)
  ps4a <- ggplot(use, aes(x = soil, y = air, fill = air_group)) +
    geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.35) + s4_pt() +
    scale_fill_manual(values = GRP_COLS, drop = FALSE, name = NULL) +
    scale_x_continuous(limits = lim, breaks = seq(0, 0.02, 0.004)) +
    scale_y_continuous(limits = lim, breaks = seq(0, 0.02, 0.004)) +
    coord_equal() +
    labs(x = "Nucleotide diversity in soil", y = "Nucleotide diversity in air") + theme_fig
  plim <- c(0, max(c(pd$div_air, pd$div_soil)) * 1.1)
  ps4b <- ggplot(pd, aes(x = div_soil, y = div_air, fill = air_group)) +
    geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.35) + s4_pt() +
    scale_fill_manual(values = GRP_COLS, drop = FALSE, name = NULL) +
    scale_x_continuous(trans = pseudo_log_trans(sigma = 0.01, base = 10), limits = plim,
                       breaks = c(0, 0.01, 0.1, 1, 10), labels = c("0", "0.01", "0.1", "1", "10")) +
    scale_y_continuous(trans = pseudo_log_trans(sigma = 0.01, base = 10), limits = plim,
                       breaks = c(0, 0.01, 0.1, 1, 10), labels = c("0", "0.01", "0.1", "1", "10")) +
    coord_equal() +
    labs(x = "Soil vs soil divergence (per 10 kb)",
         y = "Air vs soil divergence (per 10 kb)") + theme_fig
  save_fig((guide_area() + tag_axis(ps4a, "(A)") + tag_axis(ps4b, "(B)") +
              plot_layout(design = "AA\nBC", heights = c(0.06, 1), guides = "collect")) &
             theme(legend.position = "top") &
             guides(fill = guide_legend(override.aes = list(size = 2.4, alpha = 1))),
           "FigS4_population_genomics", height_mm = 92)
}


## ============================================================================
## SECTION 15. RECORD
## ============================================================================
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
cat("\n=== Done. All outputs are in:", file.path(BASE, OUTDIR), "===\n")
print(list.files(OUTDIR))
