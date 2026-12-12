# ==============================================================================
# Genotype-Environment Association (GEA) Pipeline using adegenet & vegan RDA
# R Toolset: adegenet, vegan, ggplot2, tidyverse
# ==============================================================================

suppressPackageStartupMessages({
  library(adegenet)
  library(vegan)
  library(ggplot2)
  library(tidyverse)
})

# Create results folder
dir.create("results", showWarnings = FALSE)
set.seed(123)

message("--- 1. Generating / Loading Genomic & Environmental Datasets ---")

# Simulate 500 SNPs across 50 individuals across 5 populations
n_ind <- 50
n_snps <- 500

# Environmental Predictors (NCBI / WorldClim variables: Temp, Precip, Elevation)
env_data <- data.frame(
  sample_id = paste0("IND_", 1:n_ind),
  population = factor(rep(paste0("Pop_", 1:5), each = 10)),
  Bio1_Temp = rnorm(n_ind, mean = 18, sd = 4),
  Bio12_Precip = rnorm(n_ind, mean = 850, sd = 150),
  Elevation = rnorm(n_ind, mean = 500, sd = 200)
)
rownames(env_data) <- env_data$sample_id

# Simulate Genotype Matrix (0 = HomRef, 1 = Het, 2 = HomAlt)
geno_mat <- matrix(sample(c(0, 1, 2), n_ind * n_snps, replace = TRUE, prob = c(0.5, 0.35, 0.15)), 
                   nrow = n_ind, ncol = n_snps)
colnames(geno_mat) <- paste0("SNP_", 1:n_snps)
rownames(geno_mat) <- env_data$sample_id

# Drive 15 candidate loci to be strongly associated with Bio1_Temp & Bio12_Precip
for(i in 1:15) {
  geno_mat[, i] <- pmin(2, pmax(0, round(scale(env_data$Bio1_Temp) + rnorm(n_ind, 0, 0.5) + 1)))
}

# Convert to adegenet S4 Object (genlight)
gl_obj <- new("genlight", geno_mat)
pop(gl_obj) <- env_data$population
message("Successfully created adegenet genlight object with ", nInd(gl_obj), " individuals and ", nLoc(gl_obj), " SNPs.")

# ------------------------------------------------------------------------------
# 2. Population Structure via PCA (adegenet)
# ------------------------------------------------------------------------------
pca_gl <- glPca(gl_obj, nf = 3)
pca_df <- as.data.frame(pca_gl$scores)
pca_df$population <- env_data$population
pca_df$sample_id <- env_data$sample_id

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = population)) +
  geom_point(size = 3.5, alpha = 0.8) +
  theme_minimal(base_size = 13) +
  labs(title = "Population Genetic Structure (adegenet glPca)",
       x = "PC1", y = "PC2", color = "Population")

ggsave("results/adegenet_population_pca.png", plot = p_pca, width = 7, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------------
# 3. Redundancy Analysis (RDA) for Genotype-Environment Association
# ------------------------------------------------------------------------------
message("--- Running Redundancy Analysis (RDA) via vegan ---")

# Scale environmental predictors
env_scaled <- scale(env_data[, c("Bio1_Temp", "Bio12_Precip", "Elevation")])

# Fit RDA model: Genotypes ~ Environment
rda_model <- rda(geno_mat ~ Bio1_Temp + Bio12_Precip + Elevation, data = as.data.frame(env_scaled))
rda_summary <- summary(rda_model)
r2_adj <- RsquareAdj(rda_model)$adj.r.squared

message("RDA Model Adjusted R-squared: ", round(r2_adj, 4))

# ------------------------------------------------------------------------------
# 4. Outlier Loci Detection (Candidate Adaptive SNPs)
# ------------------------------------------------------------------------------
snp_loadings <- scores(rda_model, display = "species", choices = c(1, 2))
snp_df <- as.data.frame(snp_loadings) %>%
  rownames_to_column(var = "snp_id") %>%
  mutate(
    z_score_RDA1 = scale(RDA1),
    outlier = if_else(abs(z_score_RDA1) > 3.0, "Candidate Adaptive SNP", "Neutral SNP")
  )

candidate_snps <- snp_df %>% filter(outlier == "Candidate Adaptive SNP")
write.csv(candidate_snps, "results/candidate_adaptive_snps.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Visualisations with ggplot2
# ------------------------------------------------------------------------------

# A. RDA Triplot (Loci, Individuals & Environmental Vectors)
env_arrows <- as.data.frame(scores(rda_model, display = "bp", choices = c(1, 2))) * 3
env_arrows$var <- rownames(env_arrows)

p_rda <- ggplot() +
  geom_point(data = snp_df, aes(x = RDA1, y = RDA2, color = outlier), alpha = 0.6, size = 1.8) +
  geom_segment(data = env_arrows, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), 
               arrow = arrow(length = unit(0.3, "cm")), color = "#d55e00", linewidth = 1.1) +
  geom_text(data = env_arrows, aes(x = RDA1 * 1.15, y = RDA2 * 1.15, label = var), 
            color = "#d55e00", fontface = "bold", size = 4.5) +
  scale_color_manual(values = c("Candidate Adaptive SNP" = "#d55e00", "Neutral SNP" = "#969696")) +
  theme_minimal(base_size = 13) +
  labs(title = "Redundancy Analysis (RDA): Genotype-Environment Associations",
       subtitle = paste0("Adjusted R-squared = ", round(r2_adj, 4)),
       x = "RDA Axis 1", y = "RDA Axis 2", color = "Locus Type") +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave("results/rda_gea_triplot.png", plot = p_rda, width = 8.5, height = 6.5, dpi = 300)

# B. Locus Loadings Manhattan-style Plot
p_manhattan <- ggplot(snp_df, aes(x = 1:nrow(snp_df), y = abs(z_score_RDA1), color = outlier)) +
  geom_point(alpha = 0.7, size = 2) +
  geom_hline(yintercept = 3.0, linetype = "dashed", color = "red") +
  scale_color_manual(values = c("Candidate Adaptive SNP" = "#d55e00", "Neutral SNP" = "#2b5c8f")) +
  theme_minimal(base_size = 13) +
  labs(title = "Genome-wide RDA Loadings Across Environmental Gradient",
       subtitle = "Threshold: |Z-score| > 3.0 (99.7% confidence)",
       x = "SNP Index", y = "|RDA Axis 1 Loadings (Z-Score)|", color = "Status") +
  theme(legend.position = "bottom")

ggsave("results/rda_candidate_snps_manhattan.png", plot = p_manhattan, width = 9, height = 5.5, dpi = 300)

message("--- Pipeline completed successfully! Outputs written to results/ ---")
