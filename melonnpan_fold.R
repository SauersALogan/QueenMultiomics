#!/usr/bin/env Rscript

# Get fold number from command line argument
args <- commandArgs(trailingOnly = TRUE)
fold <- as.integer(args[1])
cat("Running fold:", fold, "\n")

library(melonnpan)
library(vegan)
library(dplyr)

# ---- Load data ----
# Load pre-saved R objects (see instructions for how to create these)
load("melonnpan_input_data.RData")

# Confirm dimensions
cat("Samples:", nrow(feature_matrix), "\n")
cat("Genes:", ncol(feature_matrix), "\n")
cat("Metabolites:", ncol(metab_matrix), "\n")

# ---- Fold split ----
train_idx <- fold_assignments != fold
test_idx  <- fold_assignments == fold
cat("Train:", sum(train_idx), "| Test:", sum(test_idx), "\n")

feat_train  <- as.matrix(feature_matrix[train_idx, ])
feat_test   <- as.matrix(feature_matrix[test_idx,  ])
metab_train <- as.matrix(metab_matrix[train_idx, ])
metab_test  <- as.matrix(metab_matrix[test_idx,  ])

# ---- Remove monomorphic genes in EITHER train or test ----
feat_var_train    <- apply(feat_train, 2, var)
feat_var_test     <- apply(feat_test,  2, var)
feat_unique_train <- apply(feat_train, 2, function(x) length(unique(x)))
feat_unique_test  <- apply(feat_test,  2, function(x) length(unique(x)))

feat_remove <- (feat_var_train == 0) | (feat_unique_train < 3) |
               (feat_var_test  == 0) | (feat_unique_test  < 3)

if(any(feat_remove)) {
  cat("Removing", sum(feat_remove), "monomorphic gene(s)\n")
}

feat_train <- feat_train[, !feat_remove, drop = FALSE]
feat_test  <- feat_test[,  !feat_remove, drop = FALSE]
cat("Genes after variance filter:", ncol(feat_train), "\n")

# ---- Simulate MelonnPan's internal rntransform filter ----
commonID <- intersect(colnames(feat_train), colnames(feat_test))
feat_test_sim  <- feat_test[,  commonID, drop = FALSE]
feat_train_sim <- feat_train[, commonID, drop = FALSE]

melonnpan_keep <- colSums(feat_test_sim != 0) > 1
feat_test_sim  <- feat_test_sim[,  melonnpan_keep, drop = FALSE]
feat_train_sim <- feat_train_sim[, melonnpan_keep, drop = FALSE]

sim_test_t <- apply(feat_test_sim, 2, function(x) {
  tryCatch(melonnpan::rntransform(x), error = function(e) rep(NA, length(x)))
})

transform_keep <- apply(sim_test_t, 2, function(x) {
  !any(is.na(x)) && length(unique(x)) > 2 && var(x, na.rm = TRUE) > 0
})

feat_train <- feat_train[, colnames(feat_train_sim)[transform_keep], drop = FALSE]
feat_test  <- feat_test[,  colnames(feat_test_sim)[transform_keep],  drop = FALSE]
cat("Genes after transform simulation filter:", ncol(feat_train), "\n")

# ---- Remove monomorphic metabolites in EITHER train or test ----
metab_var_train    <- apply(metab_train, 2, var)
metab_var_test     <- apply(metab_test,  2, var)
metab_unique_train <- apply(metab_train, 2, function(x) length(unique(x)))
metab_unique_test  <- apply(metab_test,  2, function(x) length(unique(x)))

metab_remove <- (metab_var_train == 0) | (metab_unique_train < 3) |
                (metab_var_test  == 0) | (metab_unique_test  < 3)

if(any(metab_remove)) {
  cat("Removing", sum(metab_remove), "monomorphic metabolite(s)\n")
}

metab_train <- metab_train[, !metab_remove, drop = FALSE]
metab_test  <- metab_test[,  !metab_remove, drop = FALSE]
cat("Metabolites after variance filter:", ncol(metab_train), "\n")

# ---- Create fold output directory ----
fold_dir <- paste0("CV_genes_strict/fold_", fold)
dir.create(fold_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Train ----
melonnpan.train(
  metab   = feat_train,
  metag   = metab_train,
  output  = paste0(fold_dir, "/model"),
  nfolds  = 5,
  cores   = 8
)

# ---- Write test/train files for predict ----
write.table(feat_test,  paste0(fold_dir, "/feat_test.txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
write.table(feat_train, paste0(fold_dir, "/feat_train.txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

# ---- Predict ----
melonnpan.predict(
  metag         = paste0(fold_dir, "/feat_test.txt"),
  output        = paste0(fold_dir, "/predictions"),
  weight.matrix = paste0(fold_dir, "/model/MelonnPan_Trained_Weights.txt"),
  train.metag   = paste0(fold_dir, "/feat_train.txt")
)

# ---- Evaluate ----
pred <- read.table(
  paste0(fold_dir, "/predictions/MelonnPan_Predicted_Metabolites.txt"),
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE
)

colnames(metab_test) <- make.names(colnames(metab_test))
common_metabs <- intersect(colnames(pred), colnames(metab_test))
cat("Metabolites predicted:", ncol(pred), "| Evaluable:", length(common_metabs), "\n")

if(length(common_metabs) == 0) {
  cat("ERROR: No common metabolites\n")
  quit(status = 1)
}

pred_sub <- pred[, common_metabs, drop = FALSE]
obs_sub  <- metab_test[rownames(pred_sub), common_metabs, drop = FALSE]

per_metab_cor <- sapply(common_metabs, function(m) {
  cor(pred_sub[, m], obs_sub[, m], method = "spearman", use = "complete.obs")
})

cat("Mean Spearman r:", round(mean(per_metab_cor, na.rm = TRUE), 4), "\n")
cat("Metabolites with r > 0.2:", sum(per_metab_cor > 0.2, na.rm = TRUE), "\n")
cat("Metabolites with r > 0.3:", sum(per_metab_cor > 0.3, na.rm = TRUE), "\n")

# ---- Save fold results ----
fold_metrics <- data.frame(
  fold              = fold,
  n_train           = sum(train_idx),
  n_test            = sum(test_idx),
  n_genes           = ncol(feat_train),
  n_metab_predicted = ncol(pred),
  n_metab_evaluated = length(common_metabs),
  mean_spearman     = mean(per_metab_cor, na.rm = TRUE),
  sd_spearman       = sd(per_metab_cor, na.rm = TRUE),
  median_spearman   = median(per_metab_cor, na.rm = TRUE),
  n_metab_r_gt_0.2  = sum(per_metab_cor > 0.2, na.rm = TRUE),
  n_metab_r_gt_0.3  = sum(per_metab_cor > 0.3, na.rm = TRUE)
)

write.csv(fold_metrics, paste0(fold_dir, "/fold_", fold, "_metrics.csv"), row.names = FALSE)

# Save per-metabolite correlations too
per_metab_df <- data.frame(
  metabolite = common_metabs,
  spearman_r = per_metab_cor
)
write.csv(per_metab_df, paste0(fold_dir, "/fold_", fold, "_per_metab_cor.csv"), row.names = FALSE)

cat("\nFold", fold, "complete.\n")
