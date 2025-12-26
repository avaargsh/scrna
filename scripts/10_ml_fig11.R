# =============================================================================
# Machine learning feature selection (Fig.11) - training set GSE25401
# Methods (per 项目需求.md):
# - Random Forest: importance + rfcv 10-fold recursive feature elimination
# - SVM-RFE: linear SVM, 10-fold CV
# - LASSO: cv.glmnet 10-fold (lambda.min)
# - XGBoost: feature importance
# - Intersection across 4 models; if empty, fallback to best 3-model intersection.
# Outputs:
# - Fig11a: RF importance + rfcv
# - Fig11b: SVM-RFE
# - Fig11c: LASSO
# - Fig11d: XGBoost importance
# - Fig11e: Venn diagram (with % in labels)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(randomForest)
  library(e1071)
  library(glmnet)
  library(xgboost)
  library(VennDiagram)
})

set.seed(1)

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

cand_path <- file.path(out_data, "Fig8_candidate_genes.csv")
expr_rds <- file.path(out_data, "GSE25401_expr_gene_level.rds")

if (!file.exists(cand_path)) stop("Missing: ", cand_path)
if (!file.exists(expr_rds)) stop("Missing: ", expr_rds)

cand_df <- read.csv(cand_path, stringsAsFactors = FALSE)
stopifnot("gene" %in% colnames(cand_df))
features0 <- unique(na.omit(cand_df$gene))
features0 <- features0[features0 != ""]

obj <- readRDS(expr_rds)
expr <- obj$expr  # genes x samples
meta <- obj$meta

stopifnot(all(c("sample", "group") %in% colnames(meta)))

# keep only features present
features <- intersect(features0, rownames(expr))
if (length(features) < 2) {
  stop("<2 candidate genes are present in GSE25401 expression matrix. Found: ", paste(features, collapse = ", "))
}

cat("Features used:", length(features), "\n")
print(features)

# samples x features matrix
x <- t(expr[features, , drop = FALSE])
x <- as.data.frame(x)

# response
y <- factor(meta$group, levels = c("lean", "obese"))
stopifnot(length(y) == nrow(x))

# -----------------------------------------------------------------------------
# Random Forest: importance + rfcv
# -----------------------------------------------------------------------------
cat("\n=== Random Forest ===\n")
rf_fit <- randomForest(x = x, y = y, ntree = 500, mtry = max(1, floor(sqrt(ncol(x)))), importance = TRUE)
imp <- randomForest::importance(rf_fit)
imp_df <- data.frame(
  gene = rownames(imp),
  MeanDecreaseAccuracy = if ("MeanDecreaseAccuracy" %in% colnames(imp)) imp[, "MeanDecreaseAccuracy"] else NA_real_,
  MeanDecreaseGini = if ("MeanDecreaseGini" %in% colnames(imp)) imp[, "MeanDecreaseGini"] else NA_real_,
  stringsAsFactors = FALSE
)
imp_df <- imp_df %>% arrange(desc(MeanDecreaseGini))
write.csv(imp_df, file.path(out_data, "Fig11_RF_importance.csv"), row.names = FALSE)

# rfcv 10-fold
rfcv_res <- randomForest::rfcv(trainx = x, trainy = y, cv.fold = 10)
rfcv_df <- data.frame(nvar = rfcv_res$n.var, error = rfcv_res$error.cv, stringsAsFactors = FALSE)
write.csv(rfcv_df, file.path(out_data, "Fig11_RF_rfcv.csv"), row.names = FALSE)

best_n_rf <- rfcv_df$nvar[which.min(rfcv_df$error)][1]
rf_selected <- head(imp_df$gene, best_n_rf)
write.csv(data.frame(gene = rf_selected), file.path(out_data, "Fig11_RF_selected_genes.csv"), row.names = FALSE)

p_rf_imp <- ggplot(imp_df, aes(x = reorder(gene, MeanDecreaseGini), y = MeanDecreaseGini)) +
  geom_col(fill = "#fb8072") +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(title = "RF feature importance", x = NULL, y = "MeanDecreaseGini")

p_rf_rfcv <- ggplot(rfcv_df, aes(x = nvar, y = error)) +
  geom_line(color = "#1f78b4") +
  geom_point(color = "#1f78b4") +
  geom_vline(xintercept = best_n_rf, linetype = "dashed", color = "grey40") +
  scale_x_reverse(breaks = sort(unique(rfcv_df$nvar))) +
  theme_bw(base_size = 12) +
  labs(title = "RF rfcv (10-fold)", x = "# features", y = "CV error")

p_fig11a <- p_rf_imp + p_rf_rfcv + plot_layout(widths = c(1.2, 1))

ggsave(file.path(out_fig, "Fig11a_RF_importance_rfcv.png"), p_fig11a, width = 12, height = 5.5, dpi = 300)
ggsave(file.path(out_fig, "Fig11a_RF_importance_rfcv.pdf"), p_fig11a, width = 12, height = 5.5)

# -----------------------------------------------------------------------------
# SVM-RFE (linear SVM)
# -----------------------------------------------------------------------------
cat("\n=== SVM-RFE (linear) ===\n")

svm_weights <- function(model) {
  # for e1071 linear svm: w = t(coefs) %*% SV
  w <- t(model$coefs) %*% model$SV
  as.numeric(w)
}

kfold_idx <- function(n, k = 10) {
  set.seed(1)
  fold_id <- sample(rep(1:k, length.out = n))
  split(seq_len(n), fold_id)
}

svm_cv_error <- function(xdf, y, folds) {
  errs <- c()
  for (te in folds) {
    tr <- setdiff(seq_len(nrow(xdf)), te)
    fit <- e1071::svm(x = xdf[tr, , drop = FALSE], y = y[tr], kernel = "linear", scale = TRUE)
    pred <- predict(fit, xdf[te, , drop = FALSE])
    errs <- c(errs, mean(pred != y[te]))
  }
  mean(errs)
}

folds <- kfold_idx(nrow(x), k = 10)

remaining <- colnames(x)
svm_path <- list()

for (step in seq_along(remaining)) {
  x_sub <- x[, remaining, drop = FALSE]
  err <- svm_cv_error(x_sub, y, folds)

  # rank for elimination (fit on full data)
  fit_full <- e1071::svm(x = x_sub, y = y, kernel = "linear", scale = TRUE)
  w <- svm_weights(fit_full)
  w2 <- w^2
  names(w2) <- colnames(x_sub)

  svm_path[[step]] <- list(
    nfeat = ncol(x_sub),
    error = err,
    ranking = sort(w2, decreasing = TRUE),
    features = colnames(x_sub)
  )

  if (length(remaining) > 1) {
    drop_gene <- names(sort(w2, decreasing = FALSE))[1]
    remaining <- setdiff(remaining, drop_gene)
  }
}

svm_df <- do.call(rbind, lapply(svm_path, function(z) data.frame(nfeat = z$nfeat, error = z$error)))
svm_df <- svm_df %>% arrange(desc(nfeat))
write.csv(svm_df, file.path(out_data, "Fig11_SVMRFE_cv_error.csv"), row.names = FALSE)

best_n_svm <- svm_df$nfeat[which.min(svm_df$error)][1]
svm_best <- svm_path[[which(sapply(svm_path, `[[`, "nfeat") == best_n_svm)[1]]]
svm_selected <- svm_best$features
write.csv(data.frame(gene = svm_selected), file.path(out_data, "Fig11_SVMRFE_selected_genes.csv"), row.names = FALSE)

p_svm <- ggplot(svm_df, aes(x = nfeat, y = error)) +
  geom_line(color = "#33a02c") +
  geom_point(color = "#33a02c") +
  geom_vline(xintercept = best_n_svm, linetype = "dashed", color = "grey40") +
  scale_x_reverse(breaks = sort(unique(svm_df$nfeat))) +
  theme_bw(base_size = 12) +
  labs(title = paste0("SVM-RFE (selected ", best_n_svm, ": ", paste(svm_selected, collapse = ", "), ")"), x = "# features", y = "CV error")

ggsave(file.path(out_fig, "Fig11b_SVM_RFE.png"), p_svm, width = 7, height = 5, dpi = 300)
ggsave(file.path(out_fig, "Fig11b_SVM_RFE.pdf"), p_svm, width = 7, height = 5)

# -----------------------------------------------------------------------------
# LASSO (glmnet)
# -----------------------------------------------------------------------------
cat("\n=== LASSO ===\n")

x_mat <- as.matrix(x)
y_bin <- ifelse(y == "obese", 1, 0)

cvfit <- glmnet::cv.glmnet(x_mat, y_bin, family = "binomial", alpha = 1, nfolds = 10)

coef_mat <- as.matrix(coef(cvfit, s = "lambda.min"))
coef_df <- data.frame(
  gene = rownames(coef_mat),
  coef = coef_mat[, 1],
  stringsAsFactors = FALSE
)
coef_df <- coef_df %>% filter(gene != "(Intercept)")
lasso_selected <- coef_df$gene[coef_df$coef != 0]
write.csv(coef_df, file.path(out_data, "Fig11_LASSO_coefficients_lambda_min.csv"), row.names = FALSE)
write.csv(data.frame(gene = lasso_selected), file.path(out_data, "Fig11_LASSO_selected_genes.csv"), row.names = FALSE)

png(file.path(out_fig, "Fig11c_LASSO.png"), width = 2400, height = 1800, res = 300)
plot(cvfit, main = "LASSO cv.glmnet (10-fold)")
dev.off()

pdf(file.path(out_fig, "Fig11c_LASSO.pdf"), width = 7, height = 5)
plot(cvfit, main = "LASSO cv.glmnet (10-fold)")
dev.off()

# -----------------------------------------------------------------------------
# XGBoost
# -----------------------------------------------------------------------------
cat("\n=== XGBoost ===\n")

dtrain <- xgboost::xgb.DMatrix(data = x_mat, label = y_bin)
params <- list(
  objective = "binary:logistic",
  eval_metric = "logloss",
  max_depth = 6,
  eta = 0.1
)

xgb_fit <- xgboost::xgb.train(params = params, data = dtrain, nrounds = 20, verbose = 0)
imp_xgb <- xgboost::xgb.importance(model = xgb_fit)
write.csv(imp_xgb, file.path(out_data, "Fig11_XGBoost_importance.csv"), row.names = FALSE)

xgb_selected <- imp_xgb$Feature
write.csv(data.frame(gene = xgb_selected), file.path(out_data, "Fig11_XGBoost_selected_genes.csv"), row.names = FALSE)

p_xgb <- ggplot(imp_xgb, aes(x = reorder(Feature, Gain), y = Gain)) +
  geom_col(fill = "#b3de69") +
  coord_flip() +
  theme_bw(base_size = 12) +
  labs(title = "XGBoost feature importance", x = NULL, y = "Gain")

ggsave(file.path(out_fig, "Fig11d_XGBoost_importance.png"), p_xgb, width = 7, height = 5, dpi = 300)
ggsave(file.path(out_fig, "Fig11d_XGBoost_importance.pdf"), p_xgb, width = 7, height = 5)

# -----------------------------------------------------------------------------
# Intersection + Venn
# -----------------------------------------------------------------------------
sets <- list(
  RF = unique(rf_selected),
  SVM_RFE = unique(svm_selected),
  LASSO = unique(lasso_selected),
  XGBoost = unique(xgb_selected)
)

union_genes <- sort(unique(unlist(sets)))
set_sizes <- sapply(sets, length)
set_pct <- round(100 * set_sizes / length(union_genes), 1)

cat("\nSet sizes:\n")
print(set_sizes)

# 4-way intersection
key4 <- Reduce(intersect, sets)

used_methods <- names(sets)
key_genes <- key4

if (length(key_genes) == 0) {
  cat("No 4-way intersection; trying best 3-way intersection...\n")
  combs <- combn(names(sets), 3, simplify = FALSE)
  cand3 <- lapply(combs, function(m) Reduce(intersect, sets[m]))
  sizes3 <- sapply(cand3, length)
  best_idx <- which.max(sizes3)
  if (length(best_idx) == 0 || sizes3[best_idx] == 0) {
    cat("No 3-way intersection either; fallback to union of all methods.\n")
    key_genes <- union_genes
    used_methods <- names(sets)
  } else {
    key_genes <- cand3[[best_idx]]
    used_methods <- combs[[best_idx]]
  }
}

key_genes <- sort(unique(key_genes))

write.csv(data.frame(gene = key_genes), file.path(out_data, "Fig11_key_genes.csv"), row.names = FALSE)
write.csv(
  data.frame(
    method = names(sets),
    n = set_sizes,
    pct_of_union = set_pct,
    stringsAsFactors = FALSE
  ),
  file.path(out_data, "Fig11_method_set_sizes.csv"),
  row.names = FALSE
)
writeLines(key_genes, file.path(out_data, "Fig11_key_genes.txt"))

cat("\nKey genes (methods used: ", paste(used_methods, collapse = ", "), ")\n", sep = "")
print(key_genes)

# Venn with percent in category names
venn_sets <- sets
cat_names <- paste0(names(venn_sets), " (", set_sizes, ", ", set_pct, "%)")

venn_grob <- VennDiagram::venn.diagram(
  x = venn_sets,
  category.names = cat_names,
  filename = NULL,
  fill = c("#fb8072", "#80b1d3", "#fdb462", "#b3de69"),
  alpha = 0.6,
  cex = 1.1,
  cat.cex = 0.9,
  margin = 0.12
)

png(file.path(out_fig, "Fig11e_key_genes_venn.png"), width = 2400, height = 2000, res = 300)
grid::grid.newpage(); grid::grid.draw(venn_grob)
dev.off()

pdf(file.path(out_fig, "Fig11e_key_genes_venn.pdf"), width = 9, height = 7)
grid::grid.newpage(); grid::grid.draw(venn_grob)
dev.off()

cat("\nDone!\n")
