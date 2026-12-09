## Selection of technical covariates for DEA model
# J Lundin
# Dec 8 2026

# Within each brain region, we correlated a non-redundant set of seven sample-level QC metrics 
# with the top ten expression principal components (Spearman's ρ, BH FDR < 0.05) and ranked the 
# metrics by variance-weighted r², so that the technical covariates for the final models would 
# be the ones most consistently associated with expression variation.

library(corrplot)
library(tidyverse)
library(synapser)
synLogin()


metrics_synid_input <- "syn76845876" # metrics file containing all picard metrics avaialble, rsem, samtools, etc by specimenID
rds_file <- "syn77540009" # "MSBB_md_counts_cqn_FINAL.rds" rds file containing metadata, cqn normalized counts (log2)


metrics <- read.csv(synGet(metrics_synid_input)$path, stringsAsFactors = FALSE) # metrics file containing all picard metrics avaialble, rsem, samtools, etc

rds_temp <- readRDS(synGet(rds_file)$path) # "MSBB_md_counts_cqn_FINAL.rds"
ls(rds_temp)
md_temp <- rds_temp$metadata
counts_temp <- rds_temp$counts
cqn_temp <- rds_temp$dge_cqn

cqn_E <- cqn_temp$E
md_metrics <- md_temp


rownames(metrics) <- metrics$specimenID
metrics2 <- metrics %>% select(-specimenID)

metrics2[] <- lapply(metrics2, function(x) as.numeric(as.character(x)))
metrics2 <- metrics2[, colSums(!is.na(metrics2)) > 0]
metrics2 <- metrics2[, sapply(metrics2, function(x) sd(x, na.rm = TRUE) > 0)]

metrics2$splice_ratio <- metrics2$Number.of.splices..Total/ metrics2$Uniquely.mapped.reads.number

try3 <- c(
      # "picard_PERCENT_DUPLICATION", # 1. Library Complexity & PCR Bias # highly correlated with both splice_ratio (+) and Uniquely.mapped.reads.. (-)
      "Number.of.input.reads", # 2. Sequencing Depth
     # "samtools_insert_size_average", # 3. RNA Integrity & Fragmentation
     # "samtools_insert_size_standard_deviation", # 3. RNA Integrity & Fragmentation
     "Average.mapped.length", # 3. RNA Integrity & Fragmentation
      "Uniquely.mapped.reads..", # 4. Alignment Efficiency & Contamination - 
     # "X..of.reads.mapped.to.multiple.loci", # 5. Multi-Mapping / Paralog & rRNA Carryover, -0.983 correlations with Uniquely.mapped.reads..
      "cutadapt_percent_trimmed", # 6. Adapter Dimers & Over-Trimming
      "X..of.reads.unmapped..too.short", # 6. Adapter Dimers & Over-Trimming
      "Mismatch.rate.per.base...", # 7. Base-Call Quality & Sequencing Chemistry
      "splice_ratio") # 8. gDNA Contamination vs. Intronic Reads


setdiff(try3, colnames(metrics2))
metrics3 <- metrics2[,try3]

# 1. Compute correlation matrix (handle missing values safely)
#cor_mat3 <- cor(metrics3, use = "pairwise.complete.obs")
#canCorPairs(metrics3)
# 2. Plot clustered heatmap
#corrplot(
#  cor_mat3,
#  method = "color",          # Solid color tiles instead of circles
#  type = "full",             # Full square matrix (needed for hclust)
#  order = "hclust",          # Group correlated metrics together
#  hclust.method = "ward.D2", # Crisp cluster blocks
#  tl.col = "black",          # Label color
#  tl.cex = 0.45,             # Shrink labels to fit 100 metrics
#  tl.srt = 45,               # Rotate top labels 45 degrees
#  col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(200)
#)



## ---- Settings ----
n_pcs      <- 10
n_genes    <- 5000        # most variable genes used for PCA; Inf = all expressed genes
cor_method <- "spearman"  # robust to skewed metrics / outlier samples
fdr        <- 0.05

table(md_metrics$tissue2)
tissue_var <- unique(md_metrics$tissue2)

for (l in 1:length(tissue_var)){
  
tissue_var2 <- tissue_var[l]
id_tissue <- md_metrics$specimenID[md_metrics$tissue2 == tissue_var[l]]

print(tissue_var[l])
cqn_E_forPCs <- as.data.frame(cqn_E)
md_cts <- cqn_E_forPCs[,colnames(cqn_E_forPCs) %in% md_metrics$specimenID]
common <- intersect(colnames(cqn_E_forPCs), rownames(metrics3))
meta       <- metrics3[match(common, rownames(metrics3)), ]

md_cts <- md_cts[,id_tissue]
meta <- meta[id_tissue,] 

## ---- PCA ----
rv  <- apply(md_cts, 1, var)
top <- order(rv, decreasing = TRUE)[seq_len(min(n_genes, length(rv)))]
pca <- prcomp(t(md_cts[top, ]), center = TRUE, scale. = FALSE)
pve <- pca$sdev^2 / sum(pca$sdev^2)

n_pcs     <- min(n_pcs, ncol(pca$x))
pcs       <- pca$x[, seq_len(n_pcs), drop = FALSE]
pve_top   <- pve[seq_len(n_pcs)]
pc_labels <- sprintf("PC%d (%.1f%%)", seq_len(n_pcs), 100 * pve_top)

## ---- Metrics: numeric, non-constant, enough data ----
m <- meta[, sapply(meta, is.numeric), drop = FALSE]
m <- m[, apply(m, 2, function(x) sum(!is.na(x)) >= 10 && sd(x, na.rm = TRUE) > 0),
       drop = FALSE]
message(ncol(m), " numeric metrics tested")

## ---- Correlate each metric with each PC ----
r <- p <- matrix(NA_real_, ncol(m), n_pcs,
                 dimnames = list(colnames(m), pc_labels))
for (i in seq_len(ncol(m))) {
  for (j in seq_len(n_pcs)) {
    ok <- complete.cases(m[[i]], pcs[, j])
    ct <- suppressWarnings(
      cor.test(m[[i]][ok], pcs[ok, j], method = cor_method, exact = FALSE)
    )
    r[i, j] <- unname(ct$estimate)
    p[i, j] <- ct$p.value
  }
}
padj <- matrix(p.adjust(p, "BH"), nrow(p), dimnames = dimnames(p))

## ---- Rank metrics ----
# weighted_r2: r^2 with each PC, weighted by that PC's % variance explained,
# so association with PC1 counts more than association with PC9.
summary_tbl <- data.frame(
  metric      = rownames(r),
  weighted_r2 = as.vector((r^2) %*% pve_top) / sum(pve_top),
  max_abs_r   = apply(abs(r), 1, max),
  best_pc     = colnames(r)[apply(abs(r), 1, which.max)],
  n_sig_pcs   = rowSums(padj < fdr)
)
summary_tbl <- summary_tbl[order(-summary_tbl$weighted_r2), ]
print(tissue_var[l])
print(tissue_var[l])
print(tissue_var[l])
print(summary_tbl, row.names = FALSE, digits = 3)
write.csv(summary_tbl, paste("qc_metrics_vs_PCs_",tissue_var[l],"_summary.csv", sep=""), row.names = FALSE)


## ---- Plot: metrics (ranked) x PCs, r printed, non-significant blanked ----
ord <- summary_tbl$metric
pdf(paste("qc_metrics_vs_PCs_",tissue_var[l],".pdf",sep=""), width = 10, height = max(6, 0.22 * length(ord) + 3))
corrplot(r[ord, , drop = FALSE],
         method        = "color",
         col           = COL2("RdBu", 200),
         addCoef.col   = "black",
         number.cex    = 0.5,
         number.digits = 2,
         p.mat         = padj[ord, , drop = FALSE],
         sig.level     = fdr,
         insig         = "blank",
         tl.col        = "black",
         tl.cex        = 0.6,
         tl.srt        = 45,
         cl.ratio      = 0.1,
         mar           = c(0, 0, 2, 0),
         title         = sprintf("%s: QC metrics vs expression PCs (%s r; blank = BH FDR >= %.2f)",
                                 tissue_var[l], cor_method, fdr))
dev.off()




## ---- Correlate each metric with every other metric (using cor.test) ----
n_m <- ncol(m)
C <- p_m <- matrix(NA_real_, n_m, n_m,
                   dimnames = list(colnames(m), colnames(m)))
diag(C) <- 1
diag(p_m) <- 0

for (i in seq_len(n_m - 1)) {
  for (j in (i + 1):n_m) {
    ok <- complete.cases(m[[i]], m[[j]])
    ct_m <- suppressWarnings(
      cor.test(m[[i]][ok], m[[j]][ok], method = cor_method, exact = FALSE)
    )
    C[i, j]   <- C[j, i]   <- unname(ct_m$estimate)
    p_m[i, j] <- p_m[j, i] <- ct_m$p.value
  }
}

# Optional: BH-adjusted p-values across unique pairs
padj_m <- matrix(NA_real_, n_m, n_m, dimnames = dimnames(p_m))
ut <- upper.tri(p_m)
padj_m[ut] <- p.adjust(p_m[ut], method = "BH")
padj_m[lower.tri(padj_m)] <- t(padj_m)[lower.tri(padj_m)]

## ---- List highly correlated pairs ----
thr <- 0.6
idx <- which(abs(C) >= thr & upper.tri(C), arr.ind = TRUE)
pairs <- data.frame(
  var1 = rownames(C)[idx[, 1]],
  var2 = colnames(C)[idx[, 2]],
  r    = C[idx],
  p    = p_m[idx],
  padj = padj_m[idx]
)
pairs <- pairs[order(-abs(pairs$r)), ]
print("Correlate each metric with every other metric")
print(pairs, row.names = FALSE, digits = 3)
}

## review top 3-4 metrics consistent across all tissues evaluated to select candidates for final model
