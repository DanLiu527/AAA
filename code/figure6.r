# ==============================================================================
# GSE98278 腹主动脉瘤(AAA)数据分析 - 完整流程
# ==============================================================================

setwd("/home/data/liudan/AAA/GSE98278")

# 加载包
library(limma)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(patchwork)
library(ggpubr)

# ==============================================================================
# 1. 数据读取与预处理
# ==============================================================================

series_matrix <- read.table("GSE98278_Non-normalized_data.txt.gz", 
                            header = TRUE, sep = "\t", 
                            comment.char = "!", fill = TRUE, 
                            check.names = FALSE)

# 提取表达矩阵
expression_matrix <- series_matrix[, -1]
rownames(expression_matrix) <- series_matrix[, 1]

# 样本分组
sample_gsm <- colnames(expression_matrix)
sample_numbers <- as.numeric(gsub("GSM2590(\\d+)", "\\1", sample_gsm)) - 369

# 创建分组向量
group_disease <- character(length(sample_gsm))
group_size <- character(length(sample_gsm))
group_detailed <- character(length(sample_gsm))

for (i in seq_along(sample_numbers)) {
  num <- sample_numbers[i]
  if (num >= 1 & num <= 15) {
    group_disease[i] <- "elective"
    group_size[i] <- "intermediate"
    group_detailed[i] <- "elective_intermediate"
  } else if (num >= 16 & num <= 24) {
    group_disease[i] <- "elective"
    group_size[i] <- NA
    group_detailed[i] <- "elective"
  } else if (num >= 25 & num <= 32) {
    group_disease[i] <- "ruptured"
    group_size[i] <- NA
    group_detailed[i] <- "ruptured"
  } else if (num >= 33 & num <= 39) {
    group_disease[i] <- "elective"
    group_size[i] <- "large"
    group_detailed[i] <- "elective_large"
  } else if (num >= 40 & num <= 48) {
    group_disease[i] <- "ruptured"
    group_size[i] <- "large"
    group_detailed[i] <- "ruptured_large"
  }
}

group_disease <- factor(group_disease, levels = c("elective", "ruptured"))

# 样本信息
sample_info <- data.frame(
  Sample_ID = sample_gsm,
  Sample_Number = sample_numbers,
  Disease_Status = group_disease,
  Sample_Description = c(rep("elective-intermediate", 15), rep("elective", 9),
                         rep("ruptured", 8), rep("elective-large", 7), rep("ruptured-large", 9))
)

# ==============================================================================
# 2. 基因注释
# ==============================================================================

if (!require("illuminaHumanv4.db", quietly = TRUE)) {
  BiocManager::install("illuminaHumanv4.db")
}
library(illuminaHumanv4.db)

probe_ids <- rownames(expression_matrix)
gene_symbols <- mapIds(illuminaHumanv4.db, keys = probe_ids, column = "SYMBOL", 
                       keytype = "PROBEID", multiVals = "first")

# 保留有注释的探针，取每个基因表达最高的探针
expressed_probes <- !is.na(gene_symbols)
expression_filtered <- expression_matrix[expressed_probes, ]
gene_annotation <- data.frame(ProbeID = probe_ids[expressed_probes], 
                              GeneSymbol = gene_symbols[expressed_probes])

# 取每个基因表达最高的探针
gene_means <- rowMeans(expression_filtered, na.rm = TRUE)
unique_genes <- gene_annotation %>%
  mutate(MeanExpr = gene_means) %>%
  group_by(GeneSymbol) %>%
  slice(which.max(MeanExpr)) %>%
  ungroup()

expression_unique <- expression_filtered[unique_genes$ProbeID, ]
rownames(expression_unique) <- unique_genes$GeneSymbol

# ==============================================================================
# 3. 差异表达分析 (Wilcoxon检验)
# ==============================================================================

wilcox_results <- apply(expression_unique, 1, function(x) {
  elective_vals <- x[group_disease == "elective"]
  ruptured_vals <- x[group_disease == "ruptured"]
  if (length(elective_vals) > 1 & length(ruptured_vals) > 1) {
    test <- wilcox.test(elective_vals, ruptured_vals)
    return(c(p_value = test$p.value, median_diff = median(ruptured_vals) - median(elective_vals)))
  }
  return(c(p_value = NA, median_diff = NA))
})

wilcox_df <- as.data.frame(t(wilcox_results))
wilcox_df$Gene <- rownames(expression_unique)
wilcox_df$p_adjust <- p.adjust(wilcox_df$p_value, method = "fdr")
wilcox_sig <- wilcox_df %>% filter(p_adjust < 0.05, !is.na(p_value))

# ==============================================================================
# 4. Normal vs small_AAA vs large_AAA 分析
# ==============================================================================

# 提取三种状态的样本
analysis_samples <- sample_info$Sample_ID[sample_info$Disease_Status %in% c("Normal", "small_AAA", "large_AAA")]
analysis_groups <- sample_info$Disease_Status[sample_info$Disease_Status %in% c("Normal", "small_AAA", "large_AAA")]

analysis_expression <- expression_unique[, analysis_samples]

# 聚类分析
design <- model.matrix(~0 + factor(analysis_groups))
colnames(design) <- c("Normal", "large_AAA", "small_AAA")
fit <- lmFit(analysis_expression, design)
contrast.matrix <- makeContrasts(large_vs_normal = large_AAA - Normal,
                                 small_vs_normal = small_AAA - Normal,
                                 large_vs_small = large_AAA - small_AAA,
                                 levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# 提取显著差异基因
all_sig_genes <- unique(c(
  rownames(topTable(fit2, coef = "large_vs_normal", number = Inf, p.value = 0.05, lfc = 1)),
  rownames(topTable(fit2, coef = "small_vs_normal", number = Inf, p.value = 0.05, lfc = 1)),
  rownames(topTable(fit2, coef = "large_vs_small", number = Inf, p.value = 0.05, lfc = 1))
))

# ==============================================================================
# 5. 聚类热图
# ==============================================================================

clustering_data <- analysis_expression[all_sig_genes, ]
clustering_data_z <- t(scale(t(clustering_data)))

annotation_df <- data.frame(
  Disease_Status = factor(analysis_groups),
  row.names = colnames(clustering_data_z)
)

status_colors <- list(Disease_Status = c(Normal = "#2E8B57", small_AAA = "#FFA500", large_AAA = "#DC143C"))

pheatmap(clustering_data_z,
         main = "Differentially Expressed Genes in AAA",
         annotation_col = annotation_df,
         annotation_colors = status_colors,
         show_rownames = FALSE, show_colnames = TRUE,
         color = colorRampPalette(rev(brewer.pal(10, "RdBu")))(100),
         cluster_cols = TRUE, cluster_rows = FALSE,
         cutree_cols = 3, filename = "AAA_heatmap.pdf", width = 8, height = 10)

# ==============================================================================
# 6. 趋势基因分析
# ==============================================================================

# 提取聚类分配
pheatmap_result <- pheatmap(clustering_data_z, silent = TRUE)
pheatmap_clusters <- cutree(pheatmap_result$tree_col, k = 3)
annotation_df$Cluster <- factor(pheatmap_clusters, labels = c("Cluster_3", "Cluster_2", "Cluster_1"))

# 线性趋势分析
numeric_cluster <- as.numeric(annotation_df$Cluster)
trend_results <- apply(clustering_data_z, 1, function(x) {
  lm_model <- lm(x ~ numeric_cluster)
  return(c(coef = coef(lm_model)[2], p_value = summary(lm_model)$coefficients[2, 4]))
})

trend_df <- data.frame(Gene = rownames(clustering_data_z), 
                       t(trend_results), row.names = NULL)
trend_df$adj_p <- p.adjust(trend_df$p_value, method = "BH")
trend_sig <- trend_df %>% filter(adj_p < 0.05, abs(coef) > 0.3)

# ==============================================================================
# 7. COL10A1 - IGFBP6 组合风险评分
# ==============================================================================

if(all(c("COL10A1", "IGFBP6") %in% rownames(analysis_expression))) {
  risk_data <- data.frame(
    Sample = colnames(analysis_expression),
    Disease = analysis_groups,
    Cluster = annotation_df$Cluster,
    COL10A1 = as.numeric(analysis_expression["COL10A1", ]),
    IGFBP6 = as.numeric(analysis_expression["IGFBP6", ])
  )
  
  risk_data$COL10A1_Z <- scale(risk_data$COL10A1)
  risk_data$IGFBP6_Z <- scale(risk_data$IGFBP6)
  risk_data$Risk_Score <- risk_data$COL10A1_Z - risk_data$IGFBP6_Z
  
  # 箱线图
  p1 <- ggplot(risk_data, aes(x = Cluster, y = Risk_Score, fill = Cluster)) +
    geom_boxplot(alpha = 0.7) + geom_jitter(width = 0.2, alpha = 0.5) +
    scale_fill_manual(values = c("Cluster_1" = "#DC143C", "Cluster_2" = "#FFA500", "Cluster_3" = "#2E8B57")) +
    labs(title = "COL10A1 - IGFBP6 Risk Score", x = NULL, y = "Risk Score") +
    theme_minimal() + stat_compare_means(method = "anova", label = "p.format")
  
  # 散点图
  p2 <- ggplot(risk_data, aes(x = COL10A1, y = IGFBP6, color = Cluster)) +
    geom_point(size = 3, alpha = 0.7) + geom_smooth(method = "lm", se = FALSE) +
    scale_color_manual(values = c("Cluster_1" = "#DC143C", "Cluster_2" = "#FFA500", "Cluster_3" = "#2E8B57")) +
    labs(title = "COL10A1 vs IGFBP6 Expression") + theme_minimal()
  
  combined_plot <- p1 + p2 + plot_annotation(title = "COL10A1-IGFBP6 Risk Stratification")
  ggsave("COL10A1_IGFBP6_risk_score.pdf", combined_plot, width = 12, height = 5, dpi = 300)
  
  # 保存结果
  write.csv(risk_data, "risk_score_analysis.csv", row.names = FALSE)
}

# ==============================================================================
# 8. 保存结果
# ==============================================================================

write.csv(wilcox_sig, "differential_genes_wilcoxon.csv", row.names = FALSE)
write.csv(trend_sig, "trend_genes.csv", row.names = FALSE)
write.csv(annotation_df, "sample_clusters.csv")

cat("\n✅ 分析完成！\n")