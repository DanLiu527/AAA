# ==============================================================================
# Fibro_3 和 ProtMac 加权签名评分（使用全部筛选后的基因）Cross-species Transcriptomic Projection
# 筛选条件：pct.1 > 0.5, pct.2 < 0.1
# ==============================================================================

library(Seurat)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(patchwork)

# -----------------------------------------------------------------------------
# 第一部分：获取 Fibro_3 和 ProtMac 的标记基因（全部筛选后）
# -----------------------------------------------------------------------------

Idents(aaa_filtered) <- aaa_filtered$celltype_simplified

# ========== Fibro_3 ==========
cat("=== Fibro_3 标记基因 ===\n")

fibro3_markers <- FindMarkers(aaa_filtered,
                              ident.1 = "Fibro3",
                              only.pos = TRUE,
                              logfc.threshold = 1,
                              min.pct = 0.25)

# 筛选条件：在 Fibro_3 中表达 >50%，在其他细胞中表达 <10%
fibro3_filtered <- fibro3_markers[fibro3_markers$pct.1 > 0.5 & fibro3_markers$pct.2 < 0.1, ]

cat(sprintf("筛选后基因数: %d\n", nrow(fibro3_filtered)))

if(nrow(fibro3_filtered) > 0) {
  fibro3_sorted <- fibro3_filtered[order(fibro3_filtered$avg_log2FC, decreasing = TRUE), ]
  fibro3_all_genes <- rownames(fibro3_sorted)
  fibro3_all_weights <- fibro3_sorted$avg_log2FC
  
  cat("\n所有 Fibro_3 标记基因 (pct.1 > 0.5, pct.2 < 0.1):\n")
  print(data.frame(
    Gene = fibro3_all_genes,
    logFC = round(fibro3_all_weights, 2),
    pct.1 = round(fibro3_sorted$pct.1, 3),
    pct.2 = round(fibro3_sorted$pct.2, 3)
  ))
} else {
  cat("警告: 没有满足条件的 Fibro_3 标记基因\n")
}

# ========== ProtMac ==========
cat("\n=== ProtMac 标记基因 ===\n")

protmac_markers <- FindMarkers(aaa_filtered,
                               ident.1 = "ProtMac",
                               only.pos = TRUE,
                               logfc.threshold = 1,
                               min.pct = 0.25)

protmac_filtered <- protmac_markers[protmac_markers$pct.1 > 0.5 & protmac_markers$pct.2 < 0.1, ]

cat(sprintf("筛选后基因数: %d\n", nrow(protmac_filtered)))

if(nrow(protmac_filtered) > 0) {
  protmac_sorted <- protmac_filtered[order(protmac_filtered$avg_log2FC, decreasing = TRUE), ]
  protmac_all_genes <- rownames(protmac_sorted)
  protmac_all_weights <- protmac_sorted$avg_log2FC
  
  cat("\n所有 ProtMac 标记基因 (pct.1 > 0.5, pct.2 < 0.1):\n")
  print(data.frame(
    Gene = protmac_all_genes,
    logFC = round(protmac_all_weights, 2),
    pct.1 = round(protmac_sorted$pct.1, 3),
    pct.2 = round(protmac_sorted$pct.2, 3)
  ))
} else {
  cat("警告: 没有满足条件的 ProtMac 标记基因\n")
}

# -----------------------------------------------------------------------------
# 第二部分：准备人类 bulk 数据
# -----------------------------------------------------------------------------

expr_matrix <- as.matrix(combat_expr)

# 样本分组
sample_names <- colnames(expr_matrix)
group_info <- ifelse(grepl("^Ctrl|Control", sample_names), "Normal", "AAA")
names(group_info) <- sample_names

# 只保留 Normal 和 AAA
keep_idx <- group_info %in% c("Normal", "AAA")
expr_matrix <- expr_matrix[, keep_idx]
group_info <- group_info[keep_idx]

cat(sprintf("\n人类数据: Normal = %d, AAA = %d\n", 
            sum(group_info == "Normal"), sum(group_info == "AAA")))

# -----------------------------------------------------------------------------
# 第三部分：Mouse → Human 同源转换
# -----------------------------------------------------------------------------

convert_to_human <- function(mouse_genes, weights, name) {
  if(length(mouse_genes) == 0) {
    cat(sprintf("%s: 无基因可映射\n", name))
    return(NULL)
  }
  
  human_genes <- toupper(mouse_genes)
  available <- human_genes %in% rownames(expr_matrix)
  
  result <- list(
    genes = human_genes[available],
    weights = weights[available],
    n_available = sum(available),
    n_total = length(mouse_genes)
  )
  
  cat(sprintf("%s: %d/%d genes mapped to human\n", name, result$n_available, result$n_total))
  
  if(result$n_available > 0) {
    mapping_df <- data.frame(
      Mouse = mouse_genes[available],
      Human = human_genes[available],
      logFC = round(weights[available], 2)
    )
    print(mapping_df)
  }
  
  return(result)
}

# Fibro_3 转换
fibro3_map <- NULL
if(exists("fibro3_all_genes") && length(fibro3_all_genes) > 0) {
  fibro3_map <- convert_to_human(fibro3_all_genes, fibro3_all_weights, "Fibro_3")
}

# ProtMac 转换
protmac_map <- NULL
if(exists("protmac_all_genes") && length(protmac_all_genes) > 0) {
  protmac_map <- convert_to_human(protmac_all_genes, protmac_all_weights, "ProtMac")
}

# -----------------------------------------------------------------------------
# 第四部分：计算加权签名评分（使用全部基因）
# -----------------------------------------------------------------------------

calculate_weighted_score <- function(valid_genes, valid_weights, expr_matrix) {
  expr_sub <- expr_matrix[valid_genes, ]
  score <- colSums(expr_sub * valid_weights)
  return(score)
}

# Fibro_3 评分
if(!is.null(fibro3_map) && fibro3_map$n_available >= 3) {
  fibro3_score <- calculate_weighted_score(
    fibro3_map$genes, fibro3_map$weights, expr_matrix
  )
} else {
  cat("Warning: Not enough Fibro_3 genes mapped\n")
  fibro3_score <- NULL
}

# ProtMac 评分
if(!is.null(protmac_map) && protmac_map$n_available >= 3) {
  protmac_score <- calculate_weighted_score(
    protmac_map$genes, protmac_map$weights, expr_matrix
  )
} else {
  cat("Warning: Not enough ProtMac genes mapped\n")
  protmac_score <- NULL
}

# -----------------------------------------------------------------------------
# 第五部分：统计分析
# -----------------------------------------------------------------------------

score_df <- data.frame(
  Sample = names(group_info),
  Group = as.character(group_info)
)

# 设置因子顺序：Normal 在前，AAA 在后
score_df$Group <- factor(score_df$Group, levels = c("Normal", "AAA"))

if(!is.null(fibro3_score)) {
  score_df$Fibro3 <- as.numeric(fibro3_score)
  normal_f3 <- score_df$Fibro3[score_df$Group == "Normal"]
  aaa_f3 <- score_df$Fibro3[score_df$Group == "AAA"]
  p_f3 <- wilcox.test(normal_f3, aaa_f3)$p.value
  
  cat("\n========== Fibro_3 结果（加权，全部基因）==========\n")
  cat(sprintf("Normal (n=%d): mean = %.4f ± %.4f\n", 
              length(normal_f3), mean(normal_f3), sd(normal_f3)))
  cat(sprintf("AAA (n=%d): mean = %.4f ± %.4f\n", 
              length(aaa_f3), mean(aaa_f3), sd(aaa_f3)))
  cat(sprintf("p = %.6f\n", p_f3))
}

if(!is.null(protmac_score)) {
  score_df$ProtMac <- as.numeric(protmac_score)
  normal_pm <- score_df$ProtMac[score_df$Group == "Normal"]
  aaa_pm <- score_df$ProtMac[score_df$Group == "AAA"]
  p_pm <- wilcox.test(normal_pm, aaa_pm)$p.value
  
  cat("\n========== ProtMac 结果（加权，全部基因）==========\n")
  cat(sprintf("Normal (n=%d): mean = %.4f ± %.4f\n", 
              length(normal_pm), mean(normal_pm), sd(normal_pm)))
  cat(sprintf("AAA (n=%d): mean = %.4f ± %.4f\n", 
              length(aaa_pm), mean(aaa_pm), sd(aaa_pm)))
  cat(sprintf("p = %.6f\n", p_pm))
}

# -----------------------------------------------------------------------------
# 第六部分：可视化（美化版，AAA 在后）
# -----------------------------------------------------------------------------

group_colors <- c("Normal" = "#8A9BB1", "AAA" = "#C0392B")

# 定义统一的美化主题
beautify_plot <- function(p, title, subtitle, y_label) {
  p +
    geom_boxplot(width = 0.5, alpha = 0.85, outlier.shape = 21, 
                 color = "black", linewidth = 0.4) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.7, 
                shape = 21, fill = "white", stroke = 0.3) +
    scale_fill_manual(values = group_colors) +
    labs(title = title, 
         subtitle = subtitle,
         x = NULL, y = y_label) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray30"),
      axis.text = element_text(color = "black", size = 10),
      axis.text.x = element_text(face = "bold"),
      axis.title.y = element_text(face = "bold", size = 10),
      panel.grid.major = element_line(color = "gray95", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
}

# Fibro_3 箱线图
if(!is.null(fibro3_score)) {
  p1 <- ggplot(score_df, aes(x = Group, y = Fibro3, fill = Group)) %>%
    beautify_plot(
      title = "A",
      subtitle = paste0("Fibro_3 weighted signature (", fibro3_map$n_available, 
                        " genes, pct.1>0.5, pct.2<0.1)\np = ", 
                        format(p_f3, scientific = TRUE, digits = 3)),
      y_label = "Weighted score"
    )
} else {
  p1 <- NULL
}

# ProtMac 箱线图
if(!is.null(protmac_score)) {
  p2 <- ggplot(score_df, aes(x = Group, y = ProtMac, fill = Group)) %>%
    beautify_plot(
      title = "B",
      subtitle = paste0("ProtMac weighted signature (", protmac_map$n_available, 
                        " genes, pct.1>0.5, pct.2<0.1)\np = ", 
                        format(p_pm, scientific = TRUE, digits = 3)),
      y_label = "Weighted score"
    )
} else {
  p2 <- NULL
}

# 组合图
if(!is.null(p1) && !is.null(p2)) {
  combined <- p1 + p2 +
    plot_annotation(
      title = "Validation of Fibro_3 and ProtMac cell states in human AAA",
      theme = theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5))
    )
  print(combined)
  ggsave("Figure_R2_CellState_Validation.pdf", combined, width = 8, height = 4.5, dpi = 300)
} else if(!is.null(p1)) {
  print(p1)
  ggsave("Fibro3_Weighted_Signature.pdf", p1, width = 5, height = 5, dpi = 300)
} else if(!is.null(p2)) {
  print(p2)
  ggsave("ProtMac_Weighted_Signature.pdf", p2, width = 5, height = 5, dpi = 300)
}

# -----------------------------------------------------------------------------
# 第七部分：保存结果
# -----------------------------------------------------------------------------
write.csv(score_df, "CellState_Weighted_Signatures_AllGenes.csv", row.names = FALSE)

cat("\n========== 分析完成 ==========\n")
cat(sprintf("Fibro_3: 使用 %d 个高特异性基因\n", ifelse(!is.null(fibro3_map), fibro3_map$n_available, 0)))
cat(sprintf("ProtMac: 使用 %d 个高特异性基因\n", ifelse(!is.null(protmac_map), protmac_map$n_available, 0)))



