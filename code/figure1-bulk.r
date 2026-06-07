# ==============================================================================
# 完整分析流程：GSE183464 + GSE202267 整合分析
# ==============================================================================
# 内容：
#   1. GSE202267: Raw Counts → TMM-FPKM
#   2. GSE183464: 读取预处理的 log2(FPKM)
#   3. 合并两个数据集
#   4. ComBat 批次校正
#   5. limma 差异分析
#   6. PCA 可视化
#   7. GO/KEGG 富集分析
# ==============================================================================

# 加载必要的R包
library(edgeR)
library(limma)
library(sva)
library(ggplot2)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(patchwork)
library(tibble)
# ==============================================================================
# Part 1: GSE202267 - Raw Counts 转 TMM-FPKM
# ==============================================================================

cat("\n========== Part 1: GSE202267 处理 ==========\n")

# 1.1 读取 raw counts
counts_raw <- read.csv("/home/data/liudan/AAA/bulk/GSE202267_GEO_TAA_AAA_readcounts.csv", 
                       stringsAsFactors = FALSE)
counts_raw <- counts_raw[!duplicated(counts_raw$Gene), ]
rownames(counts_raw) <- counts_raw$Gene

# 提取数值列
num_cols <- sapply(counts_raw, is.numeric)
counts <- counts_raw[, num_cols, drop = FALSE]
rownames(counts) <- rownames(counts_raw)

cat("原始基因数:", nrow(counts), "\n")

# 1.2 可选：剔除 TAA 样本（如果不需要）
# counts <- counts[, !grepl("TAA", colnames(counts))]

# 1.3 获取基因长度（外显子去重合并总长）
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
exons_by_gene <- exonsBy(txdb, by = "gene")
gene_lengths_raw <- sum(width(reduce(exons_by_gene)))
cat("基因长度获取:", length(gene_lengths_raw), "个基因\n")

# 1.4 Symbol 映射
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = names(gene_lengths_raw),
                       column = "SYMBOL",
                       keytype = "ENTREZID",
                       multiVals = "first")

gene_map <- data.frame(
  ENTREZID = names(gene_symbols),
  SYMBOL = as.character(gene_symbols),
  stringsAsFactors = FALSE
) %>% na.omit()
gene_map_clean <- gene_map[!duplicated(gene_map$SYMBOL), ]
gene_lengths_named <- gene_lengths_raw[gene_map_clean$ENTREZID]
names(gene_lengths_named) <- gene_map_clean$SYMBOL

# 1.5 匹配基因
common <- intersect(rownames(counts), names(gene_lengths_named))
counts_sub <- counts[common, , drop = FALSE]
lengths_sub <- as.numeric(gene_lengths_named[common])
cat("匹配后基因数:", nrow(counts_sub), "\n")

# 1.6 构建 DGEList 并过滤
counts_mat <- matrix(as.numeric(as.matrix(counts_sub)), nrow = nrow(counts_sub))
rownames(counts_mat) <- rownames(counts_sub)
colnames(counts_mat) <- colnames(counts_sub)

dge <- DGEList(counts = counts_mat)
# 1.7 TMM 归一化
dge <- calcNormFactors(dge, method = "TMM")

# 1.8 计算 FPKM
fpkm_202267 <- rpkm(dge, gene.length = lengths_sub)
fpkm_202267 <- as.data.frame(fpkm_202267)

# 1.9 提取 Control 和 AAA（剔除 TAA）
# 假设列顺序：Control1-4, TAA1-4, AAA1-4
fpkm_202267 <- fpkm_202267[, c(1:4, 9:12)]
colnames(fpkm_202267) <- c(paste0("Ctrl_", 1:4), paste0("AAA_", 1:4))

# 1.10 log2 转换
fpkm_202267_log <- log2(fpkm_202267 + 0.1)

cat("GSE202267 处理完成: ", nrow(fpkm_202267_log), "基因, ", ncol(fpkm_202267_log), "样本\n")

# ==============================================================================
# Part 2: GSE183464 - 读取预处理的 log2(FPKM)
# ==============================================================================

cat("\n========== Part 2: GSE183464 处理 ==========\n")
# ---------------------------
# 1. 设置工作目录 & 文件列表
# ---------------------------
setwd("/home/data/liudan/AAA/GSE183464_RAW")
files <- list.files(pattern = "*.txt.gz")

# ---------------------------
# 2. 定义读取单个文件函数（UTF-16，去重）
# ---------------------------
read_file_utf16_unique <- function(file) {
  df <- read.delim(file, header = TRUE, sep = "\t", fileEncoding = "UTF-16", stringsAsFactors = FALSE)
  df <- df[!duplicated(df$gene_name), ]          # 去掉重复基因行
  df <- df[!is.na(df$gene_name), ]               # 去掉空值
  colnames(df) <- c("Gene", tools::file_path_sans_ext(file))
  return(df)
}

# ---------------------------
# 3. 批量读取并合并
# ---------------------------
all_data <- read_file_utf16_unique(files[1])
for (i in 2:length(files)) {
  tmp <- read_file_utf16_unique(files[i])
  all_data <- merge(all_data, tmp, by = "Gene", all = TRUE)
}

# 设置 Gene 为行名
expr_matrix <- all_data %>% column_to_rownames(var = "Gene")

# ---------------------------
# 4. 删除全零行
# ---------------------------
expr_matrix <- expr_matrix[rowSums(expr_matrix, na.rm = TRUE) != 0, ]

# ---------------------------
# 5. log2(FPKM + 1) 转换
# ---------------------------
fpkm_183464_log <- log2(expr_matrix + 0.1)
# 请替换为实际路径
fpkm_183464_log <- read.csv("/home/data/liudan/AAA/bulk/merge/fpkm_183464_log.csv", row.names = 1)

# 重命名列
colnames(fpkm_183464_log) <- c(paste0("AAA_", 1:7), paste0("Ctrl_", 1:7))

cat("GSE183464: ", nrow(fpkm_183464_log), "基因, ", ncol(fpkm_183464_log), "样本\n")

# ==============================================================================
# Part 3: 合并两个数据集
# ==============================================================================

cat("\n========== Part 3: 合并数据集 ==========\n")

# 3.1 取公共基因
common_genes <- intersect(rownames(fpkm_202267_log), rownames(fpkm_183464_log))
cat("公共基因数:", length(common_genes), "\n")

# 3.2 提取公共基因
fpkm_202267_common <- fpkm_202267_log[common_genes, ]
fpkm_183464_common <- fpkm_183464_log[common_genes, ]

# 3.3 添加数据集标签
colnames(fpkm_202267_common) <- paste0(colnames(fpkm_202267_common), "_GSE202267")
colnames(fpkm_183464_common) <- paste0(colnames(fpkm_183464_common), "_GSE183464")

# 3.4 合并
combined_expr <- cbind(fpkm_202267_common, fpkm_183464_common)
cat("合并后矩阵维度:", dim(combined_expr), "\n")

# ==============================================================================
# Part 4: 构建样本信息
# ==============================================================================

sample_info <- data.frame(
  sample = colnames(combined_expr),
  group = ifelse(grepl("^AAA|^AAA_", colnames(combined_expr)), "AAA", "Ctrl"),
  batch = ifelse(grepl("_GSE202267$", colnames(combined_expr)), "GSE202267", "GSE183464")
)
rownames(sample_info) <- sample_info$sample
sample_info$group <- factor(sample_info$group, levels = c("Ctrl", "AAA"))
sample_info$batch <- factor(sample_info$batch)

cat("\n样本分组统计:\n")
print(table(sample_info$group, sample_info$batch))

# ==============================================================================
# Part 5: ComBat 批次校正
# ==============================================================================

cat("\n========== Part 5: 批次校正 ==========\n")

combat_expr <- ComBat(
  dat = as.matrix(combined_expr),
  batch = sample_info$batch,
  mod = model.matrix(~ group, data = sample_info),
  par.prior = TRUE,
  prior.plots = FALSE
)

cat("批次校正完成\n")
setwd("/home/data/liudan/AAA/paper/revise/bulk")
write.csv(combat_expr, "combat_expr.csv", row.names = FALSE)

# ==============================================================================
# Part 6: limma 差异分析
# ==============================================================================

cat("\n========== Part 6: 差异分析 ==========\n")

design <- model.matrix(~ group, data = sample_info)
fit <- lmFit(combat_expr, design)
fit <- eBayes(fit)

deg <- topTable(fit, coef = "groupAAA", number = Inf, adjust.method = "BH")

deg_clean <- data.frame(
  Gene = rownames(deg),
  logFC = deg$logFC,
  AveExpr = deg$AveExpr,
  P.Value = deg$P.Value,
  adj.P.Val = deg$adj.P.Val,
  row.names = NULL
)
setwd("/home/data/liudan/AAA/paper/revise/bulk")
# 保存结果
write.csv(deg_clean, "bulk_DEG_AAAvsCtrl.csv", row.names = FALSE)

up <- sum(deg_clean$logFC > 1 & deg_clean$adj.P.Val < 0.05)
down <- sum(deg_clean$logFC < -1 & deg_clean$adj.P.Val < 0.05)
cat("上调基因数:", up, "\n")
cat("下调基因数:", down, "\n")

# ==============================================================================
# Part 7: PCA 可视化--figure1A
# ==============================================================================

cat("\n========== Part 7: PCA 图 ==========\n")

# 基于显著差异基因
sig_genes <- deg_clean$Gene[deg_clean$adj.P.Val < 0.05 & abs(deg_clean$logFC) > 1]
expr_sig <- combat_expr[rownames(combat_expr) %in% sig_genes, ]

pca_result <- prcomp(t(expr_sig), scale. = TRUE, center = TRUE)
var_explained <- 100 * (pca_result$sdev^2 / sum(pca_result$sdev^2))
pc1_var <- round(var_explained[1], 1)
pc2_var <- round(var_explained[2], 1)

pca_df <- data.frame(
  PC1 = pca_result$x[, 1],
  PC2 = pca_result$x[, 2],
  Group = sample_info$group,
  Batch = sample_info$batch
)

group_colors <- c("Ctrl" = "#2E86AB", "AAA" = "#A23B72")
batch_shapes <- c("GSE183464" = 16, "GSE202267" = 17)

pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2)) +
  geom_point(aes(color = Group, shape = Batch), size = 4, alpha = 0.85) +
  stat_ellipse(aes(color = Group, fill = Group), 
               geom = "polygon", alpha = 0.1, level = 0.95, show.legend = FALSE) +
  scale_color_manual(name = "Group", values = group_colors) +
  scale_fill_manual(values = group_colors) +
  scale_shape_manual(name = "Dataset", values = batch_shapes) +
  labs(title = "PCA of AAA Transcriptome (Based on Significant DEGs)",
       subtitle = paste0(length(sig_genes), " DEGs (|logFC| > 1, adj.P.Val < 0.05)"),
       x = paste0("PC1 (", pc1_var, "%)"),
       y = paste0("PC2 (", pc2_var, "%)")) +
  theme_bw() +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"))

ggsave("PCA_Significant_DEGs.pdf", pca_plot, width = 9, height = 6, dpi = 300)
print(pca_plot)
# ==============================================================================
# Part 8: GO/KEGG 富集分析 (仅上调基因，标准阈值)figure1B-C
# ==============================================================================

cat("\n========== Part 8: 富集分析 (仅上调基因) ==========\n")

library(RColorBrewer)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)

# 筛选显著上调基因 (logFC > 1, adj.P.Val < 0.05)
up_genes <- deg_clean$Gene[deg_clean$logFC > 1 & deg_clean$adj.P.Val < 0.05]
cat("上调基因数:", length(up_genes), "\n")

if (length(up_genes) >= 5) {
  
  # 转换 Entrez ID
  entrez_up <- bitr(up_genes, fromType = "SYMBOL", 
                    toType = "ENTREZID", OrgDb = org.Hs.eg.db, drop = TRUE)
  cat("成功转换 Entrez ID 数:", nrow(entrez_up), "\n")
  
  # ========== GO BP 富集 ==========
  go_bp <- enrichGO(gene = entrez_up$ENTREZID,
                    OrgDb = org.Hs.eg.db,
                    ont = "BP",
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.2,
                    readable = TRUE)
  cat("GO BP 显著条目数:", nrow(go_bp), "\n")
  
  # ========== GO CC 富集 ==========
  go_cc <- enrichGO(gene = entrez_up$ENTREZID,
                    OrgDb = org.Hs.eg.db,
                    ont = "CC",
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.2,
                    readable = TRUE)
  cat("GO CC 显著条目数:", nrow(go_cc), "\n")
  
  # ========== GO MF 富集 ==========
  go_mf <- enrichGO(gene = entrez_up$ENTREZID,
                    OrgDb = org.Hs.eg.db,
                    ont = "MF",
                    pAdjustMethod = "BH",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.2,
                    readable = TRUE)
  cat("GO MF 显著条目数:", nrow(go_mf), "\n")
  
  # ========== KEGG 富集 ==========
  kegg <- enrichKEGG(gene = entrez_up$ENTREZID,
                     organism = "hsa",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.2)
  if (!is.null(kegg) && nrow(kegg) > 0) {
    kegg <- setReadable(kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    cat("KEGG 显著通路数:", nrow(kegg), "\n")
  } else {
    cat("KEGG 无显著通路\n")
  }
  
  # 保存完整结果
  if (nrow(go_bp) > 0) write.csv(as.data.frame(go_bp), "GO_BP_enrichment.csv", row.names = FALSE)
  if (nrow(go_cc) > 0) write.csv(as.data.frame(go_cc), "GO_CC_enrichment.csv", row.names = FALSE)
  if (nrow(go_mf) > 0) write.csv(as.data.frame(go_mf), "GO_MF_enrichment.csv", row.names = FALSE)
  if (!is.null(kegg) && nrow(kegg) > 0) write.csv(as.data.frame(kegg), "KEGG_enrichment.csv", row.names = FALSE)
  
  # ========== 美化函数 ==========
  beautify_enrichplot <- function(plot, title = "", subtitle = "") {
    plot +
      theme_minimal(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
        plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
        axis.title = element_text(face = "bold", size = 12),
        axis.text = element_text(size = 11),
        legend.title = element_text(face = "bold", size = 11),
        legend.text = element_text(size = 10),
        panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(fill = NA, color = "gray80", linewidth = 0.5),
        plot.background = element_rect(fill = "white", color = NA)
      ) +
      labs(title = title, subtitle = subtitle)
  }
  
  # ========== GO BP Dotplot (TOP10) ==========
  if (nrow(go_bp) > 0) {
    go_bp_plot <- dotplot(go_bp, showCategory = 10, 
                          color = "p.adjust", size = "Count") +
      scale_color_gradient(low = "red", high = "blue", 
                           name = "Adjusted P-value",
                           limits = c(0, 0.05)) +
      scale_size_continuous(name = "Gene Count", range = c(3, 8))
    
    go_bp_plot <- beautify_enrichplot(go_bp_plot, 
                                      title = "GO Biological Process Enrichment",
                                      subtitle = paste("Top 10 enriched pathways |", nrow(go_bp), "terms"))
    
    ggsave("GO_BP_dotplot.pdf", go_bp_plot, width = 12, height = 8)
    ggsave("GO_BP_dotplot.png", go_bp_plot, width = 12, height = 8, dpi = 300)
    print(go_bp_plot)
    cat("GO BP 图已保存\n")
  }
  
  # ========== GO CC Dotplot (TOP10) ==========
  if (nrow(go_cc) > 0) {
    go_cc_plot <- dotplot(go_cc, showCategory = 10, 
                          color = "p.adjust", size = "Count") +
      scale_color_gradient(low = "red", high = "blue", 
                           name = "Adjusted P-value",
                           limits = c(0, 0.05)) +
      scale_size_continuous(name = "Gene Count", range = c(3, 8))
    
    go_cc_plot <- beautify_enrichplot(go_cc_plot,
                                      title = "GO Cellular Component Enrichment",
                                      subtitle = paste("Top 10 enriched terms |", nrow(go_cc), "terms"))
    
    ggsave("GO_CC_dotplot.pdf", go_cc_plot, width = 12, height = 8)
    ggsave("GO_CC_dotplot.png", go_cc_plot, width = 12, height = 8, dpi = 300)
    print(go_cc_plot)
    cat("GO CC 图已保存\n")
  }
  
  # ========== GO MF Dotplot (TOP10) ==========
  if (nrow(go_mf) > 0) {
    go_mf_plot <- dotplot(go_mf, showCategory = 10, 
                          color = "p.adjust", size = "Count") +
      scale_color_gradient(low = "red", high = "blue", 
                           name = "Adjusted P-value",
                           limits = c(0, 0.05)) +
      scale_size_continuous(name = "Gene Count", range = c(3, 8))
    
    go_mf_plot <- beautify_enrichplot(go_mf_plot,
                                      title = "GO Molecular Function Enrichment",
                                      subtitle = paste("Top 10 enriched terms |", nrow(go_mf), "terms"))
    
    ggsave("GO_MF_dotplot.pdf", go_mf_plot, width = 12, height = 8)
    ggsave("GO_MF_dotplot.png", go_mf_plot, width = 12, height = 8, dpi = 300)
    print(go_mf_plot)
    cat("GO MF 图已保存\n")
  }
  
  # ========== KEGG Dotplot (TOP10) ==========
  if (!is.null(kegg) && nrow(kegg) > 0) {
    kegg_plot <- dotplot(kegg, showCategory = 10,
                         color = "p.adjust", size = "Count") +
      scale_color_gradient(low = "red", high = "blue",
                           name = "Adjusted P-value",
                           limits = c(0, 0.05)) +
      scale_size_continuous(name = "Gene Count", range = c(3, 8))
    
    kegg_plot <- beautify_enrichplot(kegg_plot,
                                     title = "KEGG Pathway Enrichment",
                                     subtitle = paste("Top 10 enriched pathways |", nrow(kegg), "terms"))
    
    ggsave("KEGG_dotplot.pdf", kegg_plot, width = 12, height = 8)
    ggsave("KEGG_dotplot.png", kegg_plot, width = 12, height = 8, dpi = 300)
    print(kegg_plot)
    cat("KEGG 图已保存\n")
  }
  
  # ========== 统计汇总 ==========
  cat("\n========== 富集分析统计汇总 ==========\n")
  cat("输入上调基因数:", length(up_genes), "\n")
  cat("成功转换 Entrez ID:", nrow(entrez_up), "\n")
  cat("GO BP 显著条目:", nrow(go_bp), "\n")
  cat("GO CC 显著条目:", nrow(go_cc), "\n")
  cat("GO MF 显著条目:", nrow(go_mf), "\n")
  if (!is.null(kegg) && nrow(kegg) > 0) cat("KEGG 显著通路:", nrow(kegg), "\n")
  
} else {
  cat("上调基因不足5个，跳过富集分析\n")
}

cat("\n========== 富集分析完成 ==========\n")
###figure1I
# ==============================================================================
# MCP-counter 反卷积分析（直接使用 combat_expr）
# ==============================================================================
# 说明：
#   - 输入：ComBat 校正后的 log2(FPKM+0.1) 矩阵 combat_expr
#   - 方法：使用 IOBR 包 deconvo_tme 进行 MCP-counter 反卷积
#   - 由于 combat_expr 已消除批次差异，可直接合并运行，无需分数据集
#   - 输出成纤维细胞丰度箱线图（Figure 1I）及统计检验结果
# ==============================================================================
setwd("/home/data/liudan/AAA/paper/revise/bulk")
# 确保已加载 IOBR 包（若未安装则取消注释）
# if (!require("IOBR")) install.packages("IOBR")
library(IOBR)
library(dplyr)
library(ggplot2)
library(ggpubr)

expr_mat <- as.matrix(combat_expr)
# 确保基因名为大写（IOBR 要求）
rownames(expr_mat) <- toupper(rownames(expr_mat))

mcp_all <- deconvo_tme(eset = expr_mat, method = "mcpcounter", scale_mrna = TRUE)

# ------------------------------
# 3. 添加样本分组信息
# ------------------------------
# sample_info 已在前面定义，包含 group 和 batch
mcp_all$Sample <- mcp_all$ID
mcp_all$Group <- sample_info$group[match(mcp_all$Sample, sample_info$sample)]
mcp_all$Batch <- sample_info$batch[match(mcp_all$Sample, sample_info$sample)]

# 检查是否成功匹配
if (any(is.na(mcp_all$Group))) {
  warning("部分样本分组匹配失败，请检查 sample_info 的样本名格式。")
}

# ------------------------------
# 4. 提取成纤维细胞分数
# ------------------------------
fibro_col <- grep("Fibroblast", colnames(mcp_all), value = TRUE, ignore.case = TRUE)[1]
if (is.na(fibro_col)) stop("未找到 Fibroblasts 列，请检查 MCP-counter 输出")
mcp_all$Fibroblasts <- mcp_all[[fibro_col]]

# ------------------------------
# 5. 箱线图（Figure 1I）
# ------------------------------
group_colors <- c("Ctrl" = "#2E86AB", "AAA" = "#A23B72")

p <- ggplot(mcp_all, aes(x = Group, y = Fibroblasts, fill = Group)) +
  geom_boxplot(width = 0.6, alpha = 0.85, outlier.shape = NA, color = "black", linewidth = 0.6) +
  geom_jitter(width = 0.15, size = 2.5, shape = 21, color = "black", fill = "white", stroke = 0.4, alpha = 0.75) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "Fibroblast Abundance in AAA Tissues",
    subtitle = "MCP-counter deconvolution (ComBat-corrected expression)",
    x = NULL,
    y = "MCP-counter Score"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray30"),
    axis.title.y = element_text(face = "bold", size = 11),
    axis.text = element_text(color = "black", size = 10),
    legend.position = "none"
  ) +
  stat_compare_means(method = "t.test", label = "p.format", label.x = 1.35, size = 3.8)

# 保存图形
ggsave("Figure_1I_MCPcounter_Fibroblasts.pdf", p, width = 5, height = 5.5)
ggsave("Figure_1I_MCPcounter_Fibroblasts.png", p, width = 5, height = 5.5, dpi = 300)
print(p)

# ------------------------------
# 6. 统计检验
# 提取两组 MCP-counter 分数
ctrl_scores <- mcp_all$Fibroblasts[mcp_all$Group == "Ctrl"]
aaa_scores  <- mcp_all$Fibroblasts[mcp_all$Group == "AAA"]

# 执行 Mann‑Whitney U 检验
test_result <- wilcox.test(ctrl_scores, aaa_scores, exact = FALSE)
p_value <- test_result$p.value

# 输出结果
cat(sprintf("Mann-Whitney U test p-value = %.6f\n", p_value))

# ------------------------------
# 7. 保存完整结果
# ------------------------------
write.csv(mcp_all, "MCPcounter_Results_combat.csv", row.names = FALSE)
cat("\n分析完成！输出文件：Figure_1I_MCPcounter_Fibroblasts.pdf, MCPcounter_Results_combat.csv\n")
