# ==============================================================================
# 单细胞 RNA-seq 整合分析流程（两个人类 AAA 数据集）
# 数据集：GSE237230 (4 个病人，每个 2 个技术重复) 和 GSE166676 (6 个样本)
# 作者：根据审稿意见和批次效应定量评估（平均 R² < 0.05）确定无需 Harmony 整合
# ==============================================================================

# 加载必要的包
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# -----------------------------------------------------------------------------
# 第一部分：处理 GSE237230 数据集（10X 原始文件）
# -----------------------------------------------------------------------------
setwd("/home/data/liudan/AAA/GSE237230_RAW")
files <- list.files()
sample_ids <- unique(gsub("_(barcodes|features|matrix)\\.tsv\\.gz", "", files))

# 按病人分组（根据样本信息）
patient_mapping <- list(
  "AAA_patient_1" = c("GSM7597524_MUC14320", "GSM7597525_MUC14322"),
  "AAA_patient_2" = c("GSM7597526_MUC22896", "GSM7597527_MUC22897"),
  "AAA_patient_3" = c("GSM7597528_MUC22898", "GSM7597529_MUC22899"),
  "AAA_patient_4" = c("GSM7597522_22L002257", "GSM7597523_22L002258")
)

# 读取每个样本并合并技术重复
patient_list <- list()
for (patient in names(patient_mapping)) {
  samples <- patient_mapping[[patient]]
  obj_list <- list()
  for (s in samples) {
    # 假设每个样本已放入以样本名命名的子文件夹中
    data <- Read10X(s)
    obj <- CreateSeuratobject(data, project = s, min.cells = 3, min.features = 200)
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
    obj_list[[s]] <- obj
  }
  if (length(obj_list) > 1) {
    merged <- merge(obj_list[[1]], y = obj_list[-1])
  } else {
    merged <- obj_list[[1]]
  }
  merged$patient <- patient
  patient_list[[patient]] <- merged
}

# 合并所有病人（带病人标签）
a4_raw <- merge(patient_list[[1]], y = patient_list[-1], add.cell.ids = names(patient_list))

# 质控过滤
a4_raw[["percent.ribo"]] <- PercentageFeatureSet(a4_raw, pattern = "^RP[SL]")
a4_raw[["percent.hb"]] <- PercentageFeatureSet(a4_raw, pattern = "^HB[^(P)]")
a4 <- subset(a4_raw, 
             subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & 
               percent.mt < 20 & percent.hb < 5)

# 标准化、降维、初步聚类（用于独立检查，非最终）
a4 <- NormalizeData(a4) %>% 
  FindVariableFeatures() %>% 
  ScaleData() %>% 
  RunPCA()
a4 <- FindNeighbors(a4, dims = 1:30) %>% 
  FindClusters(resolution = 0.2) %>% 
  RunUMAP(dims = 1:30)

cat("GSE237230 处理完成，细胞数:", ncol(a4), "\n")

# -----------------------------------------------------------------------------
# 第二部分：处理 GSE166676 数据集（10X 原始文件）
# -----------------------------------------------------------------------------
setwd("/home/data/liudan/AAA/GSE166676_RAW")
samples <- c("AAA27", "AAA28", "AAA29", "AAA30", "AAA31", "AAA32")
seurat_list <- list()

for (s in samples) {
  data <- Read10X(file.path(".", s))
  obj <- CreateSeuratobject(counts = data, project = s, min.cells = 3, min.features = 200)
  seurat_list[[s]] <- obj
}

# 合并所有样本
a6_raw <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = samples, project = "GSE166676")

# 计算质控指标
a6_raw[["percent.mt"]] <- PercentageFeatureSet(a6_raw, pattern = "^MT-")
a6_raw[["percent.ribo"]] <- PercentageFeatureSet(a6_raw, pattern = "^RP[SL]")
a6_raw[["percent.hb"]] <- PercentageFeatureSet(a6_raw, pattern = "^HB[^(P)]")

# 过滤低质量细胞
a6 <- subset(a6_raw, 
             subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & 
               percent.mt < 10 & percent.hb < 5)

# 添加患者和疾病类型元数据
patient_map <- c("AAA27" = "AAA1", "AAA28" = "AAA2", "AAA29" = "AAA3",
                 "AAA30" = "AAA4", "AAA31" = "Normal1", "AAA32" = "Normal2")
a6$patient <- patient_map[a6$orig.ident]

type_map <- c("AAA1" = "AAA", "AAA2" = "AAA", "AAA3" = "AAA", "AAA4" = "AAA",
              "Normal1" = "Normal", "Normal2" = "Normal")
a6$type <- type_map[a6$patient]

cat("GSE166676 处理完成，细胞数:", ncol(a6), "\n")

# -----------------------------------------------------------------------------
# 第三部分：合并两个数据集（不进行 Harmony 整合，因批次效应微弱）
# -----------------------------------------------------------------------------
setwd("/home/data/liudan/AAA/merged-sc")

# 确保两个数据集的 metadata 列一致
# 删除 a6 中可能重复的 percent_ribo 列
if ("percent_ribo" %in% colnames(a6@meta.data)) {
  a6@meta.data <- a6@meta.data[, !colnames(a6@meta.data) %in% "percent_ribo"]
}

# 统一列名大小写
if ("Patient" %in% colnames(a6@meta.data)) {
  colnames(a6@meta.data)[colnames(a6@meta.data) == "Patient"] <- "patient"
}

# 添加 a4 中存在但 a6 缺失的列
missing_cols <- setdiff(colnames(a4@meta.data), colnames(a6@meta.data))
if (length(missing_cols) > 0) {
  for (col in missing_cols) {
    if (col == "sample") a6$sample <- a6$patient
    if (col == "dataset") a6$dataset <- "GSE166676"
    if (col == "sample_id") a6$sample_id <- paste0(a6$patient, "_GSE166676")
  }
}

# 统一列顺序
desired_order <- colnames(a4@meta.data)
a6@meta.data <- a6@meta.data[, desired_order]

# 统一数据类型
for (col in desired_order) {
  if (col %in% colnames(a4@meta.data) && col %in% colnames(a6@meta.data)) {
    if (is.character(a4@meta.data[[col]])) {
      a6@meta.data[[col]] <- as.character(a6@meta.data[[col]])
    }
    if (is.numeric(a4@meta.data[[col]])) {
      a6@meta.data[[col]] <- as.numeric(a6@meta.data[[col]])
    }
  }
}

# 取共同基因
common_genes <- intersect(rownames(a4), rownames(a6))
a4 <- a4[common_genes, ]
a6 <- a6[common_genes, ]

# 合并
merged_obj <- merge(a4, y = a6, add.cell.ids = c("GSE237230", "GSE166676"), project = "AAA_combined")
saveRDS(merged_obj, file = "AAA_combined_uniform.rds")
# ==============================================================================
# 整合数据集批次效应评估（两个 AAA 单细胞数据集）
# 数据集：GSE237230 (原 "AAA_data4") 和 GSE166676 (原 "AAA_dataset2")
# 目标：评估是否需要 Harmony 整合，并提供定量证据
# ==============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)

# -----------------------------------------------------------------------------
# 1. 读取已合并的 Seurat 对象
# -----------------------------------------------------------------------------
setwd("/home/data/liudan/AAA/merged-sc")
merged_obj <- readRDS("AAA_combined_uniform.rds")

# 查看原始 dataset 列的水平
cat("原始 dataset 水平:\n")
print(table(merged_obj$dataset))

# 重命名数据集水平：将 "AAA_data4" 改为 "GSE237230"，"AAA_dataset2" 改为 "GSE166676"
levels(merged_obj$dataset) <- c("GSE237230", "GSE166676")
cat("\n重命名后的 dataset 水平:\n")
print(table(merged_obj$dataset))

# -----------------------------------------------------------------------------
# 2. 基础标准化和 PCA（评估批次效应前）
# -----------------------------------------------------------------------------
# ==============================================================================
# 单细胞分析: 标签重映射与未矫正原始批次效应定量评估
merged_obj

# 打印修改前的分布，供控制台核对
cat("\n[当前] 原始元数据 dataset 分布情况:\n")
print(table(merged_obj$dataset))

merged_obj$dataset <- case_when(
  merged_obj$dataset == "AAA_data4"    ~ "GSE237230",
  merged_obj$dataset == "AAA_dataset2" ~ "GSE166676",
  TRUE                                 ~ as.character(merged_obj$dataset) # 防御性编程：防止其他潜在标签丢失
)
print(table(merged_obj$dataset))

# ==============================================================================
# 3. 规范化单细胞计算流：提取全局高变特征
# ==============================================================================
cat("\n>> 正在执行标准对数归一化与高变基因计算(n=2000)...\n")
merged_obj <- NormalizeData(merged_obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
merged_obj <- FindVariableFeatures(merged_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

# 中心化全矩阵（为 PCA 降维做底物准备）
merged_obj <- ScaleData(merged_obj, verbose = FALSE)

# ==============================================================================
# 4. 运行初始主成分分析 (Run PCA) 查看原始批次效应
# ==============================================================================
cat(">> 正在执行主成分降维(RunPCA)...")
merged_obj <- RunPCA(merged_obj, npcs = 30, verbose = FALSE) # 评估批次通常 30 个 PC 已经极其充分

# ==============================================================================
# 5. 高清发表级可视化：多维度平行质检
# ==============================================================================
batch_colors <- c("GSE237230" = "#1F77B4", "GSE166676" = "#FF7F0E")

# P1: 检查数据集来源（查看两个平台是否在空间中彻底分离）
p1 <- DimPlot(merged_obj, reduction = "pca", group.by = "dataset", cols = batch_colors, pt.size = 0.4) +
  labs(title = "PCA Layout: Uncorrected Batch Composition",
       subtitle = "Dataset distribution prior to alignment") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, face = "italic", hjust = 0.5, color = "gray30"),
        legend.position = "right")

p2 <- DimPlot(merged_obj, reduction = "pca", group.by = "type", pt.size = 0.4) +
  labs(title = "PCA Layout: Clinical Phenotype Spectrum",
       subtitle = "Biological orientation across samples") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        plot.subtitle = element_text(size = 9, face = "italic", hjust = 0.5, color = "gray30"),
        legend.position = "right")

# 联动组合拼接并打印输出
combined_qc_plot <- p1 + p2
print(combined_qc_plot)

# 保存高质量 PDF 质检文件，作为你在修回材料中论证“为什么必须做批次矫正”的依据
ggsave("Uncorrected_Initial_Batch_Effects_PCA.pdf", combined_qc_plot, width = 11, height = 4.8, dpi = 300)
cat("\n🎉【成功】标签转换完成，原始批次效应质检图已成功保存：Uncorrected_Initial_Batch_Effects_PCA.pdf\n")
# 提取前 10 个主成分得分
pca_scores <- Embeddings(merged_obj, reduction = "pca")[, 1:10]
batch <- merged_obj$dataset

# 多元方差分析 (MANOVA)
manova_res <- manova(pca_scores ~ batch)
p_manova <- summary(manova_res)$stats[1, "Pr(>F)"]
cat("\nMANOVA p-value (batch effect on first 10 PCs):", p_manova, "\n")

# 计算每个 PC 上批次解释的方差比例 (R²)
r2_list <- sapply(1:10, function(i) {
  summary(lm(pca_scores[, i] ~ batch))$r.squared
})
names(r2_list) <- paste0("PC", 1:10)
cat("\nR-squared of batch on each PC:\n")
print(round(r2_list, 4))
cat("Average R-squared:", round(mean(r2_list), 4), "\n")

# -----------------------------------------------------------------------------
# 5. 输出评估结论（供方法学引用）
# -----------------------------------------------------------------------------
if (mean(r2_list) < 0.05) {
  cat("\n结论：批次效应较弱（平均 R² < 0.05），无需进行 Harmony 等复杂批次校正。\n")
} else {
  cat("\n结论：批次效应较明显，建议使用 Harmony 进行整合。\n")
}

# -----------------------------------------------------------------------------
ElbowPlot(merged_obj,ndims = 50)
obj <- FindNeighbors(merged_obj, dims = 1:30, reduction = "pca")
obj <- FindClusters(obj, resolution = 0.2, cluster.name = "unintegrated_clusters")
obj <- RunUMAP(obj, dims = 1:30, reduction = "pca", reduction.name = "umap")
obj <- RunTSNE(obj, dims = 1:30, reduction = "pca", reduction.name = "tsne")
DimPlot(obj,group.by = "unintegrated_clusters", reduction = "umap",label=T)
DimPlot(obj,group.by = "unintegrated_clusters", reduction = "tsne",label=T)
DimPlot(obj, group.by = "type",reduction = "umap")
DimPlot(obj, group.by = "celltype",reduction = "umap",label = T)
DimPlot(obj, group.by = "patient",reduction = "umap")
obj <- JoinLayers(obj)
# 查看每个病人在不同聚类中的数量分布
table(obj$patient, obj$seurat_clusters)

# 查看每个聚类在病人中的比例
prop.table(table(obj$patient, obj$seurat_clusters), margin = 1)

markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
top10_markers <- markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)
write.csv(top10_markers, "a4top10_marker_genes.csv", row.names = FALSE)
DotPlot(obj,features = "CD3E")
VlnPlot(obj,features = "CD3E")
# 首先检查seurat_clusters的值
table(obj$seurat_clusters)
Idents(obj) <- "seurat_clusters"
DimPlot(obj,label = T)
# 重新定义cluster_annotations，确保它覆盖了所有的cluster
cluster_annotations <- c(
  "0" = "Keratinocyte",     # IGFBP2, TFF1 - 收缩型平滑肌细胞
  "1" = "T_Cells_CD8",          # IL32, CD3D, LCK - CD4+ T细胞
  "2" = "T_Cells_CD4",          # BANK1, FCRL1, PAX5 - 活化B细胞
  "3" = "B_Cells",      # GZMK, ITK, TIGIT - CD8+ T细胞
  "4" = "Macrophages",      # S100A8, S100A9, FCN1 - 经典单核细胞
  "5" = "Monocytes",      # SPP1, CCL3, IL1B - 炎症巨噬细胞
  "6" = "Endothelial_Arterial",          # NKG7, GNLY, PRF1 - NK细胞
  "7" = "Fibroblasts",      # SFRP2, SFRP4, APOD - 外膜成纤维细胞
  "8" = "NK_Cells",      # FXYD2, DEFB1, CLDN3 - 动脉内皮细胞
  "9" = "Vascular_SMC",      # LCN2, IFI27, SLPI - 静脉内皮细胞
  "10" = "B_Cells",     # VWF, SOX18, CDH5 - 毛细血管内皮细胞
  "11" = "Endothelial_Venous",    # MZB1, IGJ, IGLL5 - 浆细胞
  "12" = "Cycling_Cells",              # H2AFZ, RPS20 - 增殖细胞
  "13" = "Neutrophils",              # 消化酶基因 - 合成型平滑肌细胞
  "14" = "Endothelial_Capillary",              # KRT2, IVL - 周细胞
  "15" = "Plasma_Cells",              # LILRA4, CLEC4C - 浆细胞样树突状细胞
  "16" = "pDC",                         # LILRA4, PLD4 - 浆细胞样树突状细胞
  "17" = "Pericytes",                   # KRTDAP, RGS5 - 周细胞
  "18" = "Mast_Cells"            # TPSAB1, CPA3 - 肥大细胞
)
obj <- RenameIdents(obj, cluster_annotations)
obj$celltype <- as.character(Idents(obj))

DotPlot(obj,features = c("ACTA2","COL1A1","MYH11","PI16","IGFBP4"))
DimPlot(obj, group.by = "celltype",reduction = "umap")
DimPlot(obj, group.by = "type",reduction = "umap",label = T)
# 删除细胞类型为 "Pericytes" 的细胞
obj <- subset(obj, subset = celltype != "Pericytes")

# 查看删除后的细胞类型统计
table(obj$celltype)

table(obj$celltype)
colnames(obj@meta.data)
saveRDS(obj,"merged_anno.rds")
###
obj=readRDS("merged_anno.rds")

DimPlot(obj, group.by = "type",reduction = "umap")
DimPlot(obj, group.by = "celltype",reduction = "umap")
table(obj$celltype)
# ================================
library(plyr)
celltype_to_family <- c(
  "T_Cells_CD4"          = "T/NK",
  "T_Cells_CD8"          = "T/NK",
  "NK_Cells"             = "T/NK",
  "Monocytes"            = "Myeloid",
  "Macrophages"          = "Myeloid",
  "Neutrophils"          = "Myeloid",
  "pDC"                  = "Myeloid",
  "Mast_Cells"           = "Myeloid",
  "B_Cells"              = "B/Plasma",
  "Plasma_Cells"         = "B/Plasma",
  "Fibroblasts"          = "Fibroblasts",
  "Vascular_SMC"         = "VSMC",
  "Endothelial_Arterial" = "Endothelial",
  "Endothelial_Capillary"= "Endothelial",
  "Endothelial_Venous"   = "Endothelial",
  "Keratinocyte"         = "Epithelial_Cells",
  "Cycling_Cells"        = "Cycling_Cells"
)

obj$cellfamily <- plyr::mapvalues(
  obj$celltype,
  from = names(celltype_to_family),
  to   = celltype_to_family
)

table(obj$cellfamily)

# ==============================================================================
# 细胞类型标志基因气泡图（纵轴首字母排序，横轴 3 基因模块化对齐，保留完美配色）
# ==============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)

# -----------------------------------------------------------------------------
# 1. 核心优化：按照细胞类型首字母顺序重新排布列表（决定了 X 轴的模块顺序）
# -----------------------------------------------------------------------------
marker_list <- list(
  "B/Plasma"         = c("MS4A1", "MZB1", "JCHAIN"),
  "Cycling_Cells"    = c("MKI67", "TOP2A", "CENPF"),
  "Endothelial"      = c("PECAM1", "VWF", "CDH5"),
  "Epithelial_Cells" = c("EPCAM", "KRT8", "KRT18"),
  "Fibroblasts"      = c("COL1A1", "DCN", "PDGFRA"),
  "Myeloid"          = c("LYZ", "CD68", "C1QA"),
  "T/NK"             = c("CD3D", "NKG7", "GZMB"),
  "VSMC"             = c("TAGLN", "ACTA2", "MYH11")
)

ordered_genes <- unlist(marker_list, use.names = FALSE)
-----
  n_groups <- length(marker_list)
group_names <- names(marker_list)

group_positions <- data.frame(
  Group    = group_names,
  Start    = seq(1, by = 3, length.out = n_groups),
  End      = seq(3, by = 3, length.out = n_groups),
  Midpoint = seq(2, by = 3, length.out = n_groups)
)

# 垂直分隔线刚好划在每 3 个基因的交界处
vline_positions <- group_positions$End[-n_groups] + 0.5

available_families <- unique(aaa_human$cellfamily)
# 严格按照首字母排序，并用 rev 翻转，使其在 ggplot y 轴表现为正序从上到下
sorted_y_levels <- rev(sort(intersect(group_names, available_families)))
aaa_human$cellfamily <- factor(aaa_human$cellfamily, levels = sorted_y_levels)

# -----------------------------------------------------------------------------
# 4. 渲染基础气泡图（完全保留您的原生配色与图例微调）
# -----------------------------------------------------------------------------
p <- DotPlot(aaa_human, features = unique(ordered_genes), group.by = "cellfamily", assay = "RNA") +
  # 严格锁定原配色：浅灰 -> 蓝 -> 红
  scale_color_gradientn(colors = c("lightgrey", "#4DBBD5FF", "#E64B35FF"),
                        name = "Avg. Expression") +
  scale_size_continuous(name = "Percent Expressed (%)", range = c(1, 6)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold.italic", color = "black", size = 9.5),
    axis.text.y = element_text(size = 11, face = "bold", color = "black"),
    axis.line = element_line(linewidth = 0.3, color = "gray50"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9)
  ) +
  guides(
    color = guide_colorbar(barwidth = 0.5, barheight = 8),
    size = guide_legend(override.aes = list(shape = 16))
  )

group_label_df <- data.frame(
  x = group_positions$Midpoint,
  y = length(sorted_y_levels) + 0.6, # 将细胞大类的文字精确悬浮在矩阵最上方空隙
  label = group_positions$Group
)

p_final <- p +
  # 1. 注入虚线隔断，将 24 个基因整齐划分为 8 个功能方阵（每 3 个一间格）
  geom_vline(xintercept = vline_positions, linetype = "dashed", color = "gray85", linewidth = 0.4) +
  
  # 2. 在图表上方空间绘制对应的细胞大类归属标签（粗体，居中，不破坏原始坐标轴）
  geom_text(data = group_label_df, aes(x = x, y = y, label = label),
            angle = 30, hjust = 0, vjust = 0, size = 3, fontface = "bold", 
            color = "#222222", inherit.aes = FALSE) +
  
  # 3. 解除画布裁剪，防止上方悬浮的文字被边缘切断
  coord_cartesian(clip = "off") +
  theme(plot.margin = unit(c(18, 8, 5, 5), "mm")) # 腾出顶部空间留给倾斜的分组标签

# -----------------------------------------------------------------------------
# 6. 显示并安全落地保存
# -----------------------------------------------------------------------------
print(p_final)
ggsave("Figure1D_CellFamily_Aligned_DotPlot.pdf", p_final, width = 10.5, height = 5.2, dpi = 300)
DimPlot(obj, group.by = "type",reduction = "umap")
DimPlot(obj, group.by = "cellfamily",reduction = "umap",label = T)
DimPlot(obj, group.by = "cellfamily",reduction = "umap",label = T,split.by = "type")

DimPlot(obj, group.by = "dataset",reduction = "umap")
table(obj$cellfamily)
