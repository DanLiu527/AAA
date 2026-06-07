library(SingleCellExperiment)
library(scMerge)
library(scater)

# 设置工作目录
setwd("/home/data/liudan/AAA/GSE239620_RAW")
list.files()
# 获取所有文件
files <- list.files()

# 提取唯一的样本ID
sample_ids <- unique(gsub("_(barcodes|features|matrix)\\.tsv\\.gz", "", files))
print(sample_ids)
# 创建函数来整理文件
organize_10x_files <- function(sample_ids) {
  for (sample_id in sample_ids) {
    # 创建样本目录
    dir.create(sample_id, showWarnings = FALSE)
    
    # 找到该样本的三个文件
    barcodes_file <- grep(paste0(sample_id, "_barcodes.tsv.gz"), files, value = TRUE)
    features_file <- grep(paste0(sample_id, "_features.tsv.gz"), files, value = TRUE)
    matrix_file <- grep(paste0(sample_id, "_matrix.mtx.gz"), files, value = TRUE)
    
    # 检查文件是否存在
    if (length(barcodes_file) == 1 & length(features_file) == 1 & length(matrix_file) == 1) {
      # 复制文件到样本目录（保持原始文件名不变）
      file.copy(barcodes_file, file.path(sample_id, "barcodes.tsv.gz"))
      file.copy(features_file, file.path(sample_id, "features.tsv.gz"))
      file.copy(matrix_file, file.path(sample_id, "matrix.mtx.gz"))
      
      cat("已整理样本:", sample_id, "\n")
    } else {
      cat("警告: 样本", sample_id, "文件不完整\n")
    }
  }
}

# 执行文件整理
organize_10x_files(sample_ids)
library(Seurat)

# 现在可以正确读取每个样本了
seurat_list <- list()

for (sample_id in sample_ids) {
  sample_dir <- file.path(".", sample_id)
  
  # 检查目录是否存在且包含三个必要文件
  if (dir.exists(sample_dir)) {
    required_files <- c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
    if (all(file.exists(file.path(sample_dir, required_files)))) {
      
      cat("正在读取样本:", sample_id, "\n")
      
      # 读取10X数据
      data <- Read10X(data.dir = sample_dir)
      
      # 创建Seurat对象
      seurat_obj <- CreateSeuratObject(
        counts = data,
        project = sample_id,
        min.cells = 3,
        min.features = 200
      )
      
      # 添加样本信息
      seurat_obj$sample <- sample_id
      seurat_obj$orig.ident <- sample_id
      
      # 计算线粒体基因比例
      seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
      
      # 添加到列表
      seurat_list[[sample_id]] <- seurat_obj
      
      cat("成功读取:", sample_id, 
          "- 细胞数:", ncol(seurat_obj), 
          "- 基因数:", nrow(seurat_obj), "\n")
    }
  }
}
# 检查所有样本的细胞数量分布
cell_counts <- sapply(seurat_list, ncol)
gene_counts <- sapply(seurat_list, nrow)

cat("=== 样本概览 ===\n")
sample_summary <- data.frame(
  Sample = names(seurat_list),
  Cells = cell_counts,
  Genes = gene_counts,
  Mean_Genes_per_Cell = round(sapply(seurat_list, function(x) mean(x$nFeature_RNA)), 1),
  Mean_UMI_per_Cell = round(sapply(seurat_list, function(x) mean(x$nCount_RNA)), 1),
  Mean_MT_Percent = round(sapply(seurat_list, function(x) mean(x$percent.mt)), 2)
)

print(sample_summary)
# 步骤2: 计算每个细胞的线粒体基因百分比
aaa_mouse[["percent.mt"]] <- PercentageFeatureSet(aaa_mouse, pattern = "^mt-")
# 注意：Seurat的PercentageFeatureSet函数默认就是使用 pattern = "^MT-"，
# 但对于小鼠，我们需要明确指定小写的 "^mt-"

# 步骤3: 可视化质控指标
# 绘制每个细胞的基因数、UMI数和线粒体百分比

# 数据质量控制
# 设置质控阈值
min_genes <- 200    # 最少表达基因数
max_genes <- 5000   # 最多表达基因数（避免双细胞）
max_mt <-10       # 最大线粒体基因百分比

# 对每个样本应用质控
seurat_list_filtered <- list()

for (sample_id in names(seurat_list)) {
  cat("正在质控样本:", sample_id, "\n")
  
  seurat_obj <- seurat_list[[sample_id]]
  
  # 应用质控过滤
  seurat_filtered <- subset(seurat_obj, 
                            subset = nFeature_RNA > min_genes & 
                              nFeature_RNA < max_genes & 
                              percent.mt < max_mt)
  
  cat("质控前细胞数:", ncol(seurat_obj), 
      " | 质控后细胞数:", ncol(seurat_filtered), 
      " | 过滤比例:", round(1 - ncol(seurat_filtered)/ncol(seurat_obj), 3)*100, "%\n")
  
  seurat_list_filtered[[sample_id]] <- seurat_filtered
}

# 检查质控后样本情况
cell_counts_filtered <- sapply(seurat_list_filtered, ncol)
cat("\n=== 质控后样本概览 ===\n")
print(data.frame(
  Sample = names(seurat_list_filtered),
  Cells_After_QC = cell_counts_filtered,
  Retention_Rate = round(cell_counts_filtered/cell_counts, 3)*100
))

# 数据标准化和特征选择

aaa_mouse_filtered <- subset(aaa_mouse, 
                             subset = nFeature_RNA > 200 & 
                               nFeature_RNA < 6000 & 
                               percent.mt < 20)
VlnPlot(aaa_mouse_filtered, features = "percent.mt")

cat("=== 合并后数据概览 ===\n")
cat("总细胞数:", ncol(seurat_merged), "\n")
cat("总基因数:", nrow(seurat_merged), "\n")
cat("样本分布:\n")
print(table(seurat_merged$sample))
seurat_merged=aaa_mouse_filtered
# 对合并后的数据进行标准化
seurat_merged <- NormalizeData(seurat_merged, 
                               normalization.method = "LogNormalize", 
                               scale.factor = 10000)

# 识别高变基因
seurat_merged <- FindVariableFeatures(seurat_merged, 
                                      selection.method = "vst", 
                                      nfeatures = 2000)

# 数据缩放
seurat_merged <- ScaleData(seurat_merged, 
                           verbose = FALSE)

# 主成分分析
seurat_merged <- RunPCA(seurat_merged, 
                        verbose = FALSE)

# 检查主成分
cat("\n=== PCA分析 ===\n")
print(seurat_merged[["pca"]], dims = 1:5, nfeatures = 5)

# 可视化PCA结果
ElbowPlot(seurat_merged, ndims = 100)

# 细胞聚类
seurat_merged <- FindNeighbors(seurat_merged, 
                               dims = 1:30)

library(clustree)

resolutions <- c(seq(0.1, 1.0, by = 0.1))
for (res in resolutions) {
  col_name <- paste0("res_", res)
  seurat_merged <- FindClusters(seurat_merged, resolution = res, cluster.name = col_name)
  n_clusters <- length(unique(seurat_merged@meta.data[[col_name]]))
  cat(sprintf("分辨率 %.1f: %d 个聚类\n", res, n_clusters))
}
p_clustree <- clustree(seurat_merged, prefix = "res_") +
  scale_x_continuous(breaks = resolutions) +
  labs(title = "Cluster Stability Across Resolutions",
       subtitle = "Mouse AAA single-cell data (0.05 to 1.0)") +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9)
  )

print(p_clustree)
clustree(seurat_merged, prefix = "res_")
ggsave("Clustree.pdf", width = 12, height = 10)
ggsave("Clustree_All_Cells.pdf", p_clustree, width = 14, height = 12, dpi = 300)

Idents(seurat_merged)="res_0.5"
# 非线性降维
seurat_merged <- RunUMAP(seurat_merged, 
                         dims = 1:30,
                         reduction = "pca")

# 使用您提供的简化样本注释
sample_annotations <- data.frame(
  GSM_ID = c("GSM7668963", "GSM7668964", "GSM7668965", 
             "GSM7668966", "GSM7668967", "GSM7668968"),
  Sample_Name = c("NA", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III"),
  Pathology_Type = c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III")
)

# 将样本注释添加到Seurat对象
seurat_merged$pathology_type <- NA

for(i in 1:nrow(sample_annotations)) {
  sample_pattern <- paste0(sample_annotations$GSM_ID[i], "_", sample_annotations$Sample_Name[i])
  cells_in_sample <- which(seurat_merged$sample == sample_pattern)
  seurat_merged$pathology_type[cells_in_sample] <- sample_annotations$Pathology_Type[i]
}
# 验证注释
print("病理类型分布:")
table(seurat_merged$pathology_type)
# 先进行基础标准化
seurat_merged=JoinLayers(seurat_merged)
markers <- FindAllMarkers(seurat_merged, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
top15_markers <- markers %>%
  group_by(cluster) %>%
  top_n(n = 15, wt = avg_log2FC)
write.csv(top15_markers, "top15_marker_res0.5.csv", row.names = FALSE)
DotPlot(seurat_merged,features = "Cd3d")
DimPlot(seurat_merged, 
        reduction = "umap", 
        group.by = "pathology_type")
saveRDS(seurat_merged,"GSE239620_mouse.rds")
seurat_merged=aaa_mouse
# 2. 按细胞聚类着色
DimPlot(seurat_merged, reduction = "umap",label = T)
immune_genes <- c("Cd3d", "Cd8a", "Cd8b1", "Trac", "Lef1", "Bcl11b")
bcell_genes <- c("Cd79a", "Ms4a1", "Cd19")
fibroblast_genes <- c("Pdgfrb", "Col1a1", "Fap", "Acta2",'Lum', 'Dcn', 'Col1a2', 'Postn', 'Pdgfra')
macrophage_genes <- c("Aif1", "C1qa", "Fcer1g", "Msr1")
dendritic_cell_genes <- c("Itgax", "Csf1r", "Cd11c",'Cd209a', 'H2-Ab1', 'Itgax')
VSMC = c('Acta2', 'Tagln', 'Myh11', 'Cnn1',"Igfbp4","Cox4i2")
Endothelial = c('Pecam1', 'Cdh5', 'Clnd5', 'Egfl7')
Macrophage = c('Adgre1', 'C1qa', 'C1qb', 'C1qc', 'Aif1')
Monocyte=c('Cd3d', 'Cd3e', 'Cd3g', 'Trac')
NK_CELL = c('Nkg7', 'Klrb1c', 'Klre1', 'Gzma')
seurat_merged=aaa_mouse_filtered
DotPlot(seurat_merged,features = "Col10a1")

DotPlot(seurat_merged,features = immune_genes)
DotPlot(seurat_merged,features = dendritic_cell_genes)
DotPlot(seurat_merged,features = macrophage_genes)
DotPlot(seurat_merged,features =VSMC)
DotPlot(seurat_merged,features =fibroblast_genes)
DotPlot(seurat_merged,features =NK_CELL)
DotPlot(seurat_merged,features =Endothelial)
table(seurat_merged$seurat_clusters)
cluster_annotations <- c(
  "0" = "B_cells",
  "1" = "VSMC",  
  "2" = "CD8_Tcells",
  "3" = "Fibroblasts_1",
  "4" = "Tissue-Resident Macrophages", 
  "5" = "Fibroblasts_2",
  "6" = "Inflammatory Monocytes/Macrophages",
  "7" = "Neutrophils",
  "8" = "Tregs",
  "9" = "Fibroblasts_3",
  "10" = "NK/NKT",  
  "11" = "DCs",
  "12" = "Mesenchymal Progenitor Cells",
  "13" = "VSMC_2", 
  "14" = "Proliferating Cells",
  "15" = "Fibroblasts_4",
  "16" = "NK",
  "17" = "Endothelial Cells",  # 需要进一步确认
  "18" = "γδ T cells",
  "19" = "Plasma Cells",  # Trdc, Il17a
  "20" = "M2-like",
  "21" = "Schwann Cells", 
  "22" = "Memory_CD8T",
  "23" = "Proliferating Cells",  # 神经相关标记
  "24" = "VSMC_3",
  "25" = "Lymphatic Endothelial Cells",
  "26" = "Schwann Cells",
  "27" = "pDC",  # 浆样树突状细胞(Siglech)
  "28" = "Adipocytes",
  "29" = "Plasma Cells",  # 
  "30" = "Adipocytes"
)
# 应用细胞类型注释
obj <- seurat_merged
obj <- RenameIdents(obj, cluster_annotations)
obj$celltype <- as.character(Idents(obj))

# 使用您的大类映射方案
celltype_to_family <- c(
  # T/NK细胞大类
  "CD8_Tcells" = "T/NK",
  "Memory_CD8T" = "T/NK", 
  "Tregs" = "T/NK",
  "NK/NKT" = "T/NK",
  "NK" = "T/NK",
  "γδ T cells" = "T/NK",
  # 髓系细胞大类
  "Tissue-Resident Macrophages" = "Myeloid",
  "Inflammatory Monocytes/Macrophages" = "Myeloid", 
  "Neutrophils" = "Myeloid",
  "DCs" = "Myeloid",
  "pDC" = "Myeloid",
  "M2-like" = "Myeloid",
  # B/浆细胞大类
  "B_cells" = "B/Plasma",
  "Plasma Cells" = "B/Plasma",
  # 成纤维细胞大类
  "Fibroblasts_1" = "Fibroblasts",
  "Fibroblasts_2" = "Fibroblasts",
  "Fibroblasts_3" = "Fibroblasts", 
  "Fibroblasts_4" = "Fibroblasts",
  # 血管细胞大类
  "Endothelial Cells" = "Endothelial",
  "Lymphatic Endothelial Cells" = "Endothelial", 
  # VSMC大类
  "VSMC" = "VSMC",
  "VSMC_2" = "VSMC",
  "VSMC_3" = "VSMC",
  # 其他细胞类型
  "Mesenchymal Progenitor Cells" = "Mesenchymal_Progenitor",
  "Proliferating Cells" = "Proliferating Cells",
  "Schwann Cells" = "Other", 
  "Adipocytes" = "Other"
)

# 应用大类注释
obj$cellfamily <- plyr::mapvalues(
  obj$celltype,
  from = names(celltype_to_family),
  to = celltype_to_family
)

# 检查大类分布
cat("细胞大类分布:\n")
table(obj$cellfamily)

# 可视化
p1 <- DimPlot(obj, 
              group.by = "celltype", 
              reduction = "umap",
              label = TRUE,
              repel = TRUE,
              label.size = 3) +
  ggtitle("细胞亚群注释")

p2 <- DimPlot(obj, 
              group.by = "cellfamily", 
              reduction = "umap",
              label = TRUE,
              repel = TRUE) +
  ggtitle("细胞大类注释")


# 按病理类型分组可视化
if("pathology_type" %in% colnames(obj@meta.data)) {
  DimPlot(obj, 
          group.by = "cellfamily",
          split.by = "pathology_type",
          reduction = "umap",
          ncol = 2) +
    ggtitle("不同病理类型的细胞大类分布")
}

# 保存结果
saveRDS(obj, "GSE239620_mouse_anno.rds")
aaa_mouse <- obj

# 可选：删除Other类别（如果需要）
# aaa_mouse <- subset(aaa_mouse, subset = cellfamily != "Other")

cat("注释完成！文件已保存为: GSE239620_mouse_anno.rds\n")
# 应用大类注释
aaa_mouse$cellfamily <- plyr::mapvalues(
  aaa_mouse$celltype,
  from = names(celltype_to_family),
  to = celltype_to_family
)
# 检查大类分布
table(aaa_mouse$cellfamily)

# 可视化大类注释
DimPlot(aaa_mouse, 
        group.by = "cellfamily", 
        reduction = "umap",
        label = TRUE,
        repel = TRUE) +
  ggtitle("细胞大类注释")
DimPlot(aaa_mouse, 
        group.by = "cellfamily", 
        reduction = "umap")
colnames(aaa_mouse@meta.data)
# 按条件分组可视化
DimPlot(aaa_mouse, 
        group.by = "cellfamily",
        split.by = "sample",
        reduction = "umap") +
  ggtitle("AAA vs Normal 细胞大类分布")
# 方法1：使用subset函数删除Other类别
aaa_mouse_clean <- subset(aaa_mouse, subset = cellfamily != "Other")

# 删除Other后的大类UMAP
DimPlot(aaa_mouse_clean, 
        group.by = "cellfamily", 
        reduction = "umap",
        label = TRUE,
        repel = TRUE) +
  ggtitle("删除Other类别后 - 细胞大类分布")
colnames(aaa_mouse_clean@meta.data)
table(aaa_mouse_clean$cellfamily)
# 按条件分组
DimPlot(aaa_mouse_clean, 
        group.by = "cellfamily",
        split.by = "pathology_type",
        reduction = "umap",
        ncol = 2) +
  ggtitle("AAA vs Normal - 细胞大类分布")
# 详细的细胞比例分析
saveRDS(aaa_mouse_clean,"GSE239620_mouse_anno.rds")

Idents(aaa_mouse)="seurat_clusters"
table(aaa_mouse$seurat_clusters)
cluster_annotations <- c(
  "0" = "B",
  "1" = "VSMC_1",  # 需要进一步确认
  "2" = "T/NK_1",
  "3" = "Fibro_1",
  "4" = "Macro_1", 
  "5" = "Fibro_2",
  "6" = "Macro_2",
  "7" = "Neutro",
  "8" = "T/NK_2",
  "9" = "Fibro_3",
  "10" = "T/NK_3",  
  "11" = "DCs",
  "12" = "MPC",
  "13" = "VSMC_2", 
  "14" = "Prolif_1",
  "15" = "Fibro_4",
  "16" = "T/NK_4",
  "17" = "Endo_1",  # 需要进一步确认
  "18" = "T/NK_5",
  "19" = "Plasma_1",  # Trdc, Il17a
  "20" = "Macro_3",
  "21" = "Neural_1", 
  "22" = "T/NK_6",
  "23" = "Prolif_2",  # 神经相关标记
  "24" = "VSMC_3",
  "25" = "Endo_2",
  "26" = "Neural_2",
  "27" = "pDC",  # 浆样树突状细胞(Siglech)
  "28" = "Adipo_1",
  "29" = "Plasma_2",  # 
  "30" = "Adipo_2"
)
# 应用细胞类型注释
obj <- aaa_mouse
obj <- RenameIdents(obj, cluster_annotations)
obj$cellshort <- as.character(Idents(obj))
DimPlot(obj, 
        group.by = "seurat_clusters", 
        reduction = "umap",
        label = TRUE,
        repel = TRUE,
        label.size = 3) +
  ggtitle("细胞亚群注释")
DimPlot(obj, 
        group.by = "cellshort", 
        reduction = "umap",
        label = TRUE,
        repel = TRUE,
        label.size = 3) +
  ggtitle("细胞亚群注释")

saveRDS(obj,"GSE239620_mouse_anno2.rds")






# 准备基因集
hallmark_sets <- msigdbr(species = "Mus musculus", category = "H")
gene_sets <- split(hallmark_sets$gene_symbol, hallmark_sets$gs_name)

# 伪批量表达矩阵
pseudo <- AggregateExpression(fibro, assays = "RNA", slot = "data", 
                              group.by = "pathology_type", return.seurat = FALSE)$RNA

# 运行GSVA
gsva_res <- gsva(as.matrix(pseudo), gene_sets, method = "gsva", kcdf = "Gaussian")

# 热图
pathway_order <- c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III")
gsva_ordered <- gsva_res[, pathway_order]

# 选择变化最大的30条通路
top_pathways <- names(sort(apply(gsva_ordered, 1, function(x) diff(range(x))), decreasing = TRUE))[1:30]

pheatmap(gsva_ordered[top_pathways, ], scale = "row",
         color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
         main = "Hallmark Pathway Enrichment", filename = "figures/gsva_heatmap.pdf",
         width = 10, height = 12)
