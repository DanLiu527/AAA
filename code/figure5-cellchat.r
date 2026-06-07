# ==============================================================================
# CellChat分析 -AAA数据集

library(CellChat)
library(Seurat)
library(ggplot2)
library(patchwork)
setwd("/home/data/liudan/AAA/GSE239620_RAW/Cellchat/")
aaa_mouse=readRDS("/home/data/liudan/AAA/GSE239620_RAW/figure/GSE239620_mouse_anno.rds")

# 1. 定义要移除的细胞类型
cells_to_remove <- c("Adipocytes", "Schwann Cells", "Proliferating Cells")

# 2. 创建新的亚数据集（保留其他细胞）
aaa_filtered <- subset(aaa_mouse, 
                       subset = cellshort %in% cells_to_remove,
                       invert = TRUE)
DimPlot(aaa_filtered, 
        reduction = "umap",
        group.by = "cellshort",
        label = FALSE,
        pt.size = 0.5) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_line(color = "gray50", linewidth = 0.4),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "gray70", linewidth = 0.5)
  )

# 3. 验证过滤结果
# 查看过滤后的细胞类型分布
table(aaa_filtered$celltype_modified)

library(dplyr)

aaa_filtered$celltype_simplified <- case_when(
  # 合并VSMC
  aaa_filtered$celltype_modified %in% c("VSMC", "VSMC_2", "VSMC_3") ~ "VSMC",
  
  # 重命名EndoMT
  aaa_filtered$celltype_modified == "Mesenchymal Progenitor Cells" ~ "EndoMT",
  
  # 简写其他细胞类型
  aaa_filtered$celltype_modified == "B_cells" ~ "B",
  aaa_filtered$celltype_modified == "CD8_Tcells" ~ "CD8T",
  aaa_filtered$celltype_modified == "DCs" ~ "DC",
  aaa_filtered$celltype_modified == "Endothelial Cells" ~ "EC",
  aaa_filtered$celltype_modified == "Fibroblasts_1" ~ "Fibro1",
  aaa_filtered$celltype_modified == "Fibroblasts_2" ~ "Fibro2",
  aaa_filtered$celltype_modified == "Fibroblasts_3" ~ "Fibro3",
  aaa_filtered$celltype_modified == "Fibroblasts_4" ~ "Fibro4",
  aaa_filtered$celltype_modified == "Lymphatic Endothelial Cells" ~ "EC",
  aaa_filtered$celltype_modified == "ProtMac" ~ "ProtMac",###修正
  aaa_filtered$celltype_modified == "M2 Macro" ~ "InfMac",
  aaa_filtered$celltype_modified == "Memory_CD8T" ~ "CD8T",
  aaa_filtered$celltype_modified == "Neutrophils" ~ "Neutro",
  aaa_filtered$celltype_modified == "NK" ~ "NK",
  aaa_filtered$celltype_modified == "NK/NKT" ~ "NK",
  aaa_filtered$celltype_modified == "pDC" ~ "pDC",
  aaa_filtered$celltype_modified == "Plasma Cells" ~ "Plasma",
  aaa_filtered$celltype_modified == "Resident Macro" ~ "ResMac",
  aaa_filtered$celltype_modified == "Tregs" ~ "Treg",
  aaa_filtered$celltype_modified == "γδ T cells" ~ "gdT",
  
  # 默认情况
  TRUE ~ as.character(aaa_filtered$celltype_modified)
)



DimPlot(aaa_filtered,group.by = "celltype_simplified",label = T)
# ---------------cellchat
data.input <- GetAssayData(aaa_filtered, assay = "RNA", slot = "data")
meta <- aaa_filtered@meta.data
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "cellshort")

# 设置数据库
CellChatDB <- CellChatDB.mouse
cellchat@DB <- CellChatDB

# -----------------------------------------------------------------------------
# 3. 预处理
# -----------------------------------------------------------------------------
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# -----------------------------------------------------------------------------
# 4. 计算通讯概率
# -----------------------------------------------------------------------------
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)

# -----------------------------------------------------------------------------
# 5. 计算通路水平通讯
# -----------------------------------------------------------------------------
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# 保存
saveRDS(cellchat, "cellchat_mouse_all.rds")

groupSize <- as.numeric(table(cellchat@idents))
pdf("CellChat_Overall_Network.pdf", width = 10, height = 5)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, 
                 weight.scale = TRUE, label.edge = FALSE, 
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                 weight.scale = TRUE, label.edge = FALSE, 
                 title.name = "Interaction weights/strength")
dev.off()
saveRDS(cellchat,  "cellchat_all.rds")


# 25. 生成每个细胞群的信号输出网络图
cat("=== 生成各细胞群信号输出网络图 ===\n")
cellchat=readRDS("/home/data/liudan/AAA/GSE239620_RAW/Cellchat/cellchat_fully_updated.rds")

# 设置图形参数
par(mfrow = c(3,4), xpd=TRUE)

# 为每个细胞群生成信号输出网络
for (i in 1:nrow(mat)) {
  # 创建只包含当前细胞群输出信号的矩阵
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  
  # 绘制该细胞群的信号输出网络
  netVisual_circle(mat2, 
                   vertex.weight = groupSize, 
                   weight.scale = T, 
                   edge.weight.max = max(mat), 
                   title.name = rownames(mat)[i])
}

cat("✅ 各细胞群信号输出网络图生成完成\n")
cat("• 共生成", nrow(mat), "个细胞群的信号输出网络\n")
cat("• 使用统一的边权重最大值:", round(max(mat), 4), "\n")
cat("• 便于比较不同细胞群的信号输出强度\n")

# 30. 生成仅显示成纤维细胞亚群的信号输出网络
cat("=== 生成成纤维细胞亚群信号输出网络图 ===\n")
# 一键替换所有细胞类型中的 "fibroblasts"
# 或者使用 setIdent 函数（推荐）
cellchat <- setIdent(cellchat, ident.use = "celltype_merged")

# 3. 重新计算 groupSize（重要！）
groupSize <- as.numeric(table(cellchat@idents))
print("更新后的 groupSize：")
print(groupSize)

# 4. 重新绘图
netVisual_circle(
  cellchat@net$count, 
  vertex.weight = groupSize, 
  weight.scale = TRUE, 
  label.edge = FALSE, 
  title.name = "Number of interactions"
)

netVisual_circle(
  cellchat@net$weight, 
  vertex.weight = groupSize, 
  weight.scale = TRUE, 
  label.edge = FALSE, 
  title.name = "Interaction weights/strength"
)
mat <- cellchat@net$weight
head(mat)
colnames(mat)
groupSize <- as.numeric(table(cellchat@idents))
levels(cellchat@idents)

print(levels(cellchat@idents))
fibro_subsets <- c("Fibro1", "Fibro2", "Fibro3", "Fibro4")

cat("成纤维细胞亚群通信强度统计:\n")
for(fibro in fibro_subsets) {
  if (fibro %in% rownames(mat)) {
    total_outgoing <- sum(mat[fibro, ], na.rm = TRUE)
    num_targets <- sum(mat[fibro, ] > 0, na.rm = TRUE)
    cat("• ", fibro, ": 总输出强度 =", round(total_outgoing, 3), 
        ", 通信目标数 =", num_targets, "\n")
  } else {
    cat("• ", fibro, ": 在矩阵中未找到\n")
  }
}
# 检查矩阵的行列名
cat("矩阵行名（实际）:\n")
print(rownames(mat))

cat("\n矩阵列名（实际）:\n")
print(colnames(mat))

cat("\n矩阵维度:\n")
print(dim(mat))

cat("\n前几行列名:\n")
print(head(rownames(mat)))
print(head(colnames(mat)))
# 检查矩阵的行名和列名
cat("\n矩阵中的细胞类型:\n")
print(rownames(mat))

# 设置2x2布局
par(mfrow = c(2,2), xpd=TRUE, mar = c(2,2,3,2))

for (fibro in fibro_subsets) {
  if (fibro %in% rownames(mat)) {
    i <- which(rownames(mat) == fibro)
    
    # 创建只包含当前成纤维细胞输出信号的矩阵
    mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
    mat2[i, ] <- mat[i, ]
    
    # 绘制该成纤维细胞的信号输出网络
    netVisual_circle(mat2, 
                     vertex.weight = groupSize, 
                     weight.scale = T, 
                     edge.weight.max = max(mat), 
                     title.name = paste(fibro, "\n输出信号"))
  }
}

# 重置图形参数
par(mfrow = c(1,1))
cat("✅ 成纤维细胞亚群网络图生成完成\n")
# 32. 保存成纤维细胞亚群单独网络图
cat("=== 保存成纤维细胞亚群网络图 ===\n")

# 所有信号通路
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
# 指定信号通路
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = c("CXCL"))
gg1 + gg2
netVisual_heatmap(cellchat, color.heatmap="Reds")
netAnalysis_signalingRole_heatmap(cellchat,pattern="outgoing")
netVisual_circle(cellchat@net$weight,
                 sources.use = "Fibro3",
                 targets.use = NULL,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "Fibro3 信号输出网络\n(连线粗细表示交互强度)",
                 vertex.label.cex = 0.8,
                 vertex.label.color = "black",
                 vertex.size.max = 15,
                 alpha.edge = 0.8,
                 edge.curved = 0.2,
                 label.edge = TRUE,  # 显示边标签
                 edge.label.cex = 0.7,  # 边标签大小
                 edge.label.color = "darkred")  # 边标签颜色
# 分析F3→ProtMac的通讯
f3_m1_comms <- subsetCommunication(cellchat,
                                   sources.use = "Fibro3",
                                   targets.use = "ProtMac")

cat("=== F3→ProtMac 促炎通讯 ===\n")
print(f3_m1_comms[, c("ligand", "receptor", "prob", "pathway_name")])

# 检查炎性细胞因子
inflammatory_ligands <- c("IL6", "TNF", "CCL2", "CCL5", "CXCL8", "CXCL1", "CXCL2")
f3_inflammatory <- f3_m1_comms[f3_m1_comms$ligand %in% inflammatory_ligands, ]
if(nrow(f3_inflammatory) > 0) {
  cat("\n🔴 促炎配体-受体对:\n")
  print(f3_inflammatory)
}
# 分析前5个最强信号的功能
top_signals <- f3_m1_comms[order(f3_m1_comms$prob, decreasing = TRUE), ][1:10, ]

cat("=== F3→M1 主要信号通路功能解析 ===\n")
for(i in 1:nrow(top_signals)) {
  cat(i, ". ", top_signals$ligand[i], "→", top_signals$receptor[i], 
      " (概率: ", round(top_signals$prob[i], 3), ")\n", sep = "")
  cat("   通路: ", top_signals$pathway_name[i], "\n")
}
# 设置2x2布局
# 查看F3向所有细胞群的信号输出强度
f3_total_output <- cellchat@net$weight["Fibro3", ]
f3_total_output <- sort(f3_total_output, decreasing = TRUE)

cat("=== Fibro3 整体信号输出强度排名 ===\n")
output_df <- data.frame(
  目标细胞 = names(f3_total_output),
  输出强度 = round(f3_total_output, 3)
)
print(output_df)

# 计算累计贡献
cat("\n📊 输出强度分布:\n")
cat("• 总输出强度:", round(sum(f3_total_output), 3), "\n")
cat("• 前3名目标占比:", round(sum(f3_total_output[1:3])/sum(f3_total_output)*100, 1), "%\n")
cat("• 前5名目标占比:", round(sum(f3_total_output[1:5])/sum(f3_total_output)*100, 1), "%\n")
# F3整体输出网络图
par(mfrow = c(1, 2))
netVisual_circle(cellchat@net$weight,  # 使用weight而不是count
                 sources.use = "Fibro1",
                 targets.use = NULL,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "F1交互强度",
                 vertex.label.cex = 0.7,
                 label.edge = TRUE,  # 显示边标签
                 edge.label.cex = 0.6,
                 edge.label.color = "darkred")
netVisual_circle(cellchat@net$weight,  # 使用weight而不是count
                 sources.use = "Fibro2",
                 targets.use = NULL,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "F2交互强度",
                 vertex.label.cex = 0.7,
                 label.edge = TRUE,  # 显示边标签
                 edge.label.cex = 0.6,
                 edge.label.color = "darkred")
# 交互数量
netVisual_circle(cellchat@net$weight,  # 使用weight而不是count
                 sources.use = "Fibro3",
                 targets.use = NULL,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "F2交互强度",
                 vertex.label.cex = 0.7,
                 label.edge = TRUE,  # 显示边标签
                 edge.label.cex = 0.6,
                 edge.label.color = "darkred")
# 交互强度  
netVisual_circle(cellchat@net$weight,  # 使用weight而不是count
                 sources.use = "Fibro4",
                 targets.use = NULL,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "F4交互强度",
                 vertex.label.cex = 0.7,
                 label.edge = TRUE,  # 显示边标签
                 edge.label.cex = 0.6,
                 edge.label.color = "darkred")
# 查看F3使用的所有信号通路
f3_all_comms <- subsetCommunication(cellchat,
                                    sources.use = "Fibro3",
                                    targets.use = NULL)

cat("=== F3使用的所有信号通路 ===\n")
pathway_usage <- table(f3_all_comms$pathway_name)
pathway_usage <- sort(pathway_usage, decreasing = TRUE)
print(head(pathway_usage, 10))

# 通路强度分析
pathway_strength <- tapply(f3_all_comms$prob, f3_all_comms$pathway_name, sum)
pathway_strength <- sort(pathway_strength, decreasing = TRUE)
cat("\n=== 按强度排序的信号通路 ===\n")
print(head(pathway_strength, 10))
# F3使用的所有配体分析
f3_ligands <- table(f3_all_comms$ligand)
f3_ligands <- sort(f3_ligands, decreasing = TRUE)

cat("=== F3最常使用的配体 ===\n")
print(head(f3_ligands, 15))

# 配体强度分析
ligand_strength <- tapply(f3_all_comms$prob, f3_all_comms$ligand, sum)
ligand_strength <- sort(ligand_strength, decreasing = TRUE)
cat("\n=== 按强度排序的配体 ===\n")
print(head(ligand_strength, 15))
# 检查四大信号在F3整体输出中的重要性
key_ligands <- c("Cxcl12", "Mif", "Mdk", "Spp1")

cat("=== 四大信号在F3整体输出中的角色 ===\n")
for(ligand in key_ligands) {
  ligand_comms <- f3_all_comms[f3_all_comms$ligand == ligand, ]
  total_strength <- sum(ligand_comms$prob)
  target_count <- length(unique(ligand_comms$target))
  
  cat("• ", ligand, ":\n", sep = "")
  cat("  总强度: ", round(total_strength, 3), "\n")
  cat("  影响目标数: ", target_count, "\n")
  cat("  主要目标: ", paste(head(unique(ligand_comms$target), 3), collapse = ", "), "\n\n")
}
# F3整体信号输出热图
netVisual_heatmap(cellchat,
                  measure = "weight",
                  sources.use = "Fibro3",
                  targets.use = NULL,
                  title.name = "Fibro3 整体信号输出热图",
                  color.heatmap = "Reds",
                  font.size = 9,
                  font.size.title = 12)
# 确定F3最显著的通讯目标
cat("=== F3最显著的通讯伙伴分析 ===\n")

# 获取F3与所有细胞的通讯强度
f3_communication_strength <- cellchat@net$weight["Fibro3", ]
f3_communication_strength <- sort(f3_communication_strength, decreasing = TRUE)

# 显示前5个最主要的通讯伙伴
top_targets <- names(head(f3_communication_strength, 5))
cat("F3最主要的通讯伙伴:\n")
for(i in 1:length(top_targets)) {
  cat(i, ". ", top_targets[i], " (强度: ", round(f3_communication_strength[top_targets[i]], 3), ")\n", sep = "")
}

# 可视化（类似原文的Fig. 3E）
par(mfrow = c(1, 2))
netVisual_circle(cellchat@net$weight,
                 sources.use = "Fibro3",
                 targets.use = top_targets,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "F3与主要通讯伙伴",
                 vertex.label.cex = 0.8)

netVisual_circle(cellchat@net$weight,
                 sources.use = "Fibro3",
                 targets.use = top_targets,
                 vertex.weight = groupSize,
                 weight.scale = TRUE,
                 title.name = "F3与主要通讯伙伴",
                 vertex.label.cex = 0.8)
netVisual_bubble(cellchat,
                 sources.use = "Fibro3", 
                 targets.use = top_targets,
                 remove.isolate = T,
                 title.name = "F3与主要伙伴的通讯强度")

netVisual_bubble(cellchat,
                 sources.use = "Fibro3", 
                 targets.use = top_targets,
                 remove.isolate = FALSE,
                 title.name = "F3与主要伙伴的通讯强度")
cat("=== 识别F3特异性的信号通路 ===\n")

# 比较F3与其他Fibroblasts亚群的通路使用
cat("=== F3与免疫细胞互作的信号通路分析 ===\n")

# 定义免疫细胞群
immune_cells <- c("ProtMac", "M2 Macro", "Resident Macro", "DCs", "pDC", 
                  "Neutrophils", "B_cells", "CD8_Tcells", "T_cells_other", "Tregs", "NK_cells")

# 提取F3与免疫细胞的通讯
f3_immune_comms <- subsetCommunication(cellchat,
                                       sources.use = "Fibro3",
                                       targets.use = immune_cells)

# 分析通路使用情况
pathway_usage_immune <- table(f3_immune_comms$pathway_name)
pathway_usage_immune <- sort(pathway_usage_immune, decreasing = TRUE)

cat("F3与免疫细胞互作的主要通路:\n")
print(head(pathway_usage_immune, 10))
cat("=== 识别F3特异性的信号通路 ===\n")

# 比较F3与其他Fibroblasts亚群的通路使用
all_fibro_comms <- subsetCommunication(cellchat,
                                       sources.use = grep("Fibroblasts", levels(cellchat@idents), value = TRUE),
                                       targets.use = immune_cells)

# 计算各Fibroblasts亚群的通路使用
fibro_pathway_usage <- list()
for(fibro in grep("Fibroblasts", levels(cellchat@idents), value = TRUE)) {
  fibro_comms <- all_fibro_comms[all_fibro_comms$source == fibro, ]
  fibro_pathway_usage[[fibro]] <- table(fibro_comms$pathway_name)
}

# 找出F3特异性的通路
f3_unique_pathways <- setdiff(names(fibro_pathway_usage[["Fibro3"]]),
                              union(names(fibro_pathway_usage[["Fibro1"]]),
                                    names(fibro_pathway_usage[["Fibro2"]])))

cat("F3特异性的信号通路:\n")
print(f3_unique_pathways)
cat("=== F3与免疫细胞互作的前10个重要信号通路 ===\n")

# 按交互强度排序通路
pathway_strength_immune <- tapply(f3_immune_comms$prob, f3_immune_comms$pathway_name, sum)
pathway_strength_immune <- sort(pathway_strength_immune, decreasing = TRUE)

top_10_pathways <- names(head(pathway_strength_immune, 10))
cat("前10个重要信号通路 (按交互强度):\n")
for(i in 1:length(top_10_pathways)) {
  cat(i, ". ", top_10_pathways[i], " (强度: ", round(pathway_strength_immune[top_10_pathways[i]], 3), ")\n", sep = "")
}

# 可视化前10个通路
netVisual_bubble(cellchat,
                 signaling = top_10_pathways,
                 sources.use = "Fibro3",
                 targets.use = immune_cells,
                 remove.isolate = TRUE,
                 title.name = "F3与免疫细胞的前10个信号通路",
                 font.size = 8)
cat("=== F3作为主要信号源的独特通路 ===\n")

# 检查哪些通路中F3是主要信号源
f3_dominant_pathways <- c()
for(pathway in top_10_pathways) {
  # 获取该通路中所有细胞的通讯
  pathway_comms <- subsetCommunication(cellchat, signaling = pathway)
  
  # 计算各细胞群在该通路中的贡献
  source_contrib <- tapply(pathway_comms$prob, pathway_comms$source, sum)
  source_contrib <- sort(source_contrib, decreasing = TRUE)
  
  # 检查F3是否是主要信号源
  if("Fibro3" %in% names(head(source_contrib, 3))) {
    f3_rank <- which(names(source_contrib) == "Fibro3")
    f3_strength <- source_contrib["Fibro3"]
    total_strength <- sum(source_contrib)
    
    cat("• ", pathway, ": F3排名第", f3_rank, " (贡献度: ", round(f3_strength/total_strength*100, 1), "%)\n", sep = "")
    
    if(f3_rank <= 2) {  # F3是前2大信号源
      f3_dominant_pathways <- c(f3_dominant_pathways, pathway)
    }
  }
}



saveRDS(cellchat, "cellchat_complete.rds")









