# ==============================================================================
# 单细胞数据可视化 - figure1E-H
# ==============================================================================
setwd("/home/data/liudan/AAA/paper/revise/sc-human")
# ==============================================================================
# UMAP 图：展示无批次效应（dataset 混合良好）
# ==============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)

# 统一配色
my_cns_colors <- c(
  "B/Plasma"         = "#8A9BB1",
  "Cycling_Cells"    = "#B2A59B",
  "Endothelial"      = "#7BBFA7",
  "Epithelial_Cells" = "#D3C3DB",
  "Fibroblasts"      = "#C0392B",
  "Myeloid"          = "#EAC2AC",
  "T/NK"             = "#6F88A1",
  "VSMC"             = "#97A3B7"
)

# dataset 配色
dataset_colors <- c(
  "GSE166676" = "#8A9BB1",
  "GSE237230" = "#C0392B"
)

# 设置因子顺序
celltype_order <- names(my_cns_colors)
aaa_human$cellfamily <- factor(aaa_human$cellfamily, levels = celltype_order)
aaa_human$type <- factor(aaa_human$type, levels = c("Normal", "AAA"))
aaa_human$dataset <- factor(aaa_human$dataset, levels = c("GSE166676", "GSE237230"))

set.seed(123)

# -----------------------------------------------------------------------------
# 图1：按细胞类型着色（展示细胞类型分布）
# -----------------------------------------------------------------------------
p_celltype <- DimPlot(aaa_human, 
                      reduction = "umap",
                      group.by = "cellfamily",
                      label = TRUE,
                      label.size = 3,
                      cols = my_cns_colors) +
  labs(title = "A", subtitle = "Cell Type Annotation") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "gray50", linewidth = 0.3)
  )

# -----------------------------------------------------------------------------
# 图2：按 dataset 着色（展示批次混合情况）
# -----------------------------------------------------------------------------
p_dataset <- DimPlot(aaa_human, 
                     reduction = "umap",
                     group.by = "dataset",
                     label = FALSE,
                     cols = dataset_colors) +
  labs(title = "B", subtitle = "Dataset Origin (Well-mixed, no batch effect)") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "gray50", linewidth = 0.3)
  )

# -----------------------------------------------------------------------------
# 并排组合
# -----------------------------------------------------------------------------
combined_umap <- p_celltype + p_dataset +
  plot_annotation(tag_levels = NULL)

print(combined_umap)
ggsave("Figure_UMAP_CellType_Dataset.pdf", combined_umap, width = 14, height = 6, dpi = 300)

ggsave("Figure_UMAP_CellType.pdf", p_celltype, width = 8, height = 6, dpi = 300)
ggsave("Figure_UMAP_Dataset.pdf", p_dataset, width = 8, height = 6, dpi = 300)
# ==============================================================================
# UMAP 图：按疾病类型着色（优化配色）
# ==============================================================================

library(Seurat)
library(ggplot2)

# 定义疾病类型配色（高对比度）
type_colors <- c(
  "Normal" = "#4DBBD5FF",  # 蓝色（冷色调，对照）
  "AAA"    = "#E64B35FF"   # 橙红色（暖色调，疾病）
)

# 备选配色方案
# 方案2：蓝 vs 红（经典）
# type_colors <- c("Normal" = "#3C5488FF", "AAA" = "#C0392B")

# 方案3：灰 vs 红（突出疾病）
# type_colors <- c("Normal" = "#8A9BB1", "AAA" = "#DC0000FF")

# 方案4：绿 vs 橙（柔和）
# type_colors <- c("Normal" = "#00A087FF", "AAA" = "#F39B7FFF")

# 设置因子顺序
aaa_human$type <- factor(aaa_human$type, levels = c("Normal", "AAA"))

set.seed(123)

# -----------------------------------------------------------------------------
# 绘图
# -----------------------------------------------------------------------------
p_type <- DimPlot(aaa_human, 
                  reduction = "umap",
                  group.by = "type",
                  label = FALSE,
                  cols = type_colors,
                  pt.size = 0.5) +
  labs(
    title = "UMAP: Normal vs AAA",
    subtitle = paste0("Normal: 4,935 cells | AAA: 12,158 cells")
  ) +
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

print(p_type)
ggsave("Figure_UMAP_Type.pdf", p_type, width = 7.5, height = 6, dpi = 300)

# -----------------------------------------------------------------------------
# 2. 细胞比例堆叠柱状图（Figure 1E）
# -----------------------------------------------------------------------------

# 计算比例
cell_counts <- table(aaa_human$cellfamily, aaa_human$type)
cell_prop_df <- as.data.frame(cell_counts)
colnames(cell_prop_df) <- c("CellType", "Group", "Count")

cell_prop_df <- cell_prop_df %>%
  group_by(Group) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

cell_prop_df$CellType <- factor(cell_prop_df$CellType, levels = celltype_order)

# 堆叠柱状图
p_stacked <- ggplot(cell_prop_df, aes(x = Group, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill", width = 0.6) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_manual(values = my_cns_colors, name = "Cell Type") +
  labs(
    title = "Cell Composition Changes Between AAA and Normal",
    x = NULL,
    y = "Proportion of Cells"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(p_stacked)
ggsave("Figure_CellProportion_Stacked.pdf", p_stacked, width = 6, height = 5, dpi = 300)

###FIGURE1F



## F: CellChat细胞通讯分析 - 分别分析AAA和Normal组
# 准备分组数据
cellchat_list <- list()

# 定义分组
groups <- c("AAA", "Normal")

for (group in groups) {
  cat("Processing", group, "group...\n")
  
  # 提取对应分组的细胞
  cells.use <- colnames(aaa_human)[aaa_human$type == group]
  data.sub <- subset(aaa_human, cells = cells.use)
  
  # 创建CellChat对象
  cellchat <- createCellChat(object = data.sub, 
                             group.by = "cellfamily", 
                             meta = data.sub@meta.data)
  
  # 设置人类细胞通讯数据库
  CellChatDB <- CellChatDB.human  # 如果是小鼠数据用 CellChatDB.mouse
  cellchat@DB <- CellChatDB
  # 预处理
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.human)
  
  # 计算通讯概率
  cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  
  # 计算通路水平的通讯
  cellchat <- computeCommunProbPathway(cellchat)
  
  # 聚合网络
  cellchat <- aggregateNet(cellchat)
  
  cellchat_list[[group]] <- cellchat
}

# 将列表顺序颠倒过来：Normal 在前，AAA 在后
cellchat_list <- cellchat_list[c("Normal", "AAA")]

# 比较两个组的差异
cellchat_merge <- mergeCellChat(cellchat_list, 
                                add.names = names(cellchat_list))
names(cellchat_list)
gg1 <- compareInteractions(cellchat_merge, show.legend = F, group = c(2,1))
gg2 <- compareInteractions(cellchat_merge, show.legend = F, group = c(2,1), measure = "weight")
gg1 + gg2

netVisual_diffInteraction(cellchat_merge, 
                          comparison = c(1,2), 
                          weight.scale = TRUE,
                          measure = "count")
netVisual_diffInteraction(cellchat_merge, 
                          comparison = c(1,2), 
                          weight.scale = TRUE,
                          measure = "weight")
# 保存CellChat结果
saveRDS(cellchat_list, "CellChat_results.rds")
saveRDS(cellchat_merge, "CellChat_merged_comparison.rds")
cellchat_merge=readRDS("CellChat_merged_comparison.rds")
cellchat_list=readRDS("CellChat_results.rds")

# 查看所有细胞群中成纤维细胞的通讯角色
gg1 <- netVisual_heatmap(cellchat_merge)
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat_merge, measure = "weight")
#> Do heatmap based on a merged object
gg1 + gg2

# 识别成纤维细胞作为发送者的通讯变化
cellchat_aaa <-cellchat_list[[2]]
cellchat_aaa <-cellchat_list[[2]]
netVisual_aggregate(cellchat_aaa, signaling = "CXCL", layout = "circle")
netVisual_aggregate(cellchat_aaa, signaling = "CXCL", layout = "chord")

cellchat_nc <-cellchat_list[[1]]
cellchat_nc <-cellchat_list[[1]]
# 提取 CellChat 对象
cellchat_aaa <- cellchat_list[["AAA"]]


library(CellChat)
library(circlize)

cellchat_aaa <- cellchat_list[["AAA"]]

chat_levels <- levels(cellchat_aaa@idents)
chat_colors_matched <- my_cns_colors[chat_levels]

# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# B. CXCL 信号通路高级弦图（Chord Diagram）
# -----------------------------------------------------------------------------
# 弦图在 CNS 表现力极强，能看清信号在受体-配体对（LR Pair）间的流动
pdf("Figure1F_CellChat_AAA_CXCL_Chord.pdf", width = 7, height = 7)
netVisual_aggregate(
  object = cellchat_aaa, 
  signaling = "CXCL", 
  layout = "chord",
  color.use = chat_colors_matched # <--- 核心锁色
)
dev.off()
# ==============================================================================
# CellChat 官方原生对比热图：100% 成功颜色锁定流
# ==============================================================================

library(CellChat)
library(ggplot2)
library(patchwork)

my_cns_colors <- c(
  "Fibroblasts"      = "#C0392B",  # 核心主角：朱砂红
  "B/Plasma"         = "#8A9BB1",  # 以下为冷调背景灰蓝系列
  "Cycling_Cells"    = "#B2A59B",  
  "Endothelial"      = "#7BBFA7",  
  "Epithelial_Cells" = "#D3C3DB",  
  "Myeloid"          = "#EAC2AC",  
  "T/NK"             = "#6F88A1",  
  "VSMC"             = "#97A3B7"   
)

official_chat_names <- levels(cellchat_list[[1]]@idents)

my_final_colors <- my_cns_colors[official_chat_names]

gg1 <- netVisual_heatmap(
  object = cellchat_merge, 
  color.use = my_final_colors,   # <--- 终极核心：强行锁死侧边色带
  font.size = 9,
  font.size.title = 11
)

# 强度对比热图
gg2 <- netVisual_heatmap(
  object = cellchat_merge, 
  measure = "weight", 
  color.use = my_final_colors,   # <--- 终极核心：强行锁死侧边色带
  font.size = 9,
  font.size.title = 11
)
# ==============================================================================
# 快速获取每种细胞的 Sender 强度
# ==============================================================================


# 5. 利用 patchwork 拼接并保存为高精矢量 PDF
pdf("Figure1E_CellChat_Official_Comparison_Heatmap.pdf", width = 14, height = 6.8)
print(gg1 + gg2)
dev.off()

cat("\n🎉【恭喜】CellChat 官方对比热图已成功锁定颜色并存盘：")
cat("\n>> Figure4_CellChat_Official_Comparison_Heatmap.pdf\n")
# -----------------------------------------------------------------------------
# C. AAA vs Normal 整体相互作用数量差异网格图（Differenti、al Interaction）
# -----------------------------------------------------------------------------
# 提取合并对象的级别并对齐配色
merge_levels <- levels(cellchat_merge@idents)
merge_colors_matched <- my_cns_colors[merge_levels]


saveRDS(my_cns_colors, "my_cns_colors.rds")
saveRDS(group_colors, "group_colors.rds")
saveRDS(fibro_subcolors, "fibro_subcolors.rds")

cat("配色方案已保存\n")
cat("细胞类型配色:\n")
print(my_cns_colors)


#####supplementary

# ==============================================================================
# 优化版：CXCL信号输出强度（突出成纤维细胞是唯一来源）
# ==============================================================================



# AAA 组 CXCL 通路
netVisual_aggregate(cellchat_aaa, signaling = "CXCL", layout = "circle")  # 圆形网络
# -----------------------------------------------------------------------------
# 3. 分面图（Facet）
# -----------------------------------------------------------------------------
p_facet <- ggplot(cxcl_compare, aes(x = CellType, y = OutgoingStrength, fill = CellType)) +
  geom_bar(stat = "identity", width = 0.7) +
  facet_wrap(~ Group, nrow = 1) +
  scale_fill_manual(values = c("Fibroblasts" = "#E64B35FF", 
                               "VSMC" = "#D3D3D3",
                               "Endothelial" = "#D3D3D3",
                               "Myeloid" = "#D3D3D3",
                               "T/NK" = "#D3D3D3",
                               "B/Plasma" = "#D3D3D3")) +
  labs(
    title = "CXCL Signaling Outgoing Strength",
    x = NULL,
    y = "Outgoing Strength"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.background = element_rect(fill = "lightgray"),
    strip.text = element_text(face = "bold", size = 12)
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray")

print(p_facet)
ggsave("Supplementary_Figure_S2_Facet_Compare.pdf", p_facet, width = 8, height = 5, dpi = 300)
# -----------------------------------------------------------------------------
# 4. 并排圆形网络图（AAA vs Normal）
# --------------------------------------
















