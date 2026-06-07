# ==============================================================================
# 成纤维细胞拟时间轨迹分析 - Monocle3
# ==============================================================================

library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(patchwork)
library(dplyr)

setwd("/home/data/liudan/AAA/GSE239620_RAW/figure/CAF")

# ==============================================================================
# 统一配色方案
# ==============================================================================

# 成纤维细胞亚群配色
fibro_colors <- c(
  "Fibro_1" = "#4575B4",
  "Fibro_2" = "#74ADD1", 
  "Fibro_3" = "#D73027",
  "Fibro_4" = "#FDAE61"
)

# 病理类型配色（严重程度梯度）
pathology_colors <- c(
  "Normal"   = "#2C7BB6",
  "AAD"      = "#6BAED6",
  "AAA"      = "#FED976",
  "IMH-I"    = "#FDAE61",
  "IMH-II"   = "#E31A23",
  "IMH-III"  = "#800026"
)

# 拟时间配色
pseudotime_colors <- scale_color_viridis_c(option = "plasma", name = "Pseudotime")

# ==============================================================================
# 1. 转换Seurat对象为Monocle3对象
# ==============================================================================

fibro_cells <- readRDS("fibro_cells.rds")
cds <- as.cell_data_set(fibro_cells)

# ==============================================================================
# 2. 降维和聚类
# ==============================================================================

cds <- cluster_cells(cds)
cds <- learn_graph(cds)

# 降维
cds <- reduce_dimension(cds,
                        preprocess_method = "PCA",
                        reduction_method = "UMAP",
                        umap.metric = "cosine",
                        umap.min_dist = 0.1,
                        umap.n_neighbors = 15L,
                        umap.fast_sgd = TRUE)

# 聚类
cds <- cluster_cells(cds,
                     reduction_method = "UMAP",
                     k = 20,
                     cluster_method = "leiden",
                     resolution = 1e-4,
                     random_seed = 42)

# ==============================================================================
# 3. 学习轨迹和设置根节点
# ==============================================================================

cds <- learn_graph(cds,
                   use_partition = TRUE,
                   close_loop = TRUE,
                   learn_graph_control = list(
                     minimal_branch_len = 10,
                     orthogonal_proj_tip = FALSE,
                     prune_graph = FALSE,
                     ncenter = NULL
                   ))

# 设置根节点（从Normal阶段开始）
normal_cells <- colnames(cds)[colData(cds)$pathology_type == "Normal"]
if(length(normal_cells) > 0) {
  root_cells <- normal_cells
} else {
  vsmc_scores <- colMeans(as.matrix(exprs(cds)[c("Myh11", "Acta2"), ]))
  root_cells <- names(sort(vsmc_scores, decreasing = TRUE)[1:100])
}

cds <- order_cells(cds, root_cells = root_cells)
cat("根节点细胞数量:", length(root_cells), "\n")

# ==============================================================================
# 4. 创建轨迹图函数
# ==============================================================================

create_trajectory_plot <- function(cds, color_by, title, 
                                   color_scale = NULL, 
                                   label_size = 3,
                                   label_groups = FALSE) {
  
  base_plot <- plot_cells(cds,
                          color_cells_by = color_by,
                          label_cell_groups = label_groups,
                          label_leaves = FALSE,
                          label_branch_points = FALSE,
                          group_label_size = label_size,
                          trajectory_graph_color = "grey40",
                          trajectory_graph_segment_size = 0.7)
  
  if(!is.null(color_scale)) {
    base_plot <- base_plot + color_scale
  }
  
  base_plot <- base_plot +
    ggtitle(title) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 9),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
      axis.title = element_blank(),
      axis.text = element_blank(),
      panel.grid = element_blank()
    )
  
  return(base_plot)
}

# ==============================================================================
# 5. 生成三个轨迹图
# ==============================================================================

# 图1：拟时间轨迹
plot_pseudotime <- create_trajectory_plot(
  cds, "pseudotime", "A", 
  color_scale = pseudotime_colors
)

# 图2：病理类型着色
plot_pathology <- create_trajectory_plot(
  cds, "pathology_type", "B",
  color_scale = scale_color_manual(values = pathology_colors, name = "Pathology")
)

# 图3：成纤维细胞亚群着色
plot_subcluster <- create_trajectory_plot(
  cds, "cellshort", "C",
  color_scale = scale_color_manual(values = fibro_colors, name = "Subcluster"),
  label_groups = TRUE,
  label_size = 3
)
# ==============================================================================
# 美化版拟时间分布图 - 显示所有点 + 小提琴图 + 箱线图
# ==============================================================================
# ==============================================================================
# 按拟时间中位数排序的箱线图
# ==============================================================================

library(ggplot2)
library(ggpubr)
library(dplyr)

# 提取拟时间数据
pseudotime_df <- data.frame(
  cell = names(pseudotime(cds)),
  pseudotime = pseudotime(cds),
  subcluster = colData(cds)$cellshort,
  pathology = colData(cds)$pathology_type
)

# ==============================================================================
# 计算各亚群的拟时间中位数，用于排序
# ==============================================================================

median_order <- pseudotime_df %>%
  group_by(subcluster) %>%
  summarise(median_pt = median(pseudotime, na.rm = TRUE)) %>%
  arrange(median_pt) %>%
  pull(subcluster)

cat("拟时间中位数顺序（由低到高）:\n")
print(median_order)

# 按中位数顺序设置因子水平
pseudotime_df$subcluster <- factor(pseudotime_df$subcluster, levels = median_order)

# ==============================================================================
# 绘图（按拟时间顺序排列）
# ==============================================================================

p_dist_subcluster_ordered <- ggplot(pseudotime_df, aes(x = subcluster, y = pseudotime, fill = subcluster)) +
  # 箱线图
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA, 
               color = "black", linewidth = 0.4) +
  # 所有点（抖动）
  geom_jitter(width = 0.2, size = 1, alpha = 0.6, aes(color = subcluster)) +
  scale_fill_manual(values = fibro_colors) +
  scale_color_manual(values = fibro_colors) +
  # 显著性检验（比较最早和最晚的亚群）
  stat_compare_means(comparisons = list(c(median_order[1], median_order[length(median_order)])),
                     label = "p.format", method = "wilcox.test",
                     label.y = max(pseudotime_df$pseudotime) * 1.05,
                     size = 3.5, color = "#D73027") +
  labs(title = "D", x = NULL, y = "Pseudotime") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(face = "bold", size = 10),
    axis.line = element_line(color = "black", linewidth = 0.4),
    legend.position = "none"
  )

print(p_dist_subcluster_ordered)

# ==============================================================================
# 如果需要显示所有两两比较的显著性
# ==============================================================================

# 创建所有两两比较的组合
all_comparisons <- combn(median_order, 2, simplify = FALSE)

p_dist_all_comparisons <- ggplot(pseudotime_df, aes(x = subcluster, y = pseudotime, fill = subcluster)) +
  geom_boxplot(width = 0.5, alpha = 0.7, outlier.shape = NA, 
               color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.2, size = 1, alpha = 0.6, aes(color = subcluster)) +
  scale_fill_manual(values = fibro_colors) +
  scale_color_manual(values = fibro_colors) +
  stat_compare_means(comparisons = all_comparisons,
                     label = "p.signif", method = "wilcox.test",
                     size = 3, hide.ns = TRUE) +
  labs(title = "D", x = NULL, y = "Pseudotime") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(size = 9),
    axis.title.y = element_text(face = "bold", size = 10),
    axis.line = element_line(color = "black", linewidth = 0.4),
    legend.position = "none"
  )

# 保存
ggsave("figures/pseudotime_distribution_ordered.pdf", p_dist_subcluster_ordered,
       width = 5.5, height = 5, dpi = 300)
# ==============================================================================
# 紧凑版 - 图例放在底部，保持顺序
# ==============================================================================

# 创建不带图例的三个图
plot_pseudotime_no_legend <- create_trajectory_plot(
  cds, "pseudotime", "A",
  color_scale = scale_color_viridis_c(option = "plasma", name = "Pseudotime")
) + theme(legend.position = "none")

plot_pathology_no_legend <- create_trajectory_plot(
  cds, "pathology_type", "B",
  color_scale = scale_color_manual(values = pathology_colors, name = "Pathology")
) + theme(legend.position = "none")

plot_subcluster_no_legend <- create_trajectory_plot(
  cds, "cellshort", "C",
  color_scale = scale_color_manual(values = fibro_colors, name = "Subcluster"),
  label_groups = TRUE,
  label_size = 2.5
) + theme(legend.position = "none")

# 横排组合
top_row_no_legend <- plot_pseudotime_no_legend | plot_pathology_no_legend | plot_subcluster_no_legend

# ==============================================================================
# 创建顺序正确的图例
# ==============================================================================

# 拟时间图例（使用连续色条）
legend_pseudotime <- get_legend(
  create_trajectory_plot(cds, "pseudotime", "", 
                         color_scale = scale_color_viridis_c(option = "plasma", name = "Pseudotime"))
)

# 病理类型图例（按顺序）
legend_pathology <- get_legend(
  ggplot() +
    geom_point(aes(x = 1, y = 1, color = factor(1:6))) +
    scale_color_manual(
      values = pathology_colors,
      name = "Pathology",
      breaks = c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III"),
      labels = c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III")
    ) +
    theme_void() +
    theme(legend.position = "bottom")
)

# 成纤维细胞亚群图例（按拟时间顺序）
legend_subcluster <- get_legend(
  ggplot() +
    geom_point(aes(x = 1, y = 1, color = factor(1:4))) +
    scale_color_manual(
      values = fibro_colors,
      name = "Subcluster",
      breaks = c("Fibro_2", "Fibro_1", "Fibro_4", "Fibro_3"),
      labels = c("Fibro_2 (IGFBP6⁺, homeostatic)",
                 "Fibro_1 (ELN⁺, matrix-stabilizing)",
                 "Fibro_4 (COMP⁺, fibrotic/osteogenic)",
                 "Fibro_3 (COL10A1⁺, pathogenic)")
    ) +
    theme_void() +
    theme(legend.position = "bottom")
)

# 底部三个图例并排
bottom_legends <- (legend_pseudotime | legend_pathology | legend_subcluster) +
  plot_layout(widths = c(1, 1.2, 1.5))

# 最终组合
final_plot <- (top_row_no_legend / bottom_legends) +
  plot_layout(heights = c(4, 0.8)) +
  plot_annotation(
    title = "Pseudotime Trajectory Analysis of Fibroblast Subclusters",
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14, margin = margin(b = 10))
    )
  )

ggsave("figures/trajectory_three_panels_final.pdf", final_plot,
       width = 15, height = 6.5, dpi = 300)