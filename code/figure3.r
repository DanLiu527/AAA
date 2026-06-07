# ==============================================================================
# 成纤维细胞亚群分析 - 小鼠AAA模型（美化版）
# ==============================================================================

# 加载包
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(RColorBrewer)
library(pheatmap)
library(GSVA)
library(msigdbr)
library(clusterProfiler)
library(org.Mm.eg.db)

setwd("/home/data/liudan/AAA/GSE239620_RAW/figure/CAF")
# ==============================================================================
# 1. 数据加载与预处理
# ==============================================================================

aaa_mouse <- readRDS("/home/data/liudan/AAA/GSE239620_RAW/GSE239620_mouse_anno2.rds")

# 提取成纤维细胞亚群
fibro <- subset(aaa_mouse, cellshort %in% c("Fibro_1", "Fibro_2", "Fibro_3", "Fibro_4"))
saveRDS(fibro, "fibro_cells.rds")

Idents(fibro) <- "cellshort"
markers <- FindAllMarkers(fibro, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# Top20标记基因
top20_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 20) %>%
  ungroup()
write.csv(top20_markers, "results/top20_markers.csv", row.names = FALSE)

# 点图可视化
marker_genes <- c(
  # Fibro_1
  'Eln', 'Clu', 'Itih4',
  # Fibro_2
  'Igfbp6', 'Gsn', 'C7',
  # Fibro_3
  'Col10a1', 'Mmp11', 'Rspo3',
  # Fibro_4
  'Comp', 'Col11a1', 'Fgf18'
)

dot_plot <- DotPlot(fibro, features = marker_genes, 
                    cols = c("#2166AC", "#B2182B"), dot.scale = 5) +
  coord_flip() +
  labs(x = "", y = "") + my_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))

ggsave("figures/marker_dotplot.pdf", dot_plot, width = 10, height = 6)
#3C饼图 
library(ggplot2)
library(dplyr)
library(patchwork)
library(cowplot)

# 统一配色
fibro_colors <- c(
  "Fibro_1" = "#4575B4",
  "Fibro_2" = "#74ADD1", 
  "Fibro_3" = "#D73027",
  "Fibro_4" = "#FDAE61"
)

# 成纤维细胞注释标签（用于图例）
fibro_labels <- c(
  "Fibro_1" = "Fibro_1 (ELN⁺, matrix-stabilizing)",
  "Fibro_2" = "Fibro_2 (IGFBP6⁺, homeostatic)",
  "Fibro_3" = "Fibro_3 (COL10A1⁺, pathogenic)",
  "Fibro_4" = "Fibro_4 (COMP⁺, fibrotic/osteogenic)"
)

# 病理阶段顺序
pathology_order <- c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III")

# ==============================================================================
# 1. 计算比例数据
# ==============================================================================

pie_data <- as.data.frame(table(fibroblast_subset@meta.data$pathology_type,
                                fibroblast_subset@meta.data$cellshort))
colnames(pie_data) <- c("pathology_type", "cellshort", "count")

# 只保留目标亚群
pie_data <- pie_data[pie_data$cellshort %in% names(fibro_colors), ]

# 计算比例
pie_data <- pie_data %>%
  group_by(pathology_type) %>%
  mutate(
    proportion = count / sum(count) * 100,
    pathology_type = factor(pathology_type, levels = pathology_order)
  )

# ==============================================================================
# 2. 创建饼图函数（环形注释圈稍大，圈内白色）
# ==============================================================================

create_elegant_pie <- function(data, stage, colors, title_size = 10) {
  
  stage_data <- data %>% filter(pathology_type == stage)
  
  if(nrow(stage_data) == 0) {
    return(NULL)
  }
  
  total_cells <- sum(stage_data$count)
  
  p <- ggplot(stage_data) +
    # 外层环形注释圈（稍大，白色填充）
    geom_rect(aes(xmin = 1.02, xmax = 1.28, ymin = 0, ymax = 100),
              fill = "white", color = "#D3D3D3", linewidth = 0.4) +
    # 内层饼图
    geom_bar(aes(x = 0.85, y = proportion, fill = cellshort),
             stat = "identity", width = 0.65, color = "white", linewidth = 0.3) +
    coord_polar(theta = "y", start = 0) +
    scale_fill_manual(values = colors) +
    labs(title = stage, x = NULL, y = NULL) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = title_size),
      legend.position = "none"
    )
  
  return(p)
}

# ==============================================================================
# 3. 生成所有病理阶段的饼图
# ==============================================================================

pie_list <- list()
for(stage in pathology_order) {
  p <- create_elegant_pie(pie_data, stage, fibro_colors)
  if(!is.null(p)) {
    pie_list[[stage]] <- p
  }
}

# ==============================================================================
# 4. 组合饼图（2行3列）
# ==============================================================================

combined_pies <- wrap_plots(pie_list, ncol = 3, nrow = 2) +
  plot_annotation(
    title = "Fibroblast Subcluster Composition Across Disease Stages",
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14)
    )
  )

# ==============================================================================
# 5. 颜色图注（加上！）
# ==============================================================================

# 创建图例
legend <- cowplot::get_legend(
  ggplot(pie_data, aes(x = "", y = proportion, fill = cellshort)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(
      values = fibro_colors, 
      name = "",
      labels = fibro_labels
    ) +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 9),
      legend.key.size = unit(0.5, "cm"),
      legend.spacing.x = unit(0.2, "cm")
    )
)

# ==============================================================================
# 6. 组合图例
# ==============================================================================

final_plot <- cowplot::plot_grid(combined_pies, legend, ncol = 1, rel_heights = c(5, 0.4))

# 保存
ggsave("PieCharts_WhiteRing_WithLegend.pdf", final_plot, width = 11, height = 9, dpi = 300)

print(final_plot)
# ==============================================================================
# 堆叠柱状图 - 带百分比数值标签
# ==============================================================================

library(ggplot2)
library(dplyr)
library(scales)
# 4. 细胞比例堆叠柱状图（带百分比标签）
# ==============================================================================

# 计算比例
prop_df <- as.data.frame(prop.table(table(fibro$cellshort, fibro$pathology_type), margin = 2))
colnames(prop_df) <- c("Cluster", "Pathology", "Proportion")

prop_df$Pathology <- factor(prop_df$Pathology, 
                            levels = c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III"))
prop_df$Cluster <- factor(prop_df$Cluster, levels = names(fibro_colors))

# 计算标签位置
prop_df <- prop_df %>%
  group_by(Pathology) %>%
  mutate(
    label_pos = cumsum(Proportion) - Proportion/2,
    label_text = ifelse(Proportion > 0.05, paste0(round(Proportion * 100, 0), "%"), "")
  )

# 绘制堆叠柱状图
prop_plot <- ggplot(prop_df, aes(x = Pathology, y = Proportion, fill = Cluster)) +
  geom_col(position = "stack", width = 0.7, color = "white", linewidth = 0.6) +
  geom_text(aes(y = label_pos, label = label_text),
            color = "white", fontface = "bold", size = 3.2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = fibro_colors, name = "Subcluster") +
  labs(
    title = "Fibroblast Subcluster Distribution",
    x = "Pathology Stage",
    y = "Proportion (%)"
  ) +
  my_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    legend.position = "right"
  )

ggsave("figures/proportion_stacked.pdf", prop_plot, width = 8, height = 6, dpi = 300)
# ==============================================================================
# 病理类型配色 - 体现严重程度梯度
# ==============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)

# 成纤维细胞亚群配色
fibro_colors <- c(
  "Fibro_1" = "#4575B4",
  "Fibro_2" = "#74ADD1", 
  "Fibro_3" = "#D73027",
  "Fibro_4" = "#FDAE61"
)

# 病理类型配色（严重程度梯度）
pathology_colors <- c(
  "Normal"   = "#2C7BB6",   # 深蓝色（正常基线）
  "AAD"      = "#6BAED6",   # 浅蓝色（早期）
  "AAA"      = "#FED976",   # 浅黄色（中期）
  "IMH-I"    = "#FDAE61",   # 橙色（中晚期）
  "IMH-II"   = "#E31A23",   # 红色（晚期）
  "IMH-III"  = "#800026"    # 深红/暗红色（最严重）
)

# 固定病理类型顺序（严重程度递进）
pathology_order <- c("Normal", "AAD", "AAA", "IMH-I", "IMH-II", "IMH-III")
fibro$pathology_type <- factor(fibro$pathology_type, levels = pathology_order)

# 主题
umap_theme <- theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
    axis.title = element_text(face = "bold", size = 9),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.3),
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 7),
    legend.position = "right",
    legend.key.size = unit(0.3, "cm"),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
    plot.margin = margin(4, 4, 4, 4)
  )

# 图1：按亚群着色
p1 <- DimPlot(fibro, group.by = "cellshort", reduction = "umap", 
              label = TRUE, repel = TRUE, pt.size = 0.1,
              cols = fibro_colors, label.size = 3) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  umap_theme   # 注意：这里删除了多余的括号

# 图2：按病理类型着色（修复：group.by 应该是 "pathology_type"，不是 "pathology_colors"）
p2 <- DimPlot(fibro, group.by = "pathology_type", reduction = "umap", 
              pt.size = 0.1, cols = pathology_colors, label = FALSE) +
  labs( x = "UMAP 1", y = "UMAP 2") +
  umap_theme

# 上下叠放
combined <- p1 / p2 +
  plot_annotation(
    title = "Fibroblast Subset Analysis",
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.01, size = 10))
  )

# 保存（确保目录存在）
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/umap_vertical.pdf", combined, width = 5, height = 8, dpi = 300)

print(combined)
# ==============================================================================
# 美化版GO气泡图 - 加深颜色、规律排列
# ==============================================================================

library(ggplot2)
library(dplyr)
library(patchwork)
library(stringr)

# 新配色（加深版）
fibro_colors <- c(
  "Fibro_1" = "#2166AC",   # 深蓝
  "Fibro_2" = "#4393C3",   # 中蓝
  "Fibro_3" = "#B2182B",   # 深红
  "Fibro_4" = "#D6604D"    # 橙红
)

# 创建美化版GO点图
create_dotplot <- function(go_data, title, color, n = 10) {
  
  if (nrow(go_data) == 0) {
    return(NULL)
  }
  
  # 取前n个term，按p值排序
  plot_data <- go_data %>%
    arrange(p.adjust) %>%
    head(n) %>%
    mutate(
      GeneRatio_num = sapply(GeneRatio, function(x) {
        parts <- strsplit(x, "/")[[1]]
        as.numeric(parts[1]) / as.numeric(parts[2])
      }),
      # 截断长名称
      Description = str_wrap(Description, width = 40)
    ) %>%
    # 按GeneRatio排序（规律排列）
    arrange(desc(GeneRatio_num))
  
  # 绘制气泡图
  p <- ggplot(plot_data, aes(x = GeneRatio_num, 
                             y = factor(Description, levels = Description))) +
    geom_point(aes(size = Count, color = -log10(p.adjust)), alpha = 0.9) +
    scale_color_gradient(low = "#FEE5D9", high = color, 
                         name = "-log10(p.adj)",
                         breaks = pretty_breaks(n = 3)) +
    scale_size_continuous(range = c(4, 10), name = "Count") +
    scale_x_continuous(labels = scales::label_number(accuracy = 0.01)) +
    labs(
      title = title,
      x = "Gene Ratio",
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 13, color = color),
      axis.text.y = element_text(size = 9, color = "black"),
      axis.text.x = element_text(size = 9),
      axis.title.x = element_text(face = "bold", size = 10),
      panel.grid.major = element_line(color = "#E0E0E0", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(fill = NA, color = "grey80", linewidth = 0.5),
      legend.position = "right",
      legend.title = element_text(size = 8, face = "bold"),
      legend.text = element_text(size = 7),
      legend.key.size = unit(0.4, "cm")
    )
  
  return(p)
}

# ==============================================================================
# 读取数据
# ==============================================================================

fibro1_go <- read.csv("Fibro_1_TOP10_GO_Terms.csv")
fibro2_go <- read.csv("Fibro_2_TOP10_GO_Terms.csv")
fibro3_go <- read.csv("Fibro_3_TOP10_GO_Terms.csv")
fibro4_go <- read.csv("Fibro_4_TOP10_GO_Terms.csv")

# ==============================================================================
# 生成4个气泡图
# ==============================================================================

p1 <- create_dotplot(fibro1_go, "Fibro_1", fibro_colors["Fibro_1"])
p2 <- create_dotplot(fibro2_go, "Fibro_2", fibro_colors["Fibro_2"])
p3 <- create_dotplot(fibro3_go, "Fibro_3", fibro_colors["Fibro_3"])
p4 <- create_dotplot(fibro4_go, "Fibro_4", fibro_colors["Fibro_4"])

# ==============================================================================
# 组合（2x2）
# ==============================================================================

combined <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title = "GO-BP Enrichment Analysis",
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5)
    )
  ) &
  theme(legend.position = "bottom")

# 保存
ggsave("figures/GO_BP_Top10.pdf", combined, width = 14, height = 11, dpi = 300)

print(combined)