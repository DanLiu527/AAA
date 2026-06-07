# ==============================================================================
# Supplementary Figure S4: Weighted Signature Scores for Fibro_3 and ProtMac
# Method: Welch's two-tailed t-test with significance stars
# ==============================================================================

library(Seurat)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(patchwork)

# -----------------------------------------------------------------------------
# Part 1: Extract Fibro_3 and ProtMac marker genes from mouse data
# -----------------------------------------------------------------------------

Idents(aaa_filtered) <- aaa_filtered$celltype_simplified

# ========== Fibro_3 ==========
cat("=== Fibro_3 marker genes ===\n")

fibro3_markers <- FindMarkers(aaa_filtered,
                              ident.1 = "Fibro3",
                              only.pos = TRUE,
                              logfc.threshold = 1,
                              min.pct = 0.25)

fibro3_filtered <- fibro3_markers[fibro3_markers$pct.1 > 0.5 & fibro3_markers$pct.2 < 0.1, ]

cat(sprintf("Genes after filtering: %d\n", nrow(fibro3_filtered)))

if(nrow(fibro3_filtered) > 0) {
  fibro3_sorted <- fibro3_filtered[order(fibro3_filtered$avg_log2FC, decreasing = TRUE), ]
  fibro3_all_genes <- rownames(fibro3_sorted)
  fibro3_all_weights <- fibro3_sorted$avg_log2FC
  
  cat("\nAll Fibro_3 marker genes (pct.1 > 0.5, pct.2 < 0.1):\n")
  print(data.frame(
    Gene = fibro3_all_genes,
    logFC = round(fibro3_all_weights, 2),
    pct.1 = round(fibro3_sorted$pct.1, 3),
    pct.2 = round(fibro3_sorted$pct.2, 3)
  ))
} else {
  cat("Warning: No Fibro_3 marker genes meeting criteria\n")
}

# ========== ProtMac ==========
cat("\n=== ProtMac marker genes ===\n")

protmac_markers <- FindMarkers(aaa_filtered,
                               ident.1 = "ProtMac",
                               only.pos = TRUE,
                               logfc.threshold = 1,
                               min.pct = 0.25)

protmac_filtered <- protmac_markers[protmac_markers$pct.1 > 0.5 & protmac_markers$pct.2 < 0.1, ]

cat(sprintf("Genes after filtering: %d\n", nrow(protmac_filtered)))

if(nrow(protmac_filtered) > 0) {
  protmac_sorted <- protmac_filtered[order(protmac_filtered$avg_log2FC, decreasing = TRUE), ]
  protmac_all_genes <- rownames(protmac_sorted)
  protmac_all_weights <- protmac_sorted$avg_log2FC
  
  cat("\nAll ProtMac marker genes (pct.1 > 0.5, pct.2 < 0.1):\n")
  print(data.frame(
    Gene = protmac_all_genes,
    logFC = round(protmac_all_weights, 2),
    pct.1 = round(protmac_sorted$pct.1, 3),
    pct.2 = round(protmac_sorted$pct.2, 3)
  ))
} else {
  cat("Warning: No ProtMac marker genes meeting criteria\n")
}

# -----------------------------------------------------------------------------
# Part 2: Prepare human bulk data
# -----------------------------------------------------------------------------

expr_matrix <- as.matrix(combat_expr)

# Sample grouping
sample_names <- colnames(expr_matrix)
group_info <- ifelse(grepl("^Ctrl|Control", sample_names), "Normal", "AAA")
names(group_info) <- sample_names

# Keep only Normal and AAA
keep_idx <- group_info %in% c("Normal", "AAA")
expr_matrix <- expr_matrix[, keep_idx]
group_info <- group_info[keep_idx]

cat(sprintf("\nHuman data: Normal = %d, AAA = %d\n", 
            sum(group_info == "Normal"), sum(group_info == "AAA")))

# -----------------------------------------------------------------------------
# Part 3: Mouse to human gene conversion
# -----------------------------------------------------------------------------

convert_to_human <- function(mouse_genes, weights, name) {
  if(length(mouse_genes) == 0) {
    cat(sprintf("%s: No genes to convert\n", name))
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

# Fibro_3 conversion
fibro3_map <- NULL
if(exists("fibro3_all_genes") && length(fibro3_all_genes) > 0) {
  fibro3_map <- convert_to_human(fibro3_all_genes, fibro3_all_weights, "Fibro_3")
}

# ProtMac conversion
protmac_map <- NULL
if(exists("protmac_all_genes") && length(protmac_all_genes) > 0) {
  protmac_map <- convert_to_human(protmac_all_genes, protmac_all_weights, "ProtMac")
}

# -----------------------------------------------------------------------------
# Part 4: Calculate weighted signature scores
# -----------------------------------------------------------------------------

calculate_weighted_score <- function(valid_genes, valid_weights, expr_matrix) {
  expr_sub <- expr_matrix[valid_genes, ]
  score <- colSums(expr_sub * valid_weights)
  return(score)
}

# Fibro_3 score
if(!is.null(fibro3_map) && fibro3_map$n_available >= 3) {
  fibro3_score <- calculate_weighted_score(
    fibro3_map$genes, fibro3_map$weights, expr_matrix
  )
} else {
  cat("Warning: Not enough Fibro_3 genes mapped\n")
  fibro3_score <- NULL
}

# ProtMac score
if(!is.null(protmac_map) && protmac_map$n_available >= 3) {
  protmac_score <- calculate_weighted_score(
    protmac_map$genes, protmac_map$weights, expr_matrix
  )
} else {
  cat("Warning: Not enough ProtMac genes mapped\n")
  protmac_score <- NULL
}

# -----------------------------------------------------------------------------
# Part 5: Statistical analysis with Welch's t-test
# -----------------------------------------------------------------------------

score_df <- data.frame(
  Sample = names(group_info),
  Group = as.character(group_info)
)

# Set factor order: Normal first, AAA second
score_df$Group <- factor(score_df$Group, levels = c("Normal", "AAA"))

# Function to get significance stars
get_stars <- function(p) {
  if(p < 0.0001) return("****")
  if(p < 0.001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return("*")
  return("ns")
}

# Fibro_3 analysis
if(!is.null(fibro3_score)) {
  score_df$Fibro3 <- as.numeric(fibro3_score)
  normal_f3 <- score_df$Fibro3[score_df$Group == "Normal"]
  aaa_f3 <- score_df$Fibro3[score_df$Group == "AAA"]
  
  # Welch's t-test (does not assume equal variances)
  welch_f3 <- t.test(normal_f3, aaa_f3, var.equal = FALSE)
  p_f3 <- welch_f3$p.value
  star_f3 <- get_stars(p_f3)
  
  cat("\n========== Fibro_3 Results (Welch's t-test) ==========\n")
  cat(sprintf("Normal (n=%d): mean = %.4f ± %.4f\n", 
              length(normal_f3), mean(normal_f3), sd(normal_f3)))
  cat(sprintf("AAA (n=%d): mean = %.4f ± %.4f\n", 
              length(aaa_f3), mean(aaa_f3), sd(aaa_f3)))
  cat(sprintf("Welch's t-test: t = %.4f, df = %.2f, p = %.6f\n", 
              welch_f3$statistic, welch_f3$parameter, p_f3))
  cat(sprintf("95%% CI: [%.4f, %.4f]\n", welch_f3$conf.int[1], welch_f3$conf.int[2]))
}

# ProtMac analysis
if(!is.null(protmac_score)) {
  score_df$ProtMac <- as.numeric(protmac_score)
  normal_pm <- score_df$ProtMac[score_df$Group == "Normal"]
  aaa_pm <- score_df$ProtMac[score_df$Group == "AAA"]
  
  welch_pm <- t.test(normal_pm, aaa_pm, var.equal = FALSE)
  p_pm <- welch_pm$p.value
  star_pm <- get_stars(p_pm)
  
  cat("\n========== ProtMac Results (Welch's t-test) ==========\n")
  cat(sprintf("Normal (n=%d): mean = %.4f ± %.4f\n", 
              length(normal_pm), mean(normal_pm), sd(normal_pm)))
  cat(sprintf("AAA (n=%d): mean = %.4f ± %.4f\n", 
              length(aaa_pm), mean(aaa_pm), sd(aaa_pm)))
  cat(sprintf("Welch's t-test: t = %.4f, df = %.2f, p = %.6f\n", 
              welch_pm$statistic, welch_pm$parameter, p_pm))
  cat(sprintf("95%% CI: [%.4f, %.4f]\n", welch_pm$conf.int[1], welch_pm$conf.int[2]))
}

# -----------------------------------------------------------------------------
# Part 6: Visualization with significance stars
# -----------------------------------------------------------------------------

group_colors <- c("Normal" = "#8A9BB1", "AAA" = "#C0392B")

# Unified beautification function with star annotation
beautify_plot <- function(p, title, subtitle, y_label, star, p_val, y_max) {
  p +
    geom_boxplot(width = 0.5, alpha = 0.85, outlier.shape = 21, 
                 color = "black", linewidth = 0.4) +
    geom_jitter(width = 0.15, size = 2, alpha = 0.7, 
                shape = 21, fill = "white", stroke = 0.3) +
    scale_fill_manual(values = group_colors) +
    labs(title = title, 
         subtitle = subtitle,
         x = NULL, y = y_label) +
    annotate("text", x = 1.5, y = y_max * 1.05, label = star, size = 8, 
             fontface = "bold", color = "black") +
    annotate("text", x = 1.5, y = y_max * 0.93, 
             label = paste0("p = ", format(p_val, scientific = TRUE, digits = 3)), 
             size = 3.5, color = "gray30") +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5, color = "gray40"),
      axis.text = element_text(color = "black", size = 10),
      axis.text.x = element_text(face = "bold"),
      axis.title.y = element_text(face = "bold", size = 10),
      panel.grid.major = element_line(color = "gray95", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
}

# Fibro_3 boxplot
if(!is.null(fibro3_score)) {
  p1 <- ggplot(score_df, aes(x = Group, y = Fibro3, fill = Group)) %>%
    beautify_plot(
      title = "A",
      subtitle = paste0("Fibro_3 weighted signature (", fibro3_map$n_available, " genes)"),
      y_label = "Weighted score",
      star = star_f3,
      p_val = p_f3,
      y_max = max(score_df$Fibro3, na.rm = TRUE)
    )
} else {
  p1 <- NULL
}

# ProtMac boxplot
if(!is.null(protmac_score)) {
  p2 <- ggplot(score_df, aes(x = Group, y = ProtMac, fill = Group)) %>%
    beautify_plot(
      title = "B",
      subtitle = paste0("ProtMac weighted signature (", protmac_map$n_available, " genes)"),
      y_label = "Weighted score",
      star = star_pm,
      p_val = p_pm,
      y_max = max(score_df$ProtMac, na.rm = TRUE)
    )
} else {
  p2 <- NULL
}

# Combined figure
if(!is.null(p1) && !is.null(p2)) {
  combined <- p1 + p2 +
    plot_annotation(
      title = "Supplementary Figure S4",
      subtitle = "Validation of Fibro_3 and ProtMac cell states in human AAA",
      theme = theme(
        plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
        plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40")
      )
    )
  print(combined)
  ggsave("Supplementary_Figure_S4.pdf", combined, width = 9, height = 5, dpi = 300)
}

# -----------------------------------------------------------------------------
# Part 7: Save results
# -----------------------------------------------------------------------------
write.csv(score_df, "Supplementary_Table_S4_Signature_Scores.csv", row.names = FALSE)

cat("\n========== Analysis Complete ==========\n")
cat(sprintf("Fibro_3: %d genes, Welch's t-test p = %.6f\n", 
            ifelse(!is.null(fibro3_map), fibro3_map$n_available, 0), p_f3))
cat(sprintf("ProtMac: %d genes, Welch's t-test p = %.6f\n", 
            ifelse(!is.null(protmac_map), protmac_map$n_available, 0), p_pm))
cat("\nOutput files:\n")
cat("  - Supplementary_Figure_S4.pdf\n")
cat("  - Supplementary_Table_S4_Signature_Scores.csv\n")
