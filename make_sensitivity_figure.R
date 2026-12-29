#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(grid)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(script_path) == 0) getwd() else dirname(normalizePath(script_path[1]))
setwd(script_dir)

requested <- commandArgs(trailingOnly = TRUE)
if (any(!requested %in% "--study-comparisons-only")) stop("Unknown sensitivity-figure argument.")
study_only <- "--study-comparisons-only" %in% requested
results_dir <- "ipf_sensitivity_results"
tables_dir <- file.path(results_dir, "tables")
if (!study_only) {
sens <- read.csv(file.path(tables_dir, "sensitivity_vs_baseline.csv"), stringsAsFactors = FALSE)
summ <- read.csv(file.path(tables_dir, "sensitivity_summary.csv"), stringsAsFactors = FALSE)
donors <- read.csv(file.path(results_dir, "qc", "donor_age_diagnostics.csv"), stringsAsFactors = FALSE)
influence <- read.csv(file.path(tables_dir, "age_donor_influence.csv"), stringsAsFactors = FALSE)
pathways <- read.csv(file.path(tables_dir, "gsea_sensitivity_summary.csv"), stringsAsFactors = FALSE)

palette_publication <- c("Age/support sensitivity" = "#D55E00",
                         "Study omission" = "#0072B2", "Donor influence" = "#009E73")

analysis_label <- function(x) {
  labels <- sub("^leave_out_", "Omit ", x)
  labels[x == "no_age"] <- "No age adjustment"
  labels[x == "common_age_support"] <- "Common age range"
  labels[x == "leave_out_influential_age_donor"] <- "Omit influential age donor"
  labels
}

analysis_group <- function(x) {
  ifelse(x == "leave_out_influential_age_donor", "Donor influence",
         ifelse(grepl("^leave_out_GSE", x), "Study omission", "Age/support sensitivity"))
}

save_pair <- function(path, left, right, width = 13, height = 8) {
  pdf(path, width = width, height = height, useDingbats = FALSE)
  on.exit(dev.off(), add = TRUE)
  grid.newpage()
  left_grob <- ggplotGrob(left)
  right_grob <- ggplotGrob(right)
  if (length(left_grob$heights) == length(right_grob$heights)) {
    heights <- unit.pmax(left_grob$heights, right_grob$heights)
    left_grob$heights <- heights
    right_grob$heights <- heights
  }
  pushViewport(viewport(layout = grid.layout(1, 2)))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.draw(left_grob)
  popViewport()
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid.draw(right_grob)
  popViewport()
  popViewport()
}

plot_df <- sens[sens$contrast == "disease_average", , drop = FALSE]
plot_df <- merge(plot_df, summ[, c("analysis", "samples", "donors")], by = "analysis")
plot_df$analysis_label <- analysis_label(plot_df$analysis)
plot_df$group <- analysis_group(plot_df$analysis)
plot_df$analysis_label <- factor(plot_df$analysis_label,
                                 levels = rev(plot_df$analysis_label[order(plot_df$pearson_logFC)]))
p1 <- ggplot(plot_df, aes(x = pearson_logFC, y = analysis_label, fill = group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", pearson_logFC)), hjust = -0.15, size = 3.2) +
  scale_x_continuous(limits = c(min(0, min(plot_df$pearson_logFC) - 0.05), 1.12),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = palette_publication) +
  guides(fill = guide_legend(nrow = 3)) +
  labs(x = "Disease-effect correlation with primary fit", y = NULL, fill = NULL,
       title = "Effect-estimate stability") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
p2 <- ggplot(plot_df, aes(x = shared_sig, y = analysis_label, fill = group)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = shared_sig), hjust = -0.1, size = 3.2) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  scale_fill_manual(values = palette_publication) +
  labs(x = "Shared DE genes with primary fit\n(FDR < 0.05 and |log2FC| >= 1)", y = NULL,
       title = "DE-list overlap") +
  theme_minimal(base_size = 11) + theme(legend.position = "none")
save_pair(file.path(results_dir, "figures_sensitivity_summary.pdf"), p1, p2)
write.csv(plot_df, file.path(tables_dir, "sensitivity_plot_data.csv"), row.names = FALSE)

common_lower <- max(tapply(donors$Age, donors$Group, min))
common_upper <- min(tapply(donors$Age, donors$Group, max))
donors$Condition <- factor(donors$Condition, levels = c("Healthy", "IPF"))
donors$Sex <- factor(donors$Sex, levels = c("female", "male"))
p <- ggplot(donors, aes(x = Age, y = Condition, color = Condition)) +
  annotate("rect", xmin = common_lower, xmax = common_upper, ymin = -Inf, ymax = Inf,
           fill = "#EEEEEE", color = NA) +
  geom_point(position = position_jitter(width = 0, height = 0.12, seed = 42), size = 2.4) +
  facet_grid(Sex ~ GEO, drop = FALSE) +
  scale_color_manual(values = c("Healthy" = "#0072B2", "IPF" = "#D55E00")) +
  scale_x_continuous(breaks = seq(20, 80, 10)) +
  labs(title = "Donor age distributions", x = "Age (years)", y = NULL,
       subtitle = paste0("One point per donor; shading marks the shared ", common_lower,
                         "-", common_upper, "-year age range")) +
  theme_bw(base_size = 11) + theme(legend.position = "none")
ggsave(file.path(results_dir, "figures_age_distributions.pdf"), p,
        width = 13, height = 6, device = cairo_pdf)

age_df <- sens[startsWith(sens$contrast, "age_"), , drop = FALSE]
age_df$current_fdr_005 <- vapply(seq_len(nrow(age_df)), function(i) {
  table <- read.csv(file.path(tables_dir, paste0("de_", age_df$contrast[i], "_", age_df$analysis[i], ".csv")))
  sum(table$adj.P.Val < 0.05)
}, integer(1))
age_df$baseline_fdr_005 <- vapply(age_df$contrast, function(contrast) {
  sum(read.csv(file.path("ipf_analysis_results", "tables", paste0("de_", contrast, ".csv")))$adj.P.Val < 0.05)
}, integer(1))
contrast_labels <- c(age_disease_female = "Female age-slope difference",
                     age_disease_male = "Male age-slope difference",
                     age_disease_average = "Equal-sex average age-slope difference")
age_df$contrast_label <- factor(unname(contrast_labels[age_df$contrast]),
                                levels = unname(contrast_labels))
age_df$analysis_label <- analysis_label(age_df$analysis)
ordering <- aggregate(pearson_logFC ~ analysis_label, age_df, mean)
age_df$analysis_label <- factor(age_df$analysis_label, levels = rev(ordering$analysis_label[order(ordering$pearson_logFC)]))
p1 <- ggplot(age_df, aes(x = pearson_logFC, y = analysis_label)) +
  geom_col(fill = "#0072B2", width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", pearson_logFC),
                hjust = ifelse(pearson_logFC >= 0, -0.15, 1.15)), size = 3) +
  facet_wrap(~ contrast_label, ncol = 1, scales = "free_y") +
  scale_x_continuous(limits = c(min(0, min(age_df$pearson_logFC) - 0.12), 1.15),
                     breaks = seq(-1, 1, by = 0.25)) +
  labs(title = "Age-effect estimate stability", x = "Correlation with primary age-effect estimates", y = NULL) +
  theme_minimal(base_size = 10.5)
baseline_lines <- unique(age_df[, c("contrast_label", "baseline_fdr_005")])
p2 <- ggplot(age_df, aes(x = current_fdr_005, y = analysis_label)) +
  geom_vline(data = baseline_lines, aes(xintercept = baseline_fdr_005),
             color = "#7F7F7F", linetype = 2) +
  geom_col(fill = "#009E73", width = 0.7) +
  geom_text(aes(label = current_fdr_005), hjust = -0.15, size = 3) +
  facet_wrap(~ contrast_label, ncol = 1, scales = "free") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(title = "Gene-level age associations", x = "Genes with FDR < 0.05; dashed line: primary count", y = NULL) +
  theme_minimal(base_size = 10.5)
save_pair(file.path(results_dir, "figures_age_sensitivity_summary.pdf"), p1, p2, height = 10)
write.csv(age_df, file.path(tables_dir, "age_sensitivity_plot_data.csv"), row.names = FALSE)

influence_df <- influence[influence$contrast == "age_disease_average", , drop = FALSE]
influence_labels <- head(influence_df[order(-influence_df$rms_standardized_effect_change), ], 3)
group_colors <- c("Healthy_female" = "#0072B2", "Healthy_male" = "#009E73",
                  "IPF_female" = "#D55E00", "IPF_male" = "#E69F00")
p <- ggplot(influence_df, aes(x = Age, y = rms_standardized_effect_change, color = paste(Condition, Sex, sep = "_"))) +
  geom_point(aes(shape = GEO), size = 2.8) +
  geom_text_repel(data = influence_labels, aes(label = Donor_ID), size = 3.1, seed = 42,
                  show.legend = FALSE, max.overlaps = Inf) +
  scale_color_manual(values = group_colors, labels = function(x) gsub("_", " ", x, fixed = TRUE)) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  labs(title = "Donor-deletion influence on age-effect estimates",
       subtitle = "Equal-sex average IPF-versus-healthy age-slope contrast",
       x = "Omitted donor age (years)", y = "RMS age-effect change / primary SE",
       color = "Disease-sex group", shape = "Study") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(results_dir, "figures_age_donor_influence.pdf"), p,
        width = 10, height = 7.5, device = cairo_pdf)

pathway_df <- pathways[pathways$contrast == "age_disease_average", , drop = FALSE]
pathway_df$analysis_label <- factor(analysis_label(pathway_df$analysis), levels = levels(age_df$analysis_label))
pathway_df$collection <- gsub("_", " ", pathway_df$collection, fixed = TRUE)
pathway_df$group <- analysis_group(pathway_df$analysis)
p <- ggplot(pathway_df, aes(x = spearman_NES, y = analysis_label, color = group)) +
  geom_segment(aes(x = 0, xend = spearman_NES, yend = analysis_label), linewidth = 0.6, color = "#C7C7C7") +
  geom_point(size = 2.8) +
  facet_wrap(~ collection, ncol = 2) +
  scale_color_manual(values = palette_publication) +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
  labs(title = "Age-pathway estimate stability", x = "Spearman correlation of NES with primary fit",
       y = NULL, color = NULL) +
  theme_bw(base_size = 10.5) + theme(legend.position = "bottom")
ggsave(file.path(results_dir, "figures_age_pathway_stability.pdf"), p,
        width = 13, height = 10, device = cairo_pdf)

message("Sensitivity figures completed.")
}

comparison_dir <- file.path(results_dir, "study_comparisons")
if (!dir.exists(comparison_dir)) {
  stop("Study-specific results are missing; run ipf_sensitivity_analysis.R first.")
}
comparison_tables <- file.path(comparison_dir, "tables")
effects <- read.csv(file.path(comparison_tables, "gene_effect_comparisons.csv"))
representative <- read.csv(file.path(comparison_tables, "representative_genes.csv"))
models <- read.csv(file.path(comparison_dir, "qc", "study_model_summary.csv"))
studies <- sort(models$GEO)
figure_dir <- file.path(comparison_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
study_labels <- setNames(studies, studies)
study_labels[models$GEO[models$layout_confounded]] <- paste0(models$GEO[models$layout_confounded], " (layout)")

forest <- effects[effects$gene_id %in% representative$gene_id & effects$tested_in_study, ]
forest$study_label <- unname(study_labels[forest$GEO])
forest$estimate_source <- ifelse(forest$layout_confounded, "Layout-confounded study", "Study-specific")
primary <- unique(effects[effects$gene_id %in% representative$gene_id,
                          c("gene_id", "gene_label", "primary_logFC", "primary_CI_L", "primary_CI_R")])
reference <- data.frame(gene_id = primary$gene_id, gene_label = primary$gene_label,
  study_logFC = primary$primary_logFC, study_CI_L = primary$primary_CI_L,
  study_CI_R = primary$primary_CI_R, study_label = "Primary pooled", estimate_source = "Primary pooled")
columns <- c("gene_id", "gene_label", "study_logFC", "study_CI_L", "study_CI_R", "study_label", "estimate_source")
forest <- rbind(forest[, columns], reference)
forest$gene_label <- factor(forest$gene_label, levels = representative$gene_label)
forest$study_label <- factor(forest$study_label, levels = rev(c(unname(study_labels), "Primary pooled")))
untested <- effects[effects$gene_id %in% representative$gene_id & !effects$tested_in_study, ]
untested$gene_label <- factor(untested$gene_label, levels = representative$gene_label)
untested$study_label <- factor(unname(study_labels[untested$GEO]), levels = levels(forest$study_label))
source_colors <- c("Study-specific" = "#0072B2", "Layout-confounded study" = "#D55E00", "Primary pooled" = "#333333")
p <- ggplot(forest, aes(x = study_logFC, y = study_label, color = estimate_source)) +
  geom_vline(xintercept = 0, color = "#AAAAAA", linetype = 2) +
  geom_segment(aes(x = study_CI_L, xend = study_CI_R, yend = study_label), linewidth = 0.6) +
  geom_point(aes(shape = estimate_source), size = 2.7) +
  geom_text(data = untested, aes(x = 0, y = study_label, label = "Not tested"),
              inherit.aes = FALSE, color = "#666666", size = 2.8) +
  facet_wrap(~ gene_label, ncol = 2, scales = "free_x") +
  scale_color_manual(values = source_colors) +
  scale_shape_manual(values = c("Study-specific" = 16, "Layout-confounded study" = 17, "Primary pooled" = 18)) +
  labs(title = "Study-specific disease effects for representative genes",
       subtitle = "Five upregulated and five downregulated symbol-annotated genes, selected by primary DE P value",
       x = "IPF versus healthy log2 expression difference (pointwise 95% CI)", y = NULL,
       color = NULL, shape = NULL,
       caption = "Not tested: gene did not pass the within-study expression filter.") +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 9),
        panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        plot.margin = margin(12, 15, 12, 12))
ggsave(file.path(figure_dir, "study_gene_effects.pdf"), p, width = 13.5, height = 12, device = cairo_pdf)

central <- read.csv(file.path(comparison_tables, "central_pathways_by_study.csv"))
pathway_labels <- c(REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION = "Extracellular matrix\norganization",
                    REACTOME_COMPLEMENT_CASCADE = "Complement cascade",
                    REACTOME_CD22_MEDIATED_BCR_REGULATION = "CD22-mediated B-cell\nreceptor regulation")
baseline <- read.csv("ipf_analysis_results/gsea/gsea_disease_average_Reactome.csv")
baseline <- baseline[match(names(pathway_labels), baseline$pathway), ]
plot_pathways <- central[, c("GEO", "pathway", "NES", "padj", "tested_in_study")]
plot_pathways <- rbind(plot_pathways,
  data.frame(GEO = "Primary pooled", pathway = baseline$pathway,
              NES = baseline$NES, padj = baseline$padj, tested_in_study = TRUE))
plot_pathways$study_label <- ifelse(plot_pathways$GEO == "Primary pooled", "Primary pooled",
                                    unname(study_labels[plot_pathways$GEO]))
plot_pathways$study_label <- factor(plot_pathways$study_label, levels = c(unname(study_labels), "Primary pooled"))
plot_pathways$pathway_label <- factor(unname(pathway_labels[plot_pathways$pathway]),
                                      levels = rev(unname(pathway_labels)))
plot_pathways$label <- ifelse(plot_pathways$tested_in_study,
                              paste0(sprintf("%.2f", plot_pathways$NES),
                                     ifelse(!is.na(plot_pathways$padj) & plot_pathways$padj < 0.05, "*", "")), "Not tested")
limit <- max(abs(plot_pathways$NES), na.rm = TRUE)
plot_pathways$text_color <- ifelse(!is.na(plot_pathways$NES) & abs(plot_pathways$NES) > 0.65 * limit, "white", "black")
p <- ggplot(plot_pathways, aes(x = study_label, y = pathway_label, fill = NES)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = label, color = text_color), size = 4, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                        limits = c(-limit, limit), na.value = "#DDDDDD") +
  scale_x_discrete(labels = function(x) gsub(" (layout)", "\n(layout)", x, fixed = TRUE)) +
  labs(title = "Central matrix and immune pathways by study",
       subtitle = "Study-specific and primary pooled estimates",
       x = NULL, y = NULL, fill = "NES",
       caption = paste("* FDR < 0.05 within each analysis and collection.",
                       "Not tested: fewer than 10 pathway genes in the study's ranked universe.", sep = "\n")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 10),
        plot.caption = element_text(hjust = 0, size = 9), plot.margin = margin(15, 15, 15, 15))
ggsave(file.path(figure_dir, "study_central_pathways.pdf"), p, width = 13, height = 5.5, device = cairo_pdf)

agreement <- read.csv(file.path(comparison_tables, "pairwise_study_agreement.csv"))
mirrored <- agreement
mirrored$study_1 <- agreement$study_2
mirrored$study_2 <- agreement$study_1
matrix_data <- rbind(agreement, mirrored)
matrix_data <- rbind(matrix_data,
  data.frame(study_1 = studies, study_2 = studies, genes_compared = models$genes_tested[match(studies, models$GEO)],
    pearson_logFC = 1, spearman_logFC = 1, direction_agreement = 1,
    includes_layout_confounded_study = studies %in% models$GEO[models$layout_confounded]))
matrix_data$study_1 <- factor(matrix_data$study_1, levels = studies)
matrix_data$study_2 <- factor(matrix_data$study_2, levels = rev(studies))
matrix_data$text_color <- ifelse(abs(matrix_data$pearson_logFC) > 0.65, "white", "black")
p <- ggplot(matrix_data, aes(x = study_1, y = study_2, fill = pearson_logFC)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", pearson_logFC), color = text_color), size = 5, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
  scale_x_discrete(labels = function(x) gsub(" (layout)", "\n(layout)", unname(study_labels[x]), fixed = TRUE)) +
  scale_y_discrete(labels = function(x) unname(study_labels[x])) +
  coord_fixed() +
  labs(title = "Agreement between independent study disease effects",
       subtitle = "Pearson correlation over all genes tested in both studies",
       x = NULL, y = NULL, fill = "Pearson r") +
  theme_minimal(base_size = 10.5) +
  theme(panel.grid = element_blank(), plot.caption = element_text(hjust = 0, size = 9),
        plot.margin = margin(15, 15, 15, 15))
ggsave(file.path(figure_dir, "study_pairwise_effect_agreement.pdf"), p, width = 11.5, height = 8, device = cairo_pdf)
message("Study-specific comparison figures completed.")
