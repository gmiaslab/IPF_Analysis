#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(fgsea)
  library(msigdbr)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  script_path <- sub("--file=", "", args[grep("^--file=", args)])
  if (length(script_path) == 0) return(getwd())
  dirname(normalizePath(script_path[1]))
}

prepare_primary_metadata <- function(metadata, primary_metadata, count_columns) {
  required <- c("Run", "Condition", "Sex", "Age", "GEO", "LibraryLayout",
                "Subject", "Donor_ID", "Included_In_Primary_Analysis")
  if (!all(required %in% names(metadata)) || !all(c(required, "Age_z") %in% names(primary_metadata))) {
    stop("Complete donor-aware inputs and refreshed main-analysis metadata are required.")
  }
  if (anyDuplicated(metadata$Run) || anyDuplicated(primary_metadata$Run) ||
      anyNA(metadata$Included_In_Primary_Analysis) ||
      !all(metadata$Included_In_Primary_Analysis %in% c(0, 1))) {
    stop("Invalid sample identifiers or primary-analysis inclusion flags.")
  }
  metadata <- metadata[metadata$Included_In_Primary_Analysis == 1, , drop = FALSE]
  metadata <- metadata[order(metadata$Run), , drop = FALSE]
  if (!setequal(metadata$Run, primary_metadata$Run) || any(!metadata$Run %in% count_columns) ||
      any(!complete.cases(metadata[, required, drop = FALSE]))) {
    stop("Primary cohort does not match the main-analysis inputs; rerun the main analysis first.")
  }
  primary_metadata <- primary_metadata[match(metadata$Run, primary_metadata$Run), , drop = FALSE]
  for (column in required) {
    if (!identical(as.character(metadata[[column]]), as.character(primary_metadata[[column]]))) {
      stop("Main-analysis metadata differ from current inputs in ", column, ".")
    }
  }
  if (!is.numeric(metadata$Age) || any(!is.finite(metadata$Age)) ||
      length(unique(metadata$Age)) < 2L || any(metadata$Subject != metadata$Donor_ID)) {
    stop("Invalid ages or inconsistent Subject/Donor_ID annotations.")
  }
  donor_fields <- c("GEO", "Condition", "Sex", "Age")
  consistent <- vapply(split(metadata, metadata$Donor_ID), function(records) {
    all(vapply(records[, donor_fields, drop = FALSE], function(x) length(unique(x)) == 1L, logical(1)))
  }, logical(1))
  if (any(!consistent)) stop("Inconsistent donor-level covariates.")
  metadata$Age_z <- (metadata$Age - mean(metadata$Age)) / sd(metadata$Age)
  if (max(abs(metadata$Age_z - primary_metadata$Age_z)) > 1e-10) {
    stop("Age centering/scaling differ from the primary model.")
  }
  metadata
}

subset_sensitivity_data <- function(metadata, counts, exclude_geo = NULL,
                                    exclude_donor = NULL, age_range = NULL) {
  keep <- rep(TRUE, nrow(metadata))
  if (!is.null(exclude_geo)) keep <- keep & !metadata$GEO %in% exclude_geo
  if (!is.null(exclude_donor)) keep <- keep & !metadata$Donor_ID %in% exclude_donor
  if (!is.null(age_range)) {
    if (length(age_range) != 2L || any(!is.finite(age_range)) || age_range[1] >= age_range[2]) {
      stop("Common-age support must be a nonzero finite interval.")
    }
    keep <- keep & metadata$Age >= age_range[1] & metadata$Age <= age_range[2]
  }
  meta <- metadata[keep, , drop = FALSE]
  if (nrow(meta) == 0) stop("No samples remain in this sensitivity analysis.")
  meta$Condition <- factor(meta$Condition, levels = c("Healthy", "IPF"))
  meta$Sex <- factor(meta$Sex, levels = c("female", "male"))
  meta$GEO <- factor(meta$GEO)
  meta$LibraryLayout <- factor(meta$LibraryLayout)
  meta$Subject <- factor(meta$Subject)
  meta$Donor_ID <- factor(meta$Donor_ID)
  meta$Group <- factor(paste(meta$Condition, meta$Sex, sep = "_"),
                      levels = c("Healthy_female", "Healthy_male", "IPF_female", "IPF_male"))
  list(metadata = meta, counts = counts[, meta$Run, drop = FALSE])
}

build_sensitivity_design <- function(meta, include_age = TRUE) {
  terms <- c("0 + Group",
             if (nlevels(meta$GEO) > 1L) "GEO",
             if (nlevels(meta$LibraryLayout) > 1L) "LibraryLayout",
             if (include_age) "Group:Age_z")
  design <- model.matrix(as.formula(paste("~", paste(terms, collapse = " + "))), meta)
  colnames(design) <- make.names(colnames(design))
  if (any(!is.finite(design))) stop("Nonfinite model-design values.")
  decomposition <- qr(design)
  dropped <- character()
  if (decomposition$rank < ncol(design)) {
    null_space <- svd(design, nu = 0, nv = ncol(design))$v[
      , seq.int(decomposition$rank + 1L, ncol(design)), drop = FALSE]
    contrasts <- make_sensitivity_contrasts(design, include_age)
    if (any(abs(crossprod(null_space, contrasts)) > 1e-8)) {
      stop("Covariate aliasing makes disease-sex or age contrasts non-estimable.")
    }
    dependent <- decomposition$pivot[seq.int(decomposition$rank + 1L, ncol(design))]
    dropped <- colnames(design)[dependent]
    if (any(startsWith(dropped, "Group"))) {
      stop("Disease-sex or age contrasts are not estimable: ", paste(dropped, collapse = ", "))
    }
    design <- design[, -dependent, drop = FALSE]
  }
  if (qr(design)$rank != ncol(design) || nrow(design) - ncol(design) < 2L) {
    stop("Insufficient rank or residual degrees of freedom.")
  }
  list(design = design, dropped = dropped)
}

make_sensitivity_contrasts <- function(design, include_age = TRUE, requested = NULL) {
  expressions <- c(
    disease_female = "GroupIPF_female - GroupHealthy_female",
    disease_male = "GroupIPF_male - GroupHealthy_male",
    disease_average = "((GroupIPF_female - GroupHealthy_female) + (GroupIPF_male - GroupHealthy_male)) / 2",
    disease_sex_interaction = "(GroupIPF_male - GroupHealthy_male) - (GroupIPF_female - GroupHealthy_female)"
  )
  if (include_age) {
    expressions <- c(expressions,
      age_disease_female = "GroupIPF_female.Age_z - GroupHealthy_female.Age_z",
      age_disease_male = "GroupIPF_male.Age_z - GroupHealthy_male.Age_z",
      age_disease_average = "((GroupIPF_female.Age_z - GroupHealthy_female.Age_z) + (GroupIPF_male.Age_z - GroupHealthy_male.Age_z)) / 2")
  }
  if (!is.null(requested)) {
    if (!all(requested %in% names(expressions))) stop("Requested contrast is unavailable.")
    expressions <- expressions[requested]
  }
  result <- makeContrasts(contrasts = unname(expressions), levels = design)
  colnames(result) <- names(expressions)
  result
}

fit_sensitivity_model <- function(counts, meta, primary_gene_ids, annotation,
                                  include_age = TRUE, requested = NULL) {
  dge <- DGEList(counts = counts)
  keep <- filterByExpr(dge, group = meta$Group) & rownames(dge) %in% primary_gene_ids
  if (sum(keep) < 2L) stop("Insufficient expressed primary-analysis genes.")
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  design_info <- build_sensitivity_design(meta, include_age)
  design <- design_info$design
  initial_voom <- voom(dge, design, plot = FALSE)
  cor_genes <- head(order(apply(initial_voom$E, 1, var), decreasing = TRUE), 500L)
  correlation <- if (all(table(meta$Donor_ID) == 1L)) 0 else {
    duplicateCorrelation(initial_voom[cor_genes, ], design, block = meta$Donor_ID)$consensus.correlation
  }
  if (!is.finite(correlation)) stop("Could not estimate within-donor correlation.")
  weighted_voom <- voom(dge, design, plot = FALSE, block = meta$Donor_ID, correlation = correlation)
  fit <- lmFit(weighted_voom, design, block = meta$Donor_ID, correlation = correlation)
  contrasts <- make_sensitivity_contrasts(design, include_age, requested)
  fit <- eBayes(contrasts.fit(fit, contrasts), robust = TRUE)
  tables <- setNames(lapply(colnames(contrasts), function(name) {
    table <- topTable(fit, coef = name, number = Inf, sort.by = "P", confint = 0.95)
    table$gene_id <- rownames(table)
    index <- match(table$gene_id, rownames(fit$coefficients))
    table$SE <- fit$stdev.unscaled[index, name] * sqrt(fit$s2.post[index])
    columns <- intersect(c("gene_id_noversion", "gene_name", "gene_label", "entrezid"), names(annotation))
    table <- cbind(table, annotation[match(table$gene_id, annotation$gene_id), columns, drop = FALSE])
    table$effect_type <- if (startsWith(name, "age_")) "age_slope_difference" else "expression_contrast"
    table$effect_unit <- if (startsWith(name, "age_")) "log2_expression_per_age_SD" else "log2_expression"
    table$direction <- ifelse(table$logFC > 0, "up", "down")
    table[order(table$P.Value, -abs(table$logFC)), , drop = FALSE]
  }), colnames(contrasts))
  list(tables = tables, metadata = meta, correlation = correlation, design = design,
       dropped = design_info$dropped, genes_tested = nrow(dge))
}

de_genes <- function(table, fdr = 0.05, effect_cutoff = 1) {
  table$gene_id[table$adj.P.Val < fdr & abs(table$logFC) >= effect_cutoff]
}

compare_to_baseline <- function(table, baseline, analysis, contrast) {
  if (anyDuplicated(table$gene_id) || anyDuplicated(baseline$gene_id) ||
      !all(table$gene_id %in% baseline$gene_id)) stop("Incompatible sensitivity gene universe.")
  common <- merge(baseline[, c("gene_id", "logFC", "SE", "adj.P.Val")],
                  table[, c("gene_id", "logFC", "SE", "adj.P.Val")],
                  by = "gene_id", suffixes = c("_baseline", "_current"))
  baseline_sig <- de_genes(baseline)
  current_sig <- de_genes(table)
  difference <- common$logFC_current - common$logFC_baseline
  standardized_difference <- difference / common$SE_baseline
  data.frame(
    analysis = analysis, contrast = contrast, genes_compared = nrow(common),
    baseline_genes_tested = nrow(baseline), current_genes_tested = nrow(table),
    pearson_logFC = cor(common$logFC_baseline, common$logFC_current),
    spearman_logFC = cor(common$logFC_baseline, common$logFC_current, method = "spearman"),
    median_absolute_effect_difference = median(abs(difference)),
    max_absolute_effect_difference = max(abs(difference)),
    rms_standardized_effect_change = sqrt(mean(standardized_difference^2)),
    max_absolute_standardized_effect_change = max(abs(standardized_difference)),
    median_SE_ratio_current_to_baseline = median(common$SE_current / common$SE_baseline),
    direction_agreement = mean(sign(common$logFC_baseline) == sign(common$logFC_current)),
    baseline_sig = length(baseline_sig), current_sig = length(current_sig),
    shared_sig = sum(baseline_sig %in% current_sig),
    baseline_only = sum(baseline_sig %in% common$gene_id & !baseline_sig %in% current_sig),
    baseline_sig_untested = sum(!baseline_sig %in% common$gene_id),
    current_only = sum(!current_sig %in% baseline_sig),
    stringsAsFactors = FALSE
  )
}

age_gene_stability <- function(tables, baseline_tables, analysis) {
  rows <- lapply(intersect(names(tables), names(baseline_tables)), function(contrast) {
    if (!startsWith(contrast, "age_")) return(NULL)
    baseline <- baseline_tables[[contrast]]
    selected <- baseline[baseline$adj.P.Val < 0.05, , drop = FALSE]
    if (nrow(selected) == 0L) return(NULL)
    current <- tables[[contrast]][match(selected$gene_id, tables[[contrast]]$gene_id), , drop = FALSE]
    data.frame(
      analysis = analysis, contrast = contrast, gene_id = selected$gene_id,
      gene_label = selected$gene_label, tested_in_refit = !is.na(current$gene_id),
      baseline_effect = selected$logFC, baseline_SE = selected$SE,
      baseline_CI_L = selected$CI.L, baseline_CI_R = selected$CI.R,
      baseline_fdr = selected$adj.P.Val, current_effect = current$logFC, current_SE = current$SE,
      current_CI_L = current$CI.L, current_CI_R = current$CI.R, current_fdr = current$adj.P.Val,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

donor_age_diagnostics <- function(meta) {
  design <- build_sensitivity_design(meta)$design
  summed <- rowsum(design, group = as.character(meta$Donor_ID), reorder = FALSE)
  donor_ids <- rownames(summed)
  sizes <- as.integer(table(factor(as.character(meta$Donor_ID), levels = donor_ids)))
  donor_design <- summed / sizes
  decomposition <- qr(donor_design)
  donor_leverage <- rowSums(qr.Q(decomposition)[, seq_len(decomposition$rank), drop = FALSE]^2)
  age_columns <- grepl("[.]Age_z$", colnames(donor_design))
  residual_age <- qr.resid(qr(donor_design[, !age_columns, drop = FALSE]),
                          donor_design[, age_columns, drop = FALSE])
  age_decomposition <- qr(residual_age)
  age_leverage <- rowSums(qr.Q(age_decomposition)[, seq_len(age_decomposition$rank), drop = FALSE]^2)
  donors <- meta[match(donor_ids, as.character(meta$Donor_ID)), , drop = FALSE]
  single_fraction <- rowsum(as.numeric(meta$LibraryLayout == "SINGLE"),
                            group = as.character(meta$Donor_ID), reorder = FALSE)[, 1] / sizes
  data.frame(
    Donor_ID = donor_ids, GEO = as.character(donors$GEO), Condition = as.character(donors$Condition),
    Sex = as.character(donors$Sex), Group = as.character(donors$Group), Age = donors$Age,
    samples = sizes, single_read_fraction = single_fraction, donor_design_leverage = donor_leverage,
    age_partial_leverage = age_leverage, donor_design_rank = decomposition$rank,
    age_design_rank = age_decomposition$rank, stringsAsFactors = FALSE
  )
}

age_support_summary <- function(donors) {
  rows <- list()
  for (study in c("All_studies", sort(unique(donors$GEO)))) {
    for (sex in c("female", "male")) {
      data <- donors[donors$Sex == sex & (study == "All_studies" | donors$GEO == study), , drop = FALSE]
      healthy <- data$Age[data$Condition == "Healthy"]
      ipf <- data$Age[data$Condition == "IPF"]
      minimum <- function(x) if (length(x)) min(x) else NA_real_
      maximum <- function(x) if (length(x)) max(x) else NA_real_
      lower <- if (length(healthy) && length(ipf)) max(min(healthy), min(ipf)) else NA_real_
      upper <- if (length(healthy) && length(ipf)) min(max(healthy), max(ipf)) else NA_real_
      overlap <- is.finite(lower) && is.finite(upper) && lower <= upper
      rows[[length(rows) + 1L]] <- data.frame(
        GEO = study, Sex = sex, healthy_donors = length(healthy), ipf_donors = length(ipf),
        healthy_age_min = minimum(healthy), healthy_age_max = maximum(healthy),
        ipf_age_min = minimum(ipf), ipf_age_max = maximum(ipf),
        healthy_unique_ages = length(unique(healthy)), ipf_unique_ages = length(unique(ipf)),
        overlap_lower = if (overlap) lower else NA_real_,
        overlap_upper = if (overlap) upper else NA_real_,
        nonzero_overlap = overlap && lower < upper,
        healthy_donors_in_overlap = if (overlap) sum(healthy >= lower & healthy <= upper) else 0L,
        ipf_donors_in_overlap = if (overlap) sum(ipf >= lower & ipf <= upper) else 0L
      )
    }
  }
  do.call(rbind, rows)
}

build_gsea_stats <- function(table) {
  table <- table[!is.na(table$gene_label) & table$gene_label != "" & is.finite(table$t), , drop = FALSE]
  table <- table[order(abs(table$t), decreasing = TRUE), , drop = FALSE]
  table <- table[!duplicated(table$gene_label), , drop = FALSE]
  stats <- setNames(table$t, table$gene_label)
  sort(stats, decreasing = TRUE)
}

build_study_design <- function(meta) {
  meta <- droplevels(meta)
  terms <- c("Condition", if (nlevels(meta$Sex) > 1L) "Sex", "Age_z")
  base_design <- model.matrix(reformulate(terms), meta)
  if (!"ConditionIPF" %in% colnames(base_design) ||
      qr(base_design)$rank != ncol(base_design)) {
    stop("Disease, sex, and age effects cannot be estimated in this study.")
  }
  design <- base_design
  layout_confounded <- FALSE
  if (nlevels(meta$LibraryLayout) > 1L) {
    candidate <- model.matrix(reformulate(c(terms, "LibraryLayout")), meta)
    decomposition <- qr(candidate)
    if (decomposition$rank < ncol(candidate)) {
      null_space <- svd(candidate, nu = 0, nv = ncol(candidate))$v[
        , seq.int(decomposition$rank + 1L, ncol(candidate)), drop = FALSE]
      disease <- as.numeric(colnames(candidate) == "ConditionIPF")
      layout_confounded <- any(abs(crossprod(null_space, disease)) > 1e-8)
      if (!layout_confounded) {
        stop("Redundant within-study layout terms require explicit model review.")
      }
    } else {
      design <- candidate
      terms <- c(terms, "LibraryLayout")
    }
  }
  donor_design <- design[!duplicated(meta$Donor_ID), , drop = FALSE]
  if (nrow(design) - ncol(design) < 2L ||
      nrow(donor_design) - qr(donor_design)$rank < 2L) {
    stop("Insufficient independent donor support for the study-specific model.")
  }
  list(design = design, formula = paste("~", paste(terms, collapse = " + ")),
       layout_confounded = layout_confounded)
}

study_gene_annotation <- function(gene_ids, primary) {
  annotation <- read.csv("ensembl_to_gene.csv", stringsAsFactors = FALSE)
  if (anyDuplicated(annotation$ensembl_id)) stop("Duplicate annotation gene IDs.")
  index <- match(gene_ids, annotation$ensembl_id)
  out <- data.frame(gene_id = gene_ids, gene_id_noversion = sub("\\..*$", "", gene_ids),
                    gene_name = annotation$gene_name[index], entrezid = annotation$entrezid[index])
  out$gene_label <- out$gene_name
  missing <- is.na(out$gene_label) | out$gene_label == ""
  out$gene_label[missing] <- primary$gene_label[match(out$gene_id[missing], primary$gene_id)]
  missing <- is.na(out$gene_label) | out$gene_label == ""
  if (any(missing)) {
    symbols <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
      keys = unique(out$gene_id_noversion[missing]), keytype = "ENSEMBL",
      column = "SYMBOL", multiVals = "first")
    out$gene_label[missing] <- unname(symbols[out$gene_id_noversion[missing]])
  }
  missing <- is.na(out$gene_label) | out$gene_label == ""
  out$gene_label[missing] <- out$gene_id_noversion[missing]
  out
}

fit_study_model <- function(counts, meta, annotation) {
  info <- build_study_design(meta)
  design <- info$design
  dge <- DGEList(counts = counts[, meta$Run, drop = FALSE])
  # Each study defines its own expressed-gene universe, without pooled DE selection.
  keep <- filterByExpr(dge, group = meta$Condition)
  if (sum(keep) < 2L) stop("Insufficient expressed genes in this study.")
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  initial <- voom(dge, design, plot = FALSE)
  repeated <- any(table(meta$Donor_ID) > 1L)
  correlation <- if (repeated) {
    selected <- head(order(apply(initial$E, 1, var), decreasing = TRUE), 500L)
    duplicateCorrelation(initial[selected, ], design, block = meta$Donor_ID)$consensus.correlation
  } else 0
  if (!is.finite(correlation)) stop("Nonfinite within-study donor correlation.")
  weighted <- if (repeated) {
    voom(dge, design, plot = FALSE, block = meta$Donor_ID, correlation = correlation)
  } else initial
  fit <- if (repeated) {
    lmFit(weighted, design, block = meta$Donor_ID, correlation = correlation)
  } else lmFit(weighted, design)
  fit <- eBayes(fit, robust = TRUE)
  table <- topTable(fit, coef = "ConditionIPF", number = Inf, sort.by = "P", confint = 0.95)
  table$gene_id <- rownames(table)
  index <- match(table$gene_id, rownames(fit$coefficients))
  table$SE <- fit$stdev.unscaled[index, "ConditionIPF"] * sqrt(fit$s2.post[index])
  table$df_total <- fit$df.total[index]
  table <- cbind(table, annotation[match(table$gene_id, annotation$gene_id),
                    setdiff(names(annotation), "gene_id"), drop = FALSE])
  table$effect_type <- "sex_and_age_adjusted_disease_effect"
  table$effect_unit <- "log2_expression"
  table$direction <- ifelse(table$logFC > 0, "up", "down")
  table$layout_confounded <- info$layout_confounded
  table <- table[order(table$P.Value, -abs(table$logFC)), , drop = FALSE]
  donors <- meta[!duplicated(meta$Donor_ID), , drop = FALSE]
  healthy_age <- donors$Age[donors$Condition == "Healthy"]
  ipf_age <- donors$Age[donors$Condition == "IPF"]
  lower <- max(min(healthy_age), min(ipf_age))
  upper <- min(max(healthy_age), max(ipf_age))
  summary <- data.frame(
    GEO = as.character(unique(meta$GEO)), samples = nrow(meta), donors = nrow(donors),
    healthy_samples = sum(meta$Condition == "Healthy"), ipf_samples = sum(meta$Condition == "IPF"),
    healthy_donors = length(healthy_age), ipf_donors = length(ipf_age),
    healthy_female_donors = sum(donors$Condition == "Healthy" & donors$Sex == "female"),
    ipf_female_donors = sum(donors$Condition == "IPF" & donors$Sex == "female"),
    formula = info$formula, design_rank = qr(design)$rank, design_columns = ncol(design),
    residual_df = nrow(design) - ncol(design), design_condition_number = kappa(design),
    repeated_donors = sum(table(meta$Donor_ID) > 1L), dupcor = correlation,
    genes_tested = nrow(table), fdr_005 = sum(table$adj.P.Val < 0.05),
    fdr_005_lfc1 = length(de_genes(table)), layout_confounded = info$layout_confounded,
    layout_adjusted = any(grepl("^LibraryLayout", colnames(design))),
    healthy_age_min = min(healthy_age), healthy_age_max = max(healthy_age),
    ipf_age_min = min(ipf_age), ipf_age_max = max(ipf_age),
    age_overlap_lower = if (lower <= upper) lower else NA_real_,
    age_overlap_upper = if (lower <= upper) upper else NA_real_,
    nonzero_age_overlap = lower < upper, stringsAsFactors = FALSE)
  list(table = table, summary = summary)
}

gene_heterogeneity <- function(long, excluded_study = NULL) {
  if (!is.null(excluded_study)) long <- long[!long$GEO %in% excluded_study, , drop = FALSE]
  if (anyDuplicated(long[, c("GEO", "gene_id")]) || any(!is.finite(long$SE) | long$SE <= 0)) {
    stop("Invalid study-specific effects for heterogeneity assessment.")
  }
  rows <- lapply(split(long, long$gene_id), function(data) {
    k <- nrow(data)
    weights <- 1 / data$SE^2
    mean_effect <- sum(weights * data$logFC) / sum(weights)
    q <- sum(weights * (data$logFC - mean_effect)^2)
    enough <- k >= 3L
    data.frame(gene_id = data$gene_id[1], gene_label = data$gene_label[1],
      studies_tested = k, studies = paste(sort(data$GEO), collapse = ";"),
      positive_effects = sum(data$logFC > 0), negative_effects = sum(data$logFC < 0),
      same_direction_all_tested = all(data$logFC > 0) || all(data$logFC < 0),
      inverse_variance_mean = mean_effect,
      Q = if (enough) q else NA_real_, Q_df = if (enough) k - 1L else NA_integer_,
      Q_pvalue = if (enough) pchisq(q, df = k - 1L, lower.tail = FALSE) else NA_real_,
      I2_percent = if (enough) if (q > 0) 100 * max(0, (q - (k - 1L)) / q) else 0 else NA_real_,
      min_logFC = min(data$logFC), max_logFC = max(data$logFC), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$Q_FDR <- NA_real_
  tested <- !is.na(out$Q_pvalue)
  out$Q_FDR[tested] <- p.adjust(out$Q_pvalue[tested], method = "BH")
  out$analysis <- if (is.null(excluded_study)) "all_studies" else paste0("without_", excluded_study)
  out
}

central_pathway_summary <- function(table, pathways, stats, selected, study, layout_confounded,
                                    db_version, seed) {
  out <- table[match(selected, table$pathway), , drop = FALSE]
  out$pathway <- selected
  out$GEO <- study
  out$collection <- "Reactome"
  out$db_version <- db_version
  out$seed <- seed
  out$layout_confounded <- layout_confounded
  out$genes_in_ranked_universe <- vapply(selected, function(name) {
    sum(pathways[[name]] %in% names(stats))
  }, integer(1))
  out$tested_in_study <- out$genes_in_ranked_universe >= 10L & out$genes_in_ranked_universe <= 500L
  if (any(out$tested_in_study & (!is.finite(out$NES) | !is.finite(out$pval)))) {
    stop("A central pathway is testable but has no finite enrichment estimate.")
  }
  out$testability_reason <- ifelse(out$tested_in_study, "tested",
    ifelse(out$genes_in_ranked_universe < 10L, "fewer_than_10_ranked_genes", "more_than_500_ranked_genes"))
  out
}

run_study_comparisons <- function(script_dir = get_script_dir()) {
  options(warn = 1)
  setwd(script_dir)
  results_dir <- file.path("ipf_sensitivity_results", "study_comparisons")
  for (directory in c("tables", "qc", "gsea")) {
    dir.create(file.path(results_dir, directory), recursive = TRUE, showWarnings = FALSE)
  }
  counts <- as.matrix(read.csv("combined_study_matrix.csv", row.names = 1, check.names = FALSE))
  primary_meta <- read.csv("ipf_analysis_results/qc/analysis_metadata_used.csv", stringsAsFactors = FALSE)
  metadata <- prepare_primary_metadata(read.csv("combined_metadata.csv", stringsAsFactors = FALSE),
                                        primary_meta, colnames(counts))
  primary <- read.csv("ipf_analysis_results/tables/de_disease_average.csv", stringsAsFactors = FALSE)
  annotation <- study_gene_annotation(rownames(counts), primary)
  representative <- do.call(rbind, lapply(c("up", "down"), function(direction) {
    hits <- primary[primary$gene_id %in% de_genes(primary) &
                      if (direction == "up") primary$logFC > 0 else primary$logFC < 0, , drop = FALSE]
    hits <- hits[!grepl("^ENSG", hits$gene_label) & !duplicated(hits$gene_label), , drop = FALSE]
    hits <- head(hits[order(hits$P.Value, -abs(hits$logFC)), ], 5L)
    data.frame(gene_id = hits$gene_id, gene_label = hits$gene_label, direction = direction,
                selection = "first_five_symbol_annotated_primary_DE_genes_per_direction_by_P_value")
  }))
  write.csv(representative, file.path(results_dir, "tables", "representative_genes.csv"), row.names = FALSE)
  studies <- sort(unique(metadata$GEO))
  results <- setNames(lapply(studies, function(study) {
    data <- subset_sensitivity_data(metadata[metadata$GEO == study, , drop = FALSE], counts)
    message("Independent study fit: ", study, " / ", nrow(data$metadata), " profiles / ",
            nlevels(data$metadata$Donor_ID), " donors")
    fit <- fit_study_model(data$counts, data$metadata, annotation)
    fit$table$GEO <- study
    write.csv(fit$table, file.path(results_dir, "tables", paste0("de_disease_", study, ".csv")), row.names = FALSE)
    fit
  }), studies)
  summaries <- do.call(rbind, lapply(results, function(x) x$summary))
  summaries$age_center_years <- mean(metadata$Age)
  summaries$age_scale_years <- sd(metadata$Age)
  write.csv(summaries, file.path(results_dir, "qc", "study_model_summary.csv"), row.names = FALSE)
  long <- do.call(rbind, lapply(results, function(x) x$table))
  heterogeneity <- rbind(gene_heterogeneity(long), gene_heterogeneity(long, "GSE199949"))
  heterogeneity$primary_DE <- heterogeneity$gene_id %in% de_genes(primary)
  heterogeneity$primary_logFC <- primary$logFC[match(heterogeneity$gene_id, primary$gene_id)]
  write.csv(heterogeneity, file.path(results_dir, "tables", "gene_heterogeneity.csv"), row.names = FALSE)

  gene_grid <- do.call(rbind, lapply(studies, function(study) {
    current <- results[[study]]$table
    index <- match(primary$gene_id, current$gene_id)
    data.frame(GEO = study, gene_id = primary$gene_id, gene_label = primary$gene_label,
      primary_DE = primary$gene_id %in% de_genes(primary), primary_logFC = primary$logFC,
      primary_SE = primary$SE, primary_CI_L = primary$CI.L, primary_CI_R = primary$CI.R,
      primary_FDR = primary$adj.P.Val, tested_in_study = !is.na(index),
      study_logFC = current$logFC[index], study_SE = current$SE[index],
      study_CI_L = current$CI.L[index], study_CI_R = current$CI.R[index],
      study_FDR = current$adj.P.Val[index], layout_confounded = results[[study]]$summary$layout_confounded)
  }))
  write.csv(gene_grid, file.path(results_dir, "tables", "gene_effect_comparisons.csv"), row.names = FALSE)
  agreement <- do.call(rbind, lapply(studies, function(study) {
    data <- gene_grid[gene_grid$GEO == study, ]
    do.call(rbind, lapply(c("all_primary_genes", "primary_DE_genes"), function(set) {
      selected <- if (set == "primary_DE_genes") data$primary_DE else rep(TRUE, nrow(data))
      tested <- selected & data$tested_in_study
      current_de <- tested & !is.na(data$study_FDR) & data$study_FDR < 0.05 & abs(data$study_logFC) >= 1
      same <- sign(data$study_logFC[tested]) == sign(data$primary_logFC[tested])
      data.frame(GEO = study, gene_set = set, reference_genes = sum(selected),
        tested_in_study = sum(tested), untested_in_study = sum(selected & !data$tested_in_study),
        same_direction = sum(same), direction_agreement = mean(same),
        study_DE = sum(current_de), same_direction_study_DE = sum(current_de &
          sign(data$study_logFC) == sign(data$primary_logFC), na.rm = TRUE),
        pearson_logFC = cor(data$primary_logFC[tested], data$study_logFC[tested]),
        spearman_logFC = cor(data$primary_logFC[tested], data$study_logFC[tested], method = "spearman"),
        layout_confounded = results[[study]]$summary$layout_confounded)
    }))
  }))
  write.csv(agreement, file.path(results_dir, "tables", "agreement_with_primary.csv"), row.names = FALSE)
  pairs <- combn(studies, 2L, simplify = FALSE)
  pairwise <- do.call(rbind, lapply(pairs, function(pair) {
    x <- results[[pair[1]]]$table
    y <- results[[pair[2]]]$table
    common <- merge(x[, c("gene_id", "logFC")], y[, c("gene_id", "logFC")], by = "gene_id")
    data.frame(study_1 = pair[1], study_2 = pair[2], genes_compared = nrow(common),
      pearson_logFC = cor(common$logFC.x, common$logFC.y),
      spearman_logFC = cor(common$logFC.x, common$logFC.y, method = "spearman"),
      direction_agreement = mean(sign(common$logFC.x) == sign(common$logFC.y)),
      includes_layout_confounded_study = "GSE199949" %in% pair)
  }))
  write.csv(pairwise, file.path(results_dir, "tables", "pairwise_study_agreement.csv"), row.names = FALSE)

  msig <- rbind(msigdbr(species = "Homo sapiens", collection = "C2"),
                msigdbr(species = "Homo sapiens", collection = "C5"))
  db_version <- unique(msig$db_version)
  if (length(db_version) != 1L) stop("Inconsistent pathway database versions.")
  specs <- list(Reactome = c("C2", "CP:REACTOME"), KEGG = c("C2", "CP:KEGG", "CP:KEGG_LEGACY"),
                GO_BP = c("C5", "GO:BP"), GO_MF = c("C5", "GO:MF"), GO_CC = c("C5", "GO:CC"))
  pathway_summary <- list()
  central_rows <- list()
  central_names <- c("REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "REACTOME_COMPLEMENT_CASCADE",
                      "REACTOME_CD22_MEDIATED_BCR_REGULATION")
  for (collection in names(specs)) {
    spec <- specs[[collection]]
    subcollection <- spec[-1]
    if (collection == "KEGG") {
      available <- intersect(c("CP:KEGG", "CP:KEGG_LEGACY"), unique(msig$gs_subcollection))
      if (!length(available)) stop("No canonical KEGG collection.")
      subcollection <- available[1]
    }
    genes <- unique(msig[msig$gs_collection == spec[1] & msig$gs_subcollection %in% subcollection,
                         c("gs_name", "gene_symbol")])
    genes <- genes[!is.na(genes$gene_symbol) & genes$gene_symbol != "", ]
    pathways <- split(genes$gene_symbol, genes$gs_name)
    pathways <- pathways[lengths(pathways) >= 10L & lengths(pathways) <= 500L]
    baseline <- read.csv(file.path("ipf_analysis_results/gsea", paste0("gsea_disease_average_", collection, ".csv")))
    primary_stats <- build_gsea_stats(primary)
    primary_sizes <- vapply(pathways, function(x) sum(x %in% names(primary_stats)), integer(1))
    primary_sizes <- primary_sizes[primary_sizes >= 10L & primary_sizes <= 500L]
    if (!setequal(names(primary_sizes), baseline$pathway) || any(primary_sizes[baseline$pathway] != baseline$size)) {
      stop("Pathway definitions differ from the primary fit for ", collection, ".")
    }
    collection_rows <- list()
    for (study in studies) {
      message("Independent study GSEA: ", study, " / ", collection)
      seed <- 100L + 10L * match(collection, names(specs)) + match(study, studies)
      set.seed(seed)
      stats <- build_gsea_stats(results[[study]]$table)
      table <- as.data.frame(fgsea(pathways, stats, minSize = 10, maxSize = 500,
                                   BPPARAM = BiocParallel::SerialParam()))
      table$leadingEdge <- vapply(table$leadingEdge, paste, collapse = ";", character(1))
      table$GEO <- study
      table$collection <- collection
      table$db_version <- db_version
      table$seed <- seed
      table$layout_confounded <- results[[study]]$summary$layout_confounded
      collection_rows[[study]] <- table
      common <- merge(baseline[, c("pathway", "NES", "padj")], table, by = "pathway",
                       suffixes = c("_primary", ""))
      selected <- common$padj_primary < 0.05
      current_sig <- common$padj < 0.05
      same <- sign(common$NES_primary) == sign(common$NES)
      pathway_summary[[length(pathway_summary) + 1L]] <- data.frame(
        GEO = study, collection = collection, pathways_tested = nrow(table),
        significant_positive = sum(table$padj < 0.05 & table$NES > 0, na.rm = TRUE),
        significant_negative = sum(table$padj < 0.05 & table$NES < 0, na.rm = TRUE),
        primary_significant = sum(baseline$padj < 0.05), primary_significant_tested = sum(selected),
        primary_significant_untested = sum(baseline$padj < 0.05) - sum(selected),
        primary_significant_same_direction = sum(selected & same, na.rm = TRUE),
        shared_significant_same_direction = sum(selected & same & current_sig, na.rm = TRUE),
        spearman_NES = cor(common$NES_primary, common$NES, method = "spearman", use = "complete.obs"),
        layout_confounded = results[[study]]$summary$layout_confounded)
      if (collection == "Reactome") {
        central_rows[[study]] <- central_pathway_summary(table, pathways, stats, central_names, study,
          results[[study]]$summary$layout_confounded, db_version, seed)
      }
    }
    write.csv(do.call(rbind, collection_rows), file.path(results_dir, "gsea", paste0("gsea_", collection, "_by_study.csv")),
                row.names = FALSE)
  }
  write.csv(do.call(rbind, pathway_summary), file.path(results_dir, "tables", "pathway_agreement_with_primary.csv"),
              row.names = FALSE)
  write.csv(do.call(rbind, central_rows), file.path(results_dir, "tables", "central_pathways_by_study.csv"), row.names = FALSE)
  message("Study-specific comparisons completed. GSE199949 estimates cannot separate disease from library layout.")
  print(sessionInfo())
}

build_classifier_design <- function(meta) {
  terms <- c("0 + Group", if (nlevels(meta$GEO) > 1L) "GEO",
             if (nlevels(meta$LibraryLayout) > 1L) "LibraryLayout", "Age_z")
  design <- model.matrix(as.formula(paste("~", paste(terms, collapse = " + "))), meta)
  colnames(design) <- make.names(colnames(design))
  contrast <- make_sensitivity_contrasts(design, include_age = FALSE, requested = "disease_average")
  decomposition <- qr(design)
  dropped <- character()
  if (decomposition$rank < ncol(design)) {
    null_space <- svd(design, nu = 0, nv = ncol(design))$v[
      , seq.int(decomposition$rank + 1L, ncol(design)), drop = FALSE]
    if (any(abs(crossprod(null_space, contrast)) > 1e-8)) {
      stop("The training-fold equal-sex disease contrast is not estimable.")
    }
    dependent <- decomposition$pivot[seq.int(decomposition$rank + 1L, ncol(design))]
    dropped <- colnames(design)[dependent]
    if (any(grepl("^Group|^Age_z$", dropped))) {
      stop("Training-fold aliasing cannot be resolved by removing nuisance terms alone.")
    }
    design <- design[, -dependent, drop = FALSE]
  }
  if (any(!is.finite(design)) || qr(design)$rank != ncol(design) ||
      nrow(meta) - ncol(design) < 2L || length(unique(meta$Donor_ID)) <= ncol(design) + 1L) {
    stop("Insufficient donor support for the classifier feature-selection model.")
  }
  list(design = design, dropped = dropped,
       contrast = make_sensitivity_contrasts(design, FALSE, "disease_average"))
}

fit_classifier_feature_model <- function(counts, meta, annotation, max_genes = 50L) {
  if (anyDuplicated(meta$Run) || any(!meta$Run %in% colnames(counts))) stop("Invalid training sample IDs.")
  meta <- droplevels(meta)
  age_center <- mean(meta$Age)
  age_scale <- sd(meta$Age)
  if (!is.finite(age_scale) || age_scale <= 0) stop("Training ages have no variation.")
  meta$Age_z <- (meta$Age - age_center) / age_scale
  info <- build_classifier_design(meta)
  dge <- DGEList(counts = counts[, meta$Run, drop = FALSE])
  keep <- filterByExpr(dge, group = meta$Group)
  if (sum(keep) < 2L) stop("Insufficient expressed training-fold genes.")
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  initial <- voom(dge, info$design, plot = FALSE)
  selected <- head(order(apply(initial$E, 1, var), decreasing = TRUE), 500L)
  repeated <- any(table(meta$Donor_ID) > 1L)
  correlation <- if (repeated) {
    duplicateCorrelation(initial[selected, ], info$design, block = meta$Donor_ID)$consensus.correlation
  } else 0
  if (!is.finite(correlation)) stop("Nonfinite training-fold donor correlation.")
  weighted <- if (repeated) {
    voom(dge, info$design, plot = FALSE, block = meta$Donor_ID, correlation = correlation)
  } else initial
  fit <- if (repeated) {
    lmFit(weighted, info$design, block = meta$Donor_ID, correlation = correlation)
  } else lmFit(weighted, info$design)
  fit <- eBayes(contrasts.fit(fit, info$contrast), robust = TRUE)
  out <- topTable(fit, coef = "disease_average", number = Inf, sort.by = "P", confint = 0.95)
  out$gene_id <- rownames(out)
  index <- match(out$gene_id, rownames(fit$coefficients))
  out$SE <- fit$stdev.unscaled[index, "disease_average"] * sqrt(fit$s2.post[index])
  out$df_total <- fit$df.total[index]
  out$gene_label <- annotation$gene_label[match(out$gene_id, annotation$gene_id)]
  out <- out[order(out$P.Value, -abs(out$logFC), out$gene_id), ]
  hits <- out[out$adj.P.Val < 0.05 & abs(out$logFC) >= 1, , drop = FALSE]
  features <- head(hits, max_genes)
  features$feature_rank <- seq_len(nrow(features))
  key <- paste(sort(unique(as.character(meta$GEO))), collapse = ";")
  features$training_studies <- rep(key, nrow(features))
  donors <- meta[!duplicated(meta$Donor_ID), , drop = FALSE]
  summary <- data.frame(training_studies = key, samples = nrow(meta), donors = nrow(donors),
    healthy_donors = sum(donors$Condition == "Healthy"), ipf_donors = sum(donors$Condition == "IPF"),
    healthy_female_donors = sum(donors$Condition == "Healthy" & donors$Sex == "female"),
    ipf_female_donors = sum(donors$Condition == "IPF" & donors$Sex == "female"),
    genes_tested = nrow(out), eligible_DE_genes = nrow(hits), exported_genes = nrow(features),
    max_genes_exported = max_genes, dupcor = correlation, design_columns = ncol(info$design),
    design_rank = qr(info$design)$rank, dropped_nuisance_terms = paste(info$dropped, collapse = ";"),
    age_center_years = age_center, age_scale_years = age_scale,
    age_model = "shared_linear_slope", disease_contrast = "equal_sex_disease_average",
    fdr_cutoff = 0.05, absolute_logFC_cutoff = 1,
    training_donor_ids = paste(sort(as.character(donors$Donor_ID)), collapse = ";"),
    stringsAsFactors = FALSE)
  list(features = features, summary = summary, all_genes = out)
}

run_classifier_feature_selection <- function(script_dir, output_dir, max_genes = 50L) {
  output_dir <- normalizePath(output_dir, mustWork = FALSE)
  setwd(script_dir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  counts <- as.matrix(read.csv("combined_study_matrix.csv", row.names = 1, check.names = FALSE))
  metadata <- prepare_primary_metadata(read.csv("combined_metadata.csv", stringsAsFactors = FALSE),
    read.csv("ipf_analysis_results/qc/analysis_metadata_used.csv", stringsAsFactors = FALSE), colnames(counts))
  raw_annotation <- read.csv("ensembl_to_gene.csv", stringsAsFactors = FALSE)
  if (anyDuplicated(raw_annotation$ensembl_id)) stop("Duplicate gene annotations.")
  annotation <- data.frame(gene_id = rownames(counts),
    gene_label = raw_annotation$gene_name[match(rownames(counts), raw_annotation$ensembl_id)])
  missing <- is.na(annotation$gene_label) | annotation$gene_label == ""
  annotation$gene_label[missing] <- sub("\\..*$", "", annotation$gene_id[missing])
  studies <- sort(unique(metadata$GEO))
  if (length(studies) != 5L) stop("The nested classifier expects the five specified studies.")
  training_sets <- c(combn(studies, 3L, simplify = FALSE), combn(studies, 4L, simplify = FALSE))
  fits <- lapply(training_sets, function(training) {
    data <- subset_sensitivity_data(metadata[metadata$GEO %in% training, , drop = FALSE], counts)
    message("Classifier feature selection: ", paste(training, collapse = ", "))
    result <- fit_classifier_feature_model(data$counts, data$metadata, annotation, max_genes)
    result$summary$excluded_studies <- paste(setdiff(studies, training), collapse = ";")
    message("  ", result$summary$donors, " donors; ", result$summary$eligible_DE_genes,
            " eligible DE genes; ", result$summary$exported_genes, " exported")
    result[c("features", "summary")]
  })
  write.csv(do.call(rbind, lapply(fits, function(x) x$features)),
    file.path(output_dir, "fold_feature_definitions.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(fits, function(x) x$summary)),
    file.path(output_dir, "fold_feature_selection_summary.csv"), row.names = FALSE)
  print(sessionInfo())
}

run_analysis <- function() {
  options(warn = 1)
  script_dir <- get_script_dir()
  setwd(script_dir)
  results_dir <- file.path(script_dir, "ipf_sensitivity_results")
  tables_dir <- file.path(results_dir, "tables")
  qc_dir <- file.path(results_dir, "qc")
  gsea_dir <- file.path(results_dir, "gsea")
  for (path in c(results_dir, tables_dir, qc_dir, gsea_dir)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  metadata_all <- read.csv("combined_metadata.csv", stringsAsFactors = FALSE, check.names = FALSE)
  counts_all <- as.matrix(read.csv("combined_study_matrix.csv", row.names = 1, check.names = FALSE))
  primary_metadata <- read.csv("ipf_analysis_results/qc/analysis_metadata_used.csv", stringsAsFactors = FALSE)
  metadata <- prepare_primary_metadata(metadata_all, primary_metadata, colnames(counts_all))
  age_center <- mean(metadata$Age)
  age_scale <- sd(metadata$Age)
  names_to_load <- c("disease_average", "disease_female", "disease_male", "disease_sex_interaction",
                    "age_disease_average", "age_disease_female", "age_disease_male")
  baseline_tables <- setNames(lapply(names_to_load, function(name) {
    table <- read.csv(file.path("ipf_analysis_results/tables", paste0("de_", name, ".csv")))
    if (!all(c("SE", "CI.L", "CI.R", "gene_label") %in% names(table))) {
      stop("Refreshed main DE tables with uncertainty estimates are required.")
    }
    table
  }), names_to_load)
  primary_gene_ids <- rownames(counts_all)[rownames(counts_all) %in% baseline_tables$disease_average$gene_id]
  if (length(primary_gene_ids) != nrow(baseline_tables$disease_average)) stop("Primary genes do not match counts.")
  annotation <- baseline_tables$disease_average
  primary_data <- subset_sensitivity_data(metadata, counts_all)
  donors <- donor_age_diagnostics(primary_data$metadata)
  write.csv(donors, file.path(qc_dir, "donor_age_diagnostics.csv"), row.names = FALSE)
  write.csv(age_support_summary(donors), file.path(qc_dir, "age_support.csv"), row.names = FALSE)
  common_age <- c(max(tapply(donors$Age, donors$Group, min)),
                  min(tapply(donors$Age, donors$Group, max)))
  if (any(!is.finite(common_age)) || common_age[1] >= common_age[2]) {
    stop("No shared nonzero age interval across all four disease-sex groups.")
  }

  fit_case <- function(label, include_age = TRUE, exclude_geo = NULL, exclude_donor = NULL,
                       age_range = NULL, save_outputs = TRUE, requested = NULL) {
    data <- subset_sensitivity_data(metadata, counts_all, exclude_geo, exclude_donor, age_range)
    message("Fitting ", label, ": ", nrow(data$metadata), " profiles / ",
            nlevels(data$metadata$Donor_ID), " donors")
    result <- fit_sensitivity_model(data$counts, data$metadata, primary_gene_ids, annotation,
                                    include_age, requested)
    out <- result$tables[[if ("disease_average" %in% names(result$tables)) "disease_average" else "age_disease_average"]]
    hits <- out[out$adj.P.Val < 0.05 & abs(out$logFC) >= 1, , drop = FALSE]
    top <- if (nrow(hits)) hits[1, , drop = FALSE] else NULL
    meta <- result$metadata
    result$summary <- data.frame(
      analysis = label, include_age = include_age,
      excluded_geo = if (is.null(exclude_geo)) "" else paste(exclude_geo, collapse = ";"),
      excluded_donor = if (is.null(exclude_donor)) "" else paste(exclude_donor, collapse = ";"),
      samples = nrow(meta), donors = nlevels(meta$Donor_ID),
      repeated_donors = sum(table(meta$Donor_ID) > 1L),
      healthy = sum(meta$Condition == "Healthy"), ipf = sum(meta$Condition == "IPF"),
      healthy_donors = length(unique(meta$Donor_ID[meta$Condition == "Healthy"])),
      ipf_donors = length(unique(meta$Donor_ID[meta$Condition == "IPF"])),
      genes_tested = result$genes_tested, fdr_005 = sum(out$adj.P.Val < 0.05),
      fdr_005_lfc1 = nrow(hits), top_gene = if (is.null(top)) NA_character_ else top$gene_label,
      top_logFC = if (is.null(top)) NA_real_ else top$logFC,
      top_fdr = if (is.null(top)) NA_real_ else top$adj.P.Val,
      dupcor = result$correlation, design_columns = ncol(result$design),
      design_rank = qr(result$design)$rank, residual_df = nrow(meta) - ncol(result$design),
      dropped_nuisance_terms = paste(result$dropped, collapse = ";"),
      age_center_years = age_center, age_scale_years = age_scale,
      restricted_age_min = if (is.null(age_range)) NA_real_ else age_range[1],
      restricted_age_max = if (is.null(age_range)) NA_real_ else age_range[2],
      stringsAsFactors = FALSE
    )
    if (save_outputs) {
      for (contrast in names(result$tables)) {
        write.csv(result$tables[[contrast]], file.path(tables_dir, paste0("de_", contrast, "_", label, ".csv")),
                  row.names = FALSE)
      }
      write.csv(meta, file.path(qc_dir, paste0("metadata_", label, ".csv")), row.names = FALSE)
    }
    result
  }

  message("Checking that the refit matches the primary analysis...")
  recovered <- fit_case("primary_recovery", save_outputs = FALSE)
  for (name in names(recovered$tables)) {
    baseline <- baseline_tables[[name]]
    current <- recovered$tables[[name]][match(baseline$gene_id, recovered$tables[[name]]$gene_id), ]
    if (anyNA(current$gene_id) || max(abs(current$logFC - baseline$logFC)) > 1e-7 ||
        max(abs(current$SE - baseline$SE)) > 1e-7) {
      stop("Sensitivity fitting does not recover the primary model for ", name, ".")
    }
  }
  rm(recovered)
  message("Refit matches the primary analysis. Running sensitivity analyses...")
  results <- list(no_age = fit_case("no_age", include_age = FALSE))
  for (study in sort(unique(metadata$GEO))) {
    label <- paste0("leave_out_", study)
    results[[label]] <- fit_case(label, exclude_geo = study)
  }
  results$common_age_support <- fit_case("common_age_support", age_range = common_age)

  age_contrasts <- c("age_disease_average", "age_disease_female", "age_disease_male")
  age_gene_rows <- lapply(names(results), function(name) {
    age_gene_stability(results[[name]]$tables, baseline_tables, name)
  })
  workers <- suppressWarnings(as.integer(Sys.getenv("IPF_R_WORKERS", "4")))
  if (length(workers) != 1L || is.na(workers) || workers < 1L) stop("IPF_R_WORKERS must be a positive integer.")
  workers <- min(workers, nrow(donors))
  backend <- if (.Platform$OS.type == "unix" && workers > 1L) {
    BiocParallel::MulticoreParam(workers = workers, tasks = nrow(donors), RNGseed = 42,
                                progressbar = TRUE, stop.on.error = TRUE)
  } else {
    BiocParallel::SerialParam(progressbar = TRUE)
  }
  message("Running leave-one-donor-out sensitivity analyses with ", BiocParallel::bpworkers(backend), " worker(s)...")
  deleted_donors <- BiocParallel::bplapply(seq_len(nrow(donors)), function(i) {
    donor <- donors$Donor_ID[i]
    label <- paste0("leave_out_donor_", donor)
    result <- fit_case(label, exclude_donor = donor, save_outputs = FALSE, requested = age_contrasts)
    comparisons <- do.call(rbind, lapply(age_contrasts, function(contrast) {
      compare_to_baseline(result$tables[[contrast]], baseline_tables[[contrast]], label, contrast)
    }))
    comparisons$Donor_ID <- donor
    comparisons$GEO <- donors$GEO[i]
    comparisons$Condition <- donors$Condition[i]
    comparisons$Sex <- donors$Sex[i]
    comparisons$Age <- donors$Age[i]
    comparisons$omitted_samples <- donors$samples[i]
    comparisons$remaining_samples <- nrow(result$metadata)
    comparisons$remaining_donors <- nlevels(result$metadata$Donor_ID)
    comparisons$age_partial_leverage <- donors$age_partial_leverage[i]
    comparisons$dupcor <- result$correlation
    list(comparisons = comparisons,
         genes = age_gene_stability(result$tables, baseline_tables, label))
  }, BPPARAM = backend)
  influence <- do.call(rbind, lapply(deleted_donors, function(x) x$comparisons))
  write.csv(influence, file.path(tables_dir, "age_donor_influence.csv"), row.names = FALSE)
  age_gene_rows <- c(age_gene_rows, lapply(deleted_donors, function(x) x$genes))
  average_influence <- influence[influence$contrast == "age_disease_average", , drop = FALSE]
  if (any(!is.finite(average_influence$rms_standardized_effect_change))) {
    stop("Could not calculate all donor influence diagnostics.")
  }
  worst_donor <- average_influence$Donor_ID[which.max(average_influence$rms_standardized_effect_change)]
  label <- "leave_out_influential_age_donor"
  results[[label]] <- fit_case(label, exclude_donor = worst_donor)
  age_gene_rows[[length(age_gene_rows) + 1L]] <- age_gene_stability(results[[label]]$tables, baseline_tables, label)
  write.csv(do.call(rbind, age_gene_rows), file.path(tables_dir, "age_gene_stability.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(results, function(x) x$summary)),
            file.path(tables_dir, "sensitivity_summary.csv"), row.names = FALSE)

  comparisons <- list()
  overlaps <- list()
  for (label in names(results)) {
    for (contrast in names(results[[label]]$tables)) {
      current <- results[[label]]$tables[[contrast]]
      baseline <- baseline_tables[[contrast]]
      comparisons[[length(comparisons) + 1L]] <- compare_to_baseline(current, baseline, label, contrast)
      top_baseline <- head(de_genes(baseline), 100L)
      top_current <- head(de_genes(current), 100L)
      overlaps[[length(overlaps) + 1L]] <- data.frame(
        analysis = label, contrast = contrast, baseline_top_n = length(top_baseline),
        current_top_n = length(top_current), top100_overlap = sum(top_baseline %in% top_current)
      )
    }
  }
  write.csv(do.call(rbind, comparisons), file.path(tables_dir, "sensitivity_vs_baseline.csv"), row.names = FALSE)
  write.csv(do.call(rbind, overlaps), file.path(tables_dir, "top100_overlap_vs_baseline.csv"), row.names = FALSE)

  message("Preparing pathway sensitivity analyses...")
  msig <- rbind(msigdbr(species = "Homo sapiens", collection = "C2"),
                msigdbr(species = "Homo sapiens", collection = "C5"))
  db_version <- unique(msig$db_version)
  if (length(db_version) != 1L) stop("Inconsistent gene-set database versions.")
  specs <- list(
    Reactome = c("C2", "CP:REACTOME"), KEGG = c("C2", "CP:KEGG", "CP:KEGG_LEGACY"),
    GO_BP = c("C5", "GO:BP"), GO_MF = c("C5", "GO:MF"), GO_CC = c("C5", "GO:CC")
  )
  pathway_rows <- setNames(vector("list", 10L),
                          as.vector(outer(c("disease_average", "age_disease_average"), names(specs), paste, sep = "__")))
  pathway_summary <- list()
  for (contrast in c("disease_average", "age_disease_average")) {
    primary_stats <- build_gsea_stats(baseline_tables[[contrast]])
    for (collection in names(specs)) {
      spec <- specs[[collection]]
      subcollection <- spec[-1]
      if (collection == "KEGG") {
        available <- intersect(c("CP:KEGG", "CP:KEGG_LEGACY"), unique(msig$gs_subcollection))
        if (!length(available)) stop("No canonical KEGG collection.")
        subcollection <- available[1]
      }
      genes <- unique(msig[msig$gs_collection == spec[1] & msig$gs_subcollection %in% subcollection,
                          c("gs_name", "gene_symbol")])
      genes <- genes[!is.na(genes$gene_symbol) & genes$gene_symbol != "", ]
      pathways <- split(genes$gene_symbol, genes$gs_name)
      pathways <- pathways[lengths(pathways) >= 10L & lengths(pathways) <= 500L]
      baseline <- read.csv(file.path("ipf_analysis_results/gsea", paste0("gsea_", contrast, "_", collection, ".csv")))
      primary_sizes <- vapply(pathways, function(x) sum(x %in% names(primary_stats)), integer(1))
      primary_sizes <- primary_sizes[primary_sizes >= 10L & primary_sizes <= 500L]
      if (!setequal(names(primary_sizes), baseline$pathway) ||
          any(primary_sizes[baseline$pathway] != baseline$size)) {
        stop("Pathway definitions differ from the primary analysis for ", collection, ".")
      }
      key <- paste(contrast, collection, sep = "__")
      for (label in names(results)) {
        if (!contrast %in% names(results[[label]]$tables)) next
        message("GSEA: ", label, " / ", contrast, " / ", collection)
        stats <- build_gsea_stats(results[[label]]$tables[[contrast]])
        seed <- 42L + match(collection, names(specs)) + 10L * match(contrast, c("disease_average", "age_disease_average"))
        set.seed(seed)
        table <- as.data.frame(fgsea(pathways, stats, minSize = 10, maxSize = 500,
                                    BPPARAM = BiocParallel::SerialParam()))
        table$leadingEdge <- vapply(table$leadingEdge, paste, collapse = ";", character(1))
        table <- merge(baseline[, c("pathway", "NES", "padj", "size")], table,
                       by = "pathway", all.x = TRUE, suffixes = c("_baseline", ""))
        table$tested_in_refit <- !is.na(table$pval)
        table$analysis <- label
        table$contrast <- contrast
        table$collection <- collection
        table$db_version <- db_version
        table$seed <- seed
        table <- table[order(table$padj, -abs(table$NES)), ]
        pathway_rows[[key]][[label]] <- table
        tested <- table$tested_in_refit
        primary_sig <- table$padj_baseline < 0.05
        current_sig <- tested & !is.na(table$padj) & table$padj < 0.05
        same_direction <- tested & sign(table$NES_baseline) == sign(table$NES)
        pathway_summary[[length(pathway_summary) + 1L]] <- data.frame(
          analysis = label, contrast = contrast, collection = collection, db_version = db_version, seed = seed,
          baseline_pathways = nrow(table), current_pathways_tested = sum(tested),
          baseline_significant = sum(primary_sig), baseline_significant_tested = sum(primary_sig & tested),
          baseline_significant_untested = sum(primary_sig & !tested),
          current_significant = sum(current_sig), shared_significant = sum(primary_sig & current_sig),
          shared_significant_same_direction = sum(primary_sig & current_sig & same_direction, na.rm = TRUE),
          pearson_NES = cor(table$NES_baseline[tested], table$NES[tested]),
          spearman_NES = cor(table$NES_baseline[tested], table$NES[tested], method = "spearman"),
          direction_agreement = mean(same_direction[tested]), stringsAsFactors = FALSE
        )
      }
      write.csv(do.call(rbind, pathway_rows[[key]]),
                file.path(gsea_dir, paste0("gsea_", contrast, "_", collection, "_sensitivity.csv")),
                row.names = FALSE)
    }
  }
  write.csv(do.call(rbind, pathway_summary), file.path(tables_dir, "gsea_sensitivity_summary.csv"), row.names = FALSE)
  obsolete <- c(file.path(qc_dir, "metadata_exclude_GSE184316.csv"),
                file.path(tables_dir, paste0("de_", c("disease_average", "disease_female", "disease_male"),
                                            "_exclude_GSE184316.csv")))
  unlink(obsolete[file.exists(obsolete)])
  message("Sensitivity analyses completed.")
  print(sessionInfo())
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  script_dir <- get_script_dir()
  if (length(args) && args[1] == "--classifier-feature-selection") {
    if (length(args) != 3L || is.na(suppressWarnings(as.integer(args[3]))) || as.integer(args[3]) < 1L) {
      stop("Use --classifier-feature-selection OUTPUT_DIRECTORY MAX_GENES.")
    }
    run_classifier_feature_selection(script_dir, normalizePath(args[2], mustWork = FALSE), as.integer(args[3]))
    quit(save = "no", status = 0L)
  } else {
    if (any(!args %in% "--study-comparisons-only")) stop("Unknown sensitivity-analysis argument.")
    if (!"--study-comparisons-only" %in% args) run_analysis()
    run_study_comparisons(script_dir)
  }
}
