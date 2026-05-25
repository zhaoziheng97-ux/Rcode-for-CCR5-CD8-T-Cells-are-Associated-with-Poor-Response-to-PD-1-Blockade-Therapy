
rm(list = ls())

options(stringsAsFactors = FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_pkgs <- c(
  "dplyr", "tidyr", "purrr", "tibble", "stringr",
  "ggplot2", "ggrepel", "ggpubr", "ggsignif",
  "patchwork", "data.table", "hdf5r",
  "broom", "forcats", "scales", "pROC", "lmtest",
  "lme4", "lmerTest", "broom.mixed",
  "Matrix", "Matrix.utils", "caret", "rsample",
  "binom", "pheatmap", "viridis", "cowplot",
  "htmlwidgets", "plotly"
)

bioc_pkgs <- c(
  "edgeR", "limma", "clusterProfiler", "org.Hs.eg.db",
  "enrichplot", "DOSE", "ComplexHeatmap", "circlize"
)

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

if (!requireNamespace("Seurat", quietly = TRUE)) {
  install.packages("Seurat", dependencies = TRUE)
}
suppressPackageStartupMessages(library(Seurat))

# Optional packages
HAS_CELLCHAT <- requireNamespace("CellChat", quietly = TRUE)
HAS_MONOCLE  <- requireNamespace("monocle", quietly = TRUE)
HAS_NICHENETR <- requireNamespace("nichenetr", quietly = TRUE)
HAS_EXTRAFONT <- requireNamespace("extrafont", quietly = TRUE)

if (HAS_EXTRAFONT) {
  suppressPackageStartupMessages(library(extrafont))
  tryCatch({
    font_import(pattern = "arial", prompt = FALSE)
    loadfonts(device = "pdf")
  }, error = function(e) {
    message("extrafont font import skipped: ", e$message)
  })
}

setwd("E:/sc_RNA_seq/CCR5/NSCLC-GSE243013/")

dir.create("./revision_outputs", showWarnings = FALSE)
dir.create("./revision_outputs/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("./revision_outputs/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("./revision_outputs/rds", showWarnings = FALSE, recursive = TRUE)
dir.create("./revision_outputs/logs", showWarnings = FALSE, recursive = TRUE)
dir.create("./revision_outputs/CCR5_ligand_patient_level", showWarnings = FALSE, recursive = TRUE)
dir.create("./revision_outputs/CellChat", showWarnings = FALSE, recursive = TRUE)
dir.create("./revision_outputs/Monocle", showWarnings = FALSE, recursive = TRUE)

sink("revision_outputs/logs/sessionInfo.txt")
print(sessionInfo())
sink()

CONFIG <- list(
  cd8_rds_candidates = c("./CD8.rds"),
  
  immune_rds = "E:/sc_RNA_seq/GSE243013_NSCLC/NSCLC_immune_filtered_normalized&scaled.rds",
  myeloid_rds_candidates = c(
    "./myloidcell.rds",
    "./myloid.rds",
    "E:/sc_RNA_seq/GSE243013_NSCLC/myloidcell.rds"
  ),
  
  assay = "RNA",
  norm_layer = "data",
  count_layer = "counts",
  
  sample_col = "sampleID",
  patient_col = "patient_id",
  dataset_col = "dataset",
  response_col = "response",
  pathological_response_col = "pathological_response",
  radiological_response_col = "radiological_response",
  timing_col = "sample_timing",
  cd8_subset_col = "sub_cell_type",
  
  response_R_label = "R",
  response_NR_label = "NR",
  
  primary_cutoff = 0.5,
  
  sensitivity_cutoffs = sort(unique(c(0, 0.1, 0.2,0.5, 0.6, 0.8))),
  
  min_cd8_cells_per_sample = 5,
  min_cells_per_pseudobulk_group = 5,
  min_patients_per_group = 3,
  
  receptor_genes = c(
    "CXCR1", "CXCR2", "CXCR3", "CXCR4", "CXCR5", "CXCR6",
    "CCR1", "CCR2", "CCR3", "CCR4", "CCR5", "CCR6", "CCR7", "CCR8", "CCR9", "CCR10",
    "XCR1", "CX3CR1",
    "ACKR1", "ACKR2", "ACKR3", "ACKR4", "CCRL2", "ACKR6"
  ),
  
  ccr5_ligands = c("CCL3", "CCL4", "CCL5"),
  
  canonical_markers = c(
    "CD19", "MS4A1",
    "CD3D", "CD4",
    "CD8A", "CD8B",
    "TRDC",
    "NCAM1", "KLRD1",
    "RORC", "IL23R",
    "CD68", "CD163",
    "CD1C", "CLEC9A", "LAMP3",
    "CSF3R", "FCGR3B",
    "TPSAB1", "CPA3"
  )
)

。
RUN <- list(
  immune_annotation = TRUE,
  cd8_markers = TRUE,
  receptor_screen = TRUE,
  receptor_violin = TRUE,
  receptor_sensitivity = TRUE,
  single_cell_deg = TRUE,
  go_kegg = TRUE,
  clustering_umap = TRUE,
  module_scores = TRUE,
  subtype_composition = TRUE,
  ligand_source = TRUE,
  pseudobulk = TRUE,
  roc = TRUE,
  monocle = TRUE,
  cellchat_merged_strategy = TRUE,
  cellchat_pos_neg_strategy = TRUE
)


get_existing_file <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

write_table <- function(x, file) {
  write.csv(x, file.path("revision_outputs/tables", file), row.names = FALSE)
}

save_plot <- function(plot, filename, width = 6, height = 5, dpi = 300) {
  ggsave(
    filename = file.path("revision_outputs/figures", filename),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi
  )
}

get_assay_matrix <- function(obj, assay = "RNA", layer = "data") {
  out <- tryCatch({
    GetAssayData(obj, assay = assay, layer = layer)
  }, error = function(e) {
    GetAssayData(obj, assay = assay, slot = layer)
  })
  return(out)
}

safe_layers <- function(obj, assay = "RNA") {
  tryCatch({
    Layers(obj[[assay]])
  }, error = function(e) {
    slotNames(obj[[assay]])
  })
}

safe_join_layers <- function(obj) {
  out <- tryCatch({
    JoinLayers(obj)
  }, error = function(e) {
    obj
  })
  out
}

make_binary_response <- function(x, R_label = "R", NR_label = "NR") {
  ifelse(x == R_label, 1, ifelse(x == NR_label, 0, NA_real_))
}

standardize_response_vector <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    x %in% c("R", "Responder", "response", "Response", "MPR", "pCR", "CR", "PR", "1") ~ "R",
    x %in% c("NR", "Non_responder", "Non-responder", "non-MPR", "nonresponse",
             "Nonresponse", "SD", "PD", "0") ~ "NR",
    str_detect(x, "^non") ~ "NR",
    TRUE ~ NA_character_
  )
}

standardize_response <- function(obj, CONFIG) {
  meta <- obj@meta.data
  
  if (CONFIG$response_col %in% colnames(meta)) {
    response_raw <- as.character(meta[[CONFIG$response_col]])
    response_std <- standardize_response_vector(response_raw)
    if (all(is.na(response_std))) {
      response_std <- response_raw
    }
  } else if (CONFIG$pathological_response_col %in% colnames(meta)) {
    response_raw <- as.character(meta[[CONFIG$pathological_response_col]])
    response_std <- standardize_response_vector(response_raw)
  } else {
    warning("No response or pathological_response found. Creating response = NA.")
    response_std <- rep(NA_character_, nrow(meta))
  }
  
  obj@meta.data$response <- response_std
  obj@meta.data$response_binary <- make_binary_response(response_std, "R", "NR")
  
  return(obj)
}

ensure_metadata_columns <- function(obj, CONFIG) {
  meta <- obj@meta.data
  
  if (!CONFIG$sample_col %in% colnames(meta)) {
    stop("sample_col not found in metadata: ", CONFIG$sample_col)
  }
  
  if (!CONFIG$patient_col %in% colnames(meta)) {
    message("patient_col not found. Using sample_col as patient_col.")
    obj@meta.data[[CONFIG$patient_col]] <- obj@meta.data[[CONFIG$sample_col]]
  }
  
  if (!CONFIG$dataset_col %in% colnames(meta)) {
    message("dataset_col not found. Creating dataset = 'dataset1'.")
    obj@meta.data[[CONFIG$dataset_col]] <- "dataset1"
  }
  
  if (!CONFIG$timing_col %in% colnames(meta)) {
    message("timing_col not found. Creating sample_timing = 'unknown'.")
    obj@meta.data[[CONFIG$timing_col]] <- "unknown"
  }
  
  if (!CONFIG$cd8_subset_col %in% colnames(meta)) {
    message("sub_cell_type not found. Creating sub_cell_type = 'CD8_unspecified'.")
    obj@meta.data[[CONFIG$cd8_subset_col]] <- "CD8_unspecified"
  }
  
  return(obj)
}

zscore <- function(x) {
  if (sd(x, na.rm = TRUE) == 0 || all(is.na(x))) {
    rep(NA_real_, length(x))
  } else {
    as.numeric(scale(x))
  }
}

annotate_major_subsets <- function(obj, split_cd4_cd8 = TRUE) {
  if (!"sub_cell_type" %in% colnames(obj@meta.data)) {
    warning("sub_cell_type not found; cannot annotate subsets.")
    obj@meta.data$subsets <- "unknown"
    return(obj)
  }
  
  obj@meta.data <- obj@meta.data %>%
    mutate(
      subsets = case_when(
        str_detect(sub_cell_type, "^Mφ_") | str_detect(sub_cell_type, "^M_") ~ "Macrophage",
        
        split_cd4_cd8 & str_detect(sub_cell_type, "^CD4T_") ~ "CD4+ T cell",
        split_cd4_cd8 & str_detect(sub_cell_type, "^CD8T_") ~ "CD8+ T cell",
        !split_cd4_cd8 & str_detect(sub_cell_type, "^CD4T_") ~ "T cell",
        !split_cd4_cd8 & str_detect(sub_cell_type, "^CD8T_") ~ "T cell",
        
        str_detect(sub_cell_type, "^B_prf_") |
          str_detect(sub_cell_type, "^Bm_") |
          sub_cell_type == "GCB_RGS13" |
          str_detect(sub_cell_type, "^Bn_") ~ "B cell",
        
        str_detect(sub_cell_type, "^cDC") |
          str_detect(sub_cell_type, "^mDC_") ~ "Dendritic cell",
        
        str_detect(sub_cell_type, "^NK_") ~ "NK cell",
        str_detect(sub_cell_type, "^T_gdT_") ~ "Gamma Delta T cell",
        sub_cell_type == "ILC3_KIT" ~ "ILC3",
        sub_cell_type == "Mast cell" ~ "Mast cell",
        sub_cell_type == "Neu_FCGR3B" ~ "Neutrophil",
        sub_cell_type == "pDC_LILRA4" ~ "Dendritic cell",
        sub_cell_type == "Plasma_cell" ~ "B cell",
        TRUE ~ "Other"
      )
    )
  
  return(obj)
}

safe_wilcox <- function(x, y, paired = FALSE, conf.int = FALSE) {
  tryCatch({
    wilcox.test(x, y, paired = paired, conf.int = conf.int, conf.level = 0.95, exact = FALSE)
  }, error = function(e) NULL)
}

safe_ttest <- function(formula, data) {
  tryCatch({
    t.test(formula, data = data)
  }, error = function(e) NULL)
}

safe_stat_p <- function(test_obj) {
  if (is.null(test_obj)) return(NA_real_)
  test_obj$p.value
}


NSCLC_243013 <- NULL

if (RUN$immune_annotation && file.exists(CONFIG$immune_rds)) {
  
  NSCLC_243013 <- readRDS(CONFIG$immune_rds)
  NSCLC_243013 <- safe_join_layers(NSCLC_243013)
  
  NSCLC_243013 <- annotate_major_subsets(NSCLC_243013, split_cd4_cd8 = TRUE)
  NSCLC_243013 <- standardize_response(NSCLC_243013, CONFIG)
  
  message("Immune object metadata preview:")
  print(head(NSCLC_243013@meta.data))
  
  if ("major_cell_type" %in% colnames(NSCLC_243013@meta.data)) {
    print(table(NSCLC_243013$major_cell_type))
  }
  
  print(table(NSCLC_243013$sub_cell_type))
  print(table(NSCLC_243013$subsets))
  print(table(NSCLC_243013$response, useNA = "ifany"))
  
  saveRDS(NSCLC_243013, "revision_outputs/rds/NSCLC_immune_annotated.rds")
  
} else {
  warning("Immune object not loaded. Check CONFIG$immune_rds.")
}


cd8_file <- get_existing_file(CONFIG$cd8_rds_candidates)
if (is.na(cd8_file)) {
  stop("No CD8 RDS found. Checked: ", paste(CONFIG$cd8_rds_candidates, collapse = ", "))
}

CD8 <- readRDS(cd8_file)
CD8 <- safe_join_layers(CD8)
CD8 <- ensure_metadata_columns(CD8, CONFIG)
CD8 <- standardize_response(CD8, CONFIG)


CD8 <- subset(CD8, subset = !is.na(response_binary))


if (!CONFIG$norm_layer %in% safe_layers(CD8, CONFIG$assay)) {
  CD8 <- NormalizeData(CD8, assay = CONFIG$assay, normalization.method = "LogNormalize")
}

if (length(VariableFeatures(CD8)) == 0) {
  CD8 <- FindVariableFeatures(CD8, selection.method = "vst", nfeatures = 2000)
}

if (!"scale.data" %in% safe_layers(CD8, CONFIG$assay)) {
  CD8 <- ScaleData(CD8, features = VariableFeatures(CD8))
}

expr_norm <- get_assay_matrix(CD8, assay = CONFIG$assay, layer = CONFIG$norm_layer)
expr_counts <- get_assay_matrix(CD8, assay = CONFIG$assay, layer = CONFIG$count_layer)

for (g in c("CCR5", "TCF7")) {
  if (g %in% rownames(expr_norm)) {
    CD8@meta.data[[paste0(g, "_norm_expr")]] <- as.numeric(expr_norm[g, colnames(CD8)])
  } else {
    CD8@meta.data[[paste0(g, "_norm_expr")]] <- NA_real_
  }
}


CD8@meta.data$CCR5_status <- ifelse(
  CD8@meta.data$CCR5_norm_expr > CONFIG$primary_cutoff,
  "CCR5_positive",
  "CCR5_negative"
)

CD8@meta.data$CCR5_status <- factor(
  CD8@meta.data$CCR5_status,
  levels = c("CCR5_negative", "CCR5_positive")
)

CD8@meta.data$TCF7_status <- ifelse(
  CD8@meta.data$TCF7_norm_expr > CONFIG$primary_cutoff,
  "TCF7_positive",
  "TCF7_negative"
)

saveRDS(CD8, "revision_outputs/rds/CD8_revision_standardized.rds")

message("CD8 response table:")
print(table(CD8$response, useNA = "ifany"))

message("CD8 CCR5 status table:")
print(table(CD8$CCR5_status, useNA = "ifany"))

message("CD8 sub_cell_type table:")
print(table(CD8@meta.data[[CONFIG$cd8_subset_col]], useNA = "ifany"))

sample_cd8_counts <- CD8@meta.data %>%
  count(
    sampleID = .data[[CONFIG$sample_col]],
    patient_id = .data[[CONFIG$patient_col]],
    dataset = .data[[CONFIG$dataset_col]],
    response,
    response_binary,
    name = "n_cd8_cells"
  ) %>%
  arrange(dataset, response, sampleID)

write_table(sample_cd8_counts, "Table_S1_per_sample_CD8_counts.csv")


if (!is.null(NSCLC_243013)) {
  
  canonical_markers_use <- CONFIG$canonical_markers[
    CONFIG$canonical_markers %in% rownames(NSCLC_243013)
  ]
  
  if (length(canonical_markers_use) > 0) {
    p_marker_major <- DotPlot(
      NSCLC_243013,
      features = unique(canonical_markers_use),
      group.by = "subsets"
    ) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
      labs(title = "Canonical markers across major immune subsets")
    
    save_plot(p_marker_major, "Marker_major_celltype.pdf", width = 10, height = 6)
  }
  
  if ("CCR5" %in% rownames(NSCLC_243013)) {
    p_ccr5_immune <- DotPlot(
      NSCLC_243013,
      features = "CCR5",
      group.by = "subsets"
    ) +
      RotatedAxis() +
      ggtitle("CCR5 Expression across Immune Cells in NSCLC")
    
    save_plot(p_ccr5_immune, "CCR5_Expression_in_Immune_Cells.pdf", width = 6, height = 5)
  }
  
  CCR5L_use <- CONFIG$ccr5_ligands[CONFIG$ccr5_ligands %in% rownames(NSCLC_243013)]
  
  if (length(CCR5L_use) > 0) {
    p_ligand_immune <- DotPlot(
      NSCLC_243013,
      features = CCR5L_use,
      group.by = "subsets"
    ) +
      RotatedAxis() +
      ggtitle("CCR5 Ligand Expression across Immune Cells in NSCLC")
    
    save_plot(
      p_ligand_immune,
      "CCR5_Ligand_Expression_across_Immune_Cells.pdf",
      width = 8,
      height = 5
    )
  }
}

if (RUN$cd8_markers) {
  
  Idents(CD8) <- CONFIG$cd8_subset_col
  
  message("Running FindAllMarkers for CD8 subtypes...")
  
  CD8_sub_markers <- FindAllMarkers(
    object = CD8,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox",
    slot = "data"
  )
  
  CD8_filtered_markers <- CD8_sub_markers %>%
    filter(p_val_adj < 0.05) %>%
    select(cluster, gene, avg_log2FC, p_val, p_val_adj, pct.1, pct.2) %>%
    arrange(cluster, desc(avg_log2FC))
  
  write_table(CD8_filtered_markers, "CD8_sub_cell_type_DEG_list.csv")
  
  message("CD8 subtype marker numbers:")
  print(table(CD8_filtered_markers$cluster))
  
  # 文件1使用 top_n，合并版使用 slice_max 避免 top_n deprecated
  top5_genes_df <- CD8_filtered_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
    ungroup()
  
  unique_top5_genes <- unique(top5_genes_df$gene)
  
  if (length(unique_top5_genes) > 0) {
    p_top5 <- DotPlot(
      object = CD8,
      features = unique_top5_genes,
      group.by = CONFIG$cd8_subset_col,
      dot.scale = 6
    ) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
      labs(title = "Top 5 marker genes for each CD8 subtype")
    
    save_plot(p_top5, "CD8_sub_cell_type_top5_DotPlot.pdf", width = 15, height = 5)
  }
  
  top10_markers <- CD8_sub_markers %>%
    filter(p_val_adj < 0.05) %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
    ungroup()
  
  write_table(top10_markers, "Cluster_Markers_Top10.csv")
  
  if (nrow(top10_markers) > 0) {
    top10_genes_use <- unique(top10_markers$gene)
    top10_genes_use <- top10_genes_use[top10_genes_use %in% rownames(CD8)]
    
    if (length(top10_genes_use) > 0) {
      p_top10_dot <- DotPlot(
        CD8,
        features = top10_genes_use,
        group.by = CONFIG$cd8_subset_col
      ) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
        labs(title = "Top 10 marker genes for each CD8 subtype")
      
      save_plot(p_top10_dot, "Top10_Marker_Genes_dotplot.pdf", width = 20, height = 10)
      
      p_top10_heatmap <- DoHeatmap(
        CD8,
        features = top10_genes_use,
        group.by = CONFIG$cd8_subset_col,
        slot = "scale.data",
        disp.min = -2.5,
        disp.max = 2.5,
        angle = 45,
        size = 3
      ) +
        labs(title = "Top 10 Marker Genes for Each CD8 Subtype")
      
      save_plot(p_top10_heatmap, "Top10_Marker_Genes_Heatmap.pdf", width = 12, height = 10)
    }
  }
  
  if ("CCR5" %in% rownames(CD8)) {
    p_ccr5_subtype <- DotPlot(
      CD8,
      features = "CCR5",
      group.by = CONFIG$cd8_subset_col
    ) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
      labs(title = "CCR5 expression across CD8 subtypes")
    
    save_plot(p_ccr5_subtype, "CCR5_dotplot_by_CD8_subtype.pdf", width = 6, height = 5)
  }
  
  if ("umap" %in% names(CD8@reductions)) {
    p_umap_subtype <- DimPlot(
      CD8,
      reduction = "umap",
      label = FALSE,
      group.by = CONFIG$cd8_subset_col
    ) +
      labs(title = "CD8 subtype annotation")
    
    save_plot(p_umap_subtype, "UMAP_ANNOTATION_sub_cell_type.pdf", width = 10, height = 8)
    
    p_umap_ccr5 <- DimPlot(
      CD8,
      reduction = "umap",
      label = FALSE,
      group.by = "CCR5_status"
    ) +
      labs(title = "CCR5 status on UMAP")
    
    save_plot(p_umap_ccr5, "UMAP_CCR5_status.pdf", width = 8, height = 6)
  }
}


if (RUN$receptor_screen) {
  
  if ("patient_id" %in% colnames(CD8@meta.data)) {
    group_var <- "patient_id"
  } else if ("sampleID" %in% colnames(CD8@meta.data)) {
    group_var <- "sampleID"
  } else {
    stop("Neither sampleID nor patient_id found in metadata.")
  }
  
  count_matrix <- get_assay_matrix(
    CD8,
    assay = CONFIG$assay,
    layer = CONFIG$norm_layer
  )
  
  chemokine_genes <- CONFIG$receptor_genes[
    CONFIG$receptor_genes %in% rownames(count_matrix)
  ]
  
  if (length(chemokine_genes) == 0) {
    stop("No chemokine receptor genes found in CD8 expression matrix.")
  }
  
  message("Available chemokine receptors:")
  print(chemokine_genes)
  
  sample_metrics <- CD8@meta.data %>%
    group_by(!!sym(group_var), response) %>%
    summarise(total_cells = n(), .groups = "drop")
  
  gene_positivity <- purrr::map_dfr(chemokine_genes, function(gene) {
    gene_vector <- as.vector(count_matrix[gene, colnames(CD8)])
    
    CD8@meta.data %>%
      mutate(
        gene_expr = gene_vector,
        positive = gene_expr > CONFIG$primary_cutoff
      ) %>%
      group_by(!!sym(group_var)) %>%
      summarise(
        gene = gene,
        positive_rate = mean(positive, na.rm = TRUE),
        mean_expr = mean(gene_expr, na.rm = TRUE),
        median_expr = median(gene_expr, na.rm = TRUE),
        n_cells = n(),
        n_positive = sum(positive, na.rm = TRUE),
        .groups = "drop"
      )
  }) %>%
    left_join(sample_metrics, by = group_var)
  
  write_table(gene_positivity, "Chemokine_receptor_positive_rate_sample_level_long.csv")
  
  diff_results <- gene_positivity %>%
    group_by(gene) %>%
    summarise(
      n_R = sum(response == "R", na.rm = TRUE),
      n_NR = sum(response == "NR", na.rm = TRUE),
      sample_size = paste0("R=", n_R, ", NR=", n_NR),
      
      mean_R = mean(positive_rate[response == "R"], na.rm = TRUE),
      mean_NR = mean(positive_rate[response == "NR"], na.rm = TRUE),
      
      median_R = median(positive_rate[response == "R"], na.rm = TRUE),
      median_NR = median(positive_rate[response == "NR"], na.rm = TRUE),
      
      fold_change = mean_R - mean_NR,
      log2FC = log2((mean_R + 1e-5) / (mean_NR + 1e-5)),
      
      wilcox_stats = list(
        safe_wilcox(
          positive_rate[response == "R"],
          positive_rate[response == "NR"],
          paired = FALSE,
          conf.int = TRUE
        )
      ),
      .groups = "drop"
    ) %>%
    mutate(
      p_value = map_dbl(wilcox_stats, function(x) if (!is.null(x)) x$p.value else NA_real_),
      ci_lower = map_dbl(wilcox_stats, function(x) {
        if (!is.null(x) && !is.null(x$conf.int)) x$conf.int[1] else NA_real_
      }),
      ci_upper = map_dbl(wilcox_stats, function(x) {
        if (!is.null(x) && !is.null(x$conf.int)) x$conf.int[2] else NA_real_
      }),
      confidence_interval = paste0("[", round(ci_lower, 4), ", ", round(ci_upper, 4), "]"),
      p_adj = p.adjust(p_value, method = "BH"),
      
      direction = case_when(
        p_value < 0.05 & fold_change > 0 ~ "Higher in R",
        p_value < 0.05 & fold_change < 0 ~ "Higher in NR",
        TRUE ~ "No significant difference"
      ),
      
      Significance = case_when(
        fold_change > 0.2 & p_adj < 0.05 ~ "Up in R",
        fold_change < -0.2 & p_adj < 0.05 ~ "Up in NR",
        TRUE ~ "Not significant"
      ),
      
      Significance_log2FC_original_file2 = case_when(
        log2FC > 0.2 & p_value < 0.05 ~ "Up in R",
        log2FC < -0.2 & p_value < 0.05 ~ "Up in NR",
        TRUE ~ "Not significant"
      ),
      
      gene_type = "Chemokine Receptor"
    ) %>%
    select(-wilcox_stats, -ci_lower, -ci_upper)
  
  write_table(diff_results, "Chemokine_receptor_positive_rate_R_vs_NR.csv")
  
  colors <- c(
    "Up in R" = "#E41A1C",
    "Up in NR" = "#377EB8",
    "Not significant" = "gray"
  )
  
  shapes <- c("Chemokine Receptor" = 17)
  
  volcano_plot <- ggplot(diff_results, aes(x = fold_change, y = -log10(p_adj))) +
    geom_point(aes(color = Significance, shape = gene_type), size = 3, alpha = 0.7) +
    scale_color_manual(values = colors) +
    scale_shape_manual(values = shapes) +
    geom_text_repel(
      data = subset(diff_results, Significance != "Not significant"),
      aes(label = gene),
      size = 4,
      box.padding = 0.5,
      point.padding = 0.2,
      max.overlaps = 20
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
    geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray30") +
    theme_classic() +
    labs(
      title = "Pathological Response: R vs NR",
      subtitle = "Chemokine Receptor Positive Rate Comparison",
      x = "Δ Positive Rate (R - NR)",
      y = "-Log10(Adjusted P-value)",
      caption = "Primary cutoff: normalized expression > 0.5; significance: |Δ positive rate| > 0.2, FDR < 0.05"
    ) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 14, hjust = 0.5),
      axis.title = element_text(size = 12),
      legend.position = "right",
      legend.title = element_blank()
    ) +
    guides(
      color = guide_legend(order = 1),
      shape = guide_legend(order = 2, override.aes = list(color = "black"))
    )
  
  save_plot(
    volcano_plot,
    "Chemokine_Receptor_Volcano_R_vs_NR_NSCLC_delta_positive_rate.pdf",
    width = 10,
    height = 8
  )
  
  volcano_plot_log2fc <- ggplot(diff_results, aes(x = log2FC, y = -log10(p_value))) +
    geom_point(aes(color = Significance_log2FC_original_file2, shape = gene_type), size = 3, alpha = 0.7) +
    scale_color_manual(values = colors) +
    scale_shape_manual(values = shapes) +
    geom_text_repel(
      data = subset(diff_results, Significance_log2FC_original_file2 != "Not significant"),
      aes(label = gene),
      size = 4,
      box.padding = 0.5,
      point.padding = 0.2,
      max.overlaps = 20
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
    geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray30") +
    theme_classic() +
    labs(
      title = "Pathological Response: R vs NR",
      subtitle = "Original file2-style log2FC volcano",
      x = "log2FC",
      y = "-Log10(P-value)",
      caption = "This preserves file2 plotting logic; primary interpretation uses FDR-adjusted Δ positive rate."
    ) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 14, hjust = 0.5),
      axis.title = element_text(size = 12),
      legend.position = "right",
      legend.title = element_blank()
    )
  
  save_plot(
    volcano_plot_log2fc,
    "Chemokine_Receptor_Volcano_R_vs_NR_NSCLC_log2FC_original_file2.pdf",
    width = 6,
    height = 5
  )
  
  plot_gene_positive_violin <- function(g, title_prefix = NULL, use_padj = TRUE) {
    
    gene_data <- gene_positivity %>%
      filter(gene == g)
    
    stat_test <- diff_results %>%
      filter(gene == g) %>%
      mutate(
        p_use = ifelse(use_padj, p_adj, p_value),
        p_label = case_when(
          p_use < 0.001 ~ "***",
          p_use < 0.01 ~ "**",
          p_use < 0.05 ~ "*",
          TRUE ~ "ns"
        )
      )
    
    if (nrow(gene_data) == 0 || nrow(stat_test) == 0) {
      return(NULL)
    }
    
    delta_rate <- stat_test$mean_R[1] - stat_test$mean_NR[1]
    y_max <- max(gene_data$positive_rate, na.rm = TRUE)
    if (!is.finite(y_max) || y_max == 0) y_max <- 1
    
    plot_title <- ifelse(is.null(title_prefix), g, paste(title_prefix, g))
    
    p <- ggplot(gene_data, aes(x = response, y = positive_rate, fill = response)) +
      geom_violin(alpha = 0.7, trim = FALSE, scale = "width") +
      geom_boxplot(width = 0.15, alpha = 0.9, outlier.shape = NA, fill = "white") +
      geom_jitter(aes(color = response), width = 0.1, size = 2, alpha = 0.7) +
      scale_fill_manual(values = c("R" = "#E41A1C", "NR" = "#377EB8")) +
      scale_color_manual(values = c("R" = "#E41A1C", "NR" = "#377EB8")) +
      labs(
        title = plot_title,
        subtitle = paste0("Δ Positive Rate: ", round(delta_rate, 3)),
        x = "Pathological Response",
        y = "Positive Cell Rate",
        caption = ifelse(
          stat_test$p_label[1] != "ns",
          paste0(
            "Significance: ",
            stat_test$p_label[1],
            ifelse(use_padj, " (FDR = ", " (P = "),
            signif(stat_test$p_use[1], 3),
            ")"
          ),
          "Not significant"
        )
      ) +
      theme_classic() +
      theme(
        legend.position = "none",
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 10, hjust = 0.5),
        axis.title = element_text(size = 11),
        plot.caption = element_text(size = 9, hjust = 0.5, face = "italic")
      ) +
      coord_cartesian(ylim = c(0, y_max * 1.25))
    
    if (!is.na(stat_test$p_label[1]) && stat_test$p_label[1] != "ns") {
      y_pos <- y_max * 1.12
      p <- p +
        geom_segment(
          aes(x = 1, xend = 2, y = y_pos, yend = y_pos),
          color = "black"
        ) +
        annotate(
          "text",
          x = 1.5,
          y = y_pos * 1.03,
          label = stat_test$p_label[1],
          size = 5,
          fontface = "bold"
        )
    }
    
    return(p)
  }
  
  if (RUN$receptor_violin) {
    
    ccr5_plot <- plot_gene_positive_violin("CCR5", title_prefix = "NSCLC:")
    if (!is.null(ccr5_plot)) {
      save_plot(ccr5_plot, "CCR5_Expression_Violin_NSCLC.pdf", width = 6, height = 5)
    }
    
    violin_plots <- lapply(chemokine_genes, function(g) {
      plot_gene_positive_violin(g)
    })
    violin_plots <- violin_plots[!sapply(violin_plots, is.null)]
    
    if (length(violin_plots) > 0) {
      base_size <- 8
      
      combined_violin <- patchwork::wrap_plots(
        violin_plots,
        ncol = 4,
        nrow = ceiling(length(violin_plots) / 4)
      ) +
        plot_annotation(
          title = "Chemokine receptor positive rates by response",
          theme = theme(
            plot.title = element_text(size = base_size + 2, face = "bold", hjust = 0.5)
          )
        ) &
        theme(
          text = element_text(size = base_size),
          axis.title = element_text(size = base_size),
          axis.text = element_text(size = base_size),
          legend.text = element_text(size = base_size),
          legend.title = element_text(size = base_size),
          strip.text = element_text(size = base_size)
        )
      
      ggsave(
        "revision_outputs/figures/chemokine_receptor_violins_A4.pdf",
        combined_violin,
        width = 200,
        height = 287,
        units = "mm",
        dpi = 300
      )
      
      ggsave(
        "revision_outputs/figures/chemokine_receptor_violins_combined_NSCLC.pdf",
        combined_violin,
        width = 16,
        height = 0.5 + 4 * ceiling(length(chemokine_genes) / 4),
        dpi = 300
      )
    }
  }
  
  
  if (RUN$receptor_sensitivity) {
    
    genes_for_sensitivity <- unique(c(chemokine_genes, "TCF7"))
    genes_for_sensitivity <- genes_for_sensitivity[
      genes_for_sensitivity %in% rownames(count_matrix)
    ]
    
    sensitivity_results <- purrr::map_dfr(CONFIG$sensitivity_cutoffs, function(cutoff) {
      
      gene_results_at_cutoff <- purrr::map_dfr(genes_for_sensitivity, function(gene) {
        
        gene_vector <- as.vector(count_matrix[gene, colnames(CD8)])
        
        CD8@meta.data %>%
          mutate(
            gene_expr = gene_vector,
            positive = gene_expr > cutoff
          ) %>%
          group_by(!!sym(group_var)) %>%
          summarise(
            gene = gene,
            positive_rate = mean(positive, na.rm = TRUE),
            mean_expr = mean(gene_expr, na.rm = TRUE),
            .groups = "drop"
          )
      })
      
      gene_results_at_cutoff %>%
        mutate(threshold = paste0(">", cutoff), cutoff = cutoff)
    })
    
    sensitivity_table_detailed <- sensitivity_results %>%
      left_join(sample_metrics, by = group_var)
    
    write_table(
      sensitivity_table_detailed,
      "chemokine_receptor_threshold_sensitivity_detailed.csv"
    )
    
    sensitivity_summary_table <- sensitivity_table_detailed %>%
      group_by(gene, threshold, cutoff, response) %>%
      summarise(
        mean_positivity_rate = mean(positive_rate, na.rm = TRUE),
        median_positivity_rate = median(positive_rate, na.rm = TRUE),
        n_samples = n(),
        .groups = "drop"
      ) %>%
      pivot_wider(
        names_from = c(threshold, response),
        values_from = c(mean_positivity_rate, median_positivity_rate, n_samples),
        names_sep = "_"
      )
    
    write_table(
      sensitivity_summary_table,
      "chemokine_receptor_threshold_sensitivity_table.csv"
    )
  }
}

if (RUN$clustering_umap) {
  
  message("Checking PCA / clustering / UMAP...")
  
  if (!"pca" %in% names(CD8@reductions)) {
    CD8 <- RunPCA(
      CD8,
      features = VariableFeatures(CD8),
      npcs = 30,
      verbose = FALSE
    )
  }
  
  if (!"RNA_snn" %in% names(CD8@graphs)) {
    CD8 <- FindNeighbors(
      CD8,
      dims = 1:20,
      verbose = FALSE
    )
  }
  
  if (!"seurat_clusters" %in% colnames(CD8@meta.data)) {
    CD8 <- FindClusters(
      CD8,
      resolution = 0.5,
      verbose = FALSE
    )
  }
  
  if (!"umap" %in% names(CD8@reductions)) {
    CD8 <- RunUMAP(
      CD8,
      dims = 1:20,
      verbose = FALSE
    )
  }
  
  saveRDS(CD8, "revision_outputs/rds/CD8_with_PCA_cluster_UMAP.rds")
  
  p_umap_cluster <- DimPlot(
    CD8,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE
  ) +
    labs(title = "CD8 Seurat clusters")
  
  save_plot(p_umap_cluster, "UMAP_CD8_seurat_clusters.pdf", width = 7, height = 6)
  
  p_umap_subtype <- DimPlot(
    CD8,
    reduction = "umap",
    group.by = CONFIG$cd8_subset_col,
    label = FALSE
  ) +
    labs(title = "CD8 annotated subtypes")
  
  save_plot(p_umap_subtype, "UMAP_CD8_sub_cell_type.pdf", width = 9, height = 7)
  
  p_umap_response <- DimPlot(
    CD8,
    reduction = "umap",
    group.by = "response",
    label = FALSE
  ) +
    labs(title = "CD8 cells by pathological response")
  
  save_plot(p_umap_response, "UMAP_CD8_response.pdf", width = 7, height = 6)
  
  p_umap_ccr5_status <- DimPlot(
    CD8,
    reduction = "umap",
    group.by = "CCR5_status",
    label = FALSE
  ) +
    labs(title = "CCR5 status in CD8 cells")
  
  save_plot(p_umap_ccr5_status, "UMAP_CD8_CCR5_status.pdf", width = 7, height = 6)
  
  if ("CCR5" %in% rownames(CD8)) {
    p_feature_ccr5 <- FeaturePlot(
      CD8,
      features = "CCR5",
      reduction = "umap",
      cols = c("lightgrey", "red")
    ) +
      labs(title = "CCR5 expression")
    
    save_plot(p_feature_ccr5, "UMAP_FeaturePlot_CCR5.pdf", width = 6, height = 5)
  }
  
  if ("TCF7" %in% rownames(CD8)) {
    p_feature_tcf7 <- FeaturePlot(
      CD8,
      features = "TCF7",
      reduction = "umap",
      cols = c("lightgrey", "blue")
    ) +
      labs(title = "TCF7 expression")
    
    save_plot(p_feature_tcf7, "UMAP_FeaturePlot_TCF7.pdf", width = 6, height = 5)
  }
}


ccr5_diff_genes <- NULL
sig_genes <- NULL

if (RUN$single_cell_deg) {
  
  message("Running single-cell FindMarkers: CCR5_positive vs CCR5_negative...")
  
  Idents(CD8) <- "CCR5_status"
  
  if (
    "CCR5_positive" %in% levels(Idents(CD8)) &&
    "CCR5_negative" %in% levels(Idents(CD8))
  ) {
    
    ccr5_diff_genes <- FindMarkers(
      CD8,
      ident.1 = "CCR5_positive",
      ident.2 = "CCR5_negative",
      test.use = "wilcox",
      logfc.threshold = 0.25,
      min.pct = 0.1,
      only.pos = FALSE,
      slot = "data"
    )
    
    write.csv(
      ccr5_diff_genes,
      "revision_outputs/tables/CCR5_positive_vs_negative_DEGs_single_cell_FindMarkers.csv"
    )
    
    sig_genes <- ccr5_diff_genes %>%
      rownames_to_column("gene") %>%
      filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.1) %>%
      mutate(
        direction = case_when(
          avg_log2FC > 0 ~ "up_in_CCR5_positive",
          avg_log2FC < 0 ~ "up_in_CCR5_negative",
          TRUE ~ "none"
        )
      ) %>%
      arrange(p_val_adj, desc(abs(avg_log2FC)))
    
    write_table(
      sig_genes,
      "CCR5_positive_vs_negative_significant_DEGs_single_cell.csv"
    )
    
    # Volcano
    deg_volcano_df <- ccr5_diff_genes %>%
      rownames_to_column("gene") %>%
      mutate(
        significance = case_when(
          p_val_adj < 0.05 & avg_log2FC > 0.25 ~ "Higher in CCR5+",
          p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Higher in CCR5-",
          TRUE ~ "Not significant"
        ),
        neg_log10_fdr = -log10(p_val_adj + 1e-300)
      )
    
    p_deg_volcano <- ggplot(
      deg_volcano_df,
      aes(x = avg_log2FC, y = neg_log10_fdr)
    ) +
      geom_point(aes(color = significance), alpha = 0.65, size = 1.4) +
      scale_color_manual(
        values = c(
          "Higher in CCR5+" = "#E41A1C",
          "Higher in CCR5-" = "#377EB8",
          "Not significant" = "grey75"
        )
      ) +
      geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey40") +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
      geom_text_repel(
        data = deg_volcano_df %>%
          filter(significance != "Not significant") %>%
          slice_min(order_by = p_val_adj, n = 20),
        aes(label = gene),
        size = 3,
        max.overlaps = 30
      ) +
      theme_classic() +
      labs(
        title = "CCR5+ vs CCR5- CD8 T cells",
        subtitle = "Single-cell Wilcoxon DEG",
        x = "Average log2FC",
        y = "-log10(FDR)",
        color = NULL
      )
    
    save_plot(
      p_deg_volcano,
      "CCR5_positive_vs_negative_single_cell_DEG_volcano.pdf",
      width = 8,
      height = 6
    )
    
  } else {
    warning("CCR5_positive or CCR5_negative level not found. Skip single-cell DEG.")
  }
}



go_bp_up <- NULL
go_bp_down <- NULL
kegg_up <- NULL
kegg_down <- NULL

if (RUN$go_kegg && !is.null(sig_genes) && nrow(sig_genes) > 0) {
  
  up_genes_sc <- sig_genes %>%
    filter(direction == "up_in_CCR5_positive") %>%
    pull(gene)
  
  down_genes_sc <- sig_genes %>%
    filter(direction == "up_in_CCR5_negative") %>%
    pull(gene)
  
  run_go_bp <- function(genes, label) {
    
    genes <- unique(genes)
    genes <- genes[!is.na(genes)]
    
    if (length(genes) < 5) {
      warning("Too few genes for GO: ", label)
      return(NULL)
    }
    
    ego <- tryCatch({
      enrichGO(
        gene = genes,
        OrgDb = org.Hs.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        readable = TRUE
      )
    }, error = function(e) {
      warning("GO enrichment failed for ", label, ": ", e$message)
      NULL
    })
    
    if (!is.null(ego)) {
      write.csv(
        as.data.frame(ego),
        paste0("revision_outputs/tables/GO_BP_", label, ".csv"),
        row.names = FALSE
      )
      
      if (nrow(as.data.frame(ego)) > 0) {
        p <- dotplot(
          ego,
          showCategory = 15,
          font.size = 10,
          title = paste0("GO BP: ", label)
        )
        
        save_plot(
          p,
          paste0("GO_BP_", label, "_dotplot.pdf"),
          width = 8,
          height = 6
        )
      }
    }
    
    return(ego)
  }
  
  run_kegg <- function(genes, label) {
    
    genes <- unique(genes)
    genes <- genes[!is.na(genes)]
    
    if (length(genes) < 5) {
      warning("Too few genes for KEGG: ", label)
      return(NULL)
    }
    
    gene_map <- tryCatch({
      bitr(
        genes,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db
      )
    }, error = function(e) {
      warning("bitr failed for KEGG ", label, ": ", e$message)
      NULL
    })
    
    if (is.null(gene_map) || nrow(gene_map) == 0) {
      return(NULL)
    }
    
    ekegg <- tryCatch({
      enrichKEGG(
        gene = unique(gene_map$ENTREZID),
        organism = "hsa",
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.2
      )
    }, error = function(e) {
      warning("KEGG enrichment failed for ", label, ": ", e$message)
      NULL
    })
    
    if (!is.null(ekegg)) {
      write.csv(
        as.data.frame(ekegg),
        paste0("revision_outputs/tables/KEGG_", label, ".csv"),
        row.names = FALSE
      )
      
      if (nrow(as.data.frame(ekegg)) > 0) {
        p <- dotplot(
          ekegg,
          showCategory = 15,
          font.size = 10,
          title = paste0("KEGG: ", label)
        )
        
        save_plot(
          p,
          paste0("KEGG_", label, "_dotplot.pdf"),
          width = 8,
          height = 6
        )
      }
    }
    
    return(ekegg)
  }
  
  go_bp_up <- run_go_bp(up_genes_sc, "up_in_CCR5_positive_single_cell")
  go_bp_down <- run_go_bp(down_genes_sc, "up_in_CCR5_negative_single_cell")
  
  kegg_up <- run_kegg(up_genes_sc, "up_in_CCR5_positive_single_cell")
  kegg_down <- run_kegg(down_genes_sc, "up_in_CCR5_negative_single_cell")
}

if (!is.null(sig_genes) && nrow(sig_genes) > 0) {
  
  top_deg_heatmap <- sig_genes %>%
    group_by(direction) %>%
    slice_max(order_by = abs(avg_log2FC), n = 15, with_ties = FALSE) %>%
    ungroup() %>%
    pull(gene) %>%
    unique()
  
  top_deg_heatmap <- top_deg_heatmap[top_deg_heatmap %in% rownames(CD8)]
  
  if (length(top_deg_heatmap) > 0) {
    
    p_deg_dot <- DotPlot(
      CD8,
      features = top_deg_heatmap,
      group.by = "CCR5_status"
    ) +
      RotatedAxis() +
      labs(title = "Top CCR5-associated DEGs by CCR5 status")
    
    save_plot(
      p_deg_dot,
      "CCR5_positive_vs_negative_top_DEGs_DotPlot.pdf",
      width = max(8, length(top_deg_heatmap) * 0.25),
      height = 4
    )
    
    avg_expr <- AverageExpression(
      CD8,
      features = top_deg_heatmap,
      group.by = "CCR5_status",
      assays = CONFIG$assay,
      slot = CONFIG$norm_layer
    )[[CONFIG$assay]]
    
    avg_expr_z <- t(scale(t(as.matrix(avg_expr))))
    avg_expr_z[is.na(avg_expr_z)] <- 0
    
    pdf(
      "revision_outputs/figures/CCR5_positive_vs_negative_top_DEGs_average_heatmap.pdf",
      width = 5,
      height = max(5, length(top_deg_heatmap) * 0.18)
    )
    pheatmap::pheatmap(
      avg_expr_z,
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
      main = "Top CCR5-associated DEGs"
    )
    dev.off()
  }
}

。
gene_sets <- list(
  Cytotoxicity = c(
    "GZMA", "GZMB", "GZMH", "GZMK", "PRF1", "GNLY", "IFNG", "NKG7", "CTSW"
  ),
  
  Exhaustion_original = c(
    "CXCL13", "HAVCR2", "PDCD1", "TIGIT", "LAG3", "CTLA4",
    "LAYN", "RBPJ", "VCAM1", "GZMB", "TOX", "MYO7A"
  ),
  
  Exhaustion_no_GZMB_CXCL13 = c(
    "HAVCR2", "PDCD1", "TIGIT", "LAG3", "CTLA4",
    "LAYN", "RBPJ", "VCAM1", "TOX", "MYO7A"
  ),
  
  Exhaustion_independent = c(
    "PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX",
    "ENTPD1", "CXCL13", "LAYN", "CD38", "BATF", "IRF4"
  ),
  
  Stemness_original = c(
    "TCF7", "LEF1", "SELL", "IL7R", "CXCR3",
    "BCL2", "MYB", "ID3", "SLAMF6"
  ),
  
  Stemness_no_context_ambiguous = c(
    "TCF7", "LEF1", "SELL", "IL7R", "BCL2", "ID3", "SLAMF6"
  ),
  
  Stemness_independent = c(
    "TCF7", "LEF1", "SELL", "IL7R", "CCR7", "SLAMF6",
    "BCL2", "ID3", "MYB", "CXCR5"
  ),
  
  Effector_memory = c(
    "GZMK", "CXCR3", "IL7R", "GZMA", "CCL5", "KLRG1"
  ),
  
  Terminal_exhaustion = c(
    "HAVCR2", "ENTPD1", "CXCL13", "LAYN", "TOX", "PDCD1"
  ),
  
  Proliferation = c(
    "MKI67", "TOP2A", "STMN1", "TYMS", "PCNA"
  )
)

gene_sets <- lapply(gene_sets, function(gs) {
  intersect(unique(gs), rownames(CD8))
})

gene_set_table <- imap_dfr(
  gene_sets,
  ~data.frame(signature = .y, gene = .x)
)

write_table(gene_set_table, "module_score_gene_sets.csv")

if (RUN$module_scores) {
  
  for (nm in names(gene_sets)) {
    
    genes_use <- gene_sets[[nm]]
    
    if (length(genes_use) >= 3) {
      message("Adding module score: ", nm)
      
      CD8 <- AddModuleScore(
        object = CD8,
        features = list(genes_use),
        name = paste0(nm, "_"),
        assay = CONFIG$assay
      )
      
      CD8@meta.data[[nm]] <- CD8@meta.data[[paste0(nm, "_1")]]
    } else {
      warning("Too few genes available for module score: ", nm)
    }
  }
  
  score_cols <- names(gene_sets)[names(gene_sets) %in% colnames(CD8@meta.data)]
  
  saveRDS(CD8, "revision_outputs/rds/CD8_with_module_scores.rds")
  
  module_cell_long <- CD8@meta.data %>%
    rownames_to_column("cell") %>%
    select(
      cell,
      sampleID = all_of(CONFIG$sample_col),
      patient_id = all_of(CONFIG$patient_col),
      response,
      response_binary,
      CCR5_status,
      subset = all_of(CONFIG$cd8_subset_col),
      all_of(score_cols)
    ) %>%
    pivot_longer(
      cols = all_of(score_cols),
      names_to = "signature",
      values_to = "score"
    )
  
  write_table(module_cell_long, "cell_level_module_scores_long.csv")
  
  module_sample <- CD8@meta.data %>%
    group_by(
      sampleID = .data[[CONFIG$sample_col]],
      patient_id = .data[[CONFIG$patient_col]],
      response,
      response_binary,
      CCR5_status
    ) %>%
    summarise(
      n_cells = n(),
      across(all_of(score_cols), ~mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    filter(n_cells >= 5)
  
  write_table(
    module_sample,
    "sample_level_module_scores_by_CCR5_status.csv"
  )
  
  module_sample_response <- CD8@meta.data %>%
    group_by(
      sampleID = .data[[CONFIG$sample_col]],
      patient_id = .data[[CONFIG$patient_col]],
      response,
      response_binary
    ) %>%
    summarise(
      n_cells = n(),
      CCR5_pos_rate = mean(CCR5_status == "CCR5_positive", na.rm = TRUE),
      CCR5_mean_expr = mean(CCR5_norm_expr, na.rm = TRUE),
      TCF7_pos_rate = mean(TCF7_status == "TCF7_positive", na.rm = TRUE),
      TCF7_mean_expr = mean(TCF7_norm_expr, na.rm = TRUE),
      across(all_of(score_cols), ~mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )
  
  write_table(
    module_sample_response,
    "sample_level_module_scores_by_response.csv"
  )
}


if (RUN$module_scores && exists("score_cols") && length(score_cols) > 0) {
  
  plot_module_by_CCR5_status <- function(score_col) {
    
    df <- module_sample %>%
      filter(!is.na(.data[[score_col]]))
    
    if (length(unique(df$CCR5_status)) < 2) return(NULL)
    
    p <- ggplot(
      df,
      aes(x = CCR5_status, y = .data[[score_col]], fill = CCR5_status)
    ) +
      geom_violin(trim = FALSE, alpha = 0.7) +
      geom_boxplot(width = 0.12, fill = "white", alpha = 0.8, outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.6, size = 2) +
      scale_fill_manual(
        values = c(
          "CCR5_positive" = "#E41A1C",
          "CCR5_negative" = "#377EB8"
        )
      ) +
      geom_signif(
        comparisons = list(c("CCR5_negative", "CCR5_positive")),
        map_signif_level = TRUE,
        test = "wilcox.test",
        textsize = 4,
        tip_length = 0.01
      ) +
      labs(
        title = paste0(score_col, " by CCR5 status"),
        x = "CCR5 status",
        y = score_col
      ) +
      theme_classic() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    save_plot(
      p,
      paste0(score_col, "_by_CCR5_Status_sample_level.pdf"),
      width = 4.5,
      height = 4.5
    )
    
    return(p)
  }
  
  plot_module_by_response <- function(score_col) {
    
    df <- module_sample_response %>%
      filter(!is.na(.data[[score_col]]))
    
    if (length(unique(df$response)) < 2) return(NULL)
    
    p <- ggplot(
      df,
      aes(x = response, y = .data[[score_col]], fill = response)
    ) +
      geom_violin(trim = FALSE, alpha = 0.7) +
      geom_boxplot(width = 0.12, fill = "white", alpha = 0.8, outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.6, size = 2) +
      scale_fill_manual(values = c("R" = "#E41A1C", "NR" = "#377EB8")) +
      geom_signif(
        comparisons = list(c("R", "NR")),
        map_signif_level = TRUE,
        test = "wilcox.test",
        textsize = 4,
        tip_length = 0.01
      ) +
      labs(
        title = paste0(score_col, " by response"),
        x = "Response",
        y = score_col
      ) +
      theme_classic() +
      theme(
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold")
      )
    
    save_plot(
      p,
      paste0(score_col, "_by_response_sample_level.pdf"),
      width = 4.5,
      height = 4.5
    )
    
    return(p)
  }
  
  module_plots_ccr5 <- lapply(score_cols, plot_module_by_CCR5_status)
  module_plots_response <- lapply(score_cols, plot_module_by_response)
  
  module_stats_ccr5 <- map_dfr(score_cols, function(sc) {
    
    df <- module_sample %>%
      filter(!is.na(.data[[sc]]))
    
    if (length(unique(df$CCR5_status)) < 2) return(NULL)
    
    wt <- safe_wilcox(
      df[[sc]][df$CCR5_status == "CCR5_positive"],
      df[[sc]][df$CCR5_status == "CCR5_negative"]
    )
    
    tibble(
      signature = sc,
      comparison = "CCR5_positive_vs_CCR5_negative",
      n_positive = sum(df$CCR5_status == "CCR5_positive"),
      n_negative = sum(df$CCR5_status == "CCR5_negative"),
      mean_positive = mean(df[[sc]][df$CCR5_status == "CCR5_positive"], na.rm = TRUE),
      mean_negative = mean(df[[sc]][df$CCR5_status == "CCR5_negative"], na.rm = TRUE),
      delta = mean_positive - mean_negative,
      p_value = safe_stat_p(wt)
    )
  }) %>%
    mutate(FDR = p.adjust(p_value, method = "BH"))
  
  write_table(
    module_stats_ccr5,
    "module_score_statistics_CCR5_positive_vs_negative.csv"
  )
  
  module_stats_response <- map_dfr(score_cols, function(sc) {
    
    df <- module_sample_response %>%
      filter(!is.na(.data[[sc]]))
    
    if (length(unique(df$response)) < 2) return(NULL)
    
    wt <- safe_wilcox(
      df[[sc]][df$response == "R"],
      df[[sc]][df$response == "NR"]
    )
    
    tibble(
      signature = sc,
      comparison = "R_vs_NR",
      n_R = sum(df$response == "R"),
      n_NR = sum(df$response == "NR"),
      mean_R = mean(df[[sc]][df$response == "R"], na.rm = TRUE),
      mean_NR = mean(df[[sc]][df$response == "NR"], na.rm = TRUE),
      delta_R_minus_NR = mean_R - mean_NR,
      p_value = safe_stat_p(wt)
    )
  }) %>%
    mutate(FDR = p.adjust(p_value, method = "BH"))
  
  write_table(
    module_stats_response,
    "module_score_statistics_R_vs_NR.csv"
  )
  
  # Combined module heatmap: sample-level z-score
  module_heatmap_mat <- module_sample_response %>%
    select(sampleID, response, all_of(score_cols)) %>%
    column_to_rownames("sampleID") %>%
    select(all_of(score_cols))
  
  if (nrow(module_heatmap_mat) > 1 && ncol(module_heatmap_mat) > 1) {
    mat_z <- scale(as.matrix(module_heatmap_mat))
    mat_z[is.na(mat_z)] <- 0
    
    ann_col <- module_sample_response %>%
      select(sampleID, response) %>%
      distinct() %>%
      column_to_rownames("sampleID")
    
    ann_col <- ann_col[rownames(mat_z), , drop = FALSE]
    
    pdf(
      "revision_outputs/figures/sample_level_module_score_heatmap.pdf",
      width = 8,
      height = 6
    )
    pheatmap::pheatmap(
      t(mat_z),
      annotation_col = ann_col,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
      main = "Sample-level module scores"
    )
    dev.off()
  }
}

if (RUN$subtype_composition) {
  
  composition_sample <- CD8@meta.data %>%
    group_by(
      sampleID = .data[[CONFIG$sample_col]],
      patient_id = .data[[CONFIG$patient_col]],
      response,
      response_binary,
      subset = .data[[CONFIG$cd8_subset_col]]
    ) %>%
    summarise(
      n_cells = n(),
      n_CCR5_pos = sum(CCR5_status == "CCR5_positive", na.rm = TRUE),
      prop_CCR5_pos = n_CCR5_pos / n_cells,
      .groups = "drop"
    ) %>%
    group_by(sampleID) %>%
    mutate(
      total_cd8 = sum(n_cells),
      subset_fraction = n_cells / total_cd8
    ) %>%
    ungroup()
  
  write_table(
    composition_sample,
    "CD8_subset_composition_and_CCR5_enrichment.csv"
  )
  p_subset_response_stack <- composition_sample %>%
    group_by(response, subset) %>%
    summarise(n_cells = sum(n_cells), .groups = "drop") %>%
    group_by(response) %>%
    mutate(ratio = n_cells / sum(n_cells)) %>%
    ungroup() %>%
    ggplot(aes(x = response, y = ratio, fill = subset)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_y_continuous(labels = percent_format()) +
    theme_classic() +
    labs(
      title = "CD8 subtype composition by response",
      x = "Response",
      y = "Proportion",
      fill = "CD8 subtype"
    )
  
  save_plot(
    p_subset_response_stack,
    "CD8_Subcell_Distribution_by_response_Stacked.pdf",
    width = 7,
    height = 5
  )
  composition_ccr5 <- CD8@meta.data %>%
    group_by(
      CCR5_status,
      subset = .data[[CONFIG$cd8_subset_col]]
    ) %>%
    summarise(n_cells = n(), .groups = "drop") %>%
    group_by(CCR5_status) %>%
    mutate(
      total_cells = sum(n_cells),
      fraction = n_cells / total_cells
    ) %>%
    ungroup()
  
  write_table(
    composition_ccr5,
    "CD8_subset_composition_by_CCR5_status.csv"
  )
  
  p_subset_ccr5_stack <- ggplot(
    composition_ccr5,
    aes(x = CCR5_status, y = fraction, fill = subset)
  ) +
    geom_bar(stat = "identity", position = "stack") +
    scale_y_continuous(labels = percent_format()) +
    theme_classic() +
    labs(
      title = "Cell subtype proportion by CCR5 status",
      x = "CCR5 status",
      y = "Proportion",
      fill = "CD8 subtype"
    )
  save_plot(
    p_subset_ccr5_stack,
    "CD8_Subcell_Distribution_by_CCR5_Status_Stacked.pdf",
    width = 7,
    height = 5
  )
  
  p_ccr5_prop_by_subset_response <- composition_sample %>%
    ggplot(aes(x = response, y = prop_CCR5_pos, fill = response)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, alpha = 0.6, size = 1.5) +
    facet_wrap(~subset, scales = "free_y") +
    scale_fill_manual(values = c("R" = "#E41A1C", "NR" = "#377EB8")) +
    theme_bw() +
    labs(
      title = "CCR5+ fraction within each CD8 subtype by response",
      x = "Response",
      y = "CCR5+ fraction"
    ) +
    theme(legend.position = "none")
  
  save_plot(
    p_ccr5_prop_by_subset_response,
    "CCR5_positive_fraction_within_CD8_subtypes_by_response.pdf",
    width = 12,
    height = 8
  )
  
  subtype_response_stats <- composition_sample %>%
    group_by(subset) %>%
    summarise(
      n_R = sum(response == "R"),
      n_NR = sum(response == "NR"),
      mean_fraction_R = mean(subset_fraction[response == "R"], na.rm = TRUE),
      mean_fraction_NR = mean(subset_fraction[response == "NR"], na.rm = TRUE),
      delta_fraction_R_minus_NR = mean_fraction_R - mean_fraction_NR,
      p_value = safe_stat_p(
        safe_wilcox(
          subset_fraction[response == "R"],
          subset_fraction[response == "NR"]
        )
      ),
      .groups = "drop"
    ) %>%
    mutate(FDR = p.adjust(p_value, method = "BH"))
  
  write_table(
    subtype_response_stats,
    "CD8_subset_fraction_R_vs_NR_statistics.csv"
  )
  
  subtype_ccr5_enrichment_stats <- composition_sample %>%
    group_by(subset) %>%
    summarise(
      n_R = sum(response == "R"),
      n_NR = sum(response == "NR"),
      mean_CCR5_prop_R = mean(prop_CCR5_pos[response == "R"], na.rm = TRUE),
      mean_CCR5_prop_NR = mean(prop_CCR5_pos[response == "NR"], na.rm = TRUE),
      delta_CCR5_prop_R_minus_NR = mean_CCR5_prop_R - mean_CCR5_prop_NR,
      p_value = safe_stat_p(
        safe_wilcox(
          prop_CCR5_pos[response == "R"],
          prop_CCR5_pos[response == "NR"]
        )
      ),
      .groups = "drop"
    ) %>%
    mutate(FDR = p.adjust(p_value, method = "BH"))
  
  write_table(
    subtype_ccr5_enrichment_stats,
    "CD8_subset_CCR5_positive_fraction_R_vs_NR_statistics.csv"
  )
}
ccr5pos_response_deg <- NULL
ccr5neg_response_deg <- NULL

if (RUN$single_cell_deg) {
  
  # CCR5+ CD8 cells 内 R vs NR
  if (sum(CD8$CCR5_status == "CCR5_positive") > 20) {
    
    CD8_ccr5_pos <- subset(CD8, subset = CCR5_status == "CCR5_positive")
    Idents(CD8_ccr5_pos) <- "response"
    
    if (all(c("R", "NR") %in% levels(Idents(CD8_ccr5_pos)))) {
      
      ccr5pos_response_deg <- FindMarkers(
        CD8_ccr5_pos,
        ident.1 = "R",
        ident.2 = "NR",
        test.use = "wilcox",
        logfc.threshold = 0.25,
        min.pct = 0.1,
        only.pos = FALSE,
        slot = "data"
      )
      
      write.csv(
        ccr5pos_response_deg,
        "revision_outputs/tables/CCR5_positive_CD8_R_vs_NR_DEG.csv"
      )
      
      ccr5pos_response_deg_df <- ccr5pos_response_deg %>%
        rownames_to_column("gene") %>%
        mutate(
          significance = case_when(
            p_val_adj < 0.05 & avg_log2FC > 0.25 ~ "Higher in R",
            p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Higher in NR",
            TRUE ~ "Not significant"
          )
        )
      
      p_ccr5pos_resp_volcano <- ggplot(
        ccr5pos_response_deg_df,
        aes(x = avg_log2FC, y = -log10(p_val_adj + 1e-300))
      ) +
        geom_point(aes(color = significance), alpha = 0.65, size = 1.4) +
        scale_color_manual(
          values = c(
            "Higher in R" = "#E41A1C",
            "Higher in NR" = "#377EB8",
            "Not significant" = "grey75"
          )
        ) +
        geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
        geom_text_repel(
          data = ccr5pos_response_deg_df %>%
            filter(significance != "Not significant") %>%
            slice_min(order_by = p_val_adj, n = 20),
          aes(label = gene),
          size = 3,
          max.overlaps = 30
        ) +
        theme_classic() +
        labs(
          title = "CCR5+ CD8 cells: R vs NR",
          x = "Average log2FC, R vs NR",
          y = "-log10(FDR)",
          color = NULL
        )
      
      save_plot(
        p_ccr5pos_resp_volcano,
        "CCR5_positive_CD8_R_vs_NR_DEG_volcano.pdf",
        width = 8,
        height = 6
      )
    }
  }
  if (sum(CD8$CCR5_status == "CCR5_negative") > 20) {
    
    CD8_ccr5_neg <- subset(CD8, subset = CCR5_status == "CCR5_negative")
    Idents(CD8_ccr5_neg) <- "response"
    
    if (all(c("R", "NR") %in% levels(Idents(CD8_ccr5_neg)))) {
      
      ccr5neg_response_deg <- FindMarkers(
        CD8_ccr5_neg,
        ident.1 = "R",
        ident.2 = "NR",
        test.use = "wilcox",
        logfc.threshold = 0.25,
        min.pct = 0.1,
        only.pos = FALSE,
        slot = "data"
      )
      
      write.csv(
        ccr5neg_response_deg,
        "revision_outputs/tables/CCR5_negative_CD8_R_vs_NR_DEG.csv"
      )
    }
  }
}


if (RUN$go_kegg) {
  
  extract_enrich_table <- function(enrich_obj, label) {
    if (is.null(enrich_obj)) return(NULL)
    df <- as.data.frame(enrich_obj)
    if (nrow(df) == 0) return(NULL)
    
    df %>%
      mutate(source = label) %>%
      select(
        source,
        ID,
        Description,
        GeneRatio,
        BgRatio,
        pvalue,
        p.adjust,
        qvalue,
        geneID,
        Count
      )
  }
  
  pathway_comparison <- bind_rows(
    extract_enrich_table(go_bp_up, "GO_BP_up_in_CCR5_positive_single_cell"),
    extract_enrich_table(go_bp_down, "GO_BP_up_in_CCR5_negative_single_cell"),
    extract_enrich_table(kegg_up, "KEGG_up_in_CCR5_positive_single_cell"),
    extract_enrich_table(kegg_down, "KEGG_up_in_CCR5_negative_single_cell")
  )
  
  if (!is.null(pathway_comparison) && nrow(pathway_comparison) > 0) {
    
    write_table(
      pathway_comparison,
      "CCR5_positive_vs_negative_pathway_comparison_single_cell.csv"
    )
    
    top_pathway_comparison <- pathway_comparison %>%
      group_by(source) %>%
      slice_min(order_by = p.adjust, n = 10, with_ties = FALSE) %>%
      ungroup() %>%
      mutate(
        Description_short = str_trunc(Description, width = 55),
        neg_log10_fdr = -log10(p.adjust + 1e-300)
      )
    
    p_pathway_compare <- ggplot(
      top_pathway_comparison,
      aes(
        x = neg_log10_fdr,
        y = fct_reorder(Description_short, neg_log10_fdr),
        fill = source
      )
    ) +
      geom_col() +
      facet_wrap(~source, scales = "free_y") +
      theme_bw() +
      labs(
        title = "Top enriched pathways in CCR5-associated DEG",
        x = "-log10(FDR)",
        y = NULL,
        fill = "Source"
      ) +
      theme(
        legend.position = "none",
        strip.text = element_text(face = "bold")
      )
    
    save_plot(
      p_pathway_compare,
      "CCR5_positive_vs_negative_pathway_comparison_barplot.pdf",
      width = 12,
      height = 8
    )
  }
}


MYELOID <- NULL
myeloid_file <- get_existing_file(CONFIG$myeloid_rds_candidates)

if (!is.na(myeloid_file) && file.exists(myeloid_file)) {
  
  message("Loading myeloid object: ", myeloid_file)
  
  MYELOID <- readRDS(myeloid_file)
  MYELOID <- safe_join_layers(MYELOID)
  MYELOID <- ensure_metadata_columns(MYELOID, CONFIG)
  MYELOID <- standardize_response(MYELOID, CONFIG)
  
  saveRDS(MYELOID, "revision_outputs/rds/MYELOID_standardized.rds")
  
  message("Myeloid metadata columns:")
  print(colnames(MYELOID@meta.data))
  
  message("Myeloid response table:")
  print(table(MYELOID$response, useNA = "ifany"))
  
} else {
  warning("Myeloid object not found. Myeloid-adjusted analysis will use immune subset abundance if possible.")
}

ligand_source_long <- NULL
ligand_source_summary <- NULL
ligand_source_sample <- NULL

if (RUN$ligand_source) {
  
  if (is.null(NSCLC_243013)) {
    immune_annotated_file <- "revision_outputs/rds/NSCLC_immune_annotated.rds"
    if (file.exists(immune_annotated_file)) {
      NSCLC_243013 <- readRDS(immune_annotated_file)
    }
  }
  
  if (is.null(NSCLC_243013)) {
    warning("NSCLC_243013 immune object unavailable. Skip ligand source analysis.")
  } else {
    
    NSCLC_243013 <- ensure_metadata_columns(NSCLC_243013, CONFIG)
    NSCLC_243013 <- standardize_response(NSCLC_243013, CONFIG)
    
    if (!"subsets" %in% colnames(NSCLC_243013@meta.data)) {
      NSCLC_243013 <- annotate_major_subsets(NSCLC_243013, split_cd4_cd8 = TRUE)
    }
    
    immune_expr <- get_assay_matrix(
      NSCLC_243013,
      assay = CONFIG$assay,
      layer = CONFIG$norm_layer
    )
    
    ligand_genes_use <- CONFIG$ccr5_ligands[
      CONFIG$ccr5_ligands %in% rownames(immune_expr)
    ]
    
    if (length(ligand_genes_use) == 0) {
      warning("No CCR5 ligands found in immune object.")
    } else {
      
      message("CCR5 ligands available in immune object:")
      print(ligand_genes_use)
      
      ligand_expr_df <- map_dfr(ligand_genes_use, function(g) {
        
        tibble(
          cell = colnames(NSCLC_243013),
          ligand = g,
          expr = as.numeric(immune_expr[g, colnames(NSCLC_243013)])
        )
      })
      
      immune_meta_for_ligand <- NSCLC_243013@meta.data %>%
        rownames_to_column("cell") %>%
        select(
          cell,
          sampleID = all_of(CONFIG$sample_col),
          patient_id = all_of(CONFIG$patient_col),
          dataset = all_of(CONFIG$dataset_col),
          response,
          response_binary,
          subsets,
          sub_cell_type
        )
      
      ligand_source_long <- ligand_expr_df %>%
        left_join(immune_meta_for_ligand, by = "cell") %>%
        mutate(
          ligand_positive = expr > CONFIG$primary_cutoff
        )
      
      write_table(
        ligand_source_long,
        "CCR5_ligand_cell_level_expression_long.csv"
      )
      
      # major subset-level summary
      ligand_source_summary <- ligand_source_long %>%
        group_by(subsets, ligand) %>%
        summarise(
          n_cells = n(),
          positive_fraction = mean(ligand_positive, na.rm = TRUE),
          mean_expr = mean(expr, na.rm = TRUE),
          median_expr = median(expr, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        arrange(ligand, desc(mean_expr))
      
      write_table(
        ligand_source_summary,
        "CCR5_ligand_source_summary_by_major_subset.csv"
      )
      
      # sub cell type-level summary
      ligand_source_subtype_summary <- ligand_source_long %>%
        group_by(sub_cell_type, ligand) %>%
        summarise(
          n_cells = n(),
          positive_fraction = mean(ligand_positive, na.rm = TRUE),
          mean_expr = mean(expr, na.rm = TRUE),
          median_expr = median(expr, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        arrange(ligand, desc(mean_expr))
      
      write_table(
        ligand_source_subtype_summary,
        "CCR5_ligand_source_summary_by_sub_cell_type.csv"
      )
      
      p_ligand_major_dot <- DotPlot(
        NSCLC_243013,
        features = ligand_genes_use,
        group.by = "subsets"
      ) +
        RotatedAxis() +
        labs(
          title = "CCR5 ligand expression across major immune subsets",
          x = "CCR5 ligands",
          y = "Major immune subset"
        )
      
      save_plot(
        p_ligand_major_dot,
        "CCR5_ligand_DotPlot_major_subsets.pdf",
        width = 8,
        height = 5
      )
      
      p_ligand_subtype_dot <- DotPlot(
        NSCLC_243013,
        features = ligand_genes_use,
        group.by = "sub_cell_type"
      ) +
        RotatedAxis() +
        labs(
          title = "CCR5 ligand expression across immune subtypes",
          x = "CCR5 ligands",
          y = "Immune subtype"
        )
      
      save_plot(
        p_ligand_subtype_dot,
        "CCR5_ligand_DotPlot_sub_cell_type.pdf",
        width = 9,
        height = 10
      )
      
      p_source_bubble <- ligand_source_summary %>%
        filter(n_cells >= 20) %>%
        ggplot(
          aes(
            x = ligand,
            y = fct_reorder(subsets, mean_expr),
            size = positive_fraction,
            color = mean_expr
          )
        ) +
        geom_point(alpha = 0.85) +
        scale_color_viridis_c(option = "magma") +
        scale_size_continuous(
          range = c(1, 9),
          labels = percent_format(accuracy = 1)
        ) +
        theme_bw() +
        labs(
          title = "CCR5 ligand source among immune subsets",
          x = "Ligand",
          y = "Major immune subset",
          size = "Positive fraction",
          color = "Mean expression"
        )
      
      save_plot(
        p_source_bubble,
        "CCR5_ligand_source_bubble_major_subsets.pdf",
        width = 7,
        height = 5
      )
      
      p_source_bubble_subtype <- ligand_source_subtype_summary %>%
        filter(n_cells >= 20) %>%
        ggplot(
          aes(
            x = ligand,
            y = fct_reorder(sub_cell_type, mean_expr),
            size = positive_fraction,
            color = mean_expr
          )
        ) +
        geom_point(alpha = 0.85) +
        scale_color_viridis_c(option = "magma") +
        scale_size_continuous(
          range = c(1, 8),
          labels = percent_format(accuracy = 1)
        ) +
        theme_bw() +
        labs(
          title = "CCR5 ligand source among immune subtypes",
          x = "Ligand",
          y = "Immune subtype",
          size = "Positive fraction",
          color = "Mean expression"
        )
      
      save_plot(
        p_source_bubble_subtype,
        "CCR5_ligand_source_bubble_sub_cell_type.pdf",
        width = 8,
        height = 10
      )
    }
  }
}


if (RUN$ligand_source && !is.null(ligand_source_long)) {
  
  ligand_source_sample <- ligand_source_long %>%
    group_by(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      subsets,
      ligand
    ) %>%
    summarise(
      n_source_cells = n(),
      ligand_positive_fraction = mean(ligand_positive, na.rm = TRUE),
      ligand_mean_expr = mean(expr, na.rm = TRUE),
      ligand_sum_expr = sum(expr, na.rm = TRUE),
      .groups = "drop"
    )
  
  write_table(
    ligand_source_sample,
    "CCR5_ligand_source_sample_level_long.csv"
  )
  
  ligand_source_sample_wide <- ligand_source_sample %>%
    mutate(
      feature = paste(subsets, ligand, "mean_expr", sep = "__")
    ) %>%
    select(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      feature,
      ligand_mean_expr
    ) %>%
    pivot_wider(
      names_from = feature,
      values_from = ligand_mean_expr,
      values_fill = 0
    )
  
  write_table(
    ligand_source_sample_wide,
    "CCR5_ligand_source_sample_level_wide_mean_expr.csv"
  )
  
  ligand_overall_sample <- ligand_source_long %>%
    group_by(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      ligand
    ) %>%
    summarise(
      n_immune_cells = n(),
      positive_fraction = mean(ligand_positive, na.rm = TRUE),
      mean_expr = mean(expr, na.rm = TRUE),
      sum_expr = sum(expr, na.rm = TRUE),
      .groups = "drop"
    )
  
  write_table(
    ligand_overall_sample,
    "CCR5_ligand_overall_sample_level_long.csv"
  )
  
  ligand_overall_sample_wide <- ligand_overall_sample %>%
    select(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      ligand,
      mean_expr,
      positive_fraction
    ) %>%
    pivot_wider(
      names_from = ligand,
      values_from = c(mean_expr, positive_fraction),
      names_sep = "__",
      values_fill = 0
    )
  
  write_table(
    ligand_overall_sample_wide,
    "CCR5_ligand_overall_sample_level_wide.csv"
  )
}


cd8_sample_ccr5 <- CD8@meta.data %>%
  group_by(
    sampleID = .data[[CONFIG$sample_col]],
    patient_id = .data[[CONFIG$patient_col]],
    dataset = .data[[CONFIG$dataset_col]],
    response,
    response_binary
  ) %>%
  summarise(
    n_cd8_cells = n(),
    CCR5_positive_cells = sum(CCR5_status == "CCR5_positive", na.rm = TRUE),
    CCR5_positive_fraction = mean(CCR5_status == "CCR5_positive", na.rm = TRUE),
    CCR5_mean_expr = mean(CCR5_norm_expr, na.rm = TRUE),
    TCF7_positive_fraction = mean(TCF7_status == "TCF7_positive", na.rm = TRUE),
    TCF7_mean_expr = mean(TCF7_norm_expr, na.rm = TRUE),
    .groups = "drop"
  )

write_table(
  cd8_sample_ccr5,
  "CD8_sample_level_CCR5_TCF7_metrics.csv"
)

ligand_cd8_joined <- NULL

if (RUN$ligand_source && !is.null(ligand_source_sample)) {
  
  ligand_source_features <- ligand_source_sample %>%
    mutate(
      feature = paste(subsets, ligand, sep = "__")
    ) %>%
    select(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      feature,
      ligand_mean_expr,
      ligand_positive_fraction,
      n_source_cells
    ) %>%
    pivot_wider(
      names_from = feature,
      values_from = c(ligand_mean_expr, ligand_positive_fraction, n_source_cells),
      values_fill = 0
    )
  
  ligand_cd8_joined <- cd8_sample_ccr5 %>%
    left_join(
      ligand_source_features,
      by = c(
        "sampleID",
        "patient_id",
        "dataset",
        "response",
        "response_binary"
      )
    )
  
  write_table(
    ligand_cd8_joined,
    "CCR5_CD8_metrics_joined_with_ligand_source_features.csv"
  )
  
  ligand_feature_cols <- colnames(ligand_cd8_joined)[
    str_detect(colnames(ligand_cd8_joined), "^ligand_mean_expr__")
  ]
  
  ligand_ccr5_cor <- map_dfr(ligand_feature_cols, function(fc) {
    
    x <- ligand_cd8_joined[[fc]]
    y <- ligand_cd8_joined$CCR5_positive_fraction
    
    if (sum(!is.na(x) & !is.na(y)) < 4 || sd(x, na.rm = TRUE) == 0) {
      return(tibble(
        feature = fc,
        rho = NA_real_,
        p_value = NA_real_,
        n = sum(!is.na(x) & !is.na(y))
      ))
    }
    
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    
    tibble(
      feature = fc,
      rho = unname(ct$estimate),
      p_value = ct$p.value,
      n = sum(!is.na(x) & !is.na(y))
    )
  }) %>%
    mutate(FDR = p.adjust(p_value, method = "BH")) %>%
    arrange(p_value)
  
  write_table(
    ligand_ccr5_cor,
    "CCR5_CD8_fraction_correlation_with_ligand_source_features.csv"
  )
  
  if (nrow(ligand_ccr5_cor) > 0) {
    p_ligand_ccr5_cor <- ligand_ccr5_cor %>%
      filter(!is.na(rho)) %>%
      slice_min(order_by = p_value, n = 20) %>%
      mutate(feature_short = str_replace(feature, "^ligand_mean_expr__", "")) %>%
      ggplot(
        aes(
          x = rho,
          y = fct_reorder(feature_short, rho),
          fill = rho > 0
        )
      ) +
      geom_col() +
      scale_fill_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8")) +
      theme_bw() +
      labs(
        title = "Ligand source features correlated with CCR5+ CD8 fraction",
        x = "Spearman rho",
        y = NULL,
        fill = "Positive"
      ) +
      theme(legend.position = "none")
    
    save_plot(
      p_ligand_ccr5_cor,
      "Ligand_source_correlation_with_CCR5_positive_CD8_fraction.pdf",
      width = 8,
      height = 7
    )
  }
}


ligand_source_response_stats <- NULL

if (RUN$ligand_source && !is.null(ligand_source_sample)) {
  
  ligand_source_response_stats <- ligand_source_sample %>%
    group_by(subsets, ligand) %>%
    summarise(
      n_R = sum(response == "R"),
      n_NR = sum(response == "NR"),
      mean_expr_R = mean(ligand_mean_expr[response == "R"], na.rm = TRUE),
      mean_expr_NR = mean(ligand_mean_expr[response == "NR"], na.rm = TRUE),
      delta_mean_expr_R_minus_NR = mean_expr_R - mean_expr_NR,
      positive_fraction_R = mean(ligand_positive_fraction[response == "R"], na.rm = TRUE),
      positive_fraction_NR = mean(ligand_positive_fraction[response == "NR"], na.rm = TRUE),
      delta_positive_fraction_R_minus_NR = positive_fraction_R - positive_fraction_NR,
      p_value_mean_expr = safe_stat_p(
        safe_wilcox(
          ligand_mean_expr[response == "R"],
          ligand_mean_expr[response == "NR"]
        )
      ),
      p_value_positive_fraction = safe_stat_p(
        safe_wilcox(
          ligand_positive_fraction[response == "R"],
          ligand_positive_fraction[response == "NR"]
        )
      ),
      .groups = "drop"
    ) %>%
    mutate(
      FDR_mean_expr = p.adjust(p_value_mean_expr, method = "BH"),
      FDR_positive_fraction = p.adjust(p_value_positive_fraction, method = "BH")
    ) %>%
    arrange(p_value_mean_expr)
  
  write_table(
    ligand_source_response_stats,
    "CCR5_ligand_source_R_vs_NR_statistics.csv"
  )
  
  p_ligand_source_response <- ligand_source_response_stats %>%
    mutate(
      feature = paste(subsets, ligand, sep = " / "),
      neg_log10_p = -log10(p_value_mean_expr + 1e-300)
    ) %>%
    ggplot(
      aes(
        x = delta_mean_expr_R_minus_NR,
        y = neg_log10_p,
        color = FDR_mean_expr < 0.05
      )
    ) +
    geom_point(size = 3, alpha = 0.8) +
    geom_text_repel(
      data = . %>% filter(p_value_mean_expr < 0.1),
      aes(label = feature),
      size = 3,
      max.overlaps = 20
    ) +
    scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey60")) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    theme_classic() +
    labs(
      title = "CCR5 ligand source difference: R vs NR",
      x = "Δ mean expression, R - NR",
      y = "-log10(P value)",
      color = "FDR < 0.05"
    )
  
  save_plot(
    p_ligand_source_response,
    "CCR5_ligand_source_R_vs_NR_volcano.pdf",
    width = 8,
    height = 6
  )
  
  top_ligand_source_features <- ligand_source_response_stats %>%
    slice_min(order_by = p_value_mean_expr, n = min(12, n())) %>%
    mutate(feature = paste(subsets, ligand, sep = "__")) %>%
    pull(feature)
  
  ligand_source_sample_plot_df <- ligand_source_sample %>%
    mutate(feature = paste(subsets, ligand, sep = "__")) %>%
    filter(feature %in% top_ligand_source_features)
  
  if (nrow(ligand_source_sample_plot_df) > 0) {
    
    p_top_ligand_source_violin <- ggplot(
      ligand_source_sample_plot_df,
      aes(x = response, y = ligand_mean_expr, fill = response)
    ) +
      geom_violin(trim = FALSE, alpha = 0.7) +
      geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA) +
      geom_jitter(width = 0.1, alpha = 0.6, size = 1.5) +
      facet_wrap(~feature, scales = "free_y") +
      scale_fill_manual(values = c("R" = "#E41A1C", "NR" = "#377EB8")) +
      theme_bw() +
      labs(
        title = "Top differential CCR5 ligand-source features",
        x = "Response",
        y = "Sample-level mean expression"
      ) +
      theme(legend.position = "none")
    
    save_plot(
      p_top_ligand_source_violin,
      "Top_CCR5_ligand_source_features_R_vs_NR_violin.pdf",
      width = 12,
      height = 8
    )
  }
}

immune_abundance_sample <- NULL
myeloid_abundance_sample <- NULL
analysis_sample_table <- NULL

if (!is.null(NSCLC_243013)) {
  
  immune_abundance_sample <- NSCLC_243013@meta.data %>%
    group_by(
      sampleID = .data[[CONFIG$sample_col]],
      patient_id = .data[[CONFIG$patient_col]],
      dataset = .data[[CONFIG$dataset_col]],
      response,
      response_binary,
      subsets
    ) %>%
    summarise(n_cells = n(), .groups = "drop") %>%
    group_by(sampleID) %>%
    mutate(
      total_immune_cells = sum(n_cells),
      fraction = n_cells / total_immune_cells
    ) %>%
    ungroup()
  
  write_table(
    immune_abundance_sample,
    "immune_major_subset_abundance_sample_level_long.csv"
  )
  
  immune_abundance_wide <- immune_abundance_sample %>%
    select(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      subsets,
      fraction
    ) %>%
    mutate(subsets_clean = make.names(subsets)) %>%
    select(-subsets) %>%
    pivot_wider(
      names_from = subsets_clean,
      values_from = fraction,
      names_prefix = "frac_",
      values_fill = 0
    )
  
} else {
  immune_abundance_wide <- NULL
}

if (!is.null(MYELOID)) {
  
  # 如果 myeloid 对象有更细的 sub_cell_type，则计算 myeloid subset fraction
  myeloid_abundance_sample <- MYELOID@meta.data %>%
    group_by(
      sampleID = .data[[CONFIG$sample_col]],
      patient_id = .data[[CONFIG$patient_col]],
      dataset = .data[[CONFIG$dataset_col]],
      response,
      response_binary,
      sub_cell_type = .data[[CONFIG$cd8_subset_col]]
    ) %>%
    summarise(n_cells = n(), .groups = "drop") %>%
    group_by(sampleID) %>%
    mutate(
      total_myeloid_cells = sum(n_cells),
      fraction_within_myeloid = n_cells / total_myeloid_cells
    ) %>%
    ungroup()
  
  write_table(
    myeloid_abundance_sample,
    "myeloid_subtype_abundance_sample_level_long.csv"
  )
  
  myeloid_abundance_wide <- myeloid_abundance_sample %>%
    mutate(sub_cell_type_clean = make.names(sub_cell_type)) %>%
    select(
      sampleID,
      patient_id,
      dataset,
      response,
      response_binary,
      sub_cell_type_clean,
      fraction_within_myeloid
    ) %>%
    pivot_wider(
      names_from = sub_cell_type_clean,
      values_from = fraction_within_myeloid,
      names_prefix = "myeloid_frac_",
      values_fill = 0
    )
  
} else {
  myeloid_abundance_wide <- NULL
}

analysis_sample_table <- cd8_sample_ccr5

if (!is.null(ligand_overall_sample_wide)) {
  analysis_sample_table <- analysis_sample_table %>%
    left_join(
      ligand_overall_sample_wide,
      by = c(
        "sampleID",
        "patient_id",
        "dataset",
        "response",
        "response_binary"
      )
    )
}

if (!is.null(ligand_source_sample_wide)) {
  analysis_sample_table <- analysis_sample_table %>%
    left_join(
      ligand_source_sample_wide,
      by = c(
        "sampleID",
        "patient_id",
        "dataset",
        "response",
        "response_binary"
      )
    )
}

if (!is.null(immune_abundance_wide)) {
  analysis_sample_table <- analysis_sample_table %>%
    left_join(
      immune_abundance_wide,
      by = c(
        "sampleID",
        "patient_id",
        "dataset",
        "response",
        "response_binary"
      )
    )
}

if (!is.null(myeloid_abundance_wide)) {
  analysis_sample_table <- analysis_sample_table %>%
    left_join(
      myeloid_abundance_wide,
      by = c(
        "sampleID",
        "patient_id",
        "dataset",
        "response",
        "response_binary"
      )
    )
}

if (exists("module_sample_response")) {
  module_cols_for_join <- colnames(module_sample_response)[
    colnames(module_sample_response) %in% names(gene_sets)
  ]
  
  analysis_sample_table <- analysis_sample_table %>%
    left_join(
      module_sample_response %>%
        select(
          sampleID,
          patient_id,
          dataset = any_of("dataset"),
          response,
          response_binary,
          any_of(module_cols_for_join)
        ) %>%
        distinct(),
      by = intersect(
        c("sampleID", "patient_id", "dataset", "response", "response_binary"),
        colnames(module_sample_response)
      )
    )
}

num_cols <- names(analysis_sample_table)[sapply(analysis_sample_table, is.numeric)]
analysis_sample_table[num_cols] <- lapply(
  analysis_sample_table[num_cols],
  function(x) {
    x[is.na(x)] <- 0
    x
  }
)

write_table(
  analysis_sample_table,
  "analysis_sample_table_for_adjusted_models.csv"
)


run_univariable_logistic <- function(data, feature, outcome = "response_binary") {
  
  df <- data %>%
    select(all_of(c(outcome, feature))) %>%
    filter(!is.na(.data[[outcome]]), !is.na(.data[[feature]]))
  
  if (nrow(df) < 6 || length(unique(df[[outcome]])) < 2 || sd(df[[feature]], na.rm = TRUE) == 0) {
    return(tibble(
      feature = feature,
      model = "univariable",
      estimate = NA_real_,
      std.error = NA_real_,
      statistic = NA_real_,
      p.value = NA_real_,
      OR = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      n = nrow(df)
    ))
  }
  
  fit <- tryCatch({
    glm(
      as.formula(paste0(outcome, " ~ scale(", feature, ")")),
      data = df,
      family = binomial()
    )
  }, error = function(e) NULL)
  
  if (is.null(fit)) {
    return(tibble(
      feature = feature,
      model = "univariable",
      estimate = NA_real_,
      std.error = NA_real_,
      statistic = NA_real_,
      p.value = NA_real_,
      OR = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      n = nrow(df)
    ))
  }
  
  td <- broom::tidy(fit, conf.int = TRUE, exponentiate = FALSE)
  
  row <- td %>%
    filter(term != "(Intercept)") %>%
    slice(1)
  
  tibble(
    feature = feature,
    model = "univariable",
    estimate = row$estimate,
    std.error = row$std.error,
    statistic = row$statistic,
    p.value = row$p.value,
    OR = exp(row$estimate),
    CI_low = exp(row$conf.low),
    CI_high = exp(row$conf.high),
    n = nrow(df)
  )
}

run_adjusted_logistic <- function(data, feature, baseline_vars, outcome = "response_binary") {
  
  vars_use <- c(outcome, feature, baseline_vars)
  vars_use <- vars_use[vars_use %in% colnames(data)]
  
  df <- data %>%
    select(all_of(vars_use)) %>%
    filter(!is.na(.data[[outcome]]), !is.na(.data[[feature]]))
  
  if (nrow(df) < 8 || length(unique(df[[outcome]])) < 2 || sd(df[[feature]], na.rm = TRUE) == 0) {
    return(tibble(
      feature = feature,
      model = "adjusted",
      estimate = NA_real_,
      std.error = NA_real_,
      statistic = NA_real_,
      p.value = NA_real_,
      OR = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      n = nrow(df),
      covariates = paste(baseline_vars, collapse = "+")
    ))
  }
  
  baseline_use <- baseline_vars[baseline_vars %in% colnames(df)]
  baseline_use <- baseline_use[sapply(df[baseline_use], function(x) length(unique(x[!is.na(x)])) > 1)]
  
  rhs <- paste(
    c(paste0("scale(", feature, ")"), baseline_use),
    collapse = " + "
  )
  
  fm <- as.formula(paste0(outcome, " ~ ", rhs))
  
  fit <- tryCatch({
    glm(fm, data = df, family = binomial())
  }, error = function(e) {
    warning("Adjusted logistic failed for ", feature, ": ", e$message)
    NULL
  })
  
  if (is.null(fit)) {
    return(tibble(
      feature = feature,
      model = "adjusted",
      estimate = NA_real_,
      std.error = NA_real_,
      statistic = NA_real_,
      p.value = NA_real_,
      OR = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      n = nrow(df),
      covariates = paste(baseline_use, collapse = "+")
    ))
  }
  
  td <- broom::tidy(fit, conf.int = TRUE, exponentiate = FALSE)
  
  row <- td %>%
    filter(str_detect(term, paste0("scale\\(", feature, "\\)"))) %>%
    slice(1)
  
  if (nrow(row) == 0) {
    return(tibble(
      feature = feature,
      model = "adjusted",
      estimate = NA_real_,
      std.error = NA_real_,
      statistic = NA_real_,
      p.value = NA_real_,
      OR = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      n = nrow(df),
      covariates = paste(baseline_use, collapse = "+")
    ))
  }
  
  tibble(
    feature = feature,
    model = "adjusted",
    estimate = row$estimate,
    std.error = row$std.error,
    statistic = row$statistic,
    p.value = row$p.value,
    OR = exp(row$estimate),
    CI_low = exp(row$conf.low),
    CI_high = exp(row$conf.high),
    n = nrow(df),
    covariates = paste(baseline_use, collapse = "+")
  )
}

if (!is.null(analysis_sample_table) && nrow(analysis_sample_table) >= 6) {
  
  # baseline vars
  baseline_vars <- c()
  
  if ("n_cd8_cells" %in% colnames(analysis_sample_table)) {
    analysis_sample_table$n_cd8_cells_scaled <- as.numeric(scale(log1p(analysis_sample_table$n_cd8_cells)))
    baseline_vars <- c(baseline_vars, "n_cd8_cells_scaled")
  }

  if (
    "dataset" %in% colnames(analysis_sample_table) &&
    length(unique(analysis_sample_table$dataset)) > 1
  ) {
    analysis_sample_table$dataset <- factor(analysis_sample_table$dataset)
    baseline_vars <- c(baseline_vars, "dataset")
  }
  
  possible_abundance_covars <- c(
    "frac_Macrophage",
    "frac_Dendritic.cell",
    "frac_Neutrophil",
    "frac_CD4..T.cell",
    "frac_CD8..T.cell",
    "frac_T.cell"
  )
  
  baseline_vars <- c(
    baseline_vars,
    intersect(possible_abundance_covars, colnames(analysis_sample_table))
  )
  
  baseline_vars <- unique(baseline_vars)
  
  writeLines(
    paste("baseline_vars:", paste(baseline_vars, collapse = ", ")),
    con = "revision_outputs/logs/baseline_vars_for_adjusted_models.txt"
  )
  
  candidate_features <- c(
    "CCR5_positive_fraction",
    "CCR5_mean_expr",
    "TCF7_positive_fraction",
    "TCF7_mean_expr",
    grep("^mean_expr__", colnames(analysis_sample_table), value = TRUE),
    grep("^positive_fraction__", colnames(analysis_sample_table), value = TRUE),
    grep("__mean_expr$", colnames(analysis_sample_table), value = TRUE),
    names(gene_sets)[names(gene_sets) %in% colnames(analysis_sample_table)]
  )
  
  candidate_features <- unique(candidate_features)
  candidate_features <- candidate_features[
    candidate_features %in% colnames(analysis_sample_table)
  ]
  
  candidate_features <- candidate_features[
    sapply(analysis_sample_table[candidate_features], is.numeric)
  ]
  
  candidate_features <- candidate_features[
    sapply(analysis_sample_table[candidate_features], function(x) sd(x, na.rm = TRUE) > 0)
  ]
  
  univariable_results <- map_dfr(
    candidate_features,
    ~run_univariable_logistic(analysis_sample_table, .x)
  ) %>%
    mutate(FDR = p.adjust(p.value, method = "BH"))
  
  adjusted_results <- map_dfr(
    candidate_features,
    ~run_adjusted_logistic(
      analysis_sample_table,
      feature = .x,
      baseline_vars = baseline_vars
    )
  ) %>%
    mutate(FDR = p.adjust(p.value, method = "BH"))
  
  logistic_results_all <- bind_rows(
    univariable_results,
    adjusted_results
  ) %>%
    arrange(model, p.value)
  
  write_table(
    logistic_results_all,
    "logistic_regression_response_predictors_univariable_and_adjusted.csv"
  )
  
  
  forest_df <- logistic_results_all %>%
    filter(!is.na(OR), !is.na(CI_low), !is.na(CI_high)) %>%
    filter(model == "adjusted") %>%
    slice_min(order_by = p.value, n = min(20, n())) %>%
    mutate(
      feature_short = feature %>%
        str_replace("^mean_expr__", "mean ") %>%
        str_replace("^positive_fraction__", "posfrac ") %>%
        str_replace_all("__", " / "),
      feature_short = str_trunc(feature_short, 55),
      feature_short = fct_reorder(feature_short, OR)
    )
  
  if (nrow(forest_df) > 0) {
    
    p_forest <- ggplot(
      forest_df,
      aes(x = OR, y = feature_short)
    ) +
      geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
      geom_errorbarh(
        aes(xmin = CI_low, xmax = CI_high),
        height = 0.2,
        color = "grey30"
      ) +
      geom_point(aes(color = p.value < 0.05), size = 3) +
      scale_x_log10() +
      scale_color_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey50")) +
      theme_bw() +
      labs(
        title = "Adjusted logistic regression predictors of response",
        subtitle = paste0("Covariates: ", paste(baseline_vars, collapse = ", ")),
        x = "Odds ratio per 1 SD increase",
        y = NULL,
        color = "P < 0.05"
      ) +
      theme(legend.position = "right")
    
    save_plot(
      p_forest,
      "Adjusted_logistic_regression_response_predictors_forestplot.pdf",
      width = 8,
      height = 7
    )
  }
  
  # CCR5-specific mini forest
  ccr5_forest_df <- logistic_results_all %>%
    filter(feature %in% c("CCR5_positive_fraction", "CCR5_mean_expr")) %>%
    filter(!is.na(OR)) %>%
    mutate(
      feature_short = case_when(
        feature == "CCR5_positive_fraction" ~ "CCR5+ CD8 fraction",
        feature == "CCR5_mean_expr" ~ "CCR5 mean expression",
        TRUE ~ feature
      ),
      model = factor(model, levels = c("univariable", "adjusted"))
    )
  
  if (nrow(ccr5_forest_df) > 0) {
    
    p_ccr5_forest <- ggplot(
      ccr5_forest_df,
      aes(x = OR, y = feature_short, color = model)
    ) +
      geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
      geom_errorbarh(
        aes(xmin = CI_low, xmax = CI_high),
        height = 0.2,
        position = position_dodge(width = 0.5)
      ) +
      geom_point(
        size = 3,
        position = position_dodge(width = 0.5)
      ) +
      scale_x_log10() +
      theme_bw() +
      labs(
        title = "CCR5 metrics and pathological response",
        x = "Odds ratio per 1 SD increase",
        y = NULL,
        color = "Model"
      )
    
    save_plot(
      p_ccr5_forest,
      "CCR5_metrics_logistic_regression_forestplot.pdf",
      width = 6,
      height = 4
    )
  }
}



if (RUN$ligand_source && !is.null(ligand_source_sample)) {
  
  ligand_heatmap_df <- ligand_source_sample %>%
    mutate(feature = paste(subsets, ligand, sep = "__")) %>%
    group_by(sampleID, response, feature) %>%
    summarise(value = mean(ligand_mean_expr, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from = feature,
      values_from = value,
      values_fill = 0
    )
  
  ligand_heatmap_mat <- ligand_heatmap_df %>%
    select(-sampleID, -response) %>%
    as.data.frame()
  
  rownames(ligand_heatmap_mat) <- ligand_heatmap_df$sampleID
  
  if (nrow(ligand_heatmap_mat) > 1 && ncol(ligand_heatmap_mat) > 1) {
    
    mat <- as.matrix(ligand_heatmap_mat)
    mat_z <- scale(mat)
    mat_z[is.na(mat_z)] <- 0
    
    ann_col <- data.frame(
      response = ligand_heatmap_df$response
    )
    rownames(ann_col) <- ligand_heatmap_df$sampleID
    
    pdf(
      "revision_outputs/figures/CCR5_ligand_source_sample_level_heatmap.pdf",
      width = 10,
      height = 6
    )
    pheatmap::pheatmap(
      t(mat_z),
      annotation_col = ann_col,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
      fontsize_row = 7,
      main = "CCR5 ligand source features across samples"
    )
    dev.off()
  }
  
  # major subset average heatmap
  ligand_subset_heatmap <- ligand_source_summary %>%
    select(subsets, ligand, mean_expr) %>%
    pivot_wider(
      names_from = ligand,
      values_from = mean_expr,
      values_fill = 0
    ) %>%
    column_to_rownames("subsets")
  
  if (nrow(ligand_subset_heatmap) > 1 && ncol(ligand_subset_heatmap) > 1) {
    
    mat2 <- as.matrix(ligand_subset_heatmap)
    mat2_z <- t(scale(t(mat2)))
    mat2_z[is.na(mat2_z)] <- 0
    
    pdf(
      "revision_outputs/figures/CCR5_ligand_major_subset_average_heatmap.pdf",
      width = 5,
      height = 5
    )
    pheatmap::pheatmap(
      mat2_z,
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
      main = "CCR5 ligand mean expression by immune subset"
    )
    dev.off()
  }
}


receptor_by_cohort <- NULL

if (exists("gene_positivity") && !is.null(gene_positivity)) {
  
  receptor_by_cohort <- gene_positivity %>%
    left_join(
      CD8@meta.data %>%
        group_by(
          sampleID = .data[[CONFIG$sample_col]]
        ) %>%
        summarise(
          dataset = first(.data[[CONFIG$dataset_col]]),
          sample_timing = first(.data[[CONFIG$timing_col]]),
          response = first(response),
          .groups = "drop"
        ),
      by = setNames("sampleID", group_var)
    )
  
  write_table(
    receptor_by_cohort,
    "receptor_by_cohort_sample_level.csv"
  )
  
  receptor_by_cohort_summary <- receptor_by_cohort %>%
    group_by(dataset, sample_timing, response, gene) %>%
    summarise(
      n_samples = n(),
      mean_positive_rate = mean(positive_rate, na.rm = TRUE),
      median_positive_rate = median(positive_rate, na.rm = TRUE),
      mean_expr = mean(mean_expr, na.rm = TRUE),
      .groups = "drop"
    )
  
  write_table(
    receptor_by_cohort_summary,
    "receptor_by_cohort_summary.csv"
  )
  
  p_receptor_by_cohort <- receptor_by_cohort_summary %>%
    ggplot(
      aes(
        x = gene,
        y = mean_positive_rate,
        fill = response
      )
    ) +
    geom_col(position = position_dodge(width = 0.8)) +
    facet_grid(dataset ~ sample_timing, scales = "free_x", space = "free_x") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    labs(
      title = "Chemokine receptor positive rate by cohort/timing",
      x = "Receptor",
      y = "Mean positive rate",
      fill = "Response"
    )
  
  save_plot(
    p_receptor_by_cohort,
    "Chemokine_receptor_positive_rate_by_cohort_timing.pdf",
    width = 12,
    height = 6
  )
}

saveRDS(
  list(
    CD8 = CD8,
    NSCLC_243013 = NSCLC_243013,
    MYELOID = MYELOID,
    ligand_source_long = ligand_source_long,
    ligand_source_summary = ligand_source_summary,
    ligand_source_sample = ligand_source_sample,
    cd8_sample_ccr5 = cd8_sample_ccr5,
    analysis_sample_table = analysis_sample_table,
    receptor_by_cohort = receptor_by_cohort
  ),
  "revision_outputs/rds/merged_pipeline_part3_objects.rds"
)



pseudobulk_dir <- "revision_outputs/pseudobulk"
dir.create(pseudobulk_dir, recursive = TRUE, showWarnings = FALSE)

pseudobulk_expression <- function(
    seu,
    group_cols,
    assay = CONFIG$assay,
    layer = CONFIG$counts_layer,
    min_cells = 10
) {
  
  mat <- get_assay_matrix(
    seu,
    assay = assay,
    layer = layer
  )
  
  meta <- seu@meta.data %>%
    rownames_to_column("cell") %>%
    select(cell, all_of(group_cols))
  
  meta$pb_group <- apply(meta[, group_cols, drop = FALSE], 1, paste, collapse = "__")
  
  group_sizes <- table(meta$pb_group)
  keep_groups <- names(group_sizes)[group_sizes >= min_cells]
  
  meta <- meta %>%
    filter(pb_group %in% keep_groups)
  
  if (nrow(meta) == 0) {
    warning("No pseudobulk groups retained.")
    return(NULL)
  }
  
  mat <- mat[, meta$cell, drop = FALSE]
  
  pb_mat <- Matrix::sparseMatrix(
    i = integer(0),
    j = integer(0),
    dims = c(nrow(mat), length(unique(meta$pb_group))),
    dimnames = list(rownames(mat), unique(meta$pb_group))
  )
  
  for (grp in unique(meta$pb_group)) {
    cells_use <- meta$cell[meta$pb_group == grp]
    if (length(cells_use) == 1) {
      pb_mat[, grp] <- mat[, cells_use]
    } else {
      pb_mat[, grp] <- Matrix::rowSums(mat[, cells_use, drop = FALSE])
    }
  }
  
  pb_meta <- meta %>%
    distinct(pb_group, across(all_of(group_cols))) %>%
    column_to_rownames("pb_group")
  
  pb_mat <- pb_mat[, rownames(pb_meta), drop = FALSE]
  
  list(
    counts = pb_mat,
    meta = pb_meta
  )
}

run_pseudobulk_limma <- function(
    pb,
    group_col,
    group1,
    group2,
    output_prefix,
    min_cpm = 1,
    min_samples = 2
) {
  
  if (is.null(pb)) return(NULL)
  
  counts <- pb$counts
  meta <- pb$meta
  
  keep <- meta[[group_col]] %in% c(group1, group2)
  counts <- counts[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  meta[[group_col]] <- factor(meta[[group_col]], levels = c(group2, group1))
  
  if (ncol(counts) < 4 || length(unique(meta[[group_col]])) < 2) {
    warning("Too few pseudobulk samples for: ", output_prefix)
    return(NULL)
  }
  
  if (!requireNamespace("edgeR", quietly = TRUE) ||
      !requireNamespace("limma", quietly = TRUE)) {
    warning("edgeR/limma not installed. Skip pseudobulk DEG: ", output_prefix)
    return(NULL)
  }
  
  dge <- edgeR::DGEList(counts = counts)
  keep_genes <- edgeR::filterByExpr(
    dge,
    group = meta[[group_col]],
    min.count = 5
  )
  dge <- dge[keep_genes, , keep.lib.sizes = FALSE]
  
  if (nrow(dge) < 10) {
    warning("Too few expressed genes for pseudobulk DEG: ", output_prefix)
    return(NULL)
  }
  
  dge <- edgeR::calcNormFactors(dge)
  
  design <- model.matrix(~0 + meta[[group_col]])
  colnames(design) <- levels(meta[[group_col]])
  
  v <- limma::voom(dge, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  
  contrast <- limma::makeContrasts(
    contrasts = paste0(group1, "-", group2),
    levels = design
  )
  
  fit2 <- limma::contrasts.fit(fit, contrast)
  fit2 <- limma::eBayes(fit2)
  
  res <- limma::topTable(
    fit2,
    number = Inf,
    sort.by = "P"
  ) %>%
    rownames_to_column("gene") %>%
    mutate(
      comparison = paste0(group1, "_vs_", group2),
      direction = case_when(
        logFC > 0 ~ paste0("up_in_", group1),
        logFC < 0 ~ paste0("up_in_", group2),
        TRUE ~ "none"
      )
    )
  
  write.csv(
    res,
    file.path(pseudobulk_dir, paste0(output_prefix, "_pseudobulk_limma_voom_DEG.csv")),
    row.names = FALSE
  )
  
  # Volcano
  p_volcano <- res %>%
    mutate(
      significance = case_when(
        adj.P.Val < 0.05 & logFC > 0.25 ~ paste0("Higher in ", group1),
        adj.P.Val < 0.05 & logFC < -0.25 ~ paste0("Higher in ", group2),
        TRUE ~ "Not significant"
      ),
      neg_log10_fdr = -log10(adj.P.Val + 1e-300)
    ) %>%
    ggplot(aes(x = logFC, y = neg_log10_fdr)) +
    geom_point(aes(color = significance), alpha = 0.7, size = 1.5) +
    geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_text_repel(
      data = . %>%
        filter(significance != "Not significant") %>%
        slice_min(order_by = adj.P.Val, n = 20),
      aes(label = gene),
      size = 3,
      max.overlaps = 30
    ) +
    theme_classic() +
    labs(
      title = paste0(output_prefix, ": pseudobulk DEG"),
      x = paste0("logFC, ", group1, " vs ", group2),
      y = "-log10(FDR)",
      color = NULL
    )
  
  save_plot(
    p_volcano,
    paste0(output_prefix, "_pseudobulk_DEG_volcano.pdf"),
    width = 8,
    height = 6
  )
  
  top_genes <- res %>%
    filter(adj.P.Val < 0.1) %>%
    slice_min(order_by = adj.P.Val, n = 40) %>%
    pull(gene)
  
  top_genes <- top_genes[top_genes %in% rownames(v$E)]
  
  if (length(top_genes) >= 2) {
    
    heat_mat <- v$E[top_genes, , drop = FALSE]
    heat_mat_z <- t(scale(t(heat_mat)))
    heat_mat_z[is.na(heat_mat_z)] <- 0
    
    ann_col <- meta %>%
      select(all_of(group_col)) %>%
      as.data.frame()
    
    rownames(ann_col) <- rownames(meta)
    
    pdf(
      file.path(
        "revision_outputs/figures",
        paste0(output_prefix, "_pseudobulk_top_DEG_heatmap.pdf")
      ),
      width = 8,
      height = 8
    )
    pheatmap::pheatmap(
      heat_mat_z,
      annotation_col = ann_col,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
      fontsize_row = 7,
      main = paste0(output_prefix, " pseudobulk top DEG")
    )
    dev.off()
  }
  
  return(
    list(
      result = res,
      voom = v,
      meta = meta
    )
  )
}

pseudobulk_ccr5_status <- NULL
pseudobulk_response <- NULL
pseudobulk_ccr5_status_deg <- NULL
pseudobulk_response_deg <- NULL

if (RUN$pseudobulk) {
  

  pseudobulk_ccr5_status <- pseudobulk_expression(
    CD8,
    group_cols = c(
      CONFIG$sample_col,
      CONFIG$patient_col,
      "response",
      "CCR5_status"
    ),
    assay = CONFIG$assay,
    layer = CONFIG$counts_layer,
    min_cells = 5
  )
  
  if (!is.null(pseudobulk_ccr5_status)) {
    colnames(pseudobulk_ccr5_status$meta) <- make.names(colnames(pseudobulk_ccr5_status$meta))
    names(pseudobulk_ccr5_status$meta)[
      names(pseudobulk_ccr5_status$meta) == make.names("CCR5_status")
    ] <- "CCR5_status"
    
    pseudobulk_ccr5_status_deg <- run_pseudobulk_limma(
      pb = pseudobulk_ccr5_status,
      group_col = "CCR5_status",
      group1 = "CCR5_positive",
      group2 = "CCR5_negative",
      output_prefix = "CCR5_positive_vs_negative_CD8"
    )
  }
  
  pseudobulk_response <- pseudobulk_expression(
    CD8,
    group_cols = c(
      CONFIG$sample_col,
      CONFIG$patient_col,
      "response"
    ),
    assay = CONFIG$assay,
    layer = CONFIG$counts_layer,
    min_cells = 10
  )
  
  if (!is.null(pseudobulk_response)) {
    colnames(pseudobulk_response$meta) <- make.names(colnames(pseudobulk_response$meta))
    names(pseudobulk_response$meta)[
      names(pseudobulk_response$meta) == make.names("response")
    ] <- "response"
    
    pseudobulk_response_deg <- run_pseudobulk_limma(
      pb = pseudobulk_response,
      group_col = "response",
      group1 = "R",
      group2 = "NR",
      output_prefix = "R_vs_NR_CD8"
    )
  }
  
  saveRDS(
    list(
      pseudobulk_ccr5_status = pseudobulk_ccr5_status,
      pseudobulk_response = pseudobulk_response,
      pseudobulk_ccr5_status_deg = pseudobulk_ccr5_status_deg,
      pseudobulk_response_deg = pseudobulk_response_deg
    ),
    "revision_outputs/rds/pseudobulk_results.rds"
  )
}


roc_results <- NULL

if (RUN$roc && exists("analysis_sample_table") && !is.null(analysis_sample_table)) {
  
  if (!requireNamespace("pROC", quietly = TRUE)) {
    warning("pROC not installed. Skip ROC analysis.")
  } else {
    
    roc_data <- analysis_sample_table %>%
      filter(!is.na(response_binary))
    
    roc_candidate_features <- c(
      "CCR5_positive_fraction",
      "CCR5_mean_expr",
      "TCF7_positive_fraction",
      "TCF7_mean_expr",
      names(gene_sets)[names(gene_sets) %in% colnames(roc_data)],
      grep("^mean_expr__", colnames(roc_data), value = TRUE),
      grep("^positive_fraction__", colnames(roc_data), value = TRUE),
      grep("__mean_expr$", colnames(roc_data), value = TRUE)
    )
    
    roc_candidate_features <- unique(roc_candidate_features)
    roc_candidate_features <- roc_candidate_features[
      roc_candidate_features %in% colnames(roc_data)
    ]
    roc_candidate_features <- roc_candidate_features[
      sapply(roc_data[roc_candidate_features], is.numeric)
    ]
    roc_candidate_features <- roc_candidate_features[
      sapply(roc_data[roc_candidate_features], function(x) sd(x, na.rm = TRUE) > 0)
    ]
    
    roc_results <- map_dfr(roc_candidate_features, function(fc) {
      
      df <- roc_data %>%
        select(response_binary, value = all_of(fc)) %>%
        filter(!is.na(response_binary), !is.na(value))
      
      if (nrow(df) < 6 || length(unique(df$response_binary)) < 2) {
        return(tibble(
          feature = fc,
          auc = NA_real_,
          ci_low = NA_real_,
          ci_high = NA_real_,
          p_value = NA_real_,
          n = nrow(df)
        ))
      }
      
      roc_obj <- tryCatch({
        pROC::roc(
          response = df$response_binary,
          predictor = df$value,
          quiet = TRUE,
          direction = "auto"
        )
      }, error = function(e) NULL)
      
      if (is.null(roc_obj)) {
        return(tibble(
          feature = fc,
          auc = NA_real_,
          ci_low = NA_real_,
          ci_high = NA_real_,
          p_value = NA_real_,
          n = nrow(df)
        ))
      }
      
      ci <- tryCatch({
        as.numeric(pROC::ci.auc(roc_obj))
      }, error = function(e) c(NA_real_, NA_real_, NA_real_))
      
      test <- tryCatch({
        pROC::roc.test(roc_obj, auc = 0.5)
      }, error = function(e) NULL)
      
      tibble(
        feature = fc,
        auc = as.numeric(pROC::auc(roc_obj)),
        ci_low = ci[1],
        ci_high = ci[3],
        p_value = ifelse(is.null(test), NA_real_, test$p.value),
        n = nrow(df)
      )
    }) %>%
      mutate(FDR = p.adjust(p_value, method = "BH")) %>%
      arrange(desc(auc))
    
    write_table(
      roc_results,
      "ROC_AUC_response_prediction_features.csv"
    )
    
    p_auc_bar <- roc_results %>%
      filter(!is.na(auc)) %>%
      slice_max(order_by = auc, n = min(20, n())) %>%
      mutate(
        feature_short = feature %>%
          str_replace("^mean_expr__", "mean ") %>%
          str_replace("^positive_fraction__", "posfrac ") %>%
          str_replace_all("__", " / "),
        feature_short = str_trunc(feature_short, 55),
        feature_short = fct_reorder(feature_short, auc)
      ) %>%
      ggplot(aes(x = auc, y = feature_short, fill = auc >= 0.7)) +
      geom_col() +
      geom_vline(xintercept = 0.5, linetype = "dashed") +
      geom_vline(xintercept = 0.7, linetype = "dotted") +
      scale_fill_manual(values = c("TRUE" = "#E41A1C", "FALSE" = "grey60")) +
      theme_bw() +
      labs(
        title = "Top features for response prediction",
        x = "AUC",
        y = NULL,
        fill = "AUC ≥ 0.7"
      ) +
      theme(legend.position = "none")
    
    save_plot(
      p_auc_bar,
      "ROC_AUC_top_response_prediction_features.pdf",
      width = 8,
      height = 7
    )
    
    selected_roc_features <- roc_results %>%
      filter(!is.na(auc)) %>%
      slice_max(order_by = auc, n = min(6, n())) %>%
      pull(feature)
    
    roc_curve_df <- map_dfr(selected_roc_features, function(fc) {
      
      df <- roc_data %>%
        select(response_binary, value = all_of(fc)) %>%
        filter(!is.na(response_binary), !is.na(value))
      
      roc_obj <- tryCatch({
        pROC::roc(df$response_binary, df$value, quiet = TRUE, direction = "auto")
      }, error = function(e) NULL)
      
      if (is.null(roc_obj)) return(NULL)
      
      tibble(
        specificity = roc_obj$specificities,
        sensitivity = roc_obj$sensitivities,
        feature = paste0(fc, " AUC=", round(as.numeric(pROC::auc(roc_obj)), 3))
      )
    })
    
    if (!is.null(roc_curve_df) && nrow(roc_curve_df) > 0) {
      
      p_roc_curves <- ggplot(
        roc_curve_df,
        aes(x = 1 - specificity, y = sensitivity, color = feature)
      ) +
        geom_line(linewidth = 1) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
        theme_classic() +
        labs(
          title = "ROC curves for top response-predictive features",
          x = "False positive rate",
          y = "True positive rate",
          color = "Feature"
        )
      
      save_plot(
        p_roc_curves,
        "ROC_curves_top_response_prediction_features.pdf",
        width = 8,
        height = 6
      )
    }
  }
}
monocle_results <- NULL

if (RUN$monocle) {
  
  if (!requireNamespace("monocle", quietly = TRUE)) {
    warning("monocle (Monocle 2) not installed. Skip Monocle analysis.")
  } else {
    
    set.seed(CONFIG$seed)
    monocle_cells <- colnames(CD8)
    max_monocle_cells <- ifelse(
      is.null(CONFIG$max_monocle_cells),
      8000,
      CONFIG$max_monocle_cells
    )
    
    if (length(monocle_cells) > max_monocle_cells) {
      monocle_cells <- sample(monocle_cells, max_monocle_cells)
    }
    
    CD8_mono <- subset(CD8, cells = monocle_cells)
    expr_counts <- get_assay_matrix(
      CD8_mono,
      assay = CONFIG$assay,
      layer = CONFIG$counts_layer
    )
    
    cell_meta <- CD8_mono@meta.data
    gene_meta <- data.frame(
      gene_short_name = rownames(expr_counts),
      row.names = rownames(expr_counts)
    )
    
    pd <- new("AnnotatedDataFrame", data = cell_meta)
    fd <- new("AnnotatedDataFrame", data = gene_meta)
    
    cds <- monocle::newCellDataSet(
      expr_counts,
      phenoData = pd,
      featureData = fd,
      lowerDetectionLimit = 0.5,
      expressionFamily = monocle::negbinomial.size() 
    )
    
    cds <- monocle::estimateSizeFactors(cds)
    cds <- monocle::estimateDispersions(cds)
    
    ordering_genes <- VariableFeatures(CD8_mono)
    cds <- monocle::setOrderingFilter(cds, ordering_genes)
    cds <- monocle::reduceDimension(
      cds, 
      max_components = 2, 
      method = 'DDRTree'
    )
    
    cds <- monocle::orderCells(cds)
    root_cells <- colnames(CD8_mono)[
      CD8_mono$TCF7_status == "TCF7_positive" &
        CD8_mono$CCR5_status == "CCR5_negative"
    ]
    
    if (length(root_cells) < 10) {
      root_cells <- colnames(CD8_mono)[CD8_mono$TCF7_status == "TCF7_positive"]
    }
    
    if (length(root_cells) >= 10) {
      root_states <- table(monocle::pData(cds)[root_cells, "State"])
      best_root_state <- as.numeric(names(root_states)[which.max(root_states)])
      
      cds <- monocle::orderCells(cds, root_state = best_root_state)
    }
    
    saveRDS(cds, "revision_outputs/rds/CD8_monocle2_cds.rds")

    p_mono_ccr5 <- monocle::plot_cell_trajectory(
      cds, 
      color_by = "CCR5_status", 
      show_backbone = TRUE
    ) + labs(title = "Monocle2 trajectory colored by CCR5 status")
    
    save_plot(p_mono_ccr5, "Monocle2_CD8_trajectory_CCR5_status.pdf", width = 7, height = 6)
    
    p_mono_response <- monocle::plot_cell_trajectory(
      cds, 
      color_by = "response", 
      show_backbone = TRUE
    ) + labs(title = "Monocle2 trajectory colored by response")
    
    save_plot(p_mono_response, "Monocle2_CD8_trajectory_response.pdf", width = 7, height = 6)

    p_mono_pseudotime <- monocle::plot_cell_trajectory(
      cds, 
      color_by = "Pseudotime", 
      show_backbone = TRUE
    ) + labs(title = "Monocle2 pseudotime")
    
    save_plot(p_mono_pseudotime, "Monocle2_CD8_trajectory_pseudotime.pdf", width = 7, height = 6)

    pseudotime_df <- CD8_mono@meta.data %>%
      rownames_to_column("cell") %>%
      mutate(
        pseudotime = monocle::pData(cds)[cell, "Pseudotime"],
        monocle_state = monocle::pData(cds)[cell, "State"]
      )
    
    write_table(pseudotime_df, "Monocle2_CD8_cell_pseudotime_metadata.csv")

    key_pseudotime_features <- c(
      "CCR5_norm_expr",
      "TCF7_norm_expr",
      names(gene_sets)[names(gene_sets) %in% colnames(pseudotime_df)]
    )
    
    key_pseudotime_features <- key_pseudotime_features[
      key_pseudotime_features %in% colnames(pseudotime_df)
    ]
    
    pseudotime_long <- pseudotime_df %>%
      select(cell, response, CCR5_status, TCF7_status, pseudotime, all_of(key_pseudotime_features)) %>%
      pivot_longer(
        cols = all_of(key_pseudotime_features),
        names_to = "feature",
        values_to = "value"
      ) %>%
      filter(is.finite(pseudotime))
    
    if (nrow(pseudotime_long) > 0) {
      p_pseudotime_features <- ggplot(
        pseudotime_long, 
        aes(x = pseudotime, y = value, color = CCR5_status)
      ) +
        geom_point(alpha = 0.25, size = 0.5) +
        geom_smooth(method = "loess", se = TRUE, linewidth = 0.8) +
        facet_wrap(~feature, scales = "free_y") +
        theme_bw() +
        labs(
          title = "Key features along CD8 pseudotime (Monocle2)",
          x = "Pseudotime",
          y = "Feature value",
          color = "CCR5 status"
        )
      
      save_plot(p_pseudotime_features, "Monocle2_key_features_along_pseudotime.pdf", width = 12, height = 8)
    }
    
    mono_deg <- tryCatch({
      monocle::differentialGeneTest(
        cds[ordering_genes, ],
        fullModelFormulaStr = "~sm.ns(Pseudotime)",
        cores = 1
      )
    }, error = function(e) {
      warning("Monocle2 differentialGeneTest failed: ", e$message)
      NULL
    })
    
    if (!is.null(mono_deg)) {
      mono_deg_df <- mono_deg %>%
        rownames_to_column("gene") %>%
        arrange(qval) 
      
      write_table(mono_deg_df, "Monocle2_CD8_pseudotime_associated_genes.csv")
    }
    
    monocle_results <- list(
      cds = cds,
      pseudotime_df = pseudotime_df,
      graph_test = mono_deg
    )
  }
}

cellchat_results_A <- NULL

run_cellchat_basic <- function(seu, group.by, output_prefix) {
  
  if (!requireNamespace("CellChat", quietly = TRUE)) {
    warning("CellChat not installed. Skip: ", output_prefix)
    return(NULL)
  }
  
  message("Running CellChat: ", output_prefix)
  
  data.input <- get_assay_matrix(
    seu,
    assay = CONFIG$assay,
    layer = CONFIG$norm_layer
  )
  
  meta <- seu@meta.data
  meta$cell <- rownames(meta)
  
  if (!group.by %in% colnames(meta)) {
    warning("group.by column not found for CellChat: ", group.by)
    return(NULL)
  }
  
  cellchat <- tryCatch({
    CellChat::createCellChat(
      object = data.input,
      meta = meta,
      group.by = group.by
    )
  }, error = function(e) {
    warning("createCellChat failed: ", e$message)
    NULL
  })
  
  if (is.null(cellchat)) return(NULL)
  
  # Load human DB
  cellchat <- tryCatch({
    cellchat@DB <- CellChat::CellChatDB.human
    cellchat
  }, error = function(e) {
    warning("Assign CellChatDB.human failed: ", e$message)
    cellchat
  })
  
  cellchat <- tryCatch(CellChat::subsetData(cellchat), error = function(e) cellchat)
  cellchat <- tryCatch(CellChat::identifyOverExpressedGenes(cellchat), error = function(e) cellchat)
  cellchat <- tryCatch(CellChat::identifyOverExpressedInteractions(cellchat), error = function(e) cellchat)
  
  cellchat <- tryCatch({
    CellChat::computeCommunProb(cellchat, raw.use = FALSE)
  }, error = function(e) {
    warning("computeCommunProb failed: ", e$message)
    cellchat
  })
  
  cellchat <- tryCatch(CellChat::filterCommunication(cellchat, min.cells = 10), error = function(e) cellchat)
  cellchat <- tryCatch(CellChat::computeCommunProbPathway(cellchat), error = function(e) cellchat)
  cellchat <- tryCatch(CellChat::aggregateNet(cellchat), error = function(e) cellchat)
  
  comm_df <- tryCatch({
    CellChat::subsetCommunication(cellchat)
  }, error = function(e) {
    warning("subsetCommunication failed: ", e$message)
    NULL
  })
  
  if (!is.null(comm_df)) {
    
    write_table(
      comm_df,
      paste0(output_prefix, "_CellChat_all_communications.csv")
    )
    
    ccr5_comm <- comm_df %>%
      filter(
        str_detect(ligand, "CCL3|CCL4|CCL5") |
          str_detect(receptor, "CCR5") |
          str_detect(interaction_name, "CCR5")
      )
    
    write_table(
      ccr5_comm,
      paste0(output_prefix, "_CellChat_CCR5_axis_communications.csv")
    )
    
    if (nrow(ccr5_comm) > 0) {
      
      p_ccr5_comm <- ccr5_comm %>%
        mutate(
          pair = paste(ligand, receptor, sep = "-"),
          source_target = paste(source, target, sep = " → ")
        ) %>%
        ggplot(
          aes(
            x = pair,
            y = fct_reorder(source_target, prob),
            size = prob,
            color = prob
          )
        ) +
        geom_point(alpha = 0.85) +
        scale_color_viridis_c(option = "magma") +
        theme_bw() +
        labs(
          title = paste0(output_prefix, ": inferred CCR5-axis communications"),
          x = "Ligand-receptor pair",
          y = "Source → target",
          size = "Probability",
          color = "Probability"
        ) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      
      save_plot(
        p_ccr5_comm,
        paste0(output_prefix, "_CellChat_CCR5_axis_bubble.pdf"),
        width = 9,
        height = 7
      )
    }
  }
  
  saveRDS(
    cellchat,
    paste0("revision_outputs/rds/", output_prefix, "_CellChat_object.rds")
  )
  
  return(
    list(
      cellchat = cellchat,
      communications = comm_df
    )
  )
}

if (RUN$cellchat) {
  
  if (!is.null(NSCLC_243013)) {
  
    set.seed(CONFIG$seed)
    
    cellchat_cells <- colnames(NSCLC_243013)
    max_cellchat_cells <- ifelse(
      is.null(CONFIG$max_cellchat_cells),
      10000,
      CONFIG$max_cellchat_cells
    )
    
    if (length(cellchat_cells) > max_cellchat_cells) {
      cellchat_cells <- sample(cellchat_cells, max_cellchat_cells)
    }
    
    immune_cellchat_obj <- subset(NSCLC_243013, cells = cellchat_cells)
    
    if ("subsets" %in% colnames(immune_cellchat_obj@meta.data)) {
      
      cellchat_results_A <- run_cellchat_basic(
        seu = immune_cellchat_obj,
        group.by = "subsets",
        output_prefix = "StrategyA_immune_major_subset"
      )
    }
    
    if ("sub_cell_type" %in% colnames(immune_cellchat_obj@meta.data)) {
      
      cellchat_results_A_subtype <- run_cellchat_basic(
        seu = immune_cellchat_obj,
        group.by = "sub_cell_type",
        output_prefix = "StrategyA_immune_sub_cell_type"
      )
    }
  }
}

cellchat_results_B <- NULL

if (RUN$cellchat && !is.null(NSCLC_243013)) {
  
  if (!requireNamespace("CellChat", quietly = TRUE)) {
    warning("CellChat not installed. Skip strategy B.")
  } else {
    
    message("Preparing CCR5-focused CellChat strategy B...")
    
    immune_focus <- NSCLC_243013
    
    immune_focus <- ensure_metadata_columns(immune_focus, CONFIG)
    immune_focus <- standardize_response(immune_focus, CONFIG)
    
    if (!"subsets" %in% colnames(immune_focus@meta.data)) {
      immune_focus <- annotate_major_subsets(immune_focus, split_cd4_cd8 = TRUE)
    }
    
    # 添加 CCR5 表达与状态
    immune_focus_expr <- get_assay_matrix(
      immune_focus,
      assay = CONFIG$assay,
      layer = CONFIG$norm_layer
    )
    
    if ("CCR5" %in% rownames(immune_focus_expr)) {
      immune_focus$CCR5_norm_expr_focus <- as.numeric(
        immune_focus_expr["CCR5", colnames(immune_focus)]
      )
      immune_focus$CCR5_status_focus <- ifelse(
        immune_focus$CCR5_norm_expr_focus > CONFIG$primary_cutoff,
        "CCR5_positive",
        "CCR5_negative"
      )
    } else {
      immune_focus$CCR5_norm_expr_focus <- NA_real_
      immune_focus$CCR5_status_focus <- "CCR5_unknown"
    }
    
    immune_focus$cellchat_focus_group <- as.character(immune_focus$subsets)
    
    cd8_like <- immune_focus$subsets %in% c("CD8 T cell", "CD8_T_cell", "CD8", "T cell") |
      str_detect(tolower(immune_focus$sub_cell_type), "cd8")
    
    immune_focus$cellchat_focus_group[cd8_like & immune_focus$CCR5_status_focus == "CCR5_positive"] <-
      "CD8_CCR5_positive"
    
    immune_focus$cellchat_focus_group[cd8_like & immune_focus$CCR5_status_focus == "CCR5_negative"] <-
      "CD8_CCR5_negative"
    
    # 保留 ligand source 相关细胞和 CD8_CCR5 groups
    source_candidates <- c(
      "Macrophage",
      "Dendritic cell",
      "Dendritic.cell",
      "Monocyte",
      "Neutrophil",
      "NK cell",
      "CD4 T cell",
      "CD8_CCR5_positive",
      "CD8_CCR5_negative",
      "T cell"
    )
    
    keep_focus <- immune_focus$cellchat_focus_group %in% source_candidates |
      str_detect(
        immune_focus$cellchat_focus_group,
        "Macrophage|Dendritic|Mono|Neutrophil|NK|CD8_CCR5|CD4"
      )
    
    if (sum(keep_focus) < 100) {
      warning("Too few cells retained for CellChat strategy B. Skip.")
    } else {
      
      focus_cells <- colnames(immune_focus)[keep_focus]
      
      set.seed(CONFIG$seed)
      max_focus_cells <- ifelse(
        is.null(CONFIG$max_cellchat_cells),
        10000,
        CONFIG$max_cellchat_cells
      )
      
      if (length(focus_cells) > max_focus_cells) {
        focus_cells <- sample(focus_cells, max_focus_cells)
      }
      
      immune_focus_sub <- subset(immune_focus, cells = focus_cells)
      
      immune_focus_sub$cellchat_focus_group <- factor(
        immune_focus_sub$cellchat_focus_group
      )
      
      saveRDS(
        immune_focus_sub,
        "revision_outputs/rds/CellChat_strategyB_CCR5_focused_input_object.rds"
      )
      
      cellchat_results_B <- run_cellchat_basic(
        seu = immune_focus_sub,
        group.by = "cellchat_focus_group",
        output_prefix = "StrategyB_CCR5_focused"
      )

      if (!is.null(cellchat_results_B) && !is.null(cellchat_results_B$communications)) {
        
        ccr5_target_comm <- cellchat_results_B$communications %>%
          filter(
            target == "CD8_CCR5_positive" |
              str_detect(target, "CD8_CCR5_positive")
          ) %>%
          filter(
            str_detect(ligand, "CCL3|CCL4|CCL5") |
              str_detect(receptor, "CCR5") |
              str_detect(interaction_name, "CCR5")
          )
        
        write_table(
          ccr5_target_comm,
          "StrategyB_CCR5_focused_CellChat_ligand_to_CD8_CCR5_positive.csv"
        )
        
        if (nrow(ccr5_target_comm) > 0) {
          
          p_ccr5_target_comm <- ccr5_target_comm %>%
            mutate(
              pair = paste(ligand, receptor, sep = "-"),
              source_pair = paste(source, pair, sep = " / ")
            ) %>%
            ggplot(
              aes(
                x = prob,
                y = fct_reorder(source_pair, prob),
                color = ligand,
                size = prob
              )
            ) +
            geom_point(alpha = 0.85) +
            theme_bw() +
            labs(
              title = "CCR5 ligand communications toward CD8_CCR5_positive cells",
              x = "Communication probability",
              y = "Source / pair",
              color = "Ligand",
              size = "Probability"
            )
          
          save_plot(
            p_ccr5_target_comm,
            "StrategyB_CellChat_CCR5_ligand_to_CD8_CCR5_positive_bubble.pdf",
            width = 8,
            height = 6
          )
        }
      }
    }
  }
}



all_output_files <- tibble(
  file = list.files(
    "revision_outputs",
    recursive = TRUE,
    full.names = TRUE
  )
) %>%
  mutate(
    category = case_when(
      str_detect(file, "/figures/") ~ "figure",
      str_detect(file, "/tables/") ~ "table",
      str_detect(file, "/rds/") ~ "rds",
      str_detect(file, "/logs/") ~ "log",
      str_detect(file, "/pseudobulk/") ~ "pseudobulk",
      TRUE ~ "other"
    ),
    size_mb = file.info(file)$size / 1024^2,
    modified_time = file.info(file)$mtime
  ) %>%
  arrange(category, file)

write.csv(
  all_output_files,
  "revision_outputs/output_file_index.csv",
  row.names = FALSE
)



methods_text <- c(
  "CCR5-focused CD8 T-cell analysis methods",
  "",
  "Single-cell object processing",
  paste0(
    "Seurat objects were processed using assay '", CONFIG$assay,
    "'. Normalized expression values were obtained from layer/slot '",
    CONFIG$norm_layer, "', and raw counts from '", CONFIG$counts_layer, "'."
  ),
  "CD8 T cells were analyzed after metadata standardization and response harmonization into R and NR groups.",
  "",
  "CCR5 and TCF7 positivity",
  paste0(
    "CCR5-positive and TCF7-positive cells were defined using a normalized-expression cutoff of ",
    CONFIG$primary_cutoff,
    ", unless otherwise specified."
  ),
  "Sample-level positivity rates and mean expression values were calculated by aggregating single-cell measurements within each sample/patient.",
  "",
  "Differential expression",
  "Single-cell differential expression was performed using Seurat FindMarkers with the Wilcoxon rank-sum test.",
  "Pseudobulk differential expression was performed by summing raw counts within sample-level groups, followed by edgeR normalization, limma-voom transformation, linear modeling, and empirical Bayes moderation.",
  "",
  "Gene set scoring",
  "Cytotoxicity, exhaustion, stemness, effector-memory, terminal-exhaustion, and proliferation signatures were scored using Seurat AddModuleScore.",
  "Both cell-level and sample-level module scores were exported.",
  "",
  "Ligand-source analysis",
  "CCR5 ligand genes CCL3, CCL4, and CCL5 were quantified across immune major subsets and sub-cell types.",
  "For each sample, ligand mean expression, summed expression, and positive fractions were calculated for each ligand-source combination.",
  "",
  "Adjusted response modeling",
  "Logistic regression models were used to evaluate associations between CCR5 metrics, ligand-source features, module scores, and pathological response.",
  "Adjusted models included available baseline covariates such as CD8 cell number, dataset, and immune/myeloid abundance features.",
  "",
  "Trajectory and communication analysis",
  "When enabled and available, Monocle3 was used for CD8 T-cell trajectory inference, with root cells preferentially selected from TCF7-positive CCR5-negative cells.",
  "When enabled, CellChat was used to infer ligand-receptor communication, with specific extraction of the CCL3/CCL4/CCL5-CCR5 axis.",
  "",
  "Software session information was saved to revision_outputs/sessionInfo.txt."
)

writeLines(
  methods_text,
  con = "revision_outputs/CCR5_CD8_analysis_methods_text.txt"
)


final_objects <- list(
  CONFIG = CONFIG,
  RUN = RUN,
  CD8 = CD8,
  NSCLC_243013 = if (exists("NSCLC_243013")) NSCLC_243013 else NULL,
  MYELOID = if (exists("MYELOID")) MYELOID else NULL,
  ccr5_diff_genes = if (exists("ccr5_diff_genes")) ccr5_diff_genes else NULL,
  sig_genes = if (exists("sig_genes")) sig_genes else NULL,
  go_bp_up = if (exists("go_bp_up")) go_bp_up else NULL,
  go_bp_down = if (exists("go_bp_down")) go_bp_down else NULL,
  kegg_up = if (exists("kegg_up")) kegg_up else NULL,
  kegg_down = if (exists("kegg_down")) kegg_down else NULL,
  module_sample = if (exists("module_sample")) module_sample else NULL,
  module_sample_response = if (exists("module_sample_response")) module_sample_response else NULL,
  composition_sample = if (exists("composition_sample")) composition_sample else NULL,
  ligand_source_long = if (exists("ligand_source_long")) ligand_source_long else NULL,
  ligand_source_summary = if (exists("ligand_source_summary")) ligand_source_summary else NULL,
  ligand_source_sample = if (exists("ligand_source_sample")) ligand_source_sample else NULL,
  cd8_sample_ccr5 = if (exists("cd8_sample_ccr5")) cd8_sample_ccr5 else NULL,
  analysis_sample_table = if (exists("analysis_sample_table")) analysis_sample_table else NULL,
  logistic_results_all = if (exists("logistic_results_all")) logistic_results_all else NULL,
  roc_results = if (exists("roc_results")) roc_results else NULL,
  pseudobulk_ccr5_status_deg = if (exists("pseudobulk_ccr5_status_deg")) pseudobulk_ccr5_status_deg else NULL,
  pseudobulk_response_deg = if (exists("pseudobulk_response_deg")) pseudobulk_response_deg else NULL,
  monocle_results = if (exists("monocle_results")) monocle_results else NULL,
  cellchat_results_A = if (exists("cellchat_results_A")) cellchat_results_A else NULL,
  cellchat_results_B = if (exists("cellchat_results_B")) cellchat_results_B else NULL,
  receptor_by_cohort = if (exists("receptor_by_cohort")) receptor_by_cohort else NULL,
  output_file_index = all_output_files
)

saveRDS(
  final_objects,
  "revision_outputs/rds/CCR5_CD8_merged_pipeline_final_objects.rds"
)

saveRDS(
  CD8,
  "revision_outputs/rds/CD8_final_annotated_CCR5_module_scores.rds"
)



sink("revision_outputs/sessionInfo.txt")
print(sessionInfo())
sink()

message("Merged CCR5 NSCLC CD8 T-cell analysis pipeline completed successfully.")
message("Main output directory: revision_outputs/")
message("Output file index: revision_outputs/output_file_index.csv")
