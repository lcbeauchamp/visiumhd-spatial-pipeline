############################################################
## VISIUM HD SPATIAL TRANSCRIPTOMICS ANALYSIS PIPELINE
##
##
## Dataset structure:
##   Day0, Day1, Day3, Day15
##
## Notes for GitHub use:
##   1. Replace BASE_DIR with the folder containing sample directories.
##   2. Confirm the Visium HD assay name after loading. This script assumes
##      the raw HD assay is "Spatial.008um" where available.
##   3. Confirm cluster2celltype labels using marker genes and spatial maps
##      before running pseudobulk differential expression.
############################################################

############################################################
## 1. LOAD PACKAGES
############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
  library(edgeR)
  library(FNN)
  library(cowplot)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(broom)
})

set.seed(42)

############################################################
## 2. USER CONFIGURATION
############################################################

## Replace this with the parent folder containing Day0_Rep1/outs, etc.
BASE_DIR <- "xxx"

## Output folder for all generated files.
OUT_DIR <- file.path(BASE_DIR, "analysis_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## Timepoint order used throughout the workflow.
time_order <- c("Day0", "Day1", "Day3", "Day15")

## Main HD assay name used for raw pseudobulk counts.
## If your object uses another name, inspect with Assays(all_samples[[1]]).
raw_assay <- "Spatial.008um"

############################################################
## 3. DEFINE SAMPLE PATHS
############################################################

sample_info <- list(
  Day0_Rep1  = file.path(BASE_DIR, "Day0_Rep1",  "outs"),
  Day0_Rep2  = file.path(BASE_DIR, "Day0_Rep2",  "outs"),
  Day0_Rep3  = file.path(BASE_DIR, "Day0_Rep3",  "outs"),
  Day0_Rep4  = file.path(BASE_DIR, "Day0_Rep4",  "outs"),
  Day1_Rep1  = file.path(BASE_DIR, "Day1_Rep1",  "outs"),
  Day1_Rep2  = file.path(BASE_DIR, "Day1_Rep2",  "outs"),
  Day1_Rep3  = file.path(BASE_DIR, "Day1_Rep3",  "outs"),
  Day1_Rep4  = file.path(BASE_DIR, "Day1_Rep4",  "outs"),
  Day3_Rep1  = file.path(BASE_DIR, "Day3_Rep1",  "outs"),
  Day3_Rep2  = file.path(BASE_DIR, "Day3_Rep2",  "outs"),
  Day3_Rep3  = file.path(BASE_DIR, "Day3_Rep3",  "outs"),
  Day3_Rep4  = file.path(BASE_DIR, "Day3_Rep4",  "outs"),
  Day15_Rep1 = file.path(BASE_DIR, "Day15_Rep1", "outs"),
  Day15_Rep2 = file.path(BASE_DIR, "Day15_Rep2", "outs"),
  Day15_Rep3 = file.path(BASE_DIR, "Day15_Rep3", "outs"),
  Day15_Rep4 = file.path(BASE_DIR, "Day15_Rep4", "outs")
)

############################################################
## 4. HELPER FUNCTIONS
############################################################

save_plot <- function(plot, filename, width = 8, height = 6, dpi = 600) {
  ggsave(file.path(OUT_DIR, filename), plot, width = width, height = height, dpi = dpi)
}

get_counts_safe <- function(obj, assay) {
  counts <- try(GetAssayData(obj, assay = assay, layer = "counts"), silent = TRUE)
  if (inherits(counts, "try-error")) {
    counts <- GetAssayData(obj, assay = assay, slot = "counts")
  }
  if (!inherits(counts, "dgCMatrix")) {
    counts <- as(as.matrix(counts), "dgCMatrix")
  }
  counts
}

fix_combined_barcode <- function(x) {
  ## Seurat merge often appends sample suffixes, e.g. AAAC-1_1.
  ## This returns the original 10x barcode, e.g. AAAC-1.
  sub("(-1)_[0-9]+$", "\\1", x)
}

load_visium_hd <- function(path, sample_name) {
  message("Loading: ", sample_name)
  obj <- Load10X_Spatial(
    data.dir = path,
    filename = "filtered_feature_bc_matrix.h5",
    assay    = "Spatial",
    slice    = sample_name
  )
  obj$sample    <- sample_name
  obj$timepoint <- sub("_Rep.*", "", sample_name)
  obj$replicate <- sub(".*_Rep", "", sample_name)
  obj
}

add_qc_metrics <- function(obj, assay_name = NULL) {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")

  ## Add Seurat v5-compatible QC columns for a specified assay if present.
  if (!is.null(assay_name) && assay_name %in% Assays(obj)) {
    counts <- get_counts_safe(obj, assay_name)
    nFeature <- Matrix::colSums(counts > 0)
    nCount   <- Matrix::colSums(counts)
    mt_idx <- grepl("^mt-", rownames(counts), ignore.case = TRUE)
    percent_mt <- if (any(mt_idx)) {
      as.numeric(Matrix::colSums(counts[mt_idx, , drop = FALSE])) / pmax(nCount, 1) * 100
    } else {
      rep(NA_real_, ncol(counts))
    }
    obj@meta.data[[paste0("nFeature_", assay_name)]] <- nFeature
    obj@meta.data[[paste0("nCount_", assay_name)]] <- nCount
    obj@meta.data[["percent.mt"]] <- percent_mt
  }

  obj
}

############################################################
## 5. LOAD VISIUM HD DATA
############################################################

all_samples <- imap(sample_info, load_visium_hd)
all_samples <- lapply(all_samples, add_qc_metrics, assay_name = raw_assay)

############################################################
## 6. QUALITY CONTROL
##    - Per-sample violin plots
##    - All-sample QC plots
##    - Basic filtering
##    - Spatial QC maps
############################################################

pdf(file.path(OUT_DIR, "QC_violin_per_sample.pdf"), width = 10, height = 8)
for (nm in names(all_samples)) {
  p <- VlnPlot(
    all_samples[[nm]],
    features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"),
    pt.size = 0.1,
    ncol = 3
  ) + ggtitle(nm)
  print(p)
}
dev.off()

## Merge for replicate-level QC visualization.
for (nm in names(all_samples)) {
  all_samples[[nm]]$sample <- nm
}
merged_all <- Reduce(function(a, b) merge(a, b), all_samples)
merged_all$timepoint <- factor(sub("_Rep.*$", "", merged_all$sample), levels = time_order)
merged_all$sample <- factor(
  as.character(merged_all$sample),
  levels = unique(as.character(merged_all$sample)[order(merged_all$timepoint, merged_all$sample)])
)

qc_features <- c(
  paste0("nFeature_", raw_assay),
  paste0("nCount_", raw_assay),
  "percent.mt"
)
qc_features <- qc_features[qc_features %in% colnames(merged_all@meta.data)]

pdf(file.path(OUT_DIR, "QC_violin_all_replicates.pdf"), width = 14, height = 7)
for (feat in qc_features) {
  print(
    VlnPlot(
      merged_all,
      features = feat,
      group.by = "sample",
      pt.size = 0.1
    ) +
      ggtitle(paste0(feat, " across all replicates")) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  )
}
dev.off()

## Basic filtering thresholds. Adjust for tissue, sequencing depth, and Visium HD bin size.
all_samples <- lapply(all_samples, function(obj) {
  subset(
    obj,
    subset =
      nFeature_Spatial.008um > 200 &
      nFeature_Spatial.008um < 4000 &
      nCount_Spatial.008um > 500 &
      nCount_Spatial.008um < 25000 &
      percent.mt < 20
  )
})

pdf(file.path(OUT_DIR, "QC_spatial_featureplots.pdf"), width = 11, height = 8)
for (nm in names(all_samples)) {
  obj <- all_samples[[nm]]
  p1 <- SpatialFeaturePlot(obj, features = paste0("nCount_", raw_assay)) + ggtitle(paste0(nm, " nCount"))
  p2 <- SpatialFeaturePlot(obj, features = "percent.mt") + ggtitle(paste0(nm, " percent.mt"))
  print(p1 + p2)
}
dev.off()

############################################################
## 7. SCT NORMALIZATION AND DATA INTEGRATION
##    - SCTransform
##    - Integration feature selection
##    - Anchor finding
##    - Data integration
##    - PCA, UMAP, neighbors, clustering
############################################################

all_samples <- lapply(all_samples, function(obj) {
  SCTransform(obj, assay = "Spatial", verbose = FALSE)
})

features <- SelectIntegrationFeatures(all_samples, nfeatures = 3000)
all_samples <- PrepSCTIntegration(object.list = all_samples, anchor.features = features)

anchors <- FindIntegrationAnchors(
  object.list = all_samples,
  normalization.method = "SCT",
  anchor.features = features
)

combined <- IntegrateData(anchorset = anchors, normalization.method = "SCT")
DefaultAssay(combined) <- "integrated"

combined <- RunPCA(combined, npcs = 30, verbose = FALSE)
combined <- RunUMAP(combined, dims = 1:20)
combined <- FindNeighbors(combined, dims = 1:20, k.param = 30)
combined <- FindClusters(combined, resolution = 0.3)
combined$timepoint <- factor(combined$timepoint, levels = time_order)

saveRDS(all_samples, file.path(OUT_DIR, "all_samples_SCT_list.rds"))
saveRDS(anchors, file.path(OUT_DIR, "anchors_SCT.rds"))
saveRDS(combined, file.path(OUT_DIR, "combined_SCT_integrated.rds"))

############################################################
## 8. CLUSTER VISUALIZATION
############################################################

p_clusters <- DimPlot(combined, group.by = "seurat_clusters", label = TRUE, repel = TRUE)
p_time <- DimPlot(combined, group.by = "timepoint")
p_sample <- DimPlot(combined, group.by = "sample")

save_plot(p_clusters, "UMAP_clusters.png", width = 8, height = 6)
save_plot(p_time, "UMAP_timepoint.png", width = 8, height = 6)
save_plot(p_sample, "UMAP_sample.png", width = 8, height = 6)

p_clusters_split <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "seurat_clusters",
  split.by = "timepoint",
  label = TRUE,
  repel = TRUE,
  ncol = 4
)
save_plot(p_clusters_split, "UMAP_clusters_split_by_timepoint.png", width = 18, height = 5)

############################################################
## 9. CLUSTER MARKER IDENTIFICATION
############################################################

cluster_markers <- FindAllMarkers(
  combined,
  only.pos = TRUE,
  logfc.threshold = 0.25,
  min.pct = 0.1
)

top_markers <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 50, with_ties = FALSE) %>%
  ungroup()

write.csv(top_markers, file.path(OUT_DIR, "50_cluster_markers_spatial_dim.csv"), row.names = FALSE)

############################################################
## 10. CELL-TYPE ANNOTATION
##
## Cell types assigned based on:
##   - canonical marker expression
##   - spatial localization
##   - top cluster marker genes
##
## IMPORTANT:
##   Review cluster labels before final use.
############################################################

cluster2celltype <- c(
  "0"  = "Thalamic Projection Neurons I",
  "1"  = "Oligodendrocytes (myelinating)",
  "2"  = "Cortical Interneurons",
  "3"  = "Thalamic Projection Neurons II",
  "4"  = "Oligodendrocytes (Mog+/Myelin-rich)",
  "5"  = "Astrocytes",
  "6"  = "Thalamic GABAergic Neurons",
  "7"  = "Dopaminergic Neurons",
  "8"  = "Microglia",
  "9"  = "VSMC",
  "10" = "Epithelial-like Cells",
  "11" = "Endothelial Cells",
  "12" = "GABAergic Interneurons",
  "13" = "Ependymal Cells",
  "14" = "Neuromodulatory Neurons"
)

Idents(combined) <- as.character(combined$seurat_clusters)
combined <- RenameIdents(combined, cluster2celltype)
combined$celltype <- as.character(Idents(combined))
combined$cluster_char <- as.character(combined$seurat_clusters)

saveRDS(combined, file.path(OUT_DIR, "combined_SCT_integrated_annotated.rds"))

p_celltypes <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "celltype",
  label = TRUE,
  repel = TRUE
)
save_plot(p_celltypes, "UMAP_celltypes_annotated.png", width = 10, height = 7)

p_celltypes_split <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "celltype",
  split.by = "timepoint",
  label = FALSE,
  ncol = 4
) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10)
  )
save_plot(p_celltypes_split, "UMAP_celltypes_split_by_timepoint.png", width = 18, height = 5, dpi = 1200)

############################################################
## 11. PSEUDOBULK GENERATION
##
## Purpose:
##   Aggregate raw counts across spots belonging to the same
##   cell type within each biological replicate.
##
## Output:
##   genes × (cell type × sample) pseudobulk count matrix
############################################################

pseudobulk_from_list_by_sample_celltype <- function(
    combined,
    all_samples,
    assay,
    min_spots_per_group = 25,
    drop_genes_all_zero = TRUE
) {
  samples_in_combined <- sort(unique(combined$sample))
  samples_in_list <- sort(names(all_samples))
  if (!all(samples_in_combined %in% samples_in_list)) {
    missing <- setdiff(samples_in_combined, samples_in_list)
    stop("Samples in 'combined' missing from 'all_samples': ", paste(missing, collapse = ", "))
  }

  missing_assay <- vapply(samples_in_list, function(s) {
    !(assay %in% Assays(all_samples[[s]]))
  }, logical(1))
  if (any(missing_assay)) {
    stop(
      "Assay '", assay, "' is missing in: ",
      paste(samples_in_list[missing_assay], collapse = ", "),
      "\nInspect with: Assays(all_samples[['<sample>']])"
    )
  }

  meta_comb <- combined@meta.data %>%
    rownames_to_column(var = "spot_orig") %>%
    mutate(spot = fix_combined_barcode(spot_orig)) %>%
    select(spot_orig, spot, sample, timepoint, celltype)

  pb_cols <- list()
  pb_colmeta <- list()
  gene_union <- NULL

  for (s in samples_in_combined) {
    counts_s <- get_counts_safe(all_samples[[s]], assay = assay)
    gene_union <- if (is.null(gene_union)) rownames(counts_s) else union(gene_union, rownames(counts_s))

    spots_s <- meta_comb %>% filter(sample == s)
    common_spots <- intersect(spots_s$spot, colnames(counts_s))
    if (length(common_spots) == 0) {
      message("Sample ", s, ": no overlapping barcodes after suffix removal. Skipping.")
      next
    }

    df_s <- spots_s %>%
      filter(spot %in% common_spots) %>%
      mutate(group = paste(celltype, sample, sep = "||"))

    groups_s <- split(df_s$spot, df_s$group)
    for (gname in names(groups_s)) {
      g_spots <- groups_s[[gname]]
      if (length(g_spots) < min_spots_per_group) next

      col_idx <- match(g_spots, colnames(counts_s))
      summed <- Matrix::rowSums(counts_s[, col_idx, drop = FALSE])
      pb_cols[[gname]] <- summed

      ct <- strsplit(gname, "\\|\\|")[[1]][1]
      tp <- df_s %>% filter(group == gname) %>% distinct(timepoint) %>% pull(timepoint)
      pb_colmeta[[gname]] <- data.frame(
        group = gname,
        celltype = ct,
        sample = s,
        timepoint = if (length(tp) == 1) tp else paste(unique(tp), collapse = ";"),
        n_spots = length(g_spots),
        match_strategy = "strip_trailing__digit",
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(pb_cols) == 0) {
    stop("No pseudobulk columns created. Check barcode alignment and assay name.")
  }

  for (nm in names(pb_cols)) {
    v <- pb_cols[[nm]]
    missing_genes <- setdiff(gene_union, names(v))
    if (length(missing_genes) > 0) {
      v <- c(v, setNames(rep(0, length(missing_genes)), missing_genes))
    }
    v <- v[gene_union]
    pb_cols[[nm]] <- Matrix(v, ncol = 1, sparse = TRUE, dimnames = list(gene_union, nm))
  }

  pb_mat <- do.call(cbind, pb_cols)
  pb_colmeta_df <- do.call(rbind, pb_colmeta)
  rownames(pb_colmeta_df) <- pb_colmeta_df$group

  if (drop_genes_all_zero) {
    keep_genes <- Matrix::rowSums(pb_mat) > 0
    pb_mat <- pb_mat[keep_genes, , drop = FALSE]
  }

  message("Pseudobulk created: ", nrow(pb_mat), " genes × ", ncol(pb_mat), " groups.")
  list(counts = pb_mat, coldata = as_tibble(pb_colmeta_df))
}

pb <- pseudobulk_from_list_by_sample_celltype(
  combined = combined,
  all_samples = all_samples,
  assay = raw_assay,
  min_spots_per_group = 25,
  drop_genes_all_zero = TRUE
)

saveRDS(pb, file.path(OUT_DIR, "pseudobulk_bySample_byCelltype_Spatial008um.rds"))

############################################################
## 12. DIFFERENTIAL EXPRESSION ANALYSIS
##
## Method:
##   edgeR quasi-likelihood framework with TMM normalization.
##
## Comparisons:
##   Day0 vs Day1
##   Day0 vs Day3
##   Day0 vs Day15
##   Day1 vs Day3
##   Day1 vs Day15
##   Day3 vs Day15
############################################################

run_edgeR_pairwise <- function(pb, celltype, tp1, tp2, out_prefix, min_count = 10) {
  message("Running edgeR: ", celltype, " ", tp2, " vs ", tp1)

  idx <- which(pb$coldata$celltype == celltype & pb$coldata$timepoint %in% c(tp1, tp2))
  if (length(idx) < 4) {
    message("Skipping ", celltype, " ", tp2, " vs ", tp1, ": fewer than 4 pseudobulk samples.")
    return(NULL)
  }

  counts <- pb$counts[, idx, drop = FALSE]
  meta <- as.data.frame(pb$coldata[idx, ])
  meta$timepoint <- factor(meta$timepoint, levels = c(tp1, tp2))
  meta$timepoint <- droplevels(meta$timepoint)

  if (length(unique(meta$timepoint)) < 2) {
    message("Skipping ", celltype, ": only one timepoint present.")
    return(NULL)
  }

  y <- DGEList(counts = counts)
  design <- model.matrix(~ 0 + timepoint, data = meta)

  keep <- filterByExpr(y, design = design, min.count = min_count)
  if (sum(keep) == 0) {
    message("Skipping ", celltype, " ", tp2, " vs ", tp1, ": no genes passed filtering.")
    return(NULL)
  }

  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  y <- estimateDisp(y, design = design)
  fit <- glmQLFit(y, design = design)

  cn <- colnames(design)
  contrast <- rep(0, length(cn))
  contrast[cn == paste0("timepoint", tp2)] <- 1
  contrast[cn == paste0("timepoint", tp1)] <- -1

  qlf <- glmQLFTest(fit, contrast = contrast)
  tt <- topTags(qlf, n = Inf)$table
  tt$FDR <- p.adjust(tt$PValue, method = "BH")
  tt <- tt[order(tt$FDR, -abs(tt$logFC)), ]

  safe_celltype <- gsub("[^A-Za-z0-9]+", "_", celltype)
  de_file <- file.path(OUT_DIR, paste0(out_prefix, "_", safe_celltype, "_", tp2, "_vs_", tp1, "_DE.csv"))
  cpm_file <- file.path(OUT_DIR, paste0(out_prefix, "_", safe_celltype, "_", tp2, "_vs_", tp1, "_TMM_CPM.csv"))

  write.csv(tt, de_file, row.names = TRUE)

  cpm_norm <- cpm(y, normalized.lib.sizes = TRUE)
  cpm_norm_df <- cbind(Gene = rownames(cpm_norm), as.data.frame(cpm_norm))
  write.csv(cpm_norm_df, cpm_file, row.names = FALSE)

  message("Finished edgeR: ", celltype, " ", tp2, " vs ", tp1)
  invisible(tt)
}

comparisons <- list(
  c("Day0", "Day1"),
  c("Day0", "Day3"),
  c("Day0", "Day15"),
  c("Day1", "Day3"),
  c("Day1", "Day15"),
  c("Day3", "Day15")
)

celltypes_for_de <- c(
  "Microglia",
  "Dopaminergic Neurons",
  "Astrocytes",
  "Thalamic GABAergic Neurons",
  "GABAergic Interneurons"
)

for (ct in celltypes_for_de) {
  for (cmp in comparisons) {
    run_edgeR_pairwise(
      pb = pb,
      celltype = ct,
      tp1 = cmp[1],
      tp2 = cmp[2],
      out_prefix = "Dim"
    )
  }
}

############################################################
## 13. CELL-TYPE COMPOSITION ANALYSIS
############################################################

meta <- combined@meta.data %>%
  select(timepoint, celltype) %>%
  mutate(timepoint = factor(timepoint, levels = time_order))

cluster_counts <- meta %>%
  group_by(timepoint, celltype) %>%
  summarise(n = n(), .groups = "drop")

tp_totals <- meta %>%
  group_by(timepoint) %>%
  summarise(total = n(), .groups = "drop")

cluster_props <- cluster_counts %>%
  left_join(tp_totals, by = "timepoint") %>%
  mutate(proportion = n / total)

write.csv(cluster_props, file.path(OUT_DIR, "cluster_proportions_by_timepoint.csv"), row.names = FALSE)

p_comp <- ggplot(cluster_props, aes(x = timepoint, y = proportion, fill = celltype)) +
  geom_col(color = "black", width = 0.8) +
  labs(
    title = "Cell-Type Composition Across Timepoints",
    x = "Timepoint",
    y = "Proportion of Spots",
    fill = "Cell Type"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")

save_plot(p_comp, "celltype_composition_by_timepoint.png", width = 10, height = 6)

## Overall timepoint effect per cell type.
test_cluster <- function(ct) {
  df <- cluster_props %>% filter(celltype == ct)
  df$timepoint <- droplevels(df$timepoint)
  fit <- glm(cbind(n, total - n) ~ timepoint, data = df, family = binomial())
  out <- broom::tidy(fit)
  out$celltype <- ct
  out
}

stats_results <- map_df(unique(cluster_props$celltype), test_cluster)
write.csv(stats_results, file.path(OUT_DIR, "cluster_proportion_statistics.csv"), row.names = FALSE)

## Pairwise cell-type proportion tests.
timepoints <- levels(droplevels(cluster_props$timepoint))
tp_pairs <- combn(timepoints, 2, simplify = FALSE)

test_pair <- function(celltype_name, tp1, tp2) {
  df <- cluster_props %>%
    filter(celltype == celltype_name, timepoint %in% c(tp1, tp2)) %>%
    mutate(timepoint = factor(timepoint, levels = c(tp1, tp2)))

  if (nrow(df) < 2) return(NULL)

  fit <- glm(cbind(n, total - n) ~ timepoint, data = df, family = binomial())
  out <- broom::tidy(fit)
  out$celltype <- celltype_name
  out$comparison <- paste(tp1, "vs", tp2)
  out
}

pairwise_results <- map_df(unique(cluster_props$celltype), function(ct) {
  map_df(tp_pairs, ~ test_pair(ct, .x[1], .x[2]))
})

pairwise_clean <- pairwise_results %>%
  filter(term != "(Intercept)") %>%
  mutate(FDR = p.adjust(p.value, method = "BH"))

write.csv(pairwise_clean, file.path(OUT_DIR, "pairwise_cluster_proportion_tests_FDR.csv"), row.names = FALSE)

############################################################
## 14. MARKER HEATMAPS AND DOT PLOTS
############################################################

DefaultAssay(combined) <- "integrated"
Idents(combined) <- combined$seurat_clusters

markers <- read.csv(file.path(OUT_DIR, "50_cluster_markers_spatial_dim.csv"), stringsAsFactors = FALSE)
stopifnot(all(c("cluster", "gene") %in% colnames(markers)))

markers_top5 <- markers %>%
  mutate(cluster = as.character(cluster)) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  filter(gene %in% rownames(combined)) %>%
  filter(!grepl("^(Rpl|Rps|mt-)", gene, ignore.case = TRUE))

features_for_heatmap <- unique(markers_top5$gene)

cells_per_cluster <- 1000
cells_use <- unlist(lapply(levels(combined$seurat_clusters), function(cl) {
  cells_cl <- WhichCells(combined, idents = cl)
  if (length(cells_cl) > cells_per_cluster) sample(cells_cl, cells_per_cluster) else cells_cl
}))

p_heat <- DoHeatmap(
  object = combined,
  features = features_for_heatmap,
  group.by = "seurat_clusters",
  cells = cells_use,
  size = 3
) +
  ggtitle("Top 5 markers per cluster") +
  theme(plot.title = element_text(face = "bold", size = 12), axis.text.y = element_text(size = 6))

save_plot(p_heat, "fig_heatmap_top5_markers_per_cluster.png", width = 9, height = 12, dpi = 600)
ggsave(file.path(OUT_DIR, "fig_heatmap_top5_markers_per_cluster.pdf"), p_heat, width = 9, height = 12)

features_order <- markers_top5 %>% arrange(as.numeric(cluster)) %>% pull(gene) %>% unique()

p_dot <- DotPlot(combined, features = features_order, group.by = "seurat_clusters") +
  ggtitle("Dot plot: Top 5 markers per cluster") +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.text.y = element_text(size = 9)
  )

save_plot(p_dot, "fig_dotplot_top5_markers_per_cluster.png", width = 14, height = 6, dpi = 600)
ggsave(file.path(OUT_DIR, "fig_dotplot_top5_markers_per_cluster.pdf"), p_dot, width = 14, height = 6)

## Faceted dot plot by marker cluster of origin.
p_base <- DotPlot(combined, features = unique(markers_top5$gene), group.by = "seurat_clusters")
df_dot <- p_base$data

origin_map <- markers_top5 %>%
  group_by(gene) %>%
  slice(1) %>%
  ungroup() %>%
  select(gene, cluster) %>%
  rename(features.plot = gene, cluster_origin = cluster)

df_dot <- df_dot %>%
  left_join(origin_map, by = "features.plot") %>%
  filter(!is.na(cluster_origin))

df_dot$cluster_origin <- factor(df_dot$cluster_origin, levels = levels(combined$seurat_clusters))
df_dot$features.plot <- factor(df_dot$features.plot, levels = features_order)

p_faceted <- ggplot(df_dot, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, color = avg.exp.scaled)) +
  scale_size(range = c(0.5, 6)) +
  scale_color_gradient2(low = "lightgrey", mid = "white", high = "purple", midpoint = 0) +
  facet_grid(. ~ cluster_origin, scales = "free_x", space = "free_x") +
  labs(title = "Dot plot: Top 5 markers per cluster (faceted)", x = "Markers", y = "Cluster") +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
    axis.text.y = element_text(size = 9),
    strip.text = element_text(face = "bold", size = 10),
    panel.spacing = unit(0.5, "lines")
  )

save_plot(p_faceted, "fig_dotplot_top5_markers_per_cluster_faceted.png", width = 16, height = 6, dpi = 600)
ggsave(file.path(OUT_DIR, "fig_dotplot_top5_markers_per_cluster_faceted.pdf"), p_faceted, width = 16, height = 6)

############################################################
## 15. SPATIAL CELL-TYPE MAPS
############################################################

samples <- unique(combined$sample)

pdf(file.path(OUT_DIR, "SpatialDimPlot_celltypes_by_sample.pdf"), width = 8, height = 7)
for (s in samples) {
  obj_s <- subset(combined, sample == s)
  p <- SpatialDimPlot(
    obj_s,
    group.by = "celltype",
    pt.size.factor = 6,
    image.alpha = 1
  ) + ggtitle(s)
  print(p)
}
dev.off()

############################################################
## 16. SPATIAL HIGHLIGHT MAPS
##
## Edit celltype_of_interest to highlight another population.
############################################################

celltype_of_interest <- "Thalamic GABAergic Neurons"

pdf(file.path(OUT_DIR, paste0("SpatialDimPlot_highlight_", gsub("[^A-Za-z0-9]+", "_", celltype_of_interest), ".pdf")), width = 8, height = 7)
for (s in samples) {
  obj_s <- subset(combined, sample == s)
  obj_s$highlight_flag <- ifelse(obj_s$celltype == celltype_of_interest, celltype_of_interest, "Other")
  obj_s$highlight_flag <- factor(obj_s$highlight_flag, levels = c("Other", celltype_of_interest))

  p <- SpatialDimPlot(
    obj_s,
    group.by = "highlight_flag",
    cols = c("black", "lightslateblue"),
    pt.size.factor = 6,
    image.alpha = 1
  ) + ggtitle(paste(s, "-", celltype_of_interest))

  print(p)
}
dev.off()

############################################################
## 17. SESSION INFO
############################################################

writeLines(capture.output(sessionInfo()), con = file.path(OUT_DIR, "sessionInfo.txt"))

############################################################
## END OF SCRIPT
############################################################
