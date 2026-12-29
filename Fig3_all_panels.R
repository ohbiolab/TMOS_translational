if (!exists("TMOS_DIR")) source(file.path("config", "paths.R"))

setwd(file.path(TMOS_DIR, "Spatial/Heart"))
xo_heart <- readRDS("xo_heart_processed.rds")
outdir <- file.path(TMOS_DIR, "Spatial/Heart")

library(Seurat)
library(ggplot2)
library(ggrastr)

major_celltype_colors <- c(
  "Endothelial"          = "#1b9e77",
  "Fibroblast_stromal"   = "#7570b3",
  "Smoothe_muscle_mural" = "#66a61e",
  "Cardiomyocyte"        = "#d73027",
  "T_NK_lymphocytes"     = "#1f78b4",
  "Myeloid"              = "#e6ab02",
  "B_cells"              = "#d95f02",
  "Cycling_immune"       = "#bdbdbd",
  "Mixed"                = "#4d4d4d"
)

umap_theme_border <- theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks   = element_line(color = "black", linewidth = 0.5),
    plot.title   = element_text(hjust = 0.5)
  )

pt.size <- 0.01

xo_heart$major_celltype <- factor(xo_heart$major_celltype, levels = names(major_celltype_colors))

p_celltype <- DimPlot(
  xo_heart,
  reduction = "umap",
  group.by  = "major_celltype",
  cols      = major_celltype_colors,
  pt.size   = pt.size,
  label     = FALSE,
  raster    = FALSE
) +
  ggtitle("Heart Xenium — Major Cell Types") +
  umap_theme_border

p_celltype_r <- rasterise(p_celltype, dpi = 600, dev = "cairo")

pdf(file.path(outdir, "UMAP_Heart_Major_Celltypes_NoLabels.pdf"), width = 7, height = 5)
print(p_celltype_r)
dev.off()

library(dplyr)
library(scales)

stopifnot("major_celltype" %in% colnames(xo_heart@meta.data))
stopifnot("pt_id" %in% colnames(xo_heart@meta.data))
stopifnot("sample_id" %in% colnames(xo_heart@meta.data))

meta_df <- xo_heart@meta.data %>%
  mutate(
    major_celltype = factor(major_celltype, levels = names(major_celltype_colors))
  )

compute_proportions_fixed_major <- function(df, group_var) {
  df %>%
    dplyr::filter(!is.na(.data[[group_var]]), !is.na(major_celltype)) %>%
    dplyr::count(.data[[group_var]], major_celltype, name = "n") %>%
    dplyr::rename_with(~"group", all_of(group_var)) %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()
}

plot_stacked_bar_major <- function(df,
                                   title,
                                   filename,
                                   outdir,
                                   width = 9,
                                   height = 4) {

  p <- ggplot(df, aes(x = group, y = prop, fill = major_celltype)) +
    geom_col(width = 0.8, color = NA) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    scale_fill_manual(
      values = major_celltype_colors,
      drop   = FALSE,
      breaks = names(major_celltype_colors)
    ) +
    labs(
      x = NULL,
      y = "Cell proportion (%)",
      title = title,
      fill = "Major cell type"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, color = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.ticks  = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.line = element_blank(),
      plot.margin = margin(8, 8, 8, 8)
    )

  ggsave(
    filename = filename,
    plot     = p,
    path     = outdir,
    device   = cairo_pdf,
    width    = width,
    height   = height
  )

  return(p)
}

outdir_heart_bar <- file.path(outdir, "StackedBars_MajorCellType")
dir.create(outdir_heart_bar, recursive = TRUE, showWarnings = FALSE)

plot_dims <- list(
  pt_id = c(5, 4)
)

for (gv in names(plot_dims)) {

  if (!gv %in% colnames(meta_df)) {
    message("Skipping ", gv, " (not found in metadata).")
    next
  }

  prop_df <- compute_proportions_fixed_major(meta_df, gv)

  plot_stacked_bar_major(
    df       = prop_df,
    title    = paste("Major cell-type proportions by", gv),
    filename = paste0("Heart_StackedBar_MajorCellType_by_", gv, ".pdf"),
    outdir   = outdir_heart_bar,
    width    = plot_dims[[gv]][1],
    height   = plot_dims[[gv]][2]
  )
}

message("Saved stacked bar PDFs to: ", outdir_heart_bar)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Spatial/Heart"))
xo_heart <- readRDS("xo_heart_processed.rds")
outdir <- file.path(TMOS_DIR, "Spatial/Heart")

library(Seurat)
library(ggplot2)
library(ggrastr)
library(grid)
outdir_spatial <- file.path(outdir, "figures_spatial_niches")
dir.create(outdir_spatial, showWarnings = FALSE, recursive = TRUE)

niche_colors_manual <- c(
  "N1: CS" = "#0072B2",
  "N2: VR" = "#009E73",
  "N3: MIS" = "#F4A261",
  "N4: IE" = "#E76F51"
)
names(niche_colors_manual) <- c("N1", "N2", "N3", "N4")

img_arg <- if ("fov" %in% names(formals(ImageDimPlot))) "fov" else
  if ("images" %in% names(formals(ImageDimPlot))) "images" else
    stop("ImageDimPlot() lacks 'fov'/'images' args.")
has_geom_arg   <- "geom"   %in% names(formals(ImageDimPlot))
has_raster_arg <- "raster" %in% names(formals(ImageDimPlot))

args <- list(
  object = xo_heart,
  group.by = "niches",
  size = 0.18,
  dark.background = FALSE
)
args[[img_arg]] <- "fov"
if (has_geom_arg)   args$geom   <- "point"
if (has_raster_arg) args$raster <- TRUE

p_niches <- do.call(ImageDimPlot, args) +
  scale_fill_manual(values = niche_colors_manual, drop = FALSE) +
  scale_color_manual(values = niche_colors_manual, drop = FALSE) +
  guides(fill = guide_legend(title = "Niche", override.aes = list(size = 3))) +
  ggtitle("Spatial centroids — niches (N1..)") +
  theme(
    plot.title = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 10),
    legend.key.size = unit(0.6, "cm")
  )

for (i in seq_along(p_niches$layers)) {
  p_niches$layers[[i]] <- ggrastr::rasterise(p_niches$layers[[i]], dpi = 180)
}

ggsave(
  filename = file.path(outdir_spatial, "Spatial_Centroids_Niches_Nlabels.pdf"),
  plot     = p_niches,
  width    = 14, height = 6.5,
  device   = cairo_pdf
)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Spatial/Heart"))
outdir <- file.path(TMOS_DIR, "Spatial/Heart")
xo_heart <-readRDS("xo_heart_processed.rds")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(tibble)
})

stopifnot(exists("xo_heart"))
stopifnot(all(c("niches","major_celltype") %in% colnames(xo_heart@meta.data)))

niche_order <- c("N1","N2","N3","N4")

niche_colors_manual <- c(
  "N1" = "#0072B2",
  "N2" = "#009E73",
  "N3" = "#F4A261",
  "N4" = "#E76F51"
)

if (!exists("major_celltype_colors")) {
  ct_levels <- sort(unique(as.character(xo_heart$major_celltype)))
  major_celltype_colors <- setNames(grDevices::hcl.colors(length(ct_levels), "Dark 3"), ct_levels)
}

celltype_order <- names(major_celltype_colors)

meta <- xo_heart@meta.data %>%
  tibble::as_tibble(rownames = "cell_id") %>%
  filter(!is.na(niches), !is.na(major_celltype)) %>%
  mutate(
    niches = factor(as.character(niches), levels = niche_order),
    major_celltype = factor(as.character(major_celltype), levels = celltype_order)
  )

count_df <- meta %>%
  count(major_celltype, niches, name = "n")

count_mat <- count_df %>%
  tidyr::pivot_wider(names_from = niches, values_from = n, values_fill = 0) %>%
  as.data.frame()

rownames(count_mat) <- count_mat$major_celltype
count_mat$major_celltype <- NULL
count_mat <- as.matrix(count_mat)

count_mat <- count_mat[, niche_order, drop = FALSE]

prop_col_mat <- sweep(count_mat, 2, colSums(count_mat), FUN = "/")
prop_col_mat[is.na(prop_col_mat)] <- 0

z_row_mat <- t(scale(t(prop_col_mat)))
z_row_mat[is.na(z_row_mat)] <- 0

annotation_col <- data.frame(
  Niche = factor(colnames(prop_col_mat), levels = niche_order)
)
rownames(annotation_col) <- colnames(prop_col_mat)

annotation_colors <- list(
  Niche = niche_colors_manual
)

outdir_heat <- file.path(outdir, "Heatmaps_NicheComposition")
dir.create(outdir_heat, recursive = TRUE, showWarnings = FALSE)

pdf(file.path(outdir_heat, "Heatmap_NicheComposition_RowZ_Enrichment.pdf"),
    width = 6, height = 5.5)
pheatmap(
  z_row_mat,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  border_color = NA,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  main = "Cell-type enrichment across niches\n(row-wise Z-score of col-normalized proportions)",
  angle_col = 0,
  fontsize_row = 12,
  fontsize_col = 12
)
dev.off()

write.csv(count_mat,     file.path(outdir_heat, "Matrix_Counts_CellType_by_Niche.csv"))
write.csv(prop_col_mat,  file.path(outdir_heat, "Matrix_ColNormalizedProportions_CellType_by_Niche.csv"))
write.csv(z_row_mat,     file.path(outdir_heat, "Matrix_RowZ_CellTypeEnrichment_by_Niche.csv"))

message("✅ Saved heatmaps + matrices to: ", outdir_heat)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(scales)
})

outdir_spatial <- file.path(TMOS_DIR, "Spatial/Heart")

dir.create(outdir_spatial, showWarnings = FALSE, recursive = TRUE)

message("Output directory set to: ", outdir_spatial)

niche_levels <- names(niche_colors_manual)

major_celltype_colors <- c(
  "Endothelial"          = "#1b9e77",
  "Fibroblast_stromal"   = "#7570b3",
  "Smoothe_muscle_mural" = "#66a61e",
  "Cardiomyocyte"        = "#d73027",
  "T_NK_lymphocytes"     = "#1f78b4",
  "Myeloid"              = "#e6ab02",
  "B_cells"              = "#d95f02",
  "Cycling_immune"       = "#bdbdbd",
  "Mixed"                = "#4d4d4d"
)

celltype_levels <- names(major_celltype_colors)

meta_df <- xo_heart@meta.data %>%
  as_tibble(rownames = "cell_id") %>%
  mutate(
    niches = factor(as.character(niches), levels = niche_levels),

    major_celltype = as.character(major_celltype),
    major_celltype = gsub("-", "_", major_celltype),
    major_celltype = gsub(" ", "_", major_celltype),
    major_celltype = factor(major_celltype, levels = celltype_levels)
  )

prop_df <- meta_df %>%
  filter(!is.na(niches), !is.na(major_celltype)) %>%
  count(niches, major_celltype, name = "n") %>%
  group_by(niches) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

p_bar <- ggplot(prop_df, aes(x = niches, y = prop, fill = major_celltype)) +
  geom_col(width = 0.8, color = NA) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = major_celltype_colors,
    drop   = FALSE,
    breaks = celltype_levels
  ) +
  labs(
    x = "Niche",
    y = "Cell proportion (%)",
    title = "Major cell-type proportions by niche",
    fill = "Major cell type"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid   = element_blank(),
    plot.title   = element_text(hjust = 0.5, color = "black"),
    axis.text.x  = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y  = element_text(color = "black"),
    axis.ticks   = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line    = element_blank(),
    plot.margin  = margin(8, 8, 8, 8)
  )

ggsave(
  filename = file.path(outdir_spatial, "StackedBar_MajorCellType_by_Niche.pdf"),
  plot     = p_bar,
  width    = max(6, 0.55 * length(niche_levels) + 3),
  height   = 5,
  device   = cairo_pdf
)

message("✅ Saved stacked bar to Figure 3 folder")

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(writexl)
  library(ggplot2)
  library(pheatmap)
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
})

stopifnot(exists("xo_heart"))
stopifnot(all(c("niches","major_celltype") %in% colnames(xo_heart@meta.data)))

outdir <- file.path(TMOS_DIR, "Spatial/Heart")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

outdir_niche_labels <- file.path(outdir, "Niche_Labeling")
dir.create(outdir_niche_labels, showWarnings = FALSE, recursive = TRUE)

major_celltype_colors <- c(
  "Endothelial"          = "#1b9e77",
  "Fibroblast_stromal"   = "#7570b3",
  "Smoothe_muscle_mural" = "#66a61e",
  "Cardiomyocyte"        = "#d73027",
  "T_NK_lymphocytes"     = "#1f78b4",
  "Myeloid"              = "#e6ab02",
  "B_cells"              = "#d95f02",
  "Cycling_immune"       = "#bdbdbd",
  "Mixed"                = "#4d4d4d"
)

niche_colors_manual <- c(
  "N1" = "#0072B2",
  "N2" = "#009E73",
  "N3" = "#F4A261",
  "N4" = "#E76F51"
)

xo_heart$niches <- factor(as.character(xo_heart$niches), levels = names(niche_colors_manual))
xo_heart$major_celltype <- factor(as.character(xo_heart$major_celltype), levels = names(major_celltype_colors))

meta_df <- xo_heart@meta.data %>%
  tibble::as_tibble(rownames = "cell_id") %>%
  dplyr::filter(!is.na(niches), !is.na(major_celltype)) %>%
  dplyr::mutate(
    niches = factor(as.character(niches), levels = names(niche_colors_manual)),
    major_celltype = factor(as.character(major_celltype), levels = names(major_celltype_colors))
  )

celltype_counts_props <- meta_df %>%
  dplyr::count(niches, major_celltype, name = "n_cells") %>%
  dplyr::group_by(niches) %>%
  dplyr::mutate(prop = n_cells / sum(n_cells)) %>%
  dplyr::ungroup()

celltype_counts_wide <- celltype_counts_props %>%
  dplyr::select(niches, major_celltype, n_cells) %>%
  tidyr::pivot_wider(names_from = major_celltype, values_from = n_cells, values_fill = 0)

DefaultAssay(xo_heart) <- "Xenium"
Idents(xo_heart) <- "niches"

padj_cut <- 0.05
lfc_cut  <- 0.25

safe_as_tibble_enrich <- function(enr_obj) {
  if (is.null(enr_obj)) return(NULL)
  df <- tryCatch(as.data.frame(enr_obj), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  tibble::as_tibble(df)
}

convert_to_entrez <- function(genes) {
  genes <- unique(genes)
  genes <- genes[!is.na(genes) & genes != ""]
  if (length(genes) == 0) return(NULL)

  suppressMessages({
    m <- clusterProfiler::bitr(
      genes,
      fromType = "SYMBOL",
      toType   = "ENTREZID",
      OrgDb    = org.Hs.eg.db
    )
  })
  if (is.null(m) || nrow(m) == 0) return(NULL)
  m %>% dplyr::distinct(ENTREZID)
}

run_reactome <- function(entrez_df) {
  if (is.null(entrez_df) || nrow(entrez_df) == 0) return(NULL)
  suppressMessages({
    ReactomePA::enrichPathway(
      gene          = entrez_df$ENTREZID,
      organism      = "human",
      pvalueCutoff  = 0.05,
      pAdjustMethod = "BH",
      readable      = TRUE
    )
  })
}

niches_use <- levels(xo_heart$niches)
niches_use <- niches_use[!is.na(niches_use) & niches_use != ""]

reactome_all_sheets <- list()
top_label_rows <- list()
de_tables <- list()

for (nch in niches_use) {

  message("Processing niche: ", nch)

  ct_df <- celltype_counts_props %>% dplyr::filter(niches == nch)
  top_ct <- ct_df %>% dplyr::arrange(dplyr::desc(prop)) %>% dplyr::slice_head(n = 1)

  de_raw <- FindMarkers(
    object          = xo_heart,
    ident.1         = nch,
    ident.2         = NULL,
    assay           = "Xenium",
    slot            = "data",
    test.use        = "wilcox",
    logfc.threshold = 0,
    min.pct         = 0
  )

  fc_col <- if ("avg_log2FC" %in% colnames(de_raw)) "avg_log2FC" else "avg_logFC"

  de_df <- de_raw %>%
    as.data.frame() %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::mutate(
      p_val_adj = as.numeric(p_val_adj),
      fc = as.numeric(.data[[fc_col]])
    ) %>%
    dplyr::filter(!is.na(p_val_adj), p_val_adj != 1, !is.na(fc))

  de_tables[[paste0("DE_", nch, "_vs_rest")]] <- de_df

  genes_up <- de_df %>%
    dplyr::filter(p_val_adj < padj_cut, fc > lfc_cut) %>%
    dplyr::pull(gene) %>% unique()

  entrez <- convert_to_entrez(genes_up)
  enr <- run_reactome(entrez)
  enr_tbl <- safe_as_tibble_enrich(enr)

  if (is.null(enr_tbl)) {
    reactome_all_sheets[[paste0("Reactome_", nch)]] <- data.frame()
    top_rx   <- NA_character_
    top_rx_p <- NA_real_
  } else {
    reactome_all_sheets[[paste0("Reactome_", nch)]] <- as.data.frame(enr_tbl)

    enr_tbl2 <- enr_tbl %>% dplyr::arrange(p.adjust)
    top_rx   <- as.character(enr_tbl2$Description[1])
    top_rx_p <- as.numeric(enr_tbl2$p.adjust[1])
  }

  top_label_rows[[nch]] <- data.frame(
    niches = nch,
    top_celltype = as.character(top_ct$major_celltype[1]),
    top_celltype_prop = as.numeric(top_ct$prop[1]),
    reactome_top = top_rx,
    reactome_padj = top_rx_p,
    n_cells_in_niche = sum(xo_heart$niches == nch),
    n_up_genes_used_for_reactome = length(genes_up),
    stringsAsFactors = FALSE
  )
}

top_label_table <- dplyr::bind_rows(top_label_rows) %>%
  dplyr::arrange(niches)

xlsx_reactome <- file.path(outdir_niche_labels, "Niche_Reactome_AllPathways_and_TopLabels.xlsx")

writexl::write_xlsx(
  c(
    list(NICHE_TOP_LABELS = top_label_table),
    reactome_all_sheets,
    de_tables
  ),
  path = xlsx_reactome
)

message("✅ Saved Reactome+labels Excel: ", xlsx_reactome)

print(top_label_table)

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(ggplot2)
  library(forcats)
  library(patchwork)
})

niche_colors_manual <- c(
  "N1" = "#0072B2",
  "N2" = "#009E73",
  "N3" = "#F4A261",
  "N4" = "#E76F51"
)

xlsx_reactome <- file.path(outdir_niche_labels,
                           "Niche_Reactome_AllPathways_and_TopLabels.xlsx")

out_pdf <- file.path(outdir_niche_labels,
                     "Reactome_Top5Pathways_by_Niche_2x2_LabelOnBar.pdf")

make_top5_plot <- function(nch) {

  sh <- paste0("Reactome_", nch)

  df <- readxl::read_excel(xlsx_reactome, sheet = sh) %>%
    as.data.frame(stringsAsFactors = FALSE)

  if (nrow(df) == 0) {
    return(
      ggplot() + theme_void() +
        labs(title = paste0(nch, ": no Reactome terms"))
    )
  }

  top5 <- df %>%
    dplyr::mutate(
      p.adjust = as.numeric(p.adjust),
      Description = as.character(Description)
    ) %>%
    dplyr::filter(!is.na(p.adjust), Description != "") %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = 5) %>%
    dplyr::mutate(
      neglog10padj = -log10(p.adjust),
      Description = forcats::fct_reorder(Description, neglog10padj)
    )

  max_height <- max(top5$neglog10padj)

  ggplot(top5, aes(x = Description, y = neglog10padj)) +
    geom_col(fill = niche_colors_manual[[nch]], width = 0.75) +
    geom_text(
      aes(
        y = 0.02 * max_height,
        label = Description
      ),
      hjust = 0,
      color = "black",
      size = 3.6
    ) +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(
      title = nch,
      x = NULL,
      y = expression(-log[10]~"(adj p)")
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
    )
}

p_all <- (make_top5_plot("N1") | make_top5_plot("N2")) /
  (make_top5_plot("N3") | make_top5_plot("N4")) +
  plot_annotation(
    title = "Top 5 Reactome pathways per niche"
  ) &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(out_pdf, p_all, width = 7, height = 8, device = cairo_pdf)

message("✅ Saved: ", out_pdf)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Spatial/Skeletal"))
xo_skeletal <- readRDS("skeletal_combined_352026.rds")
outdir <- file.path(TMOS_DIR, "Spatial/Skeletal")

library(Seurat)
library(ggplot2)
library(ggrastr)

skeletal_celltype_colors <- c(
  "Endothelial"         = "#1b9e77",
  "Fibroblast/Stromal"  = "#7570b3",
  "Smooth Muscle"       = "#66a61e",
  "Skeletal Muscle"     = "#800000",
  "T/NK Lymphocytes"    = "#1f78b4",
  "Myeloid"             = "#e6ab02",
  "B cells"             = "#d95f02",
  "Cycling"             = "#bdbdbd",
  "Myogenic Progenitor" = "#b2df8a"
)

umap_theme_border <- theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.ticks   = element_line(color = "black", linewidth = 0.5),
    plot.title   = element_text(hjust = 0.5, face = "bold")
  )

pt.size <- 0.01

xo_skeletal$predicted_celltype <- factor(
  xo_skeletal$predicted_celltype,
  levels = names(skeletal_celltype_colors)
)

p_celltype <- DimPlot(
  xo_skeletal,
  reduction = "umap",
  group.by  = "predicted_celltype",
  cols      = skeletal_celltype_colors,
  pt.size   = pt.size,
  label     = FALSE,
  raster    = FALSE
) +
  ggtitle("Skeletal Xenium — Major Cell Types") +
  umap_theme_border

p_celltype_r <- rasterise(p_celltype, dpi = 600, dev = "cairo")

out_path <- file.path(outdir, "UMAP_Skeletal_Major_Celltypes_NoLabels.pdf")
pdf(out_path, width = 7, height = 5)
print(p_celltype_r)
dev.off()

message("✅ UMAP Saved: ", out_path)

library(dplyr)
library(scales)

skeletal_celltype_colors <- c(
  "Endothelial"         = "#1b9e77",
  "Fibroblast/Stromal"  = "#7570b3",
  "Smooth Muscle"       = "#66a61e",
  "Skeletal Muscle"     = "#800000",
  "T/NK Lymphocytes"    = "#1f78b4",
  "Myeloid"             = "#e6ab02",
  "B cells"             = "#d95f02",
  "Cycling"             = "#bdbdbd",
  "Myogenic Progenitor" = "#b2df8a"
)

meta_df <- xo_skeletal@meta.data %>%
  mutate(
    predicted_celltype = factor(predicted_celltype, levels = names(skeletal_celltype_colors))
  )

compute_proportions_skeletal <- function(df, group_var) {
  df %>%
    dplyr::filter(!is.na(.data[[group_var]]), !is.na(predicted_celltype)) %>%
    dplyr::count(.data[[group_var]], predicted_celltype, name = "n") %>%
    dplyr::rename(group = all_of(group_var)) %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()
}

plot_stacked_bar_skeletal <- function(df, title, filename, outdir, width, height) {

  p <- ggplot(df, aes(x = group, y = prop, fill = predicted_celltype)) +
    geom_col(width = 0.8, color = NA) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    scale_fill_manual(
      values = skeletal_celltype_colors,
      drop   = FALSE,
      breaks = names(skeletal_celltype_colors)
    ) +
    labs(
      x = NULL, y = "Cell proportion (%)",
      title = title, fill = "Cell Type"
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid   = element_blank(),
      plot.title   = element_text(hjust = 0.5, face = "bold"),
      axis.text.x  = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y  = element_text(color = "black"),
      axis.ticks   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      plot.margin  = margin(8, 8, 8, 8)
    )

  ggsave(
    filename = filename,
    plot     = p,
    path     = outdir,
    device   = cairo_pdf,
    width    = width,
    height   = height
  )

  return(p)
}

outdir_skel_bar <- file.path(outdir, "StackedBars_Skeletal_Proportions")
dir.create(outdir_skel_bar, recursive = TRUE, showWarnings = FALSE)

vars_to_plot <- "pt_id"

for (gv in vars_to_plot) {
  if (!gv %in% colnames(meta_df)) {
    warning("Column ", gv, " not found in xo_skeletal metadata. Skipping.")
    next
  }

  prop_df <- compute_proportions_skeletal(meta_df, gv)

  plot_stacked_bar_skeletal(
    df       = prop_df,
    title    = paste("Skeletal proportions by", gv),
    filename = paste0("Skeletal_StackedBar_by_", gv, ".pdf"),
    outdir   = outdir_skel_bar,
    width    = 5,
    height   = 4.5
  )
}

message("✅ Proportions plots saved to: ", outdir_skel_bar)

xo_heart <- readRDS(file.path(TMOS_DIR, "Spatial/Heart/xo_heart_processed.rds"))

library(tidyr)

major_celltype_colors <- c(
  "Endothelial"          = "#1b9e77",
  "Fibroblast_stromal"   = "#7570b3",
  "Smoothe_muscle_mural" = "#66a61e",
  "Cardiomyocyte"        = "#d73027",
  "T_NK_lymphocytes"     = "#1f78b4",
  "Myeloid"              = "#e6ab02",
  "B_cells"              = "#d95f02",
  "Cycling_immune"       = "#bdbdbd"
)

heart_df <- xo_heart@meta.data %>%
  dplyr::filter(pt_id == "153") %>%
  transmute(
    tissue = "Heart",
    celltype = as.character(major_celltype_broad)
  )

skel_df <- xo_skeletal@meta.data %>%
  dplyr::filter(pt_id == "153") %>%
  transmute(
    tissue = "Skeletal",
    celltype = case_when(
      predicted_celltype == "Skeletal Muscle"    ~ "Cardiomyocyte",
      predicted_celltype == "Fibroblast/Stromal" ~ "Fibroblast_stromal",
      predicted_celltype == "Smooth Muscle"     ~ "Smoothe_muscle_mural",
      predicted_celltype == "T/NK Lymphocytes"  ~ "T_NK_lymphocytes",
      predicted_celltype == "B cells"            ~ "B_cells",
      predicted_celltype == "Cycling"            ~ "Cycling_immune",
      TRUE                                       ~ as.character(predicted_celltype)
    )
  )

combined_meta <- bind_rows(heart_df, skel_df) %>%
  dplyr::filter(celltype %in% names(major_celltype_colors)) %>%
  mutate(celltype = factor(celltype, levels = names(major_celltype_colors)))

plot_data <- combined_meta %>%
  dplyr::group_by(tissue, celltype) %>%
  dplyr::summarise(count_val = dplyr::n(), .groups = 'drop') %>%
  dplyr::group_by(tissue) %>%
  dplyr::mutate(prop = count_val / sum(count_val))

if (exists("plot_data")) {
  print(head(plot_data))
} else {
  stop("plot_data failed to create. Check if combined_meta is empty.")
}

pyramid_data <- plot_data %>%
  mutate(
    display_prop = ifelse(tissue == "Heart", -prop, prop),
    celltype = factor(celltype, levels = rev(names(major_celltype_colors)))
  )

p_pyramid_fixed <- ggplot(pyramid_data, aes(x = celltype, y = display_prop, fill = celltype)) +
  geom_col(width = 0.8, color = "black", linewidth = 0.2) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  coord_flip() +
  scale_y_continuous(
    limits = c(-0.5, 0.5),
    breaks = seq(-0.5, 0.5, 0.1),
    labels = c("50%", "40%", "30%", "20%", "10%", "0", "10%", "20%", "30%", "40%", "50%"),
    expand = c(0, 0)
  ) +
  scale_fill_manual(values = major_celltype_colors, guide = "none") +
  theme_classic(base_size = 12) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.line = element_blank(),
    axis.text.y = element_text(face = "plain", color = "black", size = 8.5),
    axis.text.x = element_text(color = "black", size = 7),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    panel.grid.major.x = element_line(color = "grey95", linetype = "solid"),
    plot.margin = margin(15, 15, 15, 15)
  ) +
  labs(
    title = "Patient 153: Tissue Composition (Tornado Plot)",
    subtitle = "← HEART  |  SKELETAL →",
    x = NULL,
    y = "Proportion of Total Cells (%)"
  )

p_pyramid_fixed <- p_pyramid_fixed +
  annotate("label", x = length(unique(pyramid_data$celltype)) + 0.5, y = -0.25,
           label = "HEART", fill = "white", fontface = "bold", size = 4) +
  annotate("label", x = length(unique(pyramid_data$celltype)) + 0.5, y = 0.25,
           label = "SKELETAL", fill = "white", fontface = "bold", size = 4)

out_pyramid_50 <- file.path(outdir, "PT153_Tornado_50pct_Border.pdf")
ggsave(out_pyramid_50, p_pyramid_fixed, width = 4.5, height = 4.5, device = cairo_pdf)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Clean/fig3"))
xo_heart <- readRDS("xo_heart_processed.rds")
xo_skeletal <- readRDS("skeletal_combined_352026.rds")

library(Seurat)
library(ggplot2)

DefaultAssay(xo_heart) <- "Xenium"

stopifnot("major_celltype" %in% colnames(xo_heart@meta.data))
Idents(xo_heart) <- "major_celltype"

celltype_order_compartment <- c(
  "B_cells",
  "T_NK_lymphocytes",
  "Myeloid",
  "Cycling_immune",
  "Endothelial",
  "Fibroblast_stromal",
  "Smoothe_muscle_mural",
  "Cardiomyocyte",
  "Mixed"
)

xo_heart$major_celltype <- factor(xo_heart$major_celltype, levels = celltype_order_compartment)
Idents(xo_heart) <- "major_celltype"

marker_list_major <- list(
  B_cells              = c("MZB1", "POU2AF1", "CD38"),
  T_NK_lymphocytes     = c("CD8A", "GZMK", "CTLA4"),
  Myeloid              = c("CD14", "CD163", "FCGR3A"),
  Cycling_immune       = c("MKI67", "TOP2A", "CDK1"),
  Endothelial          = c("PECAM1", "S1PR1", "ENG"),
  Fibroblast_stromal   = c("PDGFRA", "LTBP2", "COL5A1"),
  Smoothe_muscle_mural = c("PDGFRB", "RGS5", "KCNJ8"),
  Cardiomyocyte        = c("TNNI3", "TNNT2", "ACTN2"),
  Mixed                = c("DUX4", "SOX2-OT", "HOXB7")
)

features_ordered <- unlist(marker_list_major[celltype_order_compartment], use.names = FALSE)

feature_universe <- rownames(xo_heart[["Xenium"]])

features_mapped <- ifelse(
  features_ordered %in% feature_universe, features_ordered,
  ifelse(gsub("-", ".", features_ordered) %in% feature_universe, gsub("-", ".", features_ordered), NA)
)

features_use <- unique(na.omit(features_mapped))

missing <- features_ordered[is.na(features_mapped)]
if (length(missing) > 0) {
  message("Still missing in Xenium assay:\n  ", paste(missing, collapse = ", "))
}

stopifnot(length(features_use) > 0)

DefaultAssay(xo_skeletal) <- "Xenium"
Idents(xo_skeletal) <- "predicted_celltype"

all_markers <- FindAllMarkers(xo_skeletal,
                              only.pos = TRUE,
                              min.pct = 0.1,
                              logfc.threshold = 0.25)

library(dplyr)
top3_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC)

marker_list_skeletal <- split(top3_markers$gene, top3_markers$cluster)

print(marker_list_skeletal)

celltype_order_skeletal <- c(
  "B cells", "T/NK Lymphocytes",
  "Myeloid",
  "Cycling",
  "Endothelial",
  "Fibroblast/Stromal",
  "Smooth Muscle",
  "Skeletal Muscle",
  "Myogenic Progenitor"
)

byr_cols <- c("#4FA3D9", "#FFF2A6", "#F15A4A")

library(patchwork)
library(scales)

shared_setup <- list(
  scale_color_gradientn(
    colors = byr_cols,
    limits = c(-2.5, 2.5),
    oob = scales::squish
  ),
  scale_size(
    range = c(0, 6),
    limits = c(0, 100)
  ),
  theme_classic(base_size = 12),
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 8, color = "black"),
    axis.text.y     = element_text(size = 8, color = "black"),
    axis.title      = element_text(size = 8),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.line       = element_blank(),
    plot.margin     = ggplot2::margin(5, 5, 5, 5)
  )
)

p_heart <- DotPlot(xo_heart, features = features_use, assay = "Xenium", scale = TRUE) +
  shared_setup +
  labs(title = "Xenium Heart", x = NULL, y = "Cell Type")

p_heart$data$id <- factor(p_heart$data$id, levels = rev(celltype_order_compartment))
p_heart$data$features.plot <- factor(p_heart$data$features.plot, levels = features_use)

skeletal_features <- unname(unlist(marker_list_skeletal[celltype_order_skeletal]))
skeletal_features <- unique(skeletal_features[skeletal_features %in% rownames(xo_skeletal)])

p_skeletal <- DotPlot(xo_skeletal, features = skeletal_features, assay = "Xenium", scale = TRUE) +
  shared_setup +
  labs(title = "Xenium Skeletal", x = "Markers", y = "Cell Type")

p_skeletal$data$id <- factor(p_skeletal$data$id, levels = rev(celltype_order_skeletal))
p_skeletal$data$features.plot <- factor(p_skeletal$data$features.plot, levels = skeletal_features)

p_final <- (p_heart / p_skeletal) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(
  filename = "Stacked_DotPlots_Matched_Scales.pdf",
  plot     = p_final,
  width    = 8,
  height   = 6,
  device   = cairo_pdf
)

print(p_final)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Clean/fig4"))
xo_heart <- readRDS("xo_heart_processed.rds")
xo_heart@images <- list()

library(reactome.db)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)
library(tidyr)
library(tibble)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(openxlsx)

library(SingleR)
library(celldex)

cols_to_drop <- c("Reactome_MAPK_1", "Reactome_MAPK", "Reactome_IL17_1", "Reactome_IL17",
                  "Reactome_Overlap_1", "Reactome_Overlap", "IL17_Full_1", "IL17_Full")
xo_heart@meta.data <- xo_heart@meta.data[, !(colnames(xo_heart@meta.data) %in% cols_to_drop)]
reac_to_entrez <- as.list(reactomePATHID2EXTID)
sym_il17  <- AnnotationDbi::select(org.Hs.eg.db, keys = reac_to_entrez[["R-HSA-448424"]],
                                   columns = "SYMBOL", keytype = "ENTREZID")$SYMBOL
il17_full <- unique(sym_il17[sym_il17 %in% rownames(xo_heart)])
xo_heart <- AddModuleScore(xo_heart, features = list(il17_full), name = "IL17_Full_", assay = "Xenium")
xo_heart$IL17_Full <- xo_heart$IL17_Full_1
xo_heart@meta.data <- xo_heart@meta.data[, !grepl("_1$", colnames(xo_heart@meta.data))]

refined_order <- c("CD4_Tcell", "CD8_Tcell", "Exhausted_CD8_Tcell",
                   "Cycling_Tcell", "NK_cell", "Tfh", "Treg",
                   "COLEC12_P2RY14_Macro", "CXCL10_C1QC_Macro", "LYVE1_MRC1_Macro",
                   "FCAR_IL1R2_PMN", "S100A12_FCN1_Mono", "STAT4_GPR183_Mono")

immune_sub <- subset(xo_heart, subset = major_celltype_refined %in% refined_order)

expr_mat <- GetAssayData(immune_sub, assay = "Xenium", layer = "data")

ref <- celldex::MonacoImmuneData()

pred <- SingleR(
  test      = expr_mat,
  ref       = ref,
  labels    = ref$label.fine
)

cat("SingleR label distribution:\n")
print(table(pred$labels))

immune_sub$SingleR_label <- pred$labels

b_cell_labels <- c(
  "Naive B cells",
  "Non-switched memory B cells",
  "Switched memory B cells",
  "Exhausted B cells",
  "Plasmablasts"
)

immune_sub_filtered <- subset(immune_sub,
                              subset = SingleR_label %in% b_cell_labels,
                              invert = TRUE)

cat("Cells before B cell removal:", ncol(immune_sub), "\n")
cat("Cells after B cell removal: ", ncol(immune_sub_filtered), "\n")
print(table(immune_sub_filtered$SingleR_label))

cat("\nChecking metadata columns:\n")
cat("SingleR_label" %in% colnames(immune_sub_filtered@meta.data))

saveRDS(immune_sub_filtered,
        file = "tnk_myeloid_heart_st.rds")

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Clean/fig4"))
library(reactome.db)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)
library(tidyr)
library(tibble)
library(Seurat)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(openxlsx)
library(SingleR)
library(celldex)
immune_sub_filtered <- readRDS("tnk_myeloid_heart_st.rds")
immune_sub_filtered@images <- list()

tnk_labels <- c(
  "Central memory CD8 T cells",
  "Effector memory CD8 T cells",
  "Naive CD8 T cells",
  "Terminal effector CD8 T cells",
  "Naive CD4 T cells",
  "Terminal effector CD4 T cells",
  "Th1 cells",
  "Th2 cells",
  "Th17 cells",
  "Th1/Th17 cells",
  "T regulatory cells",
  "Follicular helper T cells",
  "MAIT cells",
  "Non-Vd2 gd T cells",
  "Vd2 gd T cells",
  "Natural killer cells",
  "Progenitor cells"
)

myeloid_labels <- c(
  "Classical monocytes",
  "Intermediate monocytes",
  "Non classical monocytes",
  "Myeloid dendritic cells",
  "Plasmacytoid dendritic cells",
  "Low-density basophils",
  "Low-density neutrophils"
)

tnk_only     <- subset(immune_sub_filtered, subset = SingleR_label %in% tnk_labels)
myeloid_only <- subset(immune_sub_filtered, subset = SingleR_label %in% myeloid_labels)

Idents(tnk_only)     <- "SingleR_label"
Idents(myeloid_only) <- "SingleR_label"

cat("Finding T/NK markers...\n")
tnk_markers <- FindAllMarkers(
  tnk_only,
  assay           = "Xenium",
  test.use        = "wilcox",
  only.pos        = TRUE,
  min.pct         = 0.10,
  logfc.threshold = 0.25
)

cat("Finding Myeloid markers...\n")
myeloid_markers <- FindAllMarkers(
  myeloid_only,
  assay           = "Xenium",
  test.use        = "wilcox",
  only.pos        = TRUE,
  min.pct         = 0.10,
  logfc.threshold = 0.25
)

top3_tnk_dedup <- tnk_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup() %>%
  arrange(desc(avg_log2FC)) %>%
  filter(!duplicated(gene)) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 3) %>%
  ungroup() %>%
  mutate(cluster = factor(cluster, levels = tnk_labels)) %>%
  arrange(cluster)

top3_myeloid_dedup <- myeloid_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup() %>%
  arrange(desc(avg_log2FC)) %>%
  filter(!duplicated(gene)) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 3) %>%
  ungroup() %>%
  mutate(cluster = factor(cluster, levels = myeloid_labels)) %>%
  arrange(cluster)

genes_tnk_ordered     <- unique(top3_tnk_dedup$gene)
genes_myeloid_ordered <- unique(top3_myeloid_dedup$gene)

cat("T/NK genes (ordered):\n");    print(genes_tnk_ordered)
cat("Myeloid genes (ordered):\n"); print(genes_myeloid_ordered)

dotplot_theme <- function() {
  theme_classic() +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 8, face = "italic"),
      axis.text.y      = element_text(size = 8),
      axis.title       = element_blank(),
      legend.title     = element_text(size = 8, face = "bold"),
      legend.text      = element_text(size = 7),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      legend.position  = "right",
      panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.line        = element_blank()
    )
}

dp_tnk <- DotPlot(
  tnk_only,
  features  = genes_tnk_ordered,
  assay     = "Xenium",
  cols      = c("blue", "red"),
  dot.scale = 8
) +
  scale_color_gradientn(
    colors = c("#4FA3D9", "#FFF2A6", "#F15A4A"),
    name   = "Average\nExpression"
  ) +
  scale_y_discrete(limits = rev(tnk_labels)) +
  labs(title = "T/NK Subtype Markers") +
  guides(
    size  = guide_legend(title = "% Expressed", override.aes = list(color = "grey50")),
    color = guide_colorbar(title = "Average\nExpression", barwidth = 1, barheight = 6)
  ) +
  dotplot_theme()

ggsave("TNK_Subtypes_DotPlot_Top3Markers.pdf",
       dp_tnk, width = 14, height = 7)
cat("✅ T/NK dot plot saved.\n")

dp_myeloid <- DotPlot(
  myeloid_only,
  features  = genes_myeloid_ordered,
  assay     = "Xenium",
  cols      = c("blue", "red"),
  dot.scale = 8
) +
  scale_color_gradientn(
    colors = c("#4FA3D9", "#FFF2A6", "#F15A4A"),
    name   = "Average\nExpression"
  ) +
  scale_y_discrete(limits = rev(myeloid_labels)) +
  labs(title = "Myeloid Subtype Markers") +
  guides(
    size  = guide_legend(title = "% Expressed", override.aes = list(color = "grey50")),
    color = guide_colorbar(title = "Average\nExpression", barwidth = 1, barheight = 6)
  ) +
  dotplot_theme()

ggsave("Myeloid_Subtypes_DotPlot_Top3Markers.pdf",
       dp_myeloid, width = 10, height = 5)
cat("✅ Myeloid dot plot saved.\n")

tnk_labels <- c(
  "Central memory CD8 T cells",
  "Effector memory CD8 T cells",
  "Naive CD8 T cells",
  "Terminal effector CD8 T cells",
  "Naive CD4 T cells",
  "Terminal effector CD4 T cells",
  "Th1 cells",
  "Th2 cells",
  "Th17 cells",
  "Th1/Th17 cells",
  "T regulatory cells",
  "Follicular helper T cells",
  "MAIT cells",
  "Non-Vd2 gd T cells",
  "Vd2 gd T cells",
  "Natural killer cells",
  "Progenitor cells"
)

myeloid_labels <- c(
  "Classical monocytes",
  "Intermediate monocytes",
  "Non classical monocytes",
  "Myeloid dendritic cells",
  "Plasmacytoid dendritic cells",
  "Low-density basophils",
  "Low-density neutrophils"
)

niche_order <- c("N1", "N2", "N3", "N4")

niche_colors_manual <- c(
  "N1" = "#0072B2",
  "N2" = "#009E73",
  "N3" = "#F4A261",
  "N4" = "#E76F51"
)

niche_labels_named <- c(
  "N1" = "N1: CS",
  "N2" = "N2: VR",
  "N3" = "N3: MIS",
  "N4" = "N4: IE"
)

tnk_colors <- c(
  "Central memory CD8 T cells"    = "#1F77B4",
  "Effector memory CD8 T cells"   = "#AEC7E8",
  "Naive CD8 T cells"             = "#4E9AC7",
  "Terminal effector CD8 T cells" = "#0A4C82",
  "Naive CD4 T cells"             = "#2CA02C",
  "Terminal effector CD4 T cells" = "#98DF8A",
  "Th1 cells"                     = "#D62728",
  "Th2 cells"                     = "#FF9896",
  "Th17 cells"                    = "#FF7F0E",
  "Th1/Th17 cells"                = "#FFBB78",
  "T regulatory cells"            = "#9467BD",
  "Follicular helper T cells"     = "#C5B0D5",
  "MAIT cells"                    = "#8C564B",
  "Non-Vd2 gd T cells"            = "#C49C94",
  "Vd2 gd T cells"                = "#E377C2",
  "Natural killer cells"          = "#17BECF",
  "Progenitor cells"              = "#BCBD22"
)

myeloid_colors <- c(
  "Classical monocytes"           = "#1F77B4",
  "Intermediate monocytes"        = "#FF7F0E",
  "Non classical monocytes"       = "#2CA02C",
  "Myeloid dendritic cells"       = "#D62728",
  "Plasmacytoid dendritic cells"  = "#9467BD",
  "Low-density basophils"         = "#8C564B",
  "Low-density neutrophils"       = "#E377C2"
)

tnk_niche_totals <- immune_sub_filtered@meta.data %>%
  filter(SingleR_label %in% tnk_labels, !is.na(niches)) %>%
  group_by(niches) %>%
  summarise(lineage_total = n(), .groups = "drop")

myeloid_niche_totals <- immune_sub_filtered@meta.data %>%
  filter(SingleR_label %in% myeloid_labels, !is.na(niches)) %>%
  group_by(niches) %>%
  summarise(lineage_total = n(), .groups = "drop")

tnk_niche_pct <- immune_sub_filtered@meta.data %>%
  filter(SingleR_label %in% tnk_labels, !is.na(niches)) %>%
  group_by(niches, SingleR_label) %>%
  summarise(n = n(), .groups = "drop") %>%
  left_join(tnk_niche_totals, by = "niches") %>%
  mutate(
    pct           = (n / lineage_total) * 100,
    niches        = factor(niches, levels = niche_order),
    SingleR_label = factor(SingleR_label, levels = tnk_labels),
    niche_label   = paste0(niche_labels_named[as.character(niches)],
                           "\n(n=", lineage_total, ")")
  )

myeloid_niche_pct <- immune_sub_filtered@meta.data %>%
  filter(SingleR_label %in% myeloid_labels, !is.na(niches)) %>%
  group_by(niches, SingleR_label) %>%
  summarise(n = n(), .groups = "drop") %>%
  left_join(myeloid_niche_totals, by = "niches") %>%
  mutate(
    pct           = (n / lineage_total) * 100,
    niches        = factor(niches, levels = niche_order),
    SingleR_label = factor(SingleR_label, levels = myeloid_labels),
    niche_label   = paste0(niche_labels_named[as.character(niches)],
                           "\n(n=", lineage_total, ")")
  )

tnk_niche_pct <- tnk_niche_pct %>%
  mutate(niche_label = factor(niche_label,
                              levels = unique(niche_label[order(niches)])))

myeloid_niche_pct <- myeloid_niche_pct %>%
  mutate(niche_label = factor(niche_label,
                              levels = unique(niche_label[order(niches)])))

make_lineage_bar <- function(data, color_map, title, lineage) {

  niche_lvls <- levels(data$niches)
  x_colors   <- niche_colors_manual[niche_lvls]

  ggplot(data, aes(x = niche_label, y = pct, fill = SingleR_label)) +
    geom_bar(stat = "identity", width = 0.75) +
    scale_fill_manual(values = color_map) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 101)) +
    labs(
      title = title,
      x     = NULL,
      y     = paste0("% of ", lineage, " Cells"),
      fill  = "Subtype"
    ) +
    theme_classic() +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x     = element_text(size = 10, face = "bold",
                                     color = x_colors),
      axis.text.y     = element_text(size = 9),
      axis.title.y    = element_text(size = 10),
      legend.text     = element_text(size = 7),
      legend.title    = element_text(size = 8, face = "bold"),
      legend.key.size = unit(3.5, "mm"),
      panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.line       = element_blank()
    )
}

p_tnk <- make_lineage_bar(
  tnk_niche_pct,
  tnk_colors,
  "T/NK Subtype Composition per Niche",
  "T/NK"
)

p_myeloid <- make_lineage_bar(
  myeloid_niche_pct,
  myeloid_colors,
  "Myeloid Subtype Composition per Niche",
  "Myeloid"
)

ggsave("TNK_Subtype_Pct_of_TNK_perNiche.pdf",
       p_tnk, width = 7, height = 6)

ggsave("Myeloid_Subtype_Pct_of_Myeloid_perNiche.pdf",
       p_myeloid, width = 7, height = 6)

cat("✅ Lineage composition plots saved.\n")

wb <- createWorkbook()

addWorksheet(wb, "TNK_Pct_per_Niche")
writeData(wb, "TNK_Pct_per_Niche",
          tnk_niche_pct %>%
            dplyr::select(niches, SingleR_label, n, lineage_total, pct) %>%
            arrange(niches, SingleR_label))
setColWidths(wb, "TNK_Pct_per_Niche", cols = 1:5, widths = "auto")

addWorksheet(wb, "Myeloid_Pct_per_Niche")
writeData(wb, "Myeloid_Pct_per_Niche",
          myeloid_niche_pct %>%
            dplyr::select(niches, SingleR_label, n, lineage_total, pct) %>%
            arrange(niches, SingleR_label))
setColWidths(wb, "Myeloid_Pct_per_Niche", cols = 1:5, widths = "auto")

saveWorkbook(wb, "Lineage_Subtype_Composition.xlsx", overwrite = TRUE)
cat("✅ Excel saved.\n")

tnk_count_plot     <- tnk_niche_pct
myeloid_count_plot <- myeloid_niche_pct

make_count_bar <- function(data, color_map, title) {
  ggplot(data, aes(x = niche_label, y = n, fill = SingleR_label)) +
    geom_bar(stat = "identity", position = "stack", width = 0.75) +
    scale_fill_manual(values = color_map) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(
      title = title,
      x     = NULL,
      y     = "Cell Count",
      fill  = "Subtype"
    ) +
    theme_classic() +
    theme(
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.text.x     = element_text(size = 10, face = "bold",
                                     color = niche_colors_manual[niche_lvls]),
      axis.text.y     = element_text(size = 9),
      axis.title.y    = element_text(size = 10),
      legend.text     = element_text(size = 7),
      legend.title    = element_text(size = 8, face = "bold"),
      legend.key.size = unit(3.5, "mm"),
      panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.line       = element_blank()
    )
}

niche_lvls <- c("N1", "N2", "N3", "N4")

p_tnk_count     <- make_count_bar(tnk_count_plot,     tnk_colors,     "T/NK Subtype Counts per Niche")
p_myeloid_count <- make_count_bar(myeloid_count_plot, myeloid_colors, "Myeloid Subtype Counts per Niche")

ggsave("TNK_Subtype_Counts_perNiche.pdf",
       p_tnk_count, width = 7, height = 6)

ggsave("Myeloid_Subtype_Counts_perNiche.pdf",
       p_myeloid_count, width = 7, height = 6)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())
