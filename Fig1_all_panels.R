if (!exists("TMOS_DIR")) source(file.path("config", "paths.R"))

library(tidyverse)
library(readxl)
library(ggplot2)
library(patchwork)

mgh   <- read_excel(file.path(TMOS_DIR, "Clean/fig1/TMOS_trans_outcome.xlsx"),
                    sheet = "MGH")

mgh <- mgh %>%
  mutate(
    Group     = if_else(M_group == "MC", "MC alone", "MC+MS /\nMC+MS+MG"),
    Fatal_bin = if_else(`Fatal due to myocarditis` == "Yes", 1, 0)
  )

mgh_summary <- mgh %>%
  group_by(Group) %>%
  summarise(
    n      = n(),
    events = sum(Fatal_bin),
    rate   = events / n * 100,
    se     = sqrt((rate/100 * (1 - rate/100)) / n) * 100,
    lower  = pmax(rate - 1.96 * se, 0),
    upper  = pmin(rate + 1.96 * se, 100),
    .groups = "drop"
  )

ct_mgh  <- table(mgh$Group, mgh$Fatal_bin)
p_val   <- fisher.test(ct_mgh)$p.value
p_label <- ifelse(p_val < 0.001, "p < 0.001",
                  ifelse(p_val < 0.05,  sprintf("p = %.3f", p_val),
                         sprintf("p = %.3f", p_val)))

y_bracket <- max(mgh_summary$upper) + 8

p1 <- ggplot(mgh_summary, aes(x = Group, y = rate, fill = Group)) +
  geom_col(width = 0.5, color = NA) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15, linewidth = 0.7) +
  geom_text(aes(label = paste0(events, "/", n)),
            vjust = -1.8, size = 4.2, fontface = "bold") +
  annotate("segment", x = 1, xend = 2, y = y_bracket, yend = y_bracket) +
  annotate("segment", x = 1, xend = 1, y = y_bracket - 1.5, yend = y_bracket) +
  annotate("segment", x = 2, xend = 2, y = y_bracket - 1.5, yend = y_bracket) +
  annotate("text", x = 1.5, y = y_bracket + 3,
           label = p_label, size = 4, fontface = "italic") +
  scale_fill_manual(values = c("MC alone" = "#4682B4", "MC+MS /\nMC+MS+MG" = "#b30000")) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(
    title   = "MGH Cohort",
    subtitle = "Outcome: Fatal Myocarditis",
    x       = NULL,
    y       = "Event Rate (%)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position  = "none",
    plot.title       = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle    = element_text(hjust = 0.5, color = "gray40", size = 10),
    axis.text.x      = element_text(face = "bold", size = 11)
  )

ggsave(
  file.path(TMOS_DIR, "Clean/fig1/fatality_MGH.pdf"),
  plot   = p1,
  width  = 6,
  height = 5,
  device = cairo_pdf
)
cat("✅ Saved: fatality_MGH.pdf\n")

library(tidyr)

setwd(file.path(TMOS_DIR, "Clean/fig1"))

heart <- readRDS("prev_objects/heart_minor.rds")
skeletal <- readRDS("prev_objects/skeletal_322026.rds")
pbmc <- readRDS("prev_objects/pbmc_2192026.rds")

heart_map <- c(
  "T_NK_lymphocytes"     = "T/NK Lymphocytes",
  "Myeloid_cells"        = "Myeloid",
  "B_cells"              = "B Cells",
  "Fibroblast_stromal"   = "Fibroblast/Stromal",
  "Smooth_muscle_mural"  = "Smooth Muscle",
  "Endothelial_cells"    = "Endothelial",
  "Cardiomyocytes"       = "Cardiomyocytes",
  "Erythroid_RBC"        = "RBC"
)

heart@meta.data$cell_type_unified <-
  heart_map[heart@meta.data$major_cell_type]

skeletal_map <- c(
  "T/NK Lymphocytes"    = "T/NK Lymphocytes",
  "Myeloid"             = "Myeloid",
  "B cells"             = "B Cells",
  "Fibroblast/Stromal"  = "Fibroblast/Stromal",
  "Smooth Muscle"       = "Smooth Muscle",
  "Endothelial"         = "Endothelial",
  "RBC"                 = "RBC",
  "Skeletal Muscle"     = "Skeletal Muscle",
  "Myogenic Progenitor" = "Myogenic Progenitor",
  "Cycling"             = "T/NK Lymphocytes"
)

skeletal@meta.data$cell_type_unified <-
  skeletal_map[skeletal@meta.data$major_match]

pbmc_map <- c(
  "B and plasma" = "B Cells",
  "CD4"          = "T/NK Lymphocytes",
  "CD8 and NK"   = "T/NK Lymphocytes",
  "MNP"          = "Myeloid",
  "cDCs"         = "Myeloid",
  "pDCs"         = "Myeloid"
)

pbmc@meta.data$cell_type_unified <-
  pbmc_map[pbmc@meta.data$lineage]

heart    <- subset(heart,    cell_type_unified != "RBC")
skeletal <- subset(skeletal, cell_type_unified != "RBC")

pbmc     <- subset(pbmc,     cell_type_unified != "RBC")

saveRDS(heart,    "heart_3232026.rds")
saveRDS(skeletal, "skeletal_3232026.rds")
saveRDS(pbmc,     "pbmc_3232026.rds")

library(Seurat)

unified_colors <- c(
  "Endothelial"         = "#1b9e77",
  "Fibroblast/Stromal"  = "#7570b3",
  "Smooth Muscle"       = "#66a61e",
  "Myogenic Progenitor" = "#b2df8a",
  "T/NK Lymphocytes"    = "#1f78b4",
  "B Cells"             = "#d95f02",
  "Myeloid"             = "#e6ab02",
  "Skeletal Muscle"     = "#A50021",
  "Cardiomyocytes"      = "#d73027"
)

heart_tmos    <- subset(heart,    m_group == "MC+MS+MG")
skeletal_tmos <- subset(skeletal, m_group == "MC+MS+MG")
pbmc_tmos     <- subset(pbmc,     m_group == "MC+MS+MG")

saveRDS(heart_tmos,    "heart_tmos_3232026.rds")
saveRDS(skeletal_tmos, "skeletal_tmos_3232026.rds")
saveRDS(pbmc_tmos,     "pbmc_tmos_3232026.rds")

library(harmony)
library(dplyr)

combined_tmos <- merge(
  heart_tmos,
  y = list(skeletal_tmos, pbmc_tmos),
  add.cell.ids = c("Heart", "Skeletal", "PBMC"),
  project = "TMOS"
)

combined_tmos <- NormalizeData(combined_tmos)
combined_tmos <- FindVariableFeatures(combined_tmos, nfeatures = 3000)
combined_tmos <- ScaleData(combined_tmos)
combined_tmos <- RunPCA(combined_tmos, npcs = 30)

combined_tmos$tissue <- case_when(
  grepl("^Heart_",    rownames(combined_tmos@meta.data)) ~ "Heart",
  grepl("^Skeletal_", rownames(combined_tmos@meta.data)) ~ "Skeletal",
  grepl("^PBMC_",     rownames(combined_tmos@meta.data)) ~ "PBMC",
  TRUE ~ NA_character_
)

combined_tmos <- RunHarmony(combined_tmos, group.by.vars = "tissue")
combined_tmos <- RunUMAP(combined_tmos, reduction = "harmony", dims = 1:30)

umap_coords <- Embeddings(combined_tmos, reduction = "umap")
x_limits    <- range(umap_coords[, 1]) + c(-0.5, 0.5)
y_limits    <- range(umap_coords[, 2]) + c(-0.5, 0.5)

umap_theme <- theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1),
    plot.title       = element_text(hjust = 0.5),
    axis.text        = element_text(color = "black"),
    legend.position  = "none"
  )

p_merged <- DimPlot(
  combined_tmos,
  reduction  = "umap",
  group.by   = "cell_type_unified",
  cols       = unified_colors,
  label      = TRUE,
  repel      = TRUE,
  label.size = 3.5,
  pt.size    = 0.4
) +
  ggtitle("Combined") +
  xlim(x_limits) + ylim(y_limits) +
  umap_theme

p_heart <- DimPlot(
  subset(combined_tmos, tissue == "Heart"),
  reduction  = "umap",
  group.by   = "cell_type_unified",
  cols       = unified_colors,
  label      = TRUE,
  repel      = TRUE,
  label.size = 3.5,
  pt.size    = 0.4
) +
  ggtitle("Heart") +
  xlim(x_limits) + ylim(y_limits) +
  umap_theme

p_pbmc <- DimPlot(
  subset(combined_tmos, tissue == "PBMC"),
  reduction  = "umap",
  group.by   = "cell_type_unified",
  cols       = unified_colors,
  label      = TRUE,
  repel      = TRUE,
  label.size = 3.5,
  pt.size    = 0.4
) +
  ggtitle("PBMC") +
  xlim(x_limits) + ylim(y_limits) +
  umap_theme

p_skeletal <- DimPlot(
  subset(combined_tmos, tissue == "Skeletal"),
  reduction  = "umap",
  group.by   = "cell_type_unified",
  cols       = unified_colors,
  label      = TRUE,
  repel      = TRUE,
  label.size = 3.5,
  pt.size    = 0.4
) +
  ggtitle("Skeletal") +
  xlim(x_limits) + ylim(y_limits) +
  umap_theme

shared_legend <- cowplot::get_legend(
  DimPlot(combined_tmos,
          group.by = "cell_type_unified",
          cols     = unified_colors) +
    theme(
      legend.position = "right",
      legend.text     = element_text(size = 12),
      legend.title    = element_blank(),
      legend.key.size = unit(0.5, "cm")
    )
)

library(cowplot)

four_panels <- (p_merged | p_heart) / (p_pbmc | p_skeletal)

final_plot <- plot_grid(
  four_panels,
  shared_legend,
  ncol       = 2,
  rel_widths = c(4, 0.6)
)

print(final_plot)

ggsave(
  filename    = "TMOS_4panel_UMAP.pdf",
  plot        = final_plot,
  device      = "pdf",
  path        = file.path(TMOS_DIR, "Clean/fig1"),
  width       = 14,
  height      = 12,
  useDingbats = FALSE
)

marker_list <- list(
  T_NK_Lymphocytes    = c("CD3D", "CD3E", "NKG7"),
  Myeloid             = c("LST1", "TYROBP", "FCGR3A"),
  B_Cells             = c("MS4A1", "CD79A", "IGHM"),
  Fibroblast_Stromal  = c("COL1A1", "DCN", "LUM"),
  Smooth_Muscle       = c("ACTA2", "TAGLN", "MYH11"),
  Endothelial         = c("CDH5", "VWF", "CLDN5"),
  Cardiomyocytes      = c("ACTC1", "TNNT2", "TNNI3")
)

markers_ordered <- unlist(marker_list, use.names = FALSE)
markers_ordered <- markers_ordered[markers_ordered %in% rownames(heart)]

celltype_order <- c(
  "T/NK Lymphocytes",
  "Myeloid",
  "B Cells",
  "Fibroblast/Stromal",
  "Smooth Muscle",
  "Endothelial",
  "Cardiomyocytes"
)

heart$cell_type_unified <- factor(
  heart$cell_type_unified,
  levels = rev(celltype_order)
)

Idents(heart) <- "cell_type_unified"

byr_cols <- c("#4FA3D9", "#FFF2A6", "#F15A4A")

dotplot_heart <- DotPlot(
  heart,
  features = markers_ordered,
  assay    = "RNA",
  dot.scale = 6
) +
  scale_color_gradientn(colors = byr_cols) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y     = element_text(size = 10),
    legend.position = "right",
    axis.line       = element_blank(),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
    plot.margin     = margin(8, 8, 8, 8)
  ) +
  labs(
    x     = NULL,
    y     = NULL,
    color = "Average expression",
    size  = "% cells expressing"
  )

dotplot_heart

ggsave(
  filename    = "DotPlot_Heart_CellType_BYR.pdf",
  plot        = dotplot_heart,
  device      = cairo_pdf,
  path        = file.path(TMOS_DIR, "Clean/fig1"),
  width       = 7.5,
  height      = 3
)

marker_list_skeletal <- list(
  `T/NK Lymphocytes`    = c("CD3D", "CD3E", "NKG7"),
  Myeloid               = c("LST1", "TYROBP", "FCGR3A"),
  `B Cells`             = c("MS4A1", "CD79A", "IGHM"),
  `Fibroblast/Stromal`  = c("COL1A1", "DCN", "LUM"),
  `Smooth Muscle`       = c("ACTA2", "TAGLN", "MYH11"),
  Endothelial           = c("CDH5", "VWF", "CLDN5"),
  `Skeletal Muscle`     = c("TTN", "MB", "TNNT3"),
  `Myogenic Progenitor` = c("PAX7", "MYF5", "MYOD1"),
  Cycling               = c("MKI67", "TOP2A", "PCNA")
)

markers_skeletal <- unlist(marker_list_skeletal, use.names = FALSE)
markers_skeletal <- markers_skeletal[markers_skeletal %in% rownames(skeletal)]

celltype_order_skeletal <- c(
  "T/NK Lymphocytes",
  "Myeloid",
  "B Cells",
  "Fibroblast/Stromal",
  "Smooth Muscle",
  "Endothelial",
  "Skeletal Muscle",
  "Myogenic Progenitor",
  "Cycling"
)

skeletal$cell_type_unified <- factor(
  skeletal$cell_type_unified,
  levels = rev(celltype_order_skeletal)
)

Idents(skeletal) <- "cell_type_unified"

byr_cols <- c("#4FA3D9", "#FFF2A6", "#F15A4A")

dotplot_skeletal <- DotPlot(
  skeletal,
  features  = markers_skeletal,
  assay     = "RNA",
  dot.scale = 6
) +
  scale_color_gradientn(colors = byr_cols) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y     = element_text(size = 10),
    legend.position = "right",
    axis.line       = element_blank(),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
    plot.margin     = margin(8, 8, 8, 8)
  ) +
  labs(
    x     = NULL,
    y     = NULL,
    color = "Average expression",
    size  = "% cells expressing"
  )

dotplot_skeletal

ggsave(
  filename = "DotPlot_Skeletal_CellType_BYR.pdf",
  plot     = dotplot_skeletal,
  device   = cairo_pdf,
  path     = file.path(TMOS_DIR, "Clean/fig1"),
  width    = 10,
  height   = 3
)

marker_list_pbmc <- list(
  `T/NK Lymphocytes` = c("CD3D", "CD3E", "NKG7"),
  Myeloid            = c("LYZ", "S100A8", "CD14"),
  `B Cells`          = c("MS4A1", "CD79A", "IGHM")
)

markers_pbmc <- unlist(marker_list_pbmc, use.names = FALSE)
markers_pbmc <- markers_pbmc[markers_pbmc %in% rownames(pbmc)]

celltype_order_pbmc <- c(
  "T/NK Lymphocytes",
  "Myeloid",
  "B Cells"
)

pbmc$cell_type_unified <- factor(
  pbmc$cell_type_unified,
  levels = rev(celltype_order_pbmc)
)

Idents(pbmc) <- "cell_type_unified"

dotplot_pbmc <- DotPlot(
  pbmc,
  features  = markers_pbmc,
  assay     = "RNA",
  dot.scale = 6
) +
  scale_color_gradientn(colors = byr_cols) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y     = element_text(size = 10),
    legend.position = "right",
    axis.line       = element_blank(),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
    plot.margin     = margin(8, 8, 8, 8)
  ) +
  labs(
    x     = NULL,
    y     = NULL,
    color = "Average expression",
    size  = "% cells expressing"
  )

dotplot_pbmc

ggsave(
  filename = "DotPlot_PBMC_CellType_BYR.pdf",
  plot     = dotplot_pbmc,
  device   = cairo_pdf,
  path     = file.path(TMOS_DIR, "Clean/fig1"),
  width    = 6,
  height   = 2
)

heart_paired_hs <- subset(heart_tmos,
                          sample_id %in% c("4352_myocarditis_S12_L001",
                                           "4420_myocarditis_S3_L001"))

skeletal_paired_hs <- subset(skeletal_tmos,
                             sample_id %in% c("4352_myositis_S11_L001",
                                              "4420_myositis_S4_L001"))

library(DESeq2)

heart_paired_hs$tissue    <- "Heart"
skeletal_paired_hs$tissue <- "Skeletal"

heart_paired_hs$patient <- ifelse(
  grepl("4352", heart_paired_hs@meta.data$sample_id), "4352", "4420"
)
skeletal_paired_hs$patient <- ifelse(
  grepl("4352", skeletal_paired_hs@meta.data$sample_id), "4352", "4420"
)

hs_paired <- merge(
  heart_paired_hs,
  skeletal_paired_hs,
  add.cell.ids = c("Heart", "Skeletal")
)

table(hs_paired$tissue, hs_paired$patient)
table(hs_paired$tissue, hs_paired$cell_type_unified)

library(fgsea)
library(msigdbr)
library(openxlsx)

celltypes_to_test <- c(
  "T/NK Lymphocytes",
  "Myeloid",
  "Endothelial",
  "Fibroblast/Stromal",
  "Smooth Muscle",
  "B Cells"
)

run_pseudobulk_de <- function(seurat_obj, celltype) {

  cat("\nRunning:", celltype, "\n")

  sub <- subset(seurat_obj, cell_type_unified == celltype)

  counts <- AggregateExpression(
    sub,
    group.by      = c("patient", "tissue"),
    assays        = "RNA",
    return.seurat = FALSE
  )$RNA

  col_meta <- data.frame(
    sample    = colnames(counts),
    patient   = sub("_Heart|_Skeletal", "", colnames(counts)),
    tissue    = ifelse(grepl("Heart", colnames(counts)), "Heart", "Skeletal"),
    row.names = colnames(counts)
  )

  cat("Pseudobulk samples:\n")
  print(col_meta)

  if (sum(col_meta$tissue == "Heart") < 2 |
      sum(col_meta$tissue == "Skeletal") < 2) {
    cat("Skipping", celltype, "— insufficient replicates\n")
    return(NULL)
  }

  dds <- DESeqDataSetFromMatrix(
    countData = round(counts),
    colData   = col_meta,
    design    = ~ patient + tissue
  )

  dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
  dds <- DESeq(dds)

  res <- results(
    dds,
    contrast = c("tissue", "Heart", "Skeletal"),
    alpha    = 0.05
  )

  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    arrange(padj) %>%
    mutate(
      cell_type = celltype,
      direction = ifelse(log2FoldChange > 0, "Heart", "Skeletal")
    )

  return(res_df)
}

de_results <- lapply(celltypes_to_test, function(ct) {
  tryCatch(
    run_pseudobulk_de(hs_paired, ct),
    error = function(e) { cat("Error in", ct, ":", conditionMessage(e), "\n"); return(NULL) }
  )
})
names(de_results) <- celltypes_to_test

lapply(celltypes_to_test, function(ct) {
  res <- de_results[[ct]]
  if (is.null(res)) return(NULL)
  sig <- res %>% filter(padj < 0.05, abs(log2FoldChange) > 1)
  cat(ct, "— significant DEGs:", nrow(sig),
      "(", sum(sig$direction == "Heart"), "up in Heart,",
      sum(sig$direction == "Skeletal"), "up in Skeletal )\n")
})

de_path <- file.path(TMOS_DIR, "Clean/fig1/paired_de/")

for (ct in celltypes_to_test) {
  if (!is.null(de_results[[ct]])) {
    write.csv(
      de_results[[ct]],
      file      = paste0(de_path, "Pseudobulk_DE_", gsub("/| ", "_", ct), "_Heart_vs_Skeletal.csv"),
      row.names = FALSE
    )
  }
}

hallmark_sets  <- msigdbr(species = "Homo sapiens", category = "H")
gene_sets_list <- split(hallmark_sets$gene_symbol, hallmark_sets$gs_name)
cat("Total Hallmark gene sets:", length(gene_sets_list), "\n")

run_gsea_fgsea_full <- function(res_df, celltype) {

  cat("\nRunning GSEA for:", celltype, "\n")

  ranked <- res_df %>%
    filter(!is.na(pvalue), !is.na(log2FoldChange)) %>%
    mutate(rank_metric = sign(log2FoldChange) * -log10(pvalue)) %>%
    arrange(desc(rank_metric)) %>%
    distinct(gene, .keep_all = TRUE)

  gene_ranks <- setNames(ranked$rank_metric, ranked$gene)

  set.seed(42)
  suppressWarnings(
    capture.output(
      fgsea_res <- fgsea(
        pathways    = gene_sets_list,
        stats       = gene_ranks,
        minSize     = 10,
        maxSize     = 500,
        nPermSimple = 10000,
        nproc       = 1
      )
    )
  )

  fgsea_res <- as.data.frame(fgsea_res) %>%
    mutate(
      cell_type     = celltype,
      direction     = ifelse(NES > 0, "Heart", "Skeletal"),
      sig_label     = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE         ~ ""
      ),
      pathway_clean = gsub("HALLMARK_", "", pathway),
      pathway_clean = gsub("_", " ", pathway_clean)
    )

  return(fgsea_res)
}

gsea_results_full <- lapply(celltypes_to_test, function(ct) {
  tryCatch(
    run_gsea_fgsea_full(de_results[[ct]], ct),
    error = function(e) { cat("Error in", ct, ":", conditionMessage(e), "\n"); return(NULL) }
  )
})
names(gsea_results_full) <- celltypes_to_test

wb <- createWorkbook()

for (ct in celltypes_to_test) {
  if (!is.null(gsea_results_full[[ct]])) {
    sheet_name <- gsub("/", "_", ct)
    addWorksheet(wb, sheet_name)
    gsea_results_full[[ct]] %>%
      select(-leadingEdge) %>%
      arrange(padj) %>%
      writeData(wb, sheet_name, .)
  }
}

saveWorkbook(
  wb,
  file      = paste0(de_path, "GSEA_Hallmark_AllCellTypes_Heart_vs_Skeletal.xlsx"),
  overwrite = TRUE
)
cat("Excel saved\n")

gsea_combined_full <- bind_rows(gsea_results_full) %>%
  filter(!is.na(NES))

tmos_relevant <- c(
  "INTERFERON GAMMA RESPONSE",
  "INTERFERON ALPHA RESPONSE",
  "INFLAMMATORY RESPONSE",
  "TNFA SIGNALING VIA NFKB",
  "IL6 JAK STAT3 SIGNALING",
  "IL2 STAT5 SIGNALING",
  "ALLOGRAFT REJECTION",
  "COMPLEMENT",
  "APOPTOSIS",
  "P53 PATHWAY",
  "HYPOXIA",
  "OXIDATIVE PHOSPHORYLATION",
  "REACTIVE OXYGEN SPECIES PATHWAY",
  "EPITHELIAL MESENCHYMAL TRANSITION",
  "COAGULATION",
  "MTORC1 SIGNALING",
  "UNFOLDED PROTEIN RESPONSE",
  "ANGIOGENESIS",
  "E2F TARGETS",
  "G2M CHECKPOINT"
)

sig_pathways_2plus <- gsea_combined_full %>%
  filter(padj < 0.05) %>%
  group_by(pathway_clean) %>%
  summarise(n_sig = n()) %>%
  filter(n_sig >= 2) %>%
  pull(pathway_clean)

final_pathways <- intersect(sig_pathways_2plus, tmos_relevant)
cat("\nFinal pathways for heatmap:", length(final_pathways), "\n")
print(final_pathways)

gsea_plot_df <- gsea_combined_full %>%
  filter(pathway_clean %in% final_pathways) %>%
  mutate(
    direction = ifelse(NES > 0, "Heart", "Skeletal"),
    sig_label = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  )

gsea_plot_df$sig_label[is.na(gsea_plot_df$sig_label)] <- ""

immune_celltypes  <- c("T/NK Lymphocytes", "Myeloid", "B Cells")
stromal_celltypes <- c("Endothelial", "Fibroblast/Stromal", "Smooth Muscle")

pathway_order <- gsea_plot_df %>%
  group_by(pathway_clean) %>%
  summarise(mean_NES = mean(NES, na.rm = TRUE)) %>%
  arrange(desc(mean_NES)) %>%
  pull(pathway_clean)

gsea_theme <- theme_bw(base_size = 12) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y     = element_text(size = 11),
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid      = element_blank(),
    legend.position = "right",
    legend.title    = element_text(size = 11),
    legend.text     = element_text(size = 10),
    plot.title      = element_text(hjust = 0.5, size = 13),
    plot.caption    = element_text(size = 9, hjust = 0),
    plot.margin     = margin(8, 8, 8, 8)
  )

gsea_fill <- scale_fill_gradient2(
  low      = "#4FA3D9",
  mid      = "white",
  high     = "#F15A4A",
  midpoint = 0,
  limits   = c(-3, 3),
  oob      = scales::squish,
  name     = "NES"
)

p_immune <- gsea_plot_df %>%
  filter(cell_type %in% immune_celltypes) %>%
  mutate(
    cell_type     = factor(cell_type, levels = immune_celltypes),
    pathway_clean = factor(pathway_clean, levels = pathway_order)
  ) %>%
  ggplot(aes(x = cell_type, y = pathway_clean, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_label), size = 4.5, vjust = 0.75, color = "black") +
  gsea_fill +
  gsea_theme +
  labs(
    x       = NULL,
    y       = NULL,
    title   = "Immune compartment",
    caption = "* FDR < 0.05   ** FDR < 0.01   *** FDR < 0.001\nRed = enriched in Heart; Blue = enriched in Skeletal"
  )

p_stromal <- gsea_plot_df %>%
  filter(cell_type %in% stromal_celltypes) %>%
  mutate(
    cell_type     = factor(cell_type, levels = stromal_celltypes),
    pathway_clean = factor(pathway_clean, levels = pathway_order)
  ) %>%
  ggplot(aes(x = cell_type, y = pathway_clean, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_label), size = 4.5, vjust = 0.75, color = "black") +
  gsea_fill +
  gsea_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  labs(
    x       = NULL,
    y       = NULL,
    title   = "Stromal compartment",
    caption = ""
  )

p_combined <- p_immune + p_stromal +
  plot_layout(widths = c(3, 3), guides = "collect") &
  theme(legend.position = "right")

print(p_combined)

ggsave(
  filename = "GSEA_Hallmark_NES_Immune_vs_Stromal_Split.pdf",
  plot     = p_combined,
  device   = cairo_pdf,
  path     = de_path,
  width    = 7,
  height   = 6.5
)

reactome_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
gene_sets_list <- split(reactome_sets$gene_symbol, reactome_sets$gs_name)
cat("Total Reactome gene sets:", length(gene_sets_list), "\n")

run_gsea_fgsea_full <- function(res_df, celltype) {

  cat("\nRunning GSEA (Reactome) for:", celltype, "\n")

  ranked <- res_df %>%
    filter(!is.na(pvalue), !is.na(log2FoldChange)) %>%
    mutate(rank_metric = sign(log2FoldChange) * -log10(pvalue)) %>%
    arrange(desc(rank_metric)) %>%
    distinct(gene, .keep_all = TRUE)

  gene_ranks <- setNames(ranked$rank_metric, ranked$gene)

  set.seed(42)
  suppressWarnings(
    capture.output(
      fgsea_res <- fgsea(
        pathways    = gene_sets_list,
        stats       = gene_ranks,
        minSize     = 15,
        maxSize     = 500,
        nPermSimple = 10000,
        nproc       = 1
      )
    )
  )

  fgsea_res <- as.data.frame(fgsea_res) %>%
    mutate(
      cell_type     = celltype,
      direction     = ifelse(NES > 0, "Heart", "Skeletal"),
      sig_label     = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE         ~ ""
      ),
      pathway_clean = gsub("REACTOME_", "", pathway),
      pathway_clean = gsub("_", " ", pathway_clean),
      pathway_clean = stringr::str_to_title(pathway_clean)
    )

  return(fgsea_res)
}

gsea_results_full <- lapply(celltypes_to_test, function(ct) {
  tryCatch(
    run_gsea_fgsea_full(de_results[[ct]], ct),
    error = function(e) { cat("Error in", ct, ":", conditionMessage(e), "\n"); return(NULL) }
  )
})
names(gsea_results_full) <- celltypes_to_test

wb <- createWorkbook()

for (ct in celltypes_to_test) {
  if (!is.null(gsea_results_full[[ct]])) {
    sheet_name <- substr(gsub("/", "_", ct), 1, 31)

    addWorksheet(wb, sheet_name)

    data_to_write <- gsea_results_full[[ct]] %>%
      as.data.frame() %>%
      dplyr::select(-leadingEdge) %>%
      arrange(padj)

    writeData(wb, sheet_name, data_to_write)
  }
}

saveWorkbook(wb, file = paste0(de_path, "GSEA_Reactome_AllCellTypes.xlsx"), overwrite = TRUE)

res_tnk <- de_results[["T/NK Lymphocytes"]]

ranked_tnk <- res_tnk %>%
  filter(!is.na(pvalue), !is.na(log2FoldChange)) %>%
  mutate(rank_metric = sign(log2FoldChange) * -log10(pvalue)) %>%
  arrange(desc(rank_metric)) %>%
  distinct(gene, .keep_all = TRUE)

gene_ranks_tnk <- setNames(ranked_tnk$rank_metric, ranked_tnk$gene)

make_gsea_plot <- function(p_id, p_clean, nes, fdr) {
  plotEnrichment(gene_sets_list[[p_id]], gene_ranks_tnk) +
    labs(
      title    = p_clean,
      subtitle = paste0("NES: ", round(nes, 3), " | FDR: ", formatC(fdr, format = "e", digits = 2)),
      x = "Rank in Gene List", y = "Enrichment Score"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title    = element_text(face="bold", size=11, hjust=0.5),
      plot.subtitle = element_text(size=9, hjust=0.5, color="grey30"),
      panel.grid    = element_blank()
    )
}

top3_heart <- gsea_results_full[["T/NK Lymphocytes"]] %>%
  filter(padj < 0.05, NES > 0) %>%
  slice_max(order_by = NES, n = 3)

heart_plots <- list()
for (i in 1:nrow(top3_heart)) {
  heart_plots[[i]] <- make_gsea_plot(top3_heart$pathway[i], top3_heart$pathway_clean[i],
                                     top3_heart$NES[i], top3_heart$padj[i])
}

graphics.off()
if(length(heart_plots) > 0) {
  p_heart_final <- wrap_plots(heart_plots, ncol = 1) +
    plot_annotation(title = "Top 3 Significant Heart-Enriched Pathways (T/NK)",
                    theme = theme(plot.title = element_text(face="bold", size=14, hjust=0.5)))

  pdf(file.path(de_path, "GSEA_TNK_Top3_Heart_High.pdf"), width = 4, height = 11)
  print(p_heart_final)
  dev.off()
  cat("Heart-high plots saved.\n")
}

library(ggrepel)
library(stringr)

padj_cut <- 0.05
lfc_cut  <- 0.58

col_heart    <- "#D95F02"
col_skeletal <- "#1B9E77"

summary_counts <- lapply(celltypes_to_test, function(ct) {
  res <- de_results[[ct]]
  if (is.null(res)) return(NULL)
  data.frame(
    CellType    = ct,
    Heart_Up    = sum(res$padj < padj_cut & res$log2FoldChange >  lfc_cut, na.rm = TRUE),
    Skeletal_Up = sum(res$padj < padj_cut & res$log2FoldChange < -lfc_cut, na.rm = TRUE)
  )
})

plot_df <- bind_rows(summary_counts) %>%
  pivot_longer(
    cols      = c(Heart_Up, Skeletal_Up),
    names_to  = "Tissue",
    values_to = "Count"
  ) %>%
  mutate(
    DisplayCount = if_else(Tissue == "Skeletal_Up", -Count, Count),
    Tissue       = factor(Tissue, levels = c("Skeletal_Up", "Heart_Up"))
  )

p_mirror <- ggplot(
  plot_df,
  aes(x = reorder(CellType, abs(DisplayCount)), y = DisplayCount, fill = Tissue)
) +
  geom_col(width = 0.8, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.8) +
  geom_text(
    aes(label = abs(DisplayCount)),
    hjust    = ifelse(plot_df$DisplayCount >= 0, -0.3, 1.3),
    size     = 4,
    fontface = "bold"
  ) +
  scale_y_continuous(
    labels = abs,
    expand = expansion(mult = c(0.25, 0.25))
  ) +
  scale_fill_manual(
    values = c("Heart_Up" = col_heart, "Skeletal_Up" = col_skeletal),
    labels = c("Heart_Up" = "Heart",   "Skeletal_Up" = "Skeletal")
  ) +
  coord_flip() +
  theme_classic(base_size = 14) +
  theme(
    panel.border         = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.line            = element_blank(),
    axis.text.y          = element_text(face = "bold", color = "black"),
    legend.position      = "top",
    legend.title         = element_text(face = "bold"),
    panel.grid.major.x   = element_line(color = "grey92", linetype = "dashed")
  ) +
  labs(
    title    = "DE Summary: Heart vs Skeletal",
    subtitle = paste0("padj < ", padj_cut, " | |log2FC| > ", lfc_cut),
    x        = NULL,
    y        = "Number of enriched genes",
    fill     = "Enriched in:"
  )

print(p_mirror)

ggsave(
  filename = "DEG_Summary_Mirror_Plot_Heart_vs_Skeletal.pdf",
  plot     = p_mirror,
  device   = cairo_pdf,
  path     = de_path,
  width    = 5,
  height   = 5
)

tnk_stats <- de_results[["T/NK Lymphocytes"]] %>%
  filter(gene %in% c("NGF", "BRAF")) %>%
  dplyr::select(gene, log2FoldChange, padj)

sub_tnk <- subset(hs_paired, cell_type_unified == "T/NK Lymphocytes")

counts_tnk <- AggregateExpression(
  sub_tnk,
  group.by = c("patient", "tissue"),
  assays = "RNA",
  return.seurat = FALSE
)$RNA

col_meta_tnk <- data.frame(
  sample  = colnames(counts_tnk),
  patient = sub("_Heart|_Skeletal", "", colnames(counts_tnk)),
  tissue  = ifelse(grepl("Heart", colnames(counts_tnk)), "Heart", "Skeletal"),
  row.names = colnames(counts_tnk)
)

dds_temp <- DESeqDataSetFromMatrix(
  countData = round(counts_tnk),
  colData = col_meta_tnk,
  design = ~patient + tissue
)
vsd_tnk <- vst(dds_temp, blind = FALSE)
vst_counts <- assay(vsd_tnk)

plot_df <- as.data.frame(t(vst_counts[c("NGF", "BRAF"), ])) %>%
  tibble::rownames_to_column("sample") %>%
  left_join(col_meta_tnk, by = "sample") %>%
  tidyr::pivot_longer(cols = c("NGF", "BRAF"), names_to = "gene", values_to = "Expression") %>%
  left_join(tnk_stats, by = "gene") %>%
  mutate(
    tissue = factor(tissue, levels = c("Skeletal", "Heart")),
    stat_label = paste0("log2FC: ", round(log2FoldChange, 2),
                        "\nFDR: ", formatC(padj, format = "e", digits = 1))
  )

p_tnk_final <- ggplot(plot_df, aes(x = tissue, y = Expression, fill = tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.5, lwd = 0.7) +
  geom_point(position = position_jitter(width = 0.1), alpha = 0.4, size = 1.5) +
  facet_wrap(~gene, scales = "free_y") +
  geom_text(data = distinct(plot_df, gene, stat_label),
            aes(label = stat_label),
            x = 1.5, y = Inf, vjust = 1.5, size = 3.5,
            fontface = "italic", inherit.aes = FALSE) +
  scale_fill_manual(values = c("Heart" = "#D95F02", "Skeletal" = "#1B9E77")) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 13),
    panel.grid       = element_blank(),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 1),
    axis.text        = element_text(color = "black"),
    axis.title.x     = element_blank(),
    legend.position  = "none"
  ) +
  labs(y = "VST Normalized Expression", title = "T/NK Lymphocytes: NGF & BRAF")

print(p_tnk_final)

ggsave(
  filename = "Boxplot_TNK_NGF_BRAF_Final.pdf",
  plot     = p_tnk_final,
  device   = cairo_pdf,
  path     = de_path,
  width    = 4.5,
  height   = 3.5
)

library(writexl)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")

col_heart <- "#D95F02"
col_skel  <- "#1B9E77"

short_names <- c(
  "Effector memory CD8 T cells"   = "EM CD8",
  "Terminal effector CD8 T cells" = "TE CD8",
  "Central memory CD8 T cells"    = "CM CD8",
  "Naive CD8 T cells"             = "Naive CD8",
  "Terminal effector CD4 T cells" = "TE CD4",
  "Naive CD4 T cells"             = "Naive CD4",
  "T regulatory cells"            = "Treg",
  "Th1 cells"                     = "Th1",
  "Th1/Th17 cells"                = "Th1/Th17",
  "Th17 cells"                    = "Th17",
  "Th2 cells"                     = "Th2",
  "Follicular helper T cells"     = "Tfh",
  "MAIT cells"                    = "MAIT",
  "Natural killer cells"          = "NK",
  "Vd2 gd T cells"                = "Vδ2 γδ T",
  "Non-Vd2 gd T cells"            = "Non-Vδ2 γδ T"
)

relab <- function(x) {
  out <- unname(short_names[x])
  ifelse(is.na(out), x, out)
}

bt <- theme_classic(base_size = 11) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        strip.background = element_blank(),
        strip.text.y = element_text(face = "bold", size = 9, angle = 0, hjust = 0),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7),
        plot.margin = margin(5, 5, 5, 5))

pdelta <- read_excel(file.path(out_dir, "R2.1_TNK_states_summary.xlsx"),
                     sheet = "Paired_heart_minus_skel") %>%
  dplyr::filter(signature %in% c("Cytotoxicity", "Exhaustion")) %>%
  dplyr::mutate(monaco_fine = relab(monaco_fine)) %>%
  dplyr::select(patient, monaco_fine, signature, heart, skeletal, delta)

ct_order <- pdelta %>% dplyr::filter(signature == "Cytotoxicity") %>%
  dplyr::group_by(monaco_fine) %>% dplyr::summarise(m = mean(delta), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(m)) %>% dplyr::pull(monaco_fine)
lim <- max(abs(pdelta$delta))

p_hm <- pdelta %>%
  dplyr::mutate(monaco_fine = factor(monaco_fine, levels = ct_order),
                signature = factor(signature, levels = c("Cytotoxicity", "Exhaustion"))) %>%
  ggplot(aes(monaco_fine, patient, fill = delta)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  facet_grid(signature ~ .) +
  scale_fill_gradient2(low = col_skel, mid = "white", high = col_heart, midpoint = 0,
                       limits = c(-lim, lim), name = "Δ score\n(heart −\nskeletal)") +
  labs(x = NULL, y = NULL) +
  bt

comp <- read_excel(file.path(out_dir, "TNK_state_scores_heart_paired.xlsx"),
                   sheet = "Paired_composition") %>%
  dplyr::mutate(patient = paste("Patient", patient_id),
                monaco_fine = relab(monaco_fine)) %>%
  dplyr::select(patient, tissue, monaco_fine, prop) %>%
  tidyr::complete(patient, tissue, monaco_fine, fill = list(prop = 0)) %>%
  tidyr::pivot_wider(names_from = tissue, values_from = prop) %>%
  dplyr::mutate(delta = heart - skeletal) %>%
  dplyr::filter(monaco_fine %in% ct_order)

lim_c <- max(abs(comp$delta))

p_comp <- comp %>%
  dplyr::mutate(monaco_fine = factor(monaco_fine, levels = ct_order)) %>%
  ggplot(aes(monaco_fine, patient, fill = delta)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  facet_grid("Composition" ~ .) +
  scale_fill_gradient2(low = col_skel, mid = "white", high = col_heart, midpoint = 0,
                       limits = c(-lim_c, lim_c), name = "Δ % of T/NK\n(heart −\nskeletal)") +
  labs(x = NULL, y = NULL) +
  bt +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

fig_paired <- (p_comp / p_hm) +
  plot_layout(heights = c(1, 2)) +
  plot_annotation(title = "Heart minus skeletal muscle T/NK cells (paired TMOS, n = 2)",
                  theme = theme(plot.title = element_text(face = "bold", size = 11)))
fig_paired

ggsave(file.path(out_dir, "Paired_TNK_composition_states_heart_minus_skeletal.pdf"), fig_paired,
       width = 6.5, height = 3, device = cairo_pdf)

write_xlsx(list(Composition = comp, State_scores = pdelta),
           file.path(out_dir, "Paired_TNK_composition_states_heart_minus_skeletal.xlsx"))

library(CellChat)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")

col_heart <- "#D95F02"
col_skel  <- "#1B9E77"

short_names <- c(
  "Effector memory CD8 T cells"   = "EM CD8",
  "Terminal effector CD8 T cells" = "TE CD8",
  "Central memory CD8 T cells"    = "CM CD8",
  "Naive CD8 T cells"             = "Naive CD8",
  "Terminal effector CD4 T cells" = "TE CD4",
  "Naive CD4 T cells"             = "Naive CD4",
  "T regulatory cells"            = "Treg",
  "Th1 cells"                     = "Th1",
  "Th1/Th17 cells"                = "Th1/Th17",
  "Th17 cells"                    = "Th17",
  "Th2 cells"                     = "Th2",
  "Follicular helper T cells"     = "Tfh",
  "MAIT cells"                    = "MAIT",
  "Natural killer cells"          = "NK",
  "Vd2 gd T cells"                = "Vδ2 γδ T",
  "Non-Vd2 gd T cells"            = "Non-Vδ2 γδ T"
)
relab <- function(x) {
  out <- unname(short_names[x])
  ifelse(is.na(out), x, out)
}

non_immune <- c("Endothelial", "Fibroblast/Stromal", "Smooth muscle/Mural", "Parenchymal")
compartment <- function(x) dplyr::case_when(
  x %in% non_immune ~ "Stromal/vascular",
  x == "Myeloid"    ~ "Myeloid",
  x == "B cells"    ~ "B cells",
  TRUE              ~ "T/NK")
comp_cols <- c(`Stromal/vascular` = "#7f7f7f", Myeloid = "#E69F00",
               `B cells` = "#0072B2", `T/NK` = "#b30000")

bt <- theme_classic(base_size = 11) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        plot.title = element_text(face = "bold", size = 11),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7))

cc_heart <- readRDS(file.path(out_dir, "CellChat_heart_paired.rds"))
cc_skel  <- readRDS(file.path(out_dir, "CellChat_skeletal_paired.rds"))

common <- setdiff(intersect(levels(cc_heart@idents), levels(cc_skel@idents)), "Parenchymal")

comm <- dplyr::bind_rows(
  subsetCommunication(cc_heart) %>% dplyr::mutate(tissue = "Heart"),
  subsetCommunication(cc_skel)  %>% dplyr::mutate(tissue = "Skeletal muscle")) %>%
  dplyr::mutate(source = as.character(source), target = as.character(target)) %>%
  dplyr::filter(source %in% common, target %in% common)

grp_order <- relab(c(intersect(c(non_immune, "Myeloid", "B cells"), common),
                     sort(setdiff(common, c(non_immune, "Myeloid", "B cells")))))

pair_w <- comm %>% dplyr::group_by(tissue, source, target) %>%
  dplyr::summarise(w = sum(prob), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = tissue, values_from = w, values_fill = 0) %>%
  tidyr::complete(source = common, target = common, fill = list(Heart = 0, `Skeletal muscle` = 0)) %>%
  dplyr::mutate(delta  = Heart - `Skeletal muscle`,
                source = factor(relab(source), levels = grp_order),
                target = factor(relab(target), levels = grp_order))
lim <- max(abs(pair_w$delta))

pF <- ggplot(pair_w, aes(target, source, fill = delta)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  coord_fixed() +
  scale_fill_gradient2(low = col_skel, mid = "white", high = col_heart, midpoint = 0,
                       limits = c(-lim, lim), name = "Heart −\nmuscle") +
  labs(x = "Receiver", y = "Sender",
       title = "Differential interaction strength (heart − skeletal muscle)") +
  bt + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
             axis.text.y = element_text(size = 9))
pF

roles <- dplyr::full_join(
  comm %>% dplyr::group_by(tissue, group = source) %>% dplyr::summarise(out = sum(prob), .groups = "drop"),
  comm %>% dplyr::group_by(tissue, group = target) %>% dplyr::summarise(inc = sum(prob), .groups = "drop"),
  by = c("tissue", "group")) %>%
  dplyr::mutate(dplyr::across(c(out, inc), ~ tidyr::replace_na(.x, 0))) %>%
  tidyr::pivot_wider(names_from = tissue, values_from = c(out, inc), values_fill = 0) %>%
  dplyr::mutate(d_out = out_Heart - `out_Skeletal muscle`,
                d_in  = inc_Heart - `inc_Skeletal muscle`,
                comp  = compartment(group),
                group = relab(group))

pG <- ggplot(roles, aes(d_in, d_out, colour = comp)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = group), size = 3, seed = 1, show.legend = FALSE,
                  max.overlaps = Inf, box.padding = 0.4, point.padding = 0.25,
                  min.segment.length = 0, segment.colour = "grey60", force = 2) +
  scale_colour_manual(values = comp_cols, name = NULL) +
  labs(x = "Δ incoming strength (heart − muscle)", y = "Δ outgoing strength (heart − muscle)",
       title = "Change in signalling role per cell group") +
  bt + theme(aspect.ratio = 1, legend.position = "bottom")
pG

ggsave(file.path(out_dir, "CellChat_F_diff_heatmap.pdf"), pF, width = 5, height = 5, device = cairo_pdf)
ggsave(file.path(out_dir, "CellChat_G_roles.pdf"),        pG, width = 5, height = 5, device = cairo_pdf)
