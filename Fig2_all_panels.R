if (!exists("TMOS_DIR")) source(file.path("config", "paths.R"))

library(Seurat)
library(dplyr)
library(tibble)
library(writexl)
library(MAST)

obj_path <- file.path(TMOS_DIR, "Clean/fig2/tnk_clean.rds")

outdir <- file.path(TMOS_DIR, "Clean/fig2/Heart_TNK cells")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

outfile <- file.path(outdir, "TNK_DE_MAST_MCMSMG_vs_MC_institutionAdjusted.xlsx")

tnk_clean <- readRDS(obj_path)
DefaultAssay(tnk_clean) <- "RNA"

stopifnot(all(c("m_group", "institution") %in% colnames(tnk_clean@meta.data)))

keep_groups <- c("MC", "MC+MS+MG")
tnk_de <- subset(tnk_clean, subset = m_group %in% keep_groups)

tnk_de$m_group <- factor(tnk_de$m_group, levels = keep_groups)
Idents(tnk_de) <- "m_group"

print(table(tnk_de$m_group))
print(table(tnk_de$institution, tnk_de$m_group))

de <- FindMarkers(
  tnk_de,
  ident.1 = "MC+MS+MG",
  ident.2 = "MC",
  test.use = "MAST",
  latent.vars = c("institution"),
  min.pct = 0,
  logfc.threshold = 0
)

de_out <- de %>%
  rownames_to_column("gene") %>%
  mutate(
    comparison = "MC+MS+MG_vs_MC",
    group1 = "MC+MS+MG",
    group2 = "MC",
    enriched_in = case_when(
      avg_log2FC > 0  ~ "MC+MS+MG",
      avg_log2FC < 0  ~ "MC",
      TRUE            ~ "Equal"
    )
  ) %>%
  arrange(p_val_adj, desc(abs(avg_log2FC)))

print(table(de_out$enriched_in))

de_sig <- de_out %>%
  filter(p_val_adj < 0.05)

de_sig_fc <- de_out %>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) >= 0.585)

write_xlsx(
  list(
    All_Genes = de_out,
    Significant_padj_lt_0_05 = de_sig,
    Significant_padj_lt_0_05_abslog2FC_ge_0_585 = de_sig_fc
  ),
  path = outfile
)

message("✅ Saved TNK DE Excel to:/n", outfile)

library(readxl)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggrepel)

library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)

indir <- file.path(TMOS_DIR, "Clean/fig2/Heart_TNK cells")

infile <- file.path(indir, "TNK_DE_MAST_MCMSMG_vs_MC_institutionAdjusted.xlsx")

outdir <- indir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

padj_cut <- 0.05
lfc_cut  <- 0.585

de_all <- read_excel(infile, sheet = "All_Genes")

de_all <- de_all %>%
  mutate(gene = str_replace(gene, "//.//.//..*$", ""))

stopifnot(all(c("gene","avg_log2FC","p_val_adj","enriched_in") %in% colnames(de_all)))

de_plot <- de_all %>%
  mutate(
    gene = str_replace(gene, "//.//.//..*$", ""),
    neglog10_padj = -log10(p_val_adj)
  ) %>%
  filter(pct.1 > 0.25 | pct.2 > 0.25) %>%
  mutate(
    direction = case_when(
      p_val_adj < padj_cut & avg_log2FC >  lfc_cut  ~ "MC+MS+MG",
      p_val_adj < padj_cut & avg_log2FC < -lfc_cut  ~ "MC",
      TRUE ~ "NS"
    ),
    sig = p_val_adj < padj_cut & abs(avg_log2FC) >= lfc_cut
  )

de_plot$direction <- factor(
  de_plot$direction,
  levels = c("MC", "MC+MS+MG", "NS")
)

vol_colors <- c(
  "MC"        = "#4682B4",
  "MC+MS+MG"  = "#b30000",
  "NS"        = "grey75"
)

top_labels_p <- de_plot %>%
  filter(direction %in% c("MC","MC+MS+MG")) %>%
  group_by(direction) %>%
  slice_min(order_by = p_val_adj, n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(label_type = "Top10_padj")

top_labels_fc <- de_plot %>%
  filter(direction %in% c("MC","MC+MS+MG"), sig) %>%
  group_by(direction) %>%
  slice_max(order_by = abs(avg_log2FC), n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(label_type = "Top10_abslog2FC")

top_labels <- bind_rows(top_labels_p, top_labels_fc) %>%
  distinct(direction, gene, .keep_all = TRUE)

p_volcano <- ggplot(de_plot, aes(x = avg_log2FC, y = neglog10_padj)) +
  geom_point(aes(color = direction), size = 2.6, alpha = 0.82) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dotted") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dotted") +
  geom_text_repel(
    data = top_labels,
    aes(label = gene),
    size = 3.2,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25
  ) +
  scale_color_manual(values = vol_colors, drop = FALSE) +
  theme_classic(base_size = 13) +
  theme(
    axis.line = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  ) +
  labs(
    title = "TNK MAST DE: MC+MS+MG vs MC",
    subtitle = "Filtered: pct > 0.25 in ≥1 group | Labels: top10 padj + top10 |log2FC| (sig only)",
    x = "avg_log2FC (MC+MS+MG − MC)",
    y = expression(-log[10]("adjusted p-value")),
    color = "Enriched in"
  )

ggsave(
  file.path(outdir, "TNK_MAST_Volcano_MCMSMG_vs_MC_pct0.25_Top10padj_Top10abslog2FC.pdf"),
  plot = p_volcano,
  width = 7.5,
  height = 6,
  device = cairo_pdf
)

genes_up_mcmsmg <- de_all %>%
  mutate(gene = str_replace(gene, "//.//.//..*$", "")) %>%
  filter(p_val_adj < padj_cut, avg_log2FC >  lfc_cut) %>%
  pull(gene) %>% unique()

genes_up_mc <- de_all %>%
  mutate(gene = str_replace(gene, "//.//.//..*$", "")) %>%
  filter(p_val_adj < padj_cut, avg_log2FC < -lfc_cut) %>%
  pull(gene) %>% unique()

cat("Genes up in MC+MS+MG:", length(genes_up_mcmsmg), "/n")
cat("Genes up in MC:", length(genes_up_mc), "/n")

to_entrez <- function(symbols) {
  bitr(symbols,
       fromType = "SYMBOL",
       toType   = "ENTREZID",
       OrgDb    = org.Hs.eg.db) %>%
    distinct(ENTREZID) %>%
    pull(ENTREZID)
}

entrez_mcmsmg <- to_entrez(genes_up_mcmsmg)
entrez_mc     <- to_entrez(genes_up_mc)

run_reactome <- function(entrez_ids) {
  enrichPathway(
    gene          = entrez_ids,
    organism      = "human",
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    readable      = TRUE
  )
}

react_mcmsmg <- if (length(entrez_mcmsmg) >= 10) run_reactome(entrez_mcmsmg) else NULL
react_mc     <- if (length(entrez_mc)     >= 10) run_reactome(entrez_mc)     else NULL

df_mcmsmg <- if (!is.null(react_mcmsmg)) as.data.frame(react_mcmsmg) else data.frame()
df_mc     <- if (!is.null(react_mc))     as.data.frame(react_mc)     else data.frame()

out_xlsx <- file.path(outdir, "TNK_MAST_Reactome_ORA_ByGroup.xlsx")

write_xlsx(
  list(
    Genes_Up_in_MCMSMG = data.frame(gene = genes_up_mcmsmg),
    Genes_Up_in_MC     = data.frame(gene = genes_up_mc),
    Reactome_Up_in_MCMSMG = df_mcmsmg,
    Reactome_Up_in_MC     = df_mc
  ),
  path = out_xlsx
)

message("✅ Saved Reactome ORA Excel to:/n", out_xlsx)

library(scales)

prep_bar_df <- function(df, wrap_width = 55) {
  df %>%
    arrange(p.adjust) %>%
    slice_head(n = 10) %>%
    mutate(
      neglog10_padj = -log10(p.adjust),
      Pathway_wrap  = str_wrap(Description, width = wrap_width),
      Pathway_wrap  = factor(Pathway_wrap, levels = rev(Pathway_wrap))
    )
}

make_bar_gradient <- function(df, title_text, base_color) {

  if (nrow(df) == 0) return(NULL)

  df2 <- prep_bar_df(df)

  low_col  <- alpha(base_color, 0.3)
  high_col <- base_color

  ggplot(df2, aes(x = neglog10_padj, y = Pathway_wrap, fill = FoldEnrichment)) +
    geom_col(width = 0.86) +
    geom_text(
      aes(label = Pathway_wrap),
      x = 0.02, hjust = 0,
      size = 4.2
    ) +
    scale_fill_gradient(
      low  = low_col,
      high = high_col,
      name = "Fold Enrichment"
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line    = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
    ) +
    labs(
      title = title_text,
      x = expression(-log[10]("adjusted p-value")),
      y = NULL
    )
}

col_mc     <- "#4682B4"
col_mcmsmg <- "#b30000"

p_mcmsmg <- make_bar_gradient(
  df_mcmsmg,
  "Reactome ORA — Up in MC+MS+MG",
  col_mcmsmg
)

p_mc <- make_bar_gradient(
  df_mc,
  "Reactome ORA — Up in MC",
  col_mc
)

if (!is.null(p_mcmsmg)) {
  ggsave(
    filename = file.path(outdir, "Reactome_ORA_Top10_Up_in_MCMSMG_gradient.pdf"),
    plot = p_mcmsmg,
    width = 6,
    height = 5,
    device = cairo_pdf
  )
}

if (!is.null(p_mc)) {
  ggsave(
    filename = file.path(outdir, "Reactome_ORA_Top10_Up_in_MC_gradient.pdf"),
    plot = p_mc,
    width = 6,
    height = 5,
    device = cairo_pdf
  )
}

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

library(patchwork)

library(Seurat)
library(dplyr)
library(tibble)
library(edgeR)
library(limma)
library(writexl)
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)
library(ggplot2)
library(ggrepel)
library(stringr)
library(scales)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "pseudobulk")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

padj_cut <- 0.05
lfc_cut  <- 0.585
col_mc   <- "#4682B4"
col_tmos <- "#b30000"

heart <- readRDS(file.path(base_dir, "heart_3232026.rds"))
DefaultAssay(heart) <- "RNA"

tnk <- subset(heart, subset = major_cell_type == "T_NK_lymphocytes" &
                m_group %in% c("MC", "MC+MS+MG"))

pb <- AggregateExpression(tnk, assays = "RNA", group.by = "sample_id",
                          slot = "counts", return.seurat = FALSE)$RNA

meta <- tnk@meta.data %>%
  dplyr::count(sample_id, m_group, institution, name = "n_cells") %>%
  dplyr::mutate(sample_id = as.character(sample_id),
                pb_id     = gsub("_", "-", sample_id),
                pb_id     = ifelse(grepl("^[0-9]", pb_id), paste0("g", pb_id), pb_id),
                grp       = factor(ifelse(m_group == "MC", "MC", "TMOS"), levels = c("MC", "TMOS"))) %>%
  dplyr::filter(n_cells >= 10)
rownames(meta) <- meta$pb_id

stopifnot(all(meta$pb_id %in% colnames(pb)))
table(meta$grp, meta$institution)

counts <- round(as.matrix(pb[, meta$pb_id]))

dge <- DGEList(counts, samples = meta)
dge <- dge[filterByExpr(dge, group = meta$grp), , keep.lib.sizes = FALSE]
dge <- normLibSizes(dge)

design <- model.matrix(~ grp, data = meta)

v <- voom(dge, design)

fit <- eBayes(lmFit(v, design))

res <- topTable(fit, coef = "grpTMOS", number = Inf, sort.by = "P") %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::rename(log2FoldChange = logFC, pvalue = P.Value, padj = adj.P.Val)

sig <- res %>%
  dplyr::filter(padj < padj_cut, abs(log2FoldChange) >= lfc_cut) %>%
  dplyr::mutate(enriched_in = ifelse(log2FoldChange > 0, "TMOS", "MC"))

table(sig$enriched_in)

write_xlsx(list(Sig     = sig,
                Up_TMOS = dplyr::filter(sig, enriched_in == "TMOS"),
                Up_MC   = dplyr::filter(sig, enriched_in == "MC"),
                All     = res,
                Samples = meta),
           file.path(out_dir, "TNK_pseudobulk_limma_voom_TMOS_vs_MC.xlsx"))

de_plot <- res %>%
  dplyr::mutate(neglog10_padj = -log10(padj),
                direction = dplyr::case_when(
                  padj < padj_cut & log2FoldChange >  lfc_cut ~ "TMOS",
                  padj < padj_cut & log2FoldChange < -lfc_cut ~ "MC",
                  TRUE ~ "NS"))
de_plot$direction <- factor(de_plot$direction, levels = c("MC", "TMOS", "NS"))

vol_colors <- c("MC" = col_mc, "TMOS" = col_tmos, "NS" = "grey75")

top_labels <- de_plot %>%
  dplyr::filter(direction %in% c("MC", "TMOS")) %>%
  dplyr::group_by(direction) %>%
  dplyr::slice_min(order_by = padj, n = 10, with_ties = FALSE) %>%
  dplyr::ungroup()

p_volcano <- ggplot(de_plot, aes(x = log2FoldChange, y = neglog10_padj)) +
  geom_point(aes(color = direction), size = 1.8, alpha = 0.8) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dotted") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dotted") +
  geom_text_repel(data = top_labels, aes(label = gene), size = 3.2, max.overlaps = Inf) +
  scale_color_manual(values = vol_colors, drop = FALSE) +
  theme_classic(base_size = 13) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
  labs(title = "TNK pseudobulk DE (limma-voom): TMOS vs MC",
       subtitle = "Sample-level; padj < 0.05, |log2FC| ≥ 0.585",
       x = "log2FC (TMOS − MC)",
       y = expression(-log[10]("adjusted p-value")),
       color = "Enriched in")

ggsave(file.path(out_dir, "TNK_limma_Volcano_TMOS_vs_MC.pdf"),
       plot = p_volcano, width = 7.5, height = 6, device = cairo_pdf)

to_entrez <- function(g) {
  unique(bitr(g, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID)
}

run_ora <- function(genes) {
  if (length(genes) < 10) return(NULL)
  enrichPathway(gene = to_entrez(genes), organism = "human",
                pvalueCutoff = 0.05, pAdjustMethod = "BH", readable = TRUE)
}

up_tmos <- sig$gene[sig$enriched_in == "TMOS"]
up_mc   <- sig$gene[sig$enriched_in == "MC"]

ora_tmos <- run_ora(up_tmos)
ora_mc   <- run_ora(up_mc)

add_fe <- function(df) {
  if (nrow(df) == 0 || "FoldEnrichment" %in% colnames(df)) return(df)
  gr <- sapply(strsplit(df$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  br <- sapply(strsplit(df$BgRatio,   "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  df$FoldEnrichment <- gr / br
  df
}

df_tmos <- add_fe(if (!is.null(ora_tmos)) as.data.frame(ora_tmos) else data.frame())
df_mc   <- add_fe(if (!is.null(ora_mc))   as.data.frame(ora_mc)   else data.frame())

nrow(df_tmos); nrow(df_mc)

write_xlsx(list(Reactome_Up_TMOS = df_tmos,
                Reactome_Up_MC   = df_mc),
           file.path(out_dir, "TNK_Reactome_ORA_limma_TMOS_vs_MC.xlsx"))

prep_bar_df <- function(df, wrap_width = 55, top_n = 15) {
  df %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::mutate(neglog10_padj = -log10(p.adjust),
                  Pathway_wrap  = str_wrap(Description, width = wrap_width),
                  Pathway_wrap  = factor(Pathway_wrap, levels = rev(Pathway_wrap)))
}

make_bar_gradient <- function(df, title_text, base_color) {
  if (nrow(df) == 0) return(NULL)
  df2 <- prep_bar_df(df)
  ggplot(df2, aes(x = neglog10_padj, y = Pathway_wrap, fill = FoldEnrichment)) +
    geom_col(width = 0.86) +
    geom_text(aes(label = Pathway_wrap), x = 0.02, hjust = 0, size = 4.2) +
    scale_fill_gradient(low = alpha(base_color, 0.3), high = base_color,
                        name = "Fold Enrichment") +
    theme_classic(base_size = 14) +
    theme(axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line    = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)) +
    labs(title = title_text,
         x = expression(-log[10]("adjusted p-value")),
         y = NULL)
}

p_tmos <- make_bar_gradient(df_tmos, "Reactome ORA — Up in TMOS", col_tmos)
p_mc   <- make_bar_gradient(df_mc,   "Reactome ORA — Up in MC",   col_mc)

if (!is.null(p_tmos)) ggsave(file.path(out_dir, "Reactome_ORA_Top15_Up_in_TMOS_gradient.pdf"),
                             plot = p_tmos, width = 6, height = 6.5, device = cairo_pdf)
if (!is.null(p_mc))   ggsave(file.path(out_dir, "Reactome_ORA_Top15_Up_in_MC_gradient.pdf"),
                             plot = p_mc, width = 6, height = 6.5, device = cairo_pdf)

terms <- c("MAP kinase activation", "Interleukin-17 signaling")

ora_tmos_all <- enrichPathway(gene = to_entrez(up_tmos), organism = "human",
                              pvalueCutoff = 1, qvalueCutoff = 1,
                              pAdjustMethod = "BH", readable = TRUE)
tm_all <- as.data.frame(ora_tmos_all)

term_tab <- tm_all %>%
  dplyr::filter(Description %in% terms) %>%
  dplyr::select(ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, geneID)
term_tab

de_genes <- setNames(lapply(terms, function(t)
  strsplit(term_tab$geneID[term_tab$Description == t], "/")[[1]]), terms)

shared   <- intersect(de_genes[[1]], de_genes[[2]])
only_mapk <- setdiff(de_genes[["MAP kinase activation"]], de_genes[["Interleukin-17 signaling"]])
only_il17 <- setdiff(de_genes[["Interleukin-17 signaling"]], de_genes[["MAP kinase activation"]])

list(shared = shared, only_MAPK_activation = only_mapk, only_IL17 = only_il17)

pw_genes <- lapply(term_tab$ID, function(id) {
  eg <- ReactomePA:::get_Reactome_DATA("human")$PATHID2EXTID[[id]]
  unique(bitr(eg, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Hs.eg.db)$SYMBOL)
})
names(pw_genes) <- term_tab$Description

full_overlap <- data.frame(
  set = c("MAP kinase activation (full)", "Interleukin-17 signaling (full)", "Shared (full sets)",
          "MAPK activation genes contained in IL-17 set (%)"),
  n = c(length(pw_genes[["MAP kinase activation"]]),
        length(pw_genes[["Interleukin-17 signaling"]]),
        length(intersect(pw_genes[[1]], pw_genes[[2]])),
        round(100 * mean(pw_genes[["MAP kinase activation"]] %in% pw_genes[["Interleukin-17 signaling"]]), 1)))
full_overlap

gene_tab <- res %>%
  dplyr::filter(gene %in% union(de_genes[[1]], de_genes[[2]])) %>%
  dplyr::mutate(in_MAPK_activation = gene %in% de_genes[["MAP kinase activation"]],
                in_IL17_signaling  = gene %in% de_genes[["Interleukin-17 signaling"]]) %>%
  dplyr::select(gene, in_MAPK_activation, in_IL17_signaling, log2FoldChange, padj) %>%
  dplyr::arrange(dplyr::desc(in_MAPK_activation & in_IL17_signaling), padj)
gene_tab

write_xlsx(list(Terms        = term_tab,
                DE_gene_overlap = gene_tab,
                Full_set_overlap = full_overlap),
           file.path(out_dir, "TNK_IL17_vs_MAPKactivation_overlap_TMOS.xlsx"))

setdiff(pw_genes[["Interleukin-17 signaling"]], pw_genes[["MAP kinase activation"]])

nm_core <- c("TAB2","MAPK8","UBE2V1","NFKB1","MAP2K4","BTRC","CREB1",
             "PPP2CB","RPS6KA5","MEF2A","RPS6KA3","FBXW11","MAP2K1","DUSP4")

bt <- theme_classic(base_size = 11) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        plot.title = element_text(face = "bold", size = 11),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

g_stat <- res %>% dplyr::filter(gene %in% nm_core) %>%
  dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
  dplyr::mutate(star = dplyr::case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "ns"))

z <- t(scale(t(v$E[nm_core, meta$pb_id])))
gx_df <- as.data.frame(z) %>% tibble::rownames_to_column("gene") %>%
  tidyr::pivot_longer(-gene, names_to = "pb_id", values_to = "z") %>%
  dplyr::left_join(meta[, c("pb_id", "grp")], by = "pb_id") %>%
  dplyr::mutate(gene = factor(gene, levels = g_stat$gene))

star_df <- gx_df %>% dplyr::group_by(gene) %>% dplyr::summarise(y = max(z) + 0.35, .groups = "drop") %>%
  dplyr::left_join(g_stat[, c("gene", "star")], by = "gene") %>%
  dplyr::mutate(gene = factor(gene, levels = g_stat$gene))

pd <- position_dodge(width = 0.75)
fC <- ggplot(gx_df, aes(gene, z, fill = grp)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.65, position = pd) +
  geom_point(aes(colour = grp), size = 1.4,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75, seed = 1)) +
  geom_text(data = star_df, aes(gene, y, label = star), inherit.aes = FALSE, size = 3.5) +
  scale_fill_manual(values = c(MC = col_mc, TMOS = col_tmos),
                    labels = paste0(c("MC", "TMOS"), " (n = ", table(meta$grp)[c("MC", "TMOS")], ")")) +
  scale_colour_manual(values = c(MC = col_mc, TMOS = col_tmos), guide = "none") +
  labs(title = "Core genes of the IL-17 signaling–related core program (per donor)",
       x = NULL, y = "Expression\n(z-scored voom log2-CPM)", fill = NULL,
       caption = "limma padj: * < 0.05, ** < 0.01, *** < 0.001") +
  bt + theme(axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
             legend.position = "top")

ggsave(file.path(out_dir, "TNK_core_genes_zscore_per_donor_TMOS_vs_MC.pdf"), fC, width = 9, height = 5, device = cairo_pdf)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "pseudobulk")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

col_mc   <- "#4682B4"
col_tmos <- "#b30000"

nm_core <- c("TAB2","MAPK8","UBE2V1","NFKB1","MAP2K4","BTRC","CREB1",
             "PPP2CB","RPS6KA5","MEF2A","RPS6KA3","FBXW11","MAP2K1","DUSP4")

heart <- readRDS(file.path(base_dir, "heart_3232026.rds"))
DefaultAssay(heart) <- "RNA"

tnk3 <- subset(heart, subset = major_cell_type == "T_NK_lymphocytes" &
                 m_group %in% c("control", "MC", "MC+MS+MG"))
rm(heart); gc()

plot_two <- function(df, yvar, ylab, pval, title_text) {
  rng   <- diff(range(df[[yvar]]))
  y_top <- max(df[[yvar]]) + 0.12 * rng
  tick  <- 0.03 * rng
  ggplot(df, aes(x = grp, y = .data[[yvar]], fill = grp)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.55) +
    geom_point(aes(colour = grp), size = 3,
               position = position_jitter(width = 0.12, seed = 1)) +
    annotate("segment", x = 1, xend = 2, y = y_top, yend = y_top) +
    annotate("segment", x = 1, xend = 1, y = y_top, yend = y_top - tick) +
    annotate("segment", x = 2, xend = 2, y = y_top, yend = y_top - tick) +
    annotate("text", x = 1.5, y = y_top + 1.5 * tick,
             label = sprintf("p = %.3f", pval), size = 4) +
    scale_fill_manual(values = c(MC = col_mc, TMOS = col_tmos), guide = "none") +
    scale_colour_manual(values = c(MC = col_mc, TMOS = col_tmos), guide = "none") +
    labs(x = NULL, y = ylab, title = title_text) +
    theme_classic(base_size = 13) +
    theme(axis.line = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8))
}

tnk3 <- NormalizeData(tnk3)
tnk3 <- AddModuleScore(tnk3, features = list(nm_core), name = "NMcore_", seed = 1)

core_df <- tnk3@meta.data %>%
  dplyr::mutate(grp = factor(dplyr::recode(as.character(m_group), "MC+MS+MG" = "TMOS"),
                             levels = c("control", "MC", "TMOS"))) %>%
  dplyr::group_by(sample_id, grp, institution) %>%
  dplyr::summarise(n_cells = dplyr::n(), score = mean(NMcore_1), .groups = "drop") %>%
  dplyr::filter(n_cells >= 10)

ctrl_med <- core_df %>%
  dplyr::filter(grp == "control") %>%
  dplyr::group_by(institution) %>%
  dplyr::summarise(n_ctrl = dplyr::n(), ctrl = median(score), .groups = "drop")
ctrl_med

core_df <- core_df %>%
  dplyr::left_join(ctrl_med, by = "institution") %>%
  dplyr::mutate(score_adj = score - ctrl)

core_instadj <- dplyr::filter(core_df, grp %in% c("MC", "TMOS")) %>% droplevels()

w_instadj <- wilcox.test(score_adj ~ grp, data = core_instadj, exact = FALSE)
delta     <- with(core_instadj, mean(score_adj[grp == "TMOS"]) - mean(score_adj[grp == "MC"]))

set.seed(1)
ctrl_df <- dplyr::filter(core_df, grp == "control")
boot_delta <- replicate(5000, {
  off <- ctrl_df %>% dplyr::group_by(institution) %>%
    dplyr::summarise(o = median(sample(score, replace = TRUE)), .groups = "drop")
  d <- core_instadj %>% dplyr::select(institution, grp, score) %>%
    dplyr::left_join(off, by = "institution") %>% dplyr::mutate(a = score - o)
  mean(d$a[d$grp == "TMOS"]) - mean(d$a[d$grp == "MC"])
})
ci <- quantile(boot_delta, c(0.025, 0.975))

w_instadj
round(c(delta = delta, ci), 3)
mean(boot_delta > 0)

p_instadj <- plot_two(core_instadj, "score_adj",
                      "NF-κB/MAPK core score\n(relative to site controls)",
                      w_instadj$p.value, "NF-κB/MAPK core (inst-adjusted)")
p_instadj
ggsave(file.path(out_dir, "TNK_NFkB_MAPK_core_score_instAdjusted_TMOS_vs_MC.pdf"),
       p_instadj, width = 3.8, height = 3.5, device = cairo_pdf)

write_xlsx(list(Scores_instAdjusted = core_df,
                Ctrl_reference      = ctrl_med,
                Stats = data.frame(
                  analysis = "instAdjusted",
                  wilcox_p = w_instadj$p.value,
                  delta    = delta,
                  ci_low   = ci[1],
                  ci_high  = ci[2],
                  pct_boot_TMOS_gt_MC = mean(boot_delta > 0))),
           file.path(out_dir, "TNK_NFkB_MAPK_core_score_TMOS_vs_MC.xlsx"))

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

library(Seurat)
library(dplyr)
library(tidyr)
library(SingleR)
library(celldex)
library(writexl)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

monaco <- celldex::MonacoImmuneData()

label_tnk <- function(rds, tissue, ct_col, ct_value, groups = NULL) {
  obj <- readRDS(file.path(base_dir, rds))
  DefaultAssay(obj) <- "RNA"

  keep <- obj@meta.data[[ct_col]] == ct_value
  if (!is.null(groups)) keep <- keep & obj$m_group %in% groups
  tnk <- subset(obj, cells = colnames(obj)[keep])
  rm(obj); gc()

  tnk <- NormalizeData(tnk)
  sr  <- SingleR(test = GetAssayData(tnk, layer = "data"),
                 ref = monaco, labels = monaco$label.fine)
  tnk$monaco_fine <- sr$pruned.labels
  tnk$tissue      <- tissue
  if (!"patient_id" %in% colnames(tnk@meta.data))
    tnk$patient_id <- sub("_.*", "", tnk$sample_id)

  meta <- tnk@meta.data[, intersect(c("sample_id", "patient_id", "m_group", "institution",
                                      "tissue", "monaco_fine"), colnames(tnk@meta.data))]
  saveRDS(meta, file.path(out_dir, paste0(tissue, "_TNK_monaco_fine_meta.rds")))
  saveRDS(tnk,  file.path(out_dir, paste0(tissue, "_TNK_monaco.rds")))
  rm(tnk, sr); gc()
  meta
}

meta_heart <- label_tnk("heart_3232026.rds", "heart",
                        ct_col = "major_cell_type", ct_value = "T_NK_lymphocytes",
                        groups = c("MC", "MC+MS+MG"))
meta_skel  <- label_tnk("sc_skeletal_322026.rds", "skeletal",
                        ct_col = "major_match", ct_value = "T/NK Lymphocytes")

table(meta_heart$sample_id, meta_heart$m_group)
table(meta_skel$sample_id,  meta_skel$m_group)

paired <- intersect(as.character(meta_heart$patient_id), as.character(meta_skel$patient_id))

meta_heart$patient_id <- as.character(meta_heart$patient_id)
meta_skel$patient_id  <- as.character(meta_skel$patient_id)

dplyr::bind_rows(meta_heart, meta_skel) %>%
  dplyr::filter(patient_id %in% paired) %>%
  dplyr::count(patient_id, tissue, m_group)

coverage <- function(meta) {
  meta %>%
    dplyr::filter(!is.na(monaco_fine)) %>%
    dplyr::count(sample_id, m_group, monaco_fine, name = "n_cells") %>%
    dplyr::filter(n_cells >= 10) %>%
    dplyr::count(monaco_fine, m_group, name = "n_donors") %>%
    tidyr::pivot_wider(names_from = m_group, values_from = n_donors, values_fill = 0)
}
cov_heart <- coverage(meta_heart); cov_heart
cov_skel  <- coverage(meta_skel);  cov_skel

write_xlsx(list(Heart_label_counts       = as.data.frame(table(meta_heart$monaco_fine, useNA = "ifany")),
                Skeletal_label_counts    = as.data.frame(table(meta_skel$monaco_fine,  useNA = "ifany")),
                Heart_coverage_ge10      = cov_heart,
                Skeletal_coverage_ge10   = cov_skel,
                Heart_cells_per_donor    = dplyr::count(meta_heart, sample_id, m_group, monaco_fine),
                Skeletal_cells_per_donor = dplyr::count(meta_skel,  sample_id, m_group, monaco_fine),
                Paired_patients          = data.frame(patient_id = paired)),
           file.path(out_dir, "TNK_monaco_fine_coverage_heart_skeletal.xlsx"))

library(ggplot2)

col_mc   <- "#4682B4"
col_tmos <- "#b30000"

tnk_labels <- c("Effector memory CD8 T cells", "Terminal effector CD8 T cells", "Central memory CD8 T cells",
                "Naive CD8 T cells", "Vd2 gd T cells", "Non-Vd2 gd T cells", "MAIT cells",
                "Natural killer cells", "T regulatory cells", "Th1 cells", "Th1/Th17 cells", "Th17 cells",
                "Th2 cells", "Follicular helper T cells", "Naive CD4 T cells", "Terminal effector CD4 T cells")

sigs <- list(
  IL17_program      = c("TAB2","MAPK8","UBE2V1","NFKB1","MAP2K4","BTRC","CREB1",
                        "PPP2CB","RPS6KA5","MEF2A","RPS6KA3","FBXW11","MAP2K1","DUSP4"),
  Cytotoxicity      = c("GZMA","GZMB","GZMH","PRF1","GNLY","NKG7"),
  Exhaustion        = c("PDCD1","HAVCR2","LAG3","TIGIT","TOX","CTLA4"),
  Tissue_residency  = c("ITGAE","CXCR6","ITGA1","CD69","ZNF683"),
  Effector_terminal = c("KLRG1","CX3CR1","TBX21","ZEB2","FGFBP2")
)

score_obj <- function(obj) {
  obj <- NormalizeData(obj)
  for (s in names(sigs)) {
    g <- intersect(sigs[[s]], rownames(obj))
    obj <- AddModuleScore(obj, features = list(g), name = paste0(s, "_"), seed = 1)
  }
  obj
}

sum_scores <- function(md, by) {
  md %>%
    tidyr::pivot_longer(dplyr::all_of(paste0(names(sigs), "_1")), names_to = "signature", values_to = "score") %>%
    dplyr::mutate(signature = sub("_1$", "", signature)) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(by)), monaco_fine, signature) %>%
    dplyr::summarise(n_cells = dplyr::n(), mean_score = mean(score), .groups = "drop")
}

heart <- readRDS(file.path(out_dir, "heart_TNK_monaco.rds"))
heart <- subset(heart, cells = colnames(heart)[!is.na(heart$monaco_fine) & heart$monaco_fine %in% tnk_labels])
heart$grp <- factor(ifelse(heart$m_group == "MC", "MC", "TMOS"), levels = c("MC", "TMOS"))
heart <- score_obj(heart)
md_h  <- heart@meta.data
rm(heart); gc()

heart_group <- sum_scores(md_h, "grp")
heart_donor <- sum_scores(md_h, c("sample_id", "grp")) %>% dplyr::filter(n_cells >= 10)

h <- readRDS(file.path(out_dir, "heart_TNK_monaco.rds"))
h <- subset(h, cells = colnames(h)[as.character(h$patient_id) %in% paired])
s <- readRDS(file.path(out_dir, "skeletal_TNK_monaco.rds"))
s <- subset(s, cells = colnames(s)[as.character(s$patient_id) %in% paired])
h$patient_id <- as.character(h$patient_id)
s$patient_id <- as.character(s$patient_id)

pr <- merge(h, s)
rm(h, s); gc()
pr <- JoinLayers(pr)
pr <- subset(pr, cells = colnames(pr)[!is.na(pr$monaco_fine) & pr$monaco_fine %in% tnk_labels])
pr <- score_obj(pr)
md_p <- pr@meta.data
rm(pr); gc()

paired_scores <- sum_scores(md_p, c("patient_id", "tissue")) %>% dplyr::filter(n_cells >= 10)
paired_comp   <- md_p %>% dplyr::count(patient_id, tissue, monaco_fine) %>%
  dplyr::group_by(patient_id, tissue) %>% dplyr::mutate(prop = 100 * n / sum(n)) %>% dplyr::ungroup()

saveRDS(md_h, file.path(out_dir, "heart_TNK_state_scores_meta.rds"))
saveRDS(md_p, file.path(out_dir, "paired_TNK_state_scores_meta.rds"))
write_xlsx(list(Heart_by_group     = heart_group,
                Heart_by_donor     = heart_donor,
                Paired_scores      = paired_scores,
                Paired_composition = paired_comp,
                Signatures = data.frame(signature = rep(names(sigs), lengths(sigs)), gene = unlist(sigs))),
           file.path(out_dir, "TNK_state_scores_heart_paired.xlsx"))

heart_group$grp <- factor(heart_group$grp, levels = c("MC", "TMOS"))
heart_donor$grp <- factor(heart_donor$grp, levels = c("MC", "TMOS"))

prog_rank <- heart_group %>%
  dplyr::filter(signature == "IL17_program") %>%
  dplyr::select(grp, monaco_fine, n_cells, mean_score) %>%
  tidyr::pivot_wider(names_from = grp, values_from = c(mean_score, n_cells)) %>%
  dplyr::filter(n_cells_MC >= 10, n_cells_TMOS >= 10) %>%
  dplyr::mutate(delta = mean_score_TMOS - mean_score_MC)

prog_donor <- heart_donor %>%
  dplyr::filter(signature == "IL17_program", monaco_fine %in% prog_rank$monaco_fine)
prog_donor_delta <- prog_donor %>%
  dplyr::group_by(monaco_fine, grp) %>%
  dplyr::summarise(mean_donor = mean(mean_score), n_donors = dplyr::n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = grp, values_from = c(mean_donor, n_donors)) %>%
  dplyr::mutate(delta_donor = mean_donor_TMOS - mean_donor_MC)

prog_rank <- prog_rank %>% dplyr::left_join(prog_donor_delta, by = "monaco_fine") %>%
  dplyr::arrange(dplyr::desc(delta))
as.data.frame(prog_rank)

pdelta <- paired_scores %>%
  dplyr::mutate(patient = paste("Patient", patient_id)) %>%
  dplyr::select(patient, tissue, monaco_fine, signature, mean_score) %>%
  tidyr::pivot_wider(names_from = tissue, values_from = mean_score) %>%
  dplyr::filter(!is.na(heart), !is.na(skeletal)) %>%
  dplyr::mutate(delta = heart - skeletal)

write_xlsx(list(Program_rank_celltype  = prog_rank,
                Program_per_donor      = prog_donor,
                Paired_heart_minus_skel = pdelta),
           file.path(out_dir, "R2.1_TNK_states_summary.xlsx"))

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")
paired   <- c("4352", "4420")

map_heart <- c(Myeloid_cells = "Myeloid", Endothelial_cells = "Endothelial",
               Fibroblast_stromal = "Fibroblast/Stromal", Smooth_muscle_mural = "Smooth muscle/Mural",
               B_cells = "B cells", Cardiomyocytes = "Parenchymal")

heart <- readRDS(file.path(base_dir, "heart_3232026.rds"))
DefaultAssay(heart) <- "RNA"

cells <- colnames(heart)[sub("_.*", "", heart$sample_id) %in% paired]
ct    <- as.character(heart$major_cell_type[cells])
cnt   <- LayerData(heart, assay = "RNA", layer = "counts")[, cells]
rm(heart); gc()

tnk_meta <- readRDS(file.path(out_dir, "heart_TNK_monaco_fine_meta.rds"))
lab  <- unname(map_heart[ct])
is_t <- ct == "T_NK_lymphocytes"
lab[is_t] <- tnk_meta[cells[is_t], "monaco_fine"]

keep <- !is.na(lab)
obj  <- CreateSeuratObject(counts = cnt[, keep])
rm(cnt); gc()
obj <- NormalizeData(obj)

heart_x <- list(data = GetAssayData(obj, layer = "data"),
                meta = data.frame(labels = lab[keep], row.names = colnames(obj)))
rm(obj); gc()

print(table(heart_x$meta$labels))
saveRDS(heart_x, file.path(out_dir, "CellChat_input_heart.rds"))

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")
paired   <- c("4352", "4420")

map_skel <- c(Myeloid = "Myeloid", Endothelial = "Endothelial",
              `Fibroblast/Stromal` = "Fibroblast/Stromal", `Smooth Muscle` = "Smooth muscle/Mural",
              `B cells` = "B cells", `Skeletal Muscle` = "Parenchymal")

skel <- readRDS(file.path(base_dir, "sc_skeletal_322026.rds"))
DefaultAssay(skel) <- "RNA"

cells <- colnames(skel)[as.character(skel$patient_id) %in% paired]
ct    <- as.character(skel$major_match[cells])
cnt   <- LayerData(skel, assay = "RNA", layer = "counts")[, cells]
rm(skel); gc()

tnk_meta <- readRDS(file.path(out_dir, "skeletal_TNK_monaco_fine_meta.rds"))
lab  <- unname(map_skel[ct])
is_t <- ct == "T/NK Lymphocytes"
lab[is_t] <- tnk_meta[cells[is_t], "monaco_fine"]

keep <- !is.na(lab)
obj  <- CreateSeuratObject(counts = cnt[, keep])
rm(cnt); gc()
obj <- NormalizeData(obj)

skel_x <- list(data = GetAssayData(obj, layer = "data"),
               meta = data.frame(labels = lab[keep], row.names = colnames(obj)))
rm(obj); gc()

print(table(skel_x$meta$labels))
saveRDS(skel_x, file.path(out_dir, "CellChat_input_skeletal.rds"))

library(CellChat)
library(future)
plan("sequential")

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")

tissue <- "skeletal"

x <- readRDS(file.path(out_dir, paste0("CellChat_input_", tissue, ".rds")))

keep_groups <- names(which(table(x$meta$labels) >= 10))
keep   <- x$meta$labels %in% keep_groups
x$data <- x$data[, keep]
x$meta <- x$meta[keep, , drop = FALSE]
print(table(x$meta$labels))

cc <- createCellChat(object = x$data, meta = x$meta, group.by = "labels")
rm(x); gc()

cc@DB <- CellChatDB.human
cc <- subsetData(cc)
cc <- identifyOverExpressedGenes(cc)
cc <- identifyOverExpressedInteractions(cc)
cc <- computeCommunProb(cc, type = "triMean", nboot = 20)
cc <- filterCommunication(cc, min.cells = 10)
cc <- computeCommunProbPathway(cc)
cc <- aggregateNet(cc)

saveRDS(cc, file.path(out_dir, paste0("CellChat_", tissue, "_paired.rds")))

library(CellChat)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")

cc_heart <- readRDS(file.path(out_dir, "CellChat_heart_paired.rds"))
cc_skel  <- readRDS(file.path(out_dir, "CellChat_skeletal_paired.rds"))

common <- intersect(levels(cc_heart@idents), levels(cc_skel@idents))
common <- setdiff(common, "Parenchymal")

comm <- dplyr::bind_rows(
  subsetCommunication(cc_heart) %>% dplyr::mutate(tissue = "Heart"),
  subsetCommunication(cc_skel)  %>% dplyr::mutate(tissue = "Skeletal muscle")) %>%
  dplyr::mutate(source = as.character(source), target = as.character(target)) %>%
  dplyr::filter(source %in% common, target %in% common) %>%
  dplyr::mutate(tissue = factor(tissue, levels = c("Heart", "Skeletal muscle")))

lr <- comm %>% dplyr::group_by(interaction_name_2, pathway_name, tissue) %>%
  dplyr::summarise(s = sum(prob), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = tissue, values_from = s, values_fill = 0) %>%
  dplyr::mutate(delta = Heart - `Skeletal muscle`) %>% dplyr::arrange(dplyr::desc(delta))

write_xlsx(list(LR_pairs = lr),
           file.path(out_dir, "CellChat_LR_pairs_heart_vs_skeletal.xlsx"))

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")
col_mc   <- "#4682B4"
col_tmos <- "#b30000"

bt <- theme_classic(base_size = 11) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        plot.title = element_text(face = "bold", size = 11))

tnk_labels <- c("Effector memory CD8 T cells", "Terminal effector CD8 T cells", "Central memory CD8 T cells",
                "Naive CD8 T cells", "Vd2 gd T cells", "Non-Vd2 gd T cells", "MAIT cells",
                "Natural killer cells", "T regulatory cells", "Th1 cells", "Th1/Th17 cells", "Th17 cells",
                "Th2 cells", "Follicular helper T cells", "Naive CD4 T cells", "Terminal effector CD4 T cells")
gd_labels <- c("Vd2 gd T cells", "Non-Vd2 gd T cells")

meta_heart <- readRDS(file.path(out_dir, "heart_TNK_monaco_fine_meta.rds"))

gd <- meta_heart %>%
  dplyr::filter(!is.na(monaco_fine), monaco_fine %in% tnk_labels) %>%
  dplyr::mutate(grp = factor(ifelse(m_group == "MC", "MC", "TMOS"), levels = c("MC", "TMOS"))) %>%
  dplyr::group_by(sample_id, grp) %>%
  dplyr::summarise(n_total = dplyr::n(),
                   n_gd    = sum(monaco_fine %in% gd_labels),
                   prop    = 100 * n_gd / n_total, .groups = "drop") %>%
  dplyr::filter(n_total >= 10)

table(gd$grp)

wt <- wilcox.test(prop ~ grp, data = gd, exact = FALSE)
gd_stats <- gd %>% dplyr::group_by(grp) %>%
  dplyr::summarise(n_donors = dplyr::n(), median = median(prop),
                   IQR_low = quantile(prop, 0.25), IQR_high = quantile(prop, 0.75), .groups = "drop") %>%
  dplyr::mutate(wilcox_p = wt$p.value)
gd_stats

y_bar <- max(gd$prop) * 1.12

p_gd <- ggplot(gd, aes(grp, prop, fill = grp)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.55) +
  geom_point(aes(colour = grp), size = 2.2, position = position_jitter(width = 0.12, seed = 1)) +
  annotate("segment", x = 1, xend = 2, y = y_bar, yend = y_bar) +
  annotate("text", x = 1.5, y = y_bar * 1.06, label = sprintf("p = %.3f", wt$p.value), size = 3.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  scale_fill_manual(values = c(MC = col_mc, TMOS = col_tmos), guide = "none") +
  scale_colour_manual(values = c(MC = col_mc, TMOS = col_tmos), guide = "none") +
  labs(x = NULL, y = "% of T/NK cells per donor",
       title = "Heart γδ T cells (Vd2 + non-Vd2)") +
  bt
p_gd

ggsave(file.path(out_dir, "Heart_gdT_combined_TMOS_vs_MC.pdf"), p_gd, width = 3, height = 3, device = cairo_pdf)
write_xlsx(list(Per_donor = gd, Stats = gd_stats),
           file.path(out_dir, "Heart_gdT_combined_TMOS_vs_MC.xlsx"))

library(readxl)
library(patchwork)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.1_TNK_states")

col_tmos  <- "#b30000"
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
        plot.title = element_text(face = "bold", size = 10),
        axis.text = element_text(size = 9),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7))

prog_rank <- read_excel(file.path(out_dir, "R2.1_TNK_states_summary.xlsx"),
                        sheet = "Program_rank_celltype") %>%
  dplyr::mutate(monaco_fine = relab(monaco_fine)) %>%
  dplyr::arrange(dplyr::desc(delta))

ct_order <- rev(prog_rank$monaco_fine)
top3     <- prog_rank$monaco_fine[1:3]

p_delta <- prog_rank %>%
  dplyr::mutate(monaco_fine = factor(monaco_fine, levels = ct_order),
                top = monaco_fine %in% top3) %>%
  ggplot(aes(delta, monaco_fine)) +
  geom_segment(aes(x = 0, xend = delta, yend = monaco_fine), colour = "grey60") +
  geom_point(aes(fill = mean_score_TMOS, stroke = ifelse(top, 1.2, 0.4)),
             shape = 21, size = 3.5, colour = "black") +
  geom_text(aes(label = sprintf("%.2f", delta)), hjust = -0.6, size = 2.8) +
  scale_fill_gradient(low = "white", high = col_tmos, name = "Score in\nTMOS") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Δ program score (TMOS − MC)", y = NULL, title = "Heart: TMOS vs MC") +
  bt

pd_il17 <- read_excel(file.path(out_dir, "R2.1_TNK_states_summary.xlsx"),
                      sheet = "Paired_heart_minus_skel") %>%
  dplyr::filter(signature == "IL17_program") %>%
  dplyr::mutate(monaco_fine = relab(monaco_fine)) %>%
  dplyr::filter(monaco_fine %in% ct_order) %>%
  dplyr::mutate(monaco_fine = factor(monaco_fine, levels = ct_order))

lim_i <- max(abs(pd_il17$delta))

p_il17_hm <- ggplot(pd_il17, aes(patient, monaco_fine, fill = delta)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_gradient2(low = col_skel, mid = "white", high = col_heart, midpoint = 0,
                       limits = c(-lim_i, lim_i), name = "Heart −\nskeletal") +
  labs(x = NULL, y = NULL, title = "Paired TMOS:\nheart vs skeletal") +
  bt +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_blank(), axis.ticks.y = element_blank())

fig_il17 <- (p_delta | p_il17_hm) +
  plot_layout(widths = c(3, 1)) +
  plot_annotation(title = "IL-17 signaling–related program in T/NK cells",
                  theme = theme(plot.title = element_text(face = "bold", size = 11)))
fig_il17

ggsave(file.path(out_dir, "Heart_IL17program_TMOSvsMC_and_paired.pdf"), fig_il17,
       width = 6.5, height = 4, device = cairo_pdf)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

library(tidyr)

setwd(file.path(TMOS_DIR, "Clean/fig2/tissue biology analysis"))

library(Seurat)
library(reactome.db)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(tibble)

out_dir <- file.path(TMOS_DIR, "Clean/fig2/tissue biology analysis")

heart_sc    <- readRDS("sc_heart_minor.rds")
skeletal_sc <- readRDS("sc_skeletal_322026.rds")

reac_to_entrez <- as.list(reactomePATHID2EXTID)

pull_pathway <- function(pathway_id, pathway_name) {
  entrez <- reac_to_entrez[[pathway_id]]
  if (is.null(entrez)) { cat("WARNING: Not found:", pathway_id, "\n"); return(NULL) }
  syms <- AnnotationDbi::select(org.Hs.eg.db,
                                keys    = entrez,
                                columns = "SYMBOL",
                                keytype = "ENTREZID")$SYMBOL
  syms <- unique(na.omit(syms))
  cat(pathway_name, ":", length(syms), "genes\n")
  return(syms)
}

pathway_list <- list(
  MAPK        = pull_pathway("R-HSA-450294",  "MAPK Activation"),
  IL17        = pull_pathway("R-HSA-448424",  "IL-17 Signaling"),
  RUNX1_FOXP3 = pull_pathway("R-HSA-8877330", "RUNX1_FOXP3_Treg"),
  TNF         = pull_pathway("R-HSA-75893",   "TNF Signaling"),
  NFkB        = pull_pathway("R-HSA-9758274", "NFkB Regulation"),
  IFNg_MAPK   = pull_pathway("R-HSA-9732724", "IFNg_MAPK")
)

add_scores <- function(obj, assay_use) {
  valid <- rownames(obj)
  for (path_name in names(pathway_list)) {
    genes_filtered <- pathway_list[[path_name]][pathway_list[[path_name]] %in% valid]
    cat(" ", path_name, "genes in panel:", length(genes_filtered), "\n")
    tmp_name <- paste0(path_name, "_tmp_")
    obj <- AddModuleScore(obj,
                          features = list(genes_filtered),
                          name     = tmp_name,
                          assay    = assay_use)
    obj@meta.data[[path_name]] <- obj@meta.data[[paste0(tmp_name, "1")]]
  }
  obj@meta.data <- obj@meta.data[, !grepl("_tmp_", colnames(obj@meta.data))]
  return(obj)
}

cat("\n--- Scoring Heart SC ---\n");    heart_sc    <- add_scores(heart_sc,    "RNA")
cat("\n--- Scoring Skeletal SC ---\n"); skeletal_sc <- add_scores(skeletal_sc, "RNA")

build_zscore_matrix_named <- function(meta, group_col) {
  path_cols <- names(pathway_list)
  meta      <- meta %>% filter(!is.na(.data[[group_col]]))
  for (p in path_cols) {
    meta[[paste0(p, "_Z")]] <- (meta[[p]] - mean(meta[[p]], na.rm = TRUE)) /
      sd(meta[[p]],   na.rm = TRUE)
  }
  mat <- meta %>%
    group_by(.data[[group_col]]) %>%
    summarise(across(all_of(paste0(path_cols, "_Z")), ~ mean(.x, na.rm = TRUE)),
              .groups = "drop") %>%
    column_to_rownames(group_col) %>%
    as.matrix() %>%
    t()
  rownames(mat) <- path_cols
  return(mat)
}

h_filt <- subset(heart_sc,
                 subset = m_group         %in% c("MC", "MC+MS+MG") &
                   major_cell_type %in% c("T_NK_lymphocytes", "Myeloid_cells", "B_cells"))

s_filt <- subset(skeletal_sc,
                 subset = m_group     %in% c("MC", "MC+MS+MG") &
                   major_match %in% c("T/NK Lymphocytes", "Myeloid", "B cells"))

h_filt$celltype_group <- paste0("H | ", h_filt$major_cell_type, " | ", h_filt$m_group)
s_filt$celltype_group <- paste0("S | ", s_filt$major_match,     " | ", s_filt$m_group)

mat_h        <- build_zscore_matrix_named(h_filt@meta.data, group_col = "celltype_group")
mat_s        <- build_zscore_matrix_named(s_filt@meta.data, group_col = "celltype_group")
shared_rows  <- intersect(rownames(mat_h), rownames(mat_s))
mat_combined <- cbind(mat_h[shared_rows, ], mat_s[shared_rows, ])

col_hclust     <- hclust(dist(t(mat_combined)))
clustered_cols <- colnames(mat_combined)[col_hclust$order]
cols_mcmsmg    <- clustered_cols[grepl("MC\\+MS\\+MG$", clustered_cols)]
cols_mc        <- clustered_cols[grepl("MC$",            clustered_cols)]
mat_ordered    <- mat_combined[, c(cols_mcmsmg, cols_mc)]

col_names  <- colnames(mat_ordered)
tissue_vec <- ifelse(grepl("^H \\|", col_names), "Heart", "Skeletal")
treat_vec  <- ifelse(grepl("MC\\+MS\\+MG$", col_names), "MC+MS+MG", "MC")

display_labels <- gsub("^[HS] \\| (.+) \\| MC(\\+MS\\+MG)?$", "\\1", col_names)

cat("Display labels:\n"); print(display_labels)

top_anno <- HeatmapAnnotation(
  Treatment = treat_vec,
  Tissue    = tissue_vec,
  col = list(
    Treatment = c("MC" = "#4682B4", "MC+MS+MG" = "#b30000"),
    Tissue    = c("Heart" = "#D95F02", "Skeletal" = "#1B9E77")
  ),
  annotation_name_side = "right",
  simple_anno_size     = unit(3, "mm")
)

n_mcmsmg <- length(cols_mcmsmg)
limit    <- max(abs(mat_ordered), na.rm = TRUE)
col_fun  <- colorRamp2(c(-limit, 0, limit), c("#4682B4", "white", "#b30000"))

ht <- Heatmap(
  mat_ordered,
  name                = "Z-score",
  col                 = col_fun,
  top_annotation      = top_anno,
  cluster_rows        = TRUE,
  cluster_columns     = TRUE,
  column_order        = seq_len(ncol(mat_ordered)),
  column_dend_reorder = FALSE,
  column_split        = c(rep(1, n_mcmsmg), rep(2, ncol(mat_ordered) - n_mcmsmg)),
  column_title_gp     = gpar(fontsize = 0),
  column_gap          = unit(3, "mm"),
  column_labels       = display_labels,
  row_names_gp        = gpar(fontsize = 10),
  column_names_gp     = gpar(fontsize = 7),
  column_names_rot    = 45,
  border              = FALSE,
  rect_gp             = gpar(col = NA),
  width               = unit(ncol(mat_ordered) * 10, "mm"),
  height              = unit(nrow(mat_ordered) * 9,  "mm")
)

pdf(file.path(out_dir, "Combined_SC_6Pathways_ImmuneOnly_Final.pdf"))
ht_drawn <- draw(ht, merge_legend = TRUE, padding = unit(c(5, 15, 5, 5), "mm"))
w <- convertX(ComplexHeatmap:::width(ht_drawn),  "inches", valueOnly = TRUE)
h <- convertY(ComplexHeatmap:::height(ht_drawn), "inches", valueOnly = TRUE)
dev.off()

pdf(file.path(out_dir, "Combined_SC_6Pathways_ImmuneOnly_Final.pdf"),
    width  = w + 1,
    height = h + 0.5)
draw(ht, merge_legend = TRUE, padding = unit(c(5, 15, 5, 5), "mm"))
dev.off()

cat("Done — dimensions:", round(w + 1, 1), "x", round(h + 0.5, 1), "inches\n")

library(rstatix)
library(openxlsx)

h_tnk <- subset(h_filt, subset = major_cell_type == "T_NK_lymphocytes")
s_tnk <- subset(s_filt, subset = major_match == "T/NK Lymphocytes")
path_cols <- names(pathway_list)

h_samp <- h_tnk@meta.data %>%
  group_by(sample_id, m_group) %>%
  summarise(across(all_of(path_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(Group = paste0("Heart\n", m_group))

s_samp <- s_tnk@meta.data %>%
  group_by(sample_id) %>%
  summarise(across(all_of(path_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(m_group = "MC+MS+MG",
         Group   = "Skeletal\nMC+MS+MG")

samp_df <- bind_rows(h_samp, s_samp) %>%
  pivot_longer(cols      = all_of(path_cols),
               names_to  = "Pathway",
               values_to = "Score") %>%
  mutate(Group = factor(Group, levels = c("Heart\nMC",
                                          "Heart\nMC+MS+MG",
                                          "Skeletal\nMC+MS+MG")))

n_per_group <- samp_df %>%
  filter(Pathway == path_cols[1]) %>%
  group_by(Group) %>%
  summarise(n = n_distinct(sample_id), .groups = "drop")

cat("Sample counts per group:\n"); print(n_per_group)

group_labels <- setNames(
  paste0(n_per_group$Group, "\n(n=", n_per_group$n, ")"),
  n_per_group$Group
)

samp_df <- samp_df %>%
  mutate(Group_label = factor(group_labels[as.character(Group)],
                              levels = group_labels))

stats_list <- lapply(path_cols, function(pw) {
  df_pw <- samp_df %>% filter(Pathway == pw)

  pw_test <- df_pw %>%
    wilcox_test(Score ~ Group, comparisons = list(
      c("Heart\nMC",       "Heart\nMC+MS+MG"),
      c("Heart\nMC",       "Skeletal\nMC+MS+MG"),
      c("Heart\nMC+MS+MG", "Skeletal\nMC+MS+MG")
    )) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance() %>%
    mutate(Pathway = pw)

  pw_test
})

stats_df <- bind_rows(stats_list) %>%
  dplyr::select(Pathway, group1, group2, n1, n2,
                statistic, p, p.adj, p.adj.signif)

cat("\nPairwise stats:\n"); print(stats_df)

wb <- createWorkbook()

addWorksheet(wb, "Pairwise_Stats")
writeData(wb, "Pairwise_Stats", stats_df)
setColWidths(wb, "Pairwise_Stats", cols = 1:ncol(stats_df), widths = "auto")

desc_df <- samp_df %>%
  group_by(Pathway, Group) %>%
  summarise(
    N        = n_distinct(sample_id),
    Mean     = round(mean(Score,   na.rm = TRUE), 4),
    Median   = round(median(Score, na.rm = TRUE), 4),
    SD       = round(sd(Score,     na.rm = TRUE), 4),
    SEM      = round(SD / sqrt(N), 4),
    .groups  = "drop"
  )

addWorksheet(wb, "Descriptive_Summary")
writeData(wb, "Descriptive_Summary", desc_df)
setColWidths(wb, "Descriptive_Summary",
             cols = 1:ncol(desc_df), widths = "auto")

saveWorkbook(wb,
             file.path(out_dir, "TNK_PathwayScores_SampleLevel_Stats.xlsx"),
             overwrite = TRUE)

cat("Excel stats saved.\n")

library(ggpubr)

pval_anno <- stats_df %>%
  mutate(
    group1 = group_labels[group1],
    group2 = group_labels[group2]
  ) %>%
  left_join(
    samp_df %>%
      group_by(Pathway) %>%
      summarise(y_max = max(Score, na.rm = TRUE),
                y_range = max(Score, na.rm = TRUE) - min(Score, na.rm = TRUE),
                .groups = "drop"),
    by = "Pathway"
  ) %>%
  group_by(Pathway) %>%
  arrange(Pathway, group1, group2) %>%
  mutate(
    step      = row_number(),
    y.position = y_max + (y_range * 0.1 * step)
  ) %>%
  ungroup() %>%
  mutate(
    p_label = case_when(
      p < 0.001 ~ "p<0.001",
      p < 0.01  ~ paste0("p=", round(p, 3)),
      p < 0.05  ~ paste0("p=", round(p, 3)),
      TRUE      ~ paste0("p=", round(p, 2))
    )
  )

group_levels <- c("Heart\nMC", "Heart\nMC+MS+MG", "Skeletal\nMC+MS+MG")

fill_colors <- c(
  "Heart\nMC\n(n=9)"          = "#4682B4",
  "Heart\nMC+MS+MG\n(n=5)"    = "#b30000",
  "Skeletal\nMC+MS+MG\n(n=2)" = "#1B9E77"
)
color_colors <- fill_colors

p_box <- ggplot(samp_df, aes(x = Group_label, y = Score,
                             fill = Group_label, color = Group_label)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4,
               width = 0.6, color = "black") +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.85) +
  stat_pvalue_manual(
    pval_anno,
    label         = "p_label",
    xmin          = "group1",
    xmax          = "group2",
    y.position    = "y.position",
    tip.length    = 0.01,
    bracket.size  = 0.4,
    size          = 2.8
  ) +
  facet_wrap(~ Pathway, nrow = 2, scales = "free_y") +
  scale_fill_manual(values  = fill_colors) +
  scale_color_manual(values = color_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  theme_bw(base_size = 12) +
  labs(title    = "T/NK Cell Pathway Activation — Sample Level",
       subtitle = "Each dot = one sample; box = median ± IQR; p-values from Wilcoxon test",
       x = NULL, y = "Mean Module Score") +
  theme(panel.grid         = element_blank(),
        axis.text.x        = element_text(angle = 30, hjust = 1),
        strip.text         = element_text(face = "bold", size = 11),
        legend.position    = "none",
        panel.spacing      = unit(0.5, "lines"))

ggsave(file.path(out_dir, "TNK_PathwayModuleScores_SampleLevel_Boxplot.pdf"),
       plot = p_box, width = 10, height = 7)

cat("Box plot with p-values saved.\n")

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Clean/fig2"))
pbmc <- readRDS("pbmc_642025.rds")

pbmc <- Seurat::DietSeurat(pbmc, assays = "RNA", layers = "counts", dimreducs = NULL, graphs = NULL)
invisible(gc())

library(Seurat)
library(DESeq2)
library(apeglm)
library(tidyverse)
library(glmnet)
library(pROC)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)
library(cowplot)
library(scales)
library(ComplexHeatmap)
library(openxlsx)

set.seed(77)

out_dir <- "TMOS_MCO_Signature_2026"
dir.create(out_dir,                      showWarnings = FALSE)
dir.create(file.path(out_dir, "plots"),  showWarnings = FALSE)
dir.create(file.path(out_dir, "tables"), showWarnings = FALSE)

save_table <- function(df, name) {
  write.csv(df,
            file.path(out_dir, "tables", paste0(name, ".csv")),
            row.names = FALSE)
  invisible(df)
}

grp_colors <- c("MC" = "#4682B4", "MCO" = "#b30000")
grp_fill   <- c("MC" = "#4682B4", "MCO" = "#b30000")

border_theme <- theme(
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
  axis.line    = element_blank()
)

pbmc@meta.data <- pbmc@meta.data %>%
  mutate(
    deg_group = case_when(
      m_group == "MC"                      ~ "MC",
      m_group %in% c("MC+MS", "MC+MS+MG") ~ "MCO",
      TRUE                                 ~ NA_character_
    )
  )

message("=== Group counts ===")
print(table(pbmc@meta.data$deg_group, useNA = "ifany"))

pbmc_deg <- subset(pbmc, subset = deg_group %in% c("MC", "MCO"))
pbmc_deg <- subset(pbmc_deg, subset = timepoint_cat %in% c("pre_ici", "on_ici"))

message("=== Timepoint distribution ===")
print(table(pbmc_deg@meta.data$timepoint_cat, pbmc_deg@meta.data$deg_group))

message("=== Samples ===")
print(table(pbmc_deg@meta.data$sample_id, pbmc_deg@meta.data$deg_group))

aggregate_pseudobulk <- function(seurat_obj,
                                 group_by   = "sample_id",
                                 count_slot = "counts") {
  meta       <- seurat_obj@meta.data
  samples    <- unique(meta[[group_by]])
  counts_mat <- GetAssayData(seurat_obj, layer = count_slot, assay = "RNA")

  pb_list <- lapply(samples, function(s) {
    cells <- rownames(meta[meta[[group_by]] == s, ])
    if (length(cells) == 1) {
      Matrix::Matrix(counts_mat[, cells, drop = FALSE], sparse = TRUE)
    } else {
      Matrix::rowSums(counts_mat[, cells])
    }
  })

  pb_mat           <- do.call(cbind, pb_list)
  colnames(pb_mat) <- samples

  sample_meta <- meta %>%
    mutate(across(where(is.factor), as.character)) %>%
    group_by(.data[[group_by]]) %>%
    summarise(
      donor     = dplyr::first(donor),
      deg_group = dplyr::first(deg_group),
      m_group   = dplyr::first(m_group),
      n_cells   = n(),
      .groups   = "drop"
    ) %>%
    column_to_rownames(group_by)

  sample_meta <- sample_meta[colnames(pb_mat), ]
  list(counts = pb_mat, meta = sample_meta)
}

pb <- aggregate_pseudobulk(pbmc_deg, group_by = "sample_id")

message(sprintf("Pseudobulk matrix: %d genes x %d samples",
                nrow(pb$counts), ncol(pb$counts)))
print(table(pb$meta$deg_group))

keep_genes <- rowSums(pb$counts >= 1) >= 2
pb$counts  <- pb$counts[keep_genes, ]
message(sprintf("Genes after filter: %d", sum(keep_genes)))

counts_int <- as.matrix(pb$counts)
storage.mode(counts_int) <- "integer"

pb$meta$deg_group <- factor(pb$meta$deg_group, levels = c("MC", "MCO"))
pb$meta$donor     <- factor(pb$meta$donor)

dds <- DESeqDataSetFromMatrix(
  countData = counts_int,
  colData   = pb$meta,
  design    = ~ deg_group
)

message("Running DESeq2 ...")
dds <- DESeq(dds, test = "Wald", fitType = "parametric", parallel = FALSE)

res_shrunk <- lfcShrink(dds,
                        coef  = "deg_group_MCO_vs_MC",
                        type  = "apeglm",
                        quiet = TRUE)

res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("gene") %>%
  arrange(padj, desc(abs(log2FoldChange))) %>%
  mutate(
    direction = case_when(
      log2FoldChange > 0.58 & padj < 0.05  ~ "Up in MCO",
      log2FoldChange < -0.58 & padj < 0.05 ~ "Down in MCO",
      TRUE                                  ~ "NS"
    ),
    neg_log10_padj = -log10(padj)
  )

message("=== DESeq2 complete ===")
print(table(res_df$direction))

sig_degs <- res_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 0.58) %>%
  arrange(padj)

save_table(sig_degs, "DESeq2_significant_DEGs")
message(sprintf("Significant DEGs: %d", nrow(sig_degs)))
print(sig_degs)

wb <- createWorkbook()
addWorksheet(wb, "Full_DESeq2_results")
writeDataTable(wb, "Full_DESeq2_results", res_df,
               tableStyle = "TableStyleMedium9")
setColWidths(wb, "Full_DESeq2_results",
             cols = seq_len(ncol(res_df)), widths = "auto")
addWorksheet(wb, "Significant_DEGs")
writeDataTable(wb, "Significant_DEGs", sig_degs,
               tableStyle = "TableStyleMedium9")
setColWidths(wb, "Significant_DEGs",
             cols = seq_len(ncol(sig_degs)), widths = "auto")
saveWorkbook(wb, file.path(out_dir, "tables", "DESeq2_results.xlsx"),
             overwrite = TRUE)
message("DESeq2 results saved")

norm_counts  <- counts(dds, normalized = TRUE)
log_norm_mat <- log2(norm_counts + 1)

message(sprintf("Normalized matrix: %d genes x %d samples",
                nrow(log_norm_mat), ncol(log_norm_mat)))

write.csv(as.data.frame(log_norm_mat),
          file.path(out_dir, "tables", "log2_normalized_counts_all_genes.csv"))

sig_genes <- res_df %>%
  filter(padj < 0.05, log2FoldChange > 0.58) %>%
  arrange(padj) %>%
  pull(gene)

sig_genes_all <- res_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 0.58) %>%
  arrange(desc(log2FoldChange)) %>%
  pull(gene)

cat("Upregulated sig genes:", length(sig_genes), "\n")
print(sig_genes)
cat("Total sig genes (up + down):", length(sig_genes_all), "\n")

sig_log_mat <- t(log_norm_mat[sig_genes, ])
y           <- as.numeric(pb$meta$deg_group == "MCO")

sig_gene_df <- res_df %>%
  filter(gene %in% sig_genes_all) %>%
  arrange(desc(log2FoldChange)) %>%
  dplyr::select(gene, log2FoldChange, lfcSE, pvalue, padj, direction) %>%
  mutate(fold_change = round(2^abs(log2FoldChange), 2))

save_table(sig_gene_df, "MCO_signature_genes_all")

sig_scores <- rowMeans(scale(sig_log_mat))

score_df <- data.frame(
  sample_id = rownames(sig_log_mat),
  deg_group = pb$meta$deg_group,
  score     = sig_scores
) %>%
  mutate(deg_group = factor(deg_group, levels = c("MC", "MCO")))

print(score_df)

wt <- wilcox.test(score ~ deg_group, data = score_df, exact = FALSE)
message(sprintf("Wilcoxon p-value: %.4f", wt$p.value))

save_table(score_df, "MCO_signature_scores")

label_genes <- res_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 0.58) %>%
  pull(gene)

volcano_df <- res_df %>%
  filter(!is.na(padj)) %>%
  mutate(label = ifelse(gene %in% label_genes, gene, NA))

p_volcano <- ggplot(volcano_df,
                    aes(x = log2FoldChange, y = neg_log10_padj,
                        color = direction)) +

  geom_point(size = 1.8, alpha = 0.6) +

  geom_text_repel(aes(label = label),
                  size          = 3.5,
                  fontface      = "bold",
                  box.padding   = 0.5,
                  point.padding = 0.3,
                  max.overlaps  = 50,
                  na.rm         = TRUE) +

  geom_vline(xintercept = c(-0.58, 0.58),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed", color = "grey40", linewidth = 0.5) +

  scale_color_manual(
    values = c("Up in MCO"   = "#b30000",
               "Down in MCO" = "#4682B4",
               "NS"          = "grey70"),
    name = NULL
  ) +

  labs(
    title    = "Differential Expression: MCO vs MC",
    subtitle = "Pseudobulk DESeq2 | FDR < 0.05 | |LFC| > 0.58",
    x        = "Log2 Fold Change (MCO vs MC)",
    y        = "-Log10 Adjusted P-value"
  ) +

  theme_classic(base_size = 13) +
  border_theme +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey40"),
    legend.position = "top"
  )

print(p_volcano)

ggsave(file.path(out_dir, "plots", "volcano_MCO_vs_MC.pdf"),
       plot = p_volcano, width = 4, height = 5, device = "pdf")

p_score <- ggplot(score_df,
                  aes(x = deg_group, y = score, color = deg_group)) +
  geom_jitter(width = 0.15, size = 3) +
  geom_boxplot(aes(fill = deg_group), alpha = 0.3,
               outlier.shape = NA, width = 0.4) +
  scale_color_manual(values = grp_colors) +
  scale_fill_manual(values  = grp_fill) +
  annotate("text", x = 1.5,
           y     = max(score_df$score) + 0.3,
           label = sprintf("p = %.3f", wt$p.value),
           size  = 4) +
  labs(
    title = "MCO Signature Score",
    x     = "Group",
    y     = "Signature Score (mean z-score)"
  ) +
  theme_classic(base_size = 13) +
  border_theme +
  theme(
    legend.position = "none",
    plot.title      = element_text(face = "bold", hjust = 0.5)
  )

print(p_score)

ggsave(file.path(out_dir, "plots", "MCO_signature_score.pdf"),
       plot = p_score, width = 4, height = 4, device = "pdf")

heat_mat   <- log_norm_mat[sig_genes_all, ]
heat_mat_z <- t(scale(t(heat_mat)))

col_anno <- HeatmapAnnotation(
  Group = pb$meta$deg_group,
  col   = list(Group = grp_colors),
  annotation_name_side = "left"
)

row_dir <- res_df %>%
  filter(gene %in% sig_genes_all) %>%
  arrange(match(gene, sig_genes_all)) %>%
  pull(direction)

row_anno <- rowAnnotation(
  Direction = row_dir,
  col = list(Direction = c("Up in MCO"   = "#b30000",
                           "Down in MCO" = "#4682B4")),
  annotation_name_side = "top"
)

col_order <- order(pb$meta$deg_group)

ht <- Heatmap(
  heat_mat_z[, col_order],
  name                 = "Z-score",
  col                  = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  top_annotation       = col_anno[col_order],
  right_annotation     = row_anno,
  cluster_columns      = FALSE,
  cluster_rows         = TRUE,
  show_column_names    = TRUE,
  show_row_names       = TRUE,
  row_names_gp         = gpar(fontsize = 10),
  column_names_gp      = gpar(fontsize = 9),
  column_names_rot     = 45,
  heatmap_legend_param = list(title = "Z-score")
)

pdf(file.path(out_dir, "plots", "heatmap_sig_DEGs.pdf"),
    width  = 7,
    height = max(4, nrow(heat_mat_z) * 0.4))
draw(ht)
dev.off()

tp_order <- c("pre_ici", "on_ici", "pre_steroid", "post_steroid")

pbmc_traj <- subset(pbmc,
                    subset = m_group %in% c("MC", "MC+MS", "MC+MS+MG") &
                      timepoint_cat %in% tp_order)

pbmc_traj@meta.data <- pbmc_traj@meta.data %>%
  mutate(
    traj_group = case_when(
      m_group == "MC"                      ~ "MC",
      m_group %in% c("MC+MS", "MC+MS+MG") ~ "MCO",
      TRUE                                 ~ NA_character_
    ),
    donor = sub("_[^_]+$", "", sample_id)
  )

counts_full  <- GetAssayData(pbmc_traj, layer = "counts", assay = "RNA")
meta_traj    <- pbmc_traj@meta.data
samples_traj <- unique(meta_traj$sample_id)

pb_full_list <- lapply(samples_traj, function(s) {
  cells <- rownames(meta_traj[meta_traj$sample_id == s, ])
  if (length(cells) == 1) {
    Matrix::Matrix(counts_full[, cells, drop = FALSE], sparse = TRUE)[, 1]
  } else {
    Matrix::rowSums(counts_full[, cells])
  }
})

pb_full_mat           <- do.call(cbind, pb_full_list)
colnames(pb_full_mat) <- samples_traj

lib_sizes    <- colSums(pb_full_mat)
cpm_full     <- sweep(pb_full_mat, 2, lib_sizes, "/") * 1e6
log_cpm_full <- log2(cpm_full + 1)

samp_meta_traj <- meta_traj %>%
  group_by(sample_id) %>%
  summarise(
    donor         = dplyr::first(donor),
    traj_group    = dplyr::first(traj_group),
    timepoint_cat = dplyr::first(timepoint_cat),
    n_cells       = n(),
    .groups       = "drop"
  )

sig_genes_traj <- sig_genes[sig_genes %in% rownames(log_cpm_full)]

traj_long <- as.data.frame(t(log_cpm_full[sig_genes_traj, ])) %>%
  rownames_to_column("sample_id") %>%
  left_join(samp_meta_traj, by = "sample_id") %>%
  pivot_longer(cols      = all_of(sig_genes_traj),
               names_to  = "gene",
               values_to = "log2_cpm") %>%
  mutate(
    timepoint_cat = factor(timepoint_cat, levels = tp_order),
    traj_group    = factor(traj_group,    levels = c("MC", "MCO"))
  ) %>%
  filter(!is.na(timepoint_cat), !is.na(traj_group),
         donor != "SIC_3")

traj_summary <- traj_long %>%
  group_by(gene, timepoint_cat, traj_group) %>%
  summarise(
    mean_exp = mean(log2_cpm, na.rm = TRUE),
    se_exp   = sd(log2_cpm,  na.rm = TRUE) / sqrt(n()),
    .groups  = "drop"
  )

p_traj <- ggplot(traj_summary,
                 aes(x = timepoint_cat, y = mean_exp,
                     color = traj_group, group = traj_group)) +

  geom_jitter(data  = traj_long,
              aes(x = timepoint_cat, y = log2_cpm,
                  color = traj_group, group = traj_group),
              width = 0.1, size = 1.5, alpha = 0.4) +

  geom_line(linewidth = 1.2) +
  geom_point(aes(y = mean_exp), size = 3) +

  geom_errorbar(aes(ymin = mean_exp - se_exp,
                    ymax = mean_exp + se_exp),
                width = 0.15, linewidth = 0.8) +

  facet_wrap(~ gene, scales = "free_y", ncol = 2) +

  scale_color_manual(values = grp_colors, name = "Group") +

  scale_x_discrete(labels = c("pre_ici"      = "Pre-ICI",
                              "on_ici"       = "On-ICI",
                              "pre_steroid"  = "Pre-steroid",
                              "post_steroid" = "Post-steroid")) +

  labs(
    title   = "MCO Signature Gene Expression Across Timepoints",
    x       = "Timepoint",
    y       = "Expression (log2 CPM)",
    caption = "Points = individual samples; Lines = group mean ± SE"
  ) +

  theme_classic(base_size = 13) +
  border_theme +
  theme(
    axis.text.x     = element_text(angle = 35, hjust = 1),
    strip.text      = element_text(face = "bold", size = 11),
    legend.position = "top",
    plot.title      = element_text(face = "bold", hjust = 0.5)
  )

print(p_traj)

n_genes <- length(sig_genes_traj)
plot_w  <- max(7, ceiling(n_genes / 2) * 3.5)
plot_h  <- ceiling(n_genes / 2) * 4

ggsave(file.path(out_dir, "plots", "trajectory_signature_genes.pdf"),
       plot = p_traj, width = plot_w, height = plot_h, device = "pdf")

table_df <- data.frame(
  Gene = c("GPRC5D-AS1", "NBPF10", "TMEM51", "ZNF578"),
  Gene_Type = c("lncRNA", "Protein-coding", "Protein-coding", "Protein-coding"),
  Log2FoldChange = c(2.93, 0.74, 1.61, 2.16),
  FDR = c(0.000278, 0.012036, 0.023114, 0.023385),
  Known_Biology = c(
    "Antisense lncRNA to plasma cell marker GPRC5D; regulates skeletal muscle factors MyoD/MyoG via miR-520d-5p sponging",
    "NBPF family member; contains DUF1220 protein domains; 1q21.1 CNVs linked to inflammatory/immune disease; NBPF10 variants associated with ME/CFS",
    "Transmembrane protein; TMEM51 polymorphisms associated with Raynaud's syndrome via vasculature and immunity loci",
    "Zinc finger transcription factor; related ZNF members regulate NF-κB/IKK signaling and inflammatory cytokine production"
  ),
  Reference = c(
    "Yu et al., Aging 2023. DOI: 10.18632/aging.205279",
    "Nguyen et al., 2024; GeneCards NBPF10",
    "Hartmann et al., Cell Genomics 2024. DOI: 10.1016/j.xgen.2024.100630",
    "Liu et al., Cells 2019. DOI: 10.3390/cells8121604"
  ),
  stringsAsFactors = FALSE
)

wb <- createWorkbook()
addWorksheet(wb, "Signature_Gene_Annotations")

writeData(wb, "Signature_Gene_Annotations", table_df, startRow = 2, startCol = 1)

header_style <- createStyle(
  fontName    = "Arial",
  fontSize    = 11,
  fontColour  = "white",
  fgFill      = "#2C3E50",
  halign      = "center",
  valign      = "center",
  textDecoration = "bold",
  border      = "TopBottomLeftRight",
  borderColour = "white",
  wrapText    = TRUE
)

addStyle(wb, "Signature_Gene_Annotations",
         style = header_style,
         rows  = 2,
         cols  = 1:ncol(table_df),
         gridExpand = TRUE)

odd_style <- createStyle(
  fontName  = "Arial",
  fontSize  = 10,
  fgFill    = "#F7F7F7",
  valign    = "center",
  border    = "TopBottomLeftRight",
  borderColour = "grey80",
  wrapText  = TRUE
)

even_style <- createStyle(
  fontName  = "Arial",
  fontSize  = 10,
  fgFill    = "white",
  valign    = "center",
  border    = "TopBottomLeftRight",
  borderColour = "grey80",
  wrapText  = TRUE
)

for (i in 1:nrow(table_df)) {
  style <- if (i %% 2 == 1) odd_style else even_style
  addStyle(wb, "Signature_Gene_Annotations",
           style = style,
           rows  = i + 2,
           cols  = 1:ncol(table_df),
           gridExpand = TRUE)
}

gene_style <- createStyle(
  fontName       = "Arial",
  fontSize       = 10,
  textDecoration = "bold",
  valign         = "center",
  wrapText       = TRUE
)

addStyle(wb, "Signature_Gene_Annotations",
         style = gene_style,
         rows  = 3:(nrow(table_df) + 2),
         cols  = 1,
         gridExpand = TRUE)

title_style <- createStyle(
  fontName       = "Arial",
  fontSize       = 13,
  textDecoration = "bold",
  fontColour     = "#2C3E50"
)

writeData(wb, "Signature_Gene_Annotations",
          "MCO Blood Transcriptomic Signature — Upregulated Genes (Pre/On-ICI PBMC)",
          startRow = 1, startCol = 1)

addStyle(wb, "Signature_Gene_Annotations",
         style = title_style,
         rows  = 1, cols  = 1)

setColWidths(wb, "Signature_Gene_Annotations",
             cols   = 1:ncol(table_df),
             widths = c(14, 14, 14, 10, 55, 45))

setRowHeights(wb, "Signature_Gene_Annotations",
              rows    = 3:(nrow(table_df) + 2),
              heights = 60)

saveWorkbook(
  wb,
  file.path(out_dir, "tables", "signature_gene_annotations.xlsx"),
  overwrite = TRUE
)

message("Annotation table saved as Excel")

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

library(DESeq2)
library(tidyverse)
library(pROC)
library(openxlsx)
library(cowplot)
if (!requireNamespace("logistf", quietly = TRUE)) install.packages("logistf")
library(logistf)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R3.4_preMC_signature")

inp <- readRDS(file.path(out_dir, "pseudobulk_inputs.rds"))
pb_counts <- inp$pb_counts; pb_meta <- inp$pb_meta; rm(inp); gc()

y         <- as.integer(pb_meta$deg_group == "MCO")
obs_genes <- c("TMEM51", "NBPF10", "GPRC5D-AS1", "ZNF578")
stopifnot(all(obs_genes %in% rownames(pb_counts)))

norm_split <- function(tr, te, genes) {
  sf_tr <- estimateSizeFactorsForMatrix(pb_counts[, tr, drop = FALSE])
  geo   <- exp(rowMeans(log(pb_counts[, tr, drop = FALSE])))
  sf_te <- estimateSizeFactorsForMatrix(pb_counts[, te, drop = FALSE], geoMeans = geo)
  list(train = t(log2(sweep(pb_counts[genes, tr, drop = FALSE], 2, sf_tr, "/") + 1)),
       test  = t(log2(sweep(pb_counts[genes, te, drop = FALSE], 2, sf_te, "/") + 1)))
}

prep <- function(Xtr, ytr, Xte) {
  mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
  dtr <- as.data.frame(scale(Xtr, mu, s)); dte <- as.data.frame(scale(Xte, mu, s))
  names(dtr) <- names(dte) <- make.names(colnames(Xtr))
  dtr$y <- ytr
  list(dtr = dtr, dte = dte)
}

fit_firth <- function(Xtr, ytr, Xte) {
  d <- prep(Xtr, ytr, Xte)
  fit <- tryCatch(logistf(y ~ ., data = d$dtr, plcontrol = logistpl.control(maxit = 500)),
                  error = function(e) NULL)
  if (is.null(fit)) return(rep(NA_real_, nrow(d$dte)))
  as.numeric(predict(fit, newdata = d$dte, type = "response"))
}

run_cv <- function(fitter) {
  map_dfr(unique(pb_meta$donor), function(id) {
    te <- which(pb_meta$donor == id)
    tr <- setdiff(seq_along(y), te)
    if (length(unique(y[tr])) < 2) { message("  skip ", id, ": one class in training"); return(NULL) }
    x <- norm_split(tr, te, obs_genes)
    pred <- fitter(x$train, y[tr], x$test)
    tibble(left_out = id, donor = pb_meta$donor[te], sample_id = colnames(pb_counts)[te],
           group = pb_meta$deg_group[te], true_y = y[te], n_genes = length(obs_genes), pred_prob = pred)
  })
}

evaluate <- function(d) {
  ok <- !is.na(d$pred_prob)
  base <- tibble(n_predicted = sum(ok), n_not_predicted = sum(!ok),
                 n_MC = sum(d$true_y[ok] == 0), n_MCO = sum(d$true_y[ok] == 1))
  if (base$n_MC == 0 || base$n_MCO == 0)
    return(list(roc = NULL, stats = mutate(base, AUC = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
                                           threshold = NA_real_, sensitivity = NA_real_,
                                           specificity = NA_real_, youden_J = NA_real_)))
  r <- roc(d$true_y[ok], d$pred_prob[ok], levels = c(0, 1), direction = "<", ci = TRUE, quiet = TRUE)
  b <- coords(r, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"),
              transpose = FALSE)[1, ]
  list(roc = r,
       stats = mutate(base, AUC = as.numeric(auc(r)), CI_low = ci(r)[1], CI_high = ci(r)[3],
                      threshold = b$threshold, sensitivity = b$sensitivity, specificity = b$specificity,
                      youden_J = b$sensitivity + b$specificity - 1))
}

cv_list <- list("LODO - Firth (fixed genes)" = run_cv(fit_firth))

ev <- map(cv_list, evaluate)

bt <- theme_classic(base_size = 12) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        plot.title = element_text(face = "bold"))

show <- "LODO - Firth (fixed genes)"
roc_df <- map_dfr(show, function(nm) {
  r <- ev[[nm]]$roc
  tibble(fpr = 1 - r$specificities, tpr = r$sensitivities,
         model = sprintf("%s: AUC %.2f (%.2f–%.2f)", nm,
                         ev[[nm]]$stats$AUC, ev[[nm]]$stats$CI_low, ev[[nm]]$stats$CI_high))
}) %>% arrange(model, fpr, tpr)
lvl <- unique(roc_df$model)[match(show, sub(":.*", "", unique(roc_df$model)))]
roc_df$model <- factor(roc_df$model, levels = lvl)

p_roc <- ggplot(roc_df, aes(fpr, tpr, colour = model, linetype = model)) +
  geom_abline(linetype = "dashed", colour = "grey70") +
  geom_step(direction = "vh", linewidth = 1) +
  scale_colour_manual(values = "#b30000", name = NULL) +
  scale_linetype_manual(values = "solid", name = NULL) +
  coord_equal() +
  labs(x = "False positive rate", y = "True positive rate", title = "Held-out ROC") +
  bt + theme(legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 9))

ggsave(file.path(out_dir, "LODO_Firth_ROC.pdf"), p_roc, width = 5.5, height = 5.5, device = cairo_pdf)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

library(Seurat)
library(dplyr)

setwd(file.path(TMOS_DIR, "Single_cell/Heart/Seurat_by_CellType/Combined"))
merged <- readRDS("heart_minor.rds")

groups_to_keep <- c("MC", "MC+MS+MG")

meta_sub <- merged@meta.data %>%
  filter(m_group %in% groups_to_keep) %>%
  mutate(m_group = factor(m_group, levels = groups_to_keep))

count_table <- table(meta_sub$major_cell_type, meta_sub$sample_id)
prop_matrix <- prop.table(count_table, margin = 2) * 100

scaled_matrix <- t(scale(t(prop_matrix)))

anno_df <- meta_sub %>%
  dplyr::select(sample_id, m_group) %>%
  distinct() %>%
  arrange(m_group, sample_id)

rownames(anno_df) <- anno_df$sample_id

scaled_matrix <- scaled_matrix[, rownames(anno_df)]

m_group_colors <- c(
  "control"   = "#bdbdbd",
  "MC"        = "#4682B4",
  "MC+MS+MG"  = "#b30000"
)

library(ComplexHeatmap)
library(circlize)

col_anno <- HeatmapAnnotation(
  m_group = anno_df$m_group,
  col = list(m_group = m_group_colors),
  show_legend = TRUE
)

output_dir <- paste0(TMOS_DIR, "/Single_cell/Heart/Seurat_by_CellType/Combined/")
file_name <- "MCvsTMOS_CellType_Heatmap.pdf"
full_path <- paste0(output_dir, file_name)

pdf(full_path, width = 10, height = 5.5)

ht <- Heatmap(
  scaled_matrix,
  name = "Z-score",
  top_annotation = col_anno,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  column_split = anno_df$m_group,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 7),
  row_names_gp = gpar(fontsize = 10),

  col = colorRamp2(c(-2, 0, 2), c("#0571b0", "#f7f7f7", "#ca0020")),

  border = TRUE,
  use_raster = FALSE
)

draw(ht, merge_legend = TRUE)
dev.off()

message("Heatmap successfully saved to: ", full_path)

library(ggplot2)
library(ggpubr)
library(patchwork)
library(writexl)

output_dir <- paste0(TMOS_DIR, "/Single_cell/Heart/Seurat_by_CellType/Combined/")
m_group_colors <- c("MC" = "#4682B4", "MC+MS+MG" = "#b30000")
my_comparison <- list(c("MC", "MC+MS+MG"))

all_stats <- list()

process_compartment <- function(df, major_type = NULL, plot_title, y_label, group_col = "minor") {

  if (!is.null(major_type)) {
    sub_data <- df %>% filter(major_cell_type == major_type)
  } else {
    sub_data <- df
    group_col <- "major_cell_type"
  }

  plot_data <- sub_data %>%
    filter(m_group %in% c("MC", "MC+MS+MG")) %>%
    group_by(sample_id, m_group, !!sym(group_col)) %>%
    summarise(count = n(), .groups = "drop_last") %>%
    mutate(proportion = (count / sum(count)) * 100) %>%
    ungroup() %>%
    mutate(m_group = factor(m_group, levels = c("MC", "MC+MS+MG")))

  stats <- plot_data %>%
    group_by(!!sym(group_col)) %>%
    do(w_test = wilcox.test(proportion ~ m_group, data = .)) %>%
    summarise(CellType = !!sym(group_col),
              p_value = w_test$p.value,
              Compartment = plot_title)
  all_stats[[plot_title]] <<- stats

  p <- ggplot(plot_data, aes(x = m_group, y = proportion, fill = m_group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.2, size = 1, alpha = 0.5) +
    facet_wrap(as.formula(paste("~", group_col)), scales = "free_y", ncol = 4) +
    scale_fill_manual(values = m_group_colors) +
    stat_compare_means(comparisons = my_comparison,
                       method = "wilcox.test",
                       label = "p.format",
                       size = 3.2,
                       vjust = 0,
                       bracket.nudge.y = 1) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
    theme_bw() +
    labs(title = plot_title, y = y_label, x = NULL) +
    theme(strip.background = element_rect(fill = "white"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          axis.title.y = element_text(size = 9),
          plot.title = element_text(size = 12, face = "bold"),
          panel.spacing = unit(0.8, "lines"),
          legend.position = "none")

  return(p)
}

p1 <- process_compartment(merged@meta.data, NULL, "Total Tissue", "% of Total Cells")

final_stats_df <- bind_rows(all_stats)
write_xlsx(final_stats_df, paste0(output_dir, "MCvsTMOS_Statistics_Summary.xlsx"))

ggsave(paste0(output_dir, "MCvsTMOS_Major_CellType_Boxplots_TotalTissue.pdf"), p1, width = 11, height = 6)

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Single_cell/Heart/Seurat_by_CellType/Combined/updated_cellchat_institute"))
heart <- readRDS("heart_minor.rds")

heart_MC_subset <- subset(
  heart,
  subset = m_group %in% c("MC", "MC+MS+MG")
)

table(heart_MC_subset$m_group)
table(heart_MC_subset$minor)

heart <- heart_MC_subset
heart$minor <- NULL

saveRDS(heart, "heart_cellchat.rds")

library(CellChat)

heart_MC <- subset(heart, m_group == "MC")
heart_MCMSMG <- subset(heart, m_group == "MC+MS+MG")

cc_MC <- createCellChat(object = heart_MC, group.by = "major_cell_type")
cc_MCMSMG <- createCellChat(object = heart_MCMSMG, group.by = "major_cell_type")

CellChatDB <- CellChatDB.human
cc_MC@DB <- CellChatDB
cc_MCMSMG@DB <- CellChatDB

cc_MC <- subsetData(cc_MC)
cc_MC <- identifyOverExpressedGenes(cc_MC)
cc_MC <- identifyOverExpressedInteractions(cc_MC)

cc_MCMSMG <- subsetData(cc_MCMSMG)
cc_MCMSMG <- identifyOverExpressedGenes(cc_MCMSMG)
cc_MCMSMG <- identifyOverExpressedInteractions(cc_MCMSMG)

detach("package:CellChat", unload = TRUE)
library(CellChat)
library(future)
future::plan("sequential")

cc_MC <- computeCommunProb(cc_MC, type = "triMean", nboot = 1)
cc_MC <- filterCommunication(cc_MC, min.cells = 10)
cc_MC <- computeCommunProbPathway(cc_MC)
cc_MC <- aggregateNet(cc_MC)

detach("package:CellChat", unload = TRUE)
library(CellChat)
library(future)
future::plan("sequential")

cc_MCMSMG <- computeCommunProb(cc_MCMSMG, type = "triMean", nboot = 1)
cc_MCMSMG <- filterCommunication(cc_MCMSMG, min.cells = 10)
cc_MCMSMG <- computeCommunProbPathway(cc_MCMSMG)
cc_MCMSMG <- aggregateNet(cc_MCMSMG)

cc_list <- list(MC = cc_MC, MC_MS_MG = cc_MCMSMG)
cc_merged <- mergeCellChat(cc_list, add.names = names(cc_list))

heart_MC_mgh <- subset(heart_MC, institution == "mgh")
heart_MC_mdacc <- subset(heart_MC, institution == "mdacc")
heart_MCMSMG_mgh <- subset(heart_MCMSMG, institution == "mgh")
heart_MCMSMG_mdacc <- subset(heart_MCMSMG, institution == "mdacc")

keep_celltypes <- c("T_NK_lymphocytes", "Myeloid_cells", "Fibroblast_stromal", "Smooth_muscle_mural", "Endothelial_cells", "Cardiomyocytes")

heart_MC_mgh <- subset(heart_MC_mgh, major_cell_type %in% keep_celltypes)
heart_MC_mdacc <- subset(heart_MC_mdacc, major_cell_type %in% keep_celltypes)
heart_MCMSMG_mgh <- subset(heart_MCMSMG_mgh, major_cell_type %in% keep_celltypes)
heart_MCMSMG_mdacc <- subset(heart_MCMSMG_mdacc, major_cell_type %in% keep_celltypes)

heart_MC_mgh$major_cell_type       <- droplevels(factor(heart_MC_mgh$major_cell_type))
heart_MC_mdacc$major_cell_type     <- droplevels(factor(heart_MC_mdacc$major_cell_type))
heart_MCMSMG_mgh$major_cell_type   <- droplevels(factor(heart_MCMSMG_mgh$major_cell_type))
heart_MCMSMG_mdacc$major_cell_type <- droplevels(factor(heart_MCMSMG_mdacc$major_cell_type))

cc_MC_mgh <- createCellChat(object = heart_MC_mgh, group.by = "major_cell_type")
cc_MC_mdacc <- createCellChat(object = heart_MC_mdacc, group.by = "major_cell_type")
cc_MCMSMG_mgh <- createCellChat(object = heart_MCMSMG_mgh, group.by = "major_cell_type")
cc_MCMSMG_mdacc <- createCellChat(object = heart_MCMSMG_mdacc, group.by = "major_cell_type")

cc_MC_mgh@DB <- CellChatDB.human
cc_MC_mdacc@DB <- CellChatDB.human
cc_MCMSMG_mgh@DB <- CellChatDB.human
cc_MCMSMG_mdacc@DB <- CellChatDB.human

cc_MC_mgh <- subsetData(cc_MC_mgh)
cc_MC_mgh <- identifyOverExpressedGenes(cc_MC_mgh)
cc_MC_mgh <- identifyOverExpressedInteractions(cc_MC_mgh)

cc_MC_mdacc <- subsetData(cc_MC_mdacc)
cc_MC_mdacc <- identifyOverExpressedGenes(cc_MC_mdacc)
cc_MC_mdacc <- identifyOverExpressedInteractions(cc_MC_mdacc)

cc_MCMSMG_mgh <- subsetData(cc_MCMSMG_mgh)
cc_MCMSMG_mgh <- identifyOverExpressedGenes(cc_MCMSMG_mgh)
cc_MCMSMG_mgh <- identifyOverExpressedInteractions(cc_MCMSMG_mgh)

cc_MCMSMG_mdacc <- subsetData(cc_MCMSMG_mdacc)
cc_MCMSMG_mdacc <- identifyOverExpressedGenes(cc_MCMSMG_mdacc)
cc_MCMSMG_mdacc <- identifyOverExpressedInteractions(cc_MCMSMG_mdacc)

cc_MC_mgh <- computeCommunProb(cc_MC_mgh, type = "triMean", nboot = 1)
cc_MC_mgh <- filterCommunication(cc_MC_mgh, min.cells = 10)
cc_MC_mgh <- computeCommunProbPathway(cc_MC_mgh)
cc_MC_mgh <- aggregateNet(cc_MC_mgh)

cc_MC_mdacc <- computeCommunProb(cc_MC_mdacc, type = "triMean", nboot = 1)
cc_MC_mdacc <- filterCommunication(cc_MC_mdacc, min.cells = 10)
cc_MC_mdacc <- computeCommunProbPathway(cc_MC_mdacc)
cc_MC_mdacc <- aggregateNet(cc_MC_mdacc)

cc_MCMSMG_mgh <- computeCommunProb(cc_MCMSMG_mgh, type = "triMean", nboot = 1)
cc_MCMSMG_mgh <- filterCommunication(cc_MCMSMG_mgh, min.cells = 10)
cc_MCMSMG_mgh <- computeCommunProbPathway(cc_MCMSMG_mgh)
cc_MCMSMG_mgh <- aggregateNet(cc_MCMSMG_mgh)

cc_MCMSMG_mdacc <- computeCommunProb(cc_MCMSMG_mdacc, type = "triMean", nboot = 1)
cc_MCMSMG_mdacc <- filterCommunication(cc_MCMSMG_mdacc, min.cells = 10)
cc_MCMSMG_mdacc <- computeCommunProbPathway(cc_MCMSMG_mdacc)
cc_MCMSMG_mdacc <- aggregateNet(cc_MCMSMG_mdacc)

cc_merged_mgh <- mergeCellChat(list(MC = cc_MC_mgh, MC_MS_MG = cc_MCMSMG_mgh), add.names = c("MC", "MC_MS_MG"))
cc_merged_mdacc <- mergeCellChat(list(MC = cc_MC_mdacc, MC_MS_MG = cc_MCMSMG_mdacc), add.names = c("MC", "MC_MS_MG"))

diff_count_all <- cc_merged@net[[2]]$count - cc_merged@net[[1]]$count
diff_count_mgh <- cc_merged_mgh@net[[2]]$count - cc_merged_mgh@net[[1]]$count
diff_count_mdacc <- cc_merged_mdacc@net[[2]]$count - cc_merged_mdacc@net[[1]]$count

diff_weight_all <- cc_merged@net[[2]]$weight - cc_merged@net[[1]]$weight
diff_weight_mgh <- cc_merged_mgh@net[[2]]$weight - cc_merged_mgh@net[[1]]$weight
diff_weight_mdacc <- cc_merged_mdacc@net[[2]]$weight - cc_merged_mdacc@net[[1]]$weight

sign_all <- sign(diff_count_all)
sign_mgh <- sign(diff_count_mgh)
sign_mdacc <- sign(diff_count_mdacc)

common_cells <- intersect(rownames(diff_count_all), rownames(diff_count_mgh))

sign_all_sub <- sign_all[common_cells, common_cells]
sign_mgh_sub <- sign_mgh[common_cells, common_cells]
sign_mdacc_sub <- sign_mdacc[common_cells, common_cells]

consistent_count <- (sign_all_sub == sign_mgh_sub) &
  (sign_mgh_sub == sign_mdacc_sub) &
  (sign_all_sub != 0)

sign_all_w <- sign(diff_weight_all[common_cells, common_cells])
sign_mgh_w <- sign(diff_weight_mgh[common_cells, common_cells])
sign_mdacc_w <- sign(diff_weight_mdacc[common_cells, common_cells])

consistent_weight <- (sign_all_w == sign_mgh_w) &
  (sign_mgh_w == sign_mdacc_w) &
  (sign_all_w != 0)

cat("=== COUNT: Consistent direction across all 3 ===\n")
which(consistent_count, arr.ind = TRUE) |>
  as.data.frame() |>
  dplyr::mutate(sender = rownames(diff_count_all[common_cells, common_cells])[row],
                receiver = colnames(diff_count_all[common_cells, common_cells])[col],
                direction = ifelse(sign_all_sub[consistent_count] > 0, "UP in MC+MS+MG", "DOWN in MC+MS+MG"),
                all = diff_count_all[common_cells, common_cells][consistent_count],
                mgh = diff_count_mgh[consistent_count],
                mdacc = diff_count_mdacc[consistent_count]) |>
  print()

cat("\n=== WEIGHT: Consistent direction across all 3 ===\n")
which(consistent_weight, arr.ind = TRUE) |>
  as.data.frame() |>
  dplyr::mutate(sender = rownames(diff_weight_all[common_cells, common_cells])[row],
                receiver = colnames(diff_weight_all[common_cells, common_cells])[col],
                direction = ifelse(sign_all_w[consistent_weight] > 0, "UP in MC+MS+MG", "DOWN in MC+MS+MG"),
                all = diff_weight_all[common_cells, common_cells][consistent_weight],
                mgh = diff_weight_mgh[consistent_weight],
                mdacc = diff_weight_mdacc[consistent_weight]) |>
  print()

library(openxlsx)

count_df <- data.frame(
  sender = rep(rownames(diff_count_all[common_cells, common_cells]), times = length(common_cells)),
  receiver = rep(colnames(diff_count_all[common_cells, common_cells]), each = length(common_cells)),
  diff_count_all = as.vector(diff_count_all[common_cells, common_cells]),
  diff_count_mgh = as.vector(diff_count_mgh),
  diff_count_mdacc = as.vector(diff_count_mdacc),
  consistent = as.vector(consistent_count),
  direction = ifelse(as.vector(sign_all_sub) > 0, "UP in MC+MS+MG",
                     ifelse(as.vector(sign_all_sub) < 0, "DOWN in MC+MS+MG", "no change"))
)

weight_df <- data.frame(
  sender = rep(rownames(diff_weight_all[common_cells, common_cells]), times = length(common_cells)),
  receiver = rep(colnames(diff_weight_all[common_cells, common_cells]), each = length(common_cells)),
  diff_weight_all = as.vector(diff_weight_all[common_cells, common_cells]),
  diff_weight_mgh = as.vector(diff_weight_mgh),
  diff_weight_mdacc = as.vector(diff_weight_mdacc),
  consistent = as.vector(consistent_weight),
  direction = ifelse(as.vector(sign_all_w) > 0, "UP in MC+MS+MG",
                     ifelse(as.vector(sign_all_w) < 0, "DOWN in MC+MS+MG", "no change"))
)

wb <- createWorkbook()
addWorksheet(wb, "Count")
addWorksheet(wb, "Weight")
writeData(wb, "Count", count_df)
writeData(wb, "Weight", weight_df)

consistent_count_rows <- which(count_df$consistent) + 1
consistent_weight_rows <- which(weight_df$consistent) + 1

addStyle(wb, "Count", style = createStyle(fgFill = "#FFFF00"),
         rows = consistent_count_rows, cols = 1:ncol(count_df), gridExpand = TRUE)
addStyle(wb, "Weight", style = createStyle(fgFill = "#FFFF00"),
         rows = consistent_weight_rows, cols = 1:ncol(weight_df), gridExpand = TRUE)

saveWorkbook(wb, "cellchat_interactions.xlsx", overwrite = TRUE)

saveRDS(cc_MC, "cc_MC.rds")
saveRDS(cc_MCMSMG, "cc_MCMSMG.rds")
saveRDS(cc_merged, "cc_merged.rds")

saveRDS(cc_MC_mgh, "cc_MC_mgh.rds")
saveRDS(cc_MCMSMG_mgh, "cc_MCMSMG_mgh.rds")
saveRDS(cc_merged_mgh, "cc_merged_mgh.rds")

saveRDS(cc_MC_mdacc, "cc_MC_mdacc.rds")
saveRDS(cc_MCMSMG_mdacc, "cc_MCMSMG_mdacc.rds")
saveRDS(cc_merged_mdacc, "cc_merged_mdacc.rds")

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

setwd(file.path(TMOS_DIR, "Single_cell/Heart/Seurat_by_CellType/Combined/updated_cellchat_institute"))

library(CellChat)
library(ComplexHeatmap)
library(circlize)
library(grid)

cc_merged       <- readRDS("cc_merged.rds")
cc_merged_mgh   <- readRDS("cc_merged_mgh.rds")
cc_merged_mdacc <- readRDS("cc_merged_mdacc.rds")

pdf("circle_diff_all.pdf", width = 12, height = 6)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "count", title.name = "Differential Number of Interactions (MC+MS+MG vs MC)")
netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "weight", title.name = "Differential Interaction Strength (MC+MS+MG vs MC)")
dev.off()

pdf("circle_diff_mdacc.pdf", width = 12, height = 6)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_diffInteraction(cc_merged_mdacc, weight.scale = TRUE, measure = "count", title.name = "Differential Number of Interactions - MDACC (MC+MS+MG vs MC)")
netVisual_diffInteraction(cc_merged_mdacc, weight.scale = TRUE, measure = "weight", title.name = "Differential Interaction Strength - MDACC (MC+MS+MG vs MC)")
dev.off()

pdf("circle_diff_mgh.pdf", width = 12, height = 6)
par(mfrow = c(1,2), xpd = TRUE)
netVisual_diffInteraction(cc_merged_mgh, weight.scale = TRUE, measure = "count", title.name = "Differential Number of Interactions - MGH (MC+MS+MG vs MC)")
netVisual_diffInteraction(cc_merged_mgh, weight.scale = TRUE, measure = "weight", title.name = "Differential Interaction Strength - MGH (MC+MS+MG vs MC)")
dev.off()

diff_weight_all   <- cc_merged@net[[2]]$weight       - cc_merged@net[[1]]$weight
diff_weight_mgh   <- cc_merged_mgh@net[[2]]$weight   - cc_merged_mgh@net[[1]]$weight
diff_weight_mdacc <- cc_merged_mdacc@net[[2]]$weight - cc_merged_mdacc@net[[1]]$weight

common_cells <- Reduce(intersect, list(
  rownames(diff_weight_all),
  rownames(diff_weight_mgh),
  rownames(diff_weight_mdacc)
))
cat("Common cell types across all 3:", paste(common_cells, collapse = ", "), "\n")

diff_weight_all   <- diff_weight_all[common_cells, common_cells]
diff_weight_mgh   <- diff_weight_mgh[common_cells, common_cells]
diff_weight_mdacc <- diff_weight_mdacc[common_cells, common_cells]

weight_limit <- max(abs(c(diff_weight_all, diff_weight_mgh, diff_weight_mdacc)), na.rm = TRUE)
cat("Color scale limit (+/-):", weight_limit, "\n")

col_fun <- colorRamp2(
  c(-weight_limit, 0, weight_limit),
  c("#2166AC", "white", "#D6604D")
)

make_ht <- function(mat, title, ht_name) {
  Heatmap(
    matrix            = mat,
    name              = ht_name,
    col               = col_fun,
    column_title      = title,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    row_names_side    = "left",
    column_names_side = "bottom",
    row_names_gp      = gpar(fontsize = 9),
    column_names_gp   = gpar(fontsize = 9),
    show_heatmap_legend = FALSE,
    border              = TRUE,
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.text(round(mat[i, j], 2), x, y, gp = gpar(fontsize = 7))
    }
  )
}

ht_all   <- make_ht(diff_weight_all,   "All\n(MC+MS+MG vs MC)",   "All")
ht_mgh   <- make_ht(diff_weight_mgh,   "MGH\n(MC+MS+MG vs MC)",   "MGH")
ht_mdacc <- make_ht(diff_weight_mdacc, "MDACC\n(MC+MS+MG vs MC)", "MDACC")

lgd <- Legend(
  col_fun   = col_fun,
  title     = "D Strength\n(MC+MS+MG - MC)",
  direction = "vertical"
)

pdf("diff_strength_heatmaps_3way.pdf", width = 18, height = 7)
draw(
  ht_all + ht_mgh + ht_mdacc,
  annotation_legend_list = list(lgd),
  heatmap_legend_side    = "right",
  annotation_legend_side = "right",
  padding                = unit(c(5, 5, 5, 5), "mm")
)
dev.off()

cat("Saved: diff_strength_heatmaps_3way.pdf\n")

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(msigdbr)
library(writexl)

base_dir <- file.path(TMOS_DIR, "Clean/reviewer_comments")
out_dir  <- file.path(base_dir, "R2.2_benchmark")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
col_mc   <- "#4682B4"
col_tmos <- "#b30000"

nm_core <- c("TAB2","MAPK8","UBE2V1","NFKB1","MAP2K4","BTRC","CREB1",
             "PPP2CB","RPS6KA5","MEF2A","RPS6KA3","FBXW11","MAP2K1","DUSP4")

h <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
              error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
hall <- function(nm) setdiff(unique(h$gene_symbol[h$gs_name == nm]), nm_core)

progs <- list(
  `IL-17 signaling–related` = nm_core,
  `Cytotoxic CD8`           = c("GZMA","GZMB","GZMH","PRF1","GNLY","NKG7"),
  `IFN-γ response`          = hall("HALLMARK_INTERFERON_GAMMA_RESPONSE"),
  `TNF-α/NF-κB`             = hall("HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
  `IL-6/JAK-STAT3`          = hall("HALLMARK_IL6_JAK_STAT3_SIGNALING")
)
sapply(progs, length)

heart <- readRDS(file.path(base_dir, "heart_3232026.rds"))
DefaultAssay(heart) <- "RNA"
tnk <- subset(heart, subset = major_cell_type == "T_NK_lymphocytes" &
                m_group %in% c("control", "MC", "MC+MS+MG"))
rm(heart); gc()

tnk <- NormalizeData(tnk)
for (i in seq_along(progs)) {
  g <- intersect(progs[[i]], rownames(tnk))
  tnk <- AddModuleScore(tnk, features = list(g), name = paste0("P", i, "_"), seed = 1)
}
md <- tnk@meta.data
rm(tnk); gc()

sc_cols <- paste0("P", seq_along(progs), "_1")
donor <- md %>%
  dplyr::mutate(grp = factor(dplyr::recode(as.character(m_group), "MC+MS+MG" = "TMOS"),
                             levels = c("control", "MC", "TMOS"))) %>%
  dplyr::group_by(sample_id, grp, institution) %>%
  dplyr::summarise(n_cells = dplyr::n(), dplyr::across(dplyr::all_of(sc_cols), mean), .groups = "drop") %>%
  dplyr::filter(n_cells >= 10) %>%
  tidyr::pivot_longer(dplyr::all_of(sc_cols), names_to = "prog", values_to = "score") %>%
  dplyr::mutate(prog = names(progs)[as.integer(sub("P(\\d+)_1", "\\1", prog))])

ctrl <- donor %>% dplyr::filter(grp == "control") %>%
  dplyr::group_by(prog, institution) %>% dplyr::summarise(ctrl = median(score), .groups = "drop")
donor <- donor %>% dplyr::left_join(ctrl, by = c("prog", "institution")) %>%
  dplyr::mutate(score_adj = score - ctrl)

auc_fun <- function(x, g) {
  w <- wilcox.test(x[g == "TMOS"], x[g == "MC"], exact = FALSE)
  c(p = w$p.value, auc = unname(w$statistic) / (sum(g == "TMOS") * sum(g == "MC")))
}

mapk38 <- c("NOD1","TAB1","CHUK","CREB1","ATF2","MAPK14","DUSP6","ELK1","TAB2","FBXW11",
            "IKBKB","IRAK1","IRAK2","MEF2A","MEF2C","ATF1","NFKB1","PPP2CA","PPP2R1A","MAPK1",
            "MAPK3","MAPK7","MAPK8","MAPK11","MAPK9","MAPK10","MAP2K1","NOD2","MAP2K4","SKP1",
            "MAP3K7","TRAF6","CUL1","IKBKG","RIPK2","BTRC","RPS6KA5","MAPKAPK2")
il17_43 <- c(mapk38, "IL17A","IL17F","IL25","IL17RA","IL17RB")
length(il17_43)

heart <- readRDS(file.path(base_dir, "heart_3232026.rds"))
DefaultAssay(heart) <- "RNA"
tnk <- subset(heart, subset = major_cell_type == "T_NK_lymphocytes" &
                m_group %in% c("control", "MC", "MC+MS+MG"))
rm(heart); gc()

tnk <- NormalizeData(tnk)
g43 <- intersect(il17_43,  rownames(tnk)); cat(length(g43), "of 43 found\n")

tnk <- AddModuleScore(tnk, features = list(g43), name = "M43_", seed = 1)
md43 <- tnk@meta.data
rm(tnk); gc()

d43 <- md43 %>%
  dplyr::mutate(grp = factor(dplyr::recode(as.character(m_group), "MC+MS+MG" = "TMOS"),
                             levels = c("control", "MC", "TMOS"))) %>%
  dplyr::group_by(sample_id, grp, institution) %>%
  dplyr::summarise(n_cells = dplyr::n(),
                   `IL-17 signaling–related (43-gene, spatial)` = mean(M43_1), .groups = "drop") %>%
  dplyr::filter(n_cells >= 10) %>%
  tidyr::pivot_longer(dplyr::starts_with("IL-17"), names_to = "prog", values_to = "score")

ctrl43 <- d43 %>% dplyr::filter(grp == "control") %>%
  dplyr::group_by(prog, institution) %>% dplyr::summarise(ctrl = median(score), .groups = "drop")
d43 <- d43 %>% dplyr::left_join(ctrl43, by = c("prog", "institution")) %>%
  dplyr::mutate(score_adj = score - ctrl)

donor_all <- dplyr::bind_rows(donor, d43)
dd_all <- donor_all %>% dplyr::filter(grp %in% c("MC", "TMOS")) %>% droplevels()

n_genes_all <- c(sapply(progs, length),
                 `IL-17 signaling–related (43-gene, spatial)` = length(g43))

bench_all <- dd_all %>% dplyr::group_by(prog) %>%
  dplyr::summarise(p_raw = auc_fun(score, grp)["p"],     auc_raw = auc_fun(score, grp)["auc"],
                   p_adj = auc_fun(score_adj, grp)["p"], auc_adj = auc_fun(score_adj, grp)["auc"],
                   .groups = "drop") %>%
  dplyr::mutate(n_genes = n_genes_all[prog]) %>%
  dplyr::arrange(dplyr::desc(auc_adj))
as.data.frame(bench_all)

nice <- c(`IL-17 signaling–related`                    = "IL-17 sig.–related\n(14-gene core)",
          `IL-17 signaling–related (43-gene, spatial)` = "IL-17 sig.–related\n(43-gene module)",
          `IL-6/JAK-STAT3` = "IL-6/JAK-STAT3", `TNF-α/NF-κB` = "TNF-α/NF-κB",
          `IFN-γ response` = "IFN-γ response", `Cytotoxic CD8` = "Cytotoxic CD8")

ord <- bench_all %>% dplyr::arrange(dplyr::desc(auc_adj)) %>% dplyr::pull(prog)

auc_bar <- bench_all %>%
  dplyr::mutate(label = factor(nice[prog], levels = rev(nice[ord])),
                il17  = grepl("IL-17", prog))

pA_auc <- ggplot(auc_bar, aes(auc_adj, label, fill = il17)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40") +
  geom_text(aes(label = sprintf("%.2f", auc_adj)), hjust = -0.2, size = 3.5) +
  scale_fill_manual(values = c(`TRUE` = col_tmos, `FALSE` = "grey60"), guide = "none") +
  scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = "AUC, TMOS vs MC (donor level; 0.5 = no separation)", y = NULL,
       title = "Separation of TMOS from MC by program") +
  theme_classic(base_size = 11) +
  theme(axis.line = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
        plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "TNK_program_benchmark_AUC.pdf"), pA_auc, width = 6.5, height = 5, device = cairo_pdf)

write_xlsx(list(Stats = bench_all, Donor_scores = donor_all),
           file.path(out_dir, "TNK_program_benchmark.xlsx"))

rm(list = setdiff(ls(), "TMOS_DIR")); invisible(gc())
