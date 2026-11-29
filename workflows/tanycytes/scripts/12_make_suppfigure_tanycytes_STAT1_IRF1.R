# =============================================================================
# 12_make_suppfigure_tanycytes_STAT1_IRF1.R
# Hypothalamic microglia manuscript | Supplementary Figure: tanycytes
#
# Run AFTER: 05_extract_tanycytes_STAT1_IRF1.R
#
# A: Original-parent UMAP (tanycyte subtypes; purely descriptive)
# B: Per-mouse WT-centered immune program scores (2 biological mice/group)
# C: Pseudobulk Stat1-null vs WT / Irf1-null vs WT gene log2FC heatmap
#
# Secondary exports: sample counts, all-gene exploratory edgeR results,
# genotype composition QC and a per-subtype program-score sensitivity table.
#
# NOT TESTED by this analysis: cell-cell signaling, direct STAT1/IRF1 binding,
# IRF7 KO, menstrual/estrous cycling or in vivo leukocyte infiltration.
# Estrous stage not recorded; n=2/group; germline knockouts.
# No reclustering/Harmony correction. Biological sample = mouse.
#
# Optional published signature (only if YOU provide a verified gene CSV):
#   TANY_MT8_SIGNATURE_FILE=/path/to/verified_mT8_genes.csv Rscript ...
# File must contain a 'gene' column; it will be reported as 'mT.8 (supplied)'.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(ggplot2)
  library(patchwork)
})

set.seed(1234)
root_dir <- Sys.getenv("HYPOTHALAMUS_ROOT")
if (!nzchar(root_dir)) stop("Set HYPOTHALAMUS_ROOT to the project directory.")
analysis_dir <- file.path(root_dir, "data/DysHyDD/RNA/analysis_5001000",
                          "12_tanycytes_STAT1_IRF1")
infile <- file.path(analysis_dir, "rds", "tanycytes_primary_STAT1_IRF1.rds")
out_csv <- file.path(analysis_dir, "csv")
out_rds <- file.path(analysis_dir, "rds")
fig_dir <- file.path(root_dir, "plots/Manuscript_Hypothalamic_Microglia/drylab",
                     "Supp_Tanycytes_STAT1_IRF1")
for (d in c(out_csv, out_rds, fig_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(infile)) stop("Missing extracted tanycytes: run script 05 first: ", infile)

save_panel <- function(p, stem, width, height) {
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), p, width = width, height = height,
         bg = "white", device = if (capabilities("cairo")) cairo_pdf else "pdf")
  ggsave(file.path(fig_dir, paste0(stem, ".png")), p, width = width, height = height,
         bg = "white", dpi = 450)
}
theme_manuscript <- function() {
  theme_classic(base_size = 8.5, base_family = "sans") +
    theme(axis.line = element_line(linewidth = 0.35),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold.italic", size = 10),
          legend.title = element_text(size = 7.5),
          legend.text = element_text(size = 7.2),
          plot.margin = margin(5, 5, 5, 5))
}
geno_levels <- c("WT", "Stat1-null", "Irf1-null")
geno_cols <- c("WT" = "#E4572E", "Stat1-null" = "#2B2D42", "Irf1-null" = "#7C8DB5")
cluster_cols <- c("3" = "#8E6C8A", "4" = "#5E7186", "13" = "#3C8D93", "20" = "#C98A1E", "32" = "#B8336A")

# The identifiers are the original 6 adult hypothalamic samples from script 01.
manifest <- data.frame(sample_id = c("TKI1", "TKI2", "TKH2", "TKH3", "TKH6", "TKH7"),
                       genotype = c("WT", "WT", "Stat1-null", "Stat1-null", "Irf1-null", "Irf1-null"),
                       stringsAsFactors = FALSE)
obj <- readRDS(infile)
required_cols <- c("sample_id", "genotype", "region", "parent_cluster")
if (length(setdiff(required_cols, colnames(obj@meta.data))))
  stop("Missing mandatory metadata fields in extracted tanycytes.")
if (!"counts" %in% Layers(obj[["RNA"]]))
  stop("RNA count layer unavailable. Run script 05 with RNA JoinLayers support.")
meta <- obj@meta.data
meta$sample_id <- as.character(meta$sample_id)
meta$genotype <- as.character(meta$genotype)
meta$region <- as.character(meta$region)
meta$parent_cluster <- as.character(meta$parent_cluster)
if (!all(meta$sample_id %in% manifest$sample_id) || any(meta$region != "Hypothalamus"))
  stop("Unexpected sample IDs or tissue region. Stop to avoid mislabeled contrasts.")
expected <- manifest$genotype[match(meta$sample_id, manifest$sample_id)]
if (!identical(as.character(meta$genotype), as.character(expected)))
  stop("Genotype metadata disagree with the original input manifest.")
if (!all(meta$parent_cluster %in% c("3", "4", "13", "20", "32")))
  stop("Unexpected clusters in tanycyte analysis.")
if (!setequal(unique(meta$parent_cluster), c("3", "4", "13", "20", "32")))
  stop("One or more required tanycyte clusters is absent; check script 05.")

cell_counts <- merge(
  manifest,
  aggregate(rep(1L, nrow(meta)), list(sample_id = meta$sample_id), sum),
  by = "sample_id", all.x = TRUE, sort = FALSE
)
names(cell_counts)[names(cell_counts) == "x"] <- "n_tanycytes"
cell_counts$n_tanycytes[is.na(cell_counts$n_tanycytes)] <- 0L
cell_counts <- cell_counts[match(manifest$sample_id, cell_counts$sample_id), , drop = FALSE]
write.csv(cell_counts, file.path(out_csv, "05_mouse_cell_numbers_for_pseudobulk.csv"), row.names = FALSE)

min_cells <- as.integer(Sys.getenv("TANY_MIN_CELLS", "20"))
if (is.na(min_cells) || min_cells < 1L) stop("TANY_MIN_CELLS must be a positive integer.")
if (any(cell_counts$n_tanycytes < min_cells)) {
  stop("Some mouse samples contain fewer than ", min_cells,
       " tanycytes from the five included clusters. No inferential model run. See 05_mouse_cell_numbers_for_pseudobulk.csv.")
}
message("Tanycytes per sample (clusters 3,4,13,20,32): ",
        paste(cell_counts$sample_id, cell_counts$n_tanycytes, sep = "=", collapse = "; "))

# ---- Pseudobulk counts: sum original RNA UMI per biological sample --------------
raw <- GetAssayData(obj, assay = "RNA", layer = "counts")
counts <- do.call(cbind, lapply(manifest$sample_id, function(s) {
  ids <- rownames(meta)[meta$sample_id == s]
  Matrix::rowSums(raw[, ids, drop = FALSE])
}))
rownames(counts) <- rownames(raw)
colnames(counts) <- manifest$sample_id
if (any(counts < 0) || any(!is.finite(counts))) stop("Pseudobulk counts contain invalid values.")
if (all(counts == 0)) stop("RNA pseudobulk is entirely zero.")
saveRDS(counts, file.path(out_rds, "tanycyte_pseudobulk_counts_genes_by_mouse.rds"))

# Standard edgeR QL workflow. n=2/group -> tests exploratory and underpowered.
# Normalize after expression filtering but preserve original library sizes.
y <- edgeR::DGEList(counts = counts, samples = manifest)
keep <- edgeR::filterByExpr(y, group = factor(manifest$genotype, levels = geno_levels))
if (sum(keep) < 100) stop("Too few genes pass expression filtering; inspect counts/QC.")
nf <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = TRUE])$samples$norm.factors
y$samples$norm.factors <- nf
yfit <- y[keep, , keep.lib.sizes = TRUE]
normalized_logcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
normalized_cpm <- edgeR::cpm(y, log = FALSE)
write.csv(y$samples, file.path(out_csv, "06_pseudobulk_library_QC.csv"), row.names = TRUE)

design <- model.matrix(~ 0 + factor(manifest$genotype, levels = geno_levels))
colnames(design) <- c("WT", "Stat1", "Irf1")
if (qr(design)$rank != ncol(design)) stop("Unidentifiable genotype contrasts.")
yfit <- edgeR::estimateDisp(yfit, design = design, robust = FALSE)
fit <- edgeR::glmQLFit(yfit, design = design, robust = FALSE)
res_Stat1 <- edgeR::topTags(edgeR::glmQLFTest(fit, contrast = c(-1, 1, 0)),
                            n = Inf, sort.by = "none")$table
res_Irf1 <- edgeR::topTags(edgeR::glmQLFTest(fit, contrast = c(-1, 0, 1)),
                           n = Inf, sort.by = "none")$table
format_de <- function(df, contrast) {
  z <- as.data.frame(df, stringsAsFactors = FALSE)
  z$gene <- rownames(z)
  z$contrast <- contrast
  z[, c("gene", "contrast", setdiff(names(z), c("gene", "contrast"))), drop = FALSE]
}
write.csv(format_de(res_Stat1, "Stat1-null_vs_WT"),
          file.path(out_csv, "07_tanycyte_Stat1-null_vs_WT_edgeR_QL_exploratory.csv"), row.names = FALSE)
write.csv(format_de(res_Irf1, "Irf1-null_vs_WT"),
          file.path(out_csv, "07_tanycyte_Irf1-null_vs_WT_edgeR_QL_exploratory.csv"), row.names = FALSE)

# Note: Avoid tautological knockout-marker effects in gene-set scores.
programs <- list(
  "Interferon response" = c("Irf7", "Irf9", "Isg15", "Ifit1", "Ifit3", "Mx1", "Rsad2", "Usp18", "Oas1a", "Cxcl10"),
  "Antigen processing" = c("B2m", "Tap1", "H2-K1", "H2-D1", "Psmb8")
)
# An optional published gene list is never inferred from the paper's abstract.
external_signature <- Sys.getenv("TANY_MT8_SIGNATURE_FILE", "")
if (nzchar(external_signature)) {
  if (!file.exists(external_signature)) stop("Published mT.8 signature file missing: ", external_signature)
  sig <- read.csv(external_signature, stringsAsFactors = FALSE)
  if (!"gene" %in% names(sig)) stop("Published signature CSV needs a column named 'gene'.")
  g <- unique(trimws(as.character(sig$gene)))
  g <- setdiff(g[nzchar(g)], c("Stat1", "Irf1"))
  programs[["mT.8 (supplied)"]] <- g
}

# Require CPM >= 1 in at least two biological samples (not single cells).
expressed_for_score <- rowSums(normalized_cpm >= 1) >= 2
score_gene_table <- do.call(rbind, lapply(names(programs), function(p) {
  genes <- unique(programs[[p]])
  data.frame(program = p, gene = genes,
             in_matrix = genes %in% rownames(normalized_cpm),
             passes_score_expression = genes %in% rownames(normalized_cpm)[expressed_for_score],
             edgeR_tested = genes %in% rownames(yfit), stringsAsFactors = FALSE)
}))
write.csv(score_gene_table, file.path(out_csv, "08_program_gene_availability.csv"), row.names = FALSE)

score_by_program <- function(logcpm, cpm, groups, sample_ids, wt_ids, xprograms) {
  do.call(rbind, lapply(names(xprograms), function(nm) {
    gs <- intersect(xprograms[[nm]], rownames(logcpm))
    gs <- gs[rowSums(cpm[gs, , drop = FALSE] >= 1) >= 2]
    if (length(gs) < 2L) {
      warning("Program has fewer than two measured genes: ", nm)
      values <- rep(NA_real_, ncol(logcpm))
    } else {
      # Each gene is centered on its WT mean; average equally across genes.
      centered <- sweep(logcpm[gs, , drop = FALSE], 1,
                        rowMeans(logcpm[gs, wt_ids, drop = FALSE]), "-")
      values <- colMeans(centered)
    }
    data.frame(sample_id = sample_ids,
               genotype = groups,
               program = nm,
               score_vs_WT = unname(values),
               n_genes = length(gs),
               genes_used = paste(gs, collapse = ";"), stringsAsFactors = FALSE)
  }))
}
wt_samp <- manifest$sample_id[manifest$genotype == "WT"]
program_scores <- score_by_program(normalized_logcpm, normalized_cpm,
                                   manifest$genotype, manifest$sample_id,
                                   wt_samp, programs)
write.csv(program_scores, file.path(out_csv, "09_program_scores_per_mouse.csv"), row.names = FALSE)
if (all(is.na(program_scores$score_vs_WT)))
  stop("All program scores undefined. Inspect 08_program_gene_availability.csv.")

# ---- Subtype-composition sensitivity / exploratory per-subtype score table -----
subtype_counts <- as.data.frame(table(sample_id = factor(meta$sample_id, levels = manifest$sample_id),
                                      cluster = factor(meta$parent_cluster,
                                                       levels = intersect(c("3", "4", "13", "20", "32"),
                                                                          unique(meta$parent_cluster)))))
names(subtype_counts) <- c("sample_id", "cluster", "n_cells")
subtype_counts$genotype <- manifest$genotype[match(subtype_counts$sample_id, manifest$sample_id)]
write.csv(subtype_counts, file.path(out_csv, "10_subtype_composition_by_mouse.csv"), row.names = FALSE)

# Within-subtype means are output for exploratory QC only, not used in the figure.
subtype_score_rows <- list()
for (cl in unique(meta$parent_cluster)) {
  scount <- subtype_counts[subtype_counts$cluster == cl, , drop = FALSE]
  if (nrow(scount) != 6L || any(scount$n_cells < 10L)) next
  mat <- do.call(cbind, lapply(manifest$sample_id, function(s) {
    ids <- rownames(meta)[meta$sample_id == s & meta$parent_cluster == cl]
    Matrix::rowSums(raw[, ids, drop = FALSE])
  }))
  rownames(mat) <- rownames(raw)
  colnames(mat) <- manifest$sample_id
  z <- edgeR::DGEList(counts = mat)
  k <- edgeR::filterByExpr(z, group = factor(manifest$genotype, levels = geno_levels))
  if (sum(k) < 100) next
  z$samples$norm.factors <- edgeR::calcNormFactors(z[k, , keep.lib.sizes = TRUE])$samples$norm.factors
  small_scores <- score_by_program(edgeR::cpm(z, log = TRUE, prior.count = 2),
                                   edgeR::cpm(z, log = FALSE), manifest$genotype,
                                   manifest$sample_id, wt_samp, programs)
  small_scores$cluster <- cl
  subtype_score_rows[[cl]] <- small_scores
}
if (length(subtype_score_rows))
  write.csv(do.call(rbind, subtype_score_rows),
            file.path(out_csv, "11_within_subtype_program_scores_exploratory.csv"), row.names = FALSE)

# ---- Panel A: parent UMAP, original unsupervised cluster labels --------------
reductions <- grep("umap", names(obj@reductions), value = TRUE, ignore.case = TRUE)
if (!length(reductions)) stop("Stored parent UMAP absent; use original processed object with UMAP.")
emb <- Embeddings(obj, reduction = reductions[1])[, 1:2, drop = FALSE]
colnames(emb) <- c("UMAP_1", "UMAP_2")
plot_cells <- cbind(as.data.frame(emb),
                    sample_id = meta[rownames(emb), "sample_id"],
                    genotype = meta[rownames(emb), "genotype"],
                    cluster = meta[rownames(emb), "parent_cluster"])
plot_cells$cluster <- factor(plot_cells$cluster, levels = names(cluster_cols))
plot_cells$genotype <- factor(plot_cells$genotype, levels = geno_levels)
write.csv(plot_cells, file.path(out_csv, "12_panel_A_original_UMAP_coordinates.csv"), row.names = TRUE)

pA <- ggplot(plot_cells, aes(UMAP_1, UMAP_2, color = cluster)) +
  geom_point(size = 0.3, alpha = 0.65) +
  coord_equal() +
  scale_color_manual(values = cluster_cols, drop = TRUE,
                     labels = function(x) {
                       labs <- c(`13` = "Alpha-like 13", `20` = "Rax/Gpr50 20",
                                 `32` = "Alpha-like 32", `3` = "Ependymoglial-like 3",
                                 `4` = "Progenitor-like 4")
                       unname(labs[x])
                     }) +
  theme_void(base_size = 8.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.key.width = grid::unit(3, "mm"), plot.title = element_text(face = "bold.italic")) +
  labs(title = "A  Tanycyte populations")
save_panel(pA, "SuppTany_A_original_parent_UMAP", 4.3, 4.3)
pA_geno <- ggplot(plot_cells, aes(UMAP_1, UMAP_2, color = genotype)) +
  geom_point(size = 0.2, alpha = 0.7) + facet_wrap(~ genotype, nrow = 1) +
  scale_color_manual(values = geno_cols) + coord_equal() + theme_void(base_size = 9) +
  theme(legend.position = "none", strip.text = element_text(face = "bold")) +
  labs(title = "QC only: parent UMAP by genotype")
save_panel(pA_geno, "QC_tanycyte_UMAP_by_genotype", 8.0, 3.0)

# ---- Panel B: per-mouse score; no per-cell inferential statistics -----------
score_plot <- subset(program_scores, is.finite(score_vs_WT))
score_plot$genotype <- factor(score_plot$genotype, levels = geno_levels)
score_plot$program <- factor(score_plot$program, levels = names(programs))
mean_plot <- aggregate(score_vs_WT ~ program + genotype, data = score_plot, FUN = mean)
pB <- ggplot(score_plot, aes(x = genotype, y = score_vs_WT, color = genotype)) +
  geom_hline(yintercept = 0, color = "grey72", linewidth = 0.35, linetype = 2) +
  geom_point(position = position_jitter(width = 0.075, height = 0, seed = 1234), size = 1.9) +
  geom_segment(data = mean_plot, inherit.aes = FALSE,
               aes(x = as.numeric(genotype) - 0.24, xend = as.numeric(genotype) + 0.24,
                   y = score_vs_WT, yend = score_vs_WT),
               color = "black", linewidth = 0.75) +
  facet_wrap(~ program, ncol = 1, scales = "free_y") +
  scale_color_manual(values = geno_cols) +
  labs(title = "B  Immune-associated expression",
       x = NULL, y = "WT-centered mean log2 CPM") +
  theme_manuscript() +
  theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
save_panel(pB, "SuppTany_B_program_scores_mouse_level", 4.5, 5.2)

# ---- Panel C: gene-level pseudobulk effects (not synthetic effect scores) ---
gene_programs <- list(
  "Regulators" = c("Stat1", "Irf1", "Irf7", "Irf9"),
  "Interferon response" = c("Ifit1", "Ifit3", "Isg15", "Mx1", "Rsad2", "Usp18", "Oas1a"),
  "Immune / chemokine" = c("Cxcl10", "Ccl2"),
  "Antigen processing" = c("B2m", "Tap1", "H2-K1", "Psmb8")
)
annot <- do.call(rbind, lapply(names(gene_programs), function(nm) {
  data.frame(program = nm, gene = gene_programs[[nm]], stringsAsFactors = FALSE)
}))
annot <- subset(annot, gene %in% rownames(raw))
if (!nrow(annot)) stop("None of the nominated immune genes found in RNA matrix.")

contrast_effect <- function(de, lbl) {
  data.frame(gene = rownames(de), contrast = lbl,
             logFC = de$logFC, PValue = de$PValue, FDR = de$FDR,
             stringsAsFactors = FALSE)
}
effect_long <- rbind(contrast_effect(res_Stat1, "Stat1-null"),
                     contrast_effect(res_Irf1, "Irf1-null"))
# Construct BOTH contrasts per nominated gene, including untested genes as NA.
heat_grid <- merge(annot, data.frame(contrast = c("Stat1-null", "Irf1-null")),
                   by = NULL, all = TRUE)
heat <- merge(heat_grid, effect_long, by = c("gene", "contrast"),
              all.x = TRUE, sort = FALSE)
heat$contrast <- factor(heat$contrast, levels = c("Stat1-null", "Irf1-null"))
heat$program <- factor(heat$program, levels = names(gene_programs))
heat$gene <- factor(heat$gene, levels = rev(annot$gene))
write.csv(heat, file.path(out_csv, "13_panel_C_selected_immune_genes_edgeR_effects.csv"), row.names = FALSE)
lim <- min(3, max(1, ceiling(max(abs(heat$logFC), na.rm = TRUE) * 2) / 2))
if (!is.finite(lim)) lim <- 2
pC <- ggplot(heat, aes(x = contrast, y = gene, fill = logFC)) +
  geom_tile(width = 0.96, height = 0.96, color = "white", linewidth = 0.25) +
  facet_grid(program ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(low = "#3A5A9B", mid = "#F7F7F7", high = "#B2394A",
                       midpoint = 0, limits = c(-lim, lim), oob = scales::squish,
                       na.value = "grey85", name = "log2FC") +
  theme_manuscript() +
  theme(axis.title = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1),
        strip.text.y = element_text(angle = 0, size = 7),
        legend.position = "right", panel.spacing.y = grid::unit(0.6, "mm")) +
  labs(title = "C  Pseudobulk responses")
save_panel(pC, "SuppTany_C_immune_gene_logFC_heatmap", 5.3, 6.4)

# A three-panel supplementary figure. Standalone larger panels also saved.
full <- pA + pB + pC + patchwork::plot_layout(ncol = 3, widths = c(1.04, 1.12, 1.32))
save_panel(full, "SuppTany_ABC_combined", 13.8, 6.2)

writeLines(c(
  "Supplementary tanycyte analyses — STAT1/IRF1 germline KO",
  "Input: original adult KO broad Seurat object -> script 05",
  "Included populations: adult KO annotated clusters 3,4,13,20,32 (all analyzed together)",
  "A: parental UMAP, descriptive only; no new clustering",
  "B: mean log2CPM per gene, centered on average WT mouse; mouse = n=1 point",
  "C: edgeR QL pseudobulk tests on original RNA counts (n=2 mice/genotype)",
  "Grey tiles: gene not available for tested contrast (not zero effect)",
  "Nominal P values/FDR are exported but not overinterpreted, given n=2/group",
  "RNA programs are candidate immune-response signatures, NOT established mT.8 labels",
  paste("Supplied mT.8 signature:", if (nzchar(external_signature)) external_signature else "none"),
  "No genotype-specific estrous stage information; potential biological confound",
  "Potential subtype-composition differences must be examined before genotype claims",
  "Germline KO does not demonstrate direct transcriptional regulation or intercellular signaling"
), file.path(analysis_dir, "FIGURE_METHODS_AND_LIMITATIONS.txt"))
message("Complete. Figure: ", file.path(fig_dir, "SuppTany_ABC_combined.pdf"))
