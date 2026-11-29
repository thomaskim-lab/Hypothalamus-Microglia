# =============================================================================
# 05_extract_tanycytes_STAT1_IRF1.R
# Hypothalamic microglia manuscript | supplemental tanycyte analysis | Step 1
#
# Purpose
#   Extract ALL FIVE specified adult KO tanycyte/tanycyte-like clusters from
#   the original broad Seurat object and analyze them together (no review gate).
#
# INCLUDED in main analysis: 3, 4, 13, 20, 32.
#   3  = tanycyte/ependymal-like astroglia
#   4  = astrocyte/tanycyte progenitor-like
#   13 = alpha-like tanycytes
#   20 = Rax/Gpr50 tanycytes
#   32 = additional alpha-like tanycytes
#
# Cluster numbers must match the original script 01 Seurat object. No SCT,
# Harmony, neighbor finding, or reclustering is performed here.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
})

set.seed(1234)
root_dir <- Sys.getenv("HYPOTHALAMUS_ROOT")
if (!nzchar(root_dir)) stop("Set HYPOTHALAMUS_ROOT to the project directory.")
infile <- file.path(root_dir, "data/DysHyDD/RNA/Robj_processed_5001000",
                    "adult_KO_scRNA_sct_harmony_clustered.rds")
analysis_dir <- file.path(root_dir, "data/DysHyDD/RNA/analysis_5001000",
                          "12_tanycytes_STAT1_IRF1")
rds_dir <- file.path(analysis_dir, "rds")
csv_dir <- file.path(analysis_dir, "csv")
qc_dir  <- file.path(root_dir, "plots/Manuscript_Hypothalamic_Microglia/drylab",
                     "Supp_Tanycytes_STAT1_IRF1/QC")
for (d in c(rds_dir, csv_dir, qc_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Exact manifest from supplied script 01. Check and halt on any mismatch.
sample_map <- data.frame(
  sample_id = c("TKI1", "TKI2", "TKH2", "TKH3", "TKH6", "TKH7"),
  expected_genotype = c("WT", "WT", "Stat1-null", "Stat1-null", "Irf1-null", "Irf1-null"),
  stringsAsFactors = FALSE
)
tanycyte_clusters <- c("3", "4", "13", "20", "32")

stopifnot(file.exists(infile))
message("Reading original adult KO Seurat object: ", infile)
parent <- readRDS(infile)
needed <- c("sample_id", "genotype", "region", "seurat_clusters")
missing_cols <- setdiff(needed, colnames(parent@meta.data))
if (length(missing_cols)) stop("Missing metadata fields: ", paste(missing_cols, collapse = ", "))
if (!"RNA" %in% Assays(parent)) stop("Expected raw RNA assay is absent; cannot do count-based analysis.")

md <- parent@meta.data
md$sample_id <- as.character(md$sample_id)
md$genotype <- as.character(md$genotype)
md$region <- as.character(md$region)
md$seurat_clusters <- as.character(md$seurat_clusters)

# Verify that each expected sample has the prescribed genotype and location.
manifest_audit <- do.call(rbind, lapply(seq_len(nrow(sample_map)), function(i) {
  ss <- sample_map$sample_id[i]
  d <- md[md$sample_id == ss, , drop = FALSE]
  data.frame(sample_id = ss, expected_genotype = sample_map$expected_genotype[i],
             observed_genotype = paste(sort(unique(d$genotype)), collapse = ";"),
             observed_region = paste(sort(unique(d$region)), collapse = ";"),
             n_cells_in_parent = nrow(d), stringsAsFactors = FALSE)
}))
write.csv(manifest_audit, file.path(csv_dir, "00_sample_manifest_audit.csv"), row.names = FALSE)
if (any(manifest_audit$n_cells_in_parent == 0L)) stop("One or more expected samples are absent; see sample manifest audit.")
if (any(manifest_audit$expected_genotype != manifest_audit$observed_genotype) ||
    any(manifest_audit$observed_region != "Hypothalamus")) {
  stop("Observed sample genotypes/regions do not match script 01; see sample manifest audit.")
}

keep_parent <- rownames(md)[md$sample_id %in% sample_map$sample_id & md$region == "Hypothalamus"]
cohort <- subset(parent, cells = keep_parent)
rm(parent); invisible(gc())

found <- sort(unique(as.character(cohort$seurat_clusters)))
not_found <- setdiff(tanycyte_clusters, found)
if (length(not_found)) {
  stop("Selected annotated clusters missing: ", paste(not_found, collapse = ", "),
       ". Recheck cluster numbering; do NOT proceed with stale cluster IDs.")
}
md2 <- cohort@meta.data
cluster_by_cell <- as.character(md2$seurat_clusters)
cand_cells <- rownames(md2)[cluster_by_cell %in% tanycyte_clusters]
if (!length(cand_cells)) stop("No selected tanycytes found.")
cand <- subset(cohort, cells = cand_cells)
rm(cohort); invisible(gc())

cand$parent_cluster <- as.character(cand$seurat_clusters)
class_map <- c(`13` = "Alpha-like 13", `20` = "Rax/Gpr50 20", `32` = "Alpha-like 32",
               `3` = "Ependymoglial-like 3", `4` = "Progenitor-like 4")
cand$tanycyte_annotation <- unname(class_map[cand$parent_cluster])
cand$genotype <- factor(as.character(cand$genotype),
                        levels = c("WT", "Stat1-null", "Irf1-null"))
cand$sample_id <- factor(as.character(cand$sample_id), levels = sample_map$sample_id)

# Merge v5 per-sample count layers only AFTER subsetting to candidate cells.
# Original RNA counts are retained for pseudobulk; SCT/Harmony are not used.
DefaultAssay(cand) <- "RNA"
rna_layers <- Layers(cand[["RNA"]])
if (sum(grepl("^counts($|\\.)", rna_layers)) > 1) {
  message("Joining RNA count layers within candidate tanycytes")
  cand <- JoinLayers(cand, assay = "RNA")
}
if (!"counts" %in% Layers(cand[["RNA"]])) {
  stop("Could not find a unique RNA 'counts' layer after joining. Inspect Layers(cand[['RNA']]).")
}

# Diagnostic markers: identity, ependymal/astroglial admixture, and immune RNA.
marker_groups <- list(
  Tanycyte = c("Rax", "Gpr50", "Dio2", "Chrdl1", "Fgf10", "Tshr", "Rhcg", "Entpd2"),
  Astroglial = c("Aldoc", "Agt", "Sfrp5", "Slc1a3", "Glul"),
  Ependymal = c("Foxj1", "Sntn", "Tmem212", "Cdh1", "Ccdc153"),
  Myeloid = c("Ptprc", "Aif1", "C1qa", "Tyrobp", "Lyz2"),
  Immune_response = c("Irf7", "Cxcl10", "Ifit1", "Isg15", "Stat1", "Irf1")
)
marker_df <- do.call(rbind, lapply(names(marker_groups), function(nm) {
  data.frame(program = nm, gene = marker_groups[[nm]], stringsAsFactors = FALSE)
}))
cts <- GetAssayData(cand, assay = "RNA", layer = "counts")
marker_df$present <- marker_df$gene %in% rownames(cts)
write.csv(marker_df, file.path(csv_dir, "01_marker_panel_gene_availability.csv"), row.names = FALSE)

# Counts for all selected clusters by sample and genotype.
cell_meta <- cand@meta.data
cluster_tab <- as.data.frame(table(sample_id = as.character(cell_meta$sample_id),
                                  genotype = as.character(cell_meta$genotype),
                                  cluster = as.character(cell_meta$parent_cluster)),
                             stringsAsFactors = FALSE)
cluster_tab <- subset(cluster_tab, Freq > 0)
names(cluster_tab)[names(cluster_tab) == "Freq"] <- "n_cells"
cluster_tab$annotation <- unname(class_map[cluster_tab$cluster])
write.csv(cluster_tab, file.path(csv_dir, "02_candidate_cluster_counts_by_sample.csv"), row.names = FALSE)

# Quantify per-cluster marker detection without cell-level hypothesis testing.
qc_genes <- marker_df$gene[marker_df$present]
qc_counts <- do.call(rbind, lapply(sort(unique(cell_meta$parent_cluster)), function(k) {
  ids <- rownames(cell_meta)[cell_meta$parent_cluster == k]
  m <- cts[qc_genes, ids, drop = FALSE]
  data.frame(cluster = k, annotation = unname(class_map[k]),
             program = marker_df$program[match(qc_genes, marker_df$gene)],
             gene = qc_genes, pct_detected = as.numeric(Matrix::rowMeans(m > 0) * 100),
             mean_raw_UMI = as.numeric(Matrix::rowMeans(m)), n_cells = length(ids))
}))
write.csv(qc_counts, file.path(csv_dir, "03_lineage_marker_QC_by_cluster.csv"), row.names = FALSE)

p_qc <- ggplot(qc_counts, aes(x = factor(cluster, levels = c("13", "20", "32", "3", "4")),
                             y = gene, size = pct_detected, color = mean_raw_UMI)) +
  geom_point() + facet_grid(program ~ ., scales = "free_y", space = "free_y") +
  scale_color_gradient(low = "#E8E8EC", high = "#4B2C91") +
  scale_size(range = c(0.5, 3.0), limits = c(0, 100)) +
  theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text.y = element_text(angle = 0),
        axis.title = element_blank()) +
  labs(color = "Mean raw UMI", size = "% detected",
       title = "Tanycyte identity QC (all five clusters included)")
ggsave(file.path(qc_dir, "QC_lineage_marker_dotplot.pdf"), p_qc, width = 8.0, height = 8.4)
ggsave(file.path(qc_dir, "QC_lineage_marker_dotplot.png"), p_qc,
       width = 8.0, height = 8.4, dpi = 300)

# ALL FIVE clusters are part of the same main analysis object; no review-only split.
main <- cand
saveRDS(main, file.path(rds_dir, "tanycytes_primary_STAT1_IRF1.rds"), compress = TRUE)

main_counts <- as.data.frame(table(sample_id = as.character(main$sample_id),
                                   genotype = as.character(main$genotype)),
                             stringsAsFactors = FALSE)
main_counts <- subset(main_counts, Freq > 0)
names(main_counts)[names(main_counts) == "Freq"] <- "n_tanycytes"
write.csv(main_counts, file.path(csv_dir, "04_primary_cell_counts_by_sample.csv"), row.names = FALSE)
writeLines(c(
  paste("source:", infile),
  paste("included_clusters:", paste(tanycyte_clusters, collapse = ",")),
  paste("n_included_cells:", ncol(main)),
  "all five clusters are included without review-only filtering",
  "sample_n: two independent biological samples per genotype",
  "important: estrous cycle/stage was not recorded in the manifest"
), file.path(analysis_dir, "RUN_NOTES.txt"))
message("Done. Tanycytes from clusters ", paste(tanycyte_clusters, collapse = ", "),
        ": ", ncol(main), ". Outputs: ", analysis_dir)
