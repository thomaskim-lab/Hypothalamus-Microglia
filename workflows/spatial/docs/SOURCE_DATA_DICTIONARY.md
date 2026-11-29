# Source table dictionary

All input tables are gzip-compressed CSVs readable with `read.csv(gzfile(path), check.names = FALSE)` in R. Keep gene names unchanged, including the hyphen in Nkx2-1.

| Table | Contents |
|---|---|
| `Adult_spatial_source` | Visium barcodes, pixel/array coordinates, normalized candidate-gene expression and original ROI labels; program/support fields are rebuilt by the analysis script |
| `E13_spatial_source` | E13_8 bin identifiers, original library metadata, spatial coordinates, supplied processed gene expression and program/support fields |
| `E16_spatial_source` | E16.5 source-cell identifiers/rows, region annotations, library metadata, spatial coordinates, supplied processed gene expression and program/support fields |
| `Allen_anatomy_background` | Cells retained for the three anatomical map backgrounds, with atlas taxonomy, CCF labels and measured aligned coordinates |
| `Allen_immune_cells` | Selected-section atlas microglia/BAM metadata and measured Sall1/Lpl; includes other divisions for provenance, while maps filter HY |
| `Allen_selected_sections` | Anatomy-based selection rules and section identifiers |
| `program_gene_sets` | Original gene/program membership, including additional identity sets not displayed as regional programs |
| `reference_program_means` | Archived regional results used to check reproducibility |
| `regional_program_means` | Rebuilt regional n, mean and median values |
| `program_coverage` | Represented/missing members of each displayed program |
| `panel_detection_and_scales` | Positive units, plotted population size and independent 99th-percentile color limits |

`source_X_<gene>` is log-normalized expression, **not raw counts**. Adult Visium values were normalized here; embryonic values retain the processed source X matrix. `nCount_RNA` (E13/adult) or `total_counts` (E16.5) stores library-size metadata. Embryonic `total_X` is the sum of supplied processed X and must not be treated as raw UMI depth. `source_row` is the source-matrix row index, not an inferred developmental ordering.

`spatial_x/y` preserves the coordinate systems used for the panels. Visium coordinates are tissue-image pixels; embryonic coordinates are supplied source units without verified physical calibration. Allen x/y are measured aligned section coordinates in mm; CCF coordinates are separate fields. `myeloid_supported` is a detection-based marker-support mask rather than a provider cell-type label. `region_plot` is the plotting/analysis grouping: working ROIs in Visium or source Hy/Die/Pall+Pall VZ groups in E16.5.

All regional means include zero expression among supported units. Tables contain no p values because the section-level comparisons are descriptive.
