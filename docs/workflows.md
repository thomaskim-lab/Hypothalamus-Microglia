# Workflow guide

Run the commands in each section from the corresponding `workflows/` subdirectory. Keep the original package filenames under its `source_data/` folder. The R figure workflows were developed in R 4.4.0. Install the packages listed below in your R library. For Python workflows, use Python 3.12 and the `requirements.txt` in each workflow. Work on copies of input bundles because several workflows write derived tables back into their input directory.

## Main mouse figures and supplementary tables

Directory `main_figures`. R packages are ggplot2, dplyr and tidyr, with Cairo and Arial for figure export. Table export uses the Python standard library.

```sh
Rscript scripts/make_panels.R
Rscript scripts/make_biological_supplement.R
python scripts/export_supplemental_tables.py
```

Use `source_data/` from the lab's `github_main_figures_biology_v3` bundle, including `supplementary_support/` for the table exporter. The figure scripts read the frozen program sets and parameters (`sets.csv`, `params.csv`, `mods.csv`, `mp.csv`), retained-cell expression tables for the four mouse cohorts, archived pseudobulk contrasts and developmental and within-state profiles. The table exporter uses the main script's `panel_data/` and writes CSVs and a workbook-input JSON to `supplemental_tables/`.

Optional `scripts/extract_inputs.R` uses Seurat and Matrix to re-extract the target RNA tables and apply supplied fixed-reference parameters. Set `HYPOTHALAMUS_PROJECT` to the original project directory containing `analysis_5001000/`. Keep the existing developmental and core-state profiles in `source_data/`. The script reads the upstream RDS objects and copies the saved differential-expression tables. It starts after initial annotation, adult WT reference fitting and microglial pseudobulk model fitting.

Plots weight biological samples equally where replicate mice are available. Aging results inherit the age–dataset confounding of their inputs. Mouse AD has one sample per genotype and is displayed descriptively. Developmental expression and composition use original library units.

## Mouse sensitivity and developmental RNA summaries

Directory `mouse_sensitivity`. Analysis and plotting require ggplot2. Source tables are from the lab's `github_manuscript_supplement` bundle.

```sh
Rscript scripts/analyze_and_plot.R
Rscript scripts/extra_support_panels.R
```

Use `--tables-only` with the first command to regenerate numerical outputs and the panel index without drawing panels. This script recomputes developmental library-stage summaries and targeted within-state results. Adult sensing leave-one-out and Sall1/BAM identity-filter plots render the archived check tables. The E15.5 Rosin marker-overlap panel reads `external_E15_marker_overlap.csv[.gz]` and visualizes archived marker correspondence.

Optional `scripts/extract_targeted_inputs.R` requires Seurat and Matrix and a configured `HYPOTHALAMUS_PROJECT`. It exports selected columns from the original counts and metadata together with archived comparison tables. It is a partial reconstruction of the input bundle.

## Tanycyte analysis

Directory `tanycytes`. Set `HYPOTHALAMUS_ROOT` to the project root. The first step expects the original clustered adult KO object at `data/DysHyDD/RNA/Robj_processed_5001000/adult_KO_scRNA_sct_harmony_clustered.rds` within that root. Dependencies are Seurat, Matrix, ggplot2, edgeR and patchwork.

```sh
Rscript scripts/05_extract_tanycytes_STAT1_IRF1.R
Rscript scripts/12_make_suppfigure_tanycytes_STAT1_IRF1.R
```

The extraction uses original clusters 3, 4, 13, 20 and 32. The second script aggregates RNA counts by mouse and compares Stat1-null and Irf1-null with WT. The archived code sets `robust = FALSE` in both edgeR dispersion estimation and quasi-likelihood fitting, while the supplied manuscript Methods describe the same robust workflow for microglia and tanycytes. Resolve this discrepancy against the final analysis before citing the tanycyte model. The panel's program scores are WT-centered gene log2 CPM averages.

## Spatial validation

Directory `spatial`. The figure exporter requires ggplot2 and Cairo. See [dataset provenance](../workflows/spatial/datasets.json) and the [source table dictionary](../workflows/spatial/docs/SOURCE_DATA_DICTIONARY.md).

```sh
Rscript scripts/compute_programs.R
Rscript scripts/export_panels.R
```

Use `source_data/` from the lab's `github_spatial_validation` bundle. For the computation, supply `Adult_spatial_source.csv.gz`, `E13_spatial_source.csv.gz`, `E16_spatial_source.csv.gz`, `program_gene_sets.csv.gz` and `reference_program_means.csv.gz`. The latter is an archived numerical regression target. Computation applies the Visium ROIs, source MOSTA anatomy, marker-support rule and program averages. E13.5 provides gene-level spatial context. Full figure export also reads three Allen MERFISH tables for the ancillary atlas panels.

## Baseline CVO comparison

Directory `cvo`. Install the Python dependencies using `python -m pip install -r requirements.txt`. Use retained inputs from the lab's `Part1_VanHove` bundle or run `python scripts/prepare_inputs.py --downloads PATH` to reconstruct them from the public GSE337965 matrices and cell annotations. Copy the adult regional DE table to `source_data/manuscript_adult_regional_DE.csv` for the optional published marker comparison.

```sh
python scripts/analyze_part1.py
python scripts/compare_published_markers.py
python scripts/finalize_tables.py
```

The CVO comparison is descriptive because each tissue source is represented by one pooled library. Its efflux score uses Abca1 and Abcg1, with Acsl1 reported separately from that score.

## Human regional comparison

Directory `human_regional`. Install the listed Python dependencies and use `cell_metadata.csv.gz`, `gene_features.csv`, `target_myeloid_counts.npz` and `manuscript_adult_regional_DE.csv` from the lab's `Part2_Human` bundle. The packaged fixed definitions and cached orthology responses determine the mapping. Optional count reconstruction with `scripts/reconstruct_source_counts.py` uses the selected-nucleus metadata and downloads byte ranges from the public Allen WHB-10Xv3 non-neuronal matrix.

```sh
python scripts/build_ortholog_table.py
python scripts/analyze_part2.py
python scripts/depth_sensitivity.py
python scripts/finalize_and_verify.py
```

The primary biological unit is the donor. Regional contrasts are paired across three donors and depth-thinning seeds are technical sensitivity checks.

## Human AD comparison

Directory `human_ad`. Install the listed Python dependencies. The core analysis reads `fixed_panel_raw_counts.npz` and `extracted_myeloid_metadata.csv.gz` from the lab's `Part3_HypoAD` bundle. For cross-species context in finalization, supply `mouse_context_gene_effects.csv`. Optional `scripts/extract_target_counts.py` uses `release_gene_features.csv` and `author_annotated_myeloid_metadata.csv.gz` to extract the necessary counts from the public GSE342635 release.

```sh
python scripts/analyze_hypoad.py
python scripts/depth_high_retention.py
python scripts/finalize_tables.py
python scripts/verify_hypoad.py
python scripts/plot_hypoad.py
```

The main analysis summarizes seven control and six AD donors, with anatomical samples treated as repeated observations. The manuscript describes descriptive reporting. The archived analysis additionally exports exploratory donor-level bootstrap intervals, exact permutation p-values and BH-adjusted values in `tables/program_condition_effects.csv`.

## Upstream steps to archive

| Manuscript step | Coverage in this repository |
| --- | --- |
| Cell Ranger, initial adult Seurat processing and iterative myeloid annotation | Existing annotations and embeddings are read from processed objects or extracted tables. |
| Adult balanced WT reference fitting and sample-level microglial edgeR | Existing reference parameters and fitted contrasts are read. The upstream fitting scripts were unavailable for this upload. |
| Original mouse sensitivity and response calls | The available scripts plot archived adult gating and leave-one-out results and compute selected downstream summaries. Source scripts for the full discovery checks and responsiveness classifications were unavailable. |
| Developmental scRNA-seq SCTransform and reclustering | The code summarizes existing annotations at the original library-stage level. |
| Rosin E15.5 SCT reprocessing and anchor transfer | The archived marker-overlap table supports panel reconstruction. The transfer script was unavailable. |
| Developmental scATAC-seq Signac and GeneActivity analysis | A matching upstream workflow for this analysis was unavailable. Previously published developmental data are associated with GEO GSE284492. |
