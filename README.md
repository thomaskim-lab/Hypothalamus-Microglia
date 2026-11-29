# Hypothalamus Microglia

Computational workflows for the Kim Lab study of regional, developmental and disease-associated microglial states in the hypothalamus.

## Workflows

| Analysis | Code | Starting point |
| --- | --- | --- |
| Adult regional, knockout, aging and mouse AD-model figures; developmental figures and Tables S1–S7 | [Main figures and tables](workflows/main_figures/scripts) | Scored or annotated objects and derived RNA tables |
| Regional sensitivity analyses, developmental library profiles and within-state knockout comparisons | [Mouse sensitivity analyses](workflows/mouse_sensitivity/scripts) | Targeted expression and archived comparisons |
| STAT1/IRF1 tanycyte analysis | [Tanycyte analysis](workflows/tanycytes/scripts) | Adult knockout parent Seurat object |
| Visium and embryonic Stereo-seq regional analysis and panels | [Spatial analysis](workflows/spatial/scripts) | Processed expression, coordinates and anatomy tables |
| Baseline adult WT circumventricular-organ microglia | [CVO comparison](workflows/cvo/scripts) | Public GSE337965 and the adult mouse regional comparison |
| Paired human hypothalamus–cortex comparison | [Human regional comparison](workflows/human_regional/scripts) | Selected WHB-10Xv3 nuclei and frozen ortholog mappings |
| Human hypothalamic Alzheimer's disease comparison | [Human AD comparison](workflows/human_ad/scripts) | Selected GSE342635 nuclei and fixed program definitions |

See the [workflow guide](docs/workflows.md) for run order, dependencies, expected inputs and the relationship between the available code and the manuscript Methods. This repository contains scripts and selected analysis definitions. The input datasets are supplied separately.

## Quick start

This base R example plots an existing embedding from synthetic coordinates. Run it from the repository root.

```sh
Rscript scripts/plot_regional_umap.R examples/synthetic_regional_umap.csv results/regional_umap.pdf
```

To use your own CSV or gzipped CSV, supply finite numeric columns `UMAP_1` and `UMAP_2` and a `region` column containing `Cortex` and `Hypothalamus`. The panels use common limits and equal coordinate scaling and highlight each region against the shared background.
