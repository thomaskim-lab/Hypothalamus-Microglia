# Hypothalamus Microglia

Analysis and visualization code for the Kim Lab's study of hypothalamic microglia. The first workflow plots the adult cortical and hypothalamic microglia in a shared, precomputed UMAP embedding.

## Run the example

From the repository root, run the following with R (tested with R 4.4.0, using only base packages).

```sh
Rscript scripts/plot_regional_umap.R examples/synthetic_regional_umap.csv results/regional_umap.pdf
```

The example contains invented coordinates for testing the plotting workflow. Each panel highlights one region against the same gray background of all cells. Both panels use the same limits and equal coordinate scaling.

## Use your own coordinates

Replace the example path with a CSV or gzipped CSV containing one row per cell and the columns below. The script uses the supplied coordinates directly and exports the full extent of the embedding.

| Column | Accepted values |
| --- | --- |
| `region` | `Cortex` or `Hypothalamus`, with at least one row for each |
| `UMAP_1` | Finite numeric coordinate on the first axis |
| `UMAP_2` | Finite numeric coordinate on the second axis |

Additional columns are ignored. Study coordinates and upstream analysis are outside this starter's scope.
