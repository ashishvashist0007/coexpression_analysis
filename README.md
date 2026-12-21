# coexpression_analysis
# coexpression_analysis

A workshop pipeline in R for gene coexpression analysis of RNA-seq counts. It runs from raw counts to modules of co-expressed genes, the sample traits those modules follow, a directed regulator network, and predicted roles for genes that have no annotation.

## What the pipeline does

| Step | Script | What it does |
|---|---|---|
| 0 | `00_check_setup.R` | Checks that the R packages and input files are present |
| 1 | `01_prepare_data.R` | Filters lowly expressed genes, applies a variance-stabilising transformation (DESeq2), clusters the samples and removes outliers |
| 2 | `02_network_modules.R` | Chooses a soft-thresholding power, builds a signed WGCNA network and cuts it into modules |
| 3 | `03_module_traits_hubs.R` | Correlates module eigengenes with sample traits, counts known roles per module, lists hub genes and exports one module for Cytoscape |
| 4 | `04_genie3.R` | Infers directed regulator-to-target links with GENIE3 and summarises the top-ranked transcription factors |
| 5 | `05_guilt_by_association.R` | Predicts roles for unannotated genes from their module and their 10 most correlated "friends", and tests the friend method by cross-validation |
| | `run_all.R` | Runs steps 0 to 5 in order |

## Repository layout

The code expects the layout below. Run everything from the folder that contains `scripts/`, `data/` and `results/`.

```
coexpression_analysis/
├── README.md
├── scripts/
│   ├── run_all.R
│   ├── 00_check_setup.R
│   ├── 01_prepare_data.R
│   ├── 02_network_modules.R
│   ├── 03_module_traits_hubs.R
│   ├── 04_genie3.R
│   └── 05_guilt_by_association.R
├── data/        input files (not included, see Input data)
└── results/     created by the scripts
```

## Setup

1. Install the R packages. DESeq2 and GENIE3 come from Bioconductor; the others come from CRAN.

   ```r
   install.packages(c("WGCNA", "igraph", "ggplot2", "ggrepel", "pheatmap"))
   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
   BiocManager::install(c("DESeq2", "GENIE3"))
   ```

2. Check the packages and input files:

   ```bash
   Rscript scripts/00_check_setup.R
   ```

## Input data

The input files are not in the repository. Put them in `data/`.

| File | Contents |
|---|---|
| `data/counts.tsv` | Raw integer read counts. Genes are rows (row names are gene IDs) and samples are columns. Column names must match the row names of `samples.tsv`, in the same order |
| `data/samples.tsv` | One row per sample (row names are sample IDs). Columns used: `oxygen_pct`, `ifn_treated` and `growth_rate` (numeric), and `batch` (`A` or `B`) |
| `data/regulators.txt` | Candidate transcription factors, one gene ID per line, using the same IDs as `counts.tsv` |
| `data/gene_annotation.tsv` | One row per gene (row names are gene IDs). Column `known_role` gives the annotated role, or `unknown`. The step 5 colour palette uses: cell cycle, interferon response, hypoxia response, cholesterol synthesis, heat shock response and ribosome |

## Running

From the folder that contains `scripts/`, `data/` and `results/`:

```bash
Rscript scripts/00_check_setup.R
Rscript scripts/run_all.R
```

To run the steps one at a time, run them in order: `01`, then `02`, then `03`, `04` and `05` (the last three depend only on steps 1 and 2). In RStudio, set the working directory to the folder above and run each script.

## Outputs

Each step writes to its own folder under `results/`. The folders are created automatically.

| Step | Folder | Main outputs |
|---|---|---|
| 1 | `results/01_prepare/` | `sample_tree.png`, `prepared.rds` |
| 2 | `results/02_modules/` | `soft_threshold.png`, `gene_dendrogram_modules.png`, `gene_modules.tsv`, `network.rds` |
| 3 | `results/03_traits_hubs/` | `module_trait_heatmap.png`, `GS_vs_MM.png`, `hub_genes.tsv`, `module_summary.tsv`, `cytoscape_edges_<module>.txt`, `cytoscape_nodes_<module>.txt`, `traits_hubs.rds` |
| 4 | `results/04_genie3/` | `genie3_links_ranked.tsv`, `tf_summary_top300.tsv`, `best_regulator_per_module.tsv`, `genie3_network_top150.png`, `genie3.rds` |
| 5 | `results/05_gba/` | `predictions_unknown_genes.tsv`, `cross_validation_auroc.tsv`, `friends_of_<gene>.png`, `gba.rds` |

The Cytoscape export in step 3 covers the module most correlated with `growth_rate`, and keeps only the strongest 10% of its topological overlap values.

## Settings you may need to change

- **Step 1:** `cut_height <- 40` sets the outlier line on the sample tree. It was chosen by looking at the tree for this dataset.
- **Step 2:** `minModuleSize = 10` and `mergeCutHeight = 0.25` control the modules. If the soft-threshold fit never reaches R² 0.8, the script falls back to power 12.
- **Step 4:** `nTrees = 500` and `nCores = 2`. The network plot shows the top 150 links.
- **Step 5:** `K <- 10` sets the number of friends. The example gene for the plot is `MKI67`.

## Known issues

- **Folder mismatch.** `run_all.R`, `00_check_setup.R` and the step scripts expect the scripts in `scripts/`. In this repository they sit in the root. Move them into `scripts/`, or change the paths in `run_all.R`, before running.
- **No input data.** The `data/` files are not in the repository.
- **No environment file.** `00_check_setup.R` refers to a conda environment, but there is no `environment.yml`. Add one, or use `renv`, to pin the package versions.
- **Unused packages.** `ggrepel` and `pheatmap` are checked in step 0 but no script uses them. Step 5 loads `ggplot2` without using it.
- **Outlier rule.** Step 1 keeps only cluster 1 of the cut tree and removes every other sample. Check that cluster 1 is the main group of samples.
- **Cross-validation.** In step 5, genes without a known role are scored as negatives in the AUROC. Some of them may belong to the role being tested, so the AUROC values are approximate.
- **Example gene.** If `MKI67` is annotated with a role, step 5 uses the first predicted gene instead. If `MKI67` is missing from the data, the script stops with an error.
- **Palette gaps.** Roles that are not in the step 5 colour palette are drawn without a colour.
- **Speed.** Step 4 uses only module genes and the candidate regulators to keep the demo fast. On a full dataset, GENIE3 can run for hours, as the script comments note.

## License

No license file. Check with the repository owner before reusing the code.
