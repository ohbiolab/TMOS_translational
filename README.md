# IL-17 Signaling-Related Program in Triple M Overlap Syndrome

Analysis code for:

> **Single-Cell and Spatial Profiling Identify an IL-17 Signaling-Related Program in Immune Checkpoint Inhibitor-Associated Triple M Overlap Syndrome**
> Abushukair H, *et al.* *Cell Reports Medicine* (citation to be added).

This repository contains the R code used to generate the main and supplementary figures from single-cell and spatial transcriptomic data.

## Contents

```
config/                 project path
install_packages.R      dependencies
fig1/ … fig4/           figure scripts (main and related supplementary panels)
```

## Usage

1. Install dependencies with `install_packages.R`.
2. Set the project folder in `config/paths.R`.
3. Run the figure scripts from the repository root. Some panels use outputs from other figure scripts.

The scripts start from processed objects, which are not included. Upstream processing, schematics, image exports, and the serum cytokine analysis (performed by collaborators) are also not included.

## Data availability

- **scRNA-seq (previously published):** GEO GSE228597 and EGA EGAS00001007511
- **Xenium spatial transcriptomics:** GEO GSE359821

Additional information is available from the lead contact upon request.

## Contact

Tae Gyu Oh (lead contact): TaeGyu-Oh@ou.edu  
Hassan Abushukair: hassanmohammed-abushukair@ou.edu
