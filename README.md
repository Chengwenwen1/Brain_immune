# Prenatal Human Brain-Border Immune Atlas

R scripts for the analysis and visualization of the prenatal human brain-border immune atlas.

## Overview

This repository contains the R scripts used to analyze and visualize the prenatal human brain-border immune atlas. The analyses characterize the cellular composition, developmental dynamics, tissue distribution, and spatial organization of brain-border immune populations, with a particular focus on myeloid cells, microglia, and innate lymphoid cells (ILCs).


## Analysis Scripts

| Script | Description |
|---|---|
| `Figure 1.R` | Overview of the human prenatal brain-border immune atlas and tissue distribution of immune-cell populations. |
| `Figure 1S.R` | Marker gene expression and additional analyses of cell-type distribution. |
| `Figure 2.R` | Myeloid-cell subclustering, developmental trajectory analysis, and microglia characterization. |
| `Figure 2S.R` | Additional characterization of myeloid-cell populations and differential gene expression analyses. |
| `Figure 3&3S.R` | Tissue distribution and cellular composition of lymphoid populations. |
| `Figure 4.R` | Spatial distribution of ILC3s and hematopoietic progenitor cells. |
| `Figure 5&5S.R` | Analyses of AREG–EGFR, IL-17, and NOTCH signaling pathways. |
| `Figure 7&7S.R` | Cross-species comparisons of immune-cell populations and spatial analyses of the hippocampus. |


## Software Requirements

The analyses were performed using the following software and packages.

| Software / Package | Version | Website |
|---|---|---|
| R | 4.3.2 | [CRAN](https://cran.r-project.org/) |
| RStudio Server | 2023.12.1+402 | [RStudio](https://posit.co/download/rstudio-server/) |
| Python | 3.9.19 | [Python](https://www.python.org/) |
| Seurat | 4.3.0 | [GitHub](https://github.com/satijalab/seurat/) |
| SingCellaR | 1.2.1 | [GitHub](https://github.com/supatt-lab/SingCellaR) |
| MetaCell | 0.3.7 | [GitHub](https://github.com/tanaylab/metacell/) |
| MetaCell-2 | 0.8.0 | [PyPI](https://pypi.org/project/metacells/) |
| ImageGP | 0.2.1 | [GitHub](https://github.com/Tong-Chen/ImageGP) |
| Slingshot | 2.10.0 | [GitHub](https://github.com/kstreet13/slingshot) |
| Monocle3 | 1.4.27 | [Website](https://cole-trapnell-lab.github.io/monocle3/) |
| CytoTRACE | 0.3.3 | [Website](https://cytotrace.stanford.edu/) |
| ComplexHeatmap | 2.18.0 | [GitHub](https://github.com/jokergoo/ComplexHeatmap) |

## Code Usage

The scripts are provided to reproduce the analyses and visualizations presented in the associated publication.

The analyses were performed using preprocessed Seurat objects and supplementary data generated during the study. Please update the input file paths in the scripts according to your local environment before execution.

## Citation

If you use this code in your research, please cite the associated publication:

> [Authors]. [Article title]. [Journal]. [Year]. [DOI]

## License

[Specify the license for this repository.]

## Contact

For questions regarding the code or analyses, please contact the corresponding author of the associated publication.
