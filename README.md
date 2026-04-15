# Single Cell, Spatially Resolved Atlas of Human Meningioma

Code repository for: **"A single cell, spatially resolved atlas of human meningioma identifies novel cell states with influence on tumor microenvironment and progression"**

Landry AP, Yefet LS, Wang JZ, Ajisebutu A, Gui C, Ellenbogen Y, Liu J, Patil V, Ding CQ, Wei Q, Mansouri S, Singh O, Cohen-Gadol AA, Tsang DS, Gao A, Aldape K, Nassiri F\*, Zadeh G\*

## Overview

This study presents the largest single-cell resolution genomics atlas of meningioma to date, profiling more than 7.5 million total cells using single-nuclear RNA sequencing (snRNAseq; 102 samples, 580,185 nuclei) and high-resolution spatial transcriptomics (Visium HD; 43 samples, 7,146,538 segmented cells). Results were validated using bulk DNA methylation and RNA sequencing (712 samples), shotgun proteomics (88 samples), and plasma methylation sequencing (59 samples).

Key findings include the identification of recurrent transcriptional metaprograms (MPs) across cell types, tumor-microenvironment (TME) myeloid cell reprogramming from dura to tumor, state-specific myeloid-neoplastic interactions, stable chromosomal copy number alterations across spatially distinct tumor regions, and an integrated cell-state model that refines outcome prediction beyond existing molecular classification.

## Repository Structure

```
.
├── README.md
│
├── snRNAseq preprocessing & annotation
│   ├── seurat_preprocessing.R                  # QC, filtering, doublet removal, clustering
│   ├── scATOMIC_run.R                          # Automated cell type annotation
│   └── inferCNV_duracontrol.R                  # Copy number inference (dura as reference)
│
├── NMF-based metaprogram discovery
│   ├── PreProcess_scRNA_RawCounts_to_CPM.R     # Convert raw counts to CPM per sample
│   ├── run_nmf.R                               # Sample-wise NMF (ranks 6–9)
│   ├── robust_nmf_programs.R                   # Select robust NMF programs (utility)
│   ├── nmf_cell_class.R                        # Assign cells to NMF programs (utility)
│   ├── custom_magma.R                          # Custom color palette (utility)
│   └── NMF_downstream_analysis.R               # MP definition, scoring, visualization
│
├── snRNAseq cohort analyses
│   ├── seurat_spatial_dura_downstream.R         # Dura cohort: batch integration, cell proportions
│   └── Monocle3_spatial.R                       # Trajectory & gene module analysis (dura myeloid)
│
├── Spatial transcriptomics (Visium HD)
│   ├── bin2cell_run.py                          # Cell segmentation from H&E (StarDist + bin2cell)
│   ├── bin2cell_output_analysis.R               # Load bin2cell outputs, RCTD cell type annotation
│   ├── bin2cell_distance_to_dura.R              # Myeloid MP expression vs. distance to dura
│   ├── bin2cell_myeloid_neighborhood_neoplastic_expression.R  # Myeloid neighborhood analysis
│   ├── myeloid_neighborhood_downstream.R        # Downstream: correlated genes, overlap analysis
│   ├── morans_by_MP.R                           # Moran's I spatial autocorrelation per MP
│   ├── MP_by_density.R                          # MP expression vs. local cell density
│   └── ripley_s_function.R                      # Ripley's inhomogeneous L cross-function
│
├── Spatial cell-cell communication (CellNEST)
│   ├── cellnest_postprocessing.R                # Map MP scores to CellNEST interaction pairs
│   └── cellnest_downstream.R                    # State-specific receptor-ligand analysis
│
├── Bulk RNA deconvolution & survival
│   ├── Bayesprism_run.R                         # Run BayesPrism deconvolution
│   └── Bayesprism_analysis.R                    # Cell fractions, ssGSEA scoring, survival models
│
└── Utility functions
    ├── custom_distance_functions.R              # Fast neighbor search, dura interface detection
    └── utilities_bin2cell_receptorligand_distances.R  # Myeloid neighborhood computation engine
```
