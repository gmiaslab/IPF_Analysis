# IPF Integrated Transcriptomics Analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20830716.svg)](https://doi.org/10.5281/zenodo.20830716)

## Overview

This repository contains the analysis code, harmonized inputs, and generated outputs associated with the manuscript Integrated RNA sequencing reanalysis reveals reproducible matrix-immune signatures in idiopathic
pulmonary fibrosis, by Nandimandalam et al.

We combined and reanalyzed publicly available bulk lung RNA-seq data from five cohorts, accounting for study effects, repeated sampling within donors, age, and sex.

The downstream results and analysis-generated figures can be reproduced from the harmonized inputs in this repository. Upstream raw-read processing is documented in `hpcc_example_scripts/` (those examples are not required to run the downstream analysis).


## Scientific Workflow

The workflow is summarized below:

```text
Public SRA datasets
        ↓
FASTQ generation
        ↓
Adapter/read-position trimming
        ↓
STAR alignment and gene counting
        ↓
Study-level count matrices
        ↓
Harmonized count matrix + metadata
        ↓
Integrative differential-expression analysis
        ↓
Sensitivity analyses
        ↓
Classifier and imbalance analyses
        ↓
Manuscript figures, tables, and outputs
```


## Repository Contents

Documentation:

- `software_versions_used.md`: list of software and libraries used at runtime.
- `Study_Selection_2026_06_05.docx`: study-selection workflow diagram documenting GEO record screening and study inclusion.
- [Sample-to-donor hierarchy](ipf_analysis_results/qc/data_sample_hierarchy.csv): GEO, BioSample, and SRA accessions, anatomical regions, and analysis inclusion flags.
- Processing QC: [sample-level records](ipf_analysis_results/qc/sample_processing_qc.csv) and [study summaries](ipf_analysis_results/qc/study_processing_summary.csv). Read counts refer to individual reads for single-end libraries and read pairs for paired-end libraries. Gene-assignment percentages are calculated by dividing the gene-assigned count from the selected STAR count column by the total STAR input count and multiplying by 100.

Main data inputs:

- `combined_metadata.csv`: harmonized sample-level metadata used by the analysis models.
- `combined_study_matrix.csv`: harmonized gene-by-sample count matrix used by the analysis models.
- `ensembl_to_gene.csv`: gene annotation table used to attach gene symbols and Entrez identifiers.

Analysis scripts:

- `ipf_integrative_analysis.R`: main donor-blocked limma-voom differential-expression, GSEA, QC, visualization, and exploratory network workflow.
- `ipf_sensitivity_analysis.R`: sensitivity analyses and separate study-specific gene and pathway comparisons.
- `make_sensitivity_figure.R`: summary figure helper for sensitivity-analysis outputs.
- `make_network_figure.R`: exploratory network figure helper using the network tables from the main analysis.
- `make_overlap_upset.R`: sensitivity-overlap UpSet figure helper.
- `ipf_classifier_analysis.py`: nested leave-one-study-out elastic-net classifier evaluation with training-only gene selection.
- `study_imbalance_analysis.py`: donor- and specimen-level study-composition diagnostics focused on GSE213001.

Raw-read processing HPCC/SLURM example scripts:

- `hpcc_example_scripts/eg_SRA_run.sb`: example SLURM script for SRA read retrieval.
- `hpcc_example_scripts/eg_trimMap.sb`: example SLURM submission wrapper for trimming and STAR mapping jobs.
- `hpcc_example_scripts/eg_TrimSTAR.sh`: example trimming and STAR mapping script.
- `hpcc_example_scripts/eg_strandedness_count_selection.R`: STAR strandedness/count-column selection helper from the upstream assembly workflow.

To run these examples on your cluster, adjust the file paths, software modules, read-layout settings, and SLURM options as needed.

Generated analysis outputs:

- `ipf_analysis_results/`: main differential-expression tables, GSEA tables, QC summaries, PCA PDFs, volcano/heatmap/pathway PDFs, and exploratory network tables and figures.
- `ipf_sensitivity_results/`: sensitivity analysis tables and figures, including age and study-omission checks and [study-specific comparisons](ipf_sensitivity_results/study_comparisons/).
- `ipf_classifier_results/`: nested classifier gene panels, donor predictions, performance tables, and figures. [Exploratory fixed-panel results](ipf_classifier_results/exploratory_fixed_signature/) are stored separately.
- `study_imbalance_results/`: study-composition tables, imbalance metrics, and plots for donors and specimens.

## Downstream Reproduction

Install the R and Python dependencies listed in [software_versions_used.md](software_versions_used.md). The Python classifier calls `Rscript` for gene selection, so both R and Python must be available. From the repository root, run the scripts in this order:

1. `Rscript ipf_integrative_analysis.R`
2. `Rscript ipf_sensitivity_analysis.R`
3. `Rscript make_sensitivity_figure.R`
4. `Rscript make_network_figure.R`
5. `Rscript make_overlap_upset.R`
6. `python ipf_classifier_analysis.py`
7. `python study_imbalance_analysis.py`

## References
If you use this code and/or results please cite the associated manuscript:
- Sneha Nandimandalam, Jin He and George I. Mias, *Integrated RNA sequencing reanalysis reveals reproducible matrix-immune signatures in idiopathic pulmonary fibrosis.* bioRxiv. [10.64898/2026.06.24.734263](https://doi.org/10.64898/2026.06.24.734263).

## Contact Information
* Project Principal Investigator: Dr George I. Mias (gmias@msu.edu)
* [G Mias Lab](https://georgemias.org)
