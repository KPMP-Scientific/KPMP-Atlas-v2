# =============================================================================
# Project: Human Kidney Atlas v2
# Consortia: HuBMAP and Kidney Precision Medicine Project (KPMP)
#
# Workflow: scMEGA–CellOracle Regulatory Network and Perturbation Analysis
#
# Original author and developer: Debora L Gisch, PhD
#
# Affiliation: Indiana University School of Medicine
#              Department of Medicine
#              Division of Clinical Pharmacology
#
# ORCID: https://orcid.org/0000-0001-9087-4585
#
# Contact:
#   dgisch@iu.edu
#   debora.gisch@gmail.com
#
# Research group: Michael T. Eadon Laboratory
#
# Associated preprint:
#   Cellular and Spatial Drivers of Unresolved Injury and Functional Decline in the Human Kidney
#   bioRxiv DOI: https://doi.org/10.1101/2025.09.26.678707 
# =============================================================================

# scMEGA–CellOracle workflow for the aPT-S1-2 trajectory

This repository contains a compact, source-derived implementation of the historical scMEGA-to-CellOracle workflow used to infer cell-population-specific gene regulatory networks (GRNs)
and simulate transcription factor knockout. The example perturbation is SOX4 in the aPT-S1-2 trajectory. 

## Scripts

| Script | Historical source | Purpose |
| --- | --- | --- |
| `01_scMEGA_to_CellOracle.R` | `pre_process_scMEGA_to_cellOracle_Nov62024.Rmd` | Export RNA counts and metadata as AnnData and format the scMEGA Base GRN. |
| `02_train_CellOracle.py` | `down_oracle_STEP1_RNA_aPT-S1-2_GRN_aPT-S1-2.py` (active workflow) | Prepare AnnData, infer and filter GRNs, and fit predictive models. |
| `03_simulate_perturbation.py` | `SOX4_STEP4_RNA_aPT-S1-2_GRN_aPT-S1-2.ipynb` (executed cells 1–26) | Simulate knockout and calculate cell-state shifts, developmental gradients and perturbation scores. |

## Inputs and output structure

Set `CELLO_DATA_DIR` to the atlas directory. The historical default is `/data1/Gisch_Docs/atlas_v2`. 
The repository does not include research data or trained models.

```text
atlas_v2/
├── data/
│   ├── scMEGA_aPT-S1-2_Trajectory_GRN_0424-newData.RDA
│   └── full_kidney_count_set_0424/
├── atlas_frag/
├── atlasv2h5ad/
│   └── scMEGA_aPT-S1-2_Trajectory_GRN.h5ad
├── GRN/
│   └── aPT-S1-2_scMEGA_base_GRN_dataframe.csv
└── RNA_aPT-S1-2_GRN_aPT-S1-2/
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_base_GRN_dataframe.parquet
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_step_0.h5ad
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_step_1.celloracle.oracle
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_step_2.celloracle.oracle
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_nofilter_links.celloracle.links
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_filtered_links.celloracle.links
    ├── RNA_aPT-S1-2_GRN_aPT-S1-2_step_3.celloracle.oracle
    ├── Fig/
    └── SOX4/
        ├── RNA_aPT-S1-2_GRN_aPT-S1-2_KO_SOX4_step_1.celloracle.oracle
        └── perturbation figures (.pdf, .png)
```