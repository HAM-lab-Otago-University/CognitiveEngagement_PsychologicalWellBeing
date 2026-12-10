# Cognitive engagement and psychological well-being

Analysis code for *Cognitive engagement and psychological well-being predict cognitive functioning across the lifespan: quantifying shared variance with multimodal MRI and age*.

Data: Dallas Lifespan Brain Study ([Park et al., 2025](https://doi.org/10.1038/s41597-025-04847-7); [OpenNeuro](https://doi.org/10.18112/openneuro.ds004856.v1.0.2)). The cognitive measurement model, first-level MRI predictions and modality-specific stacks follow [Konopkina et al. (2026)](https://doi.org/10.1007/s11357-026-02441-2).

## Scripts

| File | Purpose |
| --- | --- |
| `01_cognitive_prediction.ipynb` | Cognitive engagement and psychological well-being prediction (nested cross-validation). |
| `02_mri_stacking.py` | Multimodal MRI stacking without ASL. Run with job index 0–4 (one first-level algorithm per index; e.g. `python 02_mri_stacking.py 4` for kernel ridge regression). |
| `03_prepare_lmm_dataset.ipynb` | Combine observed scores, demographics and out-of-fold predictions for the longitudinal analyses. |
| `04_lmm_commonality.R` | Mixed-effects models, variance decomposition and commonality analysis across MRI modalities. Run `Rscript 04_lmm_commonality.R`. |
| `05_feature_associations.R` | Mixed-effects feature associations, confidence intervals, FDR correction and Figure 4. |
| `06_figure2_prediction.ipynb` | Observed and predicted cognition across four models. |
| `07_figure3_decomposition.ipynb` | Plot between-person and within-person R² from script 04. |
| `08_figure5a_euler.R` | Euler diagrams from commonality outputs. |
| `09_figure5b_relative_overlap.ipynb` | Relative overlap with MRI and age from commonality outputs. |

Run script 04 before scripts 07–09.

## Inputs and execution

Data and previously generated predictions are not bundled. Run from the repository root. Place the following inputs in `data/`, preserving the existing fold and model subdirectories:

- `participants.tsv` and `Template10_Psychosocial.xlsx` (DLBS source tables).
- `derivatives/KFolds/` and `g_scores/` (previous study's participant fold assignments and fold-specific observed g-scores).
- `derivatives/` (first-level MRI prediction and ID CSVs, grouped by model and modality).
- `modality_stacks/` (previous study's modality-specific stacking outputs, grouped by modality and model).

Run scripts 01 and 02 before 03. Results are written to `results/cognitive_prediction/`, `results/stacking_no_ASL/` and `results/LMM/`. The assembled dataset is `results/LMM/LMM_dataset_corrected_modalities.csv`. Script 04 reads this dataset and writes its outputs under `results/LMM/modality_analysis/`. Script 05 uses outputs from 01; Figure 2 uses the predictions from scripts 01 and 02 and the earlier study's observed g-scores. Figures are written to `results/LMM/figures/`.

Python: Jupyter, numpy, pandas, scipy, scikit-learn, xgboost, openpyxl, matplotlib, statsmodels.

R: tidyverse, lme4, lmerTest, svglite, eulerr, sjPlot, r2mlm, glmm.hp, xml2, rvest, writexl. Cascadia Code is optional for viewing the exported figures.
