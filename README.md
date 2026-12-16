# CompSHAP: Extending SHAP to Competing Risk Survival Models

R code of the Master's thesis *"Extending SHAP for Competing Risk Survival Models: Methodology and Implementation in R"* (Luca von Mickwitz, M.Sc. Medical Biometry/Biostatistics, University of Bremen).

## What this is about

SurvSHAP(t) explains the survival function of a model with a single event type. CompSHAP carries this idea over to competing risks: KernelSHAP is applied to the predicted **cumulative incidence function (CIF)** of each cause at each time point. The result is a time-dependent, cause-specific Shapley value for every feature.

The method only needs the predicted CIF of a model. In this repository it is applied to

- a **Fine-Gray model** (`cmprsk::crr`, one model per cause) and
- a **competing risks survival forest** (`randomForestSRC::rfsrc`),

and compared with a **naive approach** (cause-specific Cox model that treats the competing event as censoring).

## Data

The analysis uses the `follic` data (541 patients with follicular cell lymphoma; competing events: relapse and death in remission), which is part of the `randomForestSRC` package. No separate data download is needed.

> Pintilie, M. (2006). *Competing Risks: A Practical Perspective*. Chichester: Wiley.

## Requirements

R 4.5.1 and the following packages (versions used in the analysis):

| Package | Version |
|---|---|
| `cmprsk` | 2.2-12 |
| `randomForestSRC` | 3.6.2 |
| `survival` | 3.8.3 |
| `kernelshap` | 0.9.1 |
| `dplyr` | 1.1.4 |
| `tidyr` | 1.3.1 |
| `ggplot2` | 4.0.1 |

```r
install.packages(c("cmprsk", "randomForestSRC", "survival", "kernelshap",
                   "dplyr", "tidyr", "ggplot2"))
```

## Setup

All paths are relative. Clone or download the repository and run the scripts with **the repository folder as the working directory** (in RStudio: *Session > Set Working Directory > To Source File Location*, or open a terminal in the folder). No paths have to be edited. All output files are written to this folder, and later scripts read the files written by earlier ones.

## Scripts

Run them in the order of their numbers.

| Script | Content | Main output |
|---|---|---|
| `01_Fitted_FineGray.R` | Fine-Gray models for relapse and death | model objects |
| `02_Fitted_CRSF.R` | Competing risks survival forest | model object |
| `03_Time_grid_wrapper.R` | Common time grid and CIF prediction wrappers | functions and grid |
| `04_CompSHAP_application.R` | CompSHAP for six case-study patients, aggregation, local accuracy check, figures | `compshap_results.csv`, `compshap_importance.csv`, figures |
| `05_CompSHAP_naive_comparison.R` | Naive cause-specific Cox models and comparison (needs the output of `04`) | `compshap_vs_naive*.csv`, figures |
| `06_Brier_score.R` | IPCW Brier score, integrated Brier score, calibration, additivity (repeated cross-validation); calls `06b` | `brier_*.csv`, `calibration_*.csv`, `additivity_sums.csv` |
| `06b_Brier_figures.R` | Figures of the Brier score and the calibration | `brier_curves.png`, `calibration_mean.png` |
| `07_Global_importance.R` | Global feature importance for 100 random patients | `global_*.csv`, figures |
| `08_Results_supplement.R` | Cohort description, patient tables, sensitivity to the background size | `results_supplement.txt` |
| `09_Cross_cause_figure.R` | Comparison of the feature effects on both causes | `global_cross_cause.png` |
| `10_Global_statistics.R` | Statistics of the global analysis, aggregated trajectories, additivity | `stats_global.txt`, figures |
| `11_CRSF_tuning_nested.R` | Nested hyperparameter tuning run of the CRSF | `tuning_*.csv` |
| `12_Results_figures.R` | Figures of the main results (three case-study patients) | `main_case_*.png` |
| `13_Axiom_verification.R` | Numerical verification of the Shapley properties | `axiom_verification.txt`, `.csv` |

Scripts `04` to `13` load `01` to `03` themselves where they need the models, so those three do not have to be run separately.

Note on the additivity files: `additivity_sums.csv` (script `06`) is based on the out-of-fold predictions of the cross-validation and is not used in the thesis. The additivity results of the thesis come from `additivity_patients.csv` (script `10`, models fitted to all patients).

```r
source("04_CompSHAP_application.R")
source("05_CompSHAP_naive_comparison.R")
source("06_Brier_score.R")
# ... and so on up to 13
```

### Sensitivity analysis (50 instead of 100 background patients)

Script `08` compares the results of both background sizes. The run with 50 patients has to be done **first**, because it uses the same file names as the final run:

1. Set `Sys.setenv(COMPSHAP_BG = "50")` and run `04` and `05`.
2. Move `compshap_importance.csv` and `compshap_vs_naive_rank_distortion.csv` into the subfolder `results_bg50_v2/`.
3. Run `Sys.unsetenv("COMPSHAP_BG")` and run `04` and `05` again (100 patients, the final analysis).

## Runtime

On the laptop used for the thesis, the explanations of the six case-study patients in `04` took about six minutes (one KernelSHAP call: about 0.09 s for Fine-Gray and 0.5 s for the CRSF).

`07_Global_importance.R` saves partial results in `global_parts/` and skips parts that already exist. Delete this folder to recompute everything.

## Reproducibility

The random seeds of the CRSF, the background sample, the cross-validation and the random patient sample are fixed in the scripts. The case-study patients are selected deterministically.

## Method in brief

For every cause *c* and time point *t* of a common grid (0 to 23 years in steps of 0.5), the prediction function f(x) = CIF_c(t | x) is explained with KernelSHAP against a background sample of 100 patients. With four features, all 16 coalitions are enumerated. The absolute Shapley values are summed over time (times the grid spacing) to obtain one importance value per feature and cause.

The approach builds on:

- Krzyziński, M., Spytek, M., Baniecki, H. and Biecek, P. (2023). SurvSHAP(t): Time-dependent explanations of machine learning survival models. *Knowledge-Based Systems*, 262, 110234.
- Lundberg, S. M. and Lee, S.-I. (2017). A unified approach to interpreting model predictions. *Advances in Neural Information Processing Systems 30*.

## Contact

Questions about the code are welcome as an issue in this repository. 
