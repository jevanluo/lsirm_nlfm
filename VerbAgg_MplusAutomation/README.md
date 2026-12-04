# Verbal Aggression analysis in Mplus

MplusAutomation scripts accompanying *Fitting Latent Space Item Response Models Using a Nonlinear Factor Model Representation*. Each script prepares the data, runs the corresponding Mplus input, and exports results from the Mplus output.

| R script | Model | Adaptive integration points per dimension |
| --- | --- | ---: |
| `01_binary.R` | Binary squared-distance LSIRM and Rasch baseline | 31 |
| `02_grm.R` | Squared-distance graded-response model and unit-slope GRM baseline | 31 |
| `03_pcm.R` | Illustrative squared-distance partial-credit model and PCM baseline | 15 |
| `04_item_discrimination.R` | GRM extension with item-specific primary-trait discriminations | 31 |
| `05_want_do_traits.R` | GRM extension with correlated Want and Do traits | 15 |
| `06_item_features.R` | GRM extension with item features predicting threshold midpoints | 7 |
| `07_three_dimensional.R` | GRM extension with three interaction coordinates | 7 |

## Run an analysis

Install `lme4` and `MplusAutomation` in R. Estimation requires a licensed Mplus installation. The archived manuscript analyses used Mplus 8.11 with MLR and a logit link. The R preparation and export checks used R 4.3.1, `lme4` 1.1-34, and `MplusAutomation` 1.1.0.

```r
install.packages(c("lme4", "MplusAutomation"))
```

Open a terminal in the extracted folder and run the script of interest.

```sh
Rscript --vanilla 02_grm.R
Rscript --vanilla 06_item_features.R
```

If automatic Mplus detection fails, set `MPLUS_COMMAND` to the full executable path. In an R session with the package folder as its working directory, for example:

```r
Sys.setenv(MPLUS_COMMAND = "C:/Program Files/Mplus/Mplus.exe")
source("02_grm.R")
```

To generate the input files on a machine without Mplus, use:

```sh
Rscript --vanilla 02_grm.R --prepare-only
```

The scripts create a separate `results/<script-name>/run-*` directory for each invocation and print its location. Set `VERBAGG_OUTPUT_DIR` to use a different output folder. A run has one subdirectory per fitted model. Each contains `model.inp` and its headerless `responses.dat`. After estimation it also contains `model.out`, `fit_summary.csv`, and `parameters.csv` when the relevant output is available. `factor_scores.csv` is written when Mplus saves a readable factor-score file. The run root contains the item key, R session information, and, for an estimation run, the MplusAutomation log and fit status. Inspect `model.out` and any `diagnostics.txt` for estimation warnings.

The input templates in `models/` can also be opened directly in Mplus after `--prepare-only` has written the response file. Some of the archived extension fits took about 50 minutes. Execution times depend on the computer and Mplus version.

## Data and specifications

The scripts reconstruct all 7,584 responses from the public [`lme4::VerbAgg` dataset](https://lme4.github.io/lme4/reference/VerbAgg.html), which accompanies De Boeck and Wilson (2004). Rows are ordered by numeric person ID. The input columns are `pid`, followed by `y1` through `y24`. The item key identifies the Want and Do items and their situation and behavior. The binary analysis codes “no” as 0 and “perhaps” or “yes” as 1. All other scripts use 1, 2, and 3 for “no,” “perhaps,” and “yes,” respectively.

The binary, GRM, and four extension templates retain the specifications, starting values, constraints, and integration settings of the selected archived fits. Starts taken from those fits are intended to help readers reproduce the reported solutions. The four extensions use the ordered responses and compare with the reference GRM fitted by `02_grm.R`. Integration settings vary across models, as shown above. `archive_reference_fits.csv` gives the archived fit summaries so readers can check their results.

The partial-credit example uses native Mplus `(GPCM)` syntax with unit primary-trait slopes, which gives an adjacent-category PCM. The interaction model has one zero coordinate loading for orientation and uses the same half-squared-distance convention as the paper. Its derived parameters recover baseline steps from the fitted steps. This is a new version of an illustrative model, seeded from earlier PCM estimates. The PCM is outside the manuscript’s reported empirical comparisons, so it has no row in the archived fit table.

The item-feature script preserves the archived threshold-midpoint fit, with positive item-specific threshold gaps. That input does not request a factor-score file. The manuscript’s extension figure used a separate score-reconstruction and plotting workflow.

## Verification

R preparation was checked on all seven entry scripts. The generated binary and ordered matrices were checked against the archived analysis data. The eight available manuscript fit summaries were checked against their archived Mplus 8.11 outputs using MplusAutomation. These checks cover the supplied inputs and result extraction. A licensed Mplus executable was unavailable in the verification environment, so the models were not re-estimated there. The revised PCM requires its first fit in Mplus.
