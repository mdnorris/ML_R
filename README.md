# Random Forest Analyses in R

Two projects that use random forests to find which variables matter most in social and environmental data, and how they relate to the outcome.

## Projects

### Environmental and health scoring (`CI_Score/`)

Models census tract scores for California covering environmental hazard, health, social vulnerability and climate vulnerability. Each score gets its own random forest, with variable importance, partial dependence and correlation plots. The tract-level data is in `all_vars_100.csv`.

### Foreign direct investment (`FDI_RF/`)

Models two measures of foreign direct investment using country-level political economy data from 1988 to 2014. Missing values are imputed with random forests through MICE. The source file, `IPE_Master_1988-2014 public_v1_2.dta`, is not included.

## Methods

- Random forest classification and regression
- Missing value imputation (`mice`, `na.roughfix`)
- Variable importance and partial dependence plots
- Proximity matrices and correlation plots

## Running it

Each script lists its packages at the top. Change the `setwd()` line to your local path first. Proximity matrices use a lot of memory on the full tract data, so start with a sample of rows.

The Word and PowerPoint files in `CI_Score/` and the PDF in `FDI_RF/` have more background on the methods.

**Stack:** R, randomForest, mice, caret, corrplot
