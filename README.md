# glmmPackCompare

This repository contains R scripts for the paper "A Comparison of `R` Packages for Estimating Generalized Linear Mixed Models".
The paper is currently under review.

## Environmental requirements
`R` (>=4.0) with the following packages: `lme4`, `GLMMadaptive`, `glmmTMB`, `MASS`, `hglm`, `brms`, `rstanarm`, `rstan`, `posterior`, `jsonlite`, `callr`.

## Structure

```
helpers/    functions used by the scripts
scripts/    the scripts, run in numerical order
config/     scenario files            (created by step 0)
data/       simulated datasets        (created by step 1)
fits/       saved fits per replicate  (created by step 2)
results/    results                   (created by steps 3 and 4)
```

Run every script **from the repository root**, with `source()` in an `R` session or with `Rscript` from the command line. Shared settings, such as the number of simulated datasets per scenario (`n_sim = 1000`), are in `helpers/common_tool.R`.

## Usage

### Step 0 – Set hyperparameters and generate configuration files
```r
source('scripts/00_SetHyperparameters.R')
```
This creates JSON files `config/config_1.json` … `config/config_24.json`. 
Each file defines one scenario:

- `n`: sample size (50, 100, 200)
- `M`: maximum number of repeated measurements per subject (3, 9)
- `re_dist`: response distribution (`'Bernoulli'` or `'Poisson'`)
- `with_rd_slope`: random intercept only (`FALSE`) or random intercept and slope (`TRUE`)

### Step 1 – Generate simulated datasets
```r
source('scripts/01_GenerateData.R')
```
Reads configuration files and creates simulated datasets in `data/`, e.g. `data/n50_M3_Bernoulli_rdi.RData`.

### Step 2 – Estimate models
```r
source('scripts/02_Estimate.R')
```
Before running, you must edit the script to specify:

- `config_id` - which configuration file to run (default is 1). To run all configurations, you would need to wrap the script in a loop or submit array jobs.
- `chunk` - which replicates to fit. The default `NULL` fits all 1000 replicates; a number from 1 to 10 fits only replicates 100 (`chunk` − 1) + 1 to 100 `chunk`, so that a scenario can be split into several runs.

Each replicate is saved as `fits/<scenario>/<package>/fit_<i>.rds`.

### Step 3 – Measure the compile time of `brms`
```r
source('scripts/03_MeasureCompileTime.R')
```
`brms` compiles its Stan model once per scenario, so its fitting times in step 2 exclude compilation. This script measures the compile time separately (50 times per model type) and saves it in `results/brms_compile_time.csv`.

### Step 4 – Gather results
```r
source('scripts/04_GatherResults.R')
```
Reads the saved fits of all scenarios in `fits/` and calculates, per scenario and package, the number of included fits, error rate, computational time, mean estimates and RMSE of the fixed and random effects, and type I error and power of the univariate and multivariate tests with 95% Monte Carlo intervals.
The results are saved in `results/final.RData`:

- `final_result_ls`: a list with one data frame per inclusion rule (`valid` and `noflag`), with one row per scenario and package;
- `problem_long_df`: the rates of the numerical convergence problems, with one row per scenario, package and problem.

## Contact
For questions, please open an issue in the repository or contact the author via x.li@math.leidenuniv.nl.