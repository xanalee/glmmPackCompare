library(lme4)
library(GLMMadaptive)
library(glmmTMB)
library(MASS)
library(hglm)
library(brms)
library(rstanarm)
library(posterior)
library(jsonlite)

source('helpers/common_tool.R')
source('helpers/estimation_tool.R')

# Settings for the Bayesian packages
n_cores = 4
n_threads = 1
rhat_max = 1.01
chunk_size = 100
save_unclean_models = FALSE   # TRUE keeps the fitted objects of flagged Bayesian fits

# Scenario to run (1-24)
config_id = 1
# Chunk of replicates to fit: NULL fits all n_sim replicates; a number k (1-10)
# fits only replicates (k - 1) * chunk_size + 1 to k * chunk_size,
# e.g. chunk = 3 fits replicates 201-300.
chunk = NULL

if (is.null(chunk)) {
  sim_v = 1:n_sim
} else {
  sim_v = ((chunk - 1) * chunk_size + 1):min(chunk * chunk_size, n_sim)
}

# Load config
config = read_config(config_id)
comb = comb_from_config(config)
cat(paste0(comb, ' | replicates ', min(sim_v), '-', max(sim_v), '\n'))

# Load data
load(paste0(data_dir, comb, '.RData'))  # simulate_data_ls

# Record package versions
dir.create(paste0(fit_dir, comb), showWarnings = FALSE, recursive = TRUE)
if (is.null(chunk) || chunk == 1) {
  writeLines(capture.output(sessionInfo()), paste0(fit_dir, comb, '/sessionInfo.txt'))
}

# Estimate
for (pkg in packages){   # packages: set in helpers/common_tool.R
  s = setups[[pkg]](resp_dist = config$re_dist, with_rd_slope = config$with_rd_slope,
                    data_ls = simulate_data_ls)
  if (is.null(s)) next   # lme4_AGQ with random slopes
  run_package(pkg = pkg, comb = comb, data_ls = simulate_data_ls, sim_v = sim_v,
              fit_fun = s$fit_fun, check = s$check, summarise = s$summarise,
              model_names = s$model_names, bayes = s$bayes)
}