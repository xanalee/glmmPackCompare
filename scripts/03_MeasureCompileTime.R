library(brms)
library(callr)

source('helpers/common_tool.R')

# This script measures the compile time separately, n_rep times for each of
# the four model types; 04_GatherResults.R adds the mean to the brms fitting time.

out_file = paste0(res_dir, 'brms_compile_time.csv')
n_rep = 50  # number of replications
n_threads = 1

model_args = function(data_file, re_dist, with_rd_slope) {
  env = new.env()
  load(data_file, envir = env)
  d = env$simulate_data_ls[[1]]
  d$y = d$y_full
  rd_term = if (with_rd_slope) '(1 + time | id)' else '(1 | id)'
  list(formula = as.formula(paste('y ~ time + group + time:group +', rd_term)),
       family = switch(re_dist, Bernoulli = bernoulli(link = 'logit'),
                       Poisson = poisson(link = 'log')),
       data = d)
}

# One scenario per model type; the compiled model does not depend on the data size
reps = data.frame(n = 50, M = 3,
                  re_dist = c('Bernoulli', 'Bernoulli', 'Poisson', 'Poisson'),
                  with_rd_slope = c(FALSE, TRUE, FALSE, TRUE),
                  stringsAsFactors = FALSE)
reps$comb = mapply(comb_name, reps$n, reps$M, reps$re_dist, reps$with_rd_slope)
reps$label = paste0(reps$re_dist, ifelse(reps$with_rd_slope, ', Intercepts+Slopes', ', Intercepts'))

# Runs in a fresh R process, so that each measurement starts from the same state
compile_once = function(data_file, re_dist, with_rd_slope, n_threads, model_args) {
  suppressPackageStartupMessages(library(brms))
  a = model_args(data_file, re_dist, with_rd_slope)
  threads = if (n_threads > 1) threading(n_threads) else NULL
  time = system.time({
    fit = brm(a$formula, family = a$family, data = a$data, chains = 0,
              threads = threads, silent = 2, refresh = 0)
  })[['elapsed']]
  list(time = time, r_version = R.version.string,
       brms = as.character(packageVersion('brms')),
       rstan = as.character(packageVersion('rstan')))
}

dir.create(res_dir, showWarnings = FALSE)

# Skip measurements already in the output file
done = if (file.exists(out_file)) read.csv(out_file) else NULL

set.seed(126)
for (rep in 1:n_rep){
  for (r in sample(nrow(reps))){   # random order of the model types in each replication
    s = reps[r, ]
    if (!is.null(done) && any(done$rep == rep & done$comb == s$comb)) next

    out = callr::r(compile_once,
                   args = list(data_file = paste0(data_dir, s$comb, '.RData'),
                               re_dist = s$re_dist, with_rd_slope = s$with_rd_slope,
                               n_threads = n_threads, model_args = model_args),
                   show = FALSE)
    row = data.frame(rep = rep, label = s$label, comb = s$comb,
                     compile_time = out$time, n_threads = n_threads,
                     brms = out$brms, rstan = out$rstan, r_version = out$r_version,
                     node = Sys.info()[['nodename']], timestamp = format(Sys.time()))
    write.table(row, out_file, sep = ',', row.names = FALSE,
                col.names = !file.exists(out_file), append = file.exists(out_file))
    cat(sprintf('rep %2d | %s | %.1f s\n', rep, s$label, out$time))
  }
}
