library(lme4)
library(GLMMadaptive)
library(glmmTMB)
library(MASS)
library(hglm)

source('helpers/common_tool.R')
source('helpers/results_gathering_tool.R')

alpha = 0.05
true_beta_v = c(-1.0, 0.3, 1.0, 1.0)
true_variance_com_v = c(0.8, 0.4, 0.2)
n_beta = length(true_beta_v)

# brms compile time (from 03_MeasureCompileTime.R)
compile_df = read.csv(paste0(res_dir, 'brms_compile_time.csv'))
compile_mean = tapply(compile_df$compile_time, compile_df$label, mean)

comb_v = list.files(fit_dir, pattern = '^n\\d+_M\\d+_[A-Za-z]+_rdis?$')
n_comb = length(comb_v)

result_ls = setNames(lapply(rules, function(r) vector('list', n_comb)), rules)
problem_ls = list()
for (j in 1:n_comb){
  comb = comb_v[j]
  cat(paste0(comb, '\n'))
  n = as.integer(sub('^n(\\d+)_.*', '\\1', comb))
  M = as.integer(sub('.*_M(\\d+)_.*', '\\1', comb))
  re_dist = sub('.*_M\\d+_([^_]+)_.*', '\\1', comb)
  with_rd_slope = sub('.*_([^_]+)$', '\\1', comb) == 'rdis'
  # lme4 does not support AGQ with random slopes
  pack_v = if (with_rd_slope) setdiff(packages, 'lme4_AGQ') else packages
  n_pack = length(pack_v)

  # Read the fits
  res = gather_scenario(comb, with_rd_slope)
  st_ls = res$status_full_df[pack_v]   # status of the full model on y_full
  rule_df = function(stem, rule) res[[paste0(stem, '_', rule)]][, pack_v, drop = FALSE]

  design = data.frame(
    'N.subjects' = n,
    'Max.m' = M,
    'Response.distribution' = re_dist,
    'Random.effect' = ifelse(with_rd_slope, 'Intercepts+Slopes', 'Intercepts')
  )

  # Numerical convergence problem rates
  for (pkg in pack_v){
    st = st_ls[[pkg]]
    if (is.null(st)) next
    types = setdiff(colnames(st), 'error')
    problem_ls[[length(problem_ls) + 1]] = data.frame(
      design, 'Packages' = pkg, 'Problem' = types,
      'Rate' = sapply(types, problem_rate, st = st), row.names = NULL)
  }

  for (rule in rules){
    result_df = data.frame(
      design[rep(1, n_pack), ],
      'Packages' = pack_v,
      'N.included' = sapply(st_ls, n_included, rule = rule),
      'Fitting.time' = sapply(rule_df('compute_time_df', rule), mean_na),
      row.names = NULL
    )

    # Computational time = fitting time + one-off compile time (brms only)
    compile_label = paste0(re_dist, ifelse(with_rd_slope, ', Intercepts+Slopes', ', Intercepts'))
    result_df[, 'Compile.time'] = ifelse(result_df$Packages == 'brms',
                                         unname(compile_mean[compile_label]), 0)
    result_df[, 'Computational.time'] = result_df$Fitting.time + result_df$Compile.time

    # Error rate
    if (rule == 'valid'){
      result_df[, 'Error.rate'] = sapply(st_ls, function(st) {
        if (is.null(st)) NA else problem_rate(st, 'error')
      })
    }

    # Fixed effects
    for (k in 1:n_beta){
      beta_hat_df = rule_df(paste0('beta', k - 1, '_hat_df'), rule)
      result_df[, paste0('Mean.beta', k - 1, '_hat')] = sapply(beta_hat_df, mean_na)
      result_df[, paste0('RMSE.beta', k - 1, '_hat')] = sapply(
        beta_hat_df, rmse, true_theta = true_beta_v[k])
    }

    # Random effects
    tau0_hat_df = rule_df('tau0_hat_df', rule)
    result_df[, 'Mean.tau0_hat'] = sapply(tau0_hat_df, mean_na)
    result_df[, 'RMSE.tau0_hat'] = sapply(tau0_hat_df, rmse, true_theta = true_variance_com_v[1])
    if (with_rd_slope){
      tau1_hat_df = rule_df('tau1_hat_df', rule)
      rho01_hat_df = rule_df('rho01_hat_df', rule)
      result_df[, 'Mean.tau1_hat'] = sapply(tau1_hat_df, mean_na)
      result_df[, 'RMSE.tau1_hat'] = sapply(tau1_hat_df, rmse, true_theta = true_variance_com_v[2])
      result_df[, 'Mean.rho01_hat'] = sapply(rho01_hat_df, mean_na)
      result_df[, 'RMSE.rho01_hat'] = sapply(rho01_hat_df, rmse, true_theta = true_variance_com_v[3])
    } else{
      result_df[, c('Mean.tau1_hat', 'RMSE.tau1_hat', 'Mean.rho01_hat', 'RMSE.rho01_hat')] = NA
    }

    # Testing
    result_df[, 'N.alpha_uni'] = sapply(rule_df('alpha_hat_df_uni', rule), n_p)
    result_df[, 'Alpha_hat.univariate'] = sapply(rule_df('alpha_hat_df_uni', rule), rej_rate)
    result_df[, 'N.power_uni'] = sapply(rule_df('power_hat_df_uni', rule), n_p)
    result_df[, 'Power_hat.univariate'] = sapply(rule_df('power_hat_df_uni', rule), rej_rate)
    result_df[, 'N.alpha_mult'] = sapply(rule_df('alpha_hat_df_mult', rule), n_p)
    result_df[, 'Alpha_hat.multivariate'] = sapply(rule_df('alpha_hat_df_mult', rule), rej_rate)
    result_df[, 'N.power_mult'] = sapply(rule_df('power_hat_df_mult', rule), n_p)
    result_df[, 'Power_hat.multivariate'] = sapply(rule_df('power_hat_df_mult', rule), rej_rate)

    # 95% Monte Carlo intervals of the rates above
    n_col_v = c(Alpha_hat.univariate = 'N.alpha_uni', Power_hat.univariate = 'N.power_uni',
                Alpha_hat.multivariate = 'N.alpha_mult', Power_hat.multivariate = 'N.power_mult')
    for (tt in names(n_col_v)){
      result_df[, paste0(tt, '.lo')] = mc_lo(result_df[, tt], result_df[, n_col_v[[tt]]])
      result_df[, paste0(tt, '.hi')] = mc_hi(result_df[, tt], result_df[, n_col_v[[tt]]])
    }

    result_ls[[rule]][[j]] = result_df
  }
}

# One data frame per rule (rows: scenarios x packages)
final_result_ls = lapply(result_ls, function(x) do.call('rbind', x))
# Numerical convergence problem rates (rows: scenarios x packages x problems)
problem_long_df = do.call('rbind', problem_ls)

save(list = c('final_result_ls', 'problem_long_df'), file = paste0(res_dir, 'final.RData'))