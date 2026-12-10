point_est = 'mean'   # posterior summary used as the Bayesian point estimate

# Numerical convergence check used by the 'noflag' rule
flag_check = c(lme4_LA = 'opt_fail', lme4_AGQ = 'opt_fail', GLMMadaptive = 'opt_fail',
               glmmTMB = 'opt_fail', MASS = 'opt_fail', hglm = 'opt_fail',
               brms = 'rhat_fail', rstanarm = 'rhat_fail')

flagged = function(status, check) isTRUE(status[check])

# 2 inclusion rules
#   valid:  no error and not rank deficient
#   noflag: valid and the numerical convergence check above is passed
#           (a check the package does not have, e.g. opt_fail for MASS, counts as passed)
is_valid = function(status) !flagged(status, 'error') && !flagged(status, 'rank_deficient')
is_noflag = function(status, pkg) is_valid(status) && !flagged(status, flag_check[[pkg]])
rules = c('valid', 'noflag')

# Return a single number, or NA if the expression fails or gives no single value
safe_num = function(expr) {
  v = tryCatch(as.numeric(expr), error = function(e) NA_real_)
  if (length(v) == 1) v else NA_real_
}


# ---- Tests -------------------------------------------------------------
# Which saved models each test uses
tests = list(
  power_hat_df_uni = list(models = 'full', type = 'uni'),
  alpha_hat_df_uni = list(models = 'uni', type = 'uni'),
  power_hat_df_mult = list(models = c('null', 'full'), type = 'mult'),
  alpha_hat_df_mult = list(models = c('mult_null', 'mult'), type = 'mult')
)

# Frequentist multivariate test
lrt_from_summary = function(null, full) {
  stat = 2 * (full$logLik - null$logLik)
  pchisq(stat, df = full$df - null$df, lower.tail = FALSE)
}

# Bayesian univariate test
p_ci = function(draws) {
  b = draws[, 'beta3']
  2 * min(mean(b > 0), mean(b < 0))
}


# ---- Package-specific functions -----------------------------
funs_lme4 = list(
  uni = function(s) s$coef['time:group', 'Pr(>|z|)'],
  mult = lrt_from_summary,
  est = function(fit, with_rd_slope) {
    model = fit$model
    est = list(beta0_hat = model@beta[1], beta1_hat = model@beta[2],
               beta2_hat = model@beta[3], beta3_hat = model@beta[4])
    vc = VarCorr(model)$id
    est$tau0_hat = attr(vc, 'stddev')[['(Intercept)']]
    if (with_rd_slope){
      est$tau1_hat = attr(vc, 'stddev')[['time']]
      est$rho01_hat = attr(vc, 'correlation')['(Intercept)', 'time']
    }
    est
  }
)

funs_GLMMadaptive = list(
  uni = function(s) s$coef['time:group', 'p-value'],
  mult = lrt_from_summary,
  est = function(fit, with_rd_slope) {
    model = fit$model
    est = list(beta0_hat = model$coefficients[['(Intercept)']],
               beta1_hat = model$coefficients[['time']],
               beta2_hat = model$coefficients[['group']],
               beta3_hat = model$coefficients[['time:group']])
    tau0_hat = model$D['(Intercept)', '(Intercept)']^0.5
    est$tau0_hat = tau0_hat
    if (with_rd_slope){
      tau1_hat = model$D['time', 'time']^0.5
      est$tau1_hat = tau1_hat
      est$rho01_hat = model$D['(Intercept)', 'time']/(tau0_hat*tau1_hat)
    }
    est
  }
)

funs_glmmTMB = list(
  uni = function(s) s$coef['time:group', 'Pr(>|z|)'],
  mult = lrt_from_summary,
  est = function(fit, with_rd_slope) {
    model = fit$model
    est = list(beta0_hat = model$fit$par[[1]], beta1_hat = model$fit$par[[2]],
               beta2_hat = model$fit$par[[3]], beta3_hat = model$fit$par[[4]])
    summ = summary(model)
    est$tau0_hat = as.numeric(attr(summ$varcor$cond$id, 'stddev')['(Intercept)'])
    if (with_rd_slope){
      est$tau1_hat = as.numeric(attr(summ$varcor$cond$id, 'stddev')['time'])
      est$rho01_hat = attr(summ$varcor$cond$id, 'correlation')['(Intercept)', 'time']
    }
    est
  }
)

funs_MASS = list(
  uni = function(s) s$coef['time:group', 'p-value'],
  mult = NULL,   # no LRT for MASS
  est = function(fit, with_rd_slope) {
    model = fit$model
    est = list(beta0_hat = model$coefficients$fixed[['(Intercept)']],
               beta1_hat = model$coefficients$fixed[['time']],
               beta2_hat = model$coefficients$fixed[['group']],
               beta3_hat = model$coefficients$fixed[['time:group']])
    temp = VarCorr(model)
    est$tau0_hat = as.numeric(temp['(Intercept)', 'StdDev'])
    if (with_rd_slope){
      est$tau1_hat = as.numeric(temp['time', 'StdDev'])
      est$rho01_hat = as.numeric(temp['time', 'Corr'])
    }
    est
  }
)

funs_hglm = list(
  uni = function(s) s$coef['time:group', 'Pr(>|t|)'],
  mult = NULL,   # no LRT for hglm
  est = function(fit, with_rd_slope) {
    model = fit$model
    est = list(beta0_hat = model$fixef[['(Intercept)']],
               beta1_hat = model$fixef[['time']],
               beta2_hat = model$fixef[['group']],
               beta3_hat = model$fixef[['time:group']])
    est$tau0_hat = model$varRanef[1]^0.5
    if (with_rd_slope){
      est$tau1_hat = model$varRanef[2]^0.5
      est$rho01_hat = NA   # hglm does not estimate the correlation
    }
    est
  }
)

funs_bayes = list(
  uni = function(s) p_ci(s$test_draws),
  mult = NULL,   # no multivariate test for the Bayesian packages
  est = function(fit, with_rd_slope) {
    e = fit$summary$est
    get_e = function(p) e[e$variable == p, point_est]
    est = list(beta0_hat = get_e('beta0'), beta1_hat = get_e('beta1'),
               beta2_hat = get_e('beta2'), beta3_hat = get_e('beta3'),
               tau0_hat = get_e('tau0'))
    if (with_rd_slope){
      est$tau1_hat = get_e('tau1')
      est$rho01_hat = get_e('rho01')
    }
    est
  }
)

pkg_funs = list(lme4_LA = funs_lme4, lme4_AGQ = funs_lme4,
                GLMMadaptive = funs_GLMMadaptive, glmmTMB = funs_glmmTMB,
                MASS = funs_MASS, hglm = funs_hglm,
                brms = funs_bayes, rstanarm = funs_bayes)


# ---- Gather the fits of one scenario ------------------------------------
gather_scenario = function(comb, with_rd_slope) {
  NA_df = as.data.frame(setNames(rep(list(rep(NA, n_sim)), length(packages)), packages))
  est_names = c('beta0_hat_df', 'beta1_hat_df', 'beta2_hat_df', 'beta3_hat_df',
                'tau0_hat_df', if (with_rd_slope) c('tau1_hat_df', 'rho01_hat_df'))
  res_names = c('warning_df',
                paste0(rep(c(est_names, 'compute_time_df', names(tests)), each = 2), '_', rules))
  res = setNames(rep(list(NA_df), length(res_names)), res_names)
  status_full_df = list()

  for (pkg in packages){
    dir = paste0(fit_dir, comb, '/', pkg, '/')
    if (!dir.exists(dir)) next
    f = pkg_funs[[pkg]]
    status_full = vector('list', n_sim)

    for (i in 1:n_sim){
      file = sprintf('%sfit_%s.rds', dir, i)
      if (!file.exists(file)) next
      fits = readRDS(file)

      # Apply 2 rules
      valid = sapply(fits, function(x) is_valid(x$status))
      noflag = sapply(fits, function(x) is_noflag(x$status, pkg))

      # Full model on y_full
      status_full[[i]] = fits$full$status
      res$warning_df[i, pkg] = paste(fits$full$warnings, collapse = ' | ')
      if (valid[['full']]) res$compute_time_df_valid[i, pkg] = fits$full$time
      if (noflag[['full']]) res$compute_time_df_noflag[i, pkg] = fits$full$time

      # Estimates under 2 rules
      if (valid[['full']]){
        est = tryCatch(f$est(fits$full, with_rd_slope), error = function(e) {
          cat(sprintf('%s i=%d: estimate extraction failed: %s\n', pkg, i, conditionMessage(e)))
          list()
        })
        for (nm in names(est)){
          v = safe_num(est[[nm]])
          res[[paste0(nm, '_df_valid')]][i, pkg] = v
          if (noflag[['full']]) res[[paste0(nm, '_df_noflag')]][i, pkg] = v
        }
      }

      # Hypothesis tests under 2 rules (p-values; rejection is decided by rej_rate())
      for (tn in names(tests)){
        type = tests[[tn]]$type
        if (is.null(f[[type]])) next  # no such test for this package
        needed = tests[[tn]]$models
        if (!all(needed %in% names(fits))) next
        if (!all(valid[needed])) next
        s = lapply(fits[needed], `[[`, 'summary')
        p = if (type == 'uni') safe_num(f$uni(s[[1]])) else safe_num(f$mult(s[[1]], s[[2]]))
        res[[paste0(tn, '_valid')]][i, pkg] = p
        if (all(noflag[needed])) res[[paste0(tn, '_noflag')]][i, pkg] = p
      }
    }

    # Combine the status vectors into one data frame
    status_full_df[[pkg]] = do.call(rbind, status_full)
  }

  res$status_full_df = status_full_df
  res
}


# ---- Indicators ---------------------------------------------------------
mean_na = function(x) {
  x = na.omit(x)
  if (length(x) == 0) NA else mean(x)
}

rmse = function(theta_v, true_theta){
  v_theta_v = na.omit(theta_v)
  return(sqrt(mean((v_theta_v - true_theta)^2)))
}

rej_rate = function(p) mean_na(p < alpha)

# Rate of one numerical convergence problem
problem_rate = function(st, type) mean(st[, type] %in% TRUE)

# Number of fits included under a rule
n_included = function(st, rule) {
  if (is.null(st)) return(NA)
  flag = function(nm) if (nm %in% colnames(st)) st[, nm] %in% TRUE else rep(FALSE, nrow(st))
  ok = !flag('error') & !flag('rank_deficient')
  # A check the package does not have gives all FALSE, so !flag() is all TRUE
  if (rule == 'noflag') ok = ok & !flag('opt_fail') & !flag('rhat_fail')
  sum(ok)
}

# Number of p-values (tests) available
n_p = function(p) sum(!is.na(p))

# 95% Monte Carlo interval of a rate p based on n tests
mc_lo = function(p, n) pmax(0, p - 1.96 * sqrt(p * (1 - p) / n))
mc_hi = function(p, n) pmin(1, p + 1.96 * sqrt(p * (1 - p) / n))