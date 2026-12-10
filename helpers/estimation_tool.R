full_terms = 'time + group + time:group'
null_terms = 'group'

model_specs = list(
  full = c('y_full', full_terms),       # full model on y_full (estimates, power)
  null = c('y_full', null_terms),       # null model on y_full (power of the LRT)
  uni = c('y_0', full_terms),           # full model on y_0 (type I error, univariate test)
  mult = c('y_00', full_terms),         # full model on y_00 (type I error, LRT of beta1 = beta3 = 0)
  mult_null = c('y_00', null_terms)     # null model on y_00
)
with_lrt = names(model_specs)
without_lrt = c('full', 'uni')
bayes_models = c('full', 'uni')

run_package = function(pkg, comb, data_ls, sim_v, fit_fun, check, summarise, model_names, bayes) {
  dir = paste0(fit_dir, comb, '/', pkg, '/')
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  first = TRUE

  for (i in sim_v){
    file = sprintf('%sfit_%s.rds', dir, i)
    if (file.exists(file)) next

    cat(paste0(pkg, '_i: ', i, '\n'))

    data = data_ls[[i]]
    fits = lapply(model_specs[model_names], function(s) {
      k = if (s[2] == null_terms) 2 else 4   # number of fixed effects
      fit_catch(fit_fun(response = s[1], fixed_terms = s[2], data = data),
                check = function(model) check(model, k),
                summarise = summarise)
    })

    # Drop fitted objects to save space; the summaries are kept.
    #   Frequentist packages: keep the full model and any test model with a problem.
    #   Bayesian packages: keep a model only if it has a problem and save_unclean_models is TRUE.
    for (nm in names(fits)) {
      unclean = any(fits[[nm]]$status, na.rm = TRUE)
      keep = if (bayes) save_unclean_models && unclean else (nm == 'full' || unclean)
      if (!keep) fits[[nm]]['model'] = list(NULL)
    }

    saveRDS(fits, file = file)

    if (first) {
      cat(sprintf('fitted objects: %.2f MB per replicate\n', file.size(file) / 2^20))
      first = FALSE
    }
  }
}

# ---- Bayesian helpers ---------------------------------------------------
pick = function(a, v) array(a[, , v], dim = dim(a)[1:2])

stack_draws = function(ls) {
  array(unlist(ls), dim = c(dim(ls[[1]]), length(ls)),
        dimnames = list(NULL, NULL, names(ls)))
}

# Checks shared by both packages (TRUE = problem)
make_check = function(get_draws, get_stanfit) {
  function(model, k) {
    checks = c(error = inherits(model, 'try-error'), rank_deficient = NA,
               rhat_fail = NA, divergent = NA, treedepth = NA)
    if (checks[['error']]) return(checks)
    a = get_draws(model)
    sf = get_stanfit(model)
    checks[['rank_deficient']] = sum(grepl('^beta', dimnames(a)[[3]])) != k
    rh = apply(a, 3, posterior::rhat)
    checks[['rhat_fail']] = any(is.na(rh) | rh >= rhat_max)
    checks[['divergent']] = isTRUE(rstan::get_num_divergent(sf) > 0)        # at least one divergent transition
    checks[['treedepth']] = isTRUE(rstan::get_num_max_treedepth(sf) > 0)    # at least one iteration hit the maximum tree depth
    checks
  }
}

# Summary shared by both packages
make_summarise = function(get_draws, get_stanfit) {
  function(model) {
    a = get_draws(model)
    sf = get_stanfit(model)
    vars = dimnames(a)[[3]]
    list(est = try_get(as.data.frame(posterior::summarise_draws(
           posterior::as_draws_array(a), 'mean', 'median', 'sd',
           ~quantile(.x, probs = c(0.025, 0.975)), 'rhat', 'ess_bulk', 'ess_tail'))),
         test_draws = if ('beta3' %in% vars) cbind(beta3 = as.vector(a[, , 'beta3'])) else NULL,
         n_divergent = try_get(rstan::get_num_divergent(sf)),
         n_max_treedepth = try_get(rstan::get_num_max_treedepth(sf)),
         bfmi = try_get(rstan::get_bfmi(sf)))
  }
}

# ---- Packages ---------------------------------------------------------------
setup_lme4 = function(resp_dist, with_rd_slope, nAGQ) {
  rd_term = if (with_rd_slope) '(1 + time|id)' else '(1|id)'
  fami = switch(resp_dist, Bernoulli = binomial, Poisson = poisson)
  fit_fun = function(response, fixed_terms, data) {
    glmer(fml(response, fixed_terms, rd_term), family = fami, data = data, nAGQ = nAGQ)
  }
  check = function(model, k) {
    checks = c(error = inherits(model, 'try-error'),
               rank_deficient = NA,
               opt_fail = NA,
               lme4_fail = NA)
    if (checks[['error']]) return(checks)
    checks[['rank_deficient']] = length(model@beta) != k
    checks[['opt_fail']] = isTRUE(model@optinfo$conv$opt != 0)
    checks[['lme4_fail']] = length(model@optinfo$conv$lme4) > 0
    checks
  }
  summarise = function(model) {
    ll = try_get(logLik(model))
    list(coef = try_get(summary(model)$coefficients),
         logLik = try_get(as.numeric(ll)),
         df = try_get(attr(ll, 'df')),
         varcomp = try_get(as.data.frame(VarCorr(model))),
         is_singular = try_get(isSingular(model)),
         opt_code = try_get(model@optinfo$conv$opt),
         opt_message = try_get(model@optinfo$message),
         n_eval = try_get(model@optinfo$feval),
         max_grad = try_get(max(abs(model@optinfo$derivs$gradient))),
         lme4_messages = try_get(model@optinfo$conv$lme4$messages))
  }
  list(fit_fun = fit_fun, check = check, summarise = summarise, model_names = with_lrt,
       bayes = FALSE)
}

setup_lme4_LA = function(resp_dist, with_rd_slope, data_ls) {
  setup_lme4(resp_dist, with_rd_slope, nAGQ = 1)
}

setup_lme4_AGQ = function(resp_dist, with_rd_slope, data_ls) {
  if (with_rd_slope){
    cat("lme4 doesn't support multi-dimensional random effects when choosing AGQ as the estimation method.\n")
    return(NULL)
  }
  setup_lme4(resp_dist, with_rd_slope, nAGQ = 11)
}

setup_GLMMadaptive = function(resp_dist, with_rd_slope, data_ls) {
  rd_term = as.formula(ifelse(with_rd_slope, '~ 1 + time | id', '~ 1 | id'),
                       env = globalenv())
  fami = switch(resp_dist,
                Bernoulli = binomial(),
                Poisson = poisson())
  fit_fun = function(response, fixed_terms, data) {
    mixed_model(fixed = fml(response, fixed_terms), random = rd_term,
                family = fami, data = data)
  }
  check = function(model, k) {
    checks = c(error = inherits(model, 'try-error'), opt_fail = NA)
    if (checks[['error']]) return(checks)
    checks[['opt_fail']] = !isTRUE(model$converged)
    checks
  }
  summarise = function(model) {
    ll = try_get(logLik(model))
    list(coef = try_get(summary(model)$coef_table),
         logLik = try_get(as.numeric(ll)),
         df = try_get(attr(ll, 'df')),
         D = try_get(model$D),
         converged = try_get(model$converged),
         hessian_pd = try_get(all(eigen(model$Hessian, only.values = TRUE)$values > 0)))
  }
  list(fit_fun = fit_fun, check = check, summarise = summarise, model_names = with_lrt,
       bayes = FALSE)
}

setup_glmmTMB = function(resp_dist, with_rd_slope, data_ls) {
  rd_term = if (with_rd_slope) '(1 + time|id)' else '(1|id)'
  fami = switch(resp_dist, Bernoulli = binomial, Poisson = poisson)
  fit_fun = function(response, fixed_terms, data) {
    glmmTMB(fml(response, fixed_terms, rd_term), family = fami, data = data)
  }
  check = function(model, k) {
    checks = c(error = inherits(model, 'try-error'), opt_fail = NA)
    if (checks[['error']]) return(checks)
    checks[['opt_fail']] = isTRUE(model$fit$convergence != 0)
    checks
  }
  summarise = function(model) {
    ll = try_get(logLik(model))
    s = try_get(summary(model))
    list(coef = try_get(s$coefficients$cond),
         logLik = try_get(as.numeric(ll)),
         df = try_get(attr(ll, 'df')),
         varcomp = try_get(s$varcor$cond),
         opt_code = try_get(model$fit$convergence),
         opt_message = try_get(model$fit$message),
         n_iter = try_get(model$fit$iterations),
         max_grad = try_get(max(abs(model$obj$gr(model$fit$par)))),
         pdHess = try_get(model$sdr$pdHess))
  }
  list(fit_fun = fit_fun, check = check, summarise = summarise, model_names = with_lrt,
       bayes = FALSE)
}

setup_MASS = function(resp_dist, with_rd_slope, data_ls) {
  rd_term = as.formula(ifelse(with_rd_slope, '~ 1 + time | id', '~ 1 | id'),
                       env = globalenv())
  fami = switch(resp_dist, Bernoulli = binomial, Poisson = poisson)
  fit_fun = function(response, fixed_terms, data) {
    glmmPQL(fml(response, fixed_terms), random = rd_term, family = fami,
            data = data, control = list(returnObject = TRUE))
  }
  check = function(model, k) {
    checks = c(error = inherits(model, 'try-error'))
    checks
  }
  summarise = function(model) {
    list(coef = try_get(summary(model)$tTable),
         varcomp = try_get(VarCorr(model)),
         apVar_ok = try_get(is.matrix(model$apVar)),
         n_iter = try_get(model$numIter))
  }
  list(fit_fun = fit_fun, check = check, summarise = summarise, model_names = without_lrt,
       bayes = FALSE)
}

setup_hglm = function(resp_dist, with_rd_slope, data_ls) {
  rd_term = if (with_rd_slope) '(1 + time | id)' else '(1 | id)'
  fami = switch(resp_dist,
                Bernoulli = binomial(link = 'logit'),
                Poisson = poisson(link = 'log'))
  fit_fun = function(response, fixed_terms, data){
    hglm2(meanmodel = fml(response, fixed_terms, rd_term), family = fami,
          rand.family = gaussian(link = identity), data = data)
  }
  check = function(model, k) {
    checks = c(error = inherits(model, 'try-error'), opt_fail = NA)
    if (checks[['error']]) return(checks)
    checks[['opt_fail']] = !identical(model$Converge, 'converged')
    checks
  }
  summarise = function(model) {
    list(coef = try_get(summary(model)$FixCoefMat),
         varRanef = try_get(model$varRanef),
         varFix = try_get(model$varFix),
         converge = try_get(model$Converge),
         n_iter = try_get(model$iter))
  }
  list(fit_fun = fit_fun, check = check, summarise = summarise, model_names = without_lrt,
       bayes = FALSE)
}

setup_brms = function(resp_dist, with_rd_slope, data_ls) {
  rd_term = if (with_rd_slope) '(1 + time | id)' else '(1 | id)'
  fami = switch(resp_dist,
                Bernoulli = bernoulli(link = 'logit'),
                Poisson = poisson(link = 'log'))

  # Copy the chosen response into a common column 'y'
  with_y = function(d, resp) {
    d$y = d[[resp]]
    d
  }

  # Compile the Stan model once
  # The compile time is measured separately in 03_MeasureCompileTime.R.
  make_template = function(fixed_terms, max_tries = 10) {
    for (k in seq_len(min(max_tries, length(data_ls)))) {
      tmpl = try(brm(fml('y', fixed_terms, rd_term),
                     family = fami,
                     data = with_y(data_ls[[k]], 'y_full'),
                     threads = if (n_threads > 1) threading(n_threads) else NULL,
                     cores = n_cores,
                     seed = 123))
      if (!inherits(tmpl, 'try-error')) return(tmpl)
    }
    stop('Could not compile template for: ', fixed_terms)
  }
  tmpl = make_template(full_terms)

  # Refit the compiled template on new data
  fit_fun = function(response, fixed_terms, data) {
    update(tmpl, newdata = with_y(data, response), recompile = NULL,
           cores = n_cores, seed = 123)
  }

  get_draws = function(model) {
    a = unclass(posterior::as_draws_array(model))
    map = c(beta0 = 'b_Intercept', beta1 = 'b_time', beta2 = 'b_group',
            beta3 = 'b_time:group', tau0 = 'sd_id__Intercept', tau1 = 'sd_id__time',
            rho01 = 'cor_id__Intercept__time')
    map = map[map %in% dimnames(a)[[3]]]
    stack_draws(lapply(map, function(v) pick(a, v)))
  }
  get_stanfit = function(model) model$fit

  list(fit_fun = fit_fun,
       check = make_check(get_draws, get_stanfit),
       summarise = make_summarise(get_draws, get_stanfit),
       model_names = bayes_models, bayes = TRUE)
}

setup_rstanarm = function(resp_dist, with_rd_slope, data_ls) {
  rd_term = if (with_rd_slope) '(1 + time | id)' else '(1 | id)'
  fami = switch(resp_dist,
                Bernoulli = binomial(link = 'logit'),
                Poisson = poisson(link = 'log'))

  fit_fun = function(response, fixed_terms, data) {
    stan_glmer(fml(response, fixed_terms, rd_term), family = fami, data = data,
               cores = n_cores, seed = 123)
  }

  # Convert the covariance matrix to SDs and the correlation
  get_draws = function(model) {
    a = as.array(model)
    vars = dimnames(a)[[3]]
    fixed = c(beta0 = '(Intercept)', beta1 = 'time', beta2 = 'group', beta3 = 'time:group')
    out = lapply(fixed[fixed %in% vars], function(v) pick(a, v))
    s00 = 'Sigma[id:(Intercept),(Intercept)]'
    s11 = 'Sigma[id:time,time]'
    s10 = 'Sigma[id:time,(Intercept)]'
    if (s00 %in% vars) out$tau0 = sqrt(pick(a, s00))
    if (all(c(s00, s11, s10) %in% vars)) {
      out$tau1 = sqrt(pick(a, s11))
      out$rho01 = pick(a, s10) / (out$tau0 * out$tau1)
    }
    stack_draws(out)
  }
  get_stanfit = function(model) model$stanfit

  list(fit_fun = fit_fun,
       check = make_check(get_draws, get_stanfit),
       summarise = make_summarise(get_draws, get_stanfit),
       model_names = bayes_models, bayes = TRUE)
}

setups = list(lme4_LA = setup_lme4_LA, lme4_AGQ = setup_lme4_AGQ,
              GLMMadaptive = setup_GLMMadaptive, glmmTMB = setup_glmmTMB,
              MASS = setup_MASS, hglm = setup_hglm,
              brms = setup_brms, rstanarm = setup_rstanarm)