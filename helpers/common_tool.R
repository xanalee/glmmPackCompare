n_sim = 1000
n_config = 24

packages = c('lme4_LA', 'glmmTMB', 'lme4_AGQ', 'GLMMadaptive', 'MASS', 'hglm',
             'brms', 'rstanarm')

config_dir = 'config/'
data_dir = 'data/'
fit_dir = 'fits/'
res_dir = 'results/'

read_config = function(config_id) {
  jsonlite::fromJSON(sprintf('%sconfig_%s.json', config_dir, config_id))
}

# Name of a scenario
comb_name = function(n, M, re_dist, with_rd_slope) {
  sprintf('n%s_M%s_%s_%s', n, M, re_dist, ifelse(with_rd_slope, 'rdis', 'rdi'))
}

comb_from_config = function(config) {
  comb_name(config$n, config$M, config$re_dist, config$with_rd_slope)
}

# Model formula from a response, fixed terms and (optionally) random terms
fml = function(response, fixed_terms, random_terms = NULL) {
  rhs = if (is.null(random_terms)) fixed_terms else paste(fixed_terms, '+', random_terms)
  as.formula(paste(response, '~', rhs), env = globalenv())
}

# Evaluate an expression and return NULL on error
try_get = function(expr) {
  tryCatch(suppressWarnings(expr), error = function(e) NULL)
}

# Fit one model and record its status, summary, warnings and fitting time
fit_catch = function(expr, check, summarise) {
  warns = character(0)
  time = system.time({
    model = try(withCallingHandlers(expr, warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart('muffleWarning')
    }))
  })[['elapsed']]
  status = c(check(model), warning = length(warns) > 0)
  summ = if (status[['error']]) NULL else tryCatch(summarise(model), error = function(e) NULL)
  list(model = model, summary = summ, status = status, warnings = warns, time = time)
}