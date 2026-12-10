library(MASS)
library(jsonlite)

source('helpers/common_tool.R')
source('helpers/data_generate_tool.R')

dir.create(data_dir, showWarnings = FALSE)

set.seed(126) # for reproducibility

for (config_id in 1:n_config){
  config = read_config(config_id)
  gen_unbalanced_data(n = config$n, M = config$M, num_sim = n_sim,
                      resp_dist = config$re_dist, with_rd_slope = config$with_rd_slope)
}
