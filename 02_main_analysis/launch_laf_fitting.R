# library(styler)
working_dir <- getwd()
# style_dir(working_dir)
library(hipercow)
root <- getwd()
if(root != 'Y:/fit_laf/fit_laf/'){
  setwd('Y:/fit_laf/fit_laf/')
}
hipercow_init(driver = "dide-windows")
#hipercow_provision(driver = "dide-windows")
resources <- hipercow_resources(cores = 2)
options(hipercow.max_size_local = Inf)
source_files <- c('00_prep_data.R', '01_fit_laf.R', 'loss_function.R', 'frogger_files.R',
                  '02_process_results.R', 'grid_3d_par.R')
hipercow_environment_create(sources = source_files)
lapply(source_files, source)
##needs to be on walters_laf_paper
devtools::load_all('C:/Users/mwalters/frogger/')

resources_in = resources
unc_dir = './spectrum_data/MWI/'

get_uncdir <- function(iso){
  paste0('./spectrum_data/', iso, '/')
}

prep_inputs <- function(unc_dir, resources_in){
  prep_inputs <- task_create_expr(format_uncertainty_data(unc_dir = unc_dir), resources = resources_in, driver = 'dide-windows')
  while(task_status(prep_inputs) %in% c('running', 'submitted')){
    print('Waiting for prep inputs to finish')
    Sys.sleep(5)
  }
  if(task_status(prep_inputs) != 'success'){
    return(task_result(prep_inputs))
  }else{
    return('success')
  }
}

fit_laf <- function(unc_dir, resources_in){
  # fit_median_mle <- task_create_expr(fit_laf_median_mle(unc_dir = unc_dir), resources = resources_in, driver = 'dide-windows')
  # fit_median_grid <- task_create_expr(fit_laf.median_grid(unc_dir = unc_dir), resources = resources_in, driver = 'dide-windows')
  # fit_median_grid_betabinom <- task_create_expr( fit_laf.median_grid_betabinom(unc_dir = unc_dir), resources = resources_in, driver = 'dide-windows')
  args <- 1:500
  ##split up input table so that there are 20 jobs
  vec <- floor(seq(from = args[1], to = args[length(args)], length.out = 10))
  for(i in 1:(length(vec)-1)){
    if(i == (length(vec)-1)){
      final_index = (vec[i+1])
    }else{
      final_index = (vec[i+1]-1)
    }
    run_scenarios <- task_create_bulk_call(fn = run_fitting, data = args[vec[i]:final_index],
                                           args = list(unc_dir = unc_dir), resources = resources_in, driver = 'dide-windows')
  }
  # if(hipercow_bundle_wait(run_scenarios) != 'TRUE'){
  #   return(hipercow_bundle_result(run_scenarios))
  # }else{
  #   return('success')
  # }
}

process_results <- function(unc_dir, resources_in){
  process_results <- task_create_expr(process_results(unc_dir = unc_dir), resources = resources_in, driver = 'dide-windows')
  while(task_status(process_results) %in% c('running', 'submitted')){
    print('Waiting for results_processing to finish')
    Sys.sleep(5)
  }
  if(task_status(process_results) != 'success'){
    return(task_result(process_results))
  }else{
  return('success')
  }
}

run_pipeline <- function(loc, resources_in){
  unc_dir <- paste0('./spectrum_data/', loc)

  step_1 <- prep_inputs(unc_dir, resources_in)
  step_2 <- fit_laf(unc_dir, resources_in)
  step_3 <- process_results(unc_dir, resources_in)
}


args <- c('BDI',  'SLE', 'MWI')
for(loc_in in args){
  run_pipeline(loc = loc_in, resources_in = resources)
}


##copy over laf fits, Last done 30/04, copying over the ones fit to option b+
from = list.files('./spectrum_data/SLE/LAF_fits/')
from <- from[grepl('no_pmtct',from)]
from <- c(from, 'median_grid_betabinom.qs')
from <- c('median_grid_betabinom.qs')
to <- unlist(lapply(from, gsub, pattern = 'no_pmtct', replacement = ''))
from = to
from <- c(from, 'median_grid_betabinom.qs')
from <- unique(from)

# file.copy(from = paste0('./spectrum_data/MWI/LAF_fits/', from), paste0('Y:/uncertainty_decomp/from_other_analysis/LAF/MWI/LAF_fits/', to), recursive = T)
# file.copy(from = paste0('./spectrum_data/SLE/LAF_fits/', from), paste0('Y:/uncertainty_decomp/from_other_analysis/LAF/SLE/LAF_fits/', to), recursive = T)


