combine_files <- function(unc_dir){
  # ##LAF
  laf_files <- list.files(paste0(unc_dir, '/LAF_fits/'))
  laf_files <- laf_files[!grepl('median_mle',laf_files)]
  laf_files <- laf_files[!grepl('median_grid_betabinom',laf_files)]
  laf_files <- setdiff(laf_files, 'median.qs')
  laf_fn <- unlist(lapply(laf_files, gsub, pattern = '.qs', replacement = ''))
  laf_parms <- lapply(paste0(unc_dir, '/LAF_fits/', laf_files), qs::qread)
  mod_ests <- lapply(laf_parms, '[[', 1)
  laf <- unlist(lapply(mod_ests, '[[', 1))
  rho.anc <- unlist(lapply(mod_ests, function(i) i[2]))
  rho.optb <- unlist(lapply(mod_ests, function(i) i[3]))
  mod_ests <- data.table::data.table(inc_draw = laf_fn,
                                     laf = laf,
                                     rho.anc = rho.anc,
                                     rho.optb = rho.optb)
  mod_ests[grep('no_pmtct', inc_draw), run := 'no_pmtct']
  mod_ests[grep('binom', inc_draw), run := 'binom']
  mod_ests[grep('median_mle', inc_draw), run := 'median_mle']
  mod_ests[grep('median_grid', inc_draw), run := 'median_grid']
  mod_ests[is.na(run), run := 'standard']
  mod_ests[,inc_draw := gsub(inc_draw, pattern = 'no_pmtct', replacement = '')]
  if(!file.exists(paste0(unc_dir, '/compiled_output/'))){
    dir.create(paste0(unc_dir, '/compiled_output/'))
  }
  qs::qsave(mod_ests, paste0(unc_dir, '/compiled_output/posterior_laf_draws.qs'))


  post_ests <- list.files(paste0(unc_dir, '/final_laf/'))
  post_ests <- post_ests[!grepl('median',post_ests)]
  post_fn <- unlist(lapply(post_ests, gsub, pattern = '.qs', replacement = ''))
  print_func <- function(x){
    y <- qs::qread(x)
    print(x)
    return(y)
  }
  post_ests <- lapply(paste0(unc_dir, '/final_laf/', post_ests), print_func)
#  post_ests <- lapply(post_ests, '[[', 1)
  name_dt <- function(x){
    x <- data.table::as.data.table(as.list(x))
    return(x)
  }
  post_ests <- lapply(post_ests, name_dt)
  post_ests <- data.table::data.table(data.table::rbindlist(post_ests, fill = T))
  post_ests[,inc_draw := post_fn]
  post_ests[grep('no_pmtct', inc_draw), run := 'no_pmtct']
  post_ests[grep('binom', inc_draw), run := 'binom']
  post_ests[is.na(run), run := 'standard']
  post_ests[,inc_draw := gsub(inc_draw, pattern = 'no_pmtct', replacement = '')]
  post_ests[,inc_draw := gsub(inc_draw, pattern = 'binom', replacement = '')]
  post_ests <- melt(post_ests, id.vars = c('inc_draw', 'run'))
  post_ests <- post_ests[!is.na(value),]
  setnames(post_ests, c('inc_draw'), 'draw')
  post_ests[,inc_draw := run]
  post_ests[,variable := paste0('post.', variable)]
  post_ests <- post_ests[!is.na(value),]
  post_ests_save <- copy(post_ests)

  post_ests <- data.table::data.table(data.table::rbindlist(lapply(laf_parms, '[[', 2), fill = T))
  post_ests[,inc_draw := rep(laf_fn, each = 1000)]
  post_ests[is.na(post.laf.par), post.laf.par := post.V1]
  post_ests[,post.V1 := NULL]
  post_ests[grep('no_pmtct', inc_draw), run := 'no_pmtct']
  post_ests[grep('binom', inc_draw), run := 'binom']
  post_ests[grep('median_mle', inc_draw), run := 'median_mle']
  post_ests[grep('median_grid', inc_draw), run := 'median_grid']
  post_ests[is.na(run), run := 'standard']
  post_ests[,inc_draw := gsub(inc_draw, pattern = 'no_pmtct', replacement = '')]
  post_ests <- data.table::data.table(reshape2::melt(post_ests, id.vars = c('draw', 'inc_draw', 'run')))
  post_ests <- post_ests[!is.na(value),]
  post_ests <- post_ests[run == 'median_grid']
  post_ests <- rbind(post_ests, post_ests_save)
  post_ests[,inc_draw := NULL]
  post_ests <- post_ests[,.(median = median(value),
                            mean = mean(value),
                            lower = quantile(value, 0.025),
                            upper = quantile(value, 0.975)), by = c('run', 'variable')]

  qs::qsave(post_ests, paste0(unc_dir, '/compiled_output/posterior_laf_estimates.qs'))

# temp_fn <- unlist(lapply(list.files(paste0(unc_dir, '/fitted_mat_hiv_births/')), gsub, pattern = '.qs', replacement = ''))
# sa_map <- data.table::data.table(fn = temp_fn[grep('SA', temp_fn)])
# sa_map[,laf_scalar := unlist(lapply(unlist(lapply(sa_map$fn, strsplit, split = '_'), recursive = F), '[[', 1))]
# sa_map[,draw := unlist(lapply(unlist(lapply(sa_map$fn, strsplit, split = '_'), recursive = F), '[[', 2))]
# if(nrow(sa_map) > 0){
#   sa_map[,laf_scalar := gsub(pattern = 'SA', replacement = '', laf_scalar)]
# }
#   sa_map = NULL
#
#   ##fitted_mat_hiv_births
#   mat_hiv_births <- list.files(paste0(unc_dir, '/fitted_mat_hiv_births/'))
#   mat_hiv_births_fn <- unlist(lapply(mat_hiv_births, gsub, pattern = '.qs', replacement = ''))
#   mat_hiv_births_fn <- data.table::data.table(L1 = 1:length(mat_hiv_births_fn), fn = mat_hiv_births_fn)
#   mat_hiv_births <- lapply(paste0(paste0(unc_dir, '/fitted_mat_hiv_births/', mat_hiv_births)), qs::qread)
#   mat_hiv_births <- data.table::data.table(reshape2::melt(mat_hiv_births))
#   mat_hiv_births <- merge(mat_hiv_births, mat_hiv_births_fn, by = 'L1')
#   mat_hiv_births[,year := Var1 + 1969]
#   mat_hiv_births[grep('SA_', fn), run := 'sa']
#  # mat_hiv_births <- merge(mat_hiv_births, sa_map, by = 'fn', all.x = T)
#   mat_hiv_births[grep('no_pmtct', fn), run := 'no_pmtct']
#   mat_hiv_births[grep('binom', fn), run := 'binom']
#   mat_hiv_births[grep('median_mle', fn), run := 'median_mle']
#   mat_hiv_births[grep('median_grid', fn), run := 'median_grid']
#   mat_hiv_births[is.na(run), run := 'standard']
#   mat_hiv_births[run == 'no_pmtct',inc_draw := gsub(mat_hiv_births[run == 'no_pmtct',fn], pattern = 'no_pmtct', replacement = '')]
#   mat_hiv_births[run == 'median_mle',inc_draw := gsub(mat_hiv_births[run == 'median_mle',fn], pattern = 'median_mle_', replacement = '')]
#   mat_hiv_births[run == 'median_grid',inc_draw := gsub(mat_hiv_births[run == 'median_grid',fn], pattern = 'median_grid_', replacement = '')]
#   mat_hiv_births[run == 'binom',inc_draw := gsub(mat_hiv_births[run == 'binom',fn], pattern = 'binom_', replacement = '')]
#   mat_hiv_births[run == 'sa', inc_draw := draw]
#   mat_hiv_births[is.na(inc_draw), inc_draw := fn]
#   mat_hiv_births <- mat_hiv_births[,.(run, inc_draw, laf_scalar = 1, year, value)]
#   qs::qsave(mat_hiv_births, paste0(unc_dir, '/compiled_output/mat_hiv_births.qs'))
#
#   ##fitted_preg_prev
#   fitted_preg_prev <- list.files(paste0(unc_dir, '/fitted_preg_prev/'))
#   fitted_preg_prev_fn <- unlist(lapply(fitted_preg_prev, gsub, pattern = '.qs', replacement = ''))
#   fitted_preg_prev_fn <- data.table::data.table(L1 = 1:length(fitted_preg_prev_fn), fn = fitted_preg_prev_fn)
#   fitted_preg_prev <- lapply(paste0(paste0(unc_dir, '/fitted_preg_prev/', fitted_preg_prev)), qs::qread)
#   fitted_preg_prev <- data.table::data.table(reshape2::melt(fitted_preg_prev))
#   fitted_preg_prev <- merge(fitted_preg_prev, fitted_preg_prev_fn, by = 'L1')
#   fitted_preg_prev[,year := Var1 + 1969]
#   fitted_preg_prev[grep('SA_', fn), run := 'sa']
#  # fitted_preg_prev <- merge(fitted_preg_prev, sa_map, by = 'fn', all.x = T)
#   fitted_preg_prev[grep('no_pmtct', fn), run := 'no_pmtct']
#   fitted_preg_prev[grep('binom', fn), run := 'binom']
#   fitted_preg_prev[grep('median_mle', fn), run := 'median_mle']
#   fitted_preg_prev[grep('median_grid', fn), run := 'median_grid']
#   fitted_preg_prev[is.na(run), run := 'standard']
#   fitted_preg_prev[run == 'no_pmtct',inc_draw := gsub(fitted_preg_prev[run == 'no_pmtct',fn], pattern = 'no_pmtct', replacement = '')]
#   fitted_preg_prev[run == 'binom',inc_draw := gsub(fitted_preg_prev[run == 'binom',fn], pattern = 'binom', replacement = '')]
#   fitted_preg_prev[run == 'median_mle',inc_draw := gsub(fitted_preg_prev[run == 'median_mle',fn], pattern = 'median_mle_', replacement = '')]
#   fitted_preg_prev[run == 'median_grid',inc_draw := gsub(fitted_preg_prev[run == 'median_grid',fn], pattern = 'median_grid_', replacement = '')]
#   fitted_preg_prev[run == 'sa', inc_draw := draw]
#   fitted_preg_prev[is.na(inc_draw), inc_draw := fn]
#   fitted_preg_prev <- fitted_preg_prev[,.(run, inc_draw, laf_scalar = 1, year, value)]
#   qs::qsave(fitted_preg_prev, paste0(unc_dir, '/compiled_output/fitted_preg_prev.qs'))
#
#   ##fitted_pmtct_cov
#   fitted_pmtct_cov <- list.files(paste0(unc_dir, '/fitted_pmtct_cov/'))
#   fitted_pmtct_cov_fn <- unlist(lapply(fitted_pmtct_cov, gsub, pattern = '.qs', replacement = ''))
#   fitted_pmtct_cov_fn <- data.table::data.table(L1 = 1:length(fitted_pmtct_cov_fn), fn = fitted_pmtct_cov_fn)
#   fitted_pmtct_cov <- lapply(paste0(paste0(unc_dir, '/fitted_pmtct_cov/', fitted_pmtct_cov)), qs::qread)
#   fitted_pmtct_cov <- data.table::data.table(reshape2::melt(fitted_pmtct_cov))
#   fitted_pmtct_cov <- merge(fitted_pmtct_cov, fitted_pmtct_cov_fn, by = 'L1')
#   fitted_pmtct_cov[,year := rep(1970:2023, nrow(fitted_pmtct_cov_fn))]
#   #fitted_pmtct_cov[,year := Var1 + 1969]
#   fitted_pmtct_cov[grep('SA_', fn), run := 'sa']
# #  fitted_pmtct_cov <- merge(fitted_pmtct_cov, sa_map, by = 'fn', all.x = T)
#   fitted_pmtct_cov[grep('no_pmtct', fn), run := 'no_pmtct']
#   fitted_pmtct_cov[grep('binom', fn), run := 'binom']
#   fitted_pmtct_cov[grep('median_mle', fn), run := 'median_mle']
#   fitted_pmtct_cov[grep('median_grid', fn), run := 'median_grid']
#   fitted_pmtct_cov[is.na(run), run := 'standard']
#   fitted_pmtct_cov[run == 'no_pmtct',inc_draw := gsub(fitted_pmtct_cov[run == 'no_pmtct',fn], pattern = 'no_pmtct', replacement = '')]
#   fitted_pmtct_cov[run == 'binom',inc_draw := gsub(fitted_pmtct_cov[run == 'binom',fn], pattern = 'binom', replacement = '')]
#   fitted_pmtct_cov[run == 'median_mle',inc_draw := gsub(fitted_pmtct_cov[run == 'median_mle',fn], pattern = 'median_mle_', replacement = '')]
#   fitted_pmtct_cov[run == 'median_grid',inc_draw := gsub(fitted_pmtct_cov[run == 'median_grid',fn], pattern = 'median_grid_', replacement = '')]
#   fitted_pmtct_cov[run == 'sa', inc_draw := draw]
#   fitted_pmtct_cov[is.na(inc_draw), inc_draw := fn]
#   fitted_pmtct_cov <- fitted_pmtct_cov[,.(run, inc_draw, laf_scalar = 1, year, value)]
#   qs::qsave(fitted_pmtct_cov, paste0(unc_dir, '/compiled_output/fitted_pmtct_cov.qs'))
# #
#   ##fitted_paed_incrate
#   fitted_paed_incrate <- list.files(paste0(unc_dir, '/fitted_paed_incrate/'))
#   fitted_paed_incrate_fn <- unlist(lapply(fitted_paed_incrate, gsub, pattern = '.qs', replacement = ''))
#   fitted_paed_incrate_fn <- data.table::data.table(L1 = 1:length(fitted_paed_incrate_fn), fn = fitted_paed_incrate_fn)
#   fitted_paed_incrate <- lapply(paste0(paste0(unc_dir, '/fitted_paed_incrate/', fitted_paed_incrate)), qs::qread)
#   fitted_paed_incrate <- data.table::data.table(reshape2::melt(fitted_paed_incrate))
#   fitted_paed_incrate <- merge(fitted_paed_incrate, fitted_paed_incrate_fn, by = 'L1')
#   fitted_paed_incrate[,year := rep(1970:2023, nrow(fitted_paed_incrate_fn))]
#   fitted_paed_incrate[grep('SA_', fn), run := 'sa']
# #  fitted_paed_incrate <- merge(fitted_paed_incrate, sa_map, by = 'fn', all.x = T)
#   fitted_paed_incrate[grep('no_pmtct', fn), run := 'no_pmtct']
#   fitted_paed_incrate[grep('binom', fn), run := 'binom']
#   fitted_paed_incrate[grep('median_mle', fn), run := 'median_mle']
#   fitted_paed_incrate[grep('median_grid', fn), run := 'median_grid']
#   fitted_paed_incrate[is.na(run), run := 'standard']
#   fitted_paed_incrate[run == 'no_pmtct',inc_draw := gsub(fitted_paed_incrate[run == 'no_pmtct',fn], pattern = 'no_pmtct', replacement = '')]
#   fitted_paed_incrate[run == 'binom',inc_draw := gsub(fitted_paed_incrate[run == 'binom',fn], pattern = 'binom', replacement = '')]
#   fitted_paed_incrate[run == 'median_mle',inc_draw := gsub(fitted_paed_incrate[run == 'median_mle',fn], pattern = 'median_mle_', replacement = '')]
#   fitted_paed_incrate[run == 'median_grid',inc_draw := gsub(fitted_paed_incrate[run == 'median_grid',fn], pattern = 'median_grid_', replacement = '')]
#   fitted_paed_incrate[run == 'sa', inc_draw := draw]
#   fitted_paed_incrate[is.na(inc_draw), inc_draw := fn]
#   fitted_paed_incrate <- fitted_paed_incrate[,.(run, inc_draw, laf_scalar = 1, year, value)]
#   qs::qsave(fitted_paed_incrate, paste0(unc_dir, '/compiled_output/fitted_paed_incrate.qs'))
#
#   ##posterior predictive intervals
#   ppi <- list.files(paste0(unc_dir, '/post_pred_cov/'))
#   ppi_fn <- unlist(lapply(ppi, gsub, pattern = '.qs', replacement = ''))
#   ppi_fn <- data.table::data.table(L1 = 1:length(ppi_fn), fn = ppi_fn)
#   ppi <- lapply(paste0(paste0(unc_dir, '/post_pred_cov/',ppi)), qs::qread)
#   ppi <- data.table::data.table(reshape2::melt(ppi, id.vars = c('year', 'variable', 'covered', 'lower', 'upper', 'med', 'actual')))
#   ppi <- merge(ppi, ppi_fn, by = 'L1')
#   ppi[grep('no_pmtct', fn), run := 'no_pmtct']
#   ppi[grep('binom', fn), run := 'binom']
#   ppi[grep('median_mle', fn), run := 'median_mle']
#   ppi[grep('median_grid', fn), run := 'median_grid']
#   ppi[is.na(run), run := 'standard']
#   ppi[run == 'no_pmtct',inc_draw := gsub(ppi[run == 'no_pmtct',fn], pattern = 'no_pmtct', replacement = '')]
#   ppi[run == 'binom',inc_draw := gsub(ppi[run == 'binom',fn], pattern = 'binom', replacement = '')]
#   ppi[run == 'median_mle',inc_draw := gsub(ppi[run == 'median_mle',fn], pattern = 'median_mle_', replacement = '')]
#   ppi[run == 'median_grid',inc_draw := gsub(ppi[run == 'median_grid',fn], pattern = 'median_grid_', replacement = '')]
#   ppi[run == 'sa', inc_draw := draw]
#   ppi[is.na(inc_draw), inc_draw := fn]
#   ppi <- ppi[,.(run, inc_draw, year, variable, covered, lower, upper, med, actual)]
#   qs::qsave(ppi, paste0(unc_dir, '/compiled_output/ppi.qs'))
}

delete_draw_files <- function(unc_dir){
  draw_dirs <- c(
                 #paste0(unc_dir, '/LAF_fits/'),
                 paste0(unc_dir, '/fitted_mat_hiv_births/'),
                 paste0(unc_dir, '/fitted_preg_prev/'),
                 paste0(unc_dir, '/fitted_pmtct_cov/'),
                 paste0(unc_dir, '/fitted_paed_incrate/'),
                 paste0(unc_dir, '/post_pred_cov/') )
  lapply(draw_dirs, unlink, recursive = T)
}

archive_former_results <- function(unc_dir){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  iso <- eppasm::read_iso3(pjnz)

  date <- Sys.Date()
  archive_dir <- paste0('./spectrum_data/results/', date, '/')
  if(!file.exists(archive_dir)){
    dir.create(paste(archive_dir), recursive = T)
  }
  ##check if there are other archived files currently in that date
  files_exist <- list.files(archive_dir)
  dirs_exist <- list.dirs(archive_dir, recursive = F)

  if(length(files_exist) > 0 & length(dirs_exist) == 0){
    old_archive <- archive_dir
    new_archive <- paste0(archive_dir, '/1/')
    dir.create(new_archive)
  }else if(length(dirs_exist) > 0){
    most_recent <- max(as.integer(files_exist)[!is.na(as.integer(files_exist))])
    old_archive <- paste0(archive_dir, '/', most_recent, '/')
    new_archive <- paste0(archive_dir, '/', most_recent + 1, '/')
    dir.create(new_archive)
  }else if(length(files_exist) == 0){
    old_archive <- './spectrum_data/results/'
    new_archive <- archive_dir
  }
  file.copy(from = paste0(old_archive, iso, '.qs'),
            to = paste0(new_archive, iso, '.qs'))
}

prep_file_summaries <- function(unc_dir){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  iso <- eppasm::read_iso3(pjnz)
  if(iso == 'MWI'){
    bplus_start = 2012
  }
  if(iso == 'UGA'){
    bplus_start = 2013
  }
  if(iso %in% c('TZA', 'ZMB')){
    bplus_start = 2014
  }
  if(iso %in% c('SWZ', 'BEN', 'GHA', 'COD', 'SEN', 'BDI', 'GMB', 'SLE')){
    bplus_start = 2015
  }

  ##############################################################################
  ##Data
  ##############################################################################
  get_ci_ancprev <- function(x){
    k_in = round(as.numeric(x[['pos']]))
    n_in = round(as.numeric(x[['n']]))
    year <- x[['year']]
    lower <- GenBinomApps::clopper.pearson.ci(k = k_in, n = n_in, alpha = 0.05, CI = 'lower')$Lower.limit
    upper <- GenBinomApps::clopper.pearson.ci(k = k_in, n = n_in, alpha = 0.05, CI = 'upper')$Upper.limit
    return(data.table::data.table(year=year, lower = lower,upper= upper))
  }
  ancprev <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  ancprev_ci <- data.table::rbindlist(apply(ancprev, 1, get_ci_ancprev))
  anc_prev <- merge(ancprev, ancprev_ci, by = 'year')
  ancprev <- ancprev[,.(year, val = prev, lower = prev - 1.96 * sd/n, upper = prev + 1.96 * sd/n, met = 'prev')]

  data = rbind(ancprev[,met := 'prev'], fill = T)
  data$met <- factor(data$met, levels = c('prev', 'pvt_cov', 'paed_incrate'))
  test_cov <- data.table::fread(paste0(unc_dir, '/testing_coverage.csv'))
  bplus_start = max(bplus_start, min(test_cov$year))
  test_cov <- test_cov[year >= bplus_start,]

  get_ci_pvt <- function(x){
    k_in = round(as.numeric(x[['tested']]))
    n_in = round(as.numeric(x[['total']]))
    year <- x[['year']]
    survid <- x[['survid']]
    lower <- GenBinomApps::clopper.pearson.ci(k = k_in, n = n_in, alpha = 0.05, CI = 'lower')$Lower.limit
    upper <- GenBinomApps::clopper.pearson.ci(k = k_in, n = n_in, alpha = 0.05, CI = 'upper')$Upper.limit
    return(data.table::data.table(year=year, survid = survid, lower = lower,upper= upper))
  }

  ci <- data.table::rbindlist(apply(test_cov, 1, get_ci_pvt))
  ci$year <- as.integer(ci$year)
  test_cov <- merge(test_cov, ci, by = c('year', 'survid'))
  test_cov <- test_cov[,.(year,
                          survey_type,
                          pred = hiv_testing,
                          pred_lower = lower,
                          pred_upper = upper)]
  data <- merge(data, test_cov[year >= bplus_start,], by = 'year', all.x = T, all.y = T)
  data[is.na(met), met := 'pvt_cov']
  ##############################################################################
  ##Model results
  ##############################################################################
  fitted_preg_prev <- qs::qread(paste0(unc_dir, '/compiled_output/fitted_preg_prev.qs'))
  fitted_preg_prev[is.nan(value), value := 0]
  fitted_preg_prev <- fitted_preg_prev[,.(mean = mean(value),
                                          lower = quantile(value, 0.025),
                                          upper = quantile(value, 0.975),
                                          sd = sd(value)), by = c('year', 'run', 'laf_scalar')]

  fitted_pmtct_cov <- qs::qread(paste0(unc_dir, '/compiled_output/fitted_pmtct_cov.qs'))
  fitted_pmtct_cov[is.nan(value), value := 0]
  fitted_pmtct_cov <- fitted_pmtct_cov[,.(mean = mean(value),
                                          lower = quantile(value, 0.025),
                                          upper = quantile(value, 0.975),
                                          sd = sd(value)), by = c('year', 'run', 'laf_scalar')]

  fitted_paed_incrate <- qs::qread(paste0(unc_dir, '/compiled_output/fitted_paed_incrate.qs'))
  fitted_paed_incrate[is.nan(value), value := 0]
  fitted_paed_incrate <- fitted_paed_incrate[,.(mean = mean(value),
                                                lower = quantile(value, 0.025),
                                                upper = quantile(value, 0.975),
                                                sd = sd(value)), by = c('year', 'run', 'laf_scalar')]
  model <- rbind(fitted_preg_prev[,met := 'prev'],
                 fitted_pmtct_cov[,met := 'pvt_cov'],
                 fitted_paed_incrate[,met := 'paed_incrate'])
  model <- model[,rel_sd := sd / mean]

  labels_col = c('Mean incidence',
                 'LAF by iteration',
                 'Joint LAF by iteration')
  label_map <- c('prev' = 'HIV prevalence among pregnant women',
                 'pvt_cov' = 'PVT coverage',
                 'paed_incrate' = 'HIV incidence rate among 0-2yo')
  label_map <- data.table::data.table(met = names(label_map),
                          met_label = label_map)
  label_map$met_label <- factor(label_map$met_label, levels = c('HIV prevalence among pregnant women',
                                                                'PVT coverage',
                                                                'HIV incidence rate among 0-2yo'))
  data <- merge(data, label_map, by = 'met')
  model <- merge(model, label_map, by = 'met')
  country <- eppasm::read_country(pjnz)
  iso <- eppasm::read_iso3(pjnz)
  data[,loc := country]
  model[,loc := country]

  ppi <- qs::qread( paste0(unc_dir, '/compiled_output/ppi.qs'))
  ppi <- unique(ppi[,.(run, year, inc_draw, variable, covered)])
  ppi <- table(ppi[,.(run, variable, covered)])
  ppi <- data.table::data.table(reshape2::melt(ppi))
  ppi <-  data.table::dcast(ppi, run + variable ~ covered, value.var = 'value')
  rel_sd <- model[year == 2023 & met %in% c('prev', 'pvt_cov'), .(run, met, rel_sd)]
  implaus <- model[met == 'pvt_cov']
  implaus[,mean_over := ifelse(mean > 1, T, F)]
  implaus[,upper_over := ifelse(upper > 1, T, F)]
  implaus <- implaus[,.(year, run, mean_over, upper_over)]
  mean_over <- table(implaus[,.(run, mean_over)])
  upper_over <- table(implaus[,.(run, upper_over)])
  mean_over <- data.table::data.table(reshape2::melt(mean_over))
  upper_over <- data.table::data.table(reshape2::melt(upper_over))
  implaus <- rbind(mean_over[,.(run, var = 'mean', over = mean_over, value)],
                   upper_over[,.(run, var = 'upper', over = upper_over, value)])
  implaus <- data.table::dcast(implaus, run + var ~ over, value.var = 'value')

  output <- list(data = data, model = model, implaus = implaus, rel_sd = rel_sd, ppi = ppi)

  qs::qsave(output, paste0('./spectrum_data/results/', iso, '.qs'))
}

process_results <- function(unc_dir){
  combine_files(unc_dir)
  archive_former_results(unc_dir)
  prep_file_summaries(unc_dir)
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  iso <- eppasm::read_iso3(pjnz)
  ##make sure that everything exists before deleting the draw level files
  needed_files <- c(
    # file.exists(paste0(unc_dir, '/compiled_output/posterior_laf_draws.qs')),
    # file.exists(paste0(unc_dir, '/compiled_output/posterior_laf_estimates.qs')),
    file.exists(paste0(unc_dir, '/compiled_output/mat_hiv_births.qs')),
    file.exists(paste0(unc_dir, '/compiled_output/fitted_preg_prev.qs')),
    file.exists(paste0(unc_dir, '/compiled_output/fitted_pmtct_cov.qs')),
    file.exists(paste0(unc_dir, '/compiled_output/fitted_paed_incrate.qs')),
    file.exists(paste0(unc_dir, '/compiled_output/ppi.qs')),
    file.exists(paste0('./spectrum_data/results/', iso, '.qs')))
  if(all(needed_files)){
    delete_draw_files(unc_dir)
  }
}

