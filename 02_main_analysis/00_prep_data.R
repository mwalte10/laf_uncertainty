dpsub <- function(dp.x, tag, rows, cols, tagcol=1) {
  dp.x[which(dp.x[,tagcol]==tag)+rows, cols]
}

reshape_draws <- function(x){
  colnames(x) <- as.character(x[2,])
  x <- x[-(1:2),]
  x <- data.table::melt(x, id.vars = c('Iteration', 'Sex'))
  return(x)
}

get_pjnz <- function(unc_dir){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  return(pjnz)
}

get_incidence_draws <- function(unc_dir = './spectrum_data/BWA/'){
  sheet_names <- readxl::excel_sheets(paste0(unc_dir, '/uncertainty_file.XLSX'))
  sheet_name <- sheet_names[agrep(pattern = 'Incidence (15-49) (Percent)', x = sheet_names)]
  sheet_name <- sheet_name[grep('15-49)', sheet_name)]
  inc <- data.table::data.table(readxl::read_xlsx(paste0(unc_dir, '/uncertainty_file.XLSX'), sheet = sheet_name))
  inc <- reshape_draws(inc)
  inc <- inc[Sex == 'Male+Female']
  inc <- inc[variable %in% 1970:2024]
  write.csv(inc, paste0(unc_dir, '/incidence_draws.csv'))

  median <- inc[,.(value = mean(value)), by = c('Sex', 'variable')]
  write.csv(median, paste0(unc_dir, '/incidence_median.csv'))
}

get_incidence_draws_spu <- function(unc_dir  = './spectrum_data/MWI/'){
  pjnz <- get_pjnz(unc_dir)
  spu <- specio::read_spu(pjnz)
  inc <- spu$incid
  inc <- data.table::data.table(inc)
  inc[,id := 1:nrow(inc)]
  inc <- reshape2::melt(inc, id.vars = 'id')
  inc <- data.table::data.table(inc)
  ##this looks like it is 15-49 incidence
  ##It also looks like the variance is much less (rel SD 2000, 0.031) than the variance
  ##that comes out of the uncertainty analysis (rel SD 2000, 0.0618)
  inc <- inc[,.(year = id + 1969, draw = gsub(pattern = 'V', replacement = '', variable), value)]
}

get_hiv_births_as_is <- function(unc_dir = './spectrum_data/BWA/'){
  sheet_names <- readxl::excel_sheets(paste0(unc_dir, '/uncertainty_file.XLSX'))
  sheet_name <- sheet_names[agrep(pattern = "Mothers needing PMTCT", x = sheet_names)]
  hiv_births <- data.table::data.table(readxl::read_xlsx(paste0(unc_dir, '/uncertainty_file.XLSX'), sheet = sheet_name))
  hiv_births <- reshape_draws(hiv_births)

  write.csv(hiv_births, 'Y:/uncertainty_decomp/from_other_analysis/births_to_wlhiv_as_is.csv')
  write.csv(hiv_births, paste0(unc_dir, '/births_to_wlhiv_as_is.csv'))
}

get_hiv_birth_prev_as_is <- function(unc_dir = './spectrum_data/BWA/'){
  unc_file <- paste0(unc_dir, '/uncertainty_file.XLSX')
  sheet_names <- readxl::excel_sheets(paste0(unc_dir, '/uncertainty_file.XLSX'))
  need_pmtct <- sheet_names[agrep(pattern = "Mothers needing PMTCT", x = sheet_names)]
  births <- sheet_names[agrep(pattern = "Total Births", x = sheet_names)]

  hiv_births <- data.table::data.table(readxl::read_xlsx(unc_file, sheet = need_pmtct))
  births <- data.table::data.table(readxl::read_xlsx(unc_file, sheet = births ))
  hiv_births <- reshape_draws(hiv_births)
  births <- reshape_draws(births)

  birth_prev <- merge(hiv_births[,.(Iteration, variable, value)],
                      births[Sex == 'Male+Female',.(Iteration, variable, value)], by = c('Iteration', 'variable'))
  birth_prev <- birth_prev[,.(draw = Iteration, year = as.integer(as.character(variable)), prev_est = value.x / value.y, births = value.y)]
  write.csv(birth_prev, paste0(unc_dir, '/birth_prev_draws.csv'), row.names = F)

  birth_prev <- birth_prev[,.(prev_est = mean(prev_est), births = mean(births)), by = c('year')]
  write.csv(birth_prev, paste0(unc_dir, '/birth_prev_median.csv'), row.names = F)

}

get_anc_data <- function(unc_dir = './spectrum_data/BWA/'){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }

  dp <- eppasm::read_dp(pjnz)
  dpsub <- function(dp.x, tag, rows, cols, tagcol=1) {
    dp.x[which(dp.x[,tagcol]==tag)+rows, cols]
  }

  yr_start <- as.integer(dpsub(dp.x = dp, "<FirstYear MV2>",2,4))
  yr_end <- as.integer(dpsub(dp.x = dp, "<FinalYear MV2>",2,4))
  proj.years <- yr_start:yr_end
  timedat.idx <- 4+1:length(proj.years)-1

  frr_fit_data <- data.table::data.table(dpsub(dp.x = dp, "<FRRFitInput MV>", 2:3, timedat.idx))
  colnames(frr_fit_data) <- as.character(proj.years)
  frr_fit_data[,id := c('n', 'prev')]
  frr_fit_data <- data.table::melt(frr_fit_data, id.vars = 'id')
  data.table::setnames(frr_fit_data, 'variable', 'year')
  frr_fit_data <- data.table::dcast(frr_fit_data, year ~ id, value.var = 'value')
  frr_fit_data <- frr_fit_data[,.(year = as.integer(as.character(year)), n = as.numeric(n), prev = as.numeric(prev))]
  frr_fit_data <- frr_fit_data[(n + prev) > 0]

  write.csv(frr_fit_data, paste0(unc_dir, '/ancrt_data.csv'),row.names = F)
}


bind_birth_data_to_anc <- function(unc_dir = './spectrum_data/BWA/'){
  ancsitedat <- data.table::fread(paste0(unc_dir, '/ancrt_data.csv'))
  ancsitedat <- unique(ancsitedat)
  ancsitedat[,pos := prev * n]
  ancsitedat[,sd := sqrt(n*prev*(1-prev))]

  write.csv(ancsitedat, paste0(unc_dir, '/ancrt_and_birth_draws.csv'), row.names = F)
}

trt_cov_ratio <- function(unc_dir = './spectrum_data/BWA/'){

  ancsitedat <- data.table::fread(paste0(unc_dir, '/ancrt_data.csv'))
  ancsitedat <- unique(ancsitedat)
  ancsitedat[,pos := prev * n]
  ancsitedat[,sd := sqrt(n*prev*(1-prev))]

  write.csv(ancsitedat, paste0(unc_dir, '/ancrt_and_birth_draws.csv'), row.names = F)
}

prepare_frogger_data <- function(unc_dir){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  demp <- frogger::prepare_leapfrog_demp(pjnz)
  proj <- frogger::prepare_leapfrog_projp(pjnz)
  proj <- prepare_hc_leapfrog_projp(pjnz, proj)
  proj$paed_art_elig_age <- as.integer(proj$paed_art_elig_age)
  proj$laf = proj$frr_scalar
  proj$mat_prev_input <- rep(FALSE, 61)

  qs::qsave(list(demp = demp, proj = proj), paste0(unc_dir, './frogger_input.qs'))

}

get_anc_attendance <- function(unc_dir){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  anc_attend <-  data.table::fread('./anc_attendance_modelled_draws.csv')
  colnames(anc_attend)
  country <- eppasm::read_country(pjnz)
  if(eppasm::read_country(pjnz) == 'Swaziland'){
    country <- 'Eswatini'
  }
  if(eppasm::read_country(pjnz) == "United Republic of Tanzania"){
    country <- 'Tanzania'
  }
  write.csv(anc_attend[draw %in% 1:500 & Country == country], paste0(unc_dir, '/anc_attend.csv'),row.names = F)
}

get_testing_coverage <- function(unc_dir = './spectrum_data/BWA/'){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[1]
  }
  hiv_test <- data.table::fread(paste0('./spectrum_data/hiv_testing_survey_data.csv'))
  hiv_test[,total := tested + notest]
  hiv_test <- hiv_test[Country == eppasm::read_country(pjnz)]

  write.csv(hiv_test, paste0(unc_dir, '/testing_coverage.csv'), row.names = F)
}



format_uncertainty_data <- function(unc_dir = './spectrum_data/BWA/', pjnz){
  get_incidence_draws(unc_dir = unc_dir)
  get_hiv_births_as_is(unc_dir = unc_dir)
  get_hiv_birth_prev_as_is(unc_dir = unc_dir)
  get_anc_data(unc_dir = unc_dir)
  bind_birth_data_to_anc(unc_dir = unc_dir)
  get_anc_attendance(unc_dir = unc_dir)
  get_testing_coverage(unc_dir = unc_dir)
  prepare_frogger_data(unc_dir = unc_dir)
}
