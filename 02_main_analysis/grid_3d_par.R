like_anc <- function(dt, rho_anc){
  likelihoods_laf <-  sum(VGAM::dbetabinom(x = round(dt[!is.na(pos),pos]), size = round(dt[!is.na(n),n]),
                                           prob = dt[!is.na(pos),fit_prev], rho = invlogit(rho_anc), log = T))
  likelihood <- likelihoods_laf
  if(is.nan(likelihood)){
    likelihood <- -1e6
  }
  return(likelihood)
}

get_ll_anc <- function(rho_anc, dt){
  ll_vec <- as.vector(unlist(lapply(dt, like_anc, rho_anc)))
  print(which(rho_anc == rho_anc_grid) / 1000)
  return(ll_vec)
}

like_anc_binom <- function(dt){
  likelihoods_laf <-  sum(dbinom(x = round(dt[!is.na(pos),pos]), size = round(dt[!is.na(n),n]),
                                           prob = dt[!is.na(pos),fit_prev], log = T))
  likelihood <- likelihoods_laf
  if(is.nan(likelihood)){
    likelihood <- -1e6
  }
  return(likelihood)
}

get_ll_anc_binom <- function(dt){
  ll_vec <- like_anc_binom(dt)
   print(which(rho_anc == rho_anc_grid) / 1000)
  return(ll_vec)
}

like_optb <- function(dt, rho_optb, optbplus_start){
  likelihoods_testing <-  sum(VGAM::dbetabinom(x = round(dt[!is.na(tested) & year > optbplus_start,tested]),
                                               size = round(dt[!is.na(tested) & year > optbplus_start,tested] +
                                                              dt[!is.na(tested) & year > optbplus_start,notest]),
                                               prob = dt[!is.na(tested) & year > optbplus_start,pmtct_cov], rho = invlogit(rho_optb), log = T))
  likelihood <-  likelihoods_testing
  if(is.nan(likelihood)){
    likelihood <- -1e6
  }
  return(likelihood)
}

get_ll_optb <- function(rho_optb, dt, optbplus_start){
  ll_vec <- as.vector(unlist(lapply(dt, like_optb, rho_optb, optbplus_start)))
  print(which(rho_optb == rho_optb_grid) / 1000)
  return(ll_vec)
}

get_preg_prev.optb <- function(data, laf.par, demp, proj, laf_grid){
  idx <- data[,year]
  idx <- which(1970:2030 %in% idx)
  proj$laf <- laf.par
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  out_val <- data.table::data.table(year = 1970:2023,
                                    hiv_births = out$hiv_births,
                                    births = out$births,
                                    fit_prev = out$hiv_births / out$births,
                                    pmtct_cov = colSums(proj$pmtct[,1:length(1970:2023),1]) / out$hiv_births)
  data <- merge(data, out_val, by = 'year', all.y = T)
  data[,laf := laf.par]
  print(which(laf.par == laf_grid) / length(laf_grid))
  return(data)
}

format_likelihoods <- function(list_in, rho_grid, laf_grid, rho_name = 'rho_anc'){
  x <- data.table::data.table(reshape2::melt(list_in))
  x[, laf := rep(laf_grid, length(rho_grid))]
  x[, rho := rep(rho_grid, each = length(laf_grid)) ]
  data.table::setnames(x, 'rho', rho_name)
  x[,L1 := NULL]
  return(x)
}

logit <- function(x){
  return(log(x / (1-x)))
}

get_laf <- function(pjnz){
  laf <- SpectrumUtils::dp.inputs.hiv.frr.location(eppasm::read_dp(pjnz))
  return(laf)
}

get_sample <- function(dt, prob_col){
  length = nrow(dt)
  dt[,combo_id := 1:length]
  ##Normalize the sampling weights to create a probability
  dt[[prob_col]] <- dt[[prob_col]] / sum(dt[[prob_col]])
  ids <- sample(dt$combo_id, size = 1000, replace = TRUE, prob = dt[[prob_col]])
  dt_sample <- data.table::rbindlist(lapply(ids, FUN = function(x) dt[combo_id == x,]))
  return(dt_sample)
}

fit_laf.median_grid <- function(unc_dir){
  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  inc <- data.table::fread(paste0(unc_dir, '/incidence_median.csv'))
  inc <- inc$value / 100
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- inc
  pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz_in) == 0){
    pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz_in) > 1){
    pjnz_in <- pjnz_in[1]
  }
  laf <- get_laf(pjnz = pjnz_in)
  laf_min = 0.5 * laf
  laf_max =  1.5 * laf
  laf_grid <- seq(laf_min, laf_max, length.out = 300)  # Grid for theta1
  combos <- data.table::data.table(laf = laf_grid)
  prior <- data.table::copy(combos)
  prior[,laf_d := dunif(laf, laf_min, laf_max)]

  out <- lapply(laf_grid, get_preg_prev.optb, data = dt,
                proj = proj, demp = demp, laf_grid = laf_grid)
  like_anc_val_binom <- lapply(out, get_ll_anc_binom)

  likelihood <- data.table::data.table(laf = laf_grid,
                           likelihood_binom = unlist(like_anc_val_binom))
 # a <- Rmpfr::mpfr(exp(-100), precBits=64)
  #likelihood[,factor := likelihood_binom / -100]
  #like <- a^likelihood$factor
  like <- likelihood$likelihood_binom - max(likelihood$likelihood_binom)
  posterior <- merge(unique(prior[,.(laf,
                                     laf_d)]),
                     data.table::data.table(laf = laf_grid,
                                like = exp(like)),
                     by = c('laf'))
  posterior[,post := laf_d * like]
  map <- posterior[which.max(post),.(laf, val = 'post_map')]

  length = nrow(posterior)
  posterior[,combo_id := 1:length]
  posterior[,post := as.numeric(post)]
  post_sample <- get_sample(posterior, prob_col = 'post')
  post_sample <- post_sample[,.(post.laf.par = laf,
                                draw = 1:1000)]
  summary_draws <- post_sample[,.(laf = paste0(median(post.laf.par), ' (', quantile(post.laf.par, 0.025), ' - ', quantile(post.laf.par, 0.975), ')'),
                                  val = 'post_samples')]
  med <- c(laf = posterior[which.max(post),laf])
  out <- list(fit = med, posterior = post_sample)

  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/median_grid.qs'))
}

fit_laf.median_grid_betabinom <- function(unc_dir){
  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  inc <- data.table::fread(paste0(unc_dir, '/incidence_median.csv'))
  inc <- inc$value / 100
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- inc
  pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz_in) == 0){
    pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz_in) > 1){
    pjnz_in <- pjnz_in[1]
  }
  laf <- get_laf(pjnz = pjnz_in)
  laf_min = 0.5 * laf
  laf_max =  1.5 * laf
  laf_grid <- seq(laf_min, laf_max, length.out = 300)  # Grid for theta1
  rho_template <- seq(-12,12,length.out = 300)
  rho_max <- max(rho_template)
  rho_min <- min(rho_template)
  rho_anc_grid <- rho_template
  combos <- data.table::data.table(expand.grid(list(laf = laf_grid, rho_anc = rho_anc_grid)))
  prior <- data.table::copy(combos)
  prior[,laf_d := dunif(laf, laf_min, laf_max)]
  prior[,rho_d := dunif(laf, rho_min, rho_max)]
  prior <- prior[,.(laf, rho_anc, prior = laf_d * rho_d)]

  out <- lapply(laf_grid, get_preg_prev.optb, data = dt,
                proj = proj, demp = demp, laf_grid = laf_grid)
  like_anc_val <- lapply(rho_anc_grid, get_ll_anc, dt = out)
  like_anc_val <- format_likelihoods(list_in = like_anc_val,
                                     rho_grid = rho_anc_grid,
                                     laf_grid = laf_grid,
                                     rho_name = 'rho_anc')

  posterior <- merge(unique(prior[,.(laf, rho_anc,
                                     prior)]),
                     like_anc_val[,.(laf, rho_anc, like = exp(value))],
                     by = c('laf', 'rho_anc'))
  posterior[,post := prior * like]
  map <- posterior[which.max(post),.(laf, rho_anc, val = 'post_map')]

  length = nrow(posterior)
  posterior[,combo_id := 1:length]
  posterior[,post := as.numeric(post)]
  post_sample <- get_sample(posterior, prob_col = 'post')
  post_sample <- post_sample[,.(post.laf.par = laf,
                                post.anc.par = rho_anc,
                                draw = 1:1000)]
  summary_draws <- post_sample[,.(laf = paste0(median(post.laf.par), ' (', quantile(post.laf.par, 0.025), ' - ', quantile(post.laf.par, 0.975), ')'),
                                  rho_anc = paste0(median(post.anc.par), ' (', quantile(post.anc.par, 0.025), ' - ', quantile(post.anc.par, 0.975), ')'),
                                  val = 'post_samples')]
  med <- c(laf = posterior[which.max(post),.(laf)],
           rho_anc = posterior[which.max(post),.(rho_anc)])
  out <- list(fit = med, posterior = post_sample)

  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/median_grid_betabinom.qs'))
}


fit_laf.grid_approach_all <- function(unc_dir, draw.x){
  ################################################################################
  ##Leapfrog setup
  ################################################################################
  pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz_in) == 0){
    pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz_in) > 1){
    pjnz_in <- pjnz_in[1]
  }
  iso <- eppasm::read_iso3(pjnz_in)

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

  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  test_cov <- data.table::fread(paste0(unc_dir, '/testing_coverage.csv'))
  dt <- merge(dt, test_cov, by = 'year', all.x = T, all.y = T)
  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- inc[Iteration == draw.x,value] / 100
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)
  bplus_start = max(bplus_start, min(dt$year))

  ################################################################################
  ##Grid setup
  ################################################################################
  laf <- get_laf(pjnz = pjnz_in)
  laf_min = 0.5 * laf
  laf_max =  1.5 * laf
  laf_grid <- seq(laf_min, laf_max, length.out = 300)  # Grid for theta1
  lengths = length(laf_grid)
  rho_template <- seq(-12,12,length.out = 300)
  rho_max <- max(rho_template)
  rho_min <- min(rho_template)
  rho_anc_grid <- rho_template
  rho_optb_grid <- rho_template
  grid <- list(laf = laf_grid,
               rho_anc = rho_anc_grid,
               rho_optb_grid = rho_optb_grid)
  combos <- data.table::data.table(expand.grid(grid))
  colnames(combos) <- c('laf', 'rho.anc', 'rho.optb')
  combos[,id := 1:nrow(combos)]
  ################################################################################
  ##Prior
  ################################################################################
  prior <- data.table::copy(combos)
  #prior[,laf_d := dgamma(laf, shape = 2, rate = 1)]
  prior[,laf_d := dunif(laf, laf_min, laf_max)]
  prior[,rho_d.anc := dunif(rho.anc, rho_min, rho_max)]
  prior[,rho_d.optb := dunif(rho.optb, rho_min, rho_max)]
  prior[,prior_anc := laf_d * rho_d.anc]
  prior[,prior := laf_d * rho_d.anc * rho_d.optb]

  ##median is a way to reflect the uniform prior
  mode_anc <- prior[which.max(prior_anc),.(laf = paste0(laf_min , ' to ', laf_max),
                                   rho.anc = paste0(rho_min, ' to ', rho_max), val = 'prior_mode')]
  mode <- prior[which.max(prior),.(laf = paste0(laf_min , ' to ', laf_max),
                                   rho.anc = paste0(rho_min, ' to ', rho_max),
                                   rho.optb = paste0(rho_min , ' to ', rho_max), val = 'prior_mode')]

  if(!dir.exists(paste0(unc_dir, '/bayes_plots/'))){
    dir.create(paste0(unc_dir, '/bayes_plots/'))
  }
  if(draw.x == 1){
    prior_sample <- get_sample(dt = prior, prob_col = 'prior')
    prior_sample <- prior_sample[,.(LAF = laf,
                                    `Overdispersion: ANC data` = rho.anc,
                                    `Oversdispersion: Option B+` = rho.optb)]
    prior_plot <- GGally::ggpairs(prior_sample, title = "Pairwise Prior Distributions")

    png(filename = paste0(paste0(unc_dir, '/bayes_plots/optb_prior.png')), width = 7, height = 7, res = 900, units = 'in')
    print(prior_plot)
    dev.off()


    prior_anc_sample <- get_sample(dt = unique(prior[,.(laf, rho.anc, prior_anc)]), prob_col = 'prior_anc')
    prior_anc_sample <- prior_anc_sample[,.(LAF = laf,
                                    `Overdispersion: ANC data` = rho.anc)]
    prior_anc_plot <- GGally::ggpairs(prior_anc_sample, title = "Pairwise Prior Distributions")

    png(filename = paste0(paste0(unc_dir, '/bayes_plots/prior.png')), width = 7, height = 7, res = 900, units = 'in')
    print(prior_anc_plot)
    dev.off()
  }
  ################################################################################
  ##Likelihood
  ################################################################################
  ##Run all LAF iterations
  out <- lapply(laf_grid, get_preg_prev.optb, data = dt,
                proj = proj, demp = demp, laf_grid = laf_grid)
  rho_combos <- unique(combos[,.(rho.anc, rho.optb)])
  like_anc_val <- lapply(rho_anc_grid, get_ll_anc, dt = out)
  like_optb_val <- lapply(rho_optb_grid, get_ll_optb, dt = out,
                          optbplus_start = bplus_start)
  like_anc_val_binom <- lapply(out, get_ll_anc_binom)

  like_anc_val <- format_likelihoods(list_in = like_anc_val,
                                     rho_grid = rho_anc_grid,
                                     laf_grid = laf_grid,
                                     rho_name = 'rho.anc')
  like_optb_val <- format_likelihoods(list_in = like_optb_val,
                                     rho_grid = rho_optb_grid,
                                     laf_grid = laf_grid,
                                     rho_name = 'rho.optb')
  rho_combos <-  merge(rho_combos, like_anc_val, by = 'rho.anc', allow.cartesian = T)
  rho_combos <-  merge(rho_combos, like_optb_val,  by = c('rho.optb', 'laf'), allow.cartesian = T)
  rho_combos[,likelihood_anc := value.x]
  rho_combos[,likelihood := value.x + value.y]
  likelihood <- rho_combos[,.(laf, rho.anc, rho.optb,
                              likelihood_anc = exp(likelihood_anc),
                              likelihood = exp(likelihood))]
  laf_binom <- data.table::data.table(laf = laf_grid, likelihood_binom = (unlist(like_anc_val_binom)))
  likelihood <- merge(likelihood, laf_binom, by = 'laf')


  mle <- likelihood[which.max(likelihood),.(laf, rho.anc, rho.optb, val = 'likelihood_mle')]

  if(draw.x == 1){
    likelihood_sample <- get_sample(dt = unique(likelihood[,.(laf, rho.anc, rho.optb, likelihood)]), prob_col = 'likelihood')
    likelihood_sample <- likelihood_sample[,.(LAF = laf,
                                              `Overdispersion: ANC data` = rho.anc,
                                              `Oversdispersion: Option B+` = rho.optb)]
    likelihood_plot <- GGally::ggpairs(likelihood_sample,
                                       title = "Pairwise Likelihood Distributions") + theme_bw()
    png(filename = paste0(paste0(unc_dir, '/bayes_plots/optb_likelihood.png')), width = 7, height = 7, res = 900, units = 'in')
    print(likelihood_plot)
    dev.off()


    likelihood_anc_sample <- get_sample(dt = unique(likelihood[,.(laf, rho.anc, likelihood_anc)]), prob_col = 'likelihood_anc')
    likelihood_anc_sample <- likelihood_anc_sample[,.(LAF = laf,
                                              `Overdispersion: ANC data` = rho.anc)]
    likelihood_anc_plot <- GGally::ggpairs(likelihood_anc_sample, title = "Pairwise Likelihood Distributions")
    png(filename = paste0(paste0(unc_dir, '/bayes_plots/likelihood.png')), width = 7, height = 7, res = 900, units = 'in')
    print(likelihood_anc_plot)
    dev.off()

    if(unc_dir == './spectrum_data/BDI/'){
      dt <- unique(likelihood[,.(laf, rho.anc, likelihood_anc = likelihood_anc)])


      contour <- ggplot2::ggplot(likelihood_anc_sample, ggplot2::aes(x = LAF, y = `Overdispersion: ANC data`)) +
        ggplot2::stat_density_2d(ggplot2::aes(fill = ..level..), geom = "polygon", color = "white", alpha = 0.8) +
        ggplot2::scale_fill_viridis_c() + ggplot2::labs(x = 'LAF', y = 'Overdispersion: ANC (logit-scale)') +
        ggplot2::xlim(laf_min,laf_max) +
        ggplot2::ylim(-9.5,-3) +
        ggplot2::theme_bw() +
        ggplot2::theme(legend.position = 'none')
      contour

      dt2 <- likelihood_anc_sample
      dt2[,id := 1:nrow(dt2)]
      dt2 <- data.table::data.table(reshape2::melt(dt2, id.vars = 'id'))
      dt2
      blank_dt = data.table::data.table(variable = rep(c('LAF', 'Overdispersion: ANC data'), each = 2),
                                        x = c(laf_min, laf_max, -9.5, -3), y= 0)
      hist = ggplot2::ggplot() + ggplot2::geom_density(data = dt2, ggplot2::aes(x = value)) +
        ggplot2::facet_wrap(~variable, scales = 'free') +
        ggplot2::theme_bw() + ggplot2::labs(x = ' ', y = NULL) +
        ggplot2::geom_point(data = blank_dt, ggplot2::aes(x = x, y = y), col = NA)




    }
  }


  ################################################################################
  ##Posterior, Option B+
  ################################################################################
  posterior <- merge(prior[,.(laf,
                              rho.anc,
                              rho.optb, prior)],
                     likelihood[,.(laf,
                                   rho.anc,
                                   rho.optb,
                                   likelihood)],
                     by = c('laf', 'rho.anc', 'rho.optb'))
  posterior[,post := prior * likelihood]
  map <- posterior[which.max(post),.(laf, rho.anc, rho.optb, val = 'post_map')]
  post_sample <- get_sample(posterior, prob_col = 'post')
  post_sample <- post_sample[,.(post.laf.par = laf,
                                post.rho.anc.par = rho.anc,
                                post.rho.optb.par = rho.optb,
                                draw = 1:1000)]
  summary_draws <- post_sample[,.(laf = paste0(median(post.laf.par), ' (', quantile(post.laf.par, 0.025), ' - ', quantile(post.laf.par, 0.975), ')'),
                          rho.anc = paste0(median(post.rho.anc.par), ' (', quantile(post.rho.anc.par, 0.025), ' - ', quantile(post.rho.anc.par, 0.975), ')'),
                          rho.optb = paste0(median(post.rho.optb.par), ' (', quantile(post.rho.optb.par, 0.025), ' - ', quantile(post.rho.optb.par, 0.975), ')'),
                          val = 'post_samples')]
  med <- c(laf = posterior[which.max(post),laf],
           rho.anc = posterior[which.max(post),rho.anc],
           rho.optb = posterior[which.max(post),rho.optb])
  out <- list(fit = med, posterior = post_sample)
  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/', draw.x, '.qs'))

  summary <- rbind(mode, mle, map, summary_draws)
  if(draw.x == 1){
    qs::qsave(summary, paste0(unc_dir, '/bayes_plots/optb_summary.qs'))

    post_sample <- post_sample[,.(LAF = post.laf.par,
                                  `Overdispersion: ANC data` = post.rho.anc.par,
                                  `Oversdispersion: Option B+` = post.rho.optb.par)]
    post_plot <- GGally::ggpairs(post_sample, title = "Pairwise Posterior Distributions")

    png(filename = paste0(paste0(unc_dir, '/bayes_plots/optb_post.png')), width = 7, height = 7, res = 900, units = 'in')
    print( post_plot )
    dev.off()
  }

  ################################################################################
  ##Posterior, just ANC
  ################################################################################
  posterior <- merge(unique(prior[,.(laf,
                              rho.anc, prior_anc)]),
                     unique(likelihood[,.(laf,
                                   rho.anc,
                                   likelihood_anc)]),
                     by = c('laf', 'rho.anc'))
  posterior[,post := prior_anc * likelihood_anc]
  map <- posterior[which.max(post),.(laf, rho.anc, val = 'post_map')]
  post_sample <- get_sample(posterior, prob_col = 'post')
  post_sample <- post_sample[,.(post.laf.par = laf,
                                post.rho.anc.par = rho.anc,
                                draw = 1:1000)]
  summary_draws <- post_sample[,.(laf = paste0(median(post.laf.par), ' (', quantile(post.laf.par, 0.025), ' - ', quantile(post.laf.par, 0.975), ')'),
                                  rho.anc = paste0(median(post.rho.anc.par), ' (', quantile(post.rho.anc.par, 0.025), ' - ', quantile(post.rho.anc.par, 0.975), ')'),
                                  val = 'post_samples')]
  med <- c(laf = posterior[which.max(post),laf],
           rho.anc = posterior[which.max(post),rho.anc])
  out <- list(fit = med, posterior = post_sample)
  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  sub = 'no_pmtct'
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/', sub, draw.x, '.qs'))

  if(draw.x == 1){
    post_sample <- post_sample[,.(LAF = post.laf.par,
                                  `Overdispersion: ANC data` = post.rho.anc.par)]
    post_plot <- GGally::ggpairs(post_sample, title = "Pairwise Posterior Distributions")

    png(filename = paste0(paste0(unc_dir, '/bayes_plots/post.png')), width = 7, height = 7, res = 900, units = 'in')
    print( post_plot )
    dev.off()
  }

  ################################################################################
  ##Posterior, just ANC binomial
  ################################################################################
 # a <- Rmpfr::mpfr(exp(-100), precBits=64)
  likelihood <- unique(likelihood[,.(laf, likelihood_binom)])
  like <- likelihood$likelihood_binom - max(likelihood$likelihood_binom)
  #likelihood[,factor := likelihood_binom / -100]
  #like <- a^likelihood$factor
  posterior <- merge(unique(prior[,.(laf,
                                     laf_d)]),
                     data.table::data.table(laf = laf_grid,
                                            like = exp(like)),
                     by = c('laf'))
  posterior[,post := laf_d * like]
  map <- posterior[which.max(post),.(laf, val = 'post_map')]
  posterior[,post := as.numeric(post)]

  post_sample <- get_sample(posterior, prob_col = 'post')
  post_sample <- post_sample[,.(post.laf.par = laf,
                                draw = 1:1000)]
  summary_draws <- post_sample[,.(laf = paste0(median(post.laf.par), ' (', quantile(post.laf.par, 0.025), ' - ', quantile(post.laf.par, 0.975), ')'),
                                  val = 'post_samples')]
  med <- c(laf = posterior[which.max(post),laf])
  out <- list(fit = med, posterior = post_sample)
  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  sub = 'binom'
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/', sub, draw.x, '.qs'))

  if(draw.x == 1){
    post_sample <- post_sample[,.(LAF = post.laf.par)]
    post_plot <- GGally::ggpairs(post_sample, title = "Pairwise Posterior Distributions")

    png(filename = paste0(paste0(unc_dir, '/bayes_plots/post.png')), width = 7, height = 7, res = 900, units = 'in')
    print( post_plot )
    dev.off()
  }
}
