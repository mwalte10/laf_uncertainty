fit_laf <- function(unc_dir, draw.x){
  pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz_in) == 0){
    pjnz_in <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz_in) > 1){
    pjnz_in <- pjnz_in[1]
  }
  iso <- eppasm::read_iso3(pjnz_in)

  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  test_cov <- data.table::fread(paste0(unc_dir, '/testing_coverage.csv'))
  dt <- merge(dt, test_cov, by = 'year', all.x = T, all.y = T)

  # births <- data.table::fread(paste0(unc_dir, '/birth_prev_draws.csv'))
  # births <- births[draw == draw.x & year %in% dt$year]
  # dt <- merge(dt, births[,.(year,births)], by = 'year')
  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- inc[Iteration == draw.x,value] / 100
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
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

  bplus_start = max(bplus_start, min(dt$year))

  if(iso %in% c('SEN','UGA','GHA','SLE')){
    start_laf = 1.5
  }else{
    start_laf = 1
  }
  ##rho pars fits seems to be robust to inital conditions (tried -10 and -1 and get ~same results)
 # parameter.fits <- optim(par = c(laf.par = start_laf, rho.par1 = -10, rho.par2 = -10),
 #                          fn = lm.loss, hessian = T,
 #                          dt = dt, inc = inc,
 #                          frogger_input = frogger_input,
 #                          optbplus_start = bplus_start,
 #                         # method = 'Brent', lower = 0, upper = 4,
 #                          control = list(REPORT = 1))
 #
 #
 #  hessian.inv <- solve(parameter.fits$hessian)
 #  posterior_samples <- MASS::mvrnorm(n = 1000, mu = parameter.fits$par, Sigma = hessian.inv)
 #  out <- list(fit = parameter.fits$par, posterior = data.table::data.table(post = posterior_samples, draw = 1:1000))
 #  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
 #    dir.create(paste0(unc_dir, '/LAF_fits/'))
 #  }
 # qs::qsave(out, paste0(unc_dir, '/LAF_fits/', draw.x, '.qs'))

 # parameter.fits <- optim(par = c(laf.par = start_laf, rho.par = -10),
 #                         fn = lm.loss_no_pmtct, hessian = T,
 #                         dt = dt, inc = inc,
 #                         frogger_input = frogger_input,
 #                         # method = 'Brent', lower = 0, upper = 4,
 #                         mat_prev = mat_prev, control = list(REPORT = 1))

 # tested <- round(rnorm(4, mean = 500000, sd = 0.1 * 5e5))
 # pos <- VGAM::rbetabinom(n = 4, size = tested, prob = 0.05, rho = exp(-8))
 # dt <- data.table::data.table(n = tested, prev = prob, pos = pos)
 # dt[,year:= 2020:2023]
 # dt[,prev := pos / n]
 parameter.fits <- optim(par = c(laf.par = 1, rho.par = -10),
                         fn = lm.loss_no_pmtct_test, hessian = T,
                         dt = dt, inc = inc,
                         frogger_input = frogger_input,
                        # method = "L-BFGS-B",
                        # method = 'Brent', lower = 0, upper = 4,
                        control = list(REPORT = 1))

  parameter.fits
  hessian.inv <- solve(parameter.fits$hessian)
  sd <- sqrt(diag(hessian.inv))
  hessian.inv / (sd %o% sd)
  posterior_samples <- MASS::mvrnorm(n = 1000, mu = parameter.fits$par, Sigma = hessian.inv)
  posterior_samples[,1] %>% quantile(c(0.025,0.5,0.975))
  posterior_samples[,2] %>% quantile(c(0.025,0.5,0.975))
  posterior_samples[,1] %>% sd() / median( posterior_samples[,1])
  posterior_samples <- data.table(posterior_samples)

  contour_mle <- ggplot(posterior_samples, aes(x = laf.par, y = rho.par)) +
        stat_density_2d(aes(fill = ..level..), geom = "polygon", color = "white", alpha = 0.8) +
        scale_fill_viridis_c() + labs(x = 'LAF', y = 'Rho (logit-scale)') + xlim(1,1.2) +
    ylim(c(-12,-8)) +
    theme(legend.position = 'bottom')

  png(filename = paste0(paste0(unc_dir, '/bayes_plots/contour_mle.png')), width = 5, height = 5, res = 900, units = 'in')
  print(contour_mle)
  dev.off()


  temp <- copy(posterior_samples)
  temp[,draw := 1:1000]
  setnames(temp, c('laf.par', 'rho.par'), c('LAF', 'Rho'))
  temp <- melt(temp, id.vars = 'draw')
  blank_dt <- data.table(variable = c('LAF', 'LAF', 'Rho', 'Rho'), value = c(0.9, 1.25, -12,-8), y = 0.2)
  uni_dist <- ggplot() + geom_histogram(data = temp, aes(value)) + facet_wrap(~variable, scales = 'free') +
    theme_bw() + geom_point(data = blank_dt, aes(value, y), col = NA)
  png(filename = paste0(paste0(unc_dir, '/bayes_plots/uni_dist_mle.png')), width = 7, height = 5, res = 900, units = 'in')
  print(uni_dist)
  dev.off()

  func <- function(x){
    laf = as.numeric(x[['laf.par']])
    # err = as.numeric(x[['rho.par']])
    proj$laf <- laf
    out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)
    prev <- out$hiv_births / out$births

    out_dt <- data.table::data.table(year = 1970:2023)

    out_dt[,prev := prev]
    print(x[['i']])
    return(out_dt)
  }

  posterior_samples <- data.table::data.table(posterior_samples)
  posterior_samples[,i := 1:nrow(posterior_samples)]
  # posterior_samples <- posterior_samples[1:500,]
  ests = apply(posterior_samples, 1, func)

  ests <- data.table::rbindlist(ests)
  ests <- ests[year > 1999]
  ests <- ests[,.(med = quantile(prev, 0.5),
                  low = quantile(prev, 0.025),
                  high = quantile(prev, 0.975)), by = 'year']


surv <- fread("C:/Users/mwalters/OneDrive - Imperial College London/Papers/Paediatric uncertainty/uncertainty_prep/surveys/phia/phia_hivprev_resid.csv")
surv <- surv[country == 'Malawi' & urban == 'total']
ggplot() + geom_point(data = dt, aes(year, prev, size = n)) +
    geom_point(data = data.table::data.table(year = 2000, prev = 0, n = 0), aes(year, prev, size = n), col = NA) +
    geom_line(data = ests, aes(year, med)) +
    geom_errorbar(data = surv, aes(year, ymin = lower, ymax = upper), width  = 0) +
  #  scale_size(breaks = seq(1e5,5e5, by = 1e5)) +
    geom_ribbon(data = ests, aes(year, ymin  = low, ymax = high), alpha = 0.2)



  out <- list(fit = parameter.fits$par, posterior = data.table::data.table(post = posterior_samples, draw = 1:1000))
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/no_pmtct', draw.x, '.qs'))


}

get_preg_prev <- function(dt, laf.par, demp, proj){
  idx <- dt[,year]
  idx <- which(1970:2030 %in% idx)
  proj$laf <- laf.par
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  out_val <- data.table::data.table(year = 1970:2023,
                        hiv_births = out$hiv_births,
                        births = out$births,
                        fit_prev = out$hiv_births / out$births)
  dt <- merge(dt, out_val, by = 'year', all.y = T)
  dt[,laf := laf.par]
 # print(which(laf.par == laf_grid) / length(laf_grid))
  return(dt)
}

get_ll <- function(rho, lfrog_ests){
  ll_vec <- c()
  for(i in 1:length(lfrog_ests)){
    dt <- lfrog_ests[[i]]
    dt <- dt[!is.na(n)]
    likelihoods_laf <-  sum(VGAM::dbetabinom(x = round(dt$pos), size = round(dt$n),
                                             prob = dt[,fit_prev], rho = invlogit(rho), log = T))
    ll_vec[i] <- likelihoods_laf
  }
  print(which(rho == rho_grid) / length(rho_grid))
  return(ll_vec)
}

dlogitnorm <- function(x, mean = 0, sd = 1, log = FALSE) {
  if (any(x <= 0 | x >= 1)) {
    return(ifelse(log, -Inf, 0))  # Density is 0 outside (0,1)
  }
  log_density <- dnorm(qlogis(x), mean, sd, log = TRUE) - log(x) - log(1 - x)
  if (log) return(log_density)
  return(exp(log_density))
}

invlogit <- function(x){
  return(exp(x)/(1+exp(x)))
}

fit_laf.grid_approach <- function(unc_dir, draw.x){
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

  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- inc[Iteration == draw.x,value] / 100
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)

  ################################################################################
  ##Grid setup
  ################################################################################
  laf <- get_laf(pjnz = pjnz_in)
  laf_min = laf * 0.5
  laf_max = laf * 1.5
  laf_grid <- seq(laf_min, laf_max, length.out = 200)  # Grid for theta1
  lengths = length(laf_grid)
  first <- seq(1e-5, 1e-3, by = 5e-5)
  second <- seq(1e-3,3e-1, by = 5e-3)
  third <- c(seq(3e-1, 0.9999, by = 5e-2), 0.9999)
  rho_template <- unique(logit(c(first, second, third)))
  rho_max <- max(rho_template)
  rho_min <- min(rho_template)
  rho_grid <- rho_template
  grid <- list(laf = laf_grid,
               rho = rho_grid)
  combos <- data.table::data.table(expand.grid(grid))
  combos <- data.table::dcast(combos, laf ~ rho, value.var = 'rho')

  ################################################################################
  ##Prior
  ################################################################################
 # laf_d <- dgamma(laf_grid, shape = 2, rate = 1)
  laf_d = dunif(laf_grid, laf_min, laf_max)
  rho_d <- dunif(rho_grid,rho_min,rho_max)
  prior <- outer(laf_d, rho_d)
  prior <- reshape2::melt(prior)
  prior <- merge(prior, data.table::data.table(Var1 = 1:lengths, laf = laf_grid), by = 'Var1')
  prior <- merge(prior, data.table::data.table(Var2 = 1:lengths, rho = rho_grid), by = 'Var2')
  prior <- data.table::data.table(prior)
  prior <- prior[,.(laf, rho, prior = value)]

  mode <- prior[which.max(prior),.(laf = paste0(laf_min , ' to ', laf_max), rho = paste0(rho_min , ' to ', rho_max), val = 'prior_mode')]

  if(!dir.exists(paste0(unc_dir, '/bayes_plots/'))){
    dir.create(paste0(unc_dir, '/bayes_plots/'))
  }
  if(draw.x == 1){
    total = nrow(prior)
    prior[,combo_id := 1:total]
    ids <- sample(prior$combo_id, size = 1000, replace = TRUE, prob = prior$prior)
    prior_sample <- data.table::rbindlist(lapply(ids, FUN = function(x) prior[combo_id == x,]))
    prior_sample <- prior_sample[,.(LAF = laf,
                                    `Overdispersion: ANC data` = rho)]
    prior_plot <- GGally::ggpairs(prior_sample, title = "Pairwise Prior Distributions")

    # prior_plot <- ggplot2::ggplot() + ggplot2::geom_tile(data = prior, ggplot2::aes(laf, (rho), fill = prior), show.legend = F) +
    #   ggplot2::labs(x = 'LAF', y = 'Rho', title = 'Prior')
    png(filename = paste0(paste0(unc_dir, '/bayes_plots/prior.png')), width = 3, height = 3, res = 900, units = 'in')
    print(prior_plot)
    dev.off()
  }
  ################################################################################
  ##Likelihood
  ################################################################################
  out <- lapply(laf_grid, get_preg_prev, dt = dt, proj = proj, demp = demp)
  new <- lapply(unique(grid$rho), get_ll, lfrog_ests = out)
  new <- data.table::data.table(reshape2::melt(new))

  new[,laf := rep(laf_grid, length(grid$rho))]
  new <- merge(new, data.table::data.table(L1 = 1:length(rho_grid), rho = rho_grid))
  likelihood <- new[,.(laf, rho, likelihood = value)]

  mle <- likelihood[which.max(likelihood),.(laf, rho, val = 'likelihood_mle')]

  if(draw.x == 1){
    # likelihood_plot <- ggplot2::ggplot(likelihood, ggplot2::aes(x = laf, y = (as.numeric(rho)))) +
    #   ggplot2::geom_tile(ggplot2::aes(fill = exp(likelihood)), show.legend = F) +
    #   ggplot2::labs(x = 'LAF', y = 'Rho', title = 'Likelihood') + #ggplot2::xlim(c(0.2,2)) + ggplot2::ylim((c(1e-5,1e-3)))
    #
    likelihood[,combo_id := 1:nrow(new)]
    ids <- sample(likelihood$combo_id, size = 1000, replace = TRUE, prob = exp(likelihood$likelihood))
    likelihood_sample <- data.table::rbindlist(lapply(ids, FUN = function(x) likelihood[combo_id == x,]))
    likelihood_sample <- likelihood_sample[,.(LAF = laf,
                                              `Overdispersion: ANC data` = rho)]
    likelihood_plot <- GGally::ggpairs(likelihood_sample, title = "Pairwise Likelihood Distributions")

    png(filename = paste0(paste0(unc_dir, '/bayes_plots/likelihood.png')), width = 3, height = 3, res = 900, units = 'in')
    print(likelihood_plot)
    dev.off()
  }


  ################################################################################
  ##Posterior
  ################################################################################
  posterior <- merge(prior[,.(laf = as.character(laf), rho = as.character(rho), prior)],
                     likelihood[,.(laf= as.character(laf), rho = as.character(rho), likelihood)], by = c('laf', 'rho'), allow.cartesian = T)
  posterior[,post := prior * exp(likelihood)]
  ##sampling from the likelihood rather than the posterior
  # posterior <- copy(likelihood)
  # posterior <- posterior[,.(rho, laf, post = exp(likelihood))]
  # posterior <- posterior[,.(rho = as.numeric(rho), laf = as.numeric(laf), post)]
  map <- posterior[which.max(post),.(laf, rho, val = 'post_map')]

  ##normalize posterior
  posterior[,post_norm := post /sum(post)]
  posterior[,combo_id := 1:nrow(posterior)]
  if(draw.x == 1){
    # post_plot <-   ggplot2::ggplot(posterior, ggplot2::aes(x = as.numeric(laf), y = (as.numeric(rho)))) +
    #   ggplot2::geom_tile(ggplot2::aes(fill = post_norm), show.legend = F) +
    #   ggplot2::labs(x = 'LAF', y = 'Rho', title = 'Posterior')# + ggplot2::xlim(c(0.2,2)) + ggplot2::ylim((c(1e-5,1e-3)))
    # png(filename = paste0(paste0(unc_dir, '/bayes_plots/post.png')), width = 3, height = 3, res = 900, units = 'in')
    # print(post_plot)
    # dev.off()
  }

  ids <- sample(posterior$combo_id, size = 1000, replace = TRUE, prob = posterior$post_norm)
  post_sample <- data.table::rbindlist(lapply(ids, FUN = function(x) posterior[combo_id == x,]))
 # mshapiro.test(t(as.matrix(post_sample[,c(1,2)])))  # Multivariate normality test
  post_sample <- post_sample[,.(post.laf.par = as.numeric(laf), post.rho.par = as.numeric(rho), draw = 1:1000)]
  draws <- post_sample[,.(laf = paste0(median(post.laf.par), ' (', quantile(post.laf.par, 0.025), ' - ', quantile(post.laf.par, 0.975), ')'),
                          rho = paste0(median(post.rho.par), ' (', quantile(post.rho.par, 0.025), ' - ', quantile(post.rho.par, 0.975), ')'),
                          val = 'post_samples')]
  summary <- rbind(mode, mle, map, draws)

  if(draw.x == 1){
  contour <- ggplot2::ggplot(post_sample, ggplot2::aes(x = post.laf.par, y = post.rho.par)) +
    ggplot2::stat_density_2d(ggplot2::aes(fill = ..level..), geom = "polygon", color = "white", alpha = 0.8) +
    ggplot2::scale_fill_viridis_c() + ggplot2::labs(x = 'LAF', y = 'Rho (logit-scale)') +
    ggplot2::xlim(min(post_sample$post.laf.par) * 0.95,max(post_sample$post.laf.par) * 1.05) +
    ggplot2::ylim(min(post_sample$post.rho.par) * 1.05,max(post_sample$post.rho.par) * 0.95) +
    ggplot2::theme(legend.position = 'bottom')
  png(filename = paste0(paste0(unc_dir, '/bayes_plots/contour_post.png')), width = 5, height = 5, res = 900, units = 'in')
  print(contour)
  dev.off()

  post_sample <- post_sample[,.(LAF = post.laf.par,
                                `Overdispersion: ANC data` = post.rho.par)]
  post_plot <- GGally::ggpairs(post_sample, title = "Pairwise Posterior Distributions")

  png(filename = paste0(paste0(unc_dir, '/bayes_plots/post.png')), width = 5, height = 5, res = 900, units = 'in')
  print( post_plot )
  dev.off()
  }

  ##modes
  med <- c(laf = posterior[which.max(post_norm),laf],
           rho = posterior[which.max(post_norm),rho])
  out <- list(fit = med, posterior = post_sample)
  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/no_pmtct', draw.x, '.qs'))

  if(draw.x == 1){
    qs::qsave(summary, paste0(unc_dir, '/bayes_plots/summary.qs'))
  }
}

fit_laf_median_mle <- function(unc_dir){
  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  inc <- data.table::fread(paste0(unc_dir, '/incidence_median.csv'))
  inc <- inc$value / 100
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  frogger_input$proj$incidinput <- inc

  parameter.fits <- optim(par = c(laf.par = 1), fn = lm.loss_as_is, hessian = T,
                          dt = dt, inc = inc,
                          frogger_input = frogger_input,
                          method = 'Brent', lower = 0, upper = 4,
                          control = list(REPORT = 1))

  hessian.inv <- solve(parameter.fits$hessian)
  posterior_samples <- MASS::mvrnorm(n = 1000, mu = parameter.fits$par, Sigma = hessian.inv)
  out <- list(fit = parameter.fits$par, posterior = data.table::data.table(post = posterior_samples, draw = 1:1000))
  if(!dir.exists(paste0(unc_dir, '/LAF_fits/'))){
    dir.create(paste0(unc_dir, '/LAF_fits/'))
  }
  qs::qsave(out, paste0(unc_dir, '/LAF_fits/median_mle.qs'))

}

rbetabinom <- function(x){
  size_in <- as.numeric(x[['n']])
  prob_in <- as.numeric(x[['prob']])
  rho_in <- as.numeric(x[['rho']])

  pos <- VGAM::rbetabinom(n = 1,
                          size = round(size_in),
                          prob = prob_in,
                          rho = invlogit(rho_in))
  results <- data.table::data.table(year = x[['year']],
                        val = pos,
                        actual = x[['pos']])
  return(results)
}

rbinom_byyear <- function(x){
  size_in <- as.numeric(x[['n']])
  prob_in <- as.numeric(x[['prob']])

  pos <- rbinom(n = 1,
                size = round(size_in),
                prob = prob_in)
  results <- data.table::data.table(year = x[['year']],
                        val = pos,
                        actual = x[['pos']])
  return(results)
}

posterior_pred_interval <- function(unc_dir, draw.x, sub, bplus_start){
  dt <- data.table::fread(paste0(unc_dir, '/ancrt_and_birth_draws.csv'))
  dt <- unique(dt)
  test_cov <- data.table::fread(paste0(unc_dir, '/testing_coverage.csv'))
  dt <- merge(dt, test_cov, by = 'year', all.x = T, all.y = T)

  birth_prev <- qs::qread(paste0(unc_dir, '/fitted_preg_prev/', sub, draw.x, '.qs'))
  pmtct_cov <- qs::qread(paste0(unc_dir, '/fitted_pmtct_cov/', sub, draw.x, '.qs'))
  pars <- qs::qread(paste0(unc_dir, '/final_laf/', sub, draw.x, '.qs'))



  if(any(names(pars) == 'rho.anc')){
    anc_idx <- which(1970:2024 %in% dt[!is.na(n),year])
    anc_dt <- unique(dt[!is.na(n),.(year,pos, n)])
    anc_dt[,prob := birth_prev[anc_idx]]
    anc_dt[,rho := pars[['rho.anc']]]
    preds_anc <- data.table::rbindlist(apply(anc_dt, 1, rbetabinom))
    preds_anc[,variable := 'anc']
  }else{
    preds_anc <- NULL
  }

  if(any(names(pars) == 'rho.optb')){
    dt <- dt[year >= bplus_start,]
    pvt_idx <- which(1970:2024 %in% dt[!is.na(tested),year])
    idx_map <- data.table::data.table(idx = pvt_idx, year = unique(dt[!is.na(tested),year]))
    pvt_dt <- dt[!is.na(tested),.(year, pos = tested, n = notest + tested)]
    pvt_dt <- merge(pvt_dt, idx_map, by = 'year')
    pvt_dt[,prob := pmtct_cov[pvt_dt$idx]]
    pvt_dt[,rho := pars[['rho.optb']]]
    preds_pvt <- data.table::rbindlist(apply(pvt_dt, 1, rbetabinom))
    preds_pvt[,variable := 'pvt']
  }else{
    preds_pvt <- NULL
  }

  if(is.null(preds_anc) & is.null(preds_pvt)){
    anc_idx <- which(1970:2024 %in% dt[!is.na(n),year])
    anc_dt <- unique(dt[!is.na(n),.(year,pos, n)])
    anc_dt[,prob := birth_prev[anc_idx]]
    preds_anc <- data.table::rbindlist(apply(anc_dt, 1, rbinom_byyear))
    preds_anc[,variable := 'anc']
  }

  coverage <- rbind(preds_anc,
                    preds_pvt)

  return(coverage)

}

get_new_birth_draws <- function(unc_dir, draw.x){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[2]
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
  ##Not fitting to PMTCT
  ##############################################################################
  sub <- 'no_pmtct'
  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- as.array(inc[Iteration == draw.x,value] / 100)
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- inc
  fits <- qs::qread(paste0(unc_dir, '/LAF_fits/', sub , draw.x, '.qs'))
  index <- sample(nrow(fits$posterior), 1)
  if(any(colnames(fits$posterior) == 'post.V1')){
    laf.par <- fits$posterior$post.V1[index]
  }else{
   laf.par <- fits$posterior$post.laf.par[index]
   rho.anc.par <- fits$posterior$post.rho.anc.par[index]
  #  laf.par <- fits$posterior$post.laf.par
  }
  proj$laf <- laf.par

  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  hiv_births <- out$hiv_births
  birth_prev <- hiv_births / out$births
  pmtct_cov <- colSums(proj$pmtct[,1:54,1]) / hiv_births
  #paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / apply(out$p_total_pop[1:3,,], 3, sum)
  paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / (colSums(out$mat_infections) + hiv_births)


  qs::qsave(hiv_births, paste0(unc_dir, '/fitted_mat_hiv_births/', sub, draw.x, '.qs'))
  qs::qsave(birth_prev, paste0(unc_dir, '/fitted_preg_prev/', sub, draw.x, '.qs'))
  qs::qsave(pmtct_cov, paste0(unc_dir, '/fitted_pmtct_cov/', sub, draw.x, '.qs'))
  qs::qsave(paed_incrate, paste0(unc_dir, '/fitted_paed_incrate/', sub, draw.x, '.qs'))
  qs::qsave(c(laf = laf.par, rho.anc = rho.anc.par), paste0(unc_dir, '/final_laf/', sub, draw.x, '.qs'))
  ppi <-  posterior_pred_interval(unc_dir = unc_dir, draw.x = draw.x , sub = sub, bplus_start = bplus_start)
  qs::qsave(ppi, paste0(unc_dir, '/post_pred_cov/',sub,draw.x,'.qs'))
  ##############################################################################
  ##fitting to pmtct new grid approach
  ##############################################################################
  sub <- ''
  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- as.array(inc[Iteration == draw.x,value] / 100)
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- inc
  fits <- qs::qread(paste0(unc_dir, '/LAF_fits/', sub , draw.x, '.qs'))
  index <- sample(nrow(fits$posterior), 1)
  if(any(colnames(fits$posterior) == 'post.V1')){
    laf.par <- fits$posterior$post.V1[index]
  }else{
    laf.par <- fits$posterior$post.laf.par[index]
    rho.anc.par <- fits$posterior$post.rho.anc.par[index]
    rho.optb.par <- fits$posterior$post.rho.optb.par[index]
  }
  proj$laf <- laf.par

  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  hiv_births <- out$hiv_births
  birth_prev <- hiv_births / out$births
  pmtct_cov <- colSums(proj$pmtct[,1:54,1]) / hiv_births
  #paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / apply(out$p_total_pop[1:3,,], 3, sum)
  paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / (colSums(out$mat_infections) + hiv_births)

  qs::qsave(hiv_births, paste0(unc_dir, '/fitted_mat_hiv_births/', sub, draw.x, '.qs'))
  qs::qsave(birth_prev, paste0(unc_dir, '/fitted_preg_prev/', sub, draw.x, '.qs'))
  qs::qsave(pmtct_cov, paste0(unc_dir, '/fitted_pmtct_cov/', sub, draw.x, '.qs'))
  qs::qsave(paed_incrate, paste0(unc_dir, '/fitted_paed_incrate/', sub, draw.x, '.qs'))
  qs::qsave(c(laf = laf.par,
              rho.anc = rho.anc.par,
              rho.optb = rho.optb.par), paste0(unc_dir, '/final_laf/', sub, draw.x, '.qs'))
  ppi <-  posterior_pred_interval(unc_dir = unc_dir, draw.x = draw.x , sub = sub,  bplus_start = bplus_start)
  qs::qsave(ppi, paste0(unc_dir, '/post_pred_cov/',sub,draw.x,'.qs'))
  ##############################################################################
  ##fitting to pmtct new grid approach
  ##############################################################################
  sub <- 'binom'
  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- as.array(inc[Iteration == draw.x,value] / 100)
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- inc
  fits <- qs::qread(paste0(unc_dir, '/LAF_fits/', sub , draw.x, '.qs'))
  index <- sample(nrow(fits$posterior), 1)
  if(any(colnames(fits$posterior) == 'post.V1')){
    laf.par <- fits$posterior$post.V1[index]
  }else{
    laf.par <- fits$posterior$post.laf.par[index]
  }
  proj$laf <- laf.par

  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  hiv_births <- out$hiv_births
  birth_prev <- hiv_births / out$births
  pmtct_cov <- colSums(proj$pmtct[,1:54,1]) / hiv_births
  #paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / apply(out$p_total_pop[1:3,,], 3, sum)
  paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / (colSums(out$mat_infections) + hiv_births)

  qs::qsave(hiv_births, paste0(unc_dir, '/fitted_mat_hiv_births/', sub, draw.x, '.qs'))
  qs::qsave(birth_prev, paste0(unc_dir, '/fitted_preg_prev/', sub, draw.x, '.qs'))
  qs::qsave(pmtct_cov, paste0(unc_dir, '/fitted_pmtct_cov/', sub, draw.x, '.qs'))
  qs::qsave(paed_incrate, paste0(unc_dir, '/fitted_paed_incrate/', sub, draw.x, '.qs'))
  qs::qsave(c(laf = laf.par), paste0(unc_dir, '/final_laf/', sub, draw.x, '.qs'))
  ppi <-  posterior_pred_interval(unc_dir = unc_dir, draw.x = draw.x , sub = sub,  bplus_start = bplus_start)
  qs::qsave(ppi, paste0(unc_dir, '/post_pred_cov/',sub,draw.x,'.qs'))
}

get_new_birth_draws_median <- function(unc_dir, draw.x){
  pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.PJNZ')]
  if(length(pjnz) == 0){
    pjnz <- list.files(unc_dir, full.names = T)[grepl(list.files(unc_dir), pattern = '.pjnz')]
  }
  if(length(pjnz) > 1){
    pjnz <- pjnz[2]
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

  inc <- data.table::fread(paste0(unc_dir, '/incidence_draws.csv'))
  inc <- as.array(inc[Iteration == draw.x,value] / 100)
  frogger_input <- qs::qread(paste0(unc_dir, '/frogger_input.qs'))
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)

  fits <- qs::qread(paste0(unc_dir, '/LAF_fits/median_mle.qs'))
  proj$laf <- fits$fit

  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  hiv_births <- out$hiv_births
  birth_prev <- hiv_births / out$births
  pmtct_cov <- colSums(proj$pmtct[,1:54,1]) / hiv_births
  #paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / apply(out$p_total_pop[1:3,,], 3, sum)
  paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / (colSums(out$mat_infections) + hiv_births)

  sub = 'median_mle_'
  qs::qsave(hiv_births, paste0(unc_dir, '/fitted_mat_hiv_births/median_mle_', draw.x, '.qs'))
  qs::qsave(birth_prev, paste0(unc_dir, '/fitted_preg_prev/median_mle_', draw.x, '.qs'))
  qs::qsave(pmtct_cov, paste0(unc_dir, '/fitted_pmtct_cov/median_mle_', draw.x, '.qs'))
  qs::qsave(paed_incrate, paste0(unc_dir, '/fitted_paed_incrate/median_mle_',  draw.x, '.qs'))
  qs::qsave(c(laf = fits$fit), paste0(unc_dir, '/final_laf/', 'median_mle_', draw.x, '.qs'))
  ppi <-  posterior_pred_interval(unc_dir = unc_dir, draw.x = draw.x , sub = 'median_mle_',  bplus_start = bplus_start)
  qs::qsave(ppi, paste0(unc_dir, '/post_pred_cov/',sub,draw.x,'.qs'))

  fits <- qs::qread(paste0(unc_dir, '/LAF_fits/median_grid.qs'))
  proj$laf <- fits$fit

  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  hiv_births <- out$hiv_births
  birth_prev <- hiv_births / out$births
  pmtct_cov <- colSums(proj$pmtct[,1:54,1]) / hiv_births
  #paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / apply(out$p_total_pop[1:3,,], 3, sum)
  paed_incrate <- apply(out$p_infections[1:3,,], 3, sum) / (colSums(out$mat_infections) + hiv_births)

  sub = 'median_grid_'
  qs::qsave(hiv_births, paste0(unc_dir, '/fitted_mat_hiv_births/median_grid_', draw.x, '.qs'))
  qs::qsave(birth_prev, paste0(unc_dir, '/fitted_preg_prev/median_grid_', draw.x, '.qs'))
  qs::qsave(pmtct_cov, paste0(unc_dir, '/fitted_pmtct_cov/median_grid_', draw.x, '.qs'))
  qs::qsave(paed_incrate, paste0(unc_dir, '/fitted_paed_incrate/median_grid_',  draw.x, '.qs'))
  qs::qsave(c(laf = fits$fit), paste0(unc_dir, '/final_laf/', 'median_grid_', draw.x, '.qs'))
  ppi <-  posterior_pred_interval(unc_dir = unc_dir, draw.x = draw.x , sub = 'median_grid_',  bplus_start = bplus_start)
  qs::qsave(ppi, paste0(unc_dir, '/post_pred_cov/',sub,draw.x,'.qs'))
}

run_fitting <- function(unc_dir, draw.x){
  #fit_laf(unc_dir, draw.x)
  #fit_laf.grid_approach_all(unc_dir, draw.x)
  if(!dir.exists(paste0(unc_dir, '/fitted_mat_hiv_births/'))){
    dir.create(paste0(unc_dir, '/fitted_mat_hiv_births/'))
  }
  if(!dir.exists(paste0(unc_dir, '/fitted_preg_prev/'))){
    dir.create(paste0(unc_dir, '/fitted_preg_prev/'))
  }
  if(!dir.exists(paste0(unc_dir, '/fitted_pmtct_cov/'))){
    dir.create(paste0(unc_dir, '/fitted_pmtct_cov/'))
  }
  if(!dir.exists(paste0(unc_dir, '/fitted_paed_incrate/'))){
    dir.create(paste0(unc_dir, '/fitted_paed_incrate/'))
  }
  if(!dir.exists(paste0(unc_dir, '/final_laf/'))){
    dir.create(paste0(unc_dir, '/final_laf/'))
  }
  if(!dir.exists(paste0(unc_dir, '/post_pred_cov/'))){
    dir.create(paste0(unc_dir, '/post_pred_cov/'))
  }
 # get_new_birth_draws(unc_dir, draw.x)
  get_new_birth_draws_median(unc_dir, draw.x)
}



