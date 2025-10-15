##Working gold standard
lm.loss <- function(par, dt,  inc, frogger_input, optbplus_start = 2015){
  laf.par <- round(par[1], 5)
  rho.par1 <- exp(par[2])
  rho.par2 <- exp(par[3])
  if(laf.par > 5){
    return(1e6)
  }

  idx <- dt[,year]
  idx <- which(1970:2030 %in% idx)
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)
  proj$laf <- laf.par
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  dt <- data.table::data.table(dt)
  map_anc <- unique(dt[!is.na(n),.(year, n, prev, pos)])
  map_anc[,hiv_births := out$hiv_births[which(1970:2030 %in% unique(map_anc$year))]]
  map_anc[,births := out$births[which(1970:2030 %in% unique(map_anc$year))]]
  map_anc[,fit_prev := hiv_births / births]

  map_ht <- unique(dt[!is.na(total) & year >= optbplus_start ,.(year, n, tested, total)])
  pvt_cov_dt <- data.table::data.table(year = unique(map_ht$year), on_pmtct = colSums(proj$pmtct[,which(1970:2030 %in% map_ht$year),1]))
  hiv_births_dt <- data.table::data.table(year = unique(map_ht$year), hiv_births = out$hiv_births[which(1970:2030 %in% unique(map_ht$year))])
  pvt_dt <- merge(pvt_cov_dt, hiv_births_dt, by = 'year')
  map_ht <- merge(map_ht, pvt_dt, by = 'year')
  map_ht[,pvt_cov := on_pmtct / hiv_births]


  likelihoods_laf <- VGAM::dbetabinom(x = round(map_anc$pos), size = round(map_anc$n),
                                      prob = map_anc[,fit_prev], rho = rho.par1, log = T)

  likelihoods_hivtesting <- VGAM::dbetabinom(x = round(map_ht$tested), size = round(map_ht$total),
                                      prob = map_ht[,pvt_cov], rho = rho.par2, log = T)

  likelihoods <-  likelihoods_laf + likelihoods_hivtesting

  deviance <- -2 * sum(likelihoods)
  if(is.infinite(deviance)){
    deviance <- 1e6
  }
  print(c(par, deviance))
  return(deviance)
 }

##Comparison by draw
lm.loss_no_pmtct <- function(par, dt, mat_prev, inc, frogger_input){
  laf.par <- par[1]
  rho.par <- exp(par[2])
  if(laf.par > 5){
    ##prevent implausible values of LAF
    return(1e6)
  }

  idx <- dt[,year]
  idx <- which(1970:2030 %in% idx)
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)
  proj$laf <- laf.par
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  dt <- data.table::data.table(dt)
  map_anc <- unique(dt[!is.na(n),.(year, n, prev, pos)])
  map_anc[,hiv_births := out$hiv_births[which(1970:2030 %in% unique(map_anc$year))]]
  map_anc[,births := out$births[which(1970:2030 %in% unique(map_anc$year))]]
  map_anc[,fit_prev := hiv_births / births]

  likelihoods_laf <- VGAM::dbetabinom(x = round(map_anc$pos), size = round(map_anc$n),
                                      prob = map_anc[,fit_prev], rho = rho.par, log = T)
  likelihoods <- likelihoods_laf

  deviance <- -2 * sum(likelihoods)
  print(c(par, deviance))
  return(deviance)
}

lm.loss_no_pmtct_test <- function(par, dt, mat_prev, inc, frogger_input){
  laf.par <- par[1]
  rho.par = invlogit(par[2])
  #rho.par = 5e-04
  if(laf.par > 5){
    ##prevent implausible values of LAF
    return(1e6)
  }

  idx <- dt[,year]
  idx <- which(1970:2030 %in% idx)
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)
  proj$laf <- laf.par
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  dt <- data.table::data.table(dt)
  map_anc <- unique(dt[!is.na(n),.(year, n, prev, pos)])
  map_anc[,var_pos := 2 * pi * exp(qnorm(prev^2)) * prev * (1 - prev) * (1/n)]
  map_anc[,hiv_births := out$hiv_births[which(1970:2030 %in% unique(map_anc$year))]]
  map_anc[,births := out$births[which(1970:2030 %in% unique(map_anc$year))]]
  map_anc[,fit_prev := ((hiv_births) / births)]

  #likelihoods_laf <- dnorm(map_anc[,fit_prev], mean = map_anc[,prev], sd = map_anc$var_pos + rho.par, log = T)
  #likelihoods_laf <-dbinom(x = round(map_anc$pos), size = round(map_anc$n), prob = map_anc[,fit_prev], log = T)
  likelihoods_laf <- VGAM::dbetabinom(x = round(map_anc$pos), size = round(map_anc$n),
                                      prob = map_anc[,fit_prev], rho = rho.par, log = T)

  likelihoods <- likelihoods_laf

  deviance <- -2 * sum(likelihoods)
  print(c(par, deviance))
  return(deviance)
}

##SA
lm.loss_SA <- function(par, dt, mat_prev, inc, frogger_input, optbplus_start = 2015){
  laf.par <- round(par[1], 5)
  if(laf.par > 5){
    return(1e6)
  }

  idx <- dt[,year]
  idx <- which(1970:2030 %in% idx)
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$incidinput <- as.array(inc)
  proj$laf <- laf.par
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  map <- dt
  map[,laf := laf.par]
  map[,fit_prev := c(out$hiv_births_test[1,idx] / (out$births[idx] * proj$anc_testing[1]))]
  map[,on_pmtct := colSums(proj$pmtct)[which(1970:2030 %in% 1970:2023),1][idx]]
  map[,hiv_births := out$hiv_births[idx]]
  if(any(map$hiv_births < map$on_pmtct)){
    # return(1e6)
  }

  #likelihoods <- dnorm(map[,prev], mean = map[,fit_prev], sd = sqrt(map[,sd] + err.laf), log = T)
  likelihoods_laf <- dbinom(round(map$pos), round(map$n), map$fit_prev, log = T)
  likelihoods_anc_attend <- dbinom(x = round(map[year >= optbplus_start,on_pmtct]),
                                   size = round(map[year > optbplus_start,hiv_births]),
                                   prob = map[year > optbplus_start,pred], log = T)
  likelihoods <-  likelihoods_laf +  likelihoods_anc_attend

  deviance <- -2 * sum(likelihoods)
  if(is.infinite(deviance)){
    deviance <- 1e6
  }
  print(c(par, deviance))
  return(deviance)
}


##Spectrum LAF fit
lm.loss_as_is <- function(par, dt, inc, frogger_input){
  laf.par <- par[1]

  if(laf.par > 5){
    return(1e6)
  }

  idx <- dt[,year]
  idx <- which(1970:2030 %in% idx)
  demp <- frogger_input$demp
  proj <- frogger_input$proj
  proj$laf <- laf.par
 # proj$incidinput <- as.array(inc)
  out <- frogger::run_model(demp, proj, 1970:2023, NULL, run_child_model = TRUE)

  map <- dt
  map[,laf := laf.par]
  map[,fit_prev := c(out$hiv_births / out$births)[idx]]

  #likelihoods <- dnorm(map[,prev], mean = map[,fit_prev], sd = sqrt(map[,sd] + err.laf), log = T)
  likelihoods_laf <- dbinom(round(map$pos), round(map$n), map$fit_prev, log = T)

  likelihoods <- likelihoods_laf

  deviance <- -2 * sum(likelihoods)
  print(c(laf.par, deviance))

  return(deviance)
}


