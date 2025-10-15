library(ggplot2)
library(gridExtra)
library(cowplot)
library(data.table)
library(tidyverse)
output_dir <- './figures and tables/'

text_size = 10

data=  data.table::fread(paste0('Y:/fit_laf/fit_laf/spectrum_data/SLE/', '/ancrt_and_birth_draws.csv'))
runs <- qs::qread(paste0('Y:/fit_laf/fit_laf/spectrum_data/SLE/', '/compiled_output/fitted_preg_prev.qs'))

runs_spec <- runs[run == 'median_grid']
runs_spec[,median := median(value), by = c('year')]

runs_stan<- runs[run == 'standard']
runs_stan[,median := median(value), by = c('year')]

p1 <- ggplot(data = runs_spec[year > 1999 & inc_draw < 300]) +
  geom_line(data = unique(runs_spec[year %in% 2000:2023,.(year, median)]), aes(year, median/1.33)) +
  ylim(0, 0.033) + theme_bw(base_size = text_size) + labs(x = NULL, y = 'HIV prevalence\namong pregnant women',
                                                          title = 'Default parameters') +
  geom_point(data = data, aes(year, prev), size = 2)

p2 <- ggplot(data = runs_spec[year > 1999 & inc_draw < 300]) +
  geom_line(data = unique(runs_spec[year %in% 2000:2023,.(year, median)]), aes(year, median)) +
  ylim(0, 0.033) + theme_bw(base_size = text_size) + labs(x = NULL, y = 'HIV prevalence\namong pregnant women',
                                                          title = 'Fit to routine testing') +
  geom_point(data = data, aes(year, prev), size = 2)


p3 <- ggplot(data = runs_spec[year > 1999 & inc_draw < 300]) + geom_line(aes(year, value, group = inc_draw), col = 'grey') +
  geom_line(data = unique(runs_spec[year %in% 2000:2023,.(year, median)]), aes(year, median)) +
  ylim(0, 0.033) + theme_bw(base_size = text_size) + labs(x = NULL, y = 'HIV prevalence\namong pregnant women',
                                                          title = 'Monte Carlo simulations',
                                                          subtitle = 'Uncertainty from adult model parameters (current Spectrum-AIM\nimplementation)') +
  geom_point(data = data, aes(year, prev), size = 2)


p4 <- ggplot(data = runs_stan[year > 1999 & inc_draw < 300]) + geom_line(aes(year, value, group = inc_draw), col = 'grey') +
  geom_line(data = unique(runs_stan[year %in% 2000:2023,.(year, median)]), aes(year, median)) +
  ylim(0, 0.033) + theme_bw(base_size = text_size) + labs(x = NULL, y = 'HIV prevalence\namong pregnant women',
                                                          title = 'Monte Carlo simulations',
                                                          subtitle = 'Posterior uncertainty of HIV prevalence data',
                                                          size = 'Number of pregnant women tested during antenatal care') +
  geom_point(data = data, aes(year, prev), size = 2)


gg <- ggpubr::ggarrange(p1,p2,p3,p4, nrow = 4, labels = c('A', 'B', 'C', 'D'))

png(paste0(output_dir,'/example.png'),
    height = 15, width = 6, units = 'in', res = 900)
gg
dev.off()


result_dir <- 'Y:/fit_laf/fit_laf/'

args <- c('BDI', 'MWI', 'SLE')
loc_map <- data.table(iso = args, loc = c('Burundi', 'Malawi', 'Sierra Leone'))

read_pp <- function(file){
  x <- qs::qread(file)
  name = strsplit(file, split = '/')
  name <- unlist(name)[length(unlist(name))]
  name <- gsub(name, pattern = '.qs', replacement = '')
  x[,draw_run := name]
  print(name)
  return(x)
}

ppi <- data.table::data.table()
for(loc in args){
  files <- list.files(paste0(result_dir, '/spectrum_data/',loc, '/post_pred_cov/'), full.names = T)
  dt <- lapply(files, read_pp)
  dt <- data.table::rbindlist(dt)
  dt[grepl('no_pmtct', draw_run),run := 'no_pmtct']
  dt[grepl('binom', draw_run),run := 'binom']
  dt[is.na(run), run := 'full']
  dt[,lower := quantile(val, 0.025), by = c('year', 'variable', 'run')]
  dt[,upper := quantile(val, 0.975), by = c('year', 'variable', 'run')]
  dt <- unique(dt[,.(year, actual, variable, run, lower, upper)])
  dt[,covered := ifelse(actual > lower & actual < upper, 1, 0)]
  dt[, total_covered := sum(covered), by = c('run', 'variable')]
  dt[,total := 1]
  dt[, total:= sum(total), by = c('run', 'variable')]
  dt <- unique(dt[,.(iso = loc, variable, run, total_covered, total)])
  ppi <- rbind(ppi,dt)
}
ppi[,perc_cov := total_covered / total]
ppi <- ppi[,.(iso, variable ,run = ifelse(is.na(run), 'full',run), perc_cov)]


data <- data.table::data.table()
model <- data.table::data.table()
implaus <- data.table::data.table()
rel_sd <- data.table::data.table()
parm_ests <- data.table::data.table()
for(iso in args){
  output <- qs::qread(paste0(result_dir, '/spectrum_data/results/', iso, '.qs'))
  parm_ests_loc <- qs::qread(paste0(result_dir, '/spectrum_data/',iso, '/compiled_output/posterior_laf_estimates.qs'))
  data_loc <- data.table::data.table(output$data)
  model_loc <- data.table::data.table(output$model)
  implaus_loc <-  data.table::data.table(output$implaus)
  iso_in = iso
  implaus_loc[,iso := iso_in]
  rel_sd_loc <- data.table::data.table(output$rel_sd)
  rel_sd_loc[,iso := iso_in]
  ppi_loc <- data.table::data.table(output$ppi)
  ppi_loc[,iso := iso_in]
  parm_ests_loc[,iso := iso_in]

  data <- rbind(data, data_loc, fill = T)
  model <- rbind(model, model_loc)
  implaus <- rbind(implaus, implaus_loc)
  rel_sd <- rbind(rel_sd, rel_sd_loc)
  parm_ests <- rbind(parm_ests, parm_ests_loc)
}

pvt_cov <- data[,.(met = 'pvt_cov', year, survey_type,
                   val = pred, lower = pred_lower, upper = pred_upper,
                   met_label = 'PVT coverage', loc)]
data <- rbind(data[,.(met, year, survey_type = 'ANC-RT',
                      val, lower, upper,
                      met_label, loc)],
              pvt_cov)
data <- data[!is.na(val)]
data[survey_type %in% c('DHS', 'PHIA'), survey_type := paste0('Data: Household survey HIV ascertainment')]
data[survey_type == 'ANC-RT', survey_type := 'Data: ANC-RT']

sa <- model[run == 'sa',]
model <- model[run != 'sa',]
run_table <- data.table(run = c('standard', 'binom',
                                'median_grid', 'no_pmtct'),
                        run_name = c('Simulation-level\nbeta-binomial model\nwith ANC-RT and HIV ascertainment',
                                     'Simulation-level\nbinomial model\nwith ANC-RT',
                                     'Central estimate\nbinomial model\nwith ANC-RT',
                                     'Simulation-level\nbeta-binomial model\nwith ANC-RT'))

model <- merge(model, run_table, by = 'run')
model[,run := NULL]
setnames(model, 'run_name', 'run')
model[met_label == 'HIV incidence rate among 0-2yo', met_label := 'HIV incidence rate among 0-2 year olds']


plot_by_country <- function(country){
  ylab = country
  model$run <- factor(model$run, levels = c('Central estimate\nbinomial model\nwith ANC-RT',
                                            'Simulation-level\nbinomial model\nwith ANC-RT',
                                            'Simulation-level\nbeta-binomial model\nwith ANC-RT',
                                            'Simulation-level\nbeta-binomial model\nwith ANC-RT and HIV ascertainment'))
  data$survey_type <- factor(data$survey_type, levels = c('Data: ANC-RT',
                                                          'Data: Household survey HIV ascertainment'))
  labels_col = c('Central estimate\nbinomial model\nwith ANC-RT' = 'grey',
                 'Simulation-level\nbinomial model\nwith ANC-RT' = '#D72638',
                 'Simulation-level\nbeta-binomial model\nwith ANC-RT' = '#F2B134',
                 'Simulation-level\nbeta-binomial model\nwith ANC-RT and HIV ascertainment' = '#287D8E',
                 'Data: ANC-RT' = 'black',
                 'Data: Household survey HIV ascertainment'= '#1338be')

  blank_dt <- data.table::data.table(met_label = c('HIV prevalence among pregnant women',
                                                   'PVT coverage',
                                                   'HIV incidence rate among 0-2 year olds'),
                                     year = 2010, val = 0)
  blank_dt <- rbind(blank_dt,
                    data.table::data.table(met_label = c('PVT coverage'),
                                           year = 2010, val = 1))
  blank_dt$met_label <- factor(blank_dt$met_label, levels = c('HIV prevalence among pregnant women',
                                                              'PVT coverage',
                                                              'HIV incidence rate among 0-2 year olds'))

  ##temp mods
  # blank_dt <- blank_dt[met_label == 'HIV prevalence among pregnant women',]
  # model <- model[run !=  'Beta-binomial to ANC-RT and HIV testing %',]

  plot <- ggplot() +
    geom_line(data = model[year > 1999 & year < 2024 & loc == country,], aes(year, mean, col = run), lwd = 1.2) +
    geom_ribbon(data = model[year > 1999 & year < 2024 & loc == country,],
                aes(year, ymin = lower, ymax = upper, fill = run), col = NA, alpha = 0.2, show.legend = F) +
    geom_point(data = data[loc == country& year < 2024], aes(year, val, col = survey_type)) +
    geom_point(data = blank_dt, aes(year, val), color = NA) +
    geom_hline(data = blank_dt[val == 1], aes(yintercept = val)) +
    geom_errorbar(data = data[loc == country& year < 2024],
                  aes(year, ymin = lower, ymax = upper, col = survey_type), width = 0, show.legend = F) +
    facet_wrap(~met_label, scales = 'free', labeller = label_wrap_gen()) +
    scale_color_manual(values = labels_col) +
    scale_fill_manual(values = labels_col) +
    theme_bw(base_size = 11) +
    labs(color = 'LAF fitting method', x = NULL,
         y = stringr::str_wrap(ylab, width = 25)) +
    scale_y_continuous(sec.axis = dup_axis(labels = NULL)) +
    theme(axis.title.y = element_text(size = rel(1.5)),
          axis.title.y.left = element_blank(),
          axis.ticks.y = element_blank(),
          legend.position = 'bottom') +
    guides(color = guide_legend(byrow = T, ncol  = 4))
  return(plot)
}

mwi <- plot_by_country('Malawi')
legend <- ggpubr::get_legend(mwi)
mwi <- mwi + theme(legend.position = 'none')

bdi <- plot_by_country('Burundi')
bdi <- bdi + theme(legend.position = 'none')

sle <- plot_by_country("Sierra Leone")
sle <- sle + theme(legend.position = 'none')

plots <- plot_grid(mwi,  sle, bdi,  nrow = 3, rel_heights = c(1,1,1))

final_plot <- plot_grid(
  plots, legend, ncol = 1, nrow = 2, rel_heights = c(1,0.1)  # Adjust height of legend
)

final_plot

png(paste0(output_dir, '/figure_2.png'), height = 10, width = 10, res = 900,
    units = 'in')
final_plot
dev.off()


parm_ests <- merge(parm_ests, run_table, by = 'run')
parm_ests$variable <- factor(parm_ests$variable, levels = c('post.laf', 'post.rho.anc', 'post.rho.optb'))
parm_ests$run_name <- factor(parm_ests$run_name, levels = c('Central estimate\nbinomial model\nwith ANC-RT',
                                                            "Simulation-level\nbinomial model\nwith ANC-RT"  ,
                                                            "Simulation-level\nbeta-binomial model\nwith ANC-RT"  ,
                                                            "Simulation-level\nbeta-binomial model\nwith ANC-RT and HIV ascertainment"))
parm_ests <- parm_ests[,.(run_name, iso, variable, median = round(median, 2), lower = round(lower, 2), upper = round(upper, 2))]
parm_ests[,value := paste0(median, ' (', lower, ', ', upper, ')')]
parm_ests <- parm_ests[,.(run_name, iso, variable, value)]
parm_ests <- dcast(parm_ests, iso  + variable ~ run_name, value.var = 'value')
parm_ests$iso <- factor(parm_ests$iso, levels = c('MWI', 'SLE', 'BDI'))
parm_ests <- parm_ests[order(iso),]
write.csv(parm_ests, paste0(output_dir, '/table_3.csv'),row.names = T)

rel_sd <- merge(rel_sd, run_table, by = 'run')
rel_sd <- rel_sd[met == 'prev',.(run_name, iso, rel_sd = round(rel_sd, 2))]
implaus <- merge(implaus, run_table, by = 'run')
implaus <- implaus[var == 'upper',.(run_name, iso, implaus = `TRUE`)]


rel_sd <- merge(rel_sd, run_table, by = 'run')
rel_sd <- rel_sd[met == 'prev',.(run_name, iso, rel_sd = round(rel_sd, 2))]
implaus <- merge(implaus, run_table, by = 'run')
implaus <- implaus[var == 'upper',.(run_name, iso, implaus = `TRUE`)]

metric <- merge(rel_sd, implaus, by = c('run_name', 'iso'))
metric <- melt(metric, id.vars = c('run_name', 'iso'))
metric <- dcast(metric, iso + variable ~ run_name, value.var = 'value')
metric$iso <- factor(metric$iso, levels = c('MWI', 'SLE', 'BDI'))

ppi[run == 'full', run := 'standard']
ppi$run <- as.character(ppi$run)
ppi <- merge(ppi, run_table, by = 'run')
ppi <- ppi[,.(run_name, iso, variable, ppi = perc_cov)]
ppi$iso <- factor(ppi$iso, levels = c('MWI', 'SLE', 'BDI'))
ppi <- dcast(ppi, iso + variable ~ run_name, value.var = 'ppi')
ppi[,variable := paste0('PPI: ', variable)]
metric <- rbind(metric[!grepl('PPI', variable)], ppi, fill = T)
metric$variable <- factor(metric$variable, levels = c('rel_sd', 'implaus', 'PPI: anc', 'PPI: pvt'))
metric <- metric[order(iso, variable),]
metric <- metric[,.(iso, variable, `Central estimate\nbinomial model\nwith ANC-RT`,
                    `Simulation-level\nbinomial model\nwith ANC-RT`  ,
                    `Simulation-level\nbeta-binomial model\nwith ANC-RT`  ,
                    `Simulation-level\nbeta-binomial model\nwith ANC-RT and HIV ascertainment`)]
write.csv(metric, paste0(output_dir, '/table_2.csv'),row.names = T)
