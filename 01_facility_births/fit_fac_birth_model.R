library(data.table)
library(tidyverse)
library(ggplot2)
library(glmmTMB)
setwd('C:/Users/mwalters/OneDrive - Imperial College London/Papers/laf_uncertainty/')

dhs_data <- fread('./results/01_facility_births/dhs.csv')
year_ref = 2007
country_ref = 'Senegal'
draws = 1000
dhs_data[,year_anchor := birth_year - year_ref]
dhs_data[,id := 1:nrow(dhs_data)]
dhs_data[,total_births := nofac_birth + fac_birth]
dhs_data[,prop := fac_birth / (fac_birth + nofac_birth)]
dhs_data <- dhs_data[surv_year > 1990 & nofac_birth > 0 & total_births > 25]
dhs_data[,year_since_survey := surv_year - birth_year]
## doesn't have data after 2000
dhs_data <- dhs_data[country != 'Central African Republic']


##change to binomial, try removing random effects on obs from beta-binom to see if it gives the same as binom + random effects
dhs_data$country <- factor(dhs_data$country, levels = c(country_ref, setdiff(unique(dhs_data$country), country_ref)))
form_binom <- cbind(fac_birth,nofac_birth) ~ -1 + country + year_anchor +
  country * year_anchor + year_since_survey + (1 | id) + (1 | survid)
# form_beta <- cbind(fac_birth/(fac_birth + nofac_birth)) ~ -1 + country + year_anchor +
#   country * year_anchor + year_since_survey + (1 | id) + (1 | survid)
model  <- glmmTMB(form_binom, data = dhs_data, family = binomial())

cov <- vcov(model)$cond
for(i in 1:nrow(cov)){
  for(j in 1:ncol(cov)){
    cov[i,j] <- round(cov[i,j], 8)
  }
}
posterior_draws <- mvtnorm::rmvnorm(draws, mean = fixef(model)$cond, sigma = cov)
posterior_draws <- data.table(posterior_draws)
posterior_draws[,draw := 1:draws]


reg_table <- copy(posterior_draws)
reg_table <- melt(reg_table, id.vars = 'draw')
reg_table[,country := gsub('country', '', variable)]
reg_table[,country := gsub(':year_anchor', '', country)]
reg_table[variable == paste0('country', country),parm := 'Country']
reg_table[variable == paste0('country', country, ':year_anchor'),parm := 'Interaction']
reg_table[variable == 'year_anchor', parm := 'Year']
reg_table[variable == 'year_since_survey', parm := 'Year since survey']
reg_table <- reg_table[,.(median = median(value), lower =quantile(value, 0.025),
                          upper = quantile(value, 0.975)), by = c('country', 'parm')]
reg_table <- reg_table[,.(country, parm, median = paste0(sprintf("%.2f", median), ' (',
                                          sprintf("%.2f", lower), ', ',
                                          sprintf("%.2f", upper), ')'))]
reg_table[parm %in% c('Year', 'Year since survey'), country := '']
reg_table <- reg_table[,.(parm, country, median)]
#write.csv(reg_table, './figures and tables/appendix2_reg_table.csv', row.names = F)
reg_table <- fread('./figures and tables/appendix2_reg_table.csv')

calc_est <- function(x, loc.x, year_anchor.x){
  if(loc.x != country_ref){
    country <- x[paste0('country',loc.x)]
    year <- x['year_anchor']
    interact <- x[paste0('country', loc.x, ':year_anchor')]
  }else{
  country <- x[paste0('country',loc.x)]
  year <- x['year_anchor']
  interact <- 0
  }

  if(is.na(interact)){
    interact = 0
  }

  val <- plogis(country + year * year_anchor.x + interact * year_anchor.x)

  return(data.table(draw = x['draw'],
                    Country = loc.x,
                    year_anchor = year_anchor.x,
                    year = year_anchor.x + year_ref,
                    pred = val))
}

get_est <- function(x, posterior_draws){
  loc <- x['Country']
  year_anchor <- as.integer(x['year_anchor'])

  vals <- rbindlist(apply(posterior_draws, 1, calc_est, loc.x = loc, year_anchor.x = year_anchor))
  if(year_anchor == 34){
    print(loc)
  }
  return(vals)
}


data_set <- data.table(expand.grid(list(Country = unique(dhs_data$country),
                                        year_anchor = 1990:2024 - year_ref)))
out <- rbindlist(apply(data_set, 1, get_est, posterior_draws = posterior_draws))
#write.csv(out, './results/01_facility_births/infacility_births_modelled_draws.csv', row.names = F)

out <- out[,.(median = quantile(pred, 0.5),
              lower = quantile(pred, 0.025),
              upper = quantile(pred, 0.975)), by = c('Country', 'year_anchor', 'year')]
#write.csv(out, './results/01_facility_births/infacility_births_modelled_summary.csv', row.names = F)
out <- fread('./results/01_facility_births/infacility_births_modelled_summary.csv')

dhs_data <- fread('./results/01_facility_births/dhs.csv')
dhs_data[,year_anchor := birth_year - year_ref]
dhs_data[,id := 1:nrow(dhs_data)]
dhs_data[,total_births := nofac_birth + fac_birth]
dhs_data[,prop := fac_birth / (fac_birth + nofac_birth)]
dhs_data <- dhs_data[surv_year > 1990 & nofac_birth > 0 & total_births > 25]
dhs_data[,year_since_survey := surv_year - birth_year]
## doesn't have data after 2000
dhs_data <- dhs_data[country != 'Central African Republic']
dhs_data$country <- factor(dhs_data$country, levels = c('Rwanda', setdiff(unique(dhs_data$country), 'Rwanda')))
dhs_data[,prop := fac_birth / (nofac_birth + fac_birth)]
setnames(dhs_data, 'country', 'Country')

out <- fread('./results/01_facility_births/infacility_births_modelled_summary.csv')

gg <- ggplot() + geom_ribbon(data = out, aes(year, ymin = lower, ymax = upper), alpha = 0.2) +
  geom_line(data = out, aes(year, median)) +
  geom_point(data = dhs_data[birth_year > 1989], aes(birth_year, prop)) +
  facet_wrap(~Country, labeller = label_wrap_gen()) + theme_bw() +
  labs(x = 'Year', y = 'Proportion of women who delivered in healthcare facilities')
gg

png('./figures and tables/appendix_births_infac.png', width = 9, height = 9, units = 'in', res = 900)
print(gg)
dev.off()

setnames(out, 'Country', 'country')
out[country == 'Tanzania', country := 'United Republic of Tanzania']
out[country == "Cote d'Ivoire", country :=   "Côte d'Ivoire" ]
spec_outputs <- fread('./data/pmtct_outputs.csv')
save_spec_outputs <- unique(spec_outputs[,.(iso, Year, `Program births`, `ANC HIV%`)])
fm <- fread('./data/file_map.csv')
fm <- fm[,.(iso, country)]
spec_outputs <- merge(spec_outputs, fm, by = 'iso', allow.cartesian = T)
spec_outputs <- spec_outputs[,.(iso, country, year = Year, region = Region, spec_births, prog_births = `Program births`)]
spec_outputs <- spec_outputs[!is.na(prog_births),]
spec_outputs <- spec_outputs[,.(spec_births = sum(spec_births), prog_births = sum(prog_births), region), by = c('country', 'year')]

dt <- merge(spec_outputs, out, by = c('country', 'year'))
dt[,prog_births_adj := prog_births / median]
dt[,prog_births_adj_upper := prog_births / lower]
dt[,prog_births_adj_lower := prog_births / upper]
dt[,pct_diff := (spec_births - prog_births_adj)  / spec_births]
dt[,mean_pct_diff := mean(abs(pct_diff)), by = 'country']
dt <- dt[country != 'Burkina Faso' & mean_pct_diff < 0.1]
save <- unique(dt[,.(country, mean_pct_diff)])
dt <- dt[,.(country, year, spec_births, prog_births_raw = prog_births, prog_births_adj, prog_births_adj_upper, prog_births_adj_lower)]
dt <- melt(dt, id.vars = c('country', 'year'))
dt[grepl('upper',variable), type := 'upper']
dt[grepl('lower',variable), type := 'lower']
dt[is.na(type), type := 'mean']
dt[grep('prog_births_adj', variable), variable := 'prog_births_adj']
dt <- dcast(dt, country + year + variable ~ type, value.var = 'value')
dt$country <- factor(dt$country, levels = c('Malawi', 'Sierra Leone', 'Burundi'))
dt[variable == 'spec_births', variable := 'Spectrum-AIM births']
dt[variable == 'prog_births_adj', variable := 'Adjusted programme births']
dt[variable == 'prog_births_raw', variable := 'Reported programme births']
dt$variable <- factor(dt$variable, levels = c('Spectrum-AIM births', 'Adjusted programme births', 'Reported programme births' ))

pct_diff_label = save[,year := 2012]
pct_diff_label[,mean_pct_diff := paste0(round(mean_pct_diff * 100,1), '%')]
pct_diff_label$country <- factor(pct_diff_label$country, levels = c('Malawi', 'Sierra Leone', 'Burundi'))
max <- copy(dt)[,.(max = max(upper,na.rm = T)), by = 'country']
max[,max := max * 1.1]
pct_diff_label <- merge(pct_diff_label, max)

dodge <- position_dodge(width = 0.9)
bar <- ggplot() + geom_bar(data = dt, aes(as.character(year), mean, fill = variable), position = dodge, stat = 'identity') +
  geom_errorbar(data = dt, aes(as.character(year), ymin = lower, ymax = upper, group = variable), position = dodge, width = 0) +
  facet_wrap(~country, scales = 'free_y') +
  theme_bw(base_size = 16) +
  geom_text(data = pct_diff_label, aes(as.character(year), y = max,
                                       label = paste0('Mean percent difference: ', mean_pct_diff)),
             hjust = 0 ) +
  scale_fill_manual(values = c('Spectrum-AIM births' = '#3a9ab2', 'Adjusted programme births' = '#fdd771', 'Reported programme births' = '#b41820')) +
  labs(x = NULL, y = 'Births', fill = 'Source') +
  theme(legend.position = 'bottom',
        axis.text.x = element_text(angle = 45, hjust = 1)) + scale_y_continuous(labels = scales::comma)

png('./figures and tables/bar_chart_births.png', height = 11.54, width = 30.41,
    units = 'cm', res = 900)
bar
dev.off()


save_spec_outputs <- save_spec_outputs[!is.na(`Program births`),]
