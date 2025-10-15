library(data.table)
library(ggplot2)
library(survey)
library(dplyr)
library(foreign)

##note this needs to be changed to HIV status ascertainment

file_map <- fread('./01_facility_births/file_map.csv')
file_map[,file_name := paste0('C:/Users/mwalters/Imperial College London/HIV Inference Group - WP - Documents/Data/paed_mkw/PREVALENCE/PHIA/adult_survey/',
                              file_name)]

#file_map_list <- lapply(file_map$file_name, read.csv)
file_map_list <- readRDS('./01_facility_births/file_map_list.RDS')

##HIV pos /neg
get_hiv_pos <- function(i){
  file_name <- file_map[i,file_name]
  fn = file_name
  svydata <- file_map_list[[i]]
  wtname <- 'intwt'
  svydata <- svydata %>%
    mutate(across(contains(wtname), as.double))

  if(any(colnames(svydata) == 'hivtprg')){
    test_var <- 'hivtprg'
  }

  vars <- c('delivered12months', test_var)

  for(i in 1:length(vars)){
    varname <- vars[i]
    if(is.factor(svydata[,varname])) {
      svydata[,varname] <- as.numeric(levels(svydata[,varname]))[svydata[,varname]]
      # coerces factor variables to numeric before recoding
    }
    svydata[,varname][(svydata[,varname]==2)] <- 0
  }

  svydata1 <- svrepdesign(
    variables=svydata[,vars],
    weights=svydata[,paste0(wtname,0)],
    repweights=svydata[grep(wtname,names(svydata))][,-1],
    type="JKn", scale=1, rscales=1)


  des <- subset(svydata1, delivered12months == 1 &
                  hivstatusfinal %in% c(0,1) &
                  !is.na(urban))
  des$variables$hivstatusfinal <- as.factor(des$variables$hivstatusfinal)
  results_strat <- svyby(~hivstatusfinal, ~urban, des, svytotal)
  results_strat <- data.table(year = file_map[file_name == fn, year],
                              country = file_map[file_name == fn, country],
                              urban = ifelse(results_strat$urban == 0, 'rural', 'urban'),
                              hivneg = results_strat[,2],
                              hivpos = results_strat[,3],
                              se_neg = results_strat[,4],
                              se_pos = results_strat[,5])

  results <- svytotal(~hivstatusfinal,  des)
  results_dt <- data.table(as.numeric(unname(results)))
  results <- data.table(year = file_map[file_name == fn, year],
                        country = file_map[file_name == fn, country],
                        urban = 'total',
                        hivneg = results_dt[1,],
                        hivpos = results_dt[2,],
                        se_neg = SE(results)[1],
                        se_pos = SE(results)[2])
  setnames(results, paste0(c('hivneg', 'hivpos'), '.V1'), c('hivneg', 'hivpos'))

  results <- rbind(results_strat, results)
  results[,survid := paste0('PHIA_', country, '_', year)]
  print(which(fn == file_map$file_name) / nrow(file_map))

  return(results)
}

pos <- data.table()
for(i in 1:length(file_map_list)){
  dt <- get_hiv_pos(i)
  pos <- rbind(pos, dt)
}
