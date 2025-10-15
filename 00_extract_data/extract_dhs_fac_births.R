library(data.table)
library(ggplot2)
library(tidyverse)
library(rdhs)
library(haven)
library(here)
library(survey)
#library(demogsurv) # devtools::install_github("mrc-ide/demogsurv@2e9b4f0")
# get_rdhs_config()
# set_rdhs_config( email= "mwalters@imperial.ac.uk",
#                  project= "Incorporating empirical observations of disease burden into paediatric HIV estimates and evaluating progress towards the UNAIDS 95-95-95 goals",
#                  password_prompt = T)

#' Identify country codes for desired countries
cc <- rdhs::dhs_countries() %>%
  filter(RegionName == "Sub-Saharan Africa") %>%
  .$DHS_CountryCode

#' SurveyCharacteristicID = 31 is birth characteristics
dhs_survey_characteristics()

#' Identify all surveys from SSA
surveys <- dhs_surveys(countryIds = cc, surveyYearStart=1990) %>%
  filter(RegionName == "Sub-Saharan Africa")
surveys <- data.table(surveys)

#' Identify datasets for these surveys
ird <- data.table()
for(i in 1:length(surveys$SurveyId)){
  result <- tryCatch({
    x <- dhs_datasets(fileType = "BR", fileFormat = "flat", surveyIds = surveys$SurveyId[i])
    ird <- rbind(ird, x)
    print(i)
  }, error = function(e) {
    print(paste("Skipping iteration", i, "due to error:", e$message))
    return(NULL)  # Return NULL so the loop can continue
  })
}


#' Get local path to dataset (download if needed)
ird$path <- unlist(get_datasets(ird))

#' Variables to extract from individual recode datasets
#' * v213: currently pregnant
#' * m14: number of antenatal vists
#' * m15: place of delivery
ir <- readRDS(tail(ird$path, 1))

bvars = paste0('b2_0', 1:12)
irvars <- c("caseid", "v001", "v002", "v003", "v005", "v008", "aidsex", "v011", "v012",
            "v021", "v022", "v023", "v024", "v025",  "b2",  "m15")
allvars <- c("surveyid", "country", "survyear", irvars)


#' Load and merge datasets
datlst <- list()
for(survid in ird$SurveyId){

  print(survid)

  ir <- filter(ird, SurveyId == survid)$path %>% readRDS

  if(survid == "CI2005AIS"){
    ## For Cote d'Ivoire 2005 AIS, individuals are uniquely identified by
    ## four variables {cluster, structure, household, line}.
    ir$v002 <- 100*ir$sstruct + ir$v002
  }

  if(!exists("aidsex", ir)){
    ir$aidsex <- haven::labelled(2, c("men" = 1, "women" = 2), label = "Sex")
  }

  dat <- ir %>%
    select(intersect(allvars, names(ir)))
  dat[setdiff(irvars, names(ir))] <- NA

  # if(nrow(ard[SurveyId == survid])){
  #   ar <- filter(ard, SurveyId == survid)$path %>% readRDS
  #   if(survid == "CI2005AIS")
  #     ar$hivnumb <- 100*ar$hivstruct + ar$hivnumb
  #   ar[setdiff(arvars, names(ar))] <- NA
  #
  #   dat <- dat %>%
  #     left_join(ar %>% select(arvars),
  #               by=c("v001" = "hivclust",
  #                    "v002" = "hivnumb",
  #                    "v003" = "hivline"))
  # }

  dat[setdiff(allvars, names(dat))] <- NA

  dat$surveyid <- survid
  dat$country <- filter(ird, SurveyId == survid)$CountryName
  dat$survyear <- filter(ird, SurveyId == survid)$SurveyYear

  datlst[[survid]] <- dat %>% select(allvars)
}
# saveRDS(datlst, paste0('./dhs/datlst_data.RDS'))
# datlst <- readRDS(paste0('./dhs/datlst_data.RDS'))
save = copy(datlst)
datlst <- lapply(datlst, mutate,
                 birth_year = b2,
                 remove = ifelse(is.na(m15)|m15 ==99, T, F),
                 fac_birth = ifelse(m15 %in% c(10,11,12,96), F, T))


get_number_facility_birth <- function(i){
  x <- datlst[[i]]
  x <- data.table(x)
  x <- x[remove != TRUE,]
  if(nrow(x) == 0){
    return(NULL)
  }
  x$v005 <- x$v005 / 1e6
  des <- svydesign(ids=~v021,
                   data=x,
                   strata=NULL,
                   weights=~v005)

  results <- svyby(~I(fac_birth == TRUE), ~birth_year, des, svytotal)
  results <- data.table(results)
  colnames(results) <- c('birth_year', 'nofac_birth', 'fac_birth', 'se_nofacbirth', 'sd_facbirth')
  results[,country := data.table(ird)[i,"CountryName"]]
  results[,survid := data.table(ird)[i,"SurveyId"]]
  results[,surv_year := data.table(ird)[i,"SurveyYear"]]
  results[,birth_year := as.integer(birth_year)]
  return(results)
}

dt <- data.table()
for(i in 1:length(datlst)){
  x <- get_number_facility_birth(i)
  dt <- rbind(dt, x, fill = T)
  print(i)
}

#Something wrong with the birth year here
dt <- dt[survid == 'GA2000DHS', birth_year := 2000]
dt[birth_year < 1986, birth_year := birth_year + 1900]
write.csv(dt, './results/01_facility_births/dhs.csv', row.names = F)

dt[,prop := fac_birth / (fac_birth+ nofac_birth)]

ggplot() + geom_point(data = dt, aes(birth_year, prop)) +
  facet_wrap(~country)


