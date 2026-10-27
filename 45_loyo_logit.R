### 45_loyo_logit.R  (EXPLORATORY)
### Logistic impact model for bleaching >= 10% with the structure of the global linear model: DHW + DHW:abs_lat with
### random intercepts for Site_ID, Date_Year and Ecoregion_Name x Date_Month (as Coracle's exploratory glmmTMB logit,
### 03_logistic_bootstrap.R; random rather than fixed effects because a fixed-effects logit drops every site/year/
### ecoregion-month without both outcomes, 74% of the panel). Fitted with mgcv::bam (random effects as "re" smooths,
### REML; glmmTMB is not installable locally). Full fit and one leave-one-year-out (LOYO) fit per survey year of the
### validation sample, panel and filters as 37/43.
###
### Output: model_outputs/logit_loyo_coefs.csv (held_out, b0, b_DHW, b_DHW_abs_lat, vcov of these 3, n_obs)
###         model_outputs/logit_loyo_re.csv.gz (held_out, term: site / year / ecomonth, level, value)

library(dplyr)
library(mgcv)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "~/Documents/projects/Coracle_forecast/model_outputs/"

DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Panel_Data_allDHW_01July.csv"))
DF <- DF %>% rename(DHW = dhw)
DF$abs_lat <- abs(DF$Latitude_Degrees)
DF <- DF %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year),
         !is.na(Date_Month), !is.na(Ecoregion_Name))
DF$b10      <- as.integer(DF$Percent_Bleached >= 10)
DF$DHW_lat  <- DF$DHW * DF$abs_lat
DF$site     <- factor(DF$Site_ID)
DF$year     <- factor(DF$Date_Year)
DF$ecomonth <- factor(paste(DF$Ecoregion_Name, DF$Date_Month, sep = "_"))

fit <- function(d) {
  d <- droplevels(d)
  m <- bam(b10 ~ DHW + DHW_lat + s(site, bs = "re") + s(year, bs = "re") + s(ecomonth, bs = "re"),
           family = binomial, data = d, method = "fREML", discrete = TRUE)
  b <- coef(m)
  V <- vcov(m)[1:3, 1:3]
  re <- bind_rows(lapply(c("site", "year", "ecomonth"), function(k) {
    idx <- grep(paste0("^s\\(", k, "\\)"), names(b))
    data.frame(term = k, level = levels(d[[k]]), value = as.numeric(b[idx]))
  }))
  list(coefs = data.frame(b0 = b[1], b_DHW = b[2], b_DHW_abs_lat = b[3], v11 = V[1, 1], v12 = V[1, 2], v13 = V[1, 3],
                          v22 = V[2, 2], v23 = V[2, 3], v33 = V[3, 3], n_obs = nrow(d)),
       re = re)
}

years <- sort(unique(read.csv("~/Documents/projects/Coracle_forecast/data/bleach_validation/surveys_allpop.csv")$Date_Year))
coefs <- list(); res <- list()
for (h in c("full", as.character(years))) {
  d <- if (h == "full" || !(as.integer(h) %in% DF$Date_Year)) DF else DF[DF$Date_Year != as.integer(h), ]
  f <- fit(d)
  coefs[[h]] <- cbind(held_out = h, f$coefs)
  res[[h]]   <- cbind(held_out = h, f$re)
}
C <- bind_rows(coefs)
print(C[C$held_out %in% c("full", "2016", "2024"), 1:5], digits = 4)
write.csv(C, paste0(out_dir, "logit_loyo_coefs.csv"), row.names = FALSE)
write.csv(bind_rows(res), gzfile(paste0(out_dir, "logit_loyo_re.csv.gz")), row.names = FALSE)
