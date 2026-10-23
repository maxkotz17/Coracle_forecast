### 27_bleaching_r2.R
### How much of the heat-explained variation in bleaching can forecast DHW recover?
### Global impact model (Coracle; 07): Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year +
### Ecoregion_Name^Date_Month, on the impact-model panel. DHW is replaced by the forecast DHW for the
### survey month issued 1-7 months earlier (26_survey_forecast_dhw.py; ensemble mean of members 0-24).
### Same sample (all surveys have forecasts at all leads) and fixed effects throughout.
###  - refit: re-estimate with forecast DHW; within R2 and DHW sensitivity at the median |lat|
###  - fixed: Coracle coefficients applied to forecast DHW (as the forecast pipeline does); within R2
###    of the prediction, after removing the fixed effects (fixest::demean on the estimation sample)
###  - ratios to observed DHW (CoralTemp at the forecast location), 95% intervals by resampling years;
###    DHW coefficient also with Conley (200 km) 95% intervals
### Output: model_outputs/bleaching_r2_forecast.csv

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
DF <- read.csv("data/bleach_validation/survey_forecast_dhw.csv")
DF$abs_lat <- abs(DF$Latitude_Degrees)
DF <- DF %>% filter(!is.na(dhw), !is.na(Percent_Bleached), !is.na(Ecoregion_Name), !is.na(Date_Month))

#Wide: one row per survey, forecast DHW per lead
W <- DF %>% distinct(survey, .keep_all = TRUE) %>% select(-lead_month, -init, -fc_mean, -fc_median, -fc_p4, -nmem)
for (l in 1:7) {
  W <- W %>% left_join(DF %>% filter(lead_month == l) %>% select(survey, fc_mean) %>%
                         rename(!!paste0("fc", l) := fc_mean), by = "survey")
}
W <- W %>% filter(!is.na(obs_cell), if_all(starts_with("fc"), ~ !is.na(.x)))
cat(nrow(W), "surveys\n")

fml <- function(v) as.formula(paste0("Percent_Bleached ~ ", v, " + ", v, ":abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month"))
fe <- ~ Site_ID + Date_Year + Ecoregion_Name^Date_Month
med_lat <- median(W$abs_lat)

#Coracle global coefficients (fixed-coefficient version)
b <- read.csv("model_outputs/global_linear_lat_coefs.csv", row.names = 1)$x

stats <- function(d, conley_se = FALSE) {
  vars <- c(obs_panel = "dhw", obs_cell = "obs_cell", setNames(paste0("fc", 1:7), paste0("lead", 1:7)))
  m_obs <- feols(fml("obs_cell"), data = d, notes = FALSE)
  keep <- obs(m_obs)
  dk <- d[keep, ]
  y_dm <- demean(dk$Percent_Bleached, dk[, c("Site_ID", "Date_Year", "Ecoregion_Name", "Date_Month")] %>%
                   mutate(EM = paste(Ecoregion_Name, Date_Month)) %>% select(Site_ID, Date_Year, EM))
  out <- list()
  for (nm in names(vars)) {
    v <- vars[[nm]]
    m <- feols(fml(v), data = dk, notes = FALSE)
    X <- cbind(dk[[v]], dk[[v]] * dk$abs_lat)
    X_dm <- demean(X, dk[, c("Site_ID", "Date_Year")] %>% mutate(EM = paste(dk$Ecoregion_Name, dk$Date_Month)))
    r2_fixed <- 1 - sum((y_dm - X_dm %*% b)^2) / sum(y_dm^2)
    #DHW coefficient at the median |lat|, 95% interval from Conley (200 km) SEs as in Coracle
    g <- c(1, med_lat)
    se <- if (conley_se) sqrt(as.numeric(t(g) %*% vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees",
                                                             cutoff = 200, distance = "spherical") %*% g)) else NA
    sl <- coef(m)[[1]] + coef(m)[[2]] * med_lat
    out[[nm]] <- data.frame(dhw = nm, r2_within = fitstat(m, "wr2")[[1]], r2_fixed = r2_fixed,
                            slope_med_lat = sl, slope_conley_lo = sl - 1.96 * se, slope_conley_hi = sl + 1.96 * se, n = nobs(m))
  }
  r <- bind_rows(out)
  r$ratio_refit <- r$r2_within / r$r2_within[r$dhw == "obs_cell"]
  r$ratio_fixed <- r$r2_fixed / r$r2_fixed[r$dhw == "obs_cell"]
  r$slope_ratio <- r$slope_med_lat / r$slope_med_lat[r$dhw == "obs_cell"]
  r
}

point <- stats(W, conley_se = TRUE)
print(point, digits = 3)

#Resampling whole years (surveys within a year share conditions); duplicated years get distinct labels
set.seed(1)
years <- unique(W$Date_Year)
nboot <- 200
boots <- lapply(seq_len(nboot), function(i) {
  ys <- sample(years, length(years), replace = TRUE)
  d <- bind_rows(lapply(seq_along(ys), function(j) W %>% filter(Date_Year == ys[j]) %>% mutate(Date_Year = paste0(Date_Year, "_", j))))
  r <- try(stats(d), silent = TRUE)
  if (inherits(r, "try-error")) NULL else r
})
B <- bind_rows(boots, .id = "boot")
ci <- B %>% group_by(dhw) %>%
  summarise(across(c(r2_within, r2_fixed, ratio_refit, ratio_fixed, slope_ratio, slope_med_lat),
                   list(lo = ~ quantile(.x, 0.025, na.rm = TRUE), hi = ~ quantile(.x, 0.975, na.rm = TRUE))))
res <- point %>% left_join(ci, by = "dhw")
write.csv(res, "model_outputs/bleaching_r2_forecast.csv", row.names = FALSE)
cat(sum(!sapply(boots, is.null)), "of", nboot, "bootstrap fits succeeded\n")
print(res %>% select(dhw, r2_within, ratio_refit, ratio_refit_lo, ratio_refit_hi, ratio_fixed, ratio_fixed_lo, ratio_fixed_hi, slope_ratio), digits = 3)
