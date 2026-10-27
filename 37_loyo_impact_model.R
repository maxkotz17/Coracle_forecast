### 37_loyo_impact_model.R
### Leave-one-year-out (LOYO) refits of the global Coracle impact model
### (Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month; panel and
### filters as 07_regional_impact_models.R), one fit per survey year of the bleaching validation sample
### (data/bleach_validation/surveys_allpop.csv, used by 31_bleaching_roc_pooled.py loyo), excluding all panel
### observations of that year. A survey year absent from the panel gets the full-sample fit (nothing to drop).
###
### Output: model_outputs/global_linear_lat_coefs_loyo.csv (Date_Year, b_DHW, b_DHW_abs_lat, n_obs, in_panel)

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "~/Documents/projects/Coracle_forecast/model_outputs/"

DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Panel_Data_allDHW_01July.csv"))
DF <- DF %>% rename(DHW = dhw)
DF$abs_lat <- abs(DF$Latitude_Degrees)
DF <- DF %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year),
         !is.na(Date_Month), !is.na(Ecoregion_Name))

fml_global <- Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month

# Full fit: must reproduce model_outputs/global_linear_lat_coefs.csv
m_full <- feols(fml_global, data = DF, notes = FALSE)
saved  <- read.csv(paste0(out_dir, "global_linear_lat_coefs.csv"))
cat("Full fit:", coef(m_full), " max abs diff vs global_linear_lat_coefs.csv:",
    max(abs(coef(m_full) - saved$x)), "\n")

years <- sort(unique(read.csv("~/Documents/projects/Coracle_forecast/data/bleach_validation/surveys_allpop.csv")$Date_Year))
panel_years <- sort(unique(DF$Date_Year))
cat("Survey years not in the panel (full fit used):", setdiff(years, panel_years), "\n")

rows <- list()
for (y in years) {
  in_panel <- y %in% panel_years
  m <- if (in_panel) feols(fml_global, data = DF[DF$Date_Year != y, ], notes = FALSE) else m_full
  rows[[length(rows) + 1]] <- data.frame(Date_Year = y, b_DHW = coef(m)[["DHW"]],
                                         b_DHW_abs_lat = coef(m)[["DHW:abs_lat"]],
                                         n_obs = nobs(m), n_dropped = sum(DF$Date_Year == y),
                                         in_panel = in_panel)
}
L <- bind_rows(rows)
# Slope at 15 deg |lat| for a quick comparison with the full fit
L$slope_15 <- L$b_DHW + 15 * L$b_DHW_abs_lat
cat("Full fit slope at 15 deg:", sum(coef(m_full) * c(1, 15)), "\n")
print(L, digits = 4)
write.csv(L, paste0(out_dir, "global_linear_lat_coefs_loyo.csv"), row.names = FALSE)
