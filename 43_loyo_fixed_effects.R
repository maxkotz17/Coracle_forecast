### 43_loyo_fixed_effects.R  (EXPLORATORY)
### Fixed effects of the global impact model (Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year +
### Ecoregion_Name^Date_Month; panel as 37/07) for the full fit and for each leave-one-year-out (LOYO) refit, to build
### non-zero bleaching baselines in 44_baseline_bleaching.py. Individual FE levels are not identified (only sums are):
### 44 combines them into identified quantities (site + ecoregion-month + mean year; sites are nested in ecoregions).
###
### Output: model_outputs/fixed_effects_loyo.csv.gz (held_out: year left out, or "full"; fe: Site_ID / Date_Year /
###   Ecoregion_Name^Date_Month; level; value) and model_outputs/ecoregion_realm.csv (for fallbacks in 44)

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

fe_table <- function(m, label) {
  f <- fixef(m)
  bind_rows(lapply(names(f), function(k) data.frame(held_out = label, fe = k, level = names(f[[k]]),
                                                    value = as.numeric(f[[k]]))))
}

m_full <- feols(fml_global, data = DF, notes = FALSE)
cat("Full fit:", coef(m_full), "\n")
out <- list(fe_table(m_full, "full"))
years <- sort(unique(read.csv("~/Documents/projects/Coracle_forecast/data/bleach_validation/surveys_allpop.csv")$Date_Year))
for (y in years) {
  m <- if (y %in% DF$Date_Year) feols(fml_global, data = DF[DF$Date_Year != y, ], notes = FALSE) else m_full
  out[[length(out) + 1]] <- fe_table(m, as.character(y))
}
FE <- bind_rows(out)
write.csv(FE, gzfile(paste0(out_dir, "fixed_effects_loyo.csv.gz")), row.names = FALSE)
write.csv(DF %>% distinct(Ecoregion_Name, Realm_Name), paste0(out_dir, "ecoregion_realm.csv"), row.names = FALSE)
print(FE %>% group_by(held_out, fe) %>% summarise(n = n(), .groups = "drop") %>% filter(held_out %in% c("full", "2016")))
