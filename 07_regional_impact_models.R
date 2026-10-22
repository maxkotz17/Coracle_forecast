### 07_regional_impact_models.R
### Regional versions of the Coracle linear FE impact model, compared with the
### global baseline (DHW + DHW:abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month,
### Conley 200km; Coracle/002_alternative_model_resids.R).
###
### Outputs (model_outputs/):
###   region_map.csv                  Ecoregion_Name -> region (shared with python forecast scripts)
###   regional_adequacy.csv           sample sizes / DHW range per region
###   global_linear_lat_coefs.csv, global_linear_lat_vcov.csv
###   regional_<region>_coefs.csv, regional_<region>_vcov.csv
###   regional_comparison.csv         regional slope vs global slope at region's mean |lat|
###   regional_cv.csv                 k-fold out-of-sample RMSE, regional vs global

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "~/Documents/projects/Coracle_forecast/model_outputs/"
dir.create(out_dir, showWarnings = FALSE)

DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Panel_Data_allDHW_01July.csv"))
DF <- DF %>% rename(DHW = dhw)
DF$abs_lat <- abs(DF$Latitude_Degrees)
DF <- DF %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year),
         !is.na(Date_Month), !is.na(Ecoregion_Name))

#### Region definitions (by ecoregion, realm as fallback) ####
coral_triangle <- c("Sunda Shelf, south-east Asia", "Sulu Sea", "South-east Philippines",
                    "Lesser Sunda Islands and Savu Sea", "Banda Sea and Molucca Islands",
                    "Celebes Sea", "North Philippines", "Java Sea", "Makassar Strait, Indonesia",
                    "Gulf of Thailand", "South Vietnam", "Andaman Sea", "Bismarck Sea, New Guinea",
                    "Birds Head Peninsula, Papua", "South Java", "Palau")
sw_pacific     <- c("Fiji", "New Caledonia", "Vanuatu", "Solomon Islands and Bougainville", "Coral Sea")
east_africa    <- c("Kenya and Tanzania coast", "Mayotte and Comoros", "South Madagascar",
                    "Northern Monsoon Coast", "East African Coral Coast", "Bight of Sofala/Swamp Coast",
                    "Delagoa", "Western and Northern Madagascar", "Seychelles", "Mascarene Islands")
red_sea        <- c("North and central Red Sea", "Southern Red Sea", "Gulf of Aden")

assign_region <- function(eco, realm) {
  case_when(
    realm == "Tropical Atlantic"                 ~ "Caribbean",
    grepl("Great Barrier Reef", eco)             ~ "GBR",
    eco %in% coral_triangle                      ~ "Coral_Triangle",
    eco %in% sw_pacific                          ~ "SW_Pacific",
    eco %in% east_africa                         ~ "East_Africa",
    eco %in% red_sea                             ~ "Red_Sea",
    realm == "Eastern Indo-Pacific"              ~ "Eastern_Indo_Pacific",
    TRUE                                         ~ "Other")
}
DF$region <- assign_region(DF$Ecoregion_Name, DF$Realm_Name)

region_map <- DF %>% distinct(Ecoregion_Name, Realm_Name, region) %>% arrange(region, Ecoregion_Name)
write.csv(region_map, paste0(out_dir, "region_map.csv"), row.names = FALSE)

#### Adequacy table ####
adequacy <- DF %>%
  bind_rows(DF %>% mutate(region = "Global")) %>%
  group_by(region) %>%
  summarise(n = n(), sites = n_distinct(Site_ID), years = n_distinct(Date_Year),
            n_dhw4 = sum(DHW >= 4), n_dhw8 = sum(DHW >= 8), dhw_p95 = quantile(DHW, 0.95),
            n_bl10 = sum(Percent_Bleached >= 10), mean_abs_lat = mean(abs_lat),
            .groups = "drop") %>%
  arrange(desc(n))
print(as.data.frame(adequacy), digits = 3)
write.csv(adequacy, paste0(out_dir, "regional_adequacy.csv"), row.names = FALSE)

#### Global baseline ####
fml_global   <- Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month
fml_regional <- Percent_Bleached ~ DHW | Site_ID + Date_Year + Ecoregion_Name^Date_Month

conley <- function(m) vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees",
                                  cutoff = 200, distance = "spherical")

m_global <- feols(fml_global, cluster = ~Ecoregion_Name, data = DF)
v_global <- conley(m_global)
summary(m_global, v_global)

# Check against the saved Coracle coefficients
coracle_coefs <- read.csv(paste0(coracle_dir, "model_outputs/linear_lat_conley200km_coefs.csv"))
cat("Max abs diff vs Coracle coefs:", max(abs(coef(m_global) - coracle_coefs$x)), "\n")

write.csv(data.frame(x = coef(m_global)), paste0(out_dir, "global_linear_lat_coefs.csv"))
write.csv(v_global, paste0(out_dir, "global_linear_lat_vcov.csv"))

#### Regional fits ####
# Fit every region with any DHW>=4 exposure; adequacy is judged from the table, not here
regions <- adequacy %>% filter(region != "Global", region != "Other", n_dhw4 > 0) %>% pull(region)

comparison <- list()
for (reg in regions) {
  sub <- DF %>% filter(region == reg)
  m   <- try(feols(fml_regional, cluster = ~Ecoregion_Name, data = sub), silent = TRUE)
  if (inherits(m, "try-error")) { cat("Fit failed:", reg, "\n"); next }
  v   <- conley(m)
  cat(sprintf("\n==== %s ====\n", reg)); print(summary(m, v))

  write.csv(data.frame(x = coef(m)), paste0(out_dir, "regional_", reg, "_coefs.csv"))
  write.csv(v, paste0(out_dir, "regional_", reg, "_vcov.csv"))

  # Global slope dB/dDHW evaluated at the region's mean |lat|, with delta-method SE
  lat_bar  <- mean(sub$abs_lat)
  g        <- c(1, lat_bar)
  g_slope  <- sum(g * coef(m_global))
  g_se     <- sqrt(as.numeric(t(g) %*% v_global %*% g))

  comparison[[reg]] <- data.frame(region = reg, n = nobs(m), mean_abs_lat = lat_bar,
                                  regional_slope = coef(m)[["DHW"]], regional_se = sqrt(v[1, 1]),
                                  global_slope = g_slope, global_se = g_se)
}
comparison <- bind_rows(comparison)
comparison$z_diff <- with(comparison, (regional_slope - global_slope) / sqrt(regional_se^2 + global_se^2))
print(comparison, digits = 3)
write.csv(comparison, paste0(out_dir, "regional_comparison.csv"), row.names = FALSE)

#### Out-of-sample comparison: repeated random k-fold CV ####
# Folds are random over observations so held-out rows mostly have estimated FEs
# (unseen FE levels give NA predictions and are dropped). Global model is refit on
# all data minus the held-out fold; regional model on the region minus the fold.
# Regional fits also get region-specific year FEs, so two pooled models with matched FEs
# separate the gain from regional slopes vs regional year effects:
#   global_regyear:  global DHW + DHW:abs_lat slope, region^Date_Year FE
#   pooled_regslope: region-specific DHW slopes,     region^Date_Year FE
# region_fit: regions with their own slopes; all remaining data pooled as "Other"
DF$region_fit <- ifelse(DF$region %in% comparison$region, DF$region, "Other")
fml_global_regyear  <- Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + region_fit^Date_Year + Ecoregion_Name^Date_Month
fml_pooled_regslope <- Percent_Bleached ~ DHW:i(region_fit) | Site_ID + region_fit^Date_Year + Ecoregion_Name^Date_Month

k <- 5; n_rep <- 10
cv <- list()
for (rep in seq_len(n_rep)) {
  set.seed(rep)
  DF$fold <- sample(rep(seq_len(k), length.out = nrow(DF)))
  for (f in seq_len(k)) {
    train <- DF[DF$fold != f, ]; test <- DF[DF$fold == f, ]
    mg  <- feols(fml_global, data = train, notes = FALSE)
    pg  <- predict(mg, newdata = test)
    mgy <- feols(fml_global_regyear, data = train, notes = FALSE)
    pgy <- predict(mgy, newdata = test)
    mps <- feols(fml_pooled_regslope, data = train, notes = FALSE)
    pps <- predict(mps, newdata = test)
    for (reg in comparison$region) {
      idx <- test$region == reg
      mr  <- try(feols(fml_regional, data = train[train$region == reg, ], notes = FALSE), silent = TRUE)
      if (inherits(mr, "try-error")) next
      pr  <- predict(mr, newdata = test[idx, ])
      ok  <- !is.na(pr) & !is.na(pg[idx]) & !is.na(pgy[idx]) & !is.na(pps[idx])
      y   <- test$Percent_Bleached[idx][ok]
      rmse <- function(p) sqrt(mean((y - p)^2))
      cv[[length(cv) + 1]] <- data.frame(region = reg, rep = rep, fold = f, n = sum(ok),
                                         rmse_regional        = rmse(pr[ok]),
                                         rmse_global          = rmse(pg[idx][ok]),
                                         rmse_global_regyear  = rmse(pgy[idx][ok]),
                                         rmse_pooled_regslope = rmse(pps[idx][ok]))
    }
  }
}
cv <- bind_rows(cv)
write.csv(cv, paste0(out_dir, "regional_cv.csv"), row.names = FALSE)
print(cv %>% group_by(region) %>%
        summarise(frac_folds_regional_better = mean(rmse_regional < rmse_global),
                  frac_folds_regslope_better = mean(rmse_pooled_regslope < rmse_global_regyear),
                  rmse_regional = weighted.mean(rmse_regional, n),
                  rmse_global = weighted.mean(rmse_global, n),
                  rmse_global_regyear = weighted.mean(rmse_global_regyear, n),
                  rmse_pooled_regslope = weighted.mean(rmse_pooled_regslope, n), n = sum(n)),
      digits = 3)
