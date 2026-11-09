### 06_impact_models_additions.R  (EXPLORATORY)
### Re-estimates the global and regional impact models of 07_regional_impact_models.R with the new GBR surveys at
### same-type repeat sites (04/05) added to the Coracle panel. Variants:
###   coracle            Coracle baseline only (extravars file; close to 07, which uses the panel file)
###   plus_transect      + transect surveys
###   plus_transect_rhis + transect and RHIS surveys
###   plus_transect_rhis_aerial + transect, RHIS and aerial reef scores (exploratory)
### New surveys: Bleaching_Level Population, own Site_IDs (>= 900000), one per site-month (04), ecoregions mapped to
### Coracle's names (04), DHW = observed CoralTemp monthly max at the nearest forecast location (05).
### Standard errors (decided with the user): Conley 200 km for the global model and the regional models (residual
### correlation decays by ~200 km in Coracle's tests), except the GBR regional model, which is clustered by survey year
### in every variant (Conley is not positive definite for the GBR fits with the new data at 200-500 km, and ecoregion
### clustering has only 2 clusters there). se_method records the choice.
### Outputs (data/model_outputs/<variant>/): global_linear_lat_coefs.csv, global_linear_lat_vcov.csv,
###   regional_comparison.csv (as 07), panel.csv (data used: region, DHW, survey source);
###   data/model_outputs/summary.csv (coefficients of all variants)
### Run from inside bleaching_additions/exploratory/gbr/: Rscript 06_impact_models_additions.R

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
stopifnot(file.exists(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv")))
out_dir     <- "data/model_outputs/"

# Baseline (user decision): Coracle's Population-level surveys incl. singleton sites, the _extravars file (10,897 surveys;
# = all-levels Population rows + MERMAID). Its fit uses 8,308 surveys vs 6,897 for the panel file (944 non-singleton
# surveys are not in the panel); global DHW 3.89 vs 3.82, DHW:abs_lat -0.130 in both.
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"))
DF <- DF %>% mutate(survey_source = "Coracle")
S <- read.csv("../../data/gbr/coracle_additions_surveys.csv")
D <- read.csv("../../data/gbr/coracle_additions_dhw.csv")
S$DHW <- D$dhw[match(S$source_id, D$source_id)]
S$survey_source <- S$survey_type

cols <- c("Site_ID", "Latitude_Degrees", "Longitude_Degrees", "Date_Year", "Date_Month", "Percent_Bleached",
          "Ecoregion_Name", "Realm_Name", "DHW", "survey_source")
prep <- function(d) {
  d <- d[, cols]
  d$abs_lat <- abs(d$Latitude_Degrees)
  d %>% filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year),
               !is.na(Date_Month), !is.na(Ecoregion_Name))
}

# Regions as in 07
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

fml_global   <- Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month
fml_regional <- Percent_Bleached ~ DHW | Site_ID + Date_Year + Ecoregion_Name^Date_Month
# Conley 200 km as 07 (stops if the matrix is not positive definite); GBR regional model: clustered by survey year
conley <- function(m) {
  V <- suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200, distance = "spherical"))
  stopifnot(min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
  attr(V, "se_method") <- "conley200"
  V
}
year_cluster <- function(m) { V <- vcov(m, cluster = ~Date_Year); attr(V, "se_method") <- "year_cluster"; V }
regions <- c("Caribbean", "Coral_Triangle", "East_Africa", "GBR", "SW_Pacific")

variants <- list(coracle            = prep(DF),
                 plus_transect      = bind_rows(prep(DF), prep(S[S$survey_type == "transect", ])),
                 plus_transect_rhis = bind_rows(prep(DF), prep(S[S$survey_type %in% c("transect", "rhis"), ])),
                 plus_transect_rhis_aerial = bind_rows(prep(DF), prep(S)))
summary_rows <- list()
for (v in names(variants)) {
  d <- variants[[v]]
  d$region <- assign_region(d$Ecoregion_Name, d$Realm_Name)
  dir.create(paste0(out_dir, v), recursive = TRUE, showWarnings = FALSE)
  m_global <- feols(fml_global, data = d, notes = FALSE)
  v_global <- conley(m_global)
  cat(sprintf("\n==== %s: global (n = %d, used %d) ====\n", v, nrow(d), nobs(m_global))); print(summary(m_global, v_global))
  write.csv(data.frame(x = coef(m_global)), paste0(out_dir, v, "/global_linear_lat_coefs.csv"))
  write.csv(v_global, paste0(out_dir, v, "/global_linear_lat_vcov.csv"))
  summary_rows[[length(summary_rows) + 1]] <- data.frame(variant = v, model = "global", n = nrow(d), n_used = nobs(m_global),
    term = names(coef(m_global)), estimate = coef(m_global), se = sqrt(diag(v_global)), se_method = attr(v_global, "se_method"))
  comparison <- list()
  for (reg in regions) {
    sub <- d %>% filter(region == reg)
    m <- feols(fml_regional, data = sub, notes = FALSE)
    vr <- if (reg == "GBR") year_cluster(m) else conley(m)
    lat_bar <- mean(sub$abs_lat)
    g <- c(1, lat_bar)
    comparison[[reg]] <- data.frame(region = reg, n = nrow(sub), n_used = nobs(m), mean_abs_lat = lat_bar,
                                    regional_slope = coef(m)[["DHW"]], regional_se = sqrt(vr[1, 1]),
                                    global_slope = sum(g * coef(m_global)),
                                    global_se = sqrt(as.numeric(t(g) %*% v_global %*% g)), se_method = attr(vr, "se_method"))
    summary_rows[[length(summary_rows) + 1]] <- data.frame(variant = v, model = reg, n = nrow(sub), n_used = nobs(m),
      term = "DHW", estimate = coef(m)[["DHW"]], se = sqrt(vr[1, 1]), se_method = attr(vr, "se_method"))
  }
  comparison <- bind_rows(comparison)
  print(comparison, digits = 3)
  write.csv(comparison, paste0(out_dir, v, "/regional_comparison.csv"), row.names = FALSE)
  write.csv(d %>% select(region, Ecoregion_Name, DHW, Percent_Bleached, survey_source),
            paste0(out_dir, v, "/panel.csv"), row.names = FALSE)
}
S_all <- bind_rows(summary_rows)
rownames(S_all) <- NULL
print(S_all, digits = 3)
write.csv(S_all, paste0(out_dir, "summary.csv"), row.names = FALSE)

# GBR sample sizes per variant and survey source
for (v in names(variants)) {
  d <- variants[[v]]
  d$region <- assign_region(d$Ecoregion_Name, d$Realm_Name)
  cat(v, "\n"); print(table(d$region[d$region %in% c("GBR", "SW_Pacific")], d$survey_source[d$region %in% c("GBR", "SW_Pacific")]))
}
