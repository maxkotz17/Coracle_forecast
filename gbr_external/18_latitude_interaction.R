### 18_latitude_interaction.R  (Plan Stage 2a)
### Is the DHW x |latitude| interaction of the global impact model a cross-region contrast, and does it survive within
### regions / ecoregions? The global specification (Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year +
### Ecoregion_Name^Date_Month) is fitted to:
###   A  global samples: Coracle (extravars, as 06) and the new baseline (Coracle + GBR transects, RHIS, aerial; 04/05),
###      each with and without the GBR, with region-balanced weights (each region the same total weight) and
###      leaving out one region at a time
###   B  each region (06's regions); GBR also per data step and aerial / in-water only
###   C  each ecoregion with >= 200 surveys used and a latitude range >= 3 deg (new baseline)
###   D  aerial sensitivities on the new baseline: in-water-calibrated aerial % (15: aerial classes 30-60 / >60 set to the
###      in-water medians 34.4 / 62.7, 2020 classes 4 / 5 scaled alike to 58.8 / 74.0, linear in between; classes <= 30
###      unchanged) and aerial reefs <= 10 km (13)
### Standard errors: Conley 200 km (as 06); where that matrix is not positive definite, clustered by survey year (>= 5
### years), else heteroskedasticity-robust; se_method records the choice.
### Output: data/model_outputs/latitude_interaction.csv. Run from inside gbr_external/ after 04/05 (and 13 for D).

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "data/model_outputs/"
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"))
DF$survey_source <- "Coracle"
S <- read.csv("data/coracle_additions_surveys.csv")
D <- read.csv("data/coracle_additions_dhw.csv")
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
# Regions as in 06 / 07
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
with_region <- function(d) { d$region <- assign_region(d$Ecoregion_Name, d$Realm_Name); d }

fml <- Percent_Bleached ~ DHW + DHW:abs_lat | Site_ID + Date_Year + Ecoregion_Name^Date_Month
vc <- function(m, d) {
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
    return(list(V = V, method = "conley200"))
  if (length(unique(d$Date_Year[obs(m)])) >= 5) return(list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster"))
  list(V = vcov(m, vcov = "hetero"), method = "hetero")
}
fit <- function(d, set, sample, weights = NULL) {
  m <- tryCatch(feols(fml, data = d, weights = weights, notes = FALSE), error = function(e) NULL)
  if (is.null(m) || !all(c("DHW", "DHW:abs_lat") %in% names(coef(m)))) return(NULL)
  v <- vc(m, d)
  b <- coef(m); V <- v$V[c("DHW", "DHW:abs_lat"), c("DHW", "DHW:abs_lat")]
  used <- d[obs(m), ]
  sl <- function(lat) { g <- c(1, lat); c(sum(g * b[c("DHW", "DHW:abs_lat")]), sqrt(as.numeric(t(g) %*% V %*% g))) }
  r <- data.frame(set = set, sample = sample, n = nrow(d), n_used = nobs(m), n_sites = length(unique(used$Site_ID)),
                  n_years = length(unique(used$Date_Year)), lat_min = min(used$abs_lat), lat_max = max(used$abs_lat),
                  b_DHW = b[["DHW"]], se_DHW = sqrt(V[1, 1]), b_int = b[["DHW:abs_lat"]], se_int = sqrt(V[2, 2]),
                  slope_mid = sl(mean(used$abs_lat))[1], se_slope_mid = sl(mean(used$abs_lat))[2],
                  mean_abs_lat = mean(used$abs_lat), se_method = v$method)
  cat(sprintf("%-28s %-40s n=%5d  DHW:lat %7.3f (%.3f)  lat %4.1f-%4.1f  %s\n", set, sample, r$n_used, r$b_int, r$se_int,
              r$lat_min, r$lat_max, r$se_method))
  r
}

coracle <- with_region(prep(DF))
base    <- with_region(bind_rows(prep(DF), prep(S)))
rows <- list()
add <- function(r) if (!is.null(r)) rows[[length(rows) + 1]] <<- r

# A: global samples
for (nm in c("Coracle", "New baseline")) {
  d <- if (nm == "Coracle") coracle else base
  add(fit(d, paste0("A ", nm), "all"))
  add(fit(d %>% filter(region != "GBR"), paste0("A ", nm), "without GBR"))
  w <- 1 / table(d$region)[d$region]
  add(fit(d, paste0("A ", nm), "region-balanced weights", weights = as.numeric(w) * nrow(d) / sum(w)))
  for (reg in sort(unique(d$region))) add(fit(d %>% filter(region != reg), paste0("A ", nm), paste("without", reg)))
}
# B: within regions (new baseline); GBR by data step and survey type
for (reg in sort(unique(base$region))) add(fit(base %>% filter(region == reg), "B region", reg))
gbr <- base %>% filter(region == "GBR")
add(fit(gbr %>% filter(survey_source == "Coracle"), "B GBR", "Coracle only"))
add(fit(gbr %>% filter(survey_source != "aerial"), "B GBR", "Coracle + transects + RHIS (in-water)"))
add(fit(gbr %>% filter(survey_source == "aerial"), "B GBR", "aerial only"))
# C: within ecoregions
eco <- base %>% group_by(Ecoregion_Name) %>% summarise(n = n(), range = max(abs_lat) - min(abs_lat)) %>%
  filter(n >= 200, range >= 3)
for (e in eco$Ecoregion_Name) {
  r <- fit(base %>% filter(Ecoregion_Name == e), "C ecoregion", e)
  if (!is.null(r) && r$n_used >= 200) add(r)
}
# D: aerial sensitivities
cal <- S
a <- cal$survey_type == "aerial"
cal$Percent_Bleached[a] <- approx(c(0, 5.5, 20.5, 45.5, 75.5, 80.5, 95), c(0, 5.5, 20.5, 34.4, 58.8, 62.7, 74.0),
                                  cal$Percent_Bleached[a], rule = 2)$y
d_cal <- with_region(bind_rows(prep(DF), prep(cal)))
add(fit(d_cal, "D aerial sensitivity", "in-water-calibrated aerial %"))
add(fit(d_cal %>% filter(region == "GBR"), "D aerial sensitivity", "GBR, in-water-calibrated aerial %"))
F <- read.csv("data/aerial_footprint.csv")
small <- S[S$survey_type != "aerial" | S$Site_ID %in% F$Site_ID[!is.na(F$max_dim_km) & F$max_dim_km <= 10], ]
d_small <- with_region(bind_rows(prep(DF), prep(small)))
add(fit(d_small, "D aerial sensitivity", "aerial reefs <= 10 km"))
add(fit(d_small %>% filter(region == "GBR"), "D aerial sensitivity", "GBR, aerial reefs <= 10 km"))

R <- bind_rows(rows)
rownames(R) <- NULL
write.csv(R, paste0(out_dir, "latitude_interaction.csv"), row.names = FALSE)
cat("Saved", paste0(out_dir, "latitude_interaction.csv"), "\n")
