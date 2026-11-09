### 23_thermal_interaction.R  (Plan Stage 2a follow-up)
### Does thermal history explain the variation in bleaching sensitivity more consistently than |latitude|, across and
### within regions? Global specification with alternative interaction variables:
###   Percent_Bleached ~ DHW + DHW:z | Site_ID + Date_Year + Ecoregion_Name^Date_Month
### z = |latitude|, DHW SD 1985-2004 or hotspot SD 1985-2004 (Coracle 08_additional_DHW_variables.py; Coracle surveys:
### extravars columns DHW_1985-2005_std / hotspot_1985-2005_std; new GBR surveys: same recipe at the nearest forecast
### location, 22), each standardised over the surveys of the new baseline (coefficient = change of the DHW slope per SD).
### Samples: new baseline (global, region-balanced weights, each of the 8 regions), Coracle (global, for reference).
### Standard errors as 18 (Conley 200 km; fallback year cluster / robust); GBR regional fits clustered by year (as 06).
### Output: data/model_outputs/thermal_interaction.csv. Run from inside bleaching_additions/exploratory/gbr/ after 22 (output copied back).

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "data/model_outputs/"
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"),
               check.names = FALSE)
DF$survey_source <- "Coracle"
DF$dhw_std <- DF[["DHW_1985-2005_std"]]
DF$hotspot_std <- DF[["hotspot_1985-2005_std"]]
S <- read.csv("../../data/gbr/coracle_additions_surveys.csv")
D <- read.csv("../../data/gbr/coracle_additions_dhw.csv")
S$DHW <- D$dhw[match(S$source_id, D$source_id)]
S$survey_source <- S$survey_type
TH <- read.csv("data/thermal_history.csv")
S$dhw_std <- TH$dhw_std[match(S$coord_id, TH$coord_id)]
S$hotspot_std <- TH$hotspot_std[match(S$coord_id, TH$coord_id)]

cols <- c("Site_ID", "Latitude_Degrees", "Longitude_Degrees", "Date_Year", "Date_Month", "Percent_Bleached",
          "Ecoregion_Name", "Realm_Name", "DHW", "survey_source", "dhw_std", "hotspot_std")
prep <- function(d) {
  d <- d[, cols]
  d$abs_lat <- abs(d$Latitude_Degrees)
  d %>% filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year),
               !is.na(Date_Month), !is.na(Ecoregion_Name), !is.na(dhw_std), !is.na(hotspot_std))
}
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

base    <- with_region(bind_rows(prep(DF), prep(S)))
coracle <- with_region(prep(DF))
vars <- c(abs_lat = "|latitude|", dhw_std = "DHW SD 1985-2004", hotspot_std = "Hotspot SD 1985-2004")
ref <- sapply(names(vars), function(v) c(mean = mean(base[[v]]), sd = sd(base[[v]])))
cat("Standardisation (new baseline surveys):\n"); print(ref)
cat("Correlation between the variables (surveys):\n"); print(round(cor(base[, names(vars)]), 2))
zs <- function(d) { for (v in names(vars)) d[[paste0("z_", v)]] <- (d[[v]] - ref["mean", v]) / ref["sd", v]; d }
base <- zs(base); coracle <- zs(coracle)

vc <- function(m, d, year_cl) {
  if (year_cl) return(list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster"))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
    return(list(V = V, method = "conley200"))
  if (length(unique(d$Date_Year[obs(m)])) >= 5) return(list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster"))
  list(V = vcov(m, vcov = "hetero"), method = "hetero")
}
rows <- list()
fit <- function(d, sample, region, v, weights = NULL) {
  z <- paste0("z_", v)
  m <- tryCatch(feols(as.formula(paste0("Percent_Bleached ~ DHW + DHW:", z, " | Site_ID + Date_Year + Ecoregion_Name^Date_Month")),
                      data = d, weights = weights, notes = FALSE), error = function(e) NULL)
  term <- paste0("DHW:", z)
  if (is.null(m) || !term %in% names(coef(m))) return(invisible(NULL))
  vv <- vc(m, d, region == "GBR")
  used <- d[obs(m), ]
  rows[[length(rows) + 1]] <<- data.frame(sample = sample, region = region, variable = v, n_used = nobs(m),
    z_min = min(used[[z]]), z_max = max(used[[z]]), z_sd = sd(used[[z]]),
    b_DHW = coef(m)[["DHW"]], se_DHW = sqrt(vv$V["DHW", "DHW"]), b_int = coef(m)[[term]], se_int = sqrt(vv$V[term, term]),
    r2_within = fitstat(m, "wr2")[[1]], se_method = vv$method)
  cat(sprintf("%-13s %-22s %-12s n=%5d  DHW:z %7.3f (%.3f)  z range %5.2f-%5.2f  %s\n", sample, region, v, nobs(m),
              coef(m)[[term]], sqrt(vv$V[term, term]), min(used[[z]]), max(used[[z]]), vv$method))
}
for (v in names(vars)) {
  fit(coracle, "Coracle", "Global", v)
  fit(base, "New baseline", "Global", v)
  w <- 1 / table(base$region)[base$region]
  fit(base, "New baseline", "Global (region-balanced)", v, weights = as.numeric(w) * nrow(base) / sum(w))
  for (reg in sort(unique(base$region))) fit(base %>% filter(region == reg), "New baseline", reg, v)
}
R <- bind_rows(rows)
rownames(R) <- NULL
write.csv(R, paste0(out_dir, "thermal_interaction.csv"), row.names = FALSE)
cat("Saved", paste0(out_dir, "thermal_interaction.csv"), "\n")
