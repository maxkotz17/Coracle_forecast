### 20_binned_models.R  (Plan Stage 2b)
### Non-parametric binned fixed-effects models (as Coracle 08_FE_binned_DHW_model.R): DHW bin dummies replace the linear
### DHW term, with 06's fixed effects (Site_ID + Date_Year + Ecoregion_Name^Date_Month), per sample:
###   global (Coracle, new baseline), each region of 06 (new baseline; the non-GBR regions are identical in Coracle up to
###   16 Coral Sea transect surveys), and the GBR for Coracle only and the new baseline
### Bins: 1 DHW wide to 8, then 8-10, 10-12, >= 12 for global and GBR; 0-1 (reference), 1-2, 2-4, 4-6, 6-8, >= 8 for the
### other regions; a bin with < 30 surveys is merged into the bin below. No latitude
### interaction (within-region slopes, 18); the global sample is also fitted with bin x |lat| as Coracle 08 (coefficients
### stored; not plotted). For comparison the linear DHW-only model on the same surveys: prediction relative to the
### reference bin = slope x (DHW - mean DHW of the reference bin).
### Standard errors: Conley 200 km (as 06); GBR clustered by survey year (as 06); fallback as 18.
### Bins: Coracle 08 used 0.5-DHW bins to 6 for the global panel; per region the data thin out quickly above ~4 DHW (most
### surveys are at 0-1 DHW), so bins widen with DHW and sparse bins are merged; 30 surveys per bin as a minimum for a
### stable bin mean after the fixed effects.
### Outputs: data/model_outputs/binned_models.csv (bin coefficients), data/model_outputs/binned_linear.csv (linear fits),
### data/model_outputs/binned_dhw.csv (DHW of the surveys used, for the histograms of 21).
### Usage: Rscript 20_binned_models.R [fine] (outputs with suffix _fine). Run from inside bleaching_additions/exploratory/gbr/ after 04/05.

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "data/model_outputs/"
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"))
DF$survey_source <- "Coracle"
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

# Bin schemes (user decision): fine bins (1 DHW to 8, then 8-10, 10-12, >= 12) for the global and GBR samples (enough
# data); coarse bins (0-1, 1-2, 2-4, 4-6, 6-8, >= 8) for the other regions; argument "fine": fine bins everywhere
edges_fine <- c(0:8, 10, 12, Inf)
edges_coarse <- c(0, 1, 2, 4, 6, 8, Inf)
all_fine <- "fine" %in% commandArgs(trailingOnly = TRUE)
suffix <- if (all_fine) "_fine" else ""
make_bins <- function(dhw, edges) {
  e <- edges
  repeat {
    b <- cut(dhw, e, right = FALSE, labels = paste0("bin", seq_len(length(e) - 1)))
    n <- table(b)
    k <- which(n < 30)
    k <- k[k > 1]
    if (length(k) == 0) return(list(bin = b, edges = e))
    e <- e[-(max(k))]   # merge the highest sparse bin into the bin below
  }
}
vc <- function(m, d, year_cl) {
  if (year_cl) return(list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster"))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
    return(list(V = V, method = "conley200"))
  list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster")
}
fe <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"
bins_out <- list(); lin_out <- list(); dhw_out <- list()
fit <- function(d, sample, region, lat_int = FALSE) {
  B <- make_bins(d$DHW, if (all_fine || region %in% c("Global", "GBR")) edges_fine else edges_coarse)
  d$DHW_bin <- B$bin
  ref <- levels(d$DHW_bin)[1]
  r <- paste0('ref = "', ref, '"')
  rhs <- if (lat_int) paste0("i(DHW_bin, ", r, ") + i(DHW_bin, abs_lat, ", r, ")") else paste0("i(DHW_bin, ", r, ")")
  m <- feols(as.formula(paste("Percent_Bleached ~", rhs, fe)), data = d, notes = FALSE)
  v <- vc(m, d, region == "GBR")
  used <- d[obs(m), ]
  b <- coef(m); se <- sqrt(diag(v$V))
  lv <- levels(d$DHW_bin)
  for (k in seq_along(lv)) {
    nm <- paste0("DHW_bin::", lv[k])
    bins_out[[length(bins_out) + 1]] <<- data.frame(sample = sample, region = region, lat_int = lat_int,
      bin = paste0("[", B$edges[k], ",", B$edges[k + 1], ")"),
      lo = B$edges[k], hi = B$edges[k + 1], n_bin = sum(used$DHW_bin == lv[k]),
      dhw_mean = mean(used$DHW[used$DHW_bin == lv[k]]),
      estimate = if (k == 1) 0 else unname(b[nm]), se = if (k == 1) 0 else unname(se[nm]), se_method = v$method)
  }
  if (!lat_int) dhw_out[[length(dhw_out) + 1]] <<- data.frame(sample = sample, region = region, DHW = used$DHW)
  if (!lat_int) {
    ml <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe)), data = used, notes = FALSE)
    vl <- vc(ml, used, region == "GBR")
    lin_out[[length(lin_out) + 1]] <<- data.frame(sample = sample, region = region, n_used = nobs(ml),
      slope = coef(ml)[["DHW"]], se = sqrt(vl$V[1, 1]), ref_dhw = mean(used$DHW[used$DHW_bin == ref]), se_method = vl$method)
  }
  cat(sprintf("%-14s %-22s lat_int=%-5s n=%5d bins=%s\n", sample, region, lat_int, nobs(m), paste(lv, collapse = " ")))
}

coracle <- with_region(prep(DF))
base    <- with_region(bind_rows(prep(DF), prep(S)))
fit(coracle, "Coracle", "Global")
fit(base, "New baseline", "Global")
fit(coracle, "Coracle", "Global", lat_int = TRUE)
fit(base, "New baseline", "Global", lat_int = TRUE)
for (reg in setdiff(sort(unique(base$region)), "GBR"))
  tryCatch(fit(base %>% filter(region == reg), "New baseline", reg), error = function(e) cat("skipped", reg, "(no estimable bins)\n"))
gbr <- base %>% filter(region == "GBR")
fit(gbr %>% filter(survey_source == "Coracle"), "Coracle", "GBR")
fit(gbr, "New baseline", "GBR")
write.csv(bind_rows(bins_out), paste0(out_dir, "binned_models", suffix, ".csv"), row.names = FALSE)
write.csv(bind_rows(lin_out), paste0(out_dir, "binned_linear", suffix, ".csv"), row.names = FALSE)
write.csv(bind_rows(dhw_out), paste0(out_dir, "binned_dhw", suffix, ".csv"), row.names = FALSE)
cat("Saved binned_models.csv, binned_linear.csv\n")
