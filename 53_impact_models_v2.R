### 53_impact_models_v2.R  (Plan Stage 3, step 2)
### Impact models of the new baseline (Coracle Population surveys, extravars file, + GBR transects, RHIS and aerial
### surveys of gbr_external 04/05, Hawaii HCBC surveys of hawaii_external/04), fixed effects Site_ID + Date_Year + Ecoregion_Name^Date_Month (as 07), regions from
### data/impact_regions.csv (63) via each survey's forecast location (the same table impact.py uses to apply the models). Specifications (user decisions, PLAN_aerial_baseline.md checkpoint 2):
###   v2_mixed  (main; forms revised 2026-10-30, see specs below): GBR and global sigmoid  f = A / (1 + exp(-(DHW - x0) / s))  (fixest feNmlm, gaussian; 0 <= A <= 100:
###             heat-driven bleaching cannot exceed 100%, binding only for the GBR fit without 2017); Caribbean,
###             other coral reef provinces as in specs below; global = reference
###   v2_linear (sensitivity): linear DHW-only in all coral reef provinces and globally
### Heat-driven bleaching (zero-DHW baseline) = f(DHW) - f(0); with fixed effects = f(DHW) + FE (impact.py).
### For each specification and model: full fit and leave-one-year-out refits (each panel year left out once).
### Standard errors of the full fits (draws around the LOYO estimates use these, as 41): Conley 200 km (global and
### regional, symmetrised), GBR clustered by survey year (as gbr_external 06).
### Outputs (model_outputs/<spec>/): params.csv (model, form, held_out = "full" or year, n_used, b | A, x0, s),
###   vcov_<model>.csv, fixed_effects.csv.gz (model, held_out, fe, level, value; for 44-style baselines)
### Run locally (gbr_external 04/05 outputs needed).

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "~/Documents/projects/Coracle_forecast/model_outputs/"
gx          <- "~/Documents/projects/Coracle_forecast/gbr_external/data/"
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"))
S <- read.csv(paste0(gx, "coracle_additions_surveys.csv"))
D <- read.csv(paste0(gx, "coracle_additions_dhw.csv"))
S$DHW <- D$dhw[match(S$source_id, D$source_id)]
# Post-peak rule of additions_utils.py (user 2026-10-30, all surveys outside the Coracle panel): keep of gbr_external/05
S <- S[as.logical(D$keep[match(S$source_id, D$source_id)]) %in% TRUE, ]
DF$coord_id <- read.csv("~/Documents/projects/Coracle_forecast/data/sites_map.csv")$coord_id[
  match(DF$Site_ID, read.csv("~/Documents/projects/Coracle_forecast/data/sites_map.csv")$Site_ID)]
cols <- c("Site_ID", "Latitude_Degrees", "Longitude_Degrees", "Date_Year", "Date_Month", "Percent_Bleached",
          "Ecoregion_Name", "Realm_Name", "DHW", "coord_id")
# Additions of hawaii_external, nwpacific_external, Atlantic_external, noaa_crw_external and mermaid_topup (user
# 2026-10-30; panel_additions.R, data_sources_search.md)
source("~/Documents/projects/Coracle_forecast/panel_additions.R")
Ad <- panel_additions(cols)
DF$dataset <- paste0("Coracle_", DF$Source)
S$dataset <- paste0("gbr_external_", S$survey_type)
Ad$dataset <- Ad$addition
base <- bind_rows(DF[, c(cols, "dataset")], S[, c(cols, "dataset")], Ad[, c(cols, "dataset")]) %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year), !is.na(Date_Month), !is.na(Ecoregion_Name))
# Targeted exclusions (65, data/excluded_surveys.csv; user decision 2026-10-29, reasons in data_exclusions.txt): Tanzania
# July-November 2024 post-peak mortality surveys, Madagascar 2016 MERMAID surveys without a pale category
X <- read.csv("~/Documents/projects/Coracle_forecast/data/excluded_surveys.csv")
drop <- paste(base$Site_ID, base$Date_Year, base$Date_Month) %in% paste(X$Site_ID, X$Date_Year, X$Date_Month) & base$Site_ID < 900000
cat("Excluded surveys (65):", sum(drop), "\n")
base <- base[!drop, ]

# Regions (user decisions 2026-10-29/30): one definition for fitting and application, data/impact_regions.csv (63; groups
# of MEOW provinces) via each survey's forecast location (Coracle sites: data/sites_map.csv; new GBR surveys: own
# coord_id); impact.py applies the models with the same table
pr <- "~/Documents/projects/Coracle_forecast/data/"
sm <- read.csv(paste0(pr, "sites_map.csv"))
loc <- read.csv(paste0(pr, "location_regions.csv"))
ir <- read.csv(paste0(pr, "impact_regions.csv"))
base$region <- ir$impact_region[match(loc$ECOREGION[match(base$coord_id, loc$coord_id)], ir$ECOREGION)]
stopifnot(!any(is.na(base$region)))
cat("New baseline:", nrow(base), "surveys\n"); print(table(base$region))
# Benchmark bleaching dataset (user 2026-10-30): the exact sample of the v2 impact models, one row per survey (site-month),
# with its source (dataset), forecast location and coral reef province -> data/benchmark_bleaching_panel_v2.csv
# Check (review_external_additions.txt): no literal copies (same year-month, within 5 km, % within 0.5) between an
# addition and any other source in the panel
src <- ifelse(grepl("^Coracle_", base$dataset), "Coracle", ifelse(grepl("^gbr_external", base$dataset), "gbr_external", base$dataset))
cp <- inner_join(data.frame(i = seq_len(nrow(base)), s = src, y = base$Date_Year, m = base$Date_Month, la = base$Latitude_Degrees,
                            lo = base$Longitude_Degrees, p = base$Percent_Bleached),
                 data.frame(j = seq_len(nrow(base)), s2 = src, y = base$Date_Year, m = base$Date_Month, la2 = base$Latitude_Degrees,
                            lo2 = base$Longitude_Degrees, p2 = base$Percent_Bleached), by = c("y", "m"), relationship = "many-to-many") %>%
  filter(i < j, s != s2, s != "Coracle" | s2 != "Coracle", abs(p - p2) < 0.6) %>%
  mutate(km = 111.2 * sqrt((la - la2)^2 + (((lo - lo2 + 180) %% 360 - 180) * cos(la * pi / 180))^2)) %>% filter(km <= 5)
cat("Literal copies between sources in the panel:", nrow(cp), "\n"); if (nrow(cp)) print(table(paste(cp$s, cp$s2)))
write.csv(base, paste0(pr, "benchmark_bleaching_panel_v2.csv"), row.names = FALSE)
print(table(base$dataset))

regions <- c("Caribbean", "Coral_Triangle", "Western_Indian_Ocean", "GBR", "Central_Pacific", "Red_Sea", "NW_Pacific")
model_regions <- list()
# v2_mixed forms (user 2026-10-30, after 67/68 with all survey additions): sigmoid where Delta BIC favours it and the bins
# show flattening or a slow start (GBR, NW Pacific, Western Indian Ocean; Coral Triangle, by the same rule, after its two
# parts were rejoined, user 2026-11-06: Delta BIC -39 in 67, both parts were sigmoid); linear elsewhere
specs <- list(v2_mixed  = c(Global = "sigmoid", Caribbean = "linear", Coral_Triangle = "sigmoid",
                            Western_Indian_Ocean = "sigmoid", GBR = "sigmoid", Central_Pacific = "linear", Red_Sea = "linear",
                            NW_Pacific = "sigmoid"),
              v2_linear = c(Global = "linear", setNames(rep("linear", length(regions)), regions)))
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"

vc <- function(m, model) {
  if (model == "GBR") return(vcov(m, cluster = ~Date_Year))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V)) V <- (V + t(V)) / 2
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V))) return(V)
  # Conley matrix not positive definite (e.g. sigmoid fits of small regions): clustered by survey year, as 67
  cat("  ", model, ": Conley vcov not positive definite, year clusters\n")
  vcov(m, cluster = ~Date_Year)
}
source("~/Documents/projects/Coracle_forecast/sigmoid_fit.R")   # fit_sigmoid(d, fe_rhs, start): profile-grid starts
get_par <- function(m) { b <- coef(m); if ("A" %in% names(b)) b else c(A = 100, b) }
fit_one <- function(d, form, start = NULL) {
  if (form == "linear") feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
  else fit_sigmoid(d, fe_rhs, start)
}
par_row <- function(m, form) {
  b <- coef(m)
  if (form == "linear") data.frame(b = b[["DHW"]], A = NA, x0 = NA, s = NA)
  else { b <- get_par(m); data.frame(b = NA, A = b[["A"]], x0 = b[["x0"]], s = b[["s"]]) }
}
fe_table <- function(m, model, label, d) {
  # fixef() fails for feNmlm fits (fixest 0.14.2): at the fitted (A, x0, s) the fixed effects are the least-squares
  # projection of y - f(DHW) on the fixed effects, so they are recovered with feols on that residual
  if (all(c("x0", "s") %in% names(coef(m)))) {
    b <- get_par(m)
    u <- d[obs(m), ]
    u$y_adj <- u$Percent_Bleached - b[["A"]] / (1 + exp(-(u$DHW - b[["x0"]]) / b[["s"]]))
    m <- feols(as.formula(paste("y_adj ~ 1", fe_rhs)), data = u, notes = FALSE)
  }
  f <- fixef(m)
  bind_rows(lapply(names(f), function(k) data.frame(model = model, held_out = label, fe = k, level = names(f[[k]]),
                                                    value = as.numeric(f[[k]]))))
}

years <- sort(unique(base$Date_Year))
for (spec in names(specs)) {
  dir.create(paste0(out_dir, spec), showWarnings = FALSE)
  P <- list(); FE <- list()
  for (model in names(specs[[spec]])) {
    form <- specs[[spec]][[model]]
    d <- if (model == "Global") base else base %>% filter(region %in% (if (is.null(model_regions[[model]])) model else model_regions[[model]]))
    m <- fit_one(d, form)
    V <- vc(m, model)
    if (form == "sigmoid" && !("A" %in% colnames(V))) {
      # A at its bound of 100 (fitted with A fixed): zero variance for A, so draws keep A = 100 (impact.py reads A, x0, s)
      V <- rbind(cbind(A = 0, V), A = 0)[c("A", rownames(V)), c("A", colnames(V))]
    }
    write.csv(V, paste0(out_dir, spec, "/vcov_", model, ".csv"))
    P[[length(P) + 1]] <- cbind(data.frame(model = model, form = form, held_out = "full", n_used = nobs(m)), par_row(m, form))
    FE[[length(FE) + 1]] <- fe_table(m, model, "full", d)
    start <- if (form == "sigmoid") get_par(m)[c("A", "x0", "s")] else NULL
    cat(sprintf("%-10s %-15s %-8s n=%5d  %s  SE %s\n", spec, model, form, nobs(m),
                paste(names(coef(m)), round(coef(m), 3), collapse = " "), paste(round(sqrt(diag(V)), 3), collapse = " ")))
    for (y in years) {
      dy <- d %>% filter(Date_Year != y)
      if (nrow(dy) == nrow(d)) next   # year absent from this model's data: the full fit applies (impact.py)
      my <- fit_one(dy, form, start)
      P[[length(P) + 1]] <- cbind(data.frame(model = model, form = form, held_out = as.character(y), n_used = nobs(my)), par_row(my, form))
      FE[[length(FE) + 1]] <- fe_table(my, model, as.character(y), dy)
    }
  }
  P <- bind_rows(P)
  write.csv(P, paste0(out_dir, spec, "/params.csv"), row.names = FALSE)
  write.csv(bind_rows(FE), gzfile(paste0(out_dir, spec, "/fixed_effects.csv.gz")), row.names = FALSE)
  cat("Saved", spec, ":", nrow(P), "fits\n")
  print(P %>% group_by(model, form) %>% summarise(n_fits = n(), b_range = paste(round(range(b), 2), collapse = " to "),
                                                  x0_range = paste(round(range(x0), 2), collapse = " to "), .groups = "drop"))
}
write.csv(base %>% distinct(Ecoregion_Name, Realm_Name, region), paste0(out_dir, "v2_mixed/ecoregion_region.csv"), row.names = FALSE)
