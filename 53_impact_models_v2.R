### 53_impact_models_v2.R  (Plan Stage 3, step 2)
### Impact models of the new baseline (Coracle Population surveys, extravars file, + GBR transects, RHIS and aerial
### surveys of gbr_external 04/05, Hawaii HCBC surveys of hawaii_external/04), fixed effects Site_ID + Date_Year + Ecoregion_Name^Date_Month (as 07), regions from
### data/impact_regions.csv (63) via each survey's forecast location (the same table impact.py uses to apply the models). Specifications (user decisions, PLAN_aerial_baseline.md checkpoint 2):
###   v2_mixed  (main): GBR and global sigmoid  f = A / (1 + exp(-(DHW - x0) / s))  (fixest feNmlm, gaussian; 0 <= A <= 100:
###             heat-driven bleaching cannot exceed 100%, binding only for the GBR fit without 2017); Caribbean,
###             Coral Triangle, East Africa, SW Pacific, Red Sea linear  f = b DHW; global = fallback for the other regions
###   v2_linear (sensitivity): linear DHW-only in all seven regions and globally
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
DF$coord_id <- read.csv("~/Documents/projects/Coracle_forecast/data/sites_map.csv")$coord_id[
  match(DF$Site_ID, read.csv("~/Documents/projects/Coracle_forecast/data/sites_map.csv")$Site_ID)]
cols <- c("Site_ID", "Latitude_Degrees", "Longitude_Degrees", "Date_Year", "Date_Month", "Percent_Bleached",
          "Ecoregion_Name", "Realm_Name", "DHW", "coord_id")
# Hawaii Coral Bleaching Collaborative 2014/2015/2019 additions (hawaii_external/04, user 2026-10-30): kept site-months
Hw <- read.csv(paste0("~/Documents/projects/Coracle_forecast/", "hawaii_external/data/hawaii_additions_surveys.csv"))
Hw <- Hw[as.logical(Hw$keep), ]
cat("Hawaii additions:", nrow(Hw), "site-months\n")
base <- bind_rows(DF[, cols], S[, cols], Hw[, cols]) %>%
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

regions <- c("Caribbean", "Coral_Triangle_S", "Coral_Triangle_NE", "Western_Indian_Ocean", "GBR", "SW_Pacific", "Red_Sea", "NW_Pacific")
model_regions <- list()
specs <- list(v2_mixed  = c(Global = "sigmoid", Caribbean = "linear", Coral_Triangle_S = "linear", Coral_Triangle_NE = "linear", Western_Indian_Ocean = "linear",
                            GBR = "sigmoid", SW_Pacific = "linear", Red_Sea = "linear", NW_Pacific = "linear"),
              v2_linear = c(Global = "linear", setNames(rep("linear", length(regions)), regions)))
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"

vc <- function(m, model) {
  if (model == "GBR") return(vcov(m, cluster = ~Date_Year))
  V <- suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200, distance = "spherical"))
  V <- (V + t(V)) / 2
  stopifnot(min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
  V
}
fit_sigmoid <- function(d, start = NULL) {
  starts <- if (is.null(start)) expand.grid(A = c(40, 70, 100), x0 = c(3, 5, 8), s = c(1, 2, 3)) else as.data.frame(as.list(start))
  best <- NULL
  for (i in seq_len(nrow(starts))) {
    m <- tryCatch(feNmlm(as.formula(paste("Percent_Bleached ~ 0", fe_rhs)), data = d, family = "gaussian",
                         NL.fml = ~ A / (1 + exp(-(DHW - x0) / s)), NL.start = as.list(starts[i, ]),
                         lower = list(A = 0, s = 0.1), upper = list(A = 100), notes = FALSE), error = function(e) NULL)
    if (!is.null(m) && (is.null(best) || logLik(m) > logLik(best))) best <- m
  }
  if (is.null(best) && !is.null(start)) best <- fit_sigmoid(d)
  if (is.null(best)) {
    # A at its bound of 100 (bounded optimisation fails there): fit x0 and s with A fixed
    for (i in seq_len(nrow(starts))) {
      m <- tryCatch(feNmlm(as.formula(paste("Percent_Bleached ~ 0", fe_rhs)), data = d, family = "gaussian",
                           NL.fml = ~ 100 / (1 + exp(-(DHW - x0) / s)), NL.start = as.list(starts[i, c("x0", "s")]),
                           lower = list(s = 0.1), notes = FALSE), error = function(e) NULL)
      if (!is.null(m) && (is.null(best) || logLik(m) > logLik(best))) best <- m
    }
    cat("  A fixed at 100\n")
  }
  best
}
get_par <- function(m) { b <- coef(m); if ("A" %in% names(b)) b else c(A = 100, b) }
fit_one <- function(d, form, start = NULL) {
  if (form == "linear") feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
  else fit_sigmoid(d, start)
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
