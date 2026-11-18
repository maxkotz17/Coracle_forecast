### 101_past_only_fits.R  (EXPLORATORY, user 2026-11-14)
### "No future data" impact models: linear province models (as 53's v2_linear: Percent_Bleached ~ DHW | Site_ID + Date_Year +
### Ecoregion_Name^Date_Month) fitted only on the benchmark surveys (data/benchmark_bleaching_panel_v2.csv = 53's sample) BEFORE a
### cutoff year: 2015 (test: the 2015/16 event, all five forecast provinces) and 2023 (test: 2023/24, Tropical Atlantic only).
### Linear everywhere (user: sigmoids are not identifiable with the pre-event data). SE as 53 (Conley 200 km, year clusters for
### the GBR and where Conley is not positive definite). Outputs in impact.py's format: model_outputs/past_<cutoff>/params.csv
### (held_out = "full" only), vcov_<model>.csv, fixed_effects.csv.gz; also the training-sample summary train_summary.csv.
### Scored by 101_past_only_validation.py.

library(dplyr)
library(fixest)
pr <- "~/Documents/projects/Coracle_forecast/"
base <- read.csv(paste0(pr, "data/benchmark_bleaching_panel_v2.csv"))
provinces <- c("Caribbean", "GBR", "NW_Pacific", "Coral_Triangle", "Western_Indian_Ocean")
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"
vc <- function(m, model) {
  if (model == "GBR") return(vcov(m, cluster = ~Date_Year))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V) && all(is.finite(V)) && V[1, 1] > 0) return(V)
  cat("  ", model, ": Conley vcov failed, year clusters\n")
  vcov(m, cluster = ~Date_Year)
}
# cutoffs 2010-2023: one test year each in 102_past_only_by_year.py (user 2026-11-15); 2015 and 2023 also for 101; 2024 for the
# linear sensitivity of 106 (start year 2024)
for (cutoff in 2010:2024) {
  od <- paste0(pr, "model_outputs/past_", cutoff, "/")
  dir.create(od, showWarnings = FALSE)
  P <- list(); FE <- list(); S <- list()
  for (model in provinces) {
    d <- base %>% filter(region == model, Date_Year < cutoff)
    m <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
    V <- vc(m, model)
    write.csv(V, paste0(od, "vcov_", model, ".csv"))
    P[[model]] <- data.frame(model = model, form = "linear", held_out = "full", n_used = nobs(m), b = coef(m)[["DHW"]],
                             A = NA, x0 = NA, s = NA, se = sqrt(V[1, 1]))
    f <- fixef(m)
    FE[[model]] <- bind_rows(lapply(names(f), function(k) data.frame(model = model, held_out = "full", fe = k, level = names(f[[k]]),
                                                                      value = as.numeric(f[[k]]))))
    S[[model]] <- data.frame(model = model, cutoff = cutoff, n = nrow(d), years = n_distinct(d$Date_Year), dhw4 = sum(d$DHW >= 4),
                             dhw8 = sum(d$DHW >= 8), dhw_p99 = quantile(d$DHW, 0.99), b = coef(m)[["DHW"]], se = sqrt(V[1, 1]))
    cat(sprintf("cutoff %d %-22s n=%5d b=%.2f (SE %.2f)\n", cutoff, model, nobs(m), coef(m)[["DHW"]], sqrt(V[1, 1])))
  }
  write.csv(bind_rows(P), paste0(od, "params.csv"), row.names = FALSE)
  write.csv(bind_rows(FE), gzfile(paste0(od, "fixed_effects.csv.gz")), row.names = FALSE)
  write.csv(bind_rows(S), paste0(od, "train_summary.csv"), row.names = FALSE)
}
