### 109_impact_models_coracle.R (user 2026-11-30): the impact models of the Coracle attribution project (../Coracle, the fixed source of
### the impact model since 2026-11-30) in this project's format, replacing 53's fits of v2_mixed. Same panel, forms, fixed effects and
### covariances as ../Coracle/3_impact_model/08_parameter_draws.R lag2 (its variant `lag2`, the attribution's main model):
###   panel = ../Coracle/data/benchmark_bleaching_panel_v2.csv (one row per survey, Coracle population surveys + additions, Coracle's
###     duplicate and post-peak rules; copied to data/ = also this project's benchmark panel and validation sample), FE Site + Year +
###     Corals-of-the-World ecoregion x month; per coral reef province linear (Caribbean, Central Pacific, Red Sea & Arabia) or sigmoid
###     (GBR, Coral Triangle, Western Indian Ocean, NW Pacific); Central Pacific and Red Sea fitted on the DHW of 2 months before the survey
###     (../Coracle/model_outputs/dhw_lag/panel_lags.csv; params column lag = 2; both provinces are outside the forecast, so the lag is not
###     applied by impact.py); covariance Conley 150 km where positive definite, otherwise year clusters (as Coracle).
### Added here (needed by the validation, not produced by Coracle): leave-one-year-out fits (sigmoid refits started at the full fit, as
### 53) and the fixed effects of every fit (impact.heat_driven_obs). Check: full fits and covariances equal Coracle's params_full.csv /
### vcov files (stops otherwise).
### Outputs (model_outputs/v2_mixed/; the 53 version is archived in archive/pre_coracle_2026-11-30/): params.csv (model, form, lag, held_out,
###   n_used, b, A, x0, s), vcov_<model>.csv (natural parameters; vcov_type.csv says Conley / year clusters), fixed_effects.csv.gz,
###   ecoregion_region.csv. Run locally from the repository root: Rscript 109_impact_models_coracle.R  (~2 min)
library(dplyr); library(fixest)
CR <- "../Coracle/"
source(paste0(CR, "3_impact_model/sigmoid_fit.R"))
base <- read.csv(paste0(CR, "data/benchmark_bleaching_panel_v2.csv"))
file.copy(paste0(CR, "data/benchmark_bleaching_panel_v2.csv"), "data/benchmark_bleaching_panel_v2.csv", overwrite = TRUE)
file.copy(paste0(CR, "data/excluded_surveys.csv"), "data/excluded_surveys.csv", overwrite = TRUE)
specs <- c(Caribbean = "linear", Coral_Triangle = "sigmoid", Western_Indian_Ocean = "sigmoid", GBR = "sigmoid",
           Central_Pacific = "linear", Red_Sea = "linear", NW_Pacific = "sigmoid")
lag2_models <- c("Central_Pacific", "Red_Sea")
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"
L <- read.csv(paste0(CR, "model_outputs/dhw_lag/panel_lags.csv")) %>% filter(sample == "panel")
idx <- which(base$region != "No_model")
stopifnot(length(idx) == nrow(L), all(base$Site_ID[idx] == L$Site_ID), all(abs(base$DHW[idx] - L$DHW) < 1e-6))
base$DHW_lag2 <- NA; base$DHW_lag2[idx] <- L$dhw_lag2
ref <- read.csv(paste0(CR, "model_outputs/v2_mixed_conley150_lag2/params_full.csv"))
out <- "model_outputs/v2_mixed/"
dir.create(out, showWarnings = FALSE)
unlink(Sys.glob(paste0(out, "vcov_*.csv")))

get_par <- function(m) { b <- coef(m); if ("A" %in% names(b)) b else c(A = 100, b) }
fit_one <- function(d, form, start = NULL) {
  if (form == "linear") feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE) else fit_sigmoid(d, fe_rhs, start)
}
par_row <- function(m, form) {
  if (form == "linear") data.frame(b = coef(m)[["DHW"]], A = NA, x0 = NA, s = NA)
  else { b <- get_par(m); data.frame(b = NA, A = b[["A"]], x0 = b[["x0"]], s = b[["s"]]) }
}
fe_table <- function(m, model, label, d) {
  # fixef() fails for feNmlm fits: the fixed effects are the projection of y - f(DHW) on the fixed effects (as 53)
  if (all(c("x0", "s") %in% names(coef(m)))) {
    b <- get_par(m); u <- d[obs(m), ]
    u$y_adj <- u$Percent_Bleached - b[["A"]] / (1 + exp(-(u$DHW - b[["x0"]]) / b[["s"]]))
    m <- feols(as.formula(paste("y_adj ~ 1", fe_rhs)), data = u, notes = FALSE)
  }
  f <- fixef(m)
  bind_rows(lapply(names(f), function(k) data.frame(model = model, held_out = label, fe = k, level = names(f[[k]]), value = as.numeric(f[[k]]))))
}
pd_ok <- function(V) all(is.finite(V)) && min(eigen((V + t(V)) / 2, only.values = TRUE)$values) > 1e-8 * max(diag(V))

P <- list(); FE <- list(); VT <- list()
years <- sort(unique(base$Date_Year))
for (model in names(specs)) {
  form <- specs[[model]]
  d <- filter(base, region == model)
  lag <- if (model %in% lag2_models) 2 else 0
  if (lag) d <- d %>% mutate(DHW = DHW_lag2) %>% filter(!is.na(DHW))
  m <- fit_one(d, form)
  # covariance as Coracle 08: Conley 150 km where positive definite (NW Pacific always year clusters), otherwise year clusters
  V <- if (model == "NW_Pacific") NULL else suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 150, distance = "spherical"))
  vt <- "conley150"
  if (is.null(V) || !pd_ok(V)) { V <- vcov(m, cluster = ~Date_Year); vt <- "year" }
  V <- (V + t(V)) / 2
  cref <- read.csv(paste0(CR, "model_outputs/v2_mixed_conley150_lag2/vcov_", vt, "_", model, ".csv"), row.names = 1)
  stopifnot(max(abs(as.matrix(cref)[rownames(V), colnames(V)] - V)) < 1e-6 * max(abs(V)))
  if (form == "sigmoid" && !("A" %in% colnames(V))) V <- rbind(cbind(A = 0, V), A = 0)[c("A", rownames(V)), c("A", colnames(V))]
  write.csv(V, paste0(out, "vcov_", model, ".csv"))
  VT[[model]] <- data.frame(model = model, vcov = vt)
  pr <- par_row(m, form)
  r <- ref[ref$model == model, ]
  stopifnot(r$n == nobs(m), isTRUE(all.equal(unlist(pr), unlist(r[, c("b", "A", "x0", "s")]), tolerance = 1e-6, check.attributes = FALSE)))
  P[[length(P) + 1]] <- cbind(data.frame(model = model, form = form, lag = lag, held_out = "full", n_used = nobs(m)), pr)
  FE[[length(FE) + 1]] <- fe_table(m, model, "full", d)
  start <- if (form == "sigmoid") get_par(m)[c("A", "x0", "s")] else NULL
  cat(sprintf("%-22s %-7s lag %d n=%5d  %s  SE (%s) %s  = Coracle\n", model, form, lag, nobs(m),
              paste(names(coef(m)), round(coef(m), 3), collapse = " "), vt, paste(round(sqrt(diag(V)), 3), collapse = " ")))
  for (y in years) {
    dy <- d %>% filter(Date_Year != y)
    if (nrow(dy) == nrow(d)) next   # year absent from this model's data: the full fit applies (impact.py)
    my <- fit_one(dy, form, start)
    P[[length(P) + 1]] <- cbind(data.frame(model = model, form = form, lag = lag, held_out = as.character(y), n_used = nobs(my)), par_row(my, form))
    FE[[length(FE) + 1]] <- fe_table(my, model, as.character(y), dy)
  }
}
P <- bind_rows(P)
write.csv(P, paste0(out, "params.csv"), row.names = FALSE)
write.csv(bind_rows(VT), paste0(out, "vcov_type.csv"), row.names = FALSE)
write.csv(bind_rows(FE), gzfile(paste0(out, "fixed_effects.csv.gz")), row.names = FALSE)
write.csv(base %>% distinct(Ecoregion_Name, Realm_Name, region), paste0(out, "ecoregion_region.csv"), row.names = FALSE)
cat("Saved", nrow(P), "fits\n")
print(P %>% group_by(model, form) %>% summarise(n_fits = n(), b = paste(round(range(b), 2), collapse = " to "),
                                                A = paste(round(range(A), 1), collapse = " to "), x0 = paste(round(range(x0), 2), collapse = " to "), .groups = "drop"))
