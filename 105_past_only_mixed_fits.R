### 105_past_only_mixed_fits.R  (past-only validation, user 2026-11-18)
### Past-only impact models with the form chosen on the training data only: for each cutoff year (surveys BEFORE the cutoff, the
### start year of 104 / 106) and forecast coral reef province, a linear (feols, as 101 / 53 v2_linear) and a sigmoid (sigmoid_fit.R,
### profile-grid starts, as 53) model are fitted on the benchmark panel (data/benchmark_bleaching_panel_v2.csv = 53's sample);
### Delta BIC = n log(RSS_sigmoid / RSS_linear) + 2 log n (1 log n with A fixed at 100), as 67; the sigmoid is kept where
### Delta BIC < 0 and the fit converged, otherwise the linear model. On the full sample this rule reproduces the v2_mixed forms of
### the five forecast provinces (67: Caribbean +38 -> linear; GBR, NW Pacific, Coral Triangle, Western Indian Ocean < 0 ->
### sigmoid). SE as the Coracle attribution since 2026-11-30 (109): Conley 150 km, year clusters for the NW Pacific and where Conley is
### not positive definite (before: as 53, Conley 200 km, GBR year clusters). The panel is Coracle's since 2026-11-30 (109 copies it).
### Outputs in impact.py's format: model_outputs/pastmix_<cutoff>/params.csv (held_out = "full"; plus dBIC), vcov_<model>.csv,
### fixed_effects.csv.gz; selection summary model_outputs/past_only/pastmix_selection.csv. Scored by 106_bleaching_past_only.py.
### Usage: Rscript 105_past_only_mixed_fits.R [cutoff ...] (default 2016-2024)

library(dplyr)
library(fixest)
pr <- "~/Documents/projects/Coracle_forecast/"
source(paste0(pr, "sigmoid_fit.R"))
args <- commandArgs(trailingOnly = TRUE)
cutoffs <- if (length(args)) as.integer(args) else 2016:2024
base <- read.csv(paste0(pr, "data/benchmark_bleaching_panel_v2.csv"))
provinces <- c("Caribbean", "GBR", "NW_Pacific", "Coral_Triangle", "Western_Indian_Ocean")
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"
vc <- function(m, model) {
  if (model == "NW_Pacific") return(vcov(m, cluster = ~Date_Year))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 150,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V)) V <- (V + t(V)) / 2
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V))) return(V)
  cat("  ", model, ": Conley vcov not positive definite, year clusters\n")
  vcov(m, cluster = ~Date_Year)
}
get_par <- function(m) { b <- coef(m); if ("A" %in% names(b)) b else c(A = 100, b) }
fe_table <- function(m, model, d) {
  # as 53: fixed effects of a sigmoid fit = least-squares projection of y - f(DHW) on the fixed effects
  if (all(c("x0", "s") %in% names(coef(m)))) {
    b <- get_par(m)
    u <- d[obs(m), ]
    u$y_adj <- u$Percent_Bleached - b[["A"]] / (1 + exp(-(u$DHW - b[["x0"]]) / b[["s"]]))
    m <- feols(as.formula(paste("y_adj ~ 1", fe_rhs)), data = u, notes = FALSE)
  }
  f <- fixef(m)
  bind_rows(lapply(names(f), function(k) data.frame(model = model, held_out = "full", fe = k, level = names(f[[k]]),
                                                    value = as.numeric(f[[k]]))))
}

SEL <- list()
for (cutoff in cutoffs) {
  od <- paste0(pr, "model_outputs/pastmix_", cutoff, "/")
  dir.create(od, showWarnings = FALSE)
  P <- list(); FE <- list()
  for (model in provinces) {
    t0 <- Sys.time()
    d <- base %>% filter(region == model, Date_Year < cutoff)
    ml <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
    d <- d[obs(ml), ]
    # refit on the used rows (as 67): fixest evaluates vcov_conley / clusters on the data object by name
    ml <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
    n <- nobs(ml)
    ms <- tryCatch(fit_sigmoid(d, fe_rhs), error = function(e) NULL)
    dbic <- NA; A_fixed <- NA
    if (!is.null(ms) && nobs(ms) == n) {
      A_fixed <- !("A" %in% names(coef(ms)))
      dbic <- n * log(sum(resid(ms)^2) / sum(resid(ml)^2)) + (if (A_fixed) 1 else 2) * log(n)
    }
    form <- if (is.finite(dbic) && dbic < 0) "sigmoid" else "linear"
    m <- if (form == "sigmoid") ms else ml
    V <- vc(m, model)
    if (form == "sigmoid" && !("A" %in% colnames(V))) V <- rbind(cbind(A = 0, V), A = 0)[c("A", rownames(V)), c("A", colnames(V))]
    write.csv(V, paste0(od, "vcov_", model, ".csv"))
    p <- if (form == "sigmoid") get_par(ms) else NULL
    P[[model]] <- data.frame(model = model, form = form, held_out = "full", n_used = n,
                             b = if (form == "linear") coef(ml)[["DHW"]] else NA, A = if (is.null(p)) NA else p[["A"]],
                             x0 = if (is.null(p)) NA else p[["x0"]], s = if (is.null(p)) NA else p[["s"]], dBIC = dbic)
    FE[[model]] <- fe_table(m, model, d)
    ps <- if (!is.null(ms)) get_par(ms) else c(A = NA, x0 = NA, s = NA)
    SEL[[length(SEL) + 1]] <- data.frame(cutoff = cutoff, model = model, n = n, years = n_distinct(d$Date_Year),
      dhw4 = sum(d$DHW >= 4), dhw8 = sum(d$DHW >= 8), b_lin = coef(ml)[["DHW"]], A = ps[["A"]], x0 = ps[["x0"]], s = ps[["s"]],
      A_fixed = A_fixed, dBIC = dbic, form = form, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    cat(sprintf("cutoff %d %-22s n=%5d b=%.2f  sigmoid A=%.1f x0=%.2f s=%.2f  dBIC=%.1f -> %s (%.0f s)\n", cutoff, model, n,
                coef(ml)[["DHW"]], ps[["A"]], ps[["x0"]], ps[["s"]], dbic, form, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  write.csv(bind_rows(P), paste0(od, "params.csv"), row.names = FALSE)
  write.csv(bind_rows(FE), gzfile(paste0(od, "fixed_effects.csv.gz")), row.names = FALSE)
}
dir.create(paste0(pr, "model_outputs/past_only/"), showWarnings = FALSE)
f <- paste0(pr, "model_outputs/past_only/pastmix_selection.csv")
S <- bind_rows(SEL)
if (file.exists(f)) {
  old <- read.csv(f)
  old$A_fixed <- as.logical(toupper(old$A_fixed))
  S <- bind_rows(old[!old$cutoff %in% cutoffs, ], S) %>% arrange(cutoff, model)
}
write.csv(S, f, row.names = FALSE)
print(S %>% select(cutoff, model, form, dBIC) %>% tidyr::pivot_wider(id_cols = model, names_from = cutoff, values_from = form))
