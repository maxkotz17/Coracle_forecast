### 25_sigmoid_models.R  (Plan Stage 2b follow-up)
### Sigmoid (logistic) DHW response with 06's fixed effects, for the global and GBR samples of the new baseline (user
### decision: only these two; the binned models (20) show slow start, steep climb and levelling off there):
###   Percent_Bleached = A / (1 + exp(-(DHW - x0) / s)) + Site_ID + Date_Year + Ecoregion_Name^Date_Month
### fitted with fixest::feNmlm (gaussian; A >= 0, s >= 0.1), best of a grid of starting values. Heat-driven bleaching with
### a zero-DHW baseline (as the linear products): f(DHW) - f(0); the fixed effects cancel in attributable changes, which
### become f(DHW_f) - f(DHW_cf). Compared with the linear DHW-only model on the same surveys: residual sum of squares and
### BIC (the fixed effects are the same, so dBIC = n log(RSS_sig / RSS_lin) + 2 log n).
### Standard errors: Conley 200 km (global; fallback year cluster), GBR clustered by survey year (as 06).
### Outputs: data/model_outputs/sigmoid_fits.csv, sigmoid_vcov_<sample>.csv. Run from inside bleaching_additions/exploratory/gbr/ after 04/05.

library(dplyr)
library(fixest)

coracle_dir <- "~/Documents/projects/Coracle/"
out_dir     <- "data/model_outputs/"
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"))
S <- read.csv("../../data/gbr/coracle_additions_surveys.csv")
D <- read.csv("../../data/gbr/coracle_additions_dhw.csv")
S$DHW <- D$dhw[match(S$source_id, D$source_id)]
cols <- c("Site_ID", "Latitude_Degrees", "Longitude_Degrees", "Date_Year", "Date_Month", "Percent_Bleached",
          "Ecoregion_Name", "DHW")
base <- bind_rows(DF[, cols], S[, cols]) %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year), !is.na(Date_Month), !is.na(Ecoregion_Name))
samples <- list(Global = base, GBR = base %>% filter(grepl("Great Barrier Reef", Ecoregion_Name)))
fe <- "Percent_Bleached ~ 0 | Site_ID + Date_Year + Ecoregion_Name^Date_Month"

vc <- function(m, year_cl) {
  if (year_cl) return(list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster"))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V)) V <- (V + t(V)) / 2   # vcov_conley of feNmlm is not exactly symmetric
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
    return(list(V = V, method = "conley200"))
  list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster")
}
rows <- list()
for (nm in names(samples)) {
  d <- samples[[nm]]
  best <- NULL
  for (A in c(40, 70, 100)) for (x0 in c(3, 5, 8)) for (s in c(1, 2, 3)) {
    m <- tryCatch(feNmlm(as.formula(fe), data = d, family = "gaussian", NL.fml = ~ A / (1 + exp(-(DHW - x0) / s)),
                         NL.start = list(A = A, x0 = x0, s = s), lower = list(A = 0, s = 0.1), notes = FALSE),
                  error = function(e) NULL)
    if (!is.null(m) && (is.null(best) || logLik(m) > logLik(best))) best <- m
  }
  m <- best
  v <- vc(m, nm == "GBR")
  used <- d[obs(m), ]
  rss_s <- sum(resid(m)^2)
  ml <- feols(Percent_Bleached ~ DHW | Site_ID + Date_Year + Ecoregion_Name^Date_Month, data = used, notes = FALSE)
  rss_l <- sum(resid(ml)^2)
  n <- nobs(m)
  b <- coef(m); se <- sqrt(diag(v$V))
  f0 <- b[["A"]] / (1 + exp(b[["x0"]] / b[["s"]]))
  rows[[nm]] <- data.frame(sample = nm, n_used = n, A = b[["A"]], se_A = se[["A"]], x0 = b[["x0"]], se_x0 = se[["x0"]],
    s = b[["s"]], se_s = se[["s"]], f0 = f0, max_heat_driven = b[["A"]] - f0,
    slope_at_x0 = b[["A"]] / (4 * b[["s"]]), linear_slope = coef(ml)[["DHW"]],
    rss_sigmoid = rss_s, rss_linear = rss_l, dBIC = n * log(rss_s / rss_l) + 2 * log(n), se_method = v$method)
  write.csv(v$V, paste0(out_dir, "sigmoid_vcov_", nm, ".csv"))
  cat(sprintf("%-6s n=%5d  A %.1f (%.1f)  x0 %.2f (%.2f)  s %.2f (%.2f)  f(0) %.1f  slope at x0 %.2f vs linear %.2f  dBIC %.1f  %s\n",
              nm, n, b[["A"]], se[["A"]], b[["x0"]], se[["x0"]], b[["s"]], se[["s"]], f0, b[["A"]] / (4 * b[["s"]]),
              coef(ml)[["DHW"]], rows[[nm]]$dBIC, v$method))
}
write.csv(bind_rows(rows), paste0(out_dir, "sigmoid_fits.csv"), row.names = FALSE)
cat("Saved sigmoid_fits.csv\n")
