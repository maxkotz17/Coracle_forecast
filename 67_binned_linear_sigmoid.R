### 67_binned_linear_sigmoid.R
### Shape of the DHW-bleaching relationship per coral reef province for the v2 baseline (53's sample: Coracle Population
### surveys + GBR transects/RHIS/aerial, targeted exclusions of 65, regions of 63), with 53's fixed effects
### (Site_ID + Date_Year + Ecoregion_Name^Date_Month), three models on the same surveys:
###   binned: DHW bin dummies; one rule for all panels (user 2026-10-30): candidate edges 1 DHW wide to 8, 2 DHW wide to
###           16, 16-20, >= 20; the highest bin with < 30 surveys is merged into the bin below until none is left
###   linear: b DHW;  sigmoid: A / (1 + exp(-(DHW - x0) / s)), 0 <= A <= 100, s >= 0.1 (53's fit_sigmoid)
### Sigmoid fitted with profile-grid starting values (sigmoid_fit.R).
### Within R2 (1 - RSS / RSS of the fixed-effects-only model) of both fits and total R2 of the linear fit in fits.csv.
### Delta BIC = BIC(sigmoid) - BIC(linear) from the residual sums of squares with the same fixed effects
### (n log(RSS_sig / RSS_lin) + 2 log n; negative favours the sigmoid). Gaussian iid likelihood, so it ignores the
### spatial / within-year correlation of the residuals (as any BIC here; the effective n is smaller).
### Panels: global and the coral reef provinces of 63 (groups of MEOW provinces, user 2026-10-30), and for sensitivity the former
### southern and northern & eastern parts of the Coral Triangle (CT_S / CT_NE; separate models until 2026-11-06). Sample incl. the Hawaii
### HCBC additions (hawaii_external/04).
### Curve bands: 95% of 2000 parameter draws from the full-fit covariance (Conley 200 km; GBR clustered by year; year
### clusters where the Conley matrix is not positive definite).
### Outputs: model_outputs/shape/{binned,fits,curves,dhw}.csv -> 68_plot_binned_linear_sigmoid.py
### Run locally (gbr_external 04/05 outputs needed).

library(dplyr)
library(fixest)
library(MASS, include.only = "mvrnorm")

coracle_dir <- "~/Documents/projects/Coracle/"
pr          <- "~/Documents/projects/Coracle_forecast/"
gx          <- paste0(pr, "gbr_external/data/")
out_dir     <- paste0(pr, "model_outputs/shape/")
dir.create(out_dir, showWarnings = FALSE)

# Sample as 53
DF <- read.csv(paste0(coracle_dir, "bleaching_data_final/Final_Combined_Data_all_levels_01July2026_extravars.csv"))
S <- read.csv(paste0(gx, "coracle_additions_surveys.csv"))
D <- read.csv(paste0(gx, "coracle_additions_dhw.csv"))
S$DHW <- D$dhw[match(S$source_id, D$source_id)]
# Post-peak rule of additions_utils.py (user 2026-10-30, all surveys outside the Coracle panel): keep of gbr_external/05
S <- S[as.logical(D$keep[match(S$source_id, D$source_id)]) %in% TRUE, ]
sm <- read.csv(paste0(pr, "data/sites_map.csv"))
DF$coord_id <- sm$coord_id[match(DF$Site_ID, sm$Site_ID)]
cols <- c("Site_ID", "Latitude_Degrees", "Longitude_Degrees", "Date_Year", "Date_Month", "Percent_Bleached",
          "Ecoregion_Name", "Realm_Name", "DHW", "coord_id")
# Additions of hawaii_external, nwpacific_external, Atlantic_external, noaa_crw_external and mermaid_topup (user
# 2026-10-30; panel_additions.R, data_sources_search.md)
source("~/Documents/projects/Coracle_forecast/panel_additions.R")
Ad <- panel_additions(cols)
base <- bind_rows(DF[, cols], S[, cols], Ad[, cols]) %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year), !is.na(Date_Month), !is.na(Ecoregion_Name))
X <- read.csv(paste0(pr, "data/excluded_surveys.csv"))
drop <- paste(base$Site_ID, base$Date_Year, base$Date_Month) %in% paste(X$Site_ID, X$Date_Year, X$Date_Month) & base$Site_ID < 900000
base <- base[!drop, ]
loc <- read.csv(paste0(pr, "data/location_regions.csv"))
ir <- read.csv(paste0(pr, "data/impact_regions.csv"))
base$region <- ir$impact_region[match(loc$ECOREGION[match(base$coord_id, loc$coord_id)], ir$ECOREGION)]
stopifnot(!any(is.na(base$region)))
cat("v2 baseline:", nrow(base), "surveys\n")

base$ct_part <- ir$ct_part[match(loc$ECOREGION[match(base$coord_id, loc$coord_id)], ir$ECOREGION)]
base$group <- ifelse(base$region == "Coral_Triangle", paste0("Coral_Triangle_", base$ct_part), base$region)
groups <- list(Global = NULL, Caribbean = "Caribbean", Coral_Triangle = "Coral_Triangle", Western_Indian_Ocean = "Western_Indian_Ocean",
               GBR = "GBR", Central_Pacific = "Central_Pacific", Red_Sea = "Red_Sea", NW_Pacific = "NW_Pacific", CT_S = "Coral_Triangle_S",
               CT_NE = "Coral_Triangle_NE")
fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"

vc <- function(m, group) {
  if (group == "GBR") return(list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster"))
  V <- tryCatch(suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200,
                                             distance = "spherical")), error = function(e) NULL)
  if (!is.null(V)) V <- (V + t(V)) / 2
  if (!is.null(V) && all(is.finite(V)) && min(eigen(V, only.values = TRUE)$values) > 1e-8 * max(diag(V)))
    return(list(V = V, method = "conley200"))
  list(V = vcov(m, cluster = ~Date_Year), method = "year_cluster")
}
source("~/Documents/projects/Coracle_forecast/sigmoid_fit.R")   # fit_sigmoid(d, fe_rhs): profile-grid starts
# Bins (one rule for all panels, user 2026-10-30): candidate edges 1 DHW wide to 8, 2 DHW wide to 16, then 16-20 and >= 20;
# repeatedly merge the highest bin with fewer than MIN_BIN surveys into the bin below (gbr_external 20's merge rule)
MIN_BIN <- 30
CANDIDATE_EDGES <- c(0:8, 10, 12, 14, 16, 20, Inf)
merge_edges <- function(dhw, e = CANDIDATE_EDGES, nmin = MIN_BIN) {
  repeat {
    k <- which(table(cut(dhw, e, right = FALSE)) < nmin)
    k <- k[k > 1]
    if (length(k) == 0) return(e)
    e <- e[-(max(k))]
  }
}
make_bins <- function(dhw, e) list(bin = cut(dhw, e, right = FALSE, labels = paste0("bin", seq_len(length(e) - 1))), edges = e)
sig <- function(A, x0, s, x) A / (1 + exp(-(x - x0) / s))

xg <- seq(0, 22, by = 0.1)
B_out <- list(); F_out <- list(); C_out <- list(); H_out <- list()
for (g in names(groups)) {
  cat("Group", g, "\n")
  d <- if (is.null(groups[[g]])) base else base %>% filter(region %in% groups[[g]] | group %in% groups[[g]])
  # Linear first; the binned and sigmoid fits use its surveys (singletons removed by fixest) so all three share them
  ml <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
  d <- d[obs(ml), ]
  ml <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
  n <- nobs(ml)
  Bn <- make_bins(d$DHW, merge_edges(d$DHW))
  d$DHW_bin <- Bn$bin
  ref <- levels(d$DHW_bin)[1]
  mb <- feols(as.formula(paste0("Percent_Bleached ~ i(DHW_bin, ref = \"", ref, "\")", fe_rhs)), data = d, notes = FALSE)
  vb <- vc(mb, g)
  lv <- levels(d$DHW_bin)
  for (k in seq_along(lv)) {
    nm <- paste0("DHW_bin::", lv[k])
    B_out[[length(B_out) + 1]] <- data.frame(group = g, lo = Bn$edges[k], hi = Bn$edges[k + 1], n_bin = sum(d$DHW_bin == lv[k]),
      dhw_mean = mean(d$DHW[d$DHW_bin == lv[k]]), estimate = if (k == 1) 0 else unname(coef(mb)[nm]),
      se = if (k == 1) 0 else unname(sqrt(diag(vb$V))[nm]))
  }
  ref_dhw <- mean(d$DHW[d$DHW_bin == ref])
  ms <- fit_sigmoid(d, fe_rhs)
  gr <- attr(ms, "grid")
  cat(sprintf("  grid start A=%.1f x0=%.2f s=%.2f\n", gr[["A"]], gr[["x0"]], gr[["s"]]))
  stopifnot(nobs(ms) == n)
  rss_l <- sum(resid(ml)^2); rss_s <- sum(resid(ms)^2)
  # Within R2: share of the variation left after the fixed effects that DHW explains (1 - RSS / RSS of the FE-only model)
  rss_0 <- sum(resid(feols(as.formula(paste("Percent_Bleached ~ 1", fe_rhs)), data = d, notes = FALSE))^2)
  vl <- vc(ml, g); vs <- vc(ms, g)
  p <- coef(ms)
  A_fixed <- !("A" %in% names(p))
  if (A_fixed) {
    p <- c(A = 100, p)
    V3 <- matrix(0, 3, 3, dimnames = list(c("A", "x0", "s"), c("A", "x0", "s")))
    V3[c("x0", "s"), c("x0", "s")] <- vs$V[c("x0", "s"), c("x0", "s")]
    vs$V <- V3
  }
  # Extra parameters of the sigmoid over the linear model: 2 (A, x0, s vs b), 1 with A fixed
  dbic <- n * log(rss_s / rss_l) + (if (A_fixed) 1 else 2) * log(n)
  F_out[[length(F_out) + 1]] <- data.frame(group = g, n = n, sites = length(unique(d$Site_ID)), years = length(unique(d$Date_Year)),
    n_dhw4 = sum(d$DHW >= 4), n_dhw8 = sum(d$DHW >= 8), b = coef(ml)[["DHW"]], b_se = sqrt(vl$V[1, 1]),
    A = p[["A"]], x0 = p[["x0"]], s = p[["s"]], A_se = sqrt(vs$V["A", "A"]), x0_se = sqrt(vs$V["x0", "x0"]),
    s_se = sqrt(vs$V["s", "s"]), rss_lin = rss_l, rss_sig = rss_s, wr2_lin = 1 - rss_l / rss_0, wr2_sig = 1 - rss_s / rss_0, r2_lin = r2(ml, "r2"), dBIC = dbic, A_fixed = A_fixed, se_lin = vl$method, se_sig = vs$method)
  # Curves relative to the reference bin (as the binned coefficients)
  set.seed(1)
  bl <- rnorm(2000, coef(ml)[["DHW"]], sqrt(vl$V[1, 1]))
  P <- mvrnorm(2000, p[c("A", "x0", "s")], vs$V[c("A", "x0", "s"), c("A", "x0", "s")])
  P[, 1] <- pmin(pmax(P[, 1], 0), 100); P[, 3] <- pmax(P[, 3], 0.1)
  cl <- outer(bl, xg - ref_dhw)
  cs <- sapply(xg, function(x) sig(P[, 1], P[, 2], P[, 3], x) - sig(P[, 1], P[, 2], P[, 3], ref_dhw))
  C_out[[length(C_out) + 1]] <- data.frame(group = g, DHW = xg,
    lin = coef(ml)[["DHW"]] * (xg - ref_dhw), lin_lo = apply(cl, 2, quantile, 0.025), lin_hi = apply(cl, 2, quantile, 0.975),
    sig = sig(p[["A"]], p[["x0"]], p[["s"]], xg) - sig(p[["A"]], p[["x0"]], p[["s"]], ref_dhw),
    sig_lo = apply(cs, 2, quantile, 0.025), sig_hi = apply(cs, 2, quantile, 0.975))
  H_out[[length(H_out) + 1]] <- data.frame(group = g, DHW = d$DHW)
  cat(sprintf("%-15s n=%5d  linear b=%.2f (%.2f)  sigmoid A=%.1f x0=%.2f s=%.2f  dBIC=%.1f\n", g, n, coef(ml)[["DHW"]],
              sqrt(vl$V[1, 1]), p[["A"]], p[["x0"]], p[["s"]], dbic))
}
write.csv(bind_rows(B_out), paste0(out_dir, "binned.csv"), row.names = FALSE)
write.csv(bind_rows(F_out), paste0(out_dir, "fits.csv"), row.names = FALSE)
write.csv(bind_rows(C_out), paste0(out_dir, "curves.csv"), row.names = FALSE)
write.csv(bind_rows(H_out), paste0(out_dir, "dhw.csv"), row.names = FALSE)
cat("Saved model_outputs/shape/\n")
