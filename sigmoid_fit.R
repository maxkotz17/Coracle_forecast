### sigmoid_fit.R
### Fixed-effects sigmoid bleaching model y = A / (1 + exp(-(DHW - x0) / s)) + fixed effects (gaussian, fixest feNmlm),
### 0 <= A <= 100, s >= 0.1, used by 53 and 67. Without a start, starting values come from a profile grid (user 2026-10-30,
### after the multi-start search of fixed starting values failed on the larger panel with the survey additions): for fixed
### (x0, s) the model is linear in A, so A and the residual sum of squares follow from the data demeaned by the fixed
### effects (fixest::demean); the best grid point (x0 0.5-16 by 0.25, s 0.1-8, A clipped to [0, 100]) starts feNmlm. If
### the bounded optimisation fails (A at 100), x0 and s are fitted with A fixed at 100. The grid optimum is returned as
### attribute "grid" (A, x0, s, rss) for checks.
### fit_sigmoid(d, fe_rhs, start = NULL); fe_rhs as "| Site_ID + Date_Year + Ecoregion_Name^Date_Month".

library(fixest)

profile_start <- function(d, fe_vars = c("Site_ID", "Date_Year", "EcoMonth")) {
  d$EcoMonth <- paste(d$Ecoregion_Name, d$Date_Month)
  f <- d[, fe_vars]
  yd <- as.numeric(demean(d$Percent_Bleached, f))
  best <- c(A = NA, x0 = NA, s = NA, rss = Inf)
  for (s in c(0.1, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 6, 8)) {
    G <- sapply(seq(0.5, 16, 0.25), function(x0) 1 / (1 + exp(-(d$DHW - x0) / s)))
    Gd <- demean(G, f)
    A <- pmin(pmax(colSums(Gd * yd) / colSums(Gd^2), 0), 100)
    rss <- colSums((yd - sweep(Gd, 2, A, "*"))^2)
    k <- which.min(rss)
    if (rss[k] < best[["rss"]]) best <- c(A = A[[k]], x0 = seq(0.5, 16, 0.25)[k], s = s, rss = rss[[k]])
  }
  best
}

fit_sigmoid <- function(d, fe_rhs, start = NULL) {
  grid <- NULL
  if (is.null(start)) {
    grid <- profile_start(d)
    start <- c(A = min(max(grid[["A"]], 1), 99), x0 = grid[["x0"]], s = max(grid[["s"]], 0.15))
  }
  fml <- as.formula(paste("Percent_Bleached ~ 0", fe_rhs))
  m <- tryCatch(feNmlm(fml, data = d, family = "gaussian", NL.fml = ~ A / (1 + exp(-(DHW - x0) / s)),
                       NL.start = as.list(start[c("A", "x0", "s")]), lower = list(A = 0, s = 0.1), upper = list(A = 100),
                       notes = FALSE), error = function(e) NULL)
  if (is.null(m)) {
    m <- tryCatch(feNmlm(fml, data = d, family = "gaussian", NL.fml = ~ 100 / (1 + exp(-(DHW - x0) / s)),
                         NL.start = as.list(start[c("x0", "s")]), lower = list(s = 0.1), notes = FALSE), error = function(e) NULL)
    if (!is.null(m)) cat("  A fixed at 100\n")
  }
  if (!is.null(m)) attr(m, "grid") <- grid
  m
}
