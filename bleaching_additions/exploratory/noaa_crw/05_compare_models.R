### bleaching_additions/exploratory/noaa_crw/05_compare_models.R
### Effect of the NOAA CRW additions (04) on the regional impact models (sample and fixed effects of 53 / 67, incl. the
### Hawaii additions; the NW Pacific additions of nwpacific_external included for NW_Pacific). Linear DHW-only model,
### SE Conley 200 km (year clusters where not positive definite). Output: data/compare_models.csv. Run locally after 04.

library(dplyr)
library(fixest)
setwd("~/Documents/projects/Coracle_forecast")
options(panel_additions = c("gbr", "hawaii"))   # baseline as when written: Coracle + GBR + Hawaii additions
src <- readLines("67_binned_linear_sigmoid.R")
eval(parse(text = src[1:(grep("^xg <- seq", src) - 1)]))
rd <- function(f) { A <- read.csv(f); A <- A[as.logical(A$keep), ]
  A$region <- ir$impact_region[match(loc$ECOREGION[match(A$coord_id, loc$coord_id)], ir$ECOREGION)]; A }
N <- rd("bleaching_additions/data/noaa_crw/noaa_additions_surveys.csv")
W <- rd("bleaching_additions/data/nwpacific/nwp_additions_surveys.csv")
cols <- intersect(intersect(names(base), names(N)), names(W))
out <- list()
for (r in sort(unique(N$region))) {
  b <- base[base$region == r, cols]
  if (r == "NW_Pacific") b <- bind_rows(b, W[, cols])
  for (v in c("before", "with_noaa")) {
    d <- if (v == "before") b else bind_rows(b, N[N$region == r, cols])
    m <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
    u <- d[obs(m), ]
    V <- vc(m, r)
    out[[length(out) + 1]] <- data.frame(region = r, variant = v, n = nobs(m), n_dhw4 = sum(u$DHW >= 4),
      years_dhw4 = length(unique(u$Date_Year[u$DHW >= 4])), slope = coef(m)[["DHW"]], se = sqrt(V$V[1, 1]))
    cat(sprintf("%-22s %-10s n=%5d dhw4=%4d (%2d yrs) slope=%6.2f (%.2f)\n", r, v, nobs(m), sum(u$DHW >= 4),
                length(unique(u$Date_Year[u$DHW >= 4])), coef(m)[["DHW"]], sqrt(V$V[1, 1])))
  }
}
write.csv(bind_rows(out), "bleaching_additions/exploratory/noaa_crw/data/compare_models.csv", row.names = FALSE)
