### bleaching_additions/exploratory/atlantic/05_compare_models.R
### Effect of the NOAA CRW Atlantic additions (04) on the Caribbean (Tropical Atlantic) impact model (sample and fixed effects of 53 / 67, incl. the
### Hawaii additions; regions of 63). Variants: none (as 53), main (04 keep), FRRP only (Florida Reef Resilience Program), peak_bleach
### (outcome-based peak selection, comparison only), main without the Coracle surveys (additions alone). Linear DHW-only
### model, SE Conley 200 km (year clusters where not positive definite); binned coefficients (bins of 67's merge rule).
### Output: data/compare_models.csv, data/binned.csv. Run locally (from the project root) after bleaching_additions/07.

library(dplyr)
library(fixest)
setwd("~/Documents/projects/Coracle_forecast")
options(panel_additions = c("gbr", "hawaii"))   # baseline as when written: Coracle + GBR + Hawaii additions
src <- readLines("67_binned_linear_sigmoid.R")
eval(parse(text = src[1:(grep("^xg <- seq", src) - 1)]))   # v2 sample `base` (with Hawaii), fe_rhs, vc(), merge_edges()
A <- read.csv("bleaching_additions/data/atlantic/atl_additions_surveys.csv")
for (k in c("keep", "post_peak", "keep_peak_bleach")) A[[k]] <- as.logical(A[[k]])
A$region <- ir$impact_region[match(loc$ECOREGION[match(A$coord_id, loc$coord_id)], ir$ECOREGION)]
stopifnot(all(A$region == "Caribbean"))
cols <- intersect(names(base), names(A))
A$programme <- as.character(A$programme)
multi <- function(d) d %>% group_by(Site_ID) %>% filter(n() >= 2) %>% ungroup()
nwp <- base[base$region == "Caribbean", cols]
variants <- list(none = nwp, main = bind_rows(nwp, A[A$keep, cols]),
                 frrp = bind_rows(nwp, A[A$keep & A$programme == "Florida Reef Resilience Program", cols]),
                 other_programmes = bind_rows(nwp, A[A$keep & A$programme != "Florida Reef Resilience Program", cols]),
                 peak_bleach = bind_rows(nwp, multi(A[A$keep_peak_bleach & !A$post_peak, ])[, cols]),
                 additions_only = A[A$keep, cols])
out <- list(); bins <- list()
for (v in names(variants)) {
  d <- variants[[v]]
  m <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
  u <- d[obs(m), ]
  V <- vc(m, "Caribbean")
  out[[v]] <- data.frame(variant = v, n = nobs(m), n_dhw4 = sum(u$DHW >= 4), years_dhw4 = length(unique(u$Date_Year[u$DHW >= 4])),
                         slope = coef(m)[["DHW"]], se = sqrt(V$V[1, 1]), se_method = V$method)
  e <- merge_edges(u$DHW)
  u$bin <- cut(u$DHW, e, right = FALSE, labels = paste0("b", seq_len(length(e) - 1)))
  mb <- feols(as.formula(paste0("Percent_Bleached ~ i(bin, ref = \"b1\")", fe_rhs)), data = u, notes = FALSE)
  vb <- vc(mb, "Caribbean")$V
  for (k in seq_len(length(e) - 1)) {
    nm <- paste0("bin::b", k)
    bins[[length(bins) + 1]] <- data.frame(variant = v, lo = e[k], hi = e[k + 1], n_bin = sum(u$bin == paste0("b", k)),
      dhw_mean = mean(u$DHW[u$bin == paste0("b", k)]), estimate = if (k == 1) 0 else unname(coef(mb)[nm]),
      se = if (k == 1) 0 else unname(sqrt(diag(vb))[nm]))
  }
  cat(sprintf("%-15s n=%5d dhw4=%4d (%2d yrs) slope=%6.2f (%.2f) %s\n", v, nobs(m), sum(u$DHW >= 4),
              length(unique(u$Date_Year[u$DHW >= 4])), coef(m)[["DHW"]], sqrt(V$V[1, 1]), V$method))
}
write.csv(bind_rows(out), "bleaching_additions/exploratory/atlantic/data/compare_models.csv", row.names = FALSE)
write.csv(bind_rows(bins), "bleaching_additions/exploratory/atlantic/data/binned.csv", row.names = FALSE)
