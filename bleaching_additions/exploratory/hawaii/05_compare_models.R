### bleaching_additions/exploratory/hawaii/05_compare_models.R
### Effect of the HCBC additions (04) on the v2 impact models (sample and fixed effects of 53 / 67; regions of 63).
### Variants of the Hawaii additions:
###   none:        v2 sample without Hawaii additions (as 53)
###   main:        site-months of 04 with keep (post-peak repeat rounds excluded, sites with >= 2 site-months)
###   peak_bleach: outcome-based peak selection (04 keep_peak_bleach; one site-month per site and event), sites with >= 2
###                kept site-months; for comparison only (biased upward by measurement noise)
###   gcbd_link:   main + HCBC site-months at sites within 0.25 km of a Coracle GCBD Hawaii site (04 gcbd_site), which
###                take that GCBD Site_ID (so single HCBC visits are compared with the GCBD 2003-2010 surveys there)
### Groups: Central Pacific (coral reef province of 63; called SW Pacific & E Indo-Pacific until 2026-11-06), Eastern Indo-Pacific realm alone, Hawaii alone (Eastern
### Hawaii + Northwestern Hawaiian Islands ecoregions), global. Linear DHW-only model with 53's fixed effects; SE Conley
### 200 km (year clusters where not positive definite).
### Output: data/compare_models.csv. Run locally (from the project root) after bleaching_additions/07.

library(dplyr)
library(fixest)
setwd("~/Documents/projects/Coracle_forecast")
options(panel_additions = c("gbr", "hawaii"))   # baseline as when written: Coracle + GBR + Hawaii additions
src <- readLines("67_binned_linear_sigmoid.R")
eval(parse(text = src[1:(grep("^xg <- seq", src) - 1)]))   # v2 sample `base`, fe_rhs, vc(), loc, ir
base <- base[base$Site_ID < 980000, ]   # 67's sample includes the Hawaii additions; added here per variant
base$REALM <- loc$REALM[match(base$coord_id, loc$coord_id)]

Hw <- read.csv("bleaching_additions/data/hawaii/hawaii_additions_surveys.csv")
for (k in c("keep", "post_peak", "keep_peak_bleach")) Hw[[k]] <- as.logical(Hw[[k]])   # written by pandas as True / False
Hw$region <- ir$impact_region[match(loc$ECOREGION[match(Hw$coord_id, loc$coord_id)], ir$ECOREGION)]
Hw$REALM <- loc$REALM[match(Hw$coord_id, loc$coord_id)]
stopifnot(!any(is.na(Hw$region)))
cols <- intersect(names(base), names(Hw))
multi <- function(d) d %>% group_by(Site_ID) %>% filter(n() >= 2) %>% ungroup()
variants <- list(
  none = Hw[0, cols],
  main = Hw[Hw$keep, cols],
  peak_bleach = multi(Hw[Hw$keep_peak_bleach & !Hw$post_peak, ])[, cols],
  gcbd_link = {
    g <- Hw[!Hw$post_peak & (Hw$keep | !is.na(Hw$gcbd_site)), ]
    g$Site_ID <- ifelse(is.na(g$gcbd_site), g$Site_ID, g$gcbd_site)
    g[, cols]
  })
hawaii_eco <- c("Eastern Hawaii", "Northwestern Hawaiian Islands")
groups <- list(SW_Pacific_EIP = function(d) d$region == "Central_Pacific", EIP_realm = function(d) d$REALM == "Eastern Indo-Pacific",
               Hawaii = function(d) d$Ecoregion_Name %in% hawaii_eco, Global = function(d) rep(TRUE, nrow(d)))
out <- list()
for (v in names(variants)) for (g in names(groups)) {
  d <- bind_rows(base[, cols], variants[[v]])
  d <- d[groups[[g]](d), ]
  m <- tryCatch(feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE), error = function(e) NULL)
  if (is.null(m)) next
  u <- d[obs(m), ]
  V <- vc(m, g)
  yrs4 <- u %>% filter(DHW >= 4) %>% distinct(Date_Year) %>% nrow()
  out[[length(out) + 1]] <- data.frame(variant = v, group = g, n = nobs(m), hawaii_added = nrow(variants[[v]]),
    n_dhw4 = sum(u$DHW >= 4), years_dhw4 = yrs4, slope = coef(m)[["DHW"]], se = sqrt(V$V[1, 1]), se_method = V$method)
  cat(sprintf("%-12s %-15s n=%5d dhw4=%4d (%2d yrs) slope=%6.2f (%.2f) %s\n", v, g, nobs(m), sum(u$DHW >= 4), yrs4,
              coef(m)[["DHW"]], sqrt(V$V[1, 1]), V$method))
}
write.csv(bind_rows(out), "bleaching_additions/exploratory/hawaii/data/compare_models.csv", row.names = FALSE)
