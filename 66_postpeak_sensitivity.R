### 66_postpeak_sensitivity.R  (sensitivity test for the survey exclusions; user decision 2026-10-29)
### Main specification (option a, 65 / 53): targeted exclusions only (Tanzania July-November 2024 post-peak mortality
### surveys, Madagascar 2016 MERMAID surveys without a pale category). Sensitivity (option b): a general post-peak rule
### applied to all Coracle surveys - excluded if the maximum DHW in the previous N months (N = 6 or 9, extravars columns
### max_dhw_<N>mon, survey month included) reached >= 4 and the DHW at the survey is below half of it - plus the
### Madagascar 2016 protocol rule. Surveys without prior heat (no bleaching or non-heat bleaching) are never excluded.
### Linear DHW-only slopes (v2_linear form, fixed effects and Conley 200 km SEs as 53) per impact model.
### Output: tables/postpeak_sensitivity.{tex,pdf,jpg}, model_outputs/postpeak_sensitivity.csv. Run locally after 65.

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
          "Ecoregion_Name", "Realm_Name", "DHW", "coord_id", "max_dhw_6mon", "max_dhw_9mon")
base <- bind_rows(DF[, cols], S[, intersect(cols, names(S))]) %>%
  filter(!is.na(DHW), !is.na(Percent_Bleached), !is.na(Site_ID), !is.na(Date_Year), !is.na(Date_Month), !is.na(Ecoregion_Name))
pr <- "~/Documents/projects/Coracle_forecast/data/"
loc <- read.csv(paste0(pr, "location_regions.csv"))
ir <- read.csv(paste0(pr, "impact_regions_2026-10-29.csv"))
base$region <- ir$impact_region[match(loc$ECOREGION[match(base$coord_id, loc$coord_id)], ir$ECOREGION)]
X <- read.csv(paste0(pr, "excluded_surveys.csv"))
key <- paste(base$Site_ID, base$Date_Year, base$Date_Month)
coracle <- base$Site_ID < 900000
targeted <- coracle & key %in% paste(X$Site_ID, X$Date_Year, X$Date_Month)
protocol <- coracle & key %in% with(X[X$reason == "protocol_no_pale", ], paste(Site_ID, Date_Year, Date_Month))
postpeak <- function(N) { mx <- base[[paste0("max_dhw_", N, "mon")]]; coracle & !is.na(mx) & mx >= 4 & base$DHW < 0.5 * mx }
variants <- list("All surveys" = rep(FALSE, nrow(base)), "(a) Targeted (main)" = targeted,
                 "(b) 6-month rule" = postpeak(6) | protocol, "(b) 9-month rule" = postpeak(9) | protocol)

fe_rhs <- "| Site_ID + Date_Year + Ecoregion_Name^Date_Month"
models <- c("Global", "GBR", "Coral_Triangle", "Caribbean", "East_Africa", "SW_Pacific", "Red_Sea")
R <- list()
for (v in names(variants)) for (r in models) {
  d <- base[!variants[[v]] & (r == "Global" | base$region %in% r), ]
  m <- feols(as.formula(paste("Percent_Bleached ~ DHW", fe_rhs)), data = d, notes = FALSE)
  V <- suppressWarnings(vcov_conley(m, lat = "Latitude_Degrees", lon = "Longitude_Degrees", cutoff = 200, distance = "spherical"))
  R[[length(R) + 1]] <- data.frame(variant = v, model = r, n_excluded = sum(variants[[v]] & (r == "Global" | base$region %in% r)),
                                   n = nobs(m), b = coef(m)[["DHW"]], se = sqrt(abs(V[1, 1])))
  # Conley covariance not positive definite (East Africa, 6-month rule): no standard error
  if (R[[length(R)]]$se < 1e-6) R[[length(R)]]$se <- NA
}
R <- bind_rows(R)
write.csv(R, "~/Documents/projects/Coracle_forecast/model_outputs/postpeak_sensitivity.csv", row.names = FALSE)
print(R)

lab <- c(Global = "Global", GBR = "Great Barrier Reef", Coral_Triangle = "Coral Triangle", Caribbean = "Caribbean",
         East_Africa = "East Africa", SW_Pacific = "SW Pacific", Red_Sea = "Red Sea")
body <- sapply(models, function(r) {
  x <- R[R$model == r, ]
  paste(c(lab[[r]], sprintf("%.2f (%s) & %s", x$b, ifelse(is.na(x$se), "n/a", sprintf("%.2f", x$se)), format(x$n_excluded, big.mark = ","))), collapse = " & ")
})
caption <- paste0("Sensitivity of the impact-model DHW slopes (\\% bleached per $^\\circ$C-week; linear, DHW only, ",
  "fixed effects site + year + ecoregion $\\times$ month, Conley 200 km standard errors in brackets) to the exclusion of ",
  "post-peak and inconsistent surveys; excl. = number of surveys excluded. (a) Main specification: targeted exclusions ",
  "of Tanzania July--November 2024 MERMAID surveys (2--7 months after the 2024 heat peak; mostly recently dead colonies) ",
  "and Madagascar 2016 MERMAID surveys (no pale category recorded). (b) General post-peak rule: Coracle surveys whose ",
  "maximum DHW in the previous 6 or 9 months reached $\\geq$ 4 while the DHW at the survey is below half of that maximum, ",
  "plus the Madagascar 2016 protocol rule. Surveys without prior heat stress are never excluded. n/a: Conley covariance not positive definite.")
tex <- paste0("\\documentclass[border=12pt]{standalone}\n\\usepackage[T1]{fontenc}\n\\usepackage{caption}\n",
  "\\captionsetup{font=small,labelfont=bf}\n\\begin{document}\n\\begin{minipage}{17cm}\n\\captionof{table}{", caption, "}\n",
  "\\centering\n\\footnotesize\n\\begin{tabular}{lrrrrrrrr}\n\\hline\n",
  " & \\multicolumn{2}{c}{All surveys} & \\multicolumn{2}{c}{(a) Targeted (main)} & \\multicolumn{2}{c}{(b) 6-month rule} & \\multicolumn{2}{c}{(b) 9-month rule} \\\\\n",
  "Model & Slope & Excl. & Slope & Excl. & Slope & Excl. & Slope & Excl. \\\\\n\\hline\n",
  paste(body, collapse = " \\\\\n"), " \\\\\n\\hline\n\\end{tabular}\n\\end{minipage}\n\\end{document}\n")
setwd("~/Documents/projects/Coracle_forecast")
writeLines(tex, "tables/postpeak_sensitivity.tex")
system("pdflatex -interaction=nonstopmode -output-directory tables tables/postpeak_sensitivity.tex > /dev/null")
system("pdftoppm -jpeg -r 300 -singlefile tables/postpeak_sensitivity.pdf tables/postpeak_sensitivity")
file.remove(c("tables/postpeak_sensitivity.aux", "tables/postpeak_sensitivity.log"))
cat("Saved tables/postpeak_sensitivity.{tex,pdf,jpg}\n")
