### panel_additions.R
### Survey additions to the v2 impact-model panel beyond the Coracle data (user decisions 2026-10-30; rules and sources
### in data_sources_search.md and bleaching_additions/README.md): the kept site-months (keep: post-peak rule of
### bleaching_additions/additions_utils.py, sites with >= 2 site-months) with an observed DHW of every source of
### bleaching_additions/data/additions_surveys.csv (08_combine.py, user 2026-11-09): gbr (AIMS / JCU / GBRMPA / GCBE3),
### hawaii (HCBC + GCBE3), nwpacific (Monitoring Sites 1000 + GCBE3), atlantic (NOAA CRW database + FRRP DRM), noaa_crw
### (NOAA CRW database, other provinces) and fiji (MERMAID 2025-26 at existing Coracle sites, which keep their Site_ID).
### panel_additions(cols) returns them, in that order, with the columns cols + addition (source) + dataset (label in the
### benchmark panel: gbr_external_<survey type> for the GBR, otherwise = addition). Sourced by 53, 66, 67 and the
### exploratory comparisons. options(panel_additions = c(...)) restricts the sources; keep_only = FALSE returns all
### candidate site-months (with keep, DHW may be NA).

panel_additions <- function(cols, root = "~/Documents/projects/Coracle_forecast/", keep_only = TRUE) {
  A <- read.csv(paste0(root, "bleaching_additions/data/additions_surveys.csv"))
  A <- A[A$addition %in% getOption("panel_additions", unique(A$addition)), ]
  A$keep <- as.logical(A$keep)
  if (keep_only) A <- A[A$keep & !is.na(A$DHW), ]
  A <- A[, unique(c(cols, "addition", "dataset"))]
  if (keep_only) stopifnot(!any(duplicated(paste(A$Site_ID, A$Date_Year, A$Date_Month))))
  print(table(A$addition))
  A
}
