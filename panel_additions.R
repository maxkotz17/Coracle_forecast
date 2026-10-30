### panel_additions.R
### Survey additions to the v2 impact-model panel beyond Coracle + gbr_external (user decisions 2026-10-30; rules and
### sources in data_sources_search.md): kept site-months (keep: sites with >= 2 site-months, post-peak repeat rounds
### excluded) of hawaii_external/04 (HCBC + GCBE3 Hawaii), nwpacific_external/04 (Monitoring Sites 1000 + GCBE3 NW Pacific),
### Atlantic_external/04 (NOAA CRW database + FRRP DRM 2005-2024), noaa_crw_external/04 (NOAA CRW database, other regions)
### and mermaid_topup (Fiji MERMAID 2025-26 at existing Coracle sites, which keep their Coracle Site_ID).
### panel_additions(cols) returns them with the columns cols (+ addition = source folder). Sourced by 53 and 67.
### options(panel_additions = c(...)) restricts the sources (used by the per-source comparison scripts, 05 of each folder).

panel_additions <- function(cols, root = "~/Documents/projects/Coracle_forecast/") {
  files <- c(hawaii = "hawaii_external/data/hawaii_additions_surveys.csv",
             nwpacific = "nwpacific_external/data/nwp_additions_surveys.csv",
             atlantic = "Atlantic_external/data/atl_additions_surveys.csv",
             noaa_crw = "noaa_crw_external/data/noaa_additions_surveys.csv",
             fiji = "mermaid_topup/data/fiji_additions_surveys.csv")
  files <- files[names(files) %in% getOption("panel_additions", names(files))]
  out <- lapply(names(files), function(k) {
    A <- read.csv(paste0(root, files[[k]]))
    A <- A[as.logical(A$keep) & !is.na(A$DHW), ]
    A <- A[, cols]
    A$addition <- k
    A
  })
  A <- do.call(rbind, out)
  stopifnot(!any(duplicated(paste(A$Site_ID, A$Date_Year, A$Date_Month))))
  print(table(A$addition))
  A
}
