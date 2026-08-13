library(here)
here::i_am("complex_clustering.R")

# ---------------------------------------------------------------------------
# Exploratory analysis: how are individual FOD fires aggregated into
# ICS-209-PLUS "complexes"?
#
# This is a first pass, purely descriptive: it characterizes the spatial and
# temporal spread *within* known complexes, grouped two ways regionally -
# PYROME (fine-grained fire-regime zones) and GACC (coarse dispatch regions,
# a better fit once a pyrome/region doesn't have many complexes to work with)
# - to get a feel for where a space/time/fire-count threshold might
# eventually sit. It does not yet fit or validate any threshold against
# fires that were NOT merged into a complex.
# ---------------------------------------------------------------------------

required_pkgs <- c("dplyr", "lubridate", "ggplot2", "DBI", "odbc", "sf")
for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(dplyr)
library(lubridate)
library(ggplot2)
library(DBI)
library(odbc)
library(sf)

out_dir <- here("output")
if (!dir.exists(out_dir)) dir.create(out_dir)

accdb_path <- here("FPA_FOD_20260720_FMI_INTERNAL_USE_ONLY.accdb")
pyrome_shp_path <- here("Pyromes_CONUS_20200206", "Pyromes_CONUS_20200206.shp")
gacc_shp_path <- here(
  "DMP_NationalGACCBoundaries_Public_2590365397140920773",
  "National_GACC_Boundaries.shp"
)

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------

# The raw FPA-FOD "Fires" table (accdb) is the current fire census - it
# supersedes FOD_Pyromes_merge.csv (2.30M rows, through 2020) with 2.66M rows
# through 2024. It does NOT carry a PYROME column though - that was added to
# the old CSV by a separate GIS spatial join, so we redo that join here
# ourselves against the pyrome polygon layer.
con <- dbConnect(odbc::odbc(), .connection_string = sprintf(
  "Driver={Microsoft Access Driver (*.mdb, *.accdb)};Dbq=%s;", accdb_path
))
fod <- dbGetQuery(con, "SELECT FOD_ID, STATE, FIRE_YEAR, DISCOVERY_DATE, LATITUDE, LONGITUDE FROM Fires")
dbDisconnect(con)
fod$FOD_ID <- as.character(fod$FOD_ID)

# Two regional groupings are derived by point-in-polygon join against the
# fire's lat/long: PYROME (fine-grained, ~137 zones) and GACC (coarse, 10
# national dispatch regions). Pyrome polygons are CONUS-only, so fires in
# AK/HI/PR end up with PYROME = NA; the GACC layer covers the whole country
# (including AK/HI/territories), so its match rate should be near-complete.
fod_pts <- fod %>%
  filter(!is.na(LATITUDE), !is.na(LONGITUDE)) %>%
  st_as_sf(coords = c("LONGITUDE", "LATITUDE"), crs = 4326, remove = FALSE)

pyromes <- st_read(pyrome_shp_path, quiet = TRUE)
pyrome_join <- st_join(st_transform(fod_pts, st_crs(pyromes)), pyromes[, "PYROME"], join = st_intersects, left = TRUE)

gacc <- st_read(gacc_shp_path, quiet = TRUE)
gacc_join <- st_join(st_transform(fod_pts, st_crs(gacc)), gacc[, "GACCAbbrev"], join = st_intersects, left = TRUE)

fod <- fod %>%
  left_join(st_drop_geometry(pyrome_join) %>% select(FOD_ID, PYROME), by = "FOD_ID") %>%
  left_join(st_drop_geometry(gacc_join) %>% select(FOD_ID, GACC = GACCAbbrev), by = "FOD_ID")
fod$PYROME <- as.character(fod$PYROME)
fod$GACC <- as.character(fod$GACC)

cat(sprintf(
  "Loaded %d fires from accdb; PYROME assigned for %.1f%% (CONUS-only layer), GACC assigned for %.1f%%\n",
  nrow(fod), 100 * mean(!is.na(fod$PYROME)), 100 * mean(!is.na(fod$GACC))
))

complex_df <- read.csv(
  here("ics209plusv3.0-wf_complex-summary-draft-2026-07-20.csv"),
  stringsAsFactors = FALSE
)
complex_df$FOD_ID <- as.character(complex_df$FOD_ID)

# ---------------------------------------------------------------------------
# Attach PYROME + GACC to each complex member fire (via FOD_ID), and parse dates
# ---------------------------------------------------------------------------

members <- complex_df %>%
  left_join(fod %>% select(FOD_ID, PYROME, GACC, FOD_STATE = STATE), by = "FOD_ID") %>%
  mutate(
    discovery_dt = as.POSIXct(DISCOVERY_DATE, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"),
    lat = as.numeric(POO_LATITUDE),
    lon = as.numeric(POO_LONGITUDE)
  )

fod_matched <- !is.na(members$PYROME) | !is.na(members$GACC)
cat(sprintf(
  "Matched %d of %d complex member records to FOD (%.1f%%) -> PYROME available for %.1f%%, GACC for %.1f%%\n",
  sum(fod_matched), nrow(members), 100 * mean(fod_matched),
  100 * mean(!is.na(members$PYROME)), 100 * mean(!is.na(members$GACC))
))

# ---------------------------------------------------------------------------
# Haversine great-circle distance (km) - avoids adding a geosphere dependency
# ---------------------------------------------------------------------------

haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- 6371
  p1 <- lat1 * pi / 180
  p2 <- lat2 * pi / 180
  dlat <- (lat2 - lat1) * pi / 180
  dlon <- (lon2 - lon1) * pi / 180
  a <- sin(dlat / 2)^2 + cos(p1) * cos(p2) * sin(dlon / 2)^2
  2 * r * asin(pmin(1, sqrt(a)))
}

mode_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

# ---------------------------------------------------------------------------
# Per-complex summary (member-level aggregates)
# ---------------------------------------------------------------------------

complex_summary <- members %>%
  group_by(CPLX_INCIDENT_ID) %>%
  summarise(
    complex_name = first(na.omit(COMPLEX_NAME)),
    n_members = n(),
    n_members_matched = sum(!is.na(PYROME) | !is.na(GACC)),
    n_pyromes = n_distinct(PYROME[!is.na(PYROME)]),
    primary_pyrome = mode_or_na(PYROME),
    n_gaccs = n_distinct(GACC[!is.na(GACC)]),
    primary_gacc = mode_or_na(GACC),
    start_year = first(START_YEAR),
    .groups = "drop"
  )

# ---------------------------------------------------------------------------
# Within-complex fire pairs (long format: one row per fire-pair within a
# complex) - this is the basis for both the summary stats below and the
# distance/day-gap histograms further down.
# ---------------------------------------------------------------------------

complex_pairs <- members %>%
  filter(!is.na(lat), !is.na(lon), !is.na(discovery_dt)) %>%
  group_by(CPLX_INCIDENT_ID) %>%
  filter(n() >= 2) %>%
  group_modify(~ {
    idx <- combn(nrow(.x), 2)
    tibble(
      dist_km = haversine_km(.x$lat[idx[1, ]], .x$lon[idx[1, ]], .x$lat[idx[2, ]], .x$lon[idx[2, ]]),
      day_gap = abs(as.numeric(difftime(.x$discovery_dt[idx[1, ]], .x$discovery_dt[idx[2, ]], units = "days")))
    )
  }) %>%
  ungroup()

pair_stats <- complex_pairs %>%
  group_by(CPLX_INCIDENT_ID) %>%
  summarise(
    max_km = max(dist_km), median_km = median(dist_km),
    max_day_gap = max(day_gap), median_day_gap = median(day_gap),
    .groups = "drop"
  )

complex_summary <- complex_summary %>% left_join(pair_stats, by = "CPLX_INCIDENT_ID")

complex_pairs <- complex_pairs %>%
  left_join(complex_summary %>% select(CPLX_INCIDENT_ID, primary_pyrome, primary_gacc), by = "CPLX_INCIDENT_ID")

write.csv(complex_summary, file.path(out_dir, "complex_summary_by_fire.csv"), row.names = FALSE)

cat(sprintf(
  "\n%d complexes total; %d have >=2 members with usable coordinates/dates (internal spread computable)\n",
  nrow(complex_summary), sum(!is.na(complex_summary$max_km))
))

# ---------------------------------------------------------------------------
# Overall descriptive stats (complexes with computable internal spread)
# ---------------------------------------------------------------------------

spread <- complex_summary %>% filter(!is.na(max_km))

cat("\n--- Complex size (member fires) ---\n")
print(summary(complex_summary$n_members))

cat("\n--- Max within-complex distance (km) ---\n")
print(quantile(spread$max_km, c(.25, .5, .75, .9, .95, 1), na.rm = TRUE))

cat("\n--- Max within-complex day gap (days) ---\n")
print(quantile(spread$max_day_gap, c(.25, .5, .75, .9, .95, 1), na.rm = TRUE))

# ---------------------------------------------------------------------------
# Per-pyrome breakdown (regional variation in typical spread)
# ---------------------------------------------------------------------------

pyrome_summary <- spread %>%
  filter(!is.na(primary_pyrome)) %>%
  group_by(primary_pyrome) %>%
  summarise(
    n_complexes = n(),
    median_n_members = median(n_members),
    median_max_km = median(max_km),
    p90_max_km = quantile(max_km, .9),
    median_max_day_gap = median(max_day_gap),
    p90_max_day_gap = quantile(max_day_gap, .9),
    .groups = "drop"
  ) %>%
  arrange(desc(n_complexes))

write.csv(pyrome_summary, file.path(out_dir, "complex_summary_by_pyrome.csv"), row.names = FALSE)

cat("\n--- Per-pyrome summary (pyromes with >=5 complexes) ---\n")
print(as.data.frame(pyrome_summary %>% filter(n_complexes >= 5)), row.names = FALSE)

# ---------------------------------------------------------------------------
# Per-GACC breakdown (same idea, coarser regions - only 10 nationally, so
# every group should have enough complexes to summarize without a min-count
# filter)
# ---------------------------------------------------------------------------

gacc_summary <- spread %>%
  filter(!is.na(primary_gacc)) %>%
  group_by(primary_gacc) %>%
  summarise(
    n_complexes = n(),
    median_n_members = median(n_members),
    median_max_km = median(max_km),
    p90_max_km = quantile(max_km, .9),
    median_max_day_gap = median(max_day_gap),
    p90_max_day_gap = quantile(max_day_gap, .9),
    .groups = "drop"
  ) %>%
  arrange(desc(n_complexes))

write.csv(gacc_summary, file.path(out_dir, "complex_summary_by_gacc.csv"), row.names = FALSE)

cat("\n--- Per-GACC summary ---\n")
print(as.data.frame(gacc_summary), row.names = FALSE)

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

p_size_hist <- ggplot(complex_summary, aes(x = n_members)) +
  geom_histogram(binwidth = 1, boundary = 0) +
  labs(title = "Number of member fires per complex", x = "Member fires", y = "Count of complexes")
ggsave(file.path(out_dir, "complex_size_hist.png"), p_size_hist, width = 7, height = 5)

p_scatter <- ggplot(spread, aes(x = max_day_gap, y = max_km, size = n_members)) +
  geom_point(alpha = 0.5) +
  scale_size_continuous(name = "Member fires") +
  labs(
    title = "Within-complex spatial vs temporal spread",
    x = "Max day gap between member fires (days)",
    y = "Max distance between member fires (km)"
  )
ggsave(file.path(out_dir, "complex_spread_scatter.png"), p_scatter, width = 7, height = 5)

top_pyromes <- pyrome_summary %>% filter(n_complexes >= 10) %>% pull(primary_pyrome)
p_box <- spread %>%
  filter(primary_pyrome %in% top_pyromes) %>%
  ggplot(aes(x = reorder(primary_pyrome, max_km, median), y = max_km)) +
  geom_boxplot() +
  coord_flip() +
  labs(
    title = "Within-complex max distance by pyrome (pyromes with >=10 complexes)",
    x = "Pyrome", y = "Max distance between member fires (km)"
  )
ggsave(file.path(out_dir, "complex_spread_by_pyrome.png"), p_box, width = 7, height = 8)

p_box_gacc <- spread %>%
  filter(!is.na(primary_gacc)) %>%
  ggplot(aes(x = reorder(primary_gacc, max_km, median), y = max_km)) +
  geom_boxplot() +
  coord_flip() +
  labs(
    title = "Within-complex max distance by GACC",
    x = "GACC", y = "Max distance between member fires (km)"
  )
ggsave(file.path(out_dir, "complex_spread_by_gacc.png"), p_box_gacc, width = 7, height = 6)

# ---------------------------------------------------------------------------
# Histograms of within-complex fire-pair distances and day gaps - national,
# per-pyrome, and per-GACC
# ---------------------------------------------------------------------------

p_hist_dist_national <- ggplot(complex_pairs, aes(x = dist_km)) +
  geom_histogram(bins = 50) +
  labs(
    title = "Within-complex pairwise fire distances (national)",
    x = "Distance between fire pair (km)", y = "Count of fire pairs"
  )
ggsave(file.path(out_dir, "hist_distance_national.png"), p_hist_dist_national, width = 7, height = 5)

p_hist_gap_national <- ggplot(complex_pairs, aes(x = day_gap)) +
  geom_histogram(bins = 50) +
  labs(
    title = "Within-complex pairwise day gaps (national)",
    x = "Day gap between fire pair (days)", y = "Count of fire pairs"
  )
ggsave(file.path(out_dir, "hist_day_gap_national.png"), p_hist_gap_national, width = 7, height = 5)

p_hist_dist_pyrome <- complex_pairs %>%
  filter(primary_pyrome %in% top_pyromes) %>%
  ggplot(aes(x = dist_km)) +
  geom_histogram(bins = 30) +
  facet_wrap(~primary_pyrome, scales = "free_y") +
  labs(
    title = "Within-complex pairwise fire distances by pyrome (pyromes with >=10 complexes)",
    x = "Distance between fire pair (km)", y = "Count of fire pairs"
  )
ggsave(file.path(out_dir, "hist_distance_by_pyrome.png"), p_hist_dist_pyrome, width = 12, height = 10)

p_hist_gap_pyrome <- complex_pairs %>%
  filter(primary_pyrome %in% top_pyromes) %>%
  ggplot(aes(x = day_gap)) +
  geom_histogram(bins = 30) +
  facet_wrap(~primary_pyrome, scales = "free_y") +
  labs(
    title = "Within-complex pairwise day gaps by pyrome (pyromes with >=10 complexes)",
    x = "Day gap between fire pair (days)", y = "Count of fire pairs"
  )
ggsave(file.path(out_dir, "hist_day_gap_by_pyrome.png"), p_hist_gap_pyrome, width = 12, height = 10)

p_hist_dist_gacc <- complex_pairs %>%
  filter(!is.na(primary_gacc)) %>%
  ggplot(aes(x = dist_km)) +
  geom_histogram(bins = 30) +
  facet_wrap(~primary_gacc, scales = "free_y") +
  labs(
    title = "Within-complex pairwise fire distances by GACC",
    x = "Distance between fire pair (km)", y = "Count of fire pairs"
  )
ggsave(file.path(out_dir, "hist_distance_by_gacc.png"), p_hist_dist_gacc, width = 10, height = 8)

p_hist_gap_gacc <- complex_pairs %>%
  filter(!is.na(primary_gacc)) %>%
  ggplot(aes(x = day_gap)) +
  geom_histogram(bins = 30) +
  facet_wrap(~primary_gacc, scales = "free_y") +
  labs(
    title = "Within-complex pairwise day gaps by GACC",
    x = "Day gap between fire pair (days)", y = "Count of fire pairs"
  )
ggsave(file.path(out_dir, "hist_day_gap_by_gacc.png"), p_hist_gap_gacc, width = 10, height = 8)

# ---------------------------------------------------------------------------
# Outlier QA - write out the member-fire detail for the most extreme
# complexes (by max distance and by max day gap) so they can be checked by
# hand: is this a genuinely sprawling complex, or a reporting/matching error
# (bad FOD_ID match, coordinate typo, wrong date)? FOD_STATE (the state FOD
# assigns from the fire's own lat/long) vs POO_STATE (self-reported in the
# complex file) is a cheap automated red flag - a mismatch usually means a
# bad match/coordinate rather than a real cross-state complex.
# ---------------------------------------------------------------------------

n_outliers <- 15
outlier_ids <- union(
  spread %>% slice_max(max_km, n = n_outliers) %>% pull(CPLX_INCIDENT_ID),
  spread %>% slice_max(max_day_gap, n = n_outliers) %>% pull(CPLX_INCIDENT_ID)
)

outlier_detail <- members %>%
  filter(CPLX_INCIDENT_ID %in% outlier_ids) %>%
  left_join(complex_summary %>% select(CPLX_INCIDENT_ID, max_km, max_day_gap), by = "CPLX_INCIDENT_ID") %>%
  transmute(
    CPLX_INCIDENT_ID, complex_name = COMPLEX_NAME, FOD_ID, FOD_FIRE_NAME,
    discovery_dt, lat, lon, POO_STATE, FOD_STATE,
    state_mismatch = !is.na(FOD_STATE) & !is.na(POO_STATE) & FOD_STATE != POO_STATE,
    PYROME, GACC, ACRES, complex_max_km = max_km, complex_max_day_gap = max_day_gap
  ) %>%
  arrange(desc(complex_max_km), CPLX_INCIDENT_ID, discovery_dt)

write.csv(outlier_detail, file.path(out_dir, "outliers_to_review.csv"), row.names = FALSE)

cat(sprintf(
  "\n--- Outlier QA: %d complexes flagged (top %d by max distance, top %d by max day gap) ---\n",
  length(outlier_ids), n_outliers, n_outliers
))
cat(sprintf(
  "%d of %d member rows in those complexes have a FOD/complex-file state mismatch (check these first) -> %s\n",
  sum(outlier_detail$state_mismatch, na.rm = TRUE), nrow(outlier_detail),
  file.path(out_dir, "outliers_to_review.csv")
))

cat(sprintf("\nOutputs written to %s\n", out_dir))
