library(here)
here::i_am("duplicate_id.r")

# ---------------------------------------------------------------------------
# Duplicate record identification for INFORM_2023-2025_4DEDUP_20260811.accdb
#
# The database holds two tables of INFORM wildfire records in FOD format:
#
#   2023_2024_INFORM_FOD_FMT_4TRAINING  182,500 rows, GROUP_ID populated for
#                                       7,980 rows across 3,693 hand-reviewed
#                                       duplicate groups (the remaining rows
#                                       are unlabeled)
#   2025_INFORM_FOD_FMT                  97,165 rows, GROUP_ID entirely empty
#
# So the 2023-2024 table is a labeled example set and 2025 is the table that
# still needs deduplicating. This script uses the former to train a pairwise
# duplicate classifier and applies it to the latter.
#
# Duplicates here are NOT byte-identical rows. They are the same physical fire
# entered twice - typically once by the local reporting unit and once by an
# interagency feed - so the two records carry different FPA_ID / FOD_ID and
# often a different fire name, while agreeing closely on where and when the
# fire was and how big it got. The labeled pairs show the shape of it:
#
#   * 100.0% share a FIRE_YEAR and 99.98% share a STATE (safe blocking keys)
#   * 75% sit within 0.5 km and on the exact same discovery date
#   * but the tail is long - up to 414 km apart and up to 241 days apart
#   * only 31% have an exactly matching (normalized) fire name; one side is
#     frequently a numeric placeholder code rather than a real name
#   * FIRE_SIZE agreement carries much of the signal in that tail, and how
#     much it is worth depends on how rare the size value is (two fires at
#     exactly 196,000 acres is near-proof; two at 0.1 acres means nothing)
#
# Because no single rule covers that spread, the approach is:
#
#   1. deterministic tier - records sharing an FPA_ID are duplicates outright
#   2. blocking - reduce the O(n^2) pair space to a candidate set, using
#      several complementary keys so the long tail survives (99.7% of the
#      labeled pairs are retained)
#   3. a probability forest scored on pair features, trained on 2023 and
#      threshold-tuned against 2024 so the reported precision/recall come
#      from a year the model never saw
#   4. transitive closure over the surviving pairs, so a fire entered three
#      times lands in one group rather than three overlapping pairs
#
# Nothing is written back to the .accdb - all output is CSV under output/,
# with a proposed GROUP_ID so the results can be reviewed before any merge.
# ---------------------------------------------------------------------------

required_pkgs <- c("DBI", "odbc", "data.table", "ranger")
for (p in required_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(DBI)
library(odbc)
library(data.table)
library(ranger)

accdb_path <- here("INFORM_2023-2025_4DEDUP_20260811.accdb")
train_tbl  <- "2023_2024_INFORM_FOD_FMT_4TRAINING"
score_tbl  <- "2025_INFORM_FOD_FMT"

out_dir <- here("output")
if (!dir.exists(out_dir)) dir.create(out_dir)

set.seed(6655321)

# Tuning knobs. CELL_DEG/DAY_WINDOW control the spatial-temporal block; the
# BLOCK_CAP_* values stop a common key (0.1 acres, an empty name) from
# exploding into a block of thousands. Raising CELL_DEG or the caps buys
# recall at the cost of candidate volume - see the blocking recall figure the
# script prints for the labeled pairs.
CELL_DEG        <- 0.25   # ~27 km grid, compared over a 3x3 neighborhood
DAY_WINDOW      <- 7      # +/- days for the spatial-temporal block
BLOCK_CAP_NAME  <- 200
BLOCK_CAP_SIZE  <- 50
BLOCK_CAP_LOCAL <- 50
BLOCK_CAP_COORD <- 50
NEG_PER_POS     <- 50     # training-only negative downsampling ratio
N_TREES         <- 500

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- 6371
  p1 <- lat1 * pi / 180
  p2 <- lat2 * pi / 180
  a <- sin((lat2 - lat1) * pi / 180 / 2)^2 +
    cos(p1) * cos(p2) * sin((lon2 - lon1) * pi / 180 / 2)^2
  2 * r * asin(pmin(1, sqrt(a)))
}

# Upper-case, strip punctuation, collapse whitespace. "Right Fork of Laurel
# Creek" and "RIGHT FORK OF LAUREL CREEK" have to compare equal before any
# name-based blocking or similarity is meaningful.
norm_name <- function(x) {
  gsub("\\s+", " ", trimws(gsub("[^A-Z0-9 ]", " ", toupper(ifelse(is.na(x), "", x)))))
}

# "0637" -> 397 minutes past midnight.
time_minutes <- function(x) {
  x <- ifelse(is.na(x), "", trimws(x))
  ok <- grepl("^[0-9]{3,4}$", x)
  m <- rep(NA_real_, length(x))
  xx <- sprintf("%04d", suppressWarnings(as.integer(x[ok])))
  m[ok] <- as.integer(substr(xx, 1, 2)) * 60 + as.integer(substr(xx, 3, 4))
  m
}

read_table <- function(con, tbl) {
  d <- as.data.table(dbGetQuery(con, sprintf("SELECT * FROM [%s]", tbl)))
  d[, rid := .I]
  d[, nm := norm_name(FIRE_NAME)]
  d[, nm_key := ifelse(nm == "", NA_character_, nm)]
  d[, disc_day := as.numeric(as.Date(DISCOVERY_DATE))]
  d[, cont_day := as.numeric(as.Date(CONT_DATE))]
  d[, disc_min := time_minutes(DISCOVERY_TIME)]
  d[, rlat := round(LATITUDE, 4)]
  d[, rlon := round(LONGITUDE, 4)]
  # How common is this exact acreage within its state-year? Used to discount
  # a FIRE_SIZE match between two 0.1-acre fires.
  d[, size_n := .N, by = .(STATE, FIRE_YEAR, FIRE_SIZE)]
  d[]
}

# Pairs are stored as (i, j) with i < j so a pair has one representation.
pair_key <- function(i, j) paste(pmin(i, j), pmax(i, j))

# Group every record sharing an exact key, then emit all within-key pairs.
# Keys appearing in more than `cap` records are skipped - at that point the
# key is a common value rather than an identifier and contributes noise.
block_exact <- function(d, keycols, cap) {
  x <- d[, c("rid", keycols), with = FALSE]
  setnames(x, c("rid", paste0("k", seq_along(keycols))))
  kc <- paste0("k", seq_along(keycols))
  x <- x[complete.cases(x)]
  if (!nrow(x)) return(data.table(i = integer(), j = integer()))
  x[, .n := .N, by = kc]
  x <- x[.n >= 2 & .n <= cap]
  if (!nrow(x)) return(data.table(i = integer(), j = integer()))
  out <- x[, {
    ii <- combn(rid, 2)
    .(i = pmin(ii[1, ], ii[2, ]), j = pmax(ii[1, ], ii[2, ]))
  }, by = kc][, .(i, j)]
  unique(out)
}

# Spatial-temporal block: bucket each record into a lat/long cell, then match
# it against its own cell and the 8 surrounding ones so a pair straddling a
# cell boundary is not lost. Restricted to same state + year + date window.
block_spatial <- function(d, cellsz, daywin) {
  b <- d[!is.na(LATITUDE) & !is.na(LONGITUDE) & !is.na(disc_day),
         .(rid, STATE, FIRE_YEAR, cl = floor(LATITUDE / cellsz),
           co = floor(LONGITUDE / cellsz), disc_day)]
  if (!nrow(b)) return(data.table(i = integer(), j = integer()))
  offs <- CJ(a = -1:1, b = -1:1)
  probe <- rbindlist(lapply(seq_len(nrow(offs)), function(k) {
    b[, .(rid, STATE, FIRE_YEAR, cl = cl + offs$a[k], co = co + offs$b[k], disc_day)]
  }))
  m <- merge(probe, b,
             by = c("STATE", "FIRE_YEAR", "cl", "co"),
             allow.cartesian = TRUE, suffixes = c(".a", ".b"))
  unique(m[rid.a < rid.b & abs(disc_day.a - disc_day.b) <= daywin,
           .(i = rid.a, j = rid.b)])
}

# Union of all five blocks. Each targets a different way a duplicate pair can
# announce itself, and the labeled data shows none of them is sufficient
# alone (best single block recalls 91%; together, 99.7%).
make_candidates <- function(d) {
  bl <- list(
    spatial  = block_spatial(d, CELL_DEG, DAY_WINDOW),
    name     = block_exact(d, c("STATE", "FIRE_YEAR", "nm_key"), BLOCK_CAP_NAME),
    size     = block_exact(d, c("STATE", "FIRE_YEAR", "FIRE_SIZE"), BLOCK_CAP_SIZE),
    local_id = block_exact(d, c("STATE", "FIRE_YEAR", "LOCAL_INCIDENT_ID"), BLOCK_CAP_LOCAL),
    coord    = block_exact(d, c("STATE", "FIRE_YEAR", "rlat", "rlon"), BLOCK_CAP_COORD)
  )
  for (nm in names(bl)) cat(sprintf("    block %-9s %9d pairs\n", nm, nrow(bl[[nm]])))
  unique(rbindlist(bl))
}

# Jaccard overlap on name tokens - catches word reordering and added/dropped
# words ("STARKS CANAL SOUTH" vs "SOUTH STARKS CANAL") that edit distance
# penalizes heavily. Tokenizing the distinct names once and looking them up
# by index keeps this affordable over millions of pairs.
token_jaccard <- function(na, nb) {
  u <- unique(c(na, nb))
  toks <- lapply(strsplit(u, " ", fixed = TRUE), function(z) unique(z[nzchar(z)]))
  ia <- match(na, u)
  ib <- match(nb, u)
  vapply(seq_along(ia), function(k) {
    A <- toks[[ia[k]]]
    B <- toks[[ib[k]]]
    if (!length(A) || !length(B)) return(0)
    length(intersect(A, B)) / length(union(A, B))
  }, numeric(1))
}

# Normalized Levenshtein similarity, 1 = identical.
edit_sim <- function(na, nb) {
  nd <- mapply(function(x, y) adist(x, y)[1, 1], na, nb, USE.NAMES = FALSE)
  1 - nd / pmax(1, pmax(nchar(na), nchar(nb)))
}

eq_flag <- function(a, b) as.integer(!is.na(a) & !is.na(b) & a == b)
 

# Transitive closure over confirmed pairs: if A-B and B-C are both duplicates
# then A, B and C are one group. Weighted union with path compression.
connected_components <- function(n, i, j) {
  parent <- seq_len(n)
  find <- function(x) {
    while (parent[x] != x) {
      parent[x] <<- parent[parent[x]]
      x <- parent[x]
    }
    x
  }
  for (k in seq_along(i)) {
    ra <- find(i[k])
    rb <- find(j[k])
    if (ra != rb) parent[rb] <- ra
  }
  vapply(seq_len(n), find, integer(1))
}

# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------

cat("Reading", basename(accdb_path), "\n")
con <- dbConnect(odbc::odbc(), .connection_string = sprintf(
  "Driver={Microsoft Access Driver (*.mdb, *.accdb)};Dbq=%s;", accdb_path
))
train <- read_table(con, train_tbl)
score <- read_table(con, score_tbl)
dbDisconnect(con)

cat(sprintf("  %-36s %7d rows, %d labeled GROUP_IDs covering %d rows\n",
            train_tbl, nrow(train), uniqueN(train$GROUP_ID, na.rm = TRUE),
            sum(!is.na(train$GROUP_ID))))
cat(sprintf("  %-36s %7d rows, %d labeled GROUP_IDs\n",
            score_tbl, nrow(score), uniqueN(score$GROUP_ID, na.rm = TRUE)))

# ---------------------------------------------------------------------------
# Tier 1: exact identifier collisions
#
# FPA_ID is meant to be unique per record. Where it repeats, the rows are the
# same record ingested twice (in 2025 all but a handful agree on every single
# field except FOD_ID), so these need no model.
# ---------------------------------------------------------------------------

exact_dupes <- function(d, tbl) {
  d[, .n := .N, by = FPA_ID]
  ex <- d[.n > 1]
  d[, .n := NULL]
  if (nrow(ex)) {
    cmp <- setdiff(names(d), c("FOD_ID", "rid", "nm", "nm_key", "disc_day",
                               "cont_day", "disc_min", "rlat", "rlon", "size_n", ".n"))
    ident <- ex[, .(all_same = all(vapply(.SD, uniqueN, integer(1)) == 1)),
                by = FPA_ID, .SDcols = setdiff(cmp, "FPA_ID")]
    cat(sprintf("  %s: %d rows share an FPA_ID across %d ids; %d of those ids are identical on every other field\n",
                tbl, nrow(ex), uniqueN(ex$FPA_ID), sum(ident$all_same)))
  } else {
    cat(sprintf("  %s: no repeated FPA_ID\n", tbl))
  }
  ex[order(FPA_ID)]
}

cat("\n--- Tier 1: exact FPA_ID collisions ---\n")
ex_train <- exact_dupes(train, train_tbl)
ex_score <- exact_dupes(score, score_tbl)

# Pair form, so these can be merged into the same clustering as the model hits.
exact_pairs <- function(ex) {
  if (!nrow(ex)) return(data.table(i = integer(), j = integer()))
  ex[, .n := .N, by = FPA_ID]
  p <- ex[.n >= 2, {
    ii <- combn(rid, 2)
    .(i = pmin(ii[1, ], ii[2, ]), j = pmax(ii[1, ], ii[2, ]))
  }, by = FPA_ID][, .(i, j)]
  unique(p)
}
ex_pairs_score <- exact_pairs(ex_score)

# ---------------------------------------------------------------------------
# Tier 2: candidate generation
# ---------------------------------------------------------------------------

cat("\n--- Candidate generation (training table) ---\n")
cand_train <- make_candidates(train)
cat(sprintf("  %d unique candidate pairs from %d records\n", nrow(cand_train), nrow(train)))

# Ground truth: two records are duplicates iff they carry the same GROUP_ID.
truth <- train[!is.na(GROUP_ID), {
  if (.N < 2) NULL else {
    ii <- combn(rid, 2)
    .(i = pmin(ii[1, ], ii[2, ]), j = pmax(ii[1, ], ii[2, ]))
  }
}, by = GROUP_ID][, .(i, j)]
truth[, key := pair_key(i, j)]
cand_train[, key := pair_key(i, j)]

blk_recall <- mean(truth$key %in% cand_train$key)
cat(sprintf("  blocking recall against labeled pairs: %.2f%% (%d of %d retained)\n",
            100 * blk_recall, sum(truth$key %in% cand_train$key), nrow(truth)))
if (blk_recall < 0.95) {
  warning("Blocking recall below 95% - consider raising CELL_DEG, DAY_WINDOW or the block caps.")
}

cand_train[, is_dupe := as.integer(key %in% truth$key)]
cand_train[, year := train$FIRE_YEAR[i]]
cat(sprintf("  positives among candidates: %d (base rate %.3f%%)\n",
            sum(cand_train$is_dupe), 100 * mean(cand_train$is_dupe)))

cat("  building pair features...\n")
X_train <- build_features(train, cand_train)
feat_names <- names(X_train)

# ---------------------------------------------------------------------------
# Train on 2023, tune the threshold on 2024
#
# Every labeled group sits entirely within one calendar year, so splitting on
# FIRE_YEAR gives a clean holdout with no group leaking across the split.
# Negatives are downsampled for fitting only; the validation year keeps its
# full negative set so the precision figure is not flattered.
# ---------------------------------------------------------------------------

cat("\n--- Model ---\n")
fit_year <- 2023
val_year <- 2024

tr_idx <- which(cand_train$year == fit_year)
va_idx <- which(cand_train$year == val_year)

y_tr <- cand_train$is_dupe[tr_idx]
pos <- tr_idx[y_tr == 1]
neg <- tr_idx[y_tr == 0]
neg <- sample(neg, min(length(neg), NEG_PER_POS * length(pos)))
fit_idx <- c(pos, neg)

cat(sprintf("  fit on %d: %d positive / %d sampled negative pairs\n",
            fit_year, length(pos), length(neg)))

train_df <- cbind(X_train[fit_idx], dupe = factor(cand_train$is_dupe[fit_idx], levels = c(0, 1)))
rf <- ranger(dupe ~ ., data = train_df, num.trees = N_TREES, probability = TRUE,
             importance = "impurity", num.threads = 0, seed = 1)

score_pairs <- function(model, X) predict(model, data = X, num.threads = 0)$predictions[, "1"]

p_val <- score_pairs(rf, X_train[va_idx])
y_val <- cand_train$is_dupe[va_idx]

cat(sprintf("  validate on %d: %d positive / %d total candidate pairs\n",
            val_year, sum(y_val), length(y_val)))

grid <- seq(0.05, 0.95, by = 0.05)
metrics <- rbindlist(lapply(grid, function(t) {
  pred <- p_val >= t
  tp <- sum(pred & y_val == 1)
  fp <- sum(pred & y_val == 0)
  fn <- sum(!pred & y_val == 1)
  prec <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  rec <- if (tp + fn > 0) tp / (tp + fn) else NA_real_
  data.table(threshold = t, tp = tp, fp = fp, fn = fn, precision = prec,
             recall = rec, f1 = if (!is.na(prec) && !is.na(rec) && prec + rec > 0)
               2 * prec * rec / (prec + rec) else NA_real_)
}))
fwrite(metrics, file.path(out_dir, "dedup_threshold_metrics.csv"))

cat("\n  validation-year precision/recall by threshold:\n")
print(as.data.frame(metrics[, .(threshold, tp, fp, fn,
                                precision = round(precision, 4),
                                recall = round(recall, 4),
                                f1 = round(f1, 4))]), row.names = FALSE)

best <- metrics[which.max(f1)]
THRESHOLD <- best$threshold
cat(sprintf("\n  selected threshold %.2f (validation precision %.3f, recall %.3f, F1 %.3f)\n",
            THRESHOLD, best$precision, best$recall, best$f1))

cat("\n  top predictors by impurity importance:\n")
imp <- sort(ranger::importance(rf), decreasing = TRUE)
for (k in seq_len(min(12, length(imp)))) {
  cat(sprintf("    %-14s %8.1f\n", names(imp)[k], imp[k]))
}

# Refit on both labeled years now the threshold is fixed, so the model applied
# to 2025 has seen every available example.
cat("\n  refitting on both labeled years for scoring...\n")
y_all <- cand_train$is_dupe
pos_a <- which(y_all == 1)
neg_a <- which(y_all == 0)
neg_a <- sample(neg_a, min(length(neg_a), NEG_PER_POS * length(pos_a)))
final_df <- cbind(X_train[c(pos_a, neg_a)],
                  dupe = factor(y_all[c(pos_a, neg_a)], levels = c(0, 1)))
rf_final <- ranger(dupe ~ ., data = final_df, num.trees = N_TREES, probability = TRUE,
                   num.threads = 0, seed = 1)

# ---------------------------------------------------------------------------
# Score 2025
# ---------------------------------------------------------------------------

cat("\n--- Scoring", score_tbl, "---\n")
cand_score <- make_candidates(score)
cat(sprintf("  %d unique candidate pairs from %d records\n", nrow(cand_score), nrow(score)))

X_score <- build_features(score, cand_score)
cand_score[, prob := score_pairs(rf_final, X_score)]

hits <- cand_score[prob >= THRESHOLD]
cat(sprintf("  %d pairs at or above threshold %.2f\n", nrow(hits), THRESHOLD))

# Fold in the Tier 1 exact collisions, which bypass the model entirely.
ex_pairs_score[, prob := 1]
all_pairs <- unique(rbindlist(list(hits[, .(i, j, prob)], ex_pairs_score[, .(i, j, prob)])))
all_pairs <- all_pairs[order(-prob)][!duplicated(pair_key(i, j))]
cat(sprintf("  %d pairs after adding %d exact FPA_ID collisions\n",
            nrow(all_pairs), nrow(ex_pairs_score)))

comp <- connected_components(nrow(score), all_pairs$i, all_pairs$j)
score[, comp := comp]
score[, comp_n := .N, by = comp]

dupe_rows <- score[comp_n > 1]
setorder(dupe_rows, comp, FOD_ID)
dupe_rows[, PROPOSED_GROUP_ID := as.integer(factor(comp))]

n_groups <- uniqueN(dupe_rows$PROPOSED_GROUP_ID)
cat(sprintf("\n  %d duplicate groups covering %d records (%.2f%% of the table)\n",
            n_groups, nrow(dupe_rows), 100 * nrow(dupe_rows) / nrow(score)))
cat("  group size distribution:\n")
print(table(`records per group` = dupe_rows[, .N, by = PROPOSED_GROUP_ID]$N))

# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

keep_cols <- c("FOD_ID", "FPA_ID", "LOCAL_INCIDENT_ID", "FIRE_NAME", "FIRE_YEAR",
               "DISCOVERY_DATE", "DISCOVERY_TIME", "CONT_DATE", "FIRE_SIZE",
               "LATITUDE", "LONGITUDE", "STATE", "COUNTY", "NWCG_REPORTING_AGENCY",
               "NWCG_REPORTING_UNIT_ID", "SOURCE_REPORTING_UNIT", "OWNER_DESCR",
               "NWCG_GENERAL_CAUSE", "RelatedIrwinIDs")
keep_cols <- intersect(c(keep_cols, "Status"), names(score))

# One row per duplicate record, ordered so a group reads as a block.
groups_out <- dupe_rows[, c("PROPOSED_GROUP_ID", keep_cols), with = FALSE]
fwrite(groups_out, file.path(out_dir, "dedup_2025_duplicate_groups.csv"))

# One row per confirmed pair with the evidence behind it, for spot-checking
# the borderline scores.
pair_detail <- data.table(
  probability = round(all_pairs$prob, 4),
  a_FOD_ID = score$FOD_ID[all_pairs$i], b_FOD_ID = score$FOD_ID[all_pairs$j],
  a_FPA_ID = score$FPA_ID[all_pairs$i], b_FPA_ID = score$FPA_ID[all_pairs$j],
  a_FIRE_NAME = score$FIRE_NAME[all_pairs$i], b_FIRE_NAME = score$FIRE_NAME[all_pairs$j],
  a_DISCOVERY_DATE = score$DISCOVERY_DATE[all_pairs$i],
  b_DISCOVERY_DATE = score$DISCOVERY_DATE[all_pairs$j],
  a_FIRE_SIZE = score$FIRE_SIZE[all_pairs$i], b_FIRE_SIZE = score$FIRE_SIZE[all_pairs$j],
  a_LATITUDE = score$LATITUDE[all_pairs$i], b_LATITUDE = score$LATITUDE[all_pairs$j],
  a_LONGITUDE = score$LONGITUDE[all_pairs$i], b_LONGITUDE = score$LONGITUDE[all_pairs$j],
  a_STATE = score$STATE[all_pairs$i], b_STATE = score$STATE[all_pairs$j],
  a_UNIT = score$NWCG_REPORTING_UNIT_ID[all_pairs$i],
  b_UNIT = score$NWCG_REPORTING_UNIT_ID[all_pairs$j],
  dist_km = round(haversine_km(score$LATITUDE[all_pairs$i], score$LONGITUDE[all_pairs$i],
                               score$LATITUDE[all_pairs$j], score$LONGITUDE[all_pairs$j]), 4),
  day_gap = abs(score$disc_day[all_pairs$i] - score$disc_day[all_pairs$j]),
  exact_fpa_id = as.integer(score$FPA_ID[all_pairs$i] == score$FPA_ID[all_pairs$j])
)
setorder(pair_detail, -probability)
fwrite(pair_detail, file.path(out_dir, "dedup_2025_duplicate_pairs.csv"))

# Per-group rollup: how far apart the members are and how much they disagree,
# which is the quickest way to spot a group that was merged too aggressively.
grp_summary <- dupe_rows[, .(
  n_records = .N,
  fire_names = paste(unique(FIRE_NAME), collapse = " | "),
  fod_ids = paste(FOD_ID, collapse = " | "),
  state = first(STATE),
  first_discovery = min(DISCOVERY_DATE, na.rm = TRUE),
  last_discovery = max(DISCOVERY_DATE, na.rm = TRUE),
  day_span = as.numeric(diff(range(disc_day, na.rm = TRUE))),
  min_size = min(FIRE_SIZE, na.rm = TRUE),
  max_size = max(FIRE_SIZE, na.rm = TRUE),
  n_units = uniqueN(NWCG_REPORTING_UNIT_ID)
), by = PROPOSED_GROUP_ID]
grp_pmax <- pair_detail[, .(max_dist_km = max(dist_km, na.rm = TRUE)),
                        by = .(a_FOD_ID)]
setorder(grp_summary, -n_records, PROPOSED_GROUP_ID)
fwrite(grp_summary, file.path(out_dir, "dedup_2025_group_summary.csv"))

# QA on the training labels themselves: candidate pairs in 2023-2024 that the
# model scores as duplicates but that carry no shared GROUP_ID. Some will be
# model errors, but they are also where a missed label would show up, and the
# negatives used above assume there are none.
cand_train[, prob := score_pairs(rf_final, X_train)]
unlabeled_hits <- cand_train[prob >= THRESHOLD & is_dupe == 0]
setorder(unlabeled_hits, -prob)
ul <- head(unlabeled_hits, 5000)
ul_out <- data.table(
  probability = round(ul$prob, 4),
  a_FOD_ID = train$FOD_ID[ul$i], b_FOD_ID = train$FOD_ID[ul$j],
  a_GROUP_ID = train$GROUP_ID[ul$i], b_GROUP_ID = train$GROUP_ID[ul$j],
  a_FIRE_NAME = train$FIRE_NAME[ul$i], b_FIRE_NAME = train$FIRE_NAME[ul$j],
  a_DISCOVERY_DATE = train$DISCOVERY_DATE[ul$i],
  b_DISCOVERY_DATE = train$DISCOVERY_DATE[ul$j],
  a_FIRE_SIZE = train$FIRE_SIZE[ul$i], b_FIRE_SIZE = train$FIRE_SIZE[ul$j],
  a_STATE = train$STATE[ul$i], b_STATE = train$STATE[ul$j],
  dist_km = round(haversine_km(train$LATITUDE[ul$i], train$LONGITUDE[ul$i],
                               train$LATITUDE[ul$j], train$LONGITUDE[ul$j]), 4),
  day_gap = abs(train$disc_day[ul$i] - train$disc_day[ul$j])
)
fwrite(ul_out, file.path(out_dir, "dedup_2023_2024_unlabeled_candidates.csv"))
cat(sprintf("\n  %d pairs in %s score above threshold without a shared GROUP_ID (top %d written for review)\n",
            nrow(unlabeled_hits), train_tbl, nrow(ul_out)))

cat(sprintf("\nOutputs written to %s\n", out_dir))
cat("  dedup_2025_duplicate_groups.csv          one row per duplicate record, with PROPOSED_GROUP_ID\n")
cat("  dedup_2025_duplicate_pairs.csv           one row per confirmed pair, with score and evidence\n")
cat("  dedup_2025_group_summary.csv             per-group rollup for review\n")
cat("  dedup_threshold_metrics.csv              precision/recall sweep on the validation year\n")
cat("  dedup_2023_2024_unlabeled_candidates.csv possible missed labels in the training table\n")
