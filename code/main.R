# Z-AHP-TOPSIS (CSV-only, combined-section version)
# Recreated to use the 2 Combined sections in each DM CSV:
#   1) Fuzzy Restriction / Combined
#   2) Fuzzy Reliability / Combined

options(stringsAsFactors = FALSE)

# -----------------------------
# Paths
# -----------------------------
dm_paths <- c("../data/DM1_pairwise.csv", "../data/DM2_pairwise.csv", "../data/DM3_pairwise.csv")
pairwise_scale_path <- "../data/F_Z_restriction_reliability_for_pairwise_criteria_weights.csv"
alt_scale_path <- "../data/F_Z_restriction_reliability_for_alternatives.csv"
perf_path <- "../data/Performance_criteria.csv"

# -----------------------------
# Basic helpers
# -----------------------------
trim_chr <- function(x) trimws(as.character(x))

safe_num <- function(x) {
  x <- trim_chr(x)
  x[x == ""] <- NA
  suppressWarnings(as.numeric(x))
}

parse_num_token <- function(x) {
  x <- gsub("\\s+", "", trim_chr(x))
  if (grepl("^[-+]?[0-9]*\\.?[0-9]+/[-+]?[0-9]*\\.?[0-9]+$", x)) {
    parts <- strsplit(x, "/", fixed = TRUE)[[1]]
    return(as.numeric(parts[1]) / as.numeric(parts[2]))
  }
  as.numeric(x)
}

parse_tri_string <- function(x) {
  x <- trim_chr(x)
  x <- gsub("^\\(|\\)$", "", x)
  parts <- strsplit(x, ",", fixed = TRUE)[[1]]
  parts <- trim_chr(parts)
  if (length(parts) != 3) stop(paste("Invalid triangular fuzzy value:", x))
  c(parse_num_token(parts[1]), parse_num_token(parts[2]), parse_num_token(parts[3]))
}

tri <- function(a, b, c) c(as.numeric(a), as.numeric(b), as.numeric(c))
tri_add <- function(x, y) tri(x[1] + y[1], x[2] + y[2], x[3] + y[3])
tri_div_scalar <- function(x, s) tri(x[1] / s, x[2] / s, x[3] / s)
tri_mul_scalar <- function(x, s) tri(x[1] * s, x[2] * s, x[3] * s)
tri_mul <- function(x, y) tri(x[1] * y[1], x[2] * y[2], x[3] * y[3])
tri_inv <- function(x) tri(1 / x[3], 1 / x[2], 1 / x[1])
tri_pow <- function(x, p) tri(x[1]^p, x[2]^p, x[3]^p)
tri_centroid <- function(x) mean(x)
tri_defuzzify <- function(x) (x[1] + 2 * x[2] + x[3]) / 4
tri_distance <- function(x, y) sqrt(sum((x - y)^2) / 3)

tri_geomean <- function(tris) {
  m <- do.call(rbind, tris)
  tri(prod(m[,1])^(1/nrow(m)), prod(m[,2])^(1/nrow(m)), prod(m[,3])^(1/nrow(m)))
}

# -----------------------------
# Scale loading
# -----------------------------
make_scale_dict <- function(csv_path) {
  df <- read.csv(csv_path, check.names = FALSE)

  add_alias <- function(env, label, tri_value) {
    key_full <- trim_chr(label)
    if (!nzchar(key_full) || any(is.na(tri_value))) return()
    assign(key_full, tri_value, envir = env)
    short <- trim_chr(sub(":.*$", "", key_full))
    long <- trim_chr(sub("^[^:]*:\\s*", "", key_full))
    if (nzchar(short)) assign(short, tri_value, envir = env)
    if (nzchar(long)) assign(long, tri_value, envir = env)
  }

  restriction_env <- new.env(parent = emptyenv())
  reliability_env <- new.env(parent = emptyenv())

  for (i in seq_len(nrow(df))) {
    r_label <- df[i, 1]
    r_scale <- df[i, 2]
    rel_label <- df[i, 3]
    rel_scale <- df[i, 4]

    if (!is.na(r_label) && trim_chr(r_label) != "" && !is.na(r_scale) && trim_chr(r_scale) != "") {
      add_alias(restriction_env, r_label, parse_tri_string(r_scale))
    }
    if (!is.na(rel_label) && trim_chr(rel_label) != "" && !is.na(rel_scale) && trim_chr(rel_scale) != "") {
      add_alias(reliability_env, rel_label, parse_tri_string(rel_scale))
    }
  }

  list(restriction = restriction_env, reliability = reliability_env)
}

lookup_scale <- function(label, env) {
  key <- trim_chr(label)
  if (exists(key, envir = env, inherits = FALSE)) return(get(key, envir = env, inherits = FALSE))
  stop(paste("Unknown scale label:", key))
}

z_to_fuzzy <- function(restriction_value, reliability_value, scales) {
  r_txt <- trim_chr(restriction_value)
  rel_txt <- trim_chr(reliability_value)

  # direct fuzzy tuple support
  if (grepl("^\\(.*\\)$", r_txt)) return(parse_tri_string(r_txt))

  r_tri <- lookup_scale(r_txt, scales$restriction)
  rel_tri <- lookup_scale(rel_txt, scales$reliability)
  alpha <- tri_centroid(rel_tri)
  if (is.na(alpha) || alpha <= 0) stop(paste("Invalid reliability for:", r_txt, "/", rel_txt))
  tri_mul_scalar(r_tri, 1 / sqrt(alpha))
}

# -----------------------------
# DM combined-section parser
# -----------------------------
read_dm_raw <- function(path) {
  read.csv(path, header = FALSE, check.names = FALSE, fill = TRUE, stringsAsFactors = FALSE)
}

extract_combined_sections <- function(path) {
  df <- read_dm_raw(path)
  first_col <- trim_chr(df[[1]])
  second_col <- if (ncol(df) >= 2) trim_chr(df[[2]]) else rep("", nrow(df))

  combined_rows <- which(first_col == "Combined")
  if (length(combined_rows) != 2) {
    stop(sprintf("Expected 2 Combined sections in %s but found %d", basename(path), length(combined_rows)))
  }

  type_of <- function(r) {
    prev_rows <- seq(max(1, r - 3), r)
    vals <- second_col[prev_rows]
    vals <- vals[vals != ""]
    vals <- rev(vals)
    hit <- vals[grepl("Fuzzy Restriction|Fuzzy Reliability", vals, ignore.case = TRUE)][1]
    trim_chr(hit)
  }

  sections <- vector("list", 2)
  for (k in seq_along(combined_rows)) {
    r <- combined_rows[k]
    headers <- trim_chr(unlist(df[r, 2:9]))
    rows <- df[(r + 1):(r + 8), 1:9, drop = FALSE]
    row_names <- trim_chr(rows[[1]])
    vals <- as.matrix(rows[, 2:9, drop = FALSE])
    vals <- apply(vals, c(1,2), trim_chr)
    sections[[k]] <- list(type = type_of(r), headers = headers, row_names = row_names, values = vals)
  }

  restriction_idx <- which(grepl("Fuzzy Restriction", vapply(sections, `[[`, "", "type"), ignore.case = TRUE))
  reliability_idx <- which(grepl("Fuzzy Reliability", vapply(sections, `[[`, "", "type"), ignore.case = TRUE))
  if (length(restriction_idx) != 1 || length(reliability_idx) != 1) {
    stop(sprintf("Could not uniquely identify restriction/reliability Combined sections in %s", basename(path)))
  }

  list(restriction = sections[[restriction_idx]], reliability = sections[[reliability_idx]])
}

build_fuzzy_pairwise_from_combined <- function(path, scales) {
  secs <- extract_combined_sections(path)
  rsec <- secs$restriction
  relsec <- secs$reliability

  crits <- trim_chr(rsec$headers)
  n <- length(crits)
  out <- vector("list", n)
  for (i in seq_len(n)) out[[i]] <- vector("list", n)

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if (i == j) {
        out[[i]][[j]] <- tri(1,1,1)
      } else if (i < j) {
        cell_r <- rsec$values[i, j]
        cell_rel <- relsec$values[i, j]
        out[[i]][[j]] <- z_to_fuzzy(cell_r, cell_rel, scales)
      } else {
        out[[i]][[j]] <- tri_inv(out[[j]][[i]])
      }
    }
  }

  names(out) <- crits
  attr(out, "criteria") <- crits
  out
}

aggregate_fuzzy_matrices <- function(mats) {
  n <- length(mats[[1]])
  crits <- attr(mats[[1]], "criteria")
  out <- vector("list", n)
  for (i in seq_len(n)) out[[i]] <- vector("list", n)

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      tris <- lapply(mats, function(m) m[[i]][[j]])
      out[[i]][[j]] <- tri_geomean(tris)
    }
  }
  names(out) <- crits
  attr(out, "criteria") <- crits
  out
}

flatten_pairwise_matrix <- function(mat_list) {
  crits <- attr(mat_list, "criteria")
  out <- data.frame(row = character(), col = character(), l = numeric(), m = numeric(), u = numeric())
  for (i in seq_along(crits)) {
    for (j in seq_along(crits)) {
      x <- mat_list[[i]][[j]]
      out <- rbind(out, data.frame(row = crits[i], col = crits[j], l = x[1], m = x[2], u = x[3]))
    }
  }
  out
}

# -----------------------------
# Fuzzy AHP on aggregated pairwise matrix
# -----------------------------
compute_fuzzy_ahp_weights <- function(mat_list) {
  crits <- attr(mat_list, "criteria")
  n <- length(crits)

  row_gms <- vector("list", n)
  for (i in seq_len(n)) {
    row_gms[[i]] <- tri_geomean(mat_list[[i]])
  }

  gm_sum <- tri(0,0,0)
  for (i in seq_len(n)) gm_sum <- tri_add(gm_sum, row_gms[[i]])
  gm_sum_inv <- tri_inv(gm_sum)

  fuzzy_weights <- vector("list", n)
  crisp <- numeric(n)
  for (i in seq_len(n)) {
    fuzzy_weights[[i]] <- tri_mul(row_gms[[i]], gm_sum_inv)
    crisp[i] <- tri_defuzzify(fuzzy_weights[[i]])
  }
  norm_crisp <- crisp / sum(crisp)

  data.frame(
    criterion = crits,
    fuzzy_l = vapply(fuzzy_weights, function(x) x[1], numeric(1)),
    fuzzy_m = vapply(fuzzy_weights, function(x) x[2], numeric(1)),
    fuzzy_u = vapply(fuzzy_weights, function(x) x[3], numeric(1)),
    defuzzified_weight = crisp,
    normalized_weight = norm_crisp,
    stringsAsFactors = FALSE
  )
}

compute_consistency <- function(mat_list) {
  crits <- attr(mat_list, "criteria")
  n <- length(crits)
  A <- matrix(0, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      A[i, j] <- tri_defuzzify(mat_list[[i]][[j]])
    }
  }
  eig <- eigen(A)
  lambda_max <- Re(eig$values[1])
  CI <- (lambda_max - n) / (n - 1)
  RI_table <- c(`1`=0, `2`=0, `3`=0.58, `4`=0.90, `5`=1.12, `6`=1.24, `7`=1.32, `8`=1.41, `9`=1.45, `10`=1.49)
  RI <- unname(RI_table[as.character(n)])
  CR <- if (is.na(RI) || RI == 0) NA_real_ else CI / RI
  data.frame(n = n, lambda_max = lambda_max, CI = CI, RI = RI, CR = CR)
}

build_leaf_weights <- function(dm_paths, pairwise_scale_path) {
  scales <- make_scale_dict(pairwise_scale_path)
  mats <- lapply(dm_paths, build_fuzzy_pairwise_from_combined, scales = scales)
  agg <- aggregate_fuzzy_matrices(mats)
  list(
    aggregated_matrix = agg,
    weights = compute_fuzzy_ahp_weights(agg),
    consistency = compute_consistency(agg)
  )
}

# -----------------------------
# Performance loader (CSV-only)
# -----------------------------
aggregate_triangles <- function(tris) tri_geomean(tris)

load_performance <- function(perf_path, alt_scale_path) {
  scales <- make_scale_dict(alt_scale_path)
  df <- read.csv(perf_path, header = FALSE, check.names = FALSE, stringsAsFactors = FALSE)

  data_rows <- df[3:nrow(df), 1:11, drop = FALSE]
  names(data_rows) <- c("Alternative", "Population", "A_DM1", "A_DM2", "A_DM3", "Length", "Transparency", "Building_Storey", "Circulation_Area", "Depth", "Visual_Integration")

  alt_name <- trim_chr(data_rows$Alternative)
  alt_name <- sub("^\\((A[0-9]+)\\)\\s*", "\\1 ", alt_name)

  make_crisp_tri <- function(x) {
    x <- as.numeric(x)
    lapply(x, function(v) tri(v, v, v))
  }

  make_accessibility <- function(c1, c2, c3) {
    n <- length(c1)
    out <- vector("list", n)
    for (i in seq_len(n)) {
      labs <- c(c1[i], c2[i], c3[i])
      tris <- vector("list", 3)
      for (k in 1:3) {
        txt <- gsub("^\\(|\\)$", "", trim_chr(labs[k]))
        parts <- strsplit(txt, ",", fixed = TRUE)[[1]]
        parts <- trim_chr(parts)
        if (length(parts) != 2) stop(paste("Invalid accessibility label pair:", labs[k]))
        tris[[k]] <- z_to_fuzzy(parts[1], parts[2], scales)
      }
      out[[i]] <- aggregate_triangles(tris)
    }
    out
  }

  out <- data.frame(alternative = alt_name, stringsAsFactors = FALSE)
  out$Population <- I(make_crisp_tri(data_rows$Population))
  out$Accessibility <- I(make_accessibility(data_rows$A_DM1, data_rows$A_DM2, data_rows$A_DM3))
  out$Length <- I(make_crisp_tri(data_rows$Length))
  out$Transparency <- I(make_crisp_tri(data_rows$Transparency))
  out$`Building Storey` <- I(make_crisp_tri(data_rows$Building_Storey))
  out$`Circulation Area` <- I(make_crisp_tri(data_rows$Circulation_Area))
  out$Depth <- I(make_crisp_tri(data_rows$Depth))
  out$`Visual Integration` <- I(make_crisp_tri(data_rows$Visual_Integration))
  normalize_perf_columns(out)
}


canonical_criterion_name <- function(x) {
  x <- trim_chr(x)
  x <- gsub("[[:space:]]+", " ", x)
  x <- gsub("_", " ", x)
  x <- trimws(x)
  key <- tolower(x)
  alias_map <- c(
    "pd" = "Population",
    "population density" = "Population",
    "population" = "Population",
    "a" = "Accessibility",
    "accessibility" = "Accessibility",
    "l" = "Length",
    "length" = "Length",
    "t" = "Transparency",
    "transparency" = "Transparency",
    "bs" = "Building Storey",
    "building storey" = "Building Storey",
    "building story" = "Building Storey",
    "building_storey" = "Building Storey",
    "ca" = "Circulation Area",
    "circulation area" = "Circulation Area",
    "circulation_area" = "Circulation Area",
    "d" = "Depth",
    "depth" = "Depth",
    "vi" = "Visual Integration",
    "visual integration" = "Visual Integration",
    "visual_integration" = "Visual Integration"
  )
  if (key %in% names(alias_map)) return(unname(alias_map[[key]]))
  x
}

normalize_perf_columns <- function(perf_tbl) {
  nms <- names(perf_tbl)
  nms <- vapply(nms, canonical_criterion_name, character(1))
  names(perf_tbl) <- nms
  perf_tbl
}

normalize_weight_criteria <- function(weight_tbl) {
  weight_tbl$criterion <- vapply(weight_tbl$criterion, canonical_criterion_name, character(1))
  weight_tbl
}

normalize_orientation_names <- function(criteria_orientation) {
  vals <- unname(criteria_orientation)
  nms <- vapply(names(criteria_orientation), canonical_criterion_name, character(1))
  stats::setNames(vals, nms)
}

# -----------------------------
# TOPSIS
# -----------------------------
criteria_orientation <- c(
  Population = "benefit",
  Accessibility = "benefit",
  Length = "benefit",
  Transparency = "benefit",
  `Building Storey` = "cost",
  `Circulation Area` = "benefit",
  Depth = "cost",
  `Visual Integration` = "benefit"
)
criteria_orientation <- normalize_orientation_names(criteria_orientation)

as_tri_list <- function(col) {
  if (is.list(col)) return(lapply(col, function(x) as.numeric(x)))
  if (is.numeric(col)) return(lapply(col, function(x) tri(x,x,x)))
  stop("Unsupported criterion column format.")
}

normalize_tri_column <- function(tri_list, orientation) {
  m <- do.call(rbind, tri_list)
  if (orientation == "benefit") {
    max_u <- max(m[,3], na.rm = TRUE)
    lapply(tri_list, function(x) tri(x[1]/max_u, x[2]/max_u, x[3]/max_u))
  } else {
    min_l <- min(m[,1], na.rm = TRUE)
    lapply(tri_list, function(x) tri(min_l / x[3], min_l / x[2], min_l / x[1]))
  }
}

flatten_tri_df <- function(df, crit_names) {
  out <- data.frame(alternative = df$alternative, stringsAsFactors = FALSE)
  for (crit in crit_names) {
    col <- as_tri_list(df[[crit]])
    out[[paste0(crit, "_l")]] <- vapply(col, function(x) x[1], numeric(1))
    out[[paste0(crit, "_m")]] <- vapply(col, function(x) x[2], numeric(1))
    out[[paste0(crit, "_u")]] <- vapply(col, function(x) x[3], numeric(1))
  }
  out
}

compute_z_topsis <- function(perf_tbl, weight_tbl, criteria_orientation) {
  weight_tbl <- normalize_weight_criteria(weight_tbl)
  perf_tbl <- normalize_perf_columns(perf_tbl)
  criteria_orientation <- normalize_orientation_names(criteria_orientation)

  crit_names <- weight_tbl$criterion
  weights <- setNames(weight_tbl$normalized_weight, weight_tbl$criterion)

  normalized <- perf_tbl
  weighted <- perf_tbl
  fpis <- list()
  fnis <- list()

  for (crit in crit_names) {
    if (!crit %in% names(perf_tbl)) stop(paste("Criterion missing from perf_tbl:", crit))
    tri_col <- as_tri_list(perf_tbl[[crit]])
    ncol_tri <- normalize_tri_column(tri_col, criteria_orientation[[crit]])
    wcol_tri <- lapply(ncol_tri, function(x) tri_mul_scalar(x, weights[[crit]]))

    normalized[[crit]] <- I(ncol_tri)
    weighted[[crit]] <- I(wcol_tri)

    mat <- do.call(rbind, wcol_tri)
    fpis[[crit]] <- tri(max(mat[,1]), max(mat[,2]), max(mat[,3]))
    fnis[[crit]] <- tri(min(mat[,1]), min(mat[,2]), min(mat[,3]))
  }

  d_pos <- numeric(nrow(weighted))
  d_neg <- numeric(nrow(weighted))
  for (i in seq_len(nrow(weighted))) {
    sp <- 0
    sn <- 0
    for (crit in crit_names) {
      x <- weighted[[crit]][[i]]
      sp <- sp + tri_distance(x, fpis[[crit]])
      sn <- sn + tri_distance(x, fnis[[crit]])
    }
    d_pos[i] <- sp
    d_neg[i] <- sn
  }

  ranking <- data.frame(
    alternative = weighted$alternative,
    distance_to_pis = d_pos,
    distance_to_nis = d_neg,
    closeness_coefficient = d_neg / (d_pos + d_neg),
    stringsAsFactors = FALSE
  )
  ranking <- ranking[order(-ranking$closeness_coefficient), ]
  ranking$rank <- seq_len(nrow(ranking))

  list(
    normalized = normalized,
    weighted = weighted,
    ranking = ranking
  )
}

# -----------------------------
# Run
# -----------------------------
if (!dir.exists("../outputs")) dir.create("../outputs", recursive = TRUE)

weights_obj <- build_leaf_weights(dm_paths, pairwise_scale_path)
weight_tbl <- normalize_weight_criteria(weights_obj$weights)
perf_tbl <- normalize_perf_columns(load_performance(perf_path, alt_scale_path))
topsis_obj <- compute_z_topsis(perf_tbl, weight_tbl, criteria_orientation)

write.csv(flatten_pairwise_matrix(weights_obj$aggregated_matrix), "../outputs/aggregated_pairwise_matrix.csv", row.names = FALSE)
write.csv(weight_tbl, "../outputs/criteria_weights.csv", row.names = FALSE)
write.csv(flatten_tri_df(topsis_obj$normalized, weight_tbl$criterion), "../outputs/normalized_initial_decision_matrix.csv", row.names = FALSE)
write.csv(flatten_tri_df(topsis_obj$weighted, weight_tbl$criterion), "../outputs/weighted_decision_matrix.csv", row.names = FALSE)
write.csv(topsis_obj$ranking, "../outputs/z_topsis_ranking.csv", row.names = FALSE)
write.csv(weights_obj$consistency, "../outputs/pairwise_consistency.csv", row.names = FALSE)

cat("Done. ../outputs written to ./../outputs\n")
