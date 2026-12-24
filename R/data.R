#' Format occupancy data from matrices/lists
#'
#' @param y Detection history matrix (n_sites x max_visits) or 3D array.
#' @param occ.covs Data.frame of site-level covariates, or named list.
#' @param det.covs Named list of detection covariates. Each element is a vector
#'   (length n_sites, constant across visits) or matrix (n_sites x max_visits).
#' @param coords Optional n_sites x 2 coordinate matrix.
#' @param species Optional character or integer species identifier.
#' @return An `tobs_data` object.
#' @examples
#' sim <- simulate_occu(N = 50, J = 3, seed = 1)
#' dat <- tobs_format(sim$y,
#'                    occ.covs = sim$data[, c("occ_cov1", "occ_cov2")],
#'                    det.covs = list(det_cov1 = sim$data$det_cov1))
#' dat
#' @export
tobs_format <- function(y, occ.covs = NULL, det.covs = NULL,
                        coords = NULL, species = NULL) {
  if (is.list(occ.covs) && !is.data.frame(occ.covs)) {
    occ.covs <- as.data.frame(occ.covs)
  }

  if (!is.null(det.covs) && !is.list(det.covs)) {
    stop("det.covs must be a named list")
  }

  structure(list(
    y = y,
    occ.covs = occ.covs,
    det.covs = det.covs,
    coords = coords,
    species = species
  ), class = "tobs_data")
}

#' Convert long-format data to a site x visit observation object
#'
#' @param df Data.frame in long format (one row per site-visit). A row whose
#'   `site` or `visit` is `NA` cannot be placed on the site x visit grid and is
#'   an error. In the default (dense) layout a site-visit pair that occurs on
#'   more than one row is an error as well, because the grid holds one value
#'   per pair: aggregate the rows, or give each replicate survey its own
#'   `visit` value. With `compact = TRUE` every row is kept as a visit of its
#'   own.
#' @param y Character, name of the response column. Its meaning is set by
#'   `type`: a 0/1 detection (`"occurrence"`), an integer count
#'   (`"abundance"`), or a continuous cover proportion in `[0, 1]` (`"cover"`).
#' @param site Character, name of site identifier column.
#' @param visit Character, name of visit/replicate column.
#' @param type Response kind. `"occurrence"` (default) and `"abundance"` build
#'   an integer site x visit matrix; `"cover"` and `"positive"` build a double
#'   matrix and preserve continuous values (no coercion to integer). `"cover"`
#'   is a proportion in `[0, 1]` (the beta cover arm); `"positive"` is a
#'   positive real `(0, Inf)` (the lognormal / gamma cover arm), validated as
#'   non-negative with no upper bound. Both apply the `cover.floor` absence
#'   policy below.
#' @param cover.floor For `type = "cover"` / `"positive"`, the threshold at or
#'   below which a value is stored as `NA` rather than as a positive observation
#'   (default `0`). The positive arm of a hurdle is positive-only, so a `0` is
#'   an absence handled by the occurrence arm, not a positive observation;
#'   sending it to `NA` keeps a sampled-absent or unsampled cell from entering
#'   the positive arm as a fabricated zero (which, padded across a grid,
#'   flattens the spatial field). Set `cover.floor = -Inf` to keep every value
#'   verbatim.
#' @param occ.covs Character vector of site-level covariate names.
#' @param det.covs Character vector of visit-level covariate names. A named
#'   column that is a factor or character is preserved as categorical: the
#'   downstream detection / positive design expands it to k - 1 dummies for a
#'   k-level factor, with the factor's first level (for a character column, the
#'   first level after sorting the unique values) as the reference. Numeric
#'   columns are kept as a continuous covariate.
#' @param coords Character vector of length 2 for coordinate columns.
#' @param sites Optional site level set. When supplied, the site x visit grid
#'   uses these site identifiers in this order (rather than `df`'s
#'   first-appearance order), so a subset of `df` pivots onto a fixed,
#'   externally-defined site grid; site values in `df` outside the set error.
#' @param visits Optional visit level set, analogous to `sites` for the visit
#'   axis (default the sorted unique visits in `df`).
#' @param compact Logical (default `FALSE`). When `TRUE`, return a compact
#'   (ragged) `tobs_data`: the response is stored as one row per valid
#'   site-visit (a `tobs_ragged` carrier) rather than as a padded
#'   `[n_sites x max_visits]` matrix, and each detection covariate as a
#'   length-V vector in the same canonical `order(site, visit)`. The compact
#'   layout has no per-site visit cap (its memory is the number of observations,
#'   not the padded grid) and is consumed by the joint nested-Laplace
#'   `occu_cover()` engine, which works one valid visit at a time. Two compact
#'   calls on the same `df` / `site` / `visit` align row-for-row, so an
#'   occurrence response and a cover response can be paired directly.
#' @return An `tobs_data` object. With `compact = TRUE` its `$y` is a
#'   `tobs_ragged` carrier and its `$det.covs` are length-V vectors.
#' @examples
#' sim <- simulate_occu(N = 30, J = 3, seed = 1)
#' long <- data.frame(site = rep(seq_len(30), times = 3),
#'                    visit = rep(1:3, each = 30),
#'                    det = as.vector(sim$y),
#'                    occ_cov1 = sim$data$occ_cov1,
#'                    effort = runif(90))
#' dat <- tobs_data(long, y = "det", site = "site", visit = "visit",
#'                  occ.covs = "occ_cov1", det.covs = "effort")
#' dat
#' @export
tobs_data <- function(df, y, site, visit,
                      type = c("occurrence", "abundance", "cover", "positive"),
                      occ.covs = NULL, det.covs = NULL,
                      coords = NULL,
                      sites = NULL, visits = NULL,
                      cover.floor = 0,
                      compact = FALSE) {
  type <- match.arg(type)
  if (!is.data.frame(df)) stop("df must be a data.frame")
  for (col in c(y, site, visit)) {
    if (!col %in% names(df)) stop(sprintf("column '%s' not found in df", col))
  }

  # A row without a site or a visit has no cell on the site x visit grid.
  for (key in c(site, visit)) {
    n_na <- sum(is.na(df[[key]]))
    if (n_na > 0L) {
      stop(sprintf(paste0(
        "tobs_data(): %d row%s of df %s a missing value in the %s column ",
        "'%s'. Drop %s or fill in the identifier."),
        n_na, if (n_na == 1L) "" else "s", if (n_na == 1L) "has" else "have",
        if (identical(key, site)) "site" else "visit", key,
        if (n_na == 1L) "that row" else "those rows"), call. = FALSE)
    }
  }

  # Site / visit level sets. By default they are read from `df` (first-appearance
  # order for sites, sorted for visits). An external set (`sites` / `visits`) is
  # supplied by the per-species batch builder so every species pivots onto ONE
  # canonical site x visit grid (a species absent at a site must still occupy
  # that site's row, aligned with the shared cell-level design); rows / columns
  # the species never visits stay NA and are validated against the level set.
  if (is.null(sites)) sites <- unique(df[[site]])
  if (is.null(visits)) visits <- sort(unique(df[[visit]]))
  n_sites <- length(sites)
  max_visits <- length(visits)

  si <- match(df[[site]], sites)
  vi <- match(df[[visit]], visits)
  if (anyNA(si)) {
    stop("tobs_data(): site value(s) in df are not in the supplied `sites` set.",
         call. = FALSE)
  }
  if (anyNA(vi)) {
    stop("tobs_data(): visit value(s) in df are not in the supplied `visits` set.",
         call. = FALSE)
  }

  # Compact (ragged) layout. The dense pivot below stores a [n_sites x max_visits]
  # matrix per response / detection covariate, so its memory is the PADDED grid
  # (NA at every unsampled site x visit). When one site holds tens of thousands of
  # visits, that grid forces a per-site visit cap before the data can be built.
  # The joint nested-Laplace occu_cover engine consumes one row per VALID visit
  # (it compacts the dense grid right back to `which(valid)` rows), so the padding
  # is pure waste there. `compact = TRUE` keeps the valid rows directly: the
  # response is a `tobs_ragged` carrier (value + site + visit, in canonical
  # order(site, visit)) and each detection covariate a length-V vector in the same
  # order. Two compact calls on the same `df` / `site` / `visit` share the order,
  # so an occurrence response and a cover response align row-for-row.
  if (compact) {
    ord  <- order(si, vi)
    si_o <- si[ord]; vi_o <- vi[ord]
    yv   <- df[[y]][ord]
    values <- .tobs_response_values(yv, type, cover.floor)

    occ_df <- NULL
    if (!is.null(occ.covs)) {
      site_rows <- match(sites, df[[site]])
      occ_df <- df[site_rows, occ.covs, drop = FALSE]
      rownames(occ_df) <- NULL
    }

    det_list <- NULL
    if (!is.null(det.covs)) {
      det_list <- lapply(det.covs, function(dc) {
        col <- df[[dc]][ord]
        if (is.factor(col) || is.character(col)) {
          levs <- if (is.factor(df[[dc]])) levels(df[[dc]]) else sort(unique(df[[dc]]))
          v <- as.character(col)
          attr(v, "tobs_factor") <- TRUE
          attr(v, "tobs_levels") <- levs
          v
        } else {
          as.numeric(col)
        }
      })
      names(det_list) <- det.covs
    }

    coord_mat <- NULL
    if (!is.null(coords)) {
      site_rows <- match(sites, df[[site]])
      coord_mat <- as.matrix(df[site_rows, coords])
    }

    y_ragged <- structure(
      list(values = values, site = si_o, visit = vi_o,
           n_sites = n_sites, max_visits = max_visits,
           n_visits = length(values), sites = sites, visits = visits,
           type = type),
      class = "tobs_ragged")

    return(structure(
      list(y = y_ragged, occ.covs = occ_df, det.covs = det_list,
           coords = coord_mat, compact = TRUE),
      class = "tobs_data"))
  }

  # The dense grid holds one value per site-visit pair, so a pair on two rows
  # would keep only the later row's response and covariates.
  cell <- (si - 1) * max_visits + vi
  dup  <- duplicated(cell)
  if (any(dup)) {
    first <- utils::head(which(dup), 5L)
    stop(sprintf(paste0(
      "tobs_data(): %d row%s of df repeat%s a site-visit pair that an earlier ",
      "row already holds (%s%s). The site x visit grid has one cell per pair: ",
      "aggregate the repeated rows, give each replicate survey its own '%s' ",
      "value, or use compact = TRUE to keep every row as a visit."),
      sum(dup), if (sum(dup) == 1L) "" else "s",
      if (sum(dup) == 1L) "s" else "",
      paste(sprintf("site %s visit %s", format(sites[si[first]]),
                    format(visits[vi[first]])), collapse = "; "),
      if (sum(dup) > length(first)) "; ..." else "", visit), call. = FALSE)
  }

  y_mat <- .tobs_long_response_matrix(df[[y]], si, vi, n_sites, max_visits, type,
                                      cover.floor = cover.floor)
  rownames(y_mat) <- sites

  # Extract site-level covariates
  occ_df <- NULL
  if (!is.null(occ.covs)) {
    # Take first occurrence per site
    site_rows <- match(sites, df[[site]])
    occ_df <- df[site_rows, occ.covs, drop = FALSE]
    rownames(occ_df) <- NULL
  }

  # Extract visit-level detection covariates (same site x visit layout as y_mat).
  # Numeric columns become a double matrix; factor / character columns become a
  # character matrix tagged with their level set so the downstream design keeps
  # them categorical (k - 1 dummies, first level the reference). Both share the
  # 2D-index fill (column-major-safe: `cbind(si, vi)`, never a linear slot).
  det_list <- NULL
  if (!is.null(det.covs)) {
    det_list <- lapply(det.covs, function(dc) {
      col <- df[[dc]]
      if (is.factor(col) || is.character(col)) {
        levs <- if (is.factor(col)) levels(col) else sort(unique(col))
        mat <- matrix(NA_character_, n_sites, max_visits)
        mat[cbind(si, vi)] <- as.character(col)
        attr(mat, "tobs_factor") <- TRUE
        attr(mat, "tobs_levels") <- levs
        mat
      } else {
        mat <- matrix(NA_real_, n_sites, max_visits)
        mat[cbind(si, vi)] <- as.numeric(col)
        mat
      }
    })
    names(det_list) <- det.covs
  }

  # Extract coordinates
  coord_mat <- NULL
  if (!is.null(coords)) {
    site_rows <- match(sites, df[[site]])
    coord_mat <- as.matrix(df[site_rows, coords])
  }

  tobs_format(y = y_mat, occ.covs = occ_df, det.covs = det_list,
              coords = coord_mat)
}

# Fill a site x visit response matrix from a long response vector at 2D indices
# (`si`, `vi`). The single source of truth for the long -> matrix pivot used by
# `tobs_data()` and the per-species `by=` batch builder. The response `type`
# drives both storage and validation: occurrence / abundance are integer
# (counts), cover is a continuous proportion kept as double -- coercing it to
# integer would truncate every value < 1 to zero. Cells not addressed by
# (`si`, `vi`) stay NA (column-major-safe: 2D indexing, never a linear slot).
.tobs_long_response_matrix <- function(yv, si, vi, n_sites, max_visits, type,
                                       cover.floor = 0) {
  values <- .tobs_response_values(yv, type, cover.floor)
  y_mat  <- matrix(if (is.double(values)) NA_real_ else NA_integer_,
                   n_sites, max_visits)
  y_mat[cbind(si, vi)] <- values
  y_mat
}

# Validate a long response vector against its `type` and coerce it to storage
# type: cover / positive are continuous proportions or positive reals (floored
# by .tobs_floor_continuous, kept double -- coercing them to integer would
# truncate every value below 1 to zero), occurrence is 0/1 and abundance a
# non-negative count, both integer. Single source for the dense pivot above and
# the compact (ragged) layout in tobs_data().
.tobs_response_values <- function(yv, type, cover.floor = 0) {
  if (type %in% c("cover", "positive"))
    return(.tobs_floor_continuous(yv, type, cover.floor))
  # A factor is read by its labels (as.integer() of one returns the level
  # codes, 1 / 2 for a "0" / "1" factor) and a character vector by its strings.
  # A label or string that is not a number has no value to store, so it is
  # refused rather than read as a missing visit. Storage is integer, so a
  # fractional value is refused rather than truncated towards zero.
  if (is.factor(yv) || is.character(yv)) {
    labels <- if (is.factor(yv)) levels(yv) else unique(yv[!is.na(yv)])
    values <- suppressWarnings(as.numeric(labels))
    if (anyNA(values)) {
      stop(sprintf(paste0(
        "tobs_data(type = '%s'): y is a %s that is not a number (%s); recode ",
        "it to %s."), type,
        if (is.factor(yv)) "factor with a label" else "character vector with a value",
        paste(sQuote(utils::head(labels[is.na(values)], 5L), FALSE),
              collapse = ", "),
        if (type == "occurrence") "0/1" else "counts"), call. = FALSE)
    }
    yv <- values[match(as.character(yv), labels)]
  }
  yn <- as.numeric(yv)
  whole <- is.na(yn) | yn == round(yn)
  if (type == "occurrence" && !all(whole & (is.na(yn) | yn %in% c(0, 1))))
    stop("tobs_data(type = 'occurrence'): y must be 0/1")
  if (type == "abundance" && (!all(whole) || any(yn < 0, na.rm = TRUE)))
    stop("tobs_data(type = 'abundance'): y must be non-negative integer counts")
  as.integer(yn)
}

# Validate + floor a continuous positive-arm response, the single source for the
# dense and compact `tobs_data()` paths. `type = "cover"` is a proportion in
# `[0, 1]` (beta); `type = "positive"` is a positive real `(0, Inf)` (lognormal
# / gamma), validated non-negative with no upper bound. A value at or below
# `cover.floor` (default 0) is an absence handled by the occurrence arm, so it
# becomes NA rather than a fabricated zero (which, padded across a grid, flattens
# the spatial field). Returns the floored numeric vector.
.tobs_floor_continuous <- function(yv, type, cover.floor) {
  if (type == "cover") {
    if (any(yv < 0 | yv > 1, na.rm = TRUE))
      stop("tobs_data(type = 'cover'): y must lie in [0, 1]", call. = FALSE)
  } else {
    if (any(yv < 0, na.rm = TRUE))
      stop("tobs_data(type = 'positive'): y must be non-negative (a 0 is an ",
           "absence floored to NA; a negative value is invalid).",
           call. = FALSE)
  }
  noun <- if (type == "cover") "cover value" else "positive value"
  floored <- !is.na(yv) & yv <= cover.floor
  n_floor <- sum(floored)
  if (n_floor > 0L) {
    yv[floored] <- NA_real_
    message(sprintf(paste0(
      "tobs_data(type = '%s'): %d %s%s <= %g treated as absent (NA); the ",
      "positive arm sees only positive values, so a 0 is an absence for the ",
      "occurrence arm, not a fabricated zero. Set cover.floor = -Inf to keep ",
      "them."), type, n_floor, noun, if (n_floor == 1L) "" else "s",
      cover.floor))
  }
  as.numeric(yv)
}

#' Format multi-species occupancy data
#'
#' @param y 3D array (n_sites x max_visits x n_species) or named list of matrices.
#' @param occ.covs Data.frame of site-level covariates.
#' @param det.covs Named list of detection covariates.
#' @param coords Optional n_sites x 2 coordinate matrix.
#' @param species.names Optional character vector of species names.
#' @return An `tobs_data` object with multi-species structure.
#' @examples
#' sim <- simulate_ms_occu(N = 40, J = 3, n.species = 4, seed = 1)
#' dat <- tobs_format_ms(sim$y, occ.covs = sim$data,
#'                       species.names = paste0("sp", 1:4))
#' dat$n_species
#' @export
tobs_format_ms <- function(y, occ.covs = NULL, det.covs = NULL,
                           coords = NULL, species.names = NULL) {
  if (is.list(y) && !is.array(y)) {
    n_species <- length(y)
    if (n_species == 0L)
      stop("tobs_format_ms(): `y` is an empty list; supply one detection ",
           "matrix per species.", call. = FALSE)
    if (!is.matrix(y[[1L]]))
      stop("tobs_format_ms(): `y[[1]]` is not a matrix; each species needs a ",
           "sites x visits detection matrix.", call. = FALSE)
    n_sites <- nrow(y[[1]])
    max_visits <- ncol(y[[1]])
    if (is.null(species.names)) species.names <- names(y)
    y_array <- array(NA_integer_, dim = c(n_sites, max_visits, n_species))
    for (s in seq_len(n_species)) {
      ys <- y[[s]]
      # Every species must be on the same sites x visits grid. Without this a
      # matrix whose length divides the first's is RECYCLED into the slice, so
      # a truncated or transposed species is silently accepted and the array
      # looks well-formed.
      if (!is.matrix(ys) || nrow(ys) != n_sites || ncol(ys) != max_visits)
        stop(sprintf(paste0("tobs_format_ms(): species %s is %s, but species 1 ",
                            "is %d x %d. Every species must share one ",
                            "sites x visits grid; pad short surveys with NA."),
                     if (!is.null(species.names[s]) && nzchar(species.names[s]))
                       sQuote(species.names[s]) else as.character(s),
                     if (is.matrix(ys))
                       sprintf("%d x %d", nrow(ys), ncol(ys))
                     else sprintf("not a matrix (length %d)", length(ys)),
                     n_sites, max_visits),
             call. = FALSE)
      # The slice is integer storage, so a fractional value would be truncated
      # towards zero without warning. Refuse it rather than silently rounding a
      # response the caller meant as continuous.
      obs <- ys[!is.na(ys)]
      if (length(obs) && !isTRUE(all.equal(obs, round(obs))))
        stop(sprintf(paste0("tobs_format_ms(): species %s holds non-integer ",
                            "values; `y` is a detection / count response and ",
                            "is stored as integer."),
                     if (!is.null(species.names[s]) && nzchar(species.names[s]))
                       sQuote(species.names[s]) else as.character(s)),
             call. = FALSE)
      y_array[, , s] <- as.integer(ys)
    }
    y <- y_array
  }
  if (is.null(species.names)) {
    species.names <- paste0("sp", seq_len(dim(y)[3]))
  }
  if (is.list(occ.covs) && !is.data.frame(occ.covs)) {
    occ.covs <- as.data.frame(occ.covs)
  }

  structure(list(
    y = y,
    occ.covs = occ.covs,
    det.covs = det.covs,
    coords = coords,
    species_names = species.names,
    n_species = dim(y)[3]
  ), class = "tobs_data")
}

#' @export
print.tobs_ragged <- function(x, ...) {
  cat(sprintf("tobs_ragged (%s): %d sites, %d valid visits (max %d / site)\n",
              x$type, x$n_sites, x$n_visits, x$max_visits))
  invisible(x)
}

#' @export
print.tobs_data <- function(x, ...) {
  if (inherits(x$y, "tobs_ragged")) {
    cat(sprintf("tobs_data (compact): %d sites, %d valid visits (max %d / site)\n",
                x$y$n_sites, x$y$n_visits, x$y$max_visits))
    if (!is.null(x$occ.covs))
      cat(sprintf("  Occupancy covariates: %s\n", paste(names(x$occ.covs), collapse = ", ")))
    if (!is.null(x$det.covs))
      cat(sprintf("  Detection covariates: %s\n", paste(names(x$det.covs), collapse = ", ")))
    if (!is.null(x$coords)) cat("  Coordinates: yes\n")
    return(invisible(x))
  }
  n_sites <- nrow(x$y)
  max_visits <- if (is.matrix(x$y)) ncol(x$y) else dim(x$y)[2]
  cat(sprintf("tobs_data: %d sites, %d visits\n", n_sites, max_visits))
  if (!is.null(x$occ.covs)) {
    cat(sprintf("  Occupancy covariates: %s\n", paste(names(x$occ.covs), collapse = ", ")))
  }
  if (!is.null(x$det.covs)) {
    cat(sprintf("  Detection covariates: %s\n", paste(names(x$det.covs), collapse = ", ")))
  }
  if (!is.null(x$coords)) cat("  Coordinates: yes\n")
  invisible(x)
}

# Per-site and per-visit detection counts of a response, the shared source of
# summary.tobs_data() and plot.tobs_data(). `y` is a site x visit matrix, a
# site x visit x species array (its first species is read) or a compact
# `tobs_ragged` carrier. A cell is surveyed when its value is neither NA nor
# negative (-1 codes a visit not made), and a detection is a positive value, so
# a count of three and a positive cover are detections as a 1 is. Everything is
# counted from the surveyed (site, visit) pairs, which is all a compact carrier
# stores; a pair a compact carrier holds on several rows is one surveyed cell
# for the visit completeness and the missing-cell count.
.tobs_visit_stats <- function(y) {
  if (inherits(y, "tobs_ragged")) {
    N <- y$n_sites
    J <- y$max_visits
    ok <- !is.na(y$values) & y$values >= 0
    site  <- y$site[ok]
    visit <- y$visit[ok]
    det   <- y$values[ok] > 0
    site_names <- as.character(y$sites)
  } else {
    if (!is.matrix(y)) y <- y[, , 1]
    N <- nrow(y)
    J <- ncol(y)
    ok <- !is.na(y) & y >= 0
    site  <- row(y)[ok]
    visit <- col(y)[ok]
    det   <- y[ok] > 0
    site_names <- rownames(y)
  }
  n_visits  <- tabulate(site, N)
  det_count <- tabulate(site[det], N)
  names(n_visits) <- names(det_count) <- site_names
  visit_n <- tabulate(visit, J)
  cell_first <- !duplicated((site - 1) * J + visit)
  list(
    N = N, J = J,
    n_obs = length(site),
    n_missing = N * J - sum(cell_first),
    n_visits = n_visits,
    det_count = det_count,
    det_per_visit = ifelse(visit_n > 0, tabulate(visit[det], J) / visit_n,
                           NA_real_),
    completeness = tabulate(visit[cell_first], J) / N
  )
}

#' Summarise occupancy data
#'
#' Returns detection statistics including naive occupancy, naive detection,
#' per-visit rates, and detection frequency table. A visit counts as a
#' detection when its response is positive, so the same statistics describe a
#' count or a cover response. A compact `tobs_data` (built with
#' `compact = TRUE`) is summarised from its surveyed visits directly.
#'
#' @param object An `tobs_data` object.
#' @param ... Ignored.
#' @return An `tobs_data_summary` object (printed automatically).
#' @examples
#' sim <- simulate_occu(N = 30, J = 3, seed = 1)
#' long <- data.frame(site = rep(seq_len(30), times = 3),
#'                    visit = rep(1:3, each = 30),
#'                    det = as.vector(sim$y),
#'                    occ_cov1 = sim$data$occ_cov1,
#'                    effort = runif(90))
#' dat <- tobs_data(long, y = "det", site = "site", visit = "visit",
#'                  occ.covs = "occ_cov1", det.covs = "effort")
#' summary(dat)
#' @export
summary.tobs_data <- function(object, ...) {
  st <- .tobs_visit_stats(object$y)
  N <- st$N
  J <- st$J
  n_obs <- st$n_obs
  n_missing <- st$n_missing
  det_count <- st$det_count
  n_visits <- st$n_visits
  detected <- det_count > 0

  naive_psi <- mean(detected)
  naive_p <- if (sum(n_visits[detected]) > 0) {
    sum(det_count[detected]) / sum(n_visits[detected])
  } else NA_real_

  det_freq <- table(factor(det_count, levels = 0:max(J, det_count)))
  det_per_visit <- st$det_per_visit

  out <- list(
    N = N, J = J, n_obs = n_obs, n_missing = n_missing,
    naive_psi = naive_psi, naive_p = naive_p,
    det_freq = det_freq, det_count = det_count,
    n_visits = n_visits, det_per_visit = det_per_visit,
    has_coords = !is.null(object$coords)
  )
  class(out) <- "tobs_data_summary"
  out
}

#' @export
print.tobs_data_summary <- function(x, ...) {
  cat("Occupancy data summary\n")
  cat(sprintf("  Sites: %d | Max visits: %d\n", x$N, x$J))
  cat(sprintf("  Observations: %d | Missing: %d (%.1f%%)\n",
              x$n_obs, x$n_missing,
              100 * x$n_missing / (x$n_obs + x$n_missing)))
  cat(sprintf("  Naive occupancy: %.3f (%d / %d sites)\n",
              x$naive_psi, sum(x$det_freq[-1]), x$N))
  if (!is.na(x$naive_p)) {
    cat(sprintf("  Naive detection: %.3f\n", x$naive_p))
  }
  cat("\n  Detection frequency (detections per site):\n")
  df <- as.data.frame(x$det_freq)
  names(df) <- c("detections", "sites")
  print(df, row.names = FALSE)
  cat(sprintf("\n  Per-visit detection rate: %s\n",
              paste(sprintf("V%d=%.2f", seq_along(x$det_per_visit),
                            x$det_per_visit), collapse = "  ")))
  if (x$has_coords) cat("  Coordinates: available\n")
  invisible(x)
}

#' Plot detection history patterns
#'
#' 2x2 panel: detection frequency histogram, per-visit detection rates,
#' visit completeness, and spatial detection map (if coordinates available).
#' Dense and compact `tobs_data` objects are both accepted.
#'
#' @param x An `tobs_data` object.
#' @param ... Ignored.
#' @return Invisible `NULL`.
#' @examples
#' sim <- simulate_occu(N = 30, J = 3, seed = 1)
#' long <- data.frame(site = rep(seq_len(30), times = 3),
#'                    visit = rep(1:3, each = 30),
#'                    det = as.vector(sim$y),
#'                    occ_cov1 = sim$data$occ_cov1,
#'                    effort = runif(90))
#' dat <- tobs_data(long, y = "det", site = "site", visit = "visit",
#'                  occ.covs = "occ_cov1", det.covs = "effort")
#' plot(dat)
#' @importFrom graphics hist barplot par polygon legend
#' @importFrom grDevices rgb
#' @export
plot.tobs_data <- function(x, ...) {
  st <- .tobs_visit_stats(x$y)
  J <- st$J
  det_count <- st$det_count
  detected <- det_count > 0

  has_coords <- !is.null(x$coords)
  old_par <- par(mfrow = if (has_coords) c(2, 2) else c(1, 3),
                 mar = c(4, 4, 2.5, 1))
  on.exit(par(old_par))

  # Panel 1: detection frequency
  hist(det_count, breaks = seq(-0.5, max(det_count) + 0.5, by = 1),
       main = "Detections per site", xlab = "Number of detections",
       col = "grey80", border = "grey50")

  # Panel 2: per-visit detection rate
  det_per_visit <- st$det_per_visit
  det_per_visit[is.na(det_per_visit)] <- 0
  barplot(det_per_visit, names.arg = paste0("V", seq_len(J)),
          main = "Detection rate by visit",
          ylab = "P(detect)", col = "steelblue",
          ylim = c(0, max(det_per_visit) * 1.2 + 0.01))

  # Panel 3: visit completeness
  barplot(st$completeness, names.arg = paste0("V", seq_len(J)),
          main = "Visit completeness",
          ylab = "Proportion surveyed", col = "darkseagreen",
          ylim = c(0, 1))

  # Panel 4: spatial map
  if (has_coords) {
    cols <- ifelse(detected, "tomato", "grey70")
    plot(x$coords[, 1], x$coords[, 2],
         col = cols, pch = 19,
         cex = 0.5 + det_count / max(max(det_count), 1),
         xlab = "X", ylab = "Y", main = "Detection map")
    legend("topright",
           legend = c("Detected", "Not detected"),
           col = c("tomato", "grey70"), pch = 19, cex = 0.8)
  }
  invisible(NULL)
}

# ============================================================================
# Simulation functions
# ============================================================================

# The fixed-effect design of a simulator: an intercept and the first `n_cov`
# columns of `data`. Intercept-only (`n_cov = 0`) is the single intercept
# column, whatever covariates `data` carries.
.sim_design <- function(data, n_cov) {
  if (n_cov < 1L)
    return(matrix(1, nrow(data), 1L, dimnames = list(NULL, "(Intercept)")))
  stats::model.matrix(~ ., data[, seq_len(n_cov), drop = FALSE])
}

# N rows of `n` independent standard-normal covariates named prefix1..prefixn;
# n = 0 gives an N-row frame with no columns.
.sim_normal_covs <- function(N, n, prefix) {
  covs <- as.data.frame(matrix(rnorm(N * n), N, n))
  if (n > 0) names(covs) <- paste0(prefix, seq_len(n))
  covs
}

#' Simulate single-species occupancy data
#'
#' @param N Number of sites (default 100).
#' @param J Number of visits (default 4).
#' @param n.occ.covs Number of occupancy covariates (default 2).
#' @param n.det.covs Number of detection covariates (default 1).
#' @param beta.occ Occupancy coefficients (auto-generated if NULL).
#' @param beta.det Detection coefficients (auto-generated if NULL).
#' @param n.visit.groups Number of groups a visit can belong to (an observer,
#'   say), each adding an effect to the detection logit of the visits it made.
#'   Visits are assigned to groups uniformly at random. `0` (default) simulates
#'   no such effect.
#' @param sigma.visit Standard deviation of the per-group detection effects,
#'   drawn from `N(0, sigma.visit^2)`.
#' @param seed Random seed.
#' @return A list with `y`, `data`, and `truth`. With `n_visit_groups > 0` it
#'   also carries `visits`, a data frame with one row per site-visit in
#'   site-major order and the factor column `visit_group`, and `truth` gains
#'   `b_visit` (the group effects) and `sigma_visit`.
#' @examples
#' sim <- simulate_occu(N = 50, J = 3, seed = 1)
#' dim(sim$y)
#'
#' obs <- simulate_occu(N = 50, J = 3, n.visit.groups = 5, seed = 1)
#' table(obs$visits$visit_group)
#' @export
simulate_occu <- function(N = 100, J = 4,
                          n.occ.covs = 2, n.det.covs = 1,
                          beta.occ = NULL, beta.det = NULL,
                          n.visit.groups = 0L, sigma.visit = 1,
                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  if (is.null(beta.occ)) beta.occ <- c(0, runif(n.occ.covs, -1, 1))
  if (is.null(beta.det)) beta.det <- c(0, runif(n.det.covs, -1, 1))

  # Covariates
  occ_covs <- .sim_normal_covs(N, n.occ.covs, "occ_cov")
  det_covs <- .sim_normal_covs(N, n.det.covs, "det_cov")
  data <- cbind(occ_covs, det_covs)

  X_occ <- cbind(1, as.matrix(occ_covs))
  X_det <- cbind(1, as.matrix(det_covs))

  psi <- plogis(as.vector(X_occ %*% beta.occ))
  eta_det <- as.vector(X_det %*% beta.det)
  p <- plogis(eta_det)

  # Optional per-visit detection group effect: each (site, visit) belongs to
  # one of `n.visit.groups` groups whose effect b_g ~ N(0, sigma.visit^2) offsets
  # that visit's detection logit.
  group <- NULL; off_det <- NULL
  if (n.visit.groups > 0L) {
    group <- sample.int(n.visit.groups, N * J, replace = TRUE)
    b_visit <- rnorm(n.visit.groups, 0, sigma.visit)
    off_det <- matrix(b_visit[group], N, J, byrow = TRUE)
  }
  model <- list(X_processes = list(X_occ, X_det),
                process_info = list(list(p = ncol(X_occ)), list(p = ncol(X_det))),
                y = matrix(0L, N, J))
  y <- .tobs_gen_single(model, list(beta = c(beta.occ, beta.det),
                                    off_occ = NULL, off_det = off_det))
  z <- attr(y, "latent")
  y <- .tobs_gen_strip(y)

  truth <- list(beta_occ = beta.occ, beta_det = beta.det, psi = psi, p = p, z = z)
  if (n.visit.groups > 0L) {
    truth$b_visit <- b_visit
    truth$sigma_visit <- sigma.visit
    return(list(
      y = y,
      data = data,
      visits = data.frame(visit_group = factor(group,
                                               levels = seq_len(n.visit.groups))),
      truth = truth
    ))
  }

  list(y = y, data = data, truth = truth)
}

#' Simulate multi-species occupancy data
#'
#' @param N Number of sites (default 100).
#' @param J Number of visits (default 4).
#' @param n.species Number of species (default 10).
#' @param beta.comm.mean Community mean for occupancy (default c(0, 0.5)).
#' @param beta.comm.sd Community SD for occupancy (default c(0.5, 0.3)).
#' @param alpha.comm.mean Community mean for detection (default c(0)).
#' @param alpha.comm.sd Community SD for detection (default c(0.5)).
#' @param seed Random seed.
#' @return A list with `y` (3D array), `data`, and `truth`.
#' @examples
#' sim <- simulate_ms_occu(N = 40, J = 3, n.species = 4, seed = 1)
#' dim(sim$y)
#' @export
simulate_ms_occu <- function(N = 100, J = 4, n.species = 10,
                     beta.comm.mean = c(0, 0.5),
                     beta.comm.sd = c(0.5, 0.3),
                     alpha.comm.mean = c(0),
                     alpha.comm.sd = c(0.5),
                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  n_occ_covs <- length(beta.comm.mean) - 1
  n_det_covs <- length(alpha.comm.mean) - 1

  data <- data.frame(x = rnorm(N))
  if (n_occ_covs > 1) {
    for (k in 2:n_occ_covs) data[[paste0("occ_cov", k)]] <- rnorm(N)
  }

  X_occ <- .sim_design(data, n_occ_covs)

  # Species-specific coefficients
  beta_species <- matrix(NA_real_, n.species, length(beta.comm.mean))
  alpha_species <- matrix(NA_real_, n.species, length(alpha.comm.mean))
  for (j in seq_along(beta.comm.mean)) {
    beta_species[, j] <- rnorm(n.species, beta.comm.mean[j], beta.comm.sd[j])
  }
  for (j in seq_along(alpha.comm.mean)) {
    alpha_species[, j] <- rnorm(n.species, alpha.comm.mean[j], alpha.comm.sd[j])
  }

  sp <- seq_len(n.species)
  y <- .tobs_gen_ms_occu(
    list(valid = array(TRUE, c(N, J, n.species)), n_sites = N, max_visits = J,
         n_species = n.species, species_names = NULL),
    list(psi = vapply(sp, function(s) plogis(as.vector(X_occ %*% beta_species[s, ])),
                      numeric(N)),
         p = vapply(sp, function(s) rep(plogis(alpha_species[s, 1]), N), numeric(N))))
  z <- attr(y, "latent")
  y <- .tobs_gen_strip(y)

  list(
    y = y,
    data = data,
    truth = list(
      beta_species = beta_species,
      alpha_species = alpha_species,
      beta_comm_mean = beta.comm.mean,
      beta_comm_sd = beta.comm.sd,
      z = z
    )
  )
}

#' Simulate community relative-abundance (count / continuous) data
#'
#' Per-species GLMM with Gaussian community hyperpriors on the coefficients (the
#' `ms_count()` / spAbundance `msAbund` model): `g(mu_{s,i}) = X_i beta_s`,
#' `beta_s ~ N(beta_comm_mean, diag(beta_comm_sd^2))`, `y_{s,i}` drawn Poisson /
#' negative-binomial (log link) or Gaussian (identity). No detection.
#'
#' @param N Number of sites.
#' @param n.species Number of species.
#' @param beta.comm.mean,beta.comm.sd Community mean and SD of the per-species
#'   coefficients (intercept first). Length sets the number of covariates.
#' @param response One of `"poisson"`, `"negbin"`, `"gaussian"`, `"binomial"`.
#' @param size Negative-binomial community size (mean of the per-species
#'   `log_r`); `size.log.sd` is its across-species SD.
#' @param size.log.sd Across-species SD of `log(size)` (negbin only).
#' @param sd Gaussian residual SD.
#' @param trials Binomial trial count (`response = "binomial"`): a scalar
#'   (shared across sites and species) or a length-`N` per-site vector. Default
#'   10.
#' @param seed Optional RNG seed.
#' @return A list with `y` (an `N x n_species` matrix), `data`, and `truth`.
#' @examples
#' sim <- simulate_ms_count(N = 50, n.species = 4, seed = 1)
#' head(sim$y)
#' @export
simulate_ms_count <- function(N = 120, n.species = 10,
                              beta.comm.mean = c(1, 0.5),
                              beta.comm.sd = c(0.4, 0.3),
                              response = c("poisson", "negbin", "gaussian",
                                           "binomial"),
                              size = 2, size.log.sd = 0.3, sd = 1,
                              trials = 10, seed = NULL) {
  response <- match.arg(response)
  if (!is.null(seed)) set.seed(seed)
  n_cov <- length(beta.comm.mean) - 1L

  data <- data.frame(x = stats::rnorm(N))
  if (n_cov > 1L) for (k in 2:n_cov) data[[paste0("cov", k)]] <- stats::rnorm(N)
  X <- .sim_design(data, n_cov)

  beta_species <- matrix(NA_real_, n.species, length(beta.comm.mean))
  for (j in seq_along(beta.comm.mean)) {
    beta_species[, j] <- stats::rnorm(n.species, beta.comm.mean[j],
                                      beta.comm.sd[j])
  }
  r_s <- if (identical(response, "negbin"))
    exp(stats::rnorm(n.species, log(size), size.log.sd)) else rep(NA_real_, n.species)

  is_binom <- identical(response, "binomial")
  n_trials <- NULL
  if (is_binom) {
    nt <- if (length(trials) == 1L) rep(as.integer(trials), N)
          else as.integer(trials)
    if (length(nt) != N) stop("simulate_ms_count(): `trials` must be a scalar ",
                              "or length N.", call. = FALSE)
    n_trials <- matrix(nt, N, n.species)
  }

  y <- .tobs_gen_ms_count(
    list(n_sites = N, n_species = n.species, X = X, response = response,
         n_trials = n_trials, species_names = paste0("sp", seq_len(n.species)),
         link = switch(response, gaussian = "identity", binomial = "logit",
                       "log")),
    list(B = beta_species,
         disp = switch(response, negbin = r_s, gaussian = rep(sd, n.species),
                       NULL)))

  list(y = y, data = data,
       truth = list(beta_species = beta_species,
                    beta_comm_mean = beta.comm.mean,
                    beta_comm_sd = beta.comm.sd,
                    response = response, r_s = r_s, sd = sd,
                    trials = n_trials))
}

#' Simulate joint species distribution (presence/absence) data
#'
#' Presence `y_{i,s} ~ Bernoulli(psi_{i,s})` with `logit psi = X beta_s`, the
#' per-species occupancy coefficients drawn from Gaussian community hyperpriors.
#' Matches the [jsdm()] family, which observes presence directly (no detection
#' process), so the response is an `N x n_species` presence matrix.
#'
#' @param N Number of sites (default 100).
#' @param n.species Number of species (default 10).
#' @param beta.comm.mean Community-mean occupancy coefficients, length
#'   `1 + n_occ_covs` (intercept first).
#' @param beta.comm.sd Between-species SD of each occupancy coefficient (same
#'   length as `beta.comm.mean`).
#' @param seed Random seed.
#' @return A list with `y` (an `N x n_species` 0/1 presence matrix), `data`, and
#'   `truth` (per-species coefficients and the community hyperparameters).
#' @examples
#' sim <- simulate_jsdm(N = 60, n.species = 5, seed = 1)
#' dim(sim$y)   # 60 sites x 5 species presence matrix
#' @export
simulate_jsdm <- function(N = 100, n.species = 10,
                          beta.comm.mean = c(0, 0.5),
                          beta.comm.sd = c(0.5, 0.3),
                          seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n_occ_covs <- length(beta.comm.mean) - 1

  data <- data.frame(x = rnorm(N))
  if (n_occ_covs > 1) {
    for (k in 2:n_occ_covs) data[[paste0("occ_cov", k)]] <- rnorm(N)
  }
  X_occ <- .sim_design(data, n_occ_covs)

  beta_species <- matrix(NA_real_, n.species, length(beta.comm.mean))
  for (j in seq_along(beta.comm.mean)) {
    beta_species[, j] <- rnorm(n.species, beta.comm.mean[j], beta.comm.sd[j])
  }

  y <- .tobs_gen_ms_count(
    list(n_sites = N, n_species = n.species, X = X_occ, response = "bernoulli",
         species_names = paste0("sp", seq_len(n.species)), link = "logit"),
    list(B = beta_species))
  storage.mode(y) <- "integer"

  list(y = y, data = data,
       truth = list(beta_species   = beta_species,
                    beta_comm_mean = beta.comm.mean,
                    beta_comm_sd   = beta.comm.sd))
}

#' Simulate count / relative-abundance GLMM data
#'
#' One observed value per site from a GLMM with no detection process, matching
#' the [count()] family: `log`-link Poisson / negative-binomial counts, an
#' identity-link Gaussian response, or a logit-link binomial response (`k`
#' successes out of `n` trials per site). The mean predictor is `X beta` with
#' `beta` the fixed-effect coefficients (intercept first).
#'
#' @param N Number of sites (default 200).
#' @param beta Fixed-effect coefficients, length `1 + n_covs` (intercept first).
#' @param response The response distribution: `"poisson"`, `"negbin"`,
#'   `"gaussian"`, or `"binomial"`.
#' @param size Negative-binomial size (dispersion); larger is closer to Poisson.
#'   Used only for `response = "negbin"`.
#' @param sd Gaussian residual SD. Used only for `response = "gaussian"`.
#' @param trials Per-site trial count for `response = "binomial"`: a scalar
#'   (recycled) or a length-`N` vector. Default 10 (a scalar 1 gives Bernoulli
#'   data, the `svcPGBinom` `trials = 1` setting).
#' @param seed Random seed.
#' @return A list with `y` (a length-`N` numeric response vector; success counts
#'   for the binomial response), `data` (the site covariates), and `truth` (the
#'   coefficients, response, dispersion, and the binomial `trials`).
#' @examples
#' sim <- simulate_count(N = 100, beta = c(1, 0.5), seed = 1)
#' length(sim$y)
#' @export
simulate_count <- function(N = 200, beta = c(1, 0.5),
                           response = c("poisson", "negbin", "gaussian",
                                        "binomial"),
                           size = 2, sd = 1, trials = 10, seed = NULL) {
  response <- match.arg(response)
  if (!is.null(seed)) set.seed(seed)
  n_cov <- length(beta) - 1L

  data <- data.frame(x = rnorm(N))
  if (n_cov > 1L) {
    for (k in 2:n_cov) data[[paste0("x", k)]] <- rnorm(N)
  }
  X   <- .sim_design(data, n_cov)
  eta <- as.vector(X %*% beta)
  mu  <- switch(response,
    gaussian = eta,
    binomial = stats::plogis(eta),
    exp(eta))

  n_trials <- NULL
  if (identical(response, "binomial")) {
    n_trials <- if (length(trials) == 1L) rep(as.integer(trials), N)
                else as.integer(trials)
    if (length(n_trials) != N) {
      stop("simulate_count(): `trials` must be a scalar or length N.",
           call. = FALSE)
    }
  }

  y <- .tobs_gen_count(
    list(X_occ = X, response = response, n_trials = n_trials,
         link = switch(response, gaussian = "identity", binomial = "logit",
                       "log"), n_sites = N),
    list(beta = beta, off = NULL,
         disp = switch(response, negbin = size, gaussian = sd, NA_real_)))

  list(y = y, data = data,
       truth = list(beta = beta, response = response,
                    size = size, sd = sd, trials = n_trials,
                    link = switch(response, gaussian = "identity",
                                  binomial = "logit", "log")))
}

#' Simulate Royle-Nichols occupancy data
#'
#' Latent abundance `N_i ~ Poisson(lambda_i)`, `log lambda = X beta_lambda`, and
#' per-visit detection `y_ij ~ Bernoulli(1 - (1 - r_ij)^{N_i})` with per-individual
#' detection `logit r_ij = beta_r`. Detection is site-level by default; supplying
#' `beta.r.visit` draws a per-visit covariate `w` and makes `logit r_ij =
#' beta_r + beta_r_visit * w_ij` visit-varying. Matches the [royle_nichols()]
#' family; the response is an `N x J` 0/1 detection-history matrix.
#'
#' @param N Number of sites (default 200).
#' @param J Number of visits per site (default 5).
#' @param beta.lambda Log-abundance coefficients `c(intercept, slope_on_x)`.
#' @param beta.r Per-individual detection logit (a scalar intercept).
#' @param beta.r.visit Optional scalar slope on a drawn per-visit detection
#'   covariate `w`. When supplied, detection varies by visit and the returned list
#'   carries `visits = list(w = )` (an `N x J` matrix) for `tobs(..., visits =)`.
#' @param seed Random seed.
#' @return A list with `y` (`N x J` 0/1 matrix), `data`, `truth`
#'   (`beta_lambda`, `beta_r`, `beta_r_visit`, realised abundance `N`, `lambda`,
#'   per-site or per-visit `r`), and, when `beta_r_visit` is supplied, `visits`.
#' @examples
#' sim <- simulate_royle_nichols(N = 100, J = 4, seed = 1)
#' dim(sim$y)
#' # Visit-varying detection:
#' sv <- simulate_royle_nichols(N = 100, J = 4, beta.r.visit = 0.8, seed = 1)
#' names(sv$visits)
#' @export
simulate_royle_nichols <- function(N = 200, J = 5,
                                   beta.lambda = c(0.3, 0.5),
                                   beta.r = -0.8,
                                   beta.r.visit = NULL,
                                   seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  data   <- data.frame(x = rnorm(N))
  X_l    <- model.matrix(~ x, data)
  lambda <- exp(as.vector(X_l %*% beta.lambda))
  X1     <- matrix(1, N, 1L, dimnames = list(NULL, "(Intercept)"))
  model  <- list(n_sites = N, max_visits = J, y = matrix(0L, N, J),
                 X_processes = list(X_l, X1),
                 process_info = list(list(p = 2L), list(p = 1L)))

  if (is.null(beta.r.visit)) {
    y <- .tobs_gen_royle_nichols(model, c(beta.lambda, beta.r[1]))
    return(list(y = .tobs_gen_strip(y), data = data,
                truth = list(beta_lambda = beta.lambda, beta_r = beta.r,
                             beta_r_visit = NULL, N = attr(y, "latent"),
                             lambda = lambda, r = plogis(rep(beta.r[1], N)))))
  }

  w <- matrix(rnorm(N * J), N, J)
  model$visit_varying <- TRUE
  model$site_of_cell  <- rep(seq_len(N), each = J)
  model$X_r_visit     <- matrix(as.vector(t(w)), ncol = 1L)
  model$process_info[[2L]]$p_visit <- 1L
  y <- .tobs_gen_royle_nichols(model, c(beta.lambda, beta.r[1], beta.r.visit[1]))
  list(y = .tobs_gen_strip(y), data = data, visits = list(w = w),
       truth = list(beta_lambda = beta.lambda, beta_r = beta.r,
                    beta_r_visit = beta.r.visit, N = attr(y, "latent"),
                    lambda = lambda, r = plogis(beta.r[1] + beta.r.visit[1] * w),
                    w = w))
}

#' Simulate temporal (multi-season) occupancy data
#'
#' Colonization and extinction are constant across the `n_seasons - 1` transition
#' intervals by default. Supplying `beta.gamma` and/or `beta.epsilon` makes the
#' corresponding rate SEASON-VARYING: a per-`(site, interval)` covariate is drawn
#' into an `[N x (n_seasons - 1)]` matrix column (`gamma_cov` / `eps_cov`) of the
#' returned `data`, and the rate is `plogis(beta[1] + beta[2] * cov)`. Fit these
#' with `colonization = ~ gamma_cov` / `extinction = ~ eps_cov` (the matrix
#' column drives the interval-indexed rate).
#'
#' @param N Number of sites (default 100).
#' @param J Number of visits per season (default 4).
#' @param n.seasons Number of seasons (default 5).
#' @param beta.occ Initial occupancy coefficients.
#' @param beta.det Detection coefficients.
#' @param gamma Colonization probability (default 0.2); ignored when
#'   `beta.gamma` is given.
#' @param epsilon Extinction probability (default 0.1); ignored when
#'   `beta.epsilon` is given.
#' @param beta.gamma Optional `c(intercept, slope)` for a season-varying
#'   colonization logit driven by a drawn per-`(site, interval)` covariate.
#' @param beta.epsilon Optional `c(intercept, slope)` for a season-varying
#'   extinction logit driven by a drawn per-`(site, interval)` covariate.
#' @param beta.det.season Optional `c(intercept, slope)` for a season-varying
#'   detection logit driven by a drawn per-`(site, season)` covariate `det_cov`
#'   (a `[N x T]` matrix column of `data`); fit with `detection = ~ det_cov`.
#' @param seed Random seed.
#' @return A list with `y` (3D array), `data`, and `truth`.
#' @examples
#' sim <- simulate_dyn_occu(N = 40, J = 3, n.seasons = 4, seed = 1)
#' dim(sim$y)
#' @export
simulate_dyn_occu <- function(N = 100, J = 4, n.seasons = 5,
                    beta.occ = c(0.5), beta.det = c(0),
                    gamma = 0.2, epsilon = 0.1,
                    beta.gamma = NULL, beta.epsilon = NULL,
                    beta.det.season = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  data <- data.frame(x = rnorm(N))
  psi1 <- plogis(beta.occ[1])
  p <- plogis(beta.det[1])
  n_int <- n.seasons - 1L

  # Season-varying detection [N x T] when a covariate coefficient is given: p
  # varies by primary season off a [N x T] covariate `det_cov`. Constant detection
  # keeps the scalar p (the RNG stream is unchanged in that branch).
  p_mat <- matrix(p, N, n.seasons)
  if (!is.null(beta.det.season)) {
    det_cov <- matrix(rnorm(N * n.seasons), N, n.seasons)
    p_mat <- plogis(beta.det.season[1] + beta.det.season[2] * det_cov)
    data$det_cov <- det_cov
  }

  # Season-varying rate matrices [N x (T-1)] when covariate coefficients are
  # given; otherwise the scalar rate broadcast over intervals. The covariate
  # draws happen only in the season-varying branch, so the constant-rate RNG
  # stream (and its output) is unchanged.
  gamma_cov <- eps_cov <- NULL
  gam_it <- matrix(gamma,   N, n_int)
  eps_it <- matrix(epsilon, N, n_int)
  if (!is.null(beta.gamma)) {
    gamma_cov <- matrix(rnorm(N * n_int), N, n_int)
    gam_it <- plogis(beta.gamma[1] + beta.gamma[2] * gamma_cov)
    data$gamma_cov <- gamma_cov
  }
  if (!is.null(beta.epsilon)) {
    eps_cov <- matrix(rnorm(N * n_int), N, n_int)
    eps_it <- plogis(beta.epsilon[1] + beta.epsilon[2] * eps_cov)
    data$eps_cov <- eps_cov
  }

  y <- .tobs_gen_dynamic(list(y = array(0L, dim = c(N, J, n.seasons))),
                         list(psi1 = rep(psi1, N), p = p_mat, gam = gam_it,
                              eps = eps_it))
  z <- attr(y, "latent")
  y <- .tobs_gen_strip(y)

  list(
    y = y,
    data = data,
    truth = list(
      psi1 = psi1, p = p, gamma = gamma, epsilon = epsilon,
      beta_gamma = beta.gamma, beta_epsilon = beta.epsilon,
      beta_det_season = beta.det.season,
      z = z, beta_occ = beta.occ, beta_det = beta.det
    )
  )
}

#' Simulate integrated (multi-source) occupancy data
#'
#' @param N.total Total number of unique sites (default 150).
#' @param n.data Number of data sources (default 2).
#' @param J Vector of visits per source (default c(4, 3)).
#' @param n.shared Number of sites shared across sources (default 20).
#' @param beta.occ Occupancy coefficients (default c(0.5, 0.3)).
#' @param beta.det List of detection coefficient vectors, one per source: an
#'   intercept, then one slope per site-level detection covariate. The
#'   covariates are drawn standard normal and returned in `data` as `det_cov1`,
#'   `det_cov2`, ...; a source with fewer slopes reads the first of them, and a
#'   list of intercepts alone simulates constant detection within each source.
#' @param seed Random seed.
#' @return A list with `y` (list of matrices, each row named by the site of
#'   `data` it measures), `data` (the occupancy covariate `x` and the detection
#'   covariates), `site_maps`, and `truth`, whose `p` holds each source's
#'   detection probability at every site.
#' @examples
#' sim <- simulate_int_occu(N.total = 60, n.shared = 10, seed = 1)
#' lapply(sim$y, dim)
#' @export
simulate_int_occu <- function(N.total = 150, n.data = 2, J = c(4, 3),
                      n.shared = 20,
                      beta.occ = c(0.5, 0.3),
                      beta.det = list(c(0.2, -0.4), c(-0.1, 0.3)),
                      seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (length(J) != n.data) J <- rep(J[1], n.data)
  if (!is.list(beta.det) || length(beta.det) != n.data) {
    stop("`beta.det` must be a list with one coefficient vector per source ",
         "(`n.data` = ", n.data, ").", call. = FALSE)
  }

  data <- data.frame(x = rnorm(N.total))
  X_occ <- model.matrix(~ x, data)
  psi <- plogis(as.vector(X_occ %*% beta.occ))

  n_det_covs <- lengths(beta.det) - 1L
  det_covs <- .sim_normal_covs(N.total, max(n_det_covs), "det_cov")
  p_det <- lapply(seq_len(n.data), function(s) {
    plogis(as.vector(.sim_design(det_covs, n_det_covs[s]) %*% beta.det[[s]]))
  })
  data <- cbind(data, det_covs)

  # Assign sites to sources
  shared <- seq_len(n.shared)
  remaining <- setdiff(seq_len(N.total), shared)
  n_per_source <- (N.total - n.shared) %/% n.data
  site_maps <- vector("list", n.data)
  y_tmpl <- vector("list", n.data)

  for (s in seq_len(n.data)) {
    start <- (s - 1) * n_per_source + 1
    end <- min(s * n_per_source, length(remaining))
    source_sites <- sort(c(shared, remaining[start:end]))
    site_maps[[s]] <- source_sites
    # A source covers a non-contiguous subset of the sites from source 2 on, so
    # its rows carry the names of the sites they measure: the key tobs() joins
    # each source to `data` on.
    y_tmpl[[s]] <- matrix(0L, length(source_sites), J[s],
                          dimnames = list(rownames(data)[source_sites], NULL))
  }
  y_list <- .tobs_gen_integrated(
    list(n_sites = N.total, n_sources = n.data, y_sources = y_tmpl,
         site_maps = lapply(site_maps, function(m) m - 1L)),
    list(psi = psi, p = p_det))
  z <- attr(y_list, "latent")
  y_list <- .tobs_gen_strip(y_list)

  list(
    y = y_list,
    data = data,
    site_maps = site_maps,
    truth = list(beta_occ = beta.occ, beta_det = beta.det, psi = psi,
                 p = p_det, z = z)
  )
}

#' Simulate temporal multi-species occupancy data
#'
#' @param N Number of sites (default 50).
#' @param J Visits per season (default 3).
#' @param n.species Number of species (default 5).
#' @param n.seasons Number of seasons (default 4).
#' @param beta.comm.mean Community mean for occupancy (default c(0)).
#' @param beta.comm.sd Community SD for occupancy (default c(0.5)).
#' @param gamma Colonization probability (default 0.15).
#' @param epsilon Extinction probability (default 0.1).
#' @param field Optional per-site shared areal field (length `N`) added to the
#'   first-season occupancy logit of every species -- the shared field of the
#'   community dynamic-spatial model (stMsPGOcc). Default `NULL` (no field).
#' @param trend Optional per-site shared varying-coefficient field (length `N`),
#'   added to the first-season occupancy logit as `trend_i * x_i` (weighted by
#'   the site covariate `x`) -- the varying-coefficient field of the
#'   community dynamic-spatial model (svcTMsPGOcc). Default `NULL`.
#' @param seed Random seed.
#' @return A list with `y` (4D array), `data`, and `truth`.
#' @seealso [ms_dyn_occu()], the family this simulates for.
#' @examples
#' sim <- simulate_ms_dyn_occu(N = 30, J = 2, n.species = 3, n.seasons = 3,
#'                             seed = 1)
#' dim(sim$y)
#' @export
simulate_ms_dyn_occu <- function(N = 50, J = 3, n.species = 5, n.seasons = 4,
                      beta.comm.mean = c(0), beta.comm.sd = c(0.5),
                      gamma = 0.15, epsilon = 0.1,
                      field = NULL, trend = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  data <- data.frame(x = rnorm(N))
  # Draw the per-species first-season occupancy logits (same RNG draw as before;
  # plogis of an rnorm), then apply the optional shared field on the logit scale.
  logit_psi1_species <- rnorm(n.species, beta.comm.mean[1], beta.comm.sd[1])
  psi1_species <- plogis(logit_psi1_species)
  p_species <- plogis(rnorm(n.species, 0, 0.5))
  if (!is.null(field) && length(field) != N) {
    stop("simulate_ms_dyn_occu(): `field` must have length N.", call. = FALSE)
  }
  # An optional spatially-varying-coefficient field (svcTMsPGOcc): a second shared
  # field weighted by the site covariate `x`, so logit psi1 also carries
  # trend_i * x_i. Both fields are shared across species (a community SVC).
  if (!is.null(trend) && length(trend) != N) {
    stop("simulate_ms_dyn_occu(): `trend` must have length N.", call. = FALSE)
  }
  trend_off <- if (is.null(trend)) rep(0, N) else trend * data$x

  sp <- seq_len(n.species)
  psi1 <- vapply(sp, function(s)
    if (is.null(field) && is.null(trend)) rep(psi1_species[s], N)
    else plogis(logit_psi1_species[s] + (if (is.null(field)) 0 else field) +
                trend_off), numeric(N))
  y <- .tobs_gen_ms_dyn_occu(
    list(valid = array(TRUE, c(N, J, n.seasons, n.species)), n_sites = N,
         max_visits = J, n_seasons = n.seasons, n_species = n.species,
         species_names = NULL),
    list(psi1 = psi1, p = vapply(sp, function(s) rep(p_species[s], N), numeric(N)),
         gamma = rep(gamma, N), eps = rep(epsilon, N)))
  z <- attr(y, "latent")
  y <- .tobs_gen_strip(y)

  list(
    y = y,
    data = data,
    truth = list(
      psi1_species = psi1_species, p_species = p_species,
      gamma = gamma, epsilon = epsilon, z = z, field = field, trend = trend
    )
  )
}

#' Simulate integrated multi-species occupancy data
#'
#' @param N Number of sites (default 100).
#' @param J Vector of visits per source (default c(3, 4)).
#' @param n.species Number of species (default 5).
#' @param n.data Number of data sources (default 2).
#' @param seed Random seed.
#' @return A list with `y` (list of 3D arrays), `data`, and `truth`.
#' @seealso [ms_int_occu()], the family this simulates for.
#' @examples
#' sim <- simulate_ms_int_occu(N = 40, n.species = 3, seed = 1)
#' lapply(sim$y, dim)
#' @export
simulate_ms_int_occu <- function(N = 100, J = c(3, 4), n.species = 5,
                        n.data = 2, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (length(J) != n.data) J <- rep(J[1], n.data)

  data <- data.frame(x = rnorm(N))
  psi_species <- plogis(rnorm(n.species, 0, 0.5))
  p_det <- lapply(seq_len(n.data), function(s) plogis(rnorm(n.species, 0, 0.3)))
  sp <- seq_len(n.species)
  y_list <- .tobs_gen_ms_int_occu(
    list(n_sources = n.data, n_visits = J, n_sites = N, n_species = n.species,
         valid = lapply(seq_len(n.data), function(s) array(TRUE, c(N, J[s], n.species))),
         process_names = NULL, species_names = NULL),
    list(psi = vapply(sp, function(s) rep(psi_species[s], N), numeric(N)),
         pd = lapply(p_det, function(p_s)
           vapply(sp, function(s) rep(p_s[s], N), numeric(N)))))
  z <- attr(y_list, "latent")
  y_list <- .tobs_gen_strip(y_list)

  list(
    y = y_list,
    data = data,
    truth = list(psi_species = psi_species, p_det = p_det, z = z)
  )
}
