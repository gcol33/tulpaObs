# =============================================================================
# test-cover-perarm.R - cover() per-arm formulas and share() placement.
#
# `cover(presence = ~ ..., positive = ~ ...)` gives each hurdle arm its own fixed
# effects (two independent designs); the single shared `formula` stays the
# back-compat spelling. A bare spatial() in one per-arm formula is that arm's own
# field. share(spatial()) in the positive formula reuses the presence field: with
# the default amplitude it reproduces the shared (both-arm) field byte-for-byte,
# while share(spatial(), alpha = ) sets one amplitude grid for the whole field and
# share(spatial(), terms = list(intercept = , trend = )) sets per-component grids
# so the intercept and trend blocks can decouple.
# =============================================================================

.cp_sim <- function(seed = 1L, N = 3000L) {
  set.seed(seed)
  x1 <- stats::rnorm(N); x2 <- stats::rnorm(N)
  pres <- stats::rbinom(N, 1L, stats::plogis(-0.2 + 1.0 * x1))
  mu   <- stats::plogis(-0.5 + 0.8 * x2)
  y <- numeric(N); pos <- pres == 1L
  y[pos] <- stats::rbeta(sum(pos), mu[pos] * 20, (1 - mu[pos]) * 20)
  y[y >= 1] <- 1 - 1e-6
  list(data = data.frame(x1 = x1, x2 = x2), y = y)
}

# Stated outer axes, integrated as written. The nested-Laplace blocks below
# check which block and arm a formula term compiles onto, which the default
# axes' placement and refinement passes do not enter; those passes solve
# thousands of cells on a two-field coupled fit.
.cp_fixed_grid <- list(progress = FALSE, sigma.grid = c(0.3, 0.6, 1),
                       phi.grid = c(8, 15, 30), adaptive.grid = FALSE,
                       var.of.means.consistency = FALSE)

test_that("per-arm formulas give each arm its own fixed effects and recover", {
  skip_on_cran()
  s <- .cp_sim()
  fit <- tobs(presence = ~ x1, positive = ~ x2,
              family = cover(response = "beta"), data = s$data, y = s$y,
              method = "laplace")

  # Each arm carries ONLY its own covariate.
  expect_true("x1" %in% names(fit$beta_occ) && !("x2" %in% names(fit$beta_occ)))
  expect_true("x2" %in% names(fit$beta_pos) && !("x1" %in% names(fit$beta_pos)))
  # ... and recovers its truth.
  expect_lt(abs(fit$beta_occ[["x1"]] - 1.0), 0.15)
  expect_lt(abs(fit$beta_pos[["x2"]] - 0.8), 0.15)
})

test_that("the shared single formula stays back-compat (both arms share the FE)", {
  skip_on_cran()
  s <- .cp_sim()
  fit <- tobs(~ x1 + x2, family = cover(response = "beta"),
              data = s$data, y = s$y, method = "laplace")
  expect_true(all(c("x1", "x2") %in% names(fit$beta_occ)))
  expect_true(all(c("x1", "x2") %in% names(fit$beta_pos)))
})

# ---------------------------------------------------------------------------
# share() in the SINGLE shared formula (#298)
#
# The shared spelling has no positive formula to place a share() in, so a
# share() written in `formula` is the only way that door can state a coupling.
# It used to die inside the strip with `get1index`, naming no term the user
# wrote.
# ---------------------------------------------------------------------------

.cp_shared_sim <- function(seed = 7L, g = 4L, N = 400L) {
  set.seed(seed)
  n_cells <- g * g
  co  <- expand.grid(r = seq_len(g), c = seq_len(g))
  adj <- matrix(0L, n_cells, n_cells)
  for (i in seq_len(n_cells)) for (j in seq_len(n_cells)) {
    if (i < j && abs(co$r[i] - co$r[j]) + abs(co$c[i] - co$c[j]) == 1L) {
      adj[i, j] <- 1L; adj[j, i] <- 1L
    }
  }
  cell <- sample.int(n_cells, N, replace = TRUE)
  time <- as.numeric(scale(stats::rnorm(N)))
  z    <- as.numeric(scale(stats::rnorm(n_cells)))
  occ  <- stats::rbinom(N, 1L, stats::plogis(0.2 + 0.3 * time + 0.8 * z[cell]))
  cover <- ifelse(occ == 1L,
                  pmin(exp(-1.6 + 0.2 * time + 0.8 * z[cell] +
                             stats::rnorm(N, 0, 0.4)), 1 - 1e-6), 0)
  list(adj = adj, data = data.frame(cell = cell, time = time, cover = cover))
}

.cp_shared_ctrl <- list(verbose = FALSE, n.threads = 1L,
                        sigma.grid = exp(seq(log(0.3), log(1.5),
                                             length.out = 3)))

test_that("share() in the single shared cover() formula is accepted (#298)", {
  skip_on_cran()
  skip_if_fast()
  s   <- .cp_shared_sim()
  adj <- s$adj
  fit_at <- function(fml, ctrl = .cp_shared_ctrl) {
    suppressWarnings(suppressMessages(tobs(
      formula = fml, data = s$data, family = cover("lognormal"),
      y = s$data$cover, method = "nested_laplace", control = ctrl)))
  }
  alpha_of <- function(f) {
    h <- f$hyperpar$spatial
    unname(unlist(h[grep("alpha", names(h))]))[1L]
  }

  base_f <- ~ time + icar(graph = adj, group.var = "cell")

  # It fits at all -- this is what used to be `get1index`.
  f_bare <- fit_at(update(base_f, ~ . + share(spatial())))
  expect_s3_class(f_bare, "tobs_fit")

  # A bare share() asks for the engine's own axis; a formula that writes NO
  # coupling is pinned at zero (#297). The two readings must differ, and this
  # pair is what says the verb carries meaning rather than decoration.
  expect_equal(alpha_of(fit_at(base_f)), 0, tolerance = 1e-8)
  expect_gt(alpha_of(f_bare), 0)

  # A stated amplitude reaches the fit.
  expect_equal(alpha_of(fit_at(update(base_f, ~ . + share(spatial(),
                                                          alpha = 0.5)))),
               0.5, tolerance = 1e-8)

  # A stated grid is integrated rather than pinned: the reported amplitude is
  # inside the stated nodes. It is a weighted mean summed in floating point, so
  # with the mass on the top node it may land an ulp past it.
  a_grid <- alpha_of(fit_at(update(base_f, ~ . + share(spatial(),
                                                       alpha = grid(c(0, 1))))))
  expect_gte(a_grid, 0); expect_lte(a_grid, 1 + 8 * .Machine$double.eps)
})

test_that("shared-formula share() refuses the same conflicts the per-arm one does", {
  skip_on_cran()
  skip_if_fast()
  s   <- .cp_shared_sim()
  adj <- s$adj
  fit_at <- function(fml, ctrl = .cp_shared_ctrl) {
    suppressWarnings(suppressMessages(tobs(
      formula = fml, data = s$data, family = cover("lognormal"),
      y = s$data$cover, method = "nested_laplace", control = ctrl)))
  }
  # The control spelling is retired (#295): it is refused whether or not a
  # share() is present, and the message names the formula form to use.
  expect_error(
    fit_at(~ time + icar(graph = adj, group.var = "cell") + share(spatial()),
           ctrl = c(.cp_shared_ctrl, list(alpha.grid = c(0, 1)))),
    "not user surface")
  expect_error(
    fit_at(~ time + icar(graph = adj, group.var = "cell"),
           ctrl = c(.cp_shared_ctrl, list(alpha.grid = c(0, 1)))),
    "not user surface")
  # A coupling with no field to couple names the field, not an index error.
  expect_error(fit_at(~ time + share(spatial())),
               "needs a spatial field")
})

test_that("a spatial field placed in the positive formula is an arm-specific field", {
  skip_on_cran()
  side <- 6L; nc <- side * side
  adj <- matrix(0L, nc, nc)
  idx <- function(r, c) (r - 1L) * side + c
  for (r in seq_len(side)) for (c in seq_len(side)) {
    if (r > 1L)   adj[idx(r, c), idx(r - 1L, c)] <- 1L
    if (r < side) adj[idx(r, c), idx(r + 1L, c)] <- 1L
    if (c > 1L)   adj[idx(r, c), idx(r, c - 1L)] <- 1L
    if (c < side) adj[idx(r, c), idx(r, c + 1L)] <- 1L
  }
  set.seed(3); reps <- 10L; cell <- rep(seq_len(nc), each = reps); N <- length(cell)
  x <- stats::rnorm(N); tt <- stats::rnorm(N)
  pres <- stats::rbinom(N, 1L, stats::plogis(0.2 + 0.5 * x))
  mu <- stats::plogis(0.3 * tt)
  y <- numeric(N); pos <- pres == 1L
  y[pos] <- stats::rbeta(sum(pos), mu[pos] * 15, (1 - mu[pos]) * 15); y[y >= 1] <- 1 - 1e-6
  dat <- data.frame(x = x, t = tt, cell = cell)
  ctrl <- .cp_fixed_grid

  fit_pa <- suppressWarnings(tobs(
    presence = ~ x + t, positive = ~ x + t + spatial(~ 1 || cell, graph = adj),
    family = cover(response = "beta"), data = dat, y = y,
    method = "nested_laplace", control = ctrl))

  expect_s3_class(fit_pa, "cover_fit")
  expect_true(isTRUE(fit_pa$armspecific))
  expect_identical(fit_pa$armspec_blocks[[1L]]$arm, "positive")
})

# Equality across every numeric fit field the two fits share (NA-in-both and
# timings excluded), as one assertion over the named list of fields, so the
# assertion count does not depend on which fields a fit carries. Returns the
# number of fields compared.
.cover_fit_equal <- function(a, b, tol = 1e-8) {
  common  <- intersect(names(a), names(b))
  varying <- grepl("time|elapsed|second|runtime", common, ignore.case = TRUE)
  av <- list(); bv <- list()
  for (nm in common[!varying]) {
    x <- a[[nm]]; y <- b[[nm]]
    if (is.numeric(x) && is.numeric(y) && length(x) == length(y) && length(x) > 0L) {
      keep <- !(is.na(x) & is.na(y))
      if (any(keep)) {
        av[[nm]] <- unname(x[keep]); bv[[nm]] <- unname(y[keep])
      }
    }
  }
  expect_equal(av, bv, tolerance = tol)
  length(av)
}

test_that("share(spatial()) in the positive formula == the shared-formula field (both arms)", {
  skip_on_cran()
  side <- 6L; nc <- side * side
  adj <- matrix(0L, nc, nc)
  idx <- function(r, c) (r - 1L) * side + c
  for (r in seq_len(side)) for (c in seq_len(side)) {
    if (r > 1L)   adj[idx(r, c), idx(r - 1L, c)] <- 1L
    if (r < side) adj[idx(r, c), idx(r + 1L, c)] <- 1L
    if (c > 1L)   adj[idx(r, c), idx(r, c - 1L)] <- 1L
    if (c < side) adj[idx(r, c), idx(r, c + 1L)] <- 1L
  }
  set.seed(7); reps <- 10L; cell <- rep(seq_len(nc), each = reps); N <- length(cell)
  x <- stats::rnorm(N); tt <- stats::rnorm(N)
  u <- stats::rnorm(nc, sd = 0.6)[cell]          # a genuine shared cell field
  pres <- stats::rbinom(N, 1L, stats::plogis(0.2 + 0.5 * x + u))
  mu <- stats::plogis(0.3 * tt + 0.7 * u)        # same field drives the cover arm
  y <- numeric(N); pos <- pres == 1L
  y[pos] <- stats::rbeta(sum(pos), mu[pos] * 15, (1 - mu[pos]) * 15); y[y >= 1] <- 1 - 1e-6
  dat <- data.frame(x = x, t = tt, cell = cell)
  ctrl <- .cp_fixed_grid

  # Canonical shared-field spelling: field on the presence arm, share() couples it.
  fit_copy <- suppressWarnings(tobs(
    presence = ~ x + t + spatial(~ 1 || cell, graph = adj),
    positive = ~ x + t + share(spatial()),
    family = cover(response = "beta"), data = dat, y = y,
    method = "nested_laplace", control = ctrl))
  # Shared-formula spelling: one bar in the shared formula, and the share()
  # that couples it onto the cover arm. Since #297 the coupling has to be
  # written here too -- a bar alone is a presence-arm field pinned at alpha = 0
  # -- so the two spellings agree only when both state the coupling.
  fit_to <- suppressWarnings(tobs(
    ~ x + t + spatial(~ 1 || cell, graph = adj) + share(spatial()),
    family = cover(response = "beta"), data = dat, y = y,
    method = "nested_laplace", control = ctrl))

  # guard: the comparison covered coefficients + field
  expect_gt(.cover_fit_equal(fit_copy, fit_to), 3L)
})

test_that("share() on the presence formula, or without a presence field, errors", {
  s <- .cp_sim(N = 200L)
  # share() on presence (wrong arm)
  expect_error(
    tobs(presence = ~ x1 + share(spatial()), positive = ~ x2,
         family = cover(response = "beta"), data = s$data, y = s$y,
         method = "nested_laplace"),
    "positive")
  # share() with no presence field to copy
  expect_error(
    tobs(presence = ~ x1, positive = ~ x2 + share(spatial()),
         family = cover(response = "beta"), data = s$data, y = s$y,
         method = "nested_laplace"),
    "needs a spatial field")
})

test_that("a temporal() / re() term in a per-arm formula is rejected with a pointer", {
  s <- .cp_sim(N = 200L)
  expect_error(
    tobs(presence = ~ x1 + (1 | x2), positive = ~ x2,
         family = cover(response = "beta"), data = s$data, y = s$y,
         method = "laplace"),
    "not routed per-arm")
})

test_that("only one per-arm formula errors (need both, or the shared one)", {
  s <- .cp_sim(N = 200L)
  expect_error(
    tobs(presence = ~ x1, family = cover(response = "beta"),
         data = s$data, y = s$y, method = "laplace"),
    "BOTH")
})


# ---------------------------------------------------------------------------
# share() coupling-amplitude handoff (whole-field + per-component decoupling).
# Guards that a share()'s stated amplitude reaches the block it names -- the
# whole-field form both blocks, the per-component form each block on its own --
# and the per-component grammar that lets cover()'s intercept and trend blocks
# decouple (parity with occu_cover()). The control spelling these once compared
# against was retired in #295.
# ---------------------------------------------------------------------------

# 6x6 grid with a shared intercept field u0 and a shared trend field u1
# (weighted by t), both driving occupancy and cover. The presence formula's
# `spatial(~ 1 + t || cell)` bar carries both blocks; share() transfers them.
.cov_trend_sim <- function(seed = 11L, side = 6L, reps = 12L) {
  nc <- side * side
  adj <- matrix(0L, nc, nc)
  idx <- function(r, c) (r - 1L) * side + c
  for (r in seq_len(side)) for (c in seq_len(side)) {
    if (r > 1L)   adj[idx(r, c), idx(r - 1L, c)] <- 1L
    if (r < side) adj[idx(r, c), idx(r + 1L, c)] <- 1L
    if (c > 1L)   adj[idx(r, c), idx(r, c - 1L)] <- 1L
    if (c < side) adj[idx(r, c), idx(r, c + 1L)] <- 1L
  }
  set.seed(seed); cell <- rep(seq_len(nc), each = reps); N <- length(cell)
  x <- stats::rnorm(N); tt <- stats::rnorm(N)
  u0 <- stats::rnorm(nc, sd = 0.6)[cell]; u1 <- stats::rnorm(nc, sd = 0.4)[cell]
  pres <- stats::rbinom(N, 1L, stats::plogis(0.2 + 0.5 * x + u0 + tt * u1))
  mu   <- stats::plogis(0.3 * x + 0.7 * u0 + 0.5 * tt * u1)
  y <- numeric(N); pos <- pres == 1L
  y[pos] <- stats::rbeta(sum(pos), mu[pos] * 15, (1 - mu[pos]) * 15); y[y >= 1] <- 1 - 1e-6
  list(data = data.frame(x = x, t = tt, cell = cell), y = y, adj = adj)
}

# The levels a fit's joint grid declares on axis `nm`, read off the declared
# cells: the consistency pass densifies a stated axis inside its span and tags
# the cells it adds in `refining_axis`. A cover_fit carries the joint object at
# $joint; theta_grid labels a multi-block axis "b<k>.alpha".
.cover_declared_axis <- function(f, nm) {
  j  <- f$joint %||% f$joint_fit
  tg <- j$theta_grid
  tg <- tg[!nzchar(j$refining_axis %||% rep("", nrow(tg))), , drop = FALSE]
  sort(unique(as.numeric(tg[, which(colnames(tg) == nm)])))
}

test_that("cover() whole-field share(alpha = grid()) compiles onto both blocks", {
  skip_on_cran()
  s <- .cov_trend_sim(); g <- c(0, 0.5, 1)
  ctrl <- .cp_fixed_grid

  fit_copy <- suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), alpha = grid(g)),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl))

  # This used to fit the same model a second way, through
  # control$alpha.grid[.trend], and assert the two doors agreed. That door is
  # retired (#295), so what is asserted is the half that still means something:
  # the whole-field form reaches BOTH blocks' axes with the nodes it states.
  expect_s3_class(fit_copy, "cover_fit")
  expect_equal(.cover_declared_axis(fit_copy, "b1.alpha"), sort(g))
  expect_equal(.cover_declared_axis(fit_copy, "b2.alpha"), sort(g))
})

test_that("cover() per-component share(terms=) with equal grids == the whole-field share(alpha=)", {
  skip_on_cran()
  s <- .cov_trend_sim(); g <- c(0, 0.5, 1)
  ctrl <- .cp_fixed_grid

  fit_terms <- suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), terms = list(intercept = grid(g), trend = grid(g))),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl))
  fit_whole <- suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), alpha = grid(g)),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl))

  expect_gt(.cover_fit_equal(fit_terms, fit_whole), 3L)
})

test_that("cover() per-component share(terms=) decouples the intercept and trend blocks", {
  skip_on_cran()
  s <- .cov_trend_sim(); g <- c(0, 0.5, 1)
  ctrl <- .cp_fixed_grid

  # intercept coupled on grid g, trend pinned at alpha = 0 (decoupled).
  fit_dec <- suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), terms = list(intercept = grid(g), trend = 0)),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl))
  # Whole-field coupling of BOTH blocks -- must differ from the decoupled fit.
  fit_whole <- suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), alpha = grid(g)),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl))

  # Per-component grids reach their own block's axis: the intercept takes the
  # stated nodes, the trend is pinned at the single node 0. (This used to assert
  # equality with the control$alpha.grid[.trend] spelling, retired in #295.)
  expect_equal(.cover_declared_axis(fit_dec, "b1.alpha"), sort(g))
  expect_equal(.cover_declared_axis(fit_dec, "b2.alpha"), 0)
  # Decoupling the trend genuinely changes the fit.
  lm_dec   <- fit_dec$log_marginal   %||% fit_dec$logLik
  lm_whole <- fit_whole$log_marginal %||% fit_whole$logLik
  if (!is.null(lm_dec) && !is.null(lm_whole)) expect_false(isTRUE(all.equal(lm_dec, lm_whole)))
})

test_that("cover() share(terms=) rejects unknown, incomplete, and no-trend component specs", {
  s <- .cov_trend_sim(reps = 4L)
  ctrl <- .cp_fixed_grid

  # Unknown component name.
  expect_error(suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), terms = list(intercept = grid(c(0, 1)), slope = 0)),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl)),
    "unknown field component")

  # Incomplete: trend block left unaddressed.
  expect_error(suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 + t || cell, graph = s$adj),
    positive = ~ x + share(spatial(), terms = list(intercept = grid(c(0, 1)))),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl)),
    "every field block")

  # A "trend" component named when the presence field is intercept-only.
  expect_error(suppressWarnings(tobs(
    presence = ~ x + spatial(~ 1 || cell, graph = s$adj),
    positive = ~ x + share(spatial(), terms = list(intercept = grid(c(0, 1)), trend = 0)),
    family = cover(response = "beta"), data = s$data, y = s$y,
    method = "nested_laplace", control = ctrl)),
    "no weighted trend block")
})
