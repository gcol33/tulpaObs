# The visit-level design matrix is stacked onto a site-level detection arm that
# already carries an intercept, so the shared builder .tobs_build_visit_X() drops
# the visit (Intercept) to keep the combined design full rank. occu(), abun() and
# removal() previously inlined their own builders and kept the visit intercept;
# these tests lock the now-shared convention so all four families agree.

test_that(".tobs_build_visit_X drops the visit intercept by default", {
  vd <- data.frame(x = c(1, 2, 3, 4))            # 2 units x 2 slots

  X1 <- tulpaObs:::.tobs_build_visit_X(~ x, vd, 2, 2, "detection", surveyed = NULL)
  expect_equal(colnames(X1), "x")
  expect_false("(Intercept)" %in% colnames(X1))

  # `~ x` (intercept dropped) and `~ 0 + x` describe the same visit design.
  X0 <- tulpaObs:::.tobs_build_visit_X(~ 0 + x, vd, 2, 2, "detection", surveyed = NULL)
  expect_equal(as.vector(X1), as.vector(X0))

  # Opt out and the intercept stays.
  Xk <- tulpaObs:::.tobs_build_visit_X(~ x, vd, 2, 2, "detection",
                                       surveyed = NULL, drop_intercept = FALSE)
  expect_true("(Intercept)" %in% colnames(Xk))

  # An intercept-only visit formula adds nothing beyond the site intercept.
  expect_null(tulpaObs:::.tobs_build_visit_X(~ 1, vd, 2, 2, "detection", surveyed = NULL))

  # Absent formula or data short-circuits to NULL.
  expect_null(tulpaObs:::.tobs_build_visit_X(NULL, vd, 2, 2, "detection", surveyed = NULL))
  expect_null(tulpaObs:::.tobs_build_visit_X(~ x, NULL, 2, 2, "detection", surveyed = NULL))
})

test_that(".tobs_build_visit_X zero-fills NA cells and checks the row count", {
  vdna <- data.frame(x = c(1, NA, 3, 4))
  Xna  <- tulpaObs:::.tobs_build_visit_X(
    ~ x, vdna, 2, 2, "detection", surveyed = c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(Xna[2, 1], 0)

  expect_error(
    tulpaObs:::.tobs_build_visit_X(~ x, vdna, 3, 2, "detection", surveyed = NULL),
    "one row per unit-visit"
  )
})

test_that("occu / abun / removal drop the visit intercept (no double intercept)", {
  set.seed(1)
  n <- 6L; J <- 3L
  d  <- data.frame(z = rnorm(n))
  vd <- data.frame(x = rnorm(n * J))             # unit-major, n * J rows

  yb     <- matrix(rbinom(n * J, 1L, 0.5), n, J)
  m_occu <- tulpaObs:::.tobs_build_single(~ z, ~ 1, d, yb, ~ x, vd)
  expect_equal(m_occu$det_visit_names, "x")
  expect_false("(Intercept)" %in% m_occu$det_visit_names)

  yc     <- matrix(rpois(n * J, 2L), n, J)
  m_abun <- tulpaObs:::.tobs_build_abun(~ z, ~ 1, d, yc, ~ x, vd)
  dn_a   <- m_abun$process_info[[2L]]$coef_names
  expect_equal(sum(dn_a == "(Intercept)"), 1L)   # only the site arm's intercept
  expect_true("x" %in% dn_a)

  yr     <- matrix(rpois(n * J, 1L), n, J)        # complete: removal forbids NA
  m_rem  <- tulpaObs:::.tobs_build_removal(~ z, ~ 1, d, yr, ~ x, vd)
  dn_r   <- m_rem$process_info[[2L]]$coef_names
  expect_equal(sum(dn_r == "(Intercept)"), 1L)
  expect_true("x" %in% dn_r)
})

test_that("a family without visit random effects refuses a bar over visit rows (#362)", {
  n <- 6L; J <- 3L
  vd <- data.frame(observer = factor(rep(c("a", "b", "c"), length.out = n * J)))
  # `- 1` is how tobs() hands a `detection` formula to the visit path.
  expect_error(
    tulpaObs:::.tobs_build_visit_X(~ (1 | observer) - 1, vd, n, J, "detection", surveyed = NULL),
    "fitted for occu() only", fixed = TRUE)
  expect_error(
    tulpaObs:::.tobs_build_visit_X(~ x + (1 || observer), cbind(vd, x = 1),
                                   n, J, "detection", surveyed = NULL),
    "'observer'")
})

test_that("ms_abun() builds its visit design with the shared builder (#367)", {
  n <- 6L; J <- 3L
  y <- array(rpois(n * J * 2L, 1), c(n, J, 2L))
  d <- data.frame(x = rnorm(n))
  vd <- data.frame(obs = factor(rep(c("a", "b", "c"), length.out = n * J)),
                   effort = runif(n * J))
  m <- tulpaObs:::.tobs_build_ms_abun(~ x, ~ 1, d, y, NULL, ~ obs - 1, vd)
  expect_equal(colnames(m$X_det_visit), c("obsb", "obsc"))
  m <- tulpaObs:::.tobs_build_ms_abun(~ x, ~ 1, d, y, NULL, ~ effort, vd)
  expect_equal(colnames(m$X_det_visit), "effort")
  expect_error(
    tulpaObs:::.tobs_build_ms_abun(~ x, ~ 1, d, y, NULL, ~ (1 | obs) - 1, vd),
    "fitted for occu() only", fixed = TRUE)
})

test_that("a visit covariate missing at a surveyed visit is refused by name", {
  build <- tulpaObs:::.tobs_build_visit_X
  vd <- data.frame(x = c(1, NA, 3, NA), z = c(NA, 1, 1, 1),
                   f = factor(c("a", "b", NA, "a")))
  # Rows 2 and 4 miss x; only row 4 is surveyed.
  expect_error(
    build(~ x, vd, 2, 2, "detection", surveyed = c(TRUE, FALSE, TRUE, TRUE)),
    "detection visit-level formula: 1 surveyed visit has a missing value in 'x'")
  # A covariate missing only where no visit was made is padding.
  expect_equal(
    as.vector(build(~ x, vd, 2, 2, "detection",
                    surveyed = c(TRUE, FALSE, TRUE, FALSE))),
    c(1, 0, 3, 0))
  # Every covariate that is missing is named; the visit count is over rows.
  expect_error(
    build(~ x + z, vd, 2, 2, "detection", surveyed = rep(TRUE, 4)),
    "3 surveyed visits have a missing value in 'x', 'z'")
  # A factor and a transformed term are checked as the columns they become.
  expect_error(
    build(~ f, vd, 2, 2, "detection", surveyed = rep(TRUE, 4)),
    "1 surveyed visit has a missing value in 'f'")
  expect_error(
    build(~ log(x), vd, 2, 2, "detection", surveyed = rep(TRUE, 4)),
    "2 surveyed visits have a missing value in 'log(x)'", fixed = TRUE)
  expect_error(
    build(~ x, vd, 2, 2, "detection", surveyed = c(TRUE, TRUE)),
    "mask has 2 entries but the visit data has 4 rows")
})

test_that("every family with a visit design refuses a covariate missing at a surveyed visit", {
  n <- 6L; J <- 3L
  d  <- data.frame(z = seq_len(n) / n)
  y  <- matrix(c(0L, 1L), n, J)
  y[2, 3] <- NA
  vd <- data.frame(x = seq_len(n * J) / 10)
  # Row 6 is site 2 visit 3 (not surveyed); row 8 is site 3 visit 2 (surveyed).
  pad <- vd; pad$x[6] <- NA
  bad <- vd; bad$x[8] <- NA
  msg <- "1 surveyed visit has a missing value in 'x'"

  expect_error(tulpaObs:::.tobs_build_single(~ z, ~ 1, d, y, ~ x, bad), msg)
  expect_equal(
    tulpaObs:::.tobs_build_single(~ z, ~ 1, d, y, ~ x, pad)$X_det_visit[6, 1], 0)

  expect_error(tulpaObs:::.tobs_build_abun(~ z, ~ 1, d, y, ~ x, bad), msg)
  expect_no_error(tulpaObs:::.tobs_build_abun(~ z, ~ 1, d, y, ~ x, pad))
  expect_error(
    tulpaObs:::.tobs_build_removal(~ z, ~ 1, d, matrix(1L, n, J), ~ x, bad), msg)

  expect_error(
    tulpaObs:::.tobs_build_royle_nichols(~ z, ~ 1, d, y, det_visit_formula = ~ x,
                                         det_visit_data = bad), msg)
  expect_no_error(
    tulpaObs:::.tobs_build_royle_nichols(~ z, ~ 1, d, y, det_visit_formula = ~ x,
                                         det_visit_data = pad))

  # A community shares the visit design: the row is surveyed when any species is.
  y3 <- array(c(y, y), dim = c(n, J, 2L))
  y3[3, 2, 1] <- NA
  expect_error(
    tulpaObs:::.tobs_build_ms_abun(~ z, ~ 1, d, y3, NULL, ~ x, bad), msg)
  y3[3, 2, 2] <- NA
  expect_no_error(
    tulpaObs:::.tobs_build_ms_abun(~ z, ~ 1, d, y3, NULL, ~ x, bad))
})

test_that("the cover arm needs its visit covariate only where a cover is fitted", {
  n <- 6L; J <- 3L
  d  <- data.frame(z = seq_len(n) / n)
  y  <- matrix(c(0L, 1L), n, J)
  y_pos <- matrix(0.4, n, J)
  y_pos[y != 1L] <- 0
  vd <- data.frame(x = seq_len(n * J) / 10)
  build <- function(det_vd, pos_vd, y_det = y, y_cov = y_pos) {
    tulpaObs:::.tobs_build_occu_cover(
      ~ z, ~ 1, ~ 1, d, y_det, y_cov, positive = "beta",
      det_visit_formula = ~ x, det_visit_data = det_vd,
      pos_visit_formula = ~ x, pos_visit_data = pos_vd)
  }
  # Row 1 is site 1 visit 1: surveyed, not detected.
  miss <- vd; miss$x[1] <- NA
  expect_no_error(build(vd, miss))
  expect_error(build(miss, vd),
               "detection visit-level formula: 1 surveyed visit")
  # Row 4 is site 2 visit 1, a detection with a cover.
  expect_identical(y[2, 1], 1L)
  miss <- vd; miss$x[4] <- NA
  expect_error(build(vd, miss),
               "positive cover visit-level formula: 1 surveyed visit")
  # A detected visit whose cover was not recorded leaves the cover density.
  y_cov <- y_pos; y_cov[2, 1] <- NA
  expect_no_error(build(vd, miss, y_cov = y_cov))
})
