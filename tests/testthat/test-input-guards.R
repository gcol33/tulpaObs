# Inputs that used to be accepted and silently changed, or refused with an
# error naming an internal: each is checked at the door it enters through. No
# block here fits a model -- every error is raised by a binder before the fit.

ctrl <- list(verbose = FALSE, progress = FALSE)

test_that("an intercept-only simulator draws from a one-column design", {
  s <- simulate_ms_occu(N = 12, J = 2, n.species = 3, beta.comm.mean = 0,
                        beta.comm.sd = 0.5, seed = 1)
  expect_identical(dim(s$y), c(12L, 2L, 3L))
  expect_identical(dim(s$truth$beta_species), c(3L, 1L))

  s <- simulate_jsdm(N = 12, n.species = 3, beta.comm.mean = 0,
                     beta.comm.sd = 0.5, seed = 1)
  expect_identical(dim(s$y), c(12L, 3L))

  s <- simulate_ms_count(N = 12, n.species = 3, beta.comm.mean = 1,
                         beta.comm.sd = 0.5, seed = 1)
  expect_identical(dim(s$y), c(12L, 3L))

  s <- simulate_count(N = 12, beta = 1, seed = 1)
  expect_length(s$y, 12L)
  expect_identical(s$truth$beta, 1)
})

test_that("a simulator with covariates still reads every coefficient", {
  set.seed(3)
  d <- data.frame(x = stats::rnorm(6), x2 = stats::rnorm(6))
  expect_identical(.sim_design(d, 2L), stats::model.matrix(~ ., d))
  expect_identical(.sim_design(d, 1L), stats::model.matrix(~ x, d))
  expect_identical(dim(.sim_design(d, 0L)), c(6L, 1L))

  s <- simulate_count(N = 30, beta = c(1, 0.5, -0.5), seed = 2)
  expect_named(s$data, c("x", "x2"))
})

test_that("tobs_data() refuses a fractional occurrence or count", {
  long <- data.frame(site = rep(1:3, each = 2), visit = rep(1:2, 3),
                     det = c(0, 1, 0.9, 0.4, 1, NA))
  expect_error(tobs_data(long, "det", "site", "visit"), "must be 0/1")
  long$det <- c(2.7, 1, 0, 3, 1, NA)
  expect_error(tobs_data(long, "det", "site", "visit", type = "abundance"),
               "non-negative integer counts")
  long$det <- c(2, 1, 0, 3, 1, NA)
  expect_identical(
    unname(tobs_data(long, "det", "site", "visit", type = "abundance")$y),
    matrix(c(2L, 0L, 1L, 1L, 3L, NA), 3L, 2L))
})

test_that("tobs_data() reads a factor response by its labels", {
  long <- data.frame(site = rep(1:3, each = 2), visit = rep(1:2, 3),
                     det = factor(c(0, 1, 1, 0, 1, NA)))
  expect_identical(unname(tobs_data(long, "det", "site", "visit")$y),
                   matrix(c(0L, 1L, 1L, 1L, 0L, NA), 3L, 2L))
  long$det <- factor(c("absent", "present", "present", "absent", "present", NA))
  expect_error(tobs_data(long, "det", "site", "visit"),
               "not a number \\('absent', 'present'\\)")
  expect_error(tobs_data(long, "det", "site", "visit", type = "abundance"),
               "not a number")
})

test_that("tobs_data() reads a character response as numbers or refuses it", {
  long <- data.frame(site = rep(1:3, each = 2), visit = rep(1:2, 3),
                     det = c("0", "1", "1", "0", "1", NA))
  expect_identical(unname(tobs_data(long, "det", "site", "visit")$y),
                   matrix(c(0L, 1L, 1L, 1L, 0L, NA), 3L, 2L))
  long$det <- c("no", "yes", "yes", "no", "1", NA)
  for (compact in c(FALSE, TRUE)) {
    expect_error(tobs_data(long, "det", "site", "visit", compact = compact),
                 "character vector.*not a number \\('no', 'yes'\\).*0/1")
  }
  expect_error(tobs_data(long, "det", "site", "visit", type = "abundance"),
               "not a number.*counts")
})

test_that("the occupancy binders refuse a detection history that is not 0 / 1", {
  sim <- simulate_occu(N = 20, J = 3, n.occ.covs = 1, n.det.covs = 0, seed = 1)
  fit_occu <- function(y) tobs(~ occ_cov1, data = sim$data, family = occu(),
                               detection = ~ 1, y = y, method = "laplace",
                               control = ctrl)
  expect_error(fit_occu(replace(sim$y, 1:5, 2L)), "0 / 1.*found 2")
  expect_error(fit_occu(replace(sim$y + 0, 4, 0.5)), "0 / 1.*found 0.5")

  expect_silent(.tobs_check_detection_values(c(0, 1, NA, -1)))
  expect_silent(.tobs_check_detection_values(c(TRUE, FALSE, NA)))
  expect_silent(.tobs_check_detection_values(list(matrix(0:1, 2), matrix(1L))))
  expect_error(.tobs_check_detection_values(list(matrix(0:1, 2), matrix(3L))),
               "found 3")
  expect_error(.tobs_check_detection_values(c("a", "b")), "found a, b")
  expect_silent(.tobs_check_detection_values(c("0", "1", NA)))
  expect_error(.tobs_check_detection_values(as.Date("2026-01-01")), "numeric")

  sd <- simulate_dyn_occu(N = 15, J = 2, n.seasons = 3, seed = 1)
  expect_error(
    tobs(~ 1, data = sd$data, family = dyn_occu(), detection = ~ 1,
         colonization = ~ 1, extinction = ~ 1, y = replace(sd$y, 2, 2L),
         method = "laplace", control = ctrl),
    "0 / 1.*found 2")

  si <- simulate_int_occu(N.total = 30, n.shared = 6, seed = 1)
  y_bad <- si$y
  y_bad[[2L]][1L, 1L] <- 4L
  expect_error(
    tobs(~ x, data = si$data, family = int_occu(), detection = ~ 1, y = y_bad,
         method = "laplace", control = ctrl),
    "0 / 1.*found 4")
})

test_that("a missing site-level covariate is named, with the rows it costs", {
  sim <- simulate_occu(N = 20, J = 3, n.occ.covs = 1, n.det.covs = 1, seed = 1)
  d <- sim$data
  d$occ_cov1[c(2, 7)] <- NA
  expect_error(
    tobs(~ occ_cov1, data = d, family = occu(), detection = ~ 1, y = sim$y,
         method = "laplace", control = ctrl),
    "occupancy formula: 2 of 20 rows.*'occ_cov1'")
  d <- sim$data
  d$det_cov1[3] <- NA
  expect_error(
    tobs(~ 1, data = d, family = occu(), detection = ~ det_cov1, y = sim$y,
         method = "laplace", control = ctrl),
    "detection formula: 1 of 20 rows.*'det_cov1'")

  sc <- simulate_count(N = 20, seed = 1)
  d <- sc$data
  d$x[5] <- NA
  expect_error(
    tobs(~ x, data = d, family = count(), y = sc$y, method = "laplace",
         control = ctrl),
    "1 of 20 rows.*'x'")

  d <- data.frame(x = c(1, NA, 3, 4))
  expect_error(
    .tobs_build_model(~ x, ~ 1, d, matrix(1L, 4, 2), abundance = TRUE),
    "abundance formula: 1 of 4 rows.*'x'")

  sm <- simulate_ms_occu(N = 20, J = 2, n.species = 3, seed = 1)
  d <- sm$data
  d$x[2] <- NA
  expect_error(
    tobs(~ x, data = d, family = ms_occu(), detection = ~ 1, y = sm$y,
         method = "laplace", control = ctrl),
    "occupancy formula: 1 of 20 rows.*'x'")
  expect_error(
    tobs(~ 1, data = d, family = ms_occu(), detection = ~ x, y = sm$y,
         method = "laplace", control = ctrl),
    "detection formula: 1 of 20 rows.*'x'")

  # A complete frame returns model.matrix() itself.
  d <- data.frame(x = c(1, 2, 3, 4), f = factor(c("a", "b", "a", "b")))
  expect_identical(.tobs_site_design(~ x + f, d, "occupancy"),
                   stats::model.matrix(~ x + f, d))
})

test_that("a cover arm needs its covariates only on the rows it is fitted to", {
  set.seed(1)
  d <- data.frame(x = stats::rnorm(120), e = stats::rnorm(120))
  y <- ifelse(stats::runif(120) < stats::plogis(d$x),
              stats::plogis(d$e + stats::rnorm(120)), 0)
  fit_cover <- function(d, y) {
    tobs(presence = ~ x, positive = ~ e, data = d,
         family = cover(response = "beta"), y = y, method = "laplace",
         control = ctrl)
  }
  complete <- fit_cover(d, y)

  bad <- d
  bad$x[c(3, 5)] <- NA
  expect_error(fit_cover(bad, y), "presence formula: 2 of 120 rows.*'x'")
  bad <- d
  bad$e[which(y > 0)[1L]] <- NA
  expect_error(fit_cover(bad, y), "positive formula: 1 of [0-9]+ rows.*'e'")

  # Missing where the plot is absent: the positive arm never reads the row, and
  # the fit is the complete one. simulate() can draw a cover at every row, so it
  # does need the value.
  absent <- d
  absent$e[y == 0] <- NA
  fit <- fit_cover(absent, y)
  expect_equal(coef(fit), coef(complete))
  expect_error(simulate(fit, nsim = 1), "positive formula: .*'e'")
  expect_length(simulate(complete, nsim = 1, seed = 1)[[1L]], 120L)

  # A row without a recorded response enters neither arm.
  bad <- d
  bad$x[4] <- NA
  expect_equal(coef(fit_cover(bad, replace(y, 4, NA))),
               coef(fit_cover(d, replace(y, 4, NA))))
})

test_that("within_between() gives a row with a missing group no group mean", {
  df <- data.frame(g = c("a", "a", NA, "b", "b"), x = c(1, 3, 10, 5, 7))
  out <- within_between(df, "g", "x")
  expect_identical(out$x_btw, c(2, 2, NA, 6, 6))
  expect_identical(out$x_wtn, c(-1, 1, NA, -1, 1))

  df2 <- data.frame(a = c(1, 1, NA, 2), b = c("u", "u", "u", "v"),
                    x = c(1, 3, 9, 4))
  out2 <- within_between(df2, c("a", "b"), "x")
  expect_identical(out2$x_btw, c(2, 2, NA, 4))
})

test_that("update() refuses an unnamed argument", {
  fake <- structure(list(tobs_call = list(formula = ~ x)), class = "tobs_fit")
  expect_error(update(fake, ~ 1), "must be named")
  expect_error(update(fake, formula = ~ 1, 5), "must be named")
  expect_identical(update(fake, formula = ~ 1, evaluate = FALSE),
                   as.call(list(quote(tobs), formula = ~ 1)))
})

test_that("tobs_data() refuses a row without a site or a visit", {
  df <- data.frame(site = c("a", "a", NA, NA), visit = c(1, 2, 1, 2),
                   det = c(0, 1, 0, 1))
  expect_error(tobs_data(df, "det", "site", "visit"),
               "2 rows of df have a missing value in the site column 'site'")
  expect_error(tobs_data(df, "det", "site", "visit", compact = TRUE),
               "site column 'site'")
  df <- data.frame(site = c("a", "a", "b"), visit = c(1, NA, 1),
                   det = c(0, 1, 0))
  expect_error(tobs_data(df, "det", "site", "visit"),
               "1 row of df has a missing value in the visit column 'visit'")
})

test_that("tobs_data() refuses a repeated site-visit pair in the dense layout", {
  df <- data.frame(site = c("a", "a", "b", "b", "b"),
                   visit = c(1, 2, 1, 2, 1),
                   det = c(0, 1, 0, 0, 1), effort = 1:5)
  expect_error(
    tobs_data(df, "det", "site", "visit", det.covs = "effort"),
    "1 row of df repeats a site-visit pair.*site b visit 1")
  # The compact layout stores one row per visit and keeps both.
  od <- tobs_data(df, "det", "site", "visit", det.covs = "effort",
                  compact = TRUE)
  expect_identical(od$y$values, c(0L, 1L, 0L, 1L, 0L))
  expect_identical(od$y$site, c(1L, 1L, 2L, 2L, 2L))
  expect_equal(od$det.covs$effort, c(1, 2, 3, 5, 4))
  # Distinct pairs are unaffected.
  expect_identical(
    unname(tobs_data(df[-5, ], "det", "site", "visit")$y),
    matrix(c(0L, 0L, 1L, 0L), 2, 2))
})

test_that("update() reads a dot as the recorded formula", {
  adj <- matrix(0L, 2, 2)
  rec <- structure(list(tobs_call = list(
    formula = ~ x + z, data = data.frame(x = 1, z = 1, w = 1),
    detection = ~ v + (1 | g), y = matrix(0L, 1, 1),
    control = list(verbose = FALSE), colonization = ~ a + b)),
    class = "tobs_fit")
  upd <- function(...) as.list(update(rec, ..., evaluate = FALSE))
  expect_equal(upd(formula = ~ . - x)$formula, ~ z, ignore_attr = TRUE)
  expect_equal(upd(formula = . ~ . - x)$formula, ~ z, ignore_attr = TRUE)
  expect_equal(upd(formula = ~ w)$formula, ~ w, ignore_attr = TRUE)
  expect_equal(upd(detection = ~ . + u)$detection, ~ v + (1 | g) + u,
               ignore_attr = TRUE)
  expect_equal(upd(detection = ~ . - (1 | g))$detection, ~ v,
               ignore_attr = TRUE)

  # A family's own process formula is an argument, not a control option.
  out <- upd(colonization = ~ . - b)
  expect_equal(out$colonization, ~ a, ignore_attr = TRUE)
  expect_identical(out$control, list(verbose = FALSE))
  # `occurrence` names the recorded state formula.
  out <- upd(occurrence = ~ . - z)
  expect_equal(out$formula, ~ x, ignore_attr = TRUE)
  expect_null(out$occurrence)

  # A structured term keeps its spelling, and a recorded dot is the data's
  # columns.
  expect_equal(
    .tobs_update_formula(~ x + spatial(~ 1 + w || cell, graph = adj), ~ . - x),
    ~ spatial(~ 1 + w || cell, graph = adj), ignore_attr = TRUE)
  expect_equal(
    .tobs_update_formula(~ ., ~ . - w, rec$tobs_call$data), ~ x + z,
    ignore_attr = TRUE)
  # The merged formula keeps the recorded formula's environment.
  expect_identical(environment(.tobs_update_formula(~ x, ~ . + z)),
                   environment())
})

test_that("a refit through update() drops the term it names", {
  sim <- simulate_occu(N = 40, J = 3, n.occ.covs = 2, n.det.covs = 1, seed = 1)
  fit <- tobs(~ occ_cov1 + occ_cov2, data = sim$data, family = occu(),
              detection = ~ det_cov1, y = sim$y, method = "laplace",
              control = ctrl)
  direct <- tobs(~ occ_cov2, data = sim$data, family = occu(),
                 detection = ~ det_cov1, y = sim$y, method = "laplace",
                 control = ctrl)
  expect_equal(coef(update(fit, formula = ~ . - occ_cov1)), coef(direct))
})
