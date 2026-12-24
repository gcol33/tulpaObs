# =============================================================================
# test-tobs-data-types.R - tobs_data() typed response reshape.
#
# Guards the backbone fix: the response matrix type and validation follow the
# `type` argument. Regression for the bug where a continuous cover response was
# coerced with as.integer(), silently truncating every value < 1 to zero.
# =============================================================================

make_long <- function(yvals) {
  # 3 sites x 2 visits, first-appearance site order deliberately non-sorted.
  data.frame(
    site  = c(3, 3, 1, 1, 2, 2),
    visit = c(1, 2, 1, 2, 1, 2),
    y     = yvals,
    xcov  = seq_along(yvals) + 0.5
  )
}

test_that("type = 'cover' preserves continuous values (no integer truncation)", {
  cov <- c(0.02, 0.63, 0.001, 0.5, 0.0, 0.31)
  # cover.floor = -Inf keeps every value verbatim (incl. the 0.0), so this guards
  # only the integer-truncation regression, not the absence-to-NA default.
  od <- tobs_data(make_long(cov), y = "y", site = "site", visit = "visit",
                  type = "cover", cover.floor = -Inf)
  expect_true(is.double(od$y))
  # row 1 = site 3 (first appearance), values land by site/visit match
  expect_equal(unname(od$y[1, 1]), 0.02)
  expect_equal(unname(od$y[1, 2]), 0.63)
  expect_equal(sort(as.vector(od$y)), sort(cov))
  expect_false(any(as.vector(od$y) == 0 & sort(cov)[1] > 0))  # nothing truncated
})

test_that("type = 'occurrence' builds an integer 0/1 matrix", {
  od <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y", site = "site",
                  visit = "visit", type = "occurrence")
  expect_true(is.integer(od$y))
  expect_setequal(stats::na.omit(as.vector(od$y)), c(0L, 1L))
})

test_that("type = 'abundance' keeps integer counts > 1", {
  od <- tobs_data(make_long(c(0, 3, 7, 1, 12, 0)), y = "y", site = "site",
                  visit = "visit", type = "abundance")
  expect_true(is.integer(od$y))
  expect_true(max(od$y, na.rm = TRUE) == 12L)
})

test_that("default type is occurrence (back-compatible)", {
  od_default <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y",
                          site = "site", visit = "visit")
  od_occ <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y", site = "site",
                      visit = "visit", type = "occurrence")
  expect_identical(od_default$y, od_occ$y)
})

test_that("type validation rejects out-of-domain responses", {
  expect_error(tobs_data(make_long(c(0, 2, 1, 0, 1, 0)), y = "y", site = "site",
                         visit = "visit", type = "occurrence"), "0/1")
  expect_error(tobs_data(make_long(c(0.1, 1.4, 0.2, 0, 0.3, 0)), y = "y",
                         site = "site", visit = "visit", type = "cover"),
               "\\[0, 1\\]")
  expect_error(tobs_data(make_long(c(0, -1, 2, 0, 1, 0)), y = "y", site = "site",
                         visit = "visit", type = "abundance"), "non-negative")
})

test_that("occurrence and cover reshapes align position-for-position", {
  # The occu_cover use case: detection (0/1) and cover (continuous) built from
  # the same long frame must share a layout so y_pos > 0 wherever detection==1.
  cov <- c(0.02, 0.0, 0.63, 0.0, 0.0, 0.31)
  occ <- as.integer(cov > 0)
  df  <- make_long(cov); df$occ <- occ
  od     <- tobs_data(df, y = "occ", site = "site", visit = "visit",
                      type = "occurrence")
  od_cov <- tobs_data(df, y = "y",   site = "site", visit = "visit",
                      type = "cover")
  detected <- od$y == 1 & !is.na(od$y)
  expect_true(all(od_cov$y[detected] > 0))
})

test_that("cover.floor sends non-positive cover to NA (absence), keeps positives", {
  cov <- c(0.02, 0.0, 0.63, 0.0, 0.0, 0.31)   # 3 zeros (absences), 3 positives
  df  <- make_long(cov)

  # Default cover.floor = 0: zeros become NA, never a fabricated zero in the arm.
  od <- suppressMessages(
    tobs_data(df, y = "y", site = "site", visit = "visit", type = "cover"))
  expect_equal(sum(od$y == 0, na.rm = TRUE), 0L)
  expect_equal(sum(od$y > 0, na.rm = TRUE), 3L)
  expect_setequal(stats::na.omit(as.vector(od$y)), c(0.02, 0.63, 0.31))

  # It reports what it did.
  expect_message(
    tobs_data(df, y = "y", site = "site", visit = "visit", type = "cover"),
    "3 cover values <= 0 treated as absent")

  # Opt out: -Inf keeps the zeros verbatim (and stays silent).
  od2 <- expect_silent(
    tobs_data(df, y = "y", site = "site", visit = "visit",
              type = "cover", cover.floor = -Inf))
  expect_equal(sum(od2$y == 0, na.rm = TRUE), 3L)
})

test_that("type = 'positive' keeps a positive real (no upper bound), floors 0", {
  # A positive-arm response (lognormal / gamma cover) can exceed 1; type = "cover"
  # would reject it, type = "positive" keeps it and applies the same floor policy.
  pos <- c(0.5, 2.4, 0.0, 7.1, 0.0, 1.3)

  od <- suppressMessages(
    tobs_data(make_long(pos), y = "y", site = "site", visit = "visit",
              type = "positive"))
  expect_true(is.double(od$y))
  expect_setequal(stats::na.omit(as.vector(od$y)), c(0.5, 2.4, 7.1, 1.3))  # > 1 kept
  expect_equal(sum(is.na(as.vector(od$y))), 2L)                            # zeros -> NA

  # cover.floor = -Inf keeps the zeros verbatim.
  od2 <- tobs_data(make_long(pos), y = "y", site = "site", visit = "visit",
                   type = "positive", cover.floor = -Inf)
  expect_equal(sum(as.vector(od2$y) == 0, na.rm = TRUE), 2L)

  # A negative is invalid (not an absence).
  expect_error(
    tobs_data(make_long(c(0.1, -0.2, 1.5, 0, 2, 0)), y = "y", site = "site",
              visit = "visit", type = "positive"), "non-negative")

  # The floor message names the positive arm.
  expect_message(
    tobs_data(make_long(pos), y = "y", site = "site", visit = "visit",
              type = "positive"), "2 positive values <= 0 treated as absent")
})

test_that("type = 'positive' compact carrier matches the dense build", {
  pos <- c(0.5, 2.4, 0.0, 7.1, 0.0, 1.3)
  dense <- suppressMessages(
    tobs_data(make_long(pos), y = "y", site = "site", visit = "visit",
              type = "positive"))
  ragged <- suppressMessages(
    tobs_data(make_long(pos), y = "y", site = "site", visit = "visit",
              type = "positive", compact = TRUE))
  expect_s3_class(ragged$y, "tobs_ragged")
  expect_setequal(stats::na.omit(as.vector(dense$y)),
                  stats::na.omit(ragged$y$values))
})

test_that("print.tobs_data() reports the dense layout (#276)", {
  od <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y",
                  site = "site", visit = "visit")
  expect_output(print(od), "tobs_data: 3 sites, 2 visits")
})

test_that("print.tobs_ragged() reports the compact layout (#276)", {
  od <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y",
                  site = "site", visit = "visit", compact = TRUE)
  expect_output(print(od$y),
                "tobs_ragged (occurrence): 3 sites, 6 valid visits (max 2 / site)",
                fixed = TRUE)
})

test_that("summary.tobs_data() / print.tobs_data_summary() report detection stats (#276)", {
  od <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y",
                  site = "site", visit = "visit")
  expect_output(print(summary(od)), "Occupancy data summary")
})

test_that("plot.tobs_data() draws the detection-history panels (#276)", {
  od <- tobs_data(make_long(c(1, 0, 1, 1, 0, 0)), y = "y",
                  site = "site", visit = "visit")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(od))
})

test_that("summary() and plot() read a compact tobs_data as its dense twin", {
  long <- data.frame(
    site  = c(3, 3, 1, 1, 2, 4, 4, 4),
    visit = c(1, 2, 1, 3, 2, 1, 2, 3),
    y     = c(1, 0, 1, 1, 0, 0, 0, 1))
  dense   <- tobs_data(long, y = "y", site = "site", visit = "visit")
  compact <- tobs_data(long, y = "y", site = "site", visit = "visit",
                       compact = TRUE)
  sd <- summary(dense)
  sc <- summary(compact)
  expect_s3_class(sc, "tobs_data_summary")
  expect_equal(unclass(sc), unclass(sd))

  expect_identical(sd$N, 4L)
  expect_identical(sd$J, 3L)
  expect_identical(sd$n_obs, 8L)
  expect_equal(sd$n_missing, 4)
  expect_equal(unname(sd$det_count), c(1, 2, 0, 1))
  expect_equal(unname(sd$n_visits), c(2, 2, 1, 3))
  expect_equal(sd$naive_psi, 0.75)
  expect_equal(sd$naive_p, 4 / 7)
  expect_equal(sd$det_per_visit, c(2 / 3, 0, 1))
  expect_output(print(sc), "Sites: 4 | Max visits: 3", fixed = TRUE)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(compact))
})

test_that("summary.tobs_data() counts a positive response as a detection", {
  long <- data.frame(site = rep(1:3, each = 2), visit = rep(1:2, times = 3),
                     n = c(3, 0, 0, 0, 1, 2))
  s <- summary(tobs_data(long, y = "n", site = "site", visit = "visit",
                         type = "abundance"))
  expect_equal(unname(s$det_count), c(1, 0, 2))
  expect_equal(s$naive_psi, 2 / 3)
  expect_equal(s$det_per_visit, c(2 / 3, 1 / 3))
})

test_that("summary() of a compact tobs_data counts a repeated pair once per cell", {
  long <- data.frame(site = c(1, 1, 1, 2), visit = c(1, 1, 2, 1),
                     y = c(0, 1, 0, 0))
  s <- summary(tobs_data(long, y = "y", site = "site", visit = "visit",
                         compact = TRUE))
  expect_identical(s$n_obs, 4L)
  expect_equal(s$n_missing, 1)
  expect_equal(unname(s$n_visits), c(3, 1))
  expect_equal(s$det_per_visit, c(1 / 3, 0))
})
