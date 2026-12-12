# Readers of a joint fit's outer grid name an axis by its block (`b<k>.<axis>`).

test_that("the SLA field of a BYM2 joint fit mixes both components", {
  fit <- list(
    arm_layout = list(phi_start = 1L, theta_start = 4L, n_x = 7L),
    theta_grid = cbind(b1.sigma = c(0.5, 1), b1.rho = c(0.2, 0.7)))
  attr(fit, "scale_factor") <- 1.3
  x <- c(9, 1, -2, 0.5, 0.3, 0.4, -1)
  for (k in 1:2) {
    rho <- fit$theta_grid[k, "b1.rho"]
    expect_equal(tulpaObs:::.joint_field_unit_z(x, k, fit),
                 unname(sqrt(rho) * 1.3 * x[2:4] + sqrt(1 - rho) * x[5:7]),
                 tolerance = 1e-8)
  }
  fit$theta_grid <- fit$theta_grid[, "b1.sigma", drop = FALSE]
  expect_error(tulpaObs:::.joint_field_unit_z(x, 1L, fit), "mixing-weight")
})

test_that("an uncopied field's SD is bounded by the span of its precision axis", {
  tau  <- c(0.5, 2, 8)
  warm <- list(joint_fit = list(
    theta_grid = cbind(b1.tau = tau, phi_pos = c(0.1, 0.2, 0.4)),
    axis_support = list(b1.tau = c(0.25, 16))))
  b <- tulpaObs:::.occu_cover_nuts_hyper_bounds(warm, "icar")
  expect_equal(as.numeric(b$sigma), c(0.25, 2))
  expect_equal(attr(b$sigma, "nodes"), 1 / sqrt(c(8, 0.5)))
  expect_null(b$alpha)
})

test_that("a state average leaves out the cells the engine pruned", {
  occ <- list(fitted_eta = rbind(c(1, 2), c(NA, NA), c(3, 6)),
              weights = c(0.25, 0, 0.75))
  expect_equal(tulpaObs:::.nested_eta_marginal(occ, 2L), c(2.5, 5))
})
