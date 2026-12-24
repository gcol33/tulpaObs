# ---------------------------------------------------------------------------
# Pointwise log-likelihood (for WAIC / PSIS-LOO / tobs_stack)
# ---------------------------------------------------------------------------

# Pointwise log-likelihood [n_draws x N] for a cover hurdle fit. The hurdle is
# fully observed (nothing to marginalize): per site, an occurrence Bernoulli
# plus, when y > 0, the positive-part density. Per-arm betas are sampled from
# the Gaussian-Laplace posterior in the optimizer's (scaled) parameterization
# and paired with the stored scaled designs, so eta matches the fitted model
# without needing the raw data frame. Dispersion (sigma_pos / phi_pos) is held
# at its fitted value; SLA skew is not applied to the LOO marginals.
#
# Only the separate-Laplace path (method = "laplace" / "laplace_sla") carries
# the per-arm mode + Hessian this needs; the nested-joint path errors.
# Shared hurdle log-likelihood kernel: given per-draw linear predictors
# `eta_occ` [S x N] (occurrence) and `eta_pos` [S x N_pos] (positive part),
# dispersion `disp` (scalar or length-S), and the response encoding, accumulate
# the [S x N] pointwise hurdle log-likelihood -- log(1 - p) at absent sites,
# log(p) + positive-part log-density at occupied sites. The single source of
# truth for both the separate-Laplace and nested-joint cover paths and for the
# posterior-mean plug-in (S = 1).
.tobs_cover_hurdle_ll <- function(eta_occ, eta_pos, disp, occur, y_pos, idx_pos,
                                  positive, bounds = NULL) {
  S <- nrow(eta_occ); N <- ncol(eta_occ)
  sd_disp <- if (length(disp) == 1L) rep(disp, S) else disp
  log_p   <- .tobs_log_p(eta_occ)
  log_1mp <- .tobs_log_1mp(eta_occ)

  ll <- matrix(0, S, N)
  absent <- occur == 0L
  if (any(absent)) ll[, absent] <- log_1mp[, absent, drop = FALSE]

  pos_col <- match(seq_len(N), idx_pos)   # eta_pos column per site (NA if absent)
  for (i in which(occur == 1L)) {
    j <- pos_col[i]
    if (positive == "lognormal") {
      # y_pos = log(y); density of natural-scale y is the Gaussian on log(y)
      # times the Jacobian 1/y, i.e. dnorm(log y, eta, sigma, log) - log(y).
      dens <- stats::dnorm(y_pos[j], mean = eta_pos[, j], sd = sd_disp,
                           log = TRUE) - y_pos[j]
    } else if (positive == "gaussian") {
      # Identity-Gaussian arm: y_pos is the raw response, so the density is the
      # plain Gaussian with no change-of-variable Jacobian.
      dens <- stats::dnorm(y_pos[j], mean = eta_pos[, j], sd = sd_disp,
                           log = TRUE)
    } else if (positive == "lognormal_trunc") {
      # Upper-truncated lognormal: the lognormal density divided by the retained
      # mass Phi((u - eta)/sigma), u the log-cover ceiling (log(1) = 0). Adds
      # -log Phi((u - eta)/sigma) to the lognormal log-density above.
      u <- bounds$trunc_upper[j]
      dens <- stats::dnorm(y_pos[j], mean = eta_pos[, j], sd = sd_disp,
                           log = TRUE) - y_pos[j] -
              stats::pnorm((u - eta_pos[, j]) / sd_disp, log.p = TRUE)
    } else if (positive == "ordinal") {
      # Interval-censored Gaussian: the observed class is a probability MASS,
      # P(latent log-cover in (lower, upper]) = Phi((upper - eta)/sigma) -
      # Phi((lower - eta)/sigma), with +/-Inf the open outer classes (pnorm
      # handles them). A genuine PMF over classes -- no change-of-variable
      # Jacobian, so the score is measure-invariant and comparable across arms.
      zl <- (bounds$lower[j] - eta_pos[, j]) / sd_disp
      zu <- (bounds$upper[j] - eta_pos[, j]) / sd_disp
      dens <- log(pmax(stats::pnorm(zu) - stats::pnorm(zl), 1e-300))
    } else {
      # mu is held inside [1e-15, 1 - 1e-15], the floor the engine's beta fit
      # applies before evaluating the density.
      mu   <- pmin(pmax(stats::plogis(eta_pos[, j]), 1e-15), 1 - 1e-15)
      dens <- stats::dbeta(y_pos[j], mu * sd_disp, (1 - mu) * sd_disp,
                           log = TRUE)
    }
    ll[, i] <- log_p[, i] + dens
  }
  ll
}

# The per-plot positive-arm bounds, or NULL for beta / lognormal -- the
# pointwise-loglik and PIT consumers pass this to .tobs_cover_hurdle_ll. Ordinal
# carries the interval (lower, upper]; lognormal_trunc carries the truncation
# ceiling on the log-cover scale.
.tobs_cover_bounds <- function(object) {
  positive <- object$positive %||% "lognormal"
  enc <- object$encoding
  if (identical(positive, "ordinal")) {
    return(list(lower = enc$pos_data$lower, upper = enc$pos_data$upper))
  }
  if (identical(positive, "lognormal_trunc")) {
    return(list(trunc_upper = enc$pos_data$trunc_upper))
  }
  NULL
}

# Impose a cover fit's simplified-Laplace marginals on one arm's block of
# coefficient draws. `B` is [S x p] in the SCALED parameterization the arms were
# optimized in (`encode_cover_hurdle()` autoscales each arm's design), which is
# where `.sla_compute_cover_hurdle[_joint]()` differences the log-likelihood and
# so the only coordinates its gamma names a marginal of; `ref` carries that
# block's scaled-space mean and SD. Every draw source the cover routes have --
# the per-arm Gaussian-Laplace resample and the joint grid bundle -- is in those
# same coordinates, so one helper serves both and each keeps whatever covariance
# its own source carried (the full per-arm V, or the joint grid mixture plus the
# shared field). Returns `B` untouched whenever the fit carries no usable
# correction, so `method = "laplace"` and a declined `laplace_sla` read exactly
# what they read before.
.tobs_cover_sla_block <- function(B, gamma, ref) {
  if (is.null(B) || is.null(gamma) || is.null(ref)) return(B)
  m <- ref$mean
  s <- ref$sd
  p <- ncol(B)
  if (length(gamma) != p || length(m) != p || length(s) != p) return(B)
  if (!all(is.finite(m)) || !all(is.finite(s))) return(B)
  .sla_replace_draws(B, m, s, gamma)
}

# Both arms of one draw bundle. `object$sla_ref` is present only on a fit whose
# simplified-Laplace gamma was accepted, so this is the single gate.
.tobs_cover_sla_arms <- function(object, B_occ, B_pos) {
  ref <- object$sla_ref
  if (is.null(ref)) return(list(occ = B_occ, pos = B_pos))
  list(occ = .tobs_cover_sla_block(B_occ, object$skew_occ, ref$occ),
       pos = .tobs_cover_sla_block(B_pos, object$skew_pos, ref$pos))
}

# Per-draw cover linear predictors [S x N] / [S x N_pos]. Separate-Laplace path:
# sample each arm's Gaussian-Laplace posterior at its scaled design. Nested-joint
# path: sample the grid-integrated joint and project the shared field at each
# observation's spatial unit (`spi_full` / `spi_pos`); the dispersion is then the
# per-draw grid value. Returns list(eta_occ, eta_pos, disp).
.tobs_cover_eta_draws <- function(object, n.draws = 1000L,
                                  rows = c("scored", "all")) {
  rows     <- match.arg(rows)
  all_rows <- identical(rows, "all")
  enc      <- object$encoding
  positive <- object$positive %||% "lognormal"
  X_pos    <- if (all_rows) .tobs_cover_pos_design_all(object) else enc$pos_data$X
  if (!is.null(.tobs_joint_fit(object))) {
    bundle  <- .tobs_joint_draws(object, n = n.draws)
    # Reshape the arm coefficient blocks to the simplified-Laplace marginals
    # before any predictor is assembled; the field blocks are untouched, so the
    # coefficient-field dependence the grid mixture carries is preserved.
    sla_b   <- .tobs_cover_sla_arms(object, bundle$b$occ, bundle$b$pos)
    bundle$b$occ <- sla_b$occ
    bundle$b$pos <- sla_b$pos
    if (isTRUE(object$armspecific)) {
      # Arm-specific separate latents store no node map / weight on the bundle
      # block; the pointwise-loglik consumer runs over the fit's observations, so
      # it rebuilds the per-arm per-observation node map and covariate-weight
      # lookup from `armspec_blocks` and hands them to .tobs_joint_arm_eta
      # exactly as the shared-field path passes spi_* / wfun.
      u_occ  <- .tobs_armspec_obs_units(object, 1L, nrow(enc$occ_data$X))
      u_pos  <- .tobs_armspec_obs_units(object, 2L, nrow(X_pos), all_rows)
      wf_occ <- .tobs_armspec_obs_wfun(object, 1L)
      wf_pos <- .tobs_armspec_obs_wfun(object, 2L, all_rows)
      eta_occ <- t(.tobs_joint_arm_eta(bundle, enc$occ_data$X, "occ", u_occ, wf_occ))
      eta_pos <- t(.tobs_joint_arm_eta(bundle, X_pos, "pos", u_pos, wf_pos))
      return(list(eta_occ = eta_occ, eta_pos = eta_pos, disp = bundle$disp))
    }
    spi_full <- object$spi_full
    spi_pos  <- object$spi_pos
    if (is.null(spi_full) || is.null(spi_pos)) {
      stop("Pointwise log-likelihood for the nested-joint cover() fit needs the ",
           "per-observation spatial-unit index (`spi_full` / `spi_pos`); refit ",
           "with the current tulpaObs so they are stored on the fit.",
           call. = FALSE)
    }
    # A coupled trend field carries a per-observation weight; resolve it per arm
    # via wfun (the engine's svc_weight replayed at predict time). NULL when the
    # fit has no trend field, in which case .tobs_joint_arm_eta never calls it.
    w_occ_fun <- if (!is.null(object$trend_w_occ))
                   function(col) as.numeric(object$trend_w_occ) else NULL
    w_pos <- if (all_rows) object$trend_w_occ else object$trend_w_pos
    w_pos_fun <- if (!is.null(w_pos)) function(col) as.numeric(w_pos) else NULL
    eta_occ <- t(.tobs_joint_arm_eta(bundle, enc$occ_data$X, "occ", spi_full,
                                     wfun = w_occ_fun))
    eta_pos <- t(.tobs_joint_arm_eta(bundle, X_pos, "pos",
                                     if (all_rows) spi_full else spi_pos,
                                     wfun = w_pos_fun))
    return(list(eta_occ = eta_occ, eta_pos = eta_pos, disp = bundle$disp))
  }
  if (!is.null(object$nuts) && is.matrix(object$draws)) {
    # NUTS path: project the exact posterior coefficient draws through the
    # natural-scale presence / positive designs. The dispersion is the per-draw
    # exp(log_disp) trailing column, so the score marginalizes the calibrated
    # NUTS posterior (the point of the sampler) rather than the Laplace mode.
    draws  <- object$draws
    draws <- .tobs_subset_draws(draws, n.draws)
    p_pres <- ncol(enc$occ_data$X); p_pos <- ncol(X_pos)
    B_occ <- draws[, seq_len(p_pres), drop = FALSE]
    B_pos <- draws[, p_pres + seq_len(p_pos), drop = FALSE]
    disp  <- exp(draws[, ncol(draws)])
    return(list(eta_occ = B_occ %*% t(enc$occ_data$X),
                eta_pos = B_pos %*% t(X_pos), disp = disp))
  }
  if (is.null(enc) || is.null(object$occ$mode) || is.null(object$occ$H_beta) ||
      is.null(object$pos$mode) || is.null(object$pos$H_beta)) {
    stop("Pointwise log-likelihood for cover() is implemented for the ",
         "separate-Laplace path (method = 'laplace' / 'laplace_sla') and the ",
         "nested-joint shared-field path (method = 'nested_laplace'); this fit ",
         "carries neither a per-arm mode + Hessian nor a joint object.",
         call. = FALSE)
  }
  X_occ <- enc$occ_data$X
  p_occ <- ncol(X_occ); p_pos <- ncol(X_pos)
  mode_occ   <- object$occ$mode[seq_len(p_occ)]
  mode_pos   <- object$pos$mode[seq_len(p_pos)]
  pos_vscale <- if (positive %in% c("lognormal", "gaussian"))
                  (object$sigma_pos %||% 1)^2 else 1
  V_occ <- tryCatch(.tobs_spd_inv(object$occ$H_beta), error = function(e) NULL)
  V_pos <- tryCatch(pos_vscale * .tobs_spd_inv(object$pos$H_beta), error = function(e) NULL)
  S <- as.integer(n.draws)
  B_occ <- .rmvn(S, mode_occ, V_occ)   # [S x p_occ]
  B_pos <- .rmvn(S, mode_pos, V_pos)   # [S x p_pos]
  colnames(B_occ) <- colnames(X_occ)
  colnames(B_pos) <- colnames(X_pos)
  sla_b <- .tobs_cover_sla_arms(object, B_occ, B_pos)
  B_occ <- sla_b$occ
  B_pos <- sla_b$pos
  disp  <- if (positive %in% c("lognormal", "gaussian")) object$sigma_pos
           else object$phi_pos
  list(eta_occ = B_occ %*% t(X_occ), eta_pos = B_pos %*% t(X_pos), disp = disp)
}

# The positive arm's design at every observation row, on the scale the arm was
# fit on (its autoscale is taken from the positive rows).
.tobs_cover_pos_design_all <- function(object) {
  enc <- object$encoding
  X <- .tobs_site_design(
    enc$fe_pos, enc$data, "simulate(): positive",
    rows = "rows of `data`, each of which draws a cover,")
  X <- .apply_scale_to_X(X, enc$scale_pos)
  if (ncol(X) != ncol(enc$pos_data$X)) {
    stop("simulate(): the positive-arm design over every plot has ", ncol(X),
         " columns but the fitted arm has ", ncol(enc$pos_data$X), " (a factor ",
         "level absent from the positive plots).", call. = FALSE)
  }
  X
}

# One positive-part draw per element of `eta`, from the cover arm's family:
# `disp` is the residual SD on the Gaussian-scale arms (log cover for lognormal
# / lognormal_trunc / ordinal, raw cover for gaussian) and the precision on the
# beta arms. lognormal_trunc draws the log cover below its ceiling log(1) = 0 by
# inverting the truncated CDF; an ordinal draw is a cover value, which the fit
# censors to its class band exactly as it censors an observed one. beta_oi puts
# `pi_one` of its mass at the ceiling, cover = 1.
.tobs_draw_positive_cover <- function(eta, disp, positive, pi_one = 0) {
  n <- length(eta)
  switch(positive,
    beta = ,
    beta_oi = {
      mu <- stats::plogis(eta)
      v  <- pmin(pmax(stats::rbeta(n, mu * disp, (1 - mu) * disp), 1e-6), 1 - 1e-6)
      if (identical(positive, "beta_oi")) v[stats::runif(n) < pi_one] <- 1
      v
    },
    gaussian = stats::rnorm(n, eta, disp),
    lognormal_trunc = {
      u <- stats::runif(n) * stats::pnorm(0, eta, disp)
      exp(pmin(stats::qnorm(u, eta, disp), 0))
    },
    exp(stats::rnorm(n, eta, disp)))
}

# The cover() generator: presence from the occurrence probability at every
# unit, and a cover value from the positive arm, drawn at every unit and kept
# where present. The bounded-cover arms keep the [0, 1] cover-fraction
# contract the family's response obeys, so a draw above full cover is full
# cover. Each arm's predictor is `X %*% b + off`, the design part dropped when
# the layout carries no design (`off` is then the whole realised predictor).
# The response is laid out as `y`: 0 where absent, NA on a unit `model$keep`
# drops. theta = list(b_occ, b_pos, off_occ, off_pos, disp).
.tobs_gen_cover <- function(model, theta) {
  arm <- function(X, b, off) {
    if (is.null(X)) return(off)
    eta <- as.vector(X %*% b)
    if (is.null(off)) eta else eta + off
  }
  eta_occ <- arm(model$X_occ, theta$b_occ, theta$off_occ)
  eta_pos <- arm(model$X_pos, theta$b_pos, theta$off_pos)
  positive <- model$positive %||% "lognormal"
  present <- stats::rbinom(length(eta_occ), 1L, stats::plogis(eta_occ))
  draw <- .tobs_draw_positive_cover(eta_pos, theta$disp, positive,
                                    model$pi_one %||% 0)
  if (!identical(positive, "gaussian")) draw <- pmin(draw, 1)
  v <- ifelse(present == 1L, draw, 0)
  keep <- model$keep %||% rep(TRUE, length(v))
  out <- rep(NA_real_, length(keep))
  out[keep] <- v
  structure(out, latent = present)
}

# simulate() for cover(): per replicate one posterior draw of both arms' linear
# predictors at every plot, then the family generator.
.tobs_simulate_cover <- function(object, nsim) {
  enc <- object$encoding
  e <- .tobs_cover_eta_draws(object, nsim, rows = "all")
  S <- nrow(e$eta_occ)
  idx <- if (S == nsim) seq_len(nsim) else sample.int(S, nsim, replace = TRUE)
  disp <- if (length(e$disp) == 1L) rep(e$disp, S) else e$disp
  model <- list(positive = object$positive %||% "lognormal",
                pi_one = object$pi_one %||% 0,
                keep = enc$obs_keep %||% rep(TRUE, ncol(e$eta_occ)))
  .tobs_gen_replicates(model, nsim, function(i) {
    s <- idx[i]
    list(off_occ = e$eta_occ[s, ], off_pos = e$eta_pos[s, ], disp = disp[s])
  }, .tobs_gen_cover)
}

# Pointwise log-likelihood [n_draws x N] for a cover hurdle fit (separate-Laplace
# or nested-joint shared-field), assembled from the per-draw linear predictors
# through the shared hurdle kernel.
.tobs_ploglik_cover <- function(object, n.draws = 1000L, n.threads = 1L) {
  enc <- object$encoding
  e   <- .tobs_cover_eta_draws(object, n.draws)
  .cover_hurdle_ploglik_core(e$eta_occ, e$eta_pos, e$disp, enc$occ_data$y,
                             enc$pos_data$y, enc$idx_pos,
                             object$positive %||% "lognormal",
                             bounds = .tobs_cover_bounds(object),
                             n_threads = n.threads)
}

# Parallel C++ pointwise log-likelihood for the cover() hurdle, over draws
# (cpp_cover_hurdle_ploglik). Mirrors .tobs_cover_hurdle_ll (the R oracle, kept
# for the posterior-mean plug-in and the tests); every positive family routes
# through the one kernel. The absent/present split and the five family densities
# match the R kernel, so the two agree to libm rounding.
.cover_hurdle_ploglik_core <- function(eta_occ, eta_pos, disp, occur, y_pos,
                                       idx_pos, positive, bounds = NULL,
                                       n_threads = 1L) {
  S <- nrow(eta_occ); N <- ncol(eta_occ)
  disp_full <- if (length(disp) == 1L) rep(as.numeric(disp), S) else as.numeric(disp)
  pos_col <- match(seq_len(N), idx_pos)
  pos_col[is.na(pos_col)] <- 0L
  code <- switch(positive,
                 lognormal = 0L, lognormal_trunc = 1L, ordinal = 2L, beta = 3L,
                 gaussian = 4L,
                 stop("cover pointwise loglik: unknown positive family '",
                      positive, "'.", call. = FALSE))
  num <- function(x) if (is.null(x)) numeric(0) else as.numeric(x)
  cpp_cover_hurdle_ploglik(
    eta_occ, eta_pos, disp_full, as.integer(occur), as.numeric(y_pos),
    as.integer(pos_col), code,
    num(bounds$lower), num(bounds$upper), num(bounds$trunc_upper),
    max(1L, as.integer(n_threads)))
}

# Pointwise log-likelihood at the posterior mean of the parameters (length N):
# the hurdle kernel evaluated at the mean linear predictors and mean dispersion.
.tobs_cover_loglik_at_mean <- function(object, n.draws = 1000L) {
  enc <- object$encoding
  e   <- .tobs_cover_eta_draws(object, n.draws)
  mean_eta_occ <- matrix(colMeans(e$eta_occ), nrow = 1L)
  mean_eta_pos <- matrix(colMeans(e$eta_pos), nrow = 1L)
  as.numeric(.tobs_cover_hurdle_ll(
    mean_eta_occ, mean_eta_pos, mean(e$disp), enc$occ_data$y,
    enc$pos_data$y, enc$idx_pos, object$positive %||% "lognormal",
    bounds = .tobs_cover_bounds(object)
  ))
}


# ---------------------------------------------------------------------------
# Posterior predictive check + PIT for the cover hurdle
# ---------------------------------------------------------------------------

# Randomized PIT for a cover() hurdle fit (length N). The predictive CDF mixes a
# point mass 1 - p at the structural zero with p * F_pos on the positive part
# (lognormal / beta CDF at the fitted per-draw predictor), projecting the shared
# field per observation for the nested-joint fit. Absent sites use the left /
# right limits [0, 1 - p] around the zero mass; occupied sites are continuous
# (F = 1 - p + p F_pos), so the engine's randomized PIT is degenerate there.
.tobs_pit_cover <- function(object, n.samples = 250) {
  enc      <- object$encoding
  positive <- object$positive %||% "lognormal"
  bounds   <- .tobs_cover_bounds(object)
  e <- .tobs_cover_eta_draws(object, n.draws = n.samples)
  S <- nrow(e$eta_occ); N <- ncol(e$eta_occ)
  sd_disp <- if (length(e$disp) == 1L) rep(e$disp, S) else e$disp
  pos_col <- match(seq_len(N), enc$idx_pos); pos_col[is.na(pos_col)] <- 0L
  code <- switch(positive, lognormal = 0L, lognormal_trunc = 1L, ordinal = 2L,
                 beta = 3L, gaussian = 4L,
                 stop("cover PIT: unknown positive family '", positive, "'.",
                      call. = FALSE))
  num <- function(x) if (is.null(x)) numeric(0) else as.numeric(x)
  # The per-observation predictive-CDF limits are deterministic; the loop over
  # occupied plots runs in cpp_cover_pit_cdf.
  lim <- cpp_cover_pit_cdf(e$eta_occ, e$eta_pos, as.integer(enc$occ_data$y),
                           as.numeric(enc$pos_data$y), as.integer(pos_col),
                           sd_disp, code, num(bounds$lower), num(bounds$upper),
                           num(bounds$trunc_upper))
  tulpa::tulpa_pit(lim$cdf_upper, cdf_lower = lim$cdf_lower)
}

# Posterior predictive check for a cover() hurdle fit. Per draw, occurrence
# replicates from Bernoulli(p) and cover replicates from the fitted positive
# part; the discrepancy is a Freeman-Tukey (or chi-squared) sum on the
# occurrence arm (all N sites, against p) plus the positive arm (occupied
# subset, against the positive-part mean), returning a Bayesian p-value.
.tobs_ppc_cover <- function(object,
                            fit.stat = c("freeman-tukey", "chi-squared"),
                            n.samples = 500) {
  fit.stat <- match.arg(fit.stat)
  enc      <- object$encoding
  positive <- object$positive %||% "lognormal"
  if (identical(positive, "gaussian")) {
    stop("ppc() is not defined for cover(response = \"gaussian\"): the ",
         "Freeman-Tukey and chi-squared discrepancies assume a non-negative ",
         "response, but the identity-Gaussian arm is unbounded. Use waic() ",
         "/ loo() for model comparison.", call. = FALSE)
  }
  e <- .tobs_cover_eta_draws(object, n.draws = n.samples)
  S <- nrow(e$eta_occ)
  y_pos <- enc$pos_data$y
  sd_disp <- if (length(e$disp) == 1L) rep(e$disp, S) else e$disp
  # Ordinal / lognormal store per-plot log-cover; exp() recovers natural scale.
  y_pos_nat <- if (positive %in% c("lognormal", "lognormal_trunc", "ordinal"))
                 exp(y_pos) else y_pos
  trunc_u <- if (positive == "lognormal_trunc") enc$pos_data$trunc_upper else numeric(0)
  code <- switch(positive, lognormal = 0L, lognormal_trunc = 1L, ordinal = 2L,
                 beta = 3L, gaussian = 4L,
                 stop("cover PPC: unknown positive family '", positive, "'.",
                      call. = FALSE))
  # The occurrence + cover replicates draw from R's RNG stream in the C++ kernel
  # in a fixed order, so under a fixed seed the discrepancy is reproducible.
  r <- cpp_cover_ppc(e$eta_occ, e$eta_pos, as.integer(enc$occ_data$y),
                     as.numeric(y_pos_nat), sd_disp, as.numeric(trunc_u), code,
                     identical(fit.stat, "freeman-tukey"))
  list(fit.y = r$fit.y, fit.y.rep = r$fit.y.rep,
       bayesian.p = mean(r$fit.y.rep > r$fit.y))
}


# ---------------------------------------------------------------------------
# Predict
# ---------------------------------------------------------------------------

#' Predict cover from a cover_fit
#'
#' Occurrence probability is always `p = plogis(X * beta_occ)`. The
#' conditional positive cover `mu` depends on the positive-part family:
#'
#' * `positive = "lognormal"`: `mu = exp(eta_pos + sigma_pos^2 / 2)`
#'   (lognormal back-transform on log-cover).
#' * `positive = "beta"`: `mu = plogis(eta_pos)` (mean of the beta on
#'   the natural cover scale with logit link).
#'
#' Expected cover is `E[y] = p * mu` under both positive parts.
#'
#' The separate-Laplace fit (`method = "laplace"`) returns a fixed-effects-only
#' numeric vector. The nested-Laplace shared-field fit
#' (`method = "nested_laplace"`) instead projects the shared occupancy-cover
#' field and returns a `tobs_prediction` of posterior draws -- the same tidy /
#' `change` contract as [predict.tobs_fit()] for `occu_cover()`: pass
#' `type = "change"` with `times = c(t1, t2)` and `time.col` for a per-cell
#' delta map. Each prediction unit is a row of `newdata` (or a `cell` column
#' indexing the field cells), and every quantity is marginalized per draw over
#' the grid-integrated joint posterior.
#'
#' @param object A `cover_fit`.
#' @param newdata A data frame of covariates matching the original formula. For
#'   the nested-Laplace fit, one row per spatial unit (or a `cell` column).
#' @param type Separate-Laplace fit: one of `"expected"`, `"occupancy"`,
#'   `"conditional"`. Nested-Laplace fit: `"occurrence"`, `"cover_cond"`,
#'   `"cover_exp"`, or `"change"`; the separate-Laplace names `"expected"`,
#'   `"occupancy"` and `"conditional"` map to `"cover_exp"`, `"occurrence"` and
#'   `"cover_cond"`.
#' @param include.RE Ignored for the separate-Laplace fit (no spatial
#'   projection); the nested-Laplace fit always projects the shared field.
#' @param times,time.col,level,nsim,draws Nested-Laplace fit only: `times =
#'   c(t1, t2)` and `time.col` drive the `"change"` map; `level` is the credible
#'   level, `nsim` the draw count (or `"auto"` for a trajectory, as in
#'   [predict.tobs_fit()]), `draws` whether to attach the draw matrices.
#' @param mc.tol,nsim.max,mc.floor Nested-Laplace fit, trajectory only: the
#'   Monte Carlo precision target, the draw cap and the SD floor the error is
#'   measured against, as in [predict.tobs_fit()].
#' @param weights Nested-Laplace fit only: pool several `newdata` rows into one
#'   prediction per `cell`, as in [predict.tobs_fit()]. A numeric vector (one
#'   weight per row) or the name of a `newdata` column.
#' @param aggregate Nested-Laplace fit, `type = "trajectory"` only: `TRUE`
#'   averages each quantity over the prediction units per posterior draw and
#'   returns one row per time, as in [predict.tobs_fit()].
#' @param ... Unused.
#' @return Separate-Laplace fit: a numeric vector. Nested-Laplace fit: a
#'   `tobs_prediction`.
#' @examples
#' \donttest{
#' fit <- tobs(cover ~ moisture, data = meadow_cover,
#'             family = cover(response = "beta"))
#' nd <- data.frame(moisture = c(-1, 0, 1))
#' predict(fit, newdata = nd, type = "occupancy")
#' predict(fit, newdata = nd, type = "conditional")
#' predict(fit, newdata = nd, type = "expected")
#' }
#' @export
predict.cover_fit <- function(object, newdata = NULL,
                                     type = NULL, include.RE = FALSE,
                                     times = NULL, time.col = NULL,
                                     level = 0.95, nsim = 1000L, draws = TRUE,
                                     weights = NULL, aggregate = FALSE,
                                     mc.tol = 0.05, nsim.max = 10000L,
                                     mc.floor = 0.001, ...) {
  # Nested-Laplace shared-field fit: route through the unified joint predict
  # substrate. Map the fixed-effects type names onto the joint vocabulary, so
  # both spellings reach the same predictor.
  if (!is.null(.tobs_joint_fit(object))) {
    if (is.null(type)) type <- "occurrence"
    type <- switch(type,
                   expected    = "cover_exp",
                   occupancy   = "occurrence",
                   conditional = "cover_cond",
                   type)
    return(.tobs_predict_joint(object, newdata = newdata, type = type,
                               times = times, level = level, nsim = nsim,
                               draws = draws, time_col = time.col,
                               weights = weights, aggregate = aggregate,
                               mc.tol = mc.tol, nsim.max = nsim.max,
                               mc.floor = mc.floor))
  }
  if (!is.null(weights)) {
    stop("predict(weights = ) needs the nested-Laplace cover() fit ",
         "(method = \"nested_laplace\").", call. = FALSE)
  }

  if (is.null(type)) type <- "expected"
  type <- match.arg(type, c("expected", "occupancy", "conditional"))
  if (missing(newdata) || is.null(newdata)) {
    stop("`newdata` is required.", call. = FALSE)
  }
  if (isTRUE(include.RE) && !is.null(object$encoding$spatial_spec)) {
    message("predict.cover_fit(): spatial RE projection at new ",
            "locations is not implemented for the separate-Laplace fit; ",
            "returning fixed-effects-only predictions.")
  }

  X <- stats::model.matrix(object$encoding$formula, newdata)
  if (ncol(X) != length(object$beta_occ)) {
    stop("Design-matrix column count (", ncol(X), ") does not match the ",
         "fitted model (", length(object$beta_occ), "). Check `newdata`.",
         call. = FALSE)
  }

  eta_occ <- as.numeric(X %*% object$beta_occ)
  eta_pos <- as.numeric(X %*% object$beta_pos)
  p  <- stats::plogis(eta_occ)
  positive <- object$positive %||% "lognormal"
  mu <- if (positive %in% c("beta", "beta_oi")) {
    stats::plogis(eta_pos)
  } else if (identical(positive, "gaussian")) {
    # Identity-Gaussian arm: mu = eta on the response scale.
    eta_pos
  } else {
    exp(eta_pos + object$sigma_pos^2 / 2)
  }
  # One-inflated Beta: conditional cover mixes the ceiling mass (cover = 1) with
  # the interior Beta mean, E[cover | y > 0] = pi + (1 - pi) * mu.
  pi1  <- if (identical(positive, "beta_oi")) (object$pi_one %||% 0) else 0
  cond <- pi1 + (1 - pi1) * mu

  switch(
    type,
    expected    = p * cond,
    occupancy   = p,
    conditional = cond
  )
}


# ---------------------------------------------------------------------------
# Print / summary
# ---------------------------------------------------------------------------

#' @export
print.cover_fit <- function(x, ...) {
  positive <- x$positive %||% "lognormal"
  cat(sprintf("<cover_fit (%s positive part)>\n", positive))
  cat(sprintf("  N total      : %d\n", x$n_total))
  cat(sprintf("  N positive   : %d (%.1f%%)\n",
              x$n_positive, 100 * x$n_positive / x$n_total))
  if (positive %in% c("lognormal", "lognormal_trunc", "ordinal", "gaussian")) {
    cat(sprintf("  sigma_pos    : %.4f\n", x$sigma_pos))
  } else {
    cat(sprintf("  phi_pos      : %.4f\n", x$phi_pos))
  }
  if (identical(positive, "beta_oi") && !is.null(x$pi_one) && is.finite(x$pi_one)) {
    cat(sprintf("  pi_one       : %.4f (SE %.4f; %d of %d positive plots at cover = 1)\n",
                x$pi_one, x$pi_one_sd %||% NA_real_, x$n_ceiling %||% NA_integer_,
                x$n_positive %||% NA_integer_))
  }
  cat(sprintf("  converged    : %s\n",
              if (converged(x)) "yes" else "no"))
  if (!is.null(x$sla_status) && !identical(x$sla_status, "off")) {
    cat(sprintf("  marginals    : %s\n", x$sla_status))
  }
  cat("\nPresence (binomial logit):\n")
  print(.coef_table(x$beta_occ, x$se_occ))
  cat("\n", .cover_pos_header(positive), "\n", sep = "")
  print(.coef_table(x$beta_pos, x$se_pos))
  invisible(x)
}

# Header naming the positive-arm density and the support it is fit on, so a new
# `positive` family is labelled once. The unmatched default is the lognormal arm (Gaussian on log y).
.cover_pos_header <- function(positive) {
  switch(positive,
    beta     = "Positive (beta, logit link, on y > 0):",
    beta_oi  = "Positive interior (one-inflated beta, logit link, on 0 < y < 1):",
    ordinal  = "Positive (ordinal interval-censored Gaussian on log y > 0):",
    gaussian = "Positive (identity-Gaussian on y != 0):",
    "Positive (Gaussian on log y > 0):")
}


