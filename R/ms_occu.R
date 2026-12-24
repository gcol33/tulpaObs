# =============================================================================
# ms_occu.R - community / multispecies single-season occupancy
#
# Per-species occupancy and detection coefficient RE with per-arm Gaussian
# community covariances (the spOccupancy msPGOcc model):
#
#   z_{s,i}        ~ Bernoulli(psi_{s,i})                      (latent presence)
#   y_{s,i,j}|z=1  ~ Bernoulli(p_{s,i})                        (detection)
#   logit psi_{s,i} = X_occ_i . (mu_occ + b_occ_s)
#   logit p_{s,i}   = X_det_i . (mu_p   + b_p_s)
#   b_occ_s ~ N(0, Sigma_occ), b_p_s ~ N(0, Sigma_p)          (community RE)
#
# The latent presence z marginalises out per species-site in closed form (the
# two-state mixture); the per-species coefficient deviations b_s = (b_occ_s,
# b_p_s) are the random effects, fit by the shared community Laplace-EM
# (.tobs_community_em in R/community_em.R). Occupancy and detection deviations
# are INDEPENDENT per arm, each with its own community covariance -- matching
# simulate_ms_occu() and spOccupancy::msPGOcc.
#
# Detection is site-level (one detection probability per species-site), as in
# simulate_ms_occu(). This is the single-source case of the integrated community
# marginal, so the per-species log-likelihood / gradient kernel is reused from
# R/ms_int_occu.R (single source of truth). Non-spatial Laplace only.
# =============================================================================


# ---------------------------------------------------------------------------
# Data binder
# ---------------------------------------------------------------------------

# Bind a community single-season occupancy model. `y` is a 3D array
# [n_sites x max_visits x n_species] or a named list of n_species matrices
# [n_sites x max_visits]. The occupancy design X_occ and detection design X_det
# are site-level. Detection is 0/1/NA.
.tobs_build_ms_occu <- function(occ_formula, det_formula, data, y, species,
                                structured_terms = list()) {
  to_array <- function(z) {
    if (is.list(z) && !is.array(z)) {
      n_sp <- length(z)
      arr <- array(NA_real_, dim = c(nrow(z[[1L]]), ncol(z[[1L]]), n_sp))
      for (s in seq_len(n_sp)) arr[, , s] <- as.matrix(z[[s]])
      attr(arr, "names_from") <- names(z)
      return(arr)
    }
    if (length(dim(z)) != 3L) {
      stop("y must be a 3D array [n_sites x max_visits x n_species] ",
           "or a list of matrices.", call. = FALSE)
    }
    z
  }
  y <- to_array(y)

  n_sites    <- dim(y)[1L]
  max_visits <- dim(y)[2L]
  n_species  <- dim(y)[3L]

  species_names <- if (is.character(species)) species
                   else if (!is.null(attr(y, "names_from"))) attr(y, "names_from")
                   else paste0("sp", seq_len(n_species))
  if (length(species_names) != n_species) {
    stop(sprintf("species has %d names but y has %d species",
                 length(species_names), n_species), call. = FALSE)
  }
  .tobs_check_site_count(n_sites, nrow(data), "sites")

  X_occ <- .tobs_site_design(occ_formula, data, "occupancy")
  X_det <- .tobs_site_design(det_formula, data, "detection")

  # Per-species integer detection / validity arrays.
  y_int <- array(0L,    dim = dim(y))
  valid <- array(FALSE, dim = dim(y))
  for (s in seq_len(n_species)) {
    ys <- matrix(as.integer(round(y[, , s])), n_sites, max_visits)
    vs <- !is.na(ys)
    if (any(ys[vs] != 0L & ys[vs] != 1L)) {
      stop(sprintf("species '%s': y must contain only 0, 1, or NA.",
                   species_names[s]), call. = FALSE)
    }
    ys[!vs] <- 0L
    y_int[, , s] <- ys
    valid[, , s] <- vs
  }

  # Per-species detection summaries (reuse the integrated single-source kernel).
  summaries <- lapply(seq_len(n_species), function(s) {
    .ms_int_occu_sp_summary(list(y_int[, , s]), list(valid[, , s]))
  })

  structure(list(
    model_type    = "ms_occu",
    y             = y_int,
    valid         = valid,
    n_sites       = n_sites,
    max_visits    = max_visits,
    n_species     = n_species,
    species_names = species_names,
    X_occ         = X_occ,
    X_det         = X_det,
    summaries     = summaries,
    structured_terms = structured_terms,
    formulas      = list(occ = occ_formula, det = det_formula),
    data          = data,
    process_info  = list(
      list(name = "psi", p = ncol(X_occ),
           coef_names = colnames(X_occ), link = "logit"),
      list(name = "p",   p = ncol(X_det),
           coef_names = colnames(X_det), link = "logit")
    )
  ), class = "tobs_model")
}


# ---------------------------------------------------------------------------
# Laplace-EM fitter (shared community engine)
# ---------------------------------------------------------------------------

# Fit the community single-season occupancy model via the shared community
# Laplace-EM engine. The RE arms (psi, p) live in `theta`; there are no shared
# globals. Returns a `tobs_fit` (via build_ms_occu_fit).
.tobs_fit_ms_occu <- function(model,
                              priors     = NULL,
                              max.iter   = 200L,
                              tol        = 1e-4,
                              sigma.beta = 5,
                              verbose    = TRUE,
                              ...) {
  dots       <- list(...)
  newton.max <- as.integer(dots[["newton.max"]] %||% 30L)

  pi_list <- model$process_info
  P_occ <- pi_list[[1L]]$p
  P_p   <- pi_list[[2L]]$p
  P     <- P_occ + P_p
  S     <- model$n_species

  occ_idx <- seq_len(P_occ)
  p_idx   <- P_occ + seq_len(P_p)
  arm_idx <- list(psi = occ_idx, p = p_idx)

  X_occ <- model$X_occ
  X_det <- model$X_det
  summaries <- model$summaries

  # Single detection source: wrap the per-site detection eta in a length-1 list
  # so the integrated-community kernel (R/ms_int_occu.R) applies directly.
  sp_ll <- function(s, theta, global) {
    eta_psi <- as.numeric(X_occ %*% theta[occ_idx])
    eta_p   <- as.numeric(X_det %*% theta[p_idx])
    .ms_int_occu_sp_ll(eta_psi, list(eta_p), summaries[[s]])
  }
  sp_grad <- function(s, theta, global) {
    eta_psi <- as.numeric(X_occ %*% theta[occ_idx])
    eta_p   <- as.numeric(X_det %*% theta[p_idx])
    .ms_int_occu_sp_grad(eta_psi, list(eta_p), summaries[[s]],
                         X_occ, list(X_det))
  }

  # ---- warm start ----
  clp <- function(q) min(max(q, 1e-3), 1 - 1e-3)
  any_det_prop <- mean(vapply(summaries, function(z) mean(z$any_det), numeric(1)))
  det_n <- sum(vapply(summaries, function(z) sum(z$n_det[, 1L]), numeric(1)))
  val_n <- sum(vapply(summaries, function(z) sum(z$n_valid[z$any_det, 1L]),
                      numeric(1)))
  rate  <- if (val_n > 0) det_n / val_n else 0.5
  mu <- numeric(P)
  mu[occ_idx][1L] <- stats::qlogis(clp(any_det_prop))
  mu[p_idx][1L]   <- stats::qlogis(clp(rate))

  # AGHQ variance-component debias is available on the shared engine
  # (R/community_em.R) but NOT defaulted on here, unlike ms_occu_cover():
  # tried and found actively HARMFUL for this family, not just unhelpful.
  # Measured (5-species fixture, N=40): with AGHQ on, seed 0's posterior SBC
  # min p_unif went from a passing baseline down to 4.6e-5 at n.sim=100, then
  # to 5.8e-10 (6/21 quantities below 1e-3) at n.sim=400 -- WORSE than the
  # pre-AGHQ baseline, and NOT explained by insufficient quadrature accuracy
  # (Sigma was already converged at n.quad=5 vs 9, same SBC result) or by the
  # Vf/Cinv consistency bug fixed the same day (fixing that left the failure
  # essentially unchanged). Root cause not identified. Do not flip this
  # default without a fresh diagnosis, not
  # another parameter guess.
  fit <- .tobs_community_em(
    S = S, P = P, arm_idx = arm_idx,
    sp_ll = sp_ll, sp_grad = sp_grad,
    init_mu = mu, init_global = numeric(0),
    penalize_global = FALSE, sigma_beta = sigma.beta, priors = priors,
    sigma_init = 0.3, max_iter = as.integer(max.iter), tol = as.numeric(tol),
    newton_max = newton.max, verbose = isTRUE(verbose)
  )

  build_ms_occu_fit(model, fit, arm_idx)
}


# ---------------------------------------------------------------------------
# Wrap the EM output into a tobs_fit
# ---------------------------------------------------------------------------

build_ms_occu_fit <- function(model, fit, arm_idx) {
  pi_list <- model$process_info

  beta_names <- c(
    paste0("psi_", pi_list[[1L]]$coef_names),
    paste0("p_",   pi_list[[2L]]$coef_names)
  )
  par_names <- beta_names

  B <- do.call(rbind, fit$b_list)              # S x P
  arm_block <- function(arm) {
    idx  <- arm_idx[[arm]]
    blup <- B[, idx, drop = FALSE]
    coef <- sweep(blup, 2L, fit$mu[idx], "+")
    rownames(blup) <- rownames(coef) <- model$species_names
    list(blup = blup, coef = coef)
  }
  occ_b <- arm_block("psi"); p_b <- arm_block("p")
  colnames(occ_b$blup) <- colnames(occ_b$coef) <- pi_list[[1L]]$coef_names
  colnames(p_b$blup)   <- colnames(p_b$coef)   <- pi_list[[2L]]$coef_names

  Sigma_occ <- fit$Sigma$psi; Sigma_p <- fit$Sigma$p
  dimnames(Sigma_occ) <- list(pi_list[[1L]]$coef_names, pi_list[[1L]]$coef_names)
  dimnames(Sigma_p)   <- list(pi_list[[2L]]$coef_names, pi_list[[2L]]$coef_names)

  ms_community <- list(
    Sigma_psi = Sigma_occ, Sigma_p = Sigma_p,
    sd_psi = sqrt(pmax(diag(Sigma_occ), 0)),
    sd_p   = sqrt(pmax(diag(Sigma_p),   0)),
    coef_psi = occ_b$coef, coef_p = p_b$coef,
    blup_psi = occ_b$blup, blup_p = p_b$blup,
    # Per-species posterior covariance Cov(b_s|y) (Louis 1982, from the
    # community EM's own Newton solve, conditional on the converged
    # community mean) -- what a per-species-coefficient consumer (SBC's
    # "rank a fixed species set" design, a calibrated per-species CI) needs
    # beyond the point BLUP. Bf =
    # the mu-b_s cross-Hessian block from the same Newton solve: mu and b_s
    # are NOT independent in the posterior, and Bf is what lets a consumer
    # draw them jointly instead.
    Cinv = fit$Cinv, Bf = fit$Bf,
    blup_idx = list(blup_psi = arm_idx$psi, blup_p = arm_idx$p),
    # The community-MEAN estimates (coef / vcov / confint) are unbiased. The
    # community VARIANCE components (Sigma_psi/Sigma_p and their sd_*) carry
    # Laplace small-cluster attenuation at small per-species n. When
    # `debias_method == "aghq"` they (and Cinv) have been debiased by
    # adaptive Gauss-Hermite quadrature of the exact per-species RE
    # posterior; otherwise they remain the attenuated EM lower bound.
    var_attenuation = if (identical(fit$debias_method, "aghq")) list(
      affects = character(0),
      means_affected = FALSE,
      source = "laplace_small_cluster",
      debias = "aghq",
      note = paste0(
        "Community variance components (and Cinv) debiased by adaptive ",
        "Gauss-Hermite quadrature of the exact per-species RE posterior; ",
        "community means are unaffected.")
    ) else list(
      affects = c("Sigma_psi", "Sigma_p", "sd_psi", "sd_p", "Cinv"),
      means_affected = FALSE,
      source = "laplace_small_cluster",
      debias = "none",
      note = paste0(
        "Community variance components (and Cinv) carry the Laplace ",
        "small-cluster attenuation lower bound. AGHQ debiasing is not ",
        "applied for this family: measured to make posterior calibration ",
        "worse here (not just unhelpful), so .tobs_fit_ms_occu() never ",
        "requests it -- control$re.aghq / control$re.aghq.maxdim have no ",
        "effect on this fit.")
    )
  )

  .tobs_cem_finalize_fit(
    means = fit$mu, V = fit$Vf, par_names = par_names,
    model = model, process_info = pi_list, N = sum(model$valid),
    log_prob_val = fit$logML, converged = fit$converged, n_iter = fit$n_iter,
    grid_mixture = fit$grid_mixture,
    extra = list(ms_community = ms_community)
  )
}


# ---------------------------------------------------------------------------
# S3 helpers (routed from methods.R by model_type == "ms_occu")
# ---------------------------------------------------------------------------

# Per-species BLUP deviations, long form: one row per (species, arm, term).
.tobs_ranef_ms_occu <- function(object) {
  .tobs_ranef_ms_long(object$ms_community,
                      c(psi = "blup_psi", p = "blup_p"))
}

# Per-species posterior-mean linear predictors: site-level occupancy psi and
# detection p [n_sites x n_species], and the per-species occupancy posterior z
# = P(z = 1 | y) [n_sites x n_species].
.tobs_fitted_ms_occu <- function(object) {
  model <- object$model
  cm    <- object$ms_community
  eta_psi <- model$X_occ %*% t(cm$coef_psi)
  # Shared areal field: the per-site occupancy eta contribution. The block
  # coordinate path records it directly -- a varying-coefficient field
  # contributes sum_k W[i,k] F[u(i),k], not the intercept field alone -- while
  # the in-tree C++ plain-field path carries the one-node-per-site field itself.
  field_off <- model$occu_field_offset %||% object$spatial_field
  if (!is.null(field_off)) {
    eta_psi <- sweep(eta_psi, 1L, as.numeric(field_off), "+")
  }
  # Latent factors enter as a per-(site, species) occupancy offset.
  if (!is.null(model$occu_factor_offset)) {
    eta_psi <- eta_psi + model$occu_factor_offset
  }
  psi <- stats::plogis(eta_psi)
  p   <- stats::plogis(model$X_det %*% t(cm$coef_p))

  z <- matrix(0, model$n_sites, model$n_species)
  for (s in seq_len(model$n_species)) {
    summ <- model$summaries[[s]]
    nv <- summ$n_valid[, 1L]; ad <- summ$any_det
    prod1mp <- (1 - p[, s])^nv
    num <- psi[, s] * prod1mp
    z[, s] <- ifelse(ad, 1, num / (num + (1 - psi[, s])))
  }
  dimnames(psi) <- dimnames(p) <- dimnames(z) <-
    list(NULL, model$species_names)
  list(psi = psi, p = p, z = z)
}

# The ms_occu() generator, `cpp_simulate_ms_occu()`: per species the site
# occupancy states, then the detections site by site at the visits `model$valid`
# marks. theta = list(psi, p): the [n_sites x n_species] occupancy and
# detection probabilities.
.tobs_gen_ms_occu <- function(model, theta) {
  a <- cpp_simulate_ms_occu(theta$psi, theta$p, as.integer(model$valid),
                            model$n_sites, model$max_visits, model$n_species)
  dimnames(a) <- list(NULL, NULL, model$species_names)
  a
}

# simulate() for ms_occu(): the per-species fitted psi / p (community means,
# deterministic) handed to the family generator once per replicate.
.tobs_simulate_ms_occu <- function(object, nsim = 1) {
  model <- object$model
  cm    <- object$ms_community
  sp <- seq_len(model$n_species)
  theta <- list(
    psi = vapply(sp, function(s) stats::plogis(as.numeric(model$X_occ %*% cm$coef_psi[s, ])),
                 numeric(model$n_sites)),
    p   = vapply(sp, function(s) stats::plogis(as.numeric(model$X_det %*% cm$coef_p[s, ])),
                 numeric(model$n_sites)))
  .tobs_gen_replicates(model, nsim, function(i) theta, .tobs_gen_ms_occu)
}


# ---------------------------------------------------------------------------
# Species richness
# ---------------------------------------------------------------------------

# Per-site expected species richness sum_s psi_{s,i} under the fitted per-species
# occupancy coefficients, with a posterior credible interval propagated from the
# community-mean coefficient draws (per-species deviations held at their BLUPs).
# Shared by ms_occu / ms_int_occu (occupancy design + blup_psi) and ms_dyn_occu
# (first-season psi1 design + blup_psi1); psi is always process 1.
.tobs_richness_community <- function(object) {
  model <- object$model
  cm    <- object$ms_community
  draws <- object$draws
  mt    <- model$model_type
  X_occ <- switch(mt, ms_occu = model$X_occ, ms_int_occu = model$X_psi,
                  ms_dyn_occu = model$X_psi1)
  blup  <- if (identical(mt, "ms_dyn_occu")) cm$blup_psi1 else cm$blup_psi
  P_occ <- model$process_info[[1L]]$p
  n_sites   <- model$n_sites
  n_species <- model$n_species
  n_draws   <- nrow(draws)

  # Per-draw community-mean occupancy coefficient; add each species' BLUP
  # deviation to get the per-species occupancy linear predictor.
  beta_occ_draws <- draws[, seq_len(P_occ), drop = FALSE]
  richness <- matrix(0, n_draws, n_sites)
  for (d in seq_len(n_draws)) {
    mu_occ <- beta_occ_draws[d, ]
    psi_si <- vapply(seq_len(n_species), function(s) {
      stats::plogis(as.numeric(X_occ %*% (mu_occ + blup[s, ])))
    }, numeric(n_sites))                              # n_sites x n_species
    richness[d, ] <- rowSums(psi_si)
  }

  data.frame(
    site  = seq_len(n_sites),
    mean  = colMeans(richness),
    sd    = apply(richness, 2, stats::sd),
    q2.5  = apply(richness, 2, stats::quantile, 0.025),
    q97.5 = apply(richness, 2, stats::quantile, 0.975)
  )
}


# ---------------------------------------------------------------------------
# Family constructor
# ---------------------------------------------------------------------------

#' Multispecies (community) single-season occupancy family
#'
#' Per-species occupancy and detection with Gaussian community hyperpriors on the
#' per-species coefficients of each arm (the spOccupancy `msPGOcc` model). The
#' occupancy and detection per-species deviations are independent, each with its
#' own community covariance, fit by a community Laplace-EM.
#'
#' @section Engines:
#' * `method = "laplace"` -- the shared community Laplace-EM, the default;
#'   `latent()` factors alone (lfMsPGOcc) run here through the block-coordinate
#'   driver.
#' * `method = "nuts"` -- the non-spatial community sampler over the closed-form
#'   per-(species, site) two-state marginal, sampling the community means,
#'   per-species deviations and both per-arm community covariances jointly,
#'   warm-started at the Laplace-EM mode; an areal term errors with a pointer to
#'   `"nested_laplace"`.
#' * `method = "pg_gibbs"` -- the hierarchical Polya-Gamma Gibbs sampler
#'   (spOccupancy `msPGOcc`), giving a calibrated community-variance posterior;
#'   non-spatial.
#' * `method = "nested_laplace"` -- a shared areal field (`icar()` / `bym2()` /
#'   `car_proper()`) on the occupancy arm: a plain intercept field runs the
#'   in-tree C++ community-spatial nested Laplace-EM, a varying-coefficient bar
#'   (svcMsPGOcc) or `latent()` factors beside the field (sfMsPGOcc) run the
#'   block-coordinate fitter; the field is required on this route.
#'
#' @return A `tobs_family` object.
#' @seealso [occu()], [ms_dyn_occu()], [ms_int_occu()]
#' @examples
#' \donttest{
#' sim <- simulate_ms_occu(N = 80, J = 4, n.species = 8, seed = 1)
#' fit <- tobs(~ x, data = sim$data, family = ms_occu(), detection = ~ 1,
#'             y = sim$y, species = paste0("sp", seq_len(8)), method = "laplace")
#' summary(fit)
#' }
#' @export
ms_occu <- function() {
  obs_family(
    name           = "ms_occu",
    class.long     = "multispecies occupancy",
    latent         = "bernoulli",
    observation    = "binomial_detection",
    replicates     = "required",
    default.engine = "laplace",
    status         = "working",
    # latent() factors and the SVC / shared field routes are fit by the
    # block-coordinate driver
    control.groups = c("block_coordinate", "block_coordinate_factor",
                       "nuts_grad_threads")
  )
}
