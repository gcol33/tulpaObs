# =============================================================================
# abun.R — N-mixture abundance family (Royle 2004)
#
# Latent abundance N_i ~ Poisson(lambda_i), counts y_ij | N_i ~ Binomial(N_i,
# p_ij). The marginal likelihood integrates N out exactly (closed-form sum to
# K_max), so there is no EM: the package-internal `nmix_laplace()` family fits
# the marginal directly with analytical gradients and observed Fisher curvature.
# This file owns the family interface — data binding, the thin call into the
# (spatial) N-mixture Laplace fitter, and the `tobs_fit` wrapper.
#
#   .tobs_build_abun()   data binder -> model_type = "nmix"
#   .tobs_fit_nmix()     dispatch to the package's (spatial) N-mixture Laplace
#   build_nmix_fit()     wrap a nmix_fit into a tobs_fit
# =============================================================================


# ---------------------------------------------------------------------------
# Data binder
# ---------------------------------------------------------------------------

# Bind an N-mixture model. The abundance predictor is site-level
# (X_lambda, n_sites rows); the detection predictor is long-form (one row per
# observed visit), so site-level detection covariates are replicated across a
# site's visits and visit-level covariates (X_det_visit, site-major) are
# stacked on. Missing visits (NA in `y`) drop out of the long form, which is
# exactly the ragged-visit handling tulpa's marginal-sum likelihood expects.
.tobs_build_abun <- function(abund_formula, det_formula, data, y,
                             det_visit_formula = NULL, det_visit_data = NULL) {
  if (!is.matrix(y)) {
    stop("y must be a matrix (n_sites x max_visits) of integer counts.",
         call. = FALSE)
  }
  .tobs_check_site_count(nrow(y), nrow(data), "rows")
  y_int <- matrix(as.integer(round(y)), nrow(y), ncol(y))
  if (any(y_int < 0L, na.rm = TRUE)) {
    stop("y must contain nonnegative integer counts (or NA for unobserved ",
         "visits).", call. = FALSE)
  }
  .tobs_build_count_model("nmix", abund_formula, det_formula, data, y_int,
                          det_visit_formula, det_visit_data, arm = "detection")
}

# Site-major long form of a count matrix (site slowest, visit fastest) with its
# NA cells dropped, and the per-row detection design: the site design repeated
# over a site's visits, the visit design (site-major, n_sites x max_visits
# rows) stacked on.
.tobs_count_longform <- function(y_int, X_det_site, X_det_visit = NULL) {
  n_sites <- nrow(y_int); n_vis <- ncol(y_int)
  valid_t   <- as.vector(t(!is.na(y_int)))
  site_idx  <- rep(seq_len(n_sites), each = n_vis)[valid_t]
  visit_idx <- rep(seq_len(n_vis), times = n_sites)[valid_t]
  X_p <- X_det_site[site_idx, , drop = FALSE]
  if (!is.null(X_det_visit)) {
    X_p <- cbind(X_p, X_det_visit[(site_idx - 1L) * n_vis + visit_idx, , drop = FALSE])
  }
  list(y_long = as.integer(as.vector(t(y_int))[valid_t]),
       site_idx = as.integer(site_idx), visit_idx = as.integer(visit_idx), X_p = X_p)
}

# The single-species count model a binder returns (abun's "nmix", removal's
# "removal"): the abundance design, the long form and its detection design, and
# the structured terms stripped off the formulas (picked up by
# .tobs_structures_from_model() as for occupancy). `y_int` is the validated
# integer count matrix; `arm` names the visit axis in the visit-design errors.
# X_processes carries (X_lambda, X_p) so the per-process autoscaler and unscaler
# in occu_fit.R operate on both arms (a linear reparameterization of the design
# columns, whatever the link).
.tobs_build_count_model <- function(model_type, abund_formula, det_formula, data,
                                    y_int, det_visit_formula, det_visit_data,
                                    arm, extra = list()) {
  n_sites    <- nrow(y_int)
  max_visits <- ncol(y_int)
  bind       <- .tobs_bind_formulas(list(lambda = abund_formula, p = det_formula),
                                    data)
  X_lambda   <- .tobs_site_design(bind$fe$lambda, data, "abundance")
  X_det_site <- .tobs_site_design(bind$fe$p, data, arm)
  X_det_visit <- .tobs_build_visit_X(det_visit_formula, det_visit_data,
                                     n_sites, max_visits, arm = arm,
                                     surveyed = as.vector(t(!is.na(y_int))))
  lf <- .tobs_count_longform(y_int, X_det_site, X_det_visit)
  if (length(lf$y_long) == 0L) {
    stop("y contains no observed visits (all NA).", call. = FALSE)
  }
  det_coef_names <- c(colnames(X_det_site), colnames(X_det_visit))
  structure(c(list(
    model_type = model_type,
    y          = y_int,
    y_long     = lf$y_long,
    site_idx   = lf$site_idx,
    visit_idx  = lf$visit_idx,
    X_processes = list(X_lambda, lf$X_p),
    formulas   = list(lambda = bind$fe$lambda, det = bind$fe$p),
    structured_terms = bind$terms,
    data       = data,
    n_sites    = n_sites,
    max_visits = max_visits),
    extra,
    list(
    process_info = list(
      list(name = "lambda", p = ncol(X_lambda), coef_names = colnames(X_lambda),
           link = "log"),
      list(name = "p",      p = ncol(lf$X_p), coef_names = det_coef_names,
           link = "logit")
    ),
    mean_count = mean(lf$y_long),
    max_count  = max(lf$y_long))
  ), class = "tobs_model")
}


# ---------------------------------------------------------------------------
# Fitter: dispatch to tulpa's marginal N-mixture Laplace engine
# ---------------------------------------------------------------------------

# Route hook of the nmix row in .TOBS_COUNT_ROUTES. The N-mixture NUTS targets
# sample the coefficients (and an areal field) only; a temporal term is not
# wired on the sampler (#51).
.tobs_abun_route <- function(model, structs, method) {
  if (identical(method, "nuts") && !is.null(structs$temporal)) {
    stop("method = \"nuts\" for abun() does not yet support temporal terms ",
         "(#51); use method = \"laplace\".", call. = FALSE)
  }
  NULL
}

# Called from `.tobs_fit_model()` for `model$model_type == "nmix"`, after the
# per-process design autoscaling. `model` here is the autoscaled model;
# unscaling back to the natural coefficient scale happens in the caller.
.tobs_fit_nmix <- function(model, method = c("laplace", "nested_laplace"),
                           spatial = NULL, temporal = NULL, re = NULL,
                           priors = NULL, mixture = "poisson",
                           K_max = NULL, max_iter = 100L, tol = 1e-6,
                           n_quad = 9L, lkj_eta = 1.5, sigma_beta = 10,
                           verbose = TRUE) {
  method <- match.arg(method)

  # Zero-inflated N-mixture (ZIP / ZINB): a structural-zero mixture over the
  # Royle marginal, fit by a pure-R additive layer. Scope: the non-spatial
  # laplace path with an intercept-only structural-zero probability; a spatial
  # field / RE / NUTS on the ZI path are follow-ups (error rather than silently
  # dropping the requested structure).
  if (mixture %in% c("zip", "zinb")) {
    if (!identical(method, "laplace")) {
      stop(sprintf(paste0("abun(mixture = \"%s\") supports method = \"laplace\" ",
                          "only; got \"%s\"."), mixture, method), call. = FALSE)
    }
    if (!is.null(spatial) || !is.null(temporal) || !is.null(re)) {
      stop("Zero-inflated N-mixture (zip / zinb) does not yet compose with a ",
           "spatial / temporal / random-effect term; use mixture = \"poisson\" ",
           "/ \"negbin\" for those, or drop the structured term.", call. = FALSE)
    }
    return(.tobs_fit_nmix_zip(model, mixture = mixture, K_max = K_max,
                              verbose = verbose))
  }

  # tulpaObs vocabulary ("poisson" / "negbin") -> tulpa's mixing-distribution
  # code ("P" / "NB"). The NB marginal sum and its analytic dispersion score
  # live in tulpa's N-mixture kernel; both the non-spatial and the areal
  # nested-Laplace paths accept it.
  mix_code <- switch(mixture,
                     poisson = "P", negbin = "NB",
                     stop(sprintf("Unknown mixture '%s' (use \"poisson\" or \"negbin\").",
                                  mixture), call. = FALSE))

  # Capability gates. tulpa's N-mixture engine carries fixed effects plus an
  # optional areal spatial offset and (since) site-level random effects on
  # one arm; temporal is the open upstream extension. Error with a pointer
  # rather than silently dropping the requested structure.
  if (!is.null(temporal)) {
    stop("A temporal term on N-mixture abundance is not yet supported. ",
         "For temporal (open-population) count dynamics use dyn_abun() ",
         "(Dail-Madsen open N-mixture).", call. = FALSE)
  }
  if (!is.null(re) && !is.null(spatial)) {
    stop("Random effects together with an areal spatial term on N-mixture ",
         "abundance are not yet supported. Use one or the other.",
         call. = FALSE)
  }
  if (!is.null(re) && !is.null(model$X_det_visit)) {
    stop("Random effects with visit-level detection covariates ",
         "(det_visit_formula) are not yet supported; the site-level make_site ",
         "path assumes a per-site detection design. Either drop the random ",
         "effect or move the detection covariates to the site level.",
         call. = FALSE)
  }
  if (!is.null(priors) && !isFALSE(priors)) {
    message(".tobs_fit_nmix(): fixed-effect priors are not applied on the ",
            "N-mixture path; tulpa's marginal Laplace fit is unpenalised.")
  }

  X_lambda <- model$X_processes[[1]]
  X_p      <- model$X_processes[[2]]
  y_long   <- model$y_long
  site_idx <- model$site_idx

  # Random-effect path: warm-start the betas with the no-RE Laplace fit, then
  # refine on the exact-marginal AGHQ likelihood with a variance-component
  # update. n_quad = 1 is the joint Laplace (the small-cluster sigma
  # attenuation regime); n_quad > 1 debiases it.
  if (!is.null(re)) {
    return(.tobs_fit_nmix_re(model, re = re,
                             mixture = mix_code, K_max = K_max,
                             max_iter = max_iter, tol = tol,
                             n_quad = n_quad, lkj_eta = lkj_eta,
                             theta_prior_sd = sigma_beta,
                             verbose = verbose))
  }

  if (is.null(spatial)) {
    raw <- nmix_laplace(
      y         = y_long,
      site_idx  = site_idx,
      X_lambda  = X_lambda,
      X_p       = X_p,
      mixture   = mix_code,
      K_max     = K_max,
      max_iter  = as.integer(max_iter),
      tol       = as.numeric(tol),
      verbose   = isTRUE(verbose)
    )
    return(build_nmix_fit(raw, model, spatial = NULL))
  }

  # Areal spatial offset on the abundance arm via tulpa's nested-Laplace
  # N-mixture fitters (icar / bym2 / car_proper).
  raw <- .tobs_fit_nmix_spatial(model, spatial, X_lambda, X_p, y_long, site_idx,
                                mixture = mix_code, K_max = K_max,
                                max_iter = max_iter, tol = tol,
                                verbose = verbose)
  fit <- build_nmix_fit(raw, model, spatial = spatial)
  # The field is part of log lambda, so its per-site contribution is recorded for
  # the post-fit readers (the areal field is one node per site; an spde field
  # reaches the sites through the mesh projector A). Without it fitted() /
  # residuals() / predict() and WAIC / LOO / DIC / CPO score log lambda = X beta.
  # A detection-formula term never reaches here (rejected above), so the arm
  # label the areal-BFGS route reports is the abundance arm here by construction.
  fit$spatial_field_arm <- "abundance"
  .tobs_set_field_eta_offset(fit, 1L,
                             .tobs_spatial_field_offset(fit, spatial, model))
}


# ---------------------------------------------------------------------------
# Random-effect path: warm-start + AGHQ refinement
# ---------------------------------------------------------------------------

# No-RE Laplace warm start for the N-mixture AGHQ path (the shape
# .tobs_fit_count_re's warm_fun expects: (model, mixture, K_max, max_iter, tol)).
.tobs_nmix_re_warm <- function(model, mixture, K_max, max_iter, tol) {
  nmix_laplace(y = model$y_long, site_idx = model$site_idx,
               X_lambda = model$X_processes[[1]], X_p = model$X_processes[[2]],
               mixture = mixture, K_max = K_max,
               max_iter = as.integer(max_iter), tol = as.numeric(tol),
               verbose = FALSE)
}

# Fit an N-mixture with grouped random effects: the shared count-model RE path
# (warm-start + diagonal Sigma seed + AGHQ variance-component refinement) with
# the N-mixture warm start and AGHQ helper. The warm start matters here -- the
# AGHQ objective wraps n_groups inner Newton mode-finds at every theta candidate,
# so a far start costs extra outer iterations on betas the no-RE fit locates
# cheaply.
.tobs_fit_nmix_re <- function(model, re, mixture = "P", K_max = NULL,
                              max_iter = 100L, tol = 1e-6, verbose = TRUE,
                              n_quad = 1L, lkj_eta = 1.5,
                              theta_prior_sd = 100) {
  .tobs_fit_count_re(model, re,
                     warm_fun = .tobs_nmix_re_warm,
                     aghq_fun = .tobs_nmix_re_aghq,
                     family_label = "N-mixture",
                     mixture = mixture, K_max = K_max,
                     max_iter = max_iter, tol = tol, verbose = verbose,
                     n_quad = n_quad, lkj_eta = lkj_eta,
                     theta_prior_sd = theta_prior_sd)
}


# Areal spatial N-mixture: one spatial unit per site (identity map). Routes to
# the tulpa fitter matching the spatial term type.
.tobs_fit_nmix_spatial <- function(model, spatial, X_lambda, X_p, y_long,
                                   site_idx, mixture = "P", K_max, max_iter,
                                   tol, verbose) {
  .tobs_reject_weighted_spatial(spatial, "N-mixture abundance spatial")
  .tobs_reject_det_arm_spatial(spatial, "abun()", "abundance",
                               "a spatially-varying detection logit",
                               "is not wired for abun() on either method.")
  # Continuous Matern field: the SPDE FEM precision Q(range, sigma) and the
  # mesh projection A are threaded through the same outer-grid integrator the
  # areal path uses, with (range, sigma) as the grid axes.
  if (identical(spatial$type, "spde")) {
    return(nmix_laplace_spde(
      y = y_long, site_idx = site_idx, X_lambda = X_lambda, X_p = X_p,
      spatial = spatial, mixture = mixture, K_max = K_max,
      max_iter = max_iter, tol = tol, verbose = verbose))
  }
  if (identical(spatial$type, "gp") || identical(spatial$type, "multiscale_gp")) {
    stop(sprintf(paste0(
      "N-mixture abundance supports the continuous field via spde(); the dense ",
      "GP term '%s' is not wired. Use spde() for a mesh-based continuous Matern ",
      "field, or icar() / bym2() / car_proper() for an areal field."),
      spatial$type), call. = FALSE)
  }
  if (!spatial$type %in% c("icar", "bym2", "car_proper")) {
    stop(sprintf(paste0(
      "N-mixture abundance supports the areal spatial terms icar() / bym2() / ",
      "car_proper() and the continuous mesh field spde() under method = ",
      "\"nested_laplace\"; got '%s'. (car() is the improper non-intrinsic CAR; ",
      "use icar() for the intrinsic field.)"),
      spatial$type), call. = FALSE)
  }
  n_sites <- model$n_sites
  if (spatial$n_units != n_sites) {
    stop(sprintf(paste0("spatial term has %d units but the model has %d sites; one ",
                        "spatial unit per site is required for N-mixture."),
                 spatial$n_units, n_sites), call. = FALSE)
  }
  csr <- .tobs_spatial_csr(spatial)
  common <- list(
    y = y_long, site_idx = site_idx, map_site_to_unit = seq_len(n_sites),
    X_lambda = X_lambda, X_p = X_p,
    adj_row_ptr = csr$row_ptr, adj_col_idx = csr$col_idx,
    n_neighbors = csr$n_neighbors, n_spatial = spatial$n_units,
    mixture = mixture,
    K_max = K_max, max_iter = as.integer(max_iter), tol = as.numeric(tol),
    verbose = isTRUE(verbose)
  )
  switch(
    spatial$type,
    icar = do.call(.count_spatial_fit, c(list("nmix", "icar"), common)),
    bym2 = do.call(.count_spatial_fit, c(list("nmix", "bym2"), common,
                                         .bym2_term_args(spatial))),
    car_proper = do.call(.count_spatial_fit, c(list("nmix", "car_proper"), common))
  )
}


# ---------------------------------------------------------------------------
# Wrap a tulpa N-mixture fit into a tobs_fit
# ---------------------------------------------------------------------------

# Build the public fit object. Parameter layout is (lambda coefs, p coefs) to
# match `process_info`. Pseudo-draws are drawn from the JOINT (lambda, p)
# covariance so derived quantities (e.g. lambda * detection-corrected counts,
# total abundance) propagate the cross-arm covariance rather than treating the
# arms as independent.
build_nmix_fit <- function(raw, model, spatial = NULL, re_post = NULL) {
  pi_list <- model$process_info
  p_lam   <- pi_list[[1]]$p
  p_p     <- pi_list[[2]]$p
  is_nb   <- identical(raw$mixture, "NB")
  nms <- c(paste0("lambda_", pi_list[[1]]$coef_names),
           paste0("p_",      pi_list[[2]]$coef_names))

  beta_lambda <- if (!is.null(raw$beta_lambda)) raw$beta_lambda else raw$beta_lambda_mean
  beta_p      <- if (!is.null(raw$beta_p))      raw$beta_p      else raw$beta_p_mean
  means <- c(as.numeric(beta_lambda), as.numeric(beta_p))

  # Zero-inflation structural-zero logit. Present only on the ZIP / ZINB path;
  # the guard keeps the Poisson / NB layout byte-identical. It sits between the
  # (lambda, p) block and the trailing log_r, matching the ZIP fitter's theta
  # order [beta_lambda | beta_p | logit_omega | log_r].
  has_omega <- is.finite(raw$logit_omega %||% NA_real_)
  if (has_omega) {
    nms   <- c(nms, "logit_omega")
    means <- c(means, as.numeric(raw$logit_omega))
  }

  # NB dispersion. The non-spatial fit estimates log_r jointly with the betas
  # and returns it as the last vcov coordinate, so it is carried as a model
  # coefficient (reported by coef() / vcov() / confint() with an SE). The
  # spatial fit integrates the NB size r over the outer hyperparameter grid
  # instead (alongside tau / rho / sigma), so it carries no log_r coordinate
  # and is summarized as a grid hyperparameter (r_mean / r_sd) below.
  has_logr <- is_nb && is.null(spatial) && is.finite(raw$log_r %||% NA_real_)
  if (has_logr) {
    nms   <- c(nms, "log_r")
    means <- c(means, as.numeric(raw$log_r))
  }
  names(means) <- nms

  # Joint covariance over (lambda, p[, log_r]). The non-spatial fit returns the
  # full marginal observed-Fisher inverse; the spatial fits return the
  # grid-integrated coefficient covariance over the full (beta_lambda, beta_p)
  # block (the constrained top block of each grid cell's joint Hessian inverse,
  # with the shared field folded out, then law-of-total-covariance integrated --
  # `.nmix_grid_vcov()`). Both carry the cross-arm (lambda, p) covariance, so
  # derived quantities that combine the two arms (expected counts lambda * p,
  # detection-corrected abundance) propagate the correlation.
  vcov <- .nmix_vcov(raw, p_lam, p_p,
                     p_extra = (if (has_omega) 1L else 0L) + (if (has_logr) 1L else 0L))
  rownames(vcov) <- colnames(vcov) <- nms
  sds <- .tobs_sds_from_vcov(vcov)
  names(sds) <- nms

  # The fixed-effect block is the leading (lambda, p[, log_r]) coordinates; the
  # RE variance-component / BLUP columns appended below are not fixed effects.
  # Recording the count + names lets the generic coefficient table
  # (.fit_fixed_table -> .fixed_draws_mat) restrict coef() / confint() / vcov()
  # to the fixed block instead of defaulting to every draw column.
  n_fixed     <- length(nms)
  fixed_names <- nms

  n_pseudo <- 1000L
  draws <- .tobs_grid_mixture_draws(n_pseudo, raw$grid_mixture$weights,
                                    raw$grid_mixture$modes,
                                    raw$grid_mixture$covs, means, vcov)
  colnames(draws) <- nms

  # Random-effect block: append the variance components (sigma_g_*, cor_g_*_* for
  # a correlated block) and per-group BLUPs to the public parameter layout the
  # same way the occupancy RE path does. The per-group BLUPs carry their AGHQ
  # marginal posterior SD, so their pseudo-draws are Gaussian at the BLUP mean
  # with that SD. The variance components are AGHQ marginal-optimum point
  # estimates whose joint posterior covariance with the fixed effects the
  # marginal-Hessian path does not surface; their SD is NA, so their draws are
  # left NA rather than a fabricated near-degenerate column that would read as
  # "known almost exactly" (NA-on-unavailable, the same rule as the NUTS-only
  # sampler diagnostics). ranef() / summary() read the point estimate and BLUP SE
  # by name; no consumer of the fixed-effect draws touches these trailing
  # columns.
  re_block <- NULL
  if (!is.null(re_post) && length(re_post$design)) {
    re_block <- .tobs_re_param_block(list(design = re_post$design,
                                          b      = re_post$b,
                                          b_var  = re_post$b_var,
                                          Sigma  = re_post$Sigma_list))
    re_means <- re_block$means; re_sds <- re_block$sds; re_names <- re_block$names
    means <- c(means, re_means); sds <- c(sds, re_sds)
    nms   <- c(nms, re_names)
    names(means) <- nms; names(sds) <- nms
    draws <- cbind(draws, .tobs_re_pseudo_draws(re_means, re_sds, re_names,
                                                n_pseudo))
  }

  spatial_field <- raw$phi_mean %||% raw$z_mean %||% raw$u_mean %||% raw$v_mean
  hyper <- .nmix_hyper(raw)

  # NB dispersion summary on the natural (r) scale, for simulate() and print().
  # Non-spatial: r = exp(log_r), SE by the delta method r * SE(log_r). Spatial:
  # r_mean / r_sd straight from the grid weights. Poisson -> NULL.
  dispersion <- NULL
  if (is_nb) {
    if (has_logr) {
      se_logr <- sqrt(pmax(vcov["log_r", "log_r"], 0))
      dispersion <- list(r = as.numeric(raw$r %||% exp(raw$log_r)),
                         log_r = as.numeric(raw$log_r),
                         r_sd = as.numeric(exp(raw$log_r) * se_logr))
    } else if (is.finite(raw$r_mean %||% NA_real_)) {
      dispersion <- list(r = as.numeric(raw$r_mean), log_r = NA_real_,
                         r_sd = as.numeric(raw$r_sd))
    }
  }

  # The non-spatial engine returns a scalar marginal log-likelihood at the mode
  # (N summed out); the spatial fitters return a per-grid vector, reduced here to
  # the grid-weighted data log-likelihood. Replicate into `log_prob` so the
  # generic logLik.tulpa_fit() (mean(log_prob)) surfaces it -- the deterministic
  # fit has no per-draw likelihood variation. Likewise reduce the per-grid
  # convergence flags to a single summary.
  ll <- raw$log_lik
  if (length(ll) > 1L) {
    w <- raw$weights %||% rep(1 / length(ll), length(ll))
    w[!is.finite(w)] <- 0
    ll <- if (sum(w) > 0) sum(w * ll, na.rm = TRUE) else NA_real_
  }
  ll <- if (length(ll) == 1L) ll else NA_real_

  conv <- raw$converged %||% TRUE
  if (length(conv) > 1L) conv <- all(conv, na.rm = TRUE)
  n_it <- raw$n_iter %||% NA_integer_
  if (length(n_it) > 1L) n_it <- max(n_it, na.rm = TRUE)

  structure(c(list(
    draws = draws, means = means, sds = sds, vcov = vcov,
    n_samples = n_pseudo, n_params = length(means),
    log_prob = rep(ll, n_pseudo),
    N = length(model$y_long)),
    .tobs_na_nuts_diagnostics(n_pseudo),
    list(
    col_names = nms, param_names = nms,
    n_fixed = n_fixed, fixed_names = fixed_names,
    process_info = pi_list,
    model = model, spatial = spatial,
    spatial_field = spatial_field,
    method = if (is.null(spatial)) "laplace" else "nested_laplace",
    log_lik = raw$log_lik %||% NA_real_,
    K_max = raw$K_max,
    mean_N = raw$mean_N, var_N = raw$var_N,
    boundary_weight = raw$boundary_weight,
    nmix_hyper = hyper,
    mixture = if (has_omega) (if (is_nb) "zinb" else "zip")
              else if (is_nb) "negbin" else "poisson",
    zero_inflated = has_omega,
    zi_omega = if (has_omega) stats::plogis(as.numeric(raw$logit_omega)) else NULL,
    nmix_dispersion = dispersion,
    re_effects = re_block$re_effects,
    nmix_re = if (!is.null(re_post))
      list(arm = re_post$arm, n_quad = re_post$n_quad,
           lkj_eta = re_post$lkj_eta,
           Sigma_list = re_post$Sigma_list)
      else NULL,
    # Checked on the fixed-effect block only: an RE variance component's SD is
    # deliberately left NA above when the marginal-Hessian path cannot surface
    # it (not a fit failure), so it must not trip this gate.
    convergence = .tobs_aghq_convergence_record(
      raw, converged = raw$converged %||% TRUE, sds = sds[fixed_names])
  )), class = c("tobs_fit", "tulpa_fit"))
}

# Assemble the coefficient covariance from a tulpa N-mixture fit. Non-spatial:
# the engine returns the full joint `vcov` over (lambda, p) and, under NB, the
# trailing `log_r` coordinate (`p_extra = 1`). Spatial: the grid integrator
# returns the full joint (lambda, p) `vcov` (the field-folded cross-arm block,
# from .nmix_grid_vcov over each cell's constrained joint Hessian inverse),
# which is used directly. The per-arm `vcov_lambda` / `vcov_p` block-diagonal
# stitch (and the diagonal from per-arm sds) is only a fallback for an older
# engine that does not surface the full joint block.
.nmix_vcov <- function(raw, p_lam, p_p, p_extra = 0L) {
  p_tot <- p_lam + p_p + p_extra
  if (!is.null(raw$vcov) && all(dim(as.matrix(raw$vcov)) == p_tot)) {
    return(unname(as.matrix(raw$vcov)))
  }
  V <- matrix(0, p_tot, p_tot)
  lam_idx <- seq_len(p_lam)
  p_idx   <- p_lam + seq_len(p_p)
  if (!is.null(raw$vcov_lambda) && all(dim(raw$vcov_lambda) == p_lam)) {
    V[lam_idx, lam_idx] <- as.matrix(raw$vcov_lambda)
  } else if (!is.null(raw$beta_lambda_sd)) {
    diag(V)[lam_idx] <- raw$beta_lambda_sd^2
  }
  if (!is.null(raw$vcov_p) && all(dim(raw$vcov_p) == p_p)) {
    V[p_idx, p_idx] <- as.matrix(raw$vcov_p)
  } else if (!is.null(raw$beta_p_sd)) {
    diag(V)[p_idx] <- raw$beta_p_sd^2
  }
  V
}

# Spatial hyperparameter posterior summary (NULL for the non-spatial fit).
.nmix_hyper <- function(raw) {
  out <- list()
  if (!is.null(raw$sigma_mean)) out$sigma <- c(mean = raw$sigma_mean, sd = raw$sigma_sd)
  if (!is.null(raw$rho_mean))   out$rho   <- c(mean = raw$rho_mean,   sd = raw$rho_sd)
  if (!is.null(raw$tau_mean))   out$tau   <- c(mean = raw$tau_mean,   sd = raw$tau_sd)
  if (!is.null(raw$range_mean)) out$range <- c(mean = raw$range_mean, sd = raw$range_sd)
  # Spatial NB: the size r is integrated over the outer grid alongside the
  # spatial hyperparameters, so it is reported here rather than in vcov.
  if (is.finite(raw$r_mean %||% NA_real_)) out$r <- c(mean = raw$r_mean, sd = raw$r_sd)
  if (length(out) == 0L) NULL else out
}


# ---------------------------------------------------------------------------
# N-mixture S3 helpers (routed to from methods.R by model_type == "nmix")
# ---------------------------------------------------------------------------

# Per-arm linear predictors at the posterior mean: site-level expected
# abundance `lambda`, per-visit detection `p`, and the posterior mean abundance
# `N` (E[N_i | y], from tulpa's marginal-sum fit).
.tobs_fitted_nmix <- function(object) {
  model <- object$model
  means <- object$means
  p_lam <- model$process_info[[1]]$p
  p_p   <- model$process_info[[2]]$p
  beta_lambda <- means[seq_len(p_lam)]
  beta_p      <- means[p_lam + seq_len(p_p)]
  lambda <- exp(as.vector(model$X_processes[[1]] %*% beta_lambda) +
                (.tobs_eta_offset(model, 1L) %||% 0))
  p_obs  <- plogis(as.vector(model$X_processes[[2]] %*% beta_p) +
                   (.tobs_eta_offset(model, 2L) %||% 0))
  list(lambda = lambda, p = p_obs, N = object$mean_N)
}

# Posterior draws of the per-arm linear predictor at a design matrix, returned
# on the response scale ([n_draws x nrow(X.0)]): exp() for the abundance arm,
# plogis() for detection. A design built from `newdata` carries its rows'
# group effects as `attr(X.0, "re_offset")` (.tobs_predict_design()).
.tobs_nmix_response_draws <- function(draws, X.0, beta_offset, p_proc, link) {
  beta <- draws[, beta_offset + seq_len(p_proc), drop = FALSE]
  eta  <- .tobs_add_re_offset(beta %*% t(X.0), X.0)
  if (identical(link, "log")) exp(eta) else plogis(eta)
}

# predict() for N-mixture. In-sample -> fitted(); design-matrix / terms modes
# act on the abundance arm by default (`type = "abundance"`) or the detection
# arm (`type = "detection"`).
.tobs_predict_nmix <- function(object, X.0 = NULL, type = "abundance",
                               quantiles = c(0.025, 0.5, 0.975),
                               terms = NULL, n_points = 50L) {
  if (!type %in% c("abundance", "detection")) {
    stop("predict(type=) for N-mixture must be \"abundance\" or \"detection\".",
         call. = FALSE)
  }
  if (is.null(X.0) && is.null(terms)) return(fitted(object))

  model   <- object$model
  draws   <- object$draws
  pi_list <- model$process_info
  proc_idx <- if (type == "detection") 2L else 1L
  link     <- pi_list[[proc_idx]]$link %||% "logit"
  p_proc   <- pi_list[[proc_idx]]$p
  beta_off <- if (proc_idx > 1L) pi_list[[1]]$p else 0L

  if (!is.null(terms)) {
    coef_names <- pi_list[[proc_idx]]$coef_names
    X_orig     <- model$X_processes[[proc_idx]]
    col_idx <- match(terms[1], coef_names)
    if (is.na(col_idx)) {
      stop(sprintf("term '%s' not found in %s coefficients: %s", terms[1],
                   pi_list[[proc_idx]]$name,
                   paste(coef_names, collapse = ", ")), call. = FALSE)
    }
    x_grid <- seq(min(X_orig[, col_idx]), max(X_orig[, col_idx]),
                  length.out = n_points)
    X_pred <- matrix(colMeans(X_orig), n_points, p_proc, byrow = TRUE)
    X_pred[, col_idx] <- x_grid
    pred <- .tobs_nmix_response_draws(draws, X_pred, beta_off, p_proc, link)
    result <- data.frame(
      x = x_grid,
      estimate = colMeans(pred),
      lower = apply(pred, 2, quantile, quantiles[1]),
      upper = apply(pred, 2, quantile, quantiles[length(quantiles)])
    )
    attr(result, "term") <- terms[1]
    attr(result, "process") <- pi_list[[proc_idx]]$name
    class(result) <- c("tobs_prediction", "data.frame")
    return(result)
  }

  if (ncol(X.0) != p_proc) {
    stop(sprintf("X.0 has %d columns but the %s arm has %d coefficients",
                 ncol(X.0), pi_list[[proc_idx]]$name, p_proc), call. = FALSE)
  }
  pred <- .tobs_nmix_response_draws(draws, X.0, beta_off, p_proc, link)
  data.frame(
    mean  = colMeans(pred),
    sd    = apply(pred, 2, sd),
    q2.5  = apply(pred, 2, quantile, quantiles[1]),
    q50   = apply(pred, 2, quantile, quantiles[min(2L, length(quantiles))]),
    q97.5 = apply(pred, 2, quantile, quantiles[length(quantiles)])
  )
}

# The abun() generator, `cpp_simulate_nmix()`: N_i from the abundance mixing
# distribution (Poisson, or NegBin(mu = lambda_i, size = r) when theta carries a
# finite `r`), a structural-zero share `zi` of sites forced to N = 0 under
# zero-inflation, then y_ij ~ Binomial(N_i, p_ij) at the observed visits of the
# long-form design. theta = list(beta, off, r, zi): the coefficient vector in
# the fit's draw layout, each arm's realised offset (or NULL), the NB size and
# the structural-zero share (NA / NULL for none).
.tobs_gen_nmix <- function(model, theta) {
  p <- .tobs_arm_p(model, 2L)
  r <- theta$r %||% NA_real_
  cpp_simulate_nmix(model$X_processes[[1L]], model$X_processes[[2L]],
    as.numeric(theta$beta), .tobs_off_arg(theta$off[[1L]]),
    .tobs_off_arg(theta$off[[2L]]),
    as.integer(model$site_idx), as.integer(model$visit_idx),
    model$n_sites, model$max_visits, p[1L], p[2L], is.finite(r),
    as.numeric(r), as.numeric(theta$zi %||% NA_real_))
}

# simulate() for N-mixture: one posterior draw per replicate with the fitted
# offsets, the fitted NB size and (zero-inflated fits) structural-zero share,
# then the family generator.
.tobs_simulate_nmix <- function(object, nsim = 1) {
  r_size <- object$nmix_dispersion$r
  zi_om  <- if (isTRUE(object$zero_inflated) && is.finite(object$zi_omega %||% NA_real_))
              as.numeric(object$zi_omega) else NA_real_
  .tobs_simulate_draw_gen(object, nsim, .tobs_gen_nmix, 2L,
    list(r = if (!is.null(r_size) && is.finite(r_size)) as.numeric(r_size)
             else NA_real_,
         zi = zi_om))
}

# residuals() for N-mixture. A single visit of a Poisson-thinned count is
# marginally y_ij ~ Poisson(lambda_i * p_ij), so the fit is scored on that mean
# with Poisson deviance / Pearson residuals.
.tobs_residuals_nmix <- function(object, type = c("deviance", "pearson",
                                                  "response")) {
  type  <- match.arg(type)
  model <- object$model
  fitv  <- .tobs_fitted_nmix(object)
  lambda <- fitv$lambda
  p_obs  <- fitv$p
  site_idx  <- model$site_idx
  visit_idx <- model$visit_idx
  y_long    <- model$y_long

  mu <- lambda[site_idx] * p_obs
  mu <- pmax(mu, 1e-10)
  # NB is closed under binomial thinning with the same size, so a negbin fit's
  # per-visit marginal is NB(r, lambda * p) and is scored at its own variance.
  r_long <- .tobs_count_residual(y_long, mu, type,
                                 size = object$nmix_dispersion$r %||% Inf,
                                 eps = 1e-10)
  out <- matrix(NA_real_, model$n_sites, model$max_visits)
  out[cbind(site_idx, visit_idx)] <- r_long
  # A count family has no state-level residual: `occ` is the site-level slot of
  # the residuals() contract and an N-mixture scores per visit.
  list(occ = NULL, det = out)
}


# ---------------------------------------------------------------------------
# Simulator
# ---------------------------------------------------------------------------

#' Simulate Royle (2004) N-mixture abundance data
#'
#' Latent abundance `N_i ~ Poisson(lambda_i)` (or, under
#' `mixture = "negbin"`, `N_i ~ NegBin(mean = lambda_i, size = size)` with
#' variance `lambda + lambda^2 / size`) with `log lambda_i = X_lambda
#' beta_lambda`, and replicate counts `y_ij ~ Binomial(N_i, p_i)` with
#' `logit p_i = X_p beta_p` (site-level detection). The returned `y` is an
#' `N x J` integer count matrix suitable for [tobs()] with [abun()].
#'
#' @param N Number of sites (default 100).
#' @param J Number of replicate visits (default 4).
#' @param n.abund.covs Number of abundance covariates (default 2).
#' @param n.det.covs Number of detection covariates (default 1).
#' @param beta.lambda Abundance coefficients `c(intercept, slopes...)` on the
#'   log scale. Default `c(log(3), runif(n.abund.covs, -0.5, 0.5))`.
#' @param beta.p Detection coefficients `c(intercept, slopes...)` on the logit
#'   scale. Default `c(0, runif(n.det.covs, -0.5, 0.5))` (intercept 0 = p 0.5).
#' @param mixture Abundance mixing distribution: `"poisson"` (default),
#'   `"negbin"` (negative binomial, overdispersed), or their zero-inflated
#'   counterparts `"zip"` / `"zinb"` (a structural-zero share `omega` of sites
#'   have `N = 0` regardless of `lambda`).
#' @param size Negative-binomial size `r` (the `"negbin"` / `"zinb"` dispersion;
#'   variance `lambda + lambda^2 / r`). Smaller `r` means more overdispersion;
#'   as `r` grows large the model approaches Poisson. Default 2. Ignored under
#'   Poisson.
#' @param omega Structural-zero probability for `"zip"` / `"zinb"` (the share of
#'   sites with `N = 0` independent of `lambda`). Default 0.3. Ignored otherwise.
#' @param seed Optional random seed.
#' @return A list with `y` (N x J count matrix), `data` (covariate data frame),
#'   and `truth` (the coefficients, per-site `lambda`, `p`, latent `N`, and the
#'   `mixture` / `size` used).
#' @examples
#' sim <- simulate_abun(N = 50, J = 3, seed = 1)
#' dim(sim$y)
#' @export
simulate_abun <- function(N = 100, J = 4,
                          n.abund.covs = 2, n.det.covs = 1,
                          beta.lambda = NULL, beta.p = NULL,
                          mixture = c("poisson", "negbin", "zip", "zinb"),
                          size = 2, omega = 0.3, seed = NULL) {
  mixture <- match.arg(mixture)
  if (!is.null(seed)) set.seed(seed)
  if (is.null(beta.lambda)) beta.lambda <- c(log(3), stats::runif(n.abund.covs, -0.5, 0.5))
  if (is.null(beta.p))      beta.p      <- c(0, stats::runif(n.det.covs, -0.5, 0.5))

  abund_covs <- data.frame(matrix(stats::rnorm(N * n.abund.covs), N, n.abund.covs))
  names(abund_covs) <- paste0("abund_cov", seq_len(n.abund.covs))
  det_covs <- data.frame(matrix(stats::rnorm(N * n.det.covs), N, n.det.covs))
  names(det_covs) <- paste0("det_cov", seq_len(n.det.covs))
  data <- cbind(abund_covs, det_covs)

  X_lambda <- stats::model.matrix(~ ., abund_covs)
  X_det    <- stats::model.matrix(~ ., det_covs)

  lambda <- exp(as.vector(X_lambda %*% beta.lambda))
  p      <- plogis(as.vector(X_det %*% beta.p))
  is_nb  <- mixture %in% c("negbin", "zinb")
  is_zi  <- mixture %in% c("zip", "zinb")
  # Detection rows in the long form site-major: row (i - 1) * J + j is visit j
  # of site i.
  model <- list(X_processes = list(X_lambda, X_det[rep(seq_len(N), each = J), ,
                                                   drop = FALSE]),
                process_info = list(list(p = ncol(X_lambda)), list(p = ncol(X_det))),
                site_idx = rep(seq_len(N), each = J), visit_idx = rep(seq_len(J), N),
                n_sites = N, max_visits = J)
  y <- .tobs_gen_nmix(model, list(beta = c(beta.lambda, beta.p), off = list(NULL, NULL),
                                  r = if (is_nb) size else NA_real_,
                                  zi = if (is_zi) omega else NA_real_))

  truth_latent <- attr(y, "latent")
  y <- .tobs_gen_strip(y)
  list(
    y = y,
    data = data,
    truth = list(beta_lambda = beta.lambda, beta_p = beta.p,
                 lambda = lambda, p = p, N = truth_latent$N,
                 mixture = mixture,
                 size  = if (is_nb) size else NA_real_,
                 omega = if (is_zi) omega else NA_real_,
                 struct0 = truth_latent$zero == 1L)
  )
}
