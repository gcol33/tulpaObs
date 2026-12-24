# ============================================================================
# tobs_fit-specific S3 methods.
# coef, vcov, confint, tidy, glance, summary and logLik take the engine's
# value (tulpa::tulpa_fit, via class = c("tobs_fit", "tulpa_fit")) and put it
# on the one tobs layout below. The fixed-effect accessors read the engine fit
# `.tobs_fixed_posterior()` resolves when there is one.
# ============================================================================

# The engine fit whose fixed-effect posterior this fit reports, relabelled with
# this fit's coefficient names, or NULL when there is none to read.
#
# A nested-Laplace fit's fixed-effect posterior is the Gaussian mixture its
# outer grid defines, which the engine reads exactly: moments by the law of
# total variance, bounds by inverting the mixture CDF. A joint fit keeps the
# per-cell modes, precisions and weights on its engine object (`$joint_fit` /
# `$joint`); every other grid route keeps them on the draws it sampled from
# that mixture (`.tobs_grid_mixture_draws()`). The draws are a Monte Carlo
# sample of it, so a summary read off them restates it with sampling error,
# which on a weakly identified coefficient moves a bound by a sizeable fraction
# of its SD. The mixture is read only when it describes the posterior this fit
# reports: the same number of fixed effects, and moments equal to the reported
# `means` / `sds`.
.tobs_fixed_posterior <- function(object) {
  p <- object$n_fixed %||% ncol(object$draws)
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 1L ||
      length(object$means) < p || length(object$sds) < p) return(NULL)
  idx <- seq_len(p)
  nm  <- (object$fixed_names %||% object$param_names %||%
            names(object$means))[idx]
  if (length(nm) != p || anyNA(nm)) return(NULL)
  jf <- .tobs_joint_fit(object)
  if (inherits(jf, "tulpa_fit") && !is.null(jf$grid_hessians) &&
      !is.null(jf$grid_modes) && !is.null(jf$weights)) {
    if (!identical(as.integer(jf$n_fixed %||% NA_integer_), as.integer(p)))
      return(NULL)
    jf$fixed_names <- nm
  } else {
    jf <- .tobs_grid_mixture_fit(object$draws, p, nm)
    if (is.null(jf)) return(NULL)
  }
  est <- tryCatch(stats::coef(jf), error = function(e) NULL)
  V   <- tryCatch(stats::vcov(jf), error = function(e) NULL)
  if (length(est) != p || !is.matrix(V) || nrow(V) != p) return(NULL)
  same <- function(a, b) isTRUE(all.equal(unname(as.numeric(a)),
                                          unname(as.numeric(b)),
                                          tolerance = 1e-8))
  if (!same(est, object$means[idx]) ||
      !same(sqrt(pmax(diag(V), 0)), object$sds[idx])) return(NULL)
  jf
}

#' Fixed-effect covariance and credible intervals for tobs_fit
#'
#' On a nested-Laplace fit that keeps the per-cell pieces of its outer grid
#' (for example [occu_cover()] or [abun()] with an areal field), the
#' covariance is the grid-marginalized one and the bounds invert the Gaussian
#' mixture the grid defines, rather than being read off the Monte Carlo draws
#' the fit also carries; [coef()], [summary()] and [tidy()] read the same
#' mixture. Every other fit reads as
#' [tulpa::vcov.tulpa_fit()] / [tulpa::confint.tulpa_fit()] describe.
#'
#' @param object A `tobs_fit` object.
#' @param parm Parameter names or indices (default: all fixed effects).
#'   Indices address the fixed effects; a name that is not a fixed effect is
#'   read off the posterior draws when they carry a column of that name.
#' @param level Interval level (default 0.95).
#' @param ... Ignored.
#' @return `vcov()`: the fixed-effect covariance matrix. `confint()`: a
#'   two-column matrix of lower and upper bounds, one row per requested
#'   parameter, carrying the `interval_source`, `interval_declined`,
#'   `retained_mass` and `skew_applied` attributes [tulpa::confint.tulpa_fit()]
#'   documents.
#' @name tobs_fit_intervals
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' vcov(fit)
#' confint(fit, level = 0.9)
#' }
#' @export
vcov.tobs_fit <- function(object, ...) {
  fp <- .tobs_fixed_posterior(object)
  if (is.null(fp)) return(NextMethod())
  stats::vcov(fp)
}

#' @rdname tobs_fit_intervals
#' @export
confint.tobs_fit <- function(object, parm = NULL, level = 0.95, ...) {
  fp <- .tobs_fixed_posterior(object)
  if (is.null(fp)) return(NextMethod())
  if (!is.character(parm) || all(parm %in% fp$fixed_names)) {
    return(stats::confint(fp, parm = parm, level = level))
  }
  ci <- stats::confint(fp, level = level)
  ex <- NextMethod(parm = setdiff(parm, fp$fixed_names))
  out <- rbind(ci, ex[, , drop = FALSE])[parm, , drop = FALSE]
  sa <- attr(ci, "skew_applied")
  if (!is.null(sa)) sa <- stats::setNames(sa[parm], parm)
  attr(out, "skew_applied") <- sa
  for (a in c("interval_source", "interval_declined", "retained_mass"))
    attr(out, a) <- attr(ci, a)
  out
}

#' Summary for tobs_fit, with skewness column when simplified Laplace is used
#'
#' Extends `summary.tulpa_fit` with an extra `skew` column populated from
#' `object$skew` when the fit was produced with an SLA method
#' (`method = "laplace_sla"` / `"nested_laplace_sla"`).
#' All quantile / mean / sd columns come from `object$draws`, which under
#' simplified Laplace are skew-normal samples -- so 2.5%/97.5% quantiles are
#' already SLA-corrected.
#'
#' @param object A `tobs_fit` object.
#' @param ... Forwarded to `summary.tulpa_fit`.
#' @return A `summary.tulpa_fit` object as [tulpa::summary.tulpa_fit()] returns
#'   it. Its coefficient table, `coef(summary(fit))`, has one row per
#'   coefficient named `<arm>_<term>` as [coef.tobs_fit()] names it, with
#'   columns `estimate`, `std.error` and the two interval bounds, plus a `skew`
#'   column when `$skew` is present and `rhat`, `ess_bulk`, `ess_tail` on a
#'   sampled fit. Every family, and every method within a family, returns this
#'   layout.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' summary(fit)
#' }
#' @export
summary.tobs_fit <- function(object, ...) {
  fp <- .tobs_fixed_posterior(object)
  s <- if (is.null(fp)) NextMethod() else summary(fp, ...)
  s$coefficients <- .tobs_summary_columns(s$coefficients, object)
  s
}

# The tobs columns of a summary's coefficient table: the simplified-Laplace
# skewness and, on a sampled fit, the cross-chain convergence diagnostics,
# each matched to the table's rows by parameter name.
.tobs_summary_columns <- function(tab, object) {
  if (!is.null(object$skew)) {
    sk <- rep(NA_real_, nrow(tab))
    nm <- rownames(tab)
    matched <- intersect(nm, names(object$skew))
    sk[match(matched, nm)] <- object$skew[matched]
    tab$skew <- sk
  }
  if (!is.null(object$convergence)) {
    cv  <- object$convergence
    idx <- match(rownames(tab), cv$parameter)
    tab$rhat     <- cv$rhat[idx]
    tab$ess_bulk <- cv$ess_bulk[idx]
    tab$ess_tail <- cv$ess_tail[idx]
  }
  tab
}

# Per-family S3 handlers follow one naming rule: `.tobs_<generic>_<model_type>`.
# This resolves one, returning NULL when a family has no handler and the
# generic's own inline branch (the single-season path) should run instead.
# `alias` redirects a model type onto the handler of another family that already
# implements the identical surface. A fit whose model records no `model_type`
# (cover(), occu_categorical()) has no handler.
.tobs_s3_handler <- function(generic, model_type, alias = character(0)) {
  if (!is.character(model_type) || length(model_type) != 1L) return(NULL)
  if (model_type %in% names(alias)) model_type <- alias[[model_type]]
  get0(paste0(".tobs_", generic, "_", model_type),
       envir = asNamespace("tulpaObs"), mode = "function", inherits = FALSE)
}

# `newdata` for a family predictor: the named argument, or the positional `X.0`
# when that was handed a data frame (`predict(fit, some_df)` is the common call).
.tobs_resolve_newdata <- function(newdata, X.0) {
  if (is.null(newdata) && is.data.frame(X.0)) X.0 else newdata
}

# Families whose predictor takes `newdata` and a family-specific response type,
# with the type each reports by default. The community families share one
# predictor (`.tobs_predict_ms_community`) and one arm table, so each reports
# the first arm registered for it in `.TOBS_MS_PREDICT_ARMS` rather than
# restating a default here.
.TOBS_PREDICT_NEWDATA_TYPE <- c(
  royle_nichols   = "abundance",
  occu_ttd        = "state",
  occu_multi      = "state",
  double_observer = "abundance",
  gdistremoval    = "abundance",
  distsamp_open   = "abundance",
  dyn_int_occu    = "state",
  t_occu          = "psi",
  vapply(.TOBS_MS_PREDICT_ARMS, function(a) names(a)[[1L]], character(1)))

# Model types whose predictor has no `terms` argument. `distance` / `fp_occu` /
# `dyn_abun` vary covariates through `X.0`; the `newdata` families above build
# their grid from a data frame. `terms` reaches none of them, so a caller who
# passes it gets told, rather than an in-sample fit that quietly ignored it.
.TOBS_PREDICT_NO_TERMS <- c("distance", "fp_occu", "dyn_abun",
                            names(.TOBS_PREDICT_NEWDATA_TYPE))

# A family's observation count registers as `.tobs_nobs_<model_type>()`, the
# same naming rule `.tobs_s3_handler()` resolves for every other per-family S3
# surface, so a family wires `nobs()` beside its `fitted` / `predict` /
# `simulate` handlers. `.TOBS_NOBS_ALIAS` points a model type at the handler of
# a family that stores its response the same way.
.TOBS_NOBS_ALIAS <- c(
  # Long-form response, one row per (site, pass / visit).
  removal = "nmix", fp_occu = "nmix",
  # Padded response grid, NA marking an unsampled cell.
  dyn_abun = "distance", ms_nmix = "distance", ms_distance = "distance",
  ms_occu_cover = "distance", ms_occu_cover_spatial = "distance",
  occu_multiscale_cover = "distance", occu_ttd = "distance",
  double_observer = "distance", distsamp_open = "distance",
  # Explicit validity mask alongside the response.
  ms_dyn_occu = "ms_occu", ms_count = "ms_occu")

#' Number of observations
#'
#' The count of observed response entries the fit's likelihood reads, which is
#' the sample size `stats::AIC()` and `stats::BIC()` form an information
#' criterion at. What one entry is follows the family's own response layout: a
#' surveyed (site, visit) cell for the occupancy families, a (site, band) count
#' for distance sampling, a (site, visit, source) cell for the integrated ones.
#'
#' @param object A `tobs_fit` object.
#' @param ... Ignored.
#' @return Integer count of the fit's observed response entries. A model type
#'   with no registered count is an error naming that type.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' nobs(fit)
#' }
#' @export
nobs.tobs_fit <- function(object, ...) {
  mt <- object$model$model_type %||% NA_character_
  fn <- if (!is.na(mt)) .tobs_s3_handler("nobs", mt, .TOBS_NOBS_ALIAS)
  if (is.null(fn)) {
    stop("nobs() has no observation count registered for model type '", mt,
         "'. Register one as `.tobs_nobs_", mt, "(model)` in R/methods.R, or ",
         "add a `.TOBS_NOBS_ALIAS` row pointing this type at a family that ",
         "stores its response the same way.", call. = FALSE)
  }
  as.integer(fn(object$model))
}

#' Log-likelihood of a tobs fit
#'
#' The value and degrees of freedom are the engine's (the `tulpa_fit`
#' method); the `"nobs"` attribute is [nobs.tobs_fit()] on the same fit, so
#' `stats::BIC()` and anything else reading the attribute counts the
#' observations `nobs()` reports.
#'
#' @param object A `tobs_fit` object.
#' @param ... Passed on to the next method.
#' @return A `logLik` object.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' logLik(fit)
#' }
#' @export
logLik.tobs_fit <- function(object, ...) {
  ll <- NextMethod()
  attr(ll, "nobs") <- nobs(object)
  ll
}

# Integer detection grid, -1 marking an unsampled cell.
.tobs_nobs_single <- function(model) sum(model$y >= 0)

.tobs_nobs_dynamic <- function(model) sum(model$y_flat >= 0)

# One such grid per detection source.
.tobs_nobs_integrated <- function(model)
  sum(vapply(model$y_sources, function(y) sum(y >= 0), integer(1)))

# Long-form response, one row per (site, pass / visit).
.tobs_nobs_nmix <- function(model) length(model$y_long)

# One value per site.
.tobs_nobs_count <- function(model) length(model$y_count)

# Padded response grid, NA marking an unsampled cell.
.tobs_nobs_distance <- function(model) sum(!is.na(model$y))

# Distance bands and removal periods cross-classify the same detected birds, and
# each allocation is its own multinomial factor of the likelihood, so both
# response tables count.
.tobs_nobs_gdistremoval <- function(model)
  sum(!is.na(model$y)) + sum(!is.na(model$y_rem))

# Explicit validity mask alongside the response.
.tobs_nobs_ms_occu <- function(model) sum(model$valid)

# One validity mask per detection source.
.tobs_nobs_ms_int_occu <- function(model)
  sum(vapply(model$valid, sum, integer(1)))

# Per-source [n_sites x n_seasons] counts of the visits that source conducted.
.tobs_nobs_dyn_int_occu <- function(model)
  sum(unlist(model$nvalid, use.names = FALSE))

# [n_sites x n_seasons] count of the visits conducted.
.tobs_nobs_t_occu <- function(model) sum(model$nvis)

# [n_sites x n_species] count of the visits conducted.
.tobs_nobs_occu_multi <- function(model) sum(model$n_mat)

# Per-site count of the visits conducted.
.tobs_nobs_royle_nichols <- function(model) sum(model$n_site)

# The valid visit rows of either layout, dense or compact, read through the one
# visit view every per-visit occu_cover diagnostic shares.
.tobs_nobs_occu_cover <- function(model) .occu_cover_visit_view(model)$V

# Re-export tulpa's ranef() generic so it is reachable as tulpaObs::ranef()
# / after library(tulpaObs) without attaching tulpa (which is Imports-only).
#' @importFrom tulpa ranef
#' @export
tulpa::ranef

# Re-export tulpa's tidy() / glance() generics for the same reason: a tobs_fit
# inherits tulpa_fit, so tulpa's tidy.tulpa_fit / glance.tulpa_fit handle it, but
# the generics must be reachable after library(tulpaObs) for tidy(fit) /
# glance(fit) to resolve.
#' @importFrom tulpa tidy
#' @export
tulpa::tidy

#' @importFrom tulpa glance
#' @export
tulpa::glance

#' Coefficient table for a tobs_fit
#'
#' @param x A fitted `tobs_fit`.
#' @param conf.level Interval level (default 0.95).
#' @param ... Ignored.
#' @return A data frame with one row per coefficient: `arm` (the linear
#'   predictor it enters, `NA` for a coordinate that enters none), `term` (its
#'   design column, without the arm prefix), `estimate`, `std.error`,
#'   `conf.low` and `conf.high`. Every family returns this layout.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' tidy(fit)
#' }
#' @export
tidy.tobs_fit <- function(x, conf.level = 0.95, ...) {
  fp <- .tobs_fixed_posterior(x)
  .tobs_tidy_layout(if (is.null(fp)) NextMethod()
                    else tidy(fp, conf.level = conf.level), x)
}

# Replace a flat `term` column by `arm` + `term`, keeping the table's other
# columns and attributes.
.tobs_tidy_layout <- function(tab, x) {
  sp  <- .tobs_split_terms(as.character(tab$term), .tobs_fit_arms(x))
  out <- cbind(sp, as.data.frame(tab)[setdiff(names(tab), "term")])
  keep <- setdiff(names(attributes(tab)), c("names", "row.names", "class"))
  for (a in keep) attr(out, a) <- attr(tab, a)
  out
}

# The one glance() column set: `base` supplies the sampler columns, which a
# fit with no draws reports as NA.
.tobs_glance_layout <- function(x, base) {
  ll <- stats::logLik(x)
  g <- data.frame(
    nobs        = nobs(x),
    df          = as.integer(attr(ll, "df") %||% NA_integer_),
    logLik      = as.numeric(ll),
    n_fixed     = as.integer(base$n_fixed %||% NA_integer_),
    n_samples   = as.integer(base$n_samples %||% NA_integer_),
    n_divergent = as.integer(base$n_divergent %||% NA_integer_),
    mean_accept = as.numeric(base$mean_accept %||% NA_real_),
    converged   = tryCatch(converged(x), error = function(e) NA),
    stringsAsFactors = FALSE
  )
  g <- .tobs_glance_outer_grid(g, x)
  pk <- .tobs_promote_pareto_k(x) %||% .tobs_promote_pareto_k(.tobs_joint_fit(x))
  if (is.null(pk)) return(g)
  if (!is.null(pk$pareto_k))        g$pareto_k <- pk$pareto_k
  if (!is.null(pk$pareto_k_is_ess)) g$pareto_k_is_ess <- pk$pareto_k_is_ess
  g$pareto_k_proposal_source <- pk$pareto_k_proposal_source %||% NA_character_
  g
}

#' One-row model summary for a tobs_fit
#'
#' Every family, and every method within a family, glances to one column set:
#' `nobs`, `df`, `logLik`, `n_fixed`, `n_samples`, `n_divergent`,
#' `mean_accept` and `converged`, the sampler columns `NA` on a fit with no
#' draws. The joint nested-Laplace fits add the outer grid placement and, when
#' requested, the outer Pareto-k diagnostic. The joint-coupled families
#' (`occu_cover()`, `cover()`, `occu()` spatial, `occu_multiscale_cover()`)
#' carry both at the fit top level.
#'
#' @param x A fitted `tobs_fit`.
#' @param ... Ignored.
#' @return The one-row `glance` data frame. A joint-coupled fit adds two
#'   outer-grid placement columns, reported whether or not the grid moved so an
#'   inert auto-recenter is visible in a batch summary:
#'   \describe{
#'     \item{`outer_grid_placement`}{`"fixed"` (the grid the fit was given) or
#'       `"auto_recentered"` (the engine moved it onto the hyperparameter mode).}
#'     \item{`outer_grid_recenter_declined`}{On a `"fixed"` placement, why the
#'       recenter did not apply -- for instance a user-pinned axis, or
#'       `"auto_recenter_disabled"`. `NA` when the grid was recentered.}
#'   }
#'   A fit that also requested the Pareto-k diagnostic (`control$diagnose.k =
#'   TRUE`, off by default) adds three more:
#'   \describe{
#'     \item{`pareto_k`}{The outer importance-sampling \eqn{\hat{k}} for the
#'       hyperparameter Gaussian summary; `< 0.7` indicates a reliable summary,
#'       `NA` when the diagnostic did not run or the proposal was degenerate.}
#'     \item{`pareto_k_is_ess`}{The importance-sampling effective sample size on
#'       the PSIS-smoothed weights (numeric); `pareto_k_is_ess / control$k.samples`
#'       is the relative IS efficiency.}
#'     \item{`pareto_k_proposal_source`}{How the importance proposal was
#'       built: `"mode_hessian"` from the Laplace curvature at
#'       the hyperparameter mode -- curvature-backed, so the \eqn{\hat{k}} stays
#'       trustworthy even when a sharp posterior collapses the integration grid to
#'       ~1 cell; `"grid_moment"` from the grid-weighted covariance of the
#'       integration nodes (with `"moment_matched"` its refinement); or
#'       `"grid_mixture"`, the local-bump-per-cell mixture matching what the engine
#'       samples on a spread grid.}
#'   }
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' glance(fit)
#' }
#' @export
glance.tobs_fit <- function(x, ...) {
  # A sampled fit keeps its verdict at `x$convergence$converged`, not at the
  # top-level `x$converged` the inherited method reads; the layout reads it
  # through `converged()`, which reads both.
  .tobs_glance_layout(x, NextMethod())
}

#' Convergence record for a fitted model
#'
#' The public accessor for whether a fit converged, with one return shape across
#' every `tobs()` family. Every family's optimiser / EM / sampler verdict is
#' recorded under `fit$convergence`, and a Laplace-family fit that stops
#' without meeting its criterion warns once, naming `control$max.iter`.
#' `convergence()` returns the full record (`converged`, `n_iter`,
#' `sla_status` when the simplified-Laplace marginals were used, and the
#' per-group AGHQ solve status on the families fitted by that engine), and
#' `converged()` returns the single logical.
#'
#' @param object A fitted `tobs_fit` (occupancy / abundance / cover / ...).
#' @param ... Ignored.
#' @return `convergence()`: a list with `converged` (logical), `n_iter`
#'   (integer, `NA` for grid / closed-form fits with no iteration count), and
#'   `sla_status` (character, when present). A fit whose random effects were
#'   integrated by adaptive Gauss-Hermite quadrature also carries `group_ok`
#'   (logical, one entry per group: `FALSE` where that group's posterior solve
#'   failed and its estimates are `NA`), `groups_failed` (their indices) and
#'   `groups_failed_names` (their labels where the family names its groups --
#'   species, for the community models). `converged` is `FALSE` whenever any
#'   group failed, since the quantities that group contributes to are not
#'   estimates of anything; filter on these rather than on the text of the
#'   warning the engine raises. A single-species fit whose grouped random
#'   effects were integrated that way carries `re_boundary`: one record per
#'   random-effect SD (`sigma_<g>_<coef>`) and, on a correlated block, per
#'   correlation (`cor_<g>_<ci>_<cj>`), with the boundary Wald `statistic`, its
#'   `critical` value and `distinguishable`; `FALSE` means the SD cannot be told
#'   from zero or the correlation from +-1, and the fit says so in one message
#'   ("boundary (singular) fit").
#'   `converged()`: a single `TRUE` / `FALSE`.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' converged(fit)
#' convergence(fit)$n_iter
#' }
#' @export
convergence <- function(object, ...) UseMethod("convergence")

#' @rdname convergence
#' @export
convergence.tobs_fit <- function(object, ...) {
  rec <- object$convergence
  if (is.null(rec) || !is.list(rec)) rec <- list()
  # Normalise: prefer the unified record, fall back to the flat top-level
  # `converged` / `n_iter` so a fit stored on the flat layout answers through
  # the same accessor.
  rec$converged <- rec$converged %||% object$converged %||% NA
  rec$n_iter    <- rec$n_iter    %||% object$n_iter    %||% NA_integer_
  if (is.null(rec$sla_status) && !is.null(object$sla_status)) {
    rec$sla_status <- object$sla_status
  }
  rec
}

#' @rdname convergence
#' @export
converged <- function(object, ...) UseMethod("converged")

#' @rdname convergence
#' @export
converged.tobs_fit <- function(object, ...) isTRUE(convergence(object)$converged)

#' Random-effect estimates (BLUPs) for a tobs_fit
#'
#' Returns the per-group random-effect posterior summaries. Under NUTS the
#' non-centred draws are reconstructed to the natural BLUP scale
#' (`b_{g,c} = sigma_c * (L z_g)_c`) and summarised; the deterministic Laplace
#' path returns the variance-component EM modes and their Schur-complement
#' standard errors. A community fit reports its per-species deviations from
#' the community mean. Every family and engine returns the same columns.
#'
#' @param object A `tobs_fit` object.
#' @param ... Ignored.
#' @return A data frame with one row per random-effect level and coefficient
#'   and the columns `arm` (the linear predictor the effect enters: `psi`, `p`,
#'   `lambda`, ...; `psi+p` for an effect shared across arms; `NA` when the fit
#'   does not distinguish arms), `group` (the grouping variable; `"species"`
#'   for the per-species deviations of a community fit), `level` (the group
#'   level, or the species), `term` (the coefficient the effect shifts,
#'   `"(Intercept)"` for a random intercept), `estimate` and `std.error`
#'   (`NA` where the fitter reports no posterior SD). Zero rows when the fit
#'   carries no random effects.
#'
#'   On a community fit, `std.error` is the per-species posterior SD of the
#'   deviation, the square root of the matching diagonal entry of the
#'   species' posterior covariance `fit$ms_community$Cinv[[s]]` (the analogue
#'   of lme4's conditional variance). On the Laplace routes that covariance
#'   is conditional on the community means; on a spatial fit integrated over
#'   an outer hyperparameter grid it combines the per-node covariances and
#'   the spread of the per-node BLUPs (law of total covariance); on the NUTS
#'   and Polya-Gamma Gibbs routes it is the covariance of the sampled
#'   deviations. The `ms_abun()` `log_r` (negative binomial) and
#'   `logit_omega` (zero-inflated) deviations carry an SD as well: every route
#'   that fits them (joint AGHQ, and NUTS for `log_r`) keeps them in the
#'   covariance. `std.error` is `NA` for a species whose per-species
#'   posterior solve failed.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 150, J = 4, n.occ.covs = 1, n.det.covs = 1,
#'                      n.visit.groups = 8, sigma.visit = 1, seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ (1 | visit_group), visits = sim$visits,
#'             y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' ranef(fit)
#' }
#' @export
ranef.tobs_fit <- function(object, ...) {
  fn <- .tobs_s3_handler("ranef", object$model$model_type)
  if (!is.null(fn)) return(fn(object))
  # Per-term BLUP blocks: one block (a sampled count fit's random intercept) or
  # a flat list of them keyed by arm / "<arm>:<var>" (a joint occu_cover fit's
  # per-arm terms). A list of formula terms carries no `blup` and falls through.
  re <- object$re
  if (is.list(re)) {
    blocks <- if (!is.null(re[["blup"]])) list(re) else
      Filter(function(t) is.list(t) && !is.null(t[["blup"]]), re)
    if (length(blocks)) {
      return(.tobs_ranef_stack(lapply(blocks, .tobs_ranef_from_re_block)))
    }
  }
  if (length(object$re_effects)) {
    return(.tobs_ranef_stack(lapply(object$re_effects, function(tab)
      .tobs_ranef_from_effects(object, tab))))
  }
  .tobs_ranef_from_layout(object, NextMethod())
}

# One coefficient layout for every fit: a flat name `<arm>_<term>`, where the arm
# is the linear predictor the coefficient enters (`psi`, `p`, `lambda`, ... on a
# tobs fit; `presence`, `positive`, `class` on a multi-arm fit) and the term is
# its design column. coef(), vcov(), confint() and summary() name coordinates
# this way; tidy() reports the two halves as `arm` and `term` columns. A
# coordinate that enters no single arm (a dispersion, an AR1 hyperparameter)
# keeps its own name and has no arm.
# The arms of a fit, as a named list: each arm's name maps to the design columns
# it declares (NULL when its process records none, which matches on the prefix
# alone). The detection arm (the second process) also owns the visit-level
# coefficients, named `visit_<cov>` after its `p_visit_` prefix.
.tobs_fit_arms <- function(object) {
  if (inherits(object, "tobs_multiarm_fit")) {
    if (is.null(object[["draws"]])) {
      return(lapply(.tobs_arm_blocks(object), function(b) names(b$estimate)))
    }
    enc <- object$encoding
    return(list(presence = colnames(enc$occ_data$X),
                positive = colnames(enc$pos_data$X)))
  }
  pi_list <- object$process_info %||% object$model$process_info
  arms <- lapply(pi_list, function(p) p$coef_names)
  names(arms) <- vapply(pi_list, function(p) as.character(p$name), character(1))
  vn <- object$model$det_visit_names
  if (length(vn) && length(arms) >= 2L && !is.null(arms[[2L]])) {
    arms[[2L]] <- c(arms[[2L]], paste0("visit_", vn))
  }
  arms
}

# Split flat names into `arm` and `term`: a name is `<arm>_<term>` when the arm
# declares that term. Checking the term, not only the prefix, keeps an arm whose
# name extends another's (`f_sp1_sp2` beside `f_sp1`) and a nuisance coordinate
# that happens to start with an arm name (`mu_log_r` beside the arm `mu`) apart.
.tobs_split_terms <- function(names, arms) {
  arm  <- rep(NA_character_, length(names))
  term <- names
  for (a in names(arms)[order(-nchar(names(arms)))]) {
    pre  <- paste0(a, "_")
    rest <- substring(names, nchar(pre) + 1L)
    hit  <- is.na(arm) & startsWith(names, pre) &
      (is.null(arms[[a]]) | rest %in% arms[[a]])
    arm[hit]  <- a
    term[hit] <- rest[hit]
  }
  data.frame(arm = arm, term = term, stringsAsFactors = FALSE)
}

.tobs_arm_coef <- function(flat, object, arm) {
  arms <- .tobs_fit_arms(object)
  if (!is.character(arm) || length(arm) != 1L || !arm %in% names(arms)) {
    stop("`arm` must be one of ", paste0("\"", names(arms), "\"", collapse = ", "),
         " for this fit.", call. = FALSE)
  }
  sp  <- .tobs_split_terms(names(flat), arms)
  hit <- !is.na(sp$arm) & sp$arm == arm
  stats::setNames(unname(flat[hit]), sp$term[hit])
}

#' Coefficients for a tobs_fit
#'
#' The fixed-effect estimates as one named numeric vector, named
#' `<arm>_<term>` as [stats::vcov()] and [stats::confint()] name them: `psi_(Intercept)`,
#' `p_det_cov1`, `lambda_elev`, ... The visit-level detection coefficients
#' (`p_visit_<cov>`) belong to the detection arm. A coordinate that enters no
#' single arm, such as the `log_r` overdispersion, keeps its own name.
#'
#' @param object A `tobs_fit` object.
#' @param arm Optional name of one linear predictor (`"psi"`, `"p"`, ...). When
#'   given, only that arm's coefficients are returned, named by their design
#'   column without the arm prefix.
#' @param ... Ignored.
#' @return A named numeric vector.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' coef(fit)
#' coef(fit, arm = "psi")
#' }
#' @export
coef.tobs_fit <- function(object, arm = NULL, ...) {
  fp <- .tobs_fixed_posterior(object)
  flat <- if (is.null(fp)) NextMethod() else stats::coef(fp)
  vn <- object$model$det_visit_names
  if (length(vn) && !is.null(object$means)) {
    pv <- object$means[paste0("p_visit_", vn)]
    flat <- c(flat, pv[!is.na(pv) & !names(pv) %in% names(flat)])
  }
  if (is.null(arm)) flat else .tobs_arm_coef(flat, object, arm)
}

#' Fitted values (occupancy and detection probabilities)
#' @param object A `tobs_fit` object.
#' @param ... Ignored.
#' @return A list with `psi` (occupancy probabilities), `p` (detection
#'   probabilities), and `z` (posterior state probability at posterior-mean
#'   parameters). For an [int_occu()] fit `p` is a named list, one detection
#'   probability vector per source (matching `y`'s names), since each source
#'   carries its own detection design and, when present, its own detection-arm
#'   spatial field. For single-season, [int_occu()] and community models `z`
#'   is the per-site Bayes posterior `P(z=1 | y)` (an [int_occu()] site is
#'   occupied with certainty if ANY source detected it, and otherwise
#'   pools every source's non-detection evidence); for dynamic models `z` is
#'   the forward-backward (HMM smoothing) state posterior `P(z_t=1 | y_{1:T})`
#'   as an `[n_sites x n_seasons]` matrix.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' str(fitted(fit))
#' }
#' @export
fitted.tobs_fit <- function(object, ...) {
  model <- object$model
  # removal shares the N-mixture fitted surface: same count marginal, one
  # removal unit per site.
  fn <- .tobs_s3_handler("fitted", model$model_type, c(removal = "nmix"))
  if (!is.null(fn)) return(fn(object))
  means <- object$means
  pi_list <- model$process_info

  # Extract occupancy and detection linear predictors at posterior mean
  X_occ <- model$X_processes[[1]]
  beta_occ <- means[seq_len(pi_list[[1]]$p)]

  # A fitted latent surface on the state arm is a per-site offset on the
  # occupancy logit, so the in-sample psi / z read it: `occ_eta_offset` is the
  # continuous NNGP svc() surface of a Laplace fit, `field_eta_offset` the areal
  # / temporal field recorded by every route through `.tobs_set_field_eta_offset()`
  # (R/field_offset.R). Both are NULL on a field-free fit, which leaves eta_occ
  # exactly as it was, and the two never coexist on one arm (svc() rejects a
  # spatial / temporal term beside it).
  eta_occ <- as.vector(X_occ %*% beta_occ) + (model$occ_eta_offset %||% 0) +
    (.tobs_eta_offset(model, 1L) %||% 0)
  psi <- plogis(eta_occ)

  # Detection-arm SPDE field offset: the site -> mesh projector is the SAME
  # `A` the state-arm offset above would read, since one mesh is built from
  # the site coordinates regardless of which formula's spde() term attached it
  # -- only the field REALIZATION differs by arm (`spatial_field` vs
  # `spatial_field_det`). NULL on every non-field fit, leaving eta_det exactly
  # as it was.
  A <- object$spatial$tulpa_spec$A
  .det_field_offset <- function(fld) {
    if (is.null(fld) || is.null(A) || anyNA(fld)) return(0)
    as.numeric(A %*% fld)
  }

  if (identical(model$model_type, "integrated")) {
    # One detection SOURCE per process_info entry beyond the occupancy arm; the
    # field is a per-source named list, so `p` is too -- unlike the site-level
    # `psi`, a single pooled vector cannot carry S sources' distinct designs
    # and fields at once.
    n_src   <- model$n_sources %||% (length(pi_list) - 1L)
    fld_det <- object$spatial_field_det %||% list()
    src_off <- pi_list[[1]]$p
    p <- vector("list", n_src)
    for (s in seq_len(n_src)) {
      pp     <- pi_list[[1 + s]]
      beta_s <- means[src_off + seq_len(pp$p)]
      eta_s  <- as.vector(model$X_processes[[1 + s]] %*% beta_s) +
        .det_field_offset(fld_det[[pp$name]])
      p[[s]] <- plogis(eta_s)
      src_off <- src_off + pp$p
    }
    names(p) <- vapply(seq_len(n_src), function(s) pi_list[[1 + s]]$name, character(1))
  } else {
    X_det <- model$X_processes[[2]]
    beta_det <- means[pi_list[[1]]$p + seq_len(pi_list[[2]]$p)]
    eta_det <- as.vector(X_det %*% beta_det) +
      .det_field_offset(object$spatial_field_det) +
      (.tobs_eta_offset(model, 2L) %||% 0)
    p <- plogis(eta_det)
  }

  # Compute z posterior: P(z=1 | y)
  if (identical(model$model_type, "single")) {
    y <- model$y
    n_obs <- nrow(y)
    max_visits <- ncol(y)
    z <- numeric(n_obs)
    for (i in seq_len(n_obs)) {
      yi <- y[i, ]
      valid <- yi >= 0
      if (any(yi[valid] == 1)) {
        z[i] <- 1  # Detected -> occupied
      } else {
        # P(z=1|all zeros) = psi * prod(1-p) / [psi*prod(1-p) + (1-psi)]
        n_valid <- sum(valid)
        prod_1mp <- (1 - p[i])^n_valid
        z[i] <- psi[i] * prod_1mp / (psi[i] * prod_1mp + (1 - psi[i]))
      }
    }
  } else if (identical(model$model_type, "dynamic")) {
    z <- .tobs_dynamic_smoothed_z(model, means, pi_list)
  } else if (identical(model$model_type, "integrated")) {
    # Multi-source Bayes posterior P(z=1|y): a site is occupied with
    # certainty if ANY source detected it at ANY visit; otherwise every
    # source's every visit contributes a non-detection factor to the same
    # product the single-season branch above uses for one source.
    # `site_maps[[s]]` is 0-based row->site; a source that never surveyed a
    # site contributes no rows (and so no information) for it.
    z <- numeric(model$n_sites)
    for (i in seq_len(model$n_sites)) {
      any_det_i <- FALSE
      log_prod_1mp <- 0
      for (s in seq_along(p)) {
        rows <- which(model$site_maps[[s]] + 1L == i)
        if (!length(rows)) next
        ys <- model$y_sources[[s]]
        for (r in rows) {
          yr <- ys[r, ]
          valid <- yr >= 0
          if (any(yr[valid] == 1)) any_det_i <- TRUE
          log_prod_1mp <- log_prod_1mp + sum(valid) * log1p(-p[[s]][r])
        }
      }
      z[i] <- if (any_det_i) 1 else {
        prod_1mp <- exp(log_prod_1mp)
        psi[i] * prod_1mp / (psi[i] * prod_1mp + (1 - psi[i]))
      }
    }
  } else {
    z <- psi
  }

  list(psi = psi, p = p, z = z)
}

# Forward-backward (HMM smoothing) state posterior P(z_{i,t} = 1 | y_{i,1:T}) for
# a dynamic (MacKenzie et al. 2003) occupancy fit. The forward filter is the same
# recursion the likelihood evaluates (src/dyn_occ_likelihood.h); the backward pass
# folds in the future detection history so each season's state is conditioned on
# the whole series, not just the marginal occupancy probability. Returns an
# [n_sites x n_seasons] matrix. Detection is indexed per (site, season) and
# colonization / extinction per (site, interval), so a season-varying detection
# covariate ([n_sites x T]) or an interval-varying transition covariate ([n_sites
# x (T-1)]) is honoured; constant arms broadcast a single value across the
# periods, matching the engine.
.tobs_dynamic_smoothed_z <- function(model, means, pi_list) {
  n_sites   <- model$n_sites
  T_seasons <- model$n_seasons
  n_int     <- T_seasons - 1L

  X <- model$X_processes
  off <- cumsum(c(0L, vapply(pi_list, function(pp) pp$p, integer(1))))
  beta_psi1 <- means[off[1] + seq_len(pi_list[[1]]$p)]
  beta_p    <- means[off[2] + seq_len(pi_list[[2]]$p)]
  beta_gam  <- means[off[3] + seq_len(pi_list[[3]]$p)]
  beta_eps  <- means[off[4] + seq_len(pi_list[[4]]$p)]

  psi1  <- plogis(as.vector(X[[1]] %*% beta_psi1))
  # Per-(site, period) rate matrices: a long-form design (season / interval
  # varying) flattens site-major period-minor and is reshaped byrow; a per-site
  # design broadcasts the single value across the periods.
  ep <- as.vector(X[[2]] %*% beta_p)
  p_mat <- if (isTRUE(model$det_season_varying))
    matrix(plogis(ep), n_sites, T_seasons, byrow = TRUE)
  else matrix(plogis(ep), n_sites, T_seasons)
  eg <- as.vector(X[[3]] %*% beta_gam)
  gam_mat <- if (isTRUE(model$col_season_varying))
    matrix(plogis(eg), n_sites, n_int, byrow = TRUE)
  else matrix(plogis(eg), n_sites, n_int)
  ee <- as.vector(X[[4]] %*% beta_eps)
  eps_mat <- if (isTRUE(model$ext_season_varying))
    matrix(plogis(ee), n_sites, n_int, byrow = TRUE)
  else matrix(plogis(ee), n_sites, n_int)

  y <- model$y  # [n_sites x max_visits x n_seasons]
  z <- matrix(NA_real_, n_sites, T_seasons)

  for (i in seq_len(n_sites)) {
    # Per-season emission likelihood under each state, and a hard-detection mask.
    em <- matrix(1, T_seasons, 2L)  # columns: state 0 (unocc), state 1 (occ)
    for (t in seq_len(T_seasons)) {
      p_it <- p_mat[i, t]
      raw <- y[i, , t]
      raw <- raw[!is.na(raw) & raw >= 0]
      if (length(raw) == 0L) {
        em[t, ] <- c(1, 1)  # no visits: uninformative
      } else if (any(raw == 1)) {
        # A detection rules out the unoccupied state.
        em[t, 1L] <- 0
        em[t, 2L] <- prod(p_it^raw * (1 - p_it)^(1 - raw))
      } else {
        em[t, 1L] <- 1                       # unoccupied -> all non-detections
        em[t, 2L] <- prod(1 - p_it)^length(raw)
      }
    }

    # Per-interval transition matrices Tr_t[a, b] = P(z_{t+1}=b-1 | z_t=a-1).
    Tr_of <- function(iv) matrix(c(1 - gam_mat[i, iv], eps_mat[i, iv],
                                   gam_mat[i, iv],     1 - eps_mat[i, iv]), 2L, 2L)

    # Forward filtering (scaled). Step t-1 -> t uses interval (t - 1)'s rates.
    fwd <- matrix(0, T_seasons, 2L)
    prior <- c(1 - psi1[i], psi1[i])
    a <- prior * em[1L, ]; a <- a / sum(a); fwd[1L, ] <- a
    if (T_seasons > 1L) {
      for (t in 2L:T_seasons) {
        pred <- as.vector(t(Tr_of(t - 1L)) %*% fwd[t - 1L, ])
        a <- pred * em[t, ]; a <- a / sum(a); fwd[t, ] <- a
      }
    }

    # Backward smoothing (Rauch-Tung-Striebel style for discrete HMM). The
    # transition at backward step t is interval t (seasons t -> t+1).
    sm <- matrix(0, T_seasons, 2L)
    sm[T_seasons, ] <- fwd[T_seasons, ]
    if (T_seasons > 1L) {
      for (t in (T_seasons - 1L):1L) {
        Tr <- Tr_of(t)
        pred <- as.vector(t(Tr) %*% fwd[t, ])  # P(z_{t+1} | y_{1:t})
        ratio <- ifelse(pred > 0, sm[t + 1L, ] / pred, 0)
        sm[t, ] <- fwd[t, ] * as.vector(Tr %*% ratio)
        s <- sum(sm[t, ]); if (s > 0) sm[t, ] <- sm[t, ] / s
      }
    }
    z[i, ] <- sm[, 2L]
  }
  z
}

# Logit-arm probability draws at a design matrix X.0: plogis(X.0 %*% beta) for
# every posterior draw, returned as [n_draws x nrow(X.0)]. `offset` is where the
# arm's `p` coefficients start in the packed draw row -- 0 for the occupancy
# arm, p_occ for detection. Used by predict.tobs_fit (design-matrix mode),
# predict.tobs_stack (stacked predictive) and the spOccupancy-compatible
# `$psi.samples` / `$p.samples` accessors; kept in one place so they share the
# same parameterization.
.tobs_psi_draws <- function(draws, X.0, p_occ, offset = 0L) {
  beta <- draws[, offset + seq_len(p_occ), drop = FALSE]
  plogis(.tobs_add_re_offset(beta %*% t(X.0), X.0))
}

# Add the per-row group effects a `newdata` design carries
# (`attr(X, "re_offset")`, .tobs_predict_design()) to a [draws x rows] linear
# predictor. A design without them is returned unchanged.
.tobs_add_re_offset <- function(eta, X) {
  off <- attr(X, "re_offset")
  if (is.null(off)) eta else sweep(eta, 2L, off, "+")
}

#' Residuals from occupancy model
#'
#' One contract for every family: a list with `occ`, the STATE-level residual
#' series (per site, or per site and season for a multi-season family), and
#' `det`, the OBSERVATION-level series (per visit / pass / distance bin). A
#' family carrying only one of the two levels fills that one and leaves the
#' other `NULL`; nothing returns a bare matrix, so a caller reading `$occ` gets
#' the state residual or `NULL`, never an error.
#'
#' @param object A `tobs_fit` object.
#' @param type One of `"deviance"` (default), `"pearson"`, or `"response"`.
#' @param ... Ignored.
#' @return A list with `occ` (state-level) and `det` (observation-level)
#'   residuals, either of which may be `NULL` for a family that has no such
#'   level. A model type with no registered handler is an error naming it.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' res <- residuals(fit, type = "pearson")
#' str(res)
#' }
#' @export
residuals.tobs_fit <- function(object, type = c("deviance", "pearson", "response"), ...) {
  type <- match.arg(type)
  mt   <- object$model$model_type %||% NA_character_
  fn   <- if (!is.na(mt)) .tobs_s3_handler("residuals", mt, .TOBS_RESIDUALS_ALIAS)
  if (is.null(fn)) {
    stop(sprintf(paste0("residuals() has no handler registered for model type ",
                        "'%s'. Register `.tobs_residuals_%s()` (or an alias in ",
                        "`.TOBS_RESIDUALS_ALIAS` onto a family that scores its ",
                        "response the same way)."),
                 if (is.na(mt)) "<none>" else mt,
                 if (is.na(mt)) "<type>" else mt), call. = FALSE)
  }
  res <- fn(object, type)
  # The contract is checked at the one door every family passes through, so a
  # handler returning the wrong shape fails here rather than downstream in a
  # `tryCatch` that reads the failure as "this family has no residual".
  if (!is.list(res) || !all(names(res) %in% c("occ", "det"))) {
    stop(sprintf(paste0("`.tobs_residuals_%s()` must return list(occ = , det = ); ",
                        "it returned %s."), mt,
                 if (is.list(res)) paste0("a list named ",
                                          paste(names(res), collapse = "/"))
                 else paste0("a ", class(res)[[1L]])), call. = FALSE)
  }
  # A handler that has no occupancy/state residual to give says so with
  # `occ = NULL`; one that returns a zero-length placeholder (fitted() missing
  # the field it read) is a bug in the handler, not "no residual" -- fail here
  # rather than answering `numeric(0)`.
  if (!is.null(res$occ) && length(res$occ) == 0L) {
    stop(sprintf(paste0("`.tobs_residuals_%s()` returned a zero-length `occ`; ",
                        "either give it a residual or return `occ = NULL`."),
                 mt), call. = FALSE)
  }
  res
}

# Model types scored by another family's residual handler.
.TOBS_RESIDUALS_ALIAS <- c(
  # The community occupancy families share one state-level surface.
  ms_occu = "ms_community", ms_dyn_occu = "ms_community",
  ms_int_occu = "ms_community",
  # The spatial-factor community cover fit is scored on the same arms as its
  # non-spatial twin, off whichever fitted() surface the fit carries.
  ms_occu_cover_spatial = "ms_occu_cover")

# The state-level residual of an observed 0/1 occupancy indicator against a
# fitted state probability is `.tobs_resid_binary()` (R/community_methods.R) --
# the single-species families below score their state arm with the same three
# forms the community families do.

# residuals() for a single-season occupancy fit: the smoothed state posterior
# against the ever-detected indicator (site level), and each visit's detection
# against `z * p` (visit level).
.tobs_residuals_single <- function(object, type) {
  model    <- object$model
  fit_vals <- fitted(object)
  y        <- model$y
  z_obs    <- apply(y, 1, function(row) as.integer(any(row[row >= 0] == 1)))
  occ_resid <- .tobs_resid_binary(z_obs, fit_vals$z, type)

  p_hat <- fit_vals$p
  det_resid <- matrix(NA_real_, nrow(y), ncol(y))
  seen <- !is.na(y) & y >= 0
  expected <- matrix(fit_vals$z * p_hat, nrow(y), ncol(y))
  det_resid[seen] <- .tobs_resid_binary(y[seen], expected[seen], type)
  list(occ = occ_resid, det = det_resid)
}

# residuals() for a dynamic (multi-season) occupancy fit: the per-(site, season)
# smoothed state against that season's ever-detected indicator. A season with no
# valid visit has no observed state, so it stays NA.
.tobs_residuals_dynamic <- function(object, type) {
  model <- object$model
  y     <- model$y
  n_sites <- dim(y)[1]; T_seasons <- dim(y)[3]
  z_obs <- matrix(NA_real_, n_sites, T_seasons)
  for (i in seq_len(n_sites)) for (t in seq_len(T_seasons)) {
    raw <- y[i, , t]; raw <- raw[!is.na(raw) & raw >= 0]
    if (length(raw)) z_obs[i, t] <- as.numeric(any(raw == 1))
  }
  list(occ = .tobs_resid_binary(z_obs, fitted(object)$z, type), det = NULL)
}

# residuals() for an int_occu() fit: the multi-source state posterior against
# the indicator that ANY source detected the site at ANY visit -- the same event
# `fitted()`'s own z branch conditions on. Detection residuals are per source
# with their own designs and site maps, so they are not one visit-level matrix
# and are left NULL.
.tobs_residuals_integrated <- function(object, type) {
  model <- object$model
  z_obs <- numeric(model$n_sites)
  for (s in seq_along(model$y_sources)) {
    ys  <- model$y_sources[[s]]
    map <- model$site_maps[[s]] + 1L
    det <- apply(ys, 1, function(row) any(row[row >= 0] == 1))
    for (r in seq_along(map)) if (isTRUE(det[[r]])) z_obs[map[[r]]] <- 1
  }
  list(occ = .tobs_resid_binary(z_obs, fitted(object)$z, type), det = NULL)
}

#' Simulate replicate datasets from the posterior
#'
#' Each replicate draws a parameter vector from the fit's posterior draws and
#' simulates the latent state and the response from it, so the replicates carry
#' parameter uncertainty.
#'
#' @param object A `tobs_fit` object.
#' @param nsim Number of simulated datasets (default 1).
#' @param seed Optional random seed. As for [stats::simulate()], a supplied
#'   seed is set for the call and the caller's random number stream is restored
#'   afterwards.
#' @param ... Must be empty.
#' @return A list of length `nsim`, one simulated response per element (named
#'   `sim_1`, `sim_2`, ...), each in the layout the family's `y` takes: a
#'   detection matrix, a `[sites x visits x seasons]` array, a list of source
#'   or species matrices, and so on. The list carries the `"seed"` attribute
#'   [stats::simulate()] specifies: the `.Random.seed` in force when `seed` is
#'   `NULL`, otherwise `seed` with its `RNGkind()` as the `"kind"` attribute.
#'   Every family returns this layout, whatever `nsim` is.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' y_rep <- simulate(fit, nsim = 2, seed = 1)
#' lapply(y_rep, colMeans)
#' }
#' @export
simulate.tobs_fit <- function(object, nsim = 1, seed = NULL, ...) {
  if (length(list(...))) {
    stop("simulate() on a tobs_fit takes no further arguments; got ",
         paste0("`", names(list(...)) %||% "?", "`", collapse = ", "), ".",
         call. = FALSE)
  }
  if (!is.numeric(nsim) || length(nsim) != 1L || !is.finite(nsim) || nsim < 1) {
    stop("`nsim` must be a single positive integer.", call. = FALSE)
  }
  nsim <- as.integer(nsim)
  key <- .tobs_simulate_key(object)
  fn  <- if (!is.na(key)) .tobs_s3_handler("simulate", key)
  if (is.null(fn)) {
    stop("simulate() has no handler registered for '", key, "'. Register ",
         "`.tobs_simulate_", key, "(object, nsim)` returning a list of nsim ",
         "responses.", call. = FALSE)
  }

  # The RNG protocol of stats:::simulate.lm.
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
  if (is.null(seed)) {
    rng_state <- get(".Random.seed", envir = globalenv())
  } else {
    caller <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", caller, envir = globalenv()))
    set.seed(seed)
    rng_state <- structure(seed, kind = as.list(RNGkind()))
  }

  sims <- fn(object, nsim)
  if (!is.list(sims) || is.data.frame(sims) || length(sims) != nsim) {
    stop("`.tobs_simulate_", key, "()` must return a list of ", nsim,
         " simulated responses.", call. = FALSE)
  }
  names(sims) <- paste0("sim_", seq_len(nsim))
  attr(sims, "seed") <- rng_state
  sims
}

# The handler a fit simulates through: its model type, or for a multi-arm fit
# (which records none) its family.
.tobs_simulate_key <- function(object) {
  if (inherits(object, "tobs_multiarm_fit")) {
    return(if (inherits(object, "occu_categorical_fit")) "occu_categorical"
           else "cover")
  }
  object$model$model_type %||% NA_character_
}

# One posterior draw per replicate, sampled with replacement.
.tobs_simulate_draw_rows <- function(object, nsim) {
  object$draws[sample.int(nrow(object$draws), nsim, replace = TRUE), , drop = FALSE]
}

# A detection grid replicate: an observed cell (0/1) is redrawn as
# Bernoulli(prob), an unsurveyed cell keeps its NA / -1 marker.
.tobs_simulate_detections <- function(y, prob) {
  seen <- !is.na(y) & y >= 0
  out <- y
  out[seen] <- stats::rbinom(sum(seen), 1L, prob[seen])
  storage.mode(out) <- "integer"
  out
}

# The dyn_occu() generator: season-1 occupancy, then the colonization /
# extinction chain (each interval draws an extinction and a colonization event
# at every site, the site's state picking which applies), then per-visit
# detections site by site and season by season at the visit pattern of
# `model$y` (NA / -1 = no visit, kept as marked). theta = list(psi1, p, gam,
# eps): the season-1 occupancy per site, the detection probability per
# (site, season), and the colonization / extinction probability per
# (site, interval).
.tobs_gen_dynamic <- function(model, theta) {
  y <- model$y
  n <- dim(y)[1L]; J <- dim(y)[2L]; Tn <- dim(y)[3L]
  z <- matrix(0L, n, Tn)
  z[, 1L] <- stats::rbinom(n, 1L, theta$psi1)
  for (t in seq_len(Tn - 1L)) {
    ext <- stats::rbinom(n, 1L, theta$eps[, t])
    col <- stats::rbinom(n, 1L, theta$gam[, t])
    z[, t + 1L] <- z[, t] * (1L - ext) + (1L - z[, t]) * col
  }
  out <- y
  for (i in seq_len(n)) for (t in seq_len(Tn)) {
    seen <- which(!is.na(y[i, , t]) & y[i, , t] >= 0)
    if (length(seen))
      out[i, seen, t] <- stats::rbinom(length(seen), 1L, z[i, t] * theta$p[i, t])
  }
  storage.mode(out) <- "integer"
  structure(out, latent = z)
}

# dyn_occu() theta from row `s` of a draw matrix `D`. A season- or
# interval-varying arm's long-form design is site-major, period-minor
# (`.tobs_period_arm_design()`), so it reshapes byrow; a per-site arm is
# constant over periods.
.tobs_dynamic_theta <- function(model, D, s) {
  n <- model$n_sites; Tn <- model$n_seasons
  arm <- function(k, n_per, sv)
    matrix(stats::plogis(.tobs_eta_draws(model, D[s, , drop = FALSE], k)),
           n, n_per, byrow = isTRUE(sv))
  list(psi1 = arm(1L, 1L, FALSE)[, 1L],
       p    = arm(2L, Tn, model$det_season_varying),
       gam  = arm(3L, Tn - 1L, model$col_season_varying),
       eps  = arm(4L, Tn - 1L, model$ext_season_varying))
}

.tobs_simulate_dynamic <- function(object, nsim) {
  d <- .tobs_simulate_draw_rows(object, nsim)
  .tobs_gen_replicates(object$model, nsim, function(s)
    .tobs_dynamic_theta(object$model, d, s), .tobs_gen_dynamic)
}

# The int_occu() generator: one shared occupancy state per site, detected by
# every source through its own detection probability at the rows its 0-based
# site map places there, row by row at the visit pattern of that source's
# `y_sources` matrix (NA / -1 = no visit, kept as marked). theta = list(psi,
# p): the occupancy per site and a per-source list of per-site detection
# probabilities.
.tobs_gen_integrated <- function(model, theta) {
  z <- stats::rbinom(model$n_sites, 1L, theta$psi)
  out <- lapply(seq_len(model$n_sources), function(k) {
    ys   <- model$y_sources[[k]]
    site <- model$site_maps[[k]] + 1L
    pr   <- z[site] * theta$p[[k]][site]
    o <- ys
    for (i in seq_len(nrow(ys))) {
      seen <- which(!is.na(ys[i, ]) & ys[i, ] >= 0)
      if (length(seen)) o[i, seen] <- stats::rbinom(length(seen), 1L, pr[i])
    }
    storage.mode(o) <- "integer"
    o
  })
  names(out) <- names(model$y_sources)
  structure(out, latent = z)
}

# int_occu() theta from row `s` of a draw matrix `D`.
.tobs_integrated_theta <- function(model, D, s) {
  Ds <- D[s, , drop = FALSE]
  list(psi = stats::plogis(as.vector(.tobs_eta_draws(model, Ds, 1L))),
       p = lapply(seq_len(model$n_sources), function(k)
         stats::plogis(as.vector(.tobs_eta_draws(model, Ds, 1L + k)))))
}

.tobs_simulate_integrated <- function(object, nsim) {
  d <- .tobs_simulate_draw_rows(object, nsim)
  .tobs_gen_replicates(object$model, nsim, function(s)
    .tobs_integrated_theta(object$model, d, s), .tobs_gen_integrated)
}

# The occu() generator, `cpp_simulate_single()`: the site occupancy states,
# then the detections site by site at the visit pattern of `model$y` (< 0 / NA
# = no visit). theta = list(beta, off_occ, off_det): the coefficient vector in
# the fit's draw layout (occupancy block, then detection block), the realised
# per-site offset on occupancy and the per-(site, visit) offset matrix on
# detection (NULL for none).
.tobs_gen_single <- function(model, theta) {
  p <- .tobs_arm_p(model, 2L)
  yint <- model$y
  yint[is.na(yint)] <- -1L
  storage.mode(yint) <- "integer"
  cpp_simulate_single(model$X_processes[[1L]], model$X_processes[[2L]],
                      as.numeric(theta$beta), .tobs_off_arg(theta$off_occ),
                      if (is.null(theta$off_det)) matrix(0, 0L, 0L)
                      else as.matrix(theta$off_det),
                      yint, p[1L], p[2L])
}

# simulate() for occu(): one posterior draw per replicate (the draw
# sample.int(n, 1) picks) with the fitted field offsets, then the family
# generator. A per-site detection offset applies at every visit of the site.
.tobs_simulate_single <- function(object, nsim) {
  model <- object$model
  off <- .tobs_arm_offsets(model, 2L)
  off_det <- if (!is.null(off[[2L]]))
    matrix(as.numeric(off[[2L]]), model$n_sites %||% nrow(model$y), ncol(model$y))
  .tobs_gen_replicates(model, nsim, function(i)
    list(beta = object$draws[sample.int(nrow(object$draws), 1L), ],
         off_occ = off[[1L]], off_det = off_det), .tobs_gen_single)
}

# `quantiles` states the credible levels a predictor reports, and it drives both
# the numbers and the column names through the two helpers below, so a column
# always states the level its values carry. The name is the level as a
# percentage on `stats::quantile()`'s own convention (0.025 -> `q2.5`,
# 0.5 -> `q50`, 0.05 -> `q5`).
.tobs_quantile_names <- function(quantiles)
  paste0("q", formatC(100 * quantiles, format = "fg", width = 1L, digits = 7L))

# `n` pins the length a fixed lower / middle / upper table needs; leave it NULL
# where the caller reports one column per level and any length is meaningful.
.tobs_check_quantiles <- function(quantiles, n = NULL, arg = "quantiles") {
  if (!is.numeric(quantiles) || !length(quantiles) || anyNA(quantiles)) {
    stop("`", arg, "` must be a numeric vector of probabilities, with no NA.",
         call. = FALSE)
  }
  shown <- paste(format(quantiles), collapse = ", ")
  if (any(quantiles <= 0 | quantiles >= 1)) {
    stop("`", arg, "` must lie strictly inside (0, 1); got ", shown, ".",
         call. = FALSE)
  }
  if (is.unsorted(quantiles, strictly = TRUE)) {
    stop("`", arg, "` must be strictly increasing, lowest level first; got ",
         shown, ".", call. = FALSE)
  }
  if (!is.null(n) && length(quantiles) != n) {
    stop("`", arg, "` must have length ", n, " here -- this table reports a ",
         "lower, a middle and an upper level -- and got ", length(quantiles),
         " (", shown, "). For an 80% interval pass c(0.1, 0.5, 0.9).",
         call. = FALSE)
  }
  as.numeric(quantiles)
}

# Posterior summary of an [n_draws x n_units] response-scale draw matrix: mean,
# sd, and one column per requested level, named from that level.
.tobs_quantile_df <- function(pr_draws, quantiles) {
  out <- data.frame(mean = colMeans(pr_draws),
                    sd = apply(pr_draws, 2L, stats::sd))
  qn <- .tobs_quantile_names(quantiles)
  for (i in seq_along(quantiles)) {
    out[[qn[i]]] <- unname(apply(pr_draws, 2L, stats::quantile, quantiles[i]))
  }
  attr(out, "quantiles") <- quantiles
  out
}

#' Predict from occupancy model
#'
#' Four modes:
#' - **In-sample**: `predict(fit)` returns fitted values.
#' - **State posterior / NA-response**: `predict(fit, type = "state")` returns
#'   the marginalised per-site occupancy posterior of a `"nested_laplace"` fit:
#'   the per-row eta posterior is a Gaussian mixture over the hyperparameter
#'   grid (per-cell fitted linear predictor and predictive variance), so `psi`
#'   is its Gauss-Hermite mean and `psi_lower` / `psi_upper` are the mixture-CDF
#'   quantiles -- a calibrated 95% credible interval, exact for every latent
#'   prior. Rows with `heldout = TRUE` are the INLA-style NA-response
#'   prediction targets (single-season sites whose detection history was
#'   all-missing), where occupancy is interpolated from the latent field rather
#'   than informed by detections.
#' - **Design-matrix**: `predict(fit, X.0 = ...)` predicts at new covariate values.
#' - **Terms-based**: `predict(fit, terms = "elev")` varies one covariate, others at mean.
#' - **Joint occu_cover**: for a `occu_cover` joint-coupled fit,
#'   `predict(fit, newdata, type = "occurrence" | "cover_cond" | "cover_exp" |
#'   "change")` samples the joint latent from the grid-integrated posterior
#'   (the outer-grid mixture via [tulpa::tulpa_posterior_draws()]) and
#'   marginalises every derived quantity per draw. `type = "change"` with
#'   `times = c(t1, ..., tK)` (K >= 2) returns a per-cell change table. Each
#'   quantity -- occupancy `psi`, conditional cover `cover_cond`, expected
#'   cover `cover_exp` -- has a level column per step (`psi_T1..psi_TK`, ...)
#'   carrying the posterior mean with `.sd` / `.lwr` / `.upr` at `level`, and a
#'   delta per step against `t1` (`delta_psi`, `delta_cover_cond`,
#'   `delta_cover_exp`) with `.lwr` / `.upr` and `.prob_pos`, the posterior
#'   probability `P(delta > 0)` per cell. The expected-cover change is split
#'   exactly into its occupancy- and abundance-driven parts
#'   (`delta_cover_from_occ`, `delta_cover_from_ab`), reported the same way.
#'   With two times the delta columns are unsuffixed; with K > 2 each carries
#'   `_T<k>`. Every step is evaluated on ONE draw set, so levels and deltas
#'   share a posterior and are jointly valid. A standalone `occu()` joint fit
#'   returns the same layout with occupancy only. The result is a
#'   `tobs_prediction` table (one row per cell) carrying per-unit `[cell x nsim]`
#'   draw matrices in `attr(, "draws")`; map it yourself, e.g.
#'   `left_join(cents, pr, by = "cell")` then
#'   `geom_tile(aes(x, y, fill = delta_psi))` (or `geom_sf()` on polygon cells).
#'   `type = "trajectory"` with `times = c(t1, ..., tK)` predicts occupancy
#'   `psi`, conditional cover `cover_cond` and expected cover `cover_exp` at
#'   each time, for any times the user chooses, as a long table with the
#'   posterior mean, median and `level` interval of each (one row per cell and
#'   time); `aggregate = TRUE` averages over the cells per draw and gives the
#'   overall trajectory, one row per time. All times share one draw set.
#' - **Community families**: `ms_occu()`, `ms_dyn_occu()`, `ms_int_occu()`,
#'   `ms_abun()`, `ms_distance()` and `ms_occu_cover()` predict per-species
#'   matrices `[rows x species]`, in-sample from `fitted()` and at `newdata`
#'   from the per-species coefficients. Each family answers to its own response
#'   types: `"occupancy"` / `"detection"` (`ms_occu`, `ms_dyn_occu`,
#'   `ms_int_occu`), `"abundance"` / `"detection"` (`ms_abun`),
#'   `"lambda"` / `"sigma"` (`ms_distance`), and `"occupancy"` /
#'   `"detection"` / `"cover_cond"` / `"cover_exp"` (`ms_occu_cover`). A
#'   fit carrying an areal field or a latent-factor loading is in-sample only,
#'   the field having no value at an unseen site.
#' - **Spatial-factor community**: for a reduced-rank spatial-factor
#'   `ms_occu_cover()` fit, `predict(fit, type = "occupancy" | "cover_cond" |
#'   "cover_exp")` returns the per-species per-cell posterior as a long table
#'   (one row per cell x species): `"occupancy"` gives `psi`, `"cover_cond"` the
#'   conditional cover mean `E[cover | present]`, `"cover_exp"` the unconditional
#'   expected cover `psi * E[cover | present]`, each with a `_median` and a
#'   `_lower` / `_upper` interval. The maps are marginalised over the loading +
#'   field posterior, so a rare species borrows strength across the shared
#'   factors for a calibrated map. The latent fields are tied to the cell graph,
#'   so `X.0` / `newdata` prediction is not supported.
#'
#' @param object A `tobs_fit` object.
#' @param X.0 Optional design matrix for occupancy prediction.
#' @param type `"occupancy"` (default), `"detection"`, `"both"`, or `"state"`
#'   (nested-Laplace marginalised per-site psi, incl. held-out sites). For an
#'   `occu_cover` fit: `"occurrence"`, `"cover_cond"`, `"cover_exp"`,
#'   `"change"` or `"trajectory"`. `"detection"` / `"both"` on a `single`/`int_occu()` fit needs
#'   `X.det.0`.
#' @param X.det.0 Optional detection design for out-of-sample `"detection"` /
#'   `"both"` prediction on a `single`-season or [int_occu()] fit: a plain
#'   design matrix for a single-season fit, or
#'   a list of one design matrix per source (named by source, or in source
#'   order) for an `int_occu()` fit -- matching `fitted()$p`'s per-source
#'   shape. In-sample locations only: like the state-arm `svc()`/`spde()`
#'   surfaces, this does not krige a spatial detection field to unseen points.
#' @param quantiles Quantile levels for credible intervals: a strictly
#'   increasing length-3 vector (lower, middle, upper), each in (0, 1). The
#'   levels name the columns they fill, so `c(0.05, 0.5, 0.95)` reports
#'   `q5` / `q50` / `q95`, and the levels used travel on the returned table in
#'   `attr(, "quantiles")`.
#' @param terms Name of a single term to vary: one column of the predicted
#'   process's design matrix, every other column held at its column mean. A
#'   vector of more than one term is an error, since a second term would be
#'   held at its mean rather than grouped over its levels. For a grid over
#'   more than one covariate, build the design matrix and pass it as `X.0`.
#' @param n.points Number of prediction points per continuous term.
#' @param newdata data.frame of prediction units. For `occu_cover`: one row per
#'   field cell (or carrying a `cell` column mapping rows to field cells),
#'   defaulting to the training data. For the families predicting from a design
#'   matrix (`occu()`, `dyn_occu()`, `int_occu()`, `abun()`, `removal()`,
#'   `distance()`, `fp_occu()`, `dyn_abun()`): the covariates of the arm `type`
#'   selects, expanded through that arm's fitted formula (factor levels and
#'   transforms as fitted) in place of `X.0` / `X.det.0`; an `int_occu()`
#'   detection prediction expands it once per source. A random-effect term
#'   on the predicted arm whose grouping variable is a column of `newdata`
#'   adds each row's fitted group effect (its BLUP / posterior mean, times the
#'   slope covariate for a random slope); a level the fit did not see adds 0,
#'   the population mean. Without that column, and always through `X.0` /
#'   `X.det.0`, the prediction is population-level. Give `newdata` or
#'   `X.0` / `X.det.0` / `terms`, not both.
#' @param times `occu_cover` `type = "change"` / `"trajectory"`: numeric values
#'   of the time covariate. For `"change"`, at least two: `c(t1, t2)`
#'   differences one against the other, `c(t1, ..., tK)` differences every step
#'   against `t1`. For `"trajectory"`, one or more times to predict at, any
#'   values of the covariate (between or beyond the fitted times; beyond them the
#'   prediction follows the fitted time effect).
#' @param level `occu_cover` only: credible level for the interval columns
#'   (default 0.95).
#' @param nsim `occu_cover` only: number of joint posterior draws (default
#'   1000), or `"auto"` (`type = "trajectory"` on a joint nested-Laplace fit)
#'   to choose the count by Monte Carlo precision: draws are taken until the
#'   Monte Carlo standard error of every reported median and interval bound,
#'   over every unit, time and quantity, is at most `mc.tol` times that
#'   quantity's posterior SD, or `nsim.max` draws are reached. Each round
#'   redraws the whole table at the count the \eqn{1/\sqrt{n}} scaling
#'   projects, so memory is that of one run at the final count and all
#'   quantities share one draw set.
#' @param mc.tol `nsim = "auto"` only: the Monte Carlo standard error allowed
#'   on each reported median and bound, as a fraction of its posterior SD
#'   (default 0.05, about 2,900 draws for a Gaussian-shaped quantity at
#'   `level = 0.95`).
#' @param nsim.max `nsim = "auto"` only: the most draws to take (default
#'   10000).
#' @param mc.floor Trajectory only: the smallest posterior SD a Monte Carlo
#'   error is measured against, on the quantity's own scale (default 0.001).
#'   Where occupancy saturates near 0 or 1 its posterior SD goes to about 0,
#'   and an error relative to it would be unstable; the error is measured
#'   against `max(SD, mc.floor)` instead. `psi`, `cover_cond` and `cover_exp`
#'   are probabilities or cover fractions, so one floor serves all three.
#' @param draws `occu_cover` only: if `TRUE` (default), carry the per-unit
#'   `[cell x nsim]` draw matrices in `attr(, "draws")`.
#' @param time.col `occu_cover` only: name of the time covariate weighting the
#'   trend field / driving the change map; auto-resolved from the fit's stored
#'   trend weight when omitted.
#' @param weights `occu_cover` (and the joint `occu()` SVC route) only: pool
#'   several `newdata` rows into one prediction per cell. `newdata` then carries
#'   more than one row per `cell` (for example one row per habitat level), and
#'   `weights` gives each row's share of its cell, as a numeric vector with one
#'   entry per row or the name of a `newdata` column. Weights are normalised
#'   within each cell. Every quantity is pooled per posterior draw before it is
#'   summarised or differenced: occupancy, detection and expected cover are the
#'   weighted means of the rows, and conditional cover is the pooled expected
#'   cover divided by the pooled occupancy (the weighted mean of the rows'
#'   conditional cover when occupancy does not vary across them). The result
#'   has one row per cell, in order of first appearance, and a change map's
#'   occupancy and cover columns share one draw set. `NULL` (default) predicts
#'   each row on its own.
#' @param aggregate `type = "trajectory"` only: `FALSE` (default) returns one
#'   row per prediction unit and time; `TRUE` averages each quantity over the
#'   units per posterior draw first and returns one row per time (the overall
#'   trend, with its own interval).
#' @param ... Ignored.
#' @return Depends on mode. In-sample: `fitted()` result. `"state"`: a
#'   data.frame with `row`, `psi` (marginalised posterior mean), `psi_lower` /
#'   `psi_upper` (equal-tailed 95% credible interval; `NA` when the engine did
#'   not return per-cell predictive variance), and `heldout`. Design-matrix/
#'   terms: data.frame with estimate and CIs; `type = "detection"` on an
#'   `int_occu()` fit returns a named list of such data.frames (one per
#'   source), and `type = "both"` returns `list(occupancy = , detection = )`.
#'   `occu_cover`: a `tobs_prediction` table (one row per cell) with per-unit
#'   draw matrices in `attr(, "draws")`; `type = "trajectory"` a long table
#'   (`cell`, `time`, then `<q>_mean` / `_median` / `_lwr` / `_upr` for `psi`,
#'   `cover_cond` and `cover_exp`), one row per cell and time, or per time
#'   with `aggregate = TRUE`. A trajectory states its Monte Carlo precision in
#'   `attr(, "mc_se_max")` (the largest MC standard error of any reported
#'   median or bound, in posterior SDs) and `attr(, "nsim_used")`; under
#'   `nsim = "auto"` also `attr(, "mc_tol")` and `attr(, "nsim_capped")`
#'   (`TRUE` when `nsim.max` stopped the draws before `mc.tol` was met).
#'   `attr(, "mc_binding")` names the bound that sets `mc_se_max`: a one-row
#'   data frame with its `cell` (`NA` with `aggregate = TRUE`), `time`,
#'   `quantity`, `bound` (`"median"`, `"lwr"` or `"upr"`) and `mc_se`.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' pr <- predict(fit, type = "occupancy")
#' summary(pr$psi)
#' }
#' @export
predict.tobs_fit <- function(object, X.0 = NULL,
                                 type = c("occupancy", "detection", "both",
                                          "state"),
                                 quantiles = c(0.025, 0.5, 0.975),
                                 terms = NULL, n.points = 50L,
                                 newdata = NULL, times = NULL, level = 0.95,
                                 nsim = 1000L, draws = TRUE, time.col = NULL,
                                 X.det.0 = NULL, weights = NULL,
                                 aggregate = FALSE, mc.tol = 0.05,
                                 nsim.max = 10000L, mc.floor = 0.001, ...) {
  if (!is.null(weights) &&
      !identical(object$model$model_type, "occu_cover") &&
      !isTRUE(object$occu_only_joint)) {
    stop("predict(weights = ) pools newdata rows per cell and is supported for ",
         "occu_cover() fits and the joint occu() SVC route only; model type '",
         object$model$model_type %||% "unknown", "' does not take it.",
         call. = FALSE)
  }
  # Every family route below reports its interval at these levels, so they are
  # checked once here rather than reaching `quantile()` as an NA.
  quantiles <- .tobs_check_quantiles(quantiles, n = 3L)
  # `terms` names one design column, and every family reading it does so
  # through this generic, so validate here rather than in each fitter.
  if (!is.null(terms)) terms <- .tobs_predict_term(terms)
  # Several families return below without ever reading `terms`; say so instead
  # of handing back an in-sample fit that ignored it.
  if (!is.null(terms)) {
    mt <- object$model$model_type %||% ""
    if (mt %in% .TOBS_PREDICT_NO_TERMS)
      stop(sprintf(paste0("predict(terms = ) is not supported for model type ",
                          "'%s': its predictor varies covariates through %s. ",
                          "Build the grid you want and pass it there."),
                   mt,
                   if (mt %in% names(.TOBS_PREDICT_NEWDATA_TYPE)) "`newdata`"
                   else "`X.0`"),
           call. = FALSE)
  }
  # `predict(fit, some_df)` hands the frame over positionally as `X.0`.
  if (is.null(newdata) && is.data.frame(X.0)) {
    newdata <- X.0
    X.0 <- NULL
  }
  # N-mixture abundance: the response types are "abundance" / "detection", so
  # route before the occupancy-specific match.arg(type) rejects them.
  if (identical(object$model$model_type, "nmix") ||
      identical(object$model$model_type, "removal")) {
    nmix_type <- if (missing(type) || length(type) > 1L) "abundance" else type
    X.0 <- .tobs_predict_design(object, newdata, X.0, terms,
                                if (identical(nmix_type, "detection")) 2L else 1L)
    return(.tobs_predict_nmix(object, X.0 = X.0, type = nmix_type,
                              quantiles = quantiles, terms = terms,
                              n_points = n.points))
  }
  # Distance sampling: response types are "lambda" (abundance / density) and
  # "sigma" (detection scale); route before the occupancy match.arg(type).
  if (identical(object$model$model_type, "distance")) {
    dist_type <- if (missing(type) || length(type) > 1L) "lambda" else type
    X.0 <- .tobs_predict_design(object, newdata, X.0, terms,
                                if (identical(dist_type, "sigma")) 2L else 1L)
    return(.tobs_predict_distance(object, X.0 = X.0, type = dist_type,
                                  quantiles = quantiles))
  }
  # False-positive occupancy: response types are "psi" (occupancy) and "p11"
  # (true detection); route before the standard occupancy match.arg(type).
  if (identical(object$model$model_type, "fp_occu")) {
    fp_type <- if (missing(type) || length(type) > 1L) "psi" else type
    if (identical(fp_type, "occupancy")) fp_type <- "psi"
    if (identical(fp_type, "detection")) fp_type <- "p11"
    X.0 <- .tobs_predict_design(object, newdata, X.0, terms,
                                if (identical(fp_type, "p11")) 2L else 1L)
    return(.tobs_predict_fp_occu(object, X.0 = X.0, type = fp_type,
                                 quantiles = quantiles))
  }
  # Open N-mixture: response types are "lambda" (initial abundance) and "gamma"
  # (recruitment); route before the standard occupancy match.arg(type).
  if (identical(object$model$model_type, "dyn_abun")) {
    da_type <- if (missing(type) || length(type) > 1L) "lambda" else type
    if (identical(da_type, "abundance")) da_type <- "lambda"
    X.0 <- .tobs_predict_design(object, newdata, X.0, terms,
                                if (identical(da_type, "gamma")) 4L else 1L)
    return(.tobs_predict_dyn_abun(object, X.0 = X.0, type = da_type,
                                  quantiles = quantiles))
  }
  # Families predicting from `newdata` with their own response types, all
  # through `.tobs_predict_<model_type>(object, newdata =, type =)`. Each
  # names the type it reports when the caller did not choose one.
  nd_default <- .TOBS_PREDICT_NEWDATA_TYPE[object$model$model_type %||% ""]
  if (!is.na(nd_default)) {
    fn <- .tobs_s3_handler("predict", object$model$model_type,
                           .TOBS_MS_PREDICT_ALIAS)
    return(fn(object,
              newdata = .tobs_resolve_newdata(newdata, X.0),
              type = if (missing(type) || length(type) > 1L) unname(nd_default)
                     else type))
  }
  # occu_cover joint fit: the response types are occurrence / cover_cond /
  # cover_exp / change, so route before the occupancy match.arg(type) rejects
  # them. `newdata` (or the positional `X.0` when a data.frame) carries the
  # prediction units; `times` drives the change map. See ?predict.tobs_fit.
  if (identical(object$model$model_type, "occu_cover")) {
    oc_type <- if (missing(type) || length(type) > 1L) "occurrence" else type
    nd <- newdata
    if (is.null(nd) && is.data.frame(X.0)) nd <- X.0
    if (!is.null(.tobs_joint_fit(object))) {
      return(.tobs_predict_joint(object, newdata = nd, type = oc_type,
                                 times = times, level = level, nsim = nsim,
                                 draws = draws, time_col = time.col,
                                 weights = weights, aggregate = aggregate,
                                 mc.tol = mc.tol, nsim.max = nsim.max,
                                 mc.floor = mc.floor))
    }
    # Non-joint occu_cover() fit (laplace / nuts): there is no joint
    # nested-Laplace object for .tobs_predict_joint()'s trend-block bundle to
    # sample. In-sample (no newdata / X.0) reduces to fitted(), which already
    # folds in a sampled field or random effect; newdata prediction goes
    # through the coefficient-level draws `.tobs_occu_cover_components()`
    # already assembles for WAIC / fitted() (#351).
    if (is.null(nd)) {
      if (!is.null(weights)) {
        stop("predict(weights = ) pools `newdata` rows; pass `newdata` with a ",
             "`cell` column.", call. = FALSE)
      }
      return(fitted(object))
    }
    return(.tobs_predict_occu_cover_coef(object, nd, oc_type, level, nsim,
                                         weights = weights))
  }
  if (identical(object$model$model_type, "occu_multiscale_cover")) {
    if (!is.null(X.0) || !is.null(terms) || !is.null(newdata)) {
      stop("predict() for an occu_multiscale_cover() fit returns the in-sample ",
           "per-unit posterior; the areal field is tied to the cell graph, so ",
           "X.0 / newdata / terms prediction is not supported. Call ",
           "predict(fit, type = \"state\" / \"availability\" / \"detection\" / ",
           "\"cover\").", call. = FALSE)
    }
    oms_type <- if (missing(type) || length(type) > 1L) "state" else type
    return(.tobs_predict_occu_multiscale_cover(object, oms_type, level = level))
  }
  if (identical(object$model$model_type, "ms_occu_cover_spatial")) {
    # The latent fields are tied to the cell graph, so prediction is the
    # in-sample per-species per-cell posterior (calibrated psi / cover + a
    # central interval, marginalised over the loading + field posterior). New
    # covariate / cell prediction is not supported (no field at an unseen cell).
    if (!is.null(X.0) || !is.null(terms) || !is.null(newdata)) {
      stop("predict() for a spatial-factor ms_occu_cover() fit returns the ",
           "in-sample per-species per-cell posterior; the latent fields are ",
           "tied to the cell graph, so X.0 / newdata / terms prediction is not ",
           "supported. Call predict(fit, type = \"occupancy\" / \"cover_cond\" ",
           "/ \"cover_exp\").", call. = FALSE)
    }
    oc_type <- if (missing(type) || length(type) > 1L) "occupancy" else type
    return(.tobs_ms_ocs_predict_state(object, oc_type))
  }
  # The count GLMMs have a single response, so they take no `type`.
  # (`ms_count` covers jsdm() too -- one model class, bernoulli response.)
  if ((object$model$model_type %||% "NULL") %in% c("ms_count", "count")) {
    fn <- .tobs_s3_handler("predict", object$model$model_type)
    return(fn(object, newdata = .tobs_resolve_newdata(newdata, X.0)))
  }
  # Standalone occu() SVC fit rerouted through the joint direct-grid engine: the
  # occupancy psi / detection p / per-cell change carry the shared areal field, so
  # route field-aware prediction through the joint substrate (the occupancy-only
  # twin of the occu_cover joint predict). `newdata` (or the positional `X.0` when
  # a data.frame) carries the prediction units; `times` drives the change map.
  if (isTRUE(object$occu_only_joint)) {
    oc_type <- if (missing(type) || length(type) > 1L) "occupancy" else type
    nd <- newdata
    if (is.null(nd) && is.data.frame(X.0)) nd <- X.0
    return(.tobs_predict_occu_joint(object, newdata = nd, type = oc_type,
                                    times = times, level = level, nsim = nsim,
                                    draws = draws, time_col = time.col,
                                    weights = weights, aggregate = aggregate,
                                    mc.tol = mc.tol, nsim.max = nsim.max,
                                    mc.floor = mc.floor))
  }
  type <- match.arg(type)

  # State posterior / NA-response prediction (nested-Laplace only).
  if (type == "state") {
    if (!is.null(newdata) || !is.null(X.0) || !is.null(terms)) {
      stop("predict(type = \"state\") returns the in-sample per-site ",
           "posterior; it takes no `newdata` / `X.0` / `terms`. Use ",
           "type = \"occupancy\" to predict at new covariate values.",
           call. = FALSE)
    }
    sp <- object$state_posterior
    if (!is.null(sp)) return(sp)
    if (identical(object$method, "nested_laplace")) {
      stop("predict(type = \"state\") is unavailable for this nested-Laplace ",
           "fit: the engine returned no per-cell fitted predictor and the ",
           "latent field is not reconstructable from the modes alone (a mixed-",
           "scale prior such as bym2 on an older tulpa). Reinstall tulpa so ",
           "`tulpa_nested_laplace()` returns `fitted_eta`.", call. = FALSE)
    }
    stop("predict(type = \"state\") is available for method = ",
         "\"nested_laplace\" fits only (it reads the marginalised per-site psi ",
         "posterior the nested path stores).", call. = FALSE)
  }

  model <- object$model
  if (!is.null(newdata)) {
    if (type %in% c("occupancy", "both"))
      X.0 <- .tobs_predict_design(object, newdata, X.0, terms, 1L)
    if (type %in% c("detection", "both")) {
      if (!is.null(X.det.0)) {
        stop("predict(): give one of `newdata` or `X.det.0`, not both.",
             call. = FALSE)
      }
      X.det.0 <- if (identical(model$model_type, "integrated")) {
        n_src <- model$n_sources %||% (length(model$process_info) - 1L)
        stats::setNames(
          lapply(seq_len(n_src), function(s)
            .tobs_predict_design(object, newdata, NULL, terms, 1L + s)),
          vapply(seq_len(n_src), function(s) model$process_info[[1L + s]]$name,
                 character(1)))
      } else {
        .tobs_predict_design(object, newdata, NULL, terms, 2L)
      }
    }
  }

  # In-sample mode
  if (is.null(X.0) && is.null(X.det.0) && is.null(terms)) return(fitted(object))

  draws <- object$draws
  pi_list <- model$process_info

  # Terms-based mode
  if (!is.null(terms)) {
    return(predict_terms(object, terms, type, quantiles, n.points))
  }

  # Design-matrix mode
  n_draws <- nrow(draws)
  p_occ <- pi_list[[1]]$p

  want_occ <- type %in% c("occupancy", "both")
  want_det <- type %in% c("detection", "both")

  occ_out <- NULL
  if (want_occ) {
    if (is.null(X.0)) {
      stop("predict(type = \"", type, "\") needs X.0 (or newdata), the ",
           "occupancy design at the new points.", call. = FALSE)
    }
    if (ncol(X.0) != p_occ) {
      stop(sprintf("X.0 has %d columns but model has %d occupancy coefficients",
                   ncol(X.0), p_occ))
    }
    # Occupancy probability draws at the new design (shared with the ensemble
    # stacked-predictive path; see .tobs_psi_draws()).
    occ_out <- .tobs_quantile_df(.tobs_psi_draws(draws, X.0, p_occ), quantiles)
  }

  # Out-of-sample detection prediction: the design-matrix mode used to build
  # occupancy draws only, regardless of `type` -- silently ignoring a
  # "detection"/"both" request rather than answering it or erroring. `X_det.0`
  # is per-source for an int_occu() fit (a list matching fitted()$p's
  # per-source shape), a plain matrix otherwise. This is in-sample-location
  # prediction only, same as the occupancy design matrix mode above -- no
  # kriging to unseen field locations (the state-arm svc()/spde() limit already
  # documented).
  det_out <- NULL
  if (want_det) {
    if (is.null(X.det.0)) {
      stop("predict(type = \"", type, "\") needs X.det.0, the detection ",
           "design at the new points (a plain matrix, or a named list of ",
           "per-source matrices for an int_occu() fit).", call. = FALSE)
    }
    if (identical(model$model_type, "integrated")) {
      if (!is.list(X.det.0) || is.data.frame(X.det.0)) {
        stop("predict(type = \"", type, "\") on an int_occu() fit needs ",
             "X.det.0 as a list, one detection design matrix per source ",
             "(matching fitted()$p's per-source shape).", call. = FALSE)
      }
      n_src <- model$n_sources %||% (length(pi_list) - 1L)
      src_nm <- vapply(seq_len(n_src), function(s) pi_list[[1L + s]]$name,
                       character(1))
      if (is.null(names(X.det.0))) {
        if (length(X.det.0) != n_src) {
          stop(sprintf(
            "predict(): X.det.0 has %d unnamed entries but the fit has %d sources (%s); name each entry or supply exactly one per source in order.",
            length(X.det.0), n_src, paste(src_nm, collapse = ", ")))
        }
        src_off <- seq_len(n_src)
      } else {
        src_off <- match(src_nm, names(X.det.0))
        if (anyNA(src_off)) {
          stop("predict(): X.det.0 must name every source (",
               paste(src_nm, collapse = ", "), ").", call. = FALSE)
        }
      }
      off <- p_occ
      det_out <- vector("list", n_src)
      names(det_out) <- src_nm
      for (s in seq_len(n_src)) {
        pp <- pi_list[[1L + s]]
        Xs <- X.det.0[[src_off[s]]]
        if (ncol(Xs) != pp$p) {
          stop(sprintf(
            "X.det.0[[\"%s\"]] has %d columns but source %s has %d detection coefficients",
            src_nm[s], ncol(Xs), src_nm[s], pp$p))
        }
        det_out[[s]] <- .tobs_quantile_df(
          .tobs_psi_draws(draws, Xs, pp$p, offset = off), quantiles)
        off <- off + pp$p
      }
    } else {
      p_det <- pi_list[[2L]]$p
      if (ncol(X.det.0) != p_det) {
        stop(sprintf("X.det.0 has %d columns but model has %d detection coefficients",
                     ncol(X.det.0), p_det))
      }
      det_out <- .tobs_quantile_df(
        .tobs_psi_draws(draws, X.det.0, p_det, offset = p_occ), quantiles)
    }
  }

  if (identical(type, "occupancy")) return(occ_out)
  if (identical(type, "detection")) return(det_out)
  list(occupancy = occ_out, detection = det_out)
}

# `terms` names ONE column of the fitted design matrix to vary; every other
# column is held at its column mean. A second term could only be honoured the
# same way, at its own mean, which is a grid over one covariate reported as a
# grid over two. Grouping it instead (the ggeffects convention) is not
# expressible here: a factor's levels span several design columns, and this
# path sees column names, not model-frame variables. So a longer vector is
# rejected, and `X.0` carries any grid over more than one covariate.
.tobs_predict_term <- function(terms) {
  if (is.character(terms) && length(terms) == 1L && !is.na(terms)) return(terms)
  got <- if (!is.character(terms))
           paste0("a ", class(terms)[1L], " of length ", length(terms))
         else if (length(terms) == 0L) "an empty character vector"
         else paste0("[", paste(terms, collapse = ", "), "]")
  stop("predict(terms = ) varies one term: the name of a single column of ",
       "the predicted process's design matrix, with every other column held ",
       "at its mean. Got ", got, ". For a grid over more than one covariate, ",
       "build the design matrix yourself and pass it as `X.0` (one row per ",
       "prediction unit).", call. = FALSE)
}

# Terms-based prediction: the response over the range of one design column.
predict_terms <- function(object, terms, type, quantiles, n_points) {
  model <- object$model

  # This door reads the design off model$X_processes / model$process_info,
  # the layout the generic single-block observation families
  # (occu/dyn_occu/int_occu/fp_occu/abun/removal/distance/dyn_abun/ms_abun/
  # ms_distance) build. Families that store their design elsewhere (ms_occu's
  # X_occ/X_det, occu_multi's/t_occu's own per-arm designs) or carry no
  # `$model` at all (occu_categorical, the multiarm-S3 fits) got an empty
  # column here, `range()` of nothing, and `seq()` failed on infinite bounds
  # -- or, when `process_info` was NULL too, an empty `stop()` message.
  # Refuse by name instead of reaching either.
  if (is.null(model) || is.null(model$X_processes)) {
    stop(sprintf(paste0(
      "predict(type = \"terms\") / tobs_marginal_effect() reads the design ",
      "off model$X_processes, which this fit ('%s', model_type '%s') does ",
      "not carry. It is wired for occu, dyn_occu, int_occu, fp_occu, abun, ",
      "removal, distance, dyn_abun, ms_abun and ms_distance; community, ",
      "multi-species, categorical and cover-family fits keep their design ",
      "elsewhere and are not yet served by this door."),
      attr(object, "tobs_family")$name %||% "?",
      model$model_type %||% "?"), call. = FALSE)
  }

  draws <- object$draws
  pi_list <- model$process_info

  proc_idx <- if (type == "detection") 2 else 1
  if (proc_idx > length(model$X_processes) ||
      is.null(model$X_processes[[proc_idx]])) {
    stop(sprintf(paste0(
      "predict(type = \"terms\") / tobs_marginal_effect() has no design for ",
      "process %d on this fit ('%s', model_type '%s')."), proc_idx,
      attr(object, "tobs_family")$name %||% "?",
      model$model_type %||% "?"), call. = FALSE)
  }
  p_proc <- pi_list[[proc_idx]]$p
  X_orig <- model$X_processes[[proc_idx]]
  coef_names <- pi_list[[proc_idx]]$coef_names
  beta_offset <- if (proc_idx > 1) sum(vapply(pi_list[1:(proc_idx-1)], function(pi) pi$p, integer(1))) else 0

  # Also reached directly from tobs_marginal_effect(), so validate here too.
  term_var <- .tobs_predict_term(terms)
  quantiles <- .tobs_check_quantiles(quantiles, n = 3L)
  col_idx <- match(term_var, coef_names)
  if (is.na(col_idx)) {
    stop(sprintf("term '%s' not found in %s coefficients: %s",
                 term_var, pi_list[[proc_idx]]$name,
                 paste(coef_names, collapse = ", ")))
  }

  # Create prediction grid: vary term_var, hold others at mean
  x_range <- range(X_orig[, col_idx])
  x_grid <- seq(x_range[1], x_range[2], length.out = n_points)

  X_pred <- matrix(colMeans(X_orig), nrow = n_points, ncol = p_proc, byrow = TRUE)
  X_pred[, col_idx] <- x_grid

  # Predict from each draw, on the process's response scale (logit -> probability
  # for occupancy / detection, log -> intensity for abundance).
  link <- pi_list[[proc_idx]]$link %||% "logit"
  inv_link <- switch(link, logit = plogis, log = exp, identity = identity,
                     stop("predict_terms: unsupported link '", link, "'.",
                          call. = FALSE))
  n_draws <- nrow(draws)
  pred_draws <- matrix(NA_real_, n_draws, n_points)
  for (s in seq_len(n_draws)) {
    beta <- draws[s, beta_offset + seq_len(p_proc)]
    pred_draws[s, ] <- inv_link(as.vector(X_pred %*% beta))
  }

  # `estimate` is the posterior mean, so the middle level gets its own column
  # named from its value rather than being dropped.
  result <- data.frame(
    x = x_grid,
    estimate = colMeans(pred_draws),
    lower = unname(apply(pred_draws, 2L, stats::quantile, quantiles[1L])),
    upper = unname(apply(pred_draws, 2L, stats::quantile, quantiles[3L]))
  )
  result[[.tobs_quantile_names(quantiles)[2L]]] <-
    unname(apply(pred_draws, 2L, stats::quantile, quantiles[2L]))
  attr(result, "quantiles") <- quantiles
  attr(result, "term") <- term_var
  attr(result, "process") <- pi_list[[proc_idx]]$name
  class(result) <- c("tobs_prediction", "data.frame")
  result
}

#' @export
plot.tobs_prediction <- function(x, ...) {
  # occu_cover predictions are objects-only (a tidy table + per-unit draw
  # matrices in attr "draws"); the real map is one join away in the user's own
  # ggplot/sf. See ?predict.tobs_fit.
  if (!is.null(attr(x, "quantity"))) {
    q <- attr(x, "quantity")
    message("predict(occu_cover) returns a table (one row per cell) plus ",
            "per-unit draw matrices in attr(x, \"draws\"); join it to your ",
            "spatial geometry and map it yourself (geom_tile / geom_sf). ",
            "Quantity: ", q, ".")
    return(invisible(x))
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    plot(x$x, x$estimate, type = "l", ylim = range(c(x$lower, x$upper)),
         xlab = attr(x, "term"), ylab = attr(x, "process"),
         main = sprintf("Effect of %s on %s", attr(x, "term"), attr(x, "process")))
    polygon(c(x$x, rev(x$x)), c(x$lower, rev(x$upper)),
            col = rgb(0, 0, 0, 0.1), border = NA)
    return(invisible(x))
  }
  p <- ggplot2::ggplot(x, ggplot2::aes(x = .data$x, y = .data$estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.2) +
    ggplot2::geom_line() +
    ggplot2::labs(x = attr(x, "term"), y = attr(x, "process"))
  print(p)
  invisible(x)
}

#' Compute marginal effect of a covariate
#'
#' Returns the fitted response over the range of one covariate, holding the
#' others at their means, on the process's response scale (occupancy /
#' detection probability, or abundance intensity).
#' @param object A `tobs_fit` object.
#' @param covariate Name of covariate.
#' @param process `"occupancy"` (default), `"detection"`, or `"abundance"` (the
#'   state process of a count family, on the intensity scale).
#' @param n.points Number of prediction points (default 100).
#' @return A data.frame with covariate values and the predicted response.
#' @examples
#' \donttest{
#' sim <- simulate_abun(N = 100, J = 4, n.abund.covs = 2, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ abund_cov1 + abund_cov2, data = sim$data,
#'             family = abun(K.max = 50), detection = ~ det_cov1, y = sim$y,
#'             control = list(verbose = FALSE))
#' me <- tobs_marginal_effect(fit, "abund_cov1", process = "abundance")
#' head(me)   # estimate is on the abundance (lambda) scale, not a probability
#' }
#' @export
tobs_marginal_effect <- function(object, covariate,
                                 process = c("occupancy", "detection",
                                             "abundance"),
                                 n.points = 100L) {
  process <- match.arg(process)
  type <- switch(process,
                 detection = "detection",
                 abundance = "abundance",   # state process 1 on the log scale
                 "occupancy")
  predict_terms(object, terms = covariate, type = type,
                quantiles = c(0.025, 0.5, 0.975), n_points = n.points)
}

#' Estimate species richness from community model
#'
#' Per-site expected species richness `sum_s psi_{s,i}` with a posterior
#' credible interval propagated from the community-mean occupancy draws. For the
#' dynamic community family this is the first-season richness (from `psi1`).
#' @param object A `tobs_fit` object from a community occupancy model
#'   (`ms_occu()`, `ms_dyn_occu()`, or `ms_int_occu()`).
#' @return A data.frame with site-level richness estimates.
#' @examples
#' \donttest{
#' sim <- simulate_ms_occu(N = 40, J = 3, n.species = 5, seed = 1)
#' fit <- tobs(~ x, data = sim$data, family = ms_occu(), detection = ~ 1,
#'             y = sim$y, species = paste0("sp", 1:5),
#'             control = list(verbose = FALSE))
#' head(tobs_richness(fit))
#' }
#' @export
tobs_richness <- function(object) {
  if (!((object$model$model_type %||% "NULL") %in%
        c("ms_occu", "ms_dyn_occu", "ms_int_occu"))) {
    stop("tobs_richness() requires a community occupancy fit (ms_occu(), ",
         "ms_dyn_occu(), or ms_int_occu()).", call. = FALSE)
  }
  .tobs_richness_community(object)
}

# tidy, glance, ranef inherited from tulpa::tulpa_fit

#' Update and refit a tobs model
#'
#' Re-enters [tobs()] with the arguments the fit was originally built from
#' (`$tobs_call`, recorded by every family), so the refit keeps the fit's
#' family dispatcher, `method` and `control` instead of dropping to a bare
#' Laplace refit of the occupancy state alone. A name in `...` that is one of
#' [tobs()]'s own arguments (`formula`, `data`, `family`, `occurrence`,
#' `detection`, `positive`, `y`, `visits`, `method`, `priors`, `control`)
#' replaces that argument, as does a family argument the fit was built with
#' (`colonization`, `extinction`, `species`, ...); any other name (`n.iter`,
#' `seed`, `verbose`, ...) is merged into `control`, matching where the
#' recorded fit's own value for it lives.
#'
#' A replacement formula that contains `.` is read as [stats::update()] reads
#' it: the dot stands for the formula the fit was built with, so
#' `update(fit, formula = ~ . - x)` drops `x` and
#' `update(fit, detection = ~ . + effort)` adds `effort` to the detection
#' formula. A formula without a dot replaces the recorded one outright.
#'
#' @param object A `tobs_fit` object (built via [tobs()]).
#' @param ... Named arguments to override; see Details on where each lands.
#' @param evaluate If TRUE (default), refit the model. If FALSE, return the
#'   unevaluated `tobs()` call.
#' @return Updated `tobs_fit` object (or an unevaluated call if `evaluate =
#'   FALSE`).
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' fit0 <- update(fit, formula = ~ 1)
#' coef(fit0)
#' update(fit, formula = ~ . - occ_cov1, evaluate = FALSE)$formula
#' }
#' @export
update.tobs_fit <- function(object, ..., evaluate = TRUE) {
  call_args <- object$tobs_call
  if (is.null(call_args)) {
    stop("update() needs the arguments the fit was built from (`$tobs_call`), ",
         "which this fit does not carry -- it either was not produced by ",
         "tobs(), or predates this field. Refit with tobs() directly.",
         call. = FALSE)
  }

  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || !all(nzchar(names(dots))))) {
    stop("update(): every argument must be named, as in ",
         "`update(fit, formula = ~ 1)`; an unnamed argument has no tobs() ",
         "argument to replace.", call. = FALSE)
  }
  # `occurrence` is tobs()'s other name for `formula`, the name it is recorded
  # under.
  names(dots)[names(dots) == "occurrence"] <- "formula"
  top_level <- c("formula", "data", "family", "detection", "positive", "y",
                "visits", "method", "priors", "control")
  args <- call_args
  for (nm in names(dots)) {
    if (nm %in% top_level || nm %in% names(call_args)) {
      args[[nm]] <- .tobs_update_formula(call_args[[nm]], dots[[nm]],
                                         call_args$data)
    } else {
      # Not one of tobs()'s own arguments: a sampler / fitter control knob
      # (n.iter, n.warmup, seed, verbose, ...) merges into `control`, the slot
      # the recorded fit's own value for it lives in -- a bare
      # `update(fit, n.iter = 50)` then reaches the sampler this fit actually
      # used rather than a Laplace refit that ignores it (#335).
      args$control[[nm]] <- dots[[nm]]
    }
  }

  if (!evaluate) return(as.call(c(list(quote(tobs)), args)))
  do.call(tobs, args)
}

# The value update() stores for a replaced argument. A formula that contains
# `.` is merged into the recorded formula by stats::update.formula(), which
# reads the dot as the recorded formula's terms; anything else (a formula
# without a dot, a per-source list of formulas, a non-formula argument, or an
# argument the fit did not record as a formula) replaces the recorded value. A
# dot in the recorded formula itself stands for the columns of the recorded
# `data` and is expanded to them first.
#
# A tobs() formula usually has no response, so a `. ~` left-hand side stands
# for nothing and is dropped. update.formula() rebuilds the formula from its
# term labels and parenthesises every label that holds a `|`, which a random-
# effect bar needs and a term call such as spatial(~ 1 + w || cell) does not;
# those calls are unwrapped so the term parsers see them as written.
.tobs_update_formula <- function(old, new, data = NULL) {
  if (!(inherits(new, "formula") && inherits(old, "formula") &&
        "." %in% all.vars(new))) {
    return(new)
  }
  if (length(old) == 2L && length(new) == 3L && identical(new[[2L]], quote(.))) {
    new <- new[-2L]
  }
  if ("." %in% all.vars(old) && is.data.frame(data)) {
    old <- stats::formula(stats::terms(old, data = data))
  }
  out <- stats::update.formula(old, new)
  rhs <- length(out)
  out[[rhs]] <- .tobs_unwrap_term_calls(out[[rhs]])
  out
}

# Remove the parentheses around a term that is a call other than a bar, walking
# the sum of terms on a formula's right-hand side.
.tobs_unwrap_term_calls <- function(expr) {
  if (!is.call(expr)) return(expr)
  head <- expr[[1L]]
  if (identical(head, quote(`+`)) || identical(head, quote(`-`))) {
    expr[-1L] <- lapply(as.list(expr)[-1L], .tobs_unwrap_term_calls)
    return(expr)
  }
  if (identical(head, quote(`(`))) {
    inner <- expr[[2L]]
    is_bar <- is.call(inner) && (identical(inner[[1L]], quote(`|`)) ||
                                 identical(inner[[1L]], quote(`||`)))
    if (is.call(inner) && !is_bar) return(.tobs_unwrap_term_calls(inner))
  }
  expr
}

# Model types whose response is a site-by-visit grid with a site-level state
# design, which is what the pre-fit checks below read. Everything else (a
# multi-season array, a per-source list, a species stack, a binned or
# cross-classified response) needs its own naive-occupancy and replication
# summaries rather than these.
.TOBS_CHECK_ID_TYPES <- c("single", "nmix", "removal", "fp_occu")

#' Check model identifiability
#'
#' Diagnostics for potential identifiability issues. Checks for confounded
#' covariates, low detection or detection-free sites, and sparse replication.
#'
#' Applies to the families whose response is a site-by-visit grid:
#' [occu()], [abun()], [removal()] and [fp_occu()]. On any other family the
#' pre-fit checks are reported as not applicable rather than silently skipped
#' -- an empty `issues` on a family the checks never ran on is not a clean bill
#' of health. The post-fit sampler checks apply to any NUTS fit.
#'
#' @param model A `tobs_model` object (before fitting).
#' @param fit Optional `tobs_fit` object (for post-fit diagnostics).
#' @return A list with `identifiable`, the `issues` messages, and
#'   `prefit_checked` (`FALSE` where the family carries no site-by-visit grid).
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' chk <- tobs_check_id(fit$model, fit)
#' chk$identifiable
#' }
#' @export
tobs_check_id <- function(model, fit = NULL) {
  issues <- character()

  if (!inherits(model, "tobs_model")) {
    stop("model must be a tobs_model object")
  }

  mt <- model$model_type %||% NA_character_
  prefit <- isTRUE(mt %in% .TOBS_CHECK_ID_TYPES) &&
            is.matrix(model$y) && length(model$X_processes)

  # Pre-fit checks
  if (prefit) {
    y <- model$y
    n_sites <- nrow(y)
    max_visits <- ncol(y)

    # Naive occupancy
    # `> 0` rather than `== 1`: on a count or multistate grid the analogue of
    # "detected here" is a nonzero entry, and on a 0/1 grid the two agree.
    n_detected <- sum(apply(y, 1, function(row) any(row[row >= 0] > 0)))
    naive_occ <- n_detected / n_sites
    if (naive_occ < 0.05) {
      issues <- c(issues, sprintf("Very low naive occupancy (%.1f%%). Model may struggle to estimate occupancy coefficients.", 100 * naive_occ))
    }
    if (naive_occ > 0.95) {
      issues <- c(issues, sprintf("Very high naive occupancy (%.1f%%). Little information to estimate occupancy effects.", 100 * naive_occ))
    }

    # Mean visits per site
    n_visits <- apply(y, 1, function(row) sum(row >= 0))
    if (mean(n_visits) < 2) {
      issues <- c(issues, sprintf("Very few visits per site (mean %.1f). Detection and occupancy may be confounded.", mean(n_visits)))
    }

    # Check for collinearity in occupancy covariates
    X_occ <- model$X_processes[[1]]
    if (ncol(X_occ) > 2) {
      cors <- cor(X_occ[, -1, drop = FALSE])
      high_cor <- which(abs(cors) > 0.8 & upper.tri(cors), arr.ind = TRUE)
      if (nrow(high_cor) > 0) {
        names_occ <- colnames(X_occ)[-1]
        for (k in seq_len(nrow(high_cor))) {
          issues <- c(issues, sprintf("High correlation (%.2f) between %s and %s.",
                                      cors[high_cor[k, 1], high_cor[k, 2]],
                                      names_occ[high_cor[k, 1]],
                                      names_occ[high_cor[k, 2]]))
        }
      }
    }
  }

  # Post-fit checks (NUTS only; Laplace fits carry NA sampler diagnostics)
  if (!is.null(fit) && inherits(fit, "tobs_fit") && identical(fit$method, "nuts")) {
    if (sum(fit$divergent) > 0) {
      issues <- c(issues, sprintf("%d divergent transitions. Consider increasing adapt_delta or reparameterizing.", sum(fit$divergent)))
    }
    if (mean(fit$accept_prob) < 0.5) {
      issues <- c(issues, sprintf("Low mean acceptance probability (%.2f). Model may be poorly specified.", mean(fit$accept_prob)))
    }
  }

  result <- list(
    identifiable   = length(issues) == 0,
    issues         = issues,
    prefit_checked = prefit
  )
  if (length(issues) > 0) {
    for (msg in issues) message("- ", msg)
  } else if (!prefit) {
    message("No identifiability issues detected in the sampler diagnostics. ",
            "The pre-fit checks (naive occupancy, replication, collinearity) ",
            "read a site-by-visit response grid, which the '", mt,
            "' family does not carry, so they did not run.")
  } else {
    message("No identifiability issues detected.")
  }
  invisible(result)
}

# ============================================================================
# spOccupancy $ compatibility accessor
# ============================================================================

#' Access spOccupancy-compatible fields from tobs fits
#'
#' Allows accessing spOccupancy-style fields (e.g., `$beta.samples`,
#' `$psi.samples`) on tobs_fit objects. Since tobs stores actual posterior
#' draws, this is a thin remapping layer.
#'
#' @param x A `tobs_fit` object.
#' @param name Field name to access.
#' @return The requested field value.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(~ occ_cov1, data = sim$data, family = occu(),
#'             detection = ~ det_cov1, y = sim$y, method = "laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' dim(fit$beta.samples)
#' dim(fit$alpha.samples)
#' }
#' @export
`$.tobs_fit` <- function(x, name) {
  # First check native fields
  val <- .subset2(x, name)
  if (!is.null(val)) return(val)

  model <- .subset2(x, "model")
  draws <- .subset2(x, "draws")
  pi_list <- if (!is.null(model)) model$process_info else NULL

  switch(name,
    # Occupancy fixed effect draws
    "beta.samples" = {
      if (is.null(pi_list)) return(NULL)
      p_occ <- pi_list[[1]]$p
      draws[, seq_len(p_occ), drop = FALSE]
    },

    # Detection fixed effect draws
    "alpha.samples" = {
      if (is.null(pi_list) || length(pi_list) < 2) return(NULL)
      p_occ <- pi_list[[1]]$p
      p_det <- pi_list[[2]]$p
      draws[, p_occ + seq_len(p_det), drop = FALSE]
    },

    # Occupancy probabilities (n_draws x n_sites), recomputed from the draws so
    # they carry the posterior uncertainty. Only families whose first process IS
    # occupancy have them; an abundance arm (lambda) yields NULL.
    "psi.samples" = {
      if (is.null(pi_list) || !identical(pi_list[[1]]$name, "psi")) return(NULL)
      .tobs_psi_draws(draws, model$X_processes[[1]], pi_list[[1]]$p)
    },

    # Latent occupancy state
    "z.samples" = {
      psi <- x$psi.samples
      if (!is.null(psi)) {
        matrix(rbinom(length(psi), 1, psi), nrow = nrow(psi))
      }
    },

    # Detection probabilities: the second arm's coefficients start after the
    # first arm's block in each draw row.
    "p.samples" = {
      if (is.null(pi_list) || length(pi_list) < 2) return(NULL)
      .tobs_psi_draws(draws, model$X_processes[[2]], pi_list[[2]]$p,
                      offset = pi_list[[1]]$p)
    },

    # Computation time
    "run.time" = .subset2(x, "elapsed"),

    # Not a compat field
    NULL
  )
}


# ============================================================================
# Spatial prediction at new locations
# ============================================================================

# The fitted spatial field a `tobs_fit` carries, and where its variance comes
# from. Two sources, in order of preference:
#
#   "draws" -- the sampled field columns of `fit$draws`, which the samplers name
#     `spatial_field[i]` on the areal path and `gp_w[i]` on the continuous-GP
#     path. These carry the field's posterior variance, so
#     the predicted spread includes it.
#   "point" -- `fit$spatial_field`, the posterior-mean surface the deterministic
#     backends report. It is a point estimate: it shifts every draw by the same
#     amount, so the predicted spread is the coefficients' alone.
#
# The two prefixes are the ones `src/occu_fit.cpp` actually emits. An SVC term's
# `svc_w[i,j]` columns are deliberately not matched: those are one surface per
# varying coefficient, not a single additive field, so summing them here would
# report a quantity the model does not have.
.tobs_spatial_field_source <- function(object) {
  idx <- grep("^spatial_field\\[|^gp_w\\[", colnames(object$draws))
  if (length(idx))
    return(list(kind = "draws", values = object$draws[, idx, drop = FALSE],
                n_nodes = length(idx)))
  f <- object$spatial_field
  if (!is.null(f) && length(f))
    return(list(kind = "point", values = as.numeric(f), n_nodes = length(f)))
  list(kind = "none", values = NULL, n_nodes = 0L)
}

# Coordinates for the fitted field's nodes, as an n_nodes x 2 matrix, or NULL
# when they cannot be resolved. A caller-supplied `node.coords` wins; otherwise
# the continuous terms (gp / multiscale_gp / svc) carry their own, stored
# flattened row-major by their constructors, so a bare vector is reshaped.
# Areal terms carry none, which is what NULL reports.
.tobs_spatial_node_coords <- function(object, node.coords, n_nodes) {
  co <- node.coords %||% object$spatial$coords
  if (is.null(co) || !length(co)) return(NULL)
  if (is.null(dim(co))) {
    if (length(co) != 2L * n_nodes) return(NULL)
    co <- matrix(as.numeric(co), ncol = 2L, byrow = TRUE)
  }
  co <- as.matrix(co)
  if (ncol(co) < 2L || nrow(co) != n_nodes) return(NULL)
  co
}

# The state-process formula of a fitted model. Every binder stores its arm
# formulas under `formulas`, state arm first and under that arm's own name
# (`occ` / `psi` / `state` / `lambda` / `mu`), matching `process_info[[1]]`.
# Callers key the design it expands to against that arm's `coef_names`, which is
# what catches a family whose order ever differed.
.tobs_state_formula <- function(model) {
  fs <- model$formulas
  if (is.null(fs) || !length(fs)) return(NULL)
  f <- fs[[1L]]
  if (inherits(f, "formula")) f else NULL
}

# Design matrix for an arm's formula at new data. The fitted model frame carries
# the factor levels and the `predvars` of any transform, so `poly()` / `scale()`
# / `factor()` re-evaluate on the basis the fit used rather than on whatever the
# new frame alone implies.
.tobs_newdata_design <- function(formula, fit_data, newdata) {
  tt <- stats::delete.response(stats::terms(formula))
  if (is.null(fit_data)) return(stats::model.matrix(tt, data = newdata))
  mf <- stats::model.frame(tt, data = fit_data)
  tt <- stats::terms(mf)
  stats::model.matrix(
    tt, stats::model.frame(tt, data = newdata,
                           xlev = stats::.getXlevels(tt, mf)))
}

# The design a design-matrix predictor reads, from whichever of `newdata` /
# `X.0` / `terms` the caller gave. `newdata` is expanded through arm
# `arm_idx`'s own fixed-effect formula (formulas, X_processes and process_info
# share one index on these families), so factor levels and transforms follow
# the fit. Random effects are not part of that formula; their contribution
# rides on the design as `attr(, "re_offset")` (.tobs_predict_re_offset()).
.tobs_predict_design <- function(object, newdata, X.0, terms, arm_idx) {
  if (is.null(newdata)) return(X.0)
  if (!is.null(X.0) || !is.null(terms)) {
    stop("predict(): give one of `newdata`, `X.0` or `terms`, not several.",
         call. = FALSE)
  }
  model <- object$model
  fml   <- model$formulas[[arm_idx]]
  proc  <- model$process_info[[arm_idx]]
  if (!inherits(fml, "formula") || is.null(proc)) {
    stop(sprintf(paste0("predict(newdata = ): this fit (model type '%s') ",
                        "stores no formula for arm %d, so `newdata` cannot be ",
                        "expanded into its design. Pass the design matrix as ",
                        "`X.0`."), model$model_type %||% "?", arm_idx),
         call. = FALSE)
  }
  if (!is.data.frame(newdata)) newdata <- as.data.frame(newdata)
  # A variable the fit read from its data but `newdata` lacks would otherwise
  # be looked up in the formula's environment, where a same-named object of
  # the wrong length can stand in for it.
  vars <- all.vars(stats::delete.response(stats::terms(fml)))
  miss <- setdiff(intersect(vars, names(model$data) %||% vars), names(newdata))
  if (length(miss)) {
    stop(sprintf("predict(newdata = ): `newdata` lacks the %s-arm covariate(s) %s.",
                 proc$name %||% "state", paste(miss, collapse = ", ")),
         call. = FALSE)
  }
  X <- .tobs_newdata_design(fml, model$data, newdata)
  if (nrow(X) != nrow(newdata)) {
    stop(sprintf(paste0("predict(newdata = ): `newdata` has %d rows but only ",
                        "%d have complete values for the %s-arm covariates."),
                 nrow(newdata), nrow(X), proc$name %||% "state"),
         call. = FALSE)
  }
  rownames(X) <- NULL
  X <- .tobs_match_coef_columns(X, proc, "newdata")
  attr(X, "re_offset") <- .tobs_predict_re_offset(object, newdata, arm_idx)
  X
}

# The group effects of the rows of `newdata` on arm `arm_idx` (#372). Every
# random-effect term on that arm whose grouping expression `newdata` can
# evaluate contributes, per row, the fitted effect of the row's level times the
# term's design value (1 for the intercept, the slope covariate otherwise); a
# level the fit did not see contributes 0, the population mean. NULL when no
# term applies, and the prediction is population-level.
.tobs_predict_re_offset <- function(object, newdata, arm_idx) {
  tabs <- Filter(function(t) arm_idx %in% attr(t, "process") &&
                   !is.null(attr(t, "group_expr")),
                 object$re_effects %||% list())
  off <- numeric(nrow(newdata)); used <- FALSE
  for (tab in tabs) {
    ex <- attr(tab, "group_expr")
    if (!all(all.vars(ex) %in% names(newdata))) next
    lev <- as.character(eval(ex, newdata, baseenv()))
    for (cn in unique(tab$term)) {
      rows <- tab$term == cn
      b <- tab$estimate[rows][match(lev, tab$level[rows])]
      b[is.na(b)] <- 0
      z <- if (identical(cn, "(Intercept)")) 1 else {
        if (is.null(newdata[[cn]])) {
          stop(sprintf(paste0("predict(newdata = ): `newdata` carries the ",
                              "grouping of a random slope on `%s` but not `%s`."),
                       cn, cn), call. = FALSE)
        }
        as.numeric(newdata[[cn]])
      }
      off <- off + b * z
    }
    used <- TRUE
  }
  if (used) off else NULL
}

# Pair an expanded design with an arm's coefficients BY NAME, so a covariate
# meets the coefficient of the same name rather than of the same position.
.tobs_match_coef_columns <- function(X, proc, arg) {
  nm <- proc$coef_names
  arm <- proc$name %||% "state"
  if (is.null(nm)) {
    if (ncol(X) != proc$p) {
      stop(sprintf(paste0("`%s` expands to %d design columns but the %s arm ",
                          "has %d coefficients."), arg, ncol(X), arm, proc$p),
           call. = FALSE)
    }
    return(X)
  }
  miss <- setdiff(nm, colnames(X))
  if (length(miss)) {
    stop(sprintf(paste0("`%s` expands to [%s], which does not cover the fitted ",
                        "%s design [%s]. Missing: %s."),
                 arg, paste(colnames(X), collapse = ", "), arm,
                 paste(nm, collapse = ", "), paste(miss, collapse = ", ")),
         call. = FALSE)
  }
  X[, nm, drop = FALSE]
}

# The state design at new locations: the user's covariate frame expanded through
# the fit's own state formula, then keyed to that arm's coefficient names.
.tobs_spatial_newdata_design <- function(model, newocc.covs, n_new, proc) {
  if (!is.data.frame(newocc.covs)) newocc.covs <- as.data.frame(newocc.covs)
  if (nrow(newocc.covs) != n_new) {
    stop(sprintf(paste0("tobs_predict_spatial: `newocc.covs` has %d rows and ",
                        "`newcoords` %d. Supply one covariate row per ",
                        "prediction location."), nrow(newocc.covs), n_new),
         call. = FALSE)
  }
  fml <- .tobs_state_formula(model)
  if (is.null(fml)) {
    stop("tobs_predict_spatial: the fit stores no state-process formula, so ",
         "`newocc.covs` cannot be expanded into the fitted design. Pass ",
         "`newocc.covs = NULL` to predict at the fitted covariate means.",
         call. = FALSE)
  }
  X <- .tobs_newdata_design(fml, model$data, newocc.covs)
  if (nrow(X) != n_new) {
    stop("tobs_predict_spatial: `newocc.covs` has missing values in the ",
         "state-process covariates, so the expanded design covers fewer rows ",
         "than `newcoords`.", call. = FALSE)
  }
  .tobs_match_coef_columns(X, proc, "newocc.covs")
}

# The state design with every covariate at its fitted mean. Zeros express that
# only for a centred design, so an uncentred fit is told to name the covariate
# values it wants rather than handed a prediction at an arbitrary point.
.tobs_spatial_mean_design <- function(model, n_new, p_occ) {
  X.0 <- matrix(0, n_new, p_occ)
  X.0[, 1L] <- 1
  if (p_occ == 1L) return(X.0)
  fml <- .tobs_state_formula(model)
  if (is.null(fml) || is.null(model$data)) {
    stop("tobs_predict_spatial: the fit stores no state-process formula and ",
         "data, so whether its covariates are centred cannot be established. ",
         "Pass `newocc.covs` naming the covariate values to predict at.",
         call. = FALSE)
  }
  mu <- colMeans(.tobs_newdata_design(fml, model$data, model$data))[-1L]
  off <- names(mu)[abs(mu) > 1e-8]
  if (length(off)) {
    stop(sprintf(paste0("tobs_predict_spatial: `newocc.covs = NULL` predicts ",
                        "at the fitted covariate means, and the state ",
                        "covariates [%s] are not centred, so an intercept-only ",
                        "design would predict at values the fit never saw. ",
                        "Pass `newocc.covs`, or centre those covariates."),
                 paste(off, collapse = ", ")), call. = FALSE)
  }
  X.0
}

#' Predict the state process at new spatial locations
#'
#' Generates state-process predictions at new coordinates, including the fitted
#' spatial field interpolated to those locations by inverse-distance weighting
#' over its five nearest nodes. The returned scale follows the family's
#' state-process link: occupancy probability for occupancy families, abundance
#' intensity (lambda) for the count families.
#'
#' The field is taken from the sampled field columns of `object$draws` when the
#' fit has them (the NUTS paths), so the reported `sd` and quantiles carry the
#' field's own posterior variance. On the deterministic backends
#' (`laplace` / `nested_laplace`) the draws hold only the coefficients, so the
#' posterior-mean surface in `object$spatial_field` is used instead: it enters
#' every draw as the same offset, and the reported spread is then the
#' coefficients' alone.
#'
#' A continuous term (`gp()`, `spde()`, `svc()`) carries the coordinates of its
#' own nodes, so nothing extra is needed. An areal term (`icar()`, `bym2()`,
#' `car()`) has graph nodes and no geometry, so interpolating it to a new point
#' is only defined once the nodes are placed: pass `node.coords`, one row per
#' element of `object$spatial_field`. Without it the call is an error rather
#' than a prediction that quietly drops the field.
#'
#' `newocc.covs` is expanded through the fit's own state-process formula and its
#' columns are then keyed to the fitted coefficient names, so the frame may hold
#' its covariates in any order and may carry factors, interactions and
#' transforms. It needs one row per row of `newcoords`.
#'
#' `newocc.covs = NULL` predicts at the fitted covariate MEANS, which the
#' intercept-plus-zeros design expresses only where the state covariates were
#' centred. A fit whose state design is not centred is an error rather than a
#' prediction at covariate values the caller did not choose.
#'
#' @param object A `tobs_fit` object fitted with a spatial component.
#' @param newcoords Matrix of new coordinates (n_new x 2).
#' @param newocc.covs Optional data.frame of state-process covariates at the new
#'   locations, one row per row of `newcoords`, on the scale and in the variables
#'   the fit's state formula names.
#' @param quantiles Quantile levels for credible intervals (default 0.025, 0.5,
#'   0.975). Strictly increasing, each in (0, 1); one column is reported per
#'   level, named from that level (`q2.5`, `q50`, `q97.5`).
#' @param node.coords Optional matrix of coordinates for the fitted field's
#'   nodes (n_nodes x 2), required for an areal field and ignored when the term
#'   already carries its own coordinates.
#' @return A data.frame with `mean`, `sd`, and one column per requested quantile
#'   level (on the response scale: occupancy probability or abundance
#'   intensity), carrying the levels used in `attr(, "quantiles")`.
#' @examples
#' \donttest{
#' sim <- simulate_occu(N = 30, J = 3, n.occ.covs = 1, seed = 1)
#' d   <- transform(sim$data, cell = seq_len(30))
#' adj <- matrix(0L, 30, 30)
#' adj[cbind(1:29, 2:30)] <- 1L
#' adj[cbind(2:30, 1:29)] <- 1L
#' fit <- tobs(~ occ_cov1 + icar(graph = adj, group.var = "cell"),
#'             data = d, family = occu(), detection = ~ 1, y = sim$y,
#'             method = "nested_laplace",
#'             control = list(verbose = FALSE, progress = FALSE))
#' # the chain graph's nodes placed at 1, ..., 30 on a line
#' tobs_predict_spatial(fit, newcoords = cbind(c(5.5, 20.5), 0),
#'                      newocc.covs = data.frame(occ_cov1 = c(0, 1)),
#'                      node.coords = cbind(1:30, 0))
#' }
#' @export
tobs_predict_spatial <- function(object, newcoords, newocc.covs = NULL,
                                 quantiles = c(0.025, 0.5, 0.975),
                                 node.coords = NULL) {
  if (is.null(object$spatial)) {
    stop("tobs_predict_spatial requires a model fitted with a spatial component", call. = FALSE)
  }
  quantiles <- .tobs_check_quantiles(quantiles)

  model <- object$model
  proc <- model$process_info[[1L]]
  p_occ <- proc$p
  n_new <- nrow(newcoords)

  X.0 <- if (is.null(newocc.covs)) {
    .tobs_spatial_mean_design(model, n_new, p_occ)
  } else {
    .tobs_spatial_newdata_design(model, newocc.covs, n_new, proc)
  }

  # Fixed effect prediction
  draws <- object$draws
  n_draws <- nrow(draws)

  eta_draws <- matrix(NA_real_, n_draws, n_new)
  for (s in seq_len(n_draws)) {
    beta <- draws[s, seq_len(p_occ)]
    eta_draws[s, ] <- as.vector(X.0 %*% beta)
  }

  # Interpolate the fitted field to the new locations (IDW over the k = 5
  # nearest nodes). Both the field values and the node coordinates are resolved
  # explicitly, and a field that cannot be placed is an error: silently
  # returning the fixed-effect-only prediction is indistinguishable from a fit
  # whose field is flat.
  fld <- .tobs_spatial_field_source(object)
  if (identical(fld$kind, "none"))
    stop("tobs_predict_spatial: the fit declares a spatial component but ",
         "carries no fitted field to interpolate (neither sampled field ",
         "columns in `draws` nor `spatial_field`).", call. = FALSE)

  fit_coords <- .tobs_spatial_node_coords(object, node.coords, fld$n_nodes)
  if (is.null(fit_coords))
    stop(sprintf(paste0("tobs_predict_spatial: the fitted %s field has %d ",
                        "nodes and no coordinates to place them at. An areal ",
                        "field's nodes are graph vertices, so supply ",
                        "`node.coords` (a %d x 2 matrix, one row per element ",
                        "of `fit$spatial_field`)."),
                 object$spatial$type %||% "spatial", fld$n_nodes, fld$n_nodes),
         call. = FALSE)

  # The IDW weights depend only on geometry, so build them once per new
  # location and apply them to every draw at once.
  k <- min(5L, nrow(fit_coords))
  W <- matrix(0, n_new, fld$n_nodes)
  for (i in seq_len(n_new)) {
    dists <- sqrt((fit_coords[, 1] - newcoords[i, 1])^2 +
                  (fit_coords[, 2] - newcoords[i, 2])^2)
    nn <- order(dists)[seq_len(k)]
    w  <- 1 / (dists[nn] + 1e-10)
    W[i, nn] <- w / sum(w)
  }
  eta_draws <- if (identical(fld$kind, "draws")) {
    eta_draws + tcrossprod(fld$values, W)          # per-draw field, real variance
  } else {
    sweep(eta_draws, 2L, as.numeric(W %*% fld$values), "+")  # point surface
  }

  # Apply the state process's inverse link so the returned scale is correct for
  # the family: occupancy (logit -> probability), abundance (log -> intensity).
  # Otherwise a count fit would silently report logit-of-log-lambda.
  link <- proc$link %||% "logit"
  inv_link <- switch(link,
    logit    = plogis,
    log      = exp,
    identity = identity,
    stop("tobs_predict_spatial: unsupported state-process link '", link, "'.",
         call. = FALSE))
  psi_draws <- inv_link(eta_draws)

  .tobs_quantile_df(psi_draws, quantiles)
}
