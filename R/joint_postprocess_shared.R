# =============================================================================
# joint_postprocess_shared.R -- the arm-count-agnostic spine of the joint
# direct-grid postprocess.
#
# `.occu_cover_jc_postprocess()` (3 arms: psi, p, pos) and
# `.occu_jc_postprocess()` (2 arms: psi, p) shape the same object out of the
# same engine return. Everything that does not mention the cover arm is the same
# computation in both: dropping non-converged outer-grid cells, the law-of-
# total-covariance (betas + field) block, the parameter-surface vcov, and the
# per-field split into the intercept field plus the trend fields. The helpers
# below carry that spine, so a correction to the reported joint posterior lands
# on both routes.
#
# Every helper takes the arms as data -- an index vector or a list of per-arm
# (idx, mean) pairs -- so the 2-arm and 3-arm callers differ only in what they
# pass.
# =============================================================================


# Outer-grid weights for a driver result that carries a `theta_grid` but no
# reconciled `weights` of its own (or whose `log_marginal` a caller has since
# adjusted). Each cell carries the prior mass of the node it sits at, the same
# rule the engine weights its own grids with, so a post-processor never falls
# back to weighing every node equally: on an evenly spaced grid the two agree,
# and on an uneven one the spacing is what differs.
#
# A driver result that already carries its cell measure (`fit$log_quad`, built by
# the engine from the axis specs it declared) is weighted by that measure. One
# without is measured from its grid: `fit$refining_axis` is the per-cell tag a
# refinement pass leaves (`""` for a declared cell, the axis name for a cell
# the pass added). A refined grid is still a tensor, but its declared levels
# fix the outer cell edges, so the tag goes with it; a grid without the tag
# (every in-tree fixed-grid driver) is measured as all declared. A `log_marginal`,
# measure or tag whose length does not match the grid is an error, never an
# unweighted softmax.
.tobs_grid_weights <- function(fit, what = "outer grid", log_marginal = NULL) {
  lm <- if (is.null(log_marginal)) fit$log_marginal else log_marginal
  lq <- fit$log_quad
  if (is.null(lq)) {
    lq <- tulpa::tulpa_grid_log_quad(tulpa::tulpa_theta_matrix(fit),
                                    refining = fit$refining_axis)
  }
  tulpa::tulpa_normalise_weights_safe(lm, what, log_quad = lq)
}


# Cells the engine's cheap-pass screen dropped, as indices into
# `fit$log_marginal`.
#
# The screen runs on the base tensor; the refinement and consistency passes
# append their cells afterwards, so the mask can be shorter than the grid it
# indexes. A shorter mask is padded (an appended cell was solved, never
# screened). Any other length is not alignable, and an unalignable mask claims
# nothing, so those cells stay in the non-convergence count rather than being
# excused by a guess.
.tobs_pruned_cells <- function(fit) {
  mask <- fit$prune_mask
  if (is.null(mask)) return(integer(0))
  mask <- as.logical(mask)
  n <- length(fit$log_marginal)
  if (length(mask) > n) return(integer(0))
  if (length(mask) < n) mask <- c(mask, rep(FALSE, n - length(mask)))
  which(mask)
}

# The outer-grid cells a posterior average runs over. A cell the engine pruned
# has weight 0 and reads NA in every per-cell matrix, so it has to leave the sum
# rather than enter it as 0 * NA.
.tobs_mass_cells <- function(w) which(is.finite(w) & w > 0)


# Outer-grid cells whose inner Newton converged, their softmax weights, and the
# reconciled `fit$weights`.
#
# Cells with a non-finite `log_marginal` hold NaN modes that would poison every
# weighted sum downstream; zero-mass cells stay represented in `fit$weights`, the
# moments just route around them. When the engine left NO usable weight (an
# unguarded upstream normalization collapses `fit$weights` to all NaN once any
# cell is non-finite) the sampler `tulpa_posterior_draws()` uses for predict /
# WAIC would find no positive-weight cell, so fall back to the same pure softmax
# the reported moments use and keep the two consistent. Untouched when the engine
# weights are already usable (every finite-grid fit).
#
# A cell the engine's cheap-pass screen (`control$prune`) dropped is never
# solved, so it holds the same non-finite `log_marginal` a failed inner Newton
# leaves. The two are distinguished by `fit$prune_mask`, which the engine emits
# only when it screened: a pruned cell was skipped on purpose, carries
# negligible weight by construction, and is not a fit failure. Both the count
# and the denominator are read over the cells that were actually solved.
#
# `label` names the route in the error / warning text. `n_bad` counts the
# solved cells whose inner Newton failed, so a screened cell never reads as a
# convergence failure.
.tobs_joint_ok_cells <- function(fit, label) {
  ok_cells <- which(is.finite(fit$log_marginal))
  if (length(ok_cells) == 0L) {
    stop(sprintf("%s: inner Newton failed at every grid cell. ", label),
         "Bump control$max.iter or tighten control$tol.", call. = FALSE)
  }
  pruned   <- setdiff(.tobs_pruned_cells(fit), ok_cells)
  n_solved <- length(fit$log_marginal) - length(pruned)
  n_bad    <- n_solved - length(ok_cells)
  if (n_bad > 0L) {
      warning(sprintf("%s: dropping %d / %d outer-grid cell(s) ",
                      label, n_bad, n_solved),
              "whose inner Newton did not converge.", call. = FALSE)
  }
  # The engine's cell weights carry the outer-grid quadrature: node spacing and
  # the declared hyperparameter prior, not the likelihood alone. Posterior
  # summaries are built by renormalising THOSE over the converged cells. A
  # softmax of `log_marginal` would weigh every node equally and so report a
  # posterior against a measure the fit never integrated, so where the engine
  # left no usable weights they are rebuilt from the same measure
  # (`.tobs_grid_weights()`: the stored cell measure, else the grid's own,
  # refinement levels included).
  ew <- fit$weights
  ew_ok <- !is.null(ew) && length(ew) == length(fit$log_marginal) &&
           any(is.finite(ew[ok_cells]) & ew[ok_cells] > 0)
  w <- if (ew_ok) ew[ok_cells] else .tobs_grid_weights(fit, label)[ok_cells]
  w[!is.finite(w) | w < 0] <- 0
  if (!any(w > 0)) {
    stop(sprintf("%s: no converged outer-grid cell carries quadrature mass.",
                 label), call. = FALSE)
  }
  w <- w / sum(w)

  if (!any(is.finite(fit$weights) & fit$weights > 0)) {
    w_full <- numeric(length(fit$log_marginal))
    w_full[ok_cells] <- w
    fit$weights <- w_full
  }
  list(ok_cells = ok_cells, w = w, fit = fit, n_bad = n_bad)
}

# Posterior mean and SD of a random-effect block's per-group effects, centred
# per coefficient, over the outer-grid mixture. `cols` are the block's latent
# columns, coefficient-major (`n_groups` per coefficient); `modes` holds the
# rows of `ok_cells`, `w` their weights. `scale` is the per-cell multiplier the
# latent enters the predictor with: tulpa's non-copy `iid` block is
# non-centred (`eta += sigma_k * u`, `u ~ N(0, I)`), so its effect is the
# cell's `b<k>.sigma` node times the latent; NULL for a block whose latent is
# the effect itself (a `miid` block, a temporal RW / AR1 block).
#
# Per cell the centred effect is `s_k C u` with `C` the per-coefficient
# centring matrix, so with the cell's inner mode `m_k` and covariance `V_k`
#   E_k[b]   = s_k C m_k
#   E_k[b^2] = s_k^2 (diag(C V_k C) + (C m_k)^2)
# and the mixture moments follow by the law of total variance. `V_k` comes from
# the cell's stored precision (`.joint_inner_vcov_block()`); a cell without one
# contributes its between-cell term only.
.tobs_joint_re_moments <- function(fit, modes, w, ok_cells, cols, n_groups,
                                   scale = NULL, n_threads = 1L) {
  p  <- length(cols)
  nc <- p %/% n_groups
  C  <- kronecker(diag(nc), diag(n_groups) - 1 / n_groups)
  s  <- if (is.null(scale)) rep(1, length(ok_cells)) else as.numeric(scale)
  V  <- .joint_inner_vcov_block(fit, cols, n_threads = n_threads)
  V  <- if (is.null(V)) vector("list", length(ok_cells)) else V[ok_cells]
  m1 <- numeric(p); m2 <- numeric(p)
  for (k in seq_along(ok_cells)) {
    cm <- as.numeric(C %*% modes[k, cols])
    mu <- s[k] * cm
    vk <- if (is.matrix(V[[k]]) && all(dim(V[[k]]) == p))
      s[k]^2 * diag(C %*% V[[k]] %*% C) else numeric(p)
    m1 <- m1 + w[k] * mu
    m2 <- m2 + w[k] * (pmax(vk, 0) + mu^2)
  }
  list(mean = m1, sd = sqrt(pmax(m2 - m1^2, 0)))
}

# The per-cell multiplier of a random-effect prior block's latent, NULL when
# the latent is the effect itself. `b` is the block's position in the fit's
# prior list.
.tobs_joint_re_block_scale <- function(fit, b, ok_cells) {
  type <- tolower(fit$prior[[b]]$type %||% "")
  ax <- sprintf("b%d.sigma", b)
  if (!identical(type, "iid") || !ax %in% colnames(fit$theta_grid)) return(NULL)
  as.numeric(fit$theta_grid[ok_cells, ax])
}


# Joint (betas + field) posterior covariance by the law of total covariance over
# the outer hyperparameter grid:
#
#   Cov(x | y) = sum_k w_k [ Cov(x | y, theta_k) + (m_k - mbar)(m_k - mbar)' ]
#
# where x = (betas, field) stacked, Cov(x | y, theta_k) is the inner-Laplace
# covariance at grid cell k (the ICAR sum-to-zero constrained sub-block of
# Q_k^-1, so the intercept covariance is data-identified rather than collapsing
# along the (intercept, mean(phi)) near-null direction of the improper field
# prior), and (m_k - mbar) is the between-grid mode deviation. Carrying the field
# block (not just the betas) means downstream derived quantities can marginalize
# the joint betas+field posterior instead of a marginal-only diagonal.
#
# `arms` is a list of one `list(idx =, mean =)` per response arm, in latent-
# vector order; `field_idx` the stacked field columns. Older tulpa without stored
# per-grid Q returns no dense block, and the fallback is the marginal-only
# diagonal (var-of-means plus the diagonal inner-Laplace variance) with no
# betas+field cross-covariance -- `Vj` is NULL there, which every caller branches
# on.
.tobs_joint_beta_field_vcov <- function(fit, modes, w, ok_cells, arms, field_idx,
                                        n_cells, n_fields, n_threads = 1L) {
  beta_idx  <- as.integer(unlist(lapply(arms, `[[`, "idx")))
  p_beta    <- length(beta_idx)
  idx_joint <- c(beta_idx, field_idx)
  mix       <- .joint_inner_vcov_mixture(fit, idx_joint, n_dense = p_beta,
                                         w = w, ok_cells = ok_cells,
                                         n_threads = n_threads)

  if (is.null(mix)) {
    inner_var <- .joint_inner_var(fit, beta_idx)
    total_var <- function(modes_block, mean_vec, iv_block) {
      vom <- as.numeric(crossprod(w, modes_block^2)) - mean_vec^2
      mov <- if (is.null(iv_block)) {
        0
      } else {
        iv_k <- iv_block[ok_cells, , drop = FALSE]
        iv_k[!is.finite(iv_k)] <- 0  # rank-deficient Q -> var-of-means only
        as.numeric(crossprod(w, iv_k))
      }
      pmax(vom + mov, 0)
    }
    sds_beta <- numeric(0)
    off <- 0L
    for (a in arms) {
      p_a <- length(a$idx)
      iv  <- if (is.null(inner_var)) NULL
             else inner_var[, off + seq_len(p_a), drop = FALSE]
      sds_beta <- c(sds_beta,
                    sqrt(total_var(modes[, a$idx, drop = FALSE], a$mean, iv)))
      off <- off + p_a
    }
    beta_block <- diag(sds_beta^2, nrow = p_beta)

    field_modes    <- modes[, field_idx, drop = FALSE]
    field_at_cell  <- as.numeric(crossprod(w, field_modes))
    field_var      <- as.numeric(crossprod(w, field_modes^2)) - field_at_cell^2
    field_demeaned <- .occu_cover_demean_fields(field_at_cell, n_cells, n_fields)
    Vj <- NULL  # no joint covariance available
    beta_covs <- NULL
  } else {
    Vj         <- mix$Vj
    mbar_joint <- mix$mbar
    diag_Vj    <- diag(Vj)
    sds_beta   <- sqrt(pmax(diag_Vj[seq_len(p_beta)], 0))
    beta_block <- Vj[seq_len(p_beta), seq_len(p_beta), drop = FALSE]
    beta_covs  <- mix$beta_covs

    # Field summary uses the full (within + between) variance, demeaned to the
    # sum-to-zero convention the field-block covariance already sits under. One
    # block of n_cells columns per coupled field, in block order.
    n_field_cols   <- n_fields * n_cells
    field_at_cell  <- mbar_joint[p_beta + seq_len(n_field_cols)]
    field_var      <- diag_Vj[p_beta + seq_len(n_field_cols)]
    field_demeaned <- .occu_cover_demean_fields(field_at_cell, n_cells, n_fields)
  }

  list(beta_idx = beta_idx, p_beta = p_beta,
       sds_beta = sds_beta, beta_block = beta_block, beta_covs = beta_covs,
       field_demeaned = field_demeaned, field_sd = sqrt(pmax(field_var, 0)),
       Vj = Vj)
}


# Parameter-surface vcov by the law of total covariance over the outer grid.
#
# The betas carry within + between (`beta_block`); the hyperparameters ARE the
# grid coordinates, so within a cell their variance -- and their covariance with
# the betas -- is exactly zero, leaving only the between (variance- and
# covariance-of-modes) term. That between term is computed jointly over
# (betas, hyperparameters) so the cross-covariance and the hyper-hyper covariance
# are both retained rather than dropped to a diagonal block.
#
# On the older-tulpa fallback (`Vj = NULL`) the betas are a marginal-only
# diagonal, so a beta-hyper cross block could break PSD; keep the hyper block
# diagonal there, matching the betas' treatment.
#
# Per-hyperparameter summary of a joint nested-Laplace fit. `mean` is the
# grid-weighted mean the fit reports in `means`; `sd`, `lwr`, `upr` and
# `sd_source` are the engine's own per-axis read of the axis the name came from
# (`theta_sd`, whose estimator `theta_sd_source` names, and the weighted
# quantiles `theta_ci_lo` / `theta_ci_hi`), NA for a quantity no single axis
# determines. `sd_grid` is the grid-weighted SD over the outer cells, which
# measures the grid's resolution where the weight sits on few cells. A name
# whose moments were divided by a covariate scale has its engine read divided
# by the same scale. A name reported through a monotone map of its axis carries
# a `transform` entry (`.hyper_transform_*()`): its quantiles go through `fwd`
# and its SD through the entry's delta-method `sd` at the engine's axis mean.
# An axis whose posterior mean does not exist (a precision under the PC prior,
# tail tau^(-3/2); the engine reports it as Inf with `theta_sd_source`
# "nonexistent") carries its SD through `sd_log` from the axis's log moments
# instead (`theta_log_mean`, `theta_log_sd`), with `sd_source` "log_delta".
.tobs_joint_hyper_summary <- function(fit, hyper_names, mean, axis, scale,
                                      transform,
                                      sd_grid = rep(NA_real_, length(hyper_names))) {
  n <- length(hyper_names)
  axis_names <- colnames(fit$theta_grid)
  engine_read <- function(v, ax, na) {
    if (is.null(v) || is.na(ax)) return(na)
    if (!is.null(names(v))) return(if (ax %in% names(v)) v[[ax]] else na)
    if (length(v) == 1L && identical(axis_names, ax)) return(v[[1L]])
    na
  }
  out <- data.frame(parameter = hyper_names,
                    mean = as.numeric(mean %||% numeric(0)),
                    sd = rep(NA_real_, n), lwr = rep(NA_real_, n),
                    upr = rep(NA_real_, n),
                    sd_source = rep(NA_character_, n),
                    sd_grid = as.numeric(sd_grid),
                    axis = as.character(axis),
                    stringsAsFactors = FALSE)
  for (i in seq_len(n)) {
    nm <- hyper_names[[i]]; ax <- axis[[i]]
    if (is.na(ax)) next
    sd  <- engine_read(fit$theta_sd, ax, NA_real_)
    lwr <- engine_read(fit$theta_ci_lo, ax, NA_real_)
    upr <- engine_read(fit$theta_ci_hi, ax, NA_real_)
    src <- as.character(engine_read(fit$theta_sd_source, ax, NA_character_))
    tr <- transform[[nm]]
    if (!is.null(tr)) {
      m <- engine_read(fit$theta_mean, ax, NA_real_)
      if (is.finite(m) || is.null(tr$sd_log)) {
        sd <- tr$sd(m, sd)
      } else {
        sd <- tr$sd_log(engine_read(fit$theta_log_mean, ax, NA_real_),
                        engine_read(fit$theta_log_sd, ax, NA_real_))
        if (is.finite(sd)) src <- "log_delta"
      }
      ends <- tr$fwd(c(lwr, upr))
      lwr  <- min(ends); upr <- max(ends)
    }
    s <- scale[[nm]] %||% 1
    out$sd[i]  <- sd / s
    out$lwr[i] <- lwr / s
    out$upr[i] <- upr / s
    out$sd_source[i] <- src
  }
  rownames(out) <- NULL
  out
}

# Monotone map from an engine axis to the quantity a hyperparameter reports:
# `fwd` carries a value (and so a quantile), `sd(m, s)` carries the axis SD `s`
# at the axis mean `m` by the delta method, and `sd_log(lm, ls)` carries it from
# the mean `lm` and SD `ls` of the axis's logarithm. A field precision axis is
# reported as the SD 1 / sqrt(tau) = exp(-log(tau) / 2), whose derivative is
# -tau^(-3/2) / 2 in tau and -exp(-log(tau) / 2) / 2 in log(tau).
.hyper_transform_precision_to_sd <- function() {
  list(fwd    = function(tau) 1 / sqrt(tau),
       sd     = function(m, s) if (is.finite(m) && m > 0) s / (2 * m^1.5)
                               else NA_real_,
       sd_log = function(lm, ls) if (is.finite(lm) && is.finite(ls))
                                   exp(-lm / 2) * ls / 2 else NA_real_)
}

# The hyperparameter block a joint fit reports. `hyper_sds` are the
# grid-weighted SDs; `axis`, `scale` and `transform` are keyed by public name
# (an absent axis is NA). Returns the named axis vector, the summary, and the
# reported SD: the engine's per-axis SD -- the weighted spread where the axis is
# resolved, the parabola at the modal node where its weight has collapsed onto
# too few cells -- and the grid-weighted SD for a quantity no single axis
# determines or an axis with no finite engine SD.
.tobs_joint_hyper_report <- function(fit, hyper_names, hyper_means, hyper_sds,
                                     axis, scale = list(), transform = list()) {
  axis_vec <- stats::setNames(
    vapply(hyper_names, function(nm) axis[[nm]] %||% NA_character_,
           character(1), USE.NAMES = FALSE),
    hyper_names)
  sd_grid <- vapply(hyper_names, function(nm) hyper_sds[[nm]], numeric(1))
  summary <- .tobs_joint_hyper_summary(
    fit, hyper_names, unlist(hyper_means)[hyper_names], axis_vec, scale,
    transform, sd_grid = sd_grid)
  sd <- stats::setNames(ifelse(is.finite(summary$sd), summary$sd, sd_grid),
                        hyper_names)
  list(axis = axis_vec, summary = summary, sd = sd)
}

# `hyper_sd`, when given, is the SD each hyperparameter reports (in
# `hyper_names` order). The between-cell spread measures the grid's resolution
# where the weight sits on few cells, so each hyperparameter's row and column
# are scaled by `hyper_sd / sqrt(V[h, h])`: the correlations the grid carries
# are kept and the diagonal is the reported variance. A congruence with a
# diagonal matrix, so V stays positive semi-definite. A hyperparameter with no
# spread over the grid carries no correlation to keep, and takes the reported
# variance on its diagonal alone.
.tobs_joint_rescale_hyper <- function(V, hyper_idx, hyper_sd) {
  for (k in seq_along(hyper_idx)) {
    h <- hyper_idx[[k]]
    s_new <- hyper_sd[[k]]
    if (!is.finite(s_new)) next
    s_old <- sqrt(max(V[h, h], 0))
    if (s_old > sqrt(.Machine$double.eps) * s_new) {
      f <- s_new / s_old
      V[h, ] <- V[h, ] * f
      V[, h] <- V[, h] * f
    } else {
      V[h, ] <- 0
      V[, h] <- 0
    }
    V[h, h] <- s_new^2
  }
  V
}

# The fixed-effect draws the ENGINE already corrected, or NULL.
#
# `control$subspace_debias` runs exact Metropolis on the latent coordinates the
# inner-layer diagnostics flagged and writes the result to the engine fit's
# `$draws`. A postprocessor that re-synthesizes its own draws from the per-cell
# modes and covariances discards that sample and reports the very Gaussian the
# correction was asked to replace -- measured on an occu_cover fit at J = 3, a
# 17-minute correction moved the reported `psi` SD from 0.4144 to 0.4028 while
# the sampler read 1.8028, because nothing downstream ever looked at it.
#
# NULL unless a debias actually completed: a declined record leaves the engine's
# `$draws` as whatever the plain path produced, which the mixture draw already
# describes better.
.tobs_engine_debias_draws <- function(fit, p_beta) {
    rec <- fit$subspace_debias
    if (is.null(rec) || !is.na(rec$declined %||% NA_character_)) return(NULL)
    if (!length(rec$idx %||% integer(0))) return(NULL)
    d <- fit$draws
    if (is.null(d)) return(NULL)
    d <- as.matrix(d)
    if (ncol(d) < p_beta || !nrow(d)) return(NULL)
    d[, seq_len(p_beta), drop = FALSE]
}

.tobs_joint_param_vcov <- function(modes, w, beta_idx, beta_block, p_beta,
                                   hyper_names, hyper_vals, hyper_means,
                                   means, sds, par_names, Vj, hyper_sd = NULL) {
  n_par <- length(means)
  V <- matrix(0, n_par, n_par)
  V[seq_len(p_beta), seq_len(p_beta)] <- beta_block
  if (length(hyper_names) > 0L) {
    hyper_idx <- p_beta + seq_along(hyper_names)
    H    <- do.call(cbind, hyper_vals[hyper_names])          # n_ok x n_hyper
    H_dm <- sweep(H, 2L, unlist(hyper_means)[hyper_names], "-")
    if (!is.null(Vj)) {
      beta_modes <- modes[, beta_idx, drop = FALSE]
      B_dm   <- sweep(beta_modes, 2L, means[seq_len(p_beta)], "-")
      cross  <- crossprod(B_dm * w, H_dm)                    # p_beta x n_hyper
      hyhy   <- crossprod(H_dm * w, H_dm)                    # n_hyper x n_hyper
      hyhy   <- (hyhy + t(hyhy)) / 2
      V[seq_len(p_beta), hyper_idx] <- cross
      V[hyper_idx, seq_len(p_beta)] <- t(cross)
      V[hyper_idx, hyper_idx]       <- hyhy
      if (!is.null(hyper_sd)) V <- .tobs_joint_rescale_hyper(V, hyper_idx, hyper_sd)
    } else {
      diag(V)[hyper_idx] <- sds[hyper_idx]^2
    }
  }
  dimnames(V) <- list(par_names, par_names)
  V
}


# Split the stacked per-field summaries into one block of n_cells per coupled
# field. Field 1 is the intercept field (the back-compat `spatial_field`); the
# next `n_own_fields - 1` are the spatially-varying trend fields, in block order,
# labelled by their weight column. Any blocks beyond `n_own_fields` belong to a
# different arm (the arm-specific cover fields) and are returned unsliced in
# `blocks` for the caller to name.
.tobs_joint_field_split <- function(field_demeaned, field_sd, n_cells, n_fields,
                                    n_own_fields, coupled_trends) {
  field_block <- function(b) {
    idx <- (b - 1L) * n_cells + seq_len(n_cells)
    list(mean = field_demeaned[idx], sd = field_sd[idx])
  }
  fblocks <- lapply(seq_len(n_fields), field_block)

  trend_blocks <- if (n_own_fields >= 2L) fblocks[2:n_own_fields] else list()
  trend_means  <- lapply(trend_blocks, function(b) b$mean)
  trend_tables <- lapply(trend_blocks, .tobs_joint_field_z_table)
  trend_labels <- vapply(coupled_trends, function(tf) tf$weight_label,
                         character(1))
  if (length(trend_labels) == length(trend_means)) {
    names(trend_means)  <- trend_labels
    names(trend_tables) <- trend_labels
  }
  list(blocks       = fblocks,
       field_z_table = .tobs_joint_field_z_table,
       intercept    = fblocks[[1L]]$mean,
       field_table  = .tobs_joint_field_z_table(fblocks[[1L]]),
       trend_means  = trend_means,
       trend_tables = trend_tables,
       trend_labels = trend_labels,
       # Back-compat single-trend accessors (the first trend field).
       field_trend       = if (length(trend_means))  trend_means[[1L]]  else NULL,
       trend_field_table = if (length(trend_tables)) trend_tables[[1L]] else NULL)
}

# Per-cell posterior summary of one field block.
.tobs_joint_field_z_table <- function(blk) {
  data.frame(cell = seq_len(length(blk$mean)), z_mean = blk$mean, z_sd = blk$sd,
             z_lower = blk$mean - 1.96 * blk$sd,
             z_upper = blk$mean + 1.96 * blk$sd)
}


# Names for the stacked field coordinates of the joint betas+field posterior, in
# block order: the intercept field, then the trend fields, then any arm-specific
# cover fields. A lone field of a kind drops the numeric suffix.
.tobs_joint_field_par_names <- function(n_cells, n_trend_fields,
                                        n_pos_fields = 0L) {
  run <- function(prefix, n) lapply(seq_len(n), function(j) {
    suffix <- if (n == 1L) "" else as.character(j)
    paste0(prefix, suffix, "_", seq_len(n_cells))
  })
  unlist(c(list(paste0("field_", seq_len(n_cells))),
           run("trend_field", n_trend_fields),
           run("pos_field",  n_pos_fields)))
}
