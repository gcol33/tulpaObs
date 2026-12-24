# =============================================================================
# formula_parse.R — Split a process formula into fixed effects + structured
#                   terms.
#
# A tobs() process formula may carry structured terms (spatial / temporal /
# random-effect / latent / copy). `.tobs_parse_formula()` separates the two:
#
#   ~ elev + forest + icar(graph = adj) + re(observer)
#     |  fixed effects  |     structured terms (registry hits)     |
#
# Detection is done on the *parse tree*: `terms()` splits the top-level terms,
# and each term label is re-parsed with `str2lang()` so the call head can be
# matched against the registry by symbol — no regex on deparsed strings. The
# fixed-effects labels are reassembled into a formula for `model.matrix()`; the
# structured-term calls are evaluated with the model `data` columns in scope so
# bare symbols (`gp(lon, lat)`, `re(observer)`) resolve to columns.
#
# lme4-style bar syntax is supported as sugar over re(): `(1 | g)`, `(x | g)`,
# `(x || g)` are rewritten into the equivalent re() calls on the formula AST
# *before* terms() runs (see `.tobs_desugar_bars`), so there is one parser and
# one term type — the bar is just a second spelling of re().
# =============================================================================

.tobs_spec_classes <- c("tobs_spatial", "tobs_re", "tobs_temporal",
                        "tobs_svc", "tobs_latent", "tobs_copy")

# Is a parsed term label a registered structured term? Returns the call's head
# name if so, otherwise NA. Inspects the AST, never the string.
.tobs_match_term <- function(label, reg_names) {
  e <- tryCatch(str2lang(label), error = function(...) NULL)
  if (is.call(e) && is.symbol(e[[1L]])) {
    head <- as.character(e[[1L]])
    if (head %in% reg_names) return(head)
    .tobs_check_retired_term(head)
  }
  NA_character_
}

# ---------------------------------------------------------------------------
# lme4-style bar syntax is sugar for re(). Each bar is rewritten into the
# equivalent re() call(s) on the formula AST before terms() runs, so the
# registry parser handles them through the one re() code path. A random-slope
# block carries the group intercept (n_coefs = intercept + slopes) with a
# Cholesky-correlated covariance; `||` makes it diagonal; `0 +` drops the
# intercept; several slopes stack into one block:
#
#   (1 | g)            -> re(g, type = "intercept")
#   (x | g)            -> re(g, type = "slope", covariate = cbind(x))
#   (1 + x + z | g)    -> re(g, type = "slope", covariate = cbind(x, z))
#   (x || g)           -> re(g, type = "slope", covariate = cbind(x), correlated = FALSE)
#   (0 + x | g)        -> re(g, type = "slope", covariate = cbind(x), intercept = FALSE)
#
# Grouping may be crossed or nested (lme4 semantics): a bar expands to one
# re() per implied grouping factor, joined with `+`.
#
#   (1 | g:h)          -> re(interaction(g, h, drop = TRUE), type = "intercept")
#   (1 | g/h)          -> re(g) + re(interaction(g, h, drop = TRUE))   [both intercept]
#
# The LHS (intercept + slopes) is distributed across every grouping factor the
# RHS implies. See.

# Recognise a parenthesised bar term `( <lhs> | <rhs> )` / `( <lhs> || <rhs> )`.
# Returns list(op, lhs, rhs) or NULL. Inspects the AST, never the string.
.tobs_bar_spec <- function(e) {
  if (!is.call(e) || !identical(e[[1L]], as.name("(")) || length(e) != 2L)
    return(NULL)
  inner <- e[[2L]]
  if (!is.call(inner) || length(inner) != 3L) return(NULL)
  op <- inner[[1L]]
  if (identical(op, as.name("|")) || identical(op, as.name("||"))) {
    return(list(op = as.character(op), lhs = inner[[2L]], rhs = inner[[3L]]))
  }
  NULL
}

# Flatten a left-associative binary operator tree `a OP b OP c` into the list
# of its atoms (a, b, c). A node that is not that operator is a single atom.
.tobs_flatten_op <- function(e, op) {
  if (is.call(e) && identical(e[[1L]], as.name(op)) && length(e) == 3L) {
    return(c(.tobs_flatten_op(e[[2L]], op), list(e[[3L]])))
  }
  list(e)
}

# Build a grouping-factor expression from grouping atoms: one atom is returned
# as-is; several fold into interaction(a, b, ..., drop = TRUE) so the effect
# groups over observed factor combinations only.
.tobs_interaction_call <- function(atoms) {
  if (length(atoms) == 1L) return(atoms[[1L]])
  as.call(c(list(as.name("interaction")), atoms, list(drop = TRUE)))
}

# Expand a bar's RHS grouping into the list of grouping-factor expressions it
# implies (lme4 semantics): crossed `a:b` is one interaction factor; nested
# `a/b/c` is the cumulative sequence a, a:b, a:b:c; a bare factor is itself.
.tobs_bar_group_terms <- function(rhs) {
  if (is.call(rhs) && identical(rhs[[1L]], as.name("/"))) {
    atoms <- .tobs_flatten_op(rhs, "/")
    return(lapply(seq_along(atoms),
                  function(i) .tobs_interaction_call(atoms[seq_len(i)])))
  }
  if (is.call(rhs) && identical(rhs[[1L]], as.name(":"))) {
    return(list(.tobs_interaction_call(.tobs_flatten_op(rhs, ":"))))
  }
  list(rhs)
}

# Convert a recognised bar into the equivalent re() call(s) (a language
# object). Multi-slope bars stack their covariates with cbind(); slope-only
# bars set intercept = FALSE; `||` sets correlated = FALSE; nested/crossed
# grouping expands to one re() per grouping factor, joined with `+`.
.tobs_bar_to_re <- function(bar) {
  groups <- .tobs_bar_group_terms(bar$rhs)

  # Read intercept / slopes off the bar LHS via the parse tree (no regex): drop
  # the LHS into a one-sided formula template and let terms() decompose it.
  lhs_f <- ~ .
  lhs_f[[2L]] <- bar$lhs
  tt      <- stats::terms(lhs_f)
  has_int <- attr(tt, "intercept") == 1L
  slopes  <- attr(tt, "term.labels")
  correlated <- identical(bar$op, "|")

  make_re <- function(group) {
    if (length(slopes) == 0L) {
      if (!has_int)
        stop("Empty random effect `(0 | g)`: nothing to estimate.", call. = FALSE)
      return(call("re", group, type = "intercept"))
    }
    # Stack all slope covariates (1 or more) into one block; cbind() preserves
    # the column names for ranef() labelling.
    cov_expr <- as.call(c(list(as.name("cbind")), lapply(slopes, str2lang)))
    re_call <- call("re", group, type = "slope", covariate = cov_expr)
    if (!has_int)    re_call[["intercept"]]  <- FALSE
    if (!correlated) re_call[["correlated"]] <- FALSE
    re_call
  }

  re_calls <- lapply(groups, make_re)
  Reduce(function(a, b) call("+", a, b), re_calls)
}

# Is `e` a binary `+`, or a binary `-` (a term removal such as the `- 1` that
# drops an intercept)? The additive walkers descend into both operands of `+`
# and into the kept (left) operand of `-`.
.tobs_is_additive <- function(e, op) {
  is.call(e) && identical(e[[1L]], as.name(op)) && length(e) == 3L
}

# Walk the additive structure of an expression, rewriting bars in place.
.tobs_rewrite_bars <- function(e) {
  if (.tobs_is_additive(e, "+")) {
    e[[2L]] <- .tobs_rewrite_bars(e[[2L]])
    e[[3L]] <- .tobs_rewrite_bars(e[[3L]])
    return(e)
  }
  if (.tobs_is_additive(e, "-")) {
    e[[2L]] <- .tobs_rewrite_bars(e[[2L]])
    return(e)
  }
  bar <- .tobs_bar_spec(e)
  if (!is.null(bar)) return(.tobs_bar_to_re(bar))
  e
}

# Desugar every lme4 bar in a formula's RHS into re() calls, preserving the
# formula's class and environment.
.tobs_desugar_bars <- function(formula) {
  n <- length(formula)
  formula[[n]] <- .tobs_rewrite_bars(formula[[n]])
  formula
}

# Collect the grouping-factor expressions of every lme4 bar in a formula's RHS,
# deparsed to the strings they would index by. Walks the additive AST with the
# same bar recogniser the desugarer uses (never a regex on the deparsed formula),
# so `(1 + x | cell)` and `(x || g/h)` contribute the same grouping factors they
# expand to (`cell`; `g`, `g:h`). A bar's RHS may name several factors (crossed /
# nested), so each is returned separately. Used by the cover()/occu_cover() guard
# to flag a bar grouping factor that collides with an areal term's graph-node
# `group.var`.
.tobs_collect_bar_groups <- function(formula) {
  out <- character(0)
  walk <- function(e) {
    if (.tobs_is_additive(e, "+")) {
      walk(e[[2L]]); walk(e[[3L]]); return(invisible())
    }
    if (.tobs_is_additive(e, "-")) {
      walk(e[[2L]]); return(invisible())
    }
    bar <- .tobs_bar_spec(e)
    if (!is.null(bar)) {
      for (g in .tobs_bar_group_terms(bar$rhs)) {
        out[[length(out) + 1L]] <<- paste(deparse(g), collapse = "")
      }
    }
  }
  walk(formula[[length(formula)]])
  out
}

# Soft guard for the cover() / occu_cover() formula papercut. A user who learns the
# engine's inline-MCAR bar idiom (`tulpa::spatial(graph, ~ 1 + x | cell)`) may
# carry the `| cell` spelling into a cover formula, where it is legitimately parsed
# as a random effect, not a spatial field. RE bars are supported and must not be
# rejected; but when a bar's grouping factor is ALSO the graph-node `group.var` of
# an areal term in the same formula (the strong-signal confusion case), emit an
# informative message() that the bar is being fitted as an IID random effect,
# pointing to the spatial() bar / two-term form for a spatial field. Suppressible
# (message, not warning/error) and a no-op when the bar's factor is unrelated to
# any spatial term (an unambiguous, intended RE).
#
# `formula` is the original (pre-desugar) process formula; `spatial_specs` is the
# list of parsed `tobs_spatial` specs from that formula (each carrying `group_var`
# / `label`). Both inputs are parsed objects -- the formula AST is walked, never
# the deparsed string.
.tobs_cover_bar_re_guard <- function(formula, spatial_specs) {
  if (is.null(formula) || length(spatial_specs) == 0L) return(invisible())
  bar_groups <- .tobs_collect_bar_groups(formula)
  if (length(bar_groups) == 0L) return(invisible())
  gvs <- Filter(Negate(is.null),
                lapply(spatial_specs, function(s) s$group_var))
  gvs <- unique(unlist(gvs, use.names = FALSE))
  hits <- intersect(bar_groups, gvs)
  if (length(hits) == 0L) return(invisible())
  field <- spatial_specs[[1L]]$label %||% spatial_specs[[1L]]$type %||% "icar"
  for (g in hits) {
    message(sprintf(paste0(
      "cover()/occu_cover(): the bar `| %s` is being fitted as an IID random ",
      "effect, not a spatial field, even though `%s` is also the graph-node ",
      "group.var of an areal term. For a spatial field on `%s`, use ",
      "spatial(~ ... || %s, graph = <adj>) or the two-term form ",
      "%s(graph = <adj>, group.var = \"%s\") + %s(graph = <adj>, weight = ..., ",
      "group.var = \"%s\"). Suppress with suppressMessages()."),
      g, g, g, g, field, g, field, g))
  }
  invisible()
}

# The environment structured-term calls are evaluated in: the term-constructor
# registry (spatial(), icar(), re(), ...) with the data columns layered on top,
# so a bare column name resolves and non-data symbols (an adjacency `graph = adj`)
# fall through to `env`. One source of truth for both the formula parser and the
# placement path, which evaluates lifted field calls directly.
.tobs_term_eval_env <- function(data, env) {
  reg_env <- list2env(.tobs_terms, parent = env)
  if (!is.null(data)) list2env(as.list(data), parent = reg_env) else reg_env
}

# Evaluate one structured-term call into its `tobs_*` spec, in a `data_env` built
# by .tobs_term_eval_env(). `label` is the call's source text for error messages
# and the stored `term_call`; it defaults to the deparsed call. The call itself
# is kept as `term_expr`, so an argument can be re-evaluated against new data.
.tobs_eval_term_spec <- function(call, data_env, label = NULL) {
  if (is.null(label)) label <- paste(deparse(call), collapse = "")
  spec <- tryCatch(
    eval(call, envir = data_env),
    error = function(e) stop(sprintf(
      "Could not evaluate formula term `%s`: %s",
      label, conditionMessage(e)), call. = FALSE)
  )
  if (!inherits(spec, .tobs_spec_classes)) {
    stop(sprintf("Formula term `%s` did not produce a tobs term spec.",
                 label), call. = FALSE)
  }
  spec$term_call <- label
  spec$term_expr <- call
  spec
}

# Evaluate a placed field call and tag the resulting spec with its arm
# (`spec$to`). The per-arm placement path uses this to route a field written in
# an arm formula onto that arm, without deparsing the arm tag back into a formula
# for the encoder to re-parse.
.tobs_eval_arm_field <- function(call, arm, data, env) {
  spec    <- .tobs_eval_term_spec(call, .tobs_term_eval_env(data, env))
  spec$to <- arm
  spec
}

#' Parse a process formula into fixed effects and structured terms
#'
#' @param formula a one- or two-sided formula for a single process (e.g. the
#'   occupancy or detection linear predictor).
#' @param data the model data frame; columns are made available when evaluating
#'   structured-term calls.
#' @param env environment in which to resolve non-data symbols (e.g. an
#'   adjacency matrix passed as `graph = adj`). Defaults to the formula's
#'   environment.
#' @return A list with `fe_formula` (the fixed-effects formula for
#'   `model.matrix`) and `terms` (a list of `tobs_*` specs).
#' @keywords internal
.tobs_parse_formula <- function(formula, data = NULL,
                                env = environment(formula)) {
  if (!inherits(formula, "formula")) {
    stop("`formula` must be a formula.", call. = FALSE)
  }
  if (is.null(env)) env <- parent.frame()

  # lme4 bar syntax -> re() calls before terms() sees the formula.
  formula <- .tobs_desugar_bars(formula)

  tt        <- if (is.null(data)) stats::terms(formula, keep.order = TRUE)
               else stats::terms(formula, data = data, keep.order = TRUE)
  labels    <- attr(tt, "term.labels")
  intercept <- attr(tt, "intercept")
  reg_names <- .tobs_term_names()

  heads    <- vapply(labels, .tobs_match_term, character(1), reg_names = reg_names)
  is_spec  <- !is.na(heads)
  fe_labels <- labels[!is_spec]

  fe_formula <- stats::reformulate(
    termlabels = if (length(fe_labels)) fe_labels else "1",
    intercept  = as.logical(intercept)
  )
  # model.matrix() resolves any non-data symbols (offsets, transforms) in this
  # environment, so anchor the rebuilt formula to the original one's env.
  environment(fe_formula) <- env

  terms_list <- list()
  if (any(is_spec)) {
    data_env <- .tobs_term_eval_env(data, env)
    for (label in labels[is_spec]) {
      spec <- .tobs_eval_term_spec(str2lang(label), data_env, label = label)
      terms_list[[length(terms_list) + 1L]] <- spec
    }
  }

  list(fe_formula = fe_formula, terms = terms_list)
}

# Parse every process formula in a named list, returning the fixed-effects
# formulas (same names) and a flat list of structured terms, each tagged with
# the 1-based process index it appeared in and the process name. `copy` terms
# are kept in the flat list for later resolution against defining `id`s.
#
#   processes: named list like list(psi = ~ ..., p = ~ ...)
.tobs_parse_processes <- function(processes, data, env = NULL) {
  fe        <- vector("list", length(processes))
  names(fe) <- names(processes)
  terms     <- list()
  for (k in seq_along(processes)) {
    f <- processes[[k]]
    if (is.null(f)) next   # leave fe[[k]] as the pre-allocated NULL slot
    e <- if (is.null(env)) environment(f) else env
    parsed  <- .tobs_parse_formula(f, data = data, env = e)
    fe[[k]] <- parsed$fe_formula
    for (spec in parsed$terms) {
      terms[[length(terms) + 1L]] <- list(
        spec    = spec,
        process = k,
        proc_name = names(processes)[k]
      )
    }
  }
  list(fe = fe, terms = terms)
}

# Resolve the flat tagged-term list into per-class specs whose `processes`
# field lists every process index they enter. `share(id)` merges its own
# process into the process set of the term with matching `id`.
.tobs_resolve_terms <- function(tagged) {
  if (length(tagged) == 0L) return(list())

  # Index defining (non-copy) terms by id, and gather their process sets.
  defs   <- list()           # parallel to entries that are real terms
  by_id  <- list()           # id -> index into defs
  copies <- list()           # deferred copy references

  for (t in tagged) {
    if (inherits(t$spec, "tobs_copy")) {
      copies[[length(copies) + 1L]] <- t
      next
    }
    idx <- length(defs) + 1L
    t$processes <- t$process
    defs[[idx]] <- t
    id <- t$spec$id
    if (!is.null(id)) by_id[[id]] <- idx
  }

  for (cp in copies) {
    ref <- cp$spec$ref
    target <- by_id[[ref]]
    if (is.null(target)) {
      stop(sprintf("share(\"%s\"): no term with id = \"%s\" found in the model.",
                   ref, ref), call. = FALSE)
    }
    defs[[target]]$processes <- sort(unique(c(defs[[target]]$processes,
                                              cp$process)))
  }

  defs
}

# Bind a family's process formulas in one shot: parse each into a
# fixed-effects design formula + structured terms, then resolve share()
# references across processes. `processes` is a named list of formulas in the
# family's natural process order (e.g. list(psi = , p = ) for single-season;
# NULL entries are allowed and keep their slot). Returns:
#   fe    — named list of fixed-effects formulas (same names/positions)
#   terms — resolved structured-term list, each tagged with `$processes`
#           (integer process indices it enters), `$proc_name`, `$spec`.
.tobs_bind_formulas <- function(processes, data, env = NULL) {
  parsed <- .tobs_parse_processes(processes, data = data, env = env)
  list(fe = parsed$fe, terms = .tobs_resolve_terms(parsed$terms))
}

# The fixed-effect design of one arm: model.matrix() of the arm's fixed-effect
# formula over `data`, one row per row of `data`. model.matrix() drops a row
# holding a missing covariate, and every binder indexes the design by the rows
# of `data`, so a design shorter than `data` is refused here with the covariates
# that carry the missing values. `rows` names what a row of `data` is in the
# message: the whole site frame by default, or the subset an arm is fitted to
# (the positive plots of a hurdle arm, whose covariates need no value elsewhere).
.tobs_site_design <- function(fe_formula, data, arm, rows = "rows of `data`") {
  X <- stats::model.matrix(fe_formula, data)
  if (is.data.frame(data) && nrow(X) != nrow(data)) {
    vars <- intersect(all.vars(fe_formula), names(data))
    bad  <- vars[vapply(vars, function(v) anyNA(data[[v]]), logical(1))]
    stop(sprintf(paste0(
      "%s formula: %d of %d %s have a missing value in %s. A covariate of ",
      "this formula must be observed on every such row; drop those rows from ",
      "`data` and `y`, or impute the covariate."),
      arm, nrow(data) - nrow(X), nrow(data), rows,
      if (length(bad)) paste(sQuote(bad, FALSE), collapse = ", ")
      else "a covariate"), call. = FALSE)
  }
  X
}

# Refuse a visit-level covariate that is missing at a surveyed visit. `mf` is
# the visit model frame built with na.pass, one row per row of the visit data,
# and `surveyed` the logical mask of the rows whose visit enters the likelihood.
# Each variable of the frame (a covariate or a transformed term, possibly a
# matrix such as a spline basis) is checked on the surveyed rows.
.tobs_check_visit_covariates <- function(mf, surveyed, arm) {
  if (is.null(surveyed)) return(invisible(NULL))
  if (length(surveyed) != nrow(mf)) {
    stop(sprintf(paste0(
      "%s visit-level formula: the surveyed-visit mask has %d entries but the ",
      "visit data has %d rows."), arm, length(surveyed), nrow(mf)),
      call. = FALSE)
  }
  surveyed <- !is.na(surveyed) & surveyed
  na_rows <- lapply(mf, function(v) {
    miss <- is.na(v)
    if (is.matrix(miss)) miss <- rowSums(miss) > 0
    miss & surveyed
  })
  bad <- vapply(na_rows, any, logical(1))
  if (!any(bad)) return(invisible(NULL))
  n_bad <- sum(Reduce(`|`, na_rows[bad]))
  stop(sprintf(paste0(
    "%s visit-level formula: %d surveyed visit%s a missing value in %s. A ",
    "visit-level covariate must be observed at every surveyed visit; set the ",
    "response to NA at %s, or impute the covariate."),
    arm, n_bad, if (n_bad == 1L) " has" else "s have",
    paste(sQuote(names(mf)[bad], FALSE), collapse = ", "),
    if (n_bad == 1L) "that visit" else "those visits"), call. = FALSE)
}

# The surveyed-visit mask of a community response: `mask` is a logical
# [n_sites x max_visits x n_species] array, and the species share one visit
# design, so a (site, visit) row is surveyed when any species is. Returned in
# the site-major row order of the visit data.
.tobs_surveyed_any_species <- function(mask) {
  as.vector(t(apply(mask, c(1L, 2L), any)))
}

# Split a visit-level formula into its fixed-effect part and the random effects
# it carries over visit rows. Bars and re() calls are evaluated against the
# per-visit frame, so each term's `group_idx` (and a slope's covariate) has one
# entry per unit-visit row in unit-major order, NA where the visit is padding.
# The terms come back tagged for `process` with `level = "visit"`, in the shape
# `.tobs_resolve_terms()` returns, so they append to a builder's
# `structured_terms`. Any other structured term over visit rows is refused.
.tobs_parse_visit_formula <- function(visit_formula, visit_data, process,
                                      proc_name, arm) {
  if (is.null(visit_formula) || is.null(visit_data)) {
    return(list(formula = visit_formula, terms = list()))
  }
  parsed <- .tobs_parse_formula(visit_formula, data = visit_data)
  is_re <- vapply(parsed$terms, inherits, logical(1), what = "tobs_re")
  if (!all(is_re)) {
    labels <- vapply(parsed$terms[!is_re], function(s) s$term_call %||% "",
                     character(1))
    stop(sprintf(paste0(
      "%s visit-level formula: only random effects can be written over visit ",
      "rows; move %s to the site-level formula."),
      arm, paste(sQuote(labels, FALSE), collapse = ", ")), call. = FALSE)
  }
  terms <- lapply(parsed$terms, function(spec) {
    spec$level <- "visit"
    list(spec = spec, process = process, proc_name = proc_name,
         processes = process)
  })
  list(formula = parsed$fe_formula, terms = terms)
}

# Build a visit-level (long-form) detection / cover design matrix from a
# per-visit data frame. The data frame is in unit-major order (row k belongs to
# unit (k - 1) %/% max_per_unit + 1, visit (k - 1) %% max_per_unit + 1) and must
# have exactly n_units * max_per_unit rows; cells past a unit's observed visits
# are NA-padded and zero-filled here. `arm` labels the term in the errors.
#
# `surveyed` marks the rows of `visit_data` whose visit enters the arm's
# likelihood (one logical per row, in the row order of `visit_data`). A
# covariate missing on such a row has no value to fit the visit with, so it is
# refused with the covariate named; a missing value on any other row is padding.
# `surveyed = NULL` skips the check, for a design that is not fitted to a
# response (prediction at new covariate values).
#
# The visit design is stacked onto a site-level arm that already carries an
# intercept, so `drop_intercept = TRUE` removes the visit `(Intercept)` column to
# keep the combined design full rank; every observation family uses this
# convention. Returns NULL when the formula or data is absent, or when nothing
# but the dropped intercept remains.
.tobs_build_visit_X <- function(visit_formula, visit_data,
                                n_units, max_per_unit, arm, surveyed,
                                drop_intercept = TRUE) {
  if (is.null(visit_formula) || is.null(visit_data)) return(NULL)
  # model.matrix() would read a bar as the logical `1 | g` and return a
  # fixed-effect column. A family that fits random effects over visit rows
  # splits them off with .tobs_parse_visit_formula() before calling this, so a
  # bar still present here belongs to a family that does not.
  bar_groups <- .tobs_collect_bar_groups(visit_formula)
  if (length(bar_groups)) {
    stop(sprintf(paste0(
      "%s visit-level formula: random effects over visit rows (grouping ",
      "factor %s) are fitted for occu() only. Give the grouping factor as a ",
      "site-level column of `data` to fit it as a site-level random effect."),
      arm, paste(sQuote(bar_groups, FALSE), collapse = ", ")), call. = FALSE)
  }
  # Compact (ragged) input passes one row per VALID visit and signals it with
  # max_per_unit = NULL: there is no padded grid to size against, so skip the
  # n_units * max_per_unit row check. The dense path keeps the exact-grid check.
  if (!is.null(max_per_unit)) {
    expected_rows <- n_units * max_per_unit
    if (nrow(visit_data) != expected_rows) {
      stop(sprintf("%s visit data must have %d rows (one row per unit-visit), got %d",
                   arm, expected_rows, nrow(visit_data)), call. = FALSE)
    }
  }
  # Build with the intercept present so a factor term gets reference (k - 1)
  # contrast coding; the intercept column is then dropped below when stacking
  # onto the site arm. Building under a no-intercept formula would expand a
  # factor to full (k) dummy coding, collinear with the site-level intercept.
  build_formula <- if (drop_intercept) {
    stats::update(visit_formula, ~ . + 1)
  } else {
    visit_formula
  }
  mf <- stats::model.frame(build_formula, visit_data,
                           na.action = stats::na.pass)
  .tobs_check_visit_covariates(mf, surveyed, arm)
  X <- stats::model.matrix(build_formula, mf)
  X[is.na(X)] <- 0
  if (drop_intercept) {
    int_col <- match("(Intercept)", colnames(X))
    if (!is.na(int_col)) X <- X[, -int_col, drop = FALSE]
  }
  if (ncol(X) == 0L) return(NULL)
  X
}
