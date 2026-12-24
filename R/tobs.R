# =============================================================================
# tobs.R — Unified entry point for tulpaObs latent-state observation models
#
# The public API. Takes a state-process formula, data, a family object, and
# (depending on family) detection formula + response. Dispatches to the
# internal engine path for the family's `name` slug.
# =============================================================================


#' Fit a hierarchical latent-state observation model
#'
#' Unified entry point for occupancy, abundance, distance, removal, and related
#' models that share the latent-state-plus-imperfect-detection generative
#' template. The specific model is chosen via the `family` argument; the engine
#' (Laplace / nested Laplace / NUTS) via `engine`.
#'
#' @param occurrence state-process (occupancy / latent-presence) formula for the
#'   cover hurdle ([occu_cover()] / [cover()]), reading symmetrically with
#'   `detection` and `positive`. The front-door name for `formula`; supply one
#'   of the two.
#' @param positive positive-arm (cover) formula for [occu_cover()], e.g.
#'   `~ time.sc + habitat`. The occurrence spatial field is carried onto this arm
#'   with a `share()` selector, the INLA-style cross-arm edge written in the
#'   formula. The selector is a constructor, so no field name is needed in the
#'   common case:
#'
#'   * `share(spatial(), alpha = grid(g))` copies the occurrence arm's spatial
#'     effect and marginalizes the coupling amplitude over the nodes `g`;
#'     `alpha = grid(n = 9)` marginalizes it over the engine's own axis read at
#'     `n` slab nodes instead, which sharpens the axis without restating the
#'     prior structure it carries; `alpha = <scalar>` fixes it.
#'   * `share(spatial(), terms = list(intercept = grid(g0), time.sc = grid(g1)))`
#'     gives a per-component amplitude, keyed by the field's own block names (the
#'     intercept block and a `||`-declared trend column, or its alias `trend`);
#'     `terms =` must address every block.
#'   * `share(spatial(), prior = list("pc.prec", c(4, 0.01)))` regularizes the
#'     copy coefficient itself (`prior_alpha` in
#'     [tulpa::tulpa_nested_laplace_joint()]). One reaches the engine per fit.
#'   * `share(spatial(cell_idx), ...)` disambiguates by grouping variable when the
#'     occurrence arm carries several spatial effects.
#'   * decoupling is structural: omit `share()` so the field rides occupancy only
#'     (a block with no `share()` is pinned at zero coupling), or write a
#'     `spatial()` term for the cover arm's own field.
#'
#'   Defaults to `detection` when unset (a per-visit cover design matching the
#'   detection design).
#' @param formula state-process formula, e.g. `~ elev + forest`. For occupancy
#'   this is the occupancy probability formula; for N-mixture the abundance
#'   formula; for the cover hurdle the latent-presence formula (also given as
#'   `occurrence`, which reads symmetrically with `detection` and `positive`).
#'
#'   Single-vector-response families (the cover hurdle, [cover()]) also accept
#'   the response on the left-hand side, `response ~ predictors`, in which case
#'   `y =` is omitted (e.g. `cover.flat ~ time + habitat`). The LHS is evaluated
#'   against `data` (then the calling environment), so it may be a bare column
#'   or an expression. Matrix / array / list response families ([occu()],
#'   [abun()], the `ms_*` families, ...) keep the one-sided form and supply the
#'   response via `y =`; a two-sided formula for those errors.
#'
#'   Structured effects are written as terms inside the formula, the way
#'   `lme4`, `mgcv`, and `INLA` do: spatial fields `icar(graph = adj)`,
#'   `bym2(graph = adj)`, `gp(lon, lat, prior.range = c(r0, alpha))`,
#'   `spde(lon, lat)`; random effects `re(group)`; temporal fields
#'   `temporal(time)`; spatially varying coefficients `spatial(~ 1 + w || cell,
#'   graph = adj)` over a graph or `spatial(lon, lat, model = "svc",
#'   coefficients = ..., prior.range = c(r0, alpha))` over coordinates;
#'   community latent factors
#'   `latent(k)`. A term enters whichever linear predictor it is written in
#'   (occupancy `formula` or `detection`). To share one realization across
#'   both predictors, tag the term with `id = "u"` and write `share("u")` in
#'   the other formula.
#'
#'   The spatial fields also have a single-verb umbrella `spatial(...,
#'   model = ...)` that selects the field type by name, mirroring
#'   `temporal(time, type = ...)` and `INLA`'s `f(i, model = ...)`:
#'   `spatial(graph = adj, model = "bym2")` is `bym2(graph = adj)` and
#'   `spatial(lon, lat, model = "spde")` is `spde(lon, lat)`. `model` is one
#'   of `"icar"`, `"bym2"`, `"car"`, `"car_proper"`, `"gp"`, `"multiscale_gp"`,
#'   `"spde"`, `"svc"`; per-model arguments pass through unchanged. The
#'   umbrella also reads a varying-coefficient bar
#'   (`spatial(~ 1 + w || cell, graph = adj)`), so both flavours of
#'   spatially-varying coefficient -- areal over a graph, continuous over
#'   coordinates (`model = "svc"`) -- are written through the same verb.
#'
#'   The continuous fields (`gp()`, `svc()`, `spde()`) require `prior.range =
#'   c(r0, alpha)`, a penalized-complexity prior on the spatial range encoding
#'   `P(range < r0) = alpha` (Fuglstad et al. 2019). The range is in the units
#'   of the coordinates -- the kernel is `exp(-d / range)` -- so choose `r0` as
#'   a distance below which the field's correlation would be surprisingly short:
#'   on unit-square coordinates `prior.range = c(0.1, 0.05)` reads as "a 5%
#'   chance the range is under 0.1". There is no default, deliberately. The
#'   range is weakly identified by the likelihood alone, so a default would be
#'   an invented prior doing real work on the posterior rather than a
#'   convenience.
#'
#'   Random effects also accept `lme4` bar syntax as shorthand for `re()`:
#'   `(1 | g)` is `re(g)`, `(x | g)` is a correlated random intercept and
#'   slope `re(g, type = "slope", covariate = x)`, and `(x || g)` drops the
#'   correlation (`correlated = FALSE`). Use `re()` directly for AR1/RW
#'   structures or other options.
#' @param data data frame of site-level covariates with `nrow(data) ==
#'   nrow(y)`, or a `tobs_data` frame (from [tobs_data()] / [tobs_format()])
#'   bundling the response, site covariates, and visit covariates. When a frame
#'   is passed, `y` and `visits` are taken from it and must not also be supplied.
#' @param family a `tobs_family` object (see [obs_family()] and the concrete
#'   constructors [occu()], [abun()], [cover()], ...).
#' @param detection detection-process formula, e.g. `~ observer + effort`.
#'   Family-dependent: required for [occu()] and [abun()], ignored for
#'   [jsdm()] and (currently) [cover()].
#' @param y response. Shape depends on family:
#'   * [occu()] -- N x J detection-history matrix.
#'   * [abun()] -- N x J integer count matrix.
#'   * `ms_*` -- S x N x J array.
#'   * [cover()] -- length-N vector of cover proportions in \[0, 1\].
#'
#'   For a single-vector-response family ([cover()]) the response may instead
#'   be written on the `formula` left-hand side (`response ~ predictors`), in
#'   which case `y =` is omitted. Supplying the response both on the LHS and via
#'   `y =` errors. Matrix / array / list response families take the response
#'   via `y =` only.
#' @param visits optional visit-level detection covariates. Accepts
#'   either:
#'   * a named list of `[n_sites, max_visits]` matrices (the shape returned by
#'     `tobs_data()` in `det.covs`) -- flattened internally to a long data
#'     frame in site-major order;
#'   * a data frame with `nrow(y) * ncol(y)` rows in site-major order.
#'
#'   When `visits` is provided without a `"formula"` attribute, the
#'   `detection` argument is interpreted as the visit-level detection
#'   formula and the site-level detection design matrix is an intercept
#'   only. To split visit-level and site-level detection covariates
#'   (e.g. visit-level effort plus site-level observer category), pass a
#'   long data frame with `attr(visits, "formula") = ~ effort` and use
#'   `detection = ~ observer` for the site-level terms.
#'
#'   A visit-level covariate must be observed at every surveyed visit (a
#'   non-missing `y`; for the cover arm of a hurdle, a detected visit with a
#'   recorded cover). A missing value there is an error naming the covariate:
#'   set the response to `NA` at that visit, or impute the covariate. Values
#'   at visits that were not surveyed are not read.
#'
#'   For [occu()], a random-effect bar in the visit-level formula is a random
#'   effect over visit rows: `detection = ~ effort + (1 | observer)` with
#'   `observer` a column of `visits` gives each observer its own shift of the
#'   detection logit on the visits it made. It is fitted with
#'   `method = "laplace"` or `"nuts"`, and other families refuse it.
#' @param method inference route, naming a fully-specified path rather than a
#'   pair of orthogonal knobs. Each family accepts a subset of the routes below
#'   (listed per route, from the package's support table); an unsupported
#'   method errors with the list of methods that family supports, and the
#'   structured terms a route carries for a given family are on that family's
#'   help page.
#'   * `"auto"` -- the family's default route (see `default_engine`).
#'   * `"laplace"` -- EM + Laplace with Gaussian marginals (fast default).
#'     Every family except [t_occu()].
#'   * `"laplace_sla"` -- Laplace with skew-corrected (simplified-Laplace)
#'     marginals. [occu()], [dyn_occu()], [int_occu()], [cover()].
#'   * `"laplace_gibbs"` -- an exact MH-within-Gibbs chain over the joint
#'     posterior of the coefficients and the latent states, started at the EM
#'     fit; `$draws` is that chain (with `Rhat` / `ESS`), `$latent_draws` the
#'     paired latent states. Non-spatial models only.
#'   * `"laplace_mi"` -- Laplace with a multiple-imputation correction:
#'     Rubin-pooled complete-data refits.
#'   Both use the same weakly-informative default prior as `"laplace"`.
#'   `priors = FALSE` drops it under `"laplace_mi"`; the Gibbs chain needs a
#'   proper prior, so there it falls back to tulpa's default normal prior.
#'   [occu()], [dyn_occu()], [int_occu()].
#'   * `"pg_gibbs"` -- a Polya-Gamma Gibbs sampler over the exact occupancy
#'     posterior (the spOccupancy `PGOcc` engines). A real MCMC chain
#'     (with `Rhat` / `ESS` diagnostics) that augments with Polya-Gamma
#'     variables, where `"laplace_gibbs"` proposes coefficients from
#'     complete-data Laplace fits. Sampler controls (`n.iter`,
#'     `n.warmup`, `n.chains`, `n.thin`, `seed`, `sigma.beta`). [occu()]
#'     (site-level detection; an `icar()` field on occupancy), [ms_occu()],
#'     [ms_dyn_occu()], [ms_int_occu()], [jsdm()], [ms_count()], and
#'     [t_occu()], whose only route it is.
#'   * `"nested_laplace"` -- multi-block nested Laplace: the structured terms
#'     (areal fields, shared cover-hurdle fields, latent factors) are
#'     integrated over a grid of their hyperparameters. [occu()],
#'     [dyn_occu()], [int_occu()], [dyn_int_occu()], [ms_occu()],
#'     [ms_dyn_occu()], [jsdm()], [count()], [ms_count()], [abun()],
#'     [ms_abun()], [dyn_abun()], [removal()], [distance()], [ms_distance()],
#'     [fp_occu()], [cover()], [occu_cover()], [occu_multiscale_cover()].
#'   * `"nested_laplace_sla"` -- nested Laplace with skew-corrected marginals.
#'     [occu()], [cover()].
#'   * `"nuts"` -- HMC / NUTS sampler (reports Rhat / ESS). [occu()],
#'     [dyn_occu()], [int_occu()], [ms_occu()], [ms_dyn_occu()],
#'     [ms_int_occu()], [jsdm()], [ms_count()], [abun()], [ms_abun()],
#'     [dyn_abun()], [removal()], [distance()], [fp_occu()], [cover()],
#'     [occu_cover()], [ms_occu_cover()], [occu_multiscale_cover()].
#' @param priors optional prior specification. For occupancy families fit
#'   with a Laplace method (`method = "laplace"`, `"laplace_sla"`,
#'   `"nested_laplace"`), pass a list or [occu_priors()] object to set
#'   weakly-informative quadratic priors on the fixed-effect coefficients
#'   (defaults pull the detection intercept toward `p = 0.5` and break the
#'   psi-p identifiability ridge at small `J`). Pass `priors = FALSE` to
#'   disable the default prior and recover the unpenalised MAP. The
#'   `"laplace_gibbs"` / `"laplace_mi"` routes apply the same default prior and
#'   thread it through the correction refits. For NUTS, this
#'   is forwarded to the underlying tulpa engine.
#' @param control list of low-level engine controls. Names follow the
#'   dotted-separator convention. Every default below is resolved from one table
#'   (`.TOBS_ENGINE_DEFAULTS`), so it is a property of the fitting engine rather
#'   than of the family. Where a default differs between the single-species and
#'   community entries, both are given.
#'
#'   Sampler controls (`method = "nuts"`):
#'   * `n.iter` -- post-warmup sampling iterations kept per chain (default 1000);
#'     the total run per chain is `n.iter + n.warmup`.
#'   * `n.warmup` -- warmup / adaptation iterations per chain, discarded
#'     (default 1000).
#'   * `n.thin` -- keep every `n.thin`-th post-warmup draw (default 1). The
#'     kept draws and the per-iteration diagnostics (`divergent`,
#'     `accept_prob`, `treedepth`) are thinned by the same stride.
#'   * `n.chains` -- number of chains, run in one sampler call and pooled
#'     (default 1); the sampler disperses their starting points and gives each
#'     chain its own stream from `seed`. Split-Rhat / bulk / tail ESS are
#'     reported on `$convergence`.
#'   * `n.threads` -- chains run at once (default 1, one after another), on
#'     OpenMP threads. The draws do not depend on it, and it does not change
#'     the thread count inside a single gradient evaluation.
#'   * `n.threads.grad` -- OpenMP threads inside ONE gradient evaluation of a
#'     community NUTS target (`ms_occu()`, `ms_count()` / `jsdm()`,
#'     `ms_abun()`, `ms_dyn_occu()`), whose per-species loop is parallel.
#'     Default 0 leaves the count to OpenMP. The per-species reduction is
#'     serial and order-fixed, so the gradient is the same at any count.
#'     Rejected on the other families.
#'   * `adapt.delta` -- target acceptance probability (default 0.8 on the
#'     single-species families, 0.9 on the community samplers).
#'   * `max.treedepth` -- NUTS maximum tree depth (default 10).
#'   * `seed` -- RNG seed the chains' streams derive from (default 42 on the
#'     single-species families, 1 on the community samplers), stored on
#'     `$seeds`.
#'   * `sigma.beta` -- prior SD on the coefficients (default 10 on the
#'     single-species families and on the log-link community samplers
#'     `ms_count()` / `jsdm()` / `ms_abun()`, whose unit change is
#'     multiplicative; 5 on the logit-link community samplers `ms_occu()`,
#'     `ms_dyn_occu()`, `ms_int_occu()`, `ms_occu_cover()`).
#'   * `sigma.logr` -- prior SD on the community-mean log-dispersion `mu_log_r`
#'     (default 1.5), on the negative-binomial samplers that carry one
#'     (`ms_abun()`, `ms_count()`, `jsdm()`), and on the log-dispersion and
#'     grouped random-effect log-SD of the `abun()` / `removal()` /
#'     `distance()` samplers. At the default this is an
#'     informative prior on the dispersion scale, so raise it to compare the
#'     sampler against a maximum-likelihood target. Ignored under a Poisson
#'     mixture; rejected on the other families.
#'
#'   Sampler controls (`method = "pg_gibbs"`). A conjugate sweep is far cheaper
#'   than a NUTS trajectory, so the chain is longer and two chains run by
#'   default. **`n.iter` counts differently here**: it is the TOTAL number of
#'   sweeps and warmup comes out of it, so the chain keeps `n.iter - n.warmup`
#'   draws, where under `"nuts"` it is the kept count and the run is
#'   `n.iter + n.warmup` long.
#'   * `n.iter` -- total sweeps per chain (default 3000).
#'   * `n.warmup` -- sweeps discarded from the front (default 1500), leaving
#'     1500 kept draws.
#'   * `n.thin` -- keep every `n.thin`-th post-warmup sweep (default 1).
#'   * `n.chains` -- number of chains (default 2, so split-Rhat is available
#'     without a second call).
#'   * `seed` -- base RNG seed (default 1).
#'   * `sigma.beta` -- coefficient prior SD (default 2.5; tighter than the NUTS
#'     one because a conjugate update has no step-size adaptation to absorb a
#'     wide prior). There is deliberately no `adapt.delta` / `max.treedepth`:
#'     those are HMC knobs.
#'   * `n.seeds` -- number of seed-offset refits to fit and LOO-stack into a
#'     `tobs_stack` ensemble (default 1, a single fit). Member `k` uses base
#'     seed `seed + k - 1`. Only meaningful for the stochastic routes
#'     (`"nuts"`, `"pg_gibbs"`, `"laplace_gibbs"`, `"laplace_mi"`); the deterministic Laplace
#'     methods reject it. Seed-variants are statistically identical, so their
#'     stacking weights come out roughly uniform (this is a Monte-Carlo
#'     robustness device) -- pass distinct fits to [tobs_stack()] for a genuine
#'     model average.
#'
#'   Laplace controls (`method = "laplace"` / `"laplace_sla"` /
#'   `"nested_laplace"`): `max.iter`, `tol`, `damping`, `sigma.beta`.
#'   * `logr.sigma.prior` -- Penalized-Complexity prior `c(U, alpha)`
#'     (`P(sigma_log_r > U) = alpha`) on the per-species log-dispersion SD under
#'     `ms_abun(mixture = "negbin" / "zinb")`. Default `NULL`, pure maximum
#'     likelihood. `sigma_log_r` is one scalar variance over species and at few
#'     species can settle near its lower boundary, which shifts `mu_log_r` and
#'     narrows its interval together (see `?ms_abun`); the prior adds curvature
#'     there. `omega.sigma.prior` is the same knob for the structural-zero
#'     variance and does default to `c(1, 0.05)`; when both are set they must be
#'     equal, since one Penalized-Complexity prior is applied across every
#'     regularized block.
#'   * `re.aghq` -- for a formula random effect under `method = "laplace"`, run
#'     the adaptive Gauss-Hermite debias of the variance components after the
#'     EM converges (default `TRUE`). Removes the Laplace small-cluster
#'     attenuation of `sigma` / the RE correlation for binary occupancy; set
#'     `FALSE` for the raw EM (Laplace, `nAGQ = 1`) fit.
#'   * `n.quad` -- quadrature points. One name across several routes, each
#'     integrating a different marginal over a different latent dimension, so
#'     the default is per route rather than one number. `n.quad = 1` is always
#'     the plain Laplace (`nAGQ = 1`) marginal; higher values refine it toward
#'     the exact one.
#'     Formula random effect under `method = "laplace"`: 9. Adaptive
#'     Gauss-Hermite over the exact per-group marginal, debiasing the Laplace
#'     small-cluster attenuation of a binary occupancy variance component.
#'     Binary data carries little information per group, so the refine wants
#'     many nodes.
#'     Community N-mixture (`ms_abun()`): 1, i.e. the EM default. Each species'
#'     count marginal is already informative, so the AGHQ refine barely moves
#'     the community covariances; it is opt-in via `optimizer = "joint_fd"` for
#'     the sparse / rare-species regime. `n.quad.scalar` (default 3, and floored
#'     there) is the trailing per-species log-dispersion / structural-zero-logit
#'     coordinate, integrated separately.
#'     Community joint occupancy-cover (`ms_occu_cover()`): 5. Tensor AGHQ over
#'     the joint per-species RE vector, so the node count is raised to a power
#'     of the RE dimension and stays small.
#'     Latent cover-per-unit (`cover.aggregate = "latent"`): 15 for a beta cover
#'     arm, 1 for lognormal, whose per-unit marginal is closed form and needs no
#'     quadrature at all.
#'     Community `latent()` factors: 5, the Gauss-Hermite nodes the joint site
#'     marginal integrates the factor scores on. Both the loading magnitude and
#'     the score-matched offset are insensitive to it (argmax stable to < 0.4%
#'     against 21 nodes).
#'   * `max.outer` -- for a community family whose `latent()` factors or shared
#'     areal field are fit by block coordinate ascent, the cap on the outer
#'     alternation between the community EM and the field / factor update. A field
#'     run stops at `tol`, so its default 400 is only a cap (a BYM2 field, whose
#'     iid part overlaps a site covariate's effect, takes tens to a few hundred
#'     passes); a factor block does not stop early, and each family sets its own budget from a measured
#'     bias curve (150 on `ms_count()` / `jsdm()` / `ms_occu()`, 25 elsewhere).
#'   * `factor.starts` -- candidate starting directions the first factor pass
#'     selects over, on the joint marginal. Each costs a full loading EM against
#'     that family's oracle, so the default is per family: 1 on `ms_abun()`
#'     (measured to buy nothing there against a 2.0-2.3x cost), 8 elsewhere.
#'     Accepted only by the families fit this way; the resolved value, and
#'     `max.outer` / `n.quad` alongside it, is reported as `fit$latent_control`.
#'   * `re.lkj` -- LKJ shape (`eta`) regularizing a *correlated* random slope's
#'     correlation in the `re.aghq` refine (default 1.5). Pulls a
#'     weakly-identified RE correlation off the `+-1` boundary toward 0 without
#'     touching the marginal SDs; `re.lkj = 1` disables it (uniform). No effect
#'     on intercept / uncorrelated terms.
#'   * `sd.load` -- prior SD on a spatial-factor loading in the community
#'     occupancy-cover fit (default 1). The auto-rank ladder selects `K` by
#'     marginal evidence under this prior, so the selection fit and the final
#'     fit necessarily read the same value.
#'   * `inner.solver` -- for a spatial community N-mixture (`ms_abun()` with an
#'     `icar()` / `bym2()` / `car_proper()` field on the abundance arm), the
#'     inner solver integrating the shared field given the community: `"em"`
#'     (default) the closed-form Laplace-EM M-step, or `"newton"` the exact-
#'     Newton shared-field solve alternated with a tulpa AGHQ community debias.
#'     Both integrate the field hyperparameter on the outer grid and return the
#'     same fit object; `"newton"` is Poisson- and areal-only, and markedly
#'     slower (an FD-gradient profile loop per grid node) -- an accuracy /
#'     validation alternative, not the production default.
#'   * `integration` -- how the in-package spatial / community nested-Laplace
#'     fitters integrate the outer field hyperparameters (`tau`, `rho`, `sigma`,
#'     `range`): `"grid"` (default) a fixed tensor grid, or `"ccd"` a mode-centred
#'     central-composite design placed at the marginal-likelihood mode and scaled
#'     by the outer posterior covariance, with the outer PSIS Pareto-k reported on
#'     `fit$spatial_pareto_k`. CCD declines to the grid when the outer curvature
#'     is ill-conditioned (a weakly-identified axis) or for a single positive
#'     hyperparameter; `fit$spatial_integration` records which ran. Each outer
#'     node is a full inner solve, so `"ccd"` adds a mode-find without a node
#'     saving on these coarse grids -- it is opt-in, most useful when a
#'     multi-axis hyperparameter posterior is well identified.
#'   * `adaptive.grid.cutoff`, `adaptive.grid.stride`, `adaptive.grid.max.frac`,
#'     `adaptive.grid.min.cells` -- tuning for `integration = "grid_adaptive"` on
#'     the joint-coupled spatial families (`occu_cover()`, `cover()`, `occu()`
#'     spatial, `occu_multiscale_cover()`), which the engine hosts alongside
#'     `"grid"` and `"ccd"`. That integrator evaluates a strict subset of the
#'     same tensor lattice -- it floods outward from the posterior mode and keeps
#'     the cells within `adaptive.grid.cutoff` log-density of the peak -- and
#'     declines back to the dense tensor when the kept region would rival it, so
#'     it trades inner solves for nothing but resolution of the hyperparameter
#'     tails. `adaptive.grid.cutoff` is the keep / expand radius (larger keeps
#'     more cells, closer to the dense tensor), `adaptive.grid.stride` the
#'     coarse-seed subsample stride per axis, `adaptive.grid.max.frac` the
#'     kept-fraction ceiling past which it declines, and
#'     `adaptive.grid.min.cells` the smallest dense tensor worth the machinery.
#'     Unset leaves each at the engine default. These are a DIFFERENT mechanism
#'     from `adaptive.grid` / `adaptive.grid.edge.thresh` /
#'     `adaptive.grid.max.passes`, which refine an already-integrated grid; the
#'     two compose and neither implies the other. The saving is largest where a
#'     fit carries several outer axes -- two spatial arms (a shared field plus an
#'     arm-specific one) put three on the grid, which `integration = "auto"`
#'     resolves to the dense tensor.
#'   * `max.grid.cells` -- for the same joint-coupled spatial families, an
#'     opt-in ceiling on the dense outer tensor's cell count (the engine's
#'     `max_grid_cells`, unset by default). A grid past it is refused before any
#'     inner solve, with the axes that produced the count. The count is the
#'     number of inner solves: two copied field blocks at the default field-SD
#'     and copy axes cross to 2500 latent cells, and an active positive-arm
#'     dispersion grid multiplies that by its node count. Unset, a tensor of any
#'     size is solved, including the one a declined `integration =
#'     "grid_adaptive"` falls back to, and one past 2048 cells is announced with
#'     a warning first.
#'   * `diagnose.k` -- for the joint-coupled spatial families (`occu_cover()`,
#'     `occu()` spatial, `occu_multiscale_cover()`), whether to score the outer
#'     hyperparameter Gaussian summary with an importance-sampling Pareto-k.
#'     Defaults `FALSE` (it re-solves the inner Laplace on the full field
#'     `k.samples` times). When `TRUE`, the fit carries
#'     `pareto_k` (`< 0.7` = reliable summary), `pareto_k_is_ess` (the
#'     importance-sampling ESS on the PSIS-smoothed weights; `/ k.samples` is the
#'     relative IS efficiency), and
#'     `pareto_k_proposal_source` at the top level (and in [glance()]).
#'     `pareto_k_proposal_source` is `"mode_hessian"` when the
#'     importance proposal came from the Laplace curvature at the hyperparameter
#'     mode -- curvature-backed, so the k-hat stays trustworthy even when a sharp
#'     posterior collapses the integration grid -- or `"grid_moment"` when it came
#'     from the grid-weighted node covariance, the regime to watch as the grid
#'     concentrates.
#'   Stochastic-correction controls (`"laplace_gibbs"` / `"laplace_mi"`):
#'   `n.gibbs` (total Gibbs sweeps, warmup included; default 2000),
#'   `gibbs.warmup` (default `n.gibbs %/% 2`), `gibbs.thin` (default 1),
#'   `gibbs.mh.steps` (MH steps per sweep, default 1), `gibbs.scale` (proposal
#'   scale, default 1), `n.imputations` (MI draw count) and `seed` (stored on
#'   `$seed`).
#'
#'   Progress controls (every method): `progress` toggles the console
#'   iteration / grid bar (default `TRUE` in an interactive session, `FALSE`
#'   otherwise), `progress.every` and
#'   `progress.throttle` set its emit cadence, and `progress.file` names a
#'   heartbeat file rewritten with `"<done> <total> <elapsed_s> <eta_s>"`. The
#'   file is the channel that survives a detached run, where a console flush
#'   does not, and it is written whenever it is set regardless of `progress`.
#'   The environment variable `TULPAOBS_PROGRESS` sets the console default
#'   for the whole session: `0` (also `false` / `no` / `off`) turns it off,
#'   any other value turns it on -- for a batch or CI run whose caller
#'   cannot pass `control` to each individual fit; an explicit
#'   `control$progress` still wins.
#'
#'   Control names are validated against the chosen `method`: passing a
#'   sampler control (e.g. `n.chains`) to a Laplace method, a Laplace control
#'   (e.g. `max.iter`) to `"nuts"`, `seed` to a deterministic route, or an
#'   unrecognized name raises an error rather than being silently ignored.
#' @param by optional name of a species column for a per-species batched fit
#'   (`occu_cover()` / `cover()` only). When supplied, `data` is a long,
#'   plot-level frame: one row per site-visit (`occu_cover()`) or per site
#'   (`cover()`), with `by` giving the species. `tobs()` splits `data` by that
#'   column, builds each species' response onto one shared site x visit grid
#'   (via [tobs_data()]), fits the B species independently, and returns a
#'   `tobs_batch`. Per-species fits are statistically independent (no pooling) --
#'   identical to fitting each species with a separate single-species `tobs()`
#'   call; for a community model that borrows strength across species use
#'   [ms_occu_cover()]. The long -> response pivot needs the column names: pass
#'   `site = ` and `response = ` (the detection 0/1 column for `occu_cover()`,
#'   the cover column for `cover()`), plus, for `occu_cover()`, `visit = ` (the
#'   replicate column) and `y.pos = ` (the cover column) and any visit-level
#'   `det.covs = `. Site-level covariates (those the `formula` / `detection`
#'   reference at the cell level) are read as the first row per site, the way
#'   [tobs_data()]`(occ.covs = )` does.
#'
#'   The same long-frame contract drives a SINGLE `occu_cover()` fit when `by`
#'   is omitted: pass `site = `, `visit = `, `response = ` (the 0/1 detection
#'   column) and `y.pos = ` (the cover column), plus any visit-level
#'   `det.covs = `, with a long, plot-level `data`, and `tobs()` builds the
#'   paired occurrence / cover arms and the site-level design for you -- the
#'   by= batch reduced to one species, so you no longer hand-build the two
#'   responses and align them. The arms default to the compact (ragged) layout
#'   on the nested-Laplace route (no per-site visit cap); set
#'   `control$compact = FALSE` for the dense grid. See [occu_cover_inputs()] to
#'   build and inspect the arms without fitting.
#'
#'   The long-frame `response =` here names a COLUMN of `data` (the pivot key
#'   holding the detection / cover values). It is a separate argument from the
#'   positive-part distribution the family constructor takes
#'   (`cover(response = "beta")`, `occu_cover(response = "lognormal")`), which
#'   selects the cover-arm likelihood rather than a data column. Both may appear
#'   in one call -- `tobs(long, family = cover(response = "beta"), site = ,
#'   response = "cover.flat", ...)` -- and do not interact.
#' @param ... family-specific named arguments forwarded to the underlying
#'   engine builder.
#'
#' @return An object of class `c("tobs_fit", "<family>_fit", "tulpa_fit")`.
#'   When `control$n.seeds > 1`, a `tobs_stack` ensemble of the seed-offset
#'   refits is returned instead (see [tobs_stack()]). When `by` is supplied, a
#'   `tobs_batch` of per-species fits is returned (see [tobs_get()]).
#'
#' @examples
#' \donttest{
#' # Single-season occupancy
#' sim <- simulate_occu(N = 100, J = 3, n.occ.covs = 1, n.det.covs = 1,
#'                      seed = 1)
#' fit <- tobs(
#'   formula   = ~ occ_cov1,
#'   data      = sim$data,
#'   family    = occu(),
#'   detection = ~ det_cov1,
#'   y         = sim$y,
#'   method    = "laplace",
#'   control   = list(verbose = FALSE, progress = FALSE)
#' )
#' summary(fit)
#' }
#'
#' @export
tobs <- function(formula,
                 data,
                 family,
                 occurrence = NULL,
                 detection  = NULL,
                 positive   = NULL,
                 y          = NULL,
                 visits     = NULL,
                 method     = c("auto", "laplace", "laplace_sla",
                                "laplace_gibbs", "laplace_mi", "pg_gibbs",
                                "nested_laplace", "nested_laplace_sla", "nuts"),
                 priors     = NULL,
                 control    = list(),
                 by         = NULL,
                 ...) {

  method <- match.arg(method)

  # A pre-built `tobs_data` frame stands in for the (data, y, visits) triple:
  # unpack it into the same arguments raw inputs use, so a frame routes through
  # one validated entry rather than a parallel pipeline. The frame's site-level
  # `occ.covs` becomes `data`, its response `y`, and its `det.covs` the `visits`.
  if (inherits(data, "tobs_data")) {
    unpacked <- .tobs_unpack_frame(data, y = y, visits = visits)
    data   <- unpacked$data
    y      <- unpacked$y
    visits <- unpacked$visits
  }

  # `occurrence` is the state-process formula's name for the occu_cover() /
  # cover() hurdle, reading symmetrically with `detection` and `positive`. It is
  # the front-door name for `formula`; give one of the two.
  if (!is.null(occurrence)) {
    if (!missing(formula) && !is.null(formula)) {
      stop("Give the state-process formula as `occurrence`, not both ",
           "`occurrence` and `formula`.", call. = FALSE)
    }
    if (!is.null(list(...)$presence)) {
      stop("Give the state-process formula as `occurrence`, not both ",
           "`occurrence` and `presence`.", call. = FALSE)
    }
    formula <- occurrence
  }
  if (missing(formula) || is.null(formula)) {
    # cover() per-arm mode: `presence =` / `positive =` formulas stand in for a
    # shared state formula (arm = formula). The presence formula seeds the
    # pipeline; the cover encoder reads both per-arm formulas.
    .tobs_dots <- list(...)
    if (inherits(family, "tobs_family") && identical(family$name, "cover") &&
        !is.null(.tobs_dots[["presence"]])) {
      formula <- .tobs_dots[["presence"]]
    } else {
      stop("A state-process formula is required (`occurrence =` for the cover ",
           "hurdle, `formula =` otherwise).", call. = FALSE)
    }
  }

  if (missing(family)) {
    stop(
      "`family` is required. Use one of: occu(), dyn_occu(), ms_occu(), ",
      "int_occu(), jsdm(), abun(), cover(), ... See `?obs_family` for the ",
      "full list.",
      call. = FALSE
    )
  }
  if (!inherits(family, "tobs_family")) {
    stop(
      "`family` must be a tobs_family object (e.g. occu() or abun()), ",
      "not a ", paste(class(family), collapse = "/"), ".",
      call. = FALSE
    )
  }

  # Per-species batched fit (`by = "<species_col>"`). `data` is long / plot-level
  # here; split it by species, build each species' response onto one shared
  # site x visit grid by REUSING the single-species long -> matrix construction
  # (tobs_data()), then route the per-species responses through the same batched-
  # independent driver as the hand-built multi-response `y` list below. Returns a
  # `tobs_batch`. Scoped to occu_cover() / cover() (the families with a per-plot
  # response that a species column splits); errors for any other family.
  # `positive` is a formal of tobs() but the per-species / batch / ensemble
  # sub-fits below thread the cover positive-arm formula through their `dots`
  # (the old `...` spelling). Fold it back in so those paths still receive it.
  fwd_dots <- list(...)
  if (!is.null(positive)) fwd_dots[["positive"]] <- positive

  if (!is.null(by)) {
    return(.tobs_fit_by_species(
      formula = formula, data = data, family = family, detection = detection,
      visits = visits, method = method, priors = priors, control = control,
      by = by, dots = fwd_dots))
  }

  # Single occu_cover() fit from a long / plot-level frame: the same long-frame
  # contract the by= batch path accepts, minus the species split. The signal is
  # `response = "<col>"` (a column name) on an occu_cover() family handed a
  # data-frame `data`; build the paired occurrence / cover arms and the shared
  # site / visit design with the SAME builder the by= loop uses, then fall
  # through to the normal single-fit dispatch -- so the caller does not hand-roll
  # tobs_data() twice plus the alignment check. `compact` defaults on for the
  # nested-Laplace route (the joint engine reads the ragged arms with no per-site
  # visit cap) and is overridable via control$compact.
  if (is.null(by) && identical(family$name, "occu_cover") &&
      is.data.frame(data) && !is.null(fwd_dots[["response"]])) {
    if (!is.null(y)) {
      stop("occu_cover(): supply the long-frame `response = ` OR a pre-built ",
           "`y = `, not both.", call. = FALSE)
    }
    eng     <- .tobs_resolve_method(method, family)$engine
    compact <- control[["compact"]] %||% identical(eng, "nested_laplace")
    control[["compact"]] <- NULL        # long-frame build knob, not a fitter control
    pos_type <- .occu_cover_pos_type(family$params$positive)
    arms <- .occu_cover_arms_from_long_call(data, visits, fwd_dots, compact,
                                            pos_type = pos_type)
    data   <- arms$site_data
    y      <- arms$y
    visits <- arms$visits
    fwd_dots[["y.pos"]]    <- arms$y_pos
    fwd_dots[["response"]] <- NULL
    fwd_dots[["site"]]     <- NULL
    fwd_dots[["det.covs"]] <- NULL
    fwd_dots[["occ.covs"]] <- NULL
    fwd_dots[["coords"]]   <- NULL
  }

  # Response on the top formula LHS. A single-vector-response family (cover
  # hurdle; family$response == "vector") may carry its response on the formula LHS
  # -- `cover.flat ~ predictors` -- and drop `y =`. Resolve the LHS to `y` and
  # strip `formula` to one-sided here, so the rest of the pipeline (dispatchers,
  # encoders, structured-term parser) sees the unchanged one-sided interface.
  # Matrix / array / list families take their response via `y =` only; a two-sided
  # formula for those errors with a pointer to `?tobs`.
  resolved <- .tobs_resolve_response_lhs(formula, y, family, data)
  formula  <- resolved$formula
  y        <- resolved$y

  # Batched multi-response: occu_cover with `y` a list of >= 2 response matrices
  # (or a 3D array [n_sites x max_visits x B]) fits B species, each with the
  # per-species model, and returns a `tobs_batch`. Intercept here so each
  # species replays the full single-species tobs() pipeline below -- making
  # every per-species fit byte-identical to an independent fit (the validation
  # oracle for the fused block-diagonal backend; see R/occu_cover_batch.R).
  if (identical(family$name, "occu_cover")) {
    B <- .tobs_multiresponse_n(y)
    if (!is.null(B) && B >= 2L) {
      return(.tobs_fit_occu_cover_batch(
        tobs_args = list(formula = formula, data = data, family = family,
                         detection = detection, visits = visits,
                         method = method, priors = priors, control = control,
                         dots = fwd_dots),
        y = y, B = B
      ))
    }
  }

  route   <- .tobs_resolve_method(method, family)
  engine  <- route$engine
  approx  <- route$approx

  # Reject control options that the resolved method does not use, rather than
  # silently swallowing them via the splat into `.tobs_fit_model()`'s `...`.
  .tobs_validate_control(control, route, family)

  # Outer-grid progress. Surface control$progress[.every/.throttle/ .file] to
  # every nested-Laplace grid below -- tulpa's nested fitters and the tulpaObs
  # N-mixture spatial fitters read the scoped `tulpa.nl_progress` option. Restored
  # on exit so it never leaks past this fit.
  .op_nl_progress <- options(tulpa.nl_progress = .tobs_progress_opt(control))
  on.exit(options(.op_nl_progress), add = TRUE)

  # Gibbs / MI corrections thread the fixed-effect prior through their refits,
  # so the `"laplace_gibbs"` / `"laplace_mi"` routes use the same
  # weakly-informative default prior as `"laplace"`. Pass `priors = FALSE` to
  # recover the unpenalised correction.

  # Backend coverage is enforced centrally: each working family declares the
  # methods it actually supports (`.tobs_family_methods`). Reject an unsupported
  # method with a pointer to the supported set, rather than silently downgrading
  # the engine (e.g. nested_laplace -> single-Laplace) and then mislabelling
  # `fit$method`.
  .tobs_validate_family_method(route$method, family)

  # n.seeds > 1: fit K members under offset RNG seeds and LOO-stack them (see
  # `tobs_stack()`). Control validation has already rejected `n.seeds` on the
  # deterministic Laplace routes, where seed-variants would be identical.
  n_seeds <- control[["n.seeds"]]
  if (!is.null(n_seeds) && as.integer(n_seeds) > 1L) {
    K           <- as.integer(n_seeds)
    base_seed   <- as.integer(control[["seed"]] %||% 42L)
    member_ctrl <- control
    member_ctrl[["n.seeds"]] <- NULL
    members <- lapply(seq_len(K), function(i) {
      ci <- member_ctrl
      ci[["seed"]] <- base_seed + i - 1L
      tobs(formula = formula, data = data, family = family,
           detection = detection, positive = positive, y = y, visits = visits,
           method = method, priors = priors, control = ci, ...)
    })
    names(members) <- paste0("seed", base_seed + seq_len(K) - 1L)
    return(tobs_stack(members))
  }
  control[["n.seeds"]] <- NULL   # orchestration knob, not a fitter argument

  # Canonical response totals (sites x visits, plus sources for the integrated
  # families), reported once before dispatch under control$verbose and stored on
  # the returned fit. n_sites is anchored to the site-level data the design binds
  # to. Computed only on the single-fit path; the n.seeds / by / multi-response
  # branches above each return their own container, and every leaf fit reports
  # itself when it reaches here.
  dims <- .tobs_input_dims(y)
  if (is.data.frame(data)) dims$n_sites <- nrow(data)
  if (isTRUE(control[["verbose"]])) {
    message(.tobs_input_message(family$name, dims$n_sites,
                                dims$max_visits, dims$n_sources))
  }

  dispatch <- switch(
    family$name,
    occu     = .dispatch_occu,
    dyn_occu = .dispatch_dyn_occu,
    ms_occu  = .dispatch_ms_occu,
    int_occu = .dispatch_int_occu,
    jsdm     = .dispatch_jsdm,
    count    = .dispatch_count,
    ms_count = .dispatch_ms_count,
    abun     = .dispatch_abun,
    royle_nichols = .dispatch_royle_nichols,
    occu_ttd        = .dispatch_occu_ttd,
    occu_multi      = .dispatch_occu_multi,
    double_observer = .dispatch_double_observer,
    gdistremoval    = .dispatch_gdistremoval,
    distsamp_open   = .dispatch_distsamp_open,
    dyn_int_occu    = .dispatch_dyn_int_occu,
    t_occu          = .dispatch_t_occu,
    ms_abun  = .dispatch_ms_abun,
    removal  = .dispatch_removal,
    distance = .dispatch_distance,
    ms_distance = .dispatch_ms_distance,
    fp_occu  = .dispatch_fp_occu,
    dyn_abun = .dispatch_dyn_abun,
    cover    = .dispatch_cover,
    occu_cover = .dispatch_occu_cover,
    occu_multiscale_cover = .dispatch_occu_multiscale_cover,
    ms_occu_cover = .dispatch_ms_occu_cover,
    occu_categorical = .dispatch_occu_categorical,
    ms_dyn_occu = .dispatch_ms_dyn_occu,
    ms_int_occu = .dispatch_ms_int_occu,
    stop(sprintf(
      "Internal error: family '%s' has no dispatcher.",
      family$name
    ), call. = FALSE)
  )

  # `positive` (the cover-hurdle positive-arm formula) is a formal argument that
  # the cover dispatchers consume as `dots$positive`; `fwd_dots` folded it back
  # into the splat above.
  fit <- do.call(dispatch, c(
    list(formula    = formula,
         data       = data,
         family     = family,
         detection  = detection,
         y          = y,
         visits     = visits,
         engine     = engine,
         approx     = approx,
         correction = route$correction,
         priors     = priors,
         control    = control),
    fwd_dots
  ))

  if (!inherits(fit, "tobs_fit")) {
    class(fit) <- c("tobs_fit", class(fit))
  }
  attr(fit, "tobs_family") <- family
  # Record the resolved public route for provenance / reproducibility: `method`
  # is still "auto" when the caller took the family's default, and the fitters
  # branch on this field (`identical(object$method, "nuts")`), so writing the
  # unresolved name here clobbered the concrete label they had already set.
  fit$method <- route$method
  fit$dims   <- dims
  # Provenance of `$draws` for the chain-vs-iid diagnostic gate. tulpa reads an
  # unstamped fit as a chain, so a Laplace fit would otherwise have Rhat / ESS
  # computed on its i.i.d. approximation draws and pass `check_diagnostics()`.
  fit$draws_kind <- fit$draws_kind %||% route$draws
  # tulpa's sampler-diagnostic gates (plot_energy() / plot_divergences() /
  # diagnostic_summary()) read `fit$backend == "hmc"`; every tulpaObs NUTS
  # fitter runs the engine's HMC/NUTS sampler and none of them stamp this
  # themselves, so those gates read "unknown" and refuse even on a fit that
  # ran the sampler and has real `divergent`/`accept_prob` to show.
  if (identical(route$engine, "nuts")) {
    fit$backend <- fit$backend %||% "hmc"
  }
  # The resolved arguments this fit was actually built from -- `formula`/`y`
  # already LHS-resolved, `method` still the caller's own spelling (including
  # "auto"), `control` post n.seeds-strip -- so `update.tobs_fit()` can re-enter
  # `tobs()` through this SAME single-fit path for every family, instead of
  # calling the internal single-species fitter directly (#335): that skipped
  # the family dispatcher entirely, so it errored on every family that isn't
  # occu/dyn_occu/int_occu/fp_occu/abun and silently returned a Laplace refit
  # on the families that are. `fwd_dots` folds `positive` and every
  # family-specific extra (`species`, `response`, ...) back in, matching what
  # dispatch was actually called with above.
  fit$tobs_call <- c(
    list(formula = formula, data = data, family = family, detection = detection,
         y = y, visits = visits, method = method, priors = priors,
         control = control),
    fwd_dots
  )
  # Last stop before the fit reaches the user, and the only point every family
  # passes through: a route whose fitter did not record its field's eta offset
  # gets it derived from the field the fit reports, so no door rebuilds eta
  # without it (R/field_offset.R). A no-op wherever the fitter already did it.
  fit <- .tobs_default_field_eta_offset(fit)
  fit <- .tobs_attach_sampled_loglik(fit)
  .tobs_finalize_convergence(fit, family)
}


# Normalize the outer-grid progress knobs from a `control` list into the scoped
# `tulpa.nl_progress` option value read by tulpa's nested-Laplace fitters and the
# tulpaObs N-mixture spatial fitters ( /). The flushed cell-k/n_grid + ETA
# reporter is ON by default, matching the cover()/occu_cover() hurdle paths; set
# control$progress = FALSE to silence it. `progress.file` adds a heartbeat file
# for detached runs, written whenever it is non-empty regardless of the console
# bar.
.tobs_progress_opt <- function(control) {
  list(
    # `[[` (exact) not `$`: `control$progress` prefix-matches `progress.file`,
    # so a fit that sets only progress.file would otherwise read the file path
    # string as the console flag.
    progress          = control[["progress"]] %||% .tobs_progress_default(),
    progress_every    = as.integer(control$progress.every    %||% 0L),
    progress_throttle = as.numeric(control$progress.throttle %||% 2),
    progress_file     = as.character(control$progress.file    %||% "")
  )
}

# Default for the console progress bar, used when a fit does not set
# `control$progress` either way. On in an interactive session, off otherwise:
# a test suite, a knitted document or any redirected batch run would emit every
# fit's bar into one log, burying the output that is actually read there.
# `TULPAOBS_PROGRESS` overrides that for the whole process: `0` (also `false` /
# `no` / `off`) turns it off, any other non-empty value turns it on.
#
# An explicit `control$progress` still wins in both directions, so a fit that
# asks for the bar keeps it under the env var, and the heartbeat file
# (`progress.file`) is a separate channel this does not touch -- it is the only
# liveness signal on a detached run, and silencing the console must not take it
# with it.
.tobs_progress_default <- function() {
  v <- tolower(trimws(Sys.getenv("TULPAOBS_PROGRESS", "")))
  if (!nzchar(v)) return(interactive())
  !(v %in% c("0", "false", "no", "off"))
}

# The four cpp-side progress arguments for the tulpaObs N-mixture spatial
# entries (which run their own outer grids, not tulpa's driver). Reads the same
# scoped `tulpa.nl_progress` option `tobs()` sets, so a single control surfaces
# to every spatial backend.
.tobs_nl_progress_cpp <- function() {
  p <- getOption("tulpa.nl_progress", NULL)
  if (!is.list(p)) p <- .tobs_progress_opt(list())
  list(progress          = isTRUE(p$progress),
       progress_every    = as.integer(p$progress_every),
       progress_throttle = as.numeric(p$progress_throttle),
       progress_file     = as.character(p$progress_file))
}

# Call an N-mixture spatial cpp entry with the four progress arguments appended
# from the scoped option. One injection point for every nmix spatial backend.
.cpp_nmix_progress <- function(.fn, ...) {
  do.call(.fn, c(list(...), .tobs_nl_progress_cpp()))
}


