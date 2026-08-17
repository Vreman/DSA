### compare_dsa.R ###
###
### Compares two ways of running a one-way sensitivity analysis on a health-
### economic decision model:
###
###   1. Vreman-style PDSA (the "exact" arm, run_owsa_psa()): for one parameter
###      at a time, sweep it across its own distribution's percentile grid
###      (2.5%, 7.5%, ..., 97.5%). At EACH grid point, run a full inner Monte
###      Carlo PSA over every OTHER parameter and average the outcome. This is
###      what PDSA.R in this repo does (see the parval/aggregate() logic there)
###      -- it is expensive because it reruns the model grid_points x inner_n
###      times per swept parameter.
###
###   2. dampack::owsa() (the "regression" arm, run_regression_owsa()): draw
###      ONE joint PSA sample (every parameter varying together, same as any
###      standard PSA), then fit a polynomial regression metamodel per
###      parameter to that single sample and predict the outcome across a
###      grid of that parameter's values. Cheap -- one PSA run, reused for
###      every parameter -- but the prediction is only as good as the
###      regression fit, which is typically order 2 (a parabola) by default.
###
### The point of this file: quantify how much accuracy the regression arm
### trades away for its speed, and WHERE that error concentrates. The expected
### answer, and what the toy-model tests in this repo's history confirmed, is
### that the two arms agree closely in the middle of a parameter's range and
### diverge most at the tails (2.5%/97.5%) and at any structural kink the
### metamodel's polynomial can't represent (e.g. an ICER dominance-boundary
### crossing, a floor/ceiling, a threshold effect).
###
### ----------------------------- WORKFLOW ------------------------------- ###
###
### To use this on a real model:
###
###  1. Write your model as a function FUN(param1, param2, ..., ...) that
###     takes each parameter as a named scalar argument and returns a
###     data.frame with one row per strategy: columns Strategy, Cost, Effect
###     (plus any other outcome you want to sweep, e.g. an already-computed
###     NMB column). See "Model function contract" below for the exact rules.
###
###  2. For every parameter FUN takes, decide a distributional family and
###     write its quantile function, e.g.
###       quantile_fns <- list(
###         cost_A  = function(p) qgamma(p, shape = 10, rate = 0.01),
###         util_A  = function(p) qbeta(p, shape1 = 40, shape2 = 10),
###         rr_B    = function(p) qlnorm(p, meanlog = log(0.8), sdlog = 0.15)
###       )
###     (This is the same distribution-family choice that had to happen
###     upstream of PDSA.R's input CSVs -- Beta for probabilities/utilities,
###     Gamma/Lognormal for costs and relative risks, Normal/Uniform when you
###     only have a mean+SD or a bare range. See pdsa_functions.R's header
###     for that mapping.)
###
###  3. Pick which parameters actually need the expensive exact PDSA sweep
###     (sweep_params). Vreman PDSA cost scales as
###       n_sweep_params x length(grid) x inner_n x [cost of one FUN call]
###     so restricting sweep_params to your most decision-relevant parameters
###     (rather than all of them) keeps this tractable. Every parameter still
###     needs a quantile_fns entry even if it isn't swept, because it's
###     varied in the inner PSA loop for whichever parameter IS being swept.
###
###  4. Run compare_dsa_workflow() (see below) -- one call that runs both
###     arms, merges them per parameter, and returns a tail-vs-center
###     divergence summary plus the raw comparison table.
###
###  5. Look at the tail_summary: parameters where tail divergence is small
###     relative to center divergence are safe to report from the cheap
###     dampack::owsa() regression alone in future analyses. Parameters where
###     the tail diverges a lot need the exact PDSA sweep (or a higher
###     poly.order, tested against the exact arm again) to trust the tails.
###
### ----------------------- Model function contract ----------------------- ###
###
###   FUN <- function(param1 = <basecase1>, param2 = <basecase2>, ..., ...) {
###     ... your model logic ...
###     data.frame(Strategy = c("A", "B", ...),
###                Cost     = c(...),
###                Effect   = c(...))    # or whatever outcome column you sweep
###   }
###
### Rules:
###   - Every argument name must exactly match a name in quantile_fns /
###     params_basecase.
###   - FUN must accept scalar values for every parameter and return exactly
###     one row per strategy, in the same strategy order every call.
###   - Include `...` in FUN's signature so it silently ignores any extra
###     named arguments -- run_owsa_psa()/run_regression_owsa() always pass
###     the full parameter set, including parameters FUN's particular outcome
###     doesn't use.
###   - FUN is called once per row inside these functions (not vectorized).
###     For a cheap closed-form model this is fine; for an expensive model
###     (long Markov trace, external simulator) this loop cost is unavoidable
###     regardless -- your model's own runtime will dominate either way.
###
### --------------------------------------------------------------------- ###

suppressMessages(library(dampack))
suppressMessages(library(ggplot2))
source("pdsa_functions.R") # expects to be sourced with working dir at repo root

### ------------------------------ Exact arm --------------------------------- ###

#' One-way DSA swept over each parameter's OWN percentile grid, with every
#' OTHER parameter held fixed at its base-case value.
#'
#' This is the SDSA/DDSA-equivalent exact arm (deterministic point estimate
#' per grid point, no inner PSA) -- included mainly as a cheap sanity check
#' for run_owsa_psa(): if a parameter's effect on the outcome is linear, the
#' PDSA (inner-PSA-averaged) curve and this one-way curve should coincide up
#' to Monte Carlo noise, since averaging a linear function over a
#' distribution just returns the function at the distribution's mean.
#'
#' Differs from dampack::run_owsa_det() in how the grid is built: that
#' function spaces nsamp points evenly in raw parameter VALUE between a
#' min/max you supply. This function spaces points evenly in PROBABILITY
#' (the percentile grid) and maps each probability through the parameter's
#' own quantile function. For a skewed distribution (e.g. Gamma-distributed
#' cost) these are different grids -- percentile spacing puts more points
#' where the distribution has more probability mass; even-value spacing does
#' not.
#'
#' @param quantile_fns Named list, one quantile function per swept parameter,
#'   e.g. \code{list(cost_A = function(p) qgamma(p, shape = 10, rate = 0.01))}.
#'   Only parameters you intend to sweep need to be here (unlike
#'   run_owsa_psa(), there is no inner loop, so no other parameters are
#'   needed).
#' @param params_basecase Named list giving a base-case value for EVERY
#'   argument FUN takes (including parameters not being swept -- they are
#'   held fixed at this value throughout).
#' @param FUN Model function; see "Model function contract" in the file
#'   header.
#' @param outcome Character; name of the outcome column in FUN's returned
#'   data.frame to sweep (e.g. "Effect", "Cost", or a precomputed "NMB").
#' @param strategies Character vector of strategy names, in the same row
#'   order FUN returns them.
#' @param grid Numeric vector of probabilities to sweep, default
#'   \code{percentile_grid()} (21 points, 2.5%..97.5%, from pdsa_functions.R).
#'
#' @return A dampack \code{owsa}-class data.frame with columns
#'   \code{parameter, strategy, param_val, outcome_val} -- one row per
#'   (swept parameter, strategy, grid point).
#'
#' @examples
#' FUN <- function(x = 0.5, y = 1, ...) {
#'   data.frame(Strategy = "S", Cost = 1000, Effect = (0.8 - 2*(x-0.5)^2) * y)
#' }
#' ow <- run_exact_owsa_percentile(
#'   quantile_fns    = list(x = function(p) qunif(p, 0, 1)),
#'   params_basecase = list(x = 0.5, y = 1),
#'   FUN = FUN, outcome = "Effect", strategies = "S"
#' )
run_exact_owsa_percentile <- function(quantile_fns, params_basecase, FUN,
                                       outcome, strategies, grid = percentile_grid()) {
  params <- names(quantile_fns)
  param_table_all <- NULL
  outcome_rows <- NULL

  for (p in params) {
    vals <- quantile_fns[[p]](grid)
    out_mat <- do.call(rbind, lapply(vals, function(v) {
      args <- params_basecase
      args[[p]] <- v
      res <- do.call(FUN, args)
      setNames(res[[outcome]], strategies)
    }))
    colnames(out_mat) <- strategies
    outcome_rows <- rbind(outcome_rows, out_mat)
    param_table_all <- rbind(param_table_all, data.frame(parameter = p, paramval = vals))
  }

  dsa_obj <- create_dsa_oneway(parameters = param_table_all,
                                other_outcome = as.data.frame(outcome_rows),
                                strategies = strategies)
  owsa(dsa_obj, outcome = "eff")
}

#' Exact Vreman-style PDSA: outer sweep over one parameter's percentile grid,
#' with a full inner Monte Carlo PSA over every OTHER parameter's own
#' distribution at each outer grid point, mean outcome per point.
#'
#' This is the "ground truth" arm this file compares against
#' run_regression_owsa()'s cheap metamodel -- and it directly mirrors what
#' PDSA.R in this repo does with its externally-generated CSVs (outer =
#' ScenarioNumb 1..21 per parameter, inner = the ~10,000 PSA draws per
#' scenario that get aggregate()'d down to one mean row). Unlike
#' run_exact_owsa_percentile(), the "other" parameters here are NOT held at
#' base case -- they are genuinely resampled from their own distributions at
#' every single outer grid point, which is what makes this "probabilistic"
#' (the P in PDSA) rather than a plain deterministic one-way sweep.
#'
#' Cost: for each sweep parameter, this calls FUN exactly
#' \code{length(grid) * inner_n} times. With the default 21-point grid and
#' inner_n = 1000, that is 21,000 model evaluations per swept parameter.
#' Restrict \code{sweep_params} to the parameters you actually need exact
#' tail behaviour for if your FUN is expensive.
#'
#' @param quantile_fns Named list of quantile functions, one per parameter --
#'   must include EVERY parameter FUN takes, both the ones you sweep and
#'   every parameter that gets resampled in the inner loop.
#' @param FUN Model function; see "Model function contract" in the file
#'   header.
#' @param outcome Character; outcome column name in FUN's returned
#'   data.frame.
#' @param strategies Character vector of strategy names, FUN's row order.
#' @param grid Numeric vector of probabilities for the outer sweep, default
#'   \code{percentile_grid()}.
#' @param sweep_params Character vector: which parameters get the outer
#'   sweep, one at a time. Default is every parameter in quantile_fns, which
#'   can be very expensive -- narrow this down for a first pass.
#' @param inner_n Integer; number of inner PSA draws averaged per outer grid
#'   point. Larger reduces Monte Carlo noise in the exact arm's curve at the
#'   cost of runtime; there is no "right" value, only a noise/runtime
#'   trade-off -- if the resulting curve looks jagged where you'd expect it
#'   smooth, raise this.
#' @param seed Optional integer seed, for reproducible inner draws.
#'
#' @return A dampack \code{owsa}-class data.frame (\code{parameter, strategy,
#'   param_val, outcome_val}), one row per (swept parameter, strategy, outer
#'   grid point), PLUS an \code{"inner_ranges"} attribute: a data.frame
#'   recording, for every outer (parameter, param_val) point, the min/max
#'   value actually drawn for each inner parameter during that point's PSA.
#'   Use this to sanity-check the inner loop actually explored the support
#'   you expected (e.g. \code{attr(result, "inner_ranges")}).
#'
#' @examples
#' FUN <- function(x = 0.5, y = 1, ...) {
#'   data.frame(Strategy = "S", Cost = 1000, Effect = (0.8 - 2*(x-0.5)^2) * y)
#' }
#' qfns <- list(x = function(p) qunif(p, 0, 1),
#'              y = function(p) qnorm(p, mean = 1, sd = 0.1))
#' ow_psa <- run_owsa_psa(qfns, FUN, outcome = "Effect", strategies = "S",
#'                         sweep_params = "x", inner_n = 500, seed = 1)
#' attr(ow_psa, "inner_ranges") # what values of y were actually sampled, per x point
run_owsa_psa <- function(quantile_fns, FUN, outcome, strategies,
                          grid = percentile_grid(),
                          sweep_params = names(quantile_fns),
                          inner_n = 1000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  all_params <- names(quantile_fns)
  param_table_all <- NULL
  outcome_rows <- NULL
  inner_ranges <- NULL

  for (p in sweep_params) {
    inner_params <- setdiff(all_params, p)
    outer_vals <- quantile_fns[[p]](grid)

    for (v in outer_vals) {
      # inner loop: resample every OTHER parameter from its own distribution,
      # holding the swept parameter p fixed at this outer grid value v
      inner_df <- if (length(inner_params) > 0) {
        as.data.frame(lapply(quantile_fns[inner_params], function(qf) qf(runif(inner_n))))
      } else {
        data.frame(row.names = seq_len(inner_n))
      }
      inner_df[[p]] <- v

      inner_out <- do.call(rbind, lapply(seq_len(inner_n), function(i) {
        args <- as.list(inner_df[i, , drop = FALSE])
        res <- do.call(FUN, args)
        setNames(res[[outcome]], strategies)
      }))
      colnames(inner_out) <- strategies

      # collapse the inner_n draws to one mean row -- this mean IS the PDSA
      # scenario-point outcome (equivalent to PDSA.R's aggregate(..., mean))
      outcome_rows <- rbind(outcome_rows, colMeans(inner_out, na.rm = TRUE))
      param_table_all <- rbind(param_table_all, data.frame(parameter = p, paramval = v))

      if (length(inner_params) > 0) {
        rngs <- sapply(inner_df[inner_params], range)
        inner_ranges <- rbind(inner_ranges,
          data.frame(parameter = p, param_val = v, inner_param = inner_params,
                     min = rngs[1, ], max = rngs[2, ]))
      }
    }
  }
  rownames(outcome_rows) <- NULL

  dsa_obj <- create_dsa_oneway(parameters = param_table_all,
                                other_outcome = as.data.frame(outcome_rows),
                                strategies = strategies)
  result <- owsa(dsa_obj, outcome = "eff")
  attr(result, "inner_ranges") <- inner_ranges
  result
}

### --------------------------- Regression arm ------------------------------- ###

#' Cheap arm: build a dampack \code{psa} object from ONE joint PSA sample
#' (every parameter varied together, standard PSA practice) and fit
#' \code{dampack::owsa()}'s polynomial regression metamodel to it.
#'
#' Unlike run_owsa_psa(), this calls FUN exactly \code{nrow(param_sample)}
#' times total (once per PSA draw), regardless of how many parameters you
#' later sweep with owsa() -- the same sample is reused for every parameter,
#' which is the whole point of the metamodel approach: pay for one PSA, get
#' every one-way curve for free from the fitted regression.
#'
#' @param param_sample Data.frame, one row per PSA draw, one column per
#'   parameter -- i.e. a standard joint PSA parameter sample. Build one with,
#'   e.g., \code{as.data.frame(lapply(quantile_fns, function(qf) qf(runif(N))))}.
#' @param FUN Model function; see "Model function contract" in the file
#'   header.
#' @param outcome Character; outcome column name in FUN's returned
#'   data.frame.
#' @param strategies Character vector of strategy names.
#' @param ranges Optional named list of \code{c(min, max)} per parameter,
#'   the range \code{owsa()} predicts over. Default NULL lets dampack use
#'   the observed min/max of that parameter within \code{param_sample} --
#'   pass this explicitly (e.g. matching the exact arm's percentile-derived
#'   range) so both arms are compared over the identical range, and to avoid
#'   dampack's "requested range is outside of the PSA range" extrapolation
#'   warning.
#' @param nsamp Integer; number of prediction points per parameter along
#'   \code{ranges} (dampack default 100; this wrapper defaults to 21 to match
#'   \code{percentile_grid()}'s length for easier side-by-side comparison).
#' @param poly.order Integer; metamodel polynomial order (dampack default
#'   2 -- a parabola per parameter. Raising this can close some of the tail
#'   gap seen against run_owsa_psa(), at the cost of overfitting risk if the
#'   PSA sample is small).
#'
#' @return A dampack \code{owsa}-class data.frame (\code{parameter, strategy,
#'   param_val, outcome_val}).
#'
#' @examples
#' FUN <- function(x = 0.5, y = 1, ...) {
#'   data.frame(Strategy = "S", Cost = 1000, Effect = (0.8 - 2*(x-0.5)^2) * y)
#' }
#' set.seed(42)
#' joint_sample <- data.frame(x = runif(1000, 0, 1), y = rnorm(1000, 1, 0.1))
#' ow_reg <- run_regression_owsa(joint_sample, FUN, outcome = "Effect",
#'                                strategies = "S", ranges = list(x = c(0, 1)))
run_regression_owsa <- function(param_sample, FUN, outcome, strategies,
                                 ranges = NULL, nsamp = 21, poly.order = 2) {
  n <- nrow(param_sample)
  out_mat <- do.call(rbind, lapply(seq_len(n), function(i) {
    args <- as.list(param_sample[i, , drop = FALSE])
    res <- do.call(FUN, args)
    setNames(res[[outcome]], strategies)
  }))
  colnames(out_mat) <- strategies

  # cost is a required make_psa_obj() argument but unused when outcome="eff";
  # reuse the same matrix so make_psa_obj() gets a validly-shaped placeholder
  psa_obj <- make_psa_obj(cost = as.data.frame(out_mat),
                           effectiveness = as.data.frame(out_mat),
                           parameters = param_sample, strategies = strategies)
  owsa(psa_obj, params = names(param_sample), ranges = ranges, nsamp = nsamp,
       outcome = "eff", strategies = strategies, poly.order = poly.order)
}

### ------------------------------ Comparison -------------------------------- ###

#' Merge one parameter's exact-arm and regression-arm owsa results onto a
#' common grid (the exact arm's param_val points), and compute the
#' regression's deviation from the exact result at each point.
#'
#' The two arms are rarely evaluated at identical param_val points (the exact
#' arm uses percentile-derived values, the regression arm uses \code{nsamp}
#' evenly-spaced points across \code{ranges}), so the regression curve is
#' linearly interpolated (\code{approx()}) onto the exact arm's grid before
#' differencing. \code{rule = 2} means if an exact-arm point falls just
#' outside the regression's fitted range, the nearest regression value is
#' used rather than producing NA -- expect a warning from dampack when this
#' happens, since it also means the regression was extrapolating there.
#'
#' @param ow_exact owsa data.frame from run_owsa_psa() (or
#'   run_exact_owsa_percentile()).
#' @param ow_reg owsa data.frame from run_regression_owsa().
#' @param parameter Character; which parameter to compare (must exist in
#'   both owsa data.frames' \code{parameter} column).
#' @param strategy Optional character; restrict to one strategy. Default NULL
#'   compares every strategy present for \code{parameter}.
#'
#' @return Data.frame with columns \code{parameter, strategy, param_val,
#'   exact, regression, diff, pct_diff} -- one row per (strategy, exact-arm
#'   grid point). \code{diff = exact - regression}; a positive diff means the
#'   regression under-predicted relative to the exact PDSA sweep.
#'
#' @examples
#' # comp <- compare_dsa(ow_psa, ow_reg, parameter = "x")
compare_dsa <- function(ow_exact, ow_reg, parameter, strategy = NULL) {
  e <- ow_exact[ow_exact$parameter == parameter, ]
  r <- ow_reg[ow_reg$parameter == parameter, ]
  if (!is.null(strategy)) {
    e <- e[e$strategy == strategy, ]
    r <- r[r$strategy == strategy, ]
  }
  strategies <- unique(e$strategy)

  out <- do.call(rbind, lapply(strategies, function(s) {
    es <- e[e$strategy == s, ]
    rs <- r[r$strategy == s, ]
    es <- es[order(es$param_val), ]
    rs <- rs[order(rs$param_val), ]
    reg_interp <- approx(rs$param_val, rs$outcome_val, xout = es$param_val, rule = 2)$y
    data.frame(parameter = parameter, strategy = s, param_val = es$param_val,
               exact = es$outcome_val, regression = reg_interp)
  }))
  out$diff <- out$exact - out$regression
  out$pct_diff <- ifelse(out$exact == 0, NA, 100 * out$diff / abs(out$exact))
  out
}

#' Split a compare_dsa() result into "tail" vs "center" rows by each
#' parameter's own param_val range, and summarize how much the regression
#' deviates from the exact PDSA sweep in each zone.
#'
#' This is the headline diagnostic of the whole comparison: if
#' \code{mean_abs_diff} in the "tail" zone is much larger than in "center",
#' the regression metamodel is unreliable at the extremes for that parameter
#' even though it may look fine in an overlay plot's middle section.
#'
#' @param comp Output of compare_dsa() -- can be a single parameter's result,
#'   or several rbind()'d together (grouping is done per parameter x
#'   strategy).
#' @param tail_frac Numeric in (0, 0.5); fraction of each parameter's
#'   param_val range, from each end, classified as "tail". Default 0.1 means
#'   the outer 10% of the range on each side.
#'
#' @return Data.frame with columns \code{parameter, strategy, zone
#'   (tail/center), mean_abs_diff, max_abs_diff}.
#'
#' @examples
#' # summarize_tail_divergence(comp, tail_frac = 0.1)
summarize_tail_divergence <- function(comp, tail_frac = 0.1) {
  do.call(rbind, lapply(split(comp, list(comp$parameter, comp$strategy), drop = TRUE), function(d) {
    rng <- range(d$param_val)
    span <- diff(rng)
    zone <- ifelse(d$param_val <= rng[1] + tail_frac * span |
                    d$param_val >= rng[2] - tail_frac * span, "tail", "center")
    agg <- aggregate(abs(d$diff), by = list(zone = zone), FUN = function(x) c(mean = mean(x), max = max(x)))
    data.frame(parameter = d$parameter[1], strategy = d$strategy[1],
               zone = agg$zone, mean_abs_diff = agg$x[, "mean"], max_abs_diff = agg$x[, "max"])
  }))
}

### ------------------------------ Orchestrator ------------------------------- ###

#' Run the full exact-vs-regression comparison workflow in one call: the
#' expensive Vreman PDSA sweep, a single joint PSA sample for the cheap
#' regression arm, the merged per-parameter comparison, and the tail-vs-
#' center divergence summary. See the WORKFLOW section in this file's header
#' for the step-by-step rationale.
#'
#' @param quantile_fns Named list of quantile functions, one per parameter
#'   FUN takes (see run_owsa_psa()'s docs).
#' @param FUN Model function; see "Model function contract" in the file
#'   header.
#' @param outcome Character; outcome column name in FUN's returned
#'   data.frame.
#' @param strategies Character vector of strategy names.
#' @param sweep_params Character vector: which parameters to run the exact
#'   PDSA sweep for. Default is every parameter in quantile_fns -- narrow
#'   this for an expensive FUN (see run_owsa_psa()'s cost note).
#' @param inner_n Inner PSA draws per outer grid point, exact arm (passed to
#'   run_owsa_psa()).
#' @param joint_n Sample size for the single joint PSA used by the regression
#'   arm (passed to run_regression_owsa() via a freshly drawn
#'   \code{param_sample}). Independent of inner_n -- this is drawn once and
#'   reused across every swept parameter.
#' @param grid Outer percentile grid, default \code{percentile_grid()}.
#' @param poly.order Regression metamodel polynomial order, default 2.
#' @param tail_frac Fraction of each parameter's range treated as "tail" in
#'   the divergence summary, default 0.1.
#' @param seed Optional integer seed applied once before both arms run, for
#'   reproducibility.
#'
#' @return A list with four elements:
#'   \item{exact}{owsa data.frame from run_owsa_psa()}
#'   \item{regression}{owsa data.frame from run_regression_owsa()}
#'   \item{comparison}{combined compare_dsa() output for every sweep_params
#'     parameter, row-bound}
#'   \item{tail_summary}{summarize_tail_divergence() output -- the headline
#'     result: which parameters' tails the regression gets wrong, and by how
#'     much}
#'
#' @examples
#' FUN <- function(x = 0.5, y = 1, ...) {
#'   effect <- (0.8 - 2 * (x - 0.5)^2) * y
#'   if (x > 0.9) effect <- 0.3 * y  # dominance-boundary-like kink
#'   data.frame(Strategy = "S", Cost = 1000, Effect = effect)
#' }
#' qfns <- list(x = function(p) qunif(p, 0, 1),
#'              y = function(p) qnorm(p, mean = 1, sd = 0.1))
#' result <- compare_dsa_workflow(qfns, FUN, outcome = "Effect", strategies = "S",
#'                                 sweep_params = "x", inner_n = 300, joint_n = 800,
#'                                 seed = 1)
#' result$tail_summary
compare_dsa_workflow <- function(quantile_fns, FUN, outcome, strategies,
                                  sweep_params = names(quantile_fns),
                                  inner_n = 1000, joint_n = 1000,
                                  grid = percentile_grid(), poly.order = 2,
                                  tail_frac = 0.1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  ow_exact <- run_owsa_psa(quantile_fns, FUN, outcome, strategies,
                            grid = grid, sweep_params = sweep_params, inner_n = inner_n)

  joint_sample <- as.data.frame(lapply(quantile_fns, function(qf) qf(runif(joint_n))))
  sweep_ranges <- setNames(
    lapply(sweep_params, function(p) range(quantile_fns[[p]](grid))),
    sweep_params
  )
  ow_reg <- run_regression_owsa(joint_sample, FUN, outcome, strategies,
                                 ranges = sweep_ranges, nsamp = length(grid),
                                 poly.order = poly.order)

  comparisons <- lapply(sweep_params, function(p) compare_dsa(ow_exact, ow_reg, parameter = p))
  comp_all <- do.call(rbind, comparisons)

  list(exact = ow_exact, regression = ow_reg, comparison = comp_all,
       tail_summary = summarize_tail_divergence(comp_all, tail_frac = tail_frac))
}

### --------------------------------- Plot ------------------------------------ ###

#' Overlay plot: exact PDSA points vs regression metamodel line, for a
#' compare_dsa()/compare_dsa_workflow() comparison table. Facets by strategy
#' if more than one is present; if \code{comp} covers more than one
#' parameter, facet or subset by \code{parameter} first.
#'
#' @param comp Output of compare_dsa() (or one parameter's rows sliced out of
#'   compare_dsa_workflow()'s \code{comparison} element).
#' @param y_label Character; y-axis label, e.g. \code{"Incremental effect"}.
#'
#' @return A ggplot object.
#'
#' @examples
#' # plot_dsa_comparison(comp, y_label = "Effect")
plot_dsa_comparison <- function(comp, y_label = "Outcome") {
  ggplot(comp, aes(x = param_val)) +
    geom_line(aes(y = regression, color = "Regression (owsa metamodel)")) +
    geom_point(aes(y = exact, color = "Exact (nested loop PDSA)")) +
    facet_wrap(~ strategy, scales = "free_y") +
    scale_color_manual(name = NULL, values = c("Exact (nested loop PDSA)" = "black",
                                                "Regression (owsa metamodel)" = "#00BFC4")) +
    labs(x = "Parameter value", y = y_label) +
    theme(legend.position = "bottom")
}

### ---------------------------- End of compare_dsa.R -------------------------- ###
