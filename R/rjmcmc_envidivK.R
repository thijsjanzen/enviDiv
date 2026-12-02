# Reversible-jump MCMC for the extended envidiv model (envidivK_rjmcmc.cpp
# and envidivK_core.h in src/).

#' Default settings of the extended RJ-MCMC sampler
#'
#' @return A list with elements
#'   \item{rate_bounds, sigma_bounds, r_bounds, shape_bounds}{bounds of the
#'     log-uniform priors on the rates, `sigma`, the drop and rise rates and
#'     the completion shape}
#'   \item{move_probs}{relative probabilities of the moves `rates`, `sigma`,
#'     `r_drop`, `r_rise`, `shift`, `shift_stand`, `birth`, `death`, `ts`,
#'     `shape` and `occupancy`}
#'   \item{rate_step, sigma_step, r_step, ts_step, shape_step, occ_step}{step
#'     sizes of the random walks (log scale; logit scale for `p`; log-ratio
#'     scale for free occupancy)}
#'   \item{shift_scales}{standard deviations of the shift moves}
#'   \item{birth_sd, birth_unif, dur_min}{settings of the birth proposal (see
#'     [rj_defaults()])}
#' @export
rjK_defaults <- function() list(
  rate_bounds = c(1e-3, 1e2), sigma_bounds = c(1e-3, 0.5), r_bounds = c(0.1, 50),
  shape_bounds = c(1, 10),
  move_probs = c(rates = 0.25, sigma = 0.05, r_drop = 0.03, r_rise = 0.03, shift = 0.18,
                 shift_stand = 0.09, birth = 0.12, death = 0.12, ts = 0.05, shape = 0.04,
                 occupancy = 0.04),
  rate_step = 0.3, sigma_step = 0.3, r_step = 0.5, ts_step = 0.01, shape_step = 0.3,
  occ_step = 1, shift_scales = c(0.002, 0.02, 0.2),
  birth_sd = 0.01, birth_unif = 0.1, dur_min = 1e-3)

#' Reversible-jump MCMC for the extended envidiv model
#'
#' Samples the posterior of the rates, the completion shape, the dating error,
#' the occupancy distribution, the drop and rise rates of the lake level, the
#' time-scale factor and the water-level history itself, given a phylogeny.
#'
#' @details
#' **Model.** `K` basins of equal size; after a drop a species occupies `m`
#' basins with probability `pi_m`. Each population of an unresolved species
#' goes extinct at rate `mu`, speciates sympatrically at rate `lambda_L` and
#' completes speciation with the Weibull hazard
#' `alpha(tau) = alpha k (alpha tau)^(k - 1)`, `tau` being the time since the
#' drop. Pump nodes may form nested clusters of up to `K - 1` nodes.
#'
#' **Occupancy.** With `occupancy = "p"`, every basin is occupied
#' independently with probability `p` (conditioned on at least one;
#' [pi_from_p()]), with a uniform prior on `p`. With `occupancy = "free"`,
#' `pi` has a flat Dirichlet prior.
#'
#' **Water history.** Drops occur at rate `r_drop` in high water and rises at
#' rate `r_rise` in low water, starting high at the crown and conditioned on
#' high water at the present. The density of a history with `J` lowstands,
#' total low time `L` and total high time `H` is
#' `r_drop^J r_rise^J exp(-r_drop H - r_rise L) / P(high at present)`.
#'
#' **Moves and speed.** As in [rjmcmc_envidiv_fast()]: log random walks on
#' the continuous parameters (logit for `p`, log-ratios for free `pi`), shift,
#' birth and death moves for the lowstands, and cached partial likelihoods for
#' moves that change only the water history.
#'
#' @param phy Ultrametric phylogeny of class `phylo`.
#' @param K Number of basins.
#' @param occupancy `"p"` (one parameter) or `"free"` (`pi` on the simplex).
#' @param n_iter,thin Number of iterations and thinning interval.
#' @param init List of starting values: `pars` (named `mu`, `lambda_H`,
#'   `lambda_L`, `alpha`, `shape`), `sigma`, `r_drop`, `r_rise`, `p` or `pi`,
#'   `stands` (`data.frame` with `rise` and `drop`) and optionally
#'   `time_scale`. Missing entries get defaults.
#' @param control List of settings overriding [rjK_defaults()].
#' @param prior_only If `TRUE`, the likelihood is ignored (for testing).
#' @param fix Character vector of parameter groups that are not updated: any
#'   of `"rates"`, `"sigma"`, `"r"` (both water rates), `"shape"`,
#'   `"occupancy"`.
#' @param tie_lambda If `TRUE`, `lambda_L` equals `lambda_H`.
#' @param f Sampling fraction.
#' @param time_scale_sd Standard deviation of the lognormal prior on the
#'   time-scale factor; 0 keeps it fixed.
#' @param method,atol,rtol odeint stepper and tolerances. The defaults
#'   (`1e-8`, `1e-6`) give log-likelihood errors of about `1e-5`, negligible
#'   for the acceptance of moves; use `atol = 1e-10, rtol = 1e-8` for errors
#'   below `1e-6` at about 1.5 times the cost.
#' @param max_z,tol Passed to the likelihood (see [envidivK_loglik()]).
#' @param use_cache If `FALSE`, every evaluation recomputes the whole tree.
#' @param check_cache If `TRUE`, every cached evaluation is compared with a
#'   full one (testing only).
#' @param verbose If `TRUE`, print a progress line every `print_every`
#'   iterations: iteration, time used and estimated time remaining, current
#'   log-likelihood and number of lowstands, the acceptance rate since the
#'   previous line (near zero means the chain is stuck), and the lowest
#'   effective sample size over all sampled quantities with the quantity it
#'   belongs to.
#' @param print_every Number of iterations between progress lines (and
#'   progress plots).
#' @param plot_progress If `TRUE`, draw [plot_rj_progress()] (defined in this
#'   file) on the current graphics device every `print_every` iterations: the
#'   trace of the number of lowstands and the water-level profile (posterior
#'   probability of high water through time) as estimated from the samples so
#'   far (after discarding `ess_burnin` of them). If drawing fails, a message is printed and plotting is switched
#'   off; the sampler continues.
#' @param ref_stands Optional reference lowstands (`data.frame` with `rise`
#'   and `drop`) marked in the progress plot, for example the truth of a
#'   simulated tree.
#' @param ess_burnin Fraction of the retained samples discarded before the
#'   effective sample sizes in the progress lines are computed (batch means
#'   with about `sqrt(n)` batches).
#' @return A list with elements `trace` (`data.frame` with the iteration,
#'   log-likelihood, number of lowstands `J`, all parameters, `p` (or `NA`)
#'   and `pi_1`, ..., `pi_K`), `stands` (sampled lowstands), `acceptance`,
#'   `T`, `control`, `options`, `n_eval`, `n_eval_partial`, `max_cache_err`,
#'   `interrupted`, `n_iter_done` and `secs`.
#'
#'   **Interrupting.** The sampler can be stopped at any time (Esc, Ctrl-C or
#'   the stop button): it then returns everything sampled so far, with
#'   `interrupted = TRUE` and `n_iter_done` the number of completed
#'   iterations, instead of throwing an error. When several chains are run in
#'   a loop, an interrupt stops only the chain that is running. The output works with [rj_water_summary()],
#'   [plot_water_posterior()], [plot_water_samples()],
#'   [plot_rj_diagnostics()] and [assess_water_inference()].
#' @examples
#' \dontrun{
#' fit <- rjmcmc_envidivK_fast(phy, K = 3, occupancy = "p", n_iter = 5e5, f = 0.9)
#' plot_water_posterior(rj_water_summary(fit), phy = phy)
#' }
#' @export
rjmcmc_envidivK_fast <- function(phy, K = 3, occupancy = c("p", "free"),
                                 n_iter = 1e5, thin = 50, init = list(), control = list(),
                                 prior_only = FALSE, fix = character(0), tie_lambda = FALSE,
                                 f = 1, time_scale_sd = 0,
                                 method = "odeint::runge_kutta_cash_karp54",
                                 atol = 1e-8, rtol = 1e-6, max_z = 5, tol = 1e-6,
                                 use_cache = TRUE, check_cache = FALSE,
                                 verbose = TRUE, print_every = 10000, ess_burnin = 0.2,
                                 plot_progress = FALSE, ref_stands = NULL) {
  occupancy <- match.arg(occupancy)
  ctl <- utils::modifyList(rjK_defaults(), control)
  def <- list(pars = c(mu = 0.1, lambda_H = 0.5, lambda_L = 0.5, alpha = 0.5, shape = 1.5),
              sigma = 0.02, r_drop = 1, r_rise = 1, p = 0.5, pi = rep(1 / K, K), time_scale = 1)
  stands0 <- if (is.null(init$stands)) data.frame(rise = numeric(0), drop = numeric(0)) else init$stands
  init$stands <- NULL
  init <- utils::modifyList(def, init)
  init$stands <- stands0
  ages <- ape::node.depth.edgelength(phy); ages <- max(ages) - ages
  n_tip <- ape::Ntip(phy); ages[seq_len(n_tip)] <- 0
  mp <- ctl$move_probs[c("rates", "sigma", "r_drop", "r_rise", "shift", "shift_stand", "birth",
                         "death", "ts", "shape", "occupancy")]
  mp[is.na(mp)] <- 0
  if ("rates" %in% fix) mp["rates"] <- 0
  if ("sigma" %in% fix) mp["sigma"] <- 0
  if ("r" %in% fix) mp[c("r_drop", "r_rise")] <- 0
  if ("shape" %in% fix) mp["shape"] <- 0
  if ("occupancy" %in% fix) mp["occupancy"] <- 0
  if (time_scale_sd <= 0) mp["ts"] <- 0
  mp <- mp / sum(mp)
  st <- init$stands[order(init$stands$rise), , drop = FALSE]
  iv <- c(init$pars[c("mu", "lambda_H", "lambda_L", "alpha", "shape")], sigma = init$sigma,
          r_drop = init$r_drop, r_rise = init$r_rise, time_scale = init$time_scale, p = init$p)
  z <- log(init$pi[-K] / init$pi[K])
  progress_fn <- NULL
  if (plot_progress) {
    T_obs <- max(ages)
    # errors and interrupts are caught here, in R: an R error raised inside
    # R code called from C++ cannot be caught on the C++ side. The return
    # value tells the sampler what happened.
    progress_fn <- function(trace, stands, it, n_iter) {
      tryCatch({
        fit <- list(trace = as.data.frame(trace), T = T_obs,
                    stands = lapply(stands, function(x) data.frame(rise = x$rise, drop = x$drop)))
        plot_rj_progress(fit, it, n_iter, burnin = ess_burnin, ref_stands = ref_stands)
        # while the sampler runs, R is busy in compiled code and screen devices
        # (RStudio's plot pane, quartz, X11) only show a new plot once R
        # processes window events; flushing and a short sleep let them do so
        utils::flush.console()
        Sys.sleep(0.05)
        "ok"
      }, interrupt = function(e) "interrupt",
      error = function(e) {
        # a message is shown at once; a warning would only appear after the run
        message("Progress plot failed and is switched off: ", conditionMessage(e))
        "error"
      })
    }
    if (verbose) message("Progress plots every ", print_every, " iterations.")
  }
  t0 <- Sys.time()
  res <- rjmcmc_envidivK_cpp(phy$edge, ages, n_tip, K, if (occupancy == "p") 0L else 1L,
                             iv, z, st$rise, st$drop, unname(mp),
                             ctl$rate_bounds, ctl$sigma_bounds, ctl$r_bounds, ctl$shape_bounds,
                             ctl$shift_scales, ctl$rate_step, ctl$sigma_step, ctl$r_step,
                             ctl$ts_step, ctl$shape_step, ctl$occ_step,
                             ctl$birth_sd, ctl$birth_unif, ctl$dur_min,
                             as.integer(n_iter), as.integer(thin), prior_only, tie_lambda,
                             f, time_scale_sd, method, atol, rtol, max_z, tol, FALSE,
                             use_cache, check_cache, verbose, as.integer(print_every), ess_burnin,
                             progress_fn)
  list(trace = as.data.frame(res$trace),
       stands = lapply(res$stands, function(x) data.frame(rise = x$rise, drop = x$drop)),
       acceptance = res$acceptance, T = res$T, control = ctl,
       options = list(K = K, occupancy = occupancy, tie_lambda = tie_lambda, f = f,
                      time_scale_sd = time_scale_sd, method = method, atol = atol, rtol = rtol),
       n_eval = res$n_eval, n_eval_partial = res$n_eval_partial,
       interrupted = res$interrupted, n_iter_done = res$n_iter_done,
       max_cache_err = res$max_cache_err,
       secs = as.numeric(Sys.time() - t0, units = "secs"))
}

#' Progress plot for the RJ-MCMC sampler
#'
#' Called by [rjmcmc_envidivK_fast()] with `plot_progress = TRUE` every
#' `print_every` iterations. Draws the trace of the number of lowstands `J`
#' against iteration, on the axis of the whole run, and the water-level
#' profile as estimated from the samples obtained so far: the posterior
#' probability of high water through time, deep blue under the curve and light
#' blue above it. The function is self-contained, so the sampler does not
#' depend on other plotting code.
#'
#' @param fit Sampler output so far (a list with `trace`, `stands` and `T`).
#' @param it Current iteration.
#' @param n_iter Total number of iterations of the run.
#' @param burnin Fraction of the samples so far left out of the water-level
#'   profile (marked in the trace).
#' @param ref_stands Optional `data.frame` with columns `rise` and `drop` of
#'   reference lowstands; the reference water level is drawn as a dashed step
#'   line.
#' @param col_high,col_low Colours of high and low water.
#' @param n_grid Number of time points of the profile.
#' @return `NULL`, invisibly.
#' @importFrom grDevices dev.hold dev.flush grey
#' @importFrom graphics abline axis box layout legend lines par plot polygon rect
#' @importFrom stats median
#' @export
plot_rj_progress <- function(fit, it, n_iter, burnin = 0.2, ref_stands = NULL,
                             col_high = "#2171b5", col_low = "#deebf7", n_grid = 1000) {
  grDevices::dev.hold(); on.exit(grDevices::dev.flush(), add = TRUE)
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op), add = TRUE)
  graphics::layout(matrix(1:2, ncol = 1), heights = c(1, 1.2))
  graphics::par(mar = c(4, 4.5, 2.5, 1), mgp = c(2.2, 0.6, 0), las = 1)
  tr <- fit$trace
  graphics::plot(tr$iter, tr$J, type = "l", xlim = c(0, n_iter), ylim = c(0, max(1, tr$J)),
                 xlab = "iteration", ylab = "number of lowstands J", col = grDevices::grey(0.2),
                 main = sprintf("Iteration %s of %s (%.0f%%)", format(it, big.mark = ","),
                                format(n_iter, big.mark = ","), 100 * it / n_iter))
  graphics::abline(v = burnin * it, lty = 3)
  n <- length(fit$stands)
  keep <- seq.int(floor(burnin * n) + 1, n)
  if (n < 2 || length(keep) < 1) return(invisible(NULL))
  ts <- if (is.null(tr$time_scale)) 1 else stats::median(tr$time_scale[keep])
  T <- fit$T / ts
  st <- fit$stands[keep]
  # P(low) at age a: lowstands of one sample do not overlap, so the number of
  # samples in low water is #(rise < a) - #(drop < a)
  rises <- sort(unlist(lapply(st, `[[`, "rise"))); drops <- sort(unlist(lapply(st, `[[`, "drop")))
  ages <- seq(0, T, length.out = n_grid)
  p_high <- 1 - (findInterval(ages, rises, left.open = TRUE) - findInterval(ages, drops)) / length(st)
  graphics::par(mar = c(4, 4.5, 2, 1))
  graphics::plot(NA, xlim = c(0, T), ylim = c(0, 1), axes = FALSE, xlab = "Age (Ma)",
                 ylab = "P(high water)",
                 main = sprintf("Water level, from %d samples after %.0f%% burn-in",
                                length(st), 100 * burnin))
  graphics::rect(0, 0, T, 1, col = col_low, border = NA)
  graphics::polygon(c(T - ages, rev(T - ages)), c(p_high, rep(0, n_grid)), col = col_high, border = NA)
  if (!is.null(ref_stands)) {
    br <- sort(unique(c(0, ref_stands$rise, ref_stands$drop, T)))
    mid <- (br[-1] + br[-length(br)]) / 2
    lev <- 1 - vapply(mid, function(m) any(ref_stands$rise < m & m < ref_stands$drop), logical(1))
    graphics::lines(T - c(rbind(br[-length(br)], br[-1])), rep(lev, each = 2), lty = 2, lwd = 1.5)
  }
  graphics::axis(2, at = c(0, 0.5, 1))
  at <- pretty(c(0, T)); at <- at[at <= T]
  graphics::axis(1, at = T - at, labels = format(at))
  graphics::box()
  invisible(NULL)
}
