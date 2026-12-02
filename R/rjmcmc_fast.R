#' Reversible-jump MCMC over water-level histories (fast C++ version)
#'
#' Same model, moves, proposals, priors and output as [rjmcmc_envidiv()], with
#' the sampling loop in C++. Moves that change only the water-level history
#' recompute only the part of the tree they can affect: if the lowest
#' lowstand boundary touched by a move (old or new value) lies at age `t`,
#' every node with age + `max_z * sigma` < `t` keeps its cached partial
#' likelihood. R's random number generator is used, so [set.seed()] makes runs
#' reproducible.
#'
#' @inheritParams rjmcmc_envidiv
#' @param method odeint stepper (see [envidiv_loglik_fast()]).
#' @param atol,rtol Absolute and relative tolerance of the integration. The
#'   defaults (`1e-10`, `1e-8`) give log-likelihood errors of about `1e-5`,
#'   ample for MCMC.
#' @param max_z,tol Passed to the likelihood (see [envidiv_loglik_fast()]).
#' @param use_cache If `FALSE`, every evaluation recomputes the whole tree.
#' @param check_cache If `TRUE`, every cached evaluation is compared with a
#'   full one and the largest difference is returned as `max_cache_err`. Slow;
#'   for testing only.
#' @return The same list as [rjmcmc_envidiv()], with in addition
#'   \item{n_eval}{number of likelihood evaluations}
#'   \item{n_eval_partial}{number of evaluations that could use the cache}
#'   \item{max_cache_err}{largest difference between cached and full
#'     evaluations (only with `check_cache = TRUE`)}
#'   \item{interrupted}{`TRUE` if the run was stopped by a user interrupt
#'     (Esc, Ctrl-C or the stop button); the output then holds everything
#'     sampled up to that point}
#'   \item{n_iter_done}{number of completed iterations}
#'   \item{secs}{run time in seconds}
#' @examples
#' \dontrun{
#' set.seed(1)
#' fits <- lapply(1:4, function(i) rjmcmc_envidiv_fast(phy, n_iter = 5e5, thin = 50))
#' s <- rj_water_summary(fits)
#' plot_water_posterior(s, phy = phy)
#' }
#' @seealso [rj_water_summary()], [plot_water_posterior()],
#'   [plot_rj_diagnostics()]
#' @export
rjmcmc_envidiv_fast <- function(phy, n_iter = 1e5, thin = 50,
                                init = list(pars = c(mu = 0.1, lambda_H = 0.5,
                                                     lambda_L = 0.5, alpha = 0.5),
                                            sigma = 0.02, r = 1,
                                            stands = data.frame(rise = numeric(0),
                                                                drop = numeric(0))),
                                control = list(), prior_only = FALSE,
                                fix = character(0), tie_lambda = FALSE, f = 1,
                                time_scale_sd = 0,
                                method = "odeint::runge_kutta_cash_karp54",
                                atol = 1e-10, rtol = 1e-8, max_z = 5, tol = 1e-6,
                                use_cache = TRUE, check_cache = FALSE) {
  ctl <- modifyList(rj_defaults(), control)
  ages <- ape::node.depth.edgelength(phy); ages <- max(ages) - ages
  n_tip <- ape::Ntip(phy); ages[seq_len(n_tip)] <- 0
  mp <- ctl$move_probs[c("rates", "sigma", "r", "shift", "shift_stand", "birth", "death", "ts")]
  mp[is.na(mp)] <- 0
  if ("r" %in% fix) mp["r"] <- 0
  if ("rates" %in% fix) mp["rates"] <- 0
  if ("sigma" %in% fix) mp["sigma"] <- 0
  if (time_scale_sd <= 0) mp["ts"] <- 0
  mp <- mp / sum(mp)
  st <- init$stands[order(init$stands$rise), , drop = FALSE]
  ts <- if (!is.null(init$time_scale)) init$time_scale else 1
  t0 <- Sys.time()
  res <- rjmcmc_envidiv_cpp(phy$edge, ages, n_tip, init$pars[c("mu", "lambda_H", "lambda_L", "alpha")],
                            init$sigma, init$r, ts, st$rise, st$drop, unname(mp),
                            ctl$rate_bounds, ctl$sigma_bounds, ctl$r_bounds, ctl$shift_scales,
                            ctl$rate_step, ctl$sigma_step, ctl$r_step, ctl$ts_step,
                            ctl$birth_sd, ctl$birth_unif, ctl$dur_min,
                            as.integer(n_iter), as.integer(thin), prior_only, tie_lambda,
                            f, time_scale_sd, method, atol, rtol, max_z, tol,
                            use_cache, check_cache)
  list(trace = as.data.frame(res$trace),
       stands = lapply(res$stands, function(x) data.frame(rise = x$rise, drop = x$drop)),
       acceptance = res$acceptance, T = res$T, control = ctl,
       options = list(tie_lambda = tie_lambda, f = f, time_scale_sd = time_scale_sd,
                      method = method, atol = atol, rtol = rtol, use_cache = use_cache),
       n_eval = res$n_eval, n_eval_partial = res$n_eval_partial,
       interrupted = res$interrupted, n_iter_done = res$n_iter_done,
       max_cache_err = res$max_cache_err,
       secs = as.numeric(Sys.time() - t0, units = "secs"))
}
