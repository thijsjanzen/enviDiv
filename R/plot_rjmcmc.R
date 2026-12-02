# Visualisation of RJ-MCMC results for the envidiv model (base R graphics).
#
# Works with the output of rjmcmc_envidiv() and rjmcmc_envidiv_fast(), for a
# single chain or a list of chains (pooled after burn-in).
#
#   s <- rj_water_summary(fit)                 # or list(fit1, fit2, ...)
#   plot_water_posterior(s, phy = phy, ref_stands = literature_stands)
#   plot_water_samples(fit, n = 200)
#   plot_rj_diagnostics(list(fit1, fit2))
#
# Ages are in the units of the sampler (true time); when the time-scale
# factor c was sampled, the tree is drawn with ages divided by the posterior
# median of c.

# ----------------------------------------------------------------- helpers --

#' Wrap a single sampler output in a list
#' @param fits One sampler output or a list of them.
#' @noRd
.as_chain_list <- function(fits) {
  if (!is.null(fits$trace)) list(fits) else fits
}

#' Samples retained after burn-in
#' @param fit Sampler output.
#' @param burnin Fraction discarded.
#' @noRd
.kept_samples <- function(fit, burnin) {
  n <- length(fit$stands)
  keep <- seq.int(floor(burnin * n) + 1, n)
  list(stands = fit$stands[keep], trace = fit$trace[keep, , drop = FALSE])
}

# ------------------------------------------------------------------ summary --

#' Summarise sampled water-level histories
#'
#' Computes, from the output of one or more RJ-MCMC chains (pooled after
#' burn-in), the posterior probability of low water through time, the
#' posterior probability of a drop or a rise in each time bin, and the
#' posterior distribution of the number of lowstands.
#'
#' @param fits Output of [rjmcmc_envidiv_fast()] or [rjmcmc_envidiv()], or a
#'   list of such outputs.
#' @param burnin Fraction of each chain discarded as burn-in.
#' @param grid Ages at which the probability of low water is evaluated; by
#'   default 1001 points from 0 to the crown age.
#' @param bin Width of the time bins (in Myr) for the drop and rise
#'   probabilities.
#' @return A list with elements
#'   \item{low}{`data.frame` with columns `age` and `low_prob`}
#'   \item{drops}{`data.frame` with columns `mid`, `lower`, `upper`,
#'     `drop_prob` and `rise_prob`: the probability that a drop (rise) falls in
#'     each bin}
#'   \item{J}{posterior distribution of the number of lowstands}
#'   \item{T}{crown age in true time}
#'   \item{n_samples}{number of pooled samples}
#'   \item{time_scale}{posterior median of the time-scale factor}
#'   \item{stands, trace}{the pooled samples}
#'   \item{bin}{the bin width}
#' @details Ages are in true time. When the time-scale factor was sampled,
#'   the crown age is divided by its posterior median.
#' @seealso [plot_water_posterior()], [rj_drop_clusters()]
#' @importFrom stats median
#' @importFrom graphics hist
#' @export
rj_water_summary <- function(fits, burnin = 0.2, grid = NULL, bin = 0.01) {
  fits <- .as_chain_list(fits)
  kept <- lapply(fits, .kept_samples, burnin = burnin)
  stands <- unlist(lapply(kept, `[[`, "stands"), recursive = FALSE)
  trace <- do.call(rbind, lapply(kept, `[[`, "trace"))
  T <- max(sapply(fits, `[[`, "T"))
  ts <- if (!is.null(trace$time_scale)) stats::median(trace$time_scale) else 1
  Tt <- T / ts
  S <- length(stands)
  rise <- unlist(lapply(stands, `[[`, "rise"))
  drop <- unlist(lapply(stands, `[[`, "drop"))
  if (is.null(grid)) grid <- seq(0, Tt, length.out = 1001)
  # P(low): lowstands within one sample do not overlap, so the number of
  # samples in low water at age a is #(rise < a) - #(drop < a)
  rs <- sort(rise); ds <- sort(drop)
  n_low <- findInterval(grid, rs, left.open = TRUE) - findInterval(grid, ds)
  low <- data.frame(age = grid, low_prob = n_low / S)
  # drop and rise probabilities per bin
  br <- seq(0, ceiling(Tt / bin) * bin, by = bin)
  dc <- if (length(drop)) graphics::hist(drop, breaks = br, plot = FALSE)$counts else rep(0, length(br) - 1)
  rc <- if (length(rise)) graphics::hist(rise, breaks = br, plot = FALSE)$counts else rep(0, length(br) - 1)
  drops <- data.frame(mid = (br[-1] + br[-length(br)]) / 2, lower = br[-length(br)], upper = br[-1],
                      drop_prob = dc / S, rise_prob = rc / S)
  J <- table(factor(trace$J, levels = 0:max(trace$J))) / nrow(trace)
  list(low = low, drops = drops, J = J, T = Tt, n_samples = S, time_scale = ts,
       stands = stands, trace = trace, bin = bin)
}

#' Credible drop times
#'
#' Merges adjacent time bins with a high posterior drop probability into
#' clusters, each representing one inferred drop of the lake level.
#'
#' @param summary Output of [rj_water_summary()].
#' @param threshold Bins with a drop probability of at least `threshold` are
#'   merged into clusters.
#' @param min_prob Clusters are reported if the posterior probability of at
#'   least one drop in them is at least `min_prob`.
#' @return A `data.frame` with one row per cluster and columns `from`, `to`
#'   (age range), `prob` (posterior probability of at least one drop in the
#'   cluster) and `mean_age` (posterior mean age of those drops).
#' @export
rj_drop_clusters <- function(summary, threshold = 0.05, min_prob = 0.2) {
  d <- summary$drops
  hot <- d$drop_prob >= threshold
  if (!any(hot)) return(data.frame())
  runs <- rle(hot); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
  out <- lapply(which(runs$values), function(k) {
    lo <- d$lower[starts[k]]; hi <- d$upper[ends[k]]
    in_cl <- lapply(summary$stands, function(s) s$drop[s$drop >= lo & s$drop < hi])
    p <- mean(lengths(in_cl) > 0)
    data.frame(from = lo, to = hi, prob = p, mean_age = mean(unlist(in_cl)))
  })
  out <- do.call(rbind, out)
  out[out$prob >= min_prob, , drop = FALSE]
}

# --------------------------------------------------------------------- plots --

#' Age axis for plots drawn in time since the crown
#' @param T Crown age.
#' @param side Axis side.
#' @param label Draw labels.
#' @param xlim Age range shown.
#' @noRd
.age_axis <- function(T, side = 1, label = TRUE, xlim = c(T, 0)) {
  at <- pretty(sort(xlim), n = 6)
  at <- at[at >= min(xlim) & at <= max(xlim) & at <= T]
  graphics::axis(side, at = T - at, labels = if (label) format(round(at, 6)) else FALSE)
}

#' Draw reference lowstands as bands
#' @param ref_stands `data.frame` with columns `rise` and `drop`.
#' @param T Crown age.
#' @param ylim Vertical extent of the bands.
#' @param col Fill colour.
#' @noRd
.draw_ref <- function(ref_stands, T, ylim, col) {
  if (is.null(ref_stands) || nrow(ref_stands) == 0) return(invisible())
  graphics::rect(T - ref_stands$drop, ylim[1], T - ref_stands$rise, ylim[2], col = col, border = NA)
}

#' Plot the posterior water-level history
#'
#' Draws, on one age axis, the phylogeny (optional) on a background that is
#' coloured by the posterior water level (deep blue for high water, light
#' blue for low water), the posterior probability of high water through time
#' as a water-level panel, and the posterior probability of a drop per time
#' bin with the node ages as a rug.
#'
#' @param summary Output of [rj_water_summary()].
#' @param phy The phylogeny (class `phylo`), drawn on top and aligned with the
#'   age axis; `NULL` to omit. When the time-scale factor was sampled, the
#'   tree is rescaled by its posterior median.
#' @param ref_stands `data.frame` with columns `rise` and `drop` of reference
#'   lowstands (for example geological reconstructions or, for simulated
#'   data, the truth). The reference water level is drawn as a step line in
#'   the water-level panel, and the reference lowstands as light bands with
#'   dashed lines at the drops in the drop panel.
#' @param xlim Age range to show, for example `c(1.5, 0)`; by default the
#'   whole tree.
#' @param show_nodes If `TRUE` and `phy` is given, node ages are shown as a
#'   rug below the drop panel.
#' @param col_high,col_low Colours of high and low water.
#' @param col_drop Colour of the drop probabilities.
#' @param col_ref Colour of the reference water level and drop lines.
#' @param main Title.
#' @return `summary`, invisibly.
#' @examples
#' \dontrun{
#' s <- rj_water_summary(list(fit1, fit2))
#' plot_water_posterior(s, phy = phy, ref_stands = lowstands)
#' plot_water_posterior(s, xlim = c(1.5, 0))
#' }
#' @importFrom grDevices adjustcolor colorRampPalette
#' @export
plot_water_posterior <- function(summary, phy = NULL, ref_stands = NULL, xlim = NULL,
                                 show_nodes = TRUE, col_high = "#2171b5", col_low = "#deebf7",
                                 col_drop = "#d95f0e", col_ref = "black", main = NULL) {
  T <- summary$T
  if (is.null(xlim)) xlim <- c(T, 0)
  xl <- T - xlim                               # plotting coordinate: time since crown
  lw <- summary$low
  p_high <- 1 - lw$low_prob
  n_panels <- if (is.null(phy)) 2 else 3
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op))
  heights <- if (n_panels == 3) c(2.2, 1, 1.2) else c(1, 1.2)
  graphics::layout(matrix(seq_len(n_panels), ncol = 1), heights = heights)
  graphics::par(oma = c(3.5, 0, if (is.null(main)) 0.5 else 2, 0), mgp = c(2.2, 0.6, 0), las = 1)

  node_ages <- NULL
  if (!is.null(phy)) {
    a <- ape::node.depth.edgelength(phy)
    ph <- phy
    ph$edge.length <- ph$edge.length / summary$time_scale     # to true time
    node_ages <- (max(a) - a)[(ape::Ntip(phy) + 1):(ape::Ntip(phy) + phy$Nnode)] / summary$time_scale
    Tphy <- max(a) / summary$time_scale
    graphics::par(mar = c(0.3, 4.5, 0.5, 1))
    yl <- c(0, ape::Ntip(phy) + 1)
    graphics::plot(NA, xlim = xl, ylim = yl, axes = FALSE, xlab = "", ylab = "")
    usr <- graphics::par("usr")
    # background: light (low water) to a lighter version of col_high (high
    # water), so that the tree stays readable
    ramp <- grDevices::colorRampPalette(c(col_low, grDevices::adjustcolor(col_high, alpha.f = 0.45)),
                                        alpha = TRUE)(101)
    for (i in seq_len(nrow(lw) - 1))
      graphics::rect(T - lw$age[i + 1], usr[3], T - lw$age[i], usr[4],
                     col = ramp[round(100 * p_high[i]) + 1], border = NA)
    graphics::par(new = TRUE)
    ape::plot.phylo(ph, show.tip.label = FALSE, x.lim = xl - (T - Tphy), y.lim = yl,
                    edge.width = 0.6, no.margin = FALSE)
    graphics::mtext("tree", side = 2, line = 1, las = 0, cex = 0.8)
  }

  # water level: P(high water), dark under the curve, light above it
  graphics::par(mar = c(0.3, 4.5, 0.5, 1))
  graphics::plot(NA, xlim = xl, ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "P(high water)")
  graphics::rect(0, 0, T, 1, col = col_low, border = NA)
  graphics::polygon(c(T - lw$age, rev(T - lw$age)), c(p_high, rep(0, nrow(lw))),
                    col = col_high, border = NA)
  if (!is.null(ref_stands)) {
    # reference water level as a step function (1 = high, 0 = low)
    br <- sort(unique(c(0, ref_stands$rise, ref_stands$drop, T)))
    mid <- (br[-1] + br[-length(br)]) / 2
    lev <- 1 - vapply(mid, function(m) any(ref_stands$rise < m & m < ref_stands$drop), logical(1))
    graphics::lines(T - c(rbind(br[-length(br)], br[-1])), rep(lev, each = 2),
                    col = col_ref, lwd = 1.5, lty = 2)
  }
  graphics::axis(2, at = c(0, 0.5, 1)); graphics::box(); .age_axis(T, label = FALSE, xlim = xlim)

  # drop probability per bin
  graphics::par(mar = c(0.5, 4.5, 0.3, 1))
  d <- summary$drops
  ymax <- max(0.05, max(d$drop_prob) * 1.08)
  graphics::plot(NA, xlim = xl, ylim = c(0, ymax), axes = FALSE, xlab = "",
                 ylab = sprintf("P(drop) per %g Myr", summary$bin))
  if (!is.null(ref_stands) && nrow(ref_stands) > 0) {
    graphics::rect(T - ref_stands$drop, 0, T - ref_stands$rise, ymax, col = col_low, border = NA)
    graphics::abline(v = T - ref_stands$drop, col = col_ref, lty = 2)
  }
  graphics::rect(T - d$upper, 0, T - d$lower, d$drop_prob, col = col_drop, border = NA)
  if (show_nodes && !is.null(node_ages)) graphics::rug(T - node_ages, ticksize = 0.05, col = grDevices::grey(0.3))
  graphics::axis(2); graphics::box(); .age_axis(T, xlim = xlim)
  graphics::mtext("Age (Ma)", side = 1, line = 2.2, cex = 0.8)
  if (!is.null(main)) graphics::mtext(main, side = 3, outer = TRUE, line = 0.5, font = 2)
  invisible(summary)
}

#' Plot the sampled water-level histories
#'
#' Draws every sampled water-level history as one row, deep blue where the
#' lake is high and light blue in its lowstands, in the order in which the
#' chain visited them: the start of the chain at the top, the end at the
#' bottom. Several chains are stacked below each other. With `ref_stands`,
#' the reference history is drawn as an extra band at the top.
#'
#' The histories are drawn as an image on a time grid of `n_grid` points, so
#' tens of thousands of samples are no problem.
#'
#' @param fits Output of [rjmcmc_envidiv_fast()], [rjmcmc_envidiv()] or
#'   [rjmcmc_envidivK_fast()], or a list of such outputs (one per chain).
#' @param burnin Fraction of each chain left out (default 0: all samples).
#' @param n Maximum number of rows per chain; `NULL` (default) draws all
#'   retained samples, otherwise the chain is thinned evenly.
#' @param ref_stands `data.frame` with columns `rise` and `drop` of reference
#'   lowstands, drawn as the top band labelled "truth".
#' @param xlim Age range to show; by default the whole tree.
#' @param col_high,col_low Colours of high and low water.
#' @param order `"chain"` (default): rows in the order of the chain, start at
#'   the top; `"J"`: rows sorted by the number of lowstands within each chain.
#' @param n_grid Number of grid points along the time axis.
#' @param main Title.
#' @return Invisibly, a `data.frame` with the chain and iteration of every
#'   drawn row, from top to bottom.
#' @examples
#' \dontrun{
#' plot_water_samples(list(fit1, fit2), ref_stands = lowstands)
#' }
#' @importFrom graphics rasterImage segments
#' @export
plot_water_samples <- function(fits, burnin = 0, n = NULL, ref_stands = NULL, xlim = NULL,
                               col_high = "#2171b5", col_low = "#deebf7",
                               order = c("chain", "J"), n_grid = 1000,
                               main = "Sampled water-level histories") {
  order <- match.arg(order)
  fits <- .as_chain_list(fits)
  T <- max(sapply(fits, `[[`, "T"))
  ts <- stats::median(unlist(lapply(fits, function(f) if (is.null(f$trace$time_scale)) 1 else f$trace$time_scale)))
  T <- T / ts
  if (is.null(xlim)) xlim <- c(T, 0)
  ages <- T * (seq_len(n_grid) - 0.5) / n_grid           # grid cell centres (ages)
  rows <- list(); info <- list()
  for (k in seq_along(fits)) {
    f <- fits[[k]]
    keep <- seq.int(floor(burnin * length(f$stands)) + 1, length(f$stands))
    if (!is.null(n) && length(keep) > n) keep <- keep[unique(round(seq(1, length(keep), length.out = n)))]
    if (order == "J") keep <- keep[base::order(sapply(f$stands[keep], nrow))]
    low <- matrix(FALSE, length(keep), n_grid)
    for (r in seq_along(keep)) {
      st <- f$stands[[keep[r]]]
      for (q in seq_len(nrow(st))) low[r, ages > st$rise[q] & ages < st$drop[q]] <- TRUE
    }
    rows[[k]] <- low
    info[[k]] <- data.frame(chain = k, iter = f$trace$iter[keep])
  }
  nr <- sapply(rows, nrow); R <- sum(nr)
  gap <- if (length(fits) > 1) max(1, 0.04 * R) else 0     # white band between chains
  h_t <- max(1.5, 0.04 * R); g_t <- max(2, 0.03 * R)       # reference band
  top <- R + gap * (length(fits) - 1) + if (is.null(ref_stands)) 0 else g_t + 2 * h_t
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op))
  graphics::par(las = 1, mar = c(4, 6, 4, if (length(fits) > 1) 4 else 1))
  graphics::plot(NA, xlim = T - xlim, ylim = c(0, top), axes = FALSE, xlab = "Age (Ma)",
                 ylab = "", main = main, yaxs = "i")
  # grid columns are ordered by age; the x axis runs from the crown (age T)
  # on the left to the present on the right, hence the column reversal
  ytop <- top - if (is.null(ref_stands)) 0 else g_t + 2 * h_t
  for (k in seq_along(rows)) {
    img <- matrix(ifelse(rows[[k]][, n_grid:1, drop = FALSE], col_low, col_high), nrow = nr[k])
    ybot <- ytop - nr[k]
    graphics::rasterImage(img, 0, ybot, T, ytop, interpolate = FALSE)
    if (order == "chain") {
      # round iteration numbers along the chain
      it <- info[[k]]$iter
      pt <- pretty(range(it), n = 4)
      pt <- pt[pt >= min(it) & pt <= max(it)]
      if (length(pt)) {
        pos <- pmax(1, findInterval(pt, it))
        graphics::axis(2, at = ytop - pos + 0.5, labels = format(pt, big.mark = ",", scientific = FALSE),
                       cex.axis = 0.75)
      }
    }
    if (length(fits) > 1) graphics::mtext(paste("chain", k), side = 4, line = 0.5, at = (ytop + ybot) / 2, las = 0, cex = 0.8)
    ytop <- ybot - gap
  }
  if (!is.null(ref_stands)) {
    y_t <- top - h_t
    graphics::rect(0, y_t - h_t, T, y_t + h_t, col = col_high, border = NA)
    if (nrow(ref_stands)) graphics::rect(T - ref_stands$drop, y_t - h_t, T - ref_stands$rise, y_t + h_t,
                                         col = col_low, border = NA)
    graphics::axis(2, at = y_t, labels = "truth", tick = FALSE)
  }
  .age_axis(T, xlim = xlim)
  graphics::mtext(if (order == "chain") "iteration (start of chain at the top)" else
                    "samples, sorted by number of lowstands", side = 2, line = 4.5, las = 0,
                  at = (R + gap * (length(fits) - 1)) / 2, cex = 0.9)
  graphics::legend("bottomleft", inset = c(0, 1.01), xpd = TRUE, horiz = TRUE, bty = "n",
                   fill = c(col_high, col_low), border = NA, legend = c("high water", "low water"),
                   cex = 0.8)
  invisible(do.call(rbind, info))
}

#' MCMC diagnostics for the RJ-MCMC samplers
#'
#' Traces of the log-likelihood, the number of lowstands and all sampled
#' parameters (rates, `sigma`, the water-change rate `r` or the drop and rise
#' rates, and for the extended model the completion shape and the occupancy
#' `p` or `pi`; the time-scale factor if it was sampled), one colour per
#' chain, and the posterior distribution of the number of lowstands per chain.
#'
#' @param fits Output of [rjmcmc_envidiv_fast()], [rjmcmc_envidiv()] or
#'   [rjmcmc_envidivK_fast()], or a list of such outputs (one per chain).
#' @param burnin Fraction of each chain treated as burn-in (marked in the
#'   traces and excluded from the distribution of the number of lowstands).
#' @return `NULL`, invisibly.
#' @importFrom grDevices hcl.colors
#' @importFrom stats sd
#' @export
plot_rj_diagnostics <- function(fits, burnin = 0.2) {
  fits <- .as_chain_list(fits)
  cols <- grDevices::hcl.colors(max(3, length(fits)), "Dark 3")[seq_along(fits)]
  all_vars <- c("loglik", "J", "mu", "lambda_H", "lambda_L", "alpha", "shape", "sigma", "r",
                "r_drop", "r_rise", "time_scale", "p", paste0("pi_", 1:9))
  present <- function(v) any(sapply(fits, function(f) !is.null(f$trace[[v]]) &&
                                      any(is.finite(f$trace[[v]])) &&
                                      (v != "time_scale" || stats::sd(f$trace[[v]], na.rm = TRUE) > 0)))
  vars <- Filter(present, all_vars)
  for (v in vars) {
    rng <- range(unlist(lapply(fits, function(f) f$trace[[v]])), finite = TRUE)
    log_scale <- v %in% c("mu", "lambda_H", "lambda_L", "alpha", "shape", "sigma", "r", "r_drop", "r_rise")
    graphics::plot(NA, xlim = range(unlist(lapply(fits, function(f) f$trace$iter))), ylim = rng,
                   log = if (log_scale) "y" else "", xlab = "iteration", ylab = "", main = "")
    graphics::mtext(v, side = 2, line = 4, las = 0, cex = 0.8)
    for (k in seq_along(fits)) graphics::lines(fits[[k]]$trace$iter, fits[[k]]$trace[[v]], col = cols[k], lwd = 0.6)
    graphics::abline(v = burnin * max(fits[[1]]$trace$iter), lty = 3)
  }
  Js <- lapply(fits, function(f) { k <- .kept_samples(f, burnin); k$trace$J })
  lev <- 0:max(unlist(Js))
  tab <- sapply(Js, function(j) table(factor(j, levels = lev)) / length(j))
  graphics::barplot(t(tab), beside = TRUE, col = cols, names.arg = lev, xlab = "number of lowstands",
                    ylab = "", border = NA)
  graphics::mtext("posterior probability", side = 2, line = 4, las = 0, cex = 0.8)
  if (length(fits) > 1) graphics::legend("topright", fill = cols, legend = paste("chain", seq_along(fits)),
                                         bty = "n", border = NA, cex = 0.8)
  invisible(NULL)
}
