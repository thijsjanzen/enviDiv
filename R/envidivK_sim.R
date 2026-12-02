#' Simulate a tree under the extended envidiv model
#'
#' Simulates the complete history of the extended model (K basins, unequal
#' occupancy at a drop, protracted completion of speciation) for a given
#' water-level history and returns the reconstructed tree of the sampled
#' extant species.
#'
#' @param pars Named numeric vector with `mu`, `lambda_H`, `lambda_L`,
#'   `alpha` (scale of the completion hazard) and `shape` (Weibull shape `k`
#'   of the completion hazard `alpha(tau) = alpha k (alpha tau)^(k - 1)`,
#'   `k >= 1`, capped at 1000 per Myr; `k = 1` gives a constant rate
#'   `alpha`).
#' @param pi Numeric vector of length `K`: probability that a species occupies
#'   `m = 1, ..., K` basins after a drop.
#' @param stands `data.frame` with columns `rise` and `drop`: the lowstands in
#'   ages.
#' @param crown_age Crown age.
#' @param f Sampling fraction.
#' @param max_species Simulations exceeding this number of species are
#'   abandoned.
#' @return The reconstructed tree (class `phylo`) of the sampled extant
#'   species, or `NULL` if a crown lineage has no sampled extant descendants
#'   or the simulation was abandoned. Nodes produced by the separation of
#'   populations lie exactly at drop ages; nested nodes of one complex are
#'   joined by branches of length zero.
#' @seealso [sim_envidivK()] for repeated attempts, random water histories,
#'   dating error and pump-node counts.
#' @export
sim_envidivK_tree <- function(pars, pi, stands, crown_age, f = 1, max_species = 2000) {
  res <- envidivK_sim_cpp(pars[["mu"]], pars[["lambda_H"]], pars[["lambda_L"]],
                          pars[["alpha"]], pars[["shape"]], pi,
                          stands$rise, stands$drop, crown_age, max_species)
  if (res$code != "success") return(NULL)
  lin_to_phylo(res$lineages, f)
}

#' Reconstructed tree from a lineage record
#'
#' @param lin `data.frame` with columns `parent` (0 for the two crown
#'   lineages), `birth`, `end` (forward times) and `extant`.
#' @param f Sampling fraction.
#' @return A `phylo` object, or `NULL` if a crown lineage has no sampled
#'   extant descendant.
#' @keywords internal
lin_to_phylo <- function(lin, f = 1) {
  n <- nrow(lin)
  sampled <- lin$extant == 1 & stats::runif(n) < f
  kids <- split(seq_len(n), factor(lin$parent, levels = 0:n))
  has <- sampled
  for (x in n:1) {                                   # children have larger indices
    ch <- kids[[x + 1]]
    if (length(ch)) has[x] <- has[x] || any(has[ch])
  }
  crown <- kids[[1]]
  if (length(crown) != 2 || !all(has[crown])) return(NULL)
  nwk <- function(x, extra) {
    len <- lin$end[x] - lin$birth[x] + extra
    if (sampled[x]) return(sprintf("t%d:%.15g", x, len))
    ch <- kids[[x + 1]]; ch <- ch[has[ch]]
    if (length(ch) == 1) return(nwk(ch, len))
    sprintf("(%s,%s):%.15g", nwk(ch[1], 0), nwk(ch[2], 0), len)
  }
  ape::read.tree(text = sprintf("(%s,%s);", nwk(crown[1], 0), nwk(crown[2], 0)))
}

#' Simulate a water-level history
#'
#' Draws lowstands from an alternating process that starts in high water at
#' the crown: drops occur at rate `r_drop` in high water and rises at rate
#' `r_rise` in low water. Histories that do not end in high water at the
#' present are discarded, so this is the prior on water histories used by
#' [rjmcmc_envidivK_fast()].
#'
#' @param crown_age Crown age (length of the history).
#' @param r_drop Rate of drops (per Myr of high water).
#' @param r_rise Rate of rises (per Myr of low water).
#' @param max_tries Maximum number of attempts to obtain a history that ends
#'   in high water.
#' @return A `data.frame` with columns `rise` and `drop` (ages), one row per
#'   lowstand, ordered by age.
#' @examples
#' sim_water_history(5, r_drop = 2, r_rise = 8)
#' @importFrom stats rexp
#' @export
sim_water_history <- function(crown_age, r_drop, r_rise, max_tries = 10000) {
  for (k in seq_len(max_tries)) {
    t <- 0; high <- TRUE; ch <- numeric(0)
    repeat {
      t <- t + stats::rexp(1, if (high) r_drop else r_rise)
      if (t >= crown_age) break
      ch <- c(ch, t); high <- !high
    }
    if (!high) next
    if (length(ch) == 0) return(data.frame(rise = numeric(0), drop = numeric(0)))
    drops <- ch[seq(1, length(ch), by = 2)]; rises <- ch[seq(2, length(ch), by = 2)]
    st <- data.frame(rise = crown_age - rises, drop = crown_age - drops)
    return(st[order(st$rise), , drop = FALSE])
  }
  stop("no history ending in high water after max_tries attempts")
}

#' Add dating error to the pump nodes of a simulated tree
#'
#' Moves every pump node (a node exactly at a drop age, including nested
#' nodes of a cluster) by a normal error with standard deviation `sigma`,
#' conditioned on the result being a valid tree (every node younger than its
#' parent). The conditioned errors are drawn by Gibbs sampling: starting from
#' a valid configuration, each pump node's age is repeatedly redrawn from the
#' normal distribution around its drop age, truncated to lie between the age
#' of its oldest child and the age of its parent. Apart from the ordering
#' constraint this is the observation model of [envidivK_loglik()] with
#' `truncate = FALSE`.
#'
#' @param phy Tree simulated without dating error (class `phylo`).
#' @param drops Drop ages of the true lowstands.
#' @param sigma Standard deviation of the dating error.
#' @param tol Nodes within `tol` of a drop age are pump nodes.
#' @param n_sweeps Number of Gibbs sweeps over all pump nodes.
#' @return A list with the perturbed tree (`phy`) and the number of pump
#'   nodes per drop, in increasing order of drop age (`n_pump`).
#' @importFrom stats pnorm qnorm runif
#' @export
add_dating_error <- function(phy, drops, sigma, tol = 1e-6, n_sweeps = 50) {
  drops <- sort(drops)
  n <- ape::Ntip(phy)
  a <- ape::node.depth.edgelength(phy); a <- max(a) - a; a[seq_len(n)] <- 0
  internal <- (n + 2):(n + phy$Nnode)
  which_drop <- vapply(internal, function(v) {
    j <- which(abs(drops - a[v]) < tol); if (length(j)) j[1] else 0L }, integer(1))
  n_pump <- tabulate(which_drop[which_drop > 0], nbins = length(drops))
  pump <- internal[which_drop > 0]
  if (sigma > 0 && length(pump)) {
    parent <- integer(length(a)); parent[phy$edge[, 2]] <- phy$edge[, 1]
    kids <- split(phy$edge[, 2], factor(phy$edge[, 1], levels = seq_along(a)))
    # valid start: make nested pump nodes strictly older than their children
    post <- rev(ape::reorder.phylo(phy, "postorder")$edge[, 1])
    a2 <- a
    for (v in rev(unique(post))) {
      m <- max(a2[kids[[v]]])
      if (a2[v] <= m) a2[v] <- m + 1e-9
    }
    for (sweep in seq_len(n_sweeps)) {
      for (v in sample(pump, length(pump))) {
        lo <- max(a2[kids[[v]]]); hi <- a2[parent[v]]
        if (!(hi > lo)) next
        u <- stats::runif(1, stats::pnorm(lo, a[v], sigma), stats::pnorm(hi, a[v], sigma))
        x <- stats::qnorm(u, a[v], sigma)
        if (is.finite(x) && x > lo && x < hi) a2[v] <- x
      }
    }
    phy$edge.length <- a2[phy$edge[, 1]] - a2[phy$edge[, 2]]
  }
  list(phy = phy, n_pump = n_pump)
}

#' Simulate data under the extended envidiv model
#'
#' Simulates a tree under the extended model (`K` basins, occupancy at drops,
#' protracted completion, incomplete sampling), optionally with a random
#' water-level history and dating error on pump nodes, conditioned on the
#' number of sampled tips. Returns the tree together with the true water
#' history and the number of pump nodes per lowstand, as needed to assess
#' inference (see [assess_water_inference()]).
#'
#' @param pars Named numeric vector with `mu`, `lambda_H`, `lambda_L`,
#'   `alpha` and `shape` (Weibull shape `k >= 1` of the completion hazard
#'   `alpha(tau) = alpha k (alpha tau)^(k - 1)`, capped at 1000 per Myr).
#' @param crown_age Crown age.
#' @param K Number of basins.
#' @param p Probability that a species is present in a given basin after a
#'   drop (basins of equal size; see [pi_from_p()]). Ignored if `pi` is given.
#' @param pi Probabilities that a species occupies `1, ..., K` basins after a
#'   drop.
#' @param stands Fixed water-level history: `data.frame` with columns `rise`
#'   and `drop` (ages). If `NULL`, a history is drawn with
#'   [sim_water_history()] for every attempt.
#' @param r_drop,r_rise Rates of drops and rises, used when `stands` is
#'   `NULL`.
#' @param f Sampling fraction.
#' @param sigma Standard deviation of the dating error added to pump nodes
#'   (see [add_dating_error()]); 0 for none.
#' @param n_tips Range of accepted numbers of sampled tips.
#' @param max_tries Maximum number of simulation attempts.
#' @param max_species Simulations exceeding this number of species are
#'   abandoned.
#' @param return_lineages If `TRUE`, the complete lineage record of the
#'   accepted simulation is returned as well.
#' @return A list with elements
#'   \item{phy}{the reconstructed tree of the sampled species, with dating
#'     error if `sigma > 0`}
#'   \item{stands}{the true water-level history}
#'   \item{n_pump}{number of pump nodes per lowstand, in increasing order of
#'     drop age}
#'   \item{n_nested}{number of nested cluster nodes (pump nodes whose parent
#'     lies at the same drop age)}
#'   \item{pars, pi, f, sigma}{the settings used}
#'   \item{tries}{number of attempts needed}
#'   \item{lineages}{the lineage record (only with `return_lineages = TRUE`):
#'     `parent`, `birth`, `end` (forward times) and `extant`}
#' @examples
#' \dontrun{
#' pars <- c(mu = 0.2, lambda_H = 0.6, lambda_L = 1, alpha = 1.5, shape = 2)
#' # literature lowstands, three basins
#' lit <- data.frame(rise = c(0.035, 0.169, 0.262, 0.363, 0.55),
#'                   drop = c(0.04, 0.193, 0.295, 0.393, 1.1))
#' sim <- sim_envidivK(pars, crown_age = 5, K = 3, p = 0.6, stands = lit,
#'                     f = 0.9, sigma = 0.02, n_tips = c(50, 150))
#' # random water history
#' sim2 <- sim_envidivK(pars, crown_age = 5, p = 0.6, r_drop = 2, r_rise = 8)
#' }
#' @seealso [sim_envidivK_tree()], [rjmcmc_envidivK_fast()]
#' @export
sim_envidivK <- function(pars, crown_age, K = 3, p = 0.5, pi = NULL, stands = NULL,
                         r_drop = 1, r_rise = 1, f = 1, sigma = 0, n_tips = c(2, Inf),
                         max_tries = 1000, max_species = 5000, return_lineages = FALSE) {
  if (is.null(pi)) pi <- pi_from_p(p, K)
  if (length(pi) != K) stop("pi must have length K")
  if (pars[["shape"]] < 1) stop("shape must be >= 1")
  for (k in seq_len(max_tries)) {
    st <- if (is.null(stands)) sim_water_history(crown_age, r_drop, r_rise) else stands
    st <- st[order(st$rise), , drop = FALSE]
    res <- envidivK_sim_cpp(pars[["mu"]], pars[["lambda_H"]], pars[["lambda_L"]],
                            pars[["alpha"]], pars[["shape"]], pi, st$rise, st$drop,
                            crown_age, max_species)
    if (res$code != "success") next
    phy <- lin_to_phylo(res$lineages, f)
    if (is.null(phy)) next
    if (ape::Ntip(phy) < n_tips[1] || ape::Ntip(phy) > n_tips[2]) next
    n <- ape::Ntip(phy)
    a <- ape::node.depth.edgelength(phy); a <- max(a) - a
    at_drop <- vapply(seq_along(a), function(v) v > n + 1 && any(abs(a[v] - st$drop) < 1e-6), logical(1))
    nested <- sum(at_drop[phy$edge[, 2]] & at_drop[phy$edge[, 1]] &
                    abs(a[phy$edge[, 1]] - a[phy$edge[, 2]]) < 1e-6)
    de <- add_dating_error(phy, st$drop, sigma)
    out <- list(phy = de$phy, stands = st, n_pump = de$n_pump, n_nested = nested,
                pars = pars, pi = pi, f = f, sigma = sigma, tries = k)
    if (return_lineages) out$lineages <- res$lineages
    return(out)
  }
  stop(sprintf("no tree with %g-%g tips after %d attempts", n_tips[1], n_tips[2], max_tries))
}
