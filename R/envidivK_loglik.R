#' Log-likelihood of the extended envidiv model
#'
#' Likelihood of a reconstructed tree under the extended model with `K`
#' basins, an occupancy distribution `pi` at drops, protracted completion of
#' speciation and incomplete sampling, for a known water-level history.
#' With `sigma = 0` nodes within `tol` of a drop age are exact pump nodes.
#' With `sigma > 0` every node is either a regular node or a pump node at a
#' drop age within `max_z * sigma` (observed age = drop age plus normal
#' error), and pump nodes at the same drop may form nested clusters of up to
#' `K - 1` nodes; the likelihood is summed over all such labellings.
#'
#' @param pars Named numeric vector with `mu`, `lambda_H`, `lambda_L`,
#'   `alpha` and `shape` (Weibull shape `k >= 1` of the completion hazard
#'   `alpha(tau) = alpha k (alpha tau)^(k - 1)`).
#' @param pi Probabilities that a species occupies `m = 1, ..., K` basins
#'   after a drop (length `K`).
#' @param phy Ultrametric tree of class `phylo`.
#' @param stands `data.frame` with columns `rise` and `drop` (ages).
#' @param f Sampling fraction.
#' @param sigma Standard deviation of the dating error of pump nodes.
#' @param max_z Pump labels are considered for drop ages within
#'   `max_z * sigma` of a node age.
#' @param tol With `sigma = 0`, nodes within `tol` of a drop age are pump
#'   nodes.
#' @param truncate Use the dating-error kernel truncated at the nearest
#'   neighbouring node (as in the enviDiv simulator; excludes nested clusters,
#'   for comparison with the two-basin model) instead of the untruncated
#'   normal kernel.
#' @param method,atol,rtol odeint stepper and tolerances.
#' @return The log-likelihood, conditioned on survival of both crown lineages.
#' @export
envidivK_loglik <- function(pars, pi, phy, stands, f = 1, sigma = 0, max_z = 5,
                            tol = 1e-6, truncate = FALSE,
                            method = "odeint::runge_kutta_cash_karp54",
                            atol = 1e-10, rtol = 1e-8) {
  n_tip <- ape::Ntip(phy)
  ages <- ape::node.depth.edgelength(phy)
  ages <- max(ages) - ages
  ages[seq_len(n_tip)] <- 0
  st <- stands[order(stands$rise), , drop = FALSE]
  envidivK_loglik_cpp(pars[c("mu", "lambda_H", "lambda_L", "alpha", "shape")], pi, phy$edge,
                      ages, n_tip, st$rise, st$drop, f, sigma, max_z, tol, truncate,
                      method, atol, rtol)
}

#' Occupancy distribution for basins of equal size
#'
#' If every basin is occupied independently with probability `p` (conditioned
#' on at least one), the number of occupied basins follows a zero-truncated
#' binomial distribution.
#'
#' @param p Probability that a species is present in a given basin after a
#'   drop.
#' @param K Number of basins.
#' @return The vector `pi` of probabilities of occupying `1, ..., K` basins.
#' @importFrom stats dbinom
#' @export
pi_from_p <- function(p, K = 3) {
  q <- stats::dbinom(seq_len(K), K, p)
  q / sum(q)
}
