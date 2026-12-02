// Likelihood of the extended envidiv model (K basins, occupancy distribution,
// protracted completion, sampling fraction, dating error with nested
// clusters): single evaluation. The machinery is in envidivK_core.h.
//
// [[Rcpp::depends(BH)]]
#include "envidivK_core.h"

//' Log-likelihood of the extended envidiv model (C++ core)
//'
//' @param pars Named vector with `mu`, `lambda_H`, `lambda_L`, `alpha` and
//'   `shape` (Weibull shape of the completion hazard, `>= 1`).
//' @param pi Probabilities that a species occupies `m = 1, ..., K` basins
//'   after a drop.
//' @param edge Edge matrix of the tree.
//' @param ages Ages of all nodes (tips first), in true time.
//' @param n_tip Number of tips.
//' @param rise,drop Lowstands, ordered by age.
//' @param f Sampling fraction.
//' @param sigma Dating error of pump nodes; 0 for exact pump nodes.
//' @param max_z With `sigma > 0`, pump labels are considered for drop ages
//'   within `max_z * sigma` of a node age.
//' @param tol With `sigma = 0`, nodes within `tol` of a drop age are pump
//'   nodes.
//' @param truncate If `TRUE`, the dating-error kernel is truncated at the
//'   distance to the nearest neighbouring node (as in the enviDiv
//'   simulator); this excludes nested clusters and is meant for comparison
//'   with the two-basin model. If `FALSE`, an untruncated normal kernel.
//' @param method,atol,rtol odeint stepper and tolerances.
//' @return The log-likelihood, conditioned on survival of both crown
//'   lineages.
//' @keywords internal
// [[Rcpp::export]]
double envidivK_loglik_cpp(NumericVector pars, NumericVector pi, IntegerMatrix edge,
                           NumericVector ages, int n_tip, NumericVector rise, NumericVector drop,
                           double f = 1.0, double sigma = 0.0, double max_z = 5.0,
                           double tol = 1e-6, bool truncate = false,
                           std::string method = "odeint::runge_kutta_cash_karp54",
                           double atol = 1e-10, double rtol = 1e-8) {
  if (pars["shape"] < 1.0) stop("shape must be >= 1");
  Model M = make_model(pars["mu"], pars["lambda_H"], pars["lambda_L"], pars["alpha"], pars["shape"],
                       f, as<vec>(pi), as<vec>(rise), as<vec>(drop), Solver(method, atol, rtol));
  vec age = as<vec>(ages);
  if (M.stand_of(age[n_tip]) >= 0) stop("crown inside a lowstand");
  TreeLikK tl(edge, age, n_tip, f, max_z, tol, truncate);
  return tl.eval(M, age, sigma, NEG_INF);
}
