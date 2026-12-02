// Simulator for the extended envidiv model: K basins, unequal occupancy at a
// drop, protracted (time-dependent) completion of speciation.
//
// Forward time t runs from 0 (crown) to T (present). Lowstands are given in
// ages (rise < drop); in forward time a lowstand starts at T - drop and ends at
// T - rise.
//
// A species is a set of m populations (m = number of basins it occupies). In
// high water every species has m = 1. At a drop, every species independently
// gets m populations with probability pi[m-1] (m = 1..K); with m >= 2 it is an
// unresolved complex. Per population and unit time:
//   extinction mu: m -> m - 1 (species extinct at m = 0);
//   sympatric speciation lambda (lambda_H in high, lambda_L in low water):
//     m = 1: the lineage splits into two at t;
//     m >= 2: the population splits off from the rest (node at the drop time)
//             and immediately splits into c1, c2 (node at t);
//   completion (m >= 2 only), hazard alpha(tau) = alpha k (alpha tau)^(k-1),
//     tau = time since the drop: the population splits off from the rest as a
//     new species (node at the drop time).
// At a rise, every complex merges back into one population (no node).
// Every split ends the parent lineage and starts two daughter lineages, so the
// output is a fully bifurcating record of lineages.
// The time-dependent completion hazard is simulated by thinning (k >= 1, so
// the hazard increases with tau and its value at the next water-level change
// is an upper bound).
//
// [[Rcpp::depends(BH)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>

using namespace Rcpp;

namespace {
struct Sp { int lin; int m; };
}

// [[Rcpp::export]]
List envidivK_sim_cpp(double mu,
                      double lH,
                      double lL,
                      double alpha,
                      double shape,
                      NumericVector pi,
                      NumericVector rise_age,
                      NumericVector drop_age,
                      double T,
                      int max_species) {
  RNGScope rng;
  if (shape < 1.0) stop("shape must be >= 1");
  int K = pi.size();
  std::vector<double> cpi(K);
  double tot = 0;
  for (int m = 0; m < K; ++m) {
    tot += pi[m];
    cpi[m] = tot;
  }
  // water-level changes in forward time
  std::vector< std::pair<double, int> > chg;     // (time, +1 drop / -1 rise)
  for (int j = 0; j < rise_age.size(); ++j) {
    chg.push_back({T - drop_age[j], +1});
    if (rise_age[j] > 0) chg.push_back({T - rise_age[j], -1});
  }
  std::sort(chg.begin(), chg.end());
  // completion hazard, capped at 1e3 per Myr as in the likelihood
  auto hazard = [&](double tau) {
    if (shape == 1.0) return std::min(alpha, 1e3);
    if (tau <= 0) return 0.0;
    return std::min(alpha * shape * std::pow(alpha * tau, shape - 1.0), 1e3);
  };

  std::vector<int> parent;
  std::vector<double> birth, end;
  std::vector<int> extant;

  auto new_lin = [&](int par, double b) {
    parent.push_back(par); birth.push_back(b); end.push_back(NA_REAL); extant.push_back(0);
    return (int)parent.size() - 1;
  };

  std::vector<Sp> sp;
  sp.push_back({new_lin(-1, 0.0), 1});
  sp.push_back({new_lin(-1, 0.0), 1});
  bool low = false;
  double t = 0.0, t_drop = 0.0;
  size_t ci = 0;
  std::string code = "success";

  while (true) {
    double t_next = (ci < chg.size()) ? chg[ci].first : T;
    double lam = low ? lL : lH;
    double abar = low ? hazard(t_next - t_drop) : 0.0;
    double R = 0;
    for (auto& s : sp) R += s.m * (mu + lam) + ((low && s.m >= 2) ? s.m * abar : 0.0);
    double dt = (R > 0) ? R::exp_rand() / R : R_PosInf;
    if (t + dt >= t_next) {
      t = t_next;
      if (ci >= chg.size()) break;                      // reached the present
      if (chg[ci].second > 0) {                          // drop
        low = true; t_drop = t;
        for (auto& s : sp) {
          double u = R::unif_rand() * tot; int m = 0;
          while (m < K - 1 && u > cpi[m]) ++m;
          s.m = m + 1;
        }
      } else {                                           // rise
        low = false;
        for (auto& s : sp) s.m = 1;
      }
      ++ci;
      continue;
    }
    t += dt;
    double u = R::unif_rand() * R;
    size_t k = 0; int ev = -1;
    for (; k < sp.size(); ++k) {
      double e1 = sp[k].m * mu, e2 = sp[k].m * lam;
      double e3 = (low && sp[k].m >= 2) ? sp[k].m * abar : 0.0;
      if (u < e1) { ev = 0; break; } u -= e1;
      if (u < e2) { ev = 1; break; } u -= e2;
      if (u < e3) { ev = 2; break; } u -= e3;
    }
    if (ev < 0) { k = sp.size() - 1; ev = 0; }          // numerical safety
    Sp s = sp[k];
    if (ev == 0) {                                       // extinction of one population
      sp[k].m -= 1;
      if (sp[k].m == 0) { end[s.lin] = t; sp[k] = sp.back(); sp.pop_back(); }
    } else if (ev == 1) {                                // sympatric speciation
      if (s.m == 1) {
        end[s.lin] = t;
        int a = new_lin(s.lin, t), b = new_lin(s.lin, t);
        sp[k] = {a, 1}; sp.push_back({b, 1});
      } else {
        end[s.lin] = t_drop;
        int P = new_lin(s.lin, t_drop), Rr = new_lin(s.lin, t_drop);
        end[P] = t;
        int c1 = new_lin(P, t), c2 = new_lin(P, t);
        sp[k] = {Rr, s.m - 1}; sp.push_back({c1, 1}); sp.push_back({c2, 1});
      }
    } else {                                             // completion (thinning)
      if (R::unif_rand() * abar <= hazard(t - t_drop)) {
        end[s.lin] = t_drop;
        int P = new_lin(s.lin, t_drop), Rr = new_lin(s.lin, t_drop);
        sp[k] = {Rr, s.m - 1}; sp.push_back({P, 1});
      }
    }
    if ((int)sp.size() > max_species) { code = "overflow"; break; }
    if (sp.empty()) break;
  }
  if (code == "success") for (auto& s : sp) { end[s.lin] = T; extant[s.lin] = 1; }
  int n = parent.size();
  IntegerVector par(n); NumericVector b(n), e(n); IntegerVector ex(n);
  for (int i = 0; i < n; ++i) { par[i] = parent[i] + 1; b[i] = birth[i]; e[i] = end[i]; ex[i] = extant[i]; }
  return List::create(_["code"] = code,
                      _["lineages"] = DataFrame::create(_["parent"] = par, _["birth"] = b,
                                                        _["end"] = e, _["extant"] = ex));
}
