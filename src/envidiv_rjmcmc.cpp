// Reversible-jump MCMC for the envidiv model in C++ (same moves, proposals
// and acceptance ratios as rjmcmc_envidiv() in rjmcmc_envidiv.R).
//
// Speed-ups relative to the R sampler:
//   * the whole loop runs in C++; the tree structure is built once;
//   * moves that change only the water history recompute only the nodes they
//     can affect (TreeLik in envidiv_core.h): if the lowest lowstand boundary
//     touched by the move (old or new value) is at age t, every node with
//     age + max_z * sigma < t keeps its cached partial likelihood;
//   * the likelihood uses per-lowstand crossing constants.
// Uses R's random number generator, so set.seed() makes runs reproducible.
//
// [[Rcpp::depends(BH)]]
#include "envidiv_core.h"
#include <numeric>
#include <R.h>          // R_FlushConsole

namespace {

double log_prior_water(int J, double r, double T) {
  return 2.0 * J * std::log(r) - r * T - std::log((1.0 + std::exp(-2.0 * r * T)) / 2.0);
}

bool valid_stands(const std::vector<double>& rise, const std::vector<double>& drop, double T) {
  size_t J = rise.size();
  for (size_t j = 0; j < J; ++j) {
    if (rise[j] <= 0 || drop[j] >= T || rise[j] >= drop[j]) return false;
    if (j + 1 < J && rise[j + 1] <= drop[j]) return false;
  }
  return true;
}

struct RJState {
  double mu, lH, lL, al, sigma, r, ts;
  std::vector<double> rise, drop;   // sorted by rise
};

inline double unif() { return R::unif_rand(); }
inline double norm() { return R::norm_rand(); }
inline int unif_int(int n) { return std::min(n - 1, (int)(unif() * n)); }   // 0..n-1


// Interrupt handling: R_CheckUserInterrupt() normally jumps out of the C++
// code, losing the samples obtained so far. Run inside R_ToplevelExec() it
// cannot jump; a FALSE return value means an interrupt was pending (it is
// cleared), so the sampler can stop and return what it has.
void check_interrupt_fn(void*) { R_CheckUserInterrupt(); }
bool interrupt_pending() { return R_ToplevelExec(check_interrupt_fn, NULL) == FALSE; }

// keep the first n rows of a trace matrix (with column names)
NumericMatrix head_rows(const NumericMatrix& m, int n) {
  NumericMatrix out(n, m.ncol());
  for (int i = 0; i < n; ++i) for (int c = 0; c < m.ncol(); ++c) out(i, c) = m(i, c);
  colnames(out) = colnames(m);
  return out;
}
}  // namespace

//' Reversible-jump MCMC over water-level histories (C++ core)
//'
//' Low-level interface used by [rjmcmc_envidiv_fast()], which prepares the
//' arguments from a tree, starting values and [rj_defaults()]; call that
//' function instead.
//'
//' @param edge Edge matrix of the tree (`phy$edge`).
//' @param ages_obs Observed ages of all nodes (tips first); tips have age 0.
//' @param n_tip Number of tips.
//' @param init_pars Named starting rates `mu`, `lambda_H`, `lambda_L`,
//'   `alpha`.
//' @param init_sigma,init_r,init_ts Starting values of the dating error, the
//'   water-change rate and the time-scale factor.
//' @param init_rise,init_drop Starting lowstands (rise and drop ages, ordered
//'   by age).
//' @param move_probs Probabilities of the moves, in the order rates, sigma,
//'   r, shift, shift_stand, birth, death, ts.
//' @param rate_bounds,sigma_bounds,r_bounds Bounds of the log-uniform priors.
//' @param shift_scales Standard deviations of the shift moves.
//' @param rate_step,sigma_step,r_step,ts_step Standard deviations of the log
//'   random walks.
//' @param birth_sd,birth_unif,dur_min Settings of the birth proposal (see
//'   [rj_defaults()]).
//' @param n_iter,thin Number of iterations and thinning interval.
//' @param prior_only If `TRUE`, the likelihood is ignored.
//' @param tie_lambda If `TRUE`, `lambda_L` equals `lambda_H`.
//' @param f Sampling fraction.
//' @param time_scale_sd Standard deviation of the lognormal prior on the
//'   time-scale factor (only used when the `ts` move has positive
//'   probability).
//' @param method,atol,rtol odeint stepper and tolerances.
//' @param max_z,tol Passed to the likelihood.
//' @param use_cache Reuse cached partial likelihoods after water-history
//'   moves.
//' @param check_cache Compare every cached evaluation with a full one.
//' @return A list with the trace matrix, the sampled lowstands, acceptance
//'   rates, the crown age, counts of (partial) evaluations and the largest
//'   cache discrepancy.
//' @keywords internal
// [[Rcpp::export]]
List rjmcmc_envidiv_cpp(IntegerMatrix edge, NumericVector ages_obs, int n_tip,
                        NumericVector init_pars, double init_sigma, double init_r,
                        double init_ts, NumericVector init_rise, NumericVector init_drop,
                        NumericVector move_probs,      // rates, sigma, r, shift, shift_stand, birth, death, ts
                        NumericVector rate_bounds, NumericVector sigma_bounds,
                        NumericVector r_bounds, NumericVector shift_scales,
                        double rate_step, double sigma_step, double r_step, double ts_step,
                        double birth_sd, double birth_unif, double dur_min,
                        int n_iter, int thin, bool prior_only, bool tie_lambda,
                        double f, double time_scale_sd,
                        std::string method, double atol, double rtol,
                        double max_z, double tol, bool use_cache, bool check_cache) {
  RNGScope rng;
  Solver solver(method, atol, rtol);
  std::vector<double> aobs = as<std::vector<double>>(ages_obs);
  int nn = (int)aobs.size();
  double T_obs = aobs[n_tip];
  std::vector<double> node_obs;
  for (int v = n_tip + 1; v < nn; ++v) node_obs.push_back(aobs[v]);   // internal, excluding crown
  TreeLik tl(edge, aobs, n_tip, f, max_z, tol);
  TreeLik tl_full(edge, aobs, n_tip, f, max_z, tol);                  // only for check_cache
  double max_cache_err = 0.0;

  RJState s;
  s.mu = init_pars["mu"]; s.lH = init_pars["lambda_H"];
  s.lL = init_pars["lambda_L"]; s.al = init_pars["alpha"];
  s.sigma = init_sigma; s.r = init_r; s.ts = init_ts;
  s.rise = as<std::vector<double>>(init_rise); s.drop = as<std::vector<double>>(init_drop);

  std::vector<double> mp = as<std::vector<double>>(move_probs);
  double p_b = mp[5], p_d = mp[6];
  std::vector<double> cum(mp.size());
  std::partial_sum(mp.begin(), mp.end(), cum.begin());
  std::vector<double> scales = as<std::vector<double>>(shift_scales);

  std::vector<double> age(nn);
  auto loglik = [&](const RJState& q, double t_valid) -> double {
    if (prior_only) return 0.0;
    double lL = tie_lambda ? q.lH : q.lL;
    for (int i = 0; i < nn; ++i) age[i] = aobs[i] / q.ts;
    Env e = make_env(q.mu, q.lH, lL, q.al, f, q.rise, q.drop, solver);
    double ll = tl.eval(e, age, q.sigma, use_cache ? t_valid : NEG_INF);
    if (check_cache) {
      double full = tl_full.eval(e, age, q.sigma, NEG_INF);
      tl_full.reject();
      if (std::isfinite(full) || std::isfinite(ll))
        max_cache_err = std::max(max_cache_err, std::fabs(full - ll));
    }
    return ll;
  };
  auto T_true = [&](const RJState& q) { return T_obs / q.ts; };
  auto log_q_drop = [&](double a, double ts, double T) {
    double m = 0.0;
    for (double x : node_obs) m += R::dnorm(a, x / ts, birth_sd, 0);
    m /= node_obs.size();
    return std::log((1.0 - birth_unif) * m + birth_unif / T);
  };
  auto log_q_dur = [&](double d, double T) {
    if (d < dur_min || d > T) return NEG_INF;
    return -std::log(d) - std::log(std::log(T / dur_min));
  };

  double ll = loglik(s, NEG_INF);
  if (!prior_only) tl.accept();

  int n_out = n_iter / thin;
  NumericMatrix trace(n_out, 10);
  colnames(trace) = CharacterVector::create("iter", "loglik", "J", "mu", "lambda_H", "lambda_L",
                                            "alpha", "sigma", "r", "time_scale");
  List stand_samples(n_out);
  std::vector<double> acc(mp.size(), 0.0), tried(mp.size(), 0.0);
  long n_eval = 0, n_eval_partial = 0;

  bool interrupted = false;
  int n_iter_done = n_iter;
  for (int it = 1; it <= n_iter; ++it) {
    double u = unif() * cum.back();
    int mv = 0; while (mv < (int)cum.size() - 1 && u > cum[mv]) ++mv;
    tried[mv] += 1;
    int J = (int)s.rise.size();
    double T = T_true(s);
    bool evaluated = false, accept = false;
    RJState q = s;
    double ll_new = 0.0, log_a = NEG_INF;

    switch (mv) {
      case 0: {   // rates
        static const int tied_idx[3] = {0, 1, 3};
        int k = tie_lambda ? tied_idx[unif_int(3)] : unif_int(4);
        double* p = (k == 0) ? &q.mu : (k == 1) ? &q.lH : (k == 2) ? &q.lL : &q.al;
        *p *= std::exp(norm() * rate_step);
        if (*p >= rate_bounds[0] && *p <= rate_bounds[1]) {
          ll_new = loglik(q, NEG_INF); evaluated = true; log_a = ll_new - ll;
        }
        break;
      }
      case 1: {   // sigma
        q.sigma *= std::exp(norm() * sigma_step);
        if (q.sigma >= sigma_bounds[0] && q.sigma <= sigma_bounds[1]) {
          ll_new = loglik(q, NEG_INF); evaluated = true; log_a = ll_new - ll;
        }
        break;
      }
      case 2: {   // r (prior only)
        q.r *= std::exp(norm() * r_step);
        if (q.r >= r_bounds[0] && q.r <= r_bounds[1])
          log_a = log_prior_water(J, q.r, T) - log_prior_water(J, s.r, T);
        ll_new = ll;
        break;
      }
      case 3: {   // shift a single rise or drop
        if (J == 0) break;
        int j = unif_int(J);
        bool is_rise = unif() < 0.5;
        double sc = scales[unif_int((int)scales.size())];
        double& x = is_rise ? q.rise[j] : q.drop[j];
        double old = x;
        x += norm() * sc;
        if (valid_stands(q.rise, q.drop, T)) {
          ll_new = loglik(q, std::min(old, x)); evaluated = true; ++n_eval_partial;
          log_a = ll_new - ll;
        }
        break;
      }
      case 4: {   // shift a whole lowstand
        if (J == 0) break;
        int j = unif_int(J);
        double d = norm() * scales[unif_int((int)scales.size())];
        double old = q.rise[j];
        q.rise[j] += d; q.drop[j] += d;
        if (valid_stands(q.rise, q.drop, T)) {
          ll_new = loglik(q, std::min(old, q.rise[j])); evaluated = true; ++n_eval_partial;
          log_a = ll_new - ll;
        }
        break;
      }
      case 5: {   // birth
        double a = (unif() < birth_unif) ? unif() * T
                 : node_obs[unif_int((int)node_obs.size())] / s.ts + norm() * birth_sd;
        double d = std::exp(std::log(dur_min) + unif() * (std::log(T) - std::log(dur_min)));
        double r0 = a - d;
        size_t pos = std::upper_bound(q.rise.begin(), q.rise.end(), r0) - q.rise.begin();
        q.rise.insert(q.rise.begin() + pos, r0); q.drop.insert(q.drop.begin() + pos, a);
        if (valid_stands(q.rise, q.drop, T)) {
          ll_new = loglik(q, r0); evaluated = true; ++n_eval_partial;
          log_a = ll_new - ll + 2.0 * std::log(s.r) + std::log(p_d / (J + 1)) -
            (std::log(p_b) + log_q_drop(a, s.ts, T) + log_q_dur(d, T));
        }
        break;
      }
      case 6: {   // death
        if (J == 0) break;
        int j = unif_int(J);
        double a = q.drop[j], d = q.drop[j] - q.rise[j], r0 = q.rise[j];
        q.rise.erase(q.rise.begin() + j); q.drop.erase(q.drop.begin() + j);
        ll_new = loglik(q, r0); evaluated = true; ++n_eval_partial;
        log_a = ll_new - ll - 2.0 * std::log(s.r) +
          (std::log(p_b) + log_q_drop(a, s.ts, T) + log_q_dur(d, T)) - std::log(p_d / J);
        break;
      }
      case 7: {   // time scale
        q.ts *= std::exp(norm() * ts_step);
        double Tn = T_obs / q.ts;
        if (J == 0 || q.drop.back() < Tn) {
          ll_new = loglik(q, NEG_INF); evaluated = true;
          log_a = ll_new - ll - (std::log(q.ts) * std::log(q.ts) - std::log(s.ts) * std::log(s.ts)) /
            (2.0 * time_scale_sd * time_scale_sd) +
            log_prior_water(J, s.r, Tn) - log_prior_water(J, s.r, T);
        }
        break;
      }
    }
    if (evaluated) ++n_eval;
    if (std::isfinite(log_a) && std::log(unif()) < log_a) accept = true;
    if (accept) {
      s = q; ll = ll_new; acc[mv] += 1;
      if (evaluated && !prior_only) tl.accept();
    } else if (evaluated && !prior_only) {
      tl.reject();
    }

    if (it % thin == 0) {
      int i = it / thin - 1;
      trace(i, 0) = it; trace(i, 1) = ll; trace(i, 2) = (double)s.rise.size();
      trace(i, 3) = s.mu; trace(i, 4) = s.lH; trace(i, 5) = tie_lambda ? s.lH : s.lL;
      trace(i, 6) = s.al; trace(i, 7) = s.sigma; trace(i, 8) = s.r; trace(i, 9) = s.ts;
      stand_samples[i] = List::create(_["rise"] = wrap(s.rise), _["drop"] = wrap(s.drop));
    }
    if (it % 100 == 0 && interrupt_pending()) { interrupted = true; n_iter_done = it; break; }
  }
  int n_filled = interrupted ? n_iter_done / thin : n_out;
  if (interrupted) {
    Rcpp::Rcout << "Interrupted at iteration " << n_iter_done << " of " << n_iter
                << "; returning the " << n_filled << " samples obtained so far.\n";
    R_FlushConsole();
    trace = head_rows(trace, n_filled);
    List ss(n_filled);
    for (int i = 0; i < n_filled; ++i) ss[i] = stand_samples[i];
    stand_samples = ss;
  }
  NumericVector acc_rate(mp.size());
  for (size_t m = 0; m < mp.size(); ++m) acc_rate[m] = tried[m] > 0 ? acc[m] / tried[m] : 0.0;
  acc_rate.names() = CharacterVector::create("rates", "sigma", "r", "shift", "shift_stand",
                                             "birth", "death", "ts");
  return List::create(_["trace"] = trace, _["stands"] = stand_samples,
                      _["acceptance"] = acc_rate, _["T"] = T_obs,
                      _["n_eval"] = (double)n_eval, _["n_eval_partial"] = (double)n_eval_partial,
                      _["max_cache_err"] = max_cache_err,
                      _["interrupted"] = interrupted, _["n_iter_done"] = n_iter_done);
}
