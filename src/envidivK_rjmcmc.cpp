// Reversible-jump MCMC for the extended envidiv model (K basins, occupancy,
// protracted completion, separate drop and rise rates).
//
// Parameters: rates mu, lambda_H, lambda_L, alpha; completion shape k >= 1;
// dating error sigma; occupancy (mode 0: per-basin presence probability p,
// pi = zero-truncated binomial; mode 1: free pi on the simplex, parameterised
// by log-ratios z_m = log(pi_m / pi_K)); water-level change rates r_d (drops)
// and r_u (rises); time-scale factor c; and the lowstands.
//
// Prior on the water history: an alternating Poisson process starting high
// at the crown, with rate r_d in high and r_u in low water, conditioned on high
// water at the present:
//   log p(W) = J log r_d + J log r_u - r_d H - r_u L - log P(high at T),
//   P(high at T) = r_u / (r_d + r_u) + r_d / (r_d + r_u) exp(-(r_d + r_u) T),
// with H and L the total high and low time (H + L = T, the crown age in true
// time). Priors: log-uniform on the rates, sigma, r_d, r_u and k; uniform on p
// or flat Dirichlet on pi; lognormal on c.
// Moves and caching as in envidiv_rjmcmc.cpp.
//
// [[Rcpp::depends(BH)]]
#include "envidivK_core.h"
#include <numeric>
#include <chrono>
#include <iomanip>
#include <sstream>
#include <R.h>          // R_FlushConsole

namespace {

double log_prior_water(int J, double L, double T, double rd, double ru) {
  double ph = ru / (rd + ru) + rd / (rd + ru) * std::exp(-(rd + ru) * T);
  return J * (std::log(rd) + std::log(ru)) - rd * (T - L) - ru * L - std::log(ph);
}

bool valid_stands(const vec& rise, const vec& drop, double T) {
  size_t J = rise.size();
  for (size_t j = 0; j < J; ++j) {
    if (rise[j] <= 0 || drop[j] >= T || rise[j] >= drop[j]) return false;
    if (j + 1 < J && rise[j + 1] <= drop[j]) return false;
  }
  return true;
}

double low_time(const vec& rise, const vec& drop) {
  double L = 0; for (size_t j = 0; j < rise.size(); ++j) L += drop[j] - rise[j]; return L;
}

struct St {
  double mu, lH, lL, al, shape, sigma, rd, ru, ts, p;
  vec z;                // free occupancy: log-ratios (K - 1)
  vec rise, drop;
};

inline double unif() { return R::unif_rand(); }
inline double norm() { return R::norm_rand(); }
inline int unif_int(int n) { return std::min(n - 1, (int)(unif() * n)); }

vec pi_of(const St& s, int K, int mode) {
  vec pi(K);
  if (mode == 0) {
    double tot = 0;
    for (int m = 1; m <= K; ++m) { pi[m - 1] = R::dbinom(m, K, s.p, 0); tot += pi[m - 1]; }
    for (auto& x : pi) x /= tot;
  } else {
    double tot = 1.0;
    for (int m = 0; m < K - 1; ++m) tot += std::exp(s.z[m]);
    for (int m = 0; m < K - 1; ++m) pi[m] = std::exp(s.z[m]) / tot;
    pi[K - 1] = 1.0 / tot;
  }
  return pi;
}

// Effective sample size of x[i0..i1) by batch means with about sqrt(n)
// batches; Inf for a constant series, NaN if too short.
double ess_batch_means(const NumericMatrix& tr, int col, int i0, int i1) {
  int n = i1 - i0;
  if (n < 20) return NAN;
  int b = std::max(1, (int)std::floor(std::sqrt((double)n)));   // batch size
  int a = n / b;                                                   // number of batches
  if (a < 2) return NAN;
  int m = a * b;
  double mean = 0;
  for (int i = 0; i < m; ++i) { double x = tr(i0 + i, col); if (!std::isfinite(x)) return NAN; mean += x; }
  mean /= m;
  double var = 0;
  for (int i = 0; i < m; ++i) { double d = tr(i0 + i, col) - mean; var += d * d; }
  var /= (m - 1);
  if (var <= 1e-300) return R_PosInf;
  double vb = 0;
  for (int k = 0; k < a; ++k) {
    double bm = 0;
    for (int i = 0; i < b; ++i) bm += tr(i0 + k * b + i, col);
    bm /= b;
    vb += (bm - mean) * (bm - mean);
  }
  vb /= (a - 1);
  double ess = (vb > 0) ? m * var / (b * vb) : (double)m;
  return std::min(ess, (double)m);
}

std::string fmt_time(double secs) {
  std::ostringstream o;
  o << std::fixed << std::setprecision(1);
  if (secs < 120) o << secs << " s";
  else if (secs < 7200) o << secs / 60 << " min";
  else o << secs / 3600 << " h";
  return o.str();
}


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

//' Reversible-jump MCMC for the extended envidiv model (C++ core)
//'
//' Low-level interface used by [rjmcmc_envidivK_fast()]; call that function
//' instead.
//'
//' @param edge Edge matrix of the tree.
//' @param ages_obs Observed ages of all nodes (tips first).
//' @param n_tip Number of tips.
//' @param K Number of basins.
//' @param occ_mode 0: occupancy via the per-basin probability `p`; 1: free
//'   `pi`.
//' @param init Numeric vector of starting values: `mu`, `lambda_H`,
//'   `lambda_L`, `alpha`, `shape`, `sigma`, `r_drop`, `r_rise`,
//'   `time_scale`, `p`.
//' @param init_z Starting log-ratios `log(pi_m / pi_K)` (free occupancy).
//' @param init_rise,init_drop Starting lowstands.
//' @param move_probs Move probabilities in the order rates, sigma, r_drop,
//'   r_rise, shift, shift_stand, birth, death, ts, shape, occupancy.
//' @param rate_bounds,sigma_bounds,r_bounds,shape_bounds Prior bounds.
//' @param shift_scales Standard deviations of the shift moves.
//' @param rate_step,sigma_step,r_step,ts_step,shape_step,occ_step Step sizes.
//' @param birth_sd,birth_unif,dur_min Settings of the birth proposal.
//' @param n_iter,thin Iterations and thinning.
//' @param prior_only Ignore the likelihood.
//' @param tie_lambda Set `lambda_L` equal to `lambda_H`.
//' @param f Sampling fraction.
//' @param time_scale_sd Standard deviation of the lognormal prior on the
//'   time-scale factor.
//' @param method,atol,rtol odeint stepper and tolerances.
//' @param max_z,tol,truncate Passed to the likelihood.
//' @param use_cache,check_cache Caching of partial likelihoods, and a check
//'   of cached against full evaluations.
//' @param verbose Print progress.
//' @param print_every Print a progress line every `print_every` iterations.
//' @param ess_burnin Fraction of the retained samples discarded before
//'   computing the effective sample sizes shown in the progress lines.
//' @param progress_fn `NULL` or an R function `f(trace, stands, it, n_iter)`
//'   called every `print_every` iterations with the samples obtained so far
//'   (used for progress plots). It must catch its own errors and interrupts
//'   and return `"ok"`, `"error"` (progress calls are then switched off) or
//'   `"interrupt"` (the sampler stops and returns its samples).
//' @return A list with the trace, sampled lowstands, acceptance rates and
//'   evaluation counts.
//' @keywords internal
// [[Rcpp::export]]
List rjmcmc_envidivK_cpp(IntegerMatrix edge, NumericVector ages_obs, int n_tip, int K, int occ_mode,
                         NumericVector init, NumericVector init_z,
                         NumericVector init_rise, NumericVector init_drop,
                         NumericVector move_probs,
                         NumericVector rate_bounds, NumericVector sigma_bounds,
                         NumericVector r_bounds, NumericVector shape_bounds,
                         NumericVector shift_scales,
                         double rate_step, double sigma_step, double r_step, double ts_step,
                         double shape_step, double occ_step,
                         double birth_sd, double birth_unif, double dur_min,
                         int n_iter, int thin, bool prior_only, bool tie_lambda,
                         double f, double time_scale_sd,
                         std::string method, double atol, double rtol,
                         double max_z, double tol, bool truncate,
                         bool use_cache, bool check_cache,
                         bool verbose = true, int print_every = 10000,
                         double ess_burnin = 0.2,
                         Nullable<Function> progress_fn = R_NilValue) {
  RNGScope rng;
  auto t_start = std::chrono::steady_clock::now();
  auto elapsed = [&]() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
  };
  Solver solver(method, atol, rtol);
  vec aobs = as<vec>(ages_obs);
  int nn = aobs.size();
  double T_obs = aobs[n_tip];
  vec node_obs;
  for (int v = n_tip + 1; v < nn; ++v) node_obs.push_back(aobs[v]);
  TreeLikK tl(edge, aobs, n_tip, f, max_z, tol, truncate);
  TreeLikK tl_full(edge, aobs, n_tip, f, max_z, tol, truncate);
  double max_cache_err = 0.0;

  St s;
  s.mu = init["mu"]; s.lH = init["lambda_H"]; s.lL = init["lambda_L"]; s.al = init["alpha"];
  s.shape = init["shape"]; s.sigma = init["sigma"]; s.rd = init["r_drop"]; s.ru = init["r_rise"];
  s.ts = init["time_scale"]; s.p = init["p"];
  s.z = as<vec>(init_z);
  s.rise = as<vec>(init_rise); s.drop = as<vec>(init_drop);

  vec mp = as<vec>(move_probs);
  double p_b = mp[6], p_d = mp[7];
  vec cum(mp.size());
  std::partial_sum(mp.begin(), mp.end(), cum.begin());
  vec scales = as<vec>(shift_scales);

  vec age(nn);
  auto loglik = [&](const St& q, double t_valid) -> double {
    if (prior_only) return 0.0;
    for (int i = 0; i < nn; ++i) age[i] = aobs[i] / q.ts;
    Model M = make_model(q.mu, q.lH, tie_lambda ? q.lH : q.lL, q.al, q.shape, f,
                         pi_of(q, K, occ_mode), q.rise, q.drop, solver);
    double ll = tl.eval(M, age, q.sigma, use_cache ? t_valid : NEG_INF);
    if (check_cache) {
      double full = tl_full.eval(M, age, q.sigma, NEG_INF);
      tl_full.reject();
      if (std::isfinite(full) || std::isfinite(ll))
        max_cache_err = std::max(max_cache_err, std::fabs(full - ll));
    }
    return ll;
  };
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
  auto in_b = [](double x, const NumericVector& b) { return x >= b[0] && x <= b[1]; };
  auto log_prior_occ = [&](const St& q) {              // in the sampled coordinates
    if (occ_mode == 0) return std::log(q.p) + std::log(1.0 - q.p);   // uniform p, logit walk
    vec pi = pi_of(q, K, occ_mode);
    double l = 0; for (double x : pi) l += std::log(x); return l;    // flat Dirichlet, log-ratio walk
  };

  double ll = loglik(s, NEG_INF);
  if (!prior_only) tl.accept();

  int n_out = n_iter / thin;
  int ncol = 13 + K;
  NumericMatrix trace(n_out, ncol);
  CharacterVector cn = CharacterVector::create("iter", "loglik", "J", "mu", "lambda_H", "lambda_L",
                                               "alpha", "shape", "sigma", "r_drop", "r_rise",
                                               "time_scale", "p");
  for (int m = 1; m <= K; ++m) cn.push_back("pi_" + std::to_string(m));
  colnames(trace) = cn;
  List stand_samples(n_out);
  vec acc(mp.size(), 0.0), tried(mp.size(), 0.0);
  long n_eval = 0, n_eval_partial = 0;
  long acc_int = 0, tried_int = 0;     // acceptance since the last progress line
  if (verbose) {
    Rcpp::Rcout << "RJ-MCMC, extended envidiv model: K = " << K << ", "
                << (occ_mode == 0 ? "occupancy p" : "free occupancy") << ", "
                << n_tip << " tips, " << n_iter << " iterations"
                << (prior_only ? " (prior only)" : "") << "\n"
                << "Columns: iteration, time used / remaining, log-likelihood, number of "
                << "lowstands J, acceptance since the previous line, lowest ESS "
                << "(batch means, after discarding " << (int)std::round(100 * ess_burnin)
                << "% of the samples)\n";
    R_FlushConsole();
  }

  bool interrupted = false;
  int n_iter_done = n_iter;
  bool plot_on = progress_fn.isNotNull();
  for (int it = 1; it <= n_iter; ++it) {
    double u = unif() * cum.back();
    int mv = 0; while (mv < (int)cum.size() - 1 && u > cum[mv]) ++mv;
    tried[mv] += 1;
    int J = s.rise.size();
    double T = T_obs / s.ts, L = low_time(s.rise, s.drop);
    bool evaluated = false;
    St q = s;
    double ll_new = ll, log_a = NEG_INF;

    switch (mv) {
      case 0: {                                          // rates
        static const int tied_idx[3] = {0, 1, 3};
        int k = tie_lambda ? tied_idx[unif_int(3)] : unif_int(4);
        double* p = (k == 0) ? &q.mu : (k == 1) ? &q.lH : (k == 2) ? &q.lL : &q.al;
        *p *= std::exp(norm() * rate_step);
        if (in_b(*p, rate_bounds)) { ll_new = loglik(q, NEG_INF); evaluated = true; log_a = ll_new - ll; }
        break;
      }
      case 1: {                                          // sigma
        q.sigma *= std::exp(norm() * sigma_step);
        if (in_b(q.sigma, sigma_bounds)) { ll_new = loglik(q, NEG_INF); evaluated = true; log_a = ll_new - ll; }
        break;
      }
      case 2: case 3: {                                  // r_drop, r_rise (prior only)
        double& r = (mv == 2) ? q.rd : q.ru;
        r *= std::exp(norm() * r_step);
        if (in_b(r, r_bounds))
          log_a = log_prior_water(J, L, T, q.rd, q.ru) - log_prior_water(J, L, T, s.rd, s.ru);
        break;
      }
      case 4: {                                          // shift one boundary
        if (J == 0) break;
        int j = unif_int(J);
        bool is_rise = unif() < 0.5;
        double sc = scales[unif_int(scales.size())];
        double& x = is_rise ? q.rise[j] : q.drop[j];
        double old = x;
        x += norm() * sc;
        if (valid_stands(q.rise, q.drop, T)) {
          // the completion hazard depends on the time since the drop, so a
          // drop shift changes the whole lowstand: invalidate from its rise
          double t_valid = is_rise ? std::min(old, x) : q.rise[j];
          ll_new = loglik(q, t_valid); evaluated = true; ++n_eval_partial;
          log_a = ll_new - ll + log_prior_water(J, low_time(q.rise, q.drop), T, s.rd, s.ru)
                  - log_prior_water(J, L, T, s.rd, s.ru);
        }
        break;
      }
      case 5: {                                          // shift a whole lowstand
        if (J == 0) break;
        int j = unif_int(J);
        double d = norm() * scales[unif_int(scales.size())];
        double old = q.rise[j];
        q.rise[j] += d; q.drop[j] += d;
        if (valid_stands(q.rise, q.drop, T)) {
          ll_new = loglik(q, std::min(old, q.rise[j])); evaluated = true; ++n_eval_partial;
          log_a = ll_new - ll;
        }
        break;
      }
      case 6: {                                          // birth
        double a = (unif() < birth_unif) ? unif() * T
                 : node_obs[unif_int(node_obs.size())] / s.ts + norm() * birth_sd;
        double d = std::exp(std::log(dur_min) + unif() * (std::log(T) - std::log(dur_min)));
        double r0 = a - d;
        size_t pos = std::upper_bound(q.rise.begin(), q.rise.end(), r0) - q.rise.begin();
        q.rise.insert(q.rise.begin() + pos, r0); q.drop.insert(q.drop.begin() + pos, a);
        if (valid_stands(q.rise, q.drop, T)) {
          ll_new = loglik(q, r0); evaluated = true; ++n_eval_partial;
          log_a = ll_new - ll + log_prior_water(J + 1, L + d, T, s.rd, s.ru) - log_prior_water(J, L, T, s.rd, s.ru)
                  + std::log(p_d / (J + 1)) - (std::log(p_b) + log_q_drop(a, s.ts, T) + log_q_dur(d, T));
        }
        break;
      }
      case 7: {                                          // death
        if (J == 0) break;
        int j = unif_int(J);
        double a = q.drop[j], d = q.drop[j] - q.rise[j], r0 = q.rise[j];
        q.rise.erase(q.rise.begin() + j); q.drop.erase(q.drop.begin() + j);
        ll_new = loglik(q, r0); evaluated = true; ++n_eval_partial;
        log_a = ll_new - ll + log_prior_water(J - 1, L - d, T, s.rd, s.ru) - log_prior_water(J, L, T, s.rd, s.ru)
                + (std::log(p_b) + log_q_drop(a, s.ts, T) + log_q_dur(d, T)) - std::log(p_d / J);
        break;
      }
      case 8: {                                          // time scale
        q.ts *= std::exp(norm() * ts_step);
        double Tn = T_obs / q.ts;
        if (J == 0 || q.drop.back() < Tn) {
          ll_new = loglik(q, NEG_INF); evaluated = true;
          log_a = ll_new - ll - (std::log(q.ts) * std::log(q.ts) - std::log(s.ts) * std::log(s.ts)) /
                  (2.0 * time_scale_sd * time_scale_sd)
                  + log_prior_water(J, L, Tn, s.rd, s.ru) - log_prior_water(J, L, T, s.rd, s.ru);
        }
        break;
      }
      case 9: {                                          // completion shape
        q.shape *= std::exp(norm() * shape_step);
        if (in_b(q.shape, shape_bounds)) { ll_new = loglik(q, NEG_INF); evaluated = true; log_a = ll_new - ll; }
        break;
      }
      case 10: {                                         // occupancy
        if (occ_mode == 0) {
          double lg = std::log(q.p / (1.0 - q.p)) + norm() * occ_step;
          q.p = 1.0 / (1.0 + std::exp(-lg));
          if (!(q.p > 0 && q.p < 1)) break;
        } else {
          q.z[unif_int(K - 1)] += norm() * occ_step;
        }
        ll_new = loglik(q, NEG_INF); evaluated = true;
        log_a = ll_new - ll + log_prior_occ(q) - log_prior_occ(s);
        break;
      }
    }
    if (evaluated) ++n_eval;
    bool accept = std::isfinite(log_a) && std::log(unif()) < log_a;
    ++tried_int;
    if (accept) {
      s = q; ll = ll_new; acc[mv] += 1; ++acc_int;
      if (evaluated && !prior_only) tl.accept();
    } else if (evaluated && !prior_only) {
      tl.reject();
    }
    if (it % thin == 0) {
      int i = it / thin - 1;
      vec pi = pi_of(s, K, occ_mode);
      double row[13] = {(double)it, ll, (double)s.rise.size(), s.mu, s.lH, tie_lambda ? s.lH : s.lL,
                        s.al, s.shape, s.sigma, s.rd, s.ru, s.ts,
                        occ_mode == 0 ? s.p : NA_REAL};
      for (int c = 0; c < 13; ++c) trace(i, c) = row[c];
      for (int m = 0; m < K; ++m) trace(i, 13 + m) = pi[m];
      stand_samples[i] = List::create(_["rise"] = wrap(s.rise), _["drop"] = wrap(s.drop));
    }
    if (it % 100 == 0 && interrupt_pending()) { interrupted = true; n_iter_done = it; break; }
    if (verbose && (it % print_every == 0 || it == n_iter)) {
      int n_done = it / thin;                       // retained samples so far
      int i0 = (int)std::floor(ess_burnin * n_done);
      double min_ess = R_PosInf; std::string min_var = "-";
      for (int c = 1; c < ncol; ++c) {
        if (c == 12 && occ_mode != 0) continue;     // p is NA with free occupancy
        double e = ess_batch_means(trace, c, i0, n_done);
        if (std::isfinite(e) && e < min_ess) { min_ess = e; min_var = Rcpp::as<std::string>(cn[c]); }
      }
      double secs = elapsed();
      std::ostringstream o;
      o << "iter " << it << "/" << n_iter << " (" << (int)std::floor(100.0 * it / n_iter) << "%)"
        << " | " << fmt_time(secs) << " / " << fmt_time(secs / it * (n_iter - it))
        << " | logL " << std::fixed << std::setprecision(2) << ll
        << " | J " << s.rise.size()
        << " | acc " << std::setprecision(3) << (tried_int ? (double)acc_int / tried_int : 0.0)
        << " | min ESS ";
      if (std::isfinite(min_ess)) o << std::setprecision(0) << min_ess << " (" << min_var << ")";
      else o << "-";
      Rcpp::Rcout << o.str() << "\n";
      R_FlushConsole();
      acc_int = 0; tried_int = 0;
    }
    if (plot_on && (it % print_every == 0 || it == n_iter)) {
      int n_done = it / thin;
      List ss(n_done);
      for (int i = 0; i < n_done; ++i) ss[i] = stand_samples[i];
      try {
        Function fn(progress_fn.get());
        // the R function catches its own errors and interrupts and returns
        // "ok", "error" or "interrupt"
        std::string res = as<std::string>(fn(head_rows(trace, n_done), ss, it, n_iter));
        if (res == "interrupt") { interrupted = true; n_iter_done = it; break; }
        if (res == "error") plot_on = false;
      } catch (Rcpp::internal::InterruptedException&) {
        interrupted = true; n_iter_done = it; break;
      } catch (std::exception& e) {
        Rcpp::warning(std::string("progress plot failed and is switched off: ") + e.what());
        plot_on = false;
      }
    }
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
  acc_rate.names() = CharacterVector::create("rates", "sigma", "r_drop", "r_rise", "shift",
                                             "shift_stand", "birth", "death", "ts", "shape",
                                             "occupancy");
  return List::create(_["trace"] = trace, _["stands"] = stand_samples, _["acceptance"] = acc_rate,
                      _["T"] = T_obs, _["n_eval"] = (double)n_eval,
                      _["n_eval_partial"] = (double)n_eval_partial, _["max_cache_err"] = max_cache_err,
                      _["interrupted"] = interrupted, _["n_iter_done"] = n_iter_done);
}
