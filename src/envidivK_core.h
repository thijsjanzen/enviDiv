#ifndef ENVIDIVK_CORE_H
#define ENVIDIVK_CORE_H
// envidivK_core.h -- likelihood machinery of the extended envidiv model,
// shared by envidivK_loglik.cpp and envidivK_rjmcmc.cpp.
//
// Likelihood of the extended envidiv model: K basins, occupancy distribution
// pi at a drop, protracted (Weibull) completion, sampling fraction f, exact
// pump nodes (sigma = 0).
//
// Lineage types: H (high water), and in a lowstand an m-complex (m = 1..K
// populations; m = 1 is a single-basin species S). Per population: extinction
// mu, sympatric speciation lambda_L, completion alpha(tau) (m >= 2),
// tau = drop age - age.
//
//   E_1 = E_S (closed form), for m >= 2:
//   E_m' = m (mu + lambda_L E_S^2 + alpha E_S) E_{m-1} - m c E_m,
//   c = mu + lambda_L + alpha.
//   rho_m = D_m / D_S (rho_1 = 1):
//   rho_m' = -(m c + g) rho_m + m mu rho_{m-1}
//            + m lambda_L (2 E_S E_{m-1} + E_S^2 rho_{m-1})
//            + m alpha (E_{m-1} + E_S rho_{m-1}),   g = d log D_S / ds.
//   Rise: E_m = E_H, rho_m = 1. Drop: D_H = D_S sum_m pi_m rho_m,
//   E_H = sum_m pi_m E_m. Low-water node: rho_m = m E_{m-1}.
//
// Clusters: an m-complex can produce up to m lineages that separate at the
// drop age a, i.e. a caterpillar of nodes at a with leaves X_0 (separated
// first), ..., X_{k-1}; X_{k-2}, X_{k-1} form the innermost cherry. For the
// suffix C_i = {X_i, ..., X_{k-1}} let Pt_m^(i) be the density that an
// m-complex produces C_i, scaled by prod_{X in C_i} D_S^X. With n_i = k - i:
//   Pt_m' = -Pt_m (n_i g + m c) + m mu Pt_{m-1}
//           + m alpha (E_S Pt_{m-1} + R/2) + m lambda_L (E_S^2 Pt_{m-1} + E_S R),
//   R = Pt_{m-1}^(i+1) (non-cherry) or rho^A_{m-1} + rho^B_{m-1} (cherry),
//   Pt_1 = 0 for suffixes of two or more leaves. Each node of the cluster
//   carries the orientation factor 1/2. A suffix starts when its last leaf
//   starts; if that leaf has its first node inside the lowstand (at x) and is
//   the separated leaf of the suffix, Pt jumps by (m/2) R(x) (point mass:
//   sympatric separation with both c1 and c2 observed).
//   Result: D_H(a) = prod_X D_S^X(a) sum_m pi_m Pt_m^(0)(a).
// With K = 2, pi = (0, 1) and k = 1 this is the original envidiv model.
//
#include <Rcpp.h>
#include <boost/numeric/odeint.hpp>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <limits>
#include <functional>
#include <array>
using namespace Rcpp;
namespace odeint = boost::numeric::odeint;

namespace {

using vec = std::vector<double>;
const double NEG_INF = -std::numeric_limits<double>::infinity();
const double BTOL = 1e-9;
const double ALPHA_CAP = 1e3;   // cap on the completion hazard (per Myr)

inline double gfun(double r, double dt) {
  return std::fabs(r * dt) < 1e-12 ? dt : std::expm1(r * dt) / r;
}
inline double prop_F(double F0, double l, double m, double dt) {
  double r = l - m;
  return F0 * std::exp(r * dt) / (1.0 + l * F0 * gfun(r, dt));
}
inline double prop_logD(double F0, double l, double m, double dt) {
  double r = l - m;
  return r * dt - 2.0 * std::log1p(l * F0 * gfun(r, dt));
}

struct Solver {
  int method; double atol, rtol;
  Solver(const std::string& m, double a, double r) : atol(a), rtol(r) {
    if (m == "odeint::runge_kutta_cash_karp54") method = 0;
    else if (m == "odeint::runge_kutta_fehlberg78") method = 1;
    else if (m == "odeint::runge_kutta_dopri5") method = 2;
    else if (m == "odeint::bulirsch_stoer") method = 3;
    else stop("unknown method: " + m);
  }
  template <class Sys>
  void run(const Sys& sys, vec& x, double t0, double t1) const {
    if (!(t1 > t0) || x.empty()) return;
    double dt = 0.1 * (t1 - t0);
    switch (method) {
      case 0: odeint::integrate_adaptive(odeint::make_controlled<odeint::runge_kutta_cash_karp54<vec>>(atol, rtol), sys, x, t0, t1, dt); break;
      case 1: odeint::integrate_adaptive(odeint::make_controlled<odeint::runge_kutta_fehlberg78<vec>>(atol, rtol), sys, x, t0, t1, dt); break;
      case 2: odeint::integrate_adaptive(odeint::make_controlled<odeint::runge_kutta_dopri5<vec>>(atol, rtol), sys, x, t0, t1, dt); break;
      default: { odeint::bulirsch_stoer<vec> st(atol, rtol); odeint::integrate_adaptive(st, sys, x, t0, t1, dt); }
    }
  }
};

struct Model {
  double mu, lH, lL, al, shape, f;
  int K;
  vec pi;                                   // pi[m], m = 1..K (pi[0] unused)
  vec rise, drop;
  Solver solver;
  vec F_rise, F_drop, cross_LD;
  std::vector<vec> E_drop, cross_rho;      // [stand][m], m = 1..K

  // Propagators inside lowstands. All quantities integrated inside a
  // lowstand are linear in the branch states, with coefficients that depend
  // only on age, and branches and clusters start and end only at node ages,
  // the rise or the drop. For every lowstand the propagators between
  // consecutive such ages are integrated once (lazily) and reused:
  //   branch:  rho(t_{i+1}) = Phi_i rho(t_i) + psi_i            (d = K - 1)
  //   cherry:  Pt(t_{i+1}) = PsiP_i Pt(t_i) + X_i (rho^A + rho^B)(t_i) + omP_i
  //            (the daughters' rho follow the branch propagator)
  struct StandProp {
    bool built = false;
    vec t;                          // event ages
    std::vector<vec> E;             // E_2..E_K at t[i]
    std::vector<vec> Phi, psi, PsiP, X, omP;
    // three-daughter clusters (outer suffix Pt0 over leaves X0, X1, X2):
    // Pt0(t_{i+1}) = Psi3_i Pt0 + Y_i Pt1 + Z_i (rho^1 + rho^2) + om3_i (at t_i)
    bool built3 = false;
    std::vector<vec> Psi3, Y, Z, om3;
  };
  bool use_prop = true;
  vec node_ages;                    // sorted true ages of the internal nodes
  mutable std::vector<StandProp> sp;

  Model(const Solver& s) : solver(s) {}

  int stand_of(double s) const {
    for (size_t j = 0; j < rise.size(); ++j)
      if (s > rise[j] + BTOL && s < drop[j] - BTOL) return (int)j;
    return -1;
  }
  // completion hazard alpha k (alpha tau)^(k - 1), tau = time since the drop,
  // capped at ALPHA_CAP: beyond that completion is effectively instantaneous
  // on the time scale of lowstands, and the cap keeps the ODEs non-stiff
  double alpha(int j, double s) const {
    if (shape == 1.0) return std::min(al, ALPHA_CAP);
    double tau = drop[j] - s;
    if (tau <= 0) return 0.0;
    return std::min(al * shape * std::pow(al * tau, shape - 1.0), ALPHA_CAP);
  }
  double FH_at(double s) const {
    double F0 = f, s0 = 0.0;
    // ages within BTOL below a drop count as above it (consistent with stand_of)
    for (size_t j = 0; j < drop.size(); ++j) if (drop[j] <= s + BTOL) { F0 = F_drop[j]; s0 = drop[j]; }
    return prop_F(F0, lH, mu, s - s0);
  }
  double FS(int j, double s) const { return prop_F(F_rise[j], lL, mu, s - rise[j]); }
  double LDs(int j, double s0, double s1) const { return prop_logD(FS(j, s0), lL, mu, s1 - s0); }
  double LDh(double s0, double s1) const { return prop_logD(FH_at(s0), lH, mu, s1 - s0); }
};

// ODE inside lowstand j for E_2..E_K and the rho vectors of `nleaf` branches:
// x = [E_2..E_K, (rho_2..rho_K) x nleaf]. Inactive branches are skipped.
struct LowSys {
  const Model* M; int j; int nleaf; const std::vector<char>* active;
  void operator()(const vec& x, vec& dx, double s) const {
    int K = M->K, d = K - 1;
    double ES = 1.0 - M->FS(j, s), a = M->alpha(j, s);
    double mu = M->mu, lL = M->lL, c = mu + lL + a, g = -(lL + mu) + 2.0 * lL * ES;
    for (int m = 2; m <= K; ++m) {
      double Em1 = (m == 2) ? ES : x[m - 3];
      dx[m - 2] = m * (mu + lL * ES * ES + a * ES) * Em1 - m * c * x[m - 2];
    }
    for (int b = 0; b < nleaf; ++b) {
      int o = d + b * d;
      if (active && !(*active)[b]) { for (int m = 2; m <= K; ++m) dx[o + m - 2] = 0.0; continue; }
      for (int m = 2; m <= K; ++m) {
        double Em1 = (m == 2) ? ES : x[m - 3];
        double rm1 = (m == 2) ? 1.0 : x[o + m - 3];
        double rm = x[o + m - 2];
        dx[o + m - 2] = -(m * c + g) * rm + m * mu * rm1 + m * lL * (2.0 * ES * Em1 + ES * ES * rm1)
                        + m * a * (Em1 + ES * rm1);
      }
    }
  }
};

const int KMAX = 8;     // largest number of basins supported

// branch state; fixed-size arrays so that copying a state does not allocate
struct State {
  double logD = 0.0;
  bool low = false;
  double s = 0.0;
  std::array<double, KMAX + 1> rho, E;    // index m = 1..K; rho[1] = 1, E[1] = E_S
};

State new_state(int K) { State st; st.rho.fill(1.0); st.E.fill(0.0); return st; }

void setup(Model& M) {
  M.sp.assign(M.rise.size(), Model::StandProp());
  int K = M.K, J = M.rise.size();
  M.F_rise.assign(J, 1.0); M.F_drop.assign(J, 1.0); M.cross_LD.assign(J, 0.0);
  M.E_drop.assign(J, vec(K + 1, 0.0)); M.cross_rho.assign(J, vec(K + 1, 1.0));
  for (int j = 0; j < J; ++j) {
    M.F_rise[j] = M.FH_at(M.rise[j]);               // uses F_drop of younger stands only
    double EH = 1.0 - M.F_rise[j];
    vec x(2 * (K - 1), 1.0);
    for (int m = 2; m <= K; ++m) x[m - 2] = EH;
    LowSys sys{&M, j, 1, nullptr};
    M.solver.run(sys, x, M.rise[j], M.drop[j]);
    double ES = 1.0 - M.FS(j, M.drop[j]);
    M.E_drop[j][1] = ES;
    double EHd = M.pi[1] * ES;
    for (int m = 2; m <= K; ++m) {
      M.E_drop[j][m] = x[m - 2]; M.cross_rho[j][m] = x[K - 1 + m - 2];
      EHd += M.pi[m] * x[m - 2];
    }
    M.F_drop[j] = 1.0 - EHd;
    M.cross_LD[j] = M.LDs(j, M.rise[j], M.drop[j]);
  }
}

State prop_low_ode(const Model& M, int j, double s0, double s1, State st) {
  if (s1 <= s0) return st;
  int K = M.K;
  bool from_rise = s0 <= M.rise[j] + 1e-12, all_one = true;
  for (int m = 2; m <= K; ++m) if (std::fabs(st.rho[m] - 1.0) > 1e-15) all_one = false;
  if (from_rise && all_one && s1 >= M.drop[j] - 1e-12) {
    for (int m = 2; m <= K; ++m) { st.rho[m] = M.cross_rho[j][m]; st.E[m] = M.E_drop[j][m]; }
    st.logD += M.cross_LD[j];
  } else {
    vec x(2 * (K - 1));
    for (int m = 2; m <= K; ++m) { x[m - 2] = st.E[m]; x[K - 1 + m - 2] = st.rho[m]; }
    LowSys sys{&M, j, 1, nullptr};
    M.solver.run(sys, x, s0, s1);
    for (int m = 2; m <= K; ++m) { st.E[m] = x[m - 2]; st.rho[m] = x[K - 1 + m - 2]; }
    st.logD += M.LDs(j, s0, s1);
  }
  st.E[1] = 1.0 - M.FS(j, s1);
  st.low = true; st.s = s1;
  return st;
}

// right-hand side of the propagator system inside lowstand j. With d = K - 1:
// z = [E_2..E_K (d), Phi (d x d), psi (d), PsiP (d x d), X (d x d), omP (d)].
// Branch:  rho' = A rho + b; cherry: Pt' = A_P Pt + C (rho^A + rho^B) + b_P.
// A, A_P and C are lower bidiagonal (C only below the diagonal), so all
// products are written out explicitly.
struct PropSys {
  const Model* M; int j; bool with3 = false;
  void operator()(const vec& z, vec& dz, double s) const {
    int K = M->K, d = K - 1;
    double ES = 1.0 - M->FS(j, s), a = M->alpha(j, s);
    double mu = M->mu, lL = M->lL, c = mu + lL + a, g = -(lL + mu) + 2.0 * lL * ES;
    const double* E = &z[0];
    const double* Phi = &z[d];
    const double* psi = &z[d + d * d];
    const double* PsiP = &z[2 * d + d * d];
    const double* X = &z[2 * d + 2 * d * d];
    const double* omP = &z[2 * d + 3 * d * d];
    double* dE = &dz[0];
    double* dPhi = &dz[d];
    double* dpsi = &dz[d + d * d];
    double* dPsiP = &dz[2 * d + d * d];
    double* dX = &dz[2 * d + 2 * d * d];
    double* domP = &dz[2 * d + 3 * d * d];
    double diag[8], sub[8], diagP[8], subP[8], cR[8], b[8], bP[8];
    for (int r = 0; r < d; ++r) {
      int m = r + 2;
      double Em1 = (m == 2) ? ES : E[r - 1];
      dE[r] = m * (mu + lL * ES * ES + a * ES) * Em1 - m * c * E[r];
      double cpl = m * mu + m * lL * ES * ES + m * a * ES;   // coefficient of rho_{m-1} and Pt_{m-1}
      diag[r] = -(m * c + g);
      sub[r] = (m >= 3) ? cpl : 0.0;
      b[r] = m * lL * 2.0 * ES * Em1 + m * a * Em1 + (m == 2 ? cpl : 0.0);
      diagP[r] = -(2.0 * g + m * c);
      subP[r] = (m >= 3) ? cpl : 0.0;
      double cr = 0.5 * m * a + m * lL * ES;                 // coefficient of rho^A_{m-1} + rho^B_{m-1}
      cR[r] = (m >= 3) ? cr : 0.0;
      bP[r] = (m == 2) ? 2.0 * cr : 0.0;                     // rho_1 = 1 for both daughters
    }
    for (int r = 0; r < d; ++r) {
      for (int q = 0; q < d; ++q) {
        double ph = diag[r] * Phi[r * d + q] + (r > 0 ? sub[r] * Phi[(r - 1) * d + q] : 0.0);
        dPhi[r * d + q] = ph;
        dPsiP[r * d + q] = diagP[r] * PsiP[r * d + q] + (r > 0 ? subP[r] * PsiP[(r - 1) * d + q] : 0.0);
        // X' = A_P X + C Phi, with C[r][r-1] = cR[r]
        dX[r * d + q] = diagP[r] * X[r * d + q] + (r > 0 ? subP[r] * X[(r - 1) * d + q] : 0.0)
                        + (r > 0 ? cR[r] * Phi[(r - 1) * d + q] : 0.0);
      }
      dpsi[r] = diag[r] * psi[r] + (r > 0 ? sub[r] * psi[r - 1] : 0.0) + b[r];
      // omP' = A_P omP + C (2 psi) + b_P
      domP[r] = diagP[r] * omP[r] + (r > 0 ? subP[r] * omP[r - 1] : 0.0)
                + (r > 0 ? cR[r] * 2.0 * psi[r - 1] : 0.0) + bP[r];
    }
    if (!with3) return;
    // outer suffix of a three-daughter cluster: scaling by three daughters,
    // A3 = diag(-(3g + m c)) + sub(cpl), coupling C3[r][r-1] = cR[r] to Pt1
    int b3 = 3 * d + 3 * d * d;
    const double* Psi3 = &z[b3];
    const double* Y = &z[b3 + d * d];
    const double* Z = &z[b3 + 2 * d * d];
    const double* om3 = &z[b3 + 3 * d * d];
    double* dPsi3 = &dz[b3];
    double* dY = &dz[b3 + d * d];
    double* dZ = &dz[b3 + 2 * d * d];
    double* dom3 = &dz[b3 + 3 * d * d];
    for (int r = 0; r < d; ++r) {
      int m = r + 2;
      double diag3 = -(3.0 * g + m * c);
      for (int q = 0; q < d; ++q) {
        dPsi3[r * d + q] = diag3 * Psi3[r * d + q] + (r > 0 ? subP[r] * Psi3[(r - 1) * d + q] : 0.0);
        dY[r * d + q] = diag3 * Y[r * d + q] + (r > 0 ? subP[r] * Y[(r - 1) * d + q] + cR[r] * PsiP[(r - 1) * d + q] : 0.0);
        dZ[r * d + q] = diag3 * Z[r * d + q] + (r > 0 ? subP[r] * Z[(r - 1) * d + q] + cR[r] * X[(r - 1) * d + q] : 0.0);
      }
      dom3[r] = diag3 * om3[r] + (r > 0 ? subP[r] * om3[r - 1] + cR[r] * omP[r - 1] : 0.0);
    }
  }
};

// Propagators of lowstand j, built at most once per evaluation. The base
// blocks are always integrated with the base system, so that their values do
// not depend on whether a three-daughter cluster is evaluated first; the
// three-daughter blocks are added by a separate integration when needed.
const Model::StandProp& stand_prop(const Model& M, int j, bool need3 = false) {
  Model::StandProp& P = M.sp[j];
  if (P.built && (!need3 || P.built3)) return P;
  int K = M.K, d = K - 1;
  if (K > KMAX) stop("K > 8 is not supported");
  int o1 = d, o2 = d + d * d, o3 = 2 * d + d * d, o4 = 2 * d + 2 * d * d, o5 = 2 * d + 3 * d * d;
  int b3 = 3 * d + 3 * d * d;
  if (!P.built) {
    double a1 = M.rise[j], a2 = M.drop[j];
    P.t.clear(); P.t.push_back(a1);
    auto lo = std::upper_bound(M.node_ages.begin(), M.node_ages.end(), a1 + BTOL);
    for (auto it = lo; it != M.node_ages.end() && *it < a2 - BTOL; ++it)
      if (*it > P.t.back() + 1e-12) P.t.push_back(*it);
    P.t.push_back(a2);
    int n = P.t.size();
    P.E.assign(n, vec(d, 1.0 - M.F_rise[j]));
    P.Phi.assign(n - 1, vec()); P.psi.assign(n - 1, vec());
    P.PsiP.assign(n - 1, vec()); P.X.assign(n - 1, vec()); P.omP.assign(n - 1, vec());
    PropSys sys{&M, j, false};
    vec z(b3);
    for (int i = 0; i + 1 < n; ++i) {
      std::fill(z.begin(), z.end(), 0.0);
      for (int r = 0; r < d; ++r) { z[r] = P.E[i][r]; z[o1 + r * d + r] = 1.0; z[o3 + r * d + r] = 1.0; }
      M.solver.run(sys, z, P.t[i], P.t[i + 1]);
      P.E[i + 1].assign(z.begin(), z.begin() + d);
      P.Phi[i].assign(z.begin() + o1, z.begin() + o2);
      P.psi[i].assign(z.begin() + o2, z.begin() + o3);
      P.PsiP[i].assign(z.begin() + o3, z.begin() + o4);
      P.X[i].assign(z.begin() + o4, z.begin() + o5);
      P.omP[i].assign(z.begin() + o5, z.end());
    }
    P.built = true; P.built3 = false;
  }
  if (need3 && !P.built3) {
    int n = P.t.size();
    P.Psi3.assign(n - 1, vec()); P.Y.assign(n - 1, vec()); P.Z.assign(n - 1, vec()); P.om3.assign(n - 1, vec());
    PropSys sys{&M, j, true};
    vec z(b3 + 3 * d * d + d);
    for (int i = 0; i + 1 < n; ++i) {
      std::fill(z.begin(), z.end(), 0.0);
      for (int r = 0; r < d; ++r) {
        z[r] = P.E[i][r]; z[o1 + r * d + r] = 1.0; z[o3 + r * d + r] = 1.0; z[b3 + r * d + r] = 1.0;
      }
      M.solver.run(sys, z, P.t[i], P.t[i + 1]);
      P.Psi3[i].assign(z.begin() + b3, z.begin() + b3 + d * d);
      P.Y[i].assign(z.begin() + b3 + d * d, z.begin() + b3 + 2 * d * d);
      P.Z[i].assign(z.begin() + b3 + 2 * d * d, z.begin() + b3 + 3 * d * d);
      P.om3[i].assign(z.begin() + b3 + 3 * d * d, z.end());
    }
    P.built3 = true;
  }
  return P;
}

int event_index(const Model::StandProp& P, double s) {
  auto it = std::lower_bound(P.t.begin(), P.t.end(), s - 1e-9);
  if (it != P.t.end() && std::fabs(*it - s) < 1e-9) return it - P.t.begin();
  return -1;
}

// propagation of a low-water branch state within lowstand j
State prop_low(const Model& M, int j, double s0, double s1, State st) {
  if (s1 <= s0) return st;
  if (!M.use_prop) return prop_low_ode(M, j, s0, s1, st);
  int K = M.K, d = K - 1;
  const Model::StandProp& P = stand_prop(M, j);
  int i0 = event_index(P, s0), i1 = event_index(P, s1);
  if (i0 < 0 || i1 < 0) return prop_low_ode(M, j, s0, s1, st);
  vec r(d), r2(d);
  for (int m = 2; m <= K; ++m) r[m - 2] = st.rho[m];
  for (int i = i0; i < i1; ++i) {
    for (int a = 0; a < d; ++a) {
      double v = P.psi[i][a];
      for (int b = 0; b < d; ++b) v += P.Phi[i][a * d + b] * r[b];
      r2[a] = v;
    }
    r.swap(r2);
  }
  for (int m = 2; m <= K; ++m) { st.rho[m] = r[m - 2]; st.E[m] = P.E[i1][m - 2]; }
  st.logD += M.LDs(j, s0, s1);
  st.E[1] = 1.0 - M.FS(j, s1);
  st.low = true; st.s = s1;
  return st;
}

// propagate a branch from s_lo to s_hi; with stop_j >= 0 stop where the
// branch first lies inside lowstand stop_j
State prop_branch(const Model& M, double s_lo, double s_hi, State st, int stop_j = -1) {
  int K = M.K;
  double s = s_lo;
  int j = M.stand_of(s);
  while (true) {
    if (j < 0) {
      double nxt = s_hi; int jn = -1;
      for (size_t k = 0; k < M.rise.size(); ++k) {
        double r = M.rise[k];
        if (r >= s - BTOL && r < s_hi - BTOL && r < nxt) { nxt = r; jn = (int)k; }
      }
      if (nxt > s) st.logD += M.LDh(s, nxt);
      if (jn < 0) { st.s = s_hi; st.low = false; return st; }
      s = std::max(nxt, s); j = jn;
      double EH = 1.0 - M.FH_at(M.rise[j]);
      for (int m = 1; m <= K; ++m) { st.rho[m] = 1.0; st.E[m] = EH; }
      st.low = true;
      if (stop_j == j) { st.s = s; return st; }
    } else {
      if (stop_j == j) { st.s = s; return st; }
      double top = std::min(M.drop[j], s_hi);
      st = prop_low(M, j, s, top, st);
      s = top;
      if (s_hi < M.drop[j] - BTOL) { st.s = s; return st; }
      double sr = 0.0;
      for (int m = 1; m <= K; ++m) sr += M.pi[m] * (m == 1 ? 1.0 : st.rho[m]);
      st.logD += std::log(sr);
      st.low = false; j = -1;
      if (s >= s_hi - 1e-12) { st.s = s_hi; return st; }
    }
  }
}

// cluster below a pump node at drop age a of lowstand j; leaves in
// caterpillar order (leaves[0] separated first; the last two form the cherry)
State cluster_ode(const Model& M, int j, const std::vector<State>& leaves);

// cluster below a pump node; the common two-daughter case uses the cherry
// propagators, larger (nested) clusters integrate their own ODE system
State cluster3(const Model& M, int j, const std::vector<State>& leaves);

State cluster(const Model& M, int j, const std::vector<State>& leaves) {
  if (M.use_prop && leaves.size() == 3 && M.K >= 3) return cluster3(M, j, leaves);
  if (!M.use_prop || leaves.size() != 2) return cluster_ode(M, j, leaves);
  int K = M.K, d = K - 1;
  const Model::StandProp& P = stand_prop(M, j);
  double a1 = M.rise[j], a2 = M.drop[j];
  State A = leaves[0], B = leaves[1];
  double t0 = std::max(A.s, B.s);
  int it = event_index(P, t0), iA = event_index(P, A.s), iB = event_index(P, B.s);
  if (it < 0 || iA < 0 || iB < 0) return cluster_ode(M, j, leaves);
  double sA = A.s, sB = B.s;
  if (A.s < t0) A = prop_low(M, j, A.s, t0, A);
  if (B.s < t0) B = prop_low(M, j, B.s, t0, B);
  vec rA(d), rB(d), Pt(d), t1(d), t2(d), t3(d);
  for (int m = 2; m <= K; ++m) { rA[m - 2] = A.rho[m]; rB[m - 2] = B.rho[m]; }
  bool inside = t0 > a1 + 1e-12;
  for (int m = 2; m <= K; ++m) {                      // point mass at the start
    double J = 0.0;
    if (inside) {
      double ra = (m - 1 >= 2) ? A.rho[m - 1] : 1.0, rb = (m - 1 >= 2) ? B.rho[m - 1] : 1.0;
      if (std::fabs(sA - t0) < 1e-12) J += 0.5 * m * rb;
      if (std::fabs(sB - t0) < 1e-12) J += 0.5 * m * ra;
    }
    Pt[m - 2] = J;
  }
  int iend = P.t.size() - 1;
  for (int i = it; i < iend; ++i) {
    const vec &Phi = P.Phi[i], &psi = P.psi[i], &PsiP = P.PsiP[i], &X = P.X[i], &omP = P.omP[i];
    for (int r = 0; r < d; ++r) {
      double vP = omP[r], vA = psi[r], vB = psi[r];
      for (int q = 0; q < d; ++q) {
        vP += PsiP[r * d + q] * Pt[q] + X[r * d + q] * (rA[q] + rB[q]);
        vA += Phi[r * d + q] * rA[q];
        vB += Phi[r * d + q] * rB[q];
      }
      t1[r] = vP; t2[r] = vA; t3[r] = vB;
    }
    Pt.swap(t1); rA.swap(t2); rB.swap(t3);
  }
  double sumP = 0.0;
  for (int m = 2; m <= K; ++m) sumP += M.pi[m] * Pt[m - 2];
  State out = new_state(K);
  out.logD = (sumP > 0) ? std::log(sumP) : NEG_INF;
  out.logD += leaves[0].logD + M.LDs(j, sA, a2) + leaves[1].logD + M.LDs(j, sB, a2);
  double ES = 1.0 - M.FS(j, a2), EH = M.pi[1] * ES;
  for (int m = 2; m <= K; ++m) EH += M.pi[m] * P.E[iend][m - 2];
  out.E[1] = EH; out.low = false; out.s = a2;
  return out;
}

// three-daughter cluster (leaves[0] separated first, leaves[1..2] the cherry)
State cluster3(const Model& M, int j, const std::vector<State>& leaves) {
  int K = M.K, d = K - 1;
  const Model::StandProp& P = stand_prop(M, j, true);
  double a1 = M.rise[j], a2 = M.drop[j];
  double s0 = leaves[0].s, s1 = leaves[1].s, s2 = leaves[2].s;
  int i0 = event_index(P, s0), i1 = event_index(P, s1), i2 = event_index(P, s2);
  if (i0 < 0 || i1 < 0 || i2 < 0) return cluster_ode(M, j, leaves);
  double tc = std::max(s1, s2), tt = std::max(s0, tc);
  int ic = event_index(P, tc), itop = event_index(P, tt), iend = P.t.size() - 1;
  // daughters of the cherry, propagated to tc
  State L1 = (s1 < tc) ? prop_low(M, j, s1, tc, leaves[1]) : leaves[1];
  State L2 = (s2 < tc) ? prop_low(M, j, s2, tc, leaves[2]) : leaves[2];
  vec r1(d), r2(d), P1(d), P0(d, 0.0), n1(d), n2(d), nP1(d), nP0(d);
  for (int m = 2; m <= K; ++m) { r1[m - 2] = L1.rho[m]; r2[m - 2] = L2.rho[m]; }
  bool inside_c = tc > a1 + 1e-12;
  for (int m = 2; m <= K; ++m) {                      // cherry point mass
    double J = 0.0;
    if (inside_c) {
      double ra = (m - 1 >= 2) ? L1.rho[m - 1] : 1.0, rb = (m - 1 >= 2) ? L2.rho[m - 1] : 1.0;
      if (std::fabs(s1 - tc) < 1e-12) J += 0.5 * m * rb;
      if (std::fabs(s2 - tc) < 1e-12) J += 0.5 * m * ra;
    }
    P1[m - 2] = J;
  }
  bool top_active = false;
  for (int i = ic; i <= iend; ++i) {
    if (i == itop && !top_active) {
      // the outer suffix starts; point mass if leaf 0 starts here inside the lowstand
      top_active = true;
      if (std::fabs(s0 - tt) < 1e-12 && tt > a1 + 1e-12)
        for (int m = 2; m <= K; ++m) P0[m - 2] = 0.5 * m * ((m - 1 >= 2) ? P1[m - 3] : 0.0);
    }
    if (i == iend) break;
    const vec &Phi = P.Phi[i], &psi = P.psi[i], &PsiP = P.PsiP[i], &X = P.X[i], &omP = P.omP[i];
    for (int r = 0; r < d; ++r) {
      double vP = omP[r], va = psi[r], vb = psi[r], v0 = 0.0;
      for (int q = 0; q < d; ++q) {
        vP += PsiP[r * d + q] * P1[q] + X[r * d + q] * (r1[q] + r2[q]);
        va += Phi[r * d + q] * r1[q];
        vb += Phi[r * d + q] * r2[q];
      }
      if (top_active) {
        v0 = P.om3[i][r];
        for (int q = 0; q < d; ++q)
          v0 += P.Psi3[i][r * d + q] * P0[q] + P.Y[i][r * d + q] * P1[q] + P.Z[i][r * d + q] * (r1[q] + r2[q]);
      }
      nP1[r] = vP; n1[r] = va; n2[r] = vb; nP0[r] = v0;
    }
    P1.swap(nP1); r1.swap(n1); r2.swap(n2);
    if (top_active) P0.swap(nP0);
  }
  double sumP = 0.0;
  for (int m = 2; m <= K; ++m) sumP += M.pi[m] * P0[m - 2];
  State out = new_state(K);
  out.logD = (sumP > 0) ? std::log(sumP) : NEG_INF;
  for (int b = 0; b < 3; ++b) out.logD += leaves[b].logD + M.LDs(j, leaves[b].s, a2);
  double ES = 1.0 - M.FS(j, a2), EH = M.pi[1] * ES;
  for (int m = 2; m <= K; ++m) EH += M.pi[m] * P.E[iend][m - 2];
  out.E[1] = EH; out.low = false; out.s = a2;
  return out;
}

State cluster_ode(const Model& M, int j, const std::vector<State>& leaves) {
  int K = M.K, d = K - 1, k = leaves.size();
  double a1 = M.rise[j], a2 = M.drop[j];
  int nsuf = k - 1;                                   // suffix i = 0..k-2
  int off_P = d + k * d;
  vec x(off_P + nsuf * d, 0.0);
  std::vector<char> act_leaf(k, 0), act_suf(nsuf, 0);
  // start ages
  vec start(k);
  for (int b = 0; b < k; ++b) start[b] = leaves[b].s;
  vec ev(start); std::sort(ev.begin(), ev.end()); ev.erase(std::unique(ev.begin(), ev.end()), ev.end());
  // E at the first start
  int b0 = std::min_element(start.begin(), start.end()) - start.begin();
  for (int m = 2; m <= K; ++m) x[m - 2] = leaves[b0].E[m];
  double s_cur = ev[0];

  struct Sys {
    const Model* M; int j, k, nsuf, off_P;
    const std::vector<char>* al; const std::vector<char>* as;
    void operator()(const vec& x, vec& dx, double s) const {
      LowSys low{M, j, k, al};
      low(x, dx, s);
      int K = M->K, d = K - 1;
      double ES = 1.0 - M->FS(j, s), a = M->alpha(j, s);
      double mu = M->mu, lL = M->lL, c = mu + lL + a, g = -(lL + mu) + 2.0 * lL * ES;
      for (int i = 0; i < nsuf; ++i) {
        int o = off_P + i * d;
        if (!(*as)[i]) { for (int m = 2; m <= K; ++m) dx[o + m - 2] = 0.0; continue; }
        int n_i = k - i;
        for (int m = 2; m <= K; ++m) {
          double Pm = x[o + m - 2];
          double Pm1 = (m - 1 >= 2) ? x[o + m - 3] : 0.0;
          double R;
          if (i == nsuf - 1) {                        // cherry: leaves k-2, k-1
            int oA = d + (k - 2) * d, oB = d + (k - 1) * d;
            double rA = (m - 1 >= 2) ? x[oA + m - 3] : 1.0, rB = (m - 1 >= 2) ? x[oB + m - 3] : 1.0;
            R = rA + rB;
          } else {
            R = (m - 1 >= 2) ? x[off_P + (i + 1) * d + m - 3] : 0.0;
          }
          dx[o + m - 2] = -Pm * (n_i * g + m * c) + m * mu * Pm1
                          + m * a * (ES * Pm1 + 0.5 * R) + m * lL * (ES * ES * Pm1 + ES * R);
        }
      }
    }
  };
  Sys sys{&M, j, k, nsuf, off_P, &act_leaf, &act_suf};

  for (double t : ev) {
    if (t > s_cur) { M.solver.run(sys, x, s_cur, t); s_cur = t; }
    for (int b = 0; b < k; ++b) if (start[b] == t) {
      act_leaf[b] = 1;
      for (int m = 2; m <= K; ++m) x[d + b * d + m - 2] = leaves[b].rho[m];
    }
    bool inside = t > a1 + 1e-12;
    for (int i = nsuf - 1; i >= 0; --i) {
      if (act_suf[i]) continue;
      bool all = true;
      for (int b = i; b < k; ++b) if (!act_leaf[b]) all = false;
      if (!all) continue;
      act_suf[i] = 1;
      int o = off_P + i * d;
      for (int m = 2; m <= K; ++m) {
        double J = 0.0;
        if (inside) {
          if (i == nsuf - 1) {
            int A = k - 2, B = k - 1;
            double rA = (m - 1 >= 2) ? x[d + A * d + m - 3] : 1.0, rB = (m - 1 >= 2) ? x[d + B * d + m - 3] : 1.0;
            if (start[A] == t) J += 0.5 * m * rB;
            if (start[B] == t) J += 0.5 * m * rA;
          } else if (start[i] == t) {
            J = 0.5 * m * ((m - 1 >= 2) ? x[off_P + (i + 1) * d + m - 3] : 0.0);
          }
        }
        x[o + m - 2] = J;
      }
    }
  }
  if (a2 > s_cur) M.solver.run(sys, x, s_cur, a2);
  double sumP = 0.0;
  for (int m = 2; m <= K; ++m) sumP += M.pi[m] * x[off_P + m - 2];
  State out = new_state(K);
  out.logD = (sumP > 0) ? std::log(sumP) : NEG_INF;
  for (int b = 0; b < k; ++b) out.logD += leaves[b].logD + M.LDs(j, start[b], a2);
  double ES = 1.0 - M.FS(j, a2), EH = M.pi[1] * ES;
  for (int m = 2; m <= K; ++m) EH += M.pi[m] * x[m - 2];
  out.E[1] = EH; out.low = false; out.s = a2;
  return out;
}


// sum branch states over node labels (same age and water state)
bool sum_states(const std::vector<State>& v, State& out, int K) {
  if (v.empty()) return false;
  double mx = NEG_INF;
  for (auto& s : v) mx = std::max(mx, s.logD);
  out = v[0];
  if (!std::isfinite(mx)) { out.logD = mx; return true; }
  double tot = 0.0;
  for (auto& s : v) tot += std::exp(s.logD - mx);
  out.logD = mx + std::log(tot);
  if (v[0].low)
    for (int m = 2; m <= K; ++m) {
      double r = 0.0;
      for (auto& s : v) r += std::exp(s.logD - out.logD) * s.rho[m];
      out.rho[m] = r;
    }
  return true;
}

double lse(const vec& x) {
  double m = NEG_INF;
  for (double v : x) m = std::max(m, v);
  if (!std::isfinite(m)) return m;
  double s = 0;
  for (double v : x) s += std::exp(v - m);
  return m + std::log(s);
}

struct Label { double age; int j; double lw; };     // j = -1: regular node
struct Hyp { double age; int j; State st; };


// Build a Model from parameters and lowstands (rise, drop sorted by rise).
inline Model make_model(double mu, double lH, double lL, double al, double shape, double f,
                        const vec& pi_vec, const vec& rise, const vec& drop, const Solver& solver) {
  Model M(solver);
  M.mu = mu; M.lH = lH; M.lL = lL; M.al = al; M.shape = shape; M.f = f;
  M.K = pi_vec.size();
  M.pi.assign(M.K + 1, 0.0);
  for (int m = 1; m <= M.K; ++m) M.pi[m] = pi_vec[m - 1];
  M.rise = rise; M.drop = drop;
  setup(M);
  return M;
}

// ------------------------------------------------------------------------
// TreeLikK: tree structure (built once) and per-node partial likelihoods.
// Nodes whose age plus max_z * sigma lies below the lowest lowstand boundary
// changed by a move (t_valid) keep their cached results; a node's labels and
// clusters only involve its own subtree and drop ages within max_z * sigma.
class TreeLikK {
 public:
  int n_tip = 0, nn = 0, crown = 0;
  vec age_obs;
  std::vector<std::vector<int>> kids;
  std::vector<int> parent, post;
  double f = 1.0, max_z = 5.0, tol = 1e-6;
  bool truncate = false;
  std::vector<std::vector<Hyp>> cur, prop;
  std::vector<char> touched;
  bool have_cur = false;

  TreeLikK(const IntegerMatrix& edge, const vec& ages, int ntip, double f_, double max_z_,
           double tol_, bool truncate_)
    : n_tip(ntip), age_obs(ages), f(f_), max_z(max_z_), tol(tol_), truncate(truncate_) {
    nn = age_obs.size(); crown = n_tip;
    kids.assign(nn, {}); parent.assign(nn, -1);
    for (int r = 0; r < edge.nrow(); ++r) {
      kids[edge(r, 0) - 1].push_back(edge(r, 1) - 1);
      parent[edge(r, 1) - 1] = edge(r, 0) - 1;
    }
    std::function<void(int)> walk = [&](int v) {
      for (int k : kids[v]) if (k >= n_tip) walk(k);
      if (v != crown) post.push_back(v);
    };
    walk(crown);
    cur.assign(nn, {}); prop.assign(nn, {}); touched.assign(nn, 0);
  }

  void accept() {
    for (int v = 0; v < nn; ++v) if (touched[v]) std::swap(cur[v], prop[v]);
    std::fill(touched.begin(), touched.end(), 0);
    have_cur = true;
  }
  void reject() { std::fill(touched.begin(), touched.end(), 0); }

  // log-likelihood for true ages `age`; t_valid = -Inf forces a full evaluation
  double eval(Model& M, const vec& age, double sigma, double t_valid) {
    int K = M.K;
    // event ages for the lowstand propagators: internal node ages
    M.node_ages.assign(age.begin() + n_tip, age.end());
    std::sort(M.node_ages.begin(), M.node_ages.end());
    for (auto& P : M.sp) { P.built = false; P.built3 = false; }
    std::fill(touched.begin(), touched.end(), 0);
    double T = age[crown];
    if (M.stand_of(T) >= 0) return NEG_INF;
    State tip = new_state(K); tip.logD = std::log(f);
    tipv.assign(1, Hyp{0.0, -1, tip});
    double margin = max_z * sigma + 1e-6;
    for (int v : post) {
      if (have_cur && age[v] + margin < t_valid) continue;
      compute_node(M, age, sigma, v);
      touched[v] = 1;
    }
    double ll = 0.0;
    for (int k : kids[crown]) {
      std::vector<State> v2;
      for (auto& h : res(k)) if (h.age < T - 1e-12) v2.push_back(prop_branch(M, h.age, T, h.st));
      State s;
      if (!sum_states(v2, s, K)) return NEG_INF;
      ll += s.logD;
    }
    return ll - 2.0 * std::log(M.FH_at(T));
  }

 private:
  std::vector<Hyp> tipv;
  const std::vector<Hyp>& res(int v) const {
    if (v < n_tip) return tipv;
    return touched[v] ? prop[v] : cur[v];
  }

  std::vector<Label> labels(const Model& M, const vec& age, double sigma, int v) const {
    std::vector<Label> L;
    const vec& D = M.drop;
    double x = age[v];
    if (sigma <= 0) {
      int jj = -1;
      for (size_t j = 0; j < D.size(); ++j) if (std::fabs(D[j] - x) < tol) { jj = (int)j; break; }
      L.push_back({jj >= 0 ? D[jj] : x, jj, 0.0});
      return L;
    }
    L.push_back({x, -1, 0.0});
    double kid_max = 0.0;
    for (int k : kids[v]) kid_max = std::max(kid_max, age[k]);
    for (size_t j = 0; j < D.size(); ++j) {
      double a = D[j];
      if (std::fabs(x - a) >= max_z * sigma) continue;
      double lw = R::dnorm(x, a, sigma, 1);
      if (truncate) {
        double tr = std::min(age[parent[v]] - a, a - kid_max);
        if (tr <= 0 || std::fabs(x - a) > tr) continue;
        lw -= std::log(R::pnorm(tr / sigma, 0, 1, 1, 0) - R::pnorm(-tr / sigma, 0, 1, 1, 0));
      }
      L.push_back({a, (int)j, lw});
    }
    return L;
  }

  bool pump_weight(const Model& M, const vec& age, double sigma, int v, int j, double& lw) const {
    if (v < n_tip) return false;
    for (auto& l : labels(M, age, sigma, v)) if (l.j == j) { lw = l.lw; return true; }
    return false;
  }

  void compute_node(const Model& M, const vec& age, double sigma, int v) {
    int K = M.K;
    const vec& D = M.drop;
    std::vector<Hyp>& out = prop[v];
    out.clear();
    for (const Label& L : labels(M, age, sigma, v)) {
      State st = new_state(K);
      if (L.j < 0) {
        double sv = L.age;
        std::vector<State> ds(2); bool ok = true;
        for (int c = 0; c < 2; ++c) {
          std::vector<State> v2;
          for (auto& h : res(kids[v][c])) if (h.age < sv - 1e-12) v2.push_back(prop_branch(M, h.age, sv, h.st));
          if (!sum_states(v2, ds[c], K)) ok = false;
        }
        if (!ok) continue;
        int js = M.stand_of(sv);
        st = ds[0];
        if (js < 0) {
          st.logD = std::log(M.lH) + ds[0].logD + ds[1].logD; st.low = false;
        } else {
          st.logD = std::log(M.lL) + ds[0].logD + ds[1].logD; st.low = true;
          st.E[1] = 1.0 - M.FS(js, sv);
          for (int m = 2; m <= K; ++m) st.rho[m] = m * st.E[m - 1];
        }
        st.s = sv;
      } else {
        int j = L.j;
        double a2 = D[j];
        vec terms;
        double E_out = 0.0;
        auto finalize = [&](const std::vector<int>& leaf_nodes, double lw) {
          std::vector<std::vector<State>> opts(leaf_nodes.size());
          for (size_t b = 0; b < leaf_nodes.size(); ++b) {
            // all labels of this daughter that enter the lowstand at its rise
            // have identical rho (= 1) and E, so the cluster result differs
            // only by their density: sum them before integrating (exact,
            // because the cluster is linear in each daughter's density)
            std::vector<State> at_rise;
            for (auto& h : res(leaf_nodes[b])) {
              if (h.j == j || h.age >= a2 - 1e-12) continue;
              State sb = prop_branch(M, h.age, a2, h.st, j);
              if (sb.s <= M.rise[j] + 1e-12) at_rise.push_back(sb); else opts[b].push_back(sb);
            }
            State summed;
            if (sum_states(at_rise, summed, K)) opts[b].push_back(summed);
            if (opts[b].empty()) return;
          }
          std::vector<size_t> idx(leaf_nodes.size(), 0);
          while (true) {
            std::vector<State> leaves;
            for (size_t b = 0; b < idx.size(); ++b) leaves.push_back(opts[b][idx[b]]);
            State c = cluster(M, j, leaves);
            terms.push_back(c.logD + lw);
            E_out = c.E[1];
            size_t b = 0;
            while (b < idx.size() && ++idx[b] == opts[b].size()) { idx[b] = 0; ++b; }
            if (b == idx.size()) break;
          }
        };
        std::function<void(int, int, std::vector<int>, double)> rec =
          [&](int cur_node, int depth, std::vector<int> leaves, double lw) {
          int c0 = kids[cur_node][0], c1 = kids[cur_node][1];
          std::vector<int> l2 = leaves; l2.push_back(c0); l2.push_back(c1);
          finalize(l2, lw);
          if (depth + 1 > K - 1) return;
          for (int ci = 0; ci < 2; ++ci) {
            int c = kids[cur_node][ci], o = kids[cur_node][1 - ci];
            double wc;
            if (!pump_weight(M, age, sigma, c, j, wc)) continue;
            std::vector<int> l3 = leaves; l3.push_back(o);
            rec(c, depth + 1, l3, lw + wc);
          }
        };
        rec(v, 1, std::vector<int>(), 0.0);
        if (terms.empty()) continue;
        st.logD = lse(terms); st.low = false; st.s = a2; st.E[1] = E_out;
      }
      st.logD += L.lw;
      out.push_back({L.age, L.j, st});
    }
  }
};

}  // namespace

#endif
