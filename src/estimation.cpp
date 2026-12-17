// Linear algebra kernels for R/estimation.R.
//
// Only Eigen/Dense is included, not RcppEigen.h, and R matrices are mapped
// without copying, so the RcppEigen wrap/as templates are never instantiated.
// This keeps compilation short.

#include <Rcpp.h>
#include <Eigen/Dense>
#include <cfloat>
#include <cmath>
#include <vector>

using Eigen::Map;
using Eigen::MatrixXd;
using Eigen::VectorXd;

typedef Map<const MatrixXd> ConstMap;
typedef Map<const VectorXd> ConstVecMap;

namespace {

enum Family { BINOMIAL = 0, POISSON = 1 };

// Divide each column by its sum (floored at DBL_MIN).
inline void normalise_cols(MatrixXd& x) {
  for (Eigen::Index j = 0; j < x.cols(); ++j) {
    x.col(j) /= std::max(x.col(j).sum(), DBL_MIN);
  }
}

}  // namespace

// Prior and AR(1) transition kernel on the grid b for the random effect with
// variance A and autocorrelation cac. K(j, k) = P(b_t = b_j | b_{t-1} = b_k),
// columns sum to one. Normal densities are used unnormalised because both are
// renormalised.
// [[Rcpp::export]]
Rcpp::List cpp_posterior_grid(const Rcpp::NumericVector& b, double A,
                              double cac) {
  const int n = b.size();
  const double var_t = A * (1.0 - cac * cac);
  Rcpp::NumericVector prior(n);
  Rcpp::NumericMatrix K(n, n);

  double total = 0.0;
  for (int j = 0; j < n; ++j) {
    prior[j] = std::exp(-0.5 * b[j] * b[j] / A);
    total += prior[j];
  }
  for (int j = 0; j < n; ++j) prior[j] /= total;

  for (int k = 0; k < n; ++k) {
    double* col = &K(0, k);
    const double centre = cac * b[k];
    double s = 0.0;
    for (int j = 0; j < n; ++j) {
      const double d = b[j] - centre;
      col[j] = std::exp(-0.5 * d * d / var_t);
      s += col[j];
    }
    for (int j = 0; j < n; ++j) col[j] /= s;
  }
  return Rcpp::List::create(Rcpp::Named("b") = b,
                            Rcpp::Named("prior") = prior,
                            Rcpp::Named("K") = K);
}

// Forward-backward on the grid: posterior mean of mu(eta_it + b_it) for each
// cluster i and period t given that cluster's observed data, under an AR(1)
// random effect. family: 0 = binomial (logit), 1 = poisson (log).
//
// Internally each cluster is a column (grid x clusters), so the R recursions
// fwd_t = nrm(G_t * (fwd_{t-1} %*% t(K))) and bwd_t = nrm((G_{t+1} * bwd_{t+1}) %*% K)
// become K * F and K' * B.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_posterior_mean_grid(int family,
                                            const Rcpp::NumericMatrix& Y,
                                            const Rcpp::NumericMatrix& M,
                                            const Rcpp::NumericMatrix& ETA,
                                            const Rcpp::LogicalMatrix& obs,
                                            const Rcpp::NumericVector& b,
                                            const Rcpp::NumericVector& prior,
                                            const Rcpp::NumericMatrix& K) {
  if (family != BINOMIAL && family != POISSON) Rcpp::stop("unknown family code");
  const int ncl = Y.nrow();
  const int Tn = Y.ncol();
  const int ng = b.size();
  if (K.nrow() != ng || K.ncol() != ng || prior.size() != ng) {
    Rcpp::stop("grid dimensions do not match");
  }
  const ConstMap Km(K.begin(), ng, ng);
  const ConstVecMap pm(prior.begin(), ng);
  const Eigen::ArrayXd bv = ConstVecMap(b.begin(), ng).array();
  // exp(eta + b) = exp(eta) * exp(b), so the inverse link needs no
  // transcendental function per grid point.
  const Eigen::ArrayXd exp_b = ((family == BINOMIAL ? -1.0 : 1.0) * bv).exp();
  auto mean_on_grid = [&](double eta) -> Eigen::ArrayXd {
    if (family == BINOMIAL) return (1.0 + std::exp(-eta) * exp_b).inverse();
    return std::exp(eta) * exp_b;
  };

  // Likelihood on the grid, scaled to a maximum of 1 per cluster-period.
  // Unobserved cluster-periods are uninformative.
  std::vector<MatrixXd> L(Tn, MatrixXd::Ones(ng, ncl));
  Eigen::ArrayXd h(ng), ll(ng);
  for (int t = 0; t < Tn; ++t) {
    for (int i = 0; i < ncl; ++i) {
      if (!obs(i, t)) continue;
      const double eta = ETA(i, t), y = Y(i, t), m = M(i, t);
      h = eta + bv;
      if (family == BINOMIAL) {
        // y log p + (m - y) log(1 - p) = m log p - (m - y) h, with
        // log p = min(h, 0) - log(1 + exp(-|h|)). log is used, not log1p,
        // because Eigen's vectorised log is ~5x faster. The argument is in
        // (1, 2], so the only error is an absolute one below 1e-16.
        ll = m * (h.min(0.0) - (1.0 + (-h.abs()).exp()).log()) - (m - y) * h;
      } else {
        ll = y * h - m * mean_on_grid(eta);
      }
      L[t].col(i).array() = (ll - ll.maxCoeff()).exp();
    }
  }

  // Backward pass
  std::vector<MatrixXd> B(Tn);
  B[Tn - 1] = MatrixXd::Ones(ng, ncl);
  for (int t = Tn - 2; t >= 0; --t) {
    B[t].noalias() = Km.transpose() * L[t + 1].cwiseProduct(B[t + 1]);
    normalise_cols(B[t]);
  }

  // Forward pass with the posterior mean at each period
  Rcpp::NumericMatrix out(ncl, Tn);
  MatrixXd F = L[0].array().colwise() * pm.array();
  normalise_cols(F);
  MatrixXd tmp(ng, ncl);
  for (int t = 0; t < Tn; ++t) {
    if (t > 0) {
      tmp.noalias() = Km * F;
      F = L[t].cwiseProduct(tmp);
      normalise_cols(F);
    }
    for (int i = 0; i < ncl; ++i) {
      const Eigen::ArrayXd g = F.col(i).array() * B[t].col(i).array();
      out(i, t) = (g * mean_on_grid(ETA(i, t))).sum() /
        std::max(g.sum(), DBL_MIN);
    }
  }
  return out;
}

// Exact posterior mean for the Gaussian family: for each cluster,
// eta + S (S + diag(sigma2 / m))^{-1} (ybar - eta) over its observed periods,
// with S(s, t) = A * cac^|s - t|. Unobserved cells return eta.
// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_posterior_mean_gaussian(const Rcpp::NumericMatrix& Y,
                                                const Rcpp::NumericMatrix& M,
                                                const Rcpp::NumericMatrix& ETA,
                                                const Rcpp::LogicalMatrix& obs,
                                                double A, double cac,
                                                double sigma2) {
  const int ncl = Y.nrow();
  const int Tn = Y.ncol();
  Rcpp::NumericMatrix out = Rcpp::clone(ETA);
  std::vector<int> o;
  o.reserve(Tn);
  for (int i = 0; i < ncl; ++i) {
    o.clear();
    for (int t = 0; t < Tn; ++t) if (obs(i, t)) o.push_back(t);
    const int k = o.size();
    if (!k) continue;
    MatrixXd S(k, k);
    VectorXd resid(k);
    for (int a = 0; a < k; ++a) {
      for (int c = 0; c < k; ++c) {
        S(a, c) = A * std::pow(cac, std::abs(o[a] - o[c]));
      }
      resid[a] = Y(i, o[a]) / M(i, o[a]) - ETA(i, o[a]);
    }
    MatrixXd V = S;
    for (int a = 0; a < k; ++a) V(a, a) += sigma2 / M(i, o[a]);
    Eigen::LDLT<MatrixXd> ldlt(V);
    if (ldlt.info() != Eigen::Success) {
      Rcpp::stop("posterior covariance is not positive definite");
    }
    const VectorXd adj = S * ldlt.solve(resid);
    for (int a = 0; a < k; ++a) out(i, o[a]) += adj[a];
  }
  return out;
}
