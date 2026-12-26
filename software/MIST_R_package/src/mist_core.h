#ifndef MIST_CORE_H
#define MIST_CORE_H

#include <RcppArmadillo.h>
#include <Rcpp.h>
#include <vector>
#include <cmath>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]

namespace mist {

using Vec = arma::vec;
using Mat = arma::mat;
using Cube = arma::cube;

// ---------------------------------------------------------
// 1. NB GLM MLE & Fisher Info (Profile Likelihood)
//    Returns MLE for (beta_condition, log_phi) and the 2x2
//    observed Fisher information matrix.
// ---------------------------------------------------------
struct NbFitResult {
    double beta_logfc;
    double log_phi;
    arma::mat fisher_info; // 2x2: [beta_cond, log_phi]
    bool converged;
};

NbFitResult nb_mle_fisher(const arma::vec& y,
                          const arma::mat& X,
                          const arma::vec& offset,
                          double phi_init = 0.1,
                          int max_iter = 50,
                          double tol = 1e-6);

NbFitResult nb_mle_fisher_impl(const arma::vec& y,
                               const arma::mat& X,
                               const arma::vec& offset,
                               double phi_init = 0.1,
                               int max_iter = 50,
                               double tol = 1e-6);

// ---------------------------------------------------------
// 2. Wasserstein-2 Barycenter for Gaussians (Theorem 2)
//    Fixed-point iteration + Higham SPD correction
// ---------------------------------------------------------
arma::mat spd_geometric_mean(const arma::mat& S0, const arma::mat& S1, double alpha);

void wasserstein_barycenter_batch(arma::mat& mu0, arma::cube& Sigma0,
                                  arma::mat& mu1, arma::cube& Sigma1,
                                  const arma::vec& alpha,
                                  arma::mat& mu_star, arma::cube& Sigma_star,
                                  int max_iter = 10, double tol = 1e-8);

// ---------------------------------------------------------
// 3. Adaptive Alpha Calculation (Theorem 2/3)
//    alpha = precision_weight * (1 - 0.5 * ood_penalty)
// ---------------------------------------------------------
arma::vec compute_adaptive_alpha(const arma::vec& tr_fisher,
                                 const arma::vec& tr_prior_prec,
                                 const arma::vec& maha2,
                                 double tau = 1.0);

// ---------------------------------------------------------
// 4. Higham Nearest SPD (numerical stability cornerstone)
// ---------------------------------------------------------
arma::mat nearest_spd(const arma::mat& A);

} // namespace mist

#endif
