// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]

// Suppress Armadillo "singular" warnings; we always fall back to pinv
#define ARMA_WARN_LEVEL 0

#include "mist_core.h"

namespace mist {

// ---------------------------------------------------------
// 1. NB MLE with Fisher Info (IRLS + Profile Likelihood)
//    Wraps nb_mle_fisher_impl with exception handling.
// ---------------------------------------------------------
NbFitResult nb_mle_fisher(const arma::vec& y, const arma::mat& X,
                          const arma::vec& offset, double phi_init,
                          int max_iter, double tol) {
    NbFitResult fail_result;
    fail_result.beta_logfc = 0.0;
    fail_result.log_phi = 0.0;
    fail_result.fisher_info.set_size(2, 2);
    fail_result.fisher_info.eye();
    fail_result.fisher_info *= 1e6;
    fail_result.converged = false;

    try {
        return nb_mle_fisher_impl(y, X, offset, phi_init, max_iter, tol);
    } catch (const std::exception& e) {
        return fail_result;
    } catch (...) {
        return fail_result;
    }
}

NbFitResult nb_mle_fisher_impl(const arma::vec& y, const arma::mat& X,
                               const arma::vec& offset, double phi_init,
                               int max_iter, double tol) {
    int n = y.n_elem;
    int p = X.n_cols; // 2 (intercept, condition)

    // Safe linear solver that falls back to zero on full failure
    auto safe_solve = [](const arma::mat& A_in, const arma::vec& b_in) -> arma::vec {
        arma::vec x;
        if (b_in.n_elem == 0) return x;
        // Levenberg damping
        arma::mat Ad;
        Ad = A_in;
        double diag_max = std::max(arma::as_scalar(arma::abs(Ad).max()), 1e-6);
        for (arma::uword d = 0; d < Ad.n_rows; ++d) Ad(d, d) += 1e-6 * diag_max;
        if (arma::solve(x, Ad, b_in, arma::solve_opts::likely_sympd)) return x;
        // Try QR
        if (arma::solve(x, Ad, b_in, arma::solve_opts::no_approx)) return x;
        // Last resort: zeros vector
        x.set_size(b_in.n_elem);
        x.zeros();
        return x;
    };

    // Use dynamic-size vectors/matrices throughout to avoid fixed-size
    // container assignment errors.
    arma::vec beta;
    beta.set_size(p);
    beta.zeros();
    double phi = phi_init;
    bool converged = false;
    int total_iter = 0;

    // Initialize: Poisson GLM via IRLS (Newton-Raphson with Levenberg damping)
    arma::vec eta;
    eta = offset;
    arma::vec mu;
    mu = arma::exp(eta);
    for (int iter = 0; iter < 25; ++iter) {
        arma::vec z;
        z.set_size(n);
        for (int i = 0; i < n; ++i) z(i) = eta(i) + (y(i) - mu(i)) / mu(i);
        arma::vec w;
        w.set_size(n);
        for (int i = 0; i < n; ++i) w(i) = mu(i);
        arma::mat XtW = X.t() * arma::diagmat(w);
        arma::vec rhs = XtW * z;
        arma::mat H = XtW * X;
        arma::vec delta = safe_solve(H, rhs);
        if (!delta.is_finite() || delta.n_elem == 0) break;
        beta = beta + delta;
        eta = X * beta + offset;
        mu = arma::exp(eta);
    }

    if (!beta.is_finite()) {
        NbFitResult fail;
        fail.beta_logfc = 0.0;
        fail.log_phi = 0.0;
        fail.fisher_info.set_size(2, 2);
        fail.fisher_info.eye();
        fail.fisher_info *= 1e6;
        fail.converged = false;
        return fail;
    }

    // Profile likelihood: fix phi, solve beta via NB IRLS
    auto solve_beta_given_phi = [&](double ph) -> std::pair<arma::vec, bool> {
        arma::vec b;
        b = beta;
        bool beta_converged = false;
        for (int iter = 0; iter < max_iter; ++iter) {
            arma::vec eta_b = X * b + offset;
            arma::vec mu_b = arma::exp(eta_b);
            arma::vec var_b;
            var_b.set_size(n);
            for (int i = 0; i < n; ++i) var_b(i) = mu_b(i) + ph * mu_b(i) * mu_b(i);
            arma::vec w;
            w.set_size(n);
            for (int i = 0; i < n; ++i) w(i) = mu_b(i) * mu_b(i) / var_b(i);
            arma::vec z;
            z.set_size(n);
            for (int i = 0; i < n; ++i) z(i) = eta_b(i) + (y(i) - mu_b(i)) / mu_b(i);

            arma::mat XtW = X.t() * arma::diagmat(w);
            arma::vec rhs_b = XtW * z;
            arma::mat H_b = XtW * X;
            arma::vec delta = safe_solve(H_b, rhs_b);
            if (!delta.is_finite() || delta.n_elem == 0) break;

            b = b + delta;
            total_iter++;
            if (arma::norm(delta) < tol) {
                beta_converged = true;
                break;
            }
        }
        return {b, beta_converged};
    };

    // NB log-likelihood
    auto nb_loglik = [&](const arma::vec& b, double ph) -> double {
        arma::vec mu_b = arma::exp(X * b + offset);
        double ll = 0.0;
        for (int i = 0; i < n; ++i) {
            double m = mu_b(i);
            double yi = y(i);
            if (m <= 0 || !std::isfinite(m)) return -1e12;
            double log_m_ratio = std::log(ph * m / (1.0 + ph * m));
            double log1phm = std::log(1.0 + ph * m);
            ll += yi * log_m_ratio - (1.0 / ph) * log1phm
                  + std::lgamma(yi + 1.0 / ph) - std::lgamma(yi + 1.0) - std::lgamma(1.0 / ph);
        }
        return ll;
    };

    // Optimize phi via grid search + golden section refinement
    double phi_lo = 1e-4, phi_hi = 10.0;
    double best_ll = -1e12;
    double phi_opt = phi;
    bool any_converged = false;

    for (int k = 0; k < 50; ++k) {
        double p_test = phi_lo * std::exp(k * (std::log(phi_hi) - std::log(phi_lo)) / 49.0);
        auto test_pair = solve_beta_given_phi(p_test);
        if (!test_pair.second || !test_pair.first.is_finite()) continue;
        double ll = nb_loglik(test_pair.first, p_test);
        if (ll > best_ll) {
            best_ll = ll;
            phi_opt = p_test;
            any_converged = true;
        }
    }

    if (any_converged) {
        double a = phi_lo, b_r = phi_hi;
        double invphi = (std::sqrt(5.0) - 1.0) / 2.0;
        for (int k = 0; k < 30; ++k) {
            double x1 = b_r - invphi * (b_r - a);
            double x2 = a + invphi * (b_r - a);
            auto p1 = solve_beta_given_phi(x1);
            auto p2 = solve_beta_given_phi(x2);
            double ll1 = nb_loglik(p1.first, x1);
            double ll2 = nb_loglik(p2.first, x2);
            if (ll1 > ll2) b_r = x2; else a = x1;
        }
        phi_opt = (a + b_r) / 2.0;
    }

    auto final_pair = solve_beta_given_phi(phi_opt);
    beta = final_pair.first;
    phi = phi_opt;
    converged = final_pair.second && beta.is_finite() && phi > 1e-8 && any_converged;

    if (!converged) {
        NbFitResult fail;
        fail.beta_logfc = 0.0;
        fail.log_phi = 0.0;
        fail.fisher_info.set_size(2, 2);
        fail.fisher_info.eye();
        fail.fisher_info *= 1e6;
        fail.converged = false;
        return fail;
    }

    // Numerical Hessian for Observed Fisher Information
    auto full_negloglik = [&](double b_cond, double log_ph) -> double {
        double ph = std::exp(log_ph);
        if (ph <= 1e-10) return 1e12;
        arma::vec b_test;
        b_test = beta;
        b_test(1) = b_cond;
        // Re-optimize intercept
        for (int iter = 0; iter < 20; ++iter) {
            arma::vec eta_i = X * b_test + offset;
            arma::vec mu_i = arma::exp(eta_i);
            arma::vec var_i;
            var_i.set_size(n);
            for (int i = 0; i < n; ++i) var_i(i) = mu_i(i) + ph * mu_i(i) * mu_i(i);
            arma::vec w_i;
            w_i.set_size(n);
            for (int i = 0; i < n; ++i) w_i(i) = mu_i(i) * mu_i(i) / var_i(i);
            arma::vec z_i;
            z_i.set_size(n);
            for (int i = 0; i < n; ++i) z_i(i) = eta_i(i) + (y(i) - mu_i(i)) / mu_i(i);
            double w00 = arma::dot(X.col(0), w_i % X.col(0));
            double w01 = arma::dot(X.col(0), w_i % X.col(1));
            double z0 = arma::dot(X.col(0), w_i % z_i);
            double z1 = arma::dot(X.col(1), w_i % z_i);
            double delta_intercept = (z0 - w01 * b_test(1)) / (w00 + 1e-12);
            b_test(0) = delta_intercept;
            arma::vec new_eta = X * b_test + offset;
            arma::vec new_mu = arma::exp(new_eta);
            arma::vec new_var;
            new_var.set_size(n);
            for (int i = 0; i < n; ++i) new_var(i) = new_mu(i) + ph * new_mu(i) * new_mu(i);
            arma::vec new_w;
            new_w.set_size(n);
            for (int i = 0; i < n; ++i) new_w(i) = new_mu(i) * new_mu(i) / new_var(i);
            arma::vec new_z;
            new_z.set_size(n);
            for (int i = 0; i < n; ++i) new_z(i) = new_eta(i) + (y(i) - new_mu(i)) / new_mu(i);
            double new_z0 = arma::dot(X.col(0), new_w % new_z);
            double new_z1 = arma::dot(X.col(1), new_w % new_z);
            arma::vec rhs_i;
            rhs_i.set_size(2);
            rhs_i(0) = new_z0;
            rhs_i(1) = new_z1;
            arma::mat H_i;
            H_i.set_size(2, 2);
            H_i(0, 0) = arma::dot(X.col(0), new_w % X.col(0));
            H_i(0, 1) = arma::dot(X.col(0), new_w % X.col(1));
            H_i(1, 0) = H_i(0, 1);
            H_i(1, 1) = arma::dot(X.col(1), new_w % X.col(1));
            arma::vec new_delta = safe_solve(H_i, rhs_i);
            if (!new_delta.is_finite() || new_delta.n_elem == 0) break;
            b_test = b_test + new_delta;
        }
        return -nb_loglik(b_test, ph);
    };

    double eps = 1e-4;
    double log_phi = std::log(phi);

    double ll00 = full_negloglik(beta(1), log_phi);
    double ll10 = full_negloglik(beta(1) + eps, log_phi);
    double ll_10 = full_negloglik(beta(1) - eps, log_phi);
    double ll01 = full_negloglik(beta(1), log_phi + eps);
    double ll0_1 = full_negloglik(beta(1), log_phi - eps);
    double ll11 = full_negloglik(beta(1) + eps, log_phi + eps);

    Mat I;
    I.set_size(2, 2);
    I(0, 0) = (ll_10 - 2.0 * ll00 + ll10) / (eps * eps);
    I(1, 1) = (ll0_1 - 2.0 * ll00 + ll01) / (eps * eps);
    I(0, 1) = (ll11 - ll10 - ll01 + ll00) / (eps * eps);
    I(1, 0) = I(0, 1);

    I(0, 0) += 1e-6;
    I(1, 1) += 1e-6;

    NbFitResult out;
    out.beta_logfc = beta(1);
    out.log_phi = log_phi;
    out.fisher_info.set_size(2, 2);
    if (I.is_finite()) {
        out.fisher_info = I;
    } else {
        out.fisher_info.zeros();
        out.fisher_info(0, 0) = 1e6;
        out.fisher_info(1, 1) = 1e6;
    }
    out.converged = converged;
    return out;
}

// ---------------------------------------------------------
// 2. SPD Geometric Mean (Higham 2008) via eigendecomposition
// ---------------------------------------------------------
arma::mat spd_geometric_mean(const arma::mat& S0, const arma::mat& S1, double alpha) {
    // Higham 2008: S0^{1/2} (S0^{-1/2} S1 S0^{-1/2})^alpha S0^{1/2}
    arma::mat sqrt_S0 = arma::sqrtmat_sympd(S0);
    arma::mat inv_sqrt_S0 = arma::inv_sympd(sqrt_S0);
    arma::mat mid = inv_sqrt_S0 * S1 * inv_sqrt_S0;
    // Compute mid^alpha via eigendecomposition (since powmat_sympd may not exist)
    arma::vec eigval;
    arma::mat eigvec;
    arma::eig_sym(eigval, eigvec, mid);
    eigval = arma::clamp(eigval, 1e-12, arma::datum::inf);
    eigval = arma::pow(eigval, alpha);
    arma::mat mid_pow = eigvec * arma::diagmat(eigval) * eigvec.t();
    return sqrt_S0 * mid_pow * sqrt_S0;
}

// ---------------------------------------------------------
// 3. Higham Nearest SPD
// ---------------------------------------------------------
arma::mat nearest_spd(const arma::mat& A) {
    arma::mat B = (A + A.t()) / 2.0;
    arma::vec eigval;
    arma::mat eigvec;
    arma::eig_sym(eigval, eigvec, B);
    eigval = arma::clamp(eigval, 1e-8, arma::datum::inf);
    return eigvec * arma::diagmat(eigval) * eigvec.t();
}

// ---------------------------------------------------------
// 4. Wasserstein Barycenter Batch (Fixed-point + Higham)
//    Note: Sigma0, Sigma1 are non-const since we SPD-project them in-place
// ---------------------------------------------------------
void wasserstein_barycenter_batch(arma::mat& mu0, arma::cube& Sigma0,
                                  arma::mat& mu1, arma::cube& Sigma1,
                                  const arma::vec& alpha,
                                  arma::mat& mu_star, arma::cube& Sigma_star,
                                  int max_iter, double tol) {
    int G = mu0.n_rows;

    mu_star = (1.0 - alpha) % mu0 + alpha % mu1;

    arma::cube sqrt_S0(G, 2, 2), sqrt_S1(G, 2, 2);
    for (int g = 0; g < G; ++g) {
        // Note: cube::slice() returns a subview (no mat= overload);
        // assign via mat& reference.
        arma::mat spd_s0 = nearest_spd(Sigma0.slice(g));
        arma::mat spd_s1 = nearest_spd(Sigma1.slice(g));
        arma::mat& S0g = Sigma0.slice(g);
        arma::mat& S1g = Sigma1.slice(g);
        S0g = spd_s0;
        S1g = spd_s1;
        arma::mat& sS0g = sqrt_S0.slice(g);
        arma::mat& sS1g = sqrt_S1.slice(g);
        sS0g = arma::sqrtmat_sympd(spd_s0);
        sS1g = arma::sqrtmat_sympd(spd_s1);
    }

    Sigma_star = Sigma0;
    for (int g = 0; g < G; ++g) {
        arma::mat mix = (1.0 - alpha(g)) * Sigma0.slice(g) + alpha(g) * Sigma1.slice(g);
        arma::mat& Ssg = Sigma_star.slice(g);
        Ssg = nearest_spd(mix);
    }

    for (int iter = 0; iter < max_iter; ++iter) {
        arma::cube Sigma_new(G, 2, 2);
        double max_diff = 0.0;

        for (int g = 0; g < G; ++g) {
            double a = alpha(g);
            arma::mat S = Sigma_star.slice(g);
            arma::mat S0g = Sigma0.slice(g);
            arma::mat S1g = Sigma1.slice(g);

            arma::mat sqrt_S = arma::sqrtmat_sympd(S);
            arma::mat inv_sqrt_S = arma::inv_sympd(sqrt_S);

            arma::mat mid0 = inv_sqrt_S * S0g * inv_sqrt_S;
            arma::mat geom0 = sqrt_S * arma::sqrtmat_sympd(mid0) * sqrt_S;

            arma::mat mid1 = inv_sqrt_S * S1g * inv_sqrt_S;
            arma::mat geom1 = sqrt_S * arma::sqrtmat_sympd(mid1) * sqrt_S;

            arma::mat Sn = (1.0 - a) * geom0 + a * geom1;
            Sn = nearest_spd(Sn);

            arma::mat& Sng = Sigma_new.slice(g);
            Sng = Sn;
            max_diff = std::max(max_diff, arma::norm(Sn - S, "fro"));
        }

        Sigma_star = Sigma_new;
        if (max_diff < tol) break;
    }
}

// ---------------------------------------------------------
// 5. Adaptive Alpha
// ---------------------------------------------------------
arma::vec compute_adaptive_alpha(const arma::vec& tr_fisher,
                                 const arma::vec& tr_prior_prec,
                                 const arma::vec& maha2,
                                 double tau) {
    int G = tr_fisher.n_elem;
    arma::vec alpha_base = tr_fisher / (tr_fisher + tr_prior_prec + 1e-12);
    arma::vec ood_penalty = 1.0 / (1.0 + arma::exp(-(maha2 - 6.0)));
    arma::vec alpha = alpha_base % (1.0 - 0.5 * ood_penalty);
    alpha = arma::clamp(alpha, 0.01, 0.99);
    return alpha;
}

} // namespace mist

// ============================================================
// R-facing functions (in global namespace for [[Rcpp::export]])
// ============================================================

//' Negative Binomial MLE with Fisher Information
//'
//' Fits a negative binomial GLM with log-link and shared dispersion,
//' returning the MLE for the condition coefficient (log2FC) and the
//' observed Fisher information matrix.
//'
//' @param counts Numeric matrix (G x S) of integer counts.
//' @param design Integer vector of length S, treatment indicator (0/1).
//' @param size_factors Numeric vector of length S, size factors (NULL = estimate by
//'   log-mean ratio).
//' @return A list with elements beta (numeric vector of length G),
//'   log_phi (length G), se (length G), fisher (G x 2 x 2),
//'   converged (length G logical).
// [[Rcpp::export]]
Rcpp::List nb_mle_fisher_rcpp(Rcpp::NumericMatrix counts,
                              Rcpp::IntegerVector design,
                              Rcpp::Nullable<Rcpp::NumericVector> size_factors = R_NilValue) {
    int G = counts.nrow();
    int S = counts.ncol();

    arma::mat X(S, 2, arma::fill::ones);
    for (int s = 0; s < S; ++s) X(s, 1) = (double)design[s];

    arma::vec sf(S);
    if (size_factors.isNotNull()) {
        sf = Rcpp::as<arma::vec>(size_factors);
    } else {
        // Estimate size factors via median-of-ratios (DESeq2-style)
        //   size_factor_s = median over g of counts[g,s] / geo_means[g]
        //   where geo_means[g] = exp(mean_s log(counts[g,s] + 1))
        // This is dimensionally consistent per-sample.
        arma::mat counts_mat = Rcpp::as<arma::mat>(counts);
        counts_mat += 1.0;  // log(0) protection
        arma::mat log_counts = arma::log(counts_mat);
        // geo_means: G x 1 col of per-gene geometric means
        arma::vec geo_means(G);
        for (int g = 0; g < G; ++g) {
            double row_sum = 0.0;
            for (int s = 0; s < S; ++s) row_sum += log_counts(g, s);
            double m = row_sum / S;
            if (!std::isfinite(m)) m = 0.0;
            double v = std::exp(m);
            geo_means(g) = std::max(v, 1e-12);
        }
        for (int s = 0; s < S; ++s) {
            // Element-wise per-gene ratio, then take median across genes
            arma::vec ratios;
            ratios.set_size(G);
            for (int g = 0; g < G; ++g) ratios(g) = counts_mat(g, s) / geo_means(g);
            sf(s) = arma::median(ratios);
        }
    }
    arma::vec offset = arma::log(sf);

    arma::vec beta_out(G), log_phi_out(G), se_out(G);
    arma::mat fisher_out(G, 4);
    Rcpp::LogicalVector converged_out(G);

    for (int g = 0; g < G; ++g) {
        // Convert each row of the NumericMatrix to a dynamic arma::vec
        arma::vec y;
        y.set_size(S);
        for (int s = 0; s < S; ++s) y(s) = counts(g, s);
        mist::NbFitResult r = mist::nb_mle_fisher(y, X, offset, 0.1, 50, 1e-6);
        beta_out(g) = r.beta_logfc;
        log_phi_out(g) = r.log_phi;
        se_out(g) = std::sqrt(std::max(r.fisher_info(1, 1), 1e-12));
        // Store Fisher information as G x 4 (column-major 2x2 slices)
        fisher_out(g, 0) = r.fisher_info(0, 0);
        fisher_out(g, 1) = r.fisher_info(1, 0);
        fisher_out(g, 2) = r.fisher_info(0, 1);
        fisher_out(g, 3) = r.fisher_info(1, 1);
        converged_out[g] = r.converged;
    }

    return Rcpp::List::create(
        Rcpp::Named("beta") = beta_out,
        Rcpp::Named("log_phi") = log_phi_out,
        Rcpp::Named("se") = se_out,
        Rcpp::Named("fisher") = fisher_out,
        Rcpp::Named("converged") = converged_out);
}

//' Wasserstein-2 Barycenter Batch
//'
//' Compute the Wasserstein-2 barycenter of two Gaussian distributions
//' per gene, with adaptive per-gene mixing weights.
//'
//' @param mu0 Numeric matrix (G x 2), pilot mean (beta_cond, log_phi).
//' @param Sigma0 Numeric vector of length G*4, pilot covariance (column-major 2x2 slices).
//' @param mu1 Numeric matrix (G x 2), prior mean.
//' @param Sigma1 Numeric vector of length G*4, prior covariance.
//' @param alpha Numeric vector of length G, mixing weights.
//' @return A list with mu_star (G x 2) and Sigma_star (vector of length G*4).
// [[Rcpp::export]]
Rcpp::List wasserstein_barycenter_rcpp(Rcpp::NumericMatrix mu0,
                                        Rcpp::NumericVector Sigma0,
                                        Rcpp::NumericMatrix mu1,
                                        Rcpp::NumericVector Sigma1,
                                        Rcpp::NumericVector alpha) {
    int G = mu0.nrow();

    arma::mat m0 = Rcpp::as<arma::mat>(mu0);
    arma::mat m1 = Rcpp::as<arma::mat>(mu1);
    arma::cube S0(G, 2, 2), S1(G, 2, 2);
    for (int g = 0; g < G; ++g) {
        // Reconstruct 2x2 covariance slice from column-major flat layout
        // (g*4 + 0) = (0,0); (g*4 + 1) = (1,0); (g*4 + 2) = (0,1); (g*4 + 3) = (1,1)
        S0.slice(g)(0, 0) = Sigma0[g * 4 + 0];
        S0.slice(g)(1, 0) = Sigma0[g * 4 + 1];
        S0.slice(g)(0, 1) = Sigma0[g * 4 + 2];
        S0.slice(g)(1, 1) = Sigma0[g * 4 + 3];
        S1.slice(g)(0, 0) = Sigma1[g * 4 + 0];
        S1.slice(g)(1, 0) = Sigma1[g * 4 + 1];
        S1.slice(g)(0, 1) = Sigma1[g * 4 + 2];
        S1.slice(g)(1, 1) = Sigma1[g * 4 + 3];
        // Symmetrize defensively
        arma::mat s0_sym = (S0.slice(g) + S0.slice(g).t()) / 2.0;
        arma::mat s1_sym = (S1.slice(g) + S1.slice(g).t()) / 2.0;
        arma::mat& S0g = S0.slice(g);
        arma::mat& S1g = S1.slice(g);
        S0g = s0_sym;
        S1g = s1_sym;
    }

    arma::vec a = Rcpp::as<arma::vec>(alpha);
    arma::mat mu_star;
    arma::cube Sigma_star;
    mist::wasserstein_barycenter_batch(m0, S0, m1, S1, a, mu_star, Sigma_star, 10, 1e-8);

    // Flatten Sigma_star back to a vector
    int Gs = Sigma_star.n_slices;
    arma::vec sigma_flat(Gs * 4);
    for (int g = 0; g < Gs; ++g) {
        sigma_flat(g * 4 + 0) = Sigma_star.slice(g)(0, 0);
        sigma_flat(g * 4 + 1) = Sigma_star.slice(g)(1, 0);
        sigma_flat(g * 4 + 2) = Sigma_star.slice(g)(0, 1);
        sigma_flat(g * 4 + 3) = Sigma_star.slice(g)(1, 1);
    }

    return Rcpp::List::create(
        Rcpp::Named("mu_star") = mu_star,
        Rcpp::Named("Sigma_star") = sigma_flat);
}

//' Adaptive Alpha
//'
//' Compute per-gene adaptive mixing weights based on Fisher precision
//' and out-of-distribution penalty.
//'
//' @param tr_fisher Numeric vector of length G, trace of pilot Fisher info.
//' @param tr_prior_prec Numeric vector of length G, trace of prior precision.
//' @param maha2 Numeric vector of length G, squared Mahalanobis distance.
//' @param tau Scalar threshold.
//' @return Numeric vector of length G.
// [[Rcpp::export]]
Rcpp::NumericVector adaptive_alpha_rcpp(Rcpp::NumericVector tr_fisher,
                                         Rcpp::NumericVector tr_prior_prec,
                                         Rcpp::NumericVector maha2,
                                         double tau) {
    arma::vec v1 = Rcpp::as<arma::vec>(tr_fisher);
    arma::vec v2 = Rcpp::as<arma::vec>(tr_prior_prec);
    arma::vec v3 = Rcpp::as<arma::vec>(maha2);
    arma::vec result = mist::compute_adaptive_alpha(v1, v2, v3, tau);
    return Rcpp::wrap(result);
}

//' Higham's nearest SPD projection
//'
//' @param A Numeric matrix.
//' @return Nearest symmetric positive-definite matrix.
// [[Rcpp::export]]
Rcpp::NumericMatrix nearest_spd_rcpp(Rcpp::NumericMatrix A) {
    arma::mat M = Rcpp::as<arma::mat>(A);
    return Rcpp::wrap(mist::nearest_spd(M));
}
