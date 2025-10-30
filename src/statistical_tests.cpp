#include "statistical_tests.h"
#include "matrix_utils.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <random>
#include <iostream>

namespace MetaSAIGE {

double StatisticalTests::skat_test(const Vector& score_stats,
                                  const Matrix& variance_matrix,
                                  const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    Vector effective_weights = weights;
    if (weights.size() == 0) {
        effective_weights = Vector::Ones(score_stats.size());
    }

    // Ensure weights match score_stats size
    if (effective_weights.size() != score_stats.size()) {
        return 1.0; // Return non-significant p-value on error
    }

    // Apply weights to score statistics
    Vector weighted_scores = score_stats.cwiseProduct(effective_weights);

    // Apply weights to variance matrix
    Matrix weighted_variance = MatrixUtils::apply_weights_to_covariance(variance_matrix, effective_weights);

    // Calculate Q statistic
    double Q = weighted_scores.dot(weighted_scores);

    // Get eigenvalues for Davies method
    Vector eigenvalues = MatrixUtils::compute_eigenvalues(weighted_variance);

    // Use Davies method to calculate p-value
    return davies_method(Q, eigenvalues);
}

double StatisticalTests::burden_test(const Vector& score_stats,
                                    const Matrix& variance_matrix,
                                    const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    Vector effective_weights = weights;
    if (weights.size() == 0) {
        effective_weights = Vector::Ones(score_stats.size());
    }

    // Sum weighted score statistics (burden test collapses all variants)
    double burden_score = (score_stats.cwiseProduct(effective_weights)).sum();

    // Calculate variance of the burden score
    Matrix weighted_variance = MatrixUtils::apply_weights_to_covariance(variance_matrix, effective_weights);
    double burden_variance = effective_weights.transpose() * weighted_variance * effective_weights;

    if (burden_variance <= 0) {
        return 1.0;
    }

    // Calculate Z-score and p-value
    double z_score = burden_score / sqrt(burden_variance);
    return normal_p_value(z_score);
}

std::pair<double, double> StatisticalTests::skat_o_test(const Vector& score_stats,
                                                       const Matrix& variance_matrix,
                                                       const Vector& weights,
                                                       const Vector& rho_values) {
    Vector default_rhos(11);
    for (int i = 0; i <= 10; ++i) {
        default_rhos(i) = i * 0.1;  // 0, 0.1, 0.2, ..., 1.0
    }

    Vector rhos = (rho_values.size() > 0) ? rho_values : default_rhos;

    std::vector<double> p_values;
    std::vector<double> rho_list;

    for (int i = 0; i < rhos.size(); ++i) {
        double rho = rhos(i);

        // Create covariance matrix for this rho
        Matrix skat_o_variance = (1.0 - rho) * variance_matrix +
                                rho * Matrix::Ones(variance_matrix.rows(), variance_matrix.cols());

        double p_val;
        if (rho == 1.0) {
            // Pure burden test
            p_val = burden_test(score_stats, variance_matrix, weights);
        } else if (rho == 0.0) {
            // Pure SKAT test
            p_val = skat_test(score_stats, variance_matrix, weights);
        } else {
            // Mixed test
            p_val = skat_test(score_stats, skat_o_variance, weights);
        }

        p_values.push_back(p_val);
        rho_list.push_back(rho);
    }

    // Find minimum p-value and corresponding rho
    auto min_it = std::min_element(p_values.begin(), p_values.end());
    double min_p = *min_it;
    double optimal_rho = rho_list[std::distance(p_values.begin(), min_it)];

    // Apply multiple testing correction (simplified version)
    // In practice, this would use a more sophisticated method
    double corrected_p = std::min(1.0, min_p * rhos.size());

    return {corrected_p, optimal_rho};
}

double StatisticalTests::cauchy_combination_test(const std::vector<double>& p_values,
                                                const Vector& weights) {
    if (p_values.empty()) {
        return 1.0;
    }

    Vector effective_weights = weights;
    if (weights.size() == 0) {
        effective_weights = Vector::Ones(p_values.size());
    }

    // Normalize weights
    effective_weights /= effective_weights.sum();

    double cauchy_stat = 0.0;
    for (size_t i = 0; i < p_values.size(); ++i) {
        double p = std::max(1e-16, std::min(1.0 - 1e-16, p_values[i]));
        cauchy_stat += effective_weights(i) * tan(M_PI * (0.5 - p));
    }

    // Convert Cauchy statistic to p-value
    double p_cauchy = 0.5 - atan(cauchy_stat) / M_PI;
    return std::max(1e-16, std::min(1.0, p_cauchy));
}

Vector StatisticalTests::calculate_beta_weights(const Vector& maf,
                                               const std::pair<double, double>& beta_params) {
    Vector weights(maf.size());

    for (int i = 0; i < maf.size(); ++i) {
        double freq = std::min(maf(i), 1.0 - maf(i));  // Use minor allele frequency

        // Beta weight calculation: Beta(MAF; a1, a2) where a1=1, a2=25 is common
        double a1 = beta_params.first;
        double a2 = beta_params.second;

        if (freq <= 0.0 || freq >= 1.0) {
            weights(i) = 0.0;
        } else {
            weights(i) = pow(freq, a1 - 1.0) * pow(1.0 - freq, a2 - 1.0);
        }
    }

    // Normalize weights
    double sum_weights = weights.sum();
    if (sum_weights > 0) {
        weights /= sum_weights;
    }

    return weights;
}

std::tuple<Vector, Matrix, std::vector<int>>
StatisticalTests::apply_collapsing(const Vector& score_stats,
                                  const Matrix& variance_matrix,
                                  const Vector& maf,
                                  const Vector& mac,
                                  int mac_cutoff) {
    std::vector<int> ultra_rare_indices;
    std::vector<int> common_indices;

    // Identify ultra-rare variants (MAC <= cutoff)
    for (int i = 0; i < mac.size(); ++i) {
        if (mac(i) <= mac_cutoff) {
            ultra_rare_indices.push_back(i);
        } else {
            common_indices.push_back(i);
        }
    }

    if (ultra_rare_indices.empty()) {
        // No collapsing needed
        return {score_stats, variance_matrix, std::vector<int>()};
    }

    // Collapse ultra-rare variants
    double collapsed_score = 0.0;
    double collapsed_variance = 0.0;

    for (int idx : ultra_rare_indices) {
        collapsed_score += score_stats(idx);
    }

    // Calculate collapsed variance
    for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
        for (size_t j = 0; j < ultra_rare_indices.size(); ++j) {
            collapsed_variance += variance_matrix(ultra_rare_indices[i], ultra_rare_indices[j]);
        }
    }

    // Create new score vector and variance matrix
    Vector new_scores(common_indices.size() + 1);
    Matrix new_variance(common_indices.size() + 1, common_indices.size() + 1);

    // Copy common variants
    for (size_t i = 0; i < common_indices.size(); ++i) {
        new_scores(i) = score_stats(common_indices[i]);

        for (size_t j = 0; j < common_indices.size(); ++j) {
            new_variance(i, j) = variance_matrix(common_indices[i], common_indices[j]);
        }
    }

    // Add collapsed variant
    if (common_indices.size() < new_scores.size()) {
        new_scores(common_indices.size()) = collapsed_score;
        new_variance(common_indices.size(), common_indices.size()) = collapsed_variance;

        // Covariances between collapsed and common variants
        for (size_t i = 0; i < common_indices.size(); ++i) {
            double covariance = 0.0;
            for (int ultra_idx : ultra_rare_indices) {
                covariance += variance_matrix(common_indices[i], ultra_idx);
            }
            new_variance(i, common_indices.size()) = covariance;
            new_variance(common_indices.size(), i) = covariance;
        }
    }

    return {new_scores, new_variance, ultra_rare_indices};
}

std::vector<double> StatisticalTests::adjust_p_values(const std::vector<double>& p_values,
                                                     const std::string& method) {
    std::vector<double> adjusted = p_values;

    if (method == "bonferroni") {
        for (auto& p : adjusted) {
            p = std::min(1.0, p * p_values.size());
        }
    } else if (method == "fdr") {
        // Benjamini-Hochberg procedure
        std::vector<std::pair<double, int>> indexed_p;
        for (size_t i = 0; i < p_values.size(); ++i) {
            indexed_p.emplace_back(p_values[i], i);
        }

        std::sort(indexed_p.begin(), indexed_p.end());

        for (size_t i = 0; i < indexed_p.size(); ++i) {
            double factor = static_cast<double>(p_values.size()) / (i + 1);
            adjusted[indexed_p[i].second] = std::min(1.0, indexed_p[i].first * factor);
        }
    }

    return adjusted;
}

double StatisticalTests::chi_square_p_value(double chi_square, int df) {
    if (chi_square <= 0 || df <= 0) {
        return 1.0;
    }

    // Use incomplete gamma function
    double p_value = 1.0 - incomplete_gamma(df / 2.0, chi_square / 2.0);
    return std::max(1e-16, std::min(1.0, p_value));
}

double StatisticalTests::normal_p_value(double z_score) {
    // Two-tailed normal p-value
    return 2.0 * (1.0 - standard_normal_cdf(std::abs(z_score)));
}

// Private helper functions
double StatisticalTests::davies_method(double q, const Vector& lambda) {
    // Simplified Davies method implementation
    // In practice, this would be more sophisticated

    if (lambda.size() == 0 || q <= 0) {
        return 1.0;
    }

    // Use Satterthwaite approximation as a fallback
    double mean_lambda = lambda.mean();
    double var_lambda = ((lambda.array() - mean_lambda).square()).mean();

    if (var_lambda <= 0) {
        // All eigenvalues are the same - use simple chi-square
        return chi_square_p_value(q / mean_lambda, lambda.size());
    }

    // Satterthwaite approximation
    double scale = var_lambda / mean_lambda;
    double df = mean_lambda * mean_lambda / var_lambda;

    return chi_square_p_value(q / scale, static_cast<int>(std::round(df)));
}

double StatisticalTests::incomplete_gamma(double s, double x) {
    // Simplified incomplete gamma function using series expansion
    // For production use, consider using a more robust implementation

    if (x <= 0) return 0.0;
    if (s <= 0) return 1.0;

    double sum = 1.0;
    double term = 1.0;
    double k = 1.0;

    // Series expansion
    while (term > 1e-10 && k < 1000) {
        term *= x / (s + k - 1.0);
        sum += term;
        k += 1.0;
    }

    double gamma_s = tgamma(s);  // Standard library gamma function
    return (pow(x, s) * exp(-x) * sum) / gamma_s;
}

double StatisticalTests::standard_normal_cdf(double x) {
    // Using complementary error function
    return 0.5 * (1.0 + erf(x / sqrt(2.0)));
}

} // namespace MetaSAIGE