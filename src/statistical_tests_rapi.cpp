#include "statistical_tests.h"
#include "r_interface.h"
#include "matrix_utils.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <iostream>

// Include R math functions outside namespace to avoid macro conflicts
extern "C" {
    #include <Rmath.h>
}

// Undefine R macros that conflict with our code
#ifdef pchisq
#undef pchisq
#endif
#ifdef qchisq
#undef qchisq
#endif
#ifdef pcauchy
#undef pcauchy
#endif

namespace MetaSAIGE {

// ==================== SKAT Tests ====================

double StatisticalTests::skat_test(const Vector& score_stats,
                                  const Matrix& variance_matrix,
                                  const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    try {
        // Initialize R if not already done
        if (!RInterface::is_initialized()) {
            if (!RInterface::initialize()) {
                std::cerr << "[Statistical Tests] Failed to initialize R" << std::endl;
                return 1.0;
            }
        }

        // Use weights if provided, otherwise uniform weights
        Vector effective_weights = weights.size() > 0 ? weights : Vector::Ones(score_stats.size());

        // Call R's SKAT implementation
        double p_value = RInterface::call_skat(score_stats, variance_matrix, effective_weights);

        return p_value;

    } catch (const std::exception& e) {
        std::cerr << "[Statistical Tests] SKAT test error: " << e.what() << std::endl;
        return 1.0;
    }
}

double StatisticalTests::burden_test(const Vector& score_stats,
                                    const Matrix& variance_matrix,
                                    const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    try {
        // Initialize R if not already done
        if (!RInterface::is_initialized()) {
            if (!RInterface::initialize()) {
                std::cerr << "[Statistical Tests] Failed to initialize R" << std::endl;
                return 1.0;
            }
        }

        // Use weights if provided, otherwise uniform weights
        Vector effective_weights = weights.size() > 0 ? weights : Vector::Ones(score_stats.size());

        // Call R's burden test implementation
        double p_value = RInterface::call_burden(score_stats, variance_matrix, effective_weights);

        return p_value;

    } catch (const std::exception& e) {
        std::cerr << "[Statistical Tests] Burden test error: " << e.what() << std::endl;
        return 1.0;
    }
}

std::pair<double, double> StatisticalTests::skat_o_test(const Vector& score_stats,
                                                       const Matrix& variance_matrix,
                                                       const Vector& weights) {
    if (score_stats.size() == 0) {
        return {1.0, 0.5};
    }

    try {
        // Initialize R if not already done
        if (!RInterface::is_initialized()) {
            if (!RInterface::initialize()) {
                std::cerr << "[Statistical Tests] Failed to initialize R" << std::endl;
                return {1.0, 0.5};
            }
        }

        // Use weights if provided, otherwise uniform weights
        Vector effective_weights = weights.size() > 0 ? weights : Vector::Ones(score_stats.size());

        // Call R's SKAT-O implementation
        auto result = RInterface::call_skat_o(score_stats, variance_matrix, effective_weights);

        return result;

    } catch (const std::exception& e) {
        std::cerr << "[Statistical Tests] SKAT-O test error: " << e.what() << std::endl;
        return {1.0, 0.5};
    }
}

// ==================== Cauchy Combination Test ====================

double StatisticalTests::cauchy_combination_test(const std::vector<double>& p_values,
                                                const std::vector<double>& weights) {
    if (p_values.empty()) {
        return 1.0;
    }

    try {
        // Check for NA values
        for (double p : p_values) {
            if (std::isnan(p)) {
                std::cerr << "Error: Cannot have NAs in p-values for CCT!" << std::endl;
                return 1.0;
            }
        }

        // Check if all p-values are between 0 and 1
        for (double p : p_values) {
            if (p < 0.0 || p > 1.0) {
                std::cerr << "Error: All p-values must be between 0 and 1!" << std::endl;
                return 1.0;
            }
        }

        // Check for exactly 0 or 1 p-values (matching R lines 1463-1474)
        bool is_zero = false;
        bool is_one = false;
        for (double p : p_values) {
            if (p == 0.0) is_zero = true;
            if (p == 1.0) is_one = true;
        }

        if (is_zero) {
            return 0.0;
        }

        if (is_one) {
            // Return min p-value times number of tests
            double min_p = *std::min_element(p_values.begin(), p_values.end());
            return std::min(1.0, min_p * p_values.size());
        }

        // Setup weights (default: equal weights)
        std::vector<double> effective_weights = weights;
        if (effective_weights.empty() || effective_weights.size() != p_values.size()) {
            effective_weights.resize(p_values.size(), 1.0 / p_values.size());
        } else {
            // Normalize weights (R line 1484)
            double sum_weights = 0.0;
            for (double w : effective_weights) {
                sum_weights += w;
            }
            for (size_t i = 0; i < effective_weights.size(); ++i) {
                effective_weights[i] /= sum_weights;
            }
        }

        // Calculate CCT statistic (R lines 1487-1494)
        double cct_stat = 0.0;
        bool has_small_pvals = false;

        // Check for very small p-values
        for (double p : p_values) {
            if (p < 1e-16) {
                has_small_pvals = true;
                break;
            }
        }

        if (!has_small_pvals) {
            // No very small p-values (R line 1490)
            for (size_t i = 0; i < p_values.size(); ++i) {
                cct_stat += effective_weights[i] * std::tan((0.5 - p_values[i]) * M_PI);
            }
        } else {
            // Has very small p-values - use special formula (R lines 1492-1493)
            for (size_t i = 0; i < p_values.size(); ++i) {
                if (p_values[i] < 1e-16) {
                    cct_stat += (effective_weights[i] / p_values[i]) / M_PI;
                } else {
                    cct_stat += effective_weights[i] * std::tan((0.5 - p_values[i]) * M_PI);
                }
            }
        }

        // Convert to p-value (R lines 1497-1500)
        double pval;
        if (cct_stat > 1e+15) {
            // Very large test statistic (R line 1498)
            pval = (1.0 / cct_stat) / M_PI;
        } else {
            // Use R's pcauchy function: pval = 1 - pcauchy(cct_stat)
            // Initialize R interface if needed
            if (!RInterface::is_initialized()) {
                RInterface::initialize();
            }
            pval = RInterface::pcauchy(cct_stat, 0.0, 1.0, false);  // location=0, scale=1, lower.tail=FALSE
        }

        return pval;

    } catch (const std::exception& e) {
        std::cerr << "[Statistical Tests] Cauchy combination error: " << e.what() << std::endl;
        return 1.0;
    }
}

// ==================== Weight Calculation ====================

Vector StatisticalTests::calculate_beta_weights(const Vector& maf_vector) {
    Vector weights(maf_vector.size());

    for (int i = 0; i < maf_vector.size(); ++i) {
        double maf = std::min(maf_vector(i), 1.0 - maf_vector(i));

        // Use R's dbeta function directly through R C API
        // dbeta(x, shape1, shape2, log=FALSE)
        // Beta(1, 25) weights commonly used in SKAT
        if (maf > 0 && maf < 1.0) {
            weights(i) = Rf_dbeta(maf, 1.0, 25.0, 0);  // 0 = don't use log scale
        } else {
            weights(i) = 0.0;
        }
    }

    return weights;
}

// ==================== Variant Collapsing ====================

std::tuple<Vector, Matrix, std::vector<int>> StatisticalTests::apply_collapsing(
    const Vector& score_stats,
    const Matrix& variance_matrix,
    const Vector& maf_vector,
    const Vector& mac_vector,
    int mac_cutoff
) {
    std::vector<int> ultra_rare_indices;
    std::vector<int> common_indices;

    // Separate variants by MAC
    for (int i = 0; i < mac_vector.size(); ++i) {
        if (mac_vector(i) < mac_cutoff) {
            ultra_rare_indices.push_back(i);
        } else {
            common_indices.push_back(i);
        }
    }

    // If no ultra-rare variants, return original data
    if (ultra_rare_indices.empty()) {
        return {score_stats, variance_matrix, {}};
    }

    // Create collapsed data structure
    int new_size = common_indices.size() + 1; // +1 for collapsed variant
    Vector collapsed_scores(new_size);
    Matrix collapsed_variance(new_size, new_size);

    // Copy common variants
    for (size_t i = 0; i < common_indices.size(); ++i) {
        collapsed_scores(i) = score_stats(common_indices[i]);
        for (size_t j = 0; j < common_indices.size(); ++j) {
            collapsed_variance(i, j) = variance_matrix(common_indices[i], common_indices[j]);
        }
    }

    // Sum ultra-rare variants into collapsed variant
    if (new_size > static_cast<int>(common_indices.size())) {
        double sum_score = 0.0;
        for (int idx : ultra_rare_indices) {
            sum_score += score_stats(idx);
        }
        collapsed_scores(new_size - 1) = sum_score;

        // Calculate covariance between common and collapsed variants
        for (size_t i = 0; i < common_indices.size(); ++i) {
            double sum_cov = 0.0;
            for (int idx : ultra_rare_indices) {
                sum_cov += variance_matrix(common_indices[i], idx);
            }
            collapsed_variance(i, new_size - 1) = sum_cov;
            collapsed_variance(new_size - 1, i) = sum_cov;
        }

        // Calculate variance of collapsed variant
        double sum_var = 0.0;
        for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
            for (size_t j = 0; j < ultra_rare_indices.size(); ++j) {
                sum_var += variance_matrix(ultra_rare_indices[i], ultra_rare_indices[j]);
            }
        }
        collapsed_variance(new_size - 1, new_size - 1) = sum_var;
    }

    return {collapsed_scores, collapsed_variance, ultra_rare_indices};
}

// ==================== P-value Calculations ====================

double StatisticalTests::chi_square_p_value(double chi_square, int df) {
    if (chi_square < 0 || df <= 0) {
        return 1.0;
    }

    try {
        // Initialize R if not already done
        if (!RInterface::is_initialized()) {
            if (!RInterface::initialize()) {
                std::cerr << "[Statistical Tests] Failed to initialize R" << std::endl;
                return 1.0;
            }
        }

        // Use R's pchisq function for accuracy
        double p_value = RInterface::pchisq(chi_square, df, false);
        return p_value;

    } catch (const std::exception& e) {
        std::cerr << "[Statistical Tests] Chi-square p-value error: " << e.what() << std::endl;
        return 1.0;
    }
}

double StatisticalTests::normal_p_value(double z_score) {
    // Two-tailed test
    return 2.0 * (1.0 - standard_normal_cdf(std::abs(z_score)));
}

double StatisticalTests::standard_normal_cdf(double x) {
    // Use error function for standard normal CDF
    // Φ(x) = 0.5 * [1 + erf(x / sqrt(2))]
    return 0.5 * (1.0 + std::erf(x / std::sqrt(2.0)));
}

// ==================== Placeholder Functions ====================

std::vector<double> StatisticalTests::adjust_p_values(const std::vector<double>& p_values,
                                                      const std::string& method) {
    // TODO: Implement multiple testing correction
    // For now, return original p-values
    std::cerr << "[Statistical Tests] Warning: Multiple testing correction not implemented" << std::endl;
    return p_values;
}

double StatisticalTests::davies_method(double q_stat, const Vector& eigenvalues) {
    // This is handled by R's SKAT package
    // Not needed as standalone function
    return 1.0;
}

double StatisticalTests::incomplete_gamma(double s, double x) {
    // Not needed - chi-square calculations use R's pchisq
    return 1.0;
}

} // namespace MetaSAIGE
