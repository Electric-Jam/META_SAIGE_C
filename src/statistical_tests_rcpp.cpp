#include "statistical_tests.h"
#include "matrix_utils.h"
#include <Rcpp.h>
#include <Rembedded.h>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <iostream>

using namespace Rcpp;

namespace MetaSAIGE {

// Initialize R environment and packages once
class RInitializer {
public:
    static bool initialized;
    static void initialize() {
        if (!initialized) {
            try {
                // Set R_HOME environment variable if not already set
                if (getenv("R_HOME") == nullptr) {
                    setenv("R_HOME", "/usr/lib/R", 1);
                }

                // Initialize embedded R (only once)
                const char* args[] = {"MetaSAIGE", "--slave", "--no-save", "--no-restore", "--silent"};
                Rf_initEmbeddedR(5, const_cast<char**>(args));

                // Load required packages
                Environment base = Environment::global_env();
                Function library = base["library"];
                library("SKAT");
                library("SPAtest");
                library("Matrix");

                std::cout << "[Rcpp] R environment initialized and packages loaded successfully" << std::endl;
                initialized = true;
            } catch(const std::exception& e) {
                std::cerr << "[Rcpp] Error initializing R: " << e.what() << std::endl;
                throw;
            }
        }
    }
};

bool RInitializer::initialized = false;

double StatisticalTests::skat_test(const Vector& score_stats,
                                  const Matrix& variance_matrix,
                                  const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    try {
        RInitializer::initialize();

        // Convert Eigen data to R objects
        int n = score_stats.size();
        NumericVector r_scores(n);
        NumericMatrix r_variance(n, n);
        NumericVector r_weights(n);

        for (int i = 0; i < n; i++) {
            r_scores[i] = score_stats(i);
            r_weights[i] = weights.size() > 0 ? weights(i) : 1.0;
            for (int j = 0; j < n; j++) {
                r_variance(i, j) = variance_matrix(i, j);
            }
        }

        // Call SKAT test via Rcpp
        Environment base = Environment::global_env();
        Function skat_test = base["SKAT"];

        // Create SKAT null model (simplified - in practice would need phenotype data)
        // For now, use score statistics directly as this matches META-SAIGE approach

        // Calculate Q statistic (weighted sum of squares)
        double Q = 0.0;
        for (int i = 0; i < n; i++) {
            Q += r_weights[i] * r_scores[i] * r_scores[i];
        }

        // Use Davies method via SKAT package
        Environment skat_env = Environment::namespace_env("SKAT");
        Function get_pvalue = skat_env["Get_PValue"];

        // Get eigenvalues of weighted variance matrix
        NumericMatrix weighted_var(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                weighted_var(i, j) = r_variance(i, j) * sqrt(r_weights[i] * r_weights[j]);
            }
        }

        Function eigen = base["eigen"];
        List eigen_result = eigen(weighted_var, Named("only.values") = true);
        NumericVector eigenvals = eigen_result["values"];

        // Call SKAT p-value calculation
        List pval_result = get_pvalue(Q, eigenvals);
        double pvalue = as<double>(pval_result["p.value"]);

        return std::max(1e-16, std::min(1.0, pvalue));

    } catch(const std::exception& e) {
        std::cerr << "Error in SKAT test: " << e.what() << std::endl;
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
        RInitializer::initialize();

        // For burden test: sum weighted score statistics
        Vector effective_weights = weights.size() > 0 ? weights : Vector::Ones(score_stats.size());
        double burden_score = 0.0;
        double burden_var = 0.0;

        for (int i = 0; i < score_stats.size(); i++) {
            burden_score += effective_weights(i) * score_stats(i);
            for (int j = 0; j < score_stats.size(); j++) {
                burden_var += effective_weights(i) * effective_weights(j) * variance_matrix(i, j);
            }
        }

        if (burden_var <= 0) {
            return 1.0;
        }

        // Calculate test statistic (chi-square with 1 df)
        double test_stat = (burden_score * burden_score) / burden_var;

        // Use R's pchisq for p-value calculation
        Environment base = Environment::global_env();
        Function pchisq = base["pchisq"];

        NumericVector pval_result = pchisq(test_stat, 1, Named("lower.tail") = false);
        double pvalue = pval_result[0];

        return std::max(1e-16, std::min(1.0, pvalue));

    } catch(const std::exception& e) {
        std::cerr << "Error in Burden test: " << e.what() << std::endl;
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
        RInitializer::initialize();

        // Convert data to R
        int n = score_stats.size();
        NumericVector r_scores(n);
        NumericMatrix r_variance(n, n);
        NumericVector r_weights(n);

        for (int i = 0; i < n; i++) {
            r_scores[i] = score_stats(i);
            r_weights[i] = weights.size() > 0 ? weights(i) : 1.0;
            for (int j = 0; j < n; j++) {
                r_variance(i, j) = variance_matrix(i, j);
            }
        }

        // Use SKAT package for SKAT-O test
        Environment skat_env = Environment::namespace_env("SKAT");
        Function skat_o = skat_env["SKAT_Optimal_Unified_Q"];

        // Standard rho values for SKAT-O
        NumericVector rhos = NumericVector::create(0, 0.1*0.1, 0.2*0.2, 0.3*0.3, 0.5*0.5, 0.5, 1.0);

        List skat_o_result = skat_o(r_scores, r_variance, r_weights, rhos);

        double pvalue = as<double>(skat_o_result["p.value"]);
        double optimal_rho = as<double>(skat_o_result["rho"]);

        return {std::max(1e-16, std::min(1.0, pvalue)), optimal_rho};

    } catch(const std::exception& e) {
        std::cerr << "Error in SKAT-O test: " << e.what() << std::endl;
        return {1.0, 0.5};
    }
}

double StatisticalTests::cauchy_combination_test(const std::vector<double>& p_values,
                                                const std::vector<double>& weights) {
    if (p_values.empty()) {
        return 1.0;
    }

    try {
        RInitializer::initialize();

        // Use R's implementation for Cauchy combination
        Environment base = Environment::global_env();

        NumericVector r_pvals(p_values.size());
        NumericVector r_weights(p_values.size());

        for (size_t i = 0; i < p_values.size(); i++) {
            r_pvals[i] = p_values[i];
            r_weights[i] = weights.size() > i ? weights[i] : 1.0 / p_values.size();
        }

        // Implement Cauchy combination using R functions
        Function tan_fn = base["tan"];
        Function atan_fn = base["atan"];

        double cauchy_stat = 0.0;
        for (size_t i = 0; i < p_values.size(); i++) {
            double p = std::max(1e-16, std::min(1.0 - 1e-16, p_values[i]));
            NumericVector tan_result = tan_fn(M_PI * (0.5 - p));
            cauchy_stat += r_weights[i] * tan_result[0];
        }

        NumericVector atan_result = atan_fn(cauchy_stat);
        double p_cauchy = 0.5 - atan_result[0] / M_PI;

        return std::max(1e-16, std::min(1.0, p_cauchy));

    } catch(const std::exception& e) {
        std::cerr << "Error in Cauchy combination: " << e.what() << std::endl;
        return 1.0;
    }
}

// Keep the other methods as simplified versions for now
Vector StatisticalTests::calculate_beta_weights(const Vector& maf_vector) {
    Vector weights(maf_vector.size());
    for (int i = 0; i < maf_vector.size(); ++i) {
        double maf = std::min(maf_vector(i), 1.0 - maf_vector(i));
        // Beta(1, 25) weights commonly used in SKAT
        weights(i) = std::pow(maf * (1.0 - maf), -0.5) * std::pow(1.0 - maf, 24);
    }
    return weights;
}

std::tuple<Vector, Matrix, std::vector<int>> StatisticalTests::apply_collapsing(
    const Vector& score_stats,
    const Matrix& variance_matrix,
    const Vector& maf_vector,
    const Vector& mac_vector,
    int mac_cutoff
) {
    std::vector<int> ultra_rare_indices;
    std::vector<int> common_indices;

    for (int i = 0; i < mac_vector.size(); ++i) {
        if (mac_vector(i) < mac_cutoff) {
            ultra_rare_indices.push_back(i);
        } else {
            common_indices.push_back(i);
        }
    }

    if (ultra_rare_indices.empty()) {
        return {score_stats, variance_matrix, {}};
    }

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

    // Sum ultra-rare variants
    if (new_size > static_cast<int>(common_indices.size())) {
        double sum_score = 0.0;
        for (int idx : ultra_rare_indices) {
            sum_score += score_stats(idx);
        }
        collapsed_scores(new_size - 1) = sum_score;

        // Variance for collapsed variant
        for (size_t i = 0; i < common_indices.size(); ++i) {
            double sum_cov = 0.0;
            for (int idx : ultra_rare_indices) {
                sum_cov += variance_matrix(common_indices[i], idx);
            }
            collapsed_variance(i, new_size - 1) = sum_cov;
            collapsed_variance(new_size - 1, i) = sum_cov;
        }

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

// Placeholder for davies_method - not needed with Rcpp approach
double StatisticalTests::davies_method(double q_stat, const Vector& eigenvalues) {
    // This method is now handled by R's SKAT package
    return 1.0;
}

// Helper function for normal distribution
double StatisticalTests::standard_normal_cdf(double x) {
    return 0.5 * (1.0 + erf(x / sqrt(2.0)));
}

// Calculate p-value from z-score
double StatisticalTests::normal_p_value(double z_score) {
    return 2.0 * (1.0 - standard_normal_cdf(abs(z_score)));
}

// Placeholder for incomplete_gamma
double StatisticalTests::incomplete_gamma(double s, double x) {
    return 1.0;
}

// Placeholder for adjust_p_values
std::vector<double> StatisticalTests::adjust_p_values(const std::vector<double>& p_values, const std::string& method) {
    return p_values;
}

} // namespace MetaSAIGE