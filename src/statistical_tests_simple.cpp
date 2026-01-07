#include "statistical_tests.h"
#include "matrix_utils.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <unistd.h>

namespace MetaSAIGE {

// Helper function to write data to temporary files
std::string write_temp_file(const std::string& prefix, const std::string& data) {
    char temp_path[] = "/tmp/metasaige_XXXXXX";
    int fd = mkstemp(temp_path);
    if (fd == -1) {
        throw std::runtime_error("Failed to create temporary file");
    }

    std::ofstream file(temp_path);
    file << data;
    file.close();
    close(fd);

    return std::string(temp_path);
}

// Helper function to call R script for statistical calculations
std::tuple<double, double, double, double> call_r_statistical_tests(
    const Vector& score_stats,
    const Matrix& variance_matrix,
    const Vector& weights
) {
    try {
        // Write score statistics to temporary file
        std::stringstream scores_ss;
        for (int i = 0; i < score_stats.size(); i++) {
            scores_ss << score_stats(i) << "\n";
        }
        std::string scores_file = write_temp_file("scores", scores_ss.str());

        // Write variance matrix to temporary file
        std::stringstream variance_ss;
        for (int i = 0; i < variance_matrix.rows(); i++) {
            for (int j = 0; j < variance_matrix.cols(); j++) {
                variance_ss << variance_matrix(i, j);
                if (j < variance_matrix.cols() - 1) variance_ss << "\t";
            }
            variance_ss << "\n";
        }
        std::string variance_file = write_temp_file("variance", variance_ss.str());

        // Write weights to temporary file
        std::stringstream weights_ss;
        if (weights.size() > 0) {
            for (int i = 0; i < weights.size(); i++) {
                weights_ss << weights(i) << "\n";
            }
        }
        std::string weights_file = write_temp_file("weights", weights_ss.str());

        // Output file for results
        std::string output_file = write_temp_file("output", "");

        // Construct R command
        std::string r_executable = "/usr/bin/Rscript";
        std::string r_script = "/home/parkej95/leelab/META_SAIGE_C/statistical_calculator.R";

        std::stringstream cmd_ss;
        cmd_ss << r_executable << " " << r_script << " "
               << scores_file << " " << variance_file << " "
               << weights_file << " " << output_file;

        std::string command = cmd_ss.str();
        std::cout << "[DEBUG] Executing R script: " << command << std::endl;

        // Execute R script
        int result = system(command.c_str());

        // Read results
        double skat_pval = 1.0, burden_pval = 1.0, skato_pval = 1.0, optimal_rho = 0.5;

        if (result == 0) {
            std::ifstream results_file(output_file);
            std::string line;

            // Skip header line
            if (std::getline(results_file, line)) {
                // Read data line
                if (std::getline(results_file, line)) {
                    std::istringstream iss(line);
                    std::string token;

                    if (std::getline(iss, token, '\t')) skat_pval = std::stod(token);
                    if (std::getline(iss, token, '\t')) burden_pval = std::stod(token);
                    if (std::getline(iss, token, '\t')) skato_pval = std::stod(token);
                    if (std::getline(iss, token, '\t')) optimal_rho = std::stod(token);
                }
            }
            results_file.close();
        }

        // Keep temporary files for debugging (comment out to clean up)
        std::cout << "[DEBUG] Temporary files created:" << std::endl;
        std::cout << "  Scores: " << scores_file << std::endl;
        std::cout << "  Variance: " << variance_file << std::endl;
        std::cout << "  Weights: " << weights_file << std::endl;
        std::cout << "  Output: " << output_file << std::endl;
        std::cout << "  SKAT p-value: " << skat_pval << std::endl;
        std::cout << "  Burden p-value: " << burden_pval << std::endl;
        std::cout << "  SKAT-O p-value: " << skato_pval << std::endl;

        // Clean up temporary files (disabled for debugging)
        // unlink(scores_file.c_str());
        // unlink(variance_file.c_str());
        // unlink(weights_file.c_str());
        // unlink(output_file.c_str());

        return std::make_tuple(skat_pval, burden_pval, skato_pval, optimal_rho);

    } catch (const std::exception& e) {
        std::cerr << "Error calling R statistical tests: " << e.what() << std::endl;
        return std::make_tuple(1.0, 1.0, 1.0, 0.5);
    }
}

double StatisticalTests::skat_test(const Vector& score_stats,
                                  const Matrix& variance_matrix,
                                  const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    auto results = call_r_statistical_tests(score_stats, variance_matrix, weights);
    return std::get<0>(results);  // SKAT p-value
}

double StatisticalTests::burden_test(const Vector& score_stats,
                                    const Matrix& variance_matrix,
                                    const Vector& weights) {
    if (score_stats.size() == 0) {
        return 1.0;
    }

    auto results = call_r_statistical_tests(score_stats, variance_matrix, weights);
    return std::get<1>(results);  // Burden p-value
}

std::pair<double, double> StatisticalTests::skat_o_test(const Vector& score_stats,
                                                       const Matrix& variance_matrix,
                                                       const Vector& weights) {
    if (score_stats.size() == 0) {
        return {1.0, 0.5};
    }

    auto results = call_r_statistical_tests(score_stats, variance_matrix, weights);
    return {std::get<2>(results), std::get<3>(results)};  // SKAT-O p-value and optimal rho
}

double StatisticalTests::cauchy_combination_test(const std::vector<double>& p_values,
                                                const std::vector<double>& weights) {
    if (p_values.empty()) {
        return 1.0;
    }

    try {
        // Standard Cauchy combination implementation
        double cauchy_stat = 0.0;
        double total_weight = 0.0;

        for (size_t i = 0; i < p_values.size(); i++) {
            double w = (weights.size() > i) ? weights[i] : (1.0 / p_values.size());
            double p = std::max(1e-16, std::min(1.0 - 1e-16, p_values[i]));

            cauchy_stat += w * tan(M_PI * (0.5 - p));
            total_weight += w;
        }

        // Normalize by total weight
        if (total_weight > 0) {
            cauchy_stat /= total_weight;
        }

        // Convert to p-value
        double p_cauchy = 0.5 - atan(cauchy_stat) / M_PI;
        return std::max(1e-16, std::min(1.0, p_cauchy));

    } catch (const std::exception& e) {
        std::cerr << "Error in Cauchy combination: " << e.what() << std::endl;
        return 1.0;
    }
}

// Keep the other helper methods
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

// Placeholder implementations for methods not used with R approach
double StatisticalTests::davies_method(double q_stat, const Vector& eigenvalues) {
    return 1.0; // Not used with R approach
}

std::vector<double> StatisticalTests::adjust_p_values(const std::vector<double>& p_values,
                                                     const std::string& method) {
    // Simple Bonferroni correction as fallback
    std::vector<double> adjusted(p_values.size());
    for (size_t i = 0; i < p_values.size(); i++) {
        adjusted[i] = std::min(1.0, p_values[i] * p_values.size());
    }
    return adjusted;
}

double StatisticalTests::chi_square_p_value(double chi_square, int df) {
    // Simplified chi-square p-value calculation
    if (df == 1) {
        return 2.0 * (1.0 - standard_normal_cdf(sqrt(chi_square)));
    }
    return 1.0; // Fallback
}

double StatisticalTests::normal_p_value(double z_score) {
    return 2.0 * (1.0 - standard_normal_cdf(abs(z_score)));
}

double StatisticalTests::incomplete_gamma(double s, double x) {
    // Placeholder implementation
    return 1.0;
}

double StatisticalTests::standard_normal_cdf(double x) {
    // Approximate standard normal CDF using error function
    return 0.5 * (1.0 + erf(x / sqrt(2.0)));
}

} // namespace MetaSAIGE