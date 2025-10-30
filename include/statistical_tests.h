#pragma once

#include "common.h"

namespace MetaSAIGE {

class StatisticalTests {
public:
    /**
     * Perform SKAT test
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param weights Optional weights for variants
     * @return P-value
     */
    static double skat_test(const Vector& score_stats,
                           const Matrix& variance_matrix,
                           const Vector& weights = Vector());

    /**
     * Perform burden test (collapsing test)
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param weights Optional weights for variants
     * @return P-value
     */
    static double burden_test(const Vector& score_stats,
                             const Matrix& variance_matrix,
                             const Vector& weights = Vector());

    /**
     * Perform SKAT-O test (optimal combination of SKAT and burden)
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param weights Optional weights for variants
     * @param rho_values Vector of rho values for SKAT-O
     * @return P-value and optimal rho
     */
    static std::pair<double, double> skat_o_test(const Vector& score_stats,
                                                 const Matrix& variance_matrix,
                                                 const Vector& weights = Vector());

    /**
     * Cauchy combination test
     * @param p_values Vector of p-values to combine
     * @param weights Optional weights for p-values
     * @return Combined p-value
     */
    static double cauchy_combination_test(const std::vector<double>& p_values,
                                         const std::vector<double>& weights = std::vector<double>());

    /**
     * Calculate beta weights (as used in SKAT)
     * @param maf Minor allele frequencies
     * @param beta_params Beta distribution parameters (default: [1,1])
     * @return Weight vector
     */
    static Vector calculate_beta_weights(const Vector& maf);

    /**
     * Apply collapsing to ultra-rare variants
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param maf Minor allele frequencies
     * @param mac Minor allele counts
     * @param mac_cutoff MAC cutoff for ultra-rare variants
     * @return Collapsed score stat, variance, and indices of collapsed variants
     */
    static std::tuple<Vector, Matrix, std::vector<int>>
        apply_collapsing(const Vector& score_stats,
                        const Matrix& variance_matrix,
                        const Vector& maf,
                        const Vector& mac,
                        int mac_cutoff);

    /**
     * Adjust p-values using multiple testing correction methods
     * @param p_values Vector of p-values
     * @param method Correction method ("bonferroni", "fdr", etc.)
     * @return Adjusted p-values
     */
    static std::vector<double> adjust_p_values(const std::vector<double>& p_values,
                                              const std::string& method = "bonferroni");

    /**
     * Calculate chi-square p-value
     * @param chi_square Chi-square statistic
     * @param df Degrees of freedom
     * @return P-value
     */
    static double chi_square_p_value(double chi_square, int df);

    /**
     * Calculate normal p-value (two-tailed)
     * @param z_score Z-score
     * @return P-value
     */
    static double normal_p_value(double z_score);

private:
    /**
     * Davies method for computing SKAT p-values
     * @param q Q statistic from SKAT
     * @param lambda Eigenvalues of the variance matrix
     * @return P-value
     */
    static double davies_method(double q, const Vector& lambda);

    /**
     * Incomplete gamma function (used in chi-square calculations)
     * @param s Shape parameter
     * @param x Value
     * @return Incomplete gamma value
     */
    static double incomplete_gamma(double s, double x);

    /**
     * Standard normal CDF
     * @param x Value
     * @return CDF value
     */
    static double standard_normal_cdf(double x);
};

} // namespace MetaSAIGE