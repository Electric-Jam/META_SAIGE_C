#ifndef R_INTERFACE_H
#define R_INTERFACE_H

#include "common.h"
#include <Rinternals.h>
#include <Rembedded.h>
#include <R_ext/Parse.h>

// Undefine R macros that conflict with C++
#ifdef length
#undef length
#endif
#ifdef error
#undef error
#endif

#include <string>
#include <vector>

namespace MetaSAIGE {

/**
 * @class RInterface
 * @brief Wrapper for R C API to call R functions from C++
 *
 * This class provides safe wrappers around R's C API for:
 * - Data conversion between Eigen and R (SEXP)
 * - Calling R functions with proper memory management
 * - Loading and using R packages (especially SKAT)
 */
class RInterface {
public:
    /**
     * @brief Initialize embedded R environment
     * @return true if successful, false otherwise
     *
     * This should be called once at program start.
     * Sets up R_HOME, initializes embedded R, and loads required packages.
     */
    static bool initialize();

    /**
     * @brief Check if R is initialized
     * @return true if R environment is ready
     */
    static bool is_initialized();

    /**
     * @brief Cleanup R environment at program exit
     */
    static void finalize();

    // ==================== Data Conversion ====================

    /**
     * @brief Convert Eigen Vector to R numeric vector (SEXP)
     * @param vec Eigen vector
     * @return R numeric vector (caller must PROTECT)
     */
    static SEXP vector_to_r(const Vector& vec);

    /**
     * @brief Convert R numeric vector to Eigen Vector
     * @param r_vec R numeric vector
     * @return Eigen vector
     */
    static Vector r_to_vector(SEXP r_vec);

    /**
     * @brief Convert Eigen Matrix to R matrix (SEXP)
     * @param mat Eigen matrix
     * @return R matrix (caller must PROTECT)
     *
     * Note: Handles column-major to row-major conversion
     */
    static SEXP matrix_to_r(const Matrix& mat);

    /**
     * @brief Convert R matrix to Eigen Matrix
     * @param r_mat R matrix
     * @return Eigen matrix
     */
    static Matrix r_to_matrix(SEXP r_mat);

    /**
     * @brief Convert std::vector<double> to R numeric vector
     * @param vec C++ vector
     * @return R numeric vector (caller must PROTECT)
     */
    static SEXP std_vector_to_r(const std::vector<double>& vec);

    // ==================== R Function Calls ====================

    /**
     * @brief Call an R function with arbitrary arguments
     * @param function_name Name of R function
     * @param args Vector of SEXP arguments
     * @return Result as SEXP (caller must PROTECT)
     *
     * Example:
     *   SEXP result = call_function("sum", {r_vec});
     */
    static SEXP call_function(const std::string& function_name,
                             const std::vector<SEXP>& args);

    /**
     * @brief Load an R package
     * @param package_name Name of package (e.g., "SKAT")
     * @return true if loaded successfully
     */
    static bool load_package(const std::string& package_name);

    /**
     * @brief Get a function from an R package namespace
     * @param package_name Package name
     * @param function_name Function name
     * @return Function object (caller must PROTECT)
     */
    static SEXP get_namespace_function(const std::string& package_name,
                                       const std::string& function_name);

    /**
     * @brief Evaluate an R expression
     * @param expr R expression as string
     * @return Result as SEXP (caller must PROTECT)
     *
     * Example:
     *   SEXP result = eval_expression("1 + 1");
     */
    static SEXP eval_expression(const std::string& expr);

    // ==================== SKAT-specific Functions ====================

    /**
     * @brief Call SKAT test using R's SKAT package
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param weights Variant weights
     * @return p-value
     */
    static double call_skat(const Vector& score_stats,
                           const Matrix& variance_matrix,
                           const Vector& weights);

    /**
     * @brief Call Burden test
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param weights Variant weights
     * @return p-value
     */
    static double call_burden(const Vector& score_stats,
                             const Matrix& variance_matrix,
                             const Vector& weights);

    /**
     * @brief Call SKAT-O test (optimal combination of SKAT and Burden)
     * @param score_stats Score statistics vector
     * @param variance_matrix Variance-covariance matrix
     * @param weights Variant weights
     * @return Pair of (p-value, optimal_rho)
     */
    static std::pair<double, double> call_skat_o(const Vector& score_stats,
                                                  const Matrix& variance_matrix,
                                                  const Vector& weights);

    /**
     * @brief Calculate eigenvalues of a matrix using R
     * @param matrix Input matrix
     * @return Vector of eigenvalues
     */
    static Vector calculate_eigenvalues(const Matrix& matrix);

    /**
     * @brief Call pchisq function from R
     * @param q Quantile
     * @param df Degrees of freedom
     * @param lower_tail If true, return P(X <= q), else P(X > q)
     * @return p-value
     */
    static double pchisq(double q, int df, bool lower_tail = false);

    /**
     * @brief Call qchisq function from R (inverse of pchisq)
     * @param p Probability
     * @param df Degrees of freedom
     * @param lower_tail If true, find q where P(X <= q) = p, else P(X > q) = p
     * @return Quantile value
     */
    static double qchisq(double p, int df, bool lower_tail = false);

    /**
     * @brief Call pcauchy function from R
     * @param q Quantile
     * @param location Location parameter (default 0)
     * @param scale Scale parameter (default 1)
     * @param lower_tail If true, return P(X <= q), else P(X > q)
     * @return p-value
     */
    static double pcauchy(double q, double location = 0.0, double scale = 1.0, bool lower_tail = true);

    /**
     * @brief Call SPAmeta function from SPAtest package for genomic control
     * @param signed_pvals Vector of signed p-values (sign(BETA) * p.value) from each cohort
     * @param gcmat Matrix of genotype counts [N_hom, N_het] (n_cohorts x 2)
     * @param ccsize_gc Matrix of case/control sizes [N_case, N_ctrl] (n_cohorts x 2)
     * @param cutoff_gc Cutoff parameter (default 0)
     * @return Adjusted p-value
     */
    static double call_spameta(const std::vector<double>& signed_pvals,
                               const std::vector<std::vector<int>>& gcmat,
                               const std::vector<std::vector<int>>& ccsize_gc,
                               double cutoff_gc = 0.0);

    // ==================== Utility Functions ====================

    /**
     * @brief Print an R object (for debugging)
     * @param obj R object to print
     */
    static void print_r_object(SEXP obj);

    /**
     * @brief Get type name of R object (for debugging)
     * @param obj R object
     * @return Type name as string
     */
    static std::string get_r_type(SEXP obj);

    /**
     * @brief Check if an R object is valid
     * @param obj R object
     * @return true if valid
     */
    static bool is_valid(SEXP obj);

private:
    static bool initialized_;

    /**
     * @brief Protected R expression evaluation with error handling
     * @param expr Parsed expression
     * @param env Environment to evaluate in
     * @return Result or R_NilValue on error
     */
    static SEXP protected_eval(SEXP expr, SEXP env);
};

} // namespace MetaSAIGE

#endif // R_INTERFACE_H
