#include "r_interface.h"
#include <iostream>
#include <stdexcept>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <iomanip>

namespace MetaSAIGE {

bool RInterface::initialized_ = false;

// ==================== Initialization ====================

bool RInterface::initialize() {
    if (initialized_) {
        return true;
    }

    try {
        // Set R_HOME if not already set
        if (getenv("R_HOME") == nullptr) {
            setenv("R_HOME", "/usr/lib/R", 1);
            std::cout << "[R C API] Set R_HOME=/usr/lib/R" << std::endl;
        }

        // Initialize embedded R
        const char* args[] = {"MetaSAIGE", "--slave", "--no-save", "--no-restore", "--silent"};
        Rf_initEmbeddedR(5, const_cast<char**>(args));
        std::cout << "[R C API] R environment initialized" << std::endl;

        // Mark as initialized before loading packages
        initialized_ = true;

        // Load required packages
        if (!load_package("SKAT")) {
            std::cerr << "[R C API] Warning: Failed to load SKAT package" << std::endl;
            initialized_ = false;
            return false;
        }

        if (!load_package("Matrix")) {
            std::cerr << "[R C API] Warning: Failed to load Matrix package" << std::endl;
            initialized_ = false;
            return false;
        }

        std::cout << "[R C API] All packages loaded successfully" << std::endl;
        return true;

    } catch (const std::exception& e) {
        std::cerr << "[R C API] Initialization failed: " << e.what() << std::endl;
        return false;
    }
}

bool RInterface::is_initialized() {
    return initialized_;
}

void RInterface::finalize() {
    if (initialized_) {
        Rf_endEmbeddedR(0);
        initialized_ = false;
        std::cout << "[R C API] R environment finalized" << std::endl;
    }
}

// ==================== Data Conversion ====================

SEXP RInterface::vector_to_r(const Vector& vec) {
    int n = vec.size();
    SEXP r_vec = PROTECT(Rf_allocVector(REALSXP, n));
    double* r_data = REAL(r_vec);

    for (int i = 0; i < n; i++) {
        r_data[i] = vec(i);
    }

    UNPROTECT(1);
    return r_vec;
}

Vector RInterface::r_to_vector(SEXP r_vec) {
    if (!Rf_isReal(r_vec)) {
        throw std::runtime_error("R object is not a numeric vector");
    }

    int n = Rf_length(r_vec);
    double* r_data = REAL(r_vec);

    Vector vec(n);
    for (int i = 0; i < n; i++) {
        vec(i) = r_data[i];
    }

    return vec;
}

SEXP RInterface::matrix_to_r(const Matrix& mat) {
    int nrows = mat.rows();
    int ncols = mat.cols();

    SEXP r_mat = PROTECT(Rf_allocMatrix(REALSXP, nrows, ncols));
    double* r_data = REAL(r_mat);

    // R uses column-major order, Eigen uses row-major by default
    for (int j = 0; j < ncols; j++) {
        for (int i = 0; i < nrows; i++) {
            r_data[j * nrows + i] = mat(i, j);
        }
    }

    UNPROTECT(1);
    return r_mat;
}

Matrix RInterface::r_to_matrix(SEXP r_mat) {
    if (!Rf_isMatrix(r_mat)) {
        throw std::runtime_error("R object is not a matrix");
    }

    SEXP dims = PROTECT(Rf_getAttrib(r_mat, R_DimSymbol));
    int nrows = INTEGER(dims)[0];
    int ncols = INTEGER(dims)[1];
    UNPROTECT(1);

    double* r_data = REAL(r_mat);
    Matrix mat(nrows, ncols);

    // Convert from column-major (R) to row-major (Eigen)
    for (int j = 0; j < ncols; j++) {
        for (int i = 0; i < nrows; i++) {
            mat(i, j) = r_data[j * nrows + i];
        }
    }

    return mat;
}

SEXP RInterface::std_vector_to_r(const std::vector<double>& vec) {
    int n = vec.size();
    SEXP r_vec = PROTECT(Rf_allocVector(REALSXP, n));
    double* r_data = REAL(r_vec);

    for (int i = 0; i < n; i++) {
        r_data[i] = vec[i];
    }

    UNPROTECT(1);
    return r_vec;
}

// ==================== R Function Calls ====================

SEXP RInterface::call_function(const std::string& function_name,
                               const std::vector<SEXP>& args) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    // Get function from global environment
    SEXP fun = PROTECT(Rf_install(function_name.c_str()));
    SEXP fun_obj = PROTECT(Rf_findFun(fun, R_GlobalEnv));

    if (fun_obj == R_UnboundValue) {
        UNPROTECT(2);
        throw std::runtime_error("Function not found: " + function_name);
    }

    // Build call
    SEXP call = PROTECT(Rf_allocVector(LANGSXP, args.size() + 1));
    SETCAR(call, fun_obj);

    SEXP tail = CDR(call);
    for (size_t i = 0; i < args.size(); i++) {
        SETCAR(tail, args[i]);
        tail = CDR(tail);
    }

    // Evaluate
    SEXP result = PROTECT(protected_eval(call, R_GlobalEnv));

    UNPROTECT(4);
    return result;
}

bool RInterface::load_package(const std::string& package_name) {
    if (!initialized_) {
        std::cerr << "[R C API] Cannot load package: R not initialized" << std::endl;
        return false;
    }

    std::cout << "[R C API] Attempting to load package: " << package_name << std::endl;

    // Create library(package_name) call
    SEXP lib_call = PROTECT(Rf_lang2(
        Rf_install("library"),
        Rf_mkString(package_name.c_str())
    ));

    int error = 0;
    SEXP result = PROTECT(R_tryEval(lib_call, R_GlobalEnv, &error));

    if (error) {
        std::cerr << "[R C API] Failed to load package " << package_name << std::endl;
        UNPROTECT(2);
        return false;
    }

    UNPROTECT(2);
    std::cout << "[R C API] Successfully loaded package: " << package_name << std::endl;
    return true;
}

SEXP RInterface::get_namespace_function(const std::string& package_name,
                                        const std::string& function_name) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    // Get namespace
    SEXP ns_call = PROTECT(Rf_lang2(
        Rf_install("getNamespace"),
        Rf_mkString(package_name.c_str())
    ));
    SEXP ns = PROTECT(protected_eval(ns_call, R_GlobalEnv));

    // Get function from namespace
    SEXP fun = PROTECT(Rf_findVarInFrame(ns, Rf_install(function_name.c_str())));

    if (fun == R_UnboundValue) {
        UNPROTECT(3);
        throw std::runtime_error("Function " + function_name +
                                " not found in package " + package_name);
    }

    UNPROTECT(3);
    return fun;
}

SEXP RInterface::eval_expression(const std::string& expr) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    ParseStatus status;
    SEXP parsed_expr = PROTECT(R_ParseVector(
        Rf_mkString(expr.c_str()), -1, &status, R_NilValue));

    if (status != PARSE_OK) {
        UNPROTECT(1);
        throw std::runtime_error("Failed to parse R expression: " + expr);
    }

    SEXP result = PROTECT(protected_eval(VECTOR_ELT(parsed_expr, 0), R_GlobalEnv));
    UNPROTECT(2);

    return result;
}

// ==================== SKAT-specific Functions ====================

double RInterface::call_skat(const Vector& score_stats,
                             const Matrix& variance_matrix,
                             const Vector& weights) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    try {
        int n = score_stats.size();

        // Convert data to R objects
        SEXP r_scores = PROTECT(vector_to_r(score_stats));
        SEXP r_variance = PROTECT(matrix_to_r(variance_matrix));
        SEXP r_weights = PROTECT(vector_to_r(weights));

        // Calculate weighted variance matrix
        SEXP weighted_var = PROTECT(Rf_allocMatrix(REALSXP, n, n));
        double* wv_data = REAL(weighted_var);

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                wv_data[j * n + i] = variance_matrix(i, j) *
                                     sqrt(weights(i) * weights(j));
            }
        }

        // Calculate Q statistic
        double Q = 0.0;
        for (int i = 0; i < n; i++) {
            double weighted_score = score_stats(i) * weights(i);
            Q += weighted_score * weighted_score;
        }

        // Get eigenvalues using R's eigen function
        SEXP eigen_call = PROTECT(Rf_lang3(
            Rf_install("eigen"),
            weighted_var,
            Rf_ScalarLogical(1)  // only.values = TRUE
        ));
        SEXP eigen_result = PROTECT(protected_eval(eigen_call, R_GlobalEnv));
        SEXP eigenvalues = PROTECT(VECTOR_ELT(eigen_result, 0));

        // Call SKAT's Get_PValue.Lambda function
        SEXP get_pvalue_fun = PROTECT(get_namespace_function("SKAT", "Get_PValue.Lambda"));

        SEXP pval_call = PROTECT(Rf_lang3(
            get_pvalue_fun,
            Rf_ScalarReal(Q),
            eigenvalues
        ));

        SEXP pval_result = PROTECT(protected_eval(pval_call, R_GlobalEnv));

        // Extract p-value from result list
        SEXP pval_element = PROTECT(VECTOR_ELT(pval_result, 0));
        double p_value = REAL(pval_element)[0];

        UNPROTECT(11);

        // Clamp p-value to valid range
        return std::max(1e-16, std::min(1.0, p_value));

    } catch (const std::exception& e) {
        std::cerr << "[R C API] SKAT test error: " << e.what() << std::endl;
        return 1.0;
    }
}

double RInterface::call_burden(const Vector& score_stats,
                               const Matrix& variance_matrix,
                               const Vector& weights) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    try {
        // Calculate burden score (weighted sum)
        double burden_score = 0.0;
        for (int i = 0; i < score_stats.size(); i++) {
            burden_score += weights(i) * score_stats(i);
        }

        // Calculate burden variance
        double burden_var = 0.0;
        for (int i = 0; i < score_stats.size(); i++) {
            for (int j = 0; j < score_stats.size(); j++) {
                burden_var += weights(i) * weights(j) * variance_matrix(i, j);
            }
        }

        if (burden_var <= 0) {
            return 1.0;
        }

        // Calculate test statistic (chi-square with 1 df)
        double test_stat = (burden_score * burden_score) / burden_var;

        // Use R's pchisq for p-value
        double p_value = pchisq(test_stat, 1, false);

        return std::max(1e-16, std::min(1.0, p_value));

    } catch (const std::exception& e) {
        std::cerr << "[R C API] Burden test error: " << e.what() << std::endl;
        return 1.0;
    }
}

std::pair<double, double> RInterface::call_skat_o(const Vector& score_stats,
                                                   const Matrix& variance_matrix,
                                                   const Vector& weights) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    try {
        int n = score_stats.size();

        // ===== DIAGNOSTIC OUTPUT =====
        std::cout << "\n[SKAT-O DIAGNOSTIC] Number of variants: " << n << std::endl;
        std::cout << "[SKAT-O DIAGNOSTIC] Score statistics:" << std::endl;
        for (int i = 0; i < std::min(n, 10); i++) {
            std::cout << "  [" << i << "] score=" << score_stats(i)
                     << ", weight=" << weights(i) << std::endl;
        }
        if (n > 10) std::cout << "  ... (showing first 10 of " << n << ")" << std::endl;

        std::cout << "[SKAT-O DIAGNOSTIC] Variance matrix diagonal:" << std::endl;
        for (int i = 0; i < std::min(n, 10); i++) {
            std::cout << "  [" << i << "] var=" << variance_matrix(i, i) << std::endl;
        }
        if (n > 10) std::cout << "  ... (showing first 10 of " << n << ")" << std::endl;

        double score_sum = score_stats.sum();
        double var_trace = variance_matrix.trace();
        std::cout << "[SKAT-O DIAGNOSTIC] Sum of scores: " << score_sum << std::endl;
        std::cout << "[SKAT-O DIAGNOSTIC] Trace of variance: " << var_trace << std::endl;
        // ===== END DIAGNOSTIC OUTPUT =====

        // Convert data to R objects (WITHOUT pre-weighting)
        // Met_SKAT_Get_Pvalue_Hybrid expects scores as column matrix (like cbind in R)
        // First create score vector, then convert to column matrix
        SEXP r_scores_vec = PROTECT(vector_to_r(score_stats));

        // Convert vector to column matrix using cbind
        std::string cbind_code = ".tmp_scores_matrix <- cbind(.tmp_scores_vec)";
        Rf_setVar(Rf_install(".tmp_scores_vec"), r_scores_vec, R_GlobalEnv);
        SEXP cbind_result = PROTECT(eval_expression(cbind_code));
        Rf_setVar(Rf_install(".tmp_scores_matrix"), cbind_result, R_GlobalEnv);
        UNPROTECT(2);  // r_scores_vec and cbind_result

        SEXP r_variance = PROTECT(matrix_to_r(variance_matrix));

        // Create rho vector (matching R's r.all)
        std::vector<double> rho_values = {0, 0.01, 0.04, 0.09, 0.25, 0.5, 1.0};
        SEXP r_rhos = PROTECT(std_vector_to_r(rho_values));

        // pval_cutoff for hybrid method (default 0.01)
        SEXP r_pval_cutoff = PROTECT(Rf_ScalarReal(0.01));

        // Assign to R global environment
        Rf_setVar(Rf_install(".tmp_variance"), r_variance, R_GlobalEnv);
        Rf_setVar(Rf_install(".tmp_rhos"), r_rhos, R_GlobalEnv);
        Rf_setVar(Rf_install(".tmp_pval_cutoff"), r_pval_cutoff, R_GlobalEnv);

        UNPROTECT(3);

        // Call Met_SKAT_Get_Pvalue_Hybrid (matching R's MetaSAIGE implementation)
        // This uses the hybrid approach: Cauchy combination first, then full SKAT-O if needed
        // Use ::: to access unexported function from SKAT package
        std::string r_code = "SKAT:::Met_SKAT_Get_Pvalue_Hybrid(Score=.tmp_scores_matrix, Phi=.tmp_variance, r.corr=.tmp_rhos, method='davies', pval_cutoff=.tmp_pval_cutoff)";
        SEXP result = PROTECT(eval_expression(r_code));

        // Debug: print result structure
        std::cout << "[R C API] Met_SKAT_Get_Pvalue_Hybrid returned, type: " << get_r_type(result) << std::endl;

        // Get list names
        SEXP names = PROTECT(Rf_getAttrib(result, R_NamesSymbol));

        if (names != R_NilValue) {
            std::cout << "[R C API] Result has " << Rf_length(result) << " elements:" << std::endl;
            for (int i = 0; i < Rf_length(result); i++) {
                const char* name = CHAR(STRING_ELT(names, i));
                std::cout << "  [" << i << "] " << name << " (type: " << get_r_type(VECTOR_ELT(result, i)) << ")" << std::endl;
            }
        }

        // Find indices for p.value and rho
        int pval_idx = -1, rho_idx = -1;
        for (int i = 0; i < Rf_length(result); i++) {
            const char* name = CHAR(STRING_ELT(names, i));
            if (strcmp(name, "p.value") == 0) {
                pval_idx = i;
            } else if (strcmp(name, "rho") == 0) {
                rho_idx = i;
            }
        }

        double p_value = 1.0;
        double optimal_rho = 0.5;

        if (pval_idx >= 0) {
            SEXP pval_elem = VECTOR_ELT(result, pval_idx);
            std::cout << "[R C API] p.value element type: " << get_r_type(pval_elem) << ", length: " << Rf_length(pval_elem) << std::endl;
            if (Rf_isReal(pval_elem) && Rf_length(pval_elem) > 0) {
                p_value = REAL(pval_elem)[0];
                std::cout << "[R C API] Extracted p-value (raw double): " << std::scientific << std::setprecision(15) << p_value << std::endl;
                std::cout << "[R C API] Is p-value zero? " << (p_value == 0.0 ? "YES" : "NO") << std::endl;
                std::cout << "[R C API] Is p-value < 1e-300? " << (p_value < 1e-300 ? "YES" : "NO") << std::endl;
            }
        } else {
            std::cout << "[R C API] Warning: p.value not found in result" << std::endl;
        }

        if (rho_idx >= 0) {
            SEXP rho_elem = VECTOR_ELT(result, rho_idx);
            if (Rf_isReal(rho_elem) && Rf_length(rho_elem) > 0) {
                optimal_rho = REAL(rho_elem)[0];
                std::cout << "[R C API] Extracted rho: " << optimal_rho << std::endl;
            }
        }

        UNPROTECT(2);

        // Clean up temporary variables
        Rf_setVar(Rf_install(".tmp_scores_vec"), R_NilValue, R_GlobalEnv);
        Rf_setVar(Rf_install(".tmp_scores_matrix"), R_NilValue, R_GlobalEnv);
        Rf_setVar(Rf_install(".tmp_variance"), R_NilValue, R_GlobalEnv);
        Rf_setVar(Rf_install(".tmp_rhos"), R_NilValue, R_GlobalEnv);
        Rf_setVar(Rf_install(".tmp_pval_cutoff"), R_NilValue, R_GlobalEnv);

        // Clamp p-value to valid range [0, 1], but allow values smaller than 1e-16
        // R can return extremely small p-values like 1e-22 which are valid
        p_value = std::max(0.0, std::min(1.0, p_value));
        return {p_value, optimal_rho};

    } catch (const std::exception& e) {
        std::cerr << "[R C API] SKAT-O test error: " << e.what() << std::endl;
        return {1.0, 0.5};
    }
}

Vector RInterface::calculate_eigenvalues(const Matrix& matrix) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    SEXP r_matrix = PROTECT(matrix_to_r(matrix));

    SEXP eigen_call = PROTECT(Rf_lang3(
        Rf_install("eigen"),
        r_matrix,
        Rf_ScalarLogical(1)  // only.values = TRUE
    ));

    SEXP eigen_result = PROTECT(protected_eval(eigen_call, R_GlobalEnv));
    SEXP eigenvalues = PROTECT(VECTOR_ELT(eigen_result, 0));

    Vector result = r_to_vector(eigenvalues);

    UNPROTECT(4);
    return result;
}

double RInterface::pchisq(double q, int df, bool lower_tail) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    // Use eval_expression approach instead of Rf_lang4 for better compatibility
    std::ostringstream cmd;
    cmd << std::setprecision(15) << "pchisq(" << q << ", " << df << ", lower.tail="
        << (lower_tail ? "TRUE" : "FALSE") << ")";

    std::cout << "[R C API DEBUG] Evaluating: " << cmd.str() << std::endl;

    SEXP result = PROTECT(eval_expression(cmd.str()));

    if (result == R_NilValue || TYPEOF(result) != REALSXP) {
        std::cerr << "[R C API DEBUG] pchisq evaluation failed or returned wrong type!" << std::endl;
        UNPROTECT(1);
        return 1.0;
    }

    double p_value = REAL(result)[0];
    std::cout << "[R C API DEBUG] pchisq returned: " << p_value << std::endl;

    UNPROTECT(1);
    return p_value;
}

double RInterface::qchisq(double p, int df, bool lower_tail) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    // Use eval_expression with explicit parameter names to ensure correctness
    std::ostringstream cmd;
    cmd << std::setprecision(15) << "qchisq(" << p << ", df=" << df
        << ", lower.tail=" << (lower_tail ? "TRUE" : "FALSE") << ")";

    SEXP result = PROTECT(eval_expression(cmd.str()));

    if (result == R_NilValue || TYPEOF(result) != REALSXP || LENGTH(result) == 0) {
        UNPROTECT(1);
        throw std::runtime_error("qchisq call failed");
    }

    double quantile = REAL(result)[0];
    UNPROTECT(1);
    return quantile;
}

double RInterface::pcauchy(double q, double location, double scale, bool lower_tail) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    // Call R's pcauchy function: pcauchy(q, location, scale, lower.tail)
    std::ostringstream cmd;
    cmd << std::setprecision(15) << "pcauchy(" << q << ", location=" << location
        << ", scale=" << scale << ", lower.tail=" << (lower_tail ? "TRUE" : "FALSE") << ")";

    SEXP result = PROTECT(eval_expression(cmd.str()));

    if (result == R_NilValue || TYPEOF(result) != REALSXP || LENGTH(result) == 0) {
        UNPROTECT(1);
        throw std::runtime_error("pcauchy call failed");
    }

    double pval = REAL(result)[0];
    UNPROTECT(1);
    return pval;
}

// ==================== Utility Functions ====================

void RInterface::print_r_object(SEXP obj) {
    if (!initialized_) {
        return;
    }

    SEXP print_call = PROTECT(Rf_lang2(Rf_install("print"), obj));
    protected_eval(print_call, R_GlobalEnv);
    UNPROTECT(1);
}

std::string RInterface::get_r_type(SEXP obj) {
    switch (TYPEOF(obj)) {
        case NILSXP: return "NULL";
        case LGLSXP: return "logical";
        case INTSXP: return "integer";
        case REALSXP: return "numeric";
        case STRSXP: return "character";
        case VECSXP: return "list";
        case CLOSXP: return "function";
        case ENVSXP: return "environment";
        default: return "unknown";
    }
}

bool RInterface::is_valid(SEXP obj) {
    return obj != nullptr && obj != R_NilValue;
}

SEXP RInterface::protected_eval(SEXP expr, SEXP env) {
    int error = 0;
    SEXP result = R_tryEval(expr, env, &error);

    if (error) {
        throw std::runtime_error("R evaluation error");
    }

    return result;
}

double RInterface::call_spameta(const std::vector<double>& signed_pvals,
                                const std::vector<std::vector<int>>& gcmat,
                                const std::vector<std::vector<int>>& ccsize_gc,
                                double cutoff_gc) {
    if (!initialized_) {
        throw std::runtime_error("R not initialized");
    }

    if (signed_pvals.empty() || gcmat.empty() || ccsize_gc.empty()) {
        return 1.0;  // Return non-significant p-value if no data
    }

    if (gcmat.size() != signed_pvals.size() || ccsize_gc.size() != signed_pvals.size()) {
        std::cerr << "[SPAmeta] Warning: Input size mismatch" << std::endl;
        return 1.0;
    }

    // Ensure SPAtest package is loaded
    if (!load_package("SPAtest")) {
        std::cerr << "[SPAmeta] Warning: Could not load SPAtest package" << std::endl;
        return 1.0;
    }

    int n_cohorts = signed_pvals.size();

    // Create R vectors and matrices
    SEXP r_pvals = PROTECT(Rf_allocVector(REALSXP, n_cohorts));
    SEXP r_gcmat = PROTECT(Rf_allocMatrix(INTSXP, n_cohorts, 2));
    SEXP r_ccsize = PROTECT(Rf_allocMatrix(INTSXP, n_cohorts, 2));

    // Fill signed p-values
    for (int i = 0; i < n_cohorts; ++i) {
        REAL(r_pvals)[i] = signed_pvals[i];
    }

    // Fill GCmat (homozygous and heterozygous counts)
    for (int i = 0; i < n_cohorts; ++i) {
        if (gcmat[i].size() != 2) {
            std::cerr << "[SPAmeta] Error: gcmat row " << i << " must have 2 columns" << std::endl;
            UNPROTECT(3);
            return 1.0;
        }
        INTEGER(r_gcmat)[i] = gcmat[i][0];  // N_hom (column 1, row i)
        INTEGER(r_gcmat)[i + n_cohorts] = gcmat[i][1];  // N_het (column 2, row i)
    }

    // Fill CCsize.GC (case and control counts)
    for (int i = 0; i < n_cohorts; ++i) {
        if (ccsize_gc[i].size() != 2) {
            std::cerr << "[SPAmeta] Error: ccsize_gc row " << i << " must have 2 columns" << std::endl;
            UNPROTECT(3);
            return 1.0;
        }
        INTEGER(r_ccsize)[i] = ccsize_gc[i][0];  // N_case (column 1, row i)
        INTEGER(r_ccsize)[i + n_cohorts] = ccsize_gc[i][1];  // N_ctrl (column 2, row i)
    }

    // Build SPAmeta call string
    // SPAmeta(pvalue.GC = signed_pvals, GCmat = gcmat, CCsize.GC = ccsize_gc, Cutoff.GC = 0)
    // We'll use eval_expression by setting up the R objects in the global environment

    // Set variables in R global environment (use .tmp prefix to avoid name conflicts)
    Rf_defineVar(Rf_install(".tmp.spameta.pvals"), r_pvals, R_GlobalEnv);
    Rf_defineVar(Rf_install(".tmp.spameta.gcmat"), r_gcmat, R_GlobalEnv);
    Rf_defineVar(Rf_install(".tmp.spameta.ccsize"), r_ccsize, R_GlobalEnv);

    // Construct and evaluate the SPAmeta call
    std::ostringstream cmd;
    cmd << std::setprecision(15) << "SPAtest::SPAmeta(pvalue.GC = .tmp.spameta.pvals, "
        << "GCmat = .tmp.spameta.gcmat, CCsize.GC = .tmp.spameta.ccsize, Cutoff.GC = "
        << cutoff_gc << ")";

    std::cout << "[SPAmeta DEBUG] Calling: " << cmd.str() << std::endl;

    SEXP result = PROTECT(eval_expression(cmd.str()));

    double adj_pval = 1.0;
    if (result != R_NilValue && TYPEOF(result) == REALSXP && LENGTH(result) > 0) {
        adj_pval = REAL(result)[0];
        std::cout << "[SPAmeta DEBUG] Adjusted p-value: " << adj_pval << std::endl;
    } else {
        std::cerr << "[SPAmeta] Warning: SPAmeta returned invalid result" << std::endl;
    }

    // Clean up temporary variables
    Rf_defineVar(Rf_install(".tmp.spameta.pvals"), R_NilValue, R_GlobalEnv);
    Rf_defineVar(Rf_install(".tmp.spameta.gcmat"), R_NilValue, R_GlobalEnv);
    Rf_defineVar(Rf_install(".tmp.spameta.ccsize"), R_NilValue, R_GlobalEnv);

    UNPROTECT(4);  // r_pvals, r_gcmat, r_ccsize, result
    return std::abs(adj_pval);  // Return absolute value as R does
}

} // namespace MetaSAIGE
