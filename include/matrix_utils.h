#pragma once

#include "common.h"
#include <Eigen/Eigenvalues>

namespace MetaSAIGE {

class MatrixUtils {
public:
    /**
     * Convert sparse matrix to dense matrix
     * @param sparse_mat Input sparse matrix
     * @return Dense matrix
     */
    static Matrix sparse_to_dense(const SparseMatrix& sparse_mat);

    /**
     * Extract submatrix using indices
     * @param matrix Input matrix
     * @param indices Vector of row/column indices
     * @return Submatrix
     */
    static Matrix extract_submatrix(const Matrix& matrix, const std::vector<int>& indices);

    /**
     * Extract submatrix from sparse matrix using indices
     * @param sparse_matrix Input sparse matrix
     * @param indices Vector of row/column indices
     * @return Dense submatrix
     */
    static Matrix extract_submatrix_sparse(const SparseMatrix& sparse_matrix,
                                          const std::vector<int>& indices);

    /**
     * Compute eigenvalues of a symmetric matrix
     * @param matrix Input symmetric matrix
     * @return Vector of eigenvalues in descending order
     */
    static Vector compute_eigenvalues(const Matrix& matrix);

    /**
     * Compute eigenvalues and eigenvectors of a symmetric matrix
     * @param matrix Input symmetric matrix
     * @return Pair of eigenvalues and eigenvectors
     */
    static std::pair<Vector, Matrix> compute_eigen_decomposition(const Matrix& matrix);

    /**
     * Check if matrix is positive definite
     * @param matrix Input matrix
     * @return True if positive definite
     */
    static bool is_positive_definite(const Matrix& matrix);

    /**
     * Compute matrix pseudoinverse using SVD
     * @param matrix Input matrix
     * @param tolerance Tolerance for singular values
     * @return Pseudoinverse matrix
     */
    static Matrix pseudoinverse(const Matrix& matrix, double tolerance = 1e-10);

    /**
     * Regularize matrix by adding small value to diagonal
     * @param matrix Input matrix (modified in place)
     * @param lambda Regularization parameter
     */
    static void regularize_matrix(Matrix& matrix, double lambda = 1e-8);

    /**
     * Combine multiple matrices block-diagonally
     * @param matrices Vector of matrices to combine
     * @return Block diagonal matrix
     */
    static Matrix create_block_diagonal(const std::vector<Matrix>& matrices);

    /**
     * Compute quadratic form x^T * A * x
     * @param x Vector
     * @param A Matrix
     * @return Scalar result
     */
    static double quadratic_form(const Vector& x, const Matrix& A);

    /**
     * Check if matrix is symmetric within tolerance
     * @param matrix Input matrix
     * @param tolerance Tolerance for symmetry check
     * @return True if symmetric
     */
    static bool is_symmetric(const Matrix& matrix, double tolerance = 1e-10);

    /**
     * Make matrix symmetric by averaging with its transpose
     * @param matrix Input matrix (modified in place)
     */
    static void make_symmetric(Matrix& matrix);

    /**
     * Compute matrix condition number
     * @param matrix Input matrix
     * @return Condition number
     */
    static double condition_number(const Matrix& matrix);

    /**
     * Apply weights to variance-covariance matrix
     * @param cov_matrix Input covariance matrix
     * @param weights Weight vector
     * @return Weighted covariance matrix
     */
    static Matrix apply_weights_to_covariance(const Matrix& cov_matrix, const Vector& weights);

private:
    /**
     * Check matrix dimensions for compatibility
     * @param A First matrix
     * @param B Second matrix
     * @param operation Operation name for error messages
     * @return True if compatible
     */
    static bool check_dimensions(const Matrix& A, const Matrix& B, const std::string& operation);

    /**
     * Clamp eigenvalues to positive values
     * @param eigenvalues Input eigenvalues (modified in place)
     * @param min_value Minimum eigenvalue
     */
    static void clamp_eigenvalues(Vector& eigenvalues, double min_value = 1e-10);
};

} // namespace MetaSAIGE