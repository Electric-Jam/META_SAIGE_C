#include "matrix_utils.h"
#include <iostream>
#include <algorithm>

namespace MetaSAIGE {

Matrix MatrixUtils::sparse_to_dense(const SparseMatrix& sparse_mat) {
    return Matrix(sparse_mat);
}

Matrix MatrixUtils::extract_submatrix(const Matrix& matrix, const std::vector<int>& indices) {
    if (indices.empty()) {
        return Matrix(0, 0);
    }

    Matrix submatrix(indices.size(), indices.size());

    for (size_t i = 0; i < indices.size(); ++i) {
        for (size_t j = 0; j < indices.size(); ++j) {
            if (indices[i] < matrix.rows() && indices[j] < matrix.cols()) {
                submatrix(i, j) = matrix(indices[i], indices[j]);
            } else {
                submatrix(i, j) = 0.0;
            }
        }
    }

    return submatrix;
}

Matrix MatrixUtils::extract_submatrix_sparse(const SparseMatrix& sparse_matrix,
                                            const std::vector<int>& indices) {
    if (indices.empty()) {
        return Matrix(0, 0);
    }

    Matrix submatrix = Matrix::Zero(indices.size(), indices.size());

    // Iterate through non-zero elements of sparse matrix
    for (int k = 0; k < sparse_matrix.outerSize(); ++k) {
        for (SparseMatrix::InnerIterator it(sparse_matrix, k); it; ++it) {
            int row = it.row();
            int col = it.col();
            double value = it.value();

            // Find positions in the index list
            auto row_it = std::find(indices.begin(), indices.end(), row);
            auto col_it = std::find(indices.begin(), indices.end(), col);

            if (row_it != indices.end() && col_it != indices.end()) {
                int new_row = std::distance(indices.begin(), row_it);
                int new_col = std::distance(indices.begin(), col_it);
                submatrix(new_row, new_col) = value;
            }
        }
    }

    return submatrix;
}

Vector MatrixUtils::compute_eigenvalues(const Matrix& matrix) {
    if (!is_symmetric(matrix)) {
        std::cerr << "Warning: Matrix is not symmetric, making it symmetric" << std::endl;
        Matrix sym_matrix = (matrix + matrix.transpose()) / 2.0;
        Eigen::SelfAdjointEigenSolver<Matrix> solver(sym_matrix);
        return solver.eigenvalues().reverse();
    }

    Eigen::SelfAdjointEigenSolver<Matrix> solver(matrix);
    if (solver.info() != Eigen::Success) {
        throw MetaSAIGEException("Eigenvalue decomposition failed");
    }

    // Return eigenvalues in descending order
    return solver.eigenvalues().reverse();
}

std::pair<Vector, Matrix> MatrixUtils::compute_eigen_decomposition(const Matrix& matrix) {
    if (!is_symmetric(matrix)) {
        Matrix sym_matrix = (matrix + matrix.transpose()) / 2.0;
        Eigen::SelfAdjointEigenSolver<Matrix> solver(sym_matrix);
        return {solver.eigenvalues().reverse(), solver.eigenvectors().rowwise().reverse()};
    }

    Eigen::SelfAdjointEigenSolver<Matrix> solver(matrix);
    if (solver.info() != Eigen::Success) {
        throw MetaSAIGEException("Eigenvalue decomposition failed");
    }

    // Return eigenvalues and eigenvectors in descending order
    return {solver.eigenvalues().reverse(), solver.eigenvectors().rowwise().reverse()};
}

bool MatrixUtils::is_positive_definite(const Matrix& matrix) {
    if (!is_symmetric(matrix)) {
        return false;
    }

    Vector eigenvals = compute_eigenvalues(matrix);
    return (eigenvals.array() > 1e-10).all();
}

Matrix MatrixUtils::pseudoinverse(const Matrix& matrix, double tolerance) {
    Eigen::JacobiSVD<Matrix> svd(matrix, Eigen::ComputeFullU | Eigen::ComputeFullV);

    Vector singular_values = svd.singularValues();
    Vector inv_singular_values = Vector::Zero(singular_values.size());

    for (int i = 0; i < singular_values.size(); ++i) {
        if (singular_values(i) > tolerance) {
            inv_singular_values(i) = 1.0 / singular_values(i);
        }
    }

    return svd.matrixV() * inv_singular_values.asDiagonal() * svd.matrixU().transpose();
}

void MatrixUtils::regularize_matrix(Matrix& matrix, double lambda) {
    for (int i = 0; i < matrix.rows() && i < matrix.cols(); ++i) {
        matrix(i, i) += lambda;
    }
}

Matrix MatrixUtils::create_block_diagonal(const std::vector<Matrix>& matrices) {
    if (matrices.empty()) {
        return Matrix(0, 0);
    }

    // Calculate total dimensions
    int total_rows = 0, total_cols = 0;
    for (const auto& mat : matrices) {
        total_rows += mat.rows();
        total_cols += mat.cols();
    }

    Matrix block_diag = Matrix::Zero(total_rows, total_cols);

    int row_offset = 0, col_offset = 0;
    for (const auto& mat : matrices) {
        block_diag.block(row_offset, col_offset, mat.rows(), mat.cols()) = mat;
        row_offset += mat.rows();
        col_offset += mat.cols();
    }

    return block_diag;
}

double MatrixUtils::quadratic_form(const Vector& x, const Matrix& A) {
    if (x.size() != A.rows() || A.rows() != A.cols()) {
        throw MetaSAIGEException("Incompatible dimensions for quadratic form");
    }
    return x.transpose() * A * x;
}

bool MatrixUtils::is_symmetric(const Matrix& matrix, double tolerance) {
    if (matrix.rows() != matrix.cols()) {
        return false;
    }
    return matrix.isApprox(matrix.transpose(), tolerance);
}

void MatrixUtils::make_symmetric(Matrix& matrix) {
    if (matrix.rows() != matrix.cols()) {
        throw MetaSAIGEException("Cannot make non-square matrix symmetric");
    }
    Matrix symmetric = (matrix + matrix.transpose()) / 2.0;
    // Ensure exact symmetry by copying upper triangle to lower triangle
    for (int i = 0; i < symmetric.rows(); ++i) {
        for (int j = 0; j < i; ++j) {
            symmetric(i, j) = symmetric(j, i);
        }
    }
    matrix = symmetric;
}

double MatrixUtils::condition_number(const Matrix& matrix) {
    Eigen::JacobiSVD<Matrix> svd(matrix);
    Vector singular_values = svd.singularValues();

    if (singular_values.size() == 0) {
        return std::numeric_limits<double>::infinity();
    }

    double max_sv = singular_values.maxCoeff();
    double min_sv = singular_values.minCoeff();

    if (min_sv < 1e-15) {
        return std::numeric_limits<double>::infinity();
    }

    return max_sv / min_sv;
}

Matrix MatrixUtils::apply_weights_to_covariance(const Matrix& cov_matrix, const Vector& weights) {
    if (cov_matrix.rows() != weights.size() || cov_matrix.cols() != weights.size()) {
        throw MetaSAIGEException("Weight vector size must match covariance matrix dimensions");
    }

    // Apply weights: W * Cov * W where W is diagonal weight matrix
    Matrix weighted_cov = cov_matrix;
    for (int i = 0; i < weighted_cov.rows(); ++i) {
        for (int j = 0; j < weighted_cov.cols(); ++j) {
            weighted_cov(i, j) *= weights(i) * weights(j);
        }
    }

    return weighted_cov;
}

// Private helper functions
bool MatrixUtils::check_dimensions(const Matrix& A, const Matrix& B, const std::string& operation) {
    if (operation == "multiplication") {
        return A.cols() == B.rows();
    } else if (operation == "addition" || operation == "subtraction") {
        return A.rows() == B.rows() && A.cols() == B.cols();
    }
    return false;
}

void MatrixUtils::clamp_eigenvalues(Vector& eigenvalues, double min_value) {
    for (int i = 0; i < eigenvalues.size(); ++i) {
        eigenvalues(i) = std::max(eigenvalues(i), min_value);
    }
}

} // namespace MetaSAIGE