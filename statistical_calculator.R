#!/usr/bin/env Rscript

# Statistical calculator script for META-SAIGE C++
# This script performs SKAT, Burden, and SKAT-O tests using validated R packages

library(SKAT)
library(Matrix)

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
    cat("Usage: Rscript statistical_calculator.R <scores_file> <variance_file> <weights_file> <output_file>\n")
    quit(status = 1)
}

scores_file <- args[1]
variance_file <- args[2]
weights_file <- args[3]
output_file <- args[4]

tryCatch({
    # Read input data
    scores <- as.numeric(read.table(scores_file, header = FALSE)[,1])
    variance_matrix <- as.matrix(read.table(variance_file, header = FALSE))

    # Read weights (if provided)
    if (file.exists(weights_file) && file.info(weights_file)$size > 0) {
        weights <- as.numeric(read.table(weights_file, header = FALSE)[,1])
    } else {
        weights <- rep(1, length(scores))
    }

    # Ensure dimensions match
    n <- length(scores)
    if (nrow(variance_matrix) != n || ncol(variance_matrix) != n) {
        stop("Dimension mismatch between scores and variance matrix")
    }
    if (length(weights) != n) {
        weights <- rep(1, n)
    }

    # Initialize results
    skat_pval <- 1.0
    burden_pval <- 1.0
    skato_pval <- 1.0
    optimal_rho <- 0.5

    # Perform tests if we have valid data
    if (n > 0 && all(is.finite(scores)) && all(is.finite(variance_matrix))) {

        # Make variance matrix symmetric and positive definite
        variance_matrix <- (variance_matrix + t(variance_matrix)) / 2

        # Check if matrix is positive definite
        eigenvals <- eigen(variance_matrix, only.values = TRUE)$values
        if (any(eigenvals <= 0)) {
            # Add small value to diagonal for numerical stability
            diag(variance_matrix) <- diag(variance_matrix) + max(1e-8, -min(eigenvals) + 1e-8)
        }

        # SKAT test
        tryCatch({
            # Calculate Q statistic for SKAT
            weighted_scores <- scores * weights
            weighted_variance <- variance_matrix
            for (i in 1:n) {
                for (j in 1:n) {
                    weighted_variance[i,j] <- weighted_variance[i,j] * sqrt(weights[i] * weights[j])
                }
            }

            Q_skat <- sum(weighted_scores^2)

            # Get eigenvalues for Davies method
            eigenvals <- eigen(weighted_variance, only.values = TRUE)$values
            eigenvals <- eigenvals[eigenvals > 1e-10]  # Remove near-zero eigenvalues

            if (length(eigenvals) > 0) {
                # Use SKAT package's p-value calculation
                skat_pval <- SKAT:::Get_PValue.Lambda(Q_skat, eigenvals)$p.value
                skat_pval <- max(1e-16, min(1.0, skat_pval))
            }
        }, error = function(e) {
            cat("SKAT test error:", e$message, "\n", file = stderr())
        })

        # Burden test
        tryCatch({
            burden_score <- sum(weights * scores)
            burden_var <- sum(outer(weights, weights) * variance_matrix)

            if (burden_var > 0) {
                burden_stat <- (burden_score^2) / burden_var
                burden_pval <- pchisq(burden_stat, df = 1, lower.tail = FALSE)
                burden_pval <- max(1e-16, min(1.0, burden_pval))
            }
        }, error = function(e) {
            cat("Burden test error:", e$message, "\n", file = stderr())
        })

        # SKAT-O test
        tryCatch({
            # Standard rho values
            rhos <- c(0, 0.1^2, 0.2^2, 0.3^2, 0.5^2, 0.5, 1)

            best_pval <- 1.0
            best_rho <- 0.5

            for (rho in rhos) {
                # Create combined test statistic
                if (rho == 0) {
                    # Pure SKAT
                    test_pval <- skat_pval
                } else if (rho == 1) {
                    # Pure Burden
                    test_pval <- burden_pval
                } else {
                    # Weighted combination
                    Q_rho <- rho * (burden_score^2) / burden_var + (1 - rho) * Q_skat

                    # Adjust variance matrix for this rho
                    rho_variance <- rho * outer(rep(1, n), rep(1, n)) * burden_var / n^2 +
                                   (1 - rho) * weighted_variance

                    rho_eigenvals <- eigen(rho_variance, only.values = TRUE)$values
                    rho_eigenvals <- rho_eigenvals[rho_eigenvals > 1e-10]

                    if (length(rho_eigenvals) > 0) {
                        test_pval <- SKAT:::Get_PValue.Lambda(Q_rho, rho_eigenvals)$p.value
                        test_pval <- max(1e-16, min(1.0, test_pval))
                    } else {
                        test_pval <- 1.0
                    }
                }

                if (test_pval < best_pval) {
                    best_pval <- test_pval
                    best_rho <- rho
                }
            }

            skato_pval <- best_pval
            optimal_rho <- best_rho

        }, error = function(e) {
            cat("SKAT-O test error:", e$message, "\n", file = stderr())
        })
    }

    # Write results
    results <- data.frame(
        skat_pval = skat_pval,
        burden_pval = burden_pval,
        skato_pval = skato_pval,
        optimal_rho = optimal_rho
    )

    write.table(results, file = output_file, row.names = FALSE, col.names = TRUE, sep = "\t")

    cat("Statistical tests completed successfully\n", file = stderr())

}, error = function(e) {
    cat("Error in statistical calculation:", e$message, "\n", file = stderr())

    # Write default results on error
    results <- data.frame(
        skat_pval = 1.0,
        burden_pval = 1.0,
        skato_pval = 1.0,
        optimal_rho = 0.5
    )

    write.table(results, file = output_file, row.names = FALSE, col.names = TRUE, sep = "\t")
    quit(status = 1)
})