#include "data_loader.h"
#include "statistical_tests.h"
#include "matrix_utils.h"
#include "io_utils.h"
#include <iostream>
#include <cassert>

using namespace MetaSAIGE;

void test_matrix_utils() {
    std::cout << "Testing matrix utilities..." << std::endl;

    // Test basic matrix operations - create non-symmetric matrix
    Matrix test_matrix(3, 3);
    test_matrix << 1, 2, 3,
                   4, 5, 6,
                   7, 8, 9;

    // Test symmetry check
    assert(!MatrixUtils::is_symmetric(test_matrix));

    MatrixUtils::make_symmetric(test_matrix);

    // The matrix should now be numerically symmetric (within floating point precision)
    // Use a reasonable tolerance for floating point operations
    assert(MatrixUtils::is_symmetric(test_matrix, 1e-12));

    // Test eigenvalue computation
    Vector eigenvals = MatrixUtils::compute_eigenvalues(test_matrix);
    assert(eigenvals.size() == 3);

    std::cout << "Matrix utils tests passed!" << std::endl;
}

void test_statistical_tests() {
    std::cout << "Testing statistical functions..." << std::endl;

    // Test beta weights calculation
    Vector maf(5);
    maf << 0.01, 0.05, 0.1, 0.2, 0.3;

    Vector weights = StatisticalTests::calculate_beta_weights(maf);
    assert(weights.size() == 5);
    assert(weights.sum() > 0);

    // Test normal p-value calculation
    double p_val = StatisticalTests::normal_p_value(1.96);
    assert(p_val > 0.04 && p_val < 0.06);  // Should be approximately 0.05

    // Test Cauchy combination
    std::vector<double> p_values = {0.1, 0.2, 0.3, 0.4, 0.5};
    double cauchy_p = StatisticalTests::cauchy_combination_test(p_values);
    assert(cauchy_p > 0 && cauchy_p < 1);

    std::cout << "Statistical tests passed!" << std::endl;
}

void test_io_utils() {
    std::cout << "Testing I/O utilities..." << std::endl;

    // Test string splitting
    std::vector<std::string> tokens = IOUtils::split_string("a,b,c,d", ',');
    assert(tokens.size() == 4);
    assert(tokens[0] == "a");
    assert(tokens[3] == "d");

    // Test result formatting
    MetaAnalysisResult result;
    result.chr = "7";
    result.gene = "GCK";
    result.group = "lof_0.01";
    result.p_value = 0.05;
    result.mac = 10.5;
    result.num_rare_variants = 15;
    result.num_ultra_rare_variants = 5;
    result.p_value_collapsed = 0.1;

    std::string formatted = IOUtils::format_result_line(result);
    assert(formatted.find("GCK") != std::string::npos);
    assert(formatted.find("0.05") != std::string::npos);

    std::cout << "I/O utils tests passed!" << std::endl;
}

void run_basic_functionality_test() {
    std::cout << "\nRunning basic functionality tests..." << std::endl;
    std::cout << "=====================================" << std::endl;

    try {
        test_matrix_utils();
        test_statistical_tests();
        test_io_utils();

        std::cout << "\n=====================================" << std::endl;
        std::cout << "All basic tests passed successfully!" << std::endl;
        std::cout << "=====================================" << std::endl;

    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        exit(1);
    }
}

int main() {
    std::cout << "META-SAIGE C++ Test Suite" << std::endl;
    std::cout << "=========================" << std::endl;

    run_basic_functionality_test();

    std::cout << "\nTest suite completed successfully!" << std::endl;
    return 0;
}