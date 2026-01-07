#include "meta_analysis.h"
#include "io_utils.h"
#include "r_interface.h"
#include <iostream>
#include <chrono>

using namespace MetaSAIGE;

int main(int argc, char* argv[]) {
    try {
        // Print banner
        std::cout << "META-SAIGE C++ Implementation" << std::endl;
        std::cout << "Version 1.0.0" << std::endl;
        std::cout << "===============================================" << std::endl;

        // Initialize R environment early (needed for qchisq during data loading)
        if (!RInterface::initialize()) {
            std::cerr << "Warning: Failed to initialize R environment" << std::endl;
        }

        // Parse command line arguments
        AnalysisOptions options = IOUtils::parse_command_line(argc, argv);

        // Record start time
        auto start_time = std::chrono::high_resolution_clock::now();

        // Run meta-analysis
        std::vector<MetaAnalysisResult> results = MetaAnalysis::run_meta_saige(options);

        // Record end time
        auto end_time = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time);

        // Print summary
        IOUtils::print_progress("===============================================");
        IOUtils::print_progress("Analysis completed successfully!");
        IOUtils::print_progress("Total results: " + std::to_string(results.size()));
        IOUtils::print_progress("Total runtime: " + std::to_string(duration.count()) + " seconds");
        IOUtils::print_progress("Results written to: " + options.output_path);
        IOUtils::print_progress("===============================================");

        // Cleanup R environment
        RInterface::finalize();

        return 0;

    } catch (const MetaSAIGEException& e) {
        std::cerr << "META-SAIGE Error: " << e.what() << std::endl;
        return 1;
    } catch (const std::exception& e) {
        std::cerr << "Standard Error: " << e.what() << std::endl;
        return 1;
    } catch (...) {
        std::cerr << "Unknown error occurred" << std::endl;
        return 1;
    }
}