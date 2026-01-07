#pragma once

#include "common.h"
#include <fstream>

namespace MetaSAIGE {

class IOUtils {
public:
    /**
     * Write meta-analysis results to output file
     * @param results Vector of meta-analysis results
     * @param output_path Output file path
     * @param append Whether to append to existing file
     */
    static void write_results(const std::vector<MetaAnalysisResult>& results,
                             const std::string& output_path,
                             bool append = false);

    /**
     * Write single result to output file (for verbose mode)
     * @param result Single meta-analysis result
     * @param output_path Output file path
     */
    static void write_single_result(const MetaAnalysisResult& result,
                                   const std::string& output_path);

    /**
     * Create output directory if it doesn't exist
     * @param output_path Full output file path
     */
    static void ensure_output_directory(const std::string& output_path);

    /**
     * Check if file exists
     * @param filename File path to check
     * @return True if file exists
     */
    static bool file_exists(const std::string& filename);

    /**
     * Get file size
     * @param filename File path
     * @return File size in bytes, -1 if file doesn't exist
     */
    static long get_file_size(const std::string& filename);

    /**
     * Parse command line arguments
     * @param argc Argument count
     * @param argv Argument vector
     * @return Analysis options structure
     */
    static AnalysisOptions parse_command_line(int argc, char* argv[]);

    /**
     * Print analysis options (for debugging)
     * @param options Analysis options to print
     */
    static void print_options(const AnalysisOptions& options);

    /**
     * Print progress message
     * @param message Progress message
     * @param verbose Whether to print (respects verbose flag)
     */
    static void print_progress(const std::string& message, bool verbose = true);

    /**
     * Format result for output
     * @param result Meta-analysis result
     * @return Formatted string for TSV output
     */
    static std::string format_result_line(const MetaAnalysisResult& result);

    /**
     * Get header line for output file
     * @return TSV header line
     */
    static std::string get_output_header();

    /**
     * Split string by delimiter
     * @param str String to split
     * @param delimiter Delimiter character
     * @return Vector of split strings
     */
    static std::vector<std::string> split_string(const std::string& str, char delimiter);

    /**
     * Format MAF value for output (remove trailing zeros)
     * @param maf MAF value (e.g., 0.010000)
     * @return Formatted string (e.g., "0.01")
     */
    static std::string format_maf(double maf);

private:
    /**
     * Extract directory path from full file path
     * @param filepath Full file path
     * @return Directory path
     */
    static std::string extract_directory(const std::string& filepath);
};

} // namespace MetaSAIGE