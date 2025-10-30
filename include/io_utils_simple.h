#pragma once

#include "common.h"
#include <fstream>
#include <getopt.h>

namespace MetaSAIGE {

class IOUtilsSimple {
public:
    /**
     * Parse command line arguments using getopt
     * @param argc Argument count
     * @param argv Argument vector
     * @return Analysis options structure
     */
    static AnalysisOptions parse_command_line_simple(int argc, char* argv[]);

    /**
     * Print usage information
     */
    static void print_usage(const std::string& program_name);

    /**
     * Simple file existence check
     * @param filename File path to check
     * @return True if file exists
     */
    static bool file_exists_simple(const std::string& filename);

    /**
     * Split string by delimiter
     * @param str String to split
     * @param delimiter Delimiter character
     * @return Vector of split strings
     */
    static std::vector<std::string> split_string_simple(const std::string& str, char delimiter);

    /**
     * Create directory (simple version)
     * @param path Directory path
     * @return True if successful
     */
    static bool create_directory_simple(const std::string& path);
};

} // namespace MetaSAIGE