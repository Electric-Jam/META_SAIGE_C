#include "io_utils.h"
#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <iostream>
#include <iomanip>
#include <sstream>

namespace MetaSAIGE {

void IOUtils::write_results(const std::vector<MetaAnalysisResult>& results,
                           const std::string& output_path,
                           bool append) {
    ensure_output_directory(output_path);

    std::ofstream file;
    if (append) {
        file.open(output_path, std::ios::app);
    } else {
        file.open(output_path);
        if (file.is_open()) {
            file << get_output_header() << std::endl;
        }
    }

    if (!file.is_open()) {
        throw MetaSAIGEException("Could not open output file: " + output_path);
    }

    for (const auto& result : results) {
        file << format_result_line(result) << std::endl;
    }

    print_progress("Wrote " + std::to_string(results.size()) + " results to " + output_path);
}

void IOUtils::write_single_result(const MetaAnalysisResult& result,
                                 const std::string& output_path) {
    std::vector<MetaAnalysisResult> single_result = {result};
    write_results(single_result, output_path, true);
}

void IOUtils::ensure_output_directory(const std::string& output_path) {
    std::string dir_path = extract_directory(output_path);
    if (!dir_path.empty()) {
        boost::filesystem::create_directories(dir_path);
    }
}

bool IOUtils::file_exists(const std::string& filename) {
    return boost::filesystem::exists(filename);
}

long IOUtils::get_file_size(const std::string& filename) {
    if (!file_exists(filename)) {
        return -1;
    }
    return boost::filesystem::file_size(filename);
}

AnalysisOptions IOUtils::parse_command_line(int argc, char* argv[]) {
    namespace po = boost::program_options;

    AnalysisOptions options;
    std::string gwas_paths_str, info_paths_str, prefixes_str;
    std::string ancestry_str, annotations_str, maf_cutoffs_str, selected_genes_str;

    po::options_description desc("META-SAIGE C++ Options");
    desc.add_options()
        ("help,h", "Show help message")
        ("num_cohorts", po::value<int>(&options.num_cohorts)->required(),
         "Number of cohorts")
        ("chr", po::value<int>(&options.chromosome)->required(),
         "Chromosome number")
        ("gwas_path", po::value<std::string>(&gwas_paths_str)->required(),
         "Space-separated GWAS summary file paths")
        ("info_file_path", po::value<std::string>(&info_paths_str)->required(),
         "Space-separated marker info file paths")
        ("gene_file_prefix", po::value<std::string>(&prefixes_str)->required(),
         "Space-separated gene file prefixes")
        ("col_co", po::value<int>(&options.collapsing_cutoff)->default_value(10),
         "Ultra-rare variant collapsing cutoff")
        ("output_prefix", po::value<std::string>(&options.output_path)->required(),
         "Output file path")
        ("ancestry", po::value<std::string>(&ancestry_str)->default_value(""),
         "Space-separated ancestry indicators")
        ("trait_type", po::value<std::string>(&options.trait_type)->default_value("binary"),
         "Trait type (binary or continuous)")
        ("groupfile", po::value<std::string>(&options.groupfile_path)->default_value(""),
         "Path to group file")
        ("annotation", po::value<std::string>(&annotations_str)->default_value(""),
         "Space-separated functional annotations")
        ("mafcutoff", po::value<std::string>(&maf_cutoffs_str)->default_value(""),
         "Space-separated MAF cutoffs")
        ("pval_cutoff", po::value<double>(&options.p_value_cutoff)->default_value(0.01),
         "P-value cutoff for SKAT-O")
        ("GC_cutoff", po::value<double>(&options.gc_cutoff)->default_value(0.05),
         "GC adjustment cutoff")
        ("selected_genes", po::value<std::string>(&selected_genes_str)->default_value(""),
         "Comma-separated list of genes to analyze")
        ("verbose", po::value<bool>(&options.verbose)->default_value(true),
         "Verbose output");

    try {
        po::variables_map vm;
        po::store(po::parse_command_line(argc, argv, desc), vm);

        if (vm.count("help")) {
            std::cout << desc << std::endl;
            exit(0);
        }

        po::notify(vm);

        // Parse space-separated paths
        options.gwas_paths = split_string(gwas_paths_str, ' ');
        options.info_paths = split_string(info_paths_str, ' ');
        options.gene_file_prefixes = split_string(prefixes_str, ' ');

        // Parse optional parameters
        if (!ancestry_str.empty()) {
            auto ancestry_strs = split_string(ancestry_str, ' ');
            for (const auto& anc : ancestry_strs) {
                options.ancestry.push_back(std::stoi(anc));
            }
        }

        if (!annotations_str.empty()) {
            // Support both comma and space-separated annotations
            char delimiter = (annotations_str.find(',') != std::string::npos) ? ',' : ' ';
            options.annotations = split_string(annotations_str, delimiter);
        }

        if (!maf_cutoffs_str.empty()) {
            // Support both comma and space-separated MAF cutoffs
            char delimiter = (maf_cutoffs_str.find(',') != std::string::npos) ? ',' : ' ';
            auto cutoff_strs = split_string(maf_cutoffs_str, delimiter);
            for (const auto& cutoff : cutoff_strs) {
                options.maf_cutoffs.push_back(std::stod(cutoff));
            }
        }

        if (!selected_genes_str.empty()) {
            options.selected_genes = split_string(selected_genes_str, ',');
        }

        // Validation
        if (options.gwas_paths.size() != static_cast<size_t>(options.num_cohorts) ||
            options.info_paths.size() != static_cast<size_t>(options.num_cohorts) ||
            options.gene_file_prefixes.size() != static_cast<size_t>(options.num_cohorts)) {
            throw MetaSAIGEException("Number of file paths must match number of cohorts");
        }

        if (!options.ancestry.empty() &&
            options.ancestry.size() != static_cast<size_t>(options.num_cohorts)) {
            throw MetaSAIGEException("Number of ancestry codes must match number of cohorts");
        }

    } catch (const po::error& e) {
        throw MetaSAIGEException("Command line parsing error: " + std::string(e.what()));
    }

    return options;
}

void IOUtils::print_options(const AnalysisOptions& options) {
    std::cout << "\n=== META-SAIGE Analysis Options ===" << std::endl;
    std::cout << "Number of cohorts: " << options.num_cohorts << std::endl;
    std::cout << "Chromosome: " << options.chromosome << std::endl;
    std::cout << "Trait type: " << options.trait_type << std::endl;
    std::cout << "Collapsing cutoff: " << options.collapsing_cutoff << std::endl;
    std::cout << "Output path: " << options.output_path << std::endl;

    if (!options.ancestry.empty()) {
        std::cout << "Ancestry codes: ";
        for (size_t i = 0; i < options.ancestry.size(); ++i) {
            if (i > 0) std::cout << ", ";
            std::cout << options.ancestry[i];
        }
        std::cout << std::endl;
    }

    if (!options.selected_genes.empty()) {
        std::cout << "Selected genes (" << options.selected_genes.size() << "): ";
        for (size_t i = 0; i < std::min(options.selected_genes.size(), size_t(5)); ++i) {
            if (i > 0) std::cout << ", ";
            std::cout << options.selected_genes[i];
        }
        if (options.selected_genes.size() > 5) {
            std::cout << "...";
        }
        std::cout << std::endl;
    }

    std::cout << "=================================" << std::endl;
}

void IOUtils::print_progress(const std::string& message, bool verbose) {
    if (verbose) {
        auto t = std::time(nullptr);
        auto tm = *std::localtime(&t);
        std::cout << "[" << std::put_time(&tm, "%Y-%m-%d %H:%M:%S") << "] "
                  << message << std::endl;
    }
}

std::string IOUtils::format_result_line(const MetaAnalysisResult& result) {
    std::stringstream ss;

    ss << result.chr << "\t"
       << result.gene << "\t"
       << result.group << "\t";

    // Format p-value with high precision (matching R output)
    ss << std::setprecision(16) << result.p_value << "\t";

    // Check if this is a Cauchy combination result (group == "Cauchy")
    bool is_cauchy = (result.group == "Cauchy");

    if (is_cauchy) {
        // For Cauchy results, use "NA" for MAC, num variants, and collapsed p-value
        ss << "NA" << "\t"
           << "NA" << "\t"
           << "NA" << "\t"
           << "NA";
    } else {
        // Format MAC as integer (no decimal places)
        ss << std::fixed << std::setprecision(0) << result.mac << "\t"
           << result.num_rare_variants << "\t"
           << result.num_ultra_rare_variants << "\t"
           << std::setprecision(16) << result.p_value_collapsed;
    }

    return ss.str();
}

std::string IOUtils::get_output_header() {
    return "CHR\tGENE\tGroup\tPval\tMAC\t#Rare Variants\t#Ultra Rare Variants\tP-value of Collapsed Ultra Rare";
}

// Private helper functions
std::string IOUtils::extract_directory(const std::string& filepath) {
    auto last_slash = filepath.find_last_of("/\\");
    if (last_slash != std::string::npos) {
        return filepath.substr(0, last_slash);
    }
    return "";
}

std::vector<std::string> IOUtils::split_string(const std::string& str, char delimiter) {
    std::vector<std::string> tokens;
    std::stringstream ss(str);
    std::string token;

    while (std::getline(ss, token, delimiter)) {
        if (!token.empty()) {
            tokens.push_back(token);
        }
    }

    return tokens;
}

std::string IOUtils::format_maf(double maf) {
    // Format MAF to remove trailing zeros
    // e.g., 0.010000 -> "0.01", 0.001000 -> "0.001"
    std::stringstream ss;
    ss << std::fixed << std::setprecision(10) << maf;
    std::string result = ss.str();

    // Remove trailing zeros after decimal point
    size_t decimal_pos = result.find('.');
    if (decimal_pos != std::string::npos) {
        size_t last_nonzero = result.find_last_not_of('0');
        if (last_nonzero > decimal_pos) {
            result = result.substr(0, last_nonzero + 1);
        }
        // If all digits after decimal are zero, remove decimal point too
        if (result[result.length() - 1] == '.') {
            result = result.substr(0, result.length() - 1);
        }
    }

    return result;
}

} // namespace MetaSAIGE