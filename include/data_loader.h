#pragma once

#include "common.h"
#include <fstream>

namespace MetaSAIGE {

class DataLoader {
public:
    /**
     * Load GWAS summary statistics from a file
     * @param filename Path to the GWAS summary file
     * @param trait_type "binary" or "continuous"
     * @return Vector of GWAS records
     */
    static std::vector<GWASRecord> load_gwas_summary(const std::string& filename,
                                                    const std::string& trait_type);

    /**
     * Load SNP information from a marker info file
     * @param filename Path to the marker info file
     * @return Vector of SNP info records
     */
    static std::vector<SNPInfo> load_snp_info(const std::string& filename);

    /**
     * Load sparse LD matrix for a specific gene
     * @param gene_file_prefix Prefix for the gene files
     * @param gene_name Name of the gene
     * @return Sparse LD matrix
     */
    static SparseMatrix load_ld_matrix(const std::string& gene_file_prefix,
                                      const std::string& gene_name);

    /**
     * Load group file for functional annotation
     * @param groupfile_path Path to the group file
     * @return Map from gene names to variant-annotation pairs
     */
    static std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>>
        load_group_file(const std::string& groupfile_path);

    /**
     * Load all cohort data
     * @param options Analysis options containing file paths
     * @return Vector of cohort data
     */
    static std::vector<CohortData> load_all_cohorts(const AnalysisOptions& options);

    /**
     * Get list of unique genes from all cohorts
     * @param cohorts Vector of cohort data
     * @return Vector of unique gene names
     */
    static std::vector<std::string> get_unique_genes(const std::vector<CohortData>& cohorts);

private:
    /**
     * Parse a tab-separated line into tokens
     * @param line Input line
     * @return Vector of tokens
     */
    static std::vector<std::string> parse_tsv_line(const std::string& line);

    /**
     * Parse a space-separated line into tokens
     * @param line Input line
     * @return Vector of tokens
     */
    static std::vector<std::string> parse_space_separated_line(const std::string& line);

    /**
     * Convert string to double with error handling
     * @param str String to convert
     * @param default_value Default value if conversion fails
     * @return Converted double value
     */
    static double safe_stod(const std::string& str, double default_value = 0.0);

    /**
     * Convert string to int with error handling
     * @param str String to convert
     * @param default_value Default value if conversion fails
     * @return Converted int value
     */
    static int safe_stoi(const std::string& str, int default_value = 0);
};

} // namespace MetaSAIGE