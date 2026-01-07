#pragma once

#include "common.h"
#include "statistical_tests.h"

namespace MetaSAIGE {

class MetaAnalysis {
public:
    /**
     * Run meta-analysis for a single gene across multiple cohorts
     * @param gene_name Name of the gene to analyze
     * @param cohorts Vector of cohort data
     * @param options Analysis options
     * @param groupfile_data Group file data (if available)
     * @return Vector of meta-analysis results for different annotation/MAF combinations
     */
    static std::vector<MetaAnalysisResult> run_gene_analysis(
        const std::string& gene_name,
        const std::vector<CohortData>& cohorts,
        const AnalysisOptions& options,
        const std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>>& groupfile_data
    );

    /**
     * Run complete META-SAIGE analysis
     * @param options Analysis options
     * @return Vector of all meta-analysis results
     */
    static std::vector<MetaAnalysisResult> run_meta_saige(const AnalysisOptions& options);

    /**
     * Combine statistics across cohorts for meta-analysis
     * @param gene_input Gene analysis input data
     * @param cohorts Vector of cohort data
     * @param trait_type "binary" or "continuous"
     * @param gc_cutoff GC adjustment cutoff
     * @param mac_cutoff_gc MAC cutoff for genomic control (default 10)
     * @return Combined statistics (scores, Phi_1 matrix, Phi_2 vector)
     */
    static CombinedStatistics combine_cohort_statistics(
        const GeneAnalysisInput& gene_input,
        const std::vector<CohortData>& cohorts,
        const std::string& trait_type,
        double gc_cutoff,
        int mac_cutoff_gc = 10
    );

    /**
     * Apply ancestry-specific analysis if ancestry codes are provided
     * @param gene_input Gene analysis input data
     * @param ancestry_codes Vector of ancestry indicators
     * @return Ancestry-adjusted analysis input
     */
    static GeneAnalysisInput apply_ancestry_adjustment(
        const GeneAnalysisInput& gene_input,
        const std::vector<int>& ancestry_codes
    );

    /**
     * Filter variants based on functional annotation and MAF cutoff
     * @param snp_list Vector of SNP information
     * @param groupfile_data Group file data for the gene
     * @param annotation Functional annotation (e.g., "lof", "missense_lof")
     * @param maf_cutoff MAF cutoff threshold
     * @return Indices of variants that pass the filter
     */
    static std::vector<int> filter_variants_by_annotation(
        const std::vector<SNPInfo>& snp_list,
        const std::vector<std::pair<std::string, std::string>>& groupfile_data,
        const std::string& annotation
    );

    /**
     * Perform allele alignment between LD matrix and GWAS summary
     * @param snp_info SNP information from LD matrix
     * @param gwas_data GWAS summary data
     * @param trait_type "binary" or "continuous"
     * @return Aligned data with flipped alleles when necessary
     */
    static std::vector<GWASRecord> align_alleles(
        const std::vector<SNPInfo>& snp_info,
        const std::vector<GWASRecord>& gwas_data,
        const std::string& trait_type
    );

    /**
     * Calculate adjusted variance using genomic control
     * @param tstat T-statistic
     * @param p_value P-value
     * @param original_var Original variance
     * @return Adjusted variance
     */
    static double calculate_adjusted_variance(double tstat, double p_value, double original_var);

private:
    /**
     * Load cohort data for a specific gene
     * @param cohorts Vector of all cohort data
     * @param gene_name Gene to analyze
     * @param trait_type "binary" or "continuous"
     * @return Gene-specific analysis input
     */
    static GeneAnalysisInput prepare_gene_input(
        const std::vector<CohortData>& cohorts,
        const std::string& gene_name,
        const std::string& trait_type
    );

    /**
     * Generate annotation and MAF cutoff combinations for testing
     * @param annotations Vector of functional annotations
     * @param maf_cutoffs Vector of MAF cutoffs
     * @return Vector of annotation-MAF pairs
     */
    static std::vector<std::pair<std::string, double>> generate_test_combinations(
        const std::vector<std::string>& annotations,
        const std::vector<double>& maf_cutoffs
    );

    /**
     * Find the maximum coverage mask (highest MAF + most annotations)
     * @param test_combinations Vector of test combinations
     * @return Index of maximum coverage combination
     */
    static int find_max_coverage_mask(
        const std::vector<std::pair<std::string, double>>& test_combinations
    );
};

} // namespace MetaSAIGE