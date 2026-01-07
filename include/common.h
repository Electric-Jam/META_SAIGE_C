#pragma once

#include <vector>
#include <string>
#include <memory>
#include <map>
#include <unordered_map>
#include <Eigen/Dense>
#include <Eigen/Sparse>

namespace MetaSAIGE {

// Type aliases for convenience
using Matrix = Eigen::MatrixXd;
using SparseMatrix = Eigen::SparseMatrix<double>;
using Vector = Eigen::VectorXd;
using IntVector = Eigen::VectorXi;

// Data structures matching the R implementation
struct SNPInfo {
    int chr;
    int pos;
    std::string major_allele;
    std::string minor_allele;
    double mac;  // Minor Allele Count
    int n;       // Sample size
    double missing_rate;
    std::string set;  // Gene name
    int index;
};

struct GWASRecord {
    int chr;
    int pos;
    std::string marker_id;
    std::string allele1;
    std::string allele2;
    int ac_allele2;      // Allele count
    double af_allele2;   // Allele frequency
    double missing_rate;
    double beta;
    double se;           // Standard error
    double tstat;        // T-statistic
    double var;          // Variance
    double p_value;
    double p_value_na;
    bool is_spa;         // SPA test indicator
    double af_case;      // Allele frequency in cases
    double af_ctrl;      // Allele frequency in controls
    int n_case;
    int n_ctrl;
    int n_case_hom;      // Homozygous cases
    int n_case_het;      // Heterozygous cases
    int n_ctrl_hom;      // Homozygous controls
    int n_ctrl_het;      // Heterozygous controls
    int n;               // Total sample size

    // For continuous traits (fewer fields)
    double adj_var = 0.0;  // Adjusted variance
};

struct CohortData {
    std::vector<GWASRecord> gwas_summary;
    std::vector<SNPInfo> snp_info;
    SparseMatrix ld_matrix;
    int n_case = 0;
    int n_ctrl = 0;
    int n_total = 0;
    std::string ld_matrix_prefix;
};

struct GeneAnalysisInput {
    std::string gene_name;
    std::vector<SNPInfo> snp_list;
    std::vector<SparseMatrix> ld_matrices;  // One per cohort
    std::vector<Vector> score_stats;        // Score statistics per cohort
    std::vector<Vector> variances;          // Variances per cohort
    std::vector<int> sample_sizes;          // Sample sizes per cohort
    std::vector<int> ancestry_codes;        // Ancestry indicators (optional)
};

struct CombinedStatistics {
    Vector scores;        // Combined score statistics
    Vector variances;     // Combined variances (after GC adjustment)
    Matrix combined_ld;   // Summed LD matrices (before Get_Cor_Sparse transformation)
};

struct MetaAnalysisResult {
    std::string chr;
    std::string gene;
    std::string group;          // Annotation + MAF group
    double p_value;
    double mac;                 // Combined MAC across cohorts
    int num_rare_variants;
    int num_ultra_rare_variants;
    double p_value_collapsed;   // P-value for collapsed ultra-rare variants
};

struct AnalysisOptions {
    int num_cohorts;
    int chromosome;
    std::vector<std::string> gwas_paths;
    std::vector<std::string> info_paths;
    std::vector<std::string> gene_file_prefixes;
    int collapsing_cutoff = 10;            // Ultra-rare variant collapsing cutoff
    std::string output_path;
    std::vector<int> ancestry;             // Optional ancestry indicators
    std::string trait_type = "binary";     // "binary" or "continuous"
    std::string groupfile_path;            // Optional group file
    std::vector<std::string> annotations;  // e.g., {"lof", "missense_lof"}
    std::vector<double> maf_cutoffs;       // e.g., {0.01, 0.001}
    double p_value_cutoff = 0.01;          // P-value cutoff for SKAT-O
    double gc_cutoff = 0.05;               // GC adjustment cutoff
    std::vector<std::string> selected_genes; // Optional gene selection
    bool verbose = true;
};

// Statistical test types
enum class TestType {
    SKAT,
    BURDEN,
    SKAT_O,
    CAUCHY_COMBINATION
};

// Exception classes
class MetaSAIGEException : public std::exception {
private:
    std::string message;
public:
    MetaSAIGEException(const std::string& msg) : message(msg) {}
    virtual const char* what() const noexcept override {
        return message.c_str();
    }
};

} // namespace MetaSAIGE