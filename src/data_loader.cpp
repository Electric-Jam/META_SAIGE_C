#include "data_loader.h"
#include "io_utils.h"
#include "r_interface.h"
#include <sstream>
#include <iostream>
#include <algorithm>
#include <set>

namespace MetaSAIGE {

std::vector<GWASRecord> DataLoader::load_gwas_summary(const std::string& filename,
                                                     const std::string& trait_type) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw MetaSAIGEException("Could not open GWAS summary file: " + filename);
    }

    std::vector<GWASRecord> records;
    std::string line;
    bool first_line = true;

    while (std::getline(file, line)) {
        if (first_line) {
            first_line = false;
            continue; // Skip header
        }

        if (line.empty()) continue;

        auto tokens = parse_tsv_line(line);
        if (tokens.size() < 10) {
            std::cerr << "Warning: Skipping malformed line in " << filename << std::endl;
            continue;
        }

        GWASRecord record;

        // Common fields for both binary and continuous traits
        record.chr = safe_stoi(tokens[0]);
        record.pos = safe_stoi(tokens[1]);
        record.marker_id = tokens[2];
        record.allele1 = tokens[3];
        record.allele2 = tokens[4];
        record.ac_allele2 = safe_stoi(tokens[5]);
        record.af_allele2 = safe_stod(tokens[6]);
        record.missing_rate = safe_stod(tokens[7]);
        record.beta = safe_stod(tokens[8]);
        record.se = safe_stod(tokens[9]);
        record.tstat = safe_stod(tokens[10]);
        record.var = safe_stod(tokens[11]);
        record.p_value = safe_stod(tokens[12]);
        record.p_value_na = safe_stod(tokens[13]);

        if (trait_type == "binary") {
            if (tokens.size() >= 23) {
                record.is_spa = (tokens[14] == "true" || tokens[14] == "TRUE");
                record.af_case = safe_stod(tokens[15]);
                record.af_ctrl = safe_stod(tokens[16]);
                record.n_case = safe_stoi(tokens[17]);
                record.n_ctrl = safe_stoi(tokens[18]);
                record.n_case_hom = safe_stoi(tokens[19]);
                record.n_case_het = safe_stoi(tokens[20]);
                record.n_ctrl_hom = safe_stoi(tokens[21]);
                record.n_ctrl_het = safe_stoi(tokens[22]);
                record.n = record.n_case + record.n_ctrl;
            }
        } else if (trait_type == "continuous") {
            record.n = safe_stoi(tokens[14]);
        }

        // IMPORTANT: R's MetaSAIGE recalculates adjusted variance from Tstat and p-value
        // See MetaSAIGE.R line 89: merged$adj_var <- merged$Tstat^2 / qchisq(merged$p.value, df = 1, lower.tail = F)
        // This ensures consistency across cohorts regardless of the original variance calculation
        if (record.p_value > 0 && record.p_value < 1.0) {
            // Use R interface to calculate qchisq(p_value, 1, lower.tail=FALSE)
            double chi_sq_quantile = RInterface::qchisq(record.p_value, 1, false);
            if (chi_sq_quantile > 0) {
                record.adj_var = (record.tstat * record.tstat) / chi_sq_quantile;

                // Debug first variant
                static int debug_count = 0;
                if (debug_count < 3) {
                    std::cout << "[DATA_LOADER DEBUG] Variant " << record.marker_id << ":"
                             << " tstat=" << record.tstat
                             << ", p=" << record.p_value
                             << ", qchisq=" << chi_sq_quantile
                             << ", tstat^2=" << (record.tstat * record.tstat)
                             << ", adj_var=" << record.adj_var
                             << ", original_var=" << record.var
                             << std::endl;
                    debug_count++;
                }
            } else {
                // Fallback to original variance if qchisq calculation fails
                record.adj_var = record.var;
            }
        } else {
            // For edge case p-values, use original variance
            record.adj_var = record.var;
        }

        records.push_back(record);
    }

    IOUtils::print_progress("Loaded " + std::to_string(records.size()) +
                           " GWAS records from " + filename);
    return records;
}

std::vector<SNPInfo> DataLoader::load_snp_info(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw MetaSAIGEException("Could not open SNP info file: " + filename);
    }

    std::vector<SNPInfo> snp_info;
    std::string line;
    bool first_line = true;

    while (std::getline(file, line)) {
        if (first_line) {
            first_line = false;
            continue; // Skip header
        }

        if (line.empty()) continue;

        auto tokens = parse_tsv_line(line);
        if (tokens.size() < 9) {
            std::cerr << "Warning: Skipping malformed line in " << filename << std::endl;
            continue;
        }

        SNPInfo info;
        info.chr = safe_stoi(tokens[0]);
        info.pos = safe_stoi(tokens[1]);
        info.major_allele = tokens[2];
        info.minor_allele = tokens[3];
        info.mac = safe_stod(tokens[4]);
        info.n = safe_stoi(tokens[5]);
        info.missing_rate = safe_stod(tokens[6]);
        info.set = tokens[7];        // Gene name
        info.index = safe_stoi(tokens[8]);

        snp_info.push_back(info);
    }

    IOUtils::print_progress("Loaded " + std::to_string(snp_info.size()) +
                           " SNP info records from " + filename);
    return snp_info;
}

SparseMatrix DataLoader::load_ld_matrix(const std::string& gene_file_prefix,
                                       const std::string& gene_name) {
    std::string filename = gene_file_prefix + gene_name + ".txt";

    if (!IOUtils::file_exists(filename)) {
        // Return empty sparse matrix if file doesn't exist
        return SparseMatrix(0, 0);
    }

    std::ifstream file(filename);
    if (!file.is_open()) {
        throw MetaSAIGEException("Could not open LD matrix file: " + filename);
    }

    // Read the sparse matrix in triplet format (row, col, value)
    std::vector<Eigen::Triplet<double>> triplets;
    std::string line;
    int max_index = 0;

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        // LD matrix files are space-separated, not tab-separated
        auto tokens = parse_space_separated_line(line);
        if (tokens.size() >= 3) {
            int row = safe_stoi(tokens[0]);
            int col = safe_stoi(tokens[1]);
            double value = safe_stod(tokens[2]);

            // LD matrix files use 0-based indexing (matching C++)
            triplets.emplace_back(row, col, value);
            max_index = std::max({max_index, row, col});
        }
    }

    if (triplets.empty()) {
        return SparseMatrix(0, 0);
    }

    // Create sparse matrix
    SparseMatrix sparse_matrix(max_index + 1, max_index + 1);
    sparse_matrix.setFromTriplets(triplets.begin(), triplets.end());

    IOUtils::print_progress("Loaded LD matrix for gene " + gene_name +
                           " (" + std::to_string(sparse_matrix.nonZeros()) + " non-zero elements)");

    return sparse_matrix;
}

std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>>
DataLoader::load_group_file(const std::string& groupfile_path) {
    std::ifstream file(groupfile_path);
    if (!file.is_open()) {
        throw MetaSAIGEException("Could not open group file: " + groupfile_path);
    }

    std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>> group_data;
    std::string line;
    std::string current_gene;

    // Helper lambda to normalize indel notation (remove .01, .02 suffixes)
    auto normalize_variant = [](const std::string& variant) -> std::string {
        // Check if this is an indel variant (contains :D: or :I:)
        size_t d_pos = variant.find(":D:");
        size_t i_pos = variant.find(":I:");

        if (d_pos != std::string::npos || i_pos != std::string::npos) {
            // Find the last colon position (before the number)
            size_t last_colon = variant.rfind(':');
            if (last_colon != std::string::npos && last_colon < variant.length() - 1) {
                // Extract the number part after the last colon
                std::string number_part = variant.substr(last_colon + 1);

                // Check if it contains a decimal point (like "6.01")
                size_t dot_pos = number_part.find('.');
                if (dot_pos != std::string::npos) {
                    // Convert to integer by taking only the part before the decimal
                    std::string integer_part = number_part.substr(0, dot_pos);
                    // Return normalized variant with integer indel length
                    return variant.substr(0, last_colon + 1) + integer_part;
                }
            }
        }

        // Not an indel or no decimal suffix, return as-is
        return variant;
    };

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        auto tokens = IOUtils::split_string(line, ' ');
        if (tokens.size() < 3) continue;

        if (tokens[1] == "var") {
            // Variant line: GENE var variant1 variant2 ...
            current_gene = tokens[0];

            // Read the next line for annotations
            if (std::getline(file, line)) {
                auto anno_tokens = IOUtils::split_string(line, ' ');
                if (anno_tokens.size() >= 3 && anno_tokens[1] == "anno") {
                    // Match variants with annotations
                    for (size_t i = 2; i < tokens.size() && i < anno_tokens.size(); ++i) {
                        // Normalize the variant string (remove .01, .02 suffixes from indels)
                        std::string normalized_variant = normalize_variant(tokens[i]);
                        group_data[current_gene].emplace_back(normalized_variant, anno_tokens[i]);
                    }
                }
            }
        }
    }

    IOUtils::print_progress("Loaded group file with " + std::to_string(group_data.size()) + " genes");
    return group_data;
}

std::vector<CohortData> DataLoader::load_all_cohorts(const AnalysisOptions& options) {
    std::vector<CohortData> cohorts(options.num_cohorts);

    for (int i = 0; i < options.num_cohorts; ++i) {
        IOUtils::print_progress("Loading cohort " + std::to_string(i + 1) + "...", options.verbose);

        cohorts[i].gwas_summary = load_gwas_summary(options.gwas_paths[i], options.trait_type);
        cohorts[i].snp_info = load_snp_info(options.info_paths[i]);
        cohorts[i].ld_matrix_prefix = options.gene_file_prefixes[i];

        // Extract sample sizes from GWAS data
        if (!cohorts[i].gwas_summary.empty()) {
            if (options.trait_type == "binary") {
                cohorts[i].n_case = cohorts[i].gwas_summary[0].n_case;
                cohorts[i].n_ctrl = cohorts[i].gwas_summary[0].n_ctrl;
                cohorts[i].n_total = cohorts[i].n_case + cohorts[i].n_ctrl;
            } else {
                cohorts[i].n_total = cohorts[i].gwas_summary[0].n;
                cohorts[i].n_case = 0;
                cohorts[i].n_ctrl = 0;
            }
        }
    }

    return cohorts;
}

std::vector<std::string> DataLoader::get_unique_genes(const std::vector<CohortData>& cohorts) {
    std::set<std::string> unique_genes;

    for (const auto& cohort : cohorts) {
        for (const auto& snp : cohort.snp_info) {
            unique_genes.insert(snp.set);
        }
    }

    return std::vector<std::string>(unique_genes.begin(), unique_genes.end());
}

// Private helper functions
std::vector<std::string> DataLoader::parse_tsv_line(const std::string& line) {
    std::vector<std::string> tokens;
    std::stringstream ss(line);
    std::string token;

    while (std::getline(ss, token, '\t')) {
        tokens.push_back(token);
    }

    return tokens;
}

std::vector<std::string> DataLoader::parse_space_separated_line(const std::string& line) {
    std::vector<std::string> tokens;
    std::stringstream ss(line);
    std::string token;

    while (ss >> token) {
        tokens.push_back(token);
    }

    return tokens;
}

double DataLoader::safe_stod(const std::string& str, double default_value) {
    try {
        if (str.empty() || str == "NA" || str == "NaN") {
            return default_value;
        }
        return std::stod(str);
    } catch (const std::exception&) {
        return default_value;
    }
}

int DataLoader::safe_stoi(const std::string& str, int default_value) {
    try {
        if (str.empty() || str == "NA") {
            return default_value;
        }
        return std::stoi(str);
    } catch (const std::exception&) {
        return default_value;
    }
}

} // namespace MetaSAIGE