#include "meta_analysis.h"
#include "data_loader.h"
#include "io_utils.h"
#include "matrix_utils.h"
#include "r_interface.h"
#include <algorithm>
#include <unordered_set>
#include <set>
#include <map>
#include <iostream>
#include <iomanip>

namespace MetaSAIGE {

std::vector<MetaAnalysisResult> MetaAnalysis::run_meta_saige(const AnalysisOptions& options) {
    IOUtils::print_options(options);

    // Load all cohort data
    IOUtils::print_progress("Loading cohort data...", options.verbose);
    std::vector<CohortData> cohorts = DataLoader::load_all_cohorts(options);

    // Get list of genes to analyze
    std::vector<std::string> genes = DataLoader::get_unique_genes(cohorts);

    // Filter by selected genes if specified
    if (!options.selected_genes.empty()) {
        std::unordered_set<std::string> selected_set(options.selected_genes.begin(),
                                                    options.selected_genes.end());
        genes.erase(std::remove_if(genes.begin(), genes.end(),
                                 [&selected_set](const std::string& gene) {
                                     return selected_set.find(gene) == selected_set.end();
                                 }), genes.end());

        IOUtils::print_progress("Analyzing " + std::to_string(genes.size()) +
                               " selected genes instead of all available genes", options.verbose);
    }

    // Load group file if provided
    std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>> groupfile_data;
    if (!options.groupfile_path.empty()) {
        groupfile_data = DataLoader::load_group_file(options.groupfile_path);
    }

    // Initialize output file
    if (!options.output_path.empty()) {
        IOUtils::ensure_output_directory(options.output_path);
        std::ofstream file(options.output_path);
        if (file.is_open()) {
            file << IOUtils::get_output_header() << std::endl;
        }
    }

    std::vector<MetaAnalysisResult> all_results;

    // Analyze each gene
    for (const std::string& gene : genes) {
        IOUtils::print_progress("Analyzing chr " + std::to_string(options.chromosome) +
                               " " + gene + " ...", options.verbose);

        try {
            auto gene_results = run_gene_analysis(gene, cohorts, options, groupfile_data);
            all_results.insert(all_results.end(), gene_results.begin(), gene_results.end());

            // Write results immediately if verbose mode is enabled
            if (options.verbose && !options.output_path.empty()) {
                for (const auto& result : gene_results) {
                    IOUtils::write_single_result(result, options.output_path);
                }
            }

        } catch (const std::exception& e) {
            IOUtils::print_progress("Warning: Failed to analyze gene " + gene + ": " + e.what(),
                                   options.verbose);
            continue;
        }
    }

    // Write final results if not in verbose mode
    if (!options.verbose && !options.output_path.empty()) {
        IOUtils::write_results(all_results, options.output_path);
    }

    IOUtils::print_progress("Meta-analysis completed. Total results: " +
                           std::to_string(all_results.size()), options.verbose);

    return all_results;
}

std::vector<MetaAnalysisResult> MetaAnalysis::run_gene_analysis(
    const std::string& gene_name,
    const std::vector<CohortData>& cohorts,
    const AnalysisOptions& options,
    const std::unordered_map<std::string, std::vector<std::pair<std::string, std::string>>>& groupfile_data
) {
    // Prepare gene-specific input data
    GeneAnalysisInput gene_input = prepare_gene_input(cohorts, gene_name, options.trait_type);

    if (gene_input.snp_list.empty()) {
        return {};  // No SNPs for this gene
    }

    // Log all GWAS variants found for this gene BEFORE any filtering
    std::cout << "\n======== GWAS VARIANTS FOR GENE " << gene_name << " ========" << std::endl;
    std::cout << "Total variants from SNP info files: " << gene_input.snp_list.size() << std::endl;

    // Also show GWAS summary data for this gene from each cohort
    for (size_t cohort_idx = 0; cohort_idx < cohorts.size(); ++cohort_idx) {
        std::cout << "\n--- COHORT " << (cohort_idx + 1) << " GWAS Summary for " << gene_name << " ---" << std::endl;

        // Find GWAS records that match this gene's SNPs
        std::vector<GWASRecord> gene_gwas_records;
        for (const auto& gwas_record : cohorts[cohort_idx].gwas_summary) {
            // Check if this GWAS record corresponds to any SNP in this gene
            for (const auto& snp : gene_input.snp_list) {
                if (gwas_record.pos == snp.pos && gwas_record.chr == snp.chr) {
                    gene_gwas_records.push_back(gwas_record);
                    break;
                }
            }
        }

        std::cout << "GWAS records found for this gene in cohort " << (cohort_idx + 1) << ": " << gene_gwas_records.size() << std::endl;

        if (!gene_gwas_records.empty()) {
            std::cout << "Index\tCHR:POS\tMarkerID\tRef:Alt\tBETA\tSE\tP-value\tAF_Allele2\tAC_Allele2" << std::endl;
            for (size_t i = 0; i < std::min(gene_gwas_records.size(), size_t(20)); ++i) {
                const auto& gwas = gene_gwas_records[i];
                std::cout << i << "\t" << gwas.chr << ":" << gwas.pos << "\t"
                         << gwas.marker_id << "\t" << gwas.allele1 << ":" << gwas.allele2 << "\t"
                         << std::fixed << std::setprecision(6) << gwas.beta << "\t" << gwas.se << "\t"
                         << gwas.p_value << "\t" << gwas.af_allele2 << "\t" << gwas.ac_allele2 << std::endl;
            }
            if (gene_gwas_records.size() > 20) {
                std::cout << "... (showing first 20 of " << gene_gwas_records.size() << " records)" << std::endl;
            }
        }
    }

    // Show SNP info data for comparison
    std::cout << "\n--- SNP INFO DATA for " << gene_name << " ---" << std::endl;
    std::cout << "Index\tCHR:POS\tRef:Alt\tMAC\tN\tMAF_calculated" << std::endl;
    for (size_t i = 0; i < std::min(gene_input.snp_list.size(), size_t(20)); ++i) {
        const auto& snp = gene_input.snp_list[i];
        double maf = std::min(snp.mac / static_cast<double>(snp.n),
                             1.0 - snp.mac / static_cast<double>(snp.n));
        std::cout << i << "\t" << snp.chr << ":" << snp.pos << "\t"
                 << snp.major_allele << ":" << snp.minor_allele << "\t"
                 << snp.mac << "\t" << snp.n << "\t"
                 << std::fixed << std::setprecision(6) << maf << std::endl;
    }
    if (gene_input.snp_list.size() > 20) {
        std::cout << "... (showing first 20 of " << gene_input.snp_list.size() << " SNPs)" << std::endl;
    }
    std::cout << "======== END GWAS VARIANTS ========\n" << std::endl;

    // Apply ancestry adjustment if specified
    if (!options.ancestry.empty()) {
        gene_input = apply_ancestry_adjustment(gene_input, options.ancestry);
    }

    // Generate test combinations
    std::vector<std::pair<std::string, double>> test_combinations;
    if (!options.annotations.empty() && !options.maf_cutoffs.empty()) {
        test_combinations = generate_test_combinations(options.annotations, options.maf_cutoffs);
    } else {
        test_combinations.emplace_back("All", 1.0);  // Default: all variants
    }

    std::vector<MetaAnalysisResult> results;
    std::vector<double> p_values_for_cauchy;

    // Combine statistics across cohorts (scores, variances, LD matrices)
    // NOTE: Get_Cor_Sparse transformation and beta weighting will be applied PER annotation group
    std::cout << "\n========== COMBINING STATISTICS ACROSS COHORTS ==========" << std::endl;
    CombinedStatistics all_combined = combine_cohort_statistics(gene_input, cohorts, options.trait_type, options.gc_cutoff);
    Vector all_scores = all_combined.scores;
    Vector all_variances = all_combined.variances;
    Matrix all_combined_ld = all_combined.combined_ld;

    std::cout << "[C++ ALL VARIANTS] Total: " << gene_input.snp_list.size() << std::endl;
    std::cout << "[C++ ALL VARIANTS] First 6:" << std::endl;
    for (size_t i = 0; i < std::min(gene_input.snp_list.size(), size_t(6)); ++i) {
        const auto& snp = gene_input.snp_list[i];
        std::cout << "  [" << (i+1) << "] " << snp.chr << ":" << snp.pos << ":"
                 << snp.major_allele << ":" << snp.minor_allele
                 << " S_ALL=" << std::setprecision(10) << all_scores(i)
                 << " Var_ALL.Adj=" << all_variances(i)
                 << " MAC=" << snp.mac << std::endl;
    }
    std::cout << "========================================================================\n" << std::endl;

    // Run analysis for each annotation/MAF combination
    for (const auto& test_combo : test_combinations) {
        const std::string& annotation = test_combo.first;
        double maf_cutoff = test_combo.second;

        // CRITICAL: Match R's exact filtering flow (MetaSAIGE.R lines 1307-1336)
        // Step 1: Filter by annotation ONLY (R lines 1308-1316)
        std::vector<int> annotation_indices;
        if (groupfile_data.find(gene_name) != groupfile_data.end() && annotation != "All") {
            annotation_indices = filter_variants_by_annotation(
                gene_input.snp_list, groupfile_data.at(gene_name), annotation);
        } else {
            // Use all variants
            for (size_t i = 0; i < gene_input.snp_list.size(); ++i) {
                annotation_indices.push_back(i);
            }
        }

        if (annotation_indices.empty()) {
            continue;  // No variants pass annotation filter
        }

        std::cout << "\n[STEP 1] Annotation filter: " << annotation_indices.size() << " variants passed" << std::endl;

        // Step 2: Extract annotation-filtered submatrices (R lines 1312-1316)
        int num_annotation_vars = annotation_indices.size();
        Vector annotation_scores(num_annotation_vars);
        Vector annotation_variances(num_annotation_vars);
        Matrix annotation_ld = MatrixUtils::extract_submatrix(all_combined_ld, annotation_indices);
        Vector annotation_maf(num_annotation_vars);
        Vector annotation_mac(num_annotation_vars);
        Vector annotation_n(num_annotation_vars);

        for (int i = 0; i < num_annotation_vars; ++i) {
            int idx = annotation_indices[i];
            annotation_scores(i) = all_scores(idx);
            annotation_variances(i) = all_variances(idx);
            annotation_mac(i) = gene_input.snp_list[idx].mac;
            annotation_n(i) = gene_input.snp_list[idx].n;
            annotation_maf(i) = annotation_mac(i) / (2.0 * annotation_n(i));
        }

        // DEBUG: Print first 10 annotation-filtered variances
        if (gene_name == "KCP" && annotation == "missense_lof") {
            std::cout << "\n[ANNOTATION FILTER DEBUG] First 10 annotation_variances:\n";
            for (int i = 0; i < std::min(10, num_annotation_vars); ++i) {
                int idx = annotation_indices[i];
                std::cout << "  [" << i << "] orig_idx=" << idx
                         << " pos=" << gene_input.snp_list[idx].pos
                         << " MAC=" << annotation_mac(i)
                         << " Var=" << std::setprecision(15) << annotation_variances(i) << std::endl;
            }
        }

        std::cout << "[STEP 1] Sum of S_ALL after annotation filter: " << annotation_scores.sum() << std::endl;

        // Step 2: Filter by MAF cutoff (R lines 1318-1336) - BEFORE Get_Cor_Sparse!
        std::cout << "\n[STEP 2] MAF filter (<= " << maf_cutoff << ")" << std::endl;
        std::vector<int> maf_indices;  // Indices within annotation_indices
        for (size_t i = 0; i < annotation_indices.size(); ++i) {
            if (annotation_maf(i) <= maf_cutoff) {
                maf_indices.push_back(i);
            }
        }

        if (maf_indices.empty()) {
            continue;  // No variants pass MAF filter
        }

        std::cout << "[STEP 2] MAF filter: " << maf_indices.size() << " variants passed" << std::endl;

        // Step 3: Extract MAF-filtered subsets (R lines 1322-1329)
        int num_maf_vars = maf_indices.size();
        Vector maf_scores(num_maf_vars);
        Vector maf_variances(num_maf_vars);
        Matrix maf_ld(num_maf_vars, num_maf_vars);
        Vector maf_maf(num_maf_vars);
        Vector maf_mac(num_maf_vars);
        std::vector<int> variant_indices(num_maf_vars);  // Original indices for reference

        for (int i = 0; i < num_maf_vars; ++i) {
            int anno_idx = maf_indices[i];
            maf_scores(i) = annotation_scores(anno_idx);
            maf_variances(i) = annotation_variances(anno_idx);
            maf_maf(i) = annotation_maf(anno_idx);
            maf_mac(i) = annotation_mac(anno_idx);
            variant_indices[i] = annotation_indices[anno_idx];  // Store original index
        }

        // Extract MAF-filtered LD submatrix
        for (int i = 0; i < num_maf_vars; ++i) {
            for (int j = 0; j < num_maf_vars; ++j) {
                maf_ld(i, j) = annotation_ld(maf_indices[i], maf_indices[j]);
            }
        }

        // Step 4: Apply Get_Cor_Sparse to MAF-filtered matrix (R line 1344)
        std::cout << "\n[GET_COR_SPARSE] Applying to " << num_maf_vars << " MAF-filtered variants" << std::endl;

        // DEBUG: Export ALL C++ intermediate values for KCP MAF 0.001 to verify in R
        if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
            // Export full LD matrix
            std::ofstream ld_matrix_file("/tmp/kcp_cpp_ld_matrix.txt");
            ld_matrix_file << std::setprecision(15);
            for (int i = 0; i < num_maf_vars; ++i) {
                for (int j = 0; j < num_maf_vars; ++j) {
                    ld_matrix_file << maf_ld(i, j);
                    if (j < num_maf_vars - 1) ld_matrix_file << "\t";
                }
                ld_matrix_file << "\n";
            }
            ld_matrix_file.close();

            // Export scores, variances, MAF, MAC, n vectors
            std::ofstream vectors_file("/tmp/kcp_cpp_vectors.txt");
            vectors_file << "idx\tS\tVar\tMAF\tMAC\tn\n" << std::setprecision(15);
            for (int i = 0; i < num_maf_vars; ++i) {
                vectors_file << i << "\t" << maf_scores(i) << "\t" << maf_variances(i) << "\t"
                            << maf_maf(i) << "\t" << maf_mac(i) << "\t" << annotation_n(i) << "\n";
            }
            vectors_file.close();

            std::cout << "[DEBUG] Exported C++ values for R verification:" << std::endl;
            std::cout << "  - LD matrix: /tmp/kcp_cpp_ld_matrix.txt (" << num_maf_vars << "x" << num_maf_vars << ")" << std::endl;
            std::cout << "  - Vectors: /tmp/kcp_cpp_vectors.txt (S, Var, MAF, MAC, n)" << std::endl;
        }

        // DEBUG: Print LD matrix diagonal for first 10 variants
        if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
            std::cout << "\n[KCP LD DEBUG] LD matrix diagonal (before Get_Cor_Sparse):\n";
            for (int i = 0; i < std::min(10, num_maf_vars); ++i) {
                double n_correct = annotation_n(maf_indices[i]);  // Correct n for this variant
                double n_rbug = annotation_n(i);  // R's buggy n (first 711 elements)
                std::cout << "  [" << i << "] pos=" << gene_input.snp_list[variant_indices[i]].pos
                         << " LD_diag=" << std::setprecision(15) << maf_ld(i, i)
                         << " n_correct=" << n_correct
                         << " n_R_bug=" << n_rbug << std::endl;
            }
        }

        Vector cov_1_div_s = Vector::Zero(num_maf_vars);
        Vector second_vec = Vector::Zero(num_maf_vars);
        Matrix correlation = Matrix::Zero(num_maf_vars, num_maf_vars);

        for (int j = 0; j < num_maf_vars; ++j) {
            // CRITICAL: Match R's n_all bug!
            // R sets n_all BEFORE MAF filter, then doesn't update it after filtering.
            // So Get_Cor_Sparse gets n_all with MORE elements than the filtered matrix.
            // R then uses n_all[1:num_maf_vars], which are the FIRST num_maf_vars elements.
            double n_j = annotation_n(j);  // Use j, NOT maf_indices[j]!
            double maf_j = maf_maf(j);

            // R line 548: Cov_1_div_s <- 1/sqrt(diag(GtG_Sparse)/n - MAF^2 *4)
            double diag_over_n = maf_ld(j, j) / n_j;
            double var_geno = diag_over_n - 4.0 * maf_j * maf_j;

            if (var_geno > 1e-10) {
                cov_1_div_s(j) = 1.0 / std::sqrt(var_geno);
            } else {
                cov_1_div_s(j) = 0.0;
            }

            // R line 552: Second_Vec <- MAF * 2 * Cov_1_div_s
            second_vec(j) = maf_j * 2.0 * cov_1_div_s(j);
        }

        // R line 551: First <- (t(t(GtG_Sparse) * Cov_1_div_s) * Cov_1_div_s) /n
        for (int i = 0; i < num_maf_vars; ++i) {
            double n_i = annotation_n(i);  // Use i, NOT maf_indices[i]!
            if (n_i > 0) {
                for (int j = 0; j < num_maf_vars; ++j) {
                    correlation(i, j) = (maf_ld(i, j) * cov_1_div_s(i) * cov_1_div_s(j)) / n_i;
                }
            }
        }

        // Step 5: Scale by SD from Var_ALL.Adj (R lines 1345-1346)
        Matrix maf_phi_1 = Matrix::Zero(num_maf_vars, num_maf_vars);
        Vector maf_phi_2_vec = Vector::Zero(num_maf_vars);

        // DEBUG: Print correlation and SD values for first 10 variants
        if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
            std::cout << "\n[KCP CORRELATION DEBUG] Before SD scaling:\n";
            std::cout << "idx\tpos\tMAC\tLD_diag\tn\tMAF\tcorr\tVar\tSD\n";
            for (int i = 0; i < std::min(10, num_maf_vars); ++i) {
                int orig_idx = variant_indices[i];
                double var = maf_variances(i);
                double sd = std::sqrt(var);
                double corr = correlation(i, i);
                double n = annotation_n(i);
                double ld_diag = maf_ld(i, i);
                double maf = maf_maf(i);
                std::cout << i << "\t"
                         << gene_input.snp_list[orig_idx].pos << "\t"
                         << maf_mac(i) << "\t"
                         << std::setprecision(15) << ld_diag << "\t"
                         << n << "\t"
                         << maf << "\t"
                         << corr << "\t"
                         << var << "\t"
                         << sd << std::endl;
            }
        }

        for (int i = 0; i < num_maf_vars; ++i) {
            if (maf_variances(i) > 0) {
                double sd_i = std::sqrt(maf_variances(i));
                maf_phi_2_vec(i) = second_vec(i) * sd_i;

                for (int j = 0; j < num_maf_vars; ++j) {
                    if (maf_variances(j) > 0) {
                        double sd_j = std::sqrt(maf_variances(j));
                        maf_phi_1(i, j) = correlation(i, j) * sd_i * sd_j;
                    }
                }
            }
        }

        // DEBUG: Print Phi_1 after SD scaling
        if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
            std::cout << "\n[KCP PHI_1 DEBUG] After SD scaling:\n";
            for (int i = 0; i < std::min(10, num_maf_vars); ++i) {
                std::cout << "  [" << i << "] Phi_1[i,i]=" << std::setprecision(15) << maf_phi_1(i, i) << std::endl;
            }
        }

        // Step 6: Apply beta weighting (R line 1348)
        Vector maf_weights = StatisticalTests::calculate_beta_weights(maf_maf);

        // DEBUG: Show first 10 beta weights for KCP
        if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
            std::cout << "\n[KCP WEIGHTS DEBUG] First 10 beta weights:" << std::endl;
            for (int i = 0; i < std::min(10, num_maf_vars); ++i) {
                std::cout << "  [" << i << "] MAF=" << std::setprecision(15) << maf_maf(i)
                         << " weight=" << maf_weights(i) << std::endl;
            }
        }

        Vector filtered_scores_weighted = maf_scores.array() * maf_weights.array();
        Matrix filtered_phi_w1 = Matrix::Zero(num_maf_vars, num_maf_vars);
        Vector filtered_phi_w2 = maf_phi_2_vec.array() * maf_weights.array();

        for (int j = 0; j < num_maf_vars; ++j) {
            for (int k = 0; k < num_maf_vars; ++k) {
                filtered_phi_w1(j, k) = maf_phi_1(j, k) * maf_weights(j) * maf_weights(k);
            }
        }

        Vector filtered_maf = maf_maf;
        Vector filtered_mac = maf_mac;

        // filtered_phi_w1 already computed above via beta weighting
        std::cout << "[STEP 2] Sum of S_w after MAF filter: " << filtered_scores_weighted.sum() << std::endl;

        // DEBUG: KCP Phi_w1 and Phi_w2 BEFORE collapsing
        if (gene_name == "KCP" && annotation == "missense_lof") {
            std::cout << "\n========= KCP DEBUG BEFORE COLLAPSING: MAF=" << std::setprecision(10) << maf_cutoff << " =========" << std::endl;
            std::cout << "[KCP] filtered_phi_w1 dimensions: " << filtered_phi_w1.rows() << "x" << filtered_phi_w1.cols() << std::endl;
            std::cout << "[KCP] filtered_phi_w1[0,0]: " << std::setprecision(15) << filtered_phi_w1(0, 0) << std::endl;
            std::cout << "[KCP] filtered_phi_w1 trace: " << filtered_phi_w1.trace() << std::endl;
            std::cout << "[KCP] filtered_phi_w2 length: " << filtered_phi_w2.size() << std::endl;
            std::cout << "[KCP] filtered_phi_w2[0]: " << std::setprecision(15) << filtered_phi_w2(0) << std::endl;
            std::cout << "[KCP] filtered_phi_w2 sum: " << filtered_phi_w2.sum() << std::endl;
            std::cout << "========= END KCP DEBUG BEFORE COLLAPSING =========\n" << std::endl;
        }

        // DEBUG: KCP UNWEIGHTED Phi_1 matrix (for MAF 0.001 only)
        if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
            std::cout << "\n========= KCP UNWEIGHTED PHI_1 DEBUG =========" << std::endl;

            // maf_phi_1 is the unweighted Phi_1 for MAF-filtered variants
            std::cout << "[KCP UNWEIGHTED] Phi_1 dimensions: " << maf_phi_1.rows() << "x" << maf_phi_1.cols() << std::endl;
            std::cout << "[KCP UNWEIGHTED] Phi_1[0,0]: " << std::setprecision(15) << maf_phi_1(0, 0) << std::endl;
            std::cout << "[KCP UNWEIGHTED] Phi_1 trace: " << maf_phi_1.trace() << std::endl;

            // Save first 10x10 of unweighted Phi_1 to file
            std::ofstream phi1_file("/tmp/kcp_cpp_phi_1_unweighted.txt");
            phi1_file << std::setprecision(15);
            int n_output = std::min(10, (int)maf_phi_1.rows());
            for (int i = 0; i < n_output; ++i) {
                for (int j = 0; j < n_output; ++j) {
                    phi1_file << maf_phi_1(i, j);
                    if (j < n_output - 1) phi1_file << "\t";
                }
                phi1_file << std::endl;
            }
            phi1_file.close();
            std::cout << "[KCP UNWEIGHTED] Saved first " << n_output << "x" << n_output << " to /tmp/kcp_cpp_phi_1_unweighted.txt" << std::endl;

            // Output detailed variance info for first 10 variants
            std::ofstream var_file("/tmp/kcp_cpp_var_detail.txt");
            var_file << std::setprecision(15);
            var_file << "idx\tpos\tref\talt\tmac\tVar_ALL.Adj\tSD\tPhi_1[i,i]\n";
            for (int i = 0; i < n_output; ++i) {
                int orig_idx = variant_indices[i];
                const auto& snp = gene_input.snp_list[orig_idx];
                double var_all_adj = all_variances(orig_idx);
                double sd = std::sqrt(var_all_adj);
                var_file << i << "\t"
                        << snp.pos << "\t"
                        << snp.major_allele << "\t"
                        << snp.minor_allele << "\t"
                        << snp.mac << "\t"
                        << var_all_adj << "\t"
                        << sd << "\t"
                        << maf_phi_1(i, i) << "\n";
            }
            var_file.close();
            std::cout << "[KCP VARIANCE] Saved variance details to /tmp/kcp_cpp_var_detail.txt" << std::endl;
            std::cout << "========= END KCP UNWEIGHTED PHI_1 DEBUG =========\n" << std::endl;
        }

        // Detailed variant logging for each mask
        std::cout << "\n=== MASK DETAILS: " << annotation << "_" << maf_cutoff << " ===" << std::endl;
        std::cout << "Total variants in mask: " << variant_indices.size() << std::endl;
        std::cout << "Score statistics sum (weighted): " << filtered_scores_weighted.sum() << std::endl;
        std::cout << "Phi_w1 matrix trace: " << filtered_phi_w1.trace() << std::endl;
        std::cout << "Phi_w2 sum: " << filtered_phi_w2.sum() << std::endl;

        // DEBUG: Save Phi_w1 and Phi_w2 BEFORE collapsing for POU6F2
        if (gene_name == "POU6F2" && annotation == "lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
            std::ofstream phi_before("/tmp/pou6f2_cpp_phi_before_collapse.txt");
            phi_before << std::fixed << std::setprecision(10);
            phi_before << "=== Phi_w1, Phi_w2 BEFORE collapsing (39 variants) ===" << std::endl;
            phi_before << "Phi_w1 dimensions: " << filtered_phi_w1.rows() << " x " << filtered_phi_w1.cols() << std::endl;
            phi_before << "\nPhi_w1 matrix:" << std::endl;
            for (int i = 0; i < filtered_phi_w1.rows(); ++i) {
                for (int j = 0; j < filtered_phi_w1.cols(); ++j) {
                    phi_before << filtered_phi_w1(i, j);
                    if (j < filtered_phi_w1.cols() - 1) phi_before << "\t";
                }
                phi_before << std::endl;
            }
            phi_before << "\n\nPhi_w2 vector:" << std::endl;
            for (int i = 0; i < filtered_phi_w2.size(); ++i) {
                phi_before << "Phi_w2[" << i << "] = " << filtered_phi_w2(i) << std::endl;
            }
            phi_before << "\n\nS_w (weighted scores):" << std::endl;
            for (int i = 0; i < filtered_scores_weighted.size(); ++i) {
                phi_before << "S_w[" << i << "] = " << filtered_scores_weighted(i) << std::endl;
            }
            phi_before.close();
            std::cout << "[DEBUG] Saved Phi_w1, Phi_w2, S_w before collapse to /tmp/pou6f2_cpp_phi_before_collapse.txt" << std::endl;
        }

        // Save ALL weighted scores to file for missense_lof_0.01
        if (annotation == "missense_lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
            std::ofstream all_sw_file("/tmp/cpp_all_s_w.txt");
            all_sw_file << "filtered_idx\tchr\tpos\tref\talt\tmac\ts_w" << std::endl;
            for (size_t i = 0; i < variant_indices.size(); ++i) {
                int idx = variant_indices[i];
                const auto& snp = gene_input.snp_list[idx];
                all_sw_file << i << "\t" << snp.chr << "\t" << snp.pos << "\t"
                           << snp.major_allele << "\t" << snp.minor_allele << "\t"
                           << filtered_mac(i) << "\t" << filtered_scores_weighted(i) << std::endl;
            }
            all_sw_file.close();
            std::cout << "[DEBUG] Wrote all S_w to /tmp/cpp_all_s_w.txt" << std::endl;
        }

        // AASS lof_0.01 comprehensive debug output
        if (gene_name == "AASS" && annotation == "lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
            std::ofstream debug("/tmp/aass_cpp_detailed.txt");
            debug << std::fixed << std::setprecision(10);
            debug << "idx\tpos\tref\talt\tmac\tmaf\ts_all\tweight\ts_w\tphi1_diag\tphi2\n";
            for (size_t i = 0; i < variant_indices.size(); ++i) {
                int orig_idx = variant_indices[i];
                const auto& snp = gene_input.snp_list[orig_idx];
                debug << i << "\t"
                      << snp.pos << "\t"
                      << snp.major_allele << "\t"
                      << snp.minor_allele << "\t"
                      << filtered_mac(i) << "\t"
                      << filtered_maf(i) << "\t"
                      << all_scores(orig_idx) << "\t"
                      << maf_weights(i) << "\t"
                      << filtered_scores_weighted(i) << "\t"
                      << filtered_phi_w1(i,i) << "\t"
                      << filtered_phi_w2(i) << "\n";
            }
            debug.close();
            std::cout << "[DEBUG] Wrote AASS detailed intermediate values to /tmp/aass_cpp_detailed.txt" << std::endl;

            // Also save full matrices for comparison
            std::ofstream phi_debug("/tmp/aass_cpp_phi_matrices.txt");
            phi_debug << std::fixed << std::setprecision(10);
            phi_debug << "=== Phi_w1 matrix (first 10x10) ===" << std::endl;
            for (size_t i = 0; i < std::min(size_t(10), size_t(filtered_phi_w1.rows())); ++i) {
                for (size_t j = 0; j < std::min(size_t(10), size_t(filtered_phi_w1.cols())); ++j) {
                    phi_debug << filtered_phi_w1(i, j) << "\t";
                }
                phi_debug << std::endl;
            }
            phi_debug << "\n=== Phi_w2 vector (first 10) ===" << std::endl;
            for (size_t i = 0; i < std::min(size_t(10), size_t(filtered_phi_w2.size())); ++i) {
                phi_debug << filtered_phi_w2(i) << "\t";
            }
            phi_debug << std::endl;
            phi_debug << "\n=== S_w vector (first 10) ===" << std::endl;
            for (size_t i = 0; i < std::min(size_t(10), size_t(filtered_scores_weighted.size())); ++i) {
                phi_debug << filtered_scores_weighted(i) << "\t";
            }
            phi_debug << std::endl;
            phi_debug << "\nSum of S_w: " << filtered_scores_weighted.sum() << std::endl;
            phi_debug.close();
            std::cout << "[DEBUG] Wrote AASS phi matrices to /tmp/aass_cpp_phi_matrices.txt" << std::endl;
        }

        // DEBUG: Show individual S_w, Phi_w1 diagonal, and Phi_w2 values
        std::cout << "\n[C++ DEBUG] Individual S_w values:" << std::endl;
        for (size_t i = 0; i < std::min(variant_indices.size(), size_t(13)); ++i) {
            std::cout << "  [" << i << "] S_w=" << std::fixed << std::setprecision(6) << filtered_scores_weighted(i) << std::endl;
        }
        std::cout << "\n[C++ DEBUG] Individual Phi_w1 diagonal values:" << std::endl;
        for (size_t i = 0; i < std::min(variant_indices.size(), size_t(13)); ++i) {
            std::cout << "  [" << i << "] Phi_w1[" << i << "," << i << "]=" << std::fixed << std::setprecision(6) << filtered_phi_w1(i, i) << std::endl;
        }
        std::cout << "\n[C++ DEBUG] Individual Phi_w2 values:" << std::endl;
        for (size_t i = 0; i < std::min(variant_indices.size(), size_t(13)); ++i) {
            std::cout << "  [" << i << "] Phi_w2=" << std::fixed << std::setprecision(8) << filtered_phi_w2(i) << std::endl;
        }

        if (!variant_indices.empty()) {
            std::cout << "\nVariants included in this mask:" << std::endl;
            std::cout << "Index\tCHR:POS\tRef:Alt\tMAC\tMAF\tAnnotation" << std::endl;

            // Get group file data for this gene to show annotations
            const auto& gene_groupfile_data = (groupfile_data.find(gene_name) != groupfile_data.end())
                                            ? groupfile_data.at(gene_name)
                                            : std::vector<std::pair<std::string, std::string>>();

            for (size_t i = 0; i < variant_indices.size(); ++i) {
                int idx = variant_indices[i];
                const SNPInfo& snp = gene_input.snp_list[idx];

                double maf = std::min(snp.mac / static_cast<double>(snp.n),
                                    1.0 - snp.mac / static_cast<double>(snp.n));

                // Find annotation for this variant
                std::string variant_annotation = "unknown";
                std::string variant_str = std::to_string(snp.chr) + ":" +
                                        std::to_string(snp.pos) + ":" +
                                        snp.major_allele + ":" + snp.minor_allele;
                std::string variant_str_rev = std::to_string(snp.chr) + ":" +
                                            std::to_string(snp.pos) + ":" +
                                            snp.minor_allele + ":" + snp.major_allele;

                for (const auto& var_anno_pair : gene_groupfile_data) {
                    if (var_anno_pair.first == variant_str || var_anno_pair.first == variant_str_rev) {
                        variant_annotation = var_anno_pair.second;
                        break;
                    }
                }

                std::cout << i << "\t" << snp.chr << ":" << snp.pos << "\t"
                         << snp.major_allele << ":" << snp.minor_allele << "\t"
                         << snp.mac << "\t" << std::fixed << std::setprecision(6) << maf << "\t"
                         << variant_annotation << std::endl;
            }
            std::cout << "=== END MASK DETAILS ===" << std::endl;
        }

        // CRITICAL: Following R's Collapse_Matrix approach (MetaSAIGE.R lines 1353-1389)
        // Step 1: Identify ultra-rare variants (MAC <= col_co) for collapsing
        // IMPORTANT: R uses <= not < (MetaSAIGE.R line 1353: idx_col<-which(MAC <=Col_Cut))
        std::vector<int> ultra_rare_indices;  // Indices within filtered data
        std::vector<int> common_indices;       // Indices within filtered data

        for (int i = 0; i < filtered_mac.size(); ++i) {
            // DEBUG: Check variants near cutoff
            if (std::abs(filtered_mac(i) - options.collapsing_cutoff) < 0.5) {
                int snp_idx = variant_indices[i];
                const auto& snp = gene_input.snp_list[snp_idx];
                std::cout << "[CUTOFF DEBUG] idx=" << i
                          << " pos=" << snp.pos
                          << " MAC=" << std::setprecision(15) << filtered_mac(i)
                          << " cutoff=" << options.collapsing_cutoff
                          << " test=" << (filtered_mac(i) <= options.collapsing_cutoff ? "ULTRA-RARE" : "COMMON")
                          << std::endl;
            }

            if (filtered_mac(i) <= options.collapsing_cutoff) {
                ultra_rare_indices.push_back(i);
            } else {
                common_indices.push_back(i);
            }
        }

        std::cout << "\n[COLLAPSING DEBUG] Total variants: " << filtered_mac.size() << std::endl;
        std::cout << "  Ultra-rare (MAC <= " << options.collapsing_cutoff << "): " << ultra_rare_indices.size() << std::endl;
        std::cout << "  Common (MAC > " << options.collapsing_cutoff << "): " << common_indices.size() << std::endl;

        // DEBUG: Print first 10 ultra-rare variants with their scores and MACs
        std::cout << "\n[DEBUG] First 10 ultra-rare variants being collapsed:" << std::endl;
        for (size_t k = 0; k < std::min(ultra_rare_indices.size(), size_t(10)); ++k) {
            int idx = ultra_rare_indices[k];
            int snp_idx = variant_indices[idx];
            const auto& snp = gene_input.snp_list[snp_idx];
            std::cout << "  [" << k << "] filtered_idx=" << idx
                      << " variant=" << snp.chr << ":" << snp.pos
                      << " MAC=" << filtered_mac(idx)
                      << " S_w=" << std::fixed << std::setprecision(6) << filtered_scores_weighted(idx)
                      << std::endl;
        }

        // DEBUG: Save ALL ultra-rare variant positions to a file for comparison with R
        if (annotation == "missense_lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
            std::ofstream ultra_rare_file("/tmp/cpp_ultra_rare_variants.txt");
            ultra_rare_file << "filtered_idx\tchr\tpos\tref\talt\tmac\ts_w" << std::endl;
            for (size_t k = 0; k < ultra_rare_indices.size(); ++k) {
                int idx = ultra_rare_indices[k];
                int snp_idx = variant_indices[idx];
                const auto& snp = gene_input.snp_list[snp_idx];
                ultra_rare_file << idx << "\t" << snp.chr << "\t" << snp.pos << "\t"
                               << snp.major_allele << "\t" << snp.minor_allele << "\t"
                               << filtered_mac(idx) << "\t" << filtered_scores_weighted(idx) << std::endl;
            }
            ultra_rare_file.close();
            std::cout << "[DEBUG] Wrote all ultra-rare variants to /tmp/cpp_ultra_rare_variants.txt" << std::endl;
        }

        // DEBUG: Calculate sum of ultra-rare scores
        double sum_ultra_rare = 0.0;
        for (size_t k = 0; k < ultra_rare_indices.size(); ++k) {
            sum_ultra_rare += filtered_scores_weighted(ultra_rare_indices[k]);
        }
        std::cout << "[DEBUG] Sum of ultra-rare weighted scores: " << sum_ultra_rare << std::endl;
        std::cout << "[DEBUG] R expects: -181.8758" << std::endl;

        // Step 2: Create Collapse_Matrix following R's Get_Collabsing function (lines 490-518)
        // Collapse_Matrix has dimensions: (n_collapsed_groups + n_common) x n_total
        // - First row(s): 1's at ultra-rare positions (one row per collapsed group)
        // - Remaining rows: identity for common variants (one row per common variant)

        Vector collapsed_scores;
        Matrix collapsed_phi_w1;
        Vector collapsed_phi_w2;
        double p_value_collapsed = 1.0;

        if (!ultra_rare_indices.empty()) {
            int num_collapsed_rows = 1 + common_indices.size();  // 1 collapsed group + common variants
            int num_original_cols = filtered_scores_weighted.size();

            // Create Collapse_Matrix as a dense matrix
            Matrix collapse_matrix = Matrix::Zero(num_collapsed_rows, num_original_cols);

            // First row: 1's at all ultra-rare positions (R line 505-506)
            for (size_t j = 0; j < ultra_rare_indices.size(); ++j) {
                collapse_matrix(0, ultra_rare_indices[j]) = 1.0;
            }

            // Remaining rows: identity for common variants (R line 513-514)
            for (size_t i = 0; i < common_indices.size(); ++i) {
                collapse_matrix(1 + i, common_indices[i]) = 1.0;
            }

            std::cout << "[COLLAPSE_MATRIX] Dimensions: " << collapse_matrix.rows() << " x " << collapse_matrix.cols() << std::endl;
            std::cout << "[COLLAPSE_MATRIX] First row sum (should be " << ultra_rare_indices.size() << "): "
                      << collapse_matrix.row(0).sum() << std::endl;

            // DEBUG: For KCP, show filtered_phi_w1 diagonal values for ultra-rare variants
            if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
                std::cout << "\n[KCP ULTRA-RARE DEBUG] Before collapsing:" << std::endl;
                std::cout << "Ultra-rare count: " << ultra_rare_indices.size() << std::endl;

                // Count MAC distribution
                int mac1_count = 0, mac2_count = 0, mac_gt2_count = 0;
                for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
                    int idx = ultra_rare_indices[i];
                    int mac = static_cast<int>(filtered_mac(idx));
                    if (mac == 1) mac1_count++;
                    else if (mac == 2) mac2_count++;
                    else mac_gt2_count++;
                }
                std::cout << "MAC distribution: MAC=1 (" << mac1_count << "), MAC=2 (" << mac2_count
                         << "), MAC>2 (" << mac_gt2_count << ")" << std::endl;

                std::cout << "First 10 ultra-rare filtered_phi_w1 diagonal values:" << std::endl;
                for (size_t i = 0; i < std::min(ultra_rare_indices.size(), size_t(10)); ++i) {
                    int idx = ultra_rare_indices[i];
                    std::cout << "  ultra_rare[" << i << "] = variant[" << idx << "]"
                             << " MAC=" << filtered_mac(idx)
                             << " Phi_w1[" << idx << "," << idx << "]=" << std::setprecision(15) << filtered_phi_w1(idx, idx) << std::endl;
                }

                // Manually compute what Phi_C_w1[0,0] should be
                double manual_phi_c_00 = 0.0;
                for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
                    for (size_t j = 0; j < ultra_rare_indices.size(); ++j) {
                        manual_phi_c_00 += filtered_phi_w1(ultra_rare_indices[i], ultra_rare_indices[j]);
                    }
                }
                std::cout << "Manual calculation of Phi_C_w1[0,0] (sum of all ultra-rare x ultra-rare): "
                         << manual_phi_c_00 << std::endl;
            }

            // DEBUG: Show common variant indices for POU6F2
            if (gene_name == "POU6F2" && annotation == "lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
                std::cout << "\n[DEBUG] Common variant indices (MAC > 10):" << std::endl;
                for (size_t i = 0; i < common_indices.size(); ++i) {
                    int idx = common_indices[i];
                    std::cout << "  common[" << i << "] = idx " << idx
                              << ", MAC=" << filtered_mac(idx)
                              << ", chr:pos=" << gene_input.snp_list[variant_indices[idx]].chr << ":"
                              << gene_input.snp_list[variant_indices[idx]].pos << std::endl;
                }
            }

            // Apply collapsing using matrix multiplication (R lines 1385-1388):
            // S_M_C = Collapse_Matrix %*% S_w
            collapsed_scores = collapse_matrix * filtered_scores_weighted;

            // Phi_C_w1 = Collapse_Matrix %*% Phi_w1 %*% t(Collapse_Matrix)
            collapsed_phi_w1 = collapse_matrix * filtered_phi_w1 * collapse_matrix.transpose();

            // Phi_C_w2 = Collapse_Matrix %*% Phi_w2
            collapsed_phi_w2 = collapse_matrix * filtered_phi_w2;

            std::cout << "[COLLAPSED DATA] collapsed_scores size: " << collapsed_scores.size() << std::endl;
            std::cout << "[COLLAPSED DATA] collapsed_phi_w1 dimensions: " << collapsed_phi_w1.rows() << " x " << collapsed_phi_w1.cols() << std::endl;
            std::cout << "[COLLAPSED DATA] collapsed_phi_w2 size: " << collapsed_phi_w2.size() << std::endl;

            // COMPREHENSIVE DEBUG OUTPUT FOR COMPARISON WITH R (AASS missense_lof 0.01)
            if (gene_name == "AASS" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
                std::cout << "\n=============== C++ INTERMEDIATE VARIABLES DEBUG ===============" << std::endl;
                std::cout << "[C++] nSNP (total variants after filtering): " << filtered_scores_weighted.size() << std::endl;
                std::cout << "[C++] ultra_rare_indices.size() (ultra-rare count): " << ultra_rare_indices.size() << std::endl;
                std::cout << "[C++] Collapse_Matrix dimensions: " << collapse_matrix.rows() << " x " << collapse_matrix.cols() << std::endl;
                std::cout << "[C++] Collapse_Matrix first row sum: " << collapse_matrix.row(0).sum() << std::endl;

                // Show first 5 elements of first row
                std::cout << "[C++] Collapse_Matrix[0, 0:4]: ";
                for (int i = 0; i < std::min(5, static_cast<int>(collapse_matrix.cols())); ++i) {
                    std::cout << collapse_matrix(0, i) << " ";
                }
                std::cout << std::endl;

                // Show ultra-rare positions (first 10)
                std::cout << "[C++] Ultra-rare positions (first 10): ";
                for (size_t i = 0; i < std::min(ultra_rare_indices.size(), size_t(10)); ++i) {
                    std::cout << ultra_rare_indices[i] << " ";
                }
                std::cout << std::endl;

                // Original S_w values
                std::cout << "\n[C++] filtered_scores_weighted - First 10 values:" << std::endl;
                for (int i = 0; i < std::min(10, static_cast<int>(filtered_scores_weighted.size())); ++i) {
                    std::cout << "  [" << i << "] " << std::setprecision(15) << filtered_scores_weighted(i) << std::endl;
                }
                std::cout << "[C++] filtered_scores_weighted - Sum of all: " << filtered_scores_weighted.sum() << std::endl;
                double sum_ultra_rare_sw = 0.0;
                for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
                    sum_ultra_rare_sw += filtered_scores_weighted(ultra_rare_indices[i]);
                }
                std::cout << "[C++] filtered_scores_weighted - Sum of ultra-rare: " << sum_ultra_rare_sw << std::endl;

                // Collapsed values
                std::cout << "\n[C++] collapsed_scores (S_M_C) length: " << collapsed_scores.size() << std::endl;
                std::cout << "[C++] collapsed_scores[0] (collapsed ultra-rare score): " << std::setprecision(15) << collapsed_scores(0) << std::endl;
                if (collapsed_scores.size() > 1) {
                    std::cout << "[C++] collapsed_scores[1] (first common variant score): " << std::setprecision(15) << collapsed_scores(1) << std::endl;
                }

                // Phi_C_w1 matrix
                std::cout << "\n[C++] collapsed_phi_w1 (Phi_C_w1) dimensions: " << collapsed_phi_w1.rows() << " x " << collapsed_phi_w1.cols() << std::endl;
                std::cout << "[C++] collapsed_phi_w1[0,0] (collapsed ultra-rare variance): " << std::setprecision(15) << collapsed_phi_w1(0, 0) << std::endl;
                if (collapsed_phi_w1.rows() > 1) {
                    std::cout << "[C++] collapsed_phi_w1[1,1]: " << std::setprecision(15) << collapsed_phi_w1(1, 1) << std::endl;
                    std::cout << "[C++] collapsed_phi_w1[0,1]: " << std::setprecision(15) << collapsed_phi_w1(0, 1) << std::endl;
                }

                // Phi_C_w2 vector
                std::cout << "\n[C++] collapsed_phi_w2 (Phi_C_w2) length: " << collapsed_phi_w2.size() << std::endl;
                std::cout << "[C++] collapsed_phi_w2[0]: " << std::setprecision(15) << collapsed_phi_w2(0) << std::endl;
                if (collapsed_phi_w2.size() > 1) {
                    std::cout << "[C++] collapsed_phi_w2[1]: " << std::setprecision(15) << collapsed_phi_w2(1) << std::endl;
                }

                // Save detailed data to file for comparison
                std::ofstream cpp_debug("/tmp/cpp_debug_intermediate_vars.txt");
                cpp_debug << std::setprecision(15);
                cpp_debug << "nSNP: " << filtered_scores_weighted.size() << "\n";
                cpp_debug << "n_ultra_rare: " << ultra_rare_indices.size() << "\n";
                cpp_debug << "ultra_rare_indices: ";
                for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
                    cpp_debug << ultra_rare_indices[i] << " ";
                }
                cpp_debug << "\n";
                cpp_debug << "S_w_all: ";
                for (int i = 0; i < filtered_scores_weighted.size(); ++i) {
                    cpp_debug << filtered_scores_weighted(i) << " ";
                }
                cpp_debug << "\n";
                cpp_debug << "S_w_ultra_rare: ";
                for (size_t i = 0; i < ultra_rare_indices.size(); ++i) {
                    cpp_debug << filtered_scores_weighted(ultra_rare_indices[i]) << " ";
                }
                cpp_debug << "\n";
                cpp_debug << "S_M_C: ";
                for (int i = 0; i < collapsed_scores.size(); ++i) {
                    cpp_debug << collapsed_scores(i) << " ";
                }
                cpp_debug << "\n";
                cpp_debug << "Phi_C_w1_0_0: " << collapsed_phi_w1(0, 0) << "\n";
                cpp_debug << "Phi_C_w2_0: " << collapsed_phi_w2(0) << "\n";
                cpp_debug.close();
                std::cout << "\n[C++] Saved all debug data to /tmp/cpp_debug_intermediate_vars.txt" << std::endl;
            }

            // Calculate separate burden test p-value for collapsed ultra-rare (first element)
            // R line 1422: pchisq(S_M_C[k]^2/Phi_C[k,k], df=1, lower.tail = FALSE)
            double phi_c_collapsed = collapsed_phi_w1(0, 0) - collapsed_phi_w2(0) * collapsed_phi_w2(0);

            if (phi_c_collapsed > 0) {
                double test_stat = (collapsed_scores(0) * collapsed_scores(0)) / phi_c_collapsed;

                if (!RInterface::is_initialized()) {
                    RInterface::initialize();
                }

                p_value_collapsed = RInterface::pchisq(test_stat, 1, false);

                // DETAILED DEBUG FOR KCP missense_lof both cutoffs
                if (gene_name == "KCP" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.001) < 0.0001) {
                    std::cout << "\n========= KCP DEBUG: MAF=" << maf_cutoff << " =========" << std::endl;
                    std::cout << "[KCP] #Ultra-rare variants: " << ultra_rare_indices.size() << std::endl;
                    std::cout << "[KCP] Collapsed score (S_M_C[0]): " << collapsed_scores(0) << std::endl;
                    std::cout << "[KCP] Phi_C_w1[0,0]: " << std::setprecision(15) << collapsed_phi_w1(0, 0) << std::endl;
                    std::cout << "[KCP] Phi_C_w2[0]: " << std::setprecision(15) << collapsed_phi_w2(0) << std::endl;
                    std::cout << "[KCP] Phi_C[0,0] = Phi_C_w1[0,0] - Phi_C_w2[0]^2: " << std::setprecision(15) << phi_c_collapsed << std::endl;

                    // Output full collapsed Phi_C_w1 matrix to file for comparison
                    std::ofstream phi_file("/tmp/kcp_cpp_phi_c_w1.txt");
                    phi_file << std::setprecision(15);
                    phi_file << "# KCP C++ collapsed_phi_w1 matrix (Phi_C_w1)" << std::endl;
                    phi_file << "# Dimensions: " << collapsed_phi_w1.rows() << "x" << collapsed_phi_w1.cols() << std::endl;
                    for (int i = 0; i < std::min(10, (int)collapsed_phi_w1.rows()); ++i) {
                        for (int j = 0; j < std::min(10, (int)collapsed_phi_w1.cols()); ++j) {
                            phi_file << collapsed_phi_w1(i, j);
                            if (j < 9) phi_file << "\t";
                        }
                        phi_file << std::endl;
                    }
                    phi_file.close();

                    std::ofstream phi2_file("/tmp/kcp_cpp_phi_c_w2.txt");
                    phi2_file << std::setprecision(15);
                    phi2_file << "# KCP C++ collapsed_phi_w2 vector (Phi_C_w2)" << std::endl;
                    for (int i = 0; i < std::min(10, (int)collapsed_phi_w2.size()); ++i) {
                        phi2_file << i << "\t" << collapsed_phi_w2(i) << std::endl;
                    }
                    phi2_file.close();

                    std::cout << "[KCP] Wrote Phi_C_w1 matrix (first 10x10) to /tmp/kcp_cpp_phi_c_w1.txt" << std::endl;
                    std::cout << "[KCP] Wrote Phi_C_w2 vector (first 10) to /tmp/kcp_cpp_phi_c_w2.txt" << std::endl;
                    std::cout << "[KCP] Test statistic = S_M_C[0]^2 / Phi_C[0,0]: " << test_stat << std::endl;
                    std::cout << "[KCP] P-value: " << p_value_collapsed << std::endl;
                    std::cout << "========= END KCP DEBUG =========\n" << std::endl;
                }

                // DETAILED DEBUG FOR AASS missense_lof 0.01
                if (gene_name == "AASS" && annotation == "missense_lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
                    std::cout << "\n[C++] Phi_C[0,0] = Phi_C_w1[0,0] - Phi_C_w2[0]^2: " << phi_c_collapsed << std::endl;
                    std::cout << "[C++]   Calculation: " << collapsed_phi_w1(0, 0) << " - "
                              << collapsed_phi_w2(0) << "^2 = "
                              << collapsed_phi_w1(0, 0) << " - " << (collapsed_phi_w2(0) * collapsed_phi_w2(0))
                              << " = " << phi_c_collapsed << std::endl;

                    std::cout << "\n[C++] COLLAPSED ULTRA-RARE BURDEN TEST:" << std::endl;
                    std::cout << "[C++]   Test statistic = S_M_C[0]^2 / Phi_C[0,0]: " << test_stat << std::endl;
                    std::cout << "[C++]   P-value: " << p_value_collapsed << std::endl;
                    std::cout << "=============== END C++ DEBUG ===============\n" << std::endl;
                }

                std::cout << "[COLLAPSED ULTRA-RARE TEST] " << ultra_rare_indices.size() << " variants collapsed" << std::endl;
                std::cout << "  Collapsed score (S_M_C[0]): " << collapsed_scores(0) << std::endl;
                std::cout << "  Phi_C_w1[0,0]: " << collapsed_phi_w1(0, 0) << std::endl;
                std::cout << "  Phi_C_w2[0]: " << collapsed_phi_w2(0) << std::endl;
                std::cout << "  Phi_C[0,0]: " << phi_c_collapsed << std::endl;
                std::cout << "  Test stat: " << test_stat << std::endl;
                std::cout << "  P-value: " << p_value_collapsed << std::endl;
            }
        } else {
            // No ultra-rare variants to collapse - use all data as-is
            collapsed_scores = filtered_scores_weighted;
            collapsed_phi_w1 = filtered_phi_w1;
            collapsed_phi_w2 = filtered_phi_w2;
            std::cout << "[COLLAPSED DATA] No collapsing needed - all variants are common" << std::endl;
        }

        // Step 3: Calculate Phi_C with mean correction
        // Phi_C = Phi_w1 - Phi_w2 %*% t(Phi_w2)
        Matrix phi_c = collapsed_phi_w1 - collapsed_phi_w2 * collapsed_phi_w2.transpose();

        std::cout << "[PHI_C DEBUG] Phi_C dimensions: " << phi_c.rows() << "x" << phi_c.cols() << std::endl;
        std::cout << "[PHI_C DEBUG] Phi_C trace: " << phi_c.trace() << std::endl;

        // DEBUG: Save full Phi_C matrix for POU6F2 lof_0.01
        if (gene_name == "POU6F2" && annotation == "lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
            std::ofstream phi_debug("/tmp/pou6f2_cpp_phi_c_full.txt");
            phi_debug << std::fixed << std::setprecision(10);
            phi_debug << "=== Full Phi_C matrix for POU6F2 lof_0.01 ===" << std::endl;
            phi_debug << "Dimensions: " << phi_c.rows() << " x " << phi_c.cols() << std::endl;
            for (int i = 0; i < phi_c.rows(); ++i) {
                for (int j = 0; j < phi_c.cols(); ++j) {
                    phi_debug << phi_c(i, j);
                    if (j < phi_c.cols() - 1) phi_debug << "\t";
                }
                phi_debug << std::endl;
            }
            phi_debug.close();
            std::cout << "[DEBUG] Saved full Phi_C matrix to /tmp/pou6f2_cpp_phi_c_full.txt" << std::endl;
        }

        // Step 4: Run SKAT-O on collapsed data
        // IMPORTANT: R uses SKAT-O on the collapsed dataset (common + 1 collapsed ultra-rare)
        double final_p_value;

        // AASS lof_0.01 SKAT-O debug output
        if (gene_name == "AASS" && annotation == "lof" && std::abs(maf_cutoff - 0.01) < 0.0001) {
            std::ofstream skat_debug("/tmp/aass_cpp_skat_inputs.txt");
            skat_debug << std::fixed << std::setprecision(10);
            skat_debug << "=== SKAT-O Inputs for AASS lof_0.01 ===" << std::endl;
            skat_debug << "Number of variants (after collapsing): " << collapsed_scores.size() << std::endl;
            skat_debug << "\n=== Collapsed scores ===" << std::endl;
            for (size_t i = 0; i < collapsed_scores.size(); ++i) {
                skat_debug << "S[" << i << "] = " << collapsed_scores(i) << std::endl;
            }
            skat_debug << "\n=== Phi_C matrix (first 10x10) ===" << std::endl;
            for (size_t i = 0; i < std::min(size_t(10), size_t(phi_c.rows())); ++i) {
                for (size_t j = 0; j < std::min(size_t(10), size_t(phi_c.cols())); ++j) {
                    skat_debug << phi_c(i, j) << "\t";
                }
                skat_debug << std::endl;
            }
            skat_debug << "\n=== Phi_C diagonal ===" << std::endl;
            for (size_t i = 0; i < phi_c.rows(); ++i) {
                skat_debug << "Phi_C[" << i << "," << i << "] = " << phi_c(i, i) << std::endl;
            }
            skat_debug.close();
            std::cout << "[DEBUG] Wrote AASS SKAT-O inputs to /tmp/aass_cpp_skat_inputs.txt" << std::endl;
        }

        if (collapsed_scores.size() == 1) {
            // Only 1 variant (or 1 collapsed group) - use burden test
            final_p_value = p_value_collapsed;
            std::cout << "[LOGIC] Only 1 variant/group - using burden test p-value: " << final_p_value << std::endl;
        } else {
            // Multiple variants - run SKAT-O on collapsed data

            // Round values to match R's numerical precision (10 significant digits)
            // This ensures consistency with R's intermediate calculations
            auto round_to_sigfigs = [](double value, int sigfigs) -> double {
                if (value == 0.0) return 0.0;
                double magnitude = std::pow(10.0, sigfigs - std::ceil(std::log10(std::abs(value))));
                return std::round(value * magnitude) / magnitude;
            };

            Vector rounded_scores = collapsed_scores;
            Matrix rounded_phi_c = phi_c;

            // Round scores to 10 significant figures
            for (int i = 0; i < rounded_scores.size(); ++i) {
                rounded_scores(i) = round_to_sigfigs(collapsed_scores(i), 10);
            }

            // Round Phi_C matrix to 10 significant figures
            for (int i = 0; i < rounded_phi_c.rows(); ++i) {
                for (int j = 0; j < rounded_phi_c.cols(); ++j) {
                    rounded_phi_c(i, j) = round_to_sigfigs(phi_c(i, j), 10);
                }
            }

            std::cout << "[PRECISION] Rounded values to 10 significant figures before SKAT-O call" << std::endl;
            std::cout << "[PRECISION] Rounded scores: ";
            for (int i = 0; i < std::min(5, static_cast<int>(rounded_scores.size())); ++i) {
                std::cout << rounded_scores(i) << " ";
            }
            std::cout << std::endl;

            auto skat_o_result = StatisticalTests::skat_o_test(rounded_scores, rounded_phi_c, Vector::Ones(rounded_scores.size()));
            final_p_value = skat_o_result.first;
            std::cout << "[SKAT-O] Running on " << collapsed_scores.size() << " variants (after collapsing)" << std::endl;
            std::cout << "[SKAT-O] P-value: " << final_p_value << std::endl;
            std::cout << "[SKAT-O] Optimal rho: " << skat_o_result.second << std::endl;
        }

        // Create result for this annotation/MAF combination
        MetaAnalysisResult result;
        result.chr = std::to_string(options.chromosome);
        result.gene = gene_name;
        // Format group name as annotation_MAF (e.g., "lof_0.01")
        result.group = annotation + "_" + IOUtils::format_maf(maf_cutoff);
        result.p_value = final_p_value;
        result.mac = filtered_mac.sum();
        result.num_rare_variants = variant_indices.size();
        result.num_ultra_rare_variants = ultra_rare_indices.size();
        result.p_value_collapsed = p_value_collapsed;

        results.push_back(result);
        p_values_for_cauchy.push_back(result.p_value);
    }

    // Add final Cauchy combination result if we have multiple individual results
    if (p_values_for_cauchy.size() > 1) {
        MetaAnalysisResult cauchy_result;
        cauchy_result.chr = std::to_string(options.chromosome);
        cauchy_result.gene = gene_name;
        cauchy_result.group = "Cauchy";
        cauchy_result.p_value = StatisticalTests::cauchy_combination_test(p_values_for_cauchy);
        cauchy_result.mac = 0;  // Not applicable for Cauchy combination
        cauchy_result.num_rare_variants = 0;  // Not applicable
        cauchy_result.num_ultra_rare_variants = 0;  // Not applicable
        cauchy_result.p_value_collapsed = 1.0;  // Not applicable

        results.push_back(cauchy_result);
    }

    return results;
}

CombinedStatistics MetaAnalysis::combine_cohort_statistics(
    const GeneAnalysisInput& gene_input,
    const std::vector<CohortData>& cohorts,
    const std::string& trait_type,
    double gc_cutoff,
    int mac_cutoff_gc
) {
    if (gene_input.score_stats.empty() || gene_input.variances.empty()) {
        return {Vector(), Matrix(), Vector()};
    }

    int num_variants = gene_input.score_stats[0].size();

    Vector combined_scores = Vector::Zero(num_variants);
    Vector combined_variances = Vector::Zero(num_variants);
    Matrix combined_ld = Matrix::Zero(num_variants, num_variants);

    int total_sample_size = 0;

    // Step 1: Combine score statistics (simple sum)
    for (const auto& scores : gene_input.score_stats) {
        if (scores.size() == num_variants) {
            combined_scores += scores;
        }
    }

    // Step 2: Sum variances separately across cohorts
    // DEBUG: For KCP gene, track per-cohort variances for problematic variants
    std::map<int, std::vector<double>> kcp_per_cohort_vars;
    std::vector<int> kcp_problem_positions = {128877065, 128877077, 128877081, 128877086};

    int cohort_idx = 0;
    for (const auto& vars : gene_input.variances) {
        if (vars.size() == num_variants) {
            combined_variances += vars;

            // Track per-cohort variances for KCP problematic variants
            for (int i = 0; i < num_variants; ++i) {
                const auto& snp = gene_input.snp_list[i];
                if (std::find(kcp_problem_positions.begin(), kcp_problem_positions.end(), snp.pos) != kcp_problem_positions.end()) {
                    kcp_per_cohort_vars[snp.pos].push_back(vars(i));
                }
            }
            cohort_idx++;
        }
    }

    // Output per-cohort variance breakdown for KCP problem variants
    if (!kcp_per_cohort_vars.empty()) {
        std::cout << "\n[KCP DEBUG] Per-cohort variance breakdown:" << std::endl;
        for (const auto& pair : kcp_per_cohort_vars) {
            int pos = pair.first;
            const auto& cohort_vars = pair.second;
            std::cout << "  Position " << pos << ":";
            double sum = 0;
            for (size_t c = 0; c < cohort_vars.size(); ++c) {
                std::cout << " cohort" << (c+1) << "=" << std::setprecision(10) << cohort_vars[c];
                sum += cohort_vars[c];
            }
            std::cout << " sum=" << std::setprecision(10) << sum << std::endl;
        }
    }

    // DEBUG: For GLCCI1 or first few genes, print all variant statistics
    bool print_all_stats = (num_variants <= 30);  // Print if <= 30 variants
    if (print_all_stats) {
        std::cout << "\n=== C++ ALL VARIANT STATISTICS (after summing across cohorts) ===" << std::endl;
        std::cout << "Gene has " << num_variants << " variants" << std::endl;
        std::cout << "Idx\tCHR:POS\tRef:Alt\tMAC\tS_combined\tVar_combined" << std::endl;
        for (int i = 0; i < num_variants; ++i) {
            const auto& snp = gene_input.snp_list[i];
            std::cout << i << "\t"
                     << snp.chr << ":" << snp.pos << "\t"
                     << snp.major_allele << ":" << snp.minor_allele << "\t"
                     << snp.mac << "\t"
                     << combined_scores(i) << "\t"
                     << combined_variances(i) << std::endl;
        }
        std::cout << "=== END VARIANT STATISTICS ===" << std::endl;
    }

    // Step 2.5: Apply genomic control adjustment for binary traits (following R's implementation)
    if (trait_type == "binary" && !cohorts.empty()) {
        std::cout << "\n[GENOMIC CONTROL] Applying SPAmeta adjustment for binary traits..." << std::endl;

        // Initialize R if needed
        if (!RInterface::is_initialized()) {
            RInterface::initialize();
        }

        // Calculate initial p-values for all variants
        Vector initial_pvals = Vector::Zero(num_variants);
        for (int i = 0; i < num_variants; ++i) {
            if (combined_variances(i) > 0) {
                double chi_sq = (combined_scores(i) * combined_scores(i)) / combined_variances(i);
                initial_pvals(i) = RInterface::pchisq(chi_sq, 1, false);
            } else {
                initial_pvals(i) = 1.0;
            }
        }

        // Initialize adjusted p-values to initial p-values
        // R code: pval.Adj <- pval.GWAS_SPA (line 1120)
        Vector adj_pvals = initial_pvals;

        // For variants meeting GC criteria, compute GC-adjusted p-value
        int gc_adjusted_count = 0;
        for (int var_idx = 0; var_idx < num_variants; ++var_idx) {
            const auto& snp = gene_input.snp_list[var_idx];

            // Skip GC adjustment if doesn't meet criteria: p >= GC_cutoff OR MAC < MAC_Cutoff_GC
            // But we still need to recalculate variance from p-value later
            if (initial_pvals(var_idx) >= gc_cutoff || snp.mac < mac_cutoff_gc) {
                continue;  // adj_pvals[var_idx] stays as initial_pvals[var_idx]
            }

            // Collect cohort-level data for this variant
            std::vector<double> signed_pvals;
            std::vector<std::vector<int>> gcmat;
            std::vector<std::vector<int>> ccsize_gc;

            for (size_t cohort_idx = 0; cohort_idx < cohorts.size(); ++cohort_idx) {
                const auto& cohort = cohorts[cohort_idx];

                // Find this variant in this cohort's GWAS data
                // IMPORTANT: For indels at multiallelic sites, we must match EXACT allele orientation
                // to avoid matching wrong variants (e.g., C→CCAG insertion vs CCAG→C deletion)
                auto gwas_it = std::find_if(cohort.gwas_summary.begin(), cohort.gwas_summary.end(),
                    [&](const GWASRecord& rec) {
                        bool is_indel = (snp.major_allele.length() != snp.minor_allele.length());

                        if (rec.chr != snp.chr || rec.pos != snp.pos) {
                            return false;
                        }

                        // For indels, only match exact forward orientation to avoid ambiguity
                        if (is_indel) {
                            return (rec.allele1 == snp.major_allele && rec.allele2 == snp.minor_allele);
                        }

                        // For SNPs, allow bidirectional matching
                        return ((rec.allele1 == snp.major_allele && rec.allele2 == snp.minor_allele) ||
                                (rec.allele1 == snp.minor_allele && rec.allele2 == snp.major_allele));
                    });

                // DEBUG: Show which GWAS record was matched for MAC=889 variant
                if (snp.mac > 500 && snp.pos == 39339688) {
                    if (gwas_it != cohort.gwas_summary.end()) {
                        std::cout << "\n[GWAS MATCH DEBUG] Cohort " << cohort_idx << " matched for MAC=" << snp.mac << " variant:" << std::endl;
                        std::cout << "  SNP info: " << snp.chr << ":" << snp.pos << " " << snp.major_allele << "→" << snp.minor_allele << std::endl;
                        std::cout << "  GWAS rec: " << gwas_it->marker_id << " " << gwas_it->allele1 << "→" << gwas_it->allele2 << std::endl;
                        std::cout << "  GWAS p-value: " << gwas_it->p_value << ", n_het: " << gwas_it->n_case_het + gwas_it->n_ctrl_het << std::endl;
                    }
                }

                if (gwas_it != cohort.gwas_summary.end()) {
                    // Add cohort data
                    double signed_pval = (gwas_it->beta >= 0 ? 1.0 : -1.0) * gwas_it->p_value;
                    signed_pvals.push_back(signed_pval);

                    int n_hom = gwas_it->n_case_hom + gwas_it->n_ctrl_hom;
                    int n_het = gwas_it->n_case_het + gwas_it->n_ctrl_het;
                    std::vector<int> gc_row = {n_hom, n_het};
                    gcmat.push_back(gc_row);

                    std::vector<int> cc_row = {gwas_it->n_case, gwas_it->n_ctrl};
                    ccsize_gc.push_back(cc_row);
                }
            }

            // Call SPAmeta if we have data from multiple cohorts
            if (signed_pvals.size() >= 2) {
                try {
                    // Print diagnostic info for this variant
                    std::cout << "\n[GC DIAGNOSTIC] Variant " << var_idx << " (" << snp.chr << ":" << snp.pos << ")" << std::endl;
                    std::cout << "  Initial p-value: " << initial_pvals(var_idx) << ", MAC: " << snp.mac << std::endl;
                    std::cout << "  Combined score: " << combined_scores(var_idx) << ", Combined var: " << combined_variances(var_idx) << std::endl;
                    std::cout << "  Cohort data:" << std::endl;
                    for (size_t i = 0; i < signed_pvals.size(); ++i) {
                        std::cout << "    Cohort " << i << ": signed_pval=" << signed_pvals[i]
                                 << ", n_hom=" << gcmat[i][0] << ", n_het=" << gcmat[i][1]
                                 << ", n_case=" << ccsize_gc[i][0] << ", n_ctrl=" << ccsize_gc[i][1] << std::endl;
                    }

                    double gc_pval = RInterface::call_spameta(signed_pvals, gcmat, ccsize_gc, 0.0);

                    // Take maximum of initial p-value and GC p-value
                    // R code: pval.Adj[pval_SPA_idx] <- pmax(pval.GWAS_SPA[pval_SPA_idx], pval.GC[pval_SPA_idx]) (line 1125)
                    adj_pvals(var_idx) = std::max(initial_pvals(var_idx), gc_pval);
                    gc_adjusted_count++;

                    std::cout << "[GC] Computed GC p-value for variant " << var_idx << " (" << snp.chr << ":" << snp.pos << "):" << std::endl;
                    std::cout << "  initial_p=" << initial_pvals(var_idx)
                             << ", gc_p=" << gc_pval << ", adj_p=" << adj_pvals(var_idx) << std::endl;
                } catch (const std::exception& e) {
                    std::cerr << "[GC] SPAmeta failed for variant " << var_idx << ": " << e.what() << std::endl;
                }
            }
        }

        // Now recalculate ALL variances using adjusted p-values
        // R code: Var_ALL.Adj <- S_ALL^2 / qchisq(pval.Adj, df = 1, lower.tail = FALSE) (line 1141)
        int var_recalc_count = 0;
        for (int i = 0; i < num_variants; ++i) {
            if (adj_pvals(i) > 0 && adj_pvals(i) < 1.0) {
                double chi_sq_quantile = RInterface::qchisq(adj_pvals(i), 1, false);
                if (chi_sq_quantile > 0) {
                    double old_var = combined_variances(i);
                    double new_var = (combined_scores(i) * combined_scores(i)) / chi_sq_quantile;
                    combined_variances(i) = new_var;
                    var_recalc_count++;

                    // Debug: Show first 10 and variants with significant changes
                    if (i < 10 || std::abs(new_var - old_var) / old_var > 0.5) {  // First 10 or >50% change
                        std::cout << "[VAR RECALC] Variant " << i << " (" << gene_input.snp_list[i].chr << ":"
                                  << gene_input.snp_list[i].pos << "):" << std::endl;
                        std::cout << "  pval.Adj=" << adj_pvals(i)
                                 << ", S^2=" << (combined_scores(i) * combined_scores(i))
                                 << ", qchisq=" << chi_sq_quantile << std::endl;
                        std::cout << "  old_var=" << old_var << ", new_var=" << new_var
                                 << ", change=" << ((new_var - old_var) / old_var * 100.0) << "%" << std::endl;
                    }
                }
            }
        }

        std::cout << "[GENOMIC CONTROL] GC p-value adjusted for " << gc_adjusted_count << " variants" << std::endl;
        std::cout << "[VARIANCE RECALC] Recalculated variance for " << var_recalc_count << " out of " << num_variants << " variants" << std::endl;

        // Note: For binary traits, R recalculates variances as: Var_ALL.Adj = S_ALL^2 / qchisq(pval.Adj, 1, FALSE)
        // However, this is mathematically equivalent to the original variance when no GC adjustment is applied
        // (since pval = pchisq(S^2/Var, 1, FALSE), so Var = S^2 / qchisq(pval, 1, FALSE))
        // The recalculation only matters for variants that had GC adjustment applied above.
        // For variants without GC adjustment, the summed variance is already correct.
    }

    // DETAILED DEBUG: For specific genes or small sets, print all ultra-rare variant statistics after GC adjustment
    // Count ultra-rare variants first
    int ultrarare_count = 0;
    for (int i = 0; i < num_variants; ++i) {
        if (i < (int)gene_input.snp_list.size() && gene_input.snp_list[i].mac <= 10) {
            ultrarare_count++;
        }
    }

    std::cout << "[DEBUG] Ultra-rare count: " << ultrarare_count << " out of " << num_variants << " total variants" << std::endl;

    if (ultrarare_count > 0 && ultrarare_count <= 50) {  // Only if 1-50 ultra-rare variants
        std::cout << "\n=== C++ ALL ULTRA-RARE VARIANT STATISTICS (after GC adjustment) ===" << std::endl;
        std::cout << "Gene has " << num_variants << " total variants (before annotation/MAF filtering)" << std::endl;
        std::cout << "Showing all " << ultrarare_count << " ultra-rare variants (MAC <= 10):" << std::endl;
        std::cout << "Idx\tCHR:POS\tRef:Alt\tMAC\tS_combined\tVar_combined_adj" << std::endl;
        for (int i = 0; i < num_variants; ++i) {
            if (i < (int)gene_input.snp_list.size()) {
                const auto& snp = gene_input.snp_list[i];
                if (snp.mac <= 10) {  // Only ultra-rare
                    std::cout << i << "\t"
                             << snp.chr << ":" << snp.pos << "\t"
                             << snp.major_allele << ":" << snp.minor_allele << "\t"
                             << snp.mac << "\t"
                             << combined_scores(i) << "\t"
                             << combined_variances(i) << std::endl;
                }
            }
        }
        std::cout << "=== END VARIANT STATISTICS ===" << std::endl;
    }

    // DETAILED DEBUG: Print first 6 combined variances (match R output)
    std::cout << "\n[C++ META DEBUG] Combined results for " << num_variants << " variants:" << std::endl;
    std::cout << "[C++ META DEBUG] First 6 variants:" << std::endl;
    for (int i = 0; i < std::min(6, num_variants); ++i) {
        if (i < (int)gene_input.snp_list.size()) {
            const auto& snp = gene_input.snp_list[i];
            std::cout << "  [" << (i+1) << "] " << snp.chr << ":" << snp.pos << ":"
                     << snp.major_allele << ":" << snp.minor_allele
                     << " S_ALL=" << combined_scores(i)
                     << " Var_ALL.Adj=" << combined_variances(i)
                     << " MAC=" << snp.mac << std::endl;
        }
    }

    // Step 3: Sum LD matrices separately across cohorts
    for (size_t i = 0; i < gene_input.ld_matrices.size(); ++i) {
        if (gene_input.ld_matrices[i].rows() > 0) {
            Matrix dense_ld = MatrixUtils::sparse_to_dense(gene_input.ld_matrices[i]);

            int max_dim = std::min({num_variants, (int)dense_ld.rows(), (int)dense_ld.cols()});

            std::cout << "[LD MATRIX DEBUG] Cohort " << i << ": dense_ld size = "
                      << dense_ld.rows() << "x" << dense_ld.cols()
                      << ", num_variants = " << num_variants
                      << ", max_dim = " << max_dim << std::endl;

            for (int j = 0; j < max_dim; ++j) {
                for (int k = 0; k < max_dim; ++k) {
                    combined_ld(j, k) += dense_ld(j, k);
                }
            }
        }

        if (i < gene_input.sample_sizes.size()) {
            total_sample_size += gene_input.sample_sizes[i];
        }
    }

    // NOTE: Get_Cor_Sparse transformation will be applied AFTER annotation filtering
    // to match R's exact order of operations (R lines 1312-1344)
    // R applies annotation filter first, then Get_Cor_Sparse, then beta weighting, then MAF filter

    std::cout << "\n[COMBINE] Returning combined statistics (LD matrix NOT yet transformed)" << std::endl;
    std::cout << "[COMBINE] Get_Cor_Sparse will be applied after annotation filtering" << std::endl;

    // Return combined statistics struct
    CombinedStatistics result;
    result.scores = combined_scores;
    result.variances = combined_variances;
    result.combined_ld = combined_ld;
    return result;
}

GeneAnalysisInput MetaAnalysis::apply_ancestry_adjustment(
    const GeneAnalysisInput& gene_input,
    const std::vector<int>& ancestry_codes
) {
    // This is a placeholder for ancestry-specific meta-analysis
    // In practice, this would stratify the analysis by ancestry
    // and then combine results appropriately

    GeneAnalysisInput adjusted_input = gene_input;

    // For now, just return the original input
    // A full implementation would group cohorts by ancestry and
    // perform separate meta-analyses for each ancestry group

    return adjusted_input;
}

std::vector<int> MetaAnalysis::filter_variants_by_annotation(
    const std::vector<SNPInfo>& snp_list,
    const std::vector<std::pair<std::string, std::string>>& groupfile_data,
    const std::string& annotation
) {
    std::vector<int> filtered_indices;

    // Tracking variables for detailed logging
    int total_variants = snp_list.size();
    int annotation_filtered = 0;
    int not_in_groupfile = 0;
    int passed_annotation_filter = 0;

    std::cout << "\n+++ ANNOTATION FILTERING LOG +++" << std::endl;
    std::cout << "Filter: " << annotation << " (annotation only, MAF will be filtered separately)" << std::endl;
    std::cout << "Total variants to filter: " << total_variants << std::endl;

    // Parse annotation (can be compound like "missense_lof")
    std::vector<std::string> required_annotations;
    std::stringstream ss(annotation);
    std::string token;
    while (std::getline(ss, token, '_')) {
        if (!token.empty()) {
            required_annotations.push_back(token);
        }
    }

    std::cout << "Required annotations: ";
    for (size_t i = 0; i < required_annotations.size(); ++i) {
        std::cout << required_annotations[i];
        if (i < required_annotations.size() - 1) std::cout << ", ";
    }
    std::cout << std::endl << std::endl;

    // CRITICAL FIX: Match R's ordering by iterating through groupfile order, not snp_list order
    // R uses: idx = which(obj$Info_ALL$SNPID %in% groupfile$var)
    // This preserves the order of obj$Info_ALL, which comes from union() of cohorts
    // To match R exactly, we need to preserve snp_list order BUT only include variants
    // that (1) are in groupfile AND (2) have matching annotation

    // Show filtering decision for each variant
    std::cout << "Variant-by-variant filtering decisions:" << std::endl;
    std::cout << "Index\tCHR:POS\tRef:Alt\tMAC\tGroupfile_Match\tAnnotation\tAnno_Pass\tFINAL_RESULT" << std::endl;

    for (size_t i = 0; i < snp_list.size(); ++i) {
        const SNPInfo& snp = snp_list[i];

        // Find this variant in the group file and check annotation
        bool variant_matches = false;
        std::string found_annotation = "NOT_FOUND";
        std::string groupfile_match = "NO";
        std::vector<std::string> variant_alternatives;

        if (groupfile_data.empty()) {
            variant_matches = true;  // No groupfile means include all variants
            found_annotation = "NO_GROUPFILE";
            groupfile_match = "YES";
        } else {
            // Create variant string from SNP info (chr:pos:ref:alt format)
            std::string variant_str = std::to_string(snp.chr) + ":" +
                                     std::to_string(snp.pos) + ":" +
                                     snp.major_allele + ":" + snp.minor_allele;

            // Also try reverse allele order in case groupfile uses different ref/alt convention
            std::string variant_str_rev = std::to_string(snp.chr) + ":" +
                                         std::to_string(snp.pos) + ":" +
                                         snp.minor_allele + ":" + snp.major_allele;

            // For complex variants (indels), also try D/I notation used in group files
            variant_alternatives = {variant_str, variant_str_rev};

            // Check if this is an indel and convert to D/I notation
            if (snp.major_allele.length() != snp.minor_allele.length()) {
                std::string indel_str = std::to_string(snp.chr) + ":" + std::to_string(snp.pos) + ":";

                if (snp.major_allele.length() > snp.minor_allele.length()) {
                    // Deletion: major is longer than minor
                    int del_length = snp.major_allele.length() - snp.minor_allele.length();
                    indel_str += "D:" + std::to_string(del_length);
                    variant_alternatives.push_back(indel_str);
                } else {
                    // Insertion: minor is longer than major
                    int ins_length = snp.minor_allele.length() - snp.major_allele.length();
                    indel_str += "I:" + std::to_string(ins_length);
                    variant_alternatives.push_back(indel_str);
                }
            }

            // Look for this variant in the groupfile data
            for (const auto& var_anno_pair : groupfile_data) {
                const std::string& variant = var_anno_pair.first;
                const std::string& variant_annotation = var_anno_pair.second;

                // Check all variant format alternatives
                bool found_match = false;
                for (const std::string& alt_variant : variant_alternatives) {
                    if (variant == alt_variant) {
                        found_annotation = variant_annotation;
                        groupfile_match = "YES";
                        found_match = true;

                        // Check if this variant's annotation matches any of our required annotations
                        for (const std::string& req_anno : required_annotations) {
                            if (variant_annotation == req_anno) {
                                variant_matches = true;
                                break;
                            }
                        }
                        break;
                    }
                }
                if (found_match) break;
            }
        }

        // Determine final result based on annotation only
        bool final_pass = variant_matches;
        std::string final_result = final_pass ? "PASS" : "FILTERED";

        // Count filtering reasons
        if (!variant_matches && groupfile_match == "YES") annotation_filtered++;
        if (groupfile_match == "NO") not_in_groupfile++;
        if (final_pass) passed_annotation_filter++;

        // Log this variant's decision with variant format attempts
        std::string variant_formats = "";
        if (!groupfile_data.empty()) {
            for (size_t j = 0; j < variant_alternatives.size(); ++j) {
                variant_formats += variant_alternatives[j];
                if (j < variant_alternatives.size() - 1) variant_formats += ";";
            }
        }

        std::cout << i << "\t" << snp.chr << ":" << snp.pos << "\t"
                 << snp.major_allele << ":" << snp.minor_allele << "\t"
                 << snp.mac << "\t"
                 << groupfile_match << "\t" << found_annotation << "\t"
                 << (variant_matches ? "YES" : "NO") << "\t" << final_result;

        // Show variant format attempts for complex variants
        if (variant_alternatives.size() > 2) {
            std::cout << "\t[Formats:" << variant_formats << "]";
        }
        std::cout << std::endl;

        if (final_pass) {
            filtered_indices.push_back(i);
        }
    }

    // Summary of filtering results
    std::cout << "\n+++ ANNOTATION FILTERING SUMMARY +++" << std::endl;
    std::cout << "Total variants examined: " << total_variants << std::endl;
    std::cout << "Variants that PASSED annotation filter: " << passed_annotation_filter << std::endl;
    std::cout << "Variants FILTERED by annotation mismatch: " << annotation_filtered << std::endl;
    std::cout << "Variants NOT FOUND in group file: " << not_in_groupfile << std::endl;

    int total_filtered = total_variants - passed_annotation_filter;
    std::cout << "Total variants filtered out: " << total_filtered << std::endl;
    std::cout << "+++ END ANNOTATION FILTERING LOG +++\n" << std::endl;

    return filtered_indices;
}

std::vector<GWASRecord> MetaAnalysis::align_alleles(
    const std::vector<SNPInfo>& snp_info,
    const std::vector<GWASRecord>& gwas_data,
    const std::string& trait_type
) {
    // Match R's left_join behavior: for each SNP info, find exactly ONE matching GWAS record
    std::vector<GWASRecord> aligned_data;
    aligned_data.reserve(snp_info.size());

    // Create lookup for GWAS data using position AND alleles to handle multi-allelic sites
    // Key format: "pos:allele1:allele2"
    std::unordered_map<std::string, size_t> variant_to_gwas_idx;
    for (size_t i = 0; i < gwas_data.size(); ++i) {
        std::string variant_key = std::to_string(gwas_data[i].pos) + ":" +
                                  gwas_data[i].allele1 + ":" +
                                  gwas_data[i].allele2;
        variant_to_gwas_idx[variant_key] = i;
    }

    int exact_match_count = 0;
    int flipped_count = 0;
    int no_match_count = 0;

    for (const auto& snp : snp_info) {
        // Try exact match first (Major=Allele1, Minor=Allele2)
        std::string exact_key = std::to_string(snp.pos) + ":" +
                               snp.major_allele + ":" +
                               snp.minor_allele;
        auto it = variant_to_gwas_idx.find(exact_key);

        if (it != variant_to_gwas_idx.end()) {
            // Exact match - add as-is
            aligned_data.push_back(gwas_data[it->second]);
            exact_match_count++;
            continue;
        }

        // Try flipped match (Major=Allele2, Minor=Allele1)
        std::string flipped_key = std::to_string(snp.pos) + ":" +
                                 snp.minor_allele + ":" +
                                 snp.major_allele;
        it = variant_to_gwas_idx.find(flipped_key);

        if (it != variant_to_gwas_idx.end()) {
            // Found flipped match - add with flipped signs
            GWASRecord flipped_record = gwas_data[it->second];

            // Flip the effect direction
            flipped_record.beta = -flipped_record.beta;
            flipped_record.tstat = -flipped_record.tstat;

            // Swap alleles to match SNP info
            std::swap(flipped_record.allele1, flipped_record.allele2);

            // Recalculate adjusted variance with flipped tstat
            flipped_record.adj_var = calculate_adjusted_variance(
                flipped_record.tstat, flipped_record.p_value, flipped_record.var);

            aligned_data.push_back(flipped_record);
            flipped_count++;
            continue;
        }

        // No match found - this SNP has no GWAS data
        // Create a dummy record with NaN values to indicate missing data
        GWASRecord missing_record;
        missing_record.chr = snp.chr;
        missing_record.pos = snp.pos;
        missing_record.allele1 = snp.major_allele;
        missing_record.allele2 = snp.minor_allele;
        missing_record.beta = std::nan("");
        missing_record.tstat = 0.0;
        missing_record.se = std::nan("");
        missing_record.p_value = std::nan("");
        missing_record.var = 0.0;
        missing_record.adj_var = 0.0;

        aligned_data.push_back(missing_record);
        no_match_count++;
    }

    if (flipped_count > 0) {
        IOUtils::print_progress("Flipped alleles for " + std::to_string(flipped_count) + " variants");
    }
    if (no_match_count > 0) {
        IOUtils::print_progress(std::to_string(no_match_count) + " variants had no matching GWAS data");
    }

    return aligned_data;
}

double MetaAnalysis::calculate_adjusted_variance(double tstat, double p_value, double original_var) {
    if (p_value <= 0 || p_value >= 1.0 || tstat == 0) {
        return original_var;
    }

    // Initialize R if needed for qchisq
    if (!RInterface::is_initialized()) {
        RInterface::initialize();
    }

    // Adjusted variance formula from R META-SAIGE:
    // adj_var <- Tstat^2 / qchisq(p.value, df = 1, lower.tail = F)
    double chi_square = tstat * tstat;
    double expected_chi_square = RInterface::qchisq(p_value, 1, false);  // lower.tail = FALSE

    if (expected_chi_square > 0 && !std::isnan(expected_chi_square)) {
        return chi_square / expected_chi_square;
    }

    return original_var;
}

// Private helper functions
GeneAnalysisInput MetaAnalysis::prepare_gene_input(
    const std::vector<CohortData>& cohorts,
    const std::string& gene_name,
    const std::string& trait_type
) {
    GeneAnalysisInput input;
    input.gene_name = gene_name;

    // Step 1: INTERSECTION approach (like R) - only variants with GWAS data in at least one cohort
    // Map: variant_id (chr:pos:ref:alt) -> list of (cohort_idx, SNPInfo, has_gwas_data)
    // Use full variant ID to properly handle multi-allelic sites
    std::map<std::string, std::vector<std::tuple<size_t, SNPInfo, bool>>> variants_by_id;

    for (size_t cohort_idx = 0; cohort_idx < cohorts.size(); ++cohort_idx) {
        const auto& cohort = cohorts[cohort_idx];

        for (const auto& snp : cohort.snp_info) {
            if (snp.set == gene_name) {
                // Check if this variant has GWAS data
                bool has_gwas = std::any_of(cohort.gwas_summary.begin(), cohort.gwas_summary.end(),
                    [&snp](const GWASRecord& gwas) {
                        // Match by position and alleles (exact or flipped)
                        if (gwas.pos != snp.pos) return false;
                        return (gwas.allele1 == snp.major_allele && gwas.allele2 == snp.minor_allele) ||
                               (gwas.allele1 == snp.minor_allele && gwas.allele2 == snp.major_allele);
                    });

                // Create unique variant ID: chr:pos:ref:alt
                std::string variant_id = std::to_string(snp.chr) + ":" + std::to_string(snp.pos) + ":" +
                                        snp.major_allele + ":" + snp.minor_allele;
                variants_by_id[variant_id].emplace_back(cohort_idx, snp, has_gwas);
            }
        }
    }

    // Step 2: Filter to only include variants that have GWAS data in at least one cohort (like R's na.omit)
    // CRITICAL FIX: Match R's union() behavior - preserve cohort order, NOT position sort!
    // R does: SnpID.all <- union(SnpID.all, Info.list[[i]]$SNPID)
    // This gives: cohort1 SNPs (in cohort1 order), then cohort2-only SNPs (in cohort2 order)

    std::vector<std::string> valid_variant_ids;
    std::map<std::string, std::vector<std::tuple<size_t, SNPInfo, bool>>> valid_variants_map;
    std::set<std::string> seen_variants;  // Track which variants we've already added

    // First pass: Add all cohort1 variants (in cohort1's SNP info file order)
    if (cohorts.size() > 0) {
        for (const auto& snp : cohorts[0].snp_info) {
            if (snp.set == gene_name) {
                std::string variant_id = std::to_string(snp.chr) + ":" + std::to_string(snp.pos) + ":" +
                                        snp.major_allele + ":" + snp.minor_allele;

                if (variants_by_id.find(variant_id) != variants_by_id.end()) {
                    const auto& variant_list = variants_by_id[variant_id];
                    bool any_has_gwas = std::any_of(variant_list.begin(), variant_list.end(),
                        [](const auto& tuple) { return std::get<2>(tuple); });

                    if (any_has_gwas) {
                        valid_variant_ids.push_back(variant_id);
                        valid_variants_map[variant_id] = variant_list;
                        seen_variants.insert(variant_id);
                    }
                }
            }
        }
    }

    // Second pass: Add cohort2+ variants that aren't already in the list (union behavior)
    for (size_t cohort_idx = 1; cohort_idx < cohorts.size(); ++cohort_idx) {
        for (const auto& snp : cohorts[cohort_idx].snp_info) {
            if (snp.set == gene_name) {
                std::string variant_id = std::to_string(snp.chr) + ":" + std::to_string(snp.pos) + ":" +
                                        snp.major_allele + ":" + snp.minor_allele;

                // Only add if not already seen (union semantics)
                if (seen_variants.find(variant_id) == seen_variants.end() &&
                    variants_by_id.find(variant_id) != variants_by_id.end()) {
                    const auto& variant_list = variants_by_id[variant_id];
                    bool any_has_gwas = std::any_of(variant_list.begin(), variant_list.end(),
                        [](const auto& tuple) { return std::get<2>(tuple); });

                    if (any_has_gwas) {
                        valid_variant_ids.push_back(variant_id);
                        valid_variants_map[variant_id] = variant_list;
                        seen_variants.insert(variant_id);
                    }
                }
            }
        }
    }

    // NOW build input.snp_list in the SAME order as valid_variant_ids (cohort-union order, NOT position-sorted)
    for (const std::string& variant_id : valid_variant_ids) {
        const auto& variant_list = valid_variants_map[variant_id];

        // Create merged SNP info by combining MAC across cohorts that have GWAS data
        double total_mac = 0.0;
        int total_n = 0;
        SNPInfo merged_snp;
        bool first = true;

        for (const auto& [cohort_idx, snp, has_gwas] : variant_list) {
            if (has_gwas) {
                if (first) {
                    merged_snp = snp;  // Use first variant with GWAS data as template
                    first = false;
                }
                total_mac += snp.mac;
                total_n += snp.n;
            }
        }

        merged_snp.mac = total_mac;
        merged_snp.n = total_n;
        input.snp_list.push_back(merged_snp);
    }

    if (valid_variant_ids.empty()) {
        return input;
    }

    // Step 3: Process each cohort using only valid variants (those with GWAS data somewhere)
    for (size_t i = 0; i < cohorts.size(); ++i) {
        const auto& cohort = cohorts[i];

        // Create mapping from variant_id to index in this cohort's data
        std::map<std::string, int> variant_id_to_index;
        std::vector<SNPInfo> cohort_gene_snps;

        for (const auto& snp : cohort.snp_info) {
            if (snp.set == gene_name) {
                std::string variant_id = std::to_string(snp.chr) + ":" + std::to_string(snp.pos) + ":" +
                                        snp.major_allele + ":" + snp.minor_allele;
                variant_id_to_index[variant_id] = cohort_gene_snps.size();
                cohort_gene_snps.push_back(snp);
            }
        }

        // Load full LD matrix for this cohort
        SparseMatrix full_ld_matrix = DataLoader::load_ld_matrix(cohort.ld_matrix_prefix, gene_name);

        // Extract submatrices for valid variants only
        std::vector<int> variant_indices;
        for (const std::string& variant_id : valid_variant_ids) {
            auto it = variant_id_to_index.find(variant_id);
            if (it != variant_id_to_index.end()) {
                variant_indices.push_back(it->second);
            } else {
                // This variant is missing in this cohort - we'll pad with zeros
                variant_indices.push_back(-1);
            }
        }

        // Create full-sized LD matrix for all valid variants
        // Variants present in this cohort get LD values, missing variants get zeros
        Matrix aligned_ld_dense = Matrix::Zero(valid_variant_ids.size(), valid_variant_ids.size());

        // Build mapping from cohort-local index to global valid_variant index
        std::map<int, int> local_to_global;
        for (size_t global_idx = 0; global_idx < variant_indices.size(); ++global_idx) {
            if (variant_indices[global_idx] >= 0) {
                local_to_global[variant_indices[global_idx]] = global_idx;
            }
        }

        // Extract LD values for variants present in this cohort
        Matrix dense_ld = MatrixUtils::sparse_to_dense(full_ld_matrix);
        for (const auto& [local_i, global_i] : local_to_global) {
            for (const auto& [local_j, global_j] : local_to_global) {
                if (local_i < dense_ld.rows() && local_j < dense_ld.cols()) {
                    aligned_ld_dense(global_i, global_j) = dense_ld(local_i, local_j);
                }
            }
        }

        SparseMatrix aligned_ld_sparse = aligned_ld_dense.sparseView();
        input.ld_matrices.push_back(aligned_ld_sparse);

        // Get GWAS data and extract statistics for valid variants
        std::vector<GWASRecord> aligned_gwas = align_alleles(cohort_gene_snps, cohort.gwas_summary, trait_type);

        Vector scores(valid_variant_ids.size());
        Vector variances(valid_variant_ids.size());

        // aligned_gwas has one record per cohort_gene_snps entry (in same order)
        // variant_indices[j] maps valid_variant_ids[j] to index in cohort_gene_snps
        for (size_t j = 0; j < valid_variant_ids.size(); ++j) {
            int local_idx = variant_indices[j];

            if (local_idx >= 0 && local_idx < static_cast<int>(aligned_gwas.size())) {
                const GWASRecord& gwas_record = aligned_gwas[local_idx];

                // Check if this record has valid GWAS data (not NaN)
                if (!std::isnan(gwas_record.beta)) {
                    scores(j) = gwas_record.tstat;
                    variances(j) = gwas_record.adj_var;

                    // Diagnostic: print first few variance calculations
                    if (j < 5 && i == 0) {
                        std::cout << "[VARIANCE DEBUG] Variant " << j << " (cohort " << i << "): "
                                 << "tstat=" << gwas_record.tstat
                                 << ", p=" << gwas_record.p_value
                                 << ", adj_var=" << gwas_record.adj_var
                                 << ", original_var=" << gwas_record.var
                                 << std::endl;
                    }

                    // Debug variant 80674144
                    if (gwas_record.pos == 80674144) {
                        std::cout << "[80674144 DEBUG] Cohort " << i << ": "
                                 << "variant_id=" << valid_variant_ids[j]
                                 << ", gwas.allele1=" << gwas_record.allele1
                                 << ", gwas.allele2=" << gwas_record.allele2
                                 << ", gwas.tstat=" << gwas_record.tstat
                                 << ", gwas.beta=" << gwas_record.beta
                                 << ", gwas.se=" << gwas_record.se
                                 << ", gwas.p=" << gwas_record.p_value
                                 << ", adj_var=" << gwas_record.adj_var
                                 << std::endl;
                    }
                } else {
                    // GWAS record exists in aligned_gwas but has NaN (no match found)
                    scores(j) = 0.0;
                    variances(j) = 0.0;
                }
            } else {
                // Variant doesn't exist in this cohort at all
                scores(j) = 0.0;
                variances(j) = 0.0;
            }
        }

        input.score_stats.push_back(scores);
        input.variances.push_back(variances);
        input.sample_sizes.push_back(cohort.n_total);
    }

    return input;
}

std::vector<std::pair<std::string, double>> MetaAnalysis::generate_test_combinations(
    const std::vector<std::string>& annotations,
    const std::vector<double>& maf_cutoffs
) {
    std::vector<std::pair<std::string, double>> combinations;

    for (const auto& annotation : annotations) {
        for (double maf_cutoff : maf_cutoffs) {
            combinations.emplace_back(annotation, maf_cutoff);
        }
    }

    return combinations;
}

int MetaAnalysis::find_max_coverage_mask(
    const std::vector<std::pair<std::string, double>>& test_combinations
) {
    if (test_combinations.empty()) {
        return -1;
    }

    int max_coverage_idx = 0;
    double max_maf = test_combinations[0].second;
    int max_annotations = std::count(test_combinations[0].first.begin(),
                                   test_combinations[0].first.end(), '_') + 1;

    for (size_t i = 1; i < test_combinations.size(); ++i) {
        double maf = test_combinations[i].second;
        int num_annotations = std::count(test_combinations[i].first.begin(),
                                       test_combinations[i].first.end(), '_') + 1;

        if (maf > max_maf || (maf == max_maf && num_annotations > max_annotations)) {
            max_coverage_idx = i;
            max_maf = maf;
            max_annotations = num_annotations;
        }
    }

    return max_coverage_idx;
}

} // namespace MetaSAIGE