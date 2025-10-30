#include "meta_analysis.h"
#include "data_loader.h"
#include "io_utils.h"
#include "matrix_utils.h"
#include <algorithm>
#include <unordered_set>
#include <set>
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

    // Run analysis for each annotation/MAF combination
    for (const auto& test_combo : test_combinations) {
        const std::string& annotation = test_combo.first;
        double maf_cutoff = test_combo.second;

        // Filter variants based on annotation and MAF
        std::vector<int> variant_indices;
        if (groupfile_data.find(gene_name) != groupfile_data.end() && annotation != "All") {
            variant_indices = filter_variants_by_annotation(
                gene_input.snp_list, groupfile_data.at(gene_name), annotation, maf_cutoff);
        } else {
            // Use all variants
            for (size_t i = 0; i < gene_input.snp_list.size(); ++i) {
                variant_indices.push_back(i);
            }
        }

        if (variant_indices.empty()) {
            continue;  // No variants pass the filter
        }

        // Create filtered gene input with only the variants for this mask
        GeneAnalysisInput filtered_gene_input = gene_input;
        filtered_gene_input.snp_list.clear();

        // Extract filtered SNP list and update cohort data to only include filtered variants
        for (int idx : variant_indices) {
            filtered_gene_input.snp_list.push_back(gene_input.snp_list[idx]);
        }

        // Update score statistics and LD matrices for each cohort to only include filtered variants
        for (size_t cohort_idx = 0; cohort_idx < filtered_gene_input.score_stats.size(); ++cohort_idx) {
            Vector filtered_cohort_scores(variant_indices.size());
            for (size_t i = 0; i < variant_indices.size(); ++i) {
                int idx = variant_indices[i];
                if (idx < gene_input.score_stats[cohort_idx].size()) {
                    filtered_cohort_scores(i) = gene_input.score_stats[cohort_idx](idx);
                } else {
                    filtered_cohort_scores(i) = 0.0; // Missing variant in this cohort
                }
            }
            filtered_gene_input.score_stats[cohort_idx] = filtered_cohort_scores;

            // Also filter LD matrix for this cohort
            if (cohort_idx < gene_input.ld_matrices.size()) {
                Matrix full_ld = gene_input.ld_matrices[cohort_idx].toDense();
                Matrix filtered_ld = MatrixUtils::extract_submatrix(full_ld, variant_indices);
                filtered_gene_input.ld_matrices[cohort_idx] = filtered_ld.sparseView();
            }
        }

        // Now combine statistics across cohorts for the filtered variant set
        auto combined_stats = combine_cohort_statistics(filtered_gene_input, options.trait_type, options.gc_cutoff);
        Vector filtered_scores = combined_stats.first;
        Matrix filtered_variance = combined_stats.second;

        // Detailed variant logging for each mask
        std::cout << "\n=== MASK DETAILS: " << annotation << "_" << maf_cutoff << " ===" << std::endl;
        std::cout << "Total variants in mask: " << variant_indices.size() << std::endl;
        std::cout << "Score statistics sum: " << filtered_scores.sum() << std::endl;
        std::cout << "Variance matrix trace: " << filtered_variance.trace() << std::endl;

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

        // Extract filtered MAF and MAC
        Vector filtered_maf(variant_indices.size());
        Vector filtered_mac(variant_indices.size());
        for (size_t i = 0; i < variant_indices.size(); ++i) {
            int idx = variant_indices[i];
            filtered_maf(i) = static_cast<double>(gene_input.snp_list[idx].mac) / gene_input.snp_list[idx].n;
            filtered_mac(i) = gene_input.snp_list[idx].mac;
        }

        // Apply collapsing for ultra-rare variants
        auto collapsed_data = StatisticalTests::apply_collapsing(
            filtered_scores, filtered_variance, filtered_maf, filtered_mac, options.collapsing_cutoff);

        Vector final_scores = std::get<0>(collapsed_data);
        Matrix final_variance = std::get<1>(collapsed_data);
        std::vector<int> collapsed_indices = std::get<2>(collapsed_data);

        // Calculate beta weights for the collapsed data (matching final_scores size)
        Vector collapsed_maf(final_scores.size());
        if (collapsed_indices.empty()) {
            // No collapsing occurred, use filtered data
            collapsed_maf = filtered_maf;
        } else {
            // Some variants were collapsed, need to recalculate MAF
            for (int i = 0; i < final_scores.size() - 1; ++i) {
                collapsed_maf(i) = filtered_maf(i); // Non-collapsed variants
            }
            // Last element is the collapsed variant - use average MAF
            if (final_scores.size() > 0) {
                double avg_maf = 0.0;
                for (int idx : collapsed_indices) {
                    if (idx < filtered_maf.size()) {
                        avg_maf += filtered_maf(idx);
                    }
                }
                collapsed_maf(final_scores.size() - 1) = avg_maf / collapsed_indices.size();
            }
        }
        Vector weights = StatisticalTests::calculate_beta_weights(collapsed_maf);

        // Run SKAT-O test for this annotation/MAF combination
        auto skat_o_result = StatisticalTests::skat_o_test(final_scores, final_variance, weights);

        // Calculate p-value for collapsed ultra-rare variants
        double p_value_collapsed = 1.0;
        if (!collapsed_indices.empty()) {
            Vector collapsed_scores_only(collapsed_indices.size());
            for (size_t i = 0; i < collapsed_indices.size(); ++i) {
                collapsed_scores_only(i) = filtered_scores(collapsed_indices[i]);
            }
            Matrix collapsed_variance_only = MatrixUtils::extract_submatrix(filtered_variance, collapsed_indices);
            p_value_collapsed = StatisticalTests::burden_test(collapsed_scores_only, collapsed_variance_only);
        }

        // Create result for this annotation/MAF combination
        MetaAnalysisResult result;
        result.chr = std::to_string(options.chromosome);
        result.gene = gene_name;
        result.group = annotation + "_" + std::to_string(maf_cutoff);
        result.p_value = skat_o_result.first;
        result.mac = filtered_mac.sum();
        result.num_rare_variants = variant_indices.size();
        result.num_ultra_rare_variants = collapsed_indices.size();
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

std::pair<Vector, Matrix> MetaAnalysis::combine_cohort_statistics(
    const GeneAnalysisInput& gene_input,
    const std::string& trait_type,
    double gc_cutoff
) {
    if (gene_input.score_stats.empty() || gene_input.variances.empty()) {
        return {Vector(), Matrix()};
    }

    int num_variants = gene_input.score_stats[0].size();

    Vector combined_scores = Vector::Zero(num_variants);
    Matrix combined_variance = Matrix::Zero(num_variants, num_variants);

    // Combine score statistics (simple sum)
    for (const auto& scores : gene_input.score_stats) {
        if (scores.size() == num_variants) {
            combined_scores += scores;
        }
    }

    // Combine variance matrices
    // For independent cohorts, variances add up
    for (size_t i = 0; i < gene_input.ld_matrices.size(); ++i) {
        if (gene_input.ld_matrices[i].rows() > 0) {
            Matrix dense_ld = MatrixUtils::sparse_to_dense(gene_input.ld_matrices[i]);

            // Weight by sample size and scale by variance
            double weight = static_cast<double>(gene_input.sample_sizes[i]);
            int max_j = std::min({num_variants, (int)dense_ld.rows(), (int)gene_input.variances[i].size()});
            int max_k = std::min(num_variants, (int)dense_ld.cols());

            for (int j = 0; j < max_j; ++j) {
                for (int k = 0; k < max_k; ++k) {
                    combined_variance(j, k) += weight * dense_ld(j, k) * gene_input.variances[i](j);
                }
            }
        }
    }

    // Apply genomic control adjustment if needed
    // This is a simplified version of the GC adjustment
    if (gc_cutoff > 0) {
        MatrixUtils::regularize_matrix(combined_variance, gc_cutoff);
    }

    return {combined_scores, combined_variance};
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
    const std::string& annotation,
    double maf_cutoff
) {
    std::vector<int> filtered_indices;

    // Tracking variables for detailed logging
    int total_variants = snp_list.size();
    int maf_filtered = 0;
    int annotation_filtered = 0;
    int not_in_groupfile = 0;
    int passed_both_filters = 0;

    std::cout << "\n+++ DETAILED FILTERING LOG +++" << std::endl;
    std::cout << "Filter: " << annotation << " with MAF cutoff <= " << maf_cutoff << std::endl;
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

    // Show filtering decision for each variant
    std::cout << "Variant-by-variant filtering decisions:" << std::endl;
    std::cout << "Index\tCHR:POS\tRef:Alt\tMAC\tMAF\tMAF_Pass\tGroupfile_Match\tAnnotation\tAnno_Pass\tFINAL_RESULT" << std::endl;

    for (size_t i = 0; i < snp_list.size(); ++i) {
        const SNPInfo& snp = snp_list[i];

        // Calculate MAF
        double maf = std::min(snp.mac / static_cast<double>(snp.n), 1.0 - snp.mac / static_cast<double>(snp.n));

        // Check MAF cutoff
        bool maf_passes = (maf <= maf_cutoff);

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

        // Determine final result and reasons for filtering
        bool final_pass = maf_passes && variant_matches;
        std::string final_result = final_pass ? "PASS" : "FILTERED";

        // Count filtering reasons
        if (!maf_passes) maf_filtered++;
        if (!variant_matches && groupfile_match == "YES") annotation_filtered++;
        if (groupfile_match == "NO") not_in_groupfile++;
        if (final_pass) passed_both_filters++;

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
                 << snp.mac << "\t" << std::fixed << std::setprecision(6) << maf << "\t"
                 << (maf_passes ? "YES" : "NO") << "\t"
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
    std::cout << "\n+++ FILTERING SUMMARY +++" << std::endl;
    std::cout << "Total variants examined: " << total_variants << std::endl;
    std::cout << "Variants that PASSED both filters: " << passed_both_filters << std::endl;
    std::cout << "Variants FILTERED by MAF (>" << maf_cutoff << "): " << maf_filtered << std::endl;
    std::cout << "Variants FILTERED by annotation mismatch: " << annotation_filtered << std::endl;
    std::cout << "Variants NOT FOUND in group file: " << not_in_groupfile << std::endl;

    int total_filtered = total_variants - passed_both_filters;
    std::cout << "Total variants filtered out: " << total_filtered << std::endl;
    std::cout << "+++ END FILTERING LOG +++\n" << std::endl;

    return filtered_indices;
}

std::vector<GWASRecord> MetaAnalysis::align_alleles(
    const std::vector<SNPInfo>& snp_info,
    const std::vector<GWASRecord>& gwas_data,
    const std::string& trait_type
) {
    std::vector<GWASRecord> aligned_data = gwas_data;

    // Create position-based lookup for GWAS data
    std::unordered_map<int, size_t> pos_to_gwas_idx;
    for (size_t i = 0; i < gwas_data.size(); ++i) {
        pos_to_gwas_idx[gwas_data[i].pos] = i;
    }

    int flipped_count = 0;

    for (const auto& snp : snp_info) {
        auto it = pos_to_gwas_idx.find(snp.pos);
        if (it != pos_to_gwas_idx.end()) {
            size_t gwas_idx = it->second;
            GWASRecord& gwas_record = aligned_data[gwas_idx];

            // Check if alleles match
            bool alleles_match = (snp.major_allele == gwas_record.allele1 &&
                                snp.minor_allele == gwas_record.allele2);
            bool alleles_flipped = (snp.major_allele == gwas_record.allele2 &&
                                  snp.minor_allele == gwas_record.allele1);

            if (alleles_flipped && !alleles_match) {
                // Flip the effect direction
                gwas_record.beta = -gwas_record.beta;
                gwas_record.tstat = -gwas_record.tstat;

                // Swap alleles
                std::swap(gwas_record.allele1, gwas_record.allele2);

                // Recalculate adjusted variance
                gwas_record.adj_var = calculate_adjusted_variance(
                    gwas_record.tstat, gwas_record.p_value, gwas_record.var);

                flipped_count++;
            }
        }
    }

    if (flipped_count > 0) {
        IOUtils::print_progress("Flipped alleles for " + std::to_string(flipped_count) + " variants");
    }

    return aligned_data;
}

double MetaAnalysis::calculate_adjusted_variance(double tstat, double p_value, double original_var) {
    if (p_value <= 0 || tstat == 0) {
        return original_var;
    }

    // Convert p-value to chi-square and adjust variance
    double chi_square = tstat * tstat;
    double expected_chi_square = -2.0 * std::log(std::max(1e-16, p_value));

    if (expected_chi_square > 0) {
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

    // Step 1: Collect ALL variants from ALL cohorts for this gene (union approach)
    std::map<int, std::vector<SNPInfo>> variants_by_position;

    for (size_t cohort_idx = 0; cohort_idx < cohorts.size(); ++cohort_idx) {
        for (const auto& snp : cohorts[cohort_idx].snp_info) {
            if (snp.set == gene_name) {
                variants_by_position[snp.pos].push_back(snp);
            }
        }
    }

    // Step 2: Create union of all variants with merged MAC/MAF
    std::vector<int> all_positions;
    for (const auto& [pos, snp_list] : variants_by_position) {
        all_positions.push_back(pos);

        // Create merged SNP info by combining MAC across cohorts
        SNPInfo merged_snp = snp_list[0];  // Start with first cohort's data
        double total_mac = 0.0;
        int total_n = 0;

        for (const auto& snp : snp_list) {
            total_mac += snp.mac;
            total_n += snp.n;
        }

        merged_snp.mac = total_mac;
        merged_snp.n = total_n;
        input.snp_list.push_back(merged_snp);
    }

    std::sort(all_positions.begin(), all_positions.end());

    if (all_positions.empty()) {
        return input;
    }

    // Step 3: Process each cohort using all variants (union approach)
    for (size_t i = 0; i < cohorts.size(); ++i) {
        const auto& cohort = cohorts[i];

        // Create mapping from position to index in this cohort's data
        std::map<int, int> position_to_index;
        std::vector<SNPInfo> cohort_gene_snps;

        for (const auto& snp : cohort.snp_info) {
            if (snp.set == gene_name) {
                position_to_index[snp.pos] = cohort_gene_snps.size();
                cohort_gene_snps.push_back(snp);
            }
        }

        // Load full LD matrix for this cohort
        SparseMatrix full_ld_matrix = DataLoader::load_ld_matrix(cohort.ld_matrix_prefix, gene_name);

        // Extract submatrices for all variants (with zero for missing ones)
        std::vector<int> variant_indices;
        for (int pos : all_positions) {
            auto it = position_to_index.find(pos);
            if (it != position_to_index.end()) {
                variant_indices.push_back(it->second);
            } else {
                // This variant is missing in this cohort - we'll pad with zeros
                variant_indices.push_back(-1);
            }
        }

        // For now, extract LD matrix only for variants present in this cohort
        std::vector<int> present_indices;
        for (int idx : variant_indices) {
            if (idx >= 0) present_indices.push_back(idx);
        }

        Matrix aligned_ld_dense = MatrixUtils::extract_submatrix_sparse(full_ld_matrix, present_indices);
        SparseMatrix aligned_ld_sparse = aligned_ld_dense.sparseView();
        input.ld_matrices.push_back(aligned_ld_sparse);

        // Get GWAS data and extract statistics for shared variants
        std::vector<GWASRecord> aligned_gwas = align_alleles(cohort_gene_snps, cohort.gwas_summary, trait_type);

        Vector scores(all_positions.size());
        Vector variances(all_positions.size());

        for (size_t j = 0; j < all_positions.size(); ++j) {
            int pos = all_positions[j];

            // Find corresponding GWAS record by position
            auto gwas_it = std::find_if(aligned_gwas.begin(), aligned_gwas.end(),
                                      [pos](const GWASRecord& record) {
                                          return record.pos == pos;
                                      });

            if (gwas_it != aligned_gwas.end()) {
                scores(j) = gwas_it->tstat;
                variances(j) = gwas_it->adj_var;
            } else {
                scores(j) = 0.0;
                variances(j) = 1.0;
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