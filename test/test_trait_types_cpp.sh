#!/bin/bash

# Test script for MetaSAIGE C++: Binary vs. Continuous Traits
# Adapted from the R version test script

# Exit immediately if a command exits with a non-zero status.
set -e

echo "Starting test_trait_types_cpp.sh for C++ MetaSAIGE"

# Activate conda environment for C++ build
source /home/parkej95/anaconda3/etc/profile.d/conda.sh
conda activate SAIGE-C || { echo "Failed to activate conda environment SAIGE-C. Exiting."; exit 1; }

# Define base directory for inputs and outputs
BASE_INPUT_DIR="/home/parkej95/leelab/META_SAIGE/extdata/test_input"
BASE_OUTPUT_DIR="/home/parkej95/leelab/META_SAIGE/extdata/test_output"
LOG_DIR="/home/parkej95/leelab/META_SAIGE/extdata/test_logs"
CPP_EXECUTABLE="/home/parkej95/leelab/META_SAIGE_C/build/metasaige"

# Ensure output and log directories exist
mkdir -p ${BASE_OUTPUT_DIR}
mkdir -p ${LOG_DIR}

# Define input files for 2 cohorts, chromosome 7
COHORT1_GWAS="${BASE_INPUT_DIR}/cohort1/GWAS_summary/t2d_cohort1_step2_res_7.txt"
COHORT1_INFO="${BASE_INPUT_DIR}/cohort1/LD_mat/cohort1_chr_7.marker_info.txt"
COHORT1_LD_PREFIX="${BASE_INPUT_DIR}/cohort1/LD_mat/cohort1_chr_7_"

COHORT2_GWAS="${BASE_INPUT_DIR}/cohort2/GWAS_summary/t2d_cohort2_step2_res_7.txt"
COHORT2_INFO="${BASE_INPUT_DIR}/cohort2/LD_mat/cohort2_chr_7.marker_info.txt"
COHORT2_LD_PREFIX="${BASE_INPUT_DIR}/cohort2/LD_mat/cohort2_chr_7_"

GROUPFILE="${BASE_INPUT_DIR}/groupfiles/UKBexomeOQFE_chr7.gene.anno.hg38_PlinkMatch_v2.txt"

# Define output filenames
OUTPUT_FILE_BINARY="${BASE_OUTPUT_DIR}/test_trait_binary_chr7_GCK_cpp.txt"
OUTPUT_FILE_CONTINUOUS="${BASE_OUTPUT_DIR}/test_trait_continuous_chr7_GCK_cpp.txt"

# Common arguments
NUM_COHORTS=2
CHR=7
COL_CO=10
VERBOSE="true"
ANNOTATION="lof missense_lof"
MAFCUTOFF="0.01 0.001"
# Use a specific gene to make the test faster
SELECTED_GENES="GCK" # Assuming GCK is in the groupfile for chr7

# Check if input files exist
echo "Checking input files..."
for file in "${COHORT1_GWAS}" "${COHORT1_INFO}" "${COHORT2_GWAS}" "${COHORT2_INFO}" "${GROUPFILE}"; do
    if [ ! -f "$file" ]; then
        echo "ERROR: Input file not found: $file"
        exit 1
    fi
done

echo "All input files found. Checking for LD matrix files..."
if [ ! -f "${COHORT1_LD_PREFIX}${SELECTED_GENES}.txt" ]; then
    echo "WARNING: LD matrix file not found: ${COHORT1_LD_PREFIX}${SELECTED_GENES}.txt"
fi
if [ ! -f "${COHORT2_LD_PREFIX}${SELECTED_GENES}.txt" ]; then
    echo "WARNING: LD matrix file not found: ${COHORT2_LD_PREFIX}${SELECTED_GENES}.txt"
fi

# Check if executable exists
if [ ! -f "${CPP_EXECUTABLE}" ]; then
    echo "ERROR: C++ executable not found: ${CPP_EXECUTABLE}"
    echo "Please compile the software first with 'make'"
    exit 1
fi

# --- Test 1: Binary Trait ---
echo "Running MetaSAIGE C++ with --trait_type binary for gene ${SELECTED_GENES}"
${CPP_EXECUTABLE} \
    --num_cohorts ${NUM_COHORTS} \
    --trait_type binary \
    --chr ${CHR} \
    --col_co ${COL_CO} \
    --info_file_path "${COHORT1_INFO} ${COHORT2_INFO}" \
    --gene_file_prefix "${COHORT1_LD_PREFIX} ${COHORT2_LD_PREFIX}" \
    --gwas_path "${COHORT1_GWAS} ${COHORT2_GWAS}" \
    --output_prefix "${OUTPUT_FILE_BINARY}" \
    --verbose ${VERBOSE} \
    --groupfile "${GROUPFILE}" \
    --annotation "${ANNOTATION}" \
    --mafcutoff "${MAFCUTOFF}" \
    --selected_genes "${SELECTED_GENES}" > ${LOG_DIR}/test_trait_binary_chr7_cpp.log 2>&1

echo "Binary trait run completed. Log: ${LOG_DIR}/test_trait_binary_chr7_cpp.log"

# --- Test 2: Continuous Trait ---
echo "Running MetaSAIGE C++ with --trait_type continuous for gene ${SELECTED_GENES}"
${CPP_EXECUTABLE} \
    --num_cohorts ${NUM_COHORTS} \
    --trait_type continuous \
    --chr ${CHR} \
    --col_co ${COL_CO} \
    --info_file_path "${COHORT1_INFO} ${COHORT2_INFO}" \
    --gene_file_prefix "${COHORT1_LD_PREFIX} ${COHORT2_LD_PREFIX}" \
    --gwas_path "${COHORT1_GWAS} ${COHORT2_GWAS}" \
    --output_prefix "${OUTPUT_FILE_CONTINUOUS}" \
    --verbose ${VERBOSE} \
    --groupfile "${GROUPFILE}" \
    --annotation "${ANNOTATION}" \
    --mafcutoff "${MAFCUTOFF}" \
    --selected_genes "${SELECTED_GENES}" > ${LOG_DIR}/test_trait_continuous_chr7_cpp.log 2>&1

echo "Continuous trait run completed. Log: ${LOG_DIR}/test_trait_continuous_chr7_cpp.log"

# --- Verification ---
echo "Verifying outputs..."

if [ -f "${OUTPUT_FILE_BINARY}" ]; then
    echo "SUCCESS: Binary trait output file found: ${OUTPUT_FILE_BINARY}"
    echo "Binary output file size: $(wc -l < "${OUTPUT_FILE_BINARY}") lines"
else
    echo "FAILURE: Binary trait output file NOT found: ${OUTPUT_FILE_BINARY}"
    exit 1
fi

if [ -f "${OUTPUT_FILE_CONTINUOUS}" ]; then
    echo "SUCCESS: Continuous trait output file found: ${OUTPUT_FILE_CONTINUOUS}"
    echo "Continuous output file size: $(wc -l < "${OUTPUT_FILE_CONTINUOUS}") lines"
else
    echo "FAILURE: Continuous trait output file NOT found: ${OUTPUT_FILE_CONTINUOUS}"
    exit 1
fi

# Optional: Check if files are different (a more robust test)
if cmp -s "${OUTPUT_FILE_BINARY}" "${OUTPUT_FILE_CONTINUOUS}"; then
  echo "WARNING: Binary and Continuous output files are identical. This might be unexpected."
else
  echo "INFO: Binary and Continuous output files are different, as expected."
fi

echo "Showing first few lines of binary output:"
head -5 "${OUTPUT_FILE_BINARY}"

echo "Showing first few lines of continuous output:"
head -5 "${OUTPUT_FILE_CONTINUOUS}"

echo "test_trait_types_cpp.sh completed successfully."

# Deactivate Conda environment
conda deactivate