#!/bin/bash
# BWA-MEM Parameter Sweep Script
# ================================



# Аргументы: -f <fastq_list> -r <reference> -t <threads> -o <output_path> [-m <1|0>] -b <bwa_mem_path>
while [[ $# -gt 0 ]]; do
  case "$1" in
    -f) INPUT_FASTQS="$2"; shift 2 ;;
    -r) REFERENCE="$2"; shift 2 ;;
    -t) THREADS="$2"; shift 2 ;;
    -o) OUTPUT_PATH="$2"; shift 2 ;;
    -m) MARGI_MODE="$2"; shift 2 ;;
    -b) BWA_MEM="$2"; shift 2 ;;
    -n) N_READS_INPUT="$2"; shift 2 ;;
    -w) WORK_DIR="$2"; shift 2 ;;
    \?) echo "Invalid option: -$OPTARG" >&2; exit 1 ;;
  esac
done


# if [ -z "$INPUT_FASTQS" ] || [ -z "$REFERENCE" ] || [ -z "$THREADS" ] || [ -z "$OUTPUT_PATH" ] || [ -z "$BWA_MEM" ]; then
#   echo "Usage: $0 -f <fastq_list> -r <reference> -t <threads> -o <output_path> [-m <1|0>] -b <bwa_mem_path>"
#   exit 1
# fi

# ================================
# Parameter ranges
# ================================
T_VALUES=("" "1" "13" "15" "17")
K_VALUES=("" "11" "12" "13" "14" "15" "16" "17" "18" "19" "20")
# T_VALUES="1 13 15 17"
# K_VALUES="11 12 13 14 15 16 17 18 19 20"
# L_VALUES="3 4 5"
# B_VALUES="2 4"
# O_VALUES="4 6"
# W_VALUES="1 25 50 100"


# Make output dir (absolute)
mkdir -p "$OUTPUT_PATH"

# ================================
# Helper: trim whitespace (leading/trailing)
# ================================
trim() {
  # usage: trimmed=$(trim "$var")
  echo "$1" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//'
}

# ================================
# Main loop: split comma-separated list safely
# ================================
IFS=',' read -ra FASTQ_ARRAY <<< "$INPUT_FASTQS"

i=1

for raw in "${FASTQ_ARRAY[@]}"; do
  
  INPUT_FASTQ=$(trim "$raw")
  PART=$(basename "$INPUT_FASTQ" | cut -d'.' -f2)
  
  # sanity check FASTQ file exists
  if [ ! -f "$INPUT_FASTQ" ]; then
    echo "Warning: FASTQ file not found: "$INPUT_FASTQ" - skipping" >&2
    continue
  fi

  
  for T in "${T_VALUES[@]}"; do
    for K in "${K_VALUES[@]}"; do
      # for L in $L_VALUES; do
        # for W in $W_VALUES; do

          # BWA_PARAMS="-Y -k $K -T $T -a"
          BWA_PARAMS=("-Y" "-a")
          # if [ "$MARGI_MODE" -eq 1 ]; then
          #   BWA_PARAMS="$BWA_PARAMS -5"
          # fi
          if [ -n "$K" ]; then
            BWA_PARAMS+=("-k" "$K")
          fi

          if [ -n "$T" ]; then
            BWA_PARAMS+=("-T" "$T")
          fi

          if [ "$MARGI_MODE" -eq 1 ]; then
            BWA_PARAMS+=("-5")
          fi

          BWA_PARAMS_STR="${BWA_PARAMS[*]}"
          
          # Create directory with counter
          MAKE_DIR="${OUTPUT_PATH}/${PART}_bwa_${i}"
          mkdir -p "$MAKE_DIR"
          # echo -e "${PART}_bwa_${i}\t$BWA_PARAMS" >> "$WORK_DIR/parameters_bwa.log"
          echo -e "${PART}_bwa_${i}\t$BWA_PARAMS_STR" >> "$WORK_DIR/parameters_bwa.log"
          i=$((i + 1))
          # PARAMS_SUFFIX=$(echo "$BWA_PARAMS" | sed 's/-//g' | sed 's/ /_/g')
          # MAKE_DIR="${OUTPUT_PATH}/${PART}_output_${PARAMS_SUFFIX}"
          # mkdir -p "$MAKE_DIR"

          OUTPUT_BAM="${MAKE_DIR}/output_sorted.bam"
          LOG_FILE="${MAKE_DIR}/alignment.log"

          echo "Running BWA with params: $BWA_PARAMS_STR" | tee -a "$LOG_FILE"

          if ! $BWA_MEM/bwa mem -t "$THREADS" "${BWA_PARAMS[@]}" "$REFERENCE" "$INPUT_FASTQ" \
               2>"$LOG_FILE" | samtools view -hb - 2>>"$LOG_FILE" | samtools sort -n -o "$OUTPUT_BAM" 2>>"$LOG_FILE"; then
            echo "Error: mapping/sorting failed for $INPUT_FASTQ with params: $BWA_PARAMS_STR" | tee -a "$LOG_FILE" >&2
            continue
          fi

          # verify bam was created
          if [ ! -f "$OUTPUT_BAM" ]; then
            echo "Error: output BAM not created: $OUTPUT_BAM" | tee -a "$LOG_FILE" >&2
            continue
          fi

          # Check if the number of unique reads matches N_READS_INPUT
          if [[ $(samtools view "$OUTPUT_BAM" | cut -f1 | sort | uniq | wc -l) -ne "$N_READS_INPUT" ]]; then
            echo "Error: The number of unique reads does not match N_READS_INPUT ($N_READS_INPUT)." | tee -a "$LOG_FILE" >&2
            continue
          fi
        done
      done
  #   done
  # done
done




echo "Script completed successfully."