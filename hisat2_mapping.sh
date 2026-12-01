#!/bin/bash
set -euo pipefail

# ==========================================
# Usage function
# ==========================================
usage() {
  echo "Usage: $0 -f <fastq_list> -r <hisat2_index> -t <threads> -o <output_path> -b <hisat2_path>"
  echo ""
  echo "Required:"
  echo "  -f   Comma-separated FASTQ list (absolute paths)"
  echo "  -r   HISAT2 index basename"
  echo "  -t   Threads"
  echo "  -o   Output directory"
  echo "  -b   HISAT2 installation path"
  echo ""
  exit 1
}

# ==========================================
# Parameter ranges  (UNCHANGED)
# ==========================================
# IGNORE_QUALS_VALUES="--ignore-quals" #"--ignore-quals ''"
# NO_TEMPLATELEN_ADJUSMENT_VALUES="--no-templatelen-adjustment" #"--no-templatelen-adjustment ''"
# NON_DETERMINISTIC_VALUES="--non-deterministic" #"--non-deterministic ''"
# PEN_NONCANSPLICE_VALUES="12"
MAX_SEEDS_VALUES=("10" "20" "30" "40")
SCORE_MIN_VALUES=("L,0,-0.1" "L,0,-0.2" "L,0,-0.3" "L,0,-0.4" "L,0,-0.5" "L,0,-1")
# MP_VALUES=("6,2" "4,2")
# RDG_VALUES=("4,3" "5,3" "7,3")
# RFG_VALUES=("4,3" "5,3" "7,3")
BOWTIE2_DP_VALUES=("0" "1" "2")
NO_SOFTCLIP_VALUES=("" "--no-softclip")

# ==========================================
# Fixed parameters agreed for this sweep
# ==========================================
COMMON_FIXED_PARAMS=(
  "-k" "10"
  "--new-summary"
)

# ==========================================
# Argument parsing
# ==========================================
INPUT_FASTQS=""
REFERENCE=""
THREADS=""
OUTPUT_PATH=""
HISAT2=""
N_READS_INPUT=""
WORK_DIR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -f) INPUT_FASTQS="$2"; shift 2 ;;
    -r) REFERENCE="$2"; shift 2 ;;
    -t) THREADS="$2"; shift 2 ;;
    -o) OUTPUT_PATH="$2"; shift 2 ;;
    -b) HISAT2="$2"; shift 2 ;;
    -n) N_READS_INPUT="$2"; shift 2 ;;
    -w) WORK_DIR="$2"; shift 2 ;;
    \?) echo "Invalid option: -$OPTARG" >&2; exit 1 ;;
  esac
done

# ==========================================
# Validate required arguments
# ==========================================
[[ -z "$INPUT_FASTQS" ]] && { echo "Error: -f is required"; usage; }
[[ -z "$REFERENCE" ]]    && { echo "Error: -r is required"; usage; }
[[ -z "$THREADS" ]]      && { echo "Error: -t is required"; usage; }
[[ -z "$OUTPUT_PATH" ]]  && { echo "Error: -o is required"; usage; }
[[ ! -x "$HISAT2/hisat2" ]]  && { echo "Error: hisat2 executable not found: $HISAT2/hisat2" >&2; exit 1; }

# ==========================================
# Preparations
# ==========================================
mkdir -p "$OUTPUT_PATH"

trim() {
  echo "$1" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//'
}

# ==========================================
# Main loop
# ==========================================
IFS=',' read -ra FASTQ_ARRAY <<< "$INPUT_FASTQS"

i=1

for raw in "${FASTQ_ARRAY[@]}"; do
  INPUT_FASTQ=$(trim "$raw")

  # FASTQ must exist exactly as provided
  if [[ ! -f "$INPUT_FASTQ" ]]; then
    echo "Warning: FASTQ not found: $INPUT_FASTQ - skipping" >&2
    continue
  fi

  PART=$(basename "$INPUT_FASTQ" | cut -d'.' -f2)

  if [[ "$PART" == "rna" ]]; then
    MODES=("unspliced" "spliced")
  else
    MODES=("dna_unspliced")
  fi

  for MODE in "${MODES[@]}"; do
    for NO_SOFTCLIP in "${NO_SOFTCLIP_VALUES[@]}"; do
      for MAX_SEEDS in "${MAX_SEEDS_VALUES[@]}"; do
        for SCORE_MIN in "${SCORE_MIN_VALUES[@]}"; do
          for DP in "${BOWTIE2_DP_VALUES[@]}"; do

            HISAT2_PARAMS=(
              "${COMMON_FIXED_PARAMS[@]}"
              "--max-seeds" "$MAX_SEEDS"
              "--score-min" "$SCORE_MIN"
              "--bowtie2-dp" "$DP"
            )

            if [[ -n "$NO_SOFTCLIP" ]]; then
              HISAT2_PARAMS+=("$NO_SOFTCLIP")
            fi

            case "$MODE" in
              unspliced)
                HISAT2_PARAMS+=("--no-spliced-alignment")
                ;;
              spliced)
                HISAT2_PARAMS+=("--dta" "--no-temp-splicesite")
                ;;
              dna_unspliced)
                HISAT2_PARAMS+=("--no-spliced-alignment")
                ;;
              *)
                echo "Error: unknown mode $MODE" >&2
                exit 1
                ;;
            esac

            HISAT2_PARAMS_STR="${HISAT2_PARAMS[*]}"

            MAKE_DIR="${OUTPUT_PATH}/${PART}_hisat2_${i}"
            mkdir -p "$MAKE_DIR"
            echo -e "${PART}_hisat2_${i}\t${HISAT2_PARAMS_STR}" >> "$WORK_DIR/parameters_hisat2.log"
            i=$((i + 1))

            OUTPUT_BAM="${MAKE_DIR}/output_sorted.bam"
            LOG_FILE="${MAKE_DIR}/alignment.log"
            SUMMARY_FILE="${MAKE_DIR}/hisat2_summary.txt"

            echo "Running HISAT2 with params: $HISAT2_PARAMS_STR" | tee -a "$LOG_FILE"

            if ! "$HISAT2"/hisat2 \
                  "${HISAT2_PARAMS[@]}" \
                  -x "$REFERENCE" \
                  -U "$INPUT_FASTQ" \
                  -p "$THREADS" \
                  --summary-file "$SUMMARY_FILE" \
                  2>>"$LOG_FILE" \
                  | samtools view -hb - 2>>"$LOG_FILE" \
                  | samtools sort -n -o "$OUTPUT_BAM" 2>>"$LOG_FILE"; then
              echo "Error: mapping/sorting failed for $INPUT_FASTQ with params: $HISAT2_PARAMS_STR" | tee -a "$LOG_FILE" >&2
              continue
            fi

            if [[ ! -f "$OUTPUT_BAM" ]]; then
              echo "Error: BAM not created: $OUTPUT_BAM" | tee -a "$LOG_FILE" >&2
              continue
            fi

            # Check if the number of unique reads matches N_READS_INPUT
            if [[ -n "${N_READS_INPUT:-}" ]]; then
              UNIQUE_READS=$(samtools view "$OUTPUT_BAM" | cut -f1 | sort | uniq | wc -l)
              if [[ "$UNIQUE_READS" -ne "$N_READS_INPUT" ]]; then
                echo "Error: The number of unique reads does not match N_READS_INPUT ($N_READS_INPUT). Found: $UNIQUE_READS" | tee -a "$LOG_FILE" >&2
                continue
              fi
            fi
          done
        done
      done
    done
  done
done

echo "Script completed successfully."
