#!/bin/bash
set -euo pipefail


usage() {
  echo "Usage: $0 -f <fastq_list> -r <bowtie2_index> -t <threads> -o <output_path> -b <bowtie2_path> [-n <n_reads_input>] [-w <work_dir>]"
  echo ""
  echo "Required:"
  echo "  -f   Comma-separated FASTQ list (absolute paths)"
  echo "  -r   Bowtie2 index basename"
  echo "  -t   Threads"
  echo "  -o   Output directory"
  echo "  -b   Bowtie2 installation path"
  echo ""
  exit 1
}


# ==========================================
# Parameter ranges  (UNCHANGED)
# ==========================================
# ORIG_NFRNACHROM=("--local --very-senc", "")
D_VALUES=("15" "20")
R_VALUES=("2" "3")
N_VALUES=("0" "1")
L_VALUES=("15" "16" "17" "18" "19")
I_VALUES=("S,1,1.15" "S,1,0.50")
SCORE_MIN_VALUES=("L,-0.6,-0.6" "L,-1.0,-0.6" "L,-1.0,-0.8")

# ==========================================
# Argument parsing
# ==========================================
INPUT_FASTQS=""
REFERENCE=""
THREADS=""
OUTPUT_PATH=""
BOWTIE2=""
N_READS_INPUT=""
WORK_DIR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    -f) INPUT_FASTQS="$2"; shift 2 ;;
    -r) REFERENCE="$2"; shift 2 ;;
    -t) THREADS="$2"; shift 2 ;;
    -o) OUTPUT_PATH="$2"; shift 2 ;;
    -b) BOWTIE2="$2"; shift 2 ;;
    -n) N_READS_INPUT="$2"; shift 2 ;;
    -w) WORK_DIR="$2"; shift 2 ;;
    *) echo "Invalid option: $1" >&2; exit 1 ;;
  esac
done

# ==========================================
# Validate required arguments
# ==========================================
[[ -z "${INPUT_FASTQS:-}" ]] && { echo "Error: -f is required"; usage; }
[[ -z "${REFERENCE:-}" ]]    && { echo "Error: -r is required"; usage; }
[[ -z "${THREADS:-}" ]]      && { echo "Error: -t is required"; usage; }
[[ -z "${OUTPUT_PATH:-}" ]]  && { echo "Error: -o is required"; usage; }
[[ -z "${BOWTIE2:-}" ]]      && { echo "Error: -b is required"; usage; }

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
    echo "Warning: FASTQ not found: $INPUT_FASTQ — skipping" >&2
    continue
  fi

  PART=$(basename "$INPUT_FASTQ" | cut -d'.' -f2)

  for N in "${N_VALUES[@]}"; do
    for L in "${L_VALUES[@]}"; do
      for SCORE_MIN in "${SCORE_MIN_VALUES[@]}"; do
        for R in "${R_VALUES[@]}"; do
          for D in "${D_VALUES[@]}"; do
            for I in "${I_VALUES[@]}"; do

              BOWTIE2_PARAMS=(
                "--end-to-end"
                "-k" "10"
                "--no-1mm-upfront"
                "-D" "$D"
                "-R" "$R"
                "-i" "$I"
                "-N" "$N"
                "-L" "$L"
                "--score-min" "$SCORE_MIN"
              )

              BOWTIE2_PARAMS_STR="${BOWTIE2_PARAMS[*]}"

                  

              # Create directory with counter
              MAKE_DIR="${OUTPUT_PATH}/${PART}_bowtie2_${i}"
              mkdir -p "$MAKE_DIR"
              echo -e "${PART}_bowtie2_${i}\t$BOWTIE2_PARAMS_STR" >> "$WORK_DIR/parameters_bowtie2.log"
              i=$((i + 1))    

              OUTPUT_BAM="${MAKE_DIR}/output_sorted.bam"
              LOG_FILE="${MAKE_DIR}/alignment.log"

              echo "Running Bowtie2 with params: $BOWTIE2_PARAMS_STR" | tee -a "$LOG_FILE"
              if ! "$BOWTIE2"/bowtie2 \
                    "${BOWTIE2_PARAMS[@]}" \
                    -x "$REFERENCE" \
                    -U "$INPUT_FASTQ" \
                    -p "$THREADS" \
                    2>"$LOG_FILE" \
                    | samtools view -hb - 2>>"$LOG_FILE" \
                    | samtools sort -n -o "$OUTPUT_BAM" 2>>"$LOG_FILE"; then
                echo "Error: mapping/sorting failed for $INPUT_FASTQ with params: $BOWTIE2_PARAMS_STR" | tee -a "$LOG_FILE" >&2
                continue
              fi

              if [[ ! -f "$OUTPUT_BAM" ]]; then
                echo "Error: BAM not created: $OUTPUT_BAM" | tee -a "$LOG_FILE" >&2
                continue
              fi

              if [[ -n "${N_READS_INPUT:-}" ]]; then
                if [[ $(samtools view "$OUTPUT_BAM" | cut -f1 | sort | uniq | wc -l) -ne "$N_READS_INPUT" ]]; then
                  echo "Error: The number of unique reads does not match N_READS_INPUT ($N_READS_INPUT)." | tee -a "$LOG_FILE" >&2
                  continue
                fi
              fi
                            
            done
          done
        done
      done
    done
  done
done

echo "Script completed successfully."

